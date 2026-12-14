"""Kabsch C-alpha 3D superposition, RMSD, and TM-score calculator for PDB & mmCIF."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np


def _tokenize_cif(line: str) -> list[str]:
    toks: list[str] = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            s = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1].isspace())):
                i += 1
            toks.append(line[s:i])
            if i < n and line[i] == q:
                i += 1
        else:
            s = i
            while i < n and not line[i].isspace():
                i += 1
            toks.append(line[s:i])
    return toks


def extract_ca_atoms(path: Path, target_chain: str = "") -> tuple[list[tuple[int, str, np.ndarray]], list[dict[str, Any]]]:
    """Extract ordered C-alpha (resseq, resname, xyz) and full atom records for PDB export."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    is_cif = path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:30]
    )
    want_chain = target_chain.strip()
    ca_list: list[tuple[int, str, np.ndarray]] = []
    seen_res: set[int] = set()
    all_atoms: list[dict[str, Any]] = []

    if not is_cif:
        chosen_chain = want_chain
        for raw in lines:
            if raw.startswith("ENDMDL") and ca_list:
                break
            if raw.startswith("ATOM  ") and len(raw) >= 54:
                atom_name = raw[12:16].strip()
                chain = raw[21:22].strip() or "A"
                if not chosen_chain:
                    chosen_chain = chain
                resname = raw[17:20].strip()
                try:
                    resseq = int(raw[22:26].strip())
                    xyz = np.array([float(raw[30:38]), float(raw[38:46]), float(raw[46:54])], dtype=np.float64)
                except ValueError:
                    continue
                elem = raw[76:78].strip() if len(raw) >= 78 else atom_name[0]
                occ = float(raw[54:60]) if len(raw) >= 60 and raw[54:60].strip() else 1.0
                bfac = float(raw[60:66]) if len(raw) >= 66 and raw[60:66].strip() else 0.0
                all_atoms.append(
                    {"name": atom_name, "resname": resname, "chain": chain, "resseq": resseq, "xyz": xyz, "occ": occ, "bfac": bfac, "elem": elem}
                )
                if chain == chosen_chain and atom_name == "CA" and resseq not in seen_res:
                    seen_res.add(resseq)
                    ca_list.append((resseq, resname, xyz))
        return ca_list, all_atoms

    i, n = 0, len(lines)
    chosen_chain = want_chain
    while i < n:
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        cols: list[str] = []
        while i < n:
            st = lines[i].strip()
            if not st or st.startswith("#"):
                i += 1
                continue
            if st.startswith("_"):
                cols.append(st)
                i += 1
            else:
                break
        if not any(c.startswith("_atom_site.") for c in cols):
            continue
        col_idx = {c: idx for idx, c in enumerate(cols)}

        def get(toks: list[str], key: str, default: str = "") -> str:
            idx = col_idx.get(key)
            return toks[idx] if idx is not None and idx < len(toks) else default

        pending: list[str] = []
        while i < n:
            st = lines[i].strip()
            if not st or st.startswith("#"):
                i += 1
                continue
            if not pending and (st == "loop_" or st.startswith(("_", "data_", "save_"))):
                break
            pending.extend(_tokenize_cif(lines[i]))
            i += 1
            if len(pending) < len(cols):
                continue
            toks = pending[: len(cols)]
            pending = pending[len(cols) :]
            group = get(toks, "_atom_site.group_PDB", "ATOM")
            if group != "ATOM":
                continue
            model = get(toks, "_atom_site.pdbx_PDB_model_num", "1")
            if model not in ("", ".", "?", "1"):
                if ca_list:
                    break
                continue
            chain = get(toks, "_atom_site.auth_asym_id") or get(toks, "_atom_site.label_asym_id") or "A"
            if not chosen_chain:
                chosen_chain = chain
            atom_name = get(toks, "_atom_site.label_atom_id") or get(toks, "_atom_site.auth_atom_id")
            resname = get(toks, "_atom_site.label_comp_id") or get(toks, "_atom_site.auth_comp_id") or "UNK"
            try:
                resseq = int(float(get(toks, "_atom_site.auth_seq_id") or get(toks, "_atom_site.label_seq_id") or "0"))
                xyz = np.array(
                    [float(get(toks, "_atom_site.Cartn_x")), float(get(toks, "_atom_site.Cartn_y")), float(get(toks, "_atom_site.Cartn_z"))],
                    dtype=np.float64,
                )
            except ValueError:
                continue
            elem = get(toks, "_atom_site.type_symbol") or atom_name[0]
            all_atoms.append(
                {"name": atom_name, "resname": resname, "chain": chain, "resseq": resseq, "xyz": xyz, "occ": 1.0, "bfac": 0.0, "elem": elem}
            )
            if chain == chosen_chain and atom_name == "CA" and resseq not in seen_res:
                seen_res.add(resseq)
                ca_list.append((resseq, resname, xyz))
        if ca_list:
            break
    return ca_list, all_atoms


def kabsch_align(
    ref_coords: np.ndarray,
    mob_coords: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Compute optimal rotation R, translation centroids, RMSD, and TM-score (mob -> ref)."""
    ref_mean = ref_coords.mean(axis=0)
    mob_mean = mob_coords.mean(axis=0)
    P = mob_coords - mob_mean
    Q = ref_coords - ref_mean
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    d = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0.0 else -1.0
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    aligned = (mob_coords - mob_mean) @ R.T + ref_mean
    diffs = np.linalg.norm(aligned - ref_coords, axis=1)
    rmsd = float(np.sqrt(np.mean(diffs ** 2)))
    L = len(ref_coords)
    d0 = max(0.5, 1.24 * (max(L, 16) - 15) ** (1.0 / 3.0) - 1.8)
    tm_score = float(np.mean(1.0 / (1.0 + (diffs / d0) ** 2)))
    return R, ref_mean, mob_mean, round(rmsd, 3), round(tm_score, 4)


def main() -> int:
    parser = argparse.ArgumentParser(description="Kabsch 3D protein superposition & RMSD.")
    parser.add_argument("--ref", type=Path, required=True)
    parser.add_argument("--mob", type=Path, required=True)
    parser.add_argument("--pdb-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--ref-chain", default="A")
    parser.add_argument("--mob-chain", default="A")
    args = parser.parse_args()

    ref_ca, _ = extract_ca_atoms(args.ref, args.ref_chain)
    mob_ca, mob_all = extract_ca_atoms(args.mob, args.mob_chain)
    if len(ref_ca) < 3 or len(mob_ca) < 3:
        raise RuntimeError(f"Need >= 3 C-alpha atoms per structure (got ref={len(ref_ca)}, mob={len(mob_ca)}).")

    ref_map = {r: (rn, xyz) for r, rn, xyz in ref_ca}
    common = [(r, ref_map[r][0], ref_map[r][1], xyz) for r, _mn, xyz in mob_ca if r in ref_map]
    pairing = "residue_number"
    if len(common) < 3:
        pairing = "sequential_index"
        n_min = min(len(ref_ca), len(mob_ca))
        common = [(ref_ca[i][0], ref_ca[i][1], ref_ca[i][2], mob_ca[i][2]) for i in range(n_min)]

    ref_arr = np.array([c[2] for c in common], dtype=np.float64)
    mob_arr = np.array([c[3] for c in common], dtype=np.float64)
    R, ref_mean, mob_mean, rmsd, tm_score = kabsch_align(ref_arr, mob_arr)
    aligned_ca = (mob_arr - mob_mean) @ R.T + ref_mean
    per_res_dist = np.linalg.norm(aligned_ca - ref_arr, axis=1)

    for p in (args.pdb_out, args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    pdb_lines: list[str] = [f"REMARK   Kabsch superposed onto {args.ref.name} (RMSD={rmsd:.3f} A, TM={tm_score:.4f})\n"]
    for serial, atom in enumerate(mob_all, start=1):
        new_xyz = (atom["xyz"] - mob_mean) @ R.T + ref_mean
        aname = f" {atom['name']:<3s}" if len(atom["name"]) < 4 else atom["name"][:4]
        pdb_lines.append(
            f"ATOM  {serial:5d} {aname:4s} {atom['resname']:>3s} {atom['chain'][:1]}{atom['resseq']:4d}    "
            f"{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}"
            f"{atom['occ']:6.2f}{atom['bfac']:6.2f}          {atom['elem']:>2s}\n"
        )
    pdb_lines.append("END\n")
    args.pdb_out.write_text("".join(pdb_lines), encoding="utf-8")

    rows: list[dict[str, Any]] = []
    for (resseq, resname, _, _), dist in zip(common, per_res_dist):
        rows.append({"residue": resseq, "resname": resname, "ca_rmsd_a": round(float(dist), 3)})

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["residue", "resname", "ca_rmsd_a"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    xs = [r["residue"] for r in rows]
    ys = [r["ca_rmsd_a"] for r in rows]
    fig, ax = plt.subplots(figsize=(9.5, 4.2), dpi=220)
    ax.plot(xs, ys, color="#F59E0B", linewidth=1.4, label="Per-residue C-alpha distance")
    ax.fill_between(xs, ys, 0.0, color="#F59E0B", alpha=0.2)
    ax.axhline(rmsd, color="#10B981", linestyle="--", linewidth=1.2, label=f"Global RMSD: {rmsd:.3f} A")
    ax.set_xlabel("Residue Number", fontsize=10)
    ax.set_ylabel("C-alpha Deviation (A)", fontsize=10)
    ax.set_title(f"Backbone RMSD Profile ({len(common)} C-alpha | TM-score: {tm_score:.3f})", fontsize=11, fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(loc="upper right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(args.plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)

    summary = {
        "aligned_ca_count": len(common),
        "pairing_mode": pairing,
        "global_ca_rmsd_a": rmsd,
        "tm_score": tm_score,
        "max_ca_deviation_a": round(float(np.max(per_res_dist)), 3),
        "mean_ca_deviation_a": round(float(np.mean(per_res_dist)), 3),
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"structure-rmsd aligned {len(common)} C-alpha atoms: RMSD={rmsd:.3f} A, TM={tm_score:.3f}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
