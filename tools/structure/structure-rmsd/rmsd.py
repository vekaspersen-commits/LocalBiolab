"""Kabsch C-alpha 3D superposition, RMSD, and TM-score calculator for PDB & mmCIF."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import numpy as np

from localbiolab.pubplot import apply_publication_style, repel_labels, save_publication_figure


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


def _read_ddg_summary(path_str: str) -> tuple[int, float | None]:
    if not path_str or not Path(path_str).is_file():
        return 0, None
    p = Path(path_str)
    delim = "," if p.suffix.lower() == ".csv" else "\t"
    stab = 0
    best = None
    with p.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
        for row in csv.DictReader(fh, delimiter=delim):
            low = {str(k).strip().lower(): str(v).strip() for k, v in row.items() if k}
            for k in ("ddg_kcal_mol", "ddg", "predicted_ddg"):
                if k in low and low[k]:
                    try:
                        val = float(low[k])
                        best = val if best is None else min(best, val)
                        if val <= -0.5:
                            stab += 1
                    except ValueError:
                        pass
                    break
    return stab, best


def main() -> int:
    parser = argparse.ArgumentParser(description="Kabsch 3D protein superposition, RMSD & design self-consistency.")
    parser.add_argument("--ref", type=Path, required=True)
    parser.add_argument("--mob", type=Path, required=True)
    parser.add_argument("--ddg-table", default="")
    parser.add_argument("--pdb-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--ref-chain", default="A")
    parser.add_argument("--mob-chain", default="A")
    parser.add_argument("--scrmsd-pass", type=float, default=2.0)
    parser.add_argument("--plddt-pass", type=float, default=80.0)
    parser.add_argument("--motif-residues", default="")
    args = parser.parse_args()

    ref_ca, _ = extract_ca_atoms(args.ref, args.ref_chain)
    mob_ca, mob_all = extract_ca_atoms(args.mob, args.mob_chain)
    if len(ref_ca) < 3 or len(mob_ca) < 3:
        raise RuntimeError(f"Need >= 3 C-alpha atoms per structure (got ref={len(ref_ca)}, mob={len(mob_ca)}).")

    mob_bfac_by_res: dict[int, float] = {}
    for atom in mob_all:
        if atom["name"] == "CA" and atom["resseq"] not in mob_bfac_by_res:
            mob_bfac_by_res[int(atom["resseq"])] = float(atom["bfac"])

    ref_map = {r: (rn, xyz) for r, rn, xyz in ref_ca}
    common = [(r, ref_map[r][0], ref_map[r][1], xyz, mob_bfac_by_res.get(r, 85.0)) for r, _mn, xyz in mob_ca if r in ref_map]
    pairing = "residue_number"
    if len(common) < 3:
        pairing = "sequential_index"
        n_min = min(len(ref_ca), len(mob_ca))
        common = [
            (ref_ca[i][0], ref_ca[i][1], ref_ca[i][2], mob_ca[i][2], mob_bfac_by_res.get(mob_ca[i][0], 85.0))
            for i in range(n_min)
        ]

    ref_arr = np.array([c[2] for c in common], dtype=np.float64)
    mob_arr = np.array([c[3] for c in common], dtype=np.float64)
    plddt_arr = np.array([c[4] for c in common], dtype=np.float64)
    if float(np.max(plddt_arr)) <= 1.05:
        plddt_arr = plddt_arr * 100.0
    mean_plddt = float(np.mean(plddt_arr))

    R, ref_mean, mob_mean, rmsd, tm_score = kabsch_align(ref_arr, mob_arr)
    aligned_ca = (mob_arr - mob_mean) @ R.T + ref_mean
    per_res_dist = np.linalg.norm(aligned_ca - ref_arr, axis=1)

    motif_set = {int(t.strip()) for t in args.motif_residues.replace(";", ",").split(",") if t.strip().isdigit()}
    motif_idx = [i for i, c in enumerate(common) if c[0] in motif_set]
    motif_rmsd = None
    if len(motif_idx) >= 3:
        _, _, _, motif_rmsd, _ = kabsch_align(ref_arr[motif_idx], mob_arr[motif_idx])

    stab_muts, best_ddg = _read_ddg_summary(args.ddg_table)
    designable = (rmsd <= args.scrmsd_pass) and (mean_plddt >= args.plddt_pass)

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
    for (resseq, resname, _, _, _), dist, bval in zip(common, per_res_dist, plddt_arr):
        rows.append({
            "residue": resseq,
            "resname": resname,
            "ca_rmsd_a": round(float(dist), 3),
            "refold_plddt": round(float(bval), 1),
            "in_motif": "YES" if resseq in motif_set else "NO",
        })

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["residue", "resname", "ca_rmsd_a", "refold_plddt", "in_motif"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    xs = [r["residue"] for r in rows]
    ys = [r["ca_rmsd_a"] for r in rows]
    apply_publication_style(despine=True, grid_axis="y")
    fig, (ax, ax_gate) = plt.subplots(1, 2, figsize=(10.6, 4.4), dpi=300, facecolor="#FFFFFF", gridspec_kw={"width_ratios": [1.55, 1.0]})
    apply_publication_style(despine=True, grid_axis="y", ax=ax)
    apply_publication_style(despine=True, grid_axis="both", ax=ax_gate)
    ax.plot(xs, ys, color="#D97706", linewidth=1.6, label=r"Per-residue C$\alpha$ distance", zorder=4)
    ax.fill_between(xs, ys, 0.0, color="#F59E0B", alpha=0.22, zorder=2)
    if motif_idx:
        ax.scatter([xs[i] for i in motif_idx], [ys[i] for i in motif_idx], color="#E11D8C", s=34, zorder=5, label="Catalytic motif")
    ax.axhline(rmsd, color="#059669", linestyle="--", linewidth=1.3, label=f"Global RMSD: {rmsd:.3f} A", zorder=3)
    top_peaks = sorted(rows, key=lambda r: float(r["ca_rmsd_a"]), reverse=True)[:5]
    if top_peaks and max(ys or [0.0]) > 0:
        ax.set_ylim(0.0, max(ys) * 1.18)
        repel_labels(
            ax,
            xs=[r["residue"] for r in top_peaks],
            ys=[r["ca_rmsd_a"] for r in top_peaks],
            labels=[f"{r['resname']}{r['residue']}" for r in top_peaks],
            fontsize=7.8,
        )
    ax.set_xlabel("Residue Number", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(r"C$\alpha$ Deviation ($\mathrm{\AA}$)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"Backbone RMSD ({len(common)} C-alpha | TM={tm_score:.3f})", fontsize=11.0, fontweight="bold", pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)

    ax_gate.axvspan(0, args.scrmsd_pass, color="#DCFCE7", alpha=0.45)
    ax_gate.scatter([rmsd], [mean_plddt], s=95, color="#16A34A" if designable else "#DC2626", edgecolor="#0F172A", zorder=4)
    ax_gate.axvline(args.scrmsd_pass, color="#DC2626", linestyle="--", lw=1.0, label=f"scRMSD <= {args.scrmsd_pass:.1f} A")
    ax_gate.axhline(args.plddt_pass, color="#2563EB", linestyle="--", lw=1.0, label=f"pLDDT >= {args.plddt_pass:.0f}")
    ax_gate.set_xlim(0, max(5.0, rmsd + 1.0))
    ax_gate.set_ylim(min(40.0, mean_plddt - 10.0), 102.0)
    ax_gate.set_xlabel("scRMSD (A)", fontsize=10.5, fontweight="bold")
    ax_gate.set_ylabel("Mean pLDDT / B-factor", fontsize=10.5, fontweight="bold")
    ax_gate.set_title("Self-Consistency Gate", fontsize=11.0, fontweight="bold", pad=10)
    ax_gate.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=7.8)
    fig.tight_layout()

    plot_p = args.plot_out.resolve()
    table_p = args.table_out.resolve()
    rmsd_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for Backbone C-alpha RMSD & Designability Gate."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
with (HERE / {table_p.name!r}).open("r", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\\t"))
xs = [int(r["residue"]) for r in rows]
ys = [float(r["ca_rmsd_a"]) for r in rows]
plddt = sum(float(r.get("refold_plddt", 85.0)) for r in rows) / max(len(rows), 1)

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, (ax, ax_gate) = plt.subplots(1, 2, figsize=(10.6, 4.4), dpi=300, facecolor="#FFFFFF", gridspec_kw={{"width_ratios": [1.55, 1.0]}})
for a in (ax, ax_gate):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
    a.grid(axis="y", color="#E2E8F0", lw=0.65, zorder=0)
ax.plot(xs, ys, color="#D97706", lw=1.6, label=r"Per-residue C$\\alpha$ distance")
ax.fill_between(xs, ys, 0.0, color="#F59E0B", alpha=0.22)
ax.axhline({rmsd}, color="#059669", ls="--", lw=1.3, label="Global RMSD: {rmsd:.3f} A")
ax.set_xlabel("Residue Number", fontsize=10.5, fontweight="bold")
ax.set_ylabel(r"C$\\alpha$ Deviation ($\\mathrm{{\\AA}}$)", fontsize=10.5, fontweight="bold")
ax.set_title("Backbone RMSD ({len(common)} C-alpha | TM={tm_score:.3f})", fontsize=11.0, fontweight="bold")
ax.legend(loc="upper right", fontsize=8.0)

ax_gate.axvspan(0, {args.scrmsd_pass}, color="#DCFCE7", alpha=0.45)
ax_gate.scatter([{rmsd}], [plddt], s=95, color="#16A34A" if ({rmsd} <= {args.scrmsd_pass} and plddt >= {args.plddt_pass}) else "#DC2626", edgecolor="#0F172A")
ax_gate.axvline({args.scrmsd_pass}, color="#DC2626", ls="--", lw=1.0)
ax_gate.axhline({args.plddt_pass}, color="#2563EB", ls="--", lw=1.0)
ax_gate.set_xlim(0, max(5.0, {rmsd} + 1.0)); ax_gate.set_ylim(min(40.0, plddt - 10.0), 102.0)
ax_gate.set_xlabel("scRMSD (A)"); ax_gate.set_ylabel("Mean pLDDT"); ax_gate.set_title("Self-Consistency Gate")
fig.tight_layout()
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=rmsd_script, close=True)

    summary = {
        "aligned_ca_count": len(common),
        "pairing_mode": pairing,
        "global_ca_rmsd_a": rmsd,
        "tm_score": tm_score,
        "max_ca_deviation_a": round(float(np.max(per_res_dist)), 3),
        "mean_ca_deviation_a": round(float(np.mean(per_res_dist)), 3),
        "mean_refold_plddt": round(mean_plddt, 2),
        "motif_rmsd_a": motif_rmsd,
        "stabilizing_ddg_mutations": stab_muts,
        "best_ddg_kcal_mol": best_ddg,
        "designable": designable,
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"structure-rmsd aligned {len(common)} C-alpha atoms: RMSD={rmsd:.3f} A, TM={tm_score:.3f}, pLDDT={mean_plddt:.1f}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
