"""Ramachandran dihedral calculator, clash checker, and Ramachandran PNG plotter."""

from __future__ import annotations

import argparse
import csv
import json
import math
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


def extract_backbone_residues(path: Path, chain_filter: str = "") -> list[dict[str, Any]]:
    """Extract ordered residues containing N, CA, C coordinates per chain."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    is_cif = path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:30]
    )
    want_chain = chain_filter.strip()
    by_key: dict[tuple[str, int], dict[str, Any]] = {}
    order: list[tuple[str, int]] = []

    def _add(chain: str, resseq: int, resname: str, atom: str, xyz: np.ndarray, bfac: float) -> None:
        if want_chain and chain != want_chain:
            return
        if atom not in ("N", "CA", "C"):
            return
        key = (chain, resseq)
        if key not in by_key:
            by_key[key] = {"chain": chain, "resseq": resseq, "resname": resname, "atoms": {}, "bfac": bfac}
            order.append(key)
        if atom not in by_key[key]["atoms"]:
            by_key[key]["atoms"][atom] = xyz
        if atom == "CA":
            by_key[key]["bfac"] = bfac

    if not is_cif:
        for raw in lines:
            if raw.startswith("ENDMDL") and order:
                break
            if raw.startswith("ATOM  ") and len(raw) >= 54:
                atom = raw[12:16].strip()
                if atom not in ("N", "CA", "C"):
                    continue
                chain = raw[21:22].strip() or "A"
                resname = raw[17:20].strip()
                try:
                    resseq = int(raw[22:26].strip())
                    xyz = np.array([float(raw[30:38]), float(raw[38:46]), float(raw[46:54])], dtype=np.float64)
                    bfac = float(raw[60:66]) if len(raw) >= 66 and raw[60:66].strip() else 0.0
                except ValueError:
                    continue
                _add(chain, resseq, resname, atom, xyz, bfac)
    else:
        i, n = 0, len(lines)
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
                if get(toks, "_atom_site.group_PDB", "ATOM") != "ATOM":
                    continue
                model = get(toks, "_atom_site.pdbx_PDB_model_num", "1")
                if model not in ("", ".", "?", "1"):
                    if order:
                        break
                    continue
                atom = get(toks, "_atom_site.label_atom_id") or get(toks, "_atom_site.auth_atom_id")
                if atom not in ("N", "CA", "C"):
                    continue
                chain = get(toks, "_atom_site.auth_asym_id") or get(toks, "_atom_site.label_asym_id") or "A"
                resname = get(toks, "_atom_site.label_comp_id") or get(toks, "_atom_site.auth_comp_id") or "UNK"
                try:
                    resseq = int(float(get(toks, "_atom_site.auth_seq_id") or get(toks, "_atom_site.label_seq_id") or "0"))
                    xyz = np.array(
                        [float(get(toks, "_atom_site.Cartn_x")), float(get(toks, "_atom_site.Cartn_y")), float(get(toks, "_atom_site.Cartn_z"))],
                        dtype=np.float64,
                    )
                    raw_b = get(toks, "_atom_site.B_iso_or_equiv", "0")
                    bfac = float(raw_b) if raw_b not in ("", ".", "?") else 0.0
                except ValueError:
                    continue
                _add(chain, resseq, resname, atom, xyz, bfac)
            if order:
                break

    return [by_key[k] for k in order if {"N", "CA", "C"}.issubset(by_key[k]["atoms"].keys())]


def dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    """Compute signed IUPAC dihedral angle (-180..180 deg) between 4 3D points."""
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = b1 / max(1e-12, float(np.linalg.norm(b1)))
    v = b0 - np.dot(b0, b1_norm) * b1_norm
    w = b2 - np.dot(b2, b1_norm) * b1_norm
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1_norm, v), w))
    return round(math.degrees(math.atan2(y, x)), 2)


def classify_ramachandran(phi: float | None, psi: float | None, resname: str) -> str:
    if phi is None or psi is None:
        return "terminal"
    if resname == "GLY":
        if (-180 <= phi <= -25 and (-90 <= psi <= 180 or -180 <= psi <= -130)) or (35 <= phi <= 180 and -180 <= psi <= 180):
            return "favored"
        return "allowed" if abs(phi) >= 20 else "outlier"
    if resname == "PRO":
        if -95 <= phi <= -35 and ((-65 <= psi <= 20) or (95 <= psi <= 180)):
            return "favored"
        if -120 <= phi <= -20 and (-85 <= psi <= 180 or psi <= -150):
            return "allowed"
        return "outlier"
    # General residues: right/left alpha, beta-sheet, PPII
    in_alpha = -135 <= phi <= -35 and -65 <= psi <= 30
    in_beta = -170 <= phi <= -45 and (80 <= psi <= 180 or -180 <= psi <= -145)
    in_lalpha = 35 <= phi <= 95 and -10 <= psi <= 85
    if in_alpha or in_beta or in_lalpha:
        return "favored"
    if (-180 <= phi <= -25 and (-90 <= psi <= 180 or psi <= -125)) or (25 <= phi <= 125 and -40 <= psi <= 110):
        return "allowed"
    return "outlier"


def evaluate_structure(residues: list[dict[str, Any]], clash_cutoff: float = 2.2) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for idx, cur in enumerate(residues):
        prev_r = residues[idx - 1] if idx > 0 and residues[idx - 1]["chain"] == cur["chain"] and abs(cur["resseq"] - residues[idx - 1]["resseq"]) <= 2 else None
        next_r = residues[idx + 1] if idx + 1 < len(residues) and residues[idx + 1]["chain"] == cur["chain"] and abs(residues[idx + 1]["resseq"] - cur["resseq"]) <= 2 else None
        phi = dihedral_deg(prev_r["atoms"]["C"], cur["atoms"]["N"], cur["atoms"]["CA"], cur["atoms"]["C"]) if prev_r else None
        psi = dihedral_deg(cur["atoms"]["N"], cur["atoms"]["CA"], cur["atoms"]["C"], next_r["atoms"]["N"]) if next_r else None
        omega = dihedral_deg(prev_r["atoms"]["CA"], prev_r["atoms"]["C"], cur["atoms"]["N"], cur["atoms"]["CA"]) if prev_r else None
        region = classify_ramachandran(phi, psi, cur["resname"])
        rows.append(
            {
                "chain": cur["chain"],
                "residue": cur["resseq"],
                "resname": cur["resname"],
                "phi_deg": "" if phi is None else phi,
                "psi_deg": "" if psi is None else psi,
                "omega_deg": "" if omega is None else omega,
                "region": region,
                "bfactor_or_plddt": round(cur["bfac"], 2),
            }
        )

    evaluated = [r for r in rows if r["region"] != "terminal"]
    n_eval = max(1, len(evaluated))
    favored = sum(1 for r in evaluated if r["region"] == "favored")
    allowed = sum(1 for r in evaluated if r["region"] == "allowed")
    outliers = sum(1 for r in evaluated if r["region"] == "outlier")

    ca_coords = np.array([r["atoms"]["CA"] for r in residues], dtype=np.float64)
    clashes = 0
    if len(ca_coords) >= 4:
        diff = ca_coords[:, None, :] - ca_coords[None, :, :]
        dists = np.linalg.norm(diff, axis=-1)
        for i in range(len(residues)):
            for j in range(i + 2, len(residues)):
                if dists[i, j] < clash_cutoff:
                    clashes += 1

    mean_b = sum(r["bfac"] for r in residues) / max(1, len(residues))
    summary = {
        "total_residues": len(residues),
        "evaluated_dihedrals": len(evaluated),
        "favored_count": favored,
        "favored_pct": round(100.0 * favored / n_eval, 2),
        "allowed_pct": round(100.0 * allowed / n_eval, 2),
        "outlier_count": outliers,
        "outlier_pct": round(100.0 * outliers / n_eval, 2),
        "ca_clashes": clashes,
        "mean_bfactor_or_plddt": round(mean_b, 2),
    }
    return rows, summary


def _try_cctbx_ramalyze(structure_path: Path, chain_filter: str) -> tuple[list[dict[str, Any]], dict[str, Any]] | None:
    """Run MolProbity/CCTBX `ramalyze` for residue-specific Top8000 Ramachandran classification."""
    try:
        import iotbx.pdb
        from mmtbx.validation.ramalyze import ramalyze
    except ImportError:
        return None
    try:
        pdb_inp = iotbx.pdb.input(file_name=str(structure_path))
        hier = pdb_inp.construct_hierarchy()
        rama_obj = ramalyze(pdb_hierarchy=hier)
        want = chain_filter.strip()
        rows: list[dict[str, Any]] = []
        fav = allow = out = 0
        for r in rama_obj.results:
            ch = str(getattr(r, "chain_id", "")).strip() or "A"
            if want and ch != want:
                continue
            eval_str = str(getattr(r, "evaluation", "")).strip().lower()
            if "fav" in eval_str:
                reg = "favored"
                fav += 1
            elif "allow" in eval_str:
                reg = "allowed"
                allow += 1
            elif "out" in eval_str:
                reg = "outlier"
                out += 1
            else:
                reg = "terminal"
            phi_v = getattr(r, "phi", None)
            psi_v = getattr(r, "psi", None)
            resseq_raw = str(getattr(r, "resseq", "0")).strip()
            try:
                resseq = int(resseq_raw)
            except ValueError:
                resseq = 0
            rows.append(
                {
                    "chain": ch,
                    "residue": resseq,
                    "resname": str(getattr(r, "resname", "UNK")).strip(),
                    "phi_deg": "" if phi_v is None else round(float(phi_v), 2),
                    "psi_deg": "" if psi_v is None else round(float(psi_v), 2),
                    "omega_deg": "",
                    "region": reg,
                    "bfactor_or_plddt": 0.0,
                }
            )
        if not rows:
            return None
        n_eval = max(1, fav + allow + out)
        summary = {
            "engine": "molprobity_cctbx",
            "total_residues": len(rows),
            "evaluated_dihedrals": fav + allow + out,
            "favored_count": fav,
            "favored_pct": round(100.0 * fav / n_eval, 2),
            "allowed_pct": round(100.0 * allow / n_eval, 2),
            "outlier_count": out,
            "outlier_pct": round(100.0 * out / n_eval, 2),
            "ca_clashes": 0,
            "mean_bfactor_or_plddt": 0.0,
        }
        return rows, summary
    except Exception:
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute Ramachandran angles and geometry QC.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--chain", default="")
    parser.add_argument("--clash-cutoff", type=float, default=2.2)
    args = parser.parse_args()

    residues = extract_backbone_residues(args.in_path, args.chain)
    if not residues:
        raise RuntimeError(f"No protein backbone residues (N, CA, C) found in '{args.in_path}'.")

    fallback_rows, fallback_summary = evaluate_structure(residues, clash_cutoff=args.clash_cutoff)
    cctbx_res = _try_cctbx_ramalyze(args.in_path, args.chain)
    if cctbx_res is not None:
        rows, summary = cctbx_res
        # Merge clash/B-factor/omega metrics from exact backbone geometry pass
        omega_by_key = {(r["chain"], r["residue"]): (r["omega_deg"], r["bfactor_or_plddt"]) for r in fallback_rows}
        for r in rows:
            om, bf = omega_by_key.get((r["chain"], r["residue"]), ("", 0.0))
            r["omega_deg"] = om
            r["bfactor_or_plddt"] = bf
        summary["ca_clashes"] = fallback_summary["ca_clashes"]
        summary["mean_bfactor_or_plddt"] = fallback_summary["mean_bfactor_or_plddt"]
    else:
        rows, summary = fallback_rows, fallback_summary
        summary["engine"] = "numpy_fallback"
    for p in (args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["chain", "residue", "resname", "phi_deg", "psi_deg", "omega_deg", "region", "bfactor_or_plddt"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402
    from matplotlib.patches import Rectangle  # noqa: E402

    apply_publication_style(despine=False, grid_axis="both")
    fig, ax = plt.subplots(figsize=(6.8, 6.6), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=False, grid_axis="both", ax=ax)

    # Canonical favored/allowed backbone regions (beta-sheet, right-handed alpha, left-handed alpha)
    zones = [
        ((-180, 75), 140, 105, "#D1FAE5", "Favored core"),
        ((-125, -65), 95, 70, "#D1FAE5", None),
        ((35, -10), 65, 80, "#D1FAE5", None),
        ((-180, 40), 160, 140, "#EFF6FF", "Allowed margin"),
        ((-165, -80), 145, 110, "#EFF6FF", None),
    ]
    seen_lbls: set[str] = set()
    for (x0, y0), w, h, col, lbl in zones:
        show_lbl = lbl if lbl and lbl not in seen_lbls else None
        if show_lbl:
            seen_lbls.add(show_lbl)
        ax.add_patch(Rectangle((x0, y0), w, h, facecolor=col, edgecolor="none", alpha=0.55 if col == "#EFF6FF" else 0.75, label=show_lbl, zorder=1))

    palette = {"favored": ("#059669", 18), "allowed": ("#2563EB", 20), "outlier": ("#DC2626", 30)}
    for reg, (col, sz) in palette.items():
        pts = [(float(r["phi_deg"]), float(r["psi_deg"])) for r in rows if r["region"] == reg]
        if pts:
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=sz, c=col, alpha=0.86, edgecolors="#FFFFFF", linewidths=0.35, label=f"{reg.title()} ({len(pts)})", zorder=4)

    outliers = [r for r in rows if r["region"] == "outlier"][:12]
    if outliers:
        repel_labels(
            ax,
            xs=[float(r["phi_deg"]) for r in outliers],
            ys=[float(r["psi_deg"]) for r in outliers],
            labels=[f"{r['resname']}{r['residue']}" for r in outliers],
            fontsize=7.6,
        )

    ax.axhline(0, color="#64748B", linewidth=0.85, linestyle="--", zorder=2)
    ax.axvline(0, color="#64748B", linewidth=0.85, linestyle="--", zorder=2)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax.set_yticks([-180, -120, -60, 0, 60, 120, 180])
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$\phi$ (deg)", fontsize=11.5, fontweight="bold")
    ax.set_ylabel(r"$\psi$ (deg)", fontsize=11.5, fontweight="bold")
    ax.set_title(
        f"Ramachandran QC ({summary['favored_pct']:.1f}% favored | {summary['outlier_count']} outliers | {summary['ca_clashes']} clashes)",
        fontsize=11.5,
        fontweight="bold",
        pad=10,
    )
    ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2)

    plot_p = args.plot_out.resolve()
    table_p = args.table_out.resolve()
    rama_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Ramachandran Backbone QC Plot."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
with (HERE / {table_p.name!r}).open("r", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\\t"))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(6.8, 6.6), dpi=300, facecolor="#FFFFFF")
for (x0, y0), w, h, col in [((-180, 75), 140, 105, "#D1FAE5"), ((-125, -65), 95, 70, "#D1FAE5"), ((35, -10), 65, 80, "#D1FAE5")]:
    ax.add_patch(Rectangle((x0, y0), w, h, facecolor=col, edgecolor="none", alpha=0.7, zorder=1))
for reg, (col, sz) in {{"favored": ("#059669", 18), "allowed": ("#2563EB", 20), "outlier": ("#DC2626", 30)}}.items():
    pts = [(float(r["phi_deg"]), float(r["psi_deg"])) for r in rows if r["region"] == reg]
    if pts:
        ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=sz, c=col, alpha=0.86, label=f"{{reg.title()}} ({{len(pts)}})", zorder=4)
ax.axhline(0, color="#64748B", lw=0.85, ls="--"); ax.axvline(0, color="#64748B", lw=0.85, ls="--")
ax.set_xlim(-180, 180); ax.set_ylim(-180, 180)
ax.set_xticks([-180, -120, -60, 0, 60, 120, 180]); ax.set_yticks([-180, -120, -60, 0, 60, 120, 180])
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel(r"$\\phi$ (deg)", fontsize=11.5, fontweight="bold"); ax.set_ylabel(r"$\\psi$ (deg)", fontsize=11.5, fontweight="bold")
ax.set_title("Ramachandran QC ({summary['favored_pct']:.1f}% favored | {summary['outlier_count']} outliers)", fontsize=11.5, fontweight="bold")
ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=rama_script, close=True)

    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"ramachandran-qc analyzed {summary['total_residues']} residues ({summary['favored_pct']}% favored).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
