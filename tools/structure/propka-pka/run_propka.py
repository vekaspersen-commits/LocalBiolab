"""Predict per-residue pKa shifts and assay-pH protonation states with PROPKA3."""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import propka.run

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_DEFAULT_MODEL_PKA = {
    "ASP": 3.80,
    "GLU": 4.50,
    "HIS": 6.50,
    "CYS": 9.00,
    "TYR": 10.00,
    "LYS": 10.50,
    "ARG": 12.50,
    "N+": 8.00,
    "C-": 3.20,
}

_SUMMARY_LINE_RE = re.compile(
    r"^\s*(ASP|GLU|HIS|CYS|TYR|LYS|ARG|N\+|C-)\s+(\d+)\s+([A-Za-z0-9_]+)\s+([-+]?\d+\.\d+)\s+(\d+)%\s*$"
)


def _is_non_titratable(pka_val: float, titratable: bool = True) -> bool:
    """Return True for non-titratable residues or PROPKA3 sentinel values (e.g. 99.99 on disulfides)."""
    return (not titratable) or (not math.isfinite(pka_val)) or abs(pka_val) >= 50.0


def _recommend_state(resname: str, pka: float, ph: float) -> tuple[str, str]:
    protonated = ph < pka
    if resname == "ASP":
        return ("ASH" if protonated else "ASP", "neutral_protonated" if protonated else "anionic(-1)")
    if resname == "GLU":
        return ("GLH" if protonated else "GLU", "neutral_protonated" if protonated else "anionic(-1)")
    if resname == "HIS":
        return ("HIP" if protonated else "HID/HIE", "cationic(+1)" if protonated else "neutral(0)")
    if resname == "CYS":
        return ("CYS" if protonated else "CYM", "thiol(0)" if protonated else "thiolate(-1)")
    if resname == "TYR":
        return ("TYR" if protonated else "TYR-", "neutral(0)" if protonated else "phenolate(-1)")
    if resname == "LYS":
        return ("LYS" if protonated else "LYN", "cationic(+1)" if protonated else "neutral(0)")
    if resname == "ARG":
        return ("ARG" if protonated else "ARN", "cationic(+1)" if protonated else "neutral(0)")
    return (resname, "protonated" if protonated else "deprotonated")


def _build_row(
    resname: str,
    resnum: int,
    chain: str,
    model_pka: float,
    pka_val: float,
    buried_pct: float,
    target_ph: float,
    cutoff: float,
    titratable: bool = True,
) -> dict[str, object]:
    """Construct a normalized PROPKA3 table row, flagging non-titratable sentinel residues."""
    if _is_non_titratable(pka_val, titratable=titratable):
        dpka = 0.0
        state = "CYX" if resname == "CYS" else resname
        charge = "disulfide(S-S)" if resname == "CYS" else "non-titratable"
        flag = "Disulfide" if resname == "CYS" else "Non-titratable"
    else:
        dpka = pka_val - model_pka
        state, charge = _recommend_state(resname, pka_val, target_ph)
        flag = "SHIFTED" if abs(dpka) >= cutoff else "Normal"
    return {
        "residue": f"{resname}{resnum}",
        "resname": resname,
        "resnum": resnum,
        "chain": chain,
        "model_pka": round(model_pka, 2),
        "predicted_pka": round(pka_val, 2),
        "delta_pka": round(dpka, 2),
        "buried_pct": round(buried_pct, 1),
        "recommended_state": state,
        "charge_at_ph": charge,
        "catalytic_shift_flag": flag,
    }


def _extract_groups(pdb_copy: Path, target_ph: float, cutoff: float) -> list[dict[str, object]]:
    prev_cwd = Path.cwd()
    os.chdir(pdb_copy.parent)
    try:
        mol = propka.run.single(pdb_copy.name, optargs=["--quiet"], write_pka=True)
    finally:
        os.chdir(prev_cwd)

    rows: list[dict[str, object]] = []
    conf = None
    if hasattr(mol, "conformations"):
        conf = mol.conformations.get("AVR") or next(iter(mol.conformations.values()), None)
    if conf is not None and hasattr(conf, "groups"):
        for g in conf.groups:
            resname = str(getattr(g, "residue_type", "")).strip().upper()
            if resname not in _DEFAULT_MODEL_PKA:
                continue
            atom = getattr(g, "atom", None)
            resnum = int(getattr(atom, "res_num", 0)) if atom is not None else 0
            chain = str(getattr(atom, "chain_id", "A")).strip() or "A"
            pka_val = float(getattr(g, "pka_value", _DEFAULT_MODEL_PKA[resname]))
            model_pka = float(getattr(g, "model_pka", _DEFAULT_MODEL_PKA[resname]))
            buried = float(getattr(g, "buried", 0.0)) * 100.0
            titratable = bool(getattr(g, "titratable", True))
            if getattr(g, "covalently_coupled_groups", None) and abs(pka_val) >= 50.0:
                titratable = False
            if getattr(g, "bonded_to", None) and abs(pka_val) >= 50.0:
                titratable = False
            rows.append(
                _build_row(
                    resname,
                    resnum,
                    chain,
                    model_pka,
                    pka_val,
                    buried,
                    target_ph,
                    cutoff,
                    titratable=titratable,
                )
            )

    if not rows:
        pka_file = pdb_copy.with_suffix(".pka")
        if pka_file.is_file():
            for line in pka_file.read_text(encoding="utf-8", errors="ignore").splitlines():
                m = _SUMMARY_LINE_RE.match(line)
                if m:
                    resname, rnum_s, chain, pka_s, bur_s = m.groups()
                    pka_val = float(pka_s)
                    model_pka = _DEFAULT_MODEL_PKA[resname]
                    rows.append(_build_row(resname, int(rnum_s), chain, model_pka, pka_val, float(bur_s), target_ph, cutoff))
    rows.sort(key=lambda r: (str(r["chain"]), int(r["resnum"])))
    return rows


def _build_repro_script(cutoff: float, target_ph: float, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the PROPKA3 Residue pKa Shift Plot."""

from pathlib import Path
import math
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

labels, deltas = [], []
excluded_non_titratable = 0
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            pred_pka = float(p[col["predicted_pka"]])
            delta_pka = float(p[col["delta_pka"]])
            flag = p[col["catalytic_shift_flag"]]
            if (
                not math.isfinite(pred_pka)
                or not math.isfinite(delta_pka)
                or abs(pred_pka) >= 50.0
                or abs(delta_pka) >= 30.0
                or flag in ("Disulfide", "Non-titratable")
            ):
                excluded_non_titratable += 1
                continue
            labels.append(f"{{p[col['chain']]}}:{{p[col['residue']]}} ({{p[col['recommended_state']]}})")
            deltas.append(delta_pka)

# Focus on top 25 largest shifts by |delta_pKa|
order = sorted(range(len(deltas)), key=lambda i: abs(deltas[i]), reverse=True)[:25]
sub_lbl = [labels[i] for i in order][::-1]
sub_val = [deltas[i] for i in order][::-1]
cols = ["#DC2626" if v >= {cutoff} else ("#2563EB" if v <= -{cutoff} else "#64748B") for v in sub_val]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(8.6, 5.6), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", color="#E2E8F0", linewidth=0.65, zorder=0)
ax.set_axisbelow(True)
ax.barh(range(len(sub_lbl)), sub_val, color=cols, edgecolor="#1E293B", linewidth=0.55)
ax.axvline(0.0, color="#0F172A", lw=0.9)
ax.axvline({cutoff}, color="#DC2626", linestyle="--", lw=1.0, label="+{cutoff:.1f} acidic->basic shift")
ax.axvline(-{cutoff}, color="#2563EB", linestyle="--", lw=1.0, label="-{cutoff:.1f} basic->acidic shift")
ax.set_yticks(range(len(sub_lbl)))
ax.set_yticklabels(sub_lbl, fontsize=8.5)
ax.set_xlabel("Predicted pKa Shift (delta_pKa vs. Model Solution)", fontsize=10.5, fontweight="bold")
title_suffix = f"; {{excluded_non_titratable}} disulfide/non-titratable excluded" if excluded_non_titratable else ""
ax.set_title(f"Top Ionizable Residue pKa Shifts (Assay pH = {target_ph:.1f}{{title_suffix}})", fontsize=11.0, fontweight="bold")
ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="PROPKA3 pKa and protonation predictor.")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--target-ph", type=float, default=7.0)
    parser.add_argument("--shift-cutoff", type=float, default=1.5)
    args = parser.parse_args()

    src_pdb = Path(args.pdb).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        pdb_copy = Path(tmp) / "input.pdb"
        shutil.copy2(src_pdb, pdb_copy)
        rows = _extract_groups(pdb_copy, args.target_ph, args.shift_cutoff)

    cols = [
        "residue", "resname", "resnum", "chain", "model_pka",
        "predicted_pka", "delta_pka", "buried_pct",
        "recommended_state", "charge_at_ph", "catalytic_shift_flag",
    ]
    lines = ["\t".join(cols)]
    for r in rows:
        lines.append("\t".join(str(r[c]) for c in cols))
    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Render Top 25 titratable pKa shifts chart (excluding disulfide/non-titratable sentinel values)
    titratable_rows = [
        r for r in rows
        if not _is_non_titratable(float(r["predicted_pka"]))
        and abs(float(r["delta_pka"])) < 30.0
        and r["catalytic_shift_flag"] not in ("Disulfide", "Non-titratable")
    ]
    excluded_count = len(rows) - len(titratable_rows)
    top_rows = sorted(titratable_rows, key=lambda r: abs(float(r["delta_pka"])), reverse=True)[:25][::-1]
    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(8.6, 5.6), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)

    if top_rows:
        labels = [f"{r['chain']}:{r['residue']} ({r['recommended_state']})" for r in top_rows]
        vals = [float(r["delta_pka"]) for r in top_rows]
        colors = [
            "#DC2626" if v >= args.shift_cutoff else ("#2563EB" if v <= -args.shift_cutoff else "#64748B")
            for v in vals
        ]
        ax.barh(range(len(labels)), vals, color=colors, edgecolor="#1E293B", linewidth=0.55)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=8.5)
    ax.axvline(0.0, color="#0F172A", lw=0.9)
    ax.axvline(args.shift_cutoff, color="#DC2626", linestyle="--", lw=1.0, label=f"+{args.shift_cutoff:.1f} acidic->basic shift")
    ax.axvline(-args.shift_cutoff, color="#2563EB", linestyle="--", lw=1.0, label=f"-{args.shift_cutoff:.1f} basic->acidic shift")
    ax.set_xlabel("Predicted pKa Shift (delta_pKa vs. Model Solution)", fontsize=10.5, fontweight="bold")
    title_suffix = f"; {excluded_count} disulfide/non-titratable excluded" if excluded_count else ""
    ax.set_title(f"Top Ionizable Residue pKa Shifts (Assay pH = {args.target_ph:.1f}{title_suffix})", fontsize=11.0, fontweight="bold", pad=10)
    ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(args.shift_cutoff, args.target_ph, table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    shifted = sorted(
        [r for r in titratable_rows if r["catalytic_shift_flag"] == "SHIFTED"],
        key=lambda r: abs(float(r["delta_pka"])),
        reverse=True,
    )
    summary = {
        "target_ph": args.target_ph,
        "ionizable_residues_evaluated": len(titratable_rows),
        "disulfide_or_non_titratable_excluded": excluded_count,
        "shifted_catalytic_candidates_count": len(shifted),
        "top_shifted_residues": shifted[:12],
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
