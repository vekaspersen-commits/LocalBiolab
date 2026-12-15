"""Calculate bacterial RBS translation initiation rates using OSTIR."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ostir import run_ostir

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(chunks)))
            hdr = s[1:].strip().split()[0] or f"seq_{len(records) + 1}"
            chunks = []
        elif hdr is not None:
            chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks)))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description="Run OSTIR RBS translation initiation rate prediction.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--asd", default="ACCTCCTTA")
    parser.add_argument("--end-pos", type=int, default=120)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    records = _read_fasta(Path(args.input).resolve())
    if not records:
        raise ValueError("No FASTA DNA sequences found.")

    all_hits: list[dict] = []
    tsv_lines = [
        "sequence_id\tstart_position\tstart_codon\texpression\tdG_total\tdG_mRNA_rRNA\tdG_spacing\tdG_standby\tdG_start\tdG_mRNA"
    ]
    for seq_id, raw_seq in records:
        dna = "".join(c for c in raw_seq.upper() if c in "ATGCNU").replace("U", "T")
        if len(dna) < 10:
            continue
        end_pos = min(len(dna), max(10, args.end_pos))
        res = run_ostir(dna, start=1, end=end_pos, aSD=args.asd.strip().upper(), threads=max(1, args.threads))
        for hit in res:
            entry = {
                "sequence_id": seq_id,
                "start_position": hit.get("start_position"),
                "start_codon": hit.get("start_codon"),
                "expression": round(float(hit.get("expression", 0.0)), 2),
                "dG_total": round(float(hit.get("dG_total", 0.0)), 3),
                "dG_mRNA_rRNA": round(float(hit.get("dG_mRNA_rRNA", 0.0)), 3),
                "dG_spacing": round(float(hit.get("dG_spacing", 0.0)), 3),
                "dG_standby": round(float(hit.get("dG_standby", 0.0)), 3),
                "dG_start": round(float(hit.get("dG_start", 0.0)), 3),
                "dG_mRNA": round(float(hit.get("dG_mRNA", 0.0)), 3),
            }
            all_hits.append(entry)
            tsv_lines.append(
                f"{entry['sequence_id']}\t{entry['start_position']}\t{entry['start_codon']}\t"
                f"{entry['expression']:.2f}\t{entry['dG_total']:.3f}\t{entry['dG_mRNA_rRNA']:.3f}\t"
                f"{entry['dG_spacing']:.3f}\t{entry['dG_standby']:.3f}\t{entry['dG_start']:.3f}\t{entry['dG_mRNA']:.3f}"
            )

    all_hits.sort(key=lambda h: h["expression"], reverse=True)
    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(9.2, max(4.4, 0.42 * len(all_hits[:15]) + 1.6)), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)
    top = all_hits[:15]
    if top:
        def _clean_sid(s: str) -> str:
            base = str(s).split("_orf")[0]
            return base if len(base) <= 18 else base[:17] + "…"
        lbls = [f"{_clean_sid(h['sequence_id'])} @{h['start_position']} ({h['start_codon']})" for h in top]
        vals = [float(h["expression"]) for h in top]
        pos_vals = [v for v in vals if v > 0]
        xmin = min(0.01, (min(pos_vals) * 0.25) if pos_vals else 0.01)
        xmax = max(max(vals, default=1.0) * 2.5, 1.0)
        y_pos = list(range(len(top)))
        plotted = [max(v, xmin * 1.35) - xmin for v in vals]
        ax.barh(y_pos, plotted, left=xmin, height=0.62, color="#2563EB", edgecolor="#111827", lw=0.6, zorder=3)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(lbls, fontsize=9.0)
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.set_xlim(xmin, xmax)
        for yi, v in zip(y_pos, vals):
            tip = max(v, xmin * 1.35)
            ax.text(tip * 1.15, yi, f"{v:.2f}", va="center", ha="left", fontsize=8.5, color="#1E293B")
        ax.set_xlabel("Predicted Translation Initiation Rate (au, log scale)", fontsize=10.5, fontweight="bold")
    else:
        ax.text(0.5, 0.5, "No start codons found in window", ha="center", va="center")
    ax.set_title("OSTIR Predicted RBS Expression", fontsize=12.0, fontweight="bold", pad=10)

    plot_p = Path(args.plot_out).resolve()
    table_p = Path(args.table_out).resolve()
    ostir_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the OSTIR Predicted RBS Expression Plot."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / {table_p.name!r}).open("r", encoding="utf-8"), delimiter="\\t"))[:15]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.2, max(4.4, 0.42 * len(rows) + 1.6)), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.grid(axis="x", color="#E2E8F0", lw=0.65, zorder=0)
if rows:
    def _clean_sid(s: str) -> str:
        base = str(s).split("_orf")[0]
        return base if len(base) <= 18 else base[:17] + "…"
    lbls = [f"{{_clean_sid(r['sequence_id'])}} @{{r['start_position']}} ({{r['start_codon']}})" for r in rows]
    vals = [float(r["expression"]) for r in rows]
    pos_vals = [v for v in vals if v > 0]
    xmin = min(0.01, (min(pos_vals) * 0.25) if pos_vals else 0.01)
    xmax = max(max(vals, default=1.0) * 2.5, 1.0)
    y_pos = list(range(len(rows)))
    plotted = [max(v, xmin * 1.35) - xmin for v in vals]
    ax.barh(y_pos, plotted, left=xmin, height=0.62, color="#2563EB", edgecolor="#111827", lw=0.6, zorder=3)
    ax.set_yticks(y_pos); ax.set_yticklabels(lbls, fontsize=9.0)
    ax.invert_yaxis(); ax.set_xscale("log"); ax.set_xlim(xmin, xmax)
    for yi, v in zip(y_pos, vals):
        ax.text(max(v, xmin * 1.35) * 1.15, yi, f"{{v:.2f}}", va="center", ha="left", fontsize=8.5, color="#1E293B")
    ax.set_xlabel("Predicted Translation Initiation Rate (au, log scale)", fontsize=10.5, fontweight="bold")
else:
    ax.text(0.5, 0.5, "No start codons found in window", ha="center", va="center")
ax.set_title("OSTIR Predicted RBS Expression", fontsize=12.0, fontweight="bold")
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=ostir_script, close=True)

    summary = {
        "asd_sequence": args.asd.strip().upper(),
        "total_start_sites": len(all_hits),
        "top_site": all_hits[0] if all_hits else None,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
