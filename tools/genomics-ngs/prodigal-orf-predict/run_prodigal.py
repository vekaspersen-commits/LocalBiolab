"""Run Prodigal prokaryotic gene prediction and generate ORF QC table + publication plot."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _parse_bool(val: str) -> bool:
    return str(val).strip().lower() in ("1", "true", "yes", "on")


def _build_repro_script(mode: str, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Prodigal ORF Length & GC% Plot."""

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

lengths, gcs = [], []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            lengths.append(int(p[col["length_aa"]]))
            gcs.append(float(p[col["gc_pct"]]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.4), dpi=300, facecolor="#FFFFFF")
for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.65, zorder=0)
    ax.set_axisbelow(True)

if lengths:
    ax1.hist(lengths, bins=min(20, max(5, len(lengths) // 2 + 2)), color="#82CBEB", edgecolor="#111827", linewidth=0.8)
    ax1.axvline(float(np.mean(lengths)), color="#DC2626", linestyle="--", lw=1.3, label=f"Mean: {{np.mean(lengths):.0f}} aa")
    ax1.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
ax1.set_xlabel("Predicted Protein Length (aa)", fontsize=10.5, fontweight="bold")
ax1.set_ylabel("ORF Count", fontsize=10.5, fontweight="bold")
ax1.set_title("ORF Length Distribution", fontsize=11.0, fontweight="bold")

if lengths:
    ax2.scatter(lengths, gcs, s=26, color="#2563EB", alpha=0.8, edgecolors="#0F172A", linewidth=0.4)
ax2.set_xlabel("Predicted Protein Length (aa)", fontsize=10.5, fontweight="bold")
ax2.set_ylabel("Coding GC (%)", fontsize=10.5, fontweight="bold")
ax2.set_title("ORF GC% vs. Length (" + {mode!r} + ")", fontsize=11.0, fontweight="bold")

fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Prodigal ORF prediction.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--proteins-out", required=True)
    parser.add_argument("--genes-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--mode", choices=["single", "meta"], default="meta")
    parser.add_argument("--table", type=int, default=11)
    parser.add_argument("--closed-ends", default="false")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    prot_out = Path(args.proteins_out)
    genes_out = Path(args.genes_out)
    table_out = Path(args.table_out)
    plot_out = Path(args.plot_out)
    prot_out.parent.mkdir(parents=True, exist_ok=True)
    genes_out.parent.mkdir(parents=True, exist_ok=True)
    table_out.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        gff_path = Path(tmp) / "prodigal.gff"
        cmd = [
            "prodigal",
            "-i", str(in_path),
            "-a", str(prot_out),
            "-d", str(genes_out),
            "-f", "gff",
            "-o", str(gff_path),
            "-p", args.mode,
            "-g", str(args.table),
            "-q",
        ]
        if _parse_bool(args.closed_ends):
            cmd.append("-c")
        subprocess.run(cmd, check=True)

        rows: list[dict[str, object]] = []
        for line in gff_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            contig, _, _, start_s, end_s, score_s, strand, _, attrs = parts
            attr_map: dict[str, str] = {}
            for kv in attrs.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attr_map[k] = v
            s_bp, e_bp = int(start_s), int(end_s)
            aa_len = max(1, (e_bp - s_bp + 1) // 3 - 1)
            rows.append({
                "orf_id": attr_map.get("ID", f"orf_{len(rows)+1}"),
                "contig": contig,
                "start_bp": s_bp,
                "end_bp": e_bp,
                "strand": strand,
                "length_aa": aa_len,
                "score": score_s,
                "start_type": attr_map.get("start_type", "ATG"),
                "rbs_motif": attr_map.get("rbs_motif", "None"),
                "gc_pct": attr_map.get("gc_cont", "0.5"),
            })

    # Convert fractional gc_cont from Prodigal GFF to %
    for r in rows:
        try:
            v = float(r["gc_pct"])
            r["gc_pct"] = f"{(v * 100.0 if v <= 1.0 else v):.1f}"
        except ValueError:
            r["gc_pct"] = "50.0"

    cols = ["orf_id", "contig", "start_bp", "end_bp", "strand", "length_aa", "score", "start_type", "rbs_motif", "gc_pct"]
    tsv_lines = ["\t".join(cols)]
    for r in rows:
        tsv_lines.append("\t".join(str(r[c]) for c in cols))
    table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="y")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax1)
    apply_publication_style(despine=True, grid_axis="both", ax=ax2)

    lengths = [int(r["length_aa"]) for r in rows]
    gcs = [float(r["gc_pct"]) for r in rows]
    if lengths:
        ax1.hist(lengths, bins=min(20, max(5, len(lengths) // 2 + 2)), color="#82CBEB", edgecolor="#111827", linewidth=0.8)
        ax1.axvline(float(np.mean(lengths)), color="#DC2626", linestyle="--", lw=1.3, label=f"Mean: {np.mean(lengths):.0f} aa")
        ax1.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
        ax2.scatter(lengths, gcs, s=26, color="#2563EB", alpha=0.8, edgecolors="#0F172A", linewidth=0.4)
    ax1.set_xlabel("Predicted Protein Length (aa)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("ORF Count", fontsize=10.5, fontweight="bold")
    ax1.set_title(f"Predicted ORF Length Distribution (n={len(rows)})", fontsize=11.0, fontweight="bold")
    ax2.set_xlabel("Predicted Protein Length (aa)", fontsize=10.5, fontweight="bold")
    ax2.set_ylabel("Coding GC (%)", fontsize=10.5, fontweight="bold")
    ax2.set_title(f"ORF GC% vs. Length ({args.mode} mode)", fontsize=11.0, fontweight="bold")

    fig.tight_layout()
    repro = _build_repro_script(args.mode, table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    summary = {
        "mode": args.mode,
        "translation_table": args.table,
        "predicted_orf_count": len(rows),
        "mean_length_aa": round(float(np.mean(lengths)), 1) if lengths else 0.0,
        "mean_gc_pct": round(float(np.mean(gcs)), 1) if gcs else 0.0,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
