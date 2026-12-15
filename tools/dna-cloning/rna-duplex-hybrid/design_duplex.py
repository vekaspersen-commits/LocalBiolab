"""Design and score siRNA / antisense oligonucleotides using ViennaRNA RNA.duplexfold."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import RNA

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _read_first_rna(path: Path) -> tuple[str, str]:
    hdr = "target_rna"
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if chunks:
                break
            hdr = s[1:].strip().split()[0] or hdr
        else:
            chunks.append(s.upper().replace("T", "U"))
    rna = re.sub(r"[^ACGU]", "", "".join(chunks))
    if len(rna) < 25:
        raise ValueError(f"Target RNA in {path} is too short ({len(rna)} nt).")
    return hdr, rna


def _revcomp_rna(seq: str) -> str:
    return seq.translate(str.maketrans("ACGU", "UGCA"))[::-1]


def _build_repro_script(seq_name: str, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the RNA Accessibility & Duplex Energy Plot."""

from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

pos, dg_net, scores, ranks = [], [], [], []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            ranks.append(int(p[col["rank"]]))
            pos.append(int(p[col["target_start_nt"]]))
            dg_net.append(float(p[col["dg_net_kcal_mol"]]))
            scores.append(float(p[col["design_score"]]))

order = sorted(range(len(pos)), key=lambda i: pos[i])
px = [pos[i] for i in order]
py = [dg_net[i] for i in order]
top_x = [pos[i] for i in range(len(pos)) if ranks[i] <= 5]
top_y = [dg_net[i] for i in range(len(pos)) if ranks[i] <= 5]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.2, 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#E2E8F0", linewidth=0.65, zorder=0)
ax.set_axisbelow(True)
ax.plot(px, py, color="#64748B", lw=1.2, alpha=0.85, label="Net duplex binding dG")
ax.scatter(top_x, top_y, color="#DC2626", s=44, zorder=4, label="Top 5 designed oligos")
ax.set_xlabel("Target Transcript Start Position (nt)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("Net Hybridization dG (kcal/mol)", fontsize=10.5, fontweight="bold")
ax.set_title("RNA Target Accessibility & Hybridization — " + {seq_name!r}, fontsize=11.5, fontweight="bold")
ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="RNA duplex & siRNA/ASO target designer.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--oligo-type", choices=["sirna_21nt", "aso_18nt", "custom"], default="sirna_21nt")
    parser.add_argument("--oligo-len", type=int, default=21)
    parser.add_argument("--min-gc", type=float, default=30.0)
    parser.add_argument("--max-gc", type=float, default=55.0)
    parser.add_argument("--top-n", type=int, default=25)
    parser.add_argument("--temp", type=float, default=37.0)
    args = parser.parse_args()

    RNA.cvar.temperature = float(args.temp)
    seq_name, rna = _read_first_rna(Path(args.input).resolve())
    olen = 21 if args.oligo_type == "sirna_21nt" else (18 if args.oligo_type == "aso_18nt" else args.oligo_len)
    if len(rna) < olen + 4:
        olen = max(12, len(rna) - 2)

    step = 1 if len(rna) <= 800 else max(1, (len(rna) - olen) // 400)
    cands: list[dict[str, object]] = []
    for s in range(0, len(rna) - olen + 1, step):
        target_site = rna[s : s + olen]
        antisense = _revcomp_rna(target_site)
        gc_pct = 100.0 * (target_site.count("G") + target_site.count("C")) / float(olen)
        ctx_s = max(0, s - 15)
        ctx_e = min(len(rna), s + olen + 15)
        _, mfe_local = RNA.fold(rna[ctx_s:ctx_e])
        dup = RNA.duplexfold(target_site, antisense)
        dg_duplex = float(dup.energy)
        # Approximate opening penalty from local context hairpin + net hybridization energy
        dg_net = dg_duplex - 0.35 * float(mfe_local)

        has_homopolymer = bool(re.search(r"(AAAA|UUUU|GGGG|CCCC)", target_site))
        in_gc = args.min_gc <= gc_pct <= args.max_gc
        # 5' antisense A/U favors RISC loading (lower stability at antisense 5' / sense 3')
        asym_bonus = (2.0 if antisense[0] in ("A", "U") else 0.0) + (1.2 if antisense[-1] in ("G", "C") else 0.0)
        gc_penalty = 0.0 if in_gc else 0.4 * min(abs(gc_pct - args.min_gc), abs(gc_pct - args.max_gc))
        poly_penalty = 3.0 if has_homopolymer else 0.0
        score = -dg_net + asym_bonus - gc_penalty - poly_penalty

        cands.append({
            "target_start_nt": s + 1,
            "target_end_nt": s + olen,
            "target_sense_5to3": target_site,
            "antisense_oligo_5to3": antisense,
            "gc_pct": round(gc_pct, 1),
            "dg_duplex_kcal_mol": round(dg_duplex, 2),
            "target_ctx_mfe_kcal": round(float(mfe_local), 2),
            "dg_net_kcal_mol": round(dg_net, 2),
            "homopolymer_flag": "YES" if has_homopolymer else "NO",
            "design_score": round(score, 2),
        })

    cands_by_score = sorted(cands, key=lambda r: float(r["design_score"]), reverse=True)
    for rank, row in enumerate(cands_by_score, start=1):
        row["rank"] = rank

    # Write top N ranked (or all up to max(top_n, 150) for profile plotting)
    export_rows = cands_by_score[: max(args.top_n, min(len(cands_by_score), 150))]
    cols = [
        "rank", "target_start_nt", "target_end_nt", "target_sense_5to3",
        "antisense_oligo_5to3", "gc_pct", "dg_duplex_kcal_mol",
        "target_ctx_mfe_kcal", "dg_net_kcal_mol", "homopolymer_flag", "design_score",
    ]
    lines = ["\t".join(cols)]
    for r in export_rows:
        lines.append("\t".join(str(r[c]) for c in cols))
    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    fasta_out = Path(args.fasta_out)
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    fasta_out.write_text(
        "".join(
            f">{seq_name}_{args.oligo_type}_rank{r['rank']}_nt{r['target_start_nt']} score={r['design_score']} dG_net={r['dg_net_kcal_mol']}\n{r['antisense_oligo_5to3']}\n"
            for r in cands_by_score[: args.top_n]
        ),
        encoding="utf-8",
    )

    cands_by_pos = sorted(cands, key=lambda r: int(r["target_start_nt"]))
    top5 = cands_by_score[:5]
    apply_publication_style(despine=True, grid_axis="y")
    fig, ax = plt.subplots(figsize=(9.2, 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)
    ax.plot(
        [int(r["target_start_nt"]) for r in cands_by_pos],
        [float(r["dg_net_kcal_mol"]) for r in cands_by_pos],
        color="#64748B",
        lw=1.2,
        alpha=0.85,
        label="Net duplex binding dG",
    )
    ax.scatter(
        [int(r["target_start_nt"]) for r in top5],
        [float(r["dg_net_kcal_mol"]) for r in top5],
        color="#DC2626",
        s=46,
        zorder=4,
        label="Top 5 designed oligos",
    )
    ax.set_xlabel("Target Transcript Start Position (nt)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Net Hybridization dG (kcal/mol)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"RNA Target Accessibility & Hybridization ({args.oligo_type}) — {seq_name}", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(seq_name, table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    summary = {
        "target_id": seq_name,
        "target_length_nt": len(rna),
        "oligo_type": args.oligo_type,
        "oligo_length_nt": olen,
        "windows_evaluated": len(cands),
        "best_candidate": cands_by_score[0] if cands_by_score else None,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
