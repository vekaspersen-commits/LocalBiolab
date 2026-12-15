"""Run ViennaRNA RNAalifold consensus folding on an RNA/DNA MSA and render an arc diagram."""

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
from matplotlib.patches import Arc
import RNA

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_CANONICAL = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}


def _read_msa_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(chunks).upper().replace("T", "U")))
            hdr = s[1:].strip().split()[0] or f"seq_{len(records)+1}"
            chunks = []
        elif hdr is not None:
            chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks).upper().replace("T", "U")))
    if len(records) < 2:
        raise ValueError("RNAalifold requires at least 2 aligned sequences in the input MSA.")
    widths = {len(seq) for _, seq in records}
    if len(widths) != 1:
        raise ValueError(f"Input MSA sequences must share equal aligned length (found lengths {sorted(widths)}).")
    return records


def _extract_pairs(dot_bracket: str) -> list[tuple[int, int]]:
    stack: list[int] = []
    pairs: list[tuple[int, int]] = []
    for idx, ch in enumerate(dot_bracket, start=1):
        if ch == "(":
            stack.append(idx)
        elif ch == ")" and stack:
            i = stack.pop()
            pairs.append((i, idx))
    pairs.sort()
    return pairs


def _build_repro_script(aln_len: int, mfe: float, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the RNAalifold Consensus Base-Pair Arc Diagram."""

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Arc

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

pairs = []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            pairs.append((int(p[col["pos_i"]]), int(p[col["pos_j"]]), float(p[col["pair_probability"]]), int(p[col["compensatory_pair_types"]])))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.4, 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.set_yticks([])
ax.axhline(0.0, color="#334155", lw=1.4, zorder=1)
max_span = 1.0
for i, j, prob, cov in pairs:
    span = j - i
    max_span = max(max_span, float(span))
    col_arc = "#16A34A" if cov >= 2 else ("#2563EB" if prob >= 0.5 else "#64748B")
    ax.add_patch(Arc(((i + j) * 0.5, 0.0), span, span * 0.9, theta1=0.0, theta2=180.0, color=col_arc, lw=1.4, alpha=0.88))

ax.set_xlim(0, {aln_len} + 1)
ax.set_ylim(-0.08 * max_span, 0.55 * max_span + 1.0)
ax.set_xlabel("Alignment Column", fontsize=10.5, fontweight="bold")
ax.set_title(f"RNAalifold Consensus Structure Arc Diagram (MFE = {mfe:.2f} kcal/mol)", fontsize=11.5, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="RNAalifold consensus structure predictor.")
    parser.add_argument("--msa", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--sto-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--temp", type=float, default=37.0)
    parser.add_argument("--ribosum", default="true")
    parser.add_argument("--cv-fact", type=float, default=1.0)
    args = parser.parse_args()

    records = _read_msa_fasta(Path(args.msa).resolve())
    seqs = [seq for _, seq in records]
    aln_len = len(seqs[0])

    md = RNA.md()
    md.temperature = float(args.temp)
    md.ribo = 1 if str(args.ribosum).strip().lower() in ("1", "true", "yes", "on") else 0
    md.cv_fact = float(args.cv_fact)

    fc = RNA.fold_compound(seqs, md)
    ss_cons, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, _ = fc.pf()
    bpp = fc.bpp()

    pairs = _extract_pairs(ss_cons)
    rows: list[dict[str, object]] = []
    for i, j in pairs:
        bp_prob = float(bpp[i][j]) if i < len(bpp) and j < len(bpp[i]) else 0.0
        col_pairs = [
            (s[i - 1], s[j - 1])
            for s in seqs
            if (s[i - 1], s[j - 1]) in _CANONICAL
        ]
        distinct_canon = len(set(col_pairs))
        support_pct = 100.0 * len(col_pairs) / float(len(seqs))
        rows.append({
            "pos_i": i,
            "pos_j": j,
            "pair_span_nt": j - i,
            "pair_probability": round(bp_prob, 4),
            "canonical_support_pct": round(support_pct, 1),
            "compensatory_pair_types": distinct_canon,
            "covariation_class": "Compensatory" if distinct_canon >= 2 else "Conserved",
        })

    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["pos_i", "pos_j", "pair_span_nt", "pair_probability", "canonical_support_pct", "compensatory_pair_types", "covariation_class"]
    lines = ["\t".join(cols)]
    for r in rows:
        lines.append("\t".join(str(r[c]) for c in cols))
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Export Stockholm alignment with #=GC SS_cons
    sto_lines = ["# STOCKHOLM 1.0", f"#=GF CC Consensus MFE = {float(mfe):.2f} kcal/mol"]
    pad = max(len(h) for h, _ in records) + 2
    for hdr, seq in records:
        sto_lines.append(f"{hdr:<{pad}}{seq}")
    sto_lines.append(f"{'#=GC SS_cons':<{pad}}{ss_cons}")
    sto_lines.append("//")
    sto_out = Path(args.sto_out)
    sto_out.parent.mkdir(parents=True, exist_ok=True)
    sto_out.write_text("\n".join(sto_lines) + "\n", encoding="utf-8")

    # Render Arc Diagram
    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(9.4, 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.axhline(0.0, color="#334155", lw=1.4, zorder=1)
    max_span = 1.0
    for r in rows:
        i, j = int(r["pos_i"]), int(r["pos_j"])
        span = float(j - i)
        max_span = max(max_span, span)
        cov = int(r["compensatory_pair_types"])
        prob = float(r["pair_probability"])
        col_arc = "#16A34A" if cov >= 2 else ("#2563EB" if prob >= 0.5 else "#64748B")
        ax.add_patch(Arc(((i + j) * 0.5, 0.0), span, span * 0.9, theta1=0.0, theta2=180.0, color=col_arc, lw=1.5, alpha=0.88))

    ax.plot([], [], color="#16A34A", lw=1.8, label="Compensatory base pair (>=2 pair types)")
    ax.plot([], [], color="#2563EB", lw=1.8, label="High-probability helix (P >= 0.5)")
    ax.plot([], [], color="#64748B", lw=1.5, label="Lower-probability pair")
    ax.set_xlim(0, aln_len + 1)
    ax.set_ylim(-0.08 * max_span, 0.55 * max_span + 1.0)
    ax.set_xlabel("Alignment Column", fontsize=10.5, fontweight="bold")
    ax.set_title(f"RNAalifold Consensus Structure Arc Diagram (MFE = {float(mfe):.2f} kcal/mol)", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(aln_len, float(mfe), table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    summary = {
        "sequence_count": len(records),
        "alignment_length_nt": aln_len,
        "consensus_mfe_kcal_mol": round(float(mfe), 2),
        "base_pairs_count": len(rows),
        "compensatory_pairs_count": sum(1 for r in rows if int(r["compensatory_pair_types"]) >= 2),
        "consensus_dot_bracket": ss_cons,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
