"""Predict minimum free energy RNA secondary structures using ViennaRNA."""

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
from matplotlib.lines import Line2D
import RNA

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _parse_dot_bracket_pairs(ss: str) -> list[tuple[int, int]]:
    """Return 1-based (i, j) base-pair indices from a dot-bracket string."""
    stacks: dict[str, list[int]] = {"(": [], "[": [], "{": []}
    close_to_open = {")": "(", "]": "[", "}": "{"}
    pairs: list[tuple[int, int]] = []
    for idx, ch in enumerate(ss, start=1):
        if ch in stacks:
            stacks[ch].append(idx)
        elif ch in close_to_open:
            opener = stacks[close_to_open[ch]]
            if opener:
                pairs.append((opener.pop(), idx))
    return sorted(pairs)


def _sliding_paired_profile(ss: str) -> tuple[list[int], list[float], int]:
    """Compute sliding-window local % base-paired along the RNA transcript."""
    n = len(ss)
    if n == 0:
        return [], [], 1
    win = min(15, max(5, n // 10))
    half = win // 2
    flags = [1.0 if ch in "()[]{}" else 0.0 for ch in ss]
    xs = list(range(1, n + 1))
    ys: list[float] = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        ys.append(100.0 * sum(flags[lo:hi]) / max(1, hi - lo))
    return xs, ys, win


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
    parser = argparse.ArgumentParser(description="Fold RNA secondary structures with ViennaRNA.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--temp", type=float, default=37.0)
    parser.add_argument("--window-5prime", type=int, default=0)
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    records = _read_fasta(in_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {in_path}")

    RNA.cvar.temperature = float(args.temp)

    rows = []
    tsv_lines = ["sequence_id\tlength_nt\tmfe_kcal_mol\tmfe_per_nt\tpaired_fraction\tdot_bracket"]
    for seq_id, raw_seq in records:
        rna_seq = "".join(c for c in raw_seq.upper() if c.isalpha()).replace("T", "U")
        if args.window_5prime > 0:
            rna_seq = rna_seq[: args.window_5prime]
        if not rna_seq:
            continue
        fc = RNA.fold_compound(rna_seq)
        ss, mfe = fc.mfe()
        paired = (ss.count("(") + ss.count(")")) / max(1, len(rna_seq))
        mfe_per_nt = mfe / max(1, len(rna_seq))
        rows.append({
            "sequence_id": seq_id,
            "length_nt": len(rna_seq),
            "mfe_kcal_mol": round(float(mfe), 2),
            "mfe_per_nt": round(float(mfe_per_nt), 4),
            "paired_fraction": round(float(paired), 4),
            "dot_bracket": ss,
        })
        tsv_lines.append(
            f"{seq_id}\t{len(rna_seq)}\t{mfe:.2f}\t{mfe_per_nt:.4f}\t{paired:.4f}\t{ss}"
        )

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="x")
    plot_p = Path(args.plot_out).resolve()
    table_p = Path(args.table_out).resolve()

    if len(rows) == 1:
        r = rows[0]
        n_nt = int(r["length_nt"])
        ss = str(r["dot_bracket"])
        pairs = _parse_dot_bracket_pairs(ss)
        xs, prof, win = _sliding_paired_profile(ss)

        fig, (ax_arc, ax_prof) = plt.subplots(
            2,
            1,
            figsize=(9.8, 5.4),
            dpi=300,
            facecolor="#FFFFFF",
            sharex=True,
            gridspec_kw={"height_ratios": [1.55, 1.0], "hspace": 0.14},
        )
        apply_publication_style(despine=True, grid_axis="x", ax=ax_arc)
        apply_publication_style(despine=True, grid_axis="both", ax=ax_prof)

        ax_arc.axhline(0.0, color="#64748B", lw=1.6, zorder=2)
        max_span = max((j - i for i, j in pairs), default=max(10, n_nt // 4))
        for i, j in pairs:
            span = j - i
            col = "#0D9488" if span <= 20 else ("#2563EB" if span <= 60 else "#4F46E5")
            alpha = 0.65 if len(pairs) > 80 else 0.82
            arc = Arc(
                ((i + j) / 2.0, 0.0),
                width=float(span),
                height=float(span) * 0.88,
                angle=0.0,
                theta1=0.0,
                theta2=180.0,
                color=col,
                lw=0.85 if len(pairs) > 80 else 1.15,
                alpha=alpha,
                zorder=3,
            )
            ax_arc.add_patch(arc)

        max_h = max(4.0, float(max_span) * 0.44)
        ax_arc.set_ylim(-0.08 * max_h, max_h * 1.26)
        ax_arc.set_xlim(0.0, float(n_nt + 1))
        ax_arc.set_yticks([])
        ax_arc.spines["left"].set_visible(False)
        ax_arc.text(0.5, -0.055 * max_h, "5'", fontsize=9.0, fontweight="bold", color="#334155", ha="left")
        ax_arc.text(float(n_nt) + 0.5, -0.055 * max_h, "3'", fontsize=9.0, fontweight="bold", color="#334155", ha="right")
        ax_arc.set_ylabel("Base-Pair Arcs", fontsize=10.0, fontweight="bold", labelpad=8)
        if pairs:
            handles = [
                Line2D([0], [0], color="#0D9488", lw=1.6, label="Local hairpin (<= 20 nt)"),
                Line2D([0], [0], color="#2563EB", lw=1.6, label="Medium stem (21-60 nt)"),
                Line2D([0], [0], color="#4F46E5", lw=1.6, label="Long-range (> 60 nt)"),
            ]
            ax_arc.legend(
                handles=handles,
                loc="upper right",
                frameon=True,
                facecolor="#FFFFFF",
                edgecolor="#CBD5E1",
                fontsize=8.2,
                ncol=3,
            )
        else:
            ax_arc.text(
                0.5,
                0.5,
                "No base pairs formed (MFE = 0.0 kcal/mol)",
                transform=ax_arc.transAxes,
                ha="center",
                va="center",
                fontsize=10.0,
                color="#64748B",
            )

        mean_paired = float(r["paired_fraction"]) * 100.0
        ax_prof.plot(xs, prof, color="#0D9488", lw=1.4, zorder=4, label=f"{win}-nt sliding paired %")
        ax_prof.fill_between(xs, 0.0, prof, color="#0D9488", alpha=0.16, zorder=2)
        ax_prof.axhline(mean_paired, color="#475569", ls="--", lw=1.0, zorder=3, label=f"Mean ({mean_paired:.1f}%)")
        ax_prof.set_ylim(0.0, 108.0)
        ax_prof.set_ylabel("Local Paired (%)", fontsize=10.0, fontweight="bold")
        ax_prof.set_xlabel("Nucleotide Position (nt)", fontsize=10.5, fontweight="bold")
        ax_prof.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2, ncol=2)

        fig.suptitle(
            f"ViennaRNA MFE Structure: {r['sequence_id']} ({n_nt} nt, {args.temp:.1f} C)",
            fontsize=12.0,
            fontweight="bold",
            y=0.985,
            color="#0F172A",
        )
        ax_arc.set_title(
            f"MFE = {r['mfe_kcal_mol']:.2f} kcal/mol  |  {r['mfe_per_nt']:.3f} kcal/mol/nt  |  {mean_paired:.1f}% paired  |  {len(pairs)} base pairs",
            fontsize=9.3,
            color="#334155",
            pad=6,
        )
    else:
        labels = [r["sequence_id"][:22] for r in rows[:20]]
        mfes = [r["mfe_kcal_mol"] for r in rows[:20]]
        fig_h = max(3.6, 0.48 * len(labels) + 1.8)
        fig, ax = plt.subplots(figsize=(9.0, fig_h), dpi=300, facecolor="#FFFFFF")
        apply_publication_style(despine=True, grid_axis="x", ax=ax)
        colors = ["#DC2626" if m < -25.0 else "#0D9488" for m in mfes]
        bars = ax.barh(labels, mfes, height=0.48, color=colors, edgecolor="#111827", lw=0.6, zorder=3)
        ax.invert_yaxis()
        ax.axvline(0.0, color="#334155", lw=1.0, zorder=4)
        min_mfe = min(mfes, default=-10.0)
        if min_mfe <= -25.0:
            ax.axvline(-25.0, color="#DC2626", ls="--", lw=1.0, zorder=2, label="Strong hairpin threshold (-25 kcal/mol)")
            ax.legend(loc="lower left", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2)
        pad = max(1.5, abs(min_mfe) * 0.14)
        ax.set_xlim(min(-5.0, min_mfe - pad), max(1.0, abs(min_mfe) * 0.04))
        for bar, m_val in zip(bars, mfes):
            ax.text(m_val - pad * 0.08, bar.get_y() + bar.get_height() / 2.0, f"{m_val:.1f}", va="center", ha="right", fontsize=8.6, color="#0F172A")
        ax.set_xlabel("Minimum Free Energy (kcal/mol; more negative = stronger hairpins)", fontsize=10.5, fontweight="bold")
        ax.set_title(f"ViennaRNA Folding MFE Comparison ({len(labels)} sequences, {args.temp:.1f} C)", fontsize=12.0, fontweight="bold", pad=10)

    rna_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the ViennaRNA Secondary Structure & MFE Plot."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / {table_p.name!r}).open("r", encoding="utf-8"), delimiter="\\t"))[:20]

def parse_pairs(ss):
    stacks = {{"(": [], "[": [], "{{": []}}
    close_map = {{")": "(", "]": "[", "}}": "{{"}}
    out = []
    for idx, ch in enumerate(ss, start=1):
        if ch in stacks: stacks[ch].append(idx)
        elif ch in close_map and stacks[close_map[ch]]: out.append((stacks[close_map[ch]].pop(), idx))
    return sorted(out)

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
if len(rows) == 1:
    r = rows[0]; n_nt = int(r["length_nt"]); ss = r["dot_bracket"]; pairs = parse_pairs(ss)
    win = min(15, max(5, n_nt // 10)); half = win // 2
    flags = [1.0 if ch in "()[]{{}}" else 0.0 for ch in ss]
    xs = list(range(1, n_nt + 1))
    prof = [100.0 * sum(flags[max(0, i - half):min(n_nt, i + half + 1)]) / max(1, min(n_nt, i + half + 1) - max(0, i - half)) for i in range(n_nt)]
    fig, (ax_arc, ax_prof) = plt.subplots(2, 1, figsize=(9.8, 5.4), dpi=300, facecolor="#FFFFFF", sharex=True, gridspec_kw={{"height_ratios": [1.55, 1.0], "hspace": 0.14}})
    ax_arc.spines["top"].set_visible(False); ax_arc.spines["right"].set_visible(False); ax_arc.spines["left"].set_visible(False)
    ax_arc.axhline(0.0, color="#64748B", lw=1.6)
    max_span = max((j - i for i, j in pairs), default=max(10, n_nt // 4))
    for i, j in pairs:
        span = j - i
        col = "#0D9488" if span <= 20 else ("#2563EB" if span <= 60 else "#4F46E5")
        ax_arc.add_patch(Arc(((i + j) / 2.0, 0.0), float(span), float(span) * 0.88, theta1=0.0, theta2=180.0, color=col, lw=1.0, alpha=0.75))
    max_h = max(4.0, float(max_span) * 0.44)
    ax_arc.set_ylim(-0.08 * max_h, max_h * 1.26); ax_arc.set_xlim(0.0, float(n_nt + 1)); ax_arc.set_yticks([])
    ax_prof.spines["top"].set_visible(False); ax_prof.spines["right"].set_visible(False)
    ax_prof.plot(xs, prof, color="#0D9488", lw=1.4); ax_prof.fill_between(xs, 0.0, prof, color="#0D9488", alpha=0.16)
    ax_prof.set_ylim(0.0, 108.0); ax_prof.set_ylabel("Local Paired (%)", fontweight="bold"); ax_prof.set_xlabel("Nucleotide Position (nt)", fontweight="bold")
    fig.suptitle(f"ViennaRNA MFE Structure: {{r['sequence_id']}} ({{n_nt}} nt, {args.temp:.1f} C)", fontsize=12.0, fontweight="bold", y=0.985)
else:
    labels = [r["sequence_id"][:22] for r in rows]; mfes = [float(r["mfe_kcal_mol"]) for r in rows]
    fig, ax = plt.subplots(figsize=(9.0, max(3.6, 0.48 * len(labels) + 1.8)), dpi=300, facecolor="#FFFFFF")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="x", color="#E2E8F0", lw=0.65)
    ax.barh(labels, mfes, height=0.48, color=["#DC2626" if m < -25.0 else "#0D9488" for m in mfes], edgecolor="#111827", lw=0.6)
    ax.invert_yaxis(); ax.set_xlabel("Minimum Free Energy (kcal/mol)", fontweight="bold")
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=rna_script, close=True)

    summary = {
        "temperature_c": args.temp,
        "window_5prime_nt": args.window_5prime,
        "sequences_folded": len(rows),
        "most_stable_hairpin": min(rows, key=lambda r: r["mfe_kcal_mol"]) if rows else None,
        "results": rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
