"""Per-residue sequence-weighted Shannon entropy conservation scorer and PNG plotter."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_IDX = {aa: idx for idx, aa in enumerate(_AA_ORDER)}
_GAP_IDX = 20
_LOG2_20 = math.log2(20.0)


def _parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, "".join(chunks)))
            cur_id = s[1:].strip().split()[0] if s[1:].strip() else f"seq_{len(records) + 1}"
            chunks = []
        elif cur_id is not None:
            chunks.append(s)
    if cur_id is not None:
        records.append((cur_id, "".join(chunks)))
    return records


def _encode_msa(records: list[tuple[str, str]]) -> np.ndarray:
    num_seqs = len(records)
    width = max(len(seq) for _, seq in records)
    mat = np.full((num_seqs, width), _GAP_IDX, dtype=np.int16)
    for r, (_, seq) in enumerate(records):
        for c, ch in enumerate(seq.upper()):
            mat[r, c] = _AA_TO_IDX.get(ch, _GAP_IDX)
    return mat


def _compute_sequence_weights(mat: np.ndarray, threshold: float) -> tuple[np.ndarray, float]:
    n_seqs, n_cols = mat.shape
    if n_seqs <= 1 or n_cols == 0 or threshold >= 1.0:
        weights = np.ones(n_seqs, dtype=np.float64)
        return weights, float(n_seqs)

    cutoff = threshold * n_cols
    ref_mat = mat if n_seqs <= 2500 else mat[:2500]
    weights = np.empty(n_seqs, dtype=np.float64)
    chunk = 256
    for start in range(0, n_seqs, chunk):
        block = mat[start : start + chunk]
        matches = (block[:, None, :] == ref_mat[None, :, :]).sum(axis=2)
        neighbors = np.maximum(1, (matches >= cutoff).sum(axis=1))
        if n_seqs > 2500:
            neighbors = np.maximum(1.0, neighbors * (n_seqs / 2500.0))
        weights[start : start + chunk] = 1.0 / neighbors
    return weights, float(weights.sum())


def _classify(gap_frac: float, cons: float, conserved_cutoff: float, max_gap: float) -> str:
    if gap_frac > max_gap:
        return "Gappy"
    if cons >= conserved_cutoff:
        return "Highly Conserved"
    if cons >= 0.45:
        return "Moderately Conserved"
    return "Variable"


def _render_entropy_plot(
    plot_out: Path,
    positions: np.ndarray,
    entropies: np.ndarray,
    cons_scores: np.ndarray,
    gap_fracs: np.ndarray,
    ref_aas: list[str],
    conserved_cutoff: float,
    n_seqs: int,
    m_eff: float,
) -> None:
    """Render a 300-DPI publication-style two-panel conservation & Shannon entropy figure."""
    from matplotlib.patches import Patch

    plt.rcParams.update(
        {
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.linewidth": 0.9,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
        }
    )
    fig, (ax1, ax2) = plt.subplots(
        2,
        1,
        figsize=(11.0, 6.4),
        sharex=True,
        dpi=300,
        facecolor="#FFFFFF",
        gridspec_kw={"height_ratios": [1.05, 1.0], "hspace": 0.14},
    )
    for ax in (ax1, ax2):
        ax.set_facecolor("#FFFFFF")
        ax.tick_params(colors="#1E293B", labelsize=9, direction="out", length=4)
        ax.minorticks_on()
        ax.tick_params(which="minor", length=2, color="#64748B")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#334155")
        ax.spines["bottom"].set_color("#334155")
        ax.grid(axis="y", color="#E2E8F0", linestyle="-", linewidth=0.6, alpha=0.85, zorder=0)

    # Top panel: thin crisp bars for Shannon entropy (bits)
    is_conserved = (cons_scores >= conserved_cutoff) & (gap_fracs <= 0.5)
    is_gappy = gap_fracs > 0.5
    bar_colors = np.where(is_conserved, "#059669", np.where(is_gappy, "#94A3B8", "#2563EB"))
    bar_w = 0.44 if len(positions) <= 220 else 0.36
    ax1.bar(
        positions,
        entropies,
        width=bar_w,
        color=bar_colors,
        edgecolor="none",
        alpha=0.92,
        zorder=3,
    )
    ax1.set_ylabel("Shannon Entropy (bits)", color="#0F172A", fontsize=10.5, fontweight="bold")
    ax1.set_ylim(0.0, _LOG2_20 * 1.12)
    ax1.set_title(
        f"Per-Residue Shannon Entropy & Sequence Conservation ({n_seqs} seqs, M_eff = {m_eff:.1f})",
        color="#0F172A",
        fontsize=12.0,
        fontweight="bold",
        pad=12,
    )
    ax1.legend(
        handles=[
            Patch(facecolor="#059669", label=f"Highly conserved (≥ {conserved_cutoff:.2f})"),
            Patch(facecolor="#2563EB", label="Variable / moderate"),
            Patch(facecolor="#94A3B8", label="High gap (> 50%)"),
        ],
        loc="upper right",
        ncol=3,
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#CBD5E1",
        fontsize=8.2,
    )

    # Bottom panel: Conservation score (0..1), cutoff line, gap overlay, staggered annotations
    ax2.plot(positions, cons_scores, color="#059669", linewidth=1.35, label="Conservation score", zorder=4)
    ax2.fill_between(positions, 0.0, cons_scores, color="#10B981", alpha=0.14, zorder=2)
    ax2.plot(
        positions,
        gap_fracs,
        color="#D97706",
        linewidth=1.0,
        alpha=0.85,
        linestyle=":",
        label="Gap fraction",
        zorder=3,
    )
    ax2.axhline(
        conserved_cutoff,
        color="#DC2626",
        linewidth=1.05,
        linestyle="--",
        alpha=0.85,
        label=f"Conserved cutoff ({conserved_cutoff:.2f})",
        zorder=3,
    )

    # Annotate top separated conserved peaks cleanly
    top_candidates = [idx for idx in np.argsort(cons_scores)[::-1] if is_conserved[idx]]
    placed_x: list[int] = []
    min_dx = max(4, len(positions) // 24)
    for idx in top_candidates:
        pos_val = int(positions[idx])
        if any(abs(pos_val - px) < min_dx for px in placed_x):
            continue
        placed_x.append(pos_val)
        y_off = 6 if len(placed_x) % 2 == 1 else 13
        ax2.scatter([pos_val], [cons_scores[idx]], color="#059669", edgecolor="#FFFFFF", s=28, linewidth=0.7, zorder=6)
        ax2.annotate(
            f"{ref_aas[idx]}{pos_val}",
            (pos_val, cons_scores[idx]),
            textcoords="offset points",
            xytext=(0, y_off),
            ha="center",
            fontsize=7.6,
            fontweight="bold",
            color="#0F172A",
            arrowprops={"arrowstyle": "-", "color": "#94A3B8", "lw": 0.6},
        )
        if len(placed_x) >= 10:
            break

    ax2.set_ylabel("Conservation / Gap Score", color="#0F172A", fontsize=10.5, fontweight="bold")
    ax2.set_xlabel("Alignment / Reference Position", color="#0F172A", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(0.0, 1.12)
    if len(positions) > 0:
        ax2.set_xlim(max(0.2, positions[0] - 0.8), positions[-1] + 0.8)
    ax2.legend(
        loc="upper right",
        ncol=3,
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#CBD5E1",
        fontsize=8.2,
    )

    plot_out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(plot_out, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
    plt.close(fig)


def analyze_entropy(
    alignment_path: Path,
    table_out: Path,
    plot_out: Path,
    summary_out: Path,
    reweight_threshold: float = 0.8,
    conserved_cutoff: float = 0.72,
    max_gap: float = 0.5,
) -> dict[str, Any]:
    """Compute sequence-weighted Shannon entropy & conservation per column and write TSV/PNG/JSON."""
    records = _parse_fasta(alignment_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {alignment_path}.")

    mat = _encode_msa(records)
    n_seqs, n_cols = mat.shape
    weights, m_eff = _compute_sequence_weights(mat, reweight_threshold)

    entropies = np.zeros(n_cols, dtype=np.float64)
    gap_fracs = np.zeros(n_cols, dtype=np.float64)
    cons_scores = np.zeros(n_cols, dtype=np.float64)
    ref_aas: list[str] = []
    consensus_aas: list[str] = []
    ref_seq_raw = records[0][1]

    for col in range(n_cols):
        col_states = mat[:, col]
        g_w = float(weights[col_states == _GAP_IDX].sum()) / m_eff
        gap_fracs[col] = g_w
        non_gap_mask = col_states < 20
        aa_counts = np.bincount(col_states[non_gap_mask], weights=weights[non_gap_mask], minlength=20)
        total_ng = float(aa_counts.sum())
        if total_ng <= 1e-12:
            h_bits = _LOG2_20
            cons_aa = "-"
        else:
            probs = aa_counts[aa_counts > 0] / total_ng
            h_bits = float(-np.sum(probs * np.log2(probs)))
            cons_aa = _AA_ORDER[int(np.argmax(aa_counts))]
        entropies[col] = max(0.0, h_bits)
        cons_scores[col] = max(0.0, min(1.0, (1.0 - g_w) * (1.0 - h_bits / _LOG2_20)))
        ref_aas.append(ref_seq_raw[col].upper() if col < len(ref_seq_raw) else "-")
        consensus_aas.append(cons_aa)

    table_out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification"]
    ranked: list[dict[str, Any]] = []
    for col in range(n_cols):
        cls = _classify(float(gap_fracs[col]), float(cons_scores[col]), conserved_cutoff, max_gap)
        lines.append(
            f"{col + 1}\t{ref_aas[col]}\t{consensus_aas[col]}\t"
            f"{gap_fracs[col]:.4f}\t{entropies[col]:.4f}\t{cons_scores[col]:.4f}\t{cls}"
        )
        ranked.append(
            {
                "pos": col + 1,
                "ref_aa": ref_aas[col],
                "consensus_aa": consensus_aas[col],
                "gap_fraction": round(float(gap_fracs[col]), 4),
                "shannon_entropy_bits": round(float(entropies[col]), 4),
                "conservation_score": round(float(cons_scores[col]), 4),
                "classification": cls,
            }
        )
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    positions = np.arange(1, n_cols + 1, dtype=np.int32)
    _render_entropy_plot(
        plot_out,
        positions,
        entropies,
        cons_scores,
        gap_fracs,
        ref_aas,
        conserved_cutoff,
        n_seqs,
        m_eff,
    )

    ranked_sorted = sorted(ranked, key=lambda r: r["conservation_score"], reverse=True)
    summary = {
        "reference_sequence": records[0][0],
        "sequence_count": n_seqs,
        "effective_sequences_meff": round(m_eff, 2),
        "alignment_columns": n_cols,
        "highly_conserved_count": sum(1 for r in ranked if r["conservation_score"] >= conserved_cutoff and r["gap_fraction"] <= max_gap),
        "top_conserved_positions": ranked_sorted[:20],
    }
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Per-residue Shannon entropy & conservation analyzer.")
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--reweight-threshold", type=float, default=0.8)
    parser.add_argument("--conserved-cutoff", type=float, default=0.72)
    parser.add_argument("--max-gap", type=float, default=0.5)
    args = parser.parse_args()

    analyze_entropy(
        alignment_path=args.alignment,
        table_out=args.table_out,
        plot_out=args.plot_out,
        summary_out=args.summary_out,
        reweight_threshold=args.reweight_threshold,
        conserved_cutoff=args.conserved_cutoff,
        max_gap=args.max_gap,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
