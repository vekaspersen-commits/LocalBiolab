"""Mean-Field Direct Coupling Analysis (mfDCA + APC) with L x L coupling matrix heatmap."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Any


def _configure_threads() -> None:
    if "--threads" in sys.argv:
        idx = sys.argv.index("--threads")
        if idx + 1 < len(sys.argv):
            t = str(max(1, int(float(sys.argv[idx + 1]))))
            os.environ.setdefault("OMP_NUM_THREADS", t)
            os.environ.setdefault("OPENBLAS_NUM_THREADS", t)
            os.environ.setdefault("MKL_NUM_THREADS", t)


_configure_threads()

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_IDX = {aa: idx for idx, aa in enumerate(_AA_ORDER)}
_GAP_IDX = 20
_MAX_DCA_COLS = 350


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


def _compute_mfdca(
    mat_sub: np.ndarray,
    weights: np.ndarray,
    m_eff: float,
    pseudocount: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute APC-corrected mfDCA scores (L, L) and Mutual Information matrix (L, L)."""
    n_seqs, n_cols = mat_sub.shape
    q = 20
    q_all = 21

    onehot = np.zeros((n_seqs, n_cols, q), dtype=np.float32)
    valid = mat_sub < q
    rows, cols = np.where(valid)
    onehot[rows, cols, mat_sub[rows, cols]] = 1.0
    x_flat = onehot.reshape(n_seqs, n_cols * q)

    w_col = weights.astype(np.float32)[:, None]
    f1 = (x_flat * w_col).sum(axis=0).astype(np.float64) / m_eff
    f2 = (x_flat.T @ (x_flat * w_col)).astype(np.float64) / m_eff

    lam = float(pseudocount)
    f1_reg = (1.0 - lam) * f1 + lam / q_all
    f2_reg = (1.0 - lam) * f2 + lam / (q_all * q_all)

    cov = f2_reg - np.outer(f1_reg, f1_reg)
    for i in range(n_cols):
        s = i * q
        e = s + q
        p_block = f1_reg[s:e]
        cov[s:e, s:e] = np.diag(p_block) - np.outer(p_block, p_block)

    cov += 1e-5 * np.eye(n_cols * q, dtype=np.float64)
    inv_cov = -np.linalg.inv(cov)

    j_tensor = inv_cov.reshape(n_cols, q, n_cols, q)
    j_mean_a = j_tensor.mean(axis=1, keepdims=True)
    j_mean_b = j_tensor.mean(axis=3, keepdims=True)
    j_mean_ab = j_tensor.mean(axis=(1, 3), keepdims=True)
    j_zs = j_tensor - j_mean_a - j_mean_b + j_mean_ab
    fn = np.sqrt(np.sum(j_zs * j_zs, axis=(1, 3)))
    np.fill_diagonal(fn, 0.0)

    if n_cols > 1:
        row_mean = fn.sum(axis=1) / (n_cols - 1)
        all_mean = fn.sum() / (n_cols * (n_cols - 1))
        if all_mean > 1e-12:
            apc = np.outer(row_mean, row_mean) / all_mean
            dca_apc = fn - apc
        else:
            dca_apc = fn.copy()
    else:
        dca_apc = np.zeros((n_cols, n_cols), dtype=np.float64)
    np.fill_diagonal(dca_apc, 0.0)

    mi_mat = np.zeros((n_cols, n_cols), dtype=np.float64)
    onehot21 = np.zeros((n_seqs, n_cols, q_all), dtype=np.float32)
    r21, c21 = np.indices((n_seqs, n_cols))
    onehot21[r21, c21, mat_sub] = 1.0
    x21 = onehot21.reshape(n_seqs, n_cols * q_all)
    p1_21 = ((x21 * w_col).sum(axis=0).astype(np.float64) / m_eff).reshape(n_cols, q_all)
    p2_21 = ((x21.T @ (x21 * w_col)).astype(np.float64) / m_eff).reshape(n_cols, q_all, n_cols, q_all)

    for i in range(n_cols):
        for j in range(i + 1, n_cols):
            joint = p2_21[i, :, j, :]
            indep = np.outer(p1_21[i], p1_21[j])
            mask = (joint > 1e-12) & (indep > 1e-12)
            mi_val = float(np.sum(joint[mask] * np.log2(joint[mask] / indep[mask])))
            mi_mat[i, j] = mi_val
            mi_mat[j, i] = mi_val

    return dca_apc, mi_mat


def _render_dca_heatmap(
    heatmap_out: Path,
    full_matrix: np.ndarray,
    top_pairs_list: list[dict[str, Any]],
    colormap: str,
    n_seqs: int,
    m_eff: float,
    min_sep: int,
) -> None:
    """Render a 300-DPI split publication figure: lower-triangle mfDCA heatmap & upper-triangle predicted contact map."""
    n_cols = full_matrix.shape[0]
    plt.rcParams.update(
        {
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.linewidth": 0.9,
        }
    )
    fig, ax = plt.subplots(figsize=(8.2, 7.2), dpi=300, facecolor="#FFFFFF")
    ax.set_facecolor("#F8FAFC")

    display_mat = np.maximum(0.0, full_matrix)
    lower_mask = np.triu(np.ones((n_cols, n_cols), dtype=bool), k=0)
    # Also mask local |i-j| < min_sep band so long-range signal spans full dynamic range
    idx_i, idx_j = np.indices((n_cols, n_cols))
    near_diag = np.abs(idx_i - idx_j) < min_sep
    masked_lower = np.ma.masked_where(lower_mask | near_diag, display_mat)

    valid_vals = display_mat[~(lower_mask | near_diag)]
    vmax = float(np.percentile(valid_vals, 99.5)) if valid_vals.size > 0 else 1.0
    if vmax <= 1e-9:
        vmax = float(valid_vals.max()) if valid_vals.size > 0 else 1.0
    vmax = max(vmax, 1e-6)

    cmap_obj = plt.get_cmap(colormap).copy()
    cmap_obj.set_bad(color="#F8FAFC", alpha=0.0)

    im = ax.imshow(
        masked_lower,
        cmap=cmap_obj,
        vmin=0.0,
        vmax=vmax,
        origin="upper",
        extent=[0.5, n_cols + 0.5, n_cols + 0.5, 0.5],
        interpolation="nearest",
        aspect="equal",
        zorder=2,
    )

    # Diagonal i = j guideline and |i-j| < min_sep exclusion shading
    ax.plot([0.5, n_cols + 0.5], [0.5, n_cols + 0.5], color="#94A3B8", linewidth=1.0, linestyle="--", zorder=3)
    if n_cols > min_sep:
        ax.plot([0.5 + min_sep, n_cols + 0.5], [0.5, n_cols + 0.5 - min_sep], color="#CBD5E1", linewidth=0.7, linestyle=":", zorder=3)
        ax.plot([0.5, n_cols + 0.5 - min_sep], [0.5 + min_sep, n_cols + 0.5], color="#CBD5E1", linewidth=0.7, linestyle=":", zorder=3)

    # Upper triangle (i < j): discrete predicted contact map (Top L/2 & Top L contacts)
    if top_pairs_list:
        n_top_half = max(12, n_cols // 2)
        n_top_l = min(len(top_pairs_list), max(n_top_half + 10, n_cols))
        upper_all = top_pairs_list[:n_top_l]
        tier1 = upper_all[:n_top_half]
        tier2 = upper_all[n_top_half:]

        if tier2:
            ax.scatter(
                [max(p["pos_i"], p["pos_j"]) for p in tier2],
                [min(p["pos_i"], p["pos_j"]) for p in tier2],
                s=18,
                color="#0D9488",
                alpha=0.72,
                edgecolors="none",
                label=f"Top L predicted contacts (n={len(tier2)})",
                zorder=4,
            )
        if tier1:
            scores = np.array([max(0.0, p["dca_apc_score"]) for p in tier1], dtype=np.float64)
            s_max = max(float(scores.max()), 1e-6)
            sizes = 22.0 + 34.0 * (scores / s_max)
            ax.scatter(
                [max(p["pos_i"], p["pos_j"]) for p in tier1],
                [min(p["pos_i"], p["pos_j"]) for p in tier1],
                s=sizes,
                color="#DC2626",
                alpha=0.90,
                edgecolors="#FFFFFF",
                linewidths=0.45,
                label=f"Top L/2 strong contacts (n={len(tier1)})",
                zorder=5,
            )

    cbar = fig.colorbar(im, ax=ax, fraction=0.044, pad=0.03)
    cbar.set_label("mfDCA APC Coupling Score (Lower Triangle)", color="#0F172A", fontsize=9.5, fontweight="bold")
    cbar.ax.tick_params(colors="#1E293B", labelsize=8.5)
    cbar.outline.set_edgecolor("#475569")

    ax.set_title(
        f"Residue Contact Map (Upper) & mfDCA Coupling Matrix (Lower)\n"
        f"{n_cols} positions · {n_seqs} seqs · M_eff = {m_eff:.1f} · |i − j| ≥ {min_sep}",
        color="#0F172A",
        fontsize=11.0,
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel("Residue Position j", color="#0F172A", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Residue Position i", color="#0F172A", fontsize=10.5, fontweight="bold")
    ax.tick_params(colors="#1E293B", labelsize=9)
    ax.grid(color="#E2E8F0", linestyle="-", linewidth=0.45, alpha=0.8, zorder=1)
    for spine in ax.spines.values():
        spine.set_color("#334155")
    if top_pairs_list:
        ax.legend(
            loc="lower left",
            frameon=True,
            facecolor="#FFFFFF",
            edgecolor="#CBD5E1",
            fontsize=8.2,
        )

    heatmap_out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(heatmap_out, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
    plt.close(fig)


def analyze_dca(
    alignment_path: Path,
    couplings_out: Path,
    heatmap_out: Path,
    hubs_out: Path,
    summary_out: Path,
    pseudocount: float = 0.5,
    reweight_threshold: float = 0.8,
    min_sep: int = 5,
    top_pairs: int = 100,
    max_gap_fraction: float = 0.5,
    colormap: str = "inferno",
) -> dict[str, Any]:
    """Run mfDCA + APC coevolution analysis and output couplings TSV, hubs TSV, LxL PNG, and JSON."""
    records = _parse_fasta(alignment_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {alignment_path}.")

    mat = _encode_msa(records)
    n_seqs, n_cols = mat.shape
    weights, m_eff = _compute_sequence_weights(mat, reweight_threshold)

    gap_fracs = np.zeros(n_cols, dtype=np.float64)
    ref_aas: list[str] = []
    ref_seq_raw = records[0][1]
    for col in range(n_cols):
        gap_fracs[col] = float(weights[mat[:, col] == _GAP_IDX].sum()) / m_eff
        ref_aas.append(ref_seq_raw[col].upper() if col < len(ref_seq_raw) else "-")

    active_cols = [c for c in range(n_cols) if gap_fracs[c] <= max_gap_fraction]
    dca_capped = False
    if len(active_cols) > _MAX_DCA_COLS:
        dca_capped = True
        active_cols = sorted(sorted(active_cols, key=lambda c: (gap_fracs[c], c))[:_MAX_DCA_COLS])

    full_matrix = np.zeros((n_cols, n_cols), dtype=np.float64)
    hub_scores = np.zeros(n_cols, dtype=np.float64)
    top_partner_pos = [0] * n_cols
    top_partner_score = np.zeros(n_cols, dtype=np.float64)
    ranked_pairs: list[dict[str, Any]] = []
    has_dca = n_seqs >= 2 and len(active_cols) >= 2

    if has_dca:
        mat_sub = mat[:, active_cols]
        dca_apc, mi_mat = _compute_mfdca(mat_sub, weights, m_eff, pseudocount)
        pos_map = [c + 1 for c in active_cols]

        for a_i in range(len(active_cols)):
            col_i = active_cols[a_i]
            pos_i = pos_map[a_i]
            hub_sum = 0.0
            best_p = 0
            best_s = 0.0
            for a_j in range(len(active_cols)):
                col_j = active_cols[a_j]
                pos_j = pos_map[a_j]
                val = float(dca_apc[a_i, a_j])
                full_matrix[col_i, col_j] = val
                if abs(pos_i - pos_j) >= min_sep and val > 0.0:
                    hub_sum += val
                    if val > best_s:
                        best_s = val
                        best_p = pos_j
                if a_j > a_i and abs(pos_i - pos_j) >= min_sep:
                    ranked_pairs.append(
                        {
                            "pos_i": pos_i,
                            "ref_aa_i": ref_aas[col_i],
                            "pos_j": pos_j,
                            "ref_aa_j": ref_aas[col_j],
                            "seq_separation": abs(pos_i - pos_j),
                            "dca_apc_score": val,
                            "mi_bits": float(mi_mat[a_i, a_j]),
                        }
                    )
            hub_scores[col_i] = hub_sum
            top_partner_pos[col_i] = best_p
            top_partner_score[col_i] = best_s

        ranked_pairs.sort(key=lambda item: item["dca_apc_score"], reverse=True)
        # Always retain all notable couplings (dca_apc_score >= 0.10, including all >= 0.50)
        # or at least top_pairs rows (capped at 5000 for file-size bounds).
        strong_pairs = [p for p in ranked_pairs if p["dca_apc_score"] >= 0.10]
        keep_n = max(top_pairs, len(strong_pairs))
        ranked_pairs = ranked_pairs[: min(5000, keep_n)]

    couplings_out.parent.mkdir(parents=True, exist_ok=True)
    coup_lines = ["rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits"]
    for rank, pair in enumerate(ranked_pairs, 1):
        coup_lines.append(
            f"{rank}\t{pair['pos_i']}\t{pair['ref_aa_i']}\t{pair['pos_j']}\t"
            f"{pair['ref_aa_j']}\t{pair['seq_separation']}\t{pair['dca_apc_score']:.6f}\t{pair['mi_bits']:.4f}"
        )
    couplings_out.write_text("\n".join(coup_lines) + "\n", encoding="utf-8")

    max_hub = float(hub_scores.max()) if n_cols > 0 else 0.0
    norm_hubs = hub_scores / max_hub if max_hub > 1e-12 else np.zeros(n_cols, dtype=np.float64)
    hubs_out.parent.mkdir(parents=True, exist_ok=True)
    hub_lines = ["pos\tref_aa\tgap_fraction\tdca_hub_score\tnormalized_hub_score\ttop_partner_pos\ttop_partner_score"]
    hub_rows: list[dict[str, Any]] = []
    for col in range(n_cols):
        hub_lines.append(
            f"{col + 1}\t{ref_aas[col]}\t{gap_fracs[col]:.4f}\t{hub_scores[col]:.4f}\t"
            f"{norm_hubs[col]:.4f}\t{top_partner_pos[col]}\t{top_partner_score[col]:.6f}"
        )
        hub_rows.append(
            {
                "pos": col + 1,
                "ref_aa": ref_aas[col],
                "dca_hub_score": round(float(hub_scores[col]), 4),
                "normalized_hub_score": round(float(norm_hubs[col]), 4),
                "top_partner_pos": top_partner_pos[col],
                "top_partner_score": round(float(top_partner_score[col]), 6),
            }
        )
    hubs_out.write_text("\n".join(hub_lines) + "\n", encoding="utf-8")

    _render_dca_heatmap(heatmap_out, full_matrix, ranked_pairs, colormap, n_seqs, m_eff, min_sep)

    summary = {
        "reference_sequence": records[0][0],
        "sequence_count": n_seqs,
        "effective_sequences_meff": round(m_eff, 2),
        "alignment_columns": n_cols,
        "dca_active_columns": len(active_cols),
        "dca_columns_capped": dca_capped,
        "dca_computed": has_dca,
        "top_dca_hubs": sorted(hub_rows, key=lambda r: r["dca_hub_score"], reverse=True)[:15],
        "top_dca_pairs": ranked_pairs[:25],
    }
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Mean-Field Direct Coupling Analysis (mfDCA) + L x L heatmap.")
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--couplings-out", type=Path, required=True)
    parser.add_argument("--heatmap-out", type=Path, required=True)
    parser.add_argument("--hubs-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--pseudocount", type=float, default=0.5)
    parser.add_argument("--reweight-threshold", type=float, default=0.8)
    parser.add_argument("--min-sep", type=int, default=5)
    parser.add_argument("--top-pairs", type=int, default=100)
    parser.add_argument("--max-gap", type=float, default=0.5)
    parser.add_argument("--colormap", default="inferno")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    analyze_dca(
        alignment_path=args.alignment,
        couplings_out=args.couplings_out,
        heatmap_out=args.heatmap_out,
        hubs_out=args.hubs_out,
        summary_out=args.summary_out,
        pseudocount=args.pseudocount,
        reweight_threshold=args.reweight_threshold,
        min_sep=args.min_seq_separation if hasattr(args, "min_seq_separation") else args.min_sep,
        top_pairs=args.top_pairs,
        max_gap_fraction=args.max_gap,
        colormap=args.colormap,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
