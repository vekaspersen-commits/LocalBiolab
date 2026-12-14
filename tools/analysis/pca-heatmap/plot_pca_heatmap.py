"""Sample PCA and hierarchically clustered Z-score heatmap generator."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import PCA


def _infer_group(sample_name: str) -> str:
    low = sample_name.lower()
    for prefix in ("ctrl", "control", "wt", "mock", "untreated", "treat", "treated", "ko", "mut"):
        if prefix in low:
            return prefix.upper()
    return sample_name.rsplit("_", 1)[0] if "_" in sample_name else "Sample"


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate PCA and clustered Z-score heatmap.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--pca-out", required=True)
    parser.add_argument("--heatmap-out", required=True)
    parser.add_argument("--coords-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--top-genes", type=int, default=40)
    parser.add_argument("--log2", default="true")
    parser.add_argument("--cluster-samples", default="true")
    parser.add_argument("--cluster-features", default="true")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    sep = "," if in_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(in_path, sep=sep)
    if df.shape[1] < 3:
        df = pd.read_csv(in_path, sep=None, engine="python")

    gene_col = df.columns[0]
    genes = df[gene_col].astype(str).tolist()
    sample_cols = []
    for c in df.columns[1:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        if df[c].notna().sum() > 0:
            sample_cols.append(c)

    if len(sample_cols) < 3:
        raise ValueError(f"Need at least 3 numeric sample columns for PCA; found {sample_cols}.")

    mat = df[sample_cols].fillna(0.0).to_numpy(dtype=float)
    if str(args.log2).strip().lower() in ("1", "true", "yes"):
        mat = np.log2(np.clip(mat, 0.0, None) + 1.0)

    # PCA on transposed matrix (samples x features)
    n_comp = min(2, len(sample_cols), len(genes))
    pca = PCA(n_components=n_comp)
    coords = pca.fit_transform(mat.T)
    var_exp = [round(float(v) * 100.0, 2) for v in pca.explained_variance_ratio_]

    for p in (args.pca_out, args.heatmap_out, args.coords_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    coord_rows = []
    for idx, sname in enumerate(sample_cols):
        pc1 = float(coords[idx, 0])
        pc2 = float(coords[idx, 1]) if n_comp > 1 else 0.0
        coord_rows.append({"sample": sname, "group": _infer_group(sname), "PC1": round(pc1, 4), "PC2": round(pc2, 4)})
    pd.DataFrame(coord_rows).to_csv(args.coords_out, sep="\t", index=False)

    # Plot PCA
    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(7.6, 5.4), dpi=140)
    groups = list(dict.fromkeys(r["group"] for r in coord_rows))
    palette = ["#2563EB", "#EF4444", "#10B981", "#F59E0B", "#8B5CF6", "#EC4899"]
    for g_idx, grp in enumerate(groups):
        sub = [r for r in coord_rows if r["group"] == grp]
        ax.scatter(
            [r["PC1"] for r in sub],
            [r["PC2"] for r in sub],
            s=75,
            color=palette[g_idx % len(palette)],
            label=grp,
            edgecolors="#0F172A",
            linewidths=0.6,
        )
    for r in coord_rows:
        ax.annotate(r["sample"], (r["PC1"], r["PC2"]), xytext=(5, 4), textcoords="offset points", fontsize=8)
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_exp[1] if len(var_exp) > 1 else 0.0:.1f}% variance)")
    ax.set_title("Sample PCA")
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(args.pca_out)
    plt.close(fig)

    # Top variable features Z-score heatmap
    variances = np.var(mat, axis=1)
    top_k = min(max(2, args.top_genes), len(genes))
    top_idx = np.argsort(variances)[::-1][:top_k]
    sub_mat = mat[top_idx, :]
    sub_genes = [genes[i] for i in top_idx]

    means = np.mean(sub_mat, axis=1, keepdims=True)
    stds = np.std(sub_mat, axis=1, keepdims=True)
    stds = np.where(stds < 1e-8, 1.0, stds)
    z_mat = np.clip((sub_mat - means) / stds, -3.0, 3.0)

    row_order = list(range(len(sub_genes)))
    col_order = list(range(len(sample_cols)))
    if str(args.cluster_features).strip().lower() in ("1", "true", "yes") and len(sub_genes) > 2:
        row_order = list(leaves_list(linkage(z_mat, method="ward")))
    if str(args.cluster_samples).strip().lower() in ("1", "true", "yes") and len(sample_cols) > 2:
        col_order = list(leaves_list(linkage(z_mat.T, method="ward")))

    z_ord = z_mat[np.ix_(row_order, col_order)]
    genes_ord = [sub_genes[i] for i in row_order]
    cols_ord = [sample_cols[j] for j in col_order]

    fig_h = max(5.2, min(14.0, 2.2 + 0.22 * len(genes_ord)))
    fig, ax = plt.subplots(figsize=(max(6.8, 2.5 + 0.65 * len(cols_ord)), fig_h), dpi=140)
    im = ax.imshow(z_ord, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(len(cols_ord)))
    ax.set_xticklabels(cols_ord, rotation=35, ha="right", fontsize=8.5)
    ax.set_yticks(range(len(genes_ord)))
    ax.set_yticklabels(genes_ord, fontsize=7.5)
    ax.set_title(f"Clustered Z-Score Heatmap (Top {len(genes_ord)} Variable Features)")
    cbar = fig.colorbar(im, ax=ax, shrink=0.65)
    cbar.set_label("Row Z-score")
    fig.tight_layout()
    fig.savefig(args.heatmap_out)
    plt.close(fig)

    summary = {
        "samples": sample_cols,
        "total_features": len(genes),
        "heatmap_features": len(genes_ord),
        "pc1_variance_pct": var_exp[0],
        "pc2_variance_pct": var_exp[1] if len(var_exp) > 1 else 0.0,
        "sample_coordinates": coord_rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
