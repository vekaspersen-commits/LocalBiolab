"""Sample PCA and hierarchically clustered Z-score heatmap generator."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402

from localbiolab.pubplot import apply_publication_style, repel_labels, save_publication_figure  # noqa: E402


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
    var_exp = [
        round(float(v) * 100.0, 2) if math.isfinite(float(v)) else 0.0
        for v in pca.explained_variance_ratio_
    ]

    pca_p = Path(args.pca_out).resolve()
    heat_p = Path(args.heatmap_out).resolve()
    coords_p = Path(args.coords_out).resolve()
    for p in (pca_p, heat_p, coords_p, Path(args.summary_out)):
        p.resolve().parent.mkdir(parents=True, exist_ok=True)

    coord_rows = []
    for idx, sname in enumerate(sample_cols):
        pc1 = float(coords[idx, 0])
        pc2 = float(coords[idx, 1]) if n_comp > 1 else 0.0
        coord_rows.append({"sample": sname, "group": _infer_group(sname), "PC1": round(pc1, 4), "PC2": round(pc2, 4)})
    pd.DataFrame(coord_rows).to_csv(coords_p, sep="\t", index=False)

    # Plot PCA (300-DPI PNG + SVG + standalone reproduction script)
    apply_publication_style(despine=True, grid_axis="both")
    fig, ax = plt.subplots(figsize=(7.8, 5.6), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="both", ax=ax)
    ax.axhline(0.0, color="#CBD5E1", lw=0.9, ls="--", zorder=1)
    ax.axvline(0.0, color="#CBD5E1", lw=0.9, ls="--", zorder=1)
    groups = list(dict.fromkeys(r["group"] for r in coord_rows))
    palette = ["#2563EB", "#DC2626", "#059669", "#D97706", "#7C3AED", "#DB2777"]
    for g_idx, grp in enumerate(groups):
        sub = [r for r in coord_rows if r["group"] == grp]
        ax.scatter(
            [r["PC1"] for r in sub],
            [r["PC2"] for r in sub],
            s=85,
            color=palette[g_idx % len(palette)],
            label=grp,
            edgecolors="#FFFFFF",
            linewidths=0.8,
            zorder=4,
        )
    xs_pca = [r["PC1"] for r in coord_rows]
    ys_pca = [r["PC2"] for r in coord_rows]
    dx_p = max(1.0, (max(xs_pca) - min(xs_pca)) * 0.16)
    dy_p = max(1.0, (max(ys_pca) - min(ys_pca)) * 0.16)
    ax.set_xlim(min(xs_pca) - dx_p, max(xs_pca) + dx_p)
    ax.set_ylim(min(ys_pca) - dy_p, max(ys_pca) + dy_p)
    repel_labels(ax, xs_pca, ys_pca, [r["sample"] for r in coord_rows], fontsize=8.2)
    pc2_var = var_exp[1] if len(var_exp) > 1 else 0.0
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)", fontsize=11.0, fontweight="bold")
    ax.set_ylabel(f"PC2 ({pc2_var:.1f}% variance)", fontsize=11.0, fontweight="bold")
    ax.set_title("Sample Principal Component Analysis (PCA)", fontsize=12.0, fontweight="bold", pad=12)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.8)

    pca_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Sample PCA Plot."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
df = pd.read_csv(HERE / {coords_p.name!r}, sep="\\t")

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(7.8, 5.6), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(True, color="#E2E8F0", lw=0.6, alpha=0.8, zorder=0)
ax.axhline(0.0, color="#CBD5E1", lw=0.9, ls="--", zorder=1)
ax.axvline(0.0, color="#CBD5E1", lw=0.9, ls="--", zorder=1)

palette = ["#2563EB", "#DC2626", "#059669", "#D97706", "#7C3AED", "#DB2777"]
for g_idx, (grp, sub) in enumerate(df.groupby("group", sort=False)):
    ax.scatter(sub["PC1"], sub["PC2"], s=85, color=palette[g_idx % len(palette)], label=grp, edgecolors="#FFFFFF", linewidths=0.8, zorder=4)
for _, r in df.iterrows():
    ax.annotate(str(r["sample"]), (r["PC1"], r["PC2"]), xytext=(6, 5), textcoords="offset points", fontsize=8.2, fontweight="semibold")

ax.set_xlabel("PC1 ({var_exp[0]:.1f}% variance)", fontsize=11.0, fontweight="bold")
ax.set_ylabel("PC2 ({pc2_var:.1f}% variance)", fontsize=11.0, fontweight="bold")
ax.set_title("Sample Principal Component Analysis (PCA)", fontsize=12.0, fontweight="bold", pad=12)
ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.8)
fig.savefig(HERE / {pca_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {pca_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, pca_p, script_code=pca_script, close=True)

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

    z_df = pd.DataFrame(z_ord, index=genes_ord, columns=cols_ord)
    z_df.index.name = "feature"
    z_df.to_csv(heat_p.parent / "clustered_zscores.tsv", sep="\t")

    apply_publication_style(despine=False, grid_axis=None)
    fig_h = max(5.2, min(14.0, 2.2 + 0.22 * len(genes_ord)))
    fig, ax = plt.subplots(figsize=(max(6.8, 2.5 + 0.65 * len(cols_ord)), fig_h), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=False, grid_axis=None, ax=ax)
    im = ax.imshow(z_ord, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax.set_xticks(range(len(cols_ord)))
    ax.set_xticklabels(cols_ord, rotation=35, ha="right", fontsize=8.8)
    ax.set_yticks(range(len(genes_ord)))
    ax.set_yticklabels(genes_ord, fontsize=7.8)
    ax.set_title(f"Clustered Z-Score Heatmap (Top {len(genes_ord)} Variable Features)", fontsize=12.0, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.65)
    cbar.set_label("Row Z-score", fontsize=9.5, fontweight="bold")

    heat_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Clustered Z-Score Expression Heatmap."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
df = pd.read_csv(HERE / "clustered_zscores.tsv", sep="\\t", index_col=0)

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig_h = max(5.2, min(14.0, 2.2 + 0.22 * len(df.index)))
fig, ax = plt.subplots(figsize=(max(6.8, 2.5 + 0.65 * len(df.columns)), fig_h), dpi=300, facecolor="#FFFFFF")
im = ax.imshow(df.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
ax.set_xticks(range(len(df.columns)))
ax.set_xticklabels(df.columns, rotation=35, ha="right", fontsize=8.8)
ax.set_yticks(range(len(df.index)))
ax.set_yticklabels(df.index, fontsize=7.8)
ax.set_title(f"Clustered Z-Score Heatmap (Top {{len(df.index)}} Variable Features)", fontsize=12.0, fontweight="bold", pad=10)
cbar = fig.colorbar(im, ax=ax, shrink=0.65)
cbar.set_label("Row Z-score", fontsize=9.5, fontweight="bold")
fig.savefig(HERE / {heat_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {heat_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, heat_p, script_code=heat_script, close=True)

    summary = {
        "samples": sample_cols,
        "total_features": len(genes),
        "heatmap_features": len(genes_ord),
        "pc1_variance_pct": var_exp[0],
        "pc2_variance_pct": var_exp[1] if len(var_exp) > 1 else 0.0,
        "sample_coordinates": coord_rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
