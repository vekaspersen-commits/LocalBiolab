"""Generate Volcano & MA plots and filtered significant-hits table from differential expression data."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _pick_col(cols: list[str], override: str, candidates: tuple[str, ...], fallback_idx: int) -> str:
    if override.strip() and override.strip().lower() != "auto":
        if override.strip() in cols:
            return override.strip()
        raise ValueError(f"Column {override!r} not found in {cols}")
    lower_map = {c.lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    for cand in candidates:
        for c in cols:
            if cand.lower() in c.lower():
                return c
    return cols[min(fallback_idx, len(cols) - 1)]


def main() -> int:
    parser = argparse.ArgumentParser(description="Plot Volcano and MA charts.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--volcano-out", required=True)
    parser.add_argument("--ma-out", required=True)
    parser.add_argument("--hits-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--gene-col", default="auto")
    parser.add_argument("--lfc-col", default="auto")
    parser.add_argument("--pval-col", default="auto")
    parser.add_argument("--lfc-cutoff", type=float, default=1.0)
    parser.add_argument("--pval-cutoff", type=float, default=0.05)
    parser.add_argument("--top-labels", type=int, default=15)
    parser.add_argument("--title", default="Differential Expression Volcano Plot")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    sep = "," if in_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(in_path, sep=sep)
    if df.shape[1] < 3:
        df = pd.read_csv(in_path, sep=None, engine="python")
    cols = list(df.columns)

    gene_col = _pick_col(cols, args.gene_col, ("gene", "symbol", "gene_id", "feature", "protein", "id"), 0)
    lfc_col = _pick_col(cols, args.lfc_col, ("log2foldchange", "log2fc", "logfc", "lfc", "fold_change"), 1)
    pval_col = _pick_col(cols, args.pval_col, ("padj", "fdr", "qvalue", "adj.p.val", "pvalue", "pval", "p_value"), 2)

    df = df.copy()
    df["_lfc"] = pd.to_numeric(df[lfc_col], errors="coerce")
    df["_pval"] = pd.to_numeric(df[pval_col], errors="coerce")
    df = df.dropna(subset=["_lfc", "_pval"]).reset_index(drop=True)
    df["_neglog10"] = -np.log10(np.clip(df["_pval"].to_numpy(dtype=float), 1e-300, 1.0))

    up_mask = (df["_pval"] <= args.pval_cutoff) & (df["_lfc"] >= args.lfc_cutoff)
    dn_mask = (df["_pval"] <= args.pval_cutoff) & (df["_lfc"] <= -args.lfc_cutoff)
    ns_mask = ~(up_mask | dn_mask)

    df["regulation"] = np.where(up_mask, "UP", np.where(dn_mask, "DOWN", "NS"))

    for p in (args.volcano_out, args.ma_out, args.hits_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    # Export filtered significant hits
    sig_df = df[up_mask | dn_mask].sort_values(by=["_pval", "_lfc"], ascending=[True, False])
    sig_export = sig_df.drop(columns=["_lfc", "_pval", "_neglog10"])
    sig_export.to_csv(args.hits_out, sep="\t", index=False)

    # Volcano Plot
    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(9.0, 6.2), dpi=150)
    ax.scatter(df.loc[ns_mask, "_lfc"], df.loc[ns_mask, "_neglog10"], s=18, c="#94A3B8", alpha=0.55, label=f"NS ({int(ns_mask.sum())})")
    ax.scatter(df.loc[dn_mask, "_lfc"], df.loc[dn_mask, "_neglog10"], s=26, c="#3B82F6", alpha=0.85, label=f"Down ({int(dn_mask.sum())})")
    ax.scatter(df.loc[up_mask, "_lfc"], df.loc[up_mask, "_neglog10"], s=26, c="#EF4444", alpha=0.85, label=f"Up ({int(up_mask.sum())})")

    ax.axvline(args.lfc_cutoff, color="#475569", ls="--", lw=1.0)
    ax.axvline(-args.lfc_cutoff, color="#475569", ls="--", lw=1.0)
    ax.axhline(-np.log10(args.pval_cutoff), color="#475569", ls="--", lw=1.0)

    if args.top_labels > 0 and len(sig_df) > 0:
        for _, row in sig_df.head(args.top_labels).iterrows():
            ax.annotate(
                str(row[gene_col]),
                (float(row["_lfc"]), float(row["_neglog10"])),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7.5,
                color="#0F172A",
            )

    ax.set_xlabel(f"log2 Fold Change ({lfc_col})")
    ax.set_ylabel(f"-log10({pval_col})")
    ax.set_title(args.title)
    ax.legend(frameon=True, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(args.volcano_out)
    plt.close(fig)

    # MA Plot
    mean_col = next((c for c in cols if c.lower() in ("basemean", "mean", "aveexpr", "intensity")), None)
    if mean_col is not None:
        x_vals = np.log10(np.clip(pd.to_numeric(df[mean_col], errors="coerce").fillna(1.0).to_numpy(), 1e-3, None) + 1.0)
        x_label = f"log10({mean_col} + 1)"
    else:
        x_vals = np.arange(len(df), dtype=float)
        x_label = "Feature Index"

    fig, ax = plt.subplots(figsize=(8.5, 5.2), dpi=140)
    ax.scatter(x_vals[ns_mask], df.loc[ns_mask, "_lfc"], s=16, c="#94A3B8", alpha=0.5, label="NS")
    ax.scatter(x_vals[dn_mask], df.loc[dn_mask, "_lfc"], s=24, c="#3B82F6", alpha=0.85, label="Down")
    ax.scatter(x_vals[up_mask], df.loc[up_mask, "_lfc"], s=24, c="#EF4444", alpha=0.85, label="Up")
    ax.axhline(0.0, color="#0F172A", lw=1.0)
    ax.axhline(args.lfc_cutoff, color="#475569", ls="--", lw=0.9)
    ax.axhline(-args.lfc_cutoff, color="#475569", ls="--", lw=0.9)
    ax.set_xlabel(x_label)
    ax.set_ylabel(f"log2 Fold Change ({lfc_col})")
    ax.set_title("MA Plot (Fold Change vs Mean Abundance)")
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(args.ma_out)
    plt.close(fig)

    summary = {
        "gene_column": gene_col,
        "lfc_column": lfc_col,
        "pval_column": pval_col,
        "total_features": int(len(df)),
        "up_regulated": int(up_mask.sum()),
        "down_regulated": int(dn_mask.sum()),
        "non_significant": int(ns_mask.sum()),
        "top_hits": sig_df[gene_col].head(10).astype(str).tolist(),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
