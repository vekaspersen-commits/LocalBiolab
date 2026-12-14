"""Differential expression & fold-change analysis (Welch log2 t-test + BH FDR or PyDESeq2)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def _read_table(path: Path) -> pd.DataFrame:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(path, sep=sep)
    if df.shape[1] < 3:
        df = pd.read_csv(path, sep=None, engine="python")
    return df


def _split_groups(
    numeric_cols: list[str],
    ctrl_raw: str,
    treat_raw: str,
) -> tuple[list[str], list[str]]:
    if ctrl_raw.strip():
        ctrl = [c.strip() for c in ctrl_raw.split(",") if c.strip() in numeric_cols]
    else:
        ctrl = [
            c for c in numeric_cols
            if any(tok in c.lower() for tok in ("ctrl", "control", "wt", "mock", "untreated", "baseline"))
        ]
        if not ctrl or len(ctrl) == len(numeric_cols):
            mid = max(1, len(numeric_cols) // 2)
            ctrl = numeric_cols[:mid]

    if treat_raw.strip():
        treat = [c.strip() for c in treat_raw.split(",") if c.strip() in numeric_cols and c.strip() not in ctrl]
    else:
        treat = [c for c in numeric_cols if c not in ctrl]

    if len(ctrl) < 2 or len(treat) < 2:
        raise ValueError(
            f"Need at least 2 control and 2 treated replicate columns; got ctrl={ctrl}, treat={treat}."
        )
    return ctrl, treat


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    valid = np.isfinite(pvals)
    out = np.ones_like(pvals, dtype=float)
    if np.any(valid):
        out[valid] = stats.false_discovery_control(np.clip(pvals[valid], 0.0, 1.0), method="bh")
    return out


def _run_welch(
    genes: pd.Series,
    mat: pd.DataFrame,
    ctrl: list[str],
    treat: list[str],
    pseudocount: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    # Library-size CPM normalization when values look like counts, else direct log2
    col_sums = mat.sum(axis=0).replace(0, 1.0)
    norm_mat = mat.div(col_sums, axis=1) * col_sums.median()

    log_c = np.log2(norm_mat[ctrl].to_numpy(dtype=float) + pseudocount)
    log_t = np.log2(norm_mat[treat].to_numpy(dtype=float) + pseudocount)

    mean_c = np.mean(norm_mat[ctrl].to_numpy(dtype=float), axis=1)
    mean_t = np.mean(norm_mat[treat].to_numpy(dtype=float), axis=1)
    base_mean = np.mean(norm_mat.to_numpy(dtype=float), axis=1)
    lfc = np.mean(log_t, axis=1) - np.mean(log_c, axis=1)

    _, pvals = stats.ttest_ind(log_t, log_c, axis=1, equal_var=False, nan_policy="omit")
    pvals = np.where(np.isfinite(pvals), pvals, 1.0)
    padj = _bh_fdr(pvals)

    de_df = pd.DataFrame({
        "gene": genes.values,
        "baseMean": np.round(base_mean, 4),
        "log2FoldChange": np.round(lfc, 5),
        "pvalue": pvals,
        "padj": padj,
        "mean_control": np.round(mean_c, 4),
        "mean_treated": np.round(mean_t, 4),
    })
    norm_out = pd.concat([genes.rename("gene").reset_index(drop=True), norm_mat.reset_index(drop=True)], axis=1)
    return de_df, norm_out


def _run_pydeseq2(
    genes: pd.Series,
    mat: pd.DataFrame,
    ctrl: list[str],
    treat: list[str],
    threads: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    samples = ctrl + treat
    counts_int = mat[samples].round().clip(lower=0).astype(int)
    counts_int.index = genes.astype(str).tolist()
    counts_t = counts_int.T

    meta = pd.DataFrame(
        {"condition": ["control"] * len(ctrl) + ["treated"] * len(treat)},
        index=samples,
    )
    dds = DeseqDataSet(counts=counts_t, metadata=meta, design="~condition", n_cpus=max(1, threads), quiet=True)
    dds.deseq2()
    stat_res = DeseqStats(dds, contrast=["condition", "treated", "control"], n_cpus=max(1, threads), quiet=True)
    stat_res.summary()
    res_df = stat_res.results_df.copy()
    res_df["pvalue"] = res_df["pvalue"].fillna(1.0)
    res_df["padj"] = res_df["padj"].fillna(1.0)

    norm_counts = pd.DataFrame(dds.layers["normed_counts"].T, index=counts_int.index, columns=samples)
    mean_c = norm_counts[ctrl].mean(axis=1).to_numpy()
    mean_t = norm_counts[treat].mean(axis=1).to_numpy()

    de_df = pd.DataFrame({
        "gene": counts_int.index,
        "baseMean": np.round(res_df["baseMean"].to_numpy(), 4),
        "log2FoldChange": np.round(res_df["log2FoldChange"].to_numpy(), 5),
        "pvalue": res_df["pvalue"].to_numpy(),
        "padj": res_df["padj"].to_numpy(),
        "mean_control": np.round(mean_c, 4),
        "mean_treated": np.round(mean_t, 4),
    })
    norm_out = norm_counts.reset_index().rename(columns={"index": "gene"})
    return de_df, norm_out


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute differential expression and FDR statistics.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--de-out", required=True)
    parser.add_argument("--norm-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--method", default="welch_ttest_log2", choices=["welch_ttest_log2", "pydeseq2"])
    parser.add_argument("--ctrl-cols", default="")
    parser.add_argument("--treat-cols", default="")
    parser.add_argument("--pseudocount", type=float, default=1.0)
    parser.add_argument("--fdr-cutoff", type=float, default=0.05)
    parser.add_argument("--lfc-cutoff", type=float, default=1.0)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    df = _read_table(Path(args.input).resolve())
    gene_col = df.columns[0]
    genes = df[gene_col].astype(str)
    numeric_cols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
    if len(numeric_cols) < 4:
        # Attempt numeric coercion
        for c in df.columns[1:]:
            df[c] = pd.to_numeric(df[c], errors="coerce")
        numeric_cols = [c for c in df.columns[1:] if df[c].notna().sum() > 0]

    ctrl, treat = _split_groups(numeric_cols, args.ctrl_cols, args.treat_cols)
    mat = df[ctrl + treat].fillna(0.0)

    if args.method == "pydeseq2":
        de_df, norm_df = _run_pydeseq2(genes, mat, ctrl, treat, args.threads)
    else:
        de_df, norm_df = _run_welch(genes, mat, ctrl, treat, args.pseudocount)

    de_df = de_df.sort_values(by=["padj", "pvalue"], ascending=[True, True]).reset_index(drop=True)

    for p in (args.de_out, args.norm_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)
    de_df.to_csv(args.de_out, sep="\t", index=False)
    norm_df.to_csv(args.norm_out, sep="\t", index=False)

    sig_up = de_df[(de_df["padj"] <= args.fdr_cutoff) & (de_df["log2FoldChange"] >= args.lfc_cutoff)]
    sig_dn = de_df[(de_df["padj"] <= args.fdr_cutoff) & (de_df["log2FoldChange"] <= -args.lfc_cutoff)]

    summary = {
        "method": args.method,
        "control_columns": ctrl,
        "treated_columns": treat,
        "total_features": int(len(de_df)),
        "fdr_cutoff": args.fdr_cutoff,
        "lfc_cutoff": args.lfc_cutoff,
        "significant_up": int(len(sig_up)),
        "significant_down": int(len(sig_dn)),
        "top_up_genes": sig_up["gene"].head(10).tolist(),
        "top_down_genes": sig_dn["gene"].head(10).tolist(),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
