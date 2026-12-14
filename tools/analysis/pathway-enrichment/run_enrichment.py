"""GO / KEGG / Reactome pathway over-representation enrichment via GSEApy."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _pick_gene_col(cols: list[str], override: str) -> str:
    if override.strip() and override.strip().lower() != "auto":
        if override.strip() in cols:
            return override.strip()
        raise ValueError(f"Column {override!r} not found in {cols}")
    for cand in ("gene", "symbol", "gene_id", "feature", "id"):
        for c in cols:
            if c.lower() == cand or cand in c.lower():
                return c
    return cols[0]


def main() -> int:
    parser = argparse.ArgumentParser(description="Run pathway enrichment with GSEApy.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--gene-col", default="auto")
    parser.add_argument("--direction", default="all", choices=["all", "up", "down"])
    parser.add_argument("--gene-sets", default="GO_Biological_Process_2023")
    parser.add_argument("--organism", default="Human")
    parser.add_argument("--top-terms", type=int, default=15)
    parser.add_argument("--gmt-path", default="")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    sep = "," if in_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(in_path, sep=sep)
    if df.shape[1] == 1 and "\t" not in df.columns[0]:
        df = pd.read_csv(in_path, sep=None, engine="python")

    if "regulation" in df.columns and args.direction != "all":
        want = "UP" if args.direction == "up" else "DOWN"
        df = df[df["regulation"].astype(str).str.upper() == want]

    gene_col = _pick_gene_col(list(df.columns), args.gene_col)
    gene_list = [str(g).strip() for g in df[gene_col].dropna().tolist() if str(g).strip()]
    gene_list = list(dict.fromkeys(gene_list))
    if not gene_list:
        raise ValueError("No gene symbols remained after filtering.")

    gmt_str = args.gmt_path.strip()
    gene_sets_arg = gmt_str if (gmt_str and Path(gmt_str).is_file()) else args.gene_sets

    enr = gp.enrichr(
        gene_list=gene_list,
        gene_sets=gene_sets_arg,
        organism=args.organism.strip().lower(),
        outdir=None,
        no_plot=True,
    )
    res_df = enr.results.copy() if enr.results is not None else pd.DataFrame()

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    if res_df.empty:
        pd.DataFrame(columns=["Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes"]).to_csv(
            args.table_out, sep="\t", index=False
        )
        fig, ax = plt.subplots(figsize=(7.5, 4.0), dpi=130)
        ax.text(0.5, 0.5, "No enriched terms returned", ha="center", va="center")
        ax.axis("off")
        fig.savefig(args.plot_out)
        plt.close(fig)
        Path(args.summary_out).write_text(
            json.dumps({"input_genes": len(gene_list), "enriched_terms": 0, "top_terms": []}, indent=2),
            encoding="utf-8",
        )
        return 0

    res_df = res_df.sort_values(by=["Adjusted P-value", "P-value"]).reset_index(drop=True)
    res_df.to_csv(args.table_out, sep="\t", index=False)

    top_df = res_df.head(max(1, args.top_terms)).copy()
    top_df["_neglog10"] = -np.log10(np.clip(pd.to_numeric(top_df["Adjusted P-value"], errors="coerce").fillna(1.0), 1e-300, 1.0))
    top_df["_ratio"] = top_df["Overlap"].astype(str).apply(
        lambda s: float(s.split("/")[0]) / max(1.0, float(s.split("/")[1])) if "/" in s else 0.1
    )

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(9.5, max(4.2, 0.35 * len(top_df) + 1.5)), dpi=140)
    y_pos = np.arange(len(top_df))
    sc = ax.scatter(
        top_df["_neglog10"],
        y_pos,
        s=np.clip(top_df["_ratio"] * 900.0, 50.0, 420.0),
        c=top_df["Combined Score"] if "Combined Score" in top_df.columns else top_df["_neglog10"],
        cmap="viridis",
        edgecolors="#0F172A",
        linewidths=0.5,
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([str(t)[:52] for t in top_df["Term"]], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("-log10(Adjusted P-value)")
    ax.set_title(f"Top Enriched Pathways ({args.gene_sets})")
    cbar = fig.colorbar(sc, ax=ax, shrink=0.7)
    cbar.set_label("Combined Score")
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    summary = {
        "input_genes": len(gene_list),
        "direction": args.direction,
        "gene_sets": str(gene_sets_arg),
        "organism": args.organism,
        "enriched_terms": int(len(res_df)),
        "significant_fdr_005": int((pd.to_numeric(res_df["Adjusted P-value"], errors="coerce") <= 0.05).sum()),
        "top_terms": res_df[["Term", "Overlap", "Adjusted P-value"]].head(10).to_dict(orient="records"),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
