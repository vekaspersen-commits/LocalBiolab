"""GO / KEGG / Reactome pathway over-representation enrichment via GSEApy."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from localbiolab.pubplot import apply_publication_style, save_publication_figure

# Curated offline fallback pathways used only when Enrichr (maayanlab.cloud) is unreachable
# and no custom .gmt file was provided.
_BUILTIN_OFFLINE_GENE_SETS: dict[str, list[str]] = {
    "Heat Shock & Chaperone Response": [
        "HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "DNAJB1", "HSPA8", "HSPB1",
        "HSPH1", "BAG3", "STIP1", "HSF1", "DNAJA1",
    ],
    "Oxidative Stress & NRF2 Response": [
        "SOD2", "SOD1", "CAT", "GCLC", "GCLM", "HMOX1", "NQO1", "GPX1",
        "TXNRD1", "PRDX1", "NFE2L2", "KEAP1", "GSR", "SLC7A11",
    ],
    "ER Stress & Unfolded Protein Response": [
        "ATF4", "DDIT3", "HSPA5", "XBP1", "ERN1", "EIF2AK3", "ATF6",
        "HERPUD1", "PDIA4", "CALR", "CANX", "TRIB3",
    ],
    "Cell Cycle G2/M & Mitosis": [
        "CDK1", "CCNB1", "CCNB2", "MKI67", "TOP2A", "PLK1", "AURKB", "AURKA",
        "BUB1", "BUB1B", "CDC20", "UBE2C", "TPX2", "KIF11", "FOXM1",
    ],
    "DNA Replication & Repair": [
        "E2F1", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
        "RFC4", "POLE", "RPA1", "BRCA1", "RAD51", "CHEK1",
    ],
    "Glycolysis & Gluconeogenesis": [
        "PFKM", "PFKL", "PFKP", "LDHA", "LDHB", "ENO1", "ENO2", "PKM",
        "GAPDH", "HK1", "HK2", "ALDOA", "PGK1", "TPI1", "SLC2A1",
    ],
    "TCA Cycle & Oxidative Phosphorylation": [
        "SDHA", "SDHB", "SDHC", "SDHD", "CS", "IDH1", "IDH2", "OGDH",
        "MDH2", "FH", "ACO2", "ATP5F1A", "COX4I1", "NDUFS1", "UQCRC1",
    ],
    "Cytoskeleton & Housekeeping": [
        "ACTB", "ACTG1", "TUBA1A", "TUBA1B", "TUBB", "EEF1A1", "RPL13A",
        "RPLP0", "RPS18", "B2M", "GAPDH", "VCL", "FLNA",
    ],
    "Glucocorticoid & Steroid Response": [
        "FKBP5", "PER1", "TSC22D3", "ZBTB16", "CRISPLD2", "DUSP1", "KLF15",
        "SPARCL1", "SGK1", "ERRFI1", "NR3C1", "ANGPTL4",
    ],
    "Inflammatory & NF-kB Signaling": [
        "NFKB1", "RELA", "NFKBIA", "TNF", "IL6", "CXCL8", "CCL2",
        "PTGS2", "ICAM1", "VCAM1", "TNFAIP3", "IL1B",
    ],
    "Apoptosis & p53 Pathway": [
        "TP53", "CDKN1A", "BAX", "BBC3", "PMAIP1", "MDM2", "FAS",
        "CASP3", "CASP8", "CASP9", "BCL2", "BCL2L1", "GADD45A",
    ],
    "Translation & Ribosome Biogenesis": [
        "EEF1A1", "EEF2", "EIF4E", "EIF4G1", "RPL13A", "RPL4", "RPL5",
        "RPS3", "RPS6", "NPM1", "FBL", "MYC",
    ],
    "Lipid & Cholesterol Metabolism": [
        "FASN", "ACACA", "SCD", "HMGCR", "HMGCS1", "LDLR", "SREBF1",
        "SREBF2", "SQLE", "PPARA", "PPARG", "CPT1A",
    ],
    "Interferon & Innate Immunity": [
        "STAT1", "STAT2", "IRF1", "IRF7", "ISG15", "MX1", "OAS1",
        "IFIT1", "IFIT3", "GBP1", "CXCL10", "IFI6",
    ],
}


def _is_network_or_enrichr_error(exc: BaseException) -> bool:
    """Return True when an exception reflects offline/DNS/Enrichr HTTP failures."""
    if isinstance(exc, (OSError, ConnectionError, TimeoutError)):
        return True
    cls_name = type(exc).__name__.lower()
    msg = str(exc).lower()
    markers = (
        "connection",
        "name resolution",
        "temporary failure",
        "nameresolutionerror",
        "maxretryerror",
        "max retries",
        "dns",
        "resolve",
        "timeout",
        "timed out",
        "enrichr",
        "maayanlab",
        "getaddrinfo",
        "http",
        "ssl",
    )
    return any(m in cls_name or m in msg for m in markers)


def _run_ora(
    gene_list: list[str],
    gene_sets: str,
    organism: str,
    gmt_path: str = "",
) -> tuple[pd.DataFrame, str, str, str | None]:
    """Execute pathway ORA via local GMT, Enrichr API, or offline curated fallback."""
    gmt_str = gmt_path.strip()
    if gmt_str and Path(gmt_str).is_file():
        enr = gp.enrich(
            gene_list=gene_list,
            gene_sets=gmt_str,
            background=20000,
            outdir=None,
            no_plot=True,
        )
        res_df = enr.results.copy() if enr.results is not None else pd.DataFrame()
        return res_df, "local_gmt", Path(gmt_str).stem, None

    try:
        enr = gp.enrichr(
            gene_list=gene_list,
            gene_sets=gene_sets,
            organism=organism.strip().lower(),
            outdir=None,
            no_plot=True,
        )
        res_df = enr.results.copy() if enr.results is not None else pd.DataFrame()
        return res_df, "enrichr_online", gene_sets, None
    except Exception as exc:
        if not _is_network_or_enrichr_error(exc):
            raise
        reason = str(exc)
        print(
            f"[pathway-enrichment] WARNING: Enrichr lookup failed ({reason}); "
            "falling back to built-in offline pathway gene sets (gp.enrich).",
            file=sys.stderr,
        )
        enr = gp.enrich(
            gene_list=gene_list,
            gene_sets=_BUILTIN_OFFLINE_GENE_SETS,
            background=20000,
            outdir=None,
            no_plot=True,
        )
        res_df = enr.results.copy() if enr.results is not None else pd.DataFrame()
        return res_df, "offline_builtin_fallback", f"{gene_sets} (Offline Built-in)", reason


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


def _clean_term_label(term: str, max_len: int = 56) -> str:
    """Shorten long GO/pathway labels cleanly at word boundaries without dangling parentheses."""
    s = str(term).strip()
    if len(s) <= max_len:
        return s
    no_go = re.sub(r"\s*\(GO:\d+\)\s*$", "", s).strip()
    if len(no_go) <= max_len:
        return no_go
    cut = no_go[: max_len - 1]
    if " " in cut:
        cut = cut.rsplit(" ", 1)[0]
    return cut.rstrip(" ,;(-") + "…"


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

    res_df, enrichment_backend, plot_label, fallback_reason = _run_ora(
        gene_list=gene_list,
        gene_sets=args.gene_sets,
        organism=args.organism,
        gmt_path=args.gmt_path,
    )

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    if res_df.empty:
        pd.DataFrame(columns=["Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes"]).to_csv(
            args.table_out, sep="\t", index=False
        )
        fig, ax = plt.subplots(figsize=(7.5, 4.0), dpi=130)
        ax.text(0.5, 0.5, "No enriched terms returned", ha="center", va="center")
        ax.axis("off")
        save_publication_figure(fig, Path(args.plot_out), close=True)
        empty_summary: dict[str, object] = {
            "input_genes": len(gene_list),
            "enrichment_backend": enrichment_backend,
            "gene_sets": plot_label,
            "enriched_terms": 0,
            "top_terms": [],
        }
        if fallback_reason:
            empty_summary["fallback_reason"] = fallback_reason
        Path(args.summary_out).write_text(
            json.dumps(empty_summary, indent=2),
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

    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(9.6, max(4.4, 0.36 * len(top_df) + 1.6)), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)
    y_pos = np.arange(len(top_df))
    c_vals = pd.to_numeric(top_df["Combined Score"], errors="coerce").fillna(0.0) if "Combined Score" in top_df.columns else top_df["_neglog10"]
    sc = ax.scatter(
        top_df["_neglog10"],
        y_pos,
        s=np.clip(top_df["_ratio"] * 900.0, 55.0, 420.0),
        c=c_vals,
        cmap="viridis",
        edgecolors="#111827",
        linewidths=0.6,
        zorder=4,
    )
    ax.axvline(-np.log10(0.05), color="#DC2626", ls="--", lw=1.0, label="FDR = 0.05", zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([_clean_term_label(t) for t in top_df["Term"]], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$-\log_{10}$(Adjusted P-value)", fontsize=11.0, fontweight="bold")
    ax.set_title(f"Top Enriched Pathways ({plot_label})", fontsize=12.0, fontweight="bold", pad=12)
    cbar = fig.colorbar(sc, ax=ax, shrink=0.72)
    cbar.set_label("Combined Score", fontsize=9.5, fontweight="bold")
    ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

    plot_p = Path(args.plot_out).resolve()
    table_p = Path(args.table_out).resolve()
    enr_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Pathway Enrichment Dotplot."""
import re
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _clean_term_label(term: str, max_len: int = 56) -> str:
    s = str(term).strip()
    if len(s) <= max_len:
        return s
    no_go = re.sub(r"\\s*\\(GO:\\d+\\)\\s*$", "", s).strip()
    if len(no_go) <= max_len:
        return no_go
    cut = no_go[: max_len - 1]
    if " " in cut:
        cut = cut.rsplit(" ", 1)[0]
    return cut.rstrip(" ,;(-") + "…"


HERE = Path(__file__).resolve().parent
df = pd.read_csv(HERE / {table_p.name!r}, sep="\\t").head({max(1, args.top_terms)})
df["_neglog10"] = -np.log10(np.clip(pd.to_numeric(df["Adjusted P-value"], errors="coerce").fillna(1.0), 1e-300, 1.0))
df["_ratio"] = df["Overlap"].astype(str).apply(lambda s: float(s.split("/")[0]) / max(1.0, float(s.split("/")[1])) if "/" in s else 0.1)

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.6, max(4.4, 0.36 * len(df) + 1.6)), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", color="#E2E8F0", lw=0.65, zorder=0)

y_pos = np.arange(len(df))
c_vals = pd.to_numeric(df["Combined Score"], errors="coerce").fillna(0.0) if "Combined Score" in df.columns else df["_neglog10"]
sc = ax.scatter(df["_neglog10"], y_pos, s=np.clip(df["_ratio"] * 900.0, 55.0, 420.0), c=c_vals, cmap="viridis", edgecolors="#111827", linewidths=0.6, zorder=4)
ax.axvline(-np.log10(0.05), color="#DC2626", ls="--", lw=1.0, label="FDR = 0.05", zorder=3)
ax.set_yticks(y_pos)
ax.set_yticklabels([_clean_term_label(t) for t in df["Term"]], fontsize=8.8)
ax.invert_yaxis()
ax.set_xlabel(r"$-\\log_{{10}}$(Adjusted P-value)", fontsize=11.0, fontweight="bold")
ax.set_title({f"Top Enriched Pathways ({plot_label})"!r}, fontsize=12.0, fontweight="bold", pad=12)
cbar = fig.colorbar(sc, ax=ax, shrink=0.72)
cbar.set_label("Combined Score", fontsize=9.5, fontweight="bold")
ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=enr_script, close=True)

    summary: dict[str, object] = {
        "input_genes": len(gene_list),
        "direction": args.direction,
        "enrichment_backend": enrichment_backend,
        "gene_sets": plot_label,
        "organism": args.organism,
        "enriched_terms": int(len(res_df)),
        "significant_fdr_005": int((pd.to_numeric(res_df["Adjusted P-value"], errors="coerce") <= 0.05).sum()),
        "top_terms": res_df[["Term", "Overlap", "Adjusted P-value"]].head(10).to_dict(orient="records"),
    }
    if fallback_reason:
        summary["fallback_reason"] = fallback_reason
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
