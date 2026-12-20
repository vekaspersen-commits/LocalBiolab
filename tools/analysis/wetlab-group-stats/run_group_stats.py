"""Prism-style wet-lab group comparison statistics, qPCR 2^(-ddCt), and plotting."""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    if df.shape[1] == 1 and sep == ",":
        df = pd.read_csv(path, sep="\t")
    elif df.shape[1] == 1 and sep == "\t":
        df = pd.read_csv(path, sep=",")
    return df


def _bh_adjust(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    out = [1.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        idx, p = indexed[rank - 1]
        val = min(running, p * n / rank)
        running = val
        out[idx] = min(1.0, val)
    return out


def _stars(p: float) -> str:
    if not math.isfinite(p):
        return "ns"
    if p < 0.0001:
        return "****"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _pick_hk_column(df: pd.DataFrame, group_col: str, target_col: str) -> str:
    numeric_cols = [
        c for c in df.columns
        if c not in (group_col, target_col) and pd.api.types.is_numeric_dtype(df[c])
    ]
    if not numeric_cols:
        raise ValueError(
            "qPCR ddCt mode requires a housekeeping/reference Ct numeric column in addition to Target Ct."
        )
    for c in numeric_cols:
        low = c.lower()
        if any(tok in low for tok in ("ref", "hk", "house", "gapdh", "actin", "16s", "ctrl_ct")):
            return c
    return numeric_cols[0]


def _prepare_long_data(
    df: pd.DataFrame,
    mode: str,
    group_col_arg: str,
    value_col_arg: str,
    hk_col_arg: str,
    control_group_arg: str,
) -> tuple[pd.DataFrame, str, str]:
    non_numeric = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
    numeric = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]

    if mode == "qpcr_ddct":
        gcol = (
            group_col_arg
            if group_col_arg != "auto" and group_col_arg in df.columns
            else (non_numeric[0] if non_numeric else df.columns[0])
        )
        tcol = (
            value_col_arg
            if value_col_arg != "auto" and value_col_arg in df.columns
            else next((c for c in numeric if c != gcol), None)
        )
        if not tcol:
            raise ValueError("Could not find a numeric Target Ct column for qPCR ddCt mode.")
        hcol = (
            hk_col_arg
            if hk_col_arg != "auto" and hk_col_arg in df.columns
            else _pick_hk_column(df, gcol, tcol)
        )
        work = df[[gcol, tcol, hcol]].dropna().copy()
        work[gcol] = work[gcol].astype(str)
        work["delta_ct"] = pd.to_numeric(work[tcol], errors="coerce") - pd.to_numeric(
            work[hcol], errors="coerce"
        )
        work = work.dropna(subset=["delta_ct"])
        groups = list(dict.fromkeys(work[gcol].tolist()))
        ctrl = control_group_arg if control_group_arg != "auto" and control_group_arg in groups else groups[0]
        ctrl_mean_dct = float(work.loc[work[gcol] == ctrl, "delta_ct"].mean())
        work["ddct"] = work["delta_ct"] - ctrl_mean_dct
        work["value"] = 2.0 ** (-work["ddct"])
        long_df = work[[gcol, "value"]].rename(columns={gcol: "group"})
        return long_df, ctrl, "Relative Expression (2^-ddCt)"

    # standard mode
    use_long = (
        (group_col_arg != "auto" and group_col_arg in df.columns)
        or (len(non_numeric) >= 1 and len(numeric) >= 1)
    )
    if use_long:
        gcol = (
            group_col_arg
            if group_col_arg != "auto" and group_col_arg in df.columns
            else non_numeric[0]
        )
        vcol = (
            value_col_arg
            if value_col_arg != "auto" and value_col_arg in df.columns
            else next((c for c in numeric if c != gcol), None)
        )
        if not vcol:
            raise ValueError("Could not identify a numeric value column.")
        work = df[[gcol, vcol]].dropna().copy()
        work.columns = ["group", "value"]
        work["group"] = work["group"].astype(str)
        work["value"] = pd.to_numeric(work["value"], errors="coerce")
        long_df = work.dropna(subset=["value"])
    else:
        if len(numeric) < 2:
            raise ValueError(
                "Wide-format input needs at least 2 numeric group columns, or provide a group column + value column."
            )
        long_df = df[numeric].melt(var_name="group", value_name="value").dropna()
        long_df["group"] = long_df["group"].astype(str)
        long_df["value"] = pd.to_numeric(long_df["value"], errors="coerce")
        long_df = long_df.dropna(subset=["value"])

    groups = list(dict.fromkeys(long_df["group"].tolist()))
    if len(groups) < 2:
        raise ValueError("At least 2 distinct groups are required for statistical comparison.")
    ctrl = control_group_arg if control_group_arg != "auto" and control_group_arg in groups else groups[0]
    return long_df, ctrl, ""


def main() -> int:
    parser = argparse.ArgumentParser(description="Wet-lab group statistics and Prism-style plotting.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--stats-out", required=True)
    parser.add_argument("--summary-table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--mode", default="standard", choices=["standard", "qpcr_ddct"])
    parser.add_argument("--plot-style", default="box_points", choices=["box_points", "violin_points", "bar_sem"])
    parser.add_argument("--stat-test", default="welch_ttest", choices=["welch_ttest", "student_ttest", "mann_whitney"])
    parser.add_argument("--control-group", default="auto")
    parser.add_argument("--group-col", default="auto")
    parser.add_argument("--value-col", default="auto")
    parser.add_argument("--hk-col", default="auto")
    parser.add_argument("--y-label", default="Measured Value")
    parser.add_argument("--title", default="Group Comparison")
    args = parser.parse_args()

    raw_df = _read_table(Path(args.input))
    long_df, ctrl_group, suggested_ylabel = _prepare_long_data(
        raw_df,
        args.mode,
        args.group_col,
        args.value_col,
        args.hk_col,
        args.control_group,
    )

    groups = list(dict.fromkeys(long_df["group"].tolist()))
    group_arrays = [long_df.loc[long_df["group"] == g, "value"].to_numpy(dtype=float) for g in groups]

    # Descriptive stats per group
    desc_rows = []
    for g, vals in zip(groups, group_arrays):
        n = len(vals)
        mean = float(np.mean(vals))
        sd = float(np.std(vals, ddof=1)) if n > 1 else 0.0
        sem = sd / math.sqrt(n) if n > 0 else 0.0
        median = float(np.median(vals))
        q25, q75 = np.percentile(vals, [25, 75])
        desc_rows.append(
            {
                "group": g,
                "n": n,
                "mean": round(mean, 5),
                "sd": round(sd, 5),
                "sem": round(sem, 5),
                "median": round(median, 5),
                "iqr": round(float(q75 - q25), 5),
            }
        )
    pd.DataFrame(desc_rows).to_csv(args.summary_table_out, sep="\t", index=False)

    # Omnibus test across all groups
    if len(groups) >= 2 and all(len(a) >= 1 for a in group_arrays):
        try:
            if args.stat_test == "mann_whitney":
                omni_name = "kruskal_wallis"
                omni_stat, omni_p = stats.kruskal(*group_arrays)
            else:
                omni_name = "one_way_anova"
                omni_stat, omni_p = stats.f_oneway(*group_arrays)
        except Exception:
            omni_name, omni_stat, omni_p = "omnibus_na", float("nan"), 1.0
    else:
        omni_name, omni_stat, omni_p = "omnibus_na", float("nan"), 1.0

    # Pairwise tests
    pairs = list(itertools.combinations(range(len(groups)), 2))
    raw_pvals: list[float] = []
    pair_records: list[dict] = []
    for i, j in pairs:
        g1, g2 = groups[i], groups[j]
        a1, a2 = group_arrays[i], group_arrays[j]
        diff = float(np.mean(a2) - np.mean(a1))
        fc = float(np.mean(a2) / np.mean(a1)) if np.mean(a1) != 0 else float("nan")
        if len(a1) < 2 or len(a2) < 2:
            stat_val, pval = float("nan"), 1.0
        elif args.stat_test == "mann_whitney":
            stat_val, pval = stats.mannwhitneyu(a1, a2, alternative="two-sided")
        elif args.stat_test == "student_ttest":
            stat_val, pval = stats.ttest_ind(a1, a2, equal_var=True, nan_policy="omit")
        else:
            stat_val, pval = stats.ttest_ind(a1, a2, equal_var=False, nan_policy="omit")
        pval_f = float(pval) if math.isfinite(float(pval)) else 1.0
        raw_pvals.append(pval_f)
        pair_records.append(
            {
                "group_1": g1,
                "group_2": g2,
                "mean_1": round(float(np.mean(a1)), 5),
                "mean_2": round(float(np.mean(a2)), 5),
                "mean_diff": round(diff, 5),
                "fold_change_2_over_1": round(fc, 5) if math.isfinite(fc) else None,
                "test": args.stat_test,
                "statistic": round(float(stat_val), 5) if math.isfinite(float(stat_val)) else None,
                "pvalue": pval_f,
            }
        )

    padj_list = _bh_adjust(raw_pvals)
    for rec, padj in zip(pair_records, padj_list):
        rec["padj_bh"] = float(padj)
        rec["significance"] = _stars(float(padj))

    stats_df = pd.DataFrame(pair_records)
    stats_df.to_csv(args.stats_out, sep="\t", index=False)

    plot_p = Path(args.plot_out).resolve()
    obs_tsv = plot_p.parent / "group_observations.tsv"
    long_df[["group", "value"]].to_csv(obs_tsv, sep="\t", index=False)
    stats_p = Path(args.stats_out).resolve()

    # 300-DPI Prism-style publication plot
    apply_publication_style(despine=True, grid_axis="y")
    fig_w = max(6.0, min(11.0, 2.2 + 1.15 * len(groups)))
    fig, ax = plt.subplots(figsize=(fig_w, 5.0), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)

    palette = sns.color_palette("Set2", n_colors=len(groups))
    if args.plot_style == "box_points":
        sns.boxplot(
            data=long_df,
            x="group",
            y="value",
            hue="group",
            order=groups,
            hue_order=groups,
            palette=palette,
            width=0.52,
            showfliers=False,
            legend=False,
            ax=ax,
        )
    elif args.plot_style == "violin_points":
        sns.violinplot(
            data=long_df,
            x="group",
            y="value",
            hue="group",
            order=groups,
            hue_order=groups,
            palette=palette,
            inner="quartile",
            cut=0,
            legend=False,
            ax=ax,
        )
    else:
        means = [r["mean"] for r in desc_rows]
        sems = [r["sem"] for r in desc_rows]
        x_pos = np.arange(len(groups))
        ax.bar(x_pos, means, yerr=sems, capsize=5, color=palette, edgecolor="#1E293B", linewidth=1.0, width=0.58)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(groups)

    sns.stripplot(
        data=long_df,
        x="group",
        y="value",
        order=groups,
        color="#0F172A",
        alpha=0.75,
        size=5.4,
        jitter=0.14,
        ax=ax,
    )

    sig_pairs = [
        (groups.index(r["group_1"]), groups.index(r["group_2"]), r["significance"], r["padj_bh"])
        for r in pair_records
        if r["significance"] != "ns"
    ]
    sig_pairs.sort(key=lambda t: t[3])
    sig_pairs = sig_pairs[:4]

    ymin = float(long_df["value"].min())
    ymax = float(long_df["value"].max())
    yrange = max(ymax - ymin, abs(ymax) * 0.15, 1e-6)
    step = yrange * 0.11
    top_y = ymax + step * 0.6

    for idx_b, (i1, i2, stars, _) in enumerate(sig_pairs):
        y = top_y + idx_b * step
        h = step * 0.28
        ax.plot([i1, i1, i2, i2], [y, y + h, y + h, y], lw=1.2, c="#1E293B")
        ax.text((i1 + i2) / 2.0, y + h + step * 0.05, stars, ha="center", va="bottom", fontsize=10, fontweight="bold", color="#0F172A")

    if sig_pairs:
        ax.set_ylim(top=top_y + (len(sig_pairs) + 0.6) * step)

    y_label = suggested_ylabel if (args.mode == "qpcr_ddct" and args.y_label == "Measured Value") else args.y_label
    ax.set_xlabel("")
    ax.set_ylabel(y_label, fontsize=11.0, fontweight="bold")
    ax.set_title(args.title, fontsize=12.5, fontweight="bold", pad=12)
    if len(groups) > 4:
        plt.setp(ax.get_xticklabels(), rotation=25, ha="right")

    grp_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Wet-Lab Group Comparison Plot."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
obs_df = pd.read_csv(HERE / "group_observations.tsv", sep="\\t")
stats_df = pd.read_csv(HERE / {stats_p.name!r}, sep="\\t")
groups = {groups!r}

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=({fig_w:.2f}, 5.0), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#E2E8F0", lw=0.65, zorder=0)

colors = ["#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F"]
rng = np.random.default_rng(42)
means = [obs_df.loc[obs_df["group"] == g, "value"].mean() for g in groups]
sems = [obs_df.loc[obs_df["group"] == g, "value"].std(ddof=1) / max(1.0, np.sqrt((obs_df["group"] == g).sum())) for g in groups]
x_pos = np.arange(len(groups))
ax.bar(x_pos, means, yerr=sems, capsize=5, color=[colors[i % len(colors)] for i in range(len(groups))], edgecolor="#1E293B", linewidth=1.0, width=0.58, zorder=3)
for i, g in enumerate(groups):
    vals = obs_df.loc[obs_df["group"] == g, "value"].to_numpy()
    ax.scatter(np.full_like(vals, i, dtype=float) + rng.uniform(-0.12, 0.12, len(vals)), vals, color="#0F172A", s=26, alpha=0.78, zorder=4)

sig = stats_df[stats_df["significance"] != "ns"].sort_values("padj_bh").head(4)
ymax = float(obs_df["value"].max())
yrange = max(ymax - float(obs_df["value"].min()), abs(ymax) * 0.15, 1e-6)
step = yrange * 0.11
top_y = ymax + step * 0.6
for k, (_, r) in enumerate(sig.iterrows()):
    i1, i2 = groups.index(r["group_1"]), groups.index(r["group_2"])
    y = top_y + k * step
    h = step * 0.28
    ax.plot([i1, i1, i2, i2], [y, y + h, y + h, y], lw=1.2, c="#1E293B")
    ax.text((i1 + i2) / 2.0, y + h + step * 0.05, str(r["significance"]), ha="center", va="bottom", fontsize=10, fontweight="bold")
if len(sig):
    ax.set_ylim(top=top_y + (len(sig) + 0.6) * step)

ax.set_xticks(x_pos)
ax.set_xticklabels(groups)
ax.set_ylabel({y_label!r}, fontsize=11.0, fontweight="bold")
ax.set_title({args.title!r}, fontsize=12.5, fontweight="bold", pad=12)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=grp_script, close=True)

    summary = {
        "analysis_mode": args.mode,
        "plot_style": args.plot_style,
        "stat_test": args.stat_test,
        "control_group": ctrl_group,
        "group_count": len(groups),
        "total_observations": int(len(long_df)),
        "omnibus_test": omni_name,
        "omnibus_statistic": round(float(omni_stat), 5) if math.isfinite(float(omni_stat)) else None,
        "omnibus_pvalue": float(omni_p) if math.isfinite(float(omni_p)) else None,
        "significant_pairs_fdr_005": sum(1 for r in pair_records if r["padj_bh"] < 0.05),
        "descriptive_stats": desc_rows,
        "pairwise_comparisons": pair_records,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
