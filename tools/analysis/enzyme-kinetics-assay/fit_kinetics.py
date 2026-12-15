"""Non-linear regression fitter for Michaelis-Menten, Hill dose-response, and logistic growth curves."""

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
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _mm_model(s: np.ndarray, vmax: float, km: float) -> np.ndarray:
    return (vmax * s) / (km + s)


def _hill_model(x: np.ndarray, bottom: float, top: float, ec50: float, n: float) -> np.ndarray:
    x_pos = np.clip(x, 1e-12, None)
    return bottom + (top - bottom) / (1.0 + np.power(ec50 / x_pos, n))


def _logistic_model(t: np.ndarray, k: float, r: float, y0: float) -> np.ndarray:
    denom = np.clip(y0 + (k - y0) * np.exp(-r * t), 1e-12, None)
    return (k * y0) / denom


def _fit_series(x: np.ndarray, y: np.ndarray, model_type: str) -> dict:
    order = np.argsort(x)
    x_s, y_s = x[order], y[order]

    if model_type == "michaelis_menten":
        vmax0 = float(np.max(y_s)) * 1.1 or 1.0
        km0 = float(np.median(x_s[x_s > 0])) if np.any(x_s > 0) else 1.0
        popt, pcov = curve_fit(_mm_model, x_s, y_s, p0=[vmax0, km0], bounds=([0.0, 1e-9], [np.inf, np.inf]), maxfev=10000)
        y_pred = _mm_model(x_s, *popt)
        names = ["Vmax", "Km"]
        fn = lambda xg: _mm_model(xg, *popt)
    elif model_type == "hill_dose_response":
        b0, t0 = float(np.min(y_s)), float(np.max(y_s))
        pos = x_s[x_s > 0]
        ec0 = float(np.median(pos)) if len(pos) else 1.0
        popt, pcov = curve_fit(
            _hill_model,
            x_s,
            y_s,
            p0=[b0, t0, ec0, 1.0],
            bounds=([-np.inf, -np.inf, 1e-12, 0.1], [np.inf, np.inf, np.inf, 10.0]),
            maxfev=15000,
        )
        y_pred = _hill_model(x_s, *popt)
        names = ["Bottom", "Top", "EC50", "HillSlope"]
        fn = lambda xg: _hill_model(xg, *popt)
    else:
        k0 = float(np.max(y_s)) * 1.05 or 1.0
        y0_0 = float(max(1e-4, np.min(y_s)))
        r0 = 0.5 / max(1e-3, float(np.max(x_s) - np.min(x_s)))
        popt, pcov = curve_fit(
            _logistic_model,
            x_s,
            y_s,
            p0=[k0, r0, y0_0],
            bounds=([1e-6, 1e-6, 1e-8], [np.inf, np.inf, np.inf]),
            maxfev=15000,
        )
        y_pred = _logistic_model(x_s, *popt)
        names = ["CarryingCapacity_K", "GrowthRate_r", "Initial_Y0"]
        fn = lambda xg: _logistic_model(xg, *popt)

    perr = np.sqrt(np.diag(pcov)) if np.all(np.isfinite(pcov)) else np.zeros_like(popt)
    ss_res = float(np.sum((y_s - y_pred) ** 2))
    ss_tot = float(np.sum((y_s - np.mean(y_s)) ** 2))
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0

    params = {name: round(float(val), 5) for name, val in zip(names, popt)}
    errors = {f"{name}_se": round(float(err), 5) for name, err in zip(names, perr)}
    return {"params": params, "errors": errors, "r2": round(r2, 5), "fn": fn}


def main() -> int:
    parser = argparse.ArgumentParser(description="Fit enzyme kinetics, Hill dose-response, or growth curves.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--params-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--model", default="michaelis_menten", choices=["michaelis_menten", "hill_dose_response", "logistic_growth"])
    parser.add_argument("--x-col", default="auto")
    parser.add_argument("--x-label", default="Substrate Concentration (mM)")
    parser.add_argument("--y-label", default="Initial Velocity (uM/min)")
    parser.add_argument("--title", default="Enzyme Kinetics Fit")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    sep = "," if in_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(in_path, sep=sep)
    if df.shape[1] < 2:
        df = pd.read_csv(in_path, sep=None, engine="python")

    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    num_cols = [c for c in df.columns if df[c].notna().sum() >= 3]
    if len(num_cols) < 2:
        raise ValueError("Assay table needs at least 2 numeric columns (X and at least one Y response).")

    if args.x_col.strip() and args.x_col.strip().lower() != "auto":
        x_col = args.x_col.strip()
        if x_col not in num_cols:
            raise ValueError(f"X column {x_col!r} not found in numeric columns {num_cols}.")
    else:
        x_col = num_cols[0]
    y_cols = [c for c in num_cols if c != x_col]

    plot_p = Path(args.plot_out).resolve()
    for p in (args.params_out, plot_p, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    apply_publication_style(despine=True, grid_axis="both")
    is_mm = args.model == "michaelis_menten"
    if is_mm:
        fig, (ax, ax_lb) = plt.subplots(1, 2, figsize=(11.4, 5.0), dpi=300, facecolor="#FFFFFF")
        apply_publication_style(despine=True, grid_axis="both", ax=ax)
        apply_publication_style(despine=True, grid_axis="both", ax=ax_lb)
    else:
        fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=300, facecolor="#FFFFFF")
        apply_publication_style(despine=True, grid_axis="both", ax=ax)
        ax_lb = None

    palette = ["#2563EB", "#DC2626", "#059669", "#D97706", "#7C3AED", "#DB2777"]
    tsv_rows = []
    fit_summaries = []
    raw_rows = []
    curve_rows = []
    x_all = df[x_col].dropna().to_numpy(dtype=float)
    x_grid = np.linspace(float(np.min(x_all)), float(np.max(x_all)), 200)

    for idx, yc in enumerate(y_cols):
        sub = df[[x_col, yc]].dropna()
        x_arr = sub[x_col].to_numpy(dtype=float)
        y_arr = sub[yc].to_numpy(dtype=float)
        res = _fit_series(x_arr, y_arr, args.model)
        col = palette[idx % len(palette)]
        y_fit_grid = res["fn"](x_grid)
        ax.scatter(x_arr, y_arr, s=48, color=col, alpha=0.88, edgecolors="#FFFFFF", linewidths=0.6, label=f"{yc} data", zorder=4)
        ax.plot(x_grid, y_fit_grid, color=col, lw=2.0, label=f"{yc} fit ($R^2$={res['r2']:.3f})", zorder=3)
        if is_mm and ax_lb is not None:
            vmax_v, km_v = res["params"]["Vmax"], res["params"]["Km"]
            ax.axhline(vmax_v, color=col, ls=":", lw=1.0, alpha=0.65)
            ax.axvline(km_v, color=col, ls="--", lw=1.0, alpha=0.65)
            pos_mask = (x_arr > 0) & (y_arr > 0)
            if np.any(pos_mask):
                inv_x = 1.0 / x_arr[pos_mask]
                inv_y = 1.0 / y_arr[pos_mask]
                ax_lb.scatter(inv_x, inv_y, s=42, color=col, alpha=0.88, edgecolors="#FFFFFF", linewidths=0.5, label=yc, zorder=4)
                xg_lb = np.linspace(0.0, float(np.max(inv_x)) * 1.1, 80)
                ax_lb.plot(xg_lb, (km_v / max(vmax_v, 1e-12)) * xg_lb + (1.0 / max(vmax_v, 1e-12)), color=col, lw=1.6, zorder=3)

        for xv, yv in zip(x_arr, y_arr):
            raw_rows.append({"series": yc, "x": float(xv), "y": float(yv)})
        for xv, yv in zip(x_grid, y_fit_grid):
            curve_rows.append({"series": yc, "x": float(xv), "y_fit": float(yv)})
        row = {"series": yc, "model": args.model, "r_squared": res["r2"], **res["params"], **res["errors"]}
        tsv_rows.append(row)
        fit_summaries.append(row)

    pd.DataFrame(tsv_rows).to_csv(args.params_out, sep="\t", index=False)
    pd.DataFrame(raw_rows).to_csv(plot_p.parent / "kinetics_data.tsv", sep="\t", index=False)
    pd.DataFrame(curve_rows).to_csv(plot_p.parent / "kinetics_curves.tsv", sep="\t", index=False)

    ax.set_xlabel(args.x_label, fontsize=11.0, fontweight="bold")
    ax.set_ylabel(args.y_label, fontsize=11.0, fontweight="bold")
    ax.set_title(args.title, fontsize=12.0, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.4)

    if ax_lb is not None:
        ax_lb.set_xlabel("1 / [S]", fontsize=11.0, fontweight="bold")
        ax_lb.set_ylabel("1 / v0", fontsize=11.0, fontweight="bold")
        ax_lb.set_title("Lineweaver-Burk Double-Reciprocal Diagnostic", fontsize=11.5, fontweight="bold", pad=10)
        ax_lb.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.4)

    kin_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for Enzyme Kinetics / Dose-Response Curve Fitting."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
raw_df = pd.read_csv(HERE / "kinetics_data.tsv", sep="\\t")
curve_df = pd.read_csv(HERE / "kinetics_curves.tsv", sep="\\t")
params_df = pd.read_csv(HERE / {Path(args.params_out).name!r}, sep="\\t")

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
is_mm = {is_mm!r}
fig, axes = plt.subplots(1, 2 if is_mm else 1, figsize=(11.4 if is_mm else 8.6, 5.0), dpi=300, facecolor="#FFFFFF")
ax = axes[0] if is_mm else axes
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(True, color="#E2E8F0", lw=0.65, zorder=0)

palette = ["#2563EB", "#DC2626", "#059669", "#D97706", "#7C3AED", "#DB2777"]
for i, (_, pr) in enumerate(params_df.iterrows()):
    s = pr["series"]
    col = palette[i % len(palette)]
    sub_r = raw_df[raw_df["series"] == s]
    sub_c = curve_df[curve_df["series"] == s]
    ax.scatter(sub_r["x"], sub_r["y"], s=48, color=col, edgecolors="#FFFFFF", linewidths=0.6, label=f"{{s}} data", zorder=4)
    ax.plot(sub_c["x"], sub_c["y_fit"], color=col, lw=2.0, label=f"{{s}} fit (R2={{pr['r_squared']:.3f}})", zorder=3)
    if is_mm:
        ax_lb = axes[1]
        ax_lb.spines["top"].set_visible(False)
        ax_lb.spines["right"].set_visible(False)
        ax_lb.grid(True, color="#E2E8F0", lw=0.65, zorder=0)
        pos = sub_r[(sub_r["x"] > 0) & (sub_r["y"] > 0)]
        if len(pos):
            ax_lb.scatter(1.0 / pos["x"], 1.0 / pos["y"], s=42, color=col, edgecolors="#FFFFFF", label=s)
        ax_lb.set_xlabel("1 / [S]", fontsize=11.0, fontweight="bold")
        ax_lb.set_ylabel("1 / v0", fontsize=11.0, fontweight="bold")
        ax_lb.set_title("Lineweaver-Burk Diagnostic", fontsize=11.5, fontweight="bold")

ax.set_xlabel({args.x_label!r}, fontsize=11.0, fontweight="bold")
ax.set_ylabel({args.y_label!r}, fontsize=11.0, fontweight="bold")
ax.set_title({args.title!r}, fontsize=12.0, fontweight="bold")
ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.4)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=kin_script, close=True)

    summary = {
        "model_type": args.model,
        "x_column": x_col,
        "series_count": len(fit_summaries),
        "fits": fit_summaries,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
