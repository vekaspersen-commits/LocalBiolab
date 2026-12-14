"""Non-linear regression fitter for Michaelis-Menten, Hill dose-response, and logistic growth curves."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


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

    for p in (args.params_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(8.6, 5.4), dpi=140)
    palette = ["#2563EB", "#EF4444", "#10B981", "#F59E0B", "#8B5CF6", "#EC4899"]

    tsv_rows = []
    fit_summaries = []
    x_all = df[x_col].dropna().to_numpy(dtype=float)
    x_grid = np.linspace(float(np.min(x_all)), float(np.max(x_all)), 200)

    for idx, yc in enumerate(y_cols):
        sub = df[[x_col, yc]].dropna()
        x_arr = sub[x_col].to_numpy(dtype=float)
        y_arr = sub[yc].to_numpy(dtype=float)
        res = _fit_series(x_arr, y_arr, args.model)
        col = palette[idx % len(palette)]
        ax.scatter(x_arr, y_arr, s=42, color=col, alpha=0.85, label=f"{yc} data")
        ax.plot(x_grid, res["fn"](x_grid), color=col, lw=2.0, label=f"{yc} fit (R2={res['r2']:.3f})")
        row = {"series": yc, "model": args.model, "r_squared": res["r2"], **res["params"], **res["errors"]}
        tsv_rows.append(row)
        fit_summaries.append(row)

    pd.DataFrame(tsv_rows).to_csv(args.params_out, sep="\t", index=False)

    ax.set_xlabel(args.x_label)
    ax.set_ylabel(args.y_label)
    ax.set_title(args.title)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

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
