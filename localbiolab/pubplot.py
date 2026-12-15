"""Shared publication-grade Matplotlib styling, label repulsion, and reproducible plot export."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Sequence


def apply_publication_style(
    despine: bool = True,
    grid_axis: str | None = "y",
    ax: Any = None,
) -> None:
    """Configure consistent 300-DPI publication typography, spines, and gridlines."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "figure.facecolor": "#FFFFFF",
            "savefig.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.linewidth": 0.95,
            "axes.edgecolor": "#111827",
            "axes.labelcolor": "#0F172A",
            "xtick.color": "#1E293B",
            "ytick.color": "#1E293B",
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.85,
            "ytick.major.width": 0.85,
            "xtick.major.size": 4.0,
            "ytick.major.size": 4.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    if ax is None:
        return

    ax.set_facecolor("#FFFFFF")
    ax.tick_params(colors="#1E293B", labelsize=9.0, direction="out", length=4.0, width=0.85)
    if despine:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#111827")
        ax.spines["bottom"].set_color("#111827")
        ax.spines["left"].set_linewidth(0.95)
        ax.spines["bottom"].set_linewidth(0.95)
    else:
        for side in ("top", "right", "left", "bottom"):
            ax.spines[side].set_visible(True)
            ax.spines[side].set_color("#111827")
            ax.spines[side].set_linewidth(1.0)

    if grid_axis in ("x", "y", "both"):
        ax.set_axisbelow(True)
        ax.grid(
            axis=grid_axis,
            color="#D1D5DB" if not despine else "#E2E8F0",
            linestyle="-",
            linewidth=0.65,
            alpha=0.8,
            zorder=0,
        )
    else:
        ax.grid(False)


def repel_labels(
    ax: Any,
    xs: Sequence[float],
    ys: Sequence[float],
    labels: Sequence[str],
    fontsize: float = 8.0,
    max_iter: int = 80,
    seed_offset_pts: tuple[float, float] = (0.0, 8.0),
    color: str = "#0F172A",
    fontweight: str = "semibold",
) -> None:
    """Place non-overlapping point annotations using deterministic 2D box repulsion."""
    import numpy as np

    n = min(len(xs), len(ys), len(labels))
    if n == 0:
        return

    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    dx_span = max(abs(float(xlim[1]) - float(xlim[0])), 1e-9)
    dy_span = max(abs(float(ylim[1]) - float(ylim[0])), 1e-9)
    x_dir = 1.0 if xlim[1] >= xlim[0] else -1.0
    y_dir = 1.0 if ylim[1] >= ylim[0] else -1.0

    ax_x = np.array([(float(x) - float(xlim[0])) / (float(xlim[1]) - float(xlim[0])) for x in xs[:n]], dtype=float)
    ax_y = np.array([(float(y) - float(ylim[0])) / (float(ylim[1]) - float(ylim[0])) for y in ys[:n]], dtype=float)

    fig_w, fig_h = ax.figure.get_size_inches()
    pos_box = ax.get_position()
    plot_w_pt = max(120.0, float(fig_w) * float(pos_box.width) * 72.0)
    plot_h_pt = max(90.0, float(fig_h) * float(pos_box.height) * 72.0)

    box_w = np.array([max(0.035, (len(str(lbl)) * fontsize * 0.60 + 8.0) / plot_w_pt) for lbl in labels[:n]], dtype=float)
    box_h = np.full(n, max(0.028, (fontsize * 1.35 + 5.0) / plot_h_pt), dtype=float)

    lx = np.clip(ax_x + seed_offset_pts[0] / plot_w_pt, 0.04, 0.96)
    ly = np.clip(ax_y + seed_offset_pts[1] / plot_h_pt, 0.05, 0.95)
    # Slightly alternate initial horizontal nudges for close neighbors
    for idx in range(n):
        lx[idx] = np.clip(lx[idx] + (0.015 if idx % 2 == 0 else -0.015), box_w[idx] * 0.55, 1.0 - box_w[idx] * 0.55)

    for _ in range(max_iter):
        moved = False
        # Label-label repulsion
        for i in range(n):
            for j in range(i + 1, n):
                need_x = 0.5 * (box_w[i] + box_w[j]) + 0.008
                need_y = 0.5 * (box_h[i] + box_h[j]) + 0.006
                ox = need_x - abs(lx[i] - lx[j])
                oy = need_y - abs(ly[i] - ly[j])
                if ox > 0.0 and oy > 0.0:
                    moved = True
                    if oy <= ox:
                        push = 0.52 * oy
                        sgn = 1.0 if ly[i] >= ly[j] else -1.0
                        ly[i] += sgn * push
                        ly[j] -= sgn * push
                    else:
                        push = 0.52 * ox
                        sgn = 1.0 if lx[i] >= lx[j] else -1.0
                        lx[i] += sgn * push
                        lx[j] -= sgn * push

        # Mild anchor repulsion + gentle tether toward original anchor
        for i in range(n):
            need_x = 0.5 * box_w[i] + 0.014
            need_y = 0.5 * box_h[i] + 0.014
            ox = need_x - abs(lx[i] - ax_x[i])
            oy = need_y - abs(ly[i] - ax_y[i])
            if ox > 0.0 and oy > 0.0:
                ly[i] += (0.014 if ly[i] >= ax_y[i] else -0.014)
            lx[i] += 0.06 * (ax_x[i] - lx[i])
            ly[i] += 0.06 * ((ax_y[i] + max(0.025, seed_offset_pts[1] / plot_h_pt)) - ly[i])
            lx[i] = float(np.clip(lx[i], 0.5 * box_w[i] + 0.01, 1.0 - 0.5 * box_w[i] - 0.01))
            ly[i] = float(np.clip(ly[i], 0.5 * box_h[i] + 0.02, 1.0 - 0.5 * box_h[i] - 0.02))
        if not moved:
            break

    for i in range(n):
        tx = float(xlim[0]) + lx[i] * dx_span * x_dir
        ty = float(ylim[0]) + ly[i] * dy_span * y_dir
        ax.annotate(
            str(labels[i]),
            xy=(float(xs[i]), float(ys[i])),
            xytext=(tx, ty),
            ha="center",
            va="center",
            fontsize=fontsize,
            fontweight=fontweight,
            color=color,
            arrowprops={
                "arrowstyle": "-",
                "color": "#64748B",
                "lw": 0.55,
                "shrinkA": 0,
                "shrinkB": 2,
            },
            zorder=7,
        )


def save_publication_figure(
    fig: Any,
    png_path: Path,
    script_code: str | None = None,
    close: bool = True,
) -> dict[str, Path]:
    """Write 300-DPI PNG, editable vector SVG, and optional standalone reproduce_<stem>.py."""
    import matplotlib.pyplot as plt

    png_resolved = Path(png_path).resolve()
    png_resolved.parent.mkdir(parents=True, exist_ok=True)
    svg_path = png_resolved.with_suffix(".svg")

    fig.savefig(png_resolved, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
    fig.savefig(svg_path, facecolor="#FFFFFF", bbox_inches="tight")
    out: dict[str, Path] = {"png": png_resolved, "svg": svg_path}

    if script_code is not None:
        script_path = png_resolved.parent / f"reproduce_{png_resolved.stem}.py"
        clean_code = script_code.rstrip() + "\n"
        script_path.write_text(clean_code, encoding="utf-8")
        out["script"] = script_path

    if close:
        plt.close(fig)
    return out
