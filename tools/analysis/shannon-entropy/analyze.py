"""Per-residue sequence-weighted Shannon entropy conservation scorer and 300-DPI plotter."""

from __future__ import annotations

from collections import Counter
import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure  # noqa: E402

_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_IDX = {aa: idx for idx, aa in enumerate(_AA_ORDER)}
_GAP_IDX = 20
_LOG2_20 = math.log2(20.0)
_REGION_COLORS = ("#7B3F8D", "#2B5BA8", "#386B2C", "#9CD03B")
_GAP_CHARS = frozenset("-. \t\r\n")
_CHEM_COLORS = {
    "K": "#2563EB", "R": "#2563EB", "H": "#60A5FA",
    "D": "#DC2626", "E": "#DC2626",
    "S": "#10B981", "T": "#10B981", "N": "#10B981", "Q": "#10B981", "C": "#14B8A6",
    "A": "#F59E0B", "V": "#F59E0B", "I": "#F59E0B", "L": "#F59E0B", "M": "#F59E0B",
    "F": "#D97706", "W": "#D97706", "Y": "#D97706", "P": "#64748B", "G": "#475569",
    "U": "#DC2626",
}


def parse_alignment(text: str) -> list[tuple[str, str]]:
    lines = text.splitlines()
    non_empty = [ln.strip() for ln in lines if ln.strip()]
    if not non_empty:
        return []
    first = non_empty[0]
    if first.startswith(">"):
        records: list[tuple[str, str]] = []
        cur: str | None = None
        chunks: list[str] = []
        for raw in lines:
            st = raw.strip()
            if not st:
                continue
            if st.startswith(">"):
                if cur is not None:
                    records.append((cur, "".join(chunks)))
                cur = st[1:].strip().split()[0] if st[1:].strip() else f"seq_{len(records) + 1}"
                chunks = []
            elif cur is not None:
                chunks.append(st)
        if cur is not None:
            records.append((cur, "".join(chunks)))
        return records
    if first.upper().startswith("# STOCKHOLM"):
        order: list[str] = []
        parts_map: dict[str, list[str]] = {}
        for raw in lines:
            st = raw.strip()
            if not st or st.startswith("#") or st == "//":
                continue
            sp = st.split()
            if len(sp) >= 2:
                if sp[0] not in parts_map:
                    order.append(sp[0])
                    parts_map[sp[0]] = []
                parts_map[sp[0]].append("".join(sp[1:]))
        return [(sid, "".join(parts_map[sid])) for sid in order]
    if first.upper().startswith("CLUSTAL"):
        order = []
        parts_map = {}
        for raw in lines[1:]:
            if not raw.strip() or raw[0].isspace():
                continue
            sp = raw.strip().split()
            if len(sp) >= 2:
                if sp[0] not in parts_map:
                    order.append(sp[0])
                    parts_map[sp[0]] = []
                parts_map[sp[0]].append(sp[1])
        return [(sid, "".join(parts_map[sid])) for sid in order]
    return []


def analyze_consensus(records: list[tuple[str, str]], threshold: float = 0.5) -> tuple[str, list[dict[str, Any]], bool]:
    width = max(len(s) for _, s in records)
    n_seqs = len(records)
    sample = "".join(ch for _, s in records[:50] for ch in s.upper() if ch.isalpha())
    is_dna = bool(sample) and (sum(1 for c in sample if c in "ACGTUN") / len(sample)) >= 0.90
    max_bits = 2.0 if is_dna else math.log2(20.0)
    ambig = "N" if is_dna else "X"

    consensus_chars: list[str] = []
    cols: list[dict[str, Any]] = []
    for c in range(width):
        counts: Counter[str] = Counter()
        gaps = 0
        for _, seq in records:
            ch = seq[c].upper() if c < len(seq) else "-"
            if ch in _GAP_CHARS:
                gaps += 1
            else:
                counts[ch] += 1
        non_gap = n_seqs - gaps
        gap_pct = 100.0 * gaps / max(1, n_seqs)
        if non_gap == 0:
            cols.append({
                "col": c + 1, "consensus": "-", "top_residue": "-",
                "top_freq": 0.0, "info_bits": 0.0, "gap_pct": round(gap_pct, 2),
                "top3": "-", "_stacks": [],
            })
            continue
        top_res, top_cnt = counts.most_common(1)[0]
        top_freq = top_cnt / non_gap
        entropy = -sum((cnt / non_gap) * math.log2(cnt / non_gap) for cnt in counts.values() if cnt > 0)
        info_bits = max(0.0, max_bits - entropy) * (non_gap / max(1, n_seqs))
        call = top_res if top_freq >= threshold - 1e-6 else ambig
        if gap_pct <= 50.0:
            consensus_chars.append(call)
        top3 = ", ".join(f"{aa}:{100.0*cnt/non_gap:.0f}%" for aa, cnt in counts.most_common(3))
        stacks = [(aa, (cnt / non_gap) * info_bits) for aa, cnt in reversed(counts.most_common(4))]
        cols.append({
            "col": c + 1, "consensus": call, "top_residue": top_res,
            "top_freq": round(top_freq, 3), "info_bits": round(info_bits, 3),
            "gap_pct": round(gap_pct, 2), "top3": top3, "_stacks": stacks,
        })
    return "".join(consensus_chars), cols, is_dna


def _parse_fasta(path: Path) -> list[tuple[str, str]]:
    return parse_alignment(path.read_text(encoding="utf-8", errors="replace"))


def _encode_msa(records: list[tuple[str, str]]):
    import numpy as np
    num_seqs = len(records)
    width = max(len(seq) for _, seq in records)
    mat = np.full((num_seqs, width), _GAP_IDX, dtype=np.int16)
    for r, (_, seq) in enumerate(records):
        for c, ch in enumerate(seq.upper()):
            mat[r, c] = _AA_TO_IDX.get(ch, _GAP_IDX)
    return mat


def _compute_sequence_weights(mat, threshold: float):
    import numpy as np
    n_seqs, n_cols = mat.shape
    if n_seqs <= 1 or n_cols == 0 or threshold >= 1.0:
        weights = np.ones(n_seqs, dtype=np.float64)
        return weights, float(n_seqs)

    cutoff = threshold * n_cols
    ref_mat = mat if n_seqs <= 2500 else mat[:2500]
    weights = np.empty(n_seqs, dtype=np.float64)
    chunk = 256
    for start in range(0, n_seqs, chunk):
        block = mat[start : start + chunk]
        matches = (block[:, None, :] == ref_mat[None, :, :]).sum(axis=2)
        neighbors = np.maximum(1, (matches >= cutoff).sum(axis=1))
        if n_seqs > 2500:
            neighbors = np.maximum(1.0, neighbors * (n_seqs / 2500.0))
        weights[start : start + chunk] = 1.0 / neighbors
    return weights, float(weights.sum())


def _classify(gap_frac: float, cons: float, conserved_cutoff: float, max_gap: float) -> str:
    if gap_frac > max_gap:
        return "Gappy"
    if cons >= conserved_cutoff:
        return "Highly Conserved"
    if cons >= 0.45:
        return "Moderately Conserved"
    return "Variable"


def _region_colors(n_cols: int) -> tuple[list[str], list[tuple[str, str]]]:
    """Assign 4 biological region colors (purple -> blue -> green -> lime) along the sequence."""
    b1 = max(1, int(round(0.12 * n_cols)))
    b2 = max(b1 + 1, int(round(0.45 * n_cols)))
    b3 = max(b2 + 1, int(round(0.90 * n_cols)))
    cols: list[str] = []
    for i in range(n_cols):
        if i < b1:
            cols.append(_REGION_COLORS[0])
        elif i < b2:
            cols.append(_REGION_COLORS[1])
        elif i < b3:
            cols.append(_REGION_COLORS[2])
        else:
            cols.append(_REGION_COLORS[3])
    legend_items = [
        (_REGION_COLORS[0], f"N-Term (1-{b1})"),
        (_REGION_COLORS[1], f"Region II ({b1 + 1}-{b2})"),
        (_REGION_COLORS[2], f"Core ({b2 + 1}-{b3})"),
        (_REGION_COLORS[3], f"C-Term ({b3 + 1}-{max(b3 + 1, n_cols)})"),
    ]
    return cols, legend_items


def _build_repro_script(
    table_name: str,
    png_name: str,
    svg_name: str,
    color_scheme: str,
    conserved_cutoff: float,
    max_gap: float,
    n_seqs: int,
    m_eff: float,
) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Per-Position Shannon Entropy Bar Plot.

Generated by LocalBiolab. Requires only Python packages:
    pip install matplotlib numpy

Run inside this result folder:
    python reproduce_{Path(png_name).stem}.py
"""

import math
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

# 1. Load residue-level Shannon entropy & conservation scores
HERE = Path(__file__).resolve().parent
TABLE_TSV = HERE / {table_name!r}

positions, entropies, cons_scores, gap_fracs = [], [], [], []
with TABLE_TSV.open("r", encoding="utf-8") as fh:
    _ = fh.readline()
    for line in fh:
        cols = line.rstrip("\\n").split("\\t")
        if len(cols) >= 6:
            positions.append(int(cols[0]))
            gap_fracs.append(float(cols[3]))
            entropies.append(float(cols[4]))
            cons_scores.append(float(cols[5]))

pos_arr = np.asarray(positions, dtype=int)
ent_arr = np.asarray(entropies, dtype=float)
cons_arr = np.asarray(cons_scores, dtype=float)
gap_arr = np.asarray(gap_fracs, dtype=float)
n_cols = len(pos_arr)

# 2. Configure clean scientific figure styling
plt.rcParams.update({{
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.linewidth": 0.95,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "svg.fonttype": "none",
}})

fig, ax = plt.subplots(figsize=(11.2, 4.8), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis="y", color="#EAECEF", linestyle="-", linewidth=0.65, zorder=0)

# 3. Color bars either by sequence region or by conservation threshold
scheme = {color_scheme!r}
if scheme == "conservation_threshold":
    is_cons = (cons_arr >= {conserved_cutoff}) & (gap_arr <= {max_gap})
    is_gap = gap_arr > {max_gap}
    bar_colors = np.where(is_cons, "#1B9E77", np.where(is_gap, "#94A3B8", "#2B5BA8"))
    handles = [
        Patch(facecolor="#1B9E77", label="Highly Conserved (>= {conserved_cutoff:.2f})"),
        Patch(facecolor="#2B5BA8", label="Moderately Conserved / Variable"),
        Patch(facecolor="#94A3B8", label="High Gap (> {max_gap * 100:.0f}%)"),
    ]
else:
    palette = ["#7B3F8D", "#2B5BA8", "#386B2C", "#9CD03B"]
    b1 = max(1, int(round(0.12 * n_cols)))
    b2 = max(b1 + 1, int(round(0.45 * n_cols)))
    b3 = max(b2 + 1, int(round(0.90 * n_cols)))
    bar_colors = [
        palette[0] if i < b1 else palette[1] if i < b2 else palette[2] if i < b3 else palette[3]
        for i in range(n_cols)
    ]
    handles = [
        Patch(facecolor=palette[0], label=f"N-Term (1-{{b1}})"),
        Patch(facecolor=palette[1], label=f"Region II ({{b1 + 1}}-{{b2}})"),
        Patch(facecolor=palette[2], label=f"Core ({{b2 + 1}}-{{b3}})"),
        Patch(facecolor=palette[3], label=f"C-Term ({{b3 + 1}}-{{max(b3 + 1, n_cols)}})"),
    ]

ax.bar(pos_arr, ent_arr, width=0.72, color=bar_colors, edgecolor="none", zorder=3)

ymax = min(4.5, max(2.5, math.ceil(max(float(ent_arr.max()) * 1.12, 0.5) * 2.0) / 2.0))
yticks = np.arange(0.0, ymax + 0.01, 0.5)
ax.set_yticks(yticks)
ax.set_ylim(0.0, ymax)

tick_step = 10 if n_cols <= 280 else (20 if n_cols <= 600 else 50)
xticks = [p for p in pos_arr if p == 1 or p % tick_step == 0]
ax.set_xticks(xticks)
ax.set_xlim(max(0.0, float(pos_arr[0]) - 1.5), float(pos_arr[-1]) + 1.5)

ax.set_ylabel("Shannon Entropy", fontsize=13.0, fontweight="bold", labelpad=8)
ax.set_xlabel("Positions", fontsize=13.0, fontweight="bold", labelpad=8)
ax.set_title("Per-Position Shannon Entropy ({n_seqs} seqs, M_eff = {m_eff:.1f})", fontsize=12.0, fontweight="bold", pad=10)
ax.legend(handles=handles, loc="upper right", ncol=len(handles), frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2)

fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
print(f"Saved {{HERE / {png_name!r}}} and {{HERE / {svg_name!r}}}")
'''


def _render_entropy_plot(
    plot_out: Path,
    table_out: Path,
    positions,
    entropies,
    cons_scores,
    gap_fracs,
    conserved_cutoff: float,
    max_gap: float,
    color_scheme: str,
    n_seqs: int,
    m_eff: float,
) -> None:
    """Render a 300-DPI single-panel publication Shannon Entropy bar plot matching reference style."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    import numpy as np

    apply_publication_style(despine=True, grid_axis="y")
    fig, ax = plt.subplots(figsize=(11.2, 4.8), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)
    ax.grid(axis="y", color="#EAECEF", linestyle="-", linewidth=0.65, zorder=0)

    n_cols = len(positions)
    if color_scheme == "conservation_threshold":
        is_cons = (cons_scores >= conserved_cutoff) & (gap_fracs <= max_gap)
        is_gap = gap_fracs > max_gap
        bar_colors = np.where(is_cons, "#1B9E77", np.where(is_gap, "#94A3B8", "#2B5BA8"))
        handles = [
            Patch(facecolor="#1B9E77", label=f"Highly Conserved (≥ {conserved_cutoff:.2f})"),
            Patch(facecolor="#2B5BA8", label="Variable / Moderate"),
            Patch(facecolor="#94A3B8", label=f"High Gap (> {max_gap * 100:.0f}%)"),
        ]
    else:
        bar_colors, legend_items = _region_colors(n_cols)
        handles = [Patch(facecolor=col, label=lbl) for col, lbl in legend_items]

    ax.bar(
        positions,
        entropies,
        width=0.72,
        color=bar_colors,
        edgecolor="none",
        zorder=3,
    )

    max_e = float(np.max(entropies)) if len(entropies) else 0.0
    ymax = min(4.5, max(2.5, math.ceil(max(max_e * 1.12, 0.5) * 2.0) / 2.0))
    yticks = np.arange(0.0, ymax + 0.01, 0.5)
    ax.set_yticks(yticks)
    ax.set_ylim(0.0, ymax)

    tick_step = 10 if n_cols <= 280 else (20 if n_cols <= 600 else 50)
    if n_cols > 0:
        xticks = [int(p) for p in positions if int(p) == 1 or int(p) % tick_step == 0]
        ax.set_xticks(xticks)
        ax.set_xlim(max(0.0, float(positions[0]) - 1.5), float(positions[-1]) + 1.5)

    ax.set_ylabel("Shannon Entropy", color="#0F172A", fontsize=13.0, fontweight="bold", labelpad=8)
    ax.set_xlabel("Positions", color="#0F172A", fontsize=13.0, fontweight="bold", labelpad=8)
    ax.set_title(
        f"Per-Position Shannon Entropy ({n_seqs} seqs, M_eff = {m_eff:.1f})",
        color="#0F172A",
        fontsize=12.0,
        fontweight="bold",
        pad=10,
    )
    ax.legend(
        handles=handles,
        loc="upper right",
        ncol=len(handles),
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#CBD5E1",
        fontsize=8.2,
    )

    script_code = _build_repro_script(
        table_name=table_out.name,
        png_name=plot_out.name,
        svg_name=plot_out.with_suffix(".svg").name,
        color_scheme=color_scheme,
        conserved_cutoff=conserved_cutoff,
        max_gap=max_gap,
        n_seqs=n_seqs,
        m_eff=m_eff,
    )
    save_publication_figure(fig, plot_out, script_code=script_code, close=True)


def _render_logo_plot(
    logo_out: Path,
    table_out: Path,
    cols: list[dict[str, Any]],
    is_dna: bool,
    window_start: int,
    window_len: int,
    n_seqs: int,
) -> None:
    """Render MSA information-content sequence logo + standalone reproduction script."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s_idx = min(max(0, window_start - 1), max(0, len(cols) - 1))
    win = cols[s_idx : s_idx + max(10, window_len)]
    max_bits = 2.0 if is_dna else 4.32

    apply_publication_style(despine=True, grid_axis="y")
    fig, ax = plt.subplots(figsize=(max(9.8, 0.20 * len(win) + 2.2), 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)

    logo_engine = "matplotlib_fallback"
    try:
        import logomaker
        import pandas as pd

        alphabet = sorted({aa for col in win for aa, h in col["_stacks"] if h >= 0.01})
        if win and alphabet:
            rows_lm: list[dict[str, float]] = []
            idx_pos: list[int] = []
            for col in win:
                r_map = {a: 0.0 for a in alphabet}
                for aa, h in col["_stacks"]:
                    if aa in r_map:
                        r_map[aa] = float(h)
                rows_lm.append(r_map)
                idx_pos.append(int(col["col"]))
            info_df = pd.DataFrame(rows_lm, index=idx_pos)
            scheme = "colorblind_safe" if is_dna else "chemistry"
            logomaker.Logo(info_df, ax=ax, color_scheme=scheme, shade_below=0.0, fade_below=0.0)
            logo_engine = "logomaker"
    except Exception:
        logo_engine = "matplotlib_fallback"

    if logo_engine != "logomaker":
        for col in win:
            x = col["col"]
            bottom = 0.0
            for aa, height in col["_stacks"]:
                if height < 0.05:
                    continue
                color = _CHEM_COLORS.get(aa, "#64748B")
                ax.bar(x, height, bottom=bottom, width=0.84, color=color, edgecolor="#FFFFFF", linewidth=0.45, alpha=0.22, zorder=2)
                ax.text(
                    x, bottom + height * 0.5, aa,
                    ha="center", va="center", color=color, fontweight="bold",
                    fontsize=max(6.5, min(14.5, height * 4.4)), zorder=4,
                )
                bottom += height

    ax.set_xlim((win[0]["col"] - 0.8) if win else 0.0, (win[-1]["col"] + 0.8) if win else 10.0)
    ax.set_ylim(0.0, max_bits)
    ax.set_xlabel("Alignment Column", fontsize=11.0, fontweight="bold")
    ax.set_ylabel("Information Content (bits)", fontsize=11.0, fontweight="bold")
    ax.set_title(f"MSA Conservation Logo ({n_seqs} seqs | cols {win[0]['col']}-{win[-1]['col']})" if win else "MSA Conservation Logo", fontsize=11.5, fontweight="bold", pad=10)

    logo_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the MSA Conservation Sequence Logo."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
with (HERE / {table_out.name!r}).open("r", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\\t"))

win = rows[{s_idx}:{s_idx + max(10, window_len)}]
CHEM = {_CHEM_COLORS!r}
plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(max(9.8, 0.20 * len(win) + 2.2), 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#E2E8F0", lw=0.65, zorder=0)
for r in win:
    pos = int(r["pos"]); aa = r["consensus_aa"]
    bits = max(0.0, {max_bits:.2f} - float(r["shannon_entropy_bits"])) * (1.0 - float(r["gap_fraction"]))
    if bits >= 0.05 and aa != "-":
        col = CHEM.get(aa, "#2B5BA8")
        ax.bar(pos, bits, width=0.84, color=col, alpha=0.22, zorder=2)
        ax.text(pos, bits * 0.5, aa, ha="center", va="center", color=col, fontweight="bold", fontsize=max(6.5, min(14.5, bits * 4.4)))
ax.set_ylim(0.0, {max_bits:.2f})
ax.set_xlabel("Alignment Column", fontsize=11.0, fontweight="bold")
ax.set_ylabel("Information Content (bits)", fontsize=11.0, fontweight="bold")
ax.set_title("MSA Conservation Logo ({n_seqs} seqs)", fontsize=11.5, fontweight="bold")
fig.savefig(HERE / {logo_out.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {logo_out.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, logo_out, script_code=logo_script, close=True)
    return logo_engine


def analyze_entropy(
    alignment_path: Path,
    table_out: Path,
    plot_out: Path,
    summary_out: Path,
    reweight_threshold: float = 0.8,
    conserved_cutoff: float = 0.72,
    max_gap: float = 0.5,
    color_scheme: str = "sequence_regions",
    consensus_out: Path | None = None,
    logo_out: Path | None = None,
    consensus_threshold: float = 0.5,
    logo_window_start: int = 1,
    logo_window_len: int = 60,
) -> dict[str, Any]:
    """Compute sequence-weighted Shannon entropy, consensus FASTA, and sequence logo."""
    import numpy as np

    records = _parse_fasta(alignment_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {alignment_path}.")

    mat = _encode_msa(records)
    n_seqs, n_cols = mat.shape
    weights, m_eff = _compute_sequence_weights(mat, reweight_threshold)

    entropies = np.zeros(n_cols, dtype=np.float64)
    gap_fracs = np.zeros(n_cols, dtype=np.float64)
    cons_scores = np.zeros(n_cols, dtype=np.float64)
    ref_aas: list[str] = []
    consensus_aas: list[str] = []
    ref_seq_raw = records[0][1]

    for col in range(n_cols):
        col_states = mat[:, col]
        g_w = float(weights[col_states == _GAP_IDX].sum()) / m_eff
        gap_fracs[col] = g_w
        non_gap_mask = col_states < 20
        aa_counts = np.bincount(col_states[non_gap_mask], weights=weights[non_gap_mask], minlength=20)
        total_ng = float(aa_counts.sum())
        if total_ng <= 1e-12:
            h_bits = _LOG2_20
            cons_aa = "-"
        else:
            probs = aa_counts[aa_counts > 0] / total_ng
            h_bits = float(-np.sum(probs * np.log2(probs)))
            cons_aa = _AA_ORDER[int(np.argmax(aa_counts))]
        entropies[col] = max(0.0, h_bits)
        cons_scores[col] = max(0.0, min(1.0, (1.0 - g_w) * (1.0 - h_bits / _LOG2_20)))
        ref_aas.append(ref_seq_raw[col].upper() if col < len(ref_seq_raw) else "-")
        consensus_aas.append(cons_aa)

    table_out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification"]
    ranked: list[dict[str, Any]] = []
    for col in range(n_cols):
        cls = _classify(float(gap_fracs[col]), float(cons_scores[col]), conserved_cutoff, max_gap)
        lines.append(
            f"{col + 1}\t{ref_aas[col]}\t{consensus_aas[col]}\t"
            f"{gap_fracs[col]:.4f}\t{entropies[col]:.4f}\t{cons_scores[col]:.4f}\t{cls}"
        )
        ranked.append(
            {
                "pos": col + 1,
                "ref_aa": ref_aas[col],
                "consensus_aa": consensus_aas[col],
                "gap_fraction": round(float(gap_fracs[col]), 4),
                "shannon_entropy_bits": round(float(entropies[col]), 4),
                "conservation_score": round(float(cons_scores[col]), 4),
                "classification": cls,
            }
        )
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    positions = np.arange(1, n_cols + 1, dtype=np.int32)
    _render_entropy_plot(
        plot_out=plot_out,
        table_out=table_out,
        positions=positions,
        entropies=entropies,
        cons_scores=cons_scores,
        gap_fracs=gap_fracs,
        conserved_cutoff=conserved_cutoff,
        max_gap=max_gap,
        color_scheme=color_scheme,
        n_seqs=n_seqs,
        m_eff=m_eff,
    )

    consensus_str, logo_cols, is_dna = analyze_consensus(records, threshold=consensus_threshold)
    if consensus_out is not None:
        consensus_out.parent.mkdir(parents=True, exist_ok=True)
        wrapped = "\n".join(consensus_str[i : i + 80] for i in range(0, len(consensus_str), 80))
        consensus_out.write_text(f">msa_consensus threshold={consensus_threshold:.2f} seqs={n_seqs}\n{wrapped}\n", encoding="utf-8")
    logo_engine = "none"
    if logo_out is not None:
        logo_engine = _render_logo_plot(logo_out, table_out, logo_cols, is_dna, logo_window_start, logo_window_len, n_seqs) or "matplotlib_fallback"

    ranked_sorted = sorted(ranked, key=lambda r: r["conservation_score"], reverse=True)
    summary = {
        "engine": logo_engine,
        "reference_sequence": records[0][0],
        "sequence_count": n_seqs,
        "effective_sequences_meff": round(m_eff, 2),
        "alignment_columns": n_cols,
        "consensus_length": len(consensus_str),
        "highly_conserved_count": sum(
            1 for r in ranked if r["conservation_score"] >= conserved_cutoff and r["gap_fraction"] <= max_gap
        ),
        "top_conserved_positions": ranked_sorted[:20],
    }
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Per-residue Shannon entropy, consensus & sequence logo analyzer.")
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--consensus-out", default="")
    parser.add_argument("--logo-out", default="")
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--seq-type", choices=["protein", "dna"], default="protein")
    parser.add_argument("--reweight-threshold", type=float, default=0.8)
    parser.add_argument("--conserved-cutoff", type=float, default=0.72)
    parser.add_argument("--max-gap", type=float, default=0.5)
    parser.add_argument("--color-scheme", choices=["sequence_regions", "conservation_threshold"], default="sequence_regions")
    parser.add_argument("--consensus-threshold", type=float, default=0.5)
    parser.add_argument("--logo-window-start", type=int, default=1)
    parser.add_argument("--logo-window-len", type=int, default=60)
    args = parser.parse_args()

    analyze_entropy(
        alignment_path=args.alignment,
        table_out=args.table_out,
        plot_out=args.plot_out,
        summary_out=args.summary_out,
        reweight_threshold=args.reweight_threshold,
        conserved_cutoff=args.conserved_cutoff,
        max_gap=args.max_gap,
        color_scheme=args.color_scheme,
        consensus_out=Path(args.consensus_out) if args.consensus_out else None,
        logo_out=Path(args.logo_out) if args.logo_out else None,
        consensus_threshold=args.consensus_threshold,
        logo_window_start=args.logo_window_start,
        logo_window_len=args.logo_window_len,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
