"""Unified protein physicochemical properties, solubility/aggregation, and Sec/TM topology profiler."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

try:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis as _BioProteinAnalysis
except ImportError:  # pragma: no cover - fallback when host Python lacks biopython
    _BioProteinAnalysis = None  # type: ignore[assignment]

_STD_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY")

_AA_MASS: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018, "X": 110.0,
}
_KD_HYDROPATHY: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
_SOL_SCALE: dict[str, float] = {
    "D": 1.65, "E": 1.60, "K": 1.50, "R": 1.40,
    "N": 0.90, "Q": 0.85, "S": 0.70, "T": 0.45,
    "P": 0.55, "G": 0.25, "H": 0.40, "A": -0.25,
    "C": -0.60, "M": -0.75, "Y": -0.95, "V": -1.30,
    "L": -1.45, "I": -1.55, "F": -1.65, "W": -1.80,
}
_PKA_POS = {"K": 10.5, "R": 12.4, "H": 6.0}
_PKA_NEG = {"D": 3.9, "E": 4.2, "C": 8.3, "Y": 10.1}
_PKA_NTERM = 8.0
_PKA_CTERM = 3.6
_SMALL_NEUTRAL = set("AGSCTV")
_POS_RES = set("KRH")
_HYDROPHOBIC = set("AILMFWV")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur is not None:
                records.append((cur, "".join(chunks)))
            cur = st[1:].strip() or f"prot_{len(records) + 1}"
            chunks = []
        elif cur is not None:
            chunks.append(st)
    if cur is not None:
        records.append((cur, "".join(chunks)))
    return records


def net_charge_at_ph(seq: str, ph: float) -> float:
    n_q = (10.0 ** _PKA_NTERM) / ((10.0 ** _PKA_NTERM) + (10.0 ** ph))
    c_q = -(10.0 ** ph) / ((10.0 ** _PKA_CTERM) + (10.0 ** ph))
    total = n_q + c_q
    for aa, pka in _PKA_POS.items():
        cnt = seq.count(aa)
        if cnt:
            total += cnt * ((10.0 ** pka) / ((10.0 ** pka) + (10.0 ** ph)))
    for aa, pka in _PKA_NEG.items():
        cnt = seq.count(aa)
        if cnt:
            total -= cnt * ((10.0 ** ph) / ((10.0 ** pka) + (10.0 ** ph)))
    return total


def theoretical_pi(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(50):
        mid = (lo + hi) * 0.5
        if net_charge_at_ph(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) * 0.5, 2)


def _moving_avg(vals: list[float], w: int) -> list[float]:
    n = len(vals)
    if n == 0:
        return []
    w = max(3, min(n, w))
    half = w // 2
    out: list[float] = []
    for i in range(n):
        s = max(0, i - half)
        e = min(n, i + half + 1)
        out.append(sum(vals[s:e]) / float(max(1, e - s)))
    return out


def _detect_signal_peptide(seq: str, max_len: int = 40) -> tuple[bool, int | None, float]:
    n = len(seq)
    if n < 18:
        return False, None, 0.0
    nterm = seq[: min(n, max_len)]
    charged = set("DEKR")
    best_score = 0.0
    best_cleave: int | None = None
    for h_start in range(2, min(14, len(nterm) - 12)):
        n_seg = nterm[1:h_start]
        net_n_charge = sum(1 for aa in n_seg if aa in _POS_RES) - sum(1 for aa in n_seg if aa in "DE")
        if net_n_charge < 0 or not any(aa in _POS_RES for aa in n_seg):
            continue
        for h_len in range(8, 15):
            h_end = h_start + h_len
            if h_end + 6 > len(nterm):
                continue
            h_seg = nterm[h_start:h_end]
            if any(aa in charged for aa in h_seg):
                continue
            mean_kd = sum(_KD_HYDROPATHY.get(aa, 0.0) for aa in h_seg) / h_len
            if mean_kd < 1.85:
                continue
            for clv in range(h_end + 3, min(len(nterm) + 1, h_end + 9)):
                if nterm[clv - 1] in ("A", "G", "S") and nterm[clv - 3] in _SMALL_NEUTRAL:
                    c_region = nterm[h_end:clv]
                    if sum(1 for aa in c_region if aa in _HYDROPHOBIC) <= 2:
                        score = mean_kd + 0.5 * max(1, net_n_charge)
                        if score > best_score:
                            best_score = score
                            best_cleave = clv
    return (best_cleave is not None), best_cleave, round(best_score, 3)


def _detect_tm_helices(profile: list[float], cutoff: float, start_after: int, min_len: int = 15) -> list[tuple[int, int, float]]:
    spans: list[tuple[int, int, float]] = []
    in_seg = False
    seg_start = 0
    for i, val in enumerate(profile):
        flag = (i >= start_after) and (val >= cutoff)
        if flag and not in_seg:
            in_seg = True
            seg_start = i
        elif not flag and in_seg:
            in_seg = False
            seg_end = i - 1
            if (seg_end - seg_start + 1) >= min_len:
                spans.append((seg_start + 1, seg_end + 1, max(profile[seg_start : seg_end + 1])))
    if in_seg:
        seg_end = len(profile) - 1
        if (seg_end - seg_start + 1) >= min_len:
            spans.append((seg_start + 1, seg_end + 1, max(profile[seg_start : seg_end + 1])))
    return spans


def compute_protein_properties(
    seq_raw: str,
    ph: float = 7.4,
    window: int = 19,
    tm_cutoff: float = 1.6,
    sp_max_len: int = 40,
    sol_cutoff: float = -1.0,
) -> dict[str, Any]:
    seq = "".join(ch for ch in seq_raw.upper() if ch.isalpha())
    n = len(seq)
    if n == 0:
        raise ValueError("Empty protein sequence.")
    clean_std = "".join(ch for ch in seq if ch in _STD_AAS)
    if _BioProteinAnalysis is not None and clean_std:
        pa = _BioProteinAnalysis(clean_std)
        mw_da = float(pa.molecular_weight())
        pi_val = round(float(pa.isoelectric_point()), 2)
        q_ph = float(pa.charge_at_pH(ph))
        gravy = float(pa.gravy())
        arom = 100.0 * float(pa.aromaticity())
        ext_reduced, ext_oxidized = (int(v) for v in pa.molar_extinction_coefficient())
        protparam_engine = "biopython_protparam"
    else:
        mw_da = sum(_AA_MASS.get(ch, 110.0) for ch in seq) + 18.01528
        pi_val = theoretical_pi(seq)
        q_ph = net_charge_at_ph(seq, ph)
        gravy = sum(_KD_HYDROPATHY.get(ch, 0.0) for ch in seq) / n
        arom = 100.0 * sum(seq.count(a) for a in ("F", "W", "Y")) / n
        nw, ny, nc = seq.count("W"), seq.count("Y"), seq.count("C")
        ext_reduced = nw * 5500 + ny * 1490
        ext_oxidized = ext_reduced + (nc // 2) * 125
        protparam_engine = "fallback_python"

    w = max(5, min(n, window if window % 2 == 1 else window + 1))
    kd_vals = [_KD_HYDROPATHY.get(ch, 0.0) for ch in seq]
    profile: list[float] = []
    if n >= w:
        for i in range(n - w + 1):
            profile.append(sum(kd_vals[i : i + w]) / w)
    else:
        profile = [gravy]
    tm_windows = sum(1 for v in profile if v >= tm_cutoff)

    # Full-length smoothed Kyte-Doolittle & Solubility profiles for topology + aggregation patches
    kd_full = _moving_avg(kd_vals, w)
    has_sp, sp_cleave, sp_score = _detect_signal_peptide(seq, max_len=sp_max_len)
    tm_spans = _detect_tm_helices(kd_full, cutoff=tm_cutoff, start_after=(sp_cleave or 0))
    if has_sp and tm_spans:
        loc = f"Secreted + Membrane ({len(tm_spans)} TM)"
    elif tm_spans:
        loc = f"Transmembrane ({len(tm_spans)} TM helices)"
    elif has_sp:
        loc = "Secreted (Signal Peptide)"
    else:
        loc = "Soluble / Cytosolic"

    sol_vals = [_SOL_SCALE.get(ch, 0.0) for ch in seq]
    sol_prof = _moving_avg(sol_vals, min(n, 7))
    in_patch = False
    p_start = 0
    patches: list[tuple[int, int]] = []
    for idx_s, sv in enumerate(sol_prof):
        if sv <= sol_cutoff and not in_patch:
            in_patch = True
            p_start = idx_s + 1
        elif sv > sol_cutoff and in_patch:
            in_patch = False
            if (idx_s - p_start + 1) >= 4:
                patches.append((p_start, idx_s))
    if in_patch and (len(sol_prof) - p_start + 1) >= 4:
        patches.append((p_start, len(sol_prof)))

    mean_sol = sum(sol_vals) / float(n)
    charge_density = abs(q_ph) / float(n)
    raw_logit = 1.6 * mean_sol + 4.0 * charge_density - 0.15 * len(patches)
    ecoli_sol_score = round(1.0 / (1.0 + math.exp(-raw_logit)), 4)

    return {
        "length_aa": n,
        "protparam_engine": protparam_engine,
        "mw_da": round(mw_da, 1),
        "mw_kda": round(mw_da / 1000.0, 2),
        "theoretical_pi": pi_val,
        "net_charge_at_ph": round(q_ph, 2),
        "gravy": round(gravy, 3),
        "aromaticity_pct": round(arom, 2),
        "ext_280_reduced": ext_reduced,
        "ext_280_cystines": ext_oxidized,
        "abs_0_1_pct_reduced": round(ext_reduced / max(1.0, mw_da), 3),
        "ecoli_solubility_score": ecoli_sol_score,
        "mean_intrinsic_solubility": round(mean_sol, 3),
        "aggregation_patch_count": len(patches),
        "aggregation_patches": ", ".join(f"{s}-{e}" for s, e in patches) or "none",
        "predicted_localization": loc,
        "signal_peptide": "yes" if has_sp else "no",
        "sp_cleavage_pos": sp_cleave if sp_cleave is not None else "NA",
        "sp_score": sp_score,
        "tm_helix_count": len(tm_spans),
        "tm_helices": ", ".join(f"{s}-{e}" for s, e, _ in tm_spans) or "none",
        "hydrophobic_windows_ge_1_6": tm_windows,
        "_profile": profile,
        "_offset": w // 2 + 1,
        "_kd_full": kd_full,
        "_sol_prof": sol_prof,
        "_tm_spans": tm_spans,
        "_sp_cleave": sp_cleave,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Protein properties, solubility & topology profiler.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--window", type=int, default=19)
    parser.add_argument("--tm-cutoff", type=float, default=1.6)
    parser.add_argument("--sp-max", type=int, default=40)
    parser.add_argument("--sol-cutoff", type=float, default=-1.0)
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No protein sequences found in '{args.in_path}'.")

    for p in (args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    first_kd: list[float] = []
    first_sol: list[float] = []
    first_tm: list[tuple[int, int, float]] = []
    first_sp: int | None = None
    first_id = ""
    for idx, (hdr, seq) in enumerate(records):
        sid = hdr.split()[0]
        res = compute_protein_properties(
            seq,
            ph=args.ph,
            window=args.window,
            tm_cutoff=args.tm_cutoff,
            sp_max_len=args.sp_max,
            sol_cutoff=args.sol_cutoff,
        )
        res.pop("_profile")
        res.pop("_offset")
        kd_full = res.pop("_kd_full")
        sol_prof = res.pop("_sol_prof")
        tm_spans = res.pop("_tm_spans")
        sp_cleave = res.pop("_sp_cleave")
        if idx == 0:
            first_kd = kd_full
            first_sol = sol_prof
            first_tm = tm_spans
            first_sp = sp_cleave
            first_id = sid
        rows.append({"sequence_id": sid, **res})

    fieldnames = [
        "sequence_id", "length_aa", "mw_da", "mw_kda", "theoretical_pi",
        "net_charge_at_ph", "gravy", "aromaticity_pct", "ext_280_reduced",
        "ext_280_cystines", "abs_0_1_pct_reduced", "ecoli_solubility_score",
        "mean_intrinsic_solubility", "aggregation_patch_count", "aggregation_patches",
        "predicted_localization", "signal_peptide", "sp_cleavage_pos",
        "tm_helix_count", "tm_helices", "hydrophobic_windows_ge_1_6",
    ]
    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    xs = list(range(1, len(first_kd) + 1))
    plot_p = args.plot_out.resolve()
    prof_tsv = plot_p.parent / "hydropathy_profile.tsv"
    with prof_tsv.open("w", encoding="utf-8", newline="") as fh:
        w_tsv = csv.writer(fh, delimiter="\t")
        w_tsv.writerow(["position", "kd_hydropathy", "intrinsic_solubility"])
        for x_v, kd_v, sol_v in zip(xs, first_kd, first_sol):
            w_tsv.writerow([x_v, f"{kd_v:.4f}", f"{sol_v:.4f}"])

    apply_publication_style(despine=True, grid_axis="y")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.0, 6.2), dpi=300, facecolor="#FFFFFF", sharex=True)
    apply_publication_style(despine=True, grid_axis="y", ax=ax1)
    apply_publication_style(despine=True, grid_axis="y", ax=ax2)

    if first_sp:
        ax1.axvspan(1, first_sp, color="#A7F3D0", alpha=0.45, label=f"Signal peptide (1-{first_sp})", zorder=1)
    for idx_t, (s_tm, e_tm, _) in enumerate(first_tm):
        ax1.axvspan(s_tm, e_tm, color="#FCA5A5", alpha=0.40, label="TM helix" if idx_t == 0 else None, zorder=1)
    ax1.plot(xs, first_kd, color="#0284C7", linewidth=1.6, label=f"Kyte-Doolittle (w={args.window})", zorder=4)
    ax1.axhline(args.tm_cutoff, color="#DC2626", linestyle="--", linewidth=1.1, label=f"TM cutoff (+{args.tm_cutoff:.1f})", zorder=3)
    ax1.axhline(0.0, color="#475569", linewidth=0.8, zorder=2)
    ax1.set_ylabel("KD Hydropathy", fontsize=10.5, fontweight="bold")
    ax1.set_title(
        f"Protein Profile: {first_id} ({rows[0]['mw_kda']} kDa | pI {rows[0]['theoretical_pi']} | Sol {rows[0]['ecoli_solubility_score']:.2f} | {rows[0]['predicted_localization']})",
        fontsize=11.0,
        fontweight="bold",
        pad=10,
    )
    ax1.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)

    ax2.plot(xs, first_sol, color="#0F766E", linewidth=1.6, label="Local intrinsic solubility (7-aa)", zorder=4)
    ax2.fill_between(xs, first_sol, args.sol_cutoff, where=[v <= args.sol_cutoff for v in first_sol], color="#DC2626", alpha=0.28, label="Aggregation-prone region", zorder=2)
    ax2.axhline(args.sol_cutoff, color="#DC2626", linestyle="--", linewidth=1.0, zorder=3)
    ax2.axhline(0.0, color="#475569", linewidth=0.8, zorder=2)
    ax2.set_xlabel("Residue Position", fontsize=10.5, fontweight="bold")
    ax2.set_ylabel("Solubility Score", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)
    fig.tight_layout()

    props_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Protein Hydropathy & Solubility Profile."""
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
xs, kds, sols = [], [], []
with (HERE / "hydropathy_profile.tsv").open("r", encoding="utf-8") as fh:
    _ = fh.readline()
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= 3:
            xs.append(int(p[0])); kds.append(float(p[1])); sols.append(float(p[2]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.0, 6.2), dpi=300, facecolor="#FFFFFF", sharex=True)
for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E2E8F0", lw=0.65, zorder=0)
ax1.plot(xs, kds, color="#0284C7", linewidth=1.6, label="Kyte-Doolittle")
ax1.axhline({args.tm_cutoff}, color="#DC2626", linestyle="--", linewidth=1.1, label="TM cutoff")
ax1.axhline(0.0, color="#475569", linewidth=0.8)
ax1.set_ylabel("KD Hydropathy", fontsize=10.5, fontweight="bold")
ax1.set_title("Protein Profile: " + {first_id!r}, fontsize=11.5, fontweight="bold")
ax1.legend(loc="upper right", fontsize=8.0)

ax2.plot(xs, sols, color="#0F766E", linewidth=1.6, label="Intrinsic solubility")
ax2.fill_between(xs, sols, {args.sol_cutoff}, where=[v <= {args.sol_cutoff} for v in sols], color="#DC2626", alpha=0.28, label="Aggregation-prone")
ax2.axhline({args.sol_cutoff}, color="#DC2626", linestyle="--", linewidth=1.0)
ax2.set_xlabel("Residue Position", fontsize=10.5, fontweight="bold")
ax2.set_ylabel("Solubility Score", fontsize=10.5, fontweight="bold")
ax2.legend(loc="upper right", fontsize=8.0)
fig.tight_layout()
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=props_script, close=True)

    summary = {
        "ph": args.ph,
        "hydropathy_window": args.window,
        "sequences_analyzed": len(rows),
        "primary": rows[0],
        "sequences": rows,
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"protein-props analyzed {len(rows)} protein(s); {first_id}: {rows[0]['mw_kda']} kDa, pI={rows[0]['theoretical_pi']}, sol={rows[0]['ecoli_solubility_score']}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
