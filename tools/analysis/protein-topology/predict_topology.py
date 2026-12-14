"""N-terminal Sec signal peptide and transmembrane helix topology predictor."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

# Kyte-Doolittle hydropathy scale
_KD_SCALE: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
_SMALL_NEUTRAL = set("AGSCTV")
_POS_RES = set("KRH")
_HYDROPHOBIC = set("AILMFWV")


def _kd_profile(seq: str, window: int) -> np.ndarray:
    vals = np.asarray([_KD_SCALE.get(aa, -0.5) for aa in seq], dtype=float)
    w = max(5, min(window, len(seq)))
    kernel = np.ones(w, dtype=float) / w
    return np.convolve(vals, kernel, mode="same")


def _detect_signal_peptide(seq: str, max_len: int) -> tuple[bool, int | None, float]:
    n = len(seq)
    if n < 18:
        return False, None, 0.0
    nterm = seq[: min(n, max_len)]
    charged = set("DEKR")
    # Look for hydrophobic core (h-region of 8-14 aa) preceded by positively charged n-region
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
            # Real Sec signal peptide h-region lacks charged residues and has strong hydropathy
            if any(aa in charged for aa in h_seg):
                continue
            mean_kd = sum(_KD_SCALE.get(aa, 0.0) for aa in h_seg) / h_len
            if mean_kd < 1.85:
                continue
            # Search von Heijne (-3, -1) cleavage motif in c-region right after h_end
            for clv in range(h_end + 3, min(len(nterm) + 1, h_end + 9)):
                pos_minus3 = nterm[clv - 3]
                pos_minus1 = nterm[clv - 1]
                if pos_minus1 in ("A", "G", "S") and pos_minus3 in _SMALL_NEUTRAL:
                    c_region = nterm[h_end:clv]
                    if sum(1 for aa in c_region if aa in _HYDROPHOBIC) <= 2:
                        score = mean_kd + 0.5 * max(1, net_n_charge)
                        if score > best_score:
                            best_score = score
                            best_cleave = clv
    return (best_cleave is not None), best_cleave, round(best_score, 3)


def _detect_tm_helices(
    profile: np.ndarray,
    cutoff: float,
    start_after: int,
    min_len: int = 15,
) -> list[tuple[int, int, float]]:
    n = len(profile)
    above = [i >= start_after and profile[i] >= cutoff for i in range(n)]
    spans: list[tuple[int, int, float]] = []
    in_seg = False
    seg_start = 0
    for i, flag in enumerate(above):
        if flag and not in_seg:
            in_seg = True
            seg_start = i
        elif not flag and in_seg:
            in_seg = False
            seg_end = i - 1
            if (seg_end - seg_start + 1) >= min_len:
                spans.append((seg_start + 1, seg_end + 1, float(np.max(profile[seg_start : seg_end + 1]))))
    if in_seg:
        seg_end = n - 1
        if (seg_end - seg_start + 1) >= min_len:
            spans.append((seg_start + 1, seg_end + 1, float(np.max(profile[seg_start : seg_end + 1]))))

    # Split abnormally long hydrophobic spans (> 38 aa) into 20-aa helices if applicable
    final_spans: list[tuple[int, int, float]] = []
    for s, e, peak in spans:
        length = e - s + 1
        if length >= 40:
            step = 22
            cur = s
            while cur <= e:
                sub_e = min(e, cur + 19)
                if (sub_e - cur + 1) >= 14:
                    final_spans.append((cur, sub_e, round(peak, 3)))
                cur += step
        else:
            final_spans.append((s, e, round(peak, 3)))
    return final_spans


def main() -> int:
    parser = argparse.ArgumentParser(description="Protein signal peptide & transmembrane topology predictor.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--tm-window", type=int, default=19)
    parser.add_argument("--tm-cutoff", type=float, default=1.6)
    parser.add_argument("--sp-max-len", type=int, default=40)
    args = parser.parse_args()

    records = list(SeqIO.parse(args.input, "fasta"))
    if not records:
        raise ValueError("Input FASTA contains no protein sequences.")

    rows: list[dict] = []
    plot_items: list[tuple[str, np.ndarray, int | None, list[tuple[int, int, float]]]] = []

    for rec in records:
        seq = "".join(c for c in str(rec.seq).upper() if c.isalpha())
        if not seq:
            continue
        profile = _kd_profile(seq, args.tm_window)
        has_sp, sp_clv, sp_score = _detect_signal_peptide(seq, args.sp_max_len)
        tm_start = sp_clv if (has_sp and sp_clv is not None) else 0
        tm_helices = _detect_tm_helices(profile, args.tm_cutoff, start_after=tm_start)

        if len(tm_helices) == 1:
            topo_class = "Single-Pass Transmembrane"
        elif len(tm_helices) > 1:
            topo_class = "Multi-Pass Transmembrane"
        elif has_sp:
            topo_class = "Secreted (Signal Peptide)"
        else:
            topo_class = "Soluble / Cytoplasmic"

        tm_str = ",".join(f"{s}-{e}" for s, e, _ in tm_helices) or "none"
        rows.append(
            {
                "sequence_id": rec.id,
                "length": len(seq),
                "predicted_localization": topo_class,
                "signal_peptide": "yes" if has_sp else "no",
                "sp_cleavage_pos": sp_clv if sp_clv is not None else "-",
                "sp_score": sp_score,
                "tm_helix_count": len(tm_helices),
                "tm_helices": tm_str,
                "max_hydropathy": round(float(np.max(profile)), 3),
                "mean_hydropathy": round(float(np.mean(profile)), 3),
            }
        )
        if len(plot_items) < 6:
            plot_items.append((rec.id, profile, sp_clv if has_sp else None, tm_helices))

    if not rows:
        raise ValueError("No valid amino-acid sequences found in FASTA.")

    tsv_header = "sequence_id\tlength\tpredicted_localization\tsignal_peptide\tsp_cleavage_pos\tsp_score\ttm_helix_count\ttm_helices\tmax_hydropathy\tmean_hydropathy\n"
    tsv_lines = [tsv_header]
    for r in rows:
        tsv_lines.append(
            f"{r['sequence_id']}\t{r['length']}\t{r['predicted_localization']}\t{r['signal_peptide']}\t"
            f"{r['sp_cleavage_pos']}\t{r['sp_score']}\t{r['tm_helix_count']}\t{r['tm_helices']}\t"
            f"{r['max_hydropathy']:.3f}\t{r['mean_hydropathy']:.3f}\n"
        )
    Path(args.table_out).write_text("".join(tsv_lines), encoding="utf-8")

    plt.style.use("seaborn-v0_8-whitegrid")
    n_panels = len(plot_items)
    fig, axes = plt.subplots(n_panels, 1, figsize=(10.0, max(3.2, 2.55 * n_panels)), dpi=140, squeeze=False)
    for idx, (sid, prof, sp_end, tms) in enumerate(plot_items):
        ax = axes[idx, 0]
        xs = np.arange(1, len(prof) + 1)
        ax.plot(xs, prof, color="#1D4ED8", lw=1.35, label="Kyte-Doolittle Hydropathy")
        ax.axhline(args.tm_cutoff, color="#DC2626", ls="--", lw=1.0, label=f"TM cutoff ({args.tm_cutoff})")
        if sp_end is not None:
            ax.axvspan(1, sp_end, color="#F59E0B", alpha=0.25, label=f"Signal Peptide (1-{sp_end})")
        for t_idx, (s, e, _) in enumerate(tms):
            ax.axvspan(s, e, color="#10B981", alpha=0.25, label="TM Helix" if t_idx == 0 else None)
        ax.set_xlim(1, len(prof))
        ax.set_ylabel("KD Score")
        ax.set_title(f"{sid} — {rows[idx]['predicted_localization']}", fontsize=10.5, fontweight="bold")
        if idx == n_panels - 1:
            ax.set_xlabel("Residue Position (aa)")
        ax.legend(loc="upper right", fontsize=8, ncol=2)

    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    summary = {
        "tm_window": args.tm_window,
        "tm_hydropathy_cutoff": args.tm_cutoff,
        "sp_max_length": args.sp_max_len,
        "sequence_count": len(rows),
        "secreted_count": sum(1 for r in rows if r["signal_peptide"] == "yes"),
        "transmembrane_count": sum(1 for r in rows if r["tm_helix_count"] > 0),
        "soluble_count": sum(1 for r in rows if r["predicted_localization"] == "Soluble / Cytoplasmic"),
        "results": rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
