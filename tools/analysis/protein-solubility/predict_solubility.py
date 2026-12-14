"""Intrinsic protein solubility and aggregation-prone patch scorer."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Intrinsic residue solubility scale (hydrophilic/charged positive, hydrophobic/aromatic negative)
_SOL_SCALE: dict[str, float] = {
    "D": 1.65, "E": 1.60, "K": 1.50, "R": 1.40,
    "N": 0.90, "Q": 0.85, "S": 0.70, "T": 0.45,
    "P": 0.55, "G": 0.25, "H": 0.40, "A": -0.25,
    "C": -0.60, "M": -0.75, "Y": -0.95, "V": -1.30,
    "L": -1.45, "I": -1.55, "F": -1.65, "W": -1.80,
}


def _score_sequence(seq: str, ph: float, window: int, cutoff: float) -> dict:
    clean = "".join(c for c in seq.upper() if c in _SOL_SCALE)
    if not clean:
        raise ValueError("Sequence contains no standard amino acids.")
    pa = ProteinAnalysis(clean)
    gravy = float(pa.gravy())
    pi = float(pa.isoelectric_point())
    charge = float(pa.charge_at_pH(ph))
    instability = float(pa.instability_index())

    per_res = np.asarray([_SOL_SCALE[aa] for aa in clean], dtype=float)
    w = max(3, min(window, len(clean)))
    kernel = np.ones(w, dtype=float) / w
    profile = np.convolve(per_res, kernel, mode="same")

    # Count contiguous aggregation-prone stretches below cutoff
    in_patch = False
    patches: list[tuple[int, int]] = []
    start = 0
    for i, val in enumerate(profile):
        if val <= cutoff and not in_patch:
            in_patch = True
            start = i + 1
        elif val > cutoff and in_patch:
            in_patch = False
            if (i - start + 1) >= 4:
                patches.append((start, i))
    if in_patch and (len(profile) - start + 1) >= 4:
        patches.append((start, len(profile)))

    mean_intrinsic = float(np.mean(per_res))
    charge_density = abs(charge) / len(clean)
    raw_logit = 1.6 * mean_intrinsic + 4.0 * charge_density - 0.15 * len(patches) - 0.015 * max(0.0, instability - 40.0)
    ecoli_sol_score = round(1.0 / (1.0 + math.exp(-raw_logit)), 4)

    return {
        "length": len(clean),
        "ecoli_solubility_score": ecoli_sol_score,
        "mean_intrinsic_solubility": round(mean_intrinsic, 3),
        "net_charge_at_ph": round(charge, 2),
        "pi": round(pi, 2),
        "gravy": round(gravy, 3),
        "instability_index": round(instability, 2),
        "aggregation_patch_count": len(patches),
        "aggregation_patches": [f"{s}-{e}" for s, e in patches],
        "profile": profile.tolist(),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Score protein solubility and aggregation patches.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--window", type=int, default=7)
    parser.add_argument("--cutoff", type=float, default=-1.0)
    args = parser.parse_args()

    records = list(SeqIO.parse(str(Path(args.input).resolve()), "fasta"))
    if not records:
        raise ValueError("Input FASTA contains no protein sequences.")

    rows = []
    for rec in records:
        metrics = _score_sequence(str(rec.seq), args.ph, args.window, args.cutoff)
        metrics["sequence_id"] = rec.id
        rows.append(metrics)

    rows.sort(key=lambda r: r["ecoli_solubility_score"], reverse=True)

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    tsv_lines = [
        "sequence_id\tlength\tecoli_solubility_score\tmean_intrinsic_solubility\tnet_charge_at_ph\tpI\tgravy\tinstability_index\taggregation_patches"
    ]
    for r in rows:
        patch_str = ",".join(r["aggregation_patches"]) or "none"
        tsv_lines.append(
            f"{r['sequence_id']}\t{r['length']}\t{r['ecoli_solubility_score']:.4f}\t"
            f"{r['mean_intrinsic_solubility']:.3f}\t{r['net_charge_at_ph']:.2f}\t{r['pi']:.2f}\t"
            f"{r['gravy']:.3f}\t{r['instability_index']:.2f}\t{patch_str}"
        )
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=140)
    top = rows[:15]
    names = [r["sequence_id"][:16] for r in top]
    scores = [r["ecoli_solubility_score"] for r in top]
    bar_cols = ["#10B981" if s >= 0.5 else "#F59E0B" if s >= 0.35 else "#EF4444" for s in scores]
    ax1.barh(names, scores, color=bar_cols)
    ax1.invert_yaxis()
    ax1.axvline(0.5, color="#64748B", ls="--", lw=1.0)
    ax1.set_xlim(0, 1.0)
    ax1.set_xlabel("Predicted E. coli Solubility Score (0-1)")
    ax1.set_title("Top Variants Ranked by Solubility")

    best = rows[0]
    xs = list(range(1, len(best["profile"]) + 1))
    ax2.plot(xs, best["profile"], color="#2563EB", lw=1.3)
    ax2.axhline(args.cutoff, color="#EF4444", ls="--", lw=1.0, label=f"Aggregation cutoff ({args.cutoff})")
    ax2.fill_between(
        xs, best["profile"], args.cutoff,
        where=[v <= args.cutoff for v in best["profile"]],
        color="#EF4444", alpha=0.25,
    )
    ax2.set_title(f"Local Solubility Profile: {best['sequence_id'][:20]}")
    ax2.set_xlabel("Residue Position")
    ax2.set_ylabel("Smoothed Intrinsic Solubility")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    summary_rows = [{k: v for k, v in r.items() if k != "profile"} for r in rows]
    summary = {
        "ph": args.ph,
        "window_size": args.window,
        "aggregation_cutoff": args.cutoff,
        "most_soluble": summary_rows[0] if summary_rows else None,
        "results": summary_rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
