"""Co-optimize mRNA CAI, 5'-UTR accessibility, CDS thermodynamic stability (MFE), and uridine depletion."""

from __future__ import annotations

import argparse
import json
import math
import random
import re
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import RNA

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_CODON_TO_AA = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_AA_CODONS: dict[str, list[str]] = {}
for _c, _aa in _CODON_TO_AA.items():
    _AA_CODONS.setdefault(_aa, []).append(_c)

_HOST_WEIGHTS: dict[str, dict[str, float]] = {
    "human": {
        "GCC": 1.0, "GCU": 0.68, "GCA": 0.58, "GCG": 0.28,
        "UGC": 1.0, "UGU": 0.82, "GAC": 1.0, "GAU": 0.85,
        "GAG": 1.0, "GAA": 0.72, "UUC": 1.0, "UUU": 0.84,
        "GGC": 1.0, "GGA": 0.74, "GGG": 0.72, "GGU": 0.48,
        "CAC": 1.0, "CAU": 0.70, "AUC": 1.0, "AUU": 0.76, "AUA": 0.35,
        "AAG": 1.0, "AAA": 0.74, "CUG": 1.0, "CUC": 0.50, "UUG": 0.32, "CUU": 0.32, "CUA": 0.18, "UUA": 0.18,
        "AUG": 1.0, "AAC": 1.0, "AAU": 0.88,
        "CCC": 1.0, "CCU": 0.88, "CCA": 0.84, "CCG": 0.35,
        "CAG": 1.0, "CAA": 0.36, "AGG": 1.0, "AGA": 0.96, "CGG": 0.95, "CGC": 0.88, "CGU": 0.40, "CGA": 0.52,
        "AGC": 1.0, "UCC": 0.92, "UCU": 0.76, "AGU": 0.62, "UCA": 0.60, "UCG": 0.24,
        "ACC": 1.0, "ACA": 0.78, "ACU": 0.68, "ACG": 0.32,
        "GUG": 1.0, "GUC": 0.52, "GUU": 0.40, "GUA": 0.26,
        "UGG": 1.0, "UAC": 1.0, "UAU": 0.78, "UGA": 1.0, "UAA": 0.65, "UAG": 0.52,
    },
    "e_coli": {
        "GCG": 1.0, "GCC": 0.76, "GCA": 0.62, "GCU": 0.46,
        "UGC": 1.0, "UGU": 0.80, "GAU": 1.0, "GAC": 0.60,
        "GAA": 1.0, "GAG": 0.46, "UUU": 1.0, "UUC": 0.74,
        "GGC": 1.0, "GGU": 0.84, "GGG": 0.38, "GGA": 0.28,
        "CAU": 1.0, "CAC": 0.76, "AUU": 1.0, "AUC": 0.82, "AUA": 0.18,
        "AAA": 1.0, "AAG": 0.34, "CUG": 1.0, "UUA": 0.26, "UUG": 0.26, "CUU": 0.22, "CUC": 0.20, "CUA": 0.08,
        "AUG": 1.0, "AAC": 1.0, "AAU": 0.82,
        "CCG": 1.0, "CCA": 0.36, "CCU": 0.30, "CCC": 0.22,
        "CAG": 1.0, "CAA": 0.52, "CGU": 1.0, "CGC": 0.92, "CGG": 0.22, "CGA": 0.14, "AGA": 0.10, "AGG": 0.06,
        "AGC": 1.0, "UCU": 0.54, "UCC": 0.54, "AGU": 0.54, "UCG": 0.54, "UCA": 0.44,
        "ACC": 1.0, "ACU": 0.38, "ACG": 0.58, "ACA": 0.30,
        "GUG": 1.0, "GUU": 0.72, "GUC": 0.56, "GUA": 0.44,
        "UGG": 1.0, "UAU": 1.0, "UAC": 0.74, "UAA": 1.0, "UGA": 0.46, "UAG": 0.12,
    },
    "s_cerevisiae": {
        "GCU": 1.0, "GCC": 0.60, "GCA": 0.74, "GCG": 0.28,
        "UGU": 1.0, "UGC": 0.58, "GAU": 1.0, "GAC": 0.54,
        "GAA": 1.0, "GAG": 0.42, "UUC": 1.0, "UUU": 0.90,
        "GGU": 1.0, "GGC": 0.40, "GGA": 0.46, "GGG": 0.24,
        "CAU": 1.0, "CAC": 0.56, "AUU": 1.0, "AUC": 0.56, "AUA": 0.58,
        "AAG": 1.0, "AAA": 0.92, "UUG": 1.0, "UUA": 0.96, "CUU": 0.44, "CUA": 0.48, "CUG": 0.38, "CUC": 0.20,
        "AUG": 1.0, "AAU": 1.0, "AAC": 0.70,
        "CCA": 1.0, "CCU": 0.74, "CCC": 0.36, "CCG": 0.28,
        "CAA": 1.0, "CAG": 0.44, "AGA": 1.0, "AGG": 0.44, "CGU": 0.30, "CGC": 0.12, "CGA": 0.14, "CGG": 0.08,
        "UCU": 1.0, "UCA": 0.78, "AGU": 0.60, "UCC": 0.60, "AGC": 0.42, "UCG": 0.36,
        "ACU": 1.0, "ACA": 0.86, "ACC": 0.62, "ACG": 0.38,
        "GUU": 1.0, "GUC": 0.54, "GUA": 0.52, "GUG": 0.48,
        "UGG": 1.0, "UAC": 1.0, "UAU": 0.92, "UAA": 1.0, "UGA": 0.60, "UAG": 0.48,
    },
}


def _read_single_fasta(path: Path) -> tuple[str, str]:
    hdr = "transcript"
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if chunks:
                break
            hdr = s[1:].strip().split()[0] or hdr
        else:
            chunks.append(s.upper())
    raw = re.sub(r"[^A-Z\*]", "", "".join(chunks))
    if not raw:
        raise ValueError(f"Empty sequence in {path}")
    return hdr, raw


def _is_nucleotide(seq: str) -> bool:
    return len(seq) >= 9 and set(seq).issubset({"A", "C", "G", "T", "U"}) and len(set(seq)) <= 5


def _translate_rna(rna: str) -> str:
    aas = []
    for i in range(0, len(rna) - 2, 3):
        aa = _CODON_TO_AA.get(rna[i : i + 3], "X")
        if aa == "*":
            break
        aas.append(aa)
    return "".join(aas)


def _cai(codons: list[str], weights: dict[str, float]) -> float:
    vals = [math.log(max(weights.get(c, 0.5), 0.05)) for c in codons]
    return float(math.exp(sum(vals) / max(len(vals), 1)))


def _sample_candidate(prot: str, weights: dict[str, float], deplete_u: bool, rng: random.Random, head_len: int = 12) -> list[str]:
    codons: list[str] = []
    for idx, aa in enumerate(prot):
        opts = [c for c in _AA_CODONS.get(aa, ["GCC"]) if c not in ("UAA", "UAG", "UGA")]
        if idx < head_len:
            # First ~12 codons: favor A/U-rich, open codons to avoid 5' mRNA hairpins
            scored = [(c.count("A") + c.count("U") + 0.4 * weights.get(c, 0.5), c) for c in opts]
        else:
            scored = [
                (weights.get(c, 0.5) - (0.35 * c.count("U") if deplete_u else 0.0) + 0.15 * (c.count("G") + c.count("C")), c)
                for c in opts
            ]
        probs = [max(0.05, math.exp(2.2 * s)) for s, _ in scored]
        chosen = rng.choices([c for _, c in scored], weights=probs, k=1)[0]
        codons.append(chosen)
    return codons


def _sliding_mfe(rna_seq: str, win: int = 40, step: int = 10) -> tuple[list[int], list[float]]:
    if len(rna_seq) <= win:
        _, mfe = RNA.fold(rna_seq)
        return [1], [float(mfe)]
    xs, ys = [], []
    for s in range(0, len(rna_seq) - win + 1, step):
        _, mfe = RNA.fold(rna_seq[s : s + win])
        xs.append(s + 1)
        ys.append(float(mfe))
    return xs, ys


def _build_repro_script(seq_name: str, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the mRNA Folding Profile Comparison."""

from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

pos, base_mfe, opt_mfe = [], [], []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            pos.append(int(p[col["window_start_nt"]]))
            base_mfe.append(float(p[col["baseline_window_mfe_kcal"]]))
            opt_mfe.append(float(p[col["optimized_window_mfe_kcal"]]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.2, 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#E2E8F0", linewidth=0.65, zorder=0)
ax.set_axisbelow(True)
ax.plot(pos, base_mfe, color="#94A3B8", lw=1.6, linestyle="--", label="Baseline wild-type/naive CDS")
ax.plot(pos, opt_mfe, color="#2563EB", lw=2.0, label="Optimized mRNA (open 5' + stable CDS)")
ax.axvspan(1, max(36, pos[0] + 35) if pos else 36, color="#FEF3C7", alpha=0.55, label="5' Initiation Window")
ax.set_xlabel("Transcript Window Start (nt)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("Local Folding MFE (kcal/mol)", fontsize=10.5, fontweight="bold")
ax.set_title("mRNA Structural Optimization Profile — " + {seq_name!r}, fontsize=11.5, fontweight="bold")
ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def _try_mrnaid_optimize(
    baseline_rna: str,
    utr5: str,
    host: str,
    deplete_u: bool,
) -> dict[str, object] | None:
    """Invoke Merck `mRNAid` (`mrnaid.optimize`) when installed."""
    try:
        from mrnaid import optimize as mrnaid_optimize
    except ImportError:
        return None
    try:
        dna_in = baseline_rna.replace("U", "T")
        if len(dna_in) < 12:
            return None
        res = mrnaid_optimize(
            input_mrna=dna_in,
            five_end=dna_in[:3],
            three_end=dna_in[-3:],
            optimization_criterion="uridine_depletion" if deplete_u else "codon_usage",
        )
        cand_seq = None
        if isinstance(res, str):
            cand_seq = res
        elif isinstance(res, dict):
            for key in ("optimized_mrna", "sequence", "best_sequence", "mrna"):
                val = res.get(key)
                if isinstance(val, str) and len(val) >= 9:
                    cand_seq = val
                    break
            if cand_seq is None and isinstance(res.get("results"), list) and res["results"]:
                first = res["results"][0]
                if isinstance(first, dict):
                    cand_seq = first.get("sequence") or first.get("optimized_mrna")
        if not cand_seq:
            return None
        cds_rna = cand_seq.upper().replace("T", "U")
        full_rna = utr5 + cds_rna
        head_win = full_rna[: min(len(full_rna), len(utr5) + 42)]
        _, mfe_5prime = RNA.fold(head_win)
        _, mfe_full = RNA.fold(full_rna[: min(len(full_rna), 1500)])
        codons = [cds_rna[i : i + 3] for i in range(0, len(cds_rna) - 2, 3)]
        weights = _HOST_WEIGHTS[host]
        cai_val = _cai(codons, weights)
        u_frac = full_rna.count("U") / max(len(full_rna), 1)
        return {
            "engine": "mRNAid",
            "full_rna": full_rna,
            "cds_rna": cds_rna,
            "mfe_5prime": round(float(mfe_5prime), 2),
            "mfe_full": round(float(mfe_full), 2),
            "cai": round(cai_val, 3),
            "u_pct": round(100.0 * u_frac, 1),
            "gc_pct": round(100.0 * (full_rna.count("G") + full_rna.count("C")) / max(len(full_rna), 1), 1),
        }
    except Exception:
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description="mRNA codon + secondary-structure optimizer.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--host", choices=["human", "e_coli", "s_cerevisiae"], default="human")
    parser.add_argument("--utr5", default="GGAAUAA")
    parser.add_argument("--deplete-u", default="true")
    parser.add_argument("--candidates", type=int, default=24)
    parser.add_argument("--temp", type=float, default=37.0)
    args = parser.parse_args()

    RNA.cvar.temperature = float(args.temp)
    deplete_u = str(args.deplete_u).strip().lower() in ("1", "true", "yes", "on")
    utr5 = re.sub(r"[^ACGU]", "", args.utr5.upper().replace("T", "U"))
    weights = _HOST_WEIGHTS[args.host]

    seq_name, raw_seq = _read_single_fasta(Path(args.input).resolve())
    if _is_nucleotide(raw_seq):
        baseline_rna = raw_seq.replace("T", "U")
        baseline_codons = [baseline_rna[i : i + 3] for i in range(0, len(baseline_rna) - 2, 3)]
        prot = _translate_rna(baseline_rna)
    else:
        prot = raw_seq.replace("*", "")
        baseline_codons = [max(_AA_CODONS.get(aa, ["GCC"]), key=lambda c: weights.get(c, 0.5)) for aa in prot]
        baseline_rna = "".join(baseline_codons)

    engine_used = "viennarna_fallback"
    best = _try_mrnaid_optimize(baseline_rna, utr5, args.host, deplete_u)
    if best is not None:
        engine_used = "mRNAid"
    else:
        rng = random.Random(42)
        for idx in range(max(1, args.candidates)):
            codons = _sample_candidate(prot, weights, deplete_u, rng) if idx > 0 else [
                (min(_AA_CODONS.get(aa, ["GCC"]), key=lambda c: -(c.count("A") + c.count("U"))) if p_i < 12 else
                 max(_AA_CODONS.get(aa, ["GCC"]), key=lambda c: weights.get(c, 0.5) - (0.3 * c.count("U") if deplete_u else 0.0)))
                for p_i, aa in enumerate(prot)
            ]
            cds_rna = "".join(codons) + "UGA"
            full_rna = utr5 + cds_rna
            head_win = full_rna[: min(len(full_rna), len(utr5) + 42)]
            _, mfe_5prime = RNA.fold(head_win)
            _, mfe_full = RNA.fold(full_rna[: min(len(full_rna), 1500)])
            cai_val = _cai(codons, weights)
            u_frac = full_rna.count("U") / max(len(full_rna), 1)
            mfe_per_nt = float(mfe_full) / max(len(full_rna[:1500]), 1)
            # Higher mfe_5prime (closer to 0 = accessible), higher CAI, lower global MFE/nt, lower U%
            score = 2.2 * float(mfe_5prime) + 18.0 * cai_val - 28.0 * mfe_per_nt - (10.0 * u_frac if deplete_u else 0.0)
            cand = {
                "score": score,
                "full_rna": full_rna,
                "cds_rna": cds_rna,
                "mfe_5prime": round(float(mfe_5prime), 2),
                "mfe_full": round(float(mfe_full), 2),
                "cai": round(cai_val, 3),
                "u_pct": round(100.0 * u_frac, 1),
                "gc_pct": round(100.0 * (full_rna.count("G") + full_rna.count("C")) / max(len(full_rna), 1), 1),
            }
            if best is None or cand["score"] > best["score"]:
                best = cand

    assert best is not None
    base_full = utr5 + baseline_rna
    xs, base_profile = _sliding_mfe(base_full)
    xs_opt, opt_profile = _sliding_mfe(str(best["full_rna"]))
    m = min(len(xs), len(xs_opt), len(base_profile), len(opt_profile))

    fasta_out = Path(args.fasta_out)
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    fasta_out.write_text(
        f">{seq_name}_optimized_mrna host={args.host} CAI={best['cai']} MFE5={best['mfe_5prime']}\n{best['full_rna']}\n",
        encoding="utf-8",
    )

    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["window_start_nt\tbaseline_window_mfe_kcal\toptimized_window_mfe_kcal\tdelta_mfe_kcal"]
    for i in range(m):
        d = opt_profile[i] - base_profile[i]
        lines.append(f"{xs[i]}\t{base_profile[i]:.2f}\t{opt_profile[i]:.2f}\t{d:.2f}")
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="y")
    fig, ax = plt.subplots(figsize=(9.2, 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)
    ax.plot(xs[:m], base_profile[:m], color="#94A3B8", lw=1.6, linestyle="--", label="Baseline CDS")
    ax.plot(xs[:m], opt_profile[:m], color="#2563EB", lw=2.0, label=f"Optimized mRNA (CAI={best['cai']:.2f})")
    ax.axvspan(1, max(36, len(utr5) + 36), color="#FEF3C7", alpha=0.55, label="5' Ribosome Loading Window")
    ax.set_xlabel("Transcript Window Start (nt)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Local Folding MFE (kcal/mol)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"mRNA 5'-Accessibility & Stability Optimization — {seq_name}", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(seq_name, table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    _, base_5prime = RNA.fold(base_full[: min(len(base_full), len(utr5) + 42)])
    summary = {
        "engine": engine_used,
        "sequence_id": seq_name,
        "protein_length_aa": len(prot),
        "host_organism": args.host,
        "deplete_uridine": deplete_u,
        "baseline_5prime_mfe_kcal": round(float(base_5prime), 2),
        "optimized_5prime_mfe_kcal": best["mfe_5prime"],
        "optimized_full_mfe_kcal": best["mfe_full"],
        "optimized_cai": best["cai"],
        "optimized_u_pct": best["u_pct"],
        "optimized_gc_pct": best["gc_pct"],
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
