"""PCR primer designer powered by Primer3 (primer3-py) with thermodynamic screening."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

try:
    import primer3
except ImportError:  # pragma: no cover - fallback when host Python lacks primer3-py
    primer3 = None  # type: ignore[assignment]

_LAST_ENGINE = "primer3-py" if primer3 is not None else "fallback_santalucia"

# SantaLucia 1998 unified NN parameters (used only if primer3-py is unavailable)
_NN_DH_DS: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
_REV_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(_REV_MAP)[::-1]


def parse_first_dna(text: str) -> tuple[str, str]:
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur_hdr is not None:
                break
            cur_hdr = st[1:].strip().split()[0] if st[1:].strip() else "template"
        elif cur_hdr is not None:
            chunks.append(st)
    if cur_hdr is None:
        return "template", "".join(ch for ch in text.upper() if ch.isalpha())
    return cur_hdr, "".join(ch for ch in "".join(chunks).upper() if ch.isalpha())


def primer_tm(seq: str, primer_nm: float = 500.0, na_mm: float = 50.0) -> float:
    """Calculate melting temperature (C) via Primer3 (fallback: SantaLucia 1998)."""
    s = seq.upper()
    if len(s) < 2:
        return 0.0
    if primer3 is not None:
        return round(float(primer3.calc_tm(s, mv_conc=na_mm, dna_conc=primer_nm)), 2)
    dh = 0.2 if s[0] in ("G", "C") else 2.2
    ds = -5.7 if s[0] in ("G", "C") else 6.9
    if s[-1] in ("G", "C"):
        dh += 0.1
        ds += -2.8
    else:
        dh += 2.3
        ds += 4.1
    for i in range(len(s) - 1):
        pair_dh, pair_ds = _NN_DH_DS.get(s[i : i + 2], (-8.0, -21.9))
        dh += pair_dh
        ds += pair_ds
    # Salt correction (Schildkraut / Owczarzy 1-term monovalent approximation)
    ds_salt = ds + 0.368 * (len(s) - 1) * math.log(max(1.0, na_mm) / 1000.0)
    r_gas = 1.987
    c_m = (primer_nm * 1e-9) / 4.0
    tm_k = (dh * 1000.0) / (ds_salt + r_gas * math.log(max(1e-12, c_m)))
    return round(tm_k - 273.15, 2)


def self_dimer_score(seq: str) -> int:
    rc = revcomp(seq.upper())
    s = seq.upper()
    best = 0
    for shift in range(-len(s) + 4, len(s) - 3):
        run = 0
        for i in range(len(s)):
            j = i + shift
            if 0 <= j < len(rc) and s[i] == rc[j]:
                run += 1
                if run > best:
                    best = run
            else:
                run = 0
    return best


def _primer3_thermo(fwd_seq: str, rev_seq: str, na_mm: float = 50.0, primer_nm: float = 500.0) -> dict[str, float]:
    """Return Primer3 hairpin, homodimer, and heterodimer melting temperatures (C)."""
    if primer3 is None:
        return {
            "fwd_hairpin_tm_c": 0.0,
            "rev_hairpin_tm_c": 0.0,
            "fwd_homodimer_tm_c": 0.0,
            "rev_homodimer_tm_c": 0.0,
            "pair_heterodimer_tm_c": 0.0,
        }
    kw = {"mv_conc": na_mm, "dna_conc": primer_nm}
    return {
        "fwd_hairpin_tm_c": round(float(primer3.calc_hairpin(fwd_seq, **kw).tm), 2),
        "rev_hairpin_tm_c": round(float(primer3.calc_hairpin(rev_seq, **kw).tm), 2),
        "fwd_homodimer_tm_c": round(float(primer3.calc_homodimer(fwd_seq, **kw).tm), 2),
        "rev_homodimer_tm_c": round(float(primer3.calc_homodimer(rev_seq, **kw).tm), 2),
        "pair_heterodimer_tm_c": round(float(primer3.calc_heterodimer(fwd_seq, rev_seq, **kw).tm), 2),
    }


def _design_with_primer3(
    seq: str,
    s_idx: int,
    e_idx: int,
    target_tm: float,
    min_len: int,
    max_len: int,
    max_pairs: int,
) -> list[dict[str, Any]]:
    subseq = seq[s_idx:e_idx]
    prod_min = max(40, min(100, len(subseq) - max_len))
    prod_max = len(subseq)
    opt_len = max(min_len, min(max_len, (min_len + max_len) // 2))

    attempts = [
        {
            "PRIMER_MIN_TM": max(40.0, target_tm - 6.0),
            "PRIMER_MAX_TM": min(80.0, target_tm + 6.0),
            "PRIMER_MAX_SELF_ANY_TH": 47.0,
            "PRIMER_MAX_SELF_END_TH": 47.0,
            "PRIMER_MAX_HAIRPIN_TH": 47.0,
            "PRIMER_PAIR_MAX_COMPL_ANY_TH": 47.0,
            "PRIMER_PAIR_MAX_COMPL_END_TH": 47.0,
        },
        {
            "PRIMER_MIN_TM": max(35.0, target_tm - 12.0),
            "PRIMER_MAX_TM": min(85.0, target_tm + 12.0),
            "PRIMER_MAX_SELF_ANY_TH": 80.0,
            "PRIMER_MAX_SELF_END_TH": 80.0,
            "PRIMER_MAX_HAIRPIN_TH": 80.0,
            "PRIMER_PAIR_MAX_COMPL_ANY_TH": 80.0,
            "PRIMER_PAIR_MAX_COMPL_END_TH": 80.0,
            "PRIMER_MIN_GC": 10.0,
            "PRIMER_MAX_GC": 90.0,
            "PRIMER_MAX_POLY_X": 8,
            "PRIMER_PAIR_MAX_DIFF_TM": 10.0,
        },
    ]

    result: dict[str, Any] = {}
    for extra in attempts:
        global_args: dict[str, Any] = {
            "PRIMER_OPT_TM": float(target_tm),
            "PRIMER_OPT_SIZE": opt_len,
            "PRIMER_MIN_SIZE": min_len,
            "PRIMER_MAX_SIZE": max_len,
            "PRIMER_NUM_RETURN": max_pairs,
            "PRIMER_SALT_MONOVALENT": 50.0,
            "PRIMER_DNA_CONC": 500.0,
            "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
            "PRIMER_PRODUCT_SIZE_RANGE": [[prod_min, prod_max]],
            **extra,
        }
        result = primer3.bindings.design_primers(
            seq_args={"SEQUENCE_ID": "target", "SEQUENCE_TEMPLATE": subseq},
            global_args=global_args,
        )
        if int(result.get("PRIMER_PAIR_NUM_RETURNED", 0)) > 0:
            break

    n_ret = int(result.get("PRIMER_PAIR_NUM_RETURNED", 0))
    rows: list[dict[str, Any]] = []
    for i in range(n_ret):
        fwd_seq = str(result[f"PRIMER_LEFT_{i}_SEQUENCE"])
        rev_seq = str(result[f"PRIMER_RIGHT_{i}_SEQUENCE"])
        f_pos, f_len = result[f"PRIMER_LEFT_{i}"]
        r_pos, r_len = result[f"PRIMER_RIGHT_{i}"]
        fwd_tm = round(float(result[f"PRIMER_LEFT_{i}_TM"]), 2)
        rev_tm = round(float(result[f"PRIMER_RIGHT_{i}_TM"]), 2)
        fwd_gc = round(float(result[f"PRIMER_LEFT_{i}_GC_PERCENT"]), 1)
        rev_gc = round(float(result[f"PRIMER_RIGHT_{i}_GC_PERCENT"]), 1)
        pair_pen = float(result[f"PRIMER_PAIR_{i}_PENALTY"])
        amplicon_bp = int(result[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"])
        thermo = _primer3_thermo(fwd_seq, rev_seq)
        rows.append(
            {
                "rank": i + 1,
                "fwd_seq": fwd_seq,
                "fwd_start_bp": s_idx + int(f_pos) + 1,
                "fwd_len": int(f_len),
                "fwd_tm_c": fwd_tm,
                "fwd_gc_pct": fwd_gc,
                "rev_seq": rev_seq,
                "rev_end_bp": s_idx + int(r_pos) + 1,
                "rev_len": int(r_len),
                "rev_tm_c": rev_tm,
                "rev_gc_pct": rev_gc,
                "tm_diff_c": round(abs(fwd_tm - rev_tm), 2),
                "amplicon_bp": amplicon_bp,
                "quality_score": round(max(0.0, 100.0 - pair_pen * 5.0), 1),
                **thermo,
            }
        )
    return rows


def design_pairs(
    seq: str,
    target_start: int = 1,
    target_end: int = 0,
    target_tm: float = 60.0,
    min_len: int = 18,
    max_len: int = 26,
    max_pairs: int = 5,
) -> list[dict[str, Any]]:
    global _LAST_ENGINE
    n = len(seq)
    s_idx = max(0, target_start - 1)
    e_idx = n if target_end <= 0 else min(n, target_end)
    if e_idx - s_idx < max(min_len * 2, 40):
        raise ValueError(
            f"Target amplicon region ({s_idx + 1}..{e_idx}) is shorter than 40 bp."
        )

    if primer3 is not None:
        p3_rows = _design_with_primer3(seq, s_idx, e_idx, target_tm, min_len, max_len, max_pairs)
        if p3_rows:
            _LAST_ENGINE = "primer3-py"
            return p3_rows

    _LAST_ENGINE = "fallback_santalucia"

    def _candidates(anchor_is_fwd: bool) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        max_shift = min(40, max(0, (e_idx - s_idx) // 6))
        for shift in range(0, max_shift + 1, 2):
            for plen in range(min_len, min(max_len, e_idx - s_idx) + 1):
                if anchor_is_fwd:
                    p_seq = seq[s_idx + shift : s_idx + shift + plen]
                    pos_1 = s_idx + shift + 1
                else:
                    raw = seq[e_idx - shift - plen : e_idx - shift]
                    p_seq = revcomp(raw)
                    pos_1 = e_idx - shift
                if len(p_seq) != plen:
                    continue
                tm = primer_tm(p_seq)
                gc = 100.0 * (p_seq.count("G") + p_seq.count("C")) / plen
                clamp = p_seq[-1] in ("G", "C")
                dimer = self_dimer_score(p_seq)
                penalty = abs(tm - target_tm) * 2.0 + abs(gc - 50.0) * 0.15 + (0.0 if clamp else 1.5) + max(0, dimer - 4) * 2.5
                out.append(
                    {
                        "seq": p_seq,
                        "pos": pos_1,
                        "len": plen,
                        "tm": tm,
                        "gc": round(gc, 1),
                        "gc_clamp": clamp,
                        "dimer": dimer,
                        "penalty": penalty,
                    }
                )
        out.sort(key=lambda c: c["penalty"])
        return out[:20]

    fwds = _candidates(True)
    revs = _candidates(False)
    combos: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    for f in fwds:
        for r in revs:
            amplicon_bp = r["pos"] - f["pos"] + 1
            if amplicon_bp < 40 or (f["seq"], r["seq"]) in seen:
                continue
            seen.add((f["seq"], r["seq"]))
            tm_diff = abs(f["tm"] - r["tm"])
            score = f["penalty"] + r["penalty"] + tm_diff * 2.5
            combos.append(
                {
                    "rank": 0,
                    "fwd_seq": f["seq"],
                    "fwd_start_bp": f["pos"],
                    "fwd_len": f["len"],
                    "fwd_tm_c": f["tm"],
                    "fwd_gc_pct": f["gc"],
                    "rev_seq": r["seq"],
                    "rev_end_bp": r["pos"],
                    "rev_len": r["len"],
                    "rev_tm_c": r["tm"],
                    "rev_gc_pct": r["gc"],
                    "tm_diff_c": round(tm_diff, 2),
                    "amplicon_bp": amplicon_bp,
                    "quality_score": round(max(0.0, 100.0 - score), 1),
                    **_primer3_thermo(f["seq"], r["seq"]),
                }
            )
    combos.sort(key=lambda p: (-float(p["quality_score"]), -int(p["amplicon_bp"])))
    top = combos[:max_pairs]
    for idx, row in enumerate(top, start=1):
        row["rank"] = idx
    return top


def main() -> int:
    parser = argparse.ArgumentParser(description="Design thermodynamic PCR primers.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--fasta-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--target-start", type=int, default=1)
    parser.add_argument("--target-end", type=int, default=0)
    parser.add_argument("--target-tm", type=float, default=60.0)
    parser.add_argument("--min-len", type=int, default=18)
    parser.add_argument("--max-len", type=int, default=26)
    parser.add_argument("--max-pairs", type=int, default=5)
    args = parser.parse_args()

    seq_id, seq = parse_first_dna(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not seq:
        raise RuntimeError(f"No DNA sequence found in '{args.in_path}'.")

    pairs = design_pairs(
        seq=seq,
        target_start=args.target_start,
        target_end=args.target_end,
        target_tm=args.target_tm,
        min_len=args.min_len,
        max_len=args.max_len,
        max_pairs=args.max_pairs,
    )
    if not pairs:
        raise RuntimeError("Could not design primer pairs for the requested template/bounds.")

    for p in (args.table_out, args.fasta_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "rank", "fwd_seq", "fwd_start_bp", "fwd_len", "fwd_tm_c", "fwd_gc_pct",
                "rev_seq", "rev_end_bp", "rev_len", "rev_tm_c", "rev_gc_pct",
                "tm_diff_c", "amplicon_bp", "quality_score",
                "fwd_hairpin_tm_c", "rev_hairpin_tm_c",
                "fwd_homodimer_tm_c", "rev_homodimer_tm_c", "pair_heterodimer_tm_c",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(pairs)

    fa_lines: list[str] = []
    for row in pairs:
        fa_lines.append(f">{seq_id}_pair{row['rank']}_F Tm={row['fwd_tm_c']}C\n{row['fwd_seq']}\n")
        fa_lines.append(f">{seq_id}_pair{row['rank']}_R Tm={row['rev_tm_c']}C\n{row['rev_seq']}\n")
    args.fasta_out.write_text("".join(fa_lines), encoding="utf-8")

    summary = {
        "engine": _LAST_ENGINE,
        "template_id": seq_id,
        "template_bp": len(seq),
        "pairs_designed": len(pairs),
        "top_pair": pairs[0],
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"primer-design ({_LAST_ENGINE}) ranked {len(pairs)} primer pair(s); top amplicon = {pairs[0]['amplicon_bp']} bp.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
