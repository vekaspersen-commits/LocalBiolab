"""SantaLucia 1998 nearest-neighbor PCR primer designer."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

# SantaLucia 1998 unified NN parameters: (dH kcal/mol, dS cal/(mol*K))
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
    """Calculate melting temperature (C) via SantaLucia 1998 nearest-neighbor method."""
    s = seq.upper()
    if len(s) < 2:
        return 0.0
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


def design_pairs(
    seq: str,
    target_start: int = 1,
    target_end: int = 0,
    target_tm: float = 60.0,
    min_len: int = 18,
    max_len: int = 26,
    max_pairs: int = 5,
) -> list[dict[str, Any]]:
    n = len(seq)
    s_idx = max(0, target_start - 1)
    e_idx = n if target_end <= 0 else min(n, target_end)
    if e_idx - s_idx < max(min_len * 2, 40):
        raise ValueError(
            f"Target amplicon region ({s_idx + 1}..{e_idx}) is shorter than 40 bp."
        )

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

    summary = {"template_id": seq_id, "template_bp": len(seq), "pairs_designed": len(pairs), "top_pair": pairs[0]}
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"primer-design ranked {len(pairs)} primer pair(s); top amplicon = {pairs[0]['amplicon_bp']} bp.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
