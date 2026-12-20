"""CRISPR Cas9 / Cas12a PAM scanner and gRNA efficiency scorer."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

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
            cur_hdr = st[1:].strip().split()[0] if st[1:].strip() else "target"
        elif cur_hdr is not None:
            chunks.append(st)
    if cur_hdr is None:
        return "target", "".join(ch for ch in text.upper() if ch.isalpha())
    return cur_hdr, "".join(ch for ch in "".join(chunks).upper() if ch.isalpha())


def _matches_pam(pam: str, nuclease: str) -> bool:
    if nuclease == "SpCas9_NGG":
        return len(pam) == 3 and pam[1:] == "GG" and pam[0] in "ACGT"
    if nuclease == "SaCas9_NNGRRT":
        return (
            len(pam) == 6
            and pam[0] in "ACGT"
            and pam[1] in "ACGT"
            and pam[2] == "G"
            and pam[3] in "AG"
            and pam[4] in "AG"
            and pam[5] == "T"
        )
    if nuclease == "Cas12a_TTTV":
        return len(pam) == 4 and pam[:3] == "TTT" and pam[3] in "ACG"
    return False


def _score_spacer(spacer: str, pam: str, nuclease: str, seed_hits: int) -> tuple[float, list[str]]:
    flags: list[str] = []
    gc = 100.0 * (spacer.count("G") + spacer.count("C")) / max(1, len(spacer))
    score = 72.0 - abs(gc - 52.5) * 0.7

    if "TTTT" in spacer:
        score -= 30.0
        flags.append("polyT_U6_stop")
    if nuclease.startswith("SpCas9") and spacer[-1] == "G":
        score += 10.0
    elif nuclease.startswith("SpCas9") and spacer[-1] == "T":
        score -= 8.0
    if nuclease == "SpCas9_NGG" and pam[0] in ("C", "A"):
        score += 4.0
    if re.search(r"([ACGT])\1{3,}", spacer):
        score -= 10.0
        flags.append("homopolymer")
    if seed_hits > 1:
        score -= 22.0 * (seed_hits - 1)
        flags.append(f"non_unique_seed({seed_hits}x)")
    return round(max(0.0, min(100.0, score)), 1), flags


def _score_with_rs3(hits: list[dict[str, Any]], dna: str, rc: str, spacer_len: int) -> tuple[list[float] | None, str]:
    """Score SpCas9 30-mer contexts using Broad Institute Rule Set 3 (`rs3`) when installed."""
    if spacer_len != 20 or not hits:
        return None, "heuristic_fallback"
    try:
        from rs3.seq import predict_seq
    except ImportError:
        return None, "heuristic_fallback"

    contexts: list[str] = []
    valid_idx: list[int] = []
    for i, h in enumerate(hits):
        ctx = h.get("context30", "")
        if len(ctx) == 30 and set(ctx).issubset({"A", "C", "G", "T"}):
            contexts.append(ctx)
            valid_idx.append(i)
    if not contexts:
        return None, "heuristic_fallback"
    try:
        raw_preds = list(predict_seq(contexts, sequence_tracr="Chen2013"))
    except Exception:
        return None, "heuristic_fallback"

    scores: list[float | None] = [None] * len(hits)
    for i, pred in zip(valid_idx, raw_preds):
        # Convert rs3 z-like logit score (approx -3..+3) cleanly to a 0-100 scale
        scaled = max(0.0, min(100.0, 50.0 + float(pred) * 16.5))
        scores[i] = round(scaled, 1)
    return [float(s) if s is not None else -1.0 for s in scores], "rs3"


def scan_grnas(
    dna: str,
    nuclease: str = "SpCas9_NGG",
    spacer_len: int = 20,
    min_gc: float = 35.0,
    max_gc: float = 75.0,
    top_n: int = 25,
) -> list[dict[str, Any]]:
    guides, _ = scan_grnas_with_engine(dna, nuclease, spacer_len, min_gc, max_gc, top_n)
    return guides


def scan_grnas_with_engine(
    dna: str,
    nuclease: str = "SpCas9_NGG",
    spacer_len: int = 20,
    min_gc: float = 35.0,
    max_gc: float = 75.0,
    top_n: int = 25,
) -> tuple[list[dict[str, Any]], str]:
    pam_len = {"SpCas9_NGG": 3, "SaCas9_NNGRRT": 6, "Cas12a_TTTV": 4}[nuclease]
    is_5prime_pam = nuclease == "Cas12a_TTTV"
    n = len(dna)
    rc = revcomp(dna)

    raw_hits: list[dict[str, Any]] = []
    for strand, seq in (("+", dna), ("-", rc)):
        win = spacer_len + pam_len
        for idx in range(0, len(seq) - win + 1):
            if is_5prime_pam:
                pam = seq[idx : idx + pam_len]
                spacer = seq[idx + pam_len : idx + win]
                cut_s = idx + pam_len + min(spacer_len, 18)
                fwd_start = (idx + 1) if strand == "+" else (n - (idx + win) + 1)
                context30 = ""
            else:
                spacer = seq[idx : idx + spacer_len]
                pam = seq[idx + spacer_len : idx + win]
                cut_s = idx + max(1, spacer_len - 3)
                fwd_start = (idx + 1) if strand == "+" else (n - (idx + win) + 1)
                context30 = seq[idx - 4 : idx + 26] if (nuclease == "SpCas9_NGG" and spacer_len == 20 and idx >= 4 and idx + 26 <= len(seq)) else ""

            if "N" in spacer or not _matches_pam(pam, nuclease):
                continue
            gc = 100.0 * (spacer.count("G") + spacer.count("C")) / spacer_len
            if gc < min_gc - 1e-6 or gc > max_gc + 1e-6:
                continue
            cut_pos = (cut_s + 1) if strand == "+" else (n - cut_s)
            seed = spacer[:10] if is_5prime_pam else spacer[-10:]
            raw_hits.append(
                {
                    "strand": strand,
                    "start_bp": fwd_start,
                    "cut_site_bp": cut_pos,
                    "spacer": spacer,
                    "pam": pam,
                    "gc_pct": round(gc, 1),
                    "seed": seed,
                    "context30": context30,
                }
            )

    seed_counts: dict[str, int] = {}
    for h in raw_hits:
        seed_counts[h["seed"]] = seed_counts.get(h["seed"], 0) + 1

    rs3_scores: list[float] | None = None
    engine_used = "heuristic_fallback"
    if nuclease == "SpCas9_NGG":
        rs3_scores, engine_used = _score_with_rs3(raw_hits, dna, rc, spacer_len)

    scored: list[dict[str, Any]] = []
    for idx, h in enumerate(raw_hits):
        heur_sc, flags = _score_spacer(h["spacer"], h["pam"], nuclease, seed_counts[h["seed"]])
        final_sc = rs3_scores[idx] if (rs3_scores is not None and rs3_scores[idx] >= 0.0) else heur_sc
        scored.append(
            {
                "rank": 0,
                "nuclease": nuclease,
                "strand": h["strand"],
                "start_bp": h["start_bp"],
                "cut_site_bp": h["cut_site_bp"],
                "spacer_seq": h["spacer"],
                "pam": h["pam"],
                "gc_pct": h["gc_pct"],
                "efficiency_score": final_sc,
                "warnings": ",".join(flags) if flags else "clean",
            }
        )
    scored.sort(key=lambda r: (-float(r["efficiency_score"]), int(r["start_bp"])))
    top = scored[:top_n]
    for rank, item in enumerate(top, start=1):
        item["rank"] = rank
    return top, engine_used


def main() -> int:
    parser = argparse.ArgumentParser(description="Find and score CRISPR gRNA targets.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--fasta-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--nuclease", choices=["SpCas9_NGG", "SaCas9_NNGRRT", "Cas12a_TTTV"], default="SpCas9_NGG")
    parser.add_argument("--spacer-len", type=int, default=20)
    parser.add_argument("--min-gc", type=float, default=35.0)
    parser.add_argument("--max-gc", type=float, default=75.0)
    parser.add_argument("--top-n", type=int, default=25)
    args = parser.parse_args()

    seq_id, dna = parse_first_dna(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not dna:
        raise RuntimeError(f"No DNA sequence found in '{args.in_path}'.")

    guides, engine_used = scan_grnas_with_engine(
        dna,
        nuclease=args.nuclease,
        spacer_len=args.spacer_len,
        min_gc=args.min_gc,
        max_gc=args.max_gc,
        top_n=args.top_n,
    )

    for p in (args.table_out, args.fasta_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["rank", "nuclease", "strand", "start_bp", "cut_site_bp", "spacer_seq", "pam", "gc_pct", "efficiency_score", "warnings"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(guides)

    fa_lines = [
        f">{seq_id}_gRNA_{g['rank']} strand={g['strand']} PAM={g['pam']} score={g['efficiency_score']}\n{g['spacer_seq']}\n"
        for g in guides
    ]
    args.fasta_out.write_text("".join(fa_lines) or f">{seq_id}_no_guides_found\nNNNN\n", encoding="utf-8")

    summary = {
        "engine": engine_used,
        "target_id": seq_id,
        "target_bp": len(dna),
        "nuclease": args.nuclease,
        "guides_exported": len(guides),
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"crispr-grna-finder found {len(guides)} {args.nuclease} guide(s) on {seq_id}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
