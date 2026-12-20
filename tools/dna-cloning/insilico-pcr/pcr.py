#!/usr/bin/env python3
"""In-silico PCR simulator supporting linear/circular templates and primer mismatch scanning."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id = ""
    cur_seq: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id:
                records.append((cur_id, "".join(cur_seq).upper().replace("U", "T")))
            cur_id = s[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(s)
    if cur_id:
        records.append((cur_id, "".join(cur_seq).upper().replace("U", "T")))
    return records


def _find_hits(template: str, primer: str, max_mm: int, limit_len: int) -> list[tuple[int, int]]:
    """Return 0-based (start, mismatches) where primer matches template forward strand."""
    plen = len(primer)
    if plen == 0 or plen > len(template):
        return []
    hits: list[tuple[int, int]] = []
    for start in range(0, limit_len):
        if start + plen > len(template):
            break
        window = template[start : start + plen]
        mm = sum(1 for a, b in zip(window, primer) if a != b)
        if mm <= max_mm:
            # Enforce exact 3' last-base match when max_mm > 0 (standard polymerase specificity)
            if mm == 0 or window[-1] == primer[-1]:
                hits.append((start, mm))
    return hits


def _run_pydna_pcr(
    tmpl_id: str,
    tmpl_seq: str,
    fwd: str,
    rev: str,
    circular: bool,
    max_mm: int,
    min_len: int,
    max_len: int,
) -> list[dict[str, object]] | None:
    """Run PCR simulation using pydna when installed (exact annealing; falls back on mismatch scan if needed)."""
    try:
        from pydna.amplify import pcr as pydna_pcr
        from pydna.dseqrecord import Dseqrecord
        from pydna.primer import Primer
    except ImportError:
        return None
    try:
        template = Dseqrecord(tmpl_seq, circular=circular, name=tmpl_id)
        p_fwd = Primer(fwd, id="fwd")
        p_rev = Primer(rev, id="rev")
        # limit=len(primer) enforces full-length binding when max_mm==0; otherwise allow slightly shorter annealing
        limit = max(13, min(len(fwd), len(rev)) - max_mm)
        products = pydna_pcr(p_fwd, p_rev, template, limit=limit)
    except Exception:
        return None

    # pydna pcr() returns Amplicon list (may raise ValueError on no product)
    if not isinstance(products, list):
        products = [products]
    amplicons: list[dict[str, object]] = []
    for prod in products:
        aseq = str(prod.seq).upper()
        alen = len(aseq)
        if alen < min_len or alen > max_len:
            continue
        if circular and alen > len(tmpl_seq):
            continue
        # Estimate binding coordinates on (doubled if circular) template
        search = (tmpl_seq + tmpl_seq) if circular else tmpl_seq
        f_core = fwd[-min(13, len(fwd)) :]
        pos0 = search.find(f_core)
        start_1b = ((pos0 - (len(fwd) - len(f_core))) % len(tmpl_seq)) + 1 if pos0 >= 0 else 1
        end_1b = ((start_1b - 1 + alen - 1) % len(tmpl_seq)) + 1
        amplicons.append(
            {
                "amplicon_id": f"{tmpl_id}_amp{len(amplicons) + 1}",
                "start_1based": start_1b,
                "end_1based": end_1b,
                "length_bp": alen,
                "fwd_mismatches": 0,
                "rev_mismatches": 0,
                "sequence": aseq,
            }
        )
    return amplicons


def main() -> int:
    parser = argparse.ArgumentParser(description="Simulate PCR amplification on a DNA template.")
    parser.add_argument("--template", required=True)
    parser.add_argument("--primers-fasta", default="")
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--fwd", default="")
    parser.add_argument("--rev", default="")
    parser.add_argument("--max-mismatches", type=int, default=1)
    parser.add_argument("--min-len", type=int, default=50)
    parser.add_argument("--max-len", type=int, default=10000)
    parser.add_argument("--circular", default="false")
    args = parser.parse_args()

    templates = _read_fasta_records(Path(args.template))
    if not templates:
        print("[insilico-pcr] ERROR: Template FASTA contains no sequences.", file=sys.stderr)
        return 1
    tmpl_id, tmpl_seq = templates[0]

    fwd = "".join(c for c in args.fwd.strip().upper() if c in "ACGTN")
    rev = "".join(c for c in args.rev.strip().upper() if c in "ACGTN")
    if (not fwd or not rev) and args.primers_fasta.strip() and Path(args.primers_fasta).is_file():
        primer_recs = _read_fasta_records(Path(args.primers_fasta))
        for pid, pseq in primer_recs:
            low = pid.lower()
            if not fwd and ("fwd" in low or "forward" in low or low.endswith("_f")):
                fwd = pseq
            elif not rev and ("rev" in low or "reverse" in low or low.endswith("_r")):
                rev = pseq
        if not fwd and len(primer_recs) >= 1:
            fwd = primer_recs[0][1]
        if not rev and len(primer_recs) >= 2:
            rev = primer_recs[1][1]

    if not fwd or not rev:
        print("[insilico-pcr] ERROR: Provide both forward and reverse primers (or wire Primers FASTA).", file=sys.stderr)
        return 1

    circular = _parse_bool(args.circular)
    pydna_amps = _run_pydna_pcr(
        tmpl_id, tmpl_seq, fwd, rev, circular, args.max_mismatches, args.min_len, args.max_len
    )
    if pydna_amps is not None and (pydna_amps or args.max_mismatches == 0):
        amplicons = pydna_amps
        engine_used = "pydna"
    else:
        search_seq = (tmpl_seq + tmpl_seq) if circular else tmpl_seq
        limit_len = len(tmpl_seq) if circular else max(0, len(tmpl_seq) - len(fwd) + 1)

        fwd_hits = _find_hits(search_seq, fwd, args.max_mismatches, limit_len)
        rev_rc = _revcomp(rev)
        rev_hits = _find_hits(search_seq, rev_rc, args.max_mismatches, len(search_seq) - len(rev_rc) + 1)

        amplicons = []
        seen_spans: set[tuple[int, int]] = set()
        for f_start, f_mm in fwd_hits:
            for r_start, r_mm in rev_hits:
                r_end = r_start + len(rev_rc)
                amp_len = r_end - f_start
                if amp_len < args.min_len or amp_len > args.max_len:
                    continue
                if circular and amp_len > len(tmpl_seq):
                    continue
                key = (f_start % len(tmpl_seq), amp_len)
                if key in seen_spans:
                    continue
                seen_spans.add(key)
                amplicon_seq = fwd + search_seq[f_start + len(fwd) : r_start] + rev_rc
                amplicons.append(
                    {
                        "amplicon_id": f"{tmpl_id}_amp{len(amplicons) + 1}",
                        "start_1based": (f_start % len(tmpl_seq)) + 1,
                        "end_1based": ((r_end - 1) % len(tmpl_seq)) + 1,
                        "length_bp": len(amplicon_seq),
                        "fwd_mismatches": f_mm,
                        "rev_mismatches": r_mm,
                        "sequence": amplicon_seq,
                    }
                )
        # Prefer pydna label when pydna ran and confirmed 0 products
        engine_used = "pydna" if (pydna_amps is not None and not amplicons) else "python_fallback"

    for p_out in (Path(args.fasta_out), Path(args.table_out), Path(args.summary_out)):
        p_out.parent.mkdir(parents=True, exist_ok=True)

    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["amplicon_id", "start_1based", "end_1based", "length_bp", "fwd_mismatches", "rev_mismatches"])
        for a in amplicons:
            writer.writerow([a["amplicon_id"], a["start_1based"], a["end_1based"], a["length_bp"], a["fwd_mismatches"], a["rev_mismatches"]])

    if amplicons:
        fasta_text = "".join(f">{a['amplicon_id']} len={a['length_bp']}bp\n{a['sequence']}\n" for a in amplicons)
    else:
        fasta_text = f">{tmpl_id}_no_amplicon_found\nNNNN\n"
    Path(args.fasta_out).write_text(fasta_text, encoding="utf-8")

    summary = {
        "engine": engine_used,
        "template_id": tmpl_id,
        "template_length_bp": len(tmpl_seq),
        "circular": circular,
        "forward_primer": fwd,
        "reverse_primer": rev,
        "amplicons_found": len(amplicons),
        "specific_single_band": len(amplicons) == 1,
        "amplicon_lengths_bp": [a["length_bp"] for a in amplicons],
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[insilico-pcr] Found {len(amplicons)} amplicon(s): {summary['amplicon_lengths_bp']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
