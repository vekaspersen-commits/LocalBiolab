"""Sanger .ab1 chromatogram & FASTA clone verification against a reference DNA sequence."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq


def _trim_by_phred(seq_str: str, quals: list[int], min_q: int) -> tuple[str, list[int], int, int]:
    """Trim low-quality 5' and 3' ends using a sliding 5-bp window average >= min_q."""
    n = len(seq_str)
    if n < 10 or not quals:
        return seq_str, quals, 0, n
    win = 5
    start = 0
    for i in range(0, max(1, n - win + 1)):
        if sum(quals[i : i + win]) / win >= min_q:
            start = i
            break
    end = n
    for j in range(n, max(start + win, win) - 1, -1):
        if sum(quals[j - win : j]) / win >= min_q:
            end = j
            break
    if end <= start:
        return seq_str, quals, 0, n
    return seq_str[start:end], quals[start:end], start, end


def _align_and_find_variants(ref_seq: str, read_seq: str) -> tuple[str, list[dict], float, int]:
    """Align read (both + and - strands) to reference and extract SNPs/indels."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    # Free end gaps on reference so partial Sanger reads align cleanly inside a full plasmid
    aligner.target_end_gap_score = 0.0

    fwd_aln = aligner.align(ref_seq, read_seq)[0]
    rc_read = str(Seq(read_seq).reverse_complement())
    rc_aln = aligner.align(ref_seq, rc_read)[0]

    if rc_aln.score > fwd_aln.score:
        strand = "reverse_complement"
        aln = rc_aln
        aligned_read = rc_read
    else:
        strand = "forward"
        aln = fwd_aln
        aligned_read = read_seq

    ref_blocks, qry_blocks = aln.aligned
    variants: list[dict] = []
    matches = 0
    aligned_len = 0

    for b_idx, ((r_s, r_e), (q_s, q_e)) in enumerate(zip(ref_blocks, qry_blocks)):
        # Check gap before this aligned block
        if b_idx > 0:
            prev_r_e = ref_blocks[b_idx - 1][1]
            prev_q_e = qry_blocks[b_idx - 1][1]
            r_gap = r_s - prev_r_e
            q_gap = q_s - prev_q_e
            if r_gap > 0 and q_gap == 0:
                del_bases = ref_seq[prev_r_e:r_s]
                variants.append({
                    "ref_pos_1based": prev_r_e + 1,
                    "type": "DELETION",
                    "ref_base": del_bases,
                    "read_base": "-",
                    "frameshift": len(del_bases) % 3 != 0,
                })
                aligned_len += len(del_bases)
            elif q_gap > 0 and r_gap == 0:
                ins_bases = aligned_read[prev_q_e:q_s]
                variants.append({
                    "ref_pos_1based": r_s + 1,
                    "type": "INSERTION",
                    "ref_base": "-",
                    "read_base": ins_bases,
                    "frameshift": len(ins_bases) % 3 != 0,
                })
                aligned_len += len(ins_bases)
            elif r_gap > 0 and q_gap > 0:
                variants.append({
                    "ref_pos_1based": prev_r_e + 1,
                    "type": "COMPLEX",
                    "ref_base": ref_seq[prev_r_e:r_s],
                    "read_base": aligned_read[prev_q_e:q_s],
                    "frameshift": abs(r_gap - q_gap) % 3 != 0,
                })
                aligned_len += max(r_gap, q_gap)

        for offset in range(r_e - r_s):
            rb = ref_seq[r_s + offset]
            qb = aligned_read[q_s + offset]
            aligned_len += 1
            if rb == qb:
                matches += 1
            else:
                variants.append({
                    "ref_pos_1based": r_s + offset + 1,
                    "type": "SNP",
                    "ref_base": rb,
                    "read_base": qb,
                    "frameshift": False,
                })

    pct_id = round((matches / max(1, aligned_len)) * 100.0, 2)
    return strand, variants, pct_id, aligned_len


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Sanger .ab1 or FASTA read against reference plasmid.")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--query", default="")
    parser.add_argument("--ab1-path", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-q", type=int, default=20)
    parser.add_argument("--trim-ends", default="true")
    args = parser.parse_args()

    ref_rec = next(SeqIO.parse(str(Path(args.reference).resolve()), "fasta"), None)
    if ref_rec is None:
        raise ValueError("Reference FASTA contains no sequence.")
    ref_seq = str(ref_rec.seq).upper()

    ab1_str = args.ab1_path.strip()
    qry_str = args.query.strip()
    quals: list[int] = []
    source_kind = "fasta"

    if ab1_str and Path(ab1_str).is_file():
        rec = SeqIO.read(ab1_str, "abi")
        raw_read = str(rec.seq).upper()
        quals = list(rec.letter_annotations.get("phred_quality", []))
        source_kind = "ab1"
    elif qry_str and Path(qry_str).is_file():
        rec = next(SeqIO.parse(qry_str, "fasta"), None)
        if rec is None:
            raise ValueError("Query FASTA contains no sequence.")
        raw_read = str(rec.seq).upper()
    else:
        raise ValueError("Provide either a valid Sanger .ab1 file path or connect Query Sanger Read FASTA.")

    trim_flag = str(args.trim_ends).strip().lower() in ("1", "true", "yes")
    if source_kind == "ab1" and trim_flag and quals:
        trimmed_read, trimmed_quals, t_start, t_end = _trim_by_phred(raw_read, quals, args.min_q)
    else:
        trimmed_read, trimmed_quals, t_start, t_end = raw_read, quals, 0, len(raw_read)

    strand, variants, pct_id, aligned_len = _align_and_find_variants(ref_seq, trimmed_read)

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    tsv_lines = ["ref_pos_1based\tvariant_type\tref_base\tread_base\tframeshift_risk"]
    for v in variants:
        tsv_lines.append(
            f"{v['ref_pos_1based']}\t{v['type']}\t{v['ref_base']}\t{v['read_base']}\t{v['frameshift']}"
        )
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(9.5, 4.0), dpi=140)
    if quals:
        xs = list(range(1, len(quals) + 1))
        ax.plot(xs, quals, color="#2563EB", lw=1.0, label="Phred Quality")
        ax.axhline(args.min_q, color="#EF4444", ls="--", lw=1.0, label=f"Q{args.min_q} cutoff")
        if t_start > 0:
            ax.axvspan(1, t_start, color="#94A3B8", alpha=0.25, label="Trimmed 5'")
        if t_end < len(quals):
            ax.axvspan(t_end, len(quals), color="#94A3B8", alpha=0.25, label="Trimmed 3'")
        ax.set_ylabel("Phred Quality Score")
        ax.set_xlabel("Read Base Position")
        ax.legend(fontsize=8)
    else:
        ax.barh(["Identity (%)"], [pct_id], color="#10B981" if not variants else "#F59E0B")
        ax.set_xlim(0, 105)
        ax.set_xlabel("Alignment Identity (%)")
    ax.set_title(
        f"Sanger Verification ({strand}): {pct_id:.2f}% identity, {len(variants)} variant(s)"
    )
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    has_frameshift = any(v["frameshift"] for v in variants)
    verdict = (
        "EXACT MATCH: 100% clone sequence verification."
        if not variants and pct_id == 100.0
        else (
            f"FRAMESHIFT ALERT: {len(variants)} variant(s) detected ({pct_id:.2f}% identity)."
            if has_frameshift
            else f"{len(variants)} variant(s) detected ({pct_id:.2f}% identity, in-frame)."
        )
    )
    summary = {
        "source_kind": source_kind,
        "strand": strand,
        "raw_read_length": len(raw_read),
        "trimmed_read_length": len(trimmed_read),
        "aligned_length": aligned_len,
        "identity_percent": pct_id,
        "variant_count": len(variants),
        "has_frameshift": has_frameshift,
        "mean_phred_q": round(sum(trimmed_quals) / len(trimmed_quals), 1) if trimmed_quals else None,
        "verdict": verdict,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
