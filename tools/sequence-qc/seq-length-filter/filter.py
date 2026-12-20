"""Filter FASTA sequences within percentage bounds using SeqKit (with Python fallback)."""

from __future__ import annotations

import argparse
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in ("1", "true", "yes", "on")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Parse multiline FASTA text into (header, sequence) tuples."""
    records: list[tuple[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_hdr is not None:
                records.append((cur_hdr, "".join(chunks)))
            cur_hdr = line[1:].strip() or f"seq_{len(records) + 1}"
            chunks = []
        elif cur_hdr is not None:
            chunks.append(line)
    if cur_hdr is not None:
        records.append((cur_hdr, "".join(chunks)))
    return records


def effective_length(seq: str, strip_gaps: bool) -> int:
    if not strip_gaps:
        return len(seq)
    return sum(1 for ch in seq if ch not in ("-", ".", " ", "*"))


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    lines: list[str] = []
    for hdr, seq in records:
        lines.append(f">{hdr}")
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80])
    path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def filter_sequences(
    in_path: Path,
    filtered_out: Path,
    removed_out: Path,
    summary_out: Path,
    min_pct: float = 80.0,
    max_pct: float = 120.0,
    target_length: int = 0,
    reference_path: Path | None = None,
    strip_gaps: bool = True,
    keep_reference: bool = True,
) -> dict[str, int]:
    """Filter FASTA sequences by length percentage bounds and write outputs."""
    records = parse_fasta(in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise ValueError(f"Input FASTA '{in_path}' contains no sequences.")

    ref_hdr_raw: str | None = None
    ref_seq_raw: str | None = None
    if reference_path is not None and reference_path.is_file():
        ref_recs = parse_fasta(reference_path.read_text(encoding="utf-8", errors="replace"))
        if not ref_recs:
            raise ValueError(f"Reference FASTA '{reference_path}' contains no sequences.")
        ref_hdr_raw, ref_seq_raw = ref_recs[0]

    if target_length > 0:
        tgt_len = target_length
    elif ref_seq_raw is not None:
        tgt_len = max(1, effective_length(ref_seq_raw, strip_gaps))
    else:
        tgt_len = max(1, effective_length(records[0][1], strip_gaps))

    if keep_reference and ref_hdr_raw is not None and ref_seq_raw is not None:
        ref_ug = "".join(ch for ch in ref_seq_raw.upper() if ch not in ("-", ".", " ", "*"))
        already_in = any(
            "".join(ch for ch in seq.upper() if ch not in ("-", ".", " ", "*")) == ref_ug
            for _, seq in records
        )
        if not already_in:
            records = [(ref_hdr_raw, ref_ug), *records]

    min_len = math.ceil(tgt_len * (min_pct / 100.0))
    max_len = math.floor(tgt_len * (max_pct / 100.0))

    kept: list[tuple[str, str]] = []
    removed: list[tuple[str, str]] = []
    tsv_lines = ["seq_id\tlength\ttarget_length\tpct_of_target\tstatus\treason\n"]

    seqkit_bin = shutil.which("seqkit")
    seqkit_lengths: list[int] | None = None
    engine_used = "python_fallback"
    if seqkit_bin is not None:
        with tempfile.TemporaryDirectory() as tmp:
            t_in = Path(tmp) / "in.fasta"
            write_fasta(t_in, records)
            t_meas = t_in
            if strip_gaps:
                t_degap = Path(tmp) / "degap.fasta"
                degap_proc = subprocess.run(
                    [seqkit_bin, "seq", "-g", "-o", str(t_degap), str(t_in)],
                    capture_output=True,
                    text=True,
                )
                if degap_proc.returncode == 0 and t_degap.is_file():
                    t_meas = t_degap
            tab_proc = subprocess.run(
                [seqkit_bin, "fx2tab", "-n", "-l", str(t_meas)],
                capture_output=True,
                text=True,
            )
            if tab_proc.returncode == 0:
                parsed_lens: list[int] = []
                for ln in tab_proc.stdout.splitlines():
                    parts = ln.split("\t")
                    if len(parts) >= 2:
                        try:
                            parsed_lens.append(int(parts[-1]))
                        except ValueError:
                            pass
                if len(parsed_lens) == len(records):
                    seqkit_lengths = parsed_lens
                    engine_used = "seqkit"

    for idx, (hdr, seq) in enumerate(records):
        seq_id = hdr.split()[0]
        if seqkit_lengths is not None:
            # Strip trailing stop '*' if present to stay consistent with effective_length
            seq_len = seqkit_lengths[idx] - (seq.count("*") + seq.count(" ") if strip_gaps else 0)
            seq_len = max(0, seq_len)
        else:
            seq_len = effective_length(seq, strip_gaps)
        pct = (100.0 * seq_len / tgt_len) if tgt_len > 0 else 0.0

        if keep_reference and idx == 0:
            kept.append((hdr, seq))
            tsv_lines.append(f"{seq_id}\t{seq_len}\t{tgt_len}\t{pct:.2f}\tkept\treference_sequence\n")
        elif seq_len < min_len:
            removed.append((hdr, seq))
            tsv_lines.append(
                f"{seq_id}\t{seq_len}\t{tgt_len}\t{pct:.2f}\tremoved\ttoo_short (<{min_len} aa / {min_pct:.1f}%)\n"
            )
        elif seq_len > max_len:
            removed.append((hdr, seq))
            tsv_lines.append(
                f"{seq_id}\t{seq_len}\t{tgt_len}\t{pct:.2f}\tremoved\ttoo_long (>{max_len} aa / {max_pct:.1f}%)\n"
            )
        else:
            kept.append((hdr, seq))
            tsv_lines.append(f"{seq_id}\t{seq_len}\t{tgt_len}\t{pct:.2f}\tkept\twithin_bounds\n")

    filtered_out.parent.mkdir(parents=True, exist_ok=True)
    removed_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    write_fasta(filtered_out, kept)
    write_fasta(removed_out, removed)
    summary_out.write_text("".join(tsv_lines), encoding="utf-8")

    return {
        "engine": engine_used,
        "total": len(records),
        "kept": len(kept),
        "removed": len(removed),
        "target_length": tgt_len,
        "min_length": min_len,
        "max_length": max_len,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Filter FASTA sequences by percentage of target length.")
    parser.add_argument("--in", dest="in_fasta", required=True)
    parser.add_argument("--reference", default="")
    parser.add_argument("--filtered-out", required=True)
    parser.add_argument("--removed-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-pct", type=float, default=80.0)
    parser.add_argument("--max-pct", type=float, default=120.0)
    parser.add_argument("--target-length", type=int, default=0)
    parser.add_argument("--strip-gaps", default="true")
    parser.add_argument("--keep-reference", default="true")
    args = parser.parse_args()

    ref_path = Path(args.reference.strip()) if args.reference.strip() else None
    try:
        stats = filter_sequences(
            in_path=Path(args.in_fasta),
            filtered_out=Path(args.filtered_out),
            removed_out=Path(args.removed_out),
            summary_out=Path(args.summary_out),
            min_pct=args.min_pct,
            max_pct=args.max_pct,
            target_length=args.target_length,
            reference_path=ref_path,
            strip_gaps=parse_bool(args.strip_gaps),
            keep_reference=parse_bool(args.keep_reference),
        )
    except Exception as exc:
        print(f"Sequence length filter error: {exc}", file=sys.stderr)
        return 1

    print(
        f"Filtered {stats['total']} sequence(s) ({stats.get('engine', 'python')}) around target={stats['target_length']} aa "
        f"[{stats['min_length']}..{stats['max_length']} aa]: kept {stats['kept']}, removed {stats['removed']}."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
