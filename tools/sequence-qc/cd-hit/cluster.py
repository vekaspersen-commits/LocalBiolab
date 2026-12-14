"""CD-HIT protein sequence & alignment dereplication wrapper with automatic word-size selection."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import uuid
from pathlib import Path
from typing import Any

_CLSTR_MEMBER_RE = re.compile(r"^\d+\s+(\d+)aa,\s+>(.+?)\.\.\.\s+(.*)$")


def select_word_size(identity: float) -> int:
    """Choose required CD-HIT protein word length (-n) from identity threshold (-c)."""
    if identity >= 0.70:
        return 5
    if identity >= 0.60:
        return 4
    if identity >= 0.50:
        return 3
    return 2


def parse_sequences_or_alignment(text: str) -> tuple[list[tuple[str, str, str]], bool]:
    """Parse FASTA/aligned FASTA, Stockholm, or Clustal into ([(seq_id, header, raw_seq)], is_aligned)."""
    stripped = text.lstrip()
    fmt = "fasta"
    records: list[tuple[str, str, str]] = []

    if stripped.startswith("# STOCKHOLM"):
        fmt = "stockholm"
        order: list[str] = []
        seqs: dict[str, list[str]] = {}
        for raw in text.splitlines():
            line = raw.strip()
            if not line or line.startswith("#") or line == "//":
                continue
            parts = line.split(None, 1)
            if len(parts) < 2:
                continue
            sid, chunk = parts[0], re.sub(r"\s+", "", parts[1])
            if sid not in seqs:
                seqs[sid] = []
                order.append(sid)
            seqs[sid].append(chunk)
        records = [(sid, sid, "".join(seqs[sid])) for sid in order]
    elif stripped.upper().startswith("CLUSTAL"):
        fmt = "clustal"
        order = []
        seqs = {}
        for raw in text.splitlines()[1:]:
            if not raw.strip():
                continue
            if raw[0].isspace():
                # Clustal conservation marker line (*, :, .)
                continue
            parts = raw.split()
            if len(parts) < 2:
                continue
            sid, chunk = parts[0], re.sub(r"\s+", "", parts[1])
            if sid not in seqs:
                seqs[sid] = []
                order.append(sid)
            seqs[sid].append(chunk)
        records = [(sid, sid, "".join(seqs[sid])) for sid in order]
    else:
        cur_header: str | None = None
        chunks: list[str] = []
        for raw in text.splitlines():
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_header is not None:
                    sid = cur_header.split()[0] if cur_header.split() else f"seq_{len(records) + 1}"
                    records.append((sid, cur_header, "".join(chunks)))
                cur_header = line[1:].strip() or f"seq_{len(records) + 1}"
                chunks = []
            elif cur_header is not None:
                chunks.append(re.sub(r"\s+", "", line))
        if cur_header is not None:
            sid = cur_header.split()[0] if cur_header.split() else f"seq_{len(records) + 1}"
            records.append((sid, cur_header, "".join(chunks)))

    has_gaps = any(("-" in seq or "." in seq) for _, _, seq in records)
    lengths = [len(seq) for _, _, seq in records if seq]
    uniform_long = len(lengths) >= 2 and min(lengths) >= 10 and len(set(lengths)) == 1
    is_aligned = (fmt in {"stockholm", "clustal"}) or has_gaps or uniform_long
    return records, is_aligned


def _wrap_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def parse_clstr_file(text: str) -> list[dict[str, Any]]:
    """Parse CD-HIT .clstr text into per-cluster summary dictionaries."""
    clusters: list[dict[str, Any]] = []
    cur_id: int | None = None
    members: list[dict[str, Any]] = []

    def _flush() -> None:
        if cur_id is None or not members:
            return
        rep = next((m for m in members if m["is_rep"]), members[0])
        clusters.append(
            {
                "cluster_id": cur_id,
                "size": len(members),
                "representative": rep["seq_id"],
                "rep_length": rep["length"],
                "members": [m["seq_id"] for m in members],
            }
        )

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">Cluster "):
            _flush()
            try:
                cur_id = int(line.split()[1])
            except (IndexError, ValueError):
                cur_id = len(clusters)
            members = []
            continue
        m = _CLSTR_MEMBER_RE.match(line)
        if m:
            seq_len = int(m.group(1))
            seq_id = m.group(2).strip().split()[0]
            tail = m.group(3).strip()
            members.append(
                {
                    "seq_id": seq_id,
                    "length": seq_len,
                    "is_rep": tail == "*",
                }
            )
    _flush()
    return clusters


def main() -> int:
    parser = argparse.ArgumentParser(description="Cluster FASTA sequences or alignments with CD-HIT.")
    parser.add_argument("--in", dest="in_fasta", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--aligned-out", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--identity", type=float, default=0.90)
    parser.add_argument("--cov-short", type=float, default=0.80)
    parser.add_argument("--cov-long", type=float, default=0.0)
    parser.add_argument("--memory-mb", type=int, default=4000)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    in_path = Path(args.in_fasta)
    out_fasta = Path(args.fasta_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    raw_text = in_path.read_text(encoding="utf-8", errors="replace")
    records, is_aligned = parse_sequences_or_alignment(raw_text)
    if not records:
        print(f"No sequences or alignment rows found in {in_path}", file=sys.stderr)
        return 1

    identity = max(0.40, min(1.0, args.identity))
    word_size = select_word_size(identity)

    aligned_lookup: dict[str, tuple[str, str]] = {}
    ungapped_lines: list[str] = []
    for idx, (sid, full_hdr, raw_seq) in enumerate(records, start=1):
        ungapped = raw_seq.replace("-", "").replace(".", "").upper()
        if not ungapped:
            continue
        unique_sid = sid
        if unique_sid in aligned_lookup:
            unique_sid = f"{sid}_{idx}"
        rest_hdr = full_hdr[len(sid) :].strip() if full_hdr.startswith(sid) else ""
        rewritten_hdr = f"{unique_sid} {rest_hdr}".strip()
        aligned_lookup[unique_sid] = (rewritten_hdr, raw_seq)
        ungapped_lines.append(f">{rewritten_hdr}\n{_wrap_seq(ungapped)}\n")

    if not ungapped_lines:
        print(f"All sequences in {in_path} contain only gap characters.", file=sys.stderr)
        return 1

    temp_input = out_fasta.parent / f".cdhit_ungapped_{uuid.uuid4().hex[:8]}.fasta"
    try:
        temp_input.write_text("".join(ungapped_lines), encoding="utf-8")
        cmd = [
            "cd-hit",
            "-i",
            str(temp_input),
            "-o",
            str(out_fasta),
            "-c",
            f"{identity:.4f}",
            "-n",
            str(word_size),
            "-aS",
            f"{max(0.0, min(1.0, args.cov_short)):.4f}",
            "-aL",
            f"{max(0.0, min(1.0, args.cov_long)):.4f}",
            "-M",
            str(max(0, args.memory_mb)),
            "-T",
            str(max(1, args.threads)),
            "-d",
            "0",
        ]
        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"cd-hit failed: {msg}", file=sys.stderr)
            return res.returncode or 1
    finally:
        temp_input.unlink(missing_ok=True)

    aligned_written = False
    if args.aligned_out.strip() and is_aligned and out_fasta.is_file():
        rep_text = out_fasta.read_text(encoding="utf-8", errors="replace")
        rep_ids = [
            line[1:].strip().split()[0]
            for line in rep_text.splitlines()
            if line.startswith(">") and line[1:].strip()
        ]
        aligned_rows: list[str] = []
        for rep_id in rep_ids:
            if rep_id in aligned_lookup:
                hdr, aligned_seq = aligned_lookup[rep_id]
                aligned_rows.append(f">{hdr}\n{_wrap_seq(aligned_seq)}\n")
        if aligned_rows:
            aligned_path = Path(args.aligned_out)
            aligned_path.parent.mkdir(parents=True, exist_ok=True)
            aligned_path.write_text("".join(aligned_rows), encoding="utf-8")
            aligned_written = True

    clstr_path = Path(f"{out_fasta}.clstr")
    clusters = (
        parse_clstr_file(clstr_path.read_text(encoding="utf-8", errors="replace"))
        if clstr_path.is_file()
        else []
    )

    tsv_lines = ["cluster_id\trepresentative_id\trep_length\tcluster_size\tmembers\n"]
    total_input = 0
    for c in clusters:
        total_input += c["size"]
        member_preview = ", ".join(c["members"][:12])
        if len(c["members"]) > 12:
            member_preview += f", ... (+{len(c['members']) - 12})"
        tsv_lines.append(
            f"{c['cluster_id']}\t{c['representative']}\t{c['rep_length']}\t{c['size']}\t{member_preview}\n"
        )
    table_out.write_text("".join(tsv_lines), encoding="utf-8")

    summary = {
        "identity_threshold": identity,
        "word_size": word_size,
        "min_coverage_short": args.cov_short,
        "min_coverage_long": args.cov_long,
        "input_was_alignment": is_aligned,
        "aligned_output_written": aligned_written,
        "input_sequences": total_input,
        "representative_clusters": len(clusters),
        "redundant_removed": max(0, total_input - len(clusters)),
    }
    summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    mode_note = "alignment-aware" if is_aligned else "sequence"
    print(
        f"CD-HIT ({mode_note}, c={identity:.2f}, n={word_size}): clustered {total_input} seq(s) into {len(clusters)} representative(s)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
