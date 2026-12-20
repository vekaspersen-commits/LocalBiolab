#!/usr/bin/env python3
"""Minimap2 read/assembly alignment wrapper."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def _summarize_sam(sam_path: Path) -> dict[str, int]:
    total = 0
    mapped = 0
    unmapped = 0
    secondary = 0
    supplementary = 0
    with sam_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("@"):
                continue
            parts = line.split("\t", 3)
            if len(parts) < 2:
                continue
            flag = int(parts[1])
            total += 1
            if flag & 0x4:
                unmapped += 1
            else:
                mapped += 1
            if flag & 0x100:
                secondary += 1
            if flag & 0x800:
                supplementary += 1
    return {
        "total_records": total,
        "mapped_records": mapped,
        "unmapped_records": unmapped,
        "secondary_records": secondary,
        "supplementary_records": supplementary,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Align FASTQ reads to a reference FASTA with minimap2.")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--reads", required=True)
    parser.add_argument("--sam-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--preset", default="sr")
    parser.add_argument("--secondary", default="yes")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    ref_path = Path(args.reference)
    reads_path = Path(args.reads)
    sam_out = Path(args.sam_out)
    summary_out = Path(args.summary_out)
    sam_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "minimap2",
        "-a",
        "-x",
        args.preset,
        "-t",
        str(max(1, args.threads)),
        f"--secondary={args.secondary}",
        "-o",
        str(sam_out),
        str(ref_path),
        str(reads_path),
    ]
    res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"[minimap2-align] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
        return res.returncode

    counts = _summarize_sam(sam_out)
    summary = {
        "reference": str(ref_path),
        "reads": str(reads_path),
        "preset": args.preset,
        "secondary": args.secondary,
        "threads": args.threads,
        **counts,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"[minimap2-align] Mapped {counts['mapped_records']}/{counts['total_records']} alignment records."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
