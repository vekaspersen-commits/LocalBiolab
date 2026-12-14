#!/usr/bin/env python3
"""fastp FASTQ quality control and trimming wrapper."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def main() -> int:
    parser = argparse.ArgumentParser(description="Run fastp on FASTQ reads.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--reads-out", required=True)
    parser.add_argument("--html-out", required=True)
    parser.add_argument("--json-out", required=True)
    parser.add_argument("--phred", type=int, default=20)
    parser.add_argument("--min-len", type=int, default=30)
    parser.add_argument("--cut-right", default="true")
    parser.add_argument("--dedup", default="false")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    in_path = Path(args.input)
    reads_out = Path(args.reads_out)
    html_out = Path(args.html_out)
    json_out = Path(args.json_out)
    for p in (reads_out, html_out, json_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "fastp",
        "-i",
        str(in_path),
        "-o",
        str(reads_out),
        "--html",
        str(html_out),
        "--json",
        str(json_out),
        "-q",
        str(args.phred),
        "-l",
        str(args.min_len),
        "-w",
        str(max(1, min(16, args.threads))),
    ]
    if _parse_bool(args.cut_right):
        cmd.append("--cut_right")
    if _parse_bool(args.dedup):
        cmd.append("--dedup")

    res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"[fastp-qc] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
        return res.returncode

    summary = json.loads(json_out.read_text(encoding="utf-8")).get("summary", {})
    after = summary.get("after_filtering", {})
    print(
        f"[fastp-qc] Retained {after.get('total_reads', '?')} reads "
        f"(Q30={after.get('q30_rate', '?')})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
