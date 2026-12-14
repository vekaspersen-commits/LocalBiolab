#!/usr/bin/env python3
"""Local Foldseek easy-search wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

_M8_COLS = [
    "query",
    "target",
    "fident",
    "alnlen",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "evalue",
    "bits",
    "alntmscore",
]


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Foldseek easy-search locally.")
    parser.add_argument("--query", required=True)
    parser.add_argument("--target", default="")
    parser.add_argument("--local-db", default="")
    parser.add_argument("--search-mode", default="3diaa")
    parser.add_argument("--evalue", type=float, default=0.001)
    parser.add_argument("--max-hits", type=int, default=100)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    args = parser.parse_args()

    query_path = Path(args.query)
    target_arg = args.target.strip() or args.local_db.strip()
    if not target_arg:
        print(
            "[foldseek-search] ERROR: Local mode requires either a wired Target Structure or a Local Foldseek Database Path. "
            "Switch to Online mode to search AFDB50/PDB100 remotely.",
            file=sys.stderr,
        )
        return 1

    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    align_type = "1" if args.search_mode == "tmalign" else "2"

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        raw_m8 = work / "hits.m8"
        tmp_dir = work / "tmp"
        cmd = [
            "foldseek",
            "easy-search",
            str(query_path),
            target_arg,
            str(raw_m8),
            str(tmp_dir),
            "--alignment-type",
            align_type,
            "-e",
            str(args.evalue),
            "--max-seqs",
            str(max(1, args.max_hits)),
            "--threads",
            str(max(1, args.threads)),
            "--format-output",
            ",".join(_M8_COLS),
        ]
        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[foldseek-search] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
            return res.returncode

        rows: list[list[str]] = []
        if raw_m8.is_file():
            for line in raw_m8.read_text(encoding="utf-8", errors="replace").splitlines():
                if line.strip():
                    rows.append(line.split("\t"))

    rows = rows[: max(1, args.max_hits)]
    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(_M8_COLS)
        writer.writerows(rows)

    summary = {
        "mode": "local",
        "query_structure": str(query_path),
        "target": target_arg,
        "search_mode": args.search_mode,
        "evalue": args.evalue,
        "threads": args.threads,
        "hits_count": len(rows),
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[foldseek-search] Found {len(rows)} structural hit(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
