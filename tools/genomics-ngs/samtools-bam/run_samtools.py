#!/usr/bin/env python3
"""Samtools view + sort + index + flagstat wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def main() -> int:
    parser = argparse.ArgumentParser(description="Filter, sort, and summarize SAM/BAM with samtools.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--bam-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-mapq", type=int, default=0)
    parser.add_argument("--exclude-unmapped", default="true")
    parser.add_argument("--sort-order", default="coordinate")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    in_path = Path(args.input)
    bam_out = Path(args.bam_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    for p in (bam_out, table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    threads = str(max(1, args.threads))
    view_cmd = ["samtools", "view", "-u", "-@", threads]
    if args.min_mapq > 0:
        view_cmd.extend(["-q", str(args.min_mapq)])
    if _parse_bool(args.exclude_unmapped):
        view_cmd.extend(["-F", "4"])
    view_cmd.append(str(in_path))

    sort_cmd = ["samtools", "sort", "-@", threads]
    if args.sort_order == "name":
        sort_cmd.append("-n")
    sort_cmd.extend(["-o", str(bam_out), "-"])

    p_view = subprocess.Popen(view_cmd, shell=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    p_sort = subprocess.Popen(
        sort_cmd,
        shell=False,
        stdin=p_view.stdout,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if p_view.stdout is not None:
        p_view.stdout.close()
    _, sort_err = p_sort.communicate()
    _, view_err = p_view.communicate()
    if p_view.returncode != 0 or p_sort.returncode != 0:
        err = (view_err.decode("utf-8", errors="replace") + "\n" + sort_err.decode("utf-8", errors="replace")).strip()
        print(f"[samtools-bam] ERROR: {err}", file=sys.stderr)
        return p_sort.returncode or p_view.returncode

    indexed = False
    if args.sort_order == "coordinate":
        idx_res = subprocess.run(
            ["samtools", "index", "-@", threads, str(bam_out)],
            shell=False,
            capture_output=True,
            text=True,
        )
        if idx_res.returncode != 0:
            print(f"[samtools-bam] ERROR indexing BAM: {idx_res.stderr.strip()}", file=sys.stderr)
            return idx_res.returncode
        indexed = True

    flag_res = subprocess.run(
        ["samtools", "flagstat", "-@", threads, "-O", "tsv", str(bam_out)],
        shell=False,
        capture_output=True,
        text=True,
    )
    if flag_res.returncode != 0:
        print(f"[samtools-bam] ERROR running flagstat: {flag_res.stderr.strip()}", file=sys.stderr)
        return flag_res.returncode

    rows: list[list[str]] = []
    metrics: dict[str, str] = {}
    for line in flag_res.stdout.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 3:
            rows.append([parts[2], parts[0], parts[1]])
            metrics[parts[2]] = parts[0]

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["category", "qc_passed", "qc_failed"])
        writer.writerows(rows)

    summary = {
        "input_file": str(in_path),
        "sorted_bam": str(bam_out),
        "indexed": indexed,
        "min_mapq": args.min_mapq,
        "exclude_unmapped": _parse_bool(args.exclude_unmapped),
        "sort_order": args.sort_order,
        "threads": args.threads,
        "flagstat": metrics,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[samtools-bam] Wrote {bam_out.name} (total={metrics.get('total (QC-passed reads + QC-failed reads)', '?')}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
