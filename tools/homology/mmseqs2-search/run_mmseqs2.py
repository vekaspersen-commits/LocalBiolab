#!/usr/bin/env python3
"""MMseqs2 clustering and fast sequence search wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id = ""
    cur_seq: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id:
                records.append((cur_id, "".join(cur_seq)))
            cur_id = line[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(line)
    if cur_id:
        records.append((cur_id, "".join(cur_seq)))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description="Run MMseqs2 easy-cluster or easy-search.")
    parser.add_argument("--query", required=True)
    parser.add_argument("--target", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--mode", default="cluster")
    parser.add_argument("--min-seq-id", type=float, default=0.5)
    parser.add_argument("--coverage", type=float, default=0.8)
    parser.add_argument("--evalue", type=float, default=0.001)
    parser.add_argument("--sensitivity", type=float, default=5.7)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    query_path = Path(args.query)
    target_path = Path(args.target) if args.target.strip() else query_path
    table_out = Path(args.table_out)
    fasta_out = Path(args.fasta_out)
    summary_out = Path(args.summary_out)
    for p in (table_out, fasta_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        tmp_dir = work / "tmp"
        if args.mode == "search":
            m8_out = work / "search.m8"
            cmd = [
                "mmseqs",
                "easy-search",
                str(query_path),
                str(target_path),
                str(m8_out),
                str(tmp_dir),
                "--min-seq-id",
                str(args.min_seq_id),
                "-c",
                str(args.coverage),
                "-e",
                str(args.evalue),
                "-s",
                str(args.sensitivity),
                "--threads",
                str(max(1, args.threads)),
            ]
            res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
            if res.returncode != 0:
                print(f"[mmseqs2-search] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
                return res.returncode

            rows: list[list[str]] = []
            matched_ids: set[str] = set()
            if m8_out.is_file():
                for line in m8_out.read_text(encoding="utf-8", errors="replace").splitlines():
                    if not line.strip():
                        continue
                    cols = line.split("\t")
                    rows.append(cols)
                    if len(cols) >= 2:
                        matched_ids.add(cols[1])

            with table_out.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(
                    [
                        "query",
                        "target",
                        "pident",
                        "alnlen",
                        "mismatch",
                        "gapopen",
                        "qstart",
                        "qend",
                        "tstart",
                        "tend",
                        "evalue",
                        "bits",
                    ]
                )
                writer.writerows(rows)

            target_records = _read_fasta_records(target_path)
            selected = [(tid, seq) for tid, seq in target_records if tid in matched_ids]
            if not selected:
                selected = _read_fasta_records(query_path)[:1]
            fasta_out.write_text(
                "".join(f">{tid}\n{seq}\n" for tid, seq in selected),
                encoding="utf-8",
            )
            summary = {
                "mode": "search",
                "query_file": str(query_path),
                "target_file": str(target_path),
                "hits_count": len(rows),
                "matched_targets": len(matched_ids),
                "threads": args.threads,
            }
        else:
            prefix = work / "clu"
            cmd = [
                "mmseqs",
                "easy-cluster",
                str(query_path),
                str(prefix),
                str(tmp_dir),
                "--min-seq-id",
                str(args.min_seq_id),
                "-c",
                str(args.coverage),
                "--threads",
                str(max(1, args.threads)),
            ]
            res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
            if res.returncode != 0:
                print(f"[mmseqs2-search] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
                return res.returncode

            tsv_file = work / "clu_cluster.tsv"
            rep_fasta = work / "clu_rep_seq.fasta"
            rows = []
            reps: set[str] = set()
            if tsv_file.is_file():
                for line in tsv_file.read_text(encoding="utf-8", errors="replace").splitlines():
                    if not line.strip():
                        continue
                    cols = line.split("\t")
                    rows.append(cols)
                    if cols:
                        reps.add(cols[0])
            with table_out.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(["representative", "member"])
                writer.writerows(rows)
            if rep_fasta.is_file():
                fasta_out.write_bytes(rep_fasta.read_bytes())
            else:
                fasta_out.write_bytes(query_path.read_bytes())
            summary = {
                "mode": "cluster",
                "query_file": str(query_path),
                "total_members": len(rows),
                "clusters_count": len(reps),
                "min_seq_id": args.min_seq_id,
                "coverage": args.coverage,
                "threads": args.threads,
            }

    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[mmseqs2-search] Completed {args.mode}: {summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
