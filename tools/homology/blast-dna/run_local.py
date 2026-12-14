#!/usr/bin/env python3
"""Local BLAST+ (blastn / blastx) search wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

_COLS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "stitle",
]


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
                records.append((cur_id, "".join(cur_seq)))
            cur_id = s[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(s)
    if cur_id:
        records.append((cur_id, "".join(cur_seq)))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description="Run local BLASTn or BLASTx.")
    parser.add_argument("--query", required=True)
    parser.add_argument("--target", default="")
    parser.add_argument("--local-db", default="")
    parser.add_argument("--program", default="blastn")
    parser.add_argument("--evalue", type=float, default=0.001)
    parser.add_argument("--max-hits", type=int, default=50)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--summary-out", required=True)
    args = parser.parse_args()

    prog = "blastx" if args.program == "blastx" else "blastn"
    dbtype = "prot" if prog == "blastx" else "nucl"
    query_path = Path(args.query)
    target_fasta = Path(args.target.strip()) if args.target.strip() else None
    local_db = args.local_db.strip()

    if target_fasta is None and not local_db:
        print(
            "[blast-dna] ERROR: Local mode requires either a wired Target FASTA or a Local BLAST DB Prefix. "
            "Switch to Online mode to search NCBI databases remotely.",
            file=sys.stderr,
        )
        return 1

    for p_out in (Path(args.table_out), Path(args.fasta_out), Path(args.summary_out)):
        p_out.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        if target_fasta is not None:
            db_prefix = str(work / "local_db")
            mk_cmd = ["makeblastdb", "-in", str(target_fasta), "-dbtype", dbtype, "-out", db_prefix]
            mk_res = subprocess.run(mk_cmd, shell=False, capture_output=True, text=True)
            if mk_res.returncode != 0:
                print(f"[blast-dna] ERROR building BLAST DB: {mk_res.stderr.strip()}", file=sys.stderr)
                return mk_res.returncode
        else:
            db_prefix = local_db

        raw_tsv = work / "hits.tsv"
        cmd = [
            prog,
            "-query",
            str(query_path),
            "-db",
            db_prefix,
            "-evalue",
            str(args.evalue),
            "-max_target_seqs",
            str(max(1, args.max_hits)),
            "-num_threads",
            str(max(1, args.threads)),
            "-outfmt",
            "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle",
            "-out",
            str(raw_tsv),
        ]
        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[blast-dna] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
            return res.returncode

        rows: list[list[str]] = []
        hit_ids: list[str] = []
        if raw_tsv.is_file():
            for line in raw_tsv.read_text(encoding="utf-8", errors="replace").splitlines():
                if not line.strip():
                    continue
                parts = line.split("\t")
                rows.append(parts)
                if len(parts) >= 2 and parts[1] not in hit_ids:
                    hit_ids.append(parts[1])

    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(_COLS)
        writer.writerows(rows)

    fasta_lines: list[str] = []
    if target_fasta is not None:
        target_map = dict(_read_fasta_records(target_fasta))
        for hid in hit_ids:
            if hid in target_map:
                fasta_lines.append(f">{hid}\n{target_map[hid]}\n")
    if not fasta_lines:
        fasta_lines.append(">no_hits_matched\nNNNN\n" if prog == "blastn" else ">no_hits_matched\nXXXX\n")
    Path(args.fasta_out).write_text("".join(fasta_lines), encoding="utf-8")

    summary = {
        "mode": "local",
        "program": prog,
        "query": str(query_path),
        "hits_count": len(rows),
        "unique_targets": len(hit_ids),
        "threads": args.threads,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[blast-dna] {prog} found {len(rows)} hit(s) across {len(hit_ids)} target(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
