"""HMMER3 hmmbuild + optional hmmsearch wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


def parse_hmmsearch_tblout(tblout_path: Path) -> list[dict[str, Any]]:
    """Parse HMMER3 --tblout tabular output into normalized TSV rows."""
    hits: list[dict[str, Any]] = []
    if not tblout_path.is_file():
        return hits
    for raw in tblout_path.read_text(encoding="utf-8", errors="replace").splitlines():
        st = raw.strip()
        if not st or st.startswith("#"):
            continue
        parts = st.split(None, 18)
        if len(parts) < 18:
            continue
        hits.append(
            {
                "target_name": parts[0],
                "query_profile": parts[2],
                "full_evalue": parts[4],
                "full_bitscore": parts[5],
                "bias": parts[6],
                "best_dom_evalue": parts[7],
                "best_dom_bitscore": parts[8],
                "description": parts[18] if len(parts) > 18 else "",
            }
        )
    return hits


def main() -> int:
    parser = argparse.ArgumentParser(description="Build profile HMM and optionally search target FASTA.")
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--targets", default="")
    parser.add_argument("--hmm-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--profile-name", default="custom_profile")
    parser.add_argument("--evalue", type=float, default=0.001)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    for p in (args.hmm_out, args.table_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    pname = "".join(ch if (ch.isalnum() or ch in ("_", "-")) else "_" for ch in args.profile_name.strip()) or "custom_profile"
    cpus = max(1, int(args.threads))

    build_cmd = [
        "hmmbuild",
        "--amino",
        "-n",
        pname,
        "--cpu",
        str(cpus),
        str(args.hmm_out),
        str(args.alignment),
    ]
    res = subprocess.run(build_cmd, shell=False, capture_output=True, text=True)
    if res.returncode != 0:
        msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
        print(f"hmmbuild failed: {msg}", file=sys.stderr)
        return res.returncode or 1

    hits: list[dict[str, Any]] = []
    searched = False
    targets_arg = args.targets.strip()
    if targets_arg and Path(targets_arg).is_file():
        searched = True
        with tempfile.TemporaryDirectory() as tmp:
            tbl_path = Path(tmp) / "hits.tblout"
            search_cmd = [
                "hmmsearch",
                "--cpu",
                str(cpus),
                "-E",
                str(args.evalue),
                "--tblout",
                str(tbl_path),
                str(args.hmm_out),
                targets_arg,
            ]
            s_res = subprocess.run(search_cmd, shell=False, capture_output=True, text=True)
            if s_res.returncode != 0:
                msg = s_res.stderr.strip() or s_res.stdout.strip() or f"exit code {s_res.returncode}"
                print(f"hmmsearch failed: {msg}", file=sys.stderr)
                return s_res.returncode or 1
            hits = parse_hmmsearch_tblout(tbl_path)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "target_name", "query_profile", "full_evalue", "full_bitscore",
                "bias", "best_dom_evalue", "best_dom_bitscore", "description",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(hits)

    summary = {
        "profile_name": pname,
        "searched_targets": searched,
        "evalue_cutoff": args.evalue,
        "hits_found": len(hits),
        "threads": cpus,
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"hmmer-profile built '{pname}' ({len(hits)} search hit(s)).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
