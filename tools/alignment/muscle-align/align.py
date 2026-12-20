"""MUSCLE v5 CLI wrapper supporting auto selection between -align and -super5."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def _count_fasta_sequences(path: Path) -> int:
    count = 0
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.lstrip().startswith(">"):
            count += 1
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description="Run MUSCLE v5 alignment.")
    parser.add_argument("--in", dest="in_fasta", required=True)
    parser.add_argument("--out", dest="out_fasta", required=True)
    parser.add_argument("--algorithm", choices=["auto", "align", "super5"], default="auto")
    parser.add_argument("--perturb-seed", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    in_path = Path(args.in_fasta)
    out_path = Path(args.out_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    seq_count = _count_fasta_sequences(in_path)
    if seq_count == 0:
        print(f"Input FASTA '{in_path}' contains no sequences.", file=sys.stderr)
        return 1

    mode = args.algorithm
    if mode == "auto":
        mode = "super5" if seq_count > 500 else "align"

    cmd = [
        "muscle",
        f"-{mode}",
        str(in_path),
        "-output",
        str(out_path),
        "-threads",
        str(max(1, args.threads)),
    ]
    if args.perturb_seed > 0 and mode == "align":
        cmd.extend(["-perturb", str(args.perturb_seed)])

    res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
    if res.returncode != 0:
        msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
        print(f"muscle failed: {msg}", file=sys.stderr)
        return res.returncode or 1

    print(f"MUSCLE v5 (-{mode}) aligned {seq_count} sequence(s) -> {out_path.name}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
