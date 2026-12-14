"""Local HMMER jackhmmer wrapper handling evalue/bitscore modes and producing hits FASTA + Stockholm + TSV."""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path


def _extract_fasta_from_stockholm(sto_path: Path, query_path: Path) -> str:
    """Convert Stockholm alignment records into unaligned FASTA sequences."""
    seqs: OrderedDict[str, list[str]] = OrderedDict()
    if sto_path.is_file():
        for raw in sto_path.read_text(encoding="utf-8", errors="replace").splitlines():
            st = raw.strip()
            if not st or st.startswith("#"):
                continue
            if st == "//":
                break
            parts = st.split(None, 1)
            if len(parts) == 2:
                seqs.setdefault(parts[0], []).append(parts[1].strip())
    if not seqs:
        return query_path.read_text(encoding="utf-8", errors="replace")

    lines: list[str] = []
    for name, chunks in seqs.items():
        ungapped = "".join(chunks).replace("-", "").replace(".", "")
        if not ungapped:
            continue
        lines.append(f">{name}")
        for pos in range(0, len(ungapped), 80):
            lines.append(ungapped[pos : pos + 80])
    return "\n".join(lines) + "\n" if lines else query_path.read_text(encoding="utf-8", errors="replace")


def build_jackhmmer_command(args: argparse.Namespace) -> list[str]:
    """Build jackhmmer CLI argv matching HMMER 3.4 threshold semantics."""
    cmd = [
        "jackhmmer",
        "--cpu",
        str(max(1, int(args.cpu))),
        "-N",
        str(max(1, int(args.iterations))),
    ]
    if str(args.cutoff_mode).strip().lower() == "bitscore":
        cmd.extend(
            [
                "-T",
                str(args.bitscore_t),
                "--domT",
                str(args.bitscore_dom_t),
                "--incT",
                str(args.bitscore_inc_t),
                "--incdomT",
                str(args.bitscore_inc_dom_t),
            ]
        )
    else:
        cmd.extend(
            [
                "-E",
                str(args.evalue),
                "--domE",
                str(args.dom_evalue),
                "--incE",
                str(args.inc_evalue),
                "--incdomE",
                str(args.inc_dom_evalue),
            ]
        )
    cmd.extend(
        [
            "--popen",
            str(args.gap_open),
            "--pextend",
            str(args.gap_extend),
            "--mx",
            str(args.scoring_matrix),
            "-A",
            str(args.alignment_out),
            "--tblout",
            str(args.table_out),
            str(args.query),
            str(args.db),
        ]
    )
    return cmd


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run local HMMER jackhmmer and write FASTA + Stockholm + TSV.")
    parser.add_argument("--cpu", type=int, default=1)
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--db", default="")
    parser.add_argument("--cutoff-mode", default="evalue")
    parser.add_argument("--iterations", type=int, default=3)
    parser.add_argument("--evalue", type=float, default=0.001)
    parser.add_argument("--dom-evalue", type=float, default=1.0)
    parser.add_argument("--inc-evalue", type=float, default=0.001)
    parser.add_argument("--inc-dom-evalue", type=float, default=0.03)
    parser.add_argument("--bitscore-t", type=float, default=7.0)
    parser.add_argument("--bitscore-dom-t", type=float, default=5.0)
    parser.add_argument("--bitscore-inc-t", type=float, default=25.0)
    parser.add_argument("--bitscore-inc-dom-t", type=float, default=22.0)
    parser.add_argument("--gap-open", type=float, default=0.02)
    parser.add_argument("--gap-extend", type=float, default=0.4)
    parser.add_argument("--scoring-matrix", default="BLOSUM62")
    parser.add_argument("--fasta-out", type=Path, required=True)
    parser.add_argument("--alignment-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    args = parser.parse_args(argv)

    db_str = str(args.db).strip()
    if not db_str or not Path(db_str).is_file():
        raise ValueError(
            f"Local jackhmmer requires an existing protein FASTA database (--db={db_str!r}). "
            "Provide a local FASTA path or switch jackhmmer to Online mode."
        )

    for out_p in (args.fasta_out, args.alignment_out, args.table_out):
        out_p.parent.mkdir(parents=True, exist_ok=True)

    cmd = build_jackhmmer_command(args)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        detail = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
        raise RuntimeError(f"Local jackhmmer failed: {detail}")

    args.fasta_out.write_text(_extract_fasta_from_stockholm(args.alignment_out, args.query), encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1)
