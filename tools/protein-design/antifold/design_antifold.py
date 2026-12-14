"""Antibody-specific inverse folding wrapper using Oxford OPIG AntiFold."""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def _extract_antibody_fasta(
    fa_files: list[Path],
    has_light_chain: bool,
    has_antigen_chain: bool,
) -> tuple[str, int]:
    """Strip fixed antigen chain suffixes ('/') and normalize FASTA IDs."""
    records: list[tuple[str, str]] = []
    cur_header: str | None = None
    chunks: list[str] = []

    def _flush() -> None:
        if cur_header is None:
            return
        raw_seq = "".join(chunks).strip()
        if raw_seq:
            records.append((cur_header, raw_seq))

    for fa in fa_files:
        for ln in fa.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = ln.strip()
            if not s:
                continue
            if s.startswith(">"):
                _flush()
                cur_header = s[1:].strip()
                chunks = []
            else:
                chunks.append(s)
        _flush()
        cur_header = None
        chunks = []

    out_lines: list[str] = []
    ab_count = 0
    for idx, (hdr, raw_seq) in enumerate(records):
        # AntiFold outputs multi-chain FASTA separated by '/': VH/T or VH/VL/T
        parts = [p.strip() for p in raw_seq.split("/") if p.strip()]
        if has_antigen_chain and len(parts) > (2 if has_light_chain else 1):
            parts = parts[: (2 if has_light_chain else 1)]
        sample_label = "antifold_input" if idx == 0 and "sample=" not in hdr else f"antifold_design_{idx}"
        if len(parts) == 1:
            ab_count += 1
            out_lines.append(f">{sample_label} {hdr}")
            out_lines.append(parts[0])
        else:
            chain_names = ["H", "L"] if len(parts) == 2 else [f"C{i+1}" for i in range(len(parts))]
            for cname, cseq in zip(chain_names, parts):
                ab_count += 1
                out_lines.append(f">{sample_label}_{cname} {hdr}")
                out_lines.append(cseq)
    return "\n".join(out_lines) + ("\n" if out_lines else ""), ab_count


def main() -> int:
    parser = argparse.ArgumentParser(description="Run AntiFold antibody sequence design.")
    parser.add_argument("--structure", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--heavy-chain", default="H")
    parser.add_argument("--light-chain", default="")
    parser.add_argument("--antigen-chain", default="")
    parser.add_argument("--regions", default="CDR1 CDR2 CDR3")
    parser.add_argument("--num-seq", type=int, default=8)
    parser.add_argument("--temp", type=float, default=0.2)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    struct_path = Path(args.structure).resolve()
    if not struct_path.is_file():
        raise FileNotFoundError(f"Structure not found: {struct_path}")

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))

    heavy = args.heavy_chain.strip() or "H"
    light = args.light_chain.strip()
    antigen = args.antigen_chain.strip()

    with tempfile.TemporaryDirectory(prefix="antifold_") as tmp:
        out_dir = Path(tmp) / "af_out"
        out_dir.mkdir()
        cmd = [
            sys.executable,
            "-m",
            "antifold.main",
            "--pdb_file",
            str(struct_path),
            "--out_dir",
            str(out_dir),
            "--num_seq_per_target",
            str(max(1, args.num_seq)),
            "--sampling_temp",
            f"{args.temp:.3f}",
        ]
        if light:
            cmd.extend(["--heavy_chain", heavy, "--light_chain", light])
        else:
            cmd.extend(["--nanobody_chain", heavy])
        if antigen:
            cmd.extend(["--antigen_chain", antigen, "--custom_chain_mode"])
        if args.regions.strip():
            cmd.extend(["--regions", args.regions.strip()])

        res = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(
                f"AntiFold failed (exit {res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        fa_files = sorted(out_dir.glob("**/*.fasta")) + sorted(out_dir.glob("**/*.fa"))
        if not fa_files:
            raise RuntimeError("AntiFold finished without generating a FASTA output.")
        fasta_text, ab_count = _extract_antibody_fasta(
            fa_files,
            has_light_chain=bool(light),
            has_antigen_chain=bool(antigen),
        )
        if not fasta_text.strip():
            raise RuntimeError("AntiFold generated empty antibody FASTA output.")

        csv_files = sorted(out_dir.glob("**/*.csv"))
        tsv_lines: list[str] = []
        if csv_files:
            with csv_files[0].open("r", encoding="utf-8", errors="ignore") as fh:
                reader = csv.reader(fh)
                for row in reader:
                    tsv_lines.append("\t".join(row))
        else:
            tsv_lines.append("id\tsequence")
            cur_id = None
            chunks: list[str] = []
            for ln in fasta_text.splitlines():
                if ln.startswith(">"):
                    if cur_id is not None:
                        tsv_lines.append(f"{cur_id}\t{''.join(chunks)}")
                    cur_id = ln[1:].strip().split()[0]
                    chunks = []
                elif ln.strip():
                    chunks.append(ln.strip())
            if cur_id is not None:
                tsv_lines.append(f"{cur_id}\t{''.join(chunks)}")

        for p in (args.fasta_out, args.table_out, args.summary_out):
            Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)
        Path(args.fasta_out).write_text(fasta_text, encoding="utf-8")
        Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

        summary = {
            "heavy_chain": heavy,
            "light_chain": light or None,
            "antigen_chain": antigen or None,
            "regions": args.regions.strip(),
            "num_seq_per_target": args.num_seq,
            "sampling_temp": args.temp,
            "designs_generated": ab_count,
        }
        Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
