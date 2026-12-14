"""ProteinMPNN inverse folding wrapper producing FASTA designs and scored TSV summary."""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def _ensure_proteinmpnn_repo() -> Path:
    cache_root = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "proteinmpnn"
    script_path = cache_root / "protein_mpnn_run.py"
    if script_path.is_file():
        return cache_root
    cache_root.parent.mkdir(parents=True, exist_ok=True)
    if cache_root.exists():
        shutil.rmtree(cache_root)
    res = subprocess.run(
        ["git", "clone", "--depth", "1", "https://github.com/dauparas/ProteinMPNN.git", str(cache_root)],
        shell=False,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 or not script_path.is_file():
        raise RuntimeError(
            f"Failed cloning dauparas/ProteinMPNN: {res.stderr.strip() or res.stdout.strip()}"
        )
    return cache_root


def _parse_fasta_with_scores(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []

    def _flush() -> None:
        if cur_hdr is None:
            return
        seq = "".join(chunks)
        score_m = re.search(r"score=([0-9eE.+-]+)", cur_hdr)
        global_m = re.search(r"global_score=([0-9eE.+-]+)", cur_hdr)
        rec_m = re.search(r"seq_recovery=([0-9eE.+-]+)", cur_hdr)
        sample_m = re.search(r"sample=(\d+)", cur_hdr)
        tag = f"mpnn_sample_{sample_m.group(1)}" if sample_m else ("native_ref" if not rows else f"design_{len(rows)}")
        rows.append(
            {
                "id": tag,
                "header": cur_hdr,
                "seq": seq,
                "score": score_m.group(1) if score_m else "-",
                "global_score": global_m.group(1) if global_m else "-",
                "seq_recovery": rec_m.group(1) if rec_m else "-",
            }
        )

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            cur_hdr = line[1:].strip()
            chunks = []
        elif cur_hdr is not None:
            chunks.append(line)
    _flush()
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Run ProteinMPNN inverse folding.")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--num-seq", type=int, default=16)
    parser.add_argument("--temp", type=float, default=0.1)
    parser.add_argument("--chains", default="")
    parser.add_argument("--model-name", default="v_48_020")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    fasta_out = Path(args.fasta_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    for p in (fasta_out, table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    repo_dir = _ensure_proteinmpnn_repo()
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))

    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp) / "mpnn_out"
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(repo_dir / "protein_mpnn_run.py"),
            "--pdb_path",
            str(Path(args.pdb).resolve()),
            "--out_folder",
            str(out_dir),
            "--num_seq_per_target",
            str(max(1, args.num_seq)),
            "--sampling_temp",
            f"{args.temp:.3f}",
            "--model_name",
            args.model_name,
            "--seed",
            str(args.seed),
            "--batch_size",
            "1",
        ]
        chains = args.chains.strip()
        if chains:
            cmd.extend(["--pdb_path_chains", chains])

        res = subprocess.run(cmd, cwd=repo_dir, env=env, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"ProteinMPNN failed: {msg}", file=sys.stderr)
            return res.returncode or 1

        fa_files = sorted((out_dir / "seqs").glob("*.fa"))
        if not fa_files:
            print("ProteinMPNN finished without writing a .fa file in seqs/.", file=sys.stderr)
            return 1

        raw_fa = fa_files[0].read_text(encoding="utf-8", errors="replace")
        fasta_out.write_text(raw_fa, encoding="utf-8")

        parsed = _parse_fasta_with_scores(raw_fa)
        tsv_lines = ["design_id\tlength\tscore\tglobal_score\tseq_recovery\theader\n"]
        for r in parsed:
            tsv_lines.append(
                f"{r['id']}\t{len(r['seq'])}\t{r['score']}\t{r['global_score']}\t{r['seq_recovery']}\t{r['header']}\n"
            )
        table_out.write_text("".join(tsv_lines), encoding="utf-8")

        summary = {
            "model_name": args.model_name,
            "sampling_temp": args.temp,
            "requested_sequences": args.num_seq,
            "records_written": len(parsed),
            "chains": chains or "all",
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"ProteinMPNN wrote {fasta_out.name} ({args.num_seq} designed sequences requested).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
