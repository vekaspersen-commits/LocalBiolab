#!/usr/bin/env python3
"""P2Rank ML ligand-binding site predictor wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

_P2RANK_VERSION = "2.5.1"
_P2RANK_URL = (
    f"https://github.com/rdk/p2rank/releases/download/{_P2RANK_VERSION}/p2rank_{_P2RANK_VERSION}.tar.gz"
)


def _ensure_p2rank() -> Path:
    cache_dir = Path.home() / ".local" / "share" / "localbiolab" / "cache" / f"p2rank-{_P2RANK_VERSION}"
    prank_bin = cache_dir / f"p2rank_{_P2RANK_VERSION}" / "prank"
    if prank_bin.is_file():
        return prank_bin

    cache_dir.mkdir(parents=True, exist_ok=True)
    archive = cache_dir / f"p2rank_{_P2RANK_VERSION}.tar.gz"
    if not archive.is_file():
        print(f"[p2rank-pockets] Downloading P2Rank {_P2RANK_VERSION} to {archive}...", file=sys.stderr)
        tmp_archive = cache_dir / f"p2rank_{_P2RANK_VERSION}.tar.gz.tmp"
        req = urllib.request.Request(_P2RANK_URL, headers={"User-Agent": "localbiolab/1.0"})
        with urllib.request.urlopen(req, timeout=600) as resp, tmp_archive.open("wb") as fh:
            shutil.copyfileobj(resp, fh)
        tmp_archive.replace(archive)

    with tarfile.open(archive, "r:gz") as tf:
        root = cache_dir.resolve()
        for member in tf.getmembers():
            target = (root / member.name).resolve()
            if not target.is_relative_to(root):
                raise RuntimeError(f"Unsafe tar entry path: {member.name}")
        tf.extractall(cache_dir)

    if not prank_bin.is_file():
        found = list(cache_dir.glob("**/prank"))
        if not found:
            raise FileNotFoundError(f"P2Rank 'prank' executable not found after extracting {archive}.")
        prank_bin = found[0]
    prank_bin.chmod(prank_bin.stat().st_mode | 0o111)
    return prank_bin


def _csv_to_tsv(csv_path: Path, tsv_path: Path, rename_rank: bool = False) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    with csv_path.open("r", encoding="utf-8", errors="replace", newline="") as src_fh:
        reader = csv.reader(src_fh)
        rows = [[cell.strip() for cell in row] for row in reader if row]

    if rename_rank and rows:
        rows[0] = ["pocket_rank" if col == "rank" else col for col in rows[0]]

    with tsv_path.open("w", encoding="utf-8", newline="") as dst_fh:
        writer = csv.writer(dst_fh, delimiter="\t")
        writer.writerows(rows)

    if len(rows) > 1:
        headers = rows[0]
        for row in rows[1:]:
            records.append(dict(zip(headers, row)))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description="Predict binding pockets using P2Rank.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--pockets-out", required=True)
    parser.add_argument("--residues-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--config", default="default")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    src = Path(args.input)
    pockets_out = Path(args.pockets_out)
    residues_out = Path(args.residues_out)
    summary_out = Path(args.summary_out)
    for p in (pockets_out, residues_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    prank_bin = _ensure_p2rank()

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        staged = work / f"target{src.suffix or '.pdb'}"
        shutil.copy2(src, staged)
        out_dir = work / "out"

        cmd = [
            str(prank_bin),
            "predict",
            "-f",
            str(staged),
            "-o",
            str(out_dir),
            "-threads",
            str(max(1, args.threads)),
        ]
        if args.config == "alphafold":
            cmd.extend(["-c", "alphafold"])

        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[p2rank-pockets] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
            return res.returncode

        pred_csv = next(iter(sorted(out_dir.glob("*_predictions.csv"))), None)
        res_csv = next(iter(sorted(out_dir.glob("*_residues.csv"))), None)
        if pred_csv is None:
            print("[p2rank-pockets] ERROR: P2Rank did not generate predictions CSV.", file=sys.stderr)
            return 1

        pocket_records = _csv_to_tsv(pred_csv, pockets_out, rename_rank=True)
        if res_csv is not None:
            _csv_to_tsv(res_csv, residues_out)
        else:
            residues_out.write_text("chain\tresidue_label\tresidue_name\tpocket\n", encoding="utf-8")

    summary = {
        "input_file": str(src),
        "config_profile": args.config,
        "threads": args.threads,
        "pockets_detected": len(pocket_records),
        "top_pockets": pocket_records[:5],
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[p2rank-pockets] Predicted {len(pocket_records)} candidate binding pocket(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
