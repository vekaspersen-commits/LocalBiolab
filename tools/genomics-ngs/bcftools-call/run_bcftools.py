#!/usr/bin/env python3
"""BCFtools mpileup + call + filter variant calling wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def _parse_vcf_variants(vcf_path: Path) -> tuple[list[list[str]], int, int]:
    rows: list[list[str]] = []
    snps = 0
    indels = 0
    for raw in vcf_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not raw or raw.startswith("#"):
            continue
        cols = raw.split("\t")
        if len(cols) < 8:
            continue
        chrom, pos, vid, ref, alt, qual, flt, info = cols[:8]
        dp = ""
        for token in info.split(";"):
            if token.startswith("DP="):
                dp = token[3:]
                break
        is_indel = len(ref) != 1 or any(len(a) != 1 for a in alt.split(","))
        if is_indel:
            indels += 1
        else:
            snps += 1
        rows.append([chrom, pos, vid, ref, alt, qual, dp, flt, "INDEL" if is_indel else "SNP"])
    return rows, snps, indels


def main() -> int:
    parser = argparse.ArgumentParser(description="Call variants from a sorted BAM using bcftools.")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--vcf-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--ploidy", default="2")
    parser.add_argument("--min-qual", type=float, default=20.0)
    parser.add_argument("--min-depth", type=int, default=5)
    parser.add_argument("--call-method", default="multiallelic")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    ref_src = Path(args.reference)
    bam_src = Path(args.bam)
    vcf_out = Path(args.vcf_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    for p in (vcf_out, table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    threads = str(max(1, args.threads))

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        staged_ref = work / "ref.fasta"
        shutil.copy2(ref_src, staged_ref)
        faidx = subprocess.run(["samtools", "faidx", str(staged_ref)], shell=False, capture_output=True, text=True)
        if faidx.returncode != 0:
            print(f"[bcftools-call] ERROR indexing reference: {faidx.stderr.strip()}", file=sys.stderr)
            return faidx.returncode

        staged_bam = work / "aligned.bam"
        shutil.copy2(bam_src, staged_bam)
        bai_src = Path(f"{bam_src}.bai")
        if bai_src.is_file():
            shutil.copy2(bai_src, work / "aligned.bam.bai")
        else:
            subprocess.run(["samtools", "index", str(staged_bam)], shell=False, capture_output=True, text=True)

        mpileup_cmd = [
            "bcftools",
            "mpileup",
            "-Ou",
            "--threads",
            threads,
            "-a",
            "FORMAT/DP",
            "-f",
            str(staged_ref),
            str(staged_bam),
        ]
        call_flag = "-cv" if args.call_method == "consensus" else "-mv"
        call_cmd = ["bcftools", "call", call_flag, "-Ou", "--threads", threads]
        if str(args.ploidy).strip() == "1":
            call_cmd.extend(["--ploidy", "1"])

        filter_expr = f"QUAL>={args.min_qual} && INFO/DP>={args.min_depth}"
        filter_cmd = [
            "bcftools",
            "filter",
            "-i",
            filter_expr,
            "-Ov",
            "-o",
            str(vcf_out),
        ]

        p_mp = subprocess.Popen(mpileup_cmd, shell=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p_call = subprocess.Popen(
            call_cmd,
            shell=False,
            stdin=p_mp.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if p_mp.stdout is not None:
            p_mp.stdout.close()
        p_filt = subprocess.Popen(
            filter_cmd,
            shell=False,
            stdin=p_call.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if p_call.stdout is not None:
            p_call.stdout.close()

        _, filt_err = p_filt.communicate()
        _, call_err = p_call.communicate()
        _, mp_err = p_mp.communicate()

        if p_mp.returncode != 0 or p_call.returncode != 0 or p_filt.returncode != 0:
            err_msg = "\n".join(
                s for s in (
                    mp_err.decode("utf-8", errors="replace").strip(),
                    call_err.decode("utf-8", errors="replace").strip(),
                    filt_err.decode("utf-8", errors="replace").strip(),
                )
                if s
            )
            print(f"[bcftools-call] ERROR: {err_msg}", file=sys.stderr)
            return p_filt.returncode or p_call.returncode or p_mp.returncode

    rows, snps, indels = _parse_vcf_variants(vcf_out)
    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["chrom", "pos", "id", "ref", "alt", "qual", "dp", "filter", "variant_type"])
        writer.writerows(rows)

    summary = {
        "reference": str(ref_src),
        "alignment_bam": str(bam_src),
        "variants_vcf": str(vcf_out),
        "ploidy": args.ploidy,
        "min_qual": args.min_qual,
        "min_depth": args.min_depth,
        "call_method": args.call_method,
        "total_variants": len(rows),
        "snps": snps,
        "indels": indels,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[bcftools-call] Called {len(rows)} variant(s) ({snps} SNPs, {indels} indels).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
