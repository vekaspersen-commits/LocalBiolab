"""Run Salmon transcriptome indexing and RNA-seq quantification."""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


def _as_bool(value: str) -> bool:
    return str(value).strip().lower() in ("1", "true", "yes", "on")


def main() -> None:
    parser = argparse.ArgumentParser(description="Salmon RNA-seq quantification wrapper.")
    parser.add_argument("--r1", required=True)
    parser.add_argument("--r2", default="")
    parser.add_argument("--transcriptome", required=True)
    parser.add_argument("--cohort-counts", default="")
    parser.add_argument("--quant-out", required=True)
    parser.add_argument("--counts-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--sample-name", default="sample_1")
    parser.add_argument("--kmer-size", type=int, default=21)
    parser.add_argument("--library-type", default="A")
    parser.add_argument("--validate-mappings", default="true")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    r1_path = Path(args.r1).resolve()
    tx_path = Path(args.transcriptome).resolve()
    r2_str = args.r2.strip()
    r2_path = Path(r2_str).resolve() if (r2_str and Path(r2_str).is_file()) else None
    sample_name = args.sample_name.strip() or "sample_1"
    threads = str(max(1, args.threads))

    with tempfile.TemporaryDirectory(prefix="salmon_work_") as tmp:
        tmp_dir = Path(tmp)
        idx_dir = tmp_dir / "salmon_index"
        quant_dir = tmp_dir / "salmon_quant"

        index_cmd = [
            "salmon",
            "index",
            "-t",
            str(tx_path),
            "-i",
            str(idx_dir),
            "-k",
            str(args.kmer_size),
            "-p",
            threads,
        ]
        subprocess.run(index_cmd, check=True)

        quant_cmd = [
            "salmon",
            "quant",
            "-i",
            str(idx_dir),
            "-l",
            args.library_type,
            "-o",
            str(quant_dir),
            "-p",
            threads,
        ]
        if r2_path is not None:
            quant_cmd.extend(["-1", str(r1_path), "-2", str(r2_path)])
        else:
            quant_cmd.extend(["-r", str(r1_path)])
        if _as_bool(args.validate_mappings):
            quant_cmd.append("--validateMappings")

        subprocess.run(quant_cmd, check=True)

        quant_sf = quant_dir / "quant.sf"
        if not quant_sf.is_file():
            raise RuntimeError("Salmon finished without producing quant.sf.")

        df = pd.read_csv(quant_sf, sep="\t")
        df_norm = df.rename(
            columns={
                "Name": "transcript",
                "Length": "length",
                "EffectiveLength": "effective_length",
                "TPM": "tpm",
                "NumReads": "num_reads",
            }
        )
        df_norm = df_norm.sort_values("tpm", ascending=False).reset_index(drop=True)
        df_norm.to_csv(args.quant_out, sep="\t", index=False)

        count_map = {
            str(row["transcript"]).split("|")[0].strip(): int(round(float(row["num_reads"])))
            for _, row in df_norm.iterrows()
        }
        cohort_raw = args.cohort_counts.strip()
        cohort_path = Path(cohort_raw).resolve() if (cohort_raw and Path(cohort_raw).is_file()) else None
        if cohort_path is not None:
            sep = "," if cohort_path.suffix.lower() == ".csv" else "\t"
            cohort_df = pd.read_csv(cohort_path, sep=sep)
            gene_col = cohort_df.columns[0]
            cohort_df[sample_name] = [
                count_map.get(str(g).strip(), 0) for g in cohort_df[gene_col]
            ]
            out_sep = "," if Path(args.counts_out).suffix.lower() == ".csv" else "\t"
            cohort_df.to_csv(args.counts_out, sep=out_sep, index=False)
        else:
            counts_df = pd.DataFrame(
                {
                    "gene": df_norm["transcript"],
                    sample_name: df_norm["num_reads"].round().astype(int),
                }
            )
            counts_df.to_csv(args.counts_out, sep="\t", index=False)

        meta_path = quant_dir / "aux_info" / "meta_info.json"
        meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {}

        summary = {
            "sample_name": sample_name,
            "paired_end": r2_path is not None,
            "library_type": args.library_type,
            "kmer_size": args.kmer_size,
            "num_processed_reads": meta.get("num_processed"),
            "num_mapped_reads": meta.get("num_mapped"),
            "percent_mapped": meta.get("percent_mapped"),
            "transcript_count": int(len(df_norm)),
            "expressed_transcripts_tpm_gt_0": int((df_norm["tpm"] > 0).sum()),
            "total_estimated_reads": round(float(df_norm["num_reads"].sum()), 2),
            "top_expressed": df_norm[["transcript", "tpm", "num_reads"]].head(10).to_dict(orient="records"),
        }
        Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
