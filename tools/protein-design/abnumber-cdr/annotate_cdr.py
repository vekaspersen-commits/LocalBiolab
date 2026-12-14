"""Annotate antibody and nanobody variable domains and CDR loops using AbNumber."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from abnumber import Chain
from Bio import SeqIO


def main() -> int:
    parser = argparse.ArgumentParser(description="Annotate antibody CDR1/2/3 loops using AbNumber.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--scheme", default="imgt")
    parser.add_argument("--cdr-def", default="imgt")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    records = list(SeqIO.parse(str(in_path), "fasta"))
    if not records:
        raise ValueError(f"No FASTA protein sequences found in {in_path}")

    rows: list[dict] = []
    tsv_lines = [
        "sequence_id\tchain_type\tspecies\tfr1\tcdr1\tfr2\tcdr2\tfr3\tcdr3\tfr4\tv_gene\tj_gene"
    ]
    for rec in records:
        seq = "".join(c for c in str(rec.seq).upper() if c.isalpha())
        if not seq:
            continue
        try:
            chain = Chain(seq, scheme=args.scheme, cdr_definition=args.cdr_def, assign_germline=True)
            row = {
                "sequence_id": rec.id,
                "chain_type": chain.chain_type,
                "species": getattr(chain, "species", "") or "-",
                "fr1": chain.fr1_seq,
                "cdr1": chain.cdr1_seq,
                "fr2": chain.fr2_seq,
                "cdr2": chain.cdr2_seq,
                "fr3": chain.fr3_seq,
                "cdr3": chain.cdr3_seq,
                "fr4": chain.fr4_seq,
                "v_gene": getattr(chain, "v_gene", "") or "-",
                "j_gene": getattr(chain, "j_gene", "") or "-",
            }
        except Exception:
            row = {
                "sequence_id": rec.id,
                "chain_type": "not_antibody",
                "species": "-",
                "fr1": "-",
                "cdr1": "-",
                "fr2": "-",
                "cdr2": "-",
                "fr3": "-",
                "cdr3": "-",
                "fr4": "-",
                "v_gene": "-",
                "j_gene": "-",
            }
        rows.append(row)
        tsv_lines.append(
            f"{row['sequence_id']}\t{row['chain_type']}\t{row['species']}\t"
            f"{row['fr1']}\t{row['cdr1']}\t{row['fr2']}\t{row['cdr2']}\t"
            f"{row['fr3']}\t{row['cdr3']}\t{row['fr4']}\t{row['v_gene']}\t{row['j_gene']}"
        )

    for p in (args.table_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    annotated = [r for r in rows if r["chain_type"] != "not_antibody"]
    summary = {
        "scheme": args.scheme,
        "cdr_definition": args.cdr_def,
        "total_sequences": len(rows),
        "annotated_antibodies": len(annotated),
        "results": rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
