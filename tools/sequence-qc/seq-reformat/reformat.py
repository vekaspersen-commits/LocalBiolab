"""Biopython CLI wrapper used inside the isolated seq-reformat Pixi environment."""

from __future__ import annotations

import argparse
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.Seq import Seq

_OUT_BIOPYTHON_FMT = {
    "protein_fasta": ("seq", "fasta"),
    "dna_fasta": ("seq", "fasta"),
    "msa_fasta": ("align", "fasta"),
    "stockholm": ("align", "stockholm"),
}


def convert_file(in_path: Path, in_fmt: str, out_path: Path, out_fmt: str) -> None:
    """Convert sequences or alignments, stripping alignment gaps when writing unaligned FASTA."""
    kind, bio_fmt = _OUT_BIOPYTHON_FMT[out_fmt]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if kind == "align":
        AlignIO.convert(str(in_path), in_fmt, str(out_path), bio_fmt)
        return

    records = []
    for rec in SeqIO.parse(str(in_path), in_fmt):
        clean_seq = str(rec.seq).replace("-", "").replace(".", "")
        if clean_seq:
            rec.seq = Seq(clean_seq)
            records.append(rec)
    if not records:
        raise ValueError(f"No sequence records found in {in_path} (format={in_fmt}).")
    SeqIO.write(records, str(out_path), bio_fmt)


def main() -> int:
    parser = argparse.ArgumentParser(description="Reformat biological sequence or alignment files.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--in-fmt", required=True, choices=["fasta", "fastq", "genbank", "stockholm", "clustal"])
    parser.add_argument("--out", dest="out_path", type=Path, required=True)
    parser.add_argument("--out-fmt", required=True, choices=list(_OUT_BIOPYTHON_FMT))
    args = parser.parse_args()

    convert_file(args.in_path, args.in_fmt, args.out_path, args.out_fmt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
