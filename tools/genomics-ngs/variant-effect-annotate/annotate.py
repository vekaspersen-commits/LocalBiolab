#!/usr/bin/env python3
"""Annotate VCF DNA variants with coding-sequence protein effects and emit mutated FASTA."""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

_CODON_STANDARD = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Ter", "X": "Xaa",
}


def _read_first_fasta(path: Path) -> tuple[str, str]:
    header = path.stem
    seq: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if seq:
                break
            header = s[1:].split()[0]
        else:
            seq.append(s.upper().replace("U", "T"))
    return header, "".join(seq)


def _extract_cds_from_genbank(gbk_path: Path) -> tuple[int, int] | None:
    text = gbk_path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"^\s*CDS\s+(?:complement\()?(\d+)\.\.(\d+)\)?", text, re.MULTILINE)
    if m:
        return int(m.group(1)), int(m.group(2))
    return None


def _find_longest_orf(seq: str, start_codons: set[str]) -> tuple[int, int]:
    stops = {"TAA", "TAG", "TGA"}
    best = (1, len(seq) - (len(seq) % 3))
    best_len = 0
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            codon = seq[i : i + 3]
            if codon in start_codons:
                j = i + 3
                while j + 3 <= len(seq):
                    c = seq[j : j + 3]
                    if c in stops:
                        aa_len = (j - i) // 3
                        if aa_len > best_len:
                            best_len = aa_len
                            best = (i + 1, j + 3)
                        break
                    j += 3
                else:
                    aa_len = (len(seq) - i) // 3
                    if aa_len > best_len:
                        best_len = aa_len
                        best = (i + 1, i + aa_len * 3)
                i += 3
            else:
                i += 3
    if best_len == 0:
        return 1, max(3, len(seq) - (len(seq) % 3))
    return best


def _translate(dna: str, start_codons: set[str]) -> str:
    aa: list[str] = []
    for idx in range(0, len(dna) - 2, 3):
        codon = dna[idx : idx + 3]
        if idx == 0 and codon in start_codons:
            res = "M"
        else:
            res = _CODON_STANDARD.get(codon, "X")
        if res == "*":
            break
        aa.append(res)
    return "".join(aa)


def _parse_vcf(vcf_path: Path) -> list[dict[str, object]]:
    variants: list[dict[str, object]] = []
    for raw in vcf_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not raw or raw.startswith("#"):
            continue
        cols = raw.split("\t")
        if len(cols) < 5:
            continue
        chrom = cols[0]
        pos = int(cols[1])
        ref = cols[3].upper()
        alt = cols[4].split(",")[0].upper()
        qual = cols[5] if len(cols) > 5 else "."
        flt = cols[6] if len(cols) > 6 else "."
        if alt in {".", "*", ""}:
            continue
        variants.append(
            {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "qual": qual, "filter": flt}
        )
    return variants


def _run_bcftools_csq(
    ref_id: str,
    ref_seq: str,
    vcf_path: Path,
    cds_start: int,
    cds_end: int,
    genbank_path: str,
) -> dict[int, dict[str, str]] | None:
    """Invoke `bcftools csq` on an Ensembl-style GFF3 built from the CDS coordinates or GenBank file."""
    bcftools_bin = shutil.which("bcftools")
    if not bcftools_bin:
        return None
    try:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            ref_fa = td / "ref.fasta"
            ref_fa.write_text(f">{ref_id}\n{ref_seq}\n", encoding="utf-8")
            gff = td / "annot.gff3"
            # Determine contig/chrom name from VCF if present
            chrom_name = ref_id
            for ln in vcf_path.read_text(encoding="utf-8", errors="replace").splitlines():
                if ln and not ln.startswith("#"):
                    chrom_name = ln.split("\t")[0]
                    break
            if chrom_name != ref_id:
                ref_fa.write_text(f">{chrom_name}\n{ref_seq}\n", encoding="utf-8")

            # Build minimal valid Ensembl-format GFF3 (gene -> mRNA -> CDS) for bcftools csq
            exons: list[tuple[int, int]] = [(cds_start, cds_end)]
            strand = "+"
            if genbank_path and Path(genbank_path).is_file():
                try:
                    from Bio import SeqIO
                    rec = next(SeqIO.parse(genbank_path, "genbank"), None)
                    if rec is not None:
                        for feat in rec.features:
                            if feat.type == "CDS":
                                parts = getattr(feat.location, "parts", [feat.location])
                                exons = [(int(p.start) + 1, int(p.end)) for p in parts]
                                strand = "-" if getattr(feat.location, "strand", 1) == -1 else "+"
                                break
                except Exception:
                    pass
            g_start = min(s for s, _ in exons)
            g_end = max(e for _, e in exons)
            gff_lines = [
                "##gff-version 3",
                f"{chrom_name}\tLocalBiolab\tgene\t{g_start}\t{g_end}\t.\t{strand}\t.\tID=gene:G1;biotype=protein_coding;Name={chrom_name}_ORF",
                f"{chrom_name}\tLocalBiolab\tmRNA\t{g_start}\t{g_end}\t.\t{strand}\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding",
            ]
            for idx, (s, e) in enumerate(exons, start=1):
                gff_lines.append(
                    f"{chrom_name}\tLocalBiolab\tCDS\t{s}\t{e}\t.\t{strand}\t0\tID=CDS:C{idx};Parent=transcript:T1"
                )
            gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

            out_vcf = td / "csq.vcf"
            proc = subprocess.run(
                [bcftools_bin, "csq", "--local-csq", "-f", str(ref_fa), "-g", str(gff), "-p", "m", "-O", "v", "-o", str(out_vcf), str(vcf_path)],
                capture_output=True,
                text=True,
                timeout=120,
            )
            if proc.returncode != 0 or not out_vcf.is_file():
                return None

            parsed: dict[int, dict[str, str]] = {}
            for raw in out_vcf.read_text(encoding="utf-8", errors="replace").splitlines():
                if not raw or raw.startswith("#"):
                    continue
                cols = raw.split("\t")
                if len(cols) < 8:
                    continue
                pos = int(cols[1])
                info = cols[7]
                m = re.search(r"BCSQ=([^;\s]+)", info)
                if m:
                    entry = m.group(1).split(",")[0].split("|")
                    # BCSQ format: consequence|gene|transcript|biotype|strand|aa_change|dna_change
                    csq = entry[0] if len(entry) > 0 else ""
                    aa = entry[5] if len(entry) > 5 else ""
                    parsed[pos] = {"bcsq": m.group(1), "consequence": csq, "aa_change": aa}
            return parsed
    except (OSError, ValueError, subprocess.SubprocessError):
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description="Annotate VCF variants onto DNA/protein CDS.")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--genbank", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--dna-out", required=True)
    parser.add_argument("--protein-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--cds-start", type=int, default=0)
    parser.add_argument("--cds-end", type=int, default=0)
    parser.add_argument("--genetic-code", default="standard")
    args = parser.parse_args()

    ref_id, ref_seq = _read_first_fasta(Path(args.reference))
    if len(ref_seq) < 3:
        print("[variant-effect-annotate] ERROR: Reference DNA sequence is empty or too short.", file=sys.stderr)
        return 1

    start_codons = {"ATG", "GTG", "TTG"} if args.genetic_code == "bacterial" else {"ATG"}
    cds_start, cds_end = args.cds_start, args.cds_end
    if cds_start <= 0 or cds_end <= 0:
        gbk_coords = _extract_cds_from_genbank(Path(args.genbank)) if args.genbank.strip() and Path(args.genbank).is_file() else None
        if gbk_coords:
            cds_start, cds_end = gbk_coords
        else:
            cds_start, cds_end = _find_longest_orf(ref_seq, start_codons)
    cds_start = max(1, min(cds_start, len(ref_seq)))
    cds_end = max(cds_start, min(cds_end, len(ref_seq)))

    variants = _parse_vcf(Path(args.vcf))
    bcftools_csq_map = _run_bcftools_csq(
        ref_id, ref_seq, Path(args.vcf), cds_start, cds_end, args.genbank.strip()
    )
    engine_used = "bcftools_csq" if bcftools_csq_map is not None else "python_fallback"
    rows: list[list[object]] = []
    effect_counts: Counter[str] = Counter()

    wt_cds = ref_seq[cds_start - 1 : cds_end]
    for var in variants:
        pos = int(var["pos"])
        ref_allele = str(var["ref"])
        alt_allele = str(var["alt"])
        if pos < cds_start or pos > cds_end:
            effect = "non_coding"
            codon_pos = "-"
            aa_change = "-"
            codon_change = "-"
        elif len(ref_allele) == 1 and len(alt_allele) == 1:
            offset = pos - cds_start
            codon_idx = offset // 3
            codon_start = codon_idx * 3
            if codon_start + 3 <= len(wt_cds):
                wt_codon = wt_cds[codon_start : codon_start + 3]
                mut_codon_list = list(wt_codon)
                mut_codon_list[offset % 3] = alt_allele
                mut_codon = "".join(mut_codon_list)
                wt_aa = _CODON_STANDARD.get(wt_codon, "X")
                mut_aa = _CODON_STANDARD.get(mut_codon, "X")
                aa_num = codon_idx + 1
                codon_pos = aa_num
                codon_change = f"{wt_codon}>{mut_codon}"
                if wt_aa == mut_aa:
                    effect = "synonymous"
                    aa_change = f"p.{_AA3.get(wt_aa, wt_aa)}{aa_num}="
                elif mut_aa == "*":
                    effect = "nonsense"
                    aa_change = f"p.{_AA3.get(wt_aa, wt_aa)}{aa_num}*"
                else:
                    effect = "missense"
                    aa_change = f"p.{_AA3.get(wt_aa, wt_aa)}{aa_num}{_AA3.get(mut_aa, mut_aa)}"
            else:
                effect = "non_coding"
                codon_pos = "-"
                aa_change = "-"
                codon_change = "-"
        else:
            diff = len(alt_allele) - len(ref_allele)
            codon_pos = ((pos - cds_start) // 3) + 1
            codon_change = f"{ref_allele}>{alt_allele}"
            if diff % 3 != 0:
                effect = "frameshift"
                aa_change = f"p.pos{codon_pos}fs"
            else:
                effect = "inframe_indel"
                aa_change = f"p.pos{codon_pos}delins"

        if bcftools_csq_map and pos in bcftools_csq_map:
            csq_info = bcftools_csq_map[pos]
            csq_raw = csq_info["consequence"].lower()
            if "missense" in csq_raw:
                effect = "missense"
            elif "synonymous" in csq_raw:
                effect = "synonymous"
            elif "stop_gained" in csq_raw:
                effect = "nonsense"
            elif "frameshift" in csq_raw:
                effect = "frameshift"
            elif "inframe" in csq_raw:
                effect = "inframe_indel"
            if csq_info["aa_change"]:
                aa_change = csq_info["aa_change"]

        effect_counts[effect] += 1
        rows.append(
            [
                var["chrom"],
                pos,
                ref_allele,
                alt_allele,
                var["qual"],
                effect,
                codon_pos,
                codon_change,
                aa_change,
            ]
        )

    # Apply non-overlapping variants from 3' to 5' to build mutated DNA & protein
    mut_dna_list = list(ref_seq)
    shift = 0
    for var in sorted(variants, key=lambda v: int(v["pos"]), reverse=True):
        pos = int(var["pos"])
        ref_allele = str(var["ref"])
        alt_allele = str(var["alt"])
        idx0 = pos - 1
        if 0 <= idx0 and idx0 + len(ref_allele) <= len(mut_dna_list):
            mut_dna_list[idx0 : idx0 + len(ref_allele)] = list(alt_allele)
            if pos <= cds_end:
                shift += len(alt_allele) - len(ref_allele)
    mut_dna_str = "".join(mut_dna_list)
    mut_cds_end = max(cds_start, min(len(mut_dna_str), cds_end + shift))
    mut_cds = mut_dna_str[cds_start - 1 : mut_cds_end]
    wt_prot = _translate(wt_cds, start_codons)
    mut_prot = _translate(mut_cds, start_codons)

    for p_out in (Path(args.table_out), Path(args.dna_out), Path(args.protein_out), Path(args.summary_out)):
        p_out.parent.mkdir(parents=True, exist_ok=True)

    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["chrom", "pos", "ref", "alt", "qual", "effect", "aa_pos", "codon_change", "protein_change"])
        writer.writerows(rows)

    Path(args.dna_out).write_text(f">{ref_id}_mutated\n{mut_dna_str}\n", encoding="utf-8")
    Path(args.protein_out).write_text(
        f">{ref_id}_mutated_protein\n{mut_prot or 'X'}\n",
        encoding="utf-8",
    )

    summary = {
        "engine": engine_used,
        "reference_id": ref_id,
        "reference_length_bp": len(ref_seq),
        "cds_start_1based": cds_start,
        "cds_end_1based": cds_end,
        "genetic_code": args.genetic_code,
        "total_variants": len(rows),
        "effect_counts": dict(effect_counts),
        "wt_protein_length_aa": len(wt_prot),
        "mutated_protein_length_aa": len(mut_prot),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[variant-effect-annotate] Annotated {len(rows)} variant(s): {dict(effect_counts)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
