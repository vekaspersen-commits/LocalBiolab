"""6-frame ORF finder and DNA-to-protein translator."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

_STD_CODONS: dict[str, str] = {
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

_TABLES = {
    "standard": (_STD_CODONS, {"ATG"}),
    "bacterial": (_STD_CODONS, {"ATG", "GTG", "TTG"}),
    "vertebrate_mito": ({**_STD_CODONS, "AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"}, {"ATG", "ATA", "ATT"}),
}

_REV_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur is not None:
                records.append((cur, "".join(chunks)))
            cur = st[1:].strip() or f"seq_{len(records) + 1}"
            chunks = []
        elif cur is not None:
            chunks.append(st)
    if cur is not None:
        records.append((cur, "".join(chunks)))
    return records


def revcomp(seq: str) -> str:
    return seq.translate(_REV_MAP)[::-1]


def find_orfs(
    dna_seq: str,
    seq_id: str,
    genetic_code: str = "standard",
    min_aa: int = 30,
    include_reverse: bool = True,
) -> list[dict[str, Any]]:
    codon_map, starts = _TABLES[genetic_code]
    clean = "".join(ch for ch in dna_seq.upper().replace("U", "T") if ch.isalpha())
    n = len(clean)
    orfs: list[dict[str, Any]] = []
    strands = [("+", clean)]
    if include_reverse:
        strands.append(("-", revcomp(clean)))

    for strand, s in strands:
        for frame_offset in range(3):
            active_start: int | None = None
            aas: list[str] = []
            for pos in range(frame_offset, n - 2, 3):
                codon = s[pos : pos + 3]
                aa = codon_map.get(codon, "X")
                if active_start is None:
                    if codon in starts:
                        active_start = pos
                        aas = ["M" if genetic_code != "standard" or codon == "ATG" else aa]
                else:
                    if aa == "*":
                        if len(aas) >= min_aa:
                            nt_slice = s[active_start : pos + 3]
                            gc = 100.0 * (nt_slice.count("G") + nt_slice.count("C")) / max(1, len(nt_slice))
                            frame_num = frame_offset + 1
                            orfs.append(
                                {
                                    "seq_id": seq_id,
                                    "orf_id": f"{seq_id}_orf_{strand}{frame_num}_{active_start + 1}",
                                    "strand": strand,
                                    "frame": f"{strand}{frame_num}",
                                    "start_nt": active_start + 1,
                                    "end_nt": pos + 3,
                                    "length_nt": len(nt_slice),
                                    "length_aa": len(aas),
                                    "gc_pct": round(gc, 2),
                                    "protein": "".join(aas),
                                }
                            )
                        active_start = None
                        aas = []
                    else:
                        aas.append(aa)
            if active_start is not None and len(aas) >= min_aa:
                nt_slice = s[active_start : n - ((n - active_start) % 3)]
                gc = 100.0 * (nt_slice.count("G") + nt_slice.count("C")) / max(1, len(nt_slice))
                frame_num = frame_offset + 1
                orfs.append(
                    {
                        "seq_id": seq_id,
                        "orf_id": f"{seq_id}_orf_{strand}{frame_num}_{active_start + 1}_partial",
                        "strand": strand,
                        "frame": f"{strand}{frame_num}",
                        "start_nt": active_start + 1,
                        "end_nt": active_start + len(nt_slice),
                        "length_nt": len(nt_slice),
                        "length_aa": len(aas),
                        "gc_pct": round(gc, 2),
                        "protein": "".join(aas),
                    }
                )
    orfs.sort(key=lambda r: (-int(r["length_aa"]), str(r["orf_id"])))
    return orfs


def translate_frame1(dna_seq: str, genetic_code: str = "standard") -> str:
    codon_map, _ = _TABLES[genetic_code]
    clean = "".join(ch for ch in dna_seq.upper().replace("U", "T") if ch.isalpha())
    out = [codon_map.get(clean[i : i + 3], "X") for i in range(0, len(clean) - 2, 3)]
    return "".join(out).rstrip("*")


def _wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


_NCBI_TABLE_IDS = {
    "standard": 1,
    "bacterial": 11,
    "vertebrate_mito": 2,
}


def _translate_frame_seqkit(dna_seq: str, genetic_code: str, frame: int) -> str | None:
    """Translate a single reading frame using SeqKit when installed."""
    seqkit_bin = shutil.which("seqkit")
    if not seqkit_bin:
        return None
    table_id = _NCBI_TABLE_IDS.get(genetic_code, 1)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            t_in = Path(tmp) / "in.fasta"
            t_in.write_text(f">seq\n{dna_seq}\n", encoding="utf-8")
            proc = subprocess.run(
                [seqkit_bin, "translate", "-T", str(table_id), "-f", str(frame), "-w", "0", str(t_in)],
                capture_output=True,
                text=True,
                timeout=60,
            )
            if proc.returncode == 0:
                recs = parse_fasta(proc.stdout)
                if recs:
                    return recs[0][1]
    except (OSError, subprocess.SubprocessError):
        return None
    return None


def _translate_batch_frame_seqkit(
    clean_dna: str, genetic_code: str, frames: list[int]
) -> dict[int, str] | None:
    """Translate multiple frames for one DNA sequence via SeqKit in a single call."""
    seqkit_bin = shutil.which("seqkit")
    if not seqkit_bin:
        return None
    table_id = _NCBI_TABLE_IDS.get(genetic_code, 1)
    frame_arg = ",".join(str(f) for f in frames)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            t_in = Path(tmp) / "in.fasta"
            t_in.write_text(f">q\n{clean_dna}\n", encoding="utf-8")
            proc = subprocess.run(
                [seqkit_bin, "translate", "-T", str(table_id), "-f", frame_arg, "-w", "0", str(t_in)],
                capture_output=True,
                text=True,
                timeout=60,
            )
            if proc.returncode != 0:
                return None
            out: dict[int, str] = {}
            for hdr, prot in parse_fasta(proc.stdout):
                for tok in hdr.split():
                    if tok.startswith("frame="):
                        try:
                            out[int(tok.split("=", 1)[1])] = prot
                        except ValueError:
                            pass
            if len(out) == len(frames):
                return out
            # Older seqkit versions may omit frame= token; fall back to positional order
            recs = parse_fasta(proc.stdout)
            if len(recs) == len(frames):
                return {f: recs[i][1] for i, f in enumerate(frames)}
    except (OSError, subprocess.SubprocessError):
        return None
    return None


def _extract_orfs_from_translated(
    clean_dna: str,
    seq_id: str,
    translated_by_frame: dict[int, str],
    genetic_code: str,
    min_aa: int,
) -> list[dict[str, Any]]:
    _, starts = _TABLES[genetic_code]
    n = len(clean_dna)
    rc_dna = revcomp(clean_dna)
    orfs: list[dict[str, Any]] = []
    for frame_num, prot in translated_by_frame.items():
        strand = "+" if frame_num > 0 else "-"
        frame_offset = abs(frame_num) - 1
        s = clean_dna if strand == "+" else rc_dna
        active_start: int | None = None
        aas: list[str] = []
        for idx, aa in enumerate(prot):
            pos = frame_offset + idx * 3
            codon = s[pos : pos + 3]
            if active_start is None:
                if codon in starts:
                    active_start = pos
                    aas = ["M" if genetic_code != "standard" or codon == "ATG" else aa]
            else:
                if aa == "*":
                    if len(aas) >= min_aa:
                        nt_slice = s[active_start : pos + 3]
                        gc = 100.0 * (nt_slice.count("G") + nt_slice.count("C")) / max(1, len(nt_slice))
                        f_abs = abs(frame_num)
                        orfs.append(
                            {
                                "seq_id": seq_id,
                                "orf_id": f"{seq_id}_orf_{strand}{f_abs}_{active_start + 1}",
                                "strand": strand,
                                "frame": f"{strand}{f_abs}",
                                "start_nt": active_start + 1,
                                "end_nt": pos + 3,
                                "length_nt": len(nt_slice),
                                "length_aa": len(aas),
                                "gc_pct": round(gc, 2),
                                "protein": "".join(aas),
                            }
                        )
                    active_start = None
                    aas = []
                else:
                    aas.append(aa)
        if active_start is not None and len(aas) >= min_aa:
            nt_slice = s[active_start : n - ((n - active_start) % 3)]
            gc = 100.0 * (nt_slice.count("G") + nt_slice.count("C")) / max(1, len(nt_slice))
            f_abs = abs(frame_num)
            orfs.append(
                {
                    "seq_id": seq_id,
                    "orf_id": f"{seq_id}_orf_{strand}{f_abs}_{active_start + 1}_partial",
                    "strand": strand,
                    "frame": f"{strand}{f_abs}",
                    "start_nt": active_start + 1,
                    "end_nt": active_start + len(nt_slice),
                    "length_nt": len(nt_slice),
                    "length_aa": len(aas),
                    "gc_pct": round(gc, 2),
                    "protein": "".join(aas),
                }
            )
    orfs.sort(key=lambda r: (-int(r["length_aa"]), str(r["orf_id"])))
    return orfs


def main() -> int:
    parser = argparse.ArgumentParser(description="Translate DNA/mRNA ORFs to protein FASTA.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--protein-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--mode", choices=["longest_orf", "all_orfs", "frame1_direct"], default="longest_orf")
    parser.add_argument("--genetic-code", choices=["standard", "bacterial", "vertebrate_mito"], default="standard")
    parser.add_argument("--min-aa", type=int, default=30)
    parser.add_argument("--reverse-strand", default="true")
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No DNA sequences found in '{args.in_path}'.")

    include_rev = str(args.reverse_strand).strip().lower() in ("true", "1", "yes", "on")
    for p in (args.protein_out, args.table_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    fa_out: list[str] = []
    rows: list[dict[str, Any]] = []
    engine_used = "python_fallback"
    frames_to_scan = [1, 2, 3, -1, -2, -3] if include_rev else [1, 2, 3]
    for hdr, seq in records:
        sid = hdr.split()[0]
        clean_dna = "".join(ch for ch in seq.upper().replace("U", "T") if ch.isalpha())
        if args.mode == "frame1_direct":
            sk_prot = _translate_frame_seqkit(clean_dna, args.genetic_code, 1)
            if sk_prot is not None:
                prot = sk_prot.rstrip("*")
                engine_used = "seqkit"
            else:
                prot = translate_frame1(seq, args.genetic_code)
            if prot:
                fa_out.append(f">{sid} [frame=+1]\n{_wrap(prot)}\n")
                rows.append(
                    {
                        "seq_id": sid,
                        "orf_id": f"{sid}_frame1",
                        "strand": "+",
                        "frame": "+1",
                        "start_nt": 1,
                        "end_nt": len(prot) * 3,
                        "length_nt": len(prot) * 3,
                        "length_aa": len(prot),
                        "gc_pct": round(100.0 * (seq.upper().count("G") + seq.upper().count("C")) / max(1, len(seq)), 2),
                    }
                )
        else:
            sk_frames = _translate_batch_frame_seqkit(clean_dna, args.genetic_code, frames_to_scan)
            if sk_frames is not None:
                found = _extract_orfs_from_translated(clean_dna, sid, sk_frames, args.genetic_code, args.min_aa)
                engine_used = "seqkit"
            else:
                found = find_orfs(seq, sid, args.genetic_code, args.min_aa, include_rev)
            picked = found[:1] if args.mode == "longest_orf" else found
            for item in picked:
                fa_out.append(
                    f">{item['orf_id']} frame={item['frame']} length={item['length_aa']}\n"
                    f"{_wrap(item['protein'])}\n"
                )
                rows.append({k: v for k, v in item.items() if k != "protein"})

    if not rows:
        raise RuntimeError(
            f"No ORFs >= {args.min_aa} aa were found. Lower 'Minimum ORF Protein Length' or switch to 'frame1_direct'."
        )

    args.protein_out.write_text("".join(fa_out), encoding="utf-8")
    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["seq_id", "orf_id", "strand", "frame", "start_nt", "end_nt", "length_nt", "length_aa", "gc_pct"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "engine": engine_used,
        "mode": args.mode,
        "genetic_code": args.genetic_code,
        "input_sequences": len(records),
        "exported_proteins": len(rows),
        "longest_aa": max(int(r["length_aa"]) for r in rows),
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"dna-translate exported {len(rows)} protein sequence(s) ({args.mode}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
