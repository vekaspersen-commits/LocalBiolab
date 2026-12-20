#!/usr/bin/env python3
"""Simulate Gibson, Golden Gate (BsaI), or restriction-based plasmid assembly."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

_ENZYMES = {
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "BsaI": ("GGTCTC", 7),
}
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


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


def _format_genbank(
    locus_name: str,
    seq: str,
    vec_len: int,
    ins_len: int,
    vec_label: str,
    ins_label: str,
) -> str:
    clean_name = "".join(c if c.isalnum() or c == "_" else "_" for c in locus_name)[:16] or "PLASMID"
    total = len(seq)
    lines = [
        f"LOCUS       {clean_name:<16} {total:>7} bp    DNA     circular SYN 01-DEC-2026",
        f"DEFINITION  {vec_label} + {ins_label} assembled construct.",
        "FEATURES             Location/Qualifiers",
        f"     CDS             1..{ins_len}",
        f'                     /label="{ins_label}"',
        f'                     /note="Cloned insert sequence"',
        f"     misc_feature    {ins_len + 1}..{total}",
        f'                     /label="{vec_label}"',
        f'                     /note="Linearized vector backbone ({vec_len} bp)"',
        "ORIGIN",
    ]
    lower = seq.lower()
    for i in range(0, total, 60):
        chunk = lower[i : i + 60]
        blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {blocks}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def _try_upstream_assembly(
    method: str,
    vec_reordered: str,
    ins_seq: str,
    ov: int,
    vec_label: str,
    ins_label: str,
    enzyme: str,
) -> tuple[str | None, str | None, str]:
    """Assemble circular construct using DNA Cauldron (Golden Gate) or pydna (Gibson / RE)."""
    if method == "golden_gate_bsai":
        try:
            import dnacauldron as dc
            from Bio.Seq import Seq
            from Bio.SeqRecord import SeqRecord
        except ImportError:
            return None, None, "python_fallback"
        try:
            oh_left = ins_seq[:4]
            oh_right = ins_seq[-4:]
            # Build BsaI-flanked parts so DNA Cauldron verifies overhang ligation circularization
            part_ins = SeqRecord(
                Seq(f"GGTCTCA{oh_left}{ins_seq}{oh_right}TGAGACC"),
                id=ins_label,
                annotations={"molecule_type": "DNA", "topology": "linear"},
            )
            part_vec = SeqRecord(
                Seq(f"GGTCTCA{oh_right}{vec_reordered}{oh_left}TGAGACC"),
                id=vec_label,
                annotations={"molecule_type": "DNA", "topology": "linear"},
            )
            repo = dc.SequenceRepository()
            repo.add_records([part_ins, part_vec])
            assembly = dc.Type2sRestrictionAssembly(
                parts=[ins_label, vec_label], enzyme="BsaI"
            )
            sim = assembly.simulate(sequence_repository=repo)
            if sim.construct_records:
                rec = sim.construct_records[0]
                seq_out = str(rec.seq).upper()
                return seq_out, None, "dnacauldron"
        except Exception:
            pass
    try:
        from pydna.assembly import Assembly
        from pydna.dseqrecord import Dseqrecord
    except ImportError:
        return None, None, "python_fallback"
    try:
        left_ov = vec_reordered[-ov:]
        right_ov = vec_reordered[:ov]
        frag_ins = Dseqrecord(left_ov + ins_seq + right_ov, name=ins_label)
        frag_vec = Dseqrecord(vec_reordered, name=vec_label)
        asm = Assembly((frag_ins, frag_vec), limit=min(15, ov))
        circs = asm.assemble_circular()
        if circs:
            prod = circs[0]
            seq_out = str(prod.seq).upper()
            gbk_out = None
            try:
                gbk_out = prod.format("genbank")
            except Exception:
                gbk_out = None
            return seq_out, gbk_out, "pydna"
    except Exception:
        pass
    return None, None, "python_fallback"


def main() -> int:
    parser = argparse.ArgumentParser(description="Assemble insert DNA into a vector backbone.")
    parser.add_argument("--vector", required=True)
    parser.add_argument("--insert", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--gbk-out", required=True)
    parser.add_argument("--primers-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--method", default="gibson")
    parser.add_argument("--enzyme", default="EcoRI")
    parser.add_argument("--overlap", type=int, default=25)
    parser.add_argument("--vector-name", default="Vector_Backbone")
    parser.add_argument("--insert-name", default="Insert_GOI")
    args = parser.parse_args()

    vec_id, vec_seq = _read_first_fasta(Path(args.vector))
    ins_id, ins_seq = _read_first_fasta(Path(args.insert))
    if len(vec_seq) < 30 or len(ins_seq) < 10:
        print("[plasmid-assemble] ERROR: Vector (>=30 bp) or insert (>=10 bp) is too short.", file=sys.stderr)
        return 1

    recog, cut_off = _ENZYMES.get(args.enzyme, ("GAATTC", 1))
    site_idx = vec_seq.find(recog)
    if site_idx >= 0:
        cut_pos = (site_idx + cut_off) % len(vec_seq)
        cut_mode = f"{args.enzyme} at {site_idx + 1} bp"
    else:
        cut_pos = len(vec_seq) // 2
        cut_mode = f"midpoint fallback ({cut_pos} bp; {args.enzyme} site absent)"

    # Rearrange circular vector starting at cut_pos so insert sits cleanly at 1..len(ins_seq)
    vec_reordered = vec_seq[cut_pos:] + vec_seq[:cut_pos]
    ov = max(15, min(50, args.overlap))
    up_seq, _up_gbk, engine_used = _try_upstream_assembly(
        args.method, vec_reordered, ins_seq, ov, args.vector_name, args.insert_name, args.enzyme
    )
    assembled = up_seq if up_seq else (ins_seq + vec_reordered)
    ins_fwd_bind = ins_seq[:20]
    ins_rev_bind = _revcomp(ins_seq[-20:])
    vec_fwd_bind = vec_reordered[:20]
    vec_rev_bind = _revcomp(vec_reordered[-20:])

    if args.method == "golden_gate_bsai":
        oh_left = ins_seq[:4]
        oh_right = ins_seq[-4:]
        primer_rows = [
            ["Insert_Fwd_BsaI", "5'-GCTCTTC-BsaI", f"ATAGGTCTCA{oh_left}{ins_fwd_bind}", len(ins_fwd_bind) + 10 + len(oh_left), "BsaI forward overhang + insert"],
            ["Insert_Rev_BsaI", "5'-GCTCTTC-BsaI", f"ATAGGTCTCA{_revcomp(oh_right)}{ins_rev_bind}", len(ins_rev_bind) + 10 + len(oh_right), "BsaI reverse overhang + insert"],
            ["Vector_Fwd_BsaI", "5'-GCTCTTC-BsaI", f"ATAGGTCTCA{oh_right}{vec_fwd_bind}", len(vec_fwd_bind) + 10 + len(oh_right), "BsaI forward overhang + vector"],
            ["Vector_Rev_BsaI", "5'-GCTCTTC-BsaI", f"ATAGGTCTCA{_revcomp(oh_left)}{vec_rev_bind}", len(vec_rev_bind) + 10 + len(oh_left), "BsaI reverse overhang + vector"],
        ]
    elif args.method == "gibson":
        left_tail = vec_reordered[-ov:]
        right_tail_rc = _revcomp(vec_reordered[:ov])
        primer_rows = [
            ["Insert_Fwd_Gibson", f"{ov}bp vector overlap + 20bp insert", left_tail + ins_fwd_bind, len(left_tail) + len(ins_fwd_bind), "Amplify insert with 5' vector homology"],
            ["Insert_Rev_Gibson", f"{ov}bp vector overlap + 20bp insert", right_tail_rc + ins_rev_bind, len(right_tail_rc) + len(ins_rev_bind), "Amplify insert with 3' vector homology"],
            ["Vector_Fwd_Backbone", "20bp vector", vec_fwd_bind, len(vec_fwd_bind), "Linearize vector forward"],
            ["Vector_Rev_Backbone", "20bp vector", vec_rev_bind, len(vec_rev_bind), "Linearize vector reverse"],
        ]
    else:
        primer_rows = [
            ["Insert_Fwd_RE", f"5'-{recog} + insert", f"ATAG{recog}{ins_fwd_bind}", 4 + len(recog) + len(ins_fwd_bind), f"Add {args.enzyme} site to insert 5'"],
            ["Insert_Rev_RE", f"5'-{recog} + insert", f"ATAG{recog}{ins_rev_bind}", 4 + len(recog) + len(ins_rev_bind), f"Add {args.enzyme} site to insert 3'"],
        ]

    for p_out in (Path(args.fasta_out), Path(args.gbk_out), Path(args.primers_out), Path(args.summary_out)):
        p_out.parent.mkdir(parents=True, exist_ok=True)

    construct_id = f"{args.vector_name}_{args.insert_name}".replace(" ", "_")
    Path(args.fasta_out).write_text(f">{construct_id} {len(assembled)}bp\n{assembled}\n", encoding="utf-8")
    Path(args.gbk_out).write_text(
        _format_genbank(construct_id, assembled, len(vec_seq), len(ins_seq), args.vector_name, args.insert_name),
        encoding="utf-8",
    )
    with Path(args.primers_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["primer_name", "design_rule", "sequence_5_to_3", "length_nt", "purpose"])
        writer.writerows(primer_rows)

    summary = {
        "engine": engine_used,
        "construct_id": construct_id,
        "method": args.method,
        "vector_id": vec_id,
        "vector_length_bp": len(vec_seq),
        "insert_id": ins_id,
        "insert_length_bp": len(ins_seq),
        "assembled_length_bp": len(assembled),
        "insertion_site": cut_mode,
        "primers_designed": len(primer_rows),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[plasmid-assemble] Assembled {construct_id} ({len(assembled)} bp) via {args.method}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
