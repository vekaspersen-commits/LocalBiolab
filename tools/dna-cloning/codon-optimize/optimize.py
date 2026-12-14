"""Host codon optimizer with BioBrick & Golden Gate synonymous site scrubbing."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

_HOST_CODONS: dict[str, dict[str, list[str]]] = {
    "e_coli_k12": {
        "A": ["GCG", "GCC", "GCA", "GCT"], "C": ["TGC", "TGT"], "D": ["GAT", "GAC"],
        "E": ["GAA", "GAG"], "F": ["TTT", "TTC"], "G": ["GGC", "GGT", "GGG", "GGA"],
        "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"], "K": ["AAA", "AAG"],
        "L": ["CTG", "TTA", "TTG", "CTT", "CTC", "CTA"], "M": ["ATG"], "N": ["AAC", "AAT"],
        "P": ["CCG", "CCA", "CCT", "CCC"], "Q": ["CAG", "CAA"], "R": ["CGT", "CGC", "CGG", "CGA"],
        "S": ["AGC", "TCT", "TCC", "AGT", "TCG", "TCA"], "T": ["ACC", "ACG", "ACT", "ACA"],
        "V": ["GTG", "GTT", "GTC", "GTA"], "W": ["TGG"], "Y": ["TAT", "TAC"], "*": ["TAA", "TGA"],
    },
    "s_cerevisiae": {
        "A": ["GCT", "GCC", "GCA", "GCG"], "C": ["TGT", "TGC"], "D": ["GAT", "GAC"],
        "E": ["GAA", "GAG"], "F": ["TTT", "TTC"], "G": ["GGT", "GGA", "GGC", "GGG"],
        "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"], "K": ["AAA", "AAG"],
        "L": ["TTG", "TTA", "CTT", "CTA", "CTC", "CTG"], "M": ["ATG"], "N": ["AAT", "AAC"],
        "P": ["CCA", "CCT", "CCC", "CCG"], "Q": ["CAA", "CAG"], "R": ["AGA", "AGG", "CGT", "CGC"],
        "S": ["TCT", "TCC", "AGT", "TCA", "AGC", "TCG"], "T": ["ACT", "ACC", "ACA", "ACG"],
        "V": ["GTT", "GTC", "GTA", "GTG"], "W": ["TGG"], "Y": ["TAC", "TAT"], "*": ["TAA", "TGA"],
    },
    "h_sapiens": {
        "A": ["GCC", "GCT", "GCA", "GCG"], "C": ["TGC", "TGT"], "D": ["GAC", "GAT"],
        "E": ["GAG", "GAA"], "F": ["TTC", "TTT"], "G": ["GGC", "GGG", "GGA", "GGT"],
        "H": ["CAC", "CAT"], "I": ["ATC", "ATT", "ATA"], "K": ["AAG", "AAA"],
        "L": ["CTG", "CTC", "CTT", "TTG", "CTA", "TTA"], "M": ["ATG"], "N": ["AAC", "AAT"],
        "P": ["CCC", "CCT", "CCA", "CCG"], "Q": ["CAG", "CAA"], "R": ["AGA", "AGG", "CGG", "CGC"],
        "S": ["AGC", "TCC", "TCT", "AGT", "TCA", "TCG"], "T": ["ACC", "ACA", "ACT", "ACG"],
        "V": ["GTG", "GTC", "GTT", "GTA"], "W": ["TGG"], "Y": ["TAC", "TAT"], "*": ["TGA", "TAA"],
    },
    "p_pastoris": {
        "A": ["GCT", "GCC", "GCA", "GCG"], "C": ["TGT", "TGC"], "D": ["GAT", "GAC"],
        "E": ["GAA", "GAG"], "F": ["TTT", "TTC"], "G": ["GGT", "GGA", "GGC", "GGG"],
        "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"], "K": ["AAG", "AAA"],
        "L": ["TTG", "CTG", "TTA", "CTT", "CTA", "CTC"], "M": ["ATG"], "N": ["AAC", "AAT"],
        "P": ["CCA", "CCT", "CCC", "CCG"], "Q": ["CAA", "CAG"], "R": ["AGA", "CGT", "AGG", "CGA"],
        "S": ["TCT", "TCC", "AGT", "TCA", "AGC", "TCG"], "T": ["ACT", "ACC", "ACA", "ACG"],
        "V": ["GTT", "GTC", "GTA", "GTG"], "W": ["TGG"], "Y": ["TAC", "TAT"], "*": ["TAA", "TGA"],
    },
}

_CODON_TO_AA: dict[str, str] = {}
for _aa, _codons in _HOST_CODONS["e_coli_k12"].items():
    for _c in _codons:
        _CODON_TO_AA[_c] = _aa

_BIOBRICK_SITES = ("GAATTC", "TCTAGA", "ACTAGT", "CTGCAG")
_GOLDEN_GATE_SITES = ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG")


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


def is_dna_coding(seq: str) -> bool:
    up = "".join(ch for ch in seq.upper() if ch.isalpha())
    if not up or len(up) % 3 != 0:
        return False
    nt = sum(up.count(b) for b in ("A", "C", "G", "T", "U"))
    return (nt / len(up)) >= 0.95


def dna_to_protein(seq: str) -> str:
    up = "".join(ch for ch in seq.upper().replace("U", "T") if ch.isalpha())
    return "".join(_CODON_TO_AA.get(up[i : i + 3], "X") for i in range(0, len(up) - 2, 3))


def optimize_protein_sequence(
    prot: str,
    host: str,
    avoid_biobrick: bool = True,
    avoid_golden_gate: bool = True,
    add_stop: bool = True,
) -> tuple[str, dict[str, Any]]:
    table = _HOST_CODONS[host]
    clean_aa = [ch for ch in prot.upper() if ch in table or ch == "*"]
    if add_stop and (not clean_aa or clean_aa[-1] != "*"):
        clean_aa.append("*")

    forbidden: list[str] = []
    if avoid_biobrick:
        forbidden.extend(_BIOBRICK_SITES)
    if avoid_golden_gate:
        forbidden.extend(_GOLDEN_GATE_SITES)

    chosen = [table[aa][0] for aa in clean_aa]
    scrubbed = 0
    for idx in range(len(chosen)):
        window_start = max(0, idx - 3)
        window_end = min(len(chosen), idx + 4)
        seg = "".join(chosen[window_start:window_end])
        if any(site in seg for site in forbidden):
            aa = clean_aa[idx]
            for alt in table[aa][1:]:
                trial = list(chosen[window_start:window_end])
                trial[idx - window_start] = alt
                trial_str = "".join(trial)
                if not any(site in trial_str for site in forbidden):
                    chosen[idx] = alt
                    scrubbed += 1
                    break

    dna = "".join(chosen)
    remaining = sum(dna.count(site) for site in forbidden)
    gc_pct = 100.0 * (dna.count("G") + dna.count("C")) / max(1, len(dna))
    cai_approx = sum(1.0 if chosen[i] == table[clean_aa[i]][0] else 0.7 for i in range(len(chosen))) / max(1, len(chosen))
    aa_len = sum(1 for a in clean_aa if a != "*")
    return dna, {
        "aa_length": aa_len,
        "dna_length": len(dna),
        "gc_pct": round(gc_pct, 2),
        "cai_score": round(cai_approx, 3),
        "scrubbed_codons": scrubbed,
        "remaining_forbidden_sites": remaining,
    }


def _wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> int:
    parser = argparse.ArgumentParser(description="Optimize codons for host expression and scrub cloning sites.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--dna-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--host", choices=list(_HOST_CODONS.keys()), default="e_coli_k12")
    parser.add_argument("--avoid-biobrick", default="true")
    parser.add_argument("--avoid-golden-gate", default="true")
    parser.add_argument("--add-stop", default="true")
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No FASTA records found in '{args.in_path}'.")

    avoid_bb = str(args.avoid_biobrick).strip().lower() in ("true", "1", "yes", "on")
    avoid_gg = str(args.avoid_golden_gate).strip().lower() in ("true", "1", "yes", "on")
    add_stop = str(args.add_stop).strip().lower() in ("true", "1", "yes", "on")

    for p in (args.dna_out, args.table_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    fa_out: list[str] = []
    rows: list[dict[str, Any]] = []
    for hdr, raw_seq in records:
        sid = hdr.split()[0]
        prot = dna_to_protein(raw_seq) if is_dna_coding(raw_seq) else raw_seq
        dna, metrics = optimize_protein_sequence(prot, args.host, avoid_bb, avoid_gg, add_stop)
        fa_out.append(f">{sid}_opt [{args.host}]\n{_wrap(dna)}\n")
        rows.append({"seq_id": sid, "host": args.host, **metrics})

    args.dna_out.write_text("".join(fa_out), encoding="utf-8")
    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["seq_id", "host", "aa_length", "dna_length", "gc_pct", "cai_score", "scrubbed_codons", "remaining_forbidden_sites"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {"host": args.host, "sequences": len(rows), "rows": rows}
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"codon-optimize generated {len(rows)} {args.host}-optimized sequence(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
