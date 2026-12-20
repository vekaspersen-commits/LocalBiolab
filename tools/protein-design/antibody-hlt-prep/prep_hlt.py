"""Convert any antibody/nanobody PDB structure into RFantibody HLT format with CDR REMARK labels."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from abnumber import Chain
from Bio.PDB import PDBParser

_AA3TO1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M",
}


def _extract_chain_residues(pdb_chain) -> tuple[str, list]:
    seq_chars: list[str] = []
    residues = []
    for res in pdb_chain:
        if res.id[0] != " ":
            continue
        aa = _AA3TO1.get(res.get_resname().strip().upper())
        if aa is None:
            continue
        seq_chars.append(aa)
        residues.append(res)
    return "".join(seq_chars), residues


def _annotate_chain(seq: str, scheme: str) -> tuple[Chain | None, dict[int, str], list[dict]]:
    if len(seq) < 60:
        return None, {}, []
    try:
        ab = Chain(seq, scheme=scheme)
    except FileNotFoundError:
        raise
    except Exception:
        return None, {}, []

    # Map sequence index (0-based) -> CDR region label using numbered positions
    pos_to_label: dict[int, str] = {}
    cdr_ranges: list[dict] = []
    is_heavy = ab.is_heavy_chain()
    prefix = "H" if is_heavy else "L"
    offset = seq.find(ab.seq)
    if offset < 0:
        offset = 0

    for idx_in_ab, (pos, _aa) in enumerate(ab):
        region = pos.get_region()
        if region in ("CDR1", "CDR2", "CDR3"):
            num = region[-1]
            pos_to_label[offset + idx_in_ab] = f"{prefix}{num}"

    for cdr_idx, cdr_seq in [(1, ab.cdr1_seq), (2, ab.cdr2_seq), (3, ab.cdr3_seq)]:
        if cdr_seq:
            cdr_ranges.append({
                "cdr": f"{prefix}{cdr_idx}",
                "sequence": cdr_seq,
                "length": len(cdr_seq),
                "start_1based": next(
                    (k + 1 for k, v in pos_to_label.items() if v == f"{prefix}{cdr_idx}"),
                    None,
                ),
            })
    return ab, pos_to_label, cdr_ranges


def _format_pdb_atom(serial: int, atom, res, chain_id: str, resseq: int) -> str:
    aname = atom.get_name()
    aname_fmt = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"
    rname = res.get_resname().strip().upper()
    if rname == "MSE":
        rname = "MET"
    x, y, z = atom.get_coord()
    occ = float(atom.get_occupancy() if atom.get_occupancy() is not None else 1.0)
    bfac = float(atom.get_bfactor() if atom.get_bfactor() is not None else 0.0)
    elem = (atom.element or aname[0]).strip().upper()[:2]
    return (
        f"ATOM  {serial:5d} {aname_fmt} {rname:>3s} {chain_id:1s}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem:>2s}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare RFantibody HLT-formatted antibody framework PDB.")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--hlt-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--heavy-chain", default="auto")
    parser.add_argument("--light-chain", default="auto")
    parser.add_argument("--target-chain", default="none")
    parser.add_argument("--scheme", default="chothia", choices=["chothia", "imgt", "kabat"])
    args = parser.parse_args()

    in_pdb = Path(args.pdb).resolve()
    if not in_pdb.is_file():
        raise FileNotFoundError(f"Input antibody PDB not found: {in_pdb}")

    structure = PDBParser(QUIET=True).get_structure("ab", str(in_pdb))
    model = next(structure.get_models())

    chain_info: dict[str, tuple[str, list, Chain | None, dict[int, str], list[dict]]] = {}
    for ch in model:
        seq, residues = _extract_chain_residues(ch)
        if not seq:
            continue
        ab, labels, cdrs = _annotate_chain(seq, args.scheme)
        chain_info[ch.id] = (seq, residues, ab, labels, cdrs)

    if not chain_info:
        raise ValueError(f"No standard protein chains found in {in_pdb}.")

    # Resolve Heavy chain
    req_h = args.heavy_chain.strip()
    h_id: str | None = None
    if req_h and req_h.lower() != "auto":
        if req_h not in chain_info:
            raise ValueError(f"Requested heavy chain '{req_h}' not found. Available: {list(chain_info)}")
        h_id = req_h
    else:
        for cid, (_s, _r, ab, _lbl, _cdrs) in chain_info.items():
            if ab is not None and ab.is_heavy_chain():
                h_id = cid
                break
        if h_id is None:
            # Fallback to longest chain with annotations or first chain
            h_id = max(chain_info, key=lambda c: (chain_info[c][2] is not None, len(chain_info[c][0])))

    if chain_info[h_id][2] is None or not any(
        v.startswith("H") for v in chain_info[h_id][3].values()
    ):
        raise ValueError(
            f"Chain '{h_id}' in {in_pdb.name} could not be recognized as an antibody/nanobody "
            "variable domain (no H1/H2/H3 CDR loops found by ANARCI). Supply an antibody or "
            "nanobody framework PDB rather than an antigen-only structure."
        )

    # Resolve Light chain
    req_l = args.light_chain.strip()
    l_id: str | None = None
    if req_l.lower() in ("none", ""):
        l_id = None
    elif req_l.lower() != "auto":
        if req_l not in chain_info:
            raise ValueError(f"Requested light chain '{req_l}' not found. Available: {list(chain_info)}")
        l_id = req_l
    else:
        for cid, (_s, _r, ab, _lbl, _cdrs) in chain_info.items():
            if cid != h_id and ab is not None and not ab.is_heavy_chain():
                l_id = cid
                break

    # Resolve optional Target chain
    req_t = args.target_chain.strip()
    t_id: str | None = None
    if req_t and req_t.lower() not in ("none", "auto"):
        if req_t not in chain_info:
            raise ValueError(f"Requested target chain '{req_t}' not found. Available: {list(chain_info)}")
        t_id = req_t

    order: list[tuple[str, str]] = [(h_id, "H")]
    if l_id is not None and l_id != h_id:
        order.append((l_id, "L"))
    if t_id is not None and t_id not in (h_id, l_id):
        order.append((t_id, "T"))

    atom_lines: list[str] = []
    remark_lines: list[str] = []
    cdr_rows: list[dict] = []
    serial = 1
    hlt_res_idx = 0

    for orig_cid, target_cid in order:
        seq, residues, ab, labels, cdrs = chain_info[orig_cid]
        start_idx = hlt_res_idx + 1
        for local_i, res in enumerate(residues):
            hlt_res_idx += 1
            for atom in res.get_atoms():
                if atom.element == "H":
                    continue
                atom_lines.append(_format_pdb_atom(serial, atom, res, target_cid, hlt_res_idx))
                serial += 1
            if local_i in labels:
                remark_lines.append(f"REMARK PDBinfo-LABEL: {hlt_res_idx:4d} {labels[local_i]}")
        atom_lines.append(f"TER   {serial:5d}      {residues[-1].get_resname():>3s} {target_cid:1s}{hlt_res_idx:4d}")
        serial += 1
        for c in cdrs:
            cdr_rows.append({
                "source_chain": orig_cid,
                "hlt_chain": target_cid,
                "scheme": args.scheme,
                "cdr": c["cdr"],
                "sequence": c["sequence"],
                "length": c["length"],
                "hlt_start_res": (start_idx + c["start_1based"] - 1) if c["start_1based"] else "",
            })

    for p in (args.hlt_out, args.table_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    pdb_text = "\n".join([*atom_lines, *remark_lines, "END"]) + "\n"
    Path(args.hlt_out).write_text(pdb_text, encoding="utf-8")

    fieldnames = ["source_chain", "hlt_chain", "scheme", "cdr", "sequence", "length", "hlt_start_res"]
    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for r in cdr_rows:
            writer.writerow(r)

    summary = {
        "input_pdb": in_pdb.name,
        "numbering_scheme": args.scheme,
        "format": "HLT",
        "heavy_source_chain": h_id,
        "light_source_chain": l_id,
        "target_source_chain": t_id,
        "total_hlt_residues": hlt_res_idx,
        "labeled_cdr_residues": len(remark_lines),
        "cdrs": cdr_rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[antibody-hlt-prep] Wrote HLT PDB ({hlt_res_idx} residues, {len(remark_lines)} CDR labels).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
