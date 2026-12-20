#!/usr/bin/env python3
"""DSSP (mkdssp) secondary structure assignment wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

_SS_LABELS = {
    "H": "alpha_helix",
    "B": "beta_bridge",
    "E": "beta_strand",
    "G": "helix_3_10",
    "I": "pi_helix",
    "P": "kappa_helix",
    "T": "turn",
    "S": "bend",
    "C": "coil",
    " ": "coil",
}


def _ensure_cryst1(src: Path, dst: Path) -> None:
    """mkdssp 4.x requires CRYST1 (after HEADER/REMARK, before ATOM/MODEL) in PDB files."""
    text = src.read_text(encoding="utf-8", errors="replace")
    is_cif = src.suffix.lower() in {".cif", ".mmcif"} or "_atom_site." in text[:4096]
    if is_cif:
        dst.write_text(text, encoding="utf-8")
        return
    lines = text.splitlines()
    has_cryst = any(line.startswith("CRYST1") for line in lines[:50])
    if has_cryst:
        dst.write_text(text, encoding="utf-8")
        return
    dummy_cryst = "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1          "
    out_lines: list[str] = []
    inserted = False
    for line in lines:
        if not inserted and line.startswith(("ATOM  ", "HETATM", "MODEL ", "TER   ")):
            out_lines.append(dummy_cryst)
            inserted = True
        out_lines.append(line)
    if not inserted:
        out_lines.insert(0, dummy_cryst)
    dst.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def _parse_dssp(dssp_text: str, chain_filter: str) -> list[list[object]]:
    rows: list[list[object]] = []
    in_table = False
    for raw in dssp_text.splitlines():
        if raw.startswith("  #  RESIDUE"):
            in_table = True
            continue
        if not in_table or len(raw) < 115:
            continue
        aa = raw[13:14]
        if aa == "!":
            continue
        chain = raw[11:12].strip() or "_"
        if chain_filter and chain != chain_filter:
            continue
        resnum = raw[5:10].strip()
        ss_char = raw[16:17]
        ss_code = "C" if ss_char == " " else ss_char
        acc = raw[34:38].strip()
        phi = raw[103:109].strip()
        psi = raw[109:115].strip()
        rows.append(
            [
                chain,
                resnum,
                aa,
                ss_code,
                _SS_LABELS.get(ss_code, "coil"),
                acc,
                phi,
                psi,
            ]
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Assign secondary structure using mkdssp.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--chain", default="")
    args = parser.parse_args()

    src = Path(args.input)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    chain_filter = args.chain.strip()

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        ext = src.suffix if src.suffix else ".pdb"
        staged = work / f"input{ext}"
        _ensure_cryst1(src, staged)
        dssp_out = work / "output.dssp"

        cmd = ["mkdssp", "--output-format=dssp", str(staged), str(dssp_out)]
        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[dssp-secstruct] ERROR: {res.stderr.strip()}", file=sys.stderr)
            return res.returncode

        rows = _parse_dssp(dssp_out.read_text(encoding="utf-8", errors="replace"), chain_filter)

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["chain", "resnum", "aa", "ss_code", "ss_class", "acc_a2", "phi", "psi"])
        writer.writerows(rows)

    counts = Counter(str(r[3]) for r in rows)
    total = len(rows)
    fractions = {k: round(v / total, 4) for k, v in counts.items()} if total else {}
    summary = {
        "input_file": str(src),
        "chain_filter": chain_filter or "all",
        "residue_count": total,
        "ss_counts": dict(counts),
        "ss_fractions": fractions,
        "helix_pct": round(100.0 * (counts["H"] + counts["G"] + counts["I"]) / total, 2) if total else 0.0,
        "strand_pct": round(100.0 * (counts["E"] + counts["B"]) / total, 2) if total else 0.0,
        "coil_turn_pct": round(100.0 * (counts["C"] + counts["T"] + counts["S"] + counts["P"]) / total, 2) if total else 0.0,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[dssp-secstruct] Assigned secondary structure for {total} residues.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
