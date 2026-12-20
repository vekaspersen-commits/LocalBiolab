#!/usr/bin/env python3
"""US-align universal 3D structural superposition wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def _tokenize_cif_line(line: str) -> list[str]:
    """Tokenize one mmCIF data line without breaking on internal apostrophes (e.g. C1', O5')."""
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        ch = line[i]
        if ch in ("'", '"'):
            quote = ch
            i += 1
            start = i
            while i < n:
                if line[i] == quote and (i + 1 == n or line[i + 1].isspace()):
                    break
                i += 1
            tokens.append(line[start:i])
            if i < n and line[i] == quote:
                i += 1
        else:
            start = i
            while i < n and not line[i].isspace():
                i += 1
            tokens.append(line[start:i])
    return tokens

_RE_LEN1 = re.compile(r"Length of Structure_1:\s*(\d+)")
_RE_LEN2 = re.compile(r"Length of Structure_2:\s*(\d+)")
_RE_ALIGN = re.compile(
    r"Aligned length=\s*(\d+),\s*RMSD=\s*([0-9.]+),\s*Seq_ID=n_identical/n_aligned=\s*([0-9.]+)"
)
_RE_TM1 = re.compile(r"TM-score=\s*([0-9.]+)\s*\(normalized by length of Structure_1")
_RE_TM2 = re.compile(r"TM-score=\s*([0-9.]+)\s*\(normalized by length of Structure_2")


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _cif_to_pdb(src: Path, dst: Path) -> None:
    """Convert mmCIF _atom_site coordinates emitted by USalign into PDB format."""
    lines = src.read_text(encoding="utf-8", errors="replace").splitlines()
    col_names: list[str] = []
    pdb_lines: list[str] = []
    in_loop = False
    reading_cols = False
    serial = 1

    for raw in lines:
        s = raw.strip()
        if not s or s.startswith("#"):
            if in_loop and not reading_cols and col_names:
                break
            continue
        if s == "loop_":
            in_loop = True
            reading_cols = True
            col_names = []
            continue
        if in_loop and s.startswith("_atom_site."):
            col_names.append(s.split(".", 1)[1])
            continue
        if in_loop and col_names:
            reading_cols = False
            if s.startswith("_") or s == "loop_":
                break
            parts = _tokenize_cif_line(s)
            if len(parts) < len(col_names):
                continue
            row = dict(zip(col_names, parts))
            rec = row.get("group_PDB", "ATOM")
            if rec not in ("ATOM", "HETATM"):
                continue
            atom_name = row.get("label_atom_id", row.get("auth_atom_id", "CA"))
            res_name = row.get("label_comp_id", row.get("auth_comp_id", "UNK"))[:3]
            chain = (row.get("auth_asym_id") or row.get("label_asym_id") or "A")[:1]
            res_seq = row.get("auth_seq_id") or row.get("label_seq_id") or "1"
            try:
                res_num = int(res_seq)
            except ValueError:
                res_num = 1
            x = float(row.get("Cartn_x", "0"))
            y = float(row.get("Cartn_y", "0"))
            z = float(row.get("Cartn_z", "0"))
            occ = float(row.get("occupancy", "1.0")) if row.get("occupancy", ".") not in (".", "?") else 1.0
            bfac = float(row.get("B_iso_or_equiv", "0.0")) if row.get("B_iso_or_equiv", ".") not in (".", "?") else 0.0
            elem = (row.get("type_symbol") or atom_name[:1]).rjust(2)[:2]
            aname_fmt = f" {atom_name:<3}" if len(atom_name) < 4 else atom_name[:4]
            pdb_lines.append(
                f"{rec:<6}{serial % 100000:5d} {aname_fmt:4s} {res_name:>3} {chain:1s}{res_num:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem:>2}"
            )
            serial += 1

    if not pdb_lines:
        raise ValueError(f"Could not extract any _atom_site coordinates from {src}.")
    pdb_lines.append("END")
    dst.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")


def _parse_usalign_stdout(text: str) -> tuple[dict[str, object], str, str]:
    len1 = int(m.group(1)) if (m := _RE_LEN1.search(text)) else 0
    len2 = int(m.group(1)) if (m := _RE_LEN2.search(text)) else 0
    aligned_len = 0
    rmsd = 0.0
    seq_id = 0.0
    if m := _RE_ALIGN.search(text):
        aligned_len = int(m.group(1))
        rmsd = float(m.group(2))
        seq_id = float(m.group(3))
    tm1 = float(m.group(1)) if (m := _RE_TM1.search(text)) else 0.0
    tm2 = float(m.group(1)) if (m := _RE_TM2.search(text)) else 0.0

    lines = text.splitlines()
    seq1 = ""
    seq2 = ""
    for idx, line in enumerate(lines):
        if line.startswith('(":")') and "denotes residue pairs" in line and idx + 3 < len(lines):
            seq1 = lines[idx + 1].strip()
            seq2 = lines[idx + 3].strip()
            break

    metrics: dict[str, object] = {
        "length_mobile": len1,
        "length_reference": len2,
        "aligned_length": aligned_len,
        "rmsd_a": rmsd,
        "seq_identity": seq_id,
        "tm_score_mobile": tm1,
        "tm_score_reference": tm2,
    }
    return metrics, seq1, seq2


def main() -> int:
    parser = argparse.ArgumentParser(description="Align two 3D structures using USalign.")
    parser.add_argument("--mobile", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--mol-type", default="auto")
    parser.add_argument("--multimer-mode", default="monomer")
    parser.add_argument("--fast", default="false")
    args = parser.parse_args()

    mob = Path(args.mobile)
    ref = Path(args.reference)
    pdb_out = Path(args.pdb_out)
    fasta_out = Path(args.fasta_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    for p in (pdb_out, fasta_out, table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        out_prefix = work / "sup"
        cmd = ["USalign", str(mob), str(ref), "-o", str(out_prefix)]
        if args.mol_type in ("prot", "RNA"):
            cmd.extend(["-mol", args.mol_type])
        if args.multimer_mode == "multimer":
            cmd.extend(["-mm", "1"])
        if _parse_bool(args.fast):
            cmd.append("-fast")

        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[usalign-align] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
            return res.returncode

        sup_pdb_candidates = [
            work / "sup.pdb",
            work / "sup_all.pdb",
            work / "sup_atm.pdb",
        ]
        sup_cif_candidates = [
            work / "sup.cif",
            work / "sup_all.cif",
            work / "sup_atm.cif",
        ]
        sup_pdb = next((c for c in sup_pdb_candidates if c.is_file() and c.stat().st_size > 0), None)
        sup_cif = next((c for c in sup_cif_candidates if c.is_file() and c.stat().st_size > 0), None)
        if sup_pdb is not None:
            pdb_out.write_bytes(sup_pdb.read_bytes())
        elif sup_cif is not None:
            _cif_to_pdb(sup_cif, pdb_out)
        elif (work / "sup").is_file() and (work / "sup").stat().st_size > 0:
            pdb_out.write_bytes((work / "sup").read_bytes())
        else:
            print("[usalign-align] ERROR: USalign did not produce a superposed structure output.", file=sys.stderr)
            return 1

    metrics, seq1, seq2 = _parse_usalign_stdout(res.stdout)
    fasta_out.write_text(
        f">{mob.stem}_mobile\n{seq1 or '-'}\n>{ref.stem}_reference\n{seq2 or '-'}\n",
        encoding="utf-8",
    )

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(list(metrics.keys()))
        writer.writerow(list(metrics.values()))

    summary = {
        "mobile_structure": str(mob),
        "reference_structure": str(ref),
        "mol_type": args.mol_type,
        "multimer_mode": args.multimer_mode,
        "fast_mode": _parse_bool(args.fast),
        **metrics,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"[usalign-align] TM-score(ref)={metrics['tm_score_reference']} | "
        f"RMSD={metrics['rmsd_a']} A | Aligned={metrics['aligned_length']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
