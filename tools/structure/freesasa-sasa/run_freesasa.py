#!/usr/bin/env python3
"""FreeSASA solvent-accessible surface area wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import math
import tempfile
from pathlib import Path
from typing import Any

import freesasa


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


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _cif_to_pdb(src: Path, dst: Path) -> None:
    """Minimal pure-Python mmCIF _atom_site to PDB converter for FreeSASA."""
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
        raise ValueError(f"Could not extract any _atom_site coordinates from mmCIF file {src}.")
    pdb_lines.append("END")
    dst.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")


def _fmt_num(val: float | None) -> str:
    if val is None or not math.isfinite(float(val)):
        return "NA"
    return f"{float(val):.2f}"


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute SASA using FreeSASA.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--algorithm", default="LeeRichards")
    parser.add_argument("--probe-radius", type=float, default=1.4)
    parser.add_argument("--n-slices", type=int, default=20)
    parser.add_argument("--include-hetatm", default="false")
    args = parser.parse_args()

    src = Path(args.input)
    table_out = Path(args.table_out)
    pdb_out = Path(args.pdb_out)
    summary_out = Path(args.summary_out)
    for p in (table_out, pdb_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        is_cif = src.suffix.lower() in {".cif", ".mmcif"} or "_atom_site." in src.read_text(
            encoding="utf-8", errors="replace"
        )[:4096]
        pdb_in = work / "input.pdb"
        if is_cif:
            _cif_to_pdb(src, pdb_in)
        else:
            pdb_in.write_bytes(src.read_bytes())

        freesasa.setVerbosity(freesasa.silent)
        options = {
            "hetatm": _parse_bool(args.include_hetatm),
            "hydrogen": False,
            "join-models": False,
            "skip-unknown": True,
            "halt-at-unknown": False,
        }
        structure = freesasa.Structure(str(pdb_in), options=options)

        fs_params = freesasa.Parameters()
        fs_params.setProbeRadius(float(args.probe_radius))
        if args.algorithm == "ShrakeRupley":
            fs_params.setAlgorithm(freesasa.ShrakeRupley)
            fs_params.setNPoints(max(5, int(args.n_slices)))
        else:
            fs_params.setAlgorithm(freesasa.LeeRichards)
            fs_params.setNSlices(max(5, int(args.n_slices)))

        result = freesasa.calc(structure, fs_params)
        result.write_pdb(str(pdb_out))
        classes = freesasa.classifyResults(result, structure)

        rows: list[list[object]] = []
        residue_areas = result.residueAreas()
        for chain_id, residues in residue_areas.items():
            for res_num, area in residues.items():
                has_rel = getattr(area, "hasRelativeAreas", False)
                rows.append(
                    [
                        chain_id,
                        res_num,
                        area.residueType,
                        _fmt_num(area.total),
                        _fmt_num(area.relativeTotal * 100.0) if has_rel else "NA",
                        _fmt_num(area.sideChain),
                        _fmt_num(area.relativeSideChain * 100.0) if has_rel else "NA",
                        _fmt_num(area.mainChain),
                        _fmt_num(area.relativeMainChain * 100.0) if has_rel else "NA",
                        _fmt_num(area.apolar),
                        _fmt_num(area.relativeApolar * 100.0) if has_rel else "NA",
                        _fmt_num(area.polar),
                        _fmt_num(area.relativePolar * 100.0) if has_rel else "NA",
                    ]
                )

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            [
                "chain",
                "resnum",
                "resname",
                "total_sasa_a2",
                "rel_total_pct",
                "sidechain_sasa_a2",
                "rel_sidechain_pct",
                "mainchain_sasa_a2",
                "rel_mainchain_pct",
                "apolar_sasa_a2",
                "rel_apolar_pct",
                "polar_sasa_a2",
                "rel_polar_pct",
            ]
        )
        writer.writerows(rows)

    totals: dict[str, Any] = {"total": round(float(result.totalArea()), 3)}
    for key, val in classes.items():
        totals[str(key).lower()] = round(float(val), 3)

    summary = {
        "input_file": str(src),
        "algorithm": args.algorithm,
        "probe_radius_a": args.probe_radius,
        "n_slices_or_points": args.n_slices,
        "include_hetatm": _parse_bool(args.include_hetatm),
        "residue_count": len(rows),
        "total_area": totals,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[freesasa-sasa] Computed SASA for {len(rows)} residues (total={totals['total']} A^2).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
