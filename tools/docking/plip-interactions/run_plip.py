#!/usr/bin/env python3
"""PLIP non-covalent protein-ligand interaction profiler wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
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


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _cif_to_pdb(src: Path, dst: Path) -> None:
    """Convert mmCIF _atom_site records (preserving ATOM and HETATM) to PDB for PLIP."""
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


def _txt(elem: ET.Element, tag: str) -> str:
    child = elem.find(tag)
    return child.text.strip() if child is not None and child.text else ""


def _parse_plip_xml(xml_path: Path) -> tuple[list[list[str]], list[dict[str, object]]]:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    rows: list[list[str]] = []
    sites: list[dict[str, object]] = []

    for bs in root.findall(".//bindingsite"):
        ident = bs.find("identifiers")
        hetid = _txt(ident, "hetid") if ident is not None else ""
        lig_chain = _txt(ident, "chain") if ident is not None else ""
        lig_pos = _txt(ident, "position") if ident is not None else ""
        lig_label = f"{hetid}:{lig_chain}:{lig_pos}".strip(":")

        site_counts: Counter[str] = Counter()
        interactions = bs.find("interactions")
        if interactions is not None:
            for group in list(interactions):
                group_name = group.tag
                for item in list(group):
                    resnr = _txt(item, "resnr")
                    restype = _txt(item, "restype")
                    reschain = _txt(item, "reschain")
                    dist = (
                        _txt(item, "dist")
                        or _txt(item, "dist_h-a")
                        or _txt(item, "dist_d-a")
                        or _txt(item, "centdist")
                    )
                    angle = _txt(item, "don_angle") or _txt(item, "angle")
                    prot_is_donor = _txt(item, "protisdon")
                    sidechain = _txt(item, "sidechain")
                    rows.append(
                        [
                            lig_label,
                            group_name,
                            reschain,
                            resnr,
                            restype,
                            dist,
                            angle,
                            prot_is_donor,
                            sidechain,
                        ]
                    )
                    site_counts[group_name] += 1

        sites.append(
            {
                "ligand": lig_label,
                "interaction_counts": dict(site_counts),
                "total_interactions": sum(site_counts.values()),
            }
        )
    return rows, sites


def main() -> int:
    parser = argparse.ArgumentParser(description="Run PLIP interaction profiling on a complex PDB.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--keep-mod", default="false")
    parser.add_argument("--dnareceptor", default="false")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    src = Path(args.input)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        head = src.read_text(encoding="utf-8", errors="replace")[:4096]
        is_cif = src.suffix.lower() in {".cif", ".mmcif"} or "_atom_site." in head
        staged = work / "complex.pdb"
        if is_cif:
            _cif_to_pdb(src, staged)
        else:
            shutil.copy2(src, staged)

        cmd = [
            "plip",
            "-f",
            str(staged),
            "-o",
            str(work),
            "-x",
            "--maxthreads",
            str(max(1, args.threads)),
        ]
        if _parse_bool(args.keep_mod):
            cmd.append("--keepmod")
        if _parse_bool(args.dnareceptor):
            cmd.append("--dnareceptor")

        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[plip-interactions] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
            return res.returncode

        xml_files = sorted(work.glob("*.xml"))
        if not xml_files:
            print("[plip-interactions] ERROR: PLIP did not produce an XML report.", file=sys.stderr)
            return 1

        rows, sites = _parse_plip_xml(xml_files[0])

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            [
                "ligand",
                "interaction_type",
                "protein_chain",
                "resnum",
                "resname",
                "distance_a",
                "angle_deg",
                "protein_is_donor",
                "sidechain",
            ]
        )
        writer.writerows(rows)

    type_totals = Counter(r[1] for r in rows)
    summary = {
        "input_file": str(src),
        "binding_sites_found": len(sites),
        "total_interactions": len(rows),
        "interactions_by_type": dict(type_totals),
        "binding_sites": sites,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[plip-interactions] Found {len(rows)} interactions across {len(sites)} binding site(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
