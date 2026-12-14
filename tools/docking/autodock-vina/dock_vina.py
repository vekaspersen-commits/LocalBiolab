"""Multi-threaded CPU docking wrapper using AutoDock Vina 1.2 Python bindings."""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

_TORSION_PREFIXES = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")


def _parse_fld_box(fld_path: Path) -> tuple[list[float], list[float]] | None:
    """Extract box center [cx, cy, cz] and sizes [sx, sy, sz] (Angstroms) from AutoGrid .maps.fld."""
    if not fld_path.is_file():
        return None
    spacing = None
    nelements = None
    center = None
    for line in fld_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if s.startswith("#SPACING"):
            spacing = float(s.split()[1])
        elif s.startswith("#NELEMENTS"):
            parts = s.split()[1:4]
            nelements = [int(p) for p in parts]
        elif s.startswith("#CENTER"):
            parts = s.split()[1:4]
            center = [float(p) for p in parts]
    if spacing is not None and nelements is not None and center is not None and len(nelements) == 3 and len(center) == 3:
        size = [round(max(8.0, n * spacing), 3) for n in nelements]
        return center, size
    return None


def _receptor_bounding_box(receptor_pdbqt: Path, padding: float = 6.0) -> tuple[list[float], list[float]]:
    xs, ys, zs = [], [], []
    for line in receptor_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            try:
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
            except ValueError:
                continue
    if not xs:
        return [0.0, 0.0, 0.0], [24.0, 24.0, 24.0]
    cx = (min(xs) + max(xs)) / 2.0
    cy = (min(ys) + max(ys)) / 2.0
    cz = (min(zs) + max(zs)) / 2.0
    sx = max(12.0, (max(xs) - min(xs)) + 2 * padding)
    sy = max(12.0, (max(ys) - min(ys)) + 2 * padding)
    sz = max(12.0, (max(zs) - min(zs)) + 2 * padding)
    return [round(cx, 3), round(cy, 3), round(cz, 3)], [round(sx, 3), round(sy, 3), round(sz, 3)]


def _pdbqt_lines_to_pdb(lines: list[str], force_hetatm: bool = False) -> list[str]:
    out: list[str] = []
    for line in lines:
        s = line.lstrip()
        if s.startswith(_TORSION_PREFIXES) or s.startswith(("MODEL", "ENDMDL")):
            continue
        if line.startswith(("ATOM  ", "HETATM")):
            padded = line.ljust(80)
            rec = "HETATM" if force_hetatm else line[:6]
            ad_type = padded[76:80].strip()
            elem = "".join(c for c in ad_type if c.isalpha()).upper()[:2] or "C"
            if elem in ("A", "NA", "NS", "OA", "OS", "SA", "HD", "HS"):
                elem = {"A": "C", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "SA": "S", "HD": "H", "HS": "H"}[elem]
            out.append(f"{rec}{padded[6:54]}  1.00  0.00          {elem:>2s}")
    return out


def _first_model_lines(pdbqt_text: str) -> list[str]:
    lines: list[str] = []
    in_first = False
    saw_model = False
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL"):
            if saw_model:
                break
            saw_model = True
            in_first = True
            continue
        if line.startswith("ENDMDL"):
            break
        if not saw_model or in_first:
            lines.append(line)
    return lines


def _extract_pocket_residues(receptor_pdbqt: Path, top_lig_lines: list[str], cutoff: float = 4.5) -> list[dict]:
    lig_coords: list[tuple[float, float, float]] = []
    for ln in top_lig_lines:
        if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 54:
            atom = ln[12:16].strip()
            if atom.upper().startswith("H"):
                continue
            try:
                lig_coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            except ValueError:
                continue

    hits: dict[tuple[str, str, str], float] = {}
    for ln in receptor_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("ATOM  ") and len(ln) >= 54:
            atom = ln[12:16].strip()
            if atom.upper().startswith("H"):
                continue
            chain = ln[21].strip() or "A"
            resname = ln[17:20].strip()
            resnum = ln[22:26].strip()
            try:
                rx, ry, rz = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            except ValueError:
                continue
            min_d = min(
                (math.sqrt((rx - lx) ** 2 + (ry - ly) ** 2 + (rz - lz) ** 2) for lx, ly, lz in lig_coords),
                default=999.0,
            )
            if min_d <= cutoff:
                key = (chain, resnum, resname)
                if key not in hits or min_d < hits[key]:
                    hits[key] = min_d

    return [
        {"chain": c, "resnum": n, "resname": rn, "residue_id": f"{c}{n}", "min_dist_a": round(d, 3)}
        for (c, n, rn), d in sorted(hits.items(), key=lambda item: item[1])
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description="Run AutoDock Vina CPU docking.")
    parser.add_argument("--receptor", required=True)
    parser.add_argument("--ligand", required=True)
    parser.add_argument("--grid-fld", default="")
    parser.add_argument("--scores-out", required=True)
    parser.add_argument("--pose-out", required=True)
    parser.add_argument("--best-ligand-out", required=True)
    parser.add_argument("--pocket-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--num-modes", type=int, default=9)
    parser.add_argument("--auto-box", default="true")
    parser.add_argument("--center-x", type=float, default=0.0)
    parser.add_argument("--center-y", type=float, default=0.0)
    parser.add_argument("--center-z", type=float, default=0.0)
    parser.add_argument("--box-size", type=float, default=24.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    from vina import Vina

    rec_path = Path(args.receptor).resolve()
    lig_path = Path(args.ligand).resolve()
    if not rec_path.is_file():
        raise FileNotFoundError(f"Receptor PDBQT not found: {rec_path}")
    if not lig_path.is_file():
        raise FileNotFoundError(f"Ligand PDBQT not found: {lig_path}")

    fld_str = args.grid_fld.strip()
    box = _parse_fld_box(Path(fld_str).resolve()) if fld_str else None
    if box is not None:
        center, box_size = box
        box_source = "grid_fld"
    elif str(args.auto_box).strip().lower() in ("1", "true", "yes"):
        center, box_size = _receptor_bounding_box(rec_path)
        box_source = "auto_whole_receptor"
    else:
        center = [args.center_x, args.center_y, args.center_z]
        box_size = [args.box_size, args.box_size, args.box_size]
        box_source = "manual"

    v = Vina(sf_name="vina", cpu=max(1, args.threads), seed=args.seed, verbosity=0)
    v.set_receptor(str(rec_path))
    v.set_ligand_from_file(str(lig_path))
    v.compute_vina_maps(center=center, box_size=box_size)
    v.dock(exhaustiveness=max(1, args.exhaustiveness), n_poses=max(1, args.num_modes))

    energies = v.energies(n_poses=max(1, args.num_modes))
    poses_pdbqt = v.poses(n_poses=max(1, args.num_modes))

    for out_str in (args.scores_out, args.pose_out, args.best_ligand_out, args.pocket_out, args.summary_out):
        Path(out_str).resolve().parent.mkdir(parents=True, exist_ok=True)

    Path(args.best_ligand_out).write_text(poses_pdbqt, encoding="utf-8")

    score_lines = ["pose_rank\taffinity_kcal_mol\trmsd_lb\trmsd_ub"]
    for idx, row in enumerate(energies, start=1):
        score_lines.append(f"{idx}\t{row[0]:.3f}\t{row[1]:.3f}\t{row[2]:.3f}")
    Path(args.scores_out).write_text("\n".join(score_lines) + "\n", encoding="utf-8")

    top_lig_lines = _first_model_lines(poses_pdbqt)
    rec_pdb_lines = _pdbqt_lines_to_pdb(rec_path.read_text(encoding="utf-8", errors="ignore").splitlines(), force_hetatm=False)
    lig_pdb_lines = _pdbqt_lines_to_pdb(top_lig_lines, force_hetatm=True)
    Path(args.pose_out).write_text("\n".join([*rec_pdb_lines, "TER", *lig_pdb_lines, "END"]) + "\n", encoding="utf-8")

    pocket_rows = _extract_pocket_residues(rec_path, top_lig_lines)
    pocket_tsv = ["residue_id\tchain\tresnum\tresname\tmin_dist_a"]
    for r in pocket_rows:
        pocket_tsv.append(f"{r['residue_id']}\t{r['chain']}\t{r['resnum']}\t{r['resname']}\t{r['min_dist_a']}")
    Path(args.pocket_out).write_text("\n".join(pocket_tsv) + "\n", encoding="utf-8")

    best_affinity = float(energies[0][0]) if len(energies) > 0 else None
    summary = {
        "engine": "AutoDock Vina (CPU)",
        "threads": args.threads,
        "box_source": box_source,
        "box_center_a": center,
        "box_size_a": box_size,
        "num_poses": int(len(energies)),
        "best_affinity_kcal_mol": best_affinity,
        "pocket_residue_count": len(pocket_rows),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
