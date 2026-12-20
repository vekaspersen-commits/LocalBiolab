"""Assemble, solvate, and ionize an enzyme (or enzyme-ligand complex) for GROMACS MD."""

from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path


def _run(
    cmd: list[str],
    cwd: Path | None = None,
    stdin_text: str | None = None,
) -> subprocess.CompletedProcess[str]:
    res = subprocess.run(cmd, cwd=cwd, input=stdin_text, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def _prepare_clean_protein_pdb(src_path: Path, dst_pdb: Path) -> None:
    from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select

    class _ProteinOnlySelect(Select):
        """Keep standard polymer residues so pdb2gmx does not choke on stray waters/heterogens."""

        def accept_residue(self, residue) -> int:
            hetflag = residue.id[0]
            return 1 if hetflag == " " else 0

    suffix = src_path.suffix.lower()
    if suffix in (".cif", ".mmcif"):
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("enzyme", str(src_path))
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(dst_pdb), _ProteinOnlySelect())
        return

    if suffix == ".pdbqt":
        cleaned = []
        for line in src_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("ATOM  "):
                cleaned.append(line[:66])
            elif line.startswith(("TER", "END")):
                cleaned.append(line)
        dst_pdb.write_text("\n".join(cleaned) + "\n", encoding="utf-8")
        return

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("enzyme", str(src_path))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(dst_pdb), _ProteinOnlySelect())


def _parse_gro_atoms(gro_path: Path) -> tuple[str, list[str], str]:
    lines = gro_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise RuntimeError(f"Invalid GRO file: {gro_path}")
    title = lines[0]
    n_atoms = int(lines[1].strip())
    atom_lines = lines[2 : 2 + n_atoms]
    box_line = lines[2 + n_atoms] if len(lines) > 2 + n_atoms else "   5.00000   5.00000   5.00000"
    return title, atom_lines, box_line


def _gro_coords(atom_lines: list[str]) -> list[tuple[float, float, float, bool]]:
    coords: list[tuple[float, float, float, bool]] = []
    for ln in atom_lines:
        atom_name = ln[10:15].strip()
        is_heavy = not atom_name.upper().startswith("H")
        x = float(ln[20:28])
        y = float(ln[28:36])
        z = float(ln[36:44])
        coords.append((x, y, z, is_heavy))
    return coords


def _shift_gro_lines(atom_lines: list[str], dx: float, dy: float, dz: float) -> list[str]:
    shifted: list[str] = []
    for ln in atom_lines:
        prefix = ln[:20]
        x = float(ln[20:28]) + dx
        y = float(ln[28:36]) + dy
        z = float(ln[36:44]) + dz
        suffix = ln[44:] if len(ln) > 44 else ""
        shifted.append(f"{prefix}{x:8.3f}{y:8.3f}{z:8.3f}{suffix}")
    return shifted


def _maybe_shift_ligand_on_clash(
    prot_lines: list[str],
    lig_lines: list[str],
    placement: str,
) -> tuple[list[str], bool]:
    if placement != "auto_shift_if_clash":
        return lig_lines, False
    p_heavy = [(x, y, z) for x, y, z, h in _gro_coords(prot_lines) if h]
    l_heavy = [(x, y, z) for x, y, z, h in _gro_coords(lig_lines) if h]
    if not p_heavy or not l_heavy:
        return lig_lines, False

    min_d2 = float("inf")
    for lx, ly, lz in l_heavy:
        for px, py, pz in p_heavy:
            d2 = (lx - px) ** 2 + (ly - py) ** 2 + (lz - pz) ** 2
            if d2 < min_d2:
                min_d2 = d2
    if math.sqrt(min_d2) >= 0.14:
        return lig_lines, False

    p_max_x = max(p[0] for p in p_heavy)
    p_cy = sum(p[1] for p in p_heavy) / len(p_heavy)
    p_cz = sum(p[2] for p in p_heavy) / len(p_heavy)
    l_min_x = min(l[0] for l in l_heavy)
    l_cy = sum(l[1] for l in l_heavy) / len(l_heavy)
    l_cz = sum(l[2] for l in l_heavy) / len(l_heavy)

    dx = (p_max_x + 0.40) - l_min_x
    dy = p_cy - l_cy
    dz = p_cz - l_cz
    return _shift_gro_lines(lig_lines, dx, dy, dz), True


def _merge_gro(prot_gro: Path, lig_gro: Path, out_gro: Path, placement: str) -> tuple[int, int, bool]:
    title, p_lines, box_line = _parse_gro_atoms(prot_gro)
    _, l_lines, _ = _parse_gro_atoms(lig_gro)
    l_lines, was_shifted = _maybe_shift_ligand_on_clash(p_lines, l_lines, placement)
    total = len(p_lines) + len(l_lines)
    merged = [title, f"{total:5d}", *p_lines, *l_lines, box_line]
    out_gro.write_text("\n".join(merged) + "\n", encoding="utf-8")
    return len(p_lines), len(l_lines), was_shifted


def _patch_topol_for_ligand(topol_path: Path, resname: str, has_atomtypes: bool) -> None:
    lines = topol_path.read_text(encoding="utf-8").splitlines()
    out: list[str] = []
    inserted_atomtypes = not has_atomtypes
    inserted_ligand_itp = False
    in_molecules = False

    for line in lines:
        stripped = line.strip()
        if not inserted_ligand_itp and (
            "water topology" in stripped.lower()
            or (stripped.startswith("#include") and any(w in stripped.lower() for w in ("tip3p", "spce", "tip4p", "spc.itp")))
        ):
            out.append("; Include ligand topology")
            out.append('#include "ligand.itp"')
            out.append("#ifdef POSRES")
            out.append('#include "posre_ligand.itp"')
            out.append("#endif")
            out.append("")
            inserted_ligand_itp = True

        out.append(line)

        if not inserted_atomtypes and stripped.startswith("#include") and "forcefield.itp" in stripped:
            out.append("")
            out.append("; Include ligand atomtypes")
            out.append('#include "ligand_atomtypes.itp"')
            inserted_atomtypes = True

        if stripped.startswith("[") and "molecules" in stripped.lower():
            in_molecules = True

    if not inserted_ligand_itp:
        raise RuntimeError("Could not locate water topology include in topol.top to insert ligand.itp.")
    if not in_molecules:
        raise RuntimeError("Could not locate [ molecules ] section in topol.top.")

    out.append(f"{resname:<16s} 1")
    topol_path.write_text("\n".join(out) + "\n", encoding="utf-8")


def _parse_ndx_groups(ndx_path: Path) -> list[str]:
    groups: list[str] = []
    for line in ndx_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        m = re.match(r"^\s*\[\s*(.+?)\s*\]\s*$", line)
        if m:
            groups.append(m.group(1))
    return groups


def _count_sol_and_ions(topol_path: Path) -> tuple[int, int, int]:
    text = topol_path.read_text(encoding="utf-8")
    in_mol = False
    sol = 0
    na = 0
    cl = 0
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("["):
            in_mol = "molecules" in s.lower()
            continue
        if in_mol and s and not s.startswith(";"):
            parts = s.split()
            if len(parts) >= 2:
                name, count = parts[0].upper(), int(parts[1])
                if name == "SOL":
                    sol += count
                elif name == "NA":
                    na += count
                elif name == "CL":
                    cl += count
    return sol, na, cl


def main() -> None:
    parser = argparse.ArgumentParser(description="Build solvated/ionized GROMACS system.")
    parser.add_argument("--enzyme", required=True)
    parser.add_argument("--ligand-bundle", default="")
    parser.add_argument("--bundle-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--forcefield", default="amber99sb-ildn")
    parser.add_argument("--water-model", default="tip3p")
    parser.add_argument("--box-type", default="dodecahedron")
    parser.add_argument("--box-distance", type=float, default=1.0)
    parser.add_argument("--salt-conc", type=float, default=0.15)
    parser.add_argument("--ignore-hydrogens", default="true")
    parser.add_argument("--ligand-placement", default="preserve_coords")
    args = parser.parse_args()

    enzyme_path = Path(args.enzyme).resolve()
    if not enzyme_path.is_file():
        raise FileNotFoundError(f"Enzyme structure not found: {enzyme_path}")

    lig_bundle_str = args.ligand_bundle.strip()
    lig_bundle_path = Path(lig_bundle_str).resolve() if lig_bundle_str else None
    has_ligand = bool(lig_bundle_path and lig_bundle_path.is_file())
    ignh = str(args.ignore_hydrogens).strip().lower() in ("1", "true", "yes")

    with tempfile.TemporaryDirectory(prefix="gmx_sys_") as tmp:
        work = Path(tmp)
        clean_pdb = work / "clean_enzyme.pdb"
        _prepare_clean_protein_pdb(enzyme_path, clean_pdb)

        pdb2gmx_cmd = [
            "gmx",
            "pdb2gmx",
            "-f",
            str(clean_pdb),
            "-o",
            "protein.gro",
            "-p",
            "topol.top",
            "-i",
            "posre.itp",
            "-ff",
            args.forcefield,
            "-water",
            args.water_model,
        ]
        if ignh:
            pdb2gmx_cmd.append("-ignh")
        _run(pdb2gmx_cmd, cwd=work)

        lig_meta: dict = {}
        resname = ""
        ligand_shifted = False
        protein_atoms = len(_parse_gro_atoms(work / "protein.gro")[1])
        ligand_atoms = 0

        if has_ligand and lig_bundle_path is not None:
            lig_dir = work / "lig_extract"
            lig_dir.mkdir()
            with tarfile.open(lig_bundle_path, "r:gz") as tf:
                tf.extractall(lig_dir)
            lig_meta = json.loads((lig_dir / "metadata.json").read_text(encoding="utf-8"))
            resname = str(lig_meta["residue_name"])
            for fname in ("ligand.itp", "posre_ligand.itp", "ligand_atomtypes.itp"):
                src = lig_dir / fname
                if src.is_file():
                    shutil.copy2(src, work / fname)
            protein_atoms, ligand_atoms, ligand_shifted = _merge_gro(
                work / "protein.gro",
                lig_dir / "ligand.gro",
                work / "complex.gro",
                args.ligand_placement,
            )
            _patch_topol_for_ligand(
                work / "topol.top",
                resname,
                bool(lig_meta.get("has_atomtypes", False)),
            )
            solute_gro = "complex.gro"
        else:
            solute_gro = "protein.gro"

        _run(
            [
                "gmx",
                "editconf",
                "-f",
                solute_gro,
                "-o",
                "boxed.gro",
                "-c",
                "-d",
                f"{args.box_distance:.2f}",
                "-bt",
                args.box_type,
            ],
            cwd=work,
        )

        _run(
            [
                "gmx",
                "solvate",
                "-cp",
                "boxed.gro",
                "-cs",
                "spc216.gro",
                "-o",
                "solvated.gro",
                "-p",
                "topol.top",
            ],
            cwd=work,
        )

        # Write minimal ions.mdp and run grompp + genion to neutralize & add salt
        (work / "ions.mdp").write_text(
            "integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 500\n"
            "nstlist = 1\ncutoff-scheme = Verlet\nns_type = grid\n"
            "coulombtype = cutoff\nrcoulomb = 1.0\nrvdw = 1.0\npbc = xyz\n",
            encoding="utf-8",
        )
        _run(
            [
                "gmx",
                "grompp",
                "-f",
                "ions.mdp",
                "-c",
                "solvated.gro",
                "-p",
                "topol.top",
                "-o",
                "ions.tpr",
                "-maxwarn",
                "2",
            ],
            cwd=work,
        )
        _run(
            [
                "gmx",
                "genion",
                "-s",
                "ions.tpr",
                "-o",
                "solv_ions.gro",
                "-p",
                "topol.top",
                "-pname",
                "NA",
                "-nname",
                "CL",
                "-neutral",
                "-conc",
                f"{args.salt_conc:.4f}",
            ],
            cwd=work,
            stdin_text="SOL\n",
        )

        # Build index.ndx cleanly and verify temperature-coupling group names
        _run(["gmx", "make_ndx", "-f", "solv_ions.gro", "-o", "index.ndx"], cwd=work, stdin_text="q\n")
        base_groups = _parse_ndx_groups(work / "index.ndx")

        if has_ligand:
            if resname not in base_groups:
                raise RuntimeError(
                    f"Ligand residue '{resname}' was not found in index.ndx groups: {base_groups}"
                )
            lig_idx = base_groups.index(resname)
            prot_idx = base_groups.index("Protein")
            new_idx = len(base_groups)
            _run(
                ["gmx", "make_ndx", "-f", "solv_ions.gro", "-n", "index.ndx", "-o", "index.ndx"],
                cwd=work,
                stdin_text=f"{prot_idx} | {lig_idx}\nname {new_idx} Protein_LIG\nq\n",
            )
            groups = _parse_ndx_groups(work / "index.ndx")
            protein_group = "Protein_LIG"
        else:
            groups = base_groups
            protein_group = "Protein"

        solvent_group = "Water_and_ions" if "Water_and_ions" in groups else "Water"

        # Export solute-only PDB for fast, uncluttered 3D preview in LocalBiolab
        pdb_out = Path(args.pdb_out).resolve()
        pdb_out.parent.mkdir(parents=True, exist_ok=True)
        _run(
            ["gmx", "editconf", "-f", "solv_ions.gro", "-n", "index.ndx", "-o", str(pdb_out)],
            cwd=work,
            stdin_text=f"{protein_group}\n",
        )

        sol_count, na_count, cl_count = _count_sol_and_ions(work / "topol.top")
        total_atoms = len(_parse_gro_atoms(work / "solv_ions.gro")[1])

        sys_meta = {
            "forcefield": args.forcefield,
            "water_model": args.water_model,
            "box_type": args.box_type,
            "box_distance_nm": args.box_distance,
            "salt_conc_m": args.salt_conc,
            "has_ligand": has_ligand,
            "ligand_residue_name": resname or None,
            "ligand_shifted_for_clash": ligand_shifted,
            "protein_atoms": protein_atoms,
            "ligand_atoms": ligand_atoms,
            "water_molecules": sol_count,
            "na_ions": na_count,
            "cl_ions": cl_count,
            "total_atoms": total_atoms,
            "protein_group": protein_group,
            "solvent_group": solvent_group,
            "index_groups": groups,
        }
        (work / "metadata.json").write_text(json.dumps(sys_meta, indent=2), encoding="utf-8")

        stage = work / "bundle"
        stage.mkdir()
        keep_files = ["solv_ions.gro", "topol.top", "index.ndx", "metadata.json"]
        for fname in keep_files:
            shutil.copy2(work / fname, stage / fname)
        for itp in work.glob("*.itp"):
            shutil.copy2(itp, stage / itp.name)

        bundle_out = Path(args.bundle_out).resolve()
        bundle_out.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(bundle_out, "w:gz") as tf:
            for item in sorted(stage.iterdir()):
                tf.add(item, arcname=item.name)

        summary_out = Path(args.summary_out).resolve()
        summary_out.parent.mkdir(parents=True, exist_ok=True)
        summary_out.write_text(json.dumps(sys_meta, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
