"""Prepare a small-molecule ligand for GROMACS using OpenBabel + ACPYPE (GAFF2/AM1-BCC)."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import tarfile
import tempfile
from pathlib import Path


def _run(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def _sanitize_resname(raw: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]", "", raw.strip().upper())
    if not cleaned:
        return "LIG"
    return (cleaned[:3]).ljust(3, "X") if len(cleaned) < 3 else cleaned[:3]


def _needs_3d_gen(pdb_path: Path) -> bool:
    coords: list[tuple[float, float, float]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append((x, y, z))
            except ValueError:
                continue
    if not coords:
        return True
    zs = [abs(c[2]) for c in coords]
    xs = {round(c[0], 3) for c in coords}
    ys = {round(c[1], 3) for c in coords}
    return max(zs) < 1e-4 or (len(xs) == 1 and len(ys) == 1)


def _infer_net_charge_from_mol2(mol2_path: Path) -> int:
    """Sum partial/formal charges in a TRIPOS MOL2 file and round to the nearest integer."""
    in_atoms = False
    total = 0.0
    count = 0
    for line in mol2_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if s.startswith("@<TRIPOS>ATOM"):
            in_atoms = True
            continue
        if s.startswith("@<TRIPOS>"):
            in_atoms = False
            continue
        if in_atoms and s:
            parts = s.split()
            if len(parts) >= 9:
                try:
                    total += float(parts[8])
                    count += 1
                except ValueError:
                    pass
    if count == 0:
        return 0
    return int(round(total))


def _first_model_pdb(input_path: Path, out_path: Path) -> None:
    """If an input PDBQT/SDF has multiple models/poses, keep only the first pose."""
    text = input_path.read_text(encoding="utf-8", errors="ignore")
    if input_path.suffix.lower() == ".pdbqt":
        kept: list[str] = []
        in_model = False
        for line in text.splitlines():
            tag = line.strip().split()[0] if line.strip() else ""
            if tag == "MODEL":
                if in_model:
                    break
                in_model = True
                continue
            if tag == "ENDMDL":
                break
            if tag in ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF"):
                continue
            kept.append(line)
        out_path.write_text("\n".join(kept) + "\n", encoding="utf-8")
    else:
        out_path.write_text(text, encoding="utf-8")


def _split_acpype_itp(itp_text: str, resname: str) -> tuple[str, str]:
    """Split [ atomtypes ] out of ACPYPE's GMX .itp so it can precede [ moleculetype ] in topol.top."""
    atomtypes_lines: list[str] = []
    mol_lines: list[str] = []
    current_section: str | None = None
    saw_section = False
    section_re = re.compile(r"^\s*\[\s*([a-zA-Z0-9_]+)\s*\]")

    for line in itp_text.splitlines():
        m = section_re.match(line)
        if m:
            saw_section = True
            current_section = m.group(1).lower()
        if not saw_section:
            # Header comments go to ligand.itp
            mol_lines.append(line)
        elif current_section == "atomtypes":
            atomtypes_lines.append(line)
        else:
            mol_lines.append(line)

    # Normalize moleculetype name and residue name inside ligand.itp
    mol_out: list[str] = []
    sec = ""
    for line in mol_lines:
        m = section_re.match(line)
        if m:
            sec = m.group(1).lower()
            mol_out.append(line)
            continue
        if sec == "moleculetype" and line.strip() and not line.lstrip().startswith(";"):
            parts = line.split()
            if len(parts) >= 2:
                line = f"{resname:<16s} {parts[1]}"
        elif sec == "atoms" and line.strip() and not line.lstrip().startswith(";"):
            # Replace residue name column (column index 3 in standard GMX [ atoms ])
            parts = line.split()
            if len(parts) >= 8:
                parts[3] = resname
                line = (
                    f"{parts[0]:>6s} {parts[1]:>8s} {parts[2]:>6s} {parts[3]:>6s} "
                    f"{parts[4]:>6s} {parts[5]:>6s} {parts[6]:>11s} {parts[7]:>11s}"
                )
                if len(parts) > 8:
                    line += " " + " ".join(parts[8:])
        mol_out.append(line)

    atomtypes_text = "\n".join(atomtypes_lines).strip()
    if atomtypes_text:
        atomtypes_text += "\n"
    mol_text = "\n".join(mol_out).rstrip() + "\n"
    return atomtypes_text, mol_text


def _normalize_gro_resname(gro_text: str, resname: str) -> tuple[str, int]:
    """Ensure every atom line in ligand.gro uses the sanitized 3-char residue name."""
    lines = gro_text.splitlines()
    if len(lines) < 3:
        raise RuntimeError("Generated ligand.gro is unexpectedly short.")
    atom_count = int(lines[1].strip())
    out = [lines[0], lines[1]]
    for idx in range(2, 2 + atom_count):
        ln = lines[idx]
        # Fixed GRO format: %5d%-5s%5s%5d%8.3f%8.3f%8.3f
        resnr = ln[:5]
        rest = ln[10:]
        out.append(f"{resnr}{resname:<5s}{rest}")
    out.extend(lines[2 + atom_count :])
    return "\n".join(out) + "\n", atom_count


def _build_default_posre(mol_itp: str) -> str:
    """Fallback heavy-atom position restraint generator if ACPYPE did not emit posre."""
    lines = ["[ position_restraints ]", "; atom  type      fx      fy      fz"]
    in_atoms = False
    for line in mol_itp.splitlines():
        s = line.strip()
        if s.startswith("[") and "atoms" in s.lower():
            in_atoms = True
            continue
        if s.startswith("["):
            in_atoms = False
            continue
        if in_atoms and s and not s.startswith(";"):
            parts = s.split()
            if len(parts) >= 5 and not parts[4].upper().startswith("H"):
                lines.append(f"{int(parts[0]):>6d}     1  1000  1000  1000")
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare ligand for GROMACS with OpenBabel + ACPYPE.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--bundle-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--charge-method", default="bcc", choices=["bcc", "gas"])
    parser.add_argument("--atom-type", default="gaff2", choices=["gaff2", "gaff"])
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--net-charge", default="auto")
    parser.add_argument("--resname", default="LIG")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    if not in_path.is_file():
        raise FileNotFoundError(f"Input ligand not found: {in_path}")

    resname = _sanitize_resname(args.resname)

    with tempfile.TemporaryDirectory(prefix="gmx_lig_") as tmp:
        work = Path(tmp)
        staged = work / f"input{in_path.suffix.lower() or '.sdf'}"
        _first_model_pdb(in_path, staged)

        raw_pdb = work / "raw_check.pdb"
        _run(["obabel", str(staged), "-O", str(raw_pdb)])
        gen3d = ["--gen3d"] if _needs_3d_gen(raw_pdb) else []

        # Protonate at target pH and emit both MOL2 (for acpype) and PDB (for 3D preview)
        mol2_path = work / f"{resname}.mol2"
        _run(["obabel", str(staged), "-O", str(mol2_path), "-p", f"{args.ph:.2f}", *gen3d])

        pdb_out_path = Path(args.pdb_out).resolve()
        pdb_out_path.parent.mkdir(parents=True, exist_ok=True)
        _run(["obabel", str(mol2_path), "-O", str(pdb_out_path)])

        if args.net_charge.strip().lower() == "auto":
            charge = _infer_net_charge_from_mol2(mol2_path)
        else:
            charge = int(args.net_charge.strip())

        acpype_cmd = [
            "acpype",
            "-i",
            str(mol2_path),
            "-b",
            resname,
            "-c",
            args.charge_method,
            "-a",
            args.atom_type,
            "-n",
            str(charge),
            "-o",
            "gmx",
        ]
        _run(acpype_cmd, cwd=work)

        acpype_dirs = list(work.glob("*.acpype"))
        if not acpype_dirs:
            raise RuntimeError("ACPYPE finished without producing a *.acpype output directory.")
        acpype_dir = acpype_dirs[0]

        itp_files = list(acpype_dir.glob("*_GMX.itp"))
        gro_files = list(acpype_dir.glob("*_GMX.gro"))
        if not itp_files or not gro_files:
            raise RuntimeError(f"Missing *_GMX.itp or *_GMX.gro inside {acpype_dir}")

        raw_itp = itp_files[0].read_text(encoding="utf-8")
        raw_gro = gro_files[0].read_text(encoding="utf-8")
        posre_candidates = list(acpype_dir.glob("*posre*.itp"))

        atomtypes_itp, ligand_itp = _split_acpype_itp(raw_itp, resname)
        ligand_gro, atom_count = _normalize_gro_resname(raw_gro, resname)
        posre_itp = (
            posre_candidates[0].read_text(encoding="utf-8")
            if posre_candidates
            else _build_default_posre(ligand_itp)
        )

        stage = work / "bundle"
        stage.mkdir()
        (stage / "ligand.itp").write_text(ligand_itp, encoding="utf-8")
        (stage / "ligand.gro").write_text(ligand_gro, encoding="utf-8")
        (stage / "posre_ligand.itp").write_text(posre_itp, encoding="utf-8")
        has_atomtypes = bool(atomtypes_itp.strip())
        if has_atomtypes:
            (stage / "ligand_atomtypes.itp").write_text(atomtypes_itp, encoding="utf-8")

        meta = {
            "residue_name": resname,
            "charge_method": args.charge_method,
            "atom_type": args.atom_type,
            "ph": args.ph,
            "net_charge": charge,
            "atom_count": atom_count,
            "has_atomtypes": has_atomtypes,
        }
        (stage / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

        bundle_out = Path(args.bundle_out).resolve()
        bundle_out.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(bundle_out, "w:gz") as tf:
            for item in sorted(stage.iterdir()):
                tf.add(item, arcname=item.name)

        summary_out = Path(args.summary_out).resolve()
        summary_out.parent.mkdir(parents=True, exist_ok=True)
        summary_out.write_text(json.dumps(meta, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
