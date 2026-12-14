"""Receptor/ligand PDBQT preparation and AutoGrid4 affinity map generation."""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import subprocess
from pathlib import Path

_WATER_RESNAMES = frozenset({"HOH", "DOD", "WAT", "H2O"})
_VALID_AD_TYPES = frozenset(
    {
        "H", "HD", "HS", "C", "A", "N", "NA", "NS", "OA", "OS",
        "F", "Mg", "MG", "P", "SA", "S", "Cl", "CL", "Ca", "CA",
        "Mn", "MN", "Fe", "FE", "Zn", "ZN", "Br", "BR", "I", "Si", "B",
    }
)
_AD_TYPE_REMAP = {
    "O": "OA",
    "SE": "SA",
    "Se": "SA",
    "CU": "Zn",
    "Cu": "Zn",
    "NA+": "Ca",
    "Na": "Ca",
    "K": "Ca",
}
_FORBIDDEN_SMI_CHARS = frozenset(";|&$`><\n\r")


def _clean_smiles(raw: str) -> str:
    stripped = raw.strip()
    if not stripped:
        raise RuntimeError("Provide either a Ligand structure input or a non-empty Ligand SMILES string.")
    first_line = next((ln.strip() for ln in stripped.splitlines() if ln.strip()), "")
    token = first_line.split()[0] if first_line else ""
    if not token or not token.isascii() or any(ch in _FORBIDDEN_SMI_CHARS for ch in token):
        raise RuntimeError(f"Invalid Ligand SMILES notation: {raw!r}")
    return token


def _sanitize_pdbqt_atom_types(pdbqt_path: Path) -> str:
    """Normalize non-AutoGrid4 atom types (e.g. Se in MSE or bare O) so autogrid4 never aborts."""
    raw_lines = pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines()
    fixed: list[str] = []
    changed = False
    for line in raw_lines:
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            parts = line.split()
            atype = parts[-1] if parts else ""
            if atype not in _VALID_AD_TYPES:
                replacement = _AD_TYPE_REMAP.get(atype) or _AD_TYPE_REMAP.get(atype.upper(), "C")
                idx = line.rfind(atype)
                if idx >= 54:
                    line = f"{line[:idx]}{replacement:>2s}"
                    changed = True
        fixed.append(line)
    out_text = "\n".join(fixed) + "\n"
    if changed:
        pdbqt_path.write_text(out_text, encoding="utf-8")
    return out_text


def _tokenize_cif(line: str) -> list[str]:
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            s = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1].isspace())):
                i += 1
            tokens.append(line[s:i])
            if i < n and line[i] == q:
                i += 1
        else:
            s = i
            while i < n and not line[i].isspace():
                i += 1
            tokens.append(line[s:i])
    return tokens


def _first_valid(*vals: str, default: str = "") -> str:
    for v in vals:
        s = v.strip()
        if s and s not in (".", "?"):
            return s
    return default


def _extract_from_mmcif(lines: list[str]) -> tuple[list[str], list[tuple[float, float, float]], list[tuple[float, float, float]]]:
    pdb_lines: list[str] = []
    atom_coords: list[tuple[float, float, float]] = []
    het_coords: list[tuple[float, float, float]] = []
    serial = 0
    i = 0
    n = len(lines)

    while i < n:
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        cols: list[str] = []
        while i < n:
            tag = lines[i].strip()
            if not tag or tag.startswith("#"):
                i += 1
                continue
            if tag.startswith("_"):
                cols.append(tag)
                i += 1
            else:
                break
        if not any(c.startswith("_atom_site.") for c in cols):
            continue

        col_idx = {c: idx for idx, c in enumerate(cols)}

        def get(toks: list[str], key: str, default: str = "") -> str:
            idx = col_idx.get(key)
            return toks[idx] if idx is not None and idx < len(toks) else default

        pending: list[str] = []
        while i < n:
            raw = lines[i]
            st = raw.strip()
            if not st or st.startswith("#"):
                i += 1
                continue
            if not pending and (st == "loop_" or st.startswith(("_", "data_", "save_"))):
                break
            pending.extend(_tokenize_cif(raw))
            i += 1
            if len(pending) < len(cols):
                continue
            toks = pending[: len(cols)]
            pending = pending[len(cols) :]

            model = get(toks, "_atom_site.pdbx_PDB_model_num", "1").strip()
            if model not in ("", ".", "?", "1"):
                if pdb_lines:
                    break
                continue
            alt = get(toks, "_atom_site.label_alt_id", ".").strip()
            if alt not in ("", ".", "?", "A", "1"):
                continue

            group = get(toks, "_atom_site.group_PDB", "ATOM").strip().upper()
            comp = _first_valid(get(toks, "_atom_site.auth_comp_id"), get(toks, "_atom_site.label_comp_id"), default="UNK")
            if comp.upper() in _WATER_RESNAMES:
                continue
            elem = _first_valid(get(toks, "_atom_site.type_symbol"), default="C").upper()
            if elem in ("H", "D", "T"):
                continue
            try:
                x = float(get(toks, "_atom_site.Cartn_x"))
                y = float(get(toks, "_atom_site.Cartn_y"))
                z = float(get(toks, "_atom_site.Cartn_z"))
            except ValueError:
                continue

            atom = _first_valid(get(toks, "_atom_site.auth_atom_id"), get(toks, "_atom_site.label_atom_id"), default="C")
            chain = _first_valid(get(toks, "_atom_site.auth_asym_id"), get(toks, "_atom_site.label_asym_id"), default="A")[0]
            seq_s = _first_valid(get(toks, "_atom_site.auth_seq_id"), get(toks, "_atom_site.label_seq_id"), default="1")
            try:
                seq_i = max(-999, min(9999, int(seq_s)))
            except ValueError:
                seq_i = 1

            if group == "ATOM":
                serial += 1
                atom_coords.append((x, y, z))
                aname = f" {atom:<3}" if len(atom) < 4 else atom[:4]
                pdb_lines.append(
                    f"ATOM  {serial % 100000:5d} {aname:4s} {comp[:3]:>3s} {chain:1s}{seq_i:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"
                )
            elif group == "HETATM":
                het_coords.append((x, y, z))
        if pdb_lines or het_coords:
            break
    return pdb_lines, atom_coords, het_coords


def _extract_from_pdb(lines: list[str]) -> tuple[list[str], list[tuple[float, float, float]], list[tuple[float, float, float]]]:
    pdb_lines: list[str] = []
    atom_coords: list[tuple[float, float, float]] = []
    het_coords: list[tuple[float, float, float]] = []
    for line in lines:
        rec = line[:6].strip().upper()
        if rec == "ENDMDL" and (atom_coords or het_coords):
            break
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        alt = line[16].strip() if len(line) > 16 else ""
        if alt not in ("", ".", "?", "A", "1"):
            continue
        comp = line[17:20].strip().upper()
        if comp in _WATER_RESNAMES:
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        if rec == "ATOM":
            pdb_lines.append(line.rstrip("\r\n"))
            atom_coords.append((x, y, z))
        else:
            het_coords.append((x, y, z))
    return pdb_lines, atom_coords, het_coords


def extract_receptor_and_coords(
    structure_path: Path,
) -> tuple[list[str], list[tuple[float, float, float]], list[tuple[float, float, float]]]:
    """Read mmCIF or PDB and return clean protein ATOM PDB lines plus ATOM/HETATM coordinates."""
    text = structure_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    is_cif = structure_path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:30]
    )
    if is_cif:
        return _extract_from_mmcif(lines)
    return _extract_from_pdb(lines)


def extract_box_center(
    atom_coords: list[tuple[float, float, float]],
    het_coords: list[tuple[float, float, float]],
    box_mode: str,
    manual_center: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> tuple[float, float, float]:
    """Compute the 3D grid box center using auto_ligand, whole_protein, or manual coordinates."""
    if box_mode == "manual":
        return manual_center
    pts = het_coords if (box_mode == "auto_ligand" and het_coords) else atom_coords
    if not pts:
        return manual_center
    n = len(pts)
    return (
        round(sum(p[0] for p in pts) / n, 3),
        round(sum(p[1] for p in pts) / n, 3),
        round(sum(p[2] for p in pts) / n, 3),
    )


def load_fpocket_box(
    tsv_path: Path,
    pocket_rank: int = 1,
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Read center (x, y, z) and span (sx, sy, sz) for the requested pocket rank from an fpocket TSV."""
    if pocket_rank < 1:
        raise RuntimeError(f"fpocket pocket rank must be >= 1 (got {pocket_rank}).")
    lines = [
        ln
        for ln in tsv_path.read_text(encoding="utf-8", errors="replace").splitlines()
        if ln.strip()
    ]
    if not lines:
        raise RuntimeError(f"fpocket binding pockets table is empty: {tsv_path}")
    reader = csv.DictReader(lines, delimiter="\t")
    rows = list(reader)
    if not rows:
        raise RuntimeError(f"fpocket binding pockets table contains no pockets: {tsv_path}")

    chosen: dict[str, str] | None = None
    fields = list(reader.fieldnames or [])
    rank_col = next((c for c in ("pocket_rank", "rank") if c in fields), None)
    if rank_col is not None:
        for row in rows:
            raw_rank = (row.get(rank_col) or "").strip()
            if not raw_rank:
                continue
            try:
                if int(float(raw_rank)) == pocket_rank:
                    chosen = row
                    break
            except ValueError:
                continue
    if chosen is None:
        if 1 <= pocket_rank <= len(rows) and rank_col is None:
            chosen = rows[pocket_rank - 1]
        else:
            available = [
                str(r.get(rank_col or "pocket_rank", idx + 1)).strip()
                for idx, r in enumerate(rows)
            ]
            raise RuntimeError(
                f"Pocket rank {pocket_rank} not found in {tsv_path.name} "
                f"(available ranks: {', '.join(available[:10])})."
            )

    try:
        cx = float((chosen.get("center_x") or "").strip())
        cy = float((chosen.get("center_y") or "").strip())
        cz = float((chosen.get("center_z") or "").strip())
    except (TypeError, ValueError) as exc:
        raise RuntimeError(
            f"fpocket table {tsv_path.name} is missing numeric center_x/center_y/center_z columns."
        ) from exc

    def _opt_float(key: str) -> float:
        raw = (chosen.get(key) or "").strip() if chosen else ""
        if not raw:
            return 0.0
        try:
            return max(0.0, float(raw))
        except ValueError:
            return 0.0

    return (cx, cy, cz), (_opt_float("size_x"), _opt_float("size_y"), _opt_float("size_z"))


def compute_grid_box(
    atom_coords: list[tuple[float, float, float]],
    het_coords: list[tuple[float, float, float]],
    box_mode: str,
    box_size_angstrom: float,
    manual_center: tuple[float, float, float] = (0.0, 0.0, 0.0),
    padding: float = 8.0,
    pocket_center: tuple[float, float, float] | None = None,
    pocket_size: tuple[float, float, float] | None = None,
    auto_fit_pocket: bool = True,
) -> tuple[tuple[float, float, float], tuple[int, int, int], float]:
    """Compute gridcenter, per-axis even npts (<=126), and spacing covering pocket or full receptor."""
    def _even_pts(span: float, spacing: float) -> int:
        raw = max(16, min(126, int(math.ceil(span / spacing))))
        return min(126, raw + (raw % 2))

    if box_mode == "fpocket" and pocket_center is None:
        raise RuntimeError("box_mode is 'fpocket' but no Binding Pockets Table (TSV) is connected.")

    if pocket_center is not None and box_mode in ("fpocket", "auto_ligand"):
        center = (
            round(pocket_center[0], 3),
            round(pocket_center[1], 3),
            round(pocket_center[2], 3),
        )
        if auto_fit_pocket and pocket_size is not None and any(s > 0.0 for s in pocket_size):
            pad = max(0.0, float(padding))
            base = max(10.0, float(box_size_angstrom))
            spans = tuple(max(base, max(0.0, float(s)) + pad) for s in pocket_size)
            spacing = round(min(1.0, max(0.375, max(spans) / 124.0)), 3)
            npts = (
                _even_pts(spans[0], spacing),
                _even_pts(spans[1], spacing),
                _even_pts(spans[2], spacing),
            )
            return center, npts, spacing
        spacing = 0.375
        raw_n = max(16, min(126, int(round(box_size_angstrom / spacing))))
        n_even = min(126, raw_n + (raw_n % 2))
        return center, (n_even, n_even, n_even), spacing

    if box_mode == "whole_protein" and atom_coords:
        xs = [p[0] for p in atom_coords]
        ys = [p[1] for p in atom_coords]
        zs = [p[2] for p in atom_coords]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        min_z, max_z = min(zs), max(zs)
        center = (
            round((min_x + max_x) / 2.0, 3),
            round((min_y + max_y) / 2.0, 3),
            round((min_z + max_z) / 2.0, 3),
        )
        pad = max(0.0, float(padding))
        spans = (
            (max_x - min_x) + pad,
            (max_y - min_y) + pad,
            (max_z - min_z) + pad,
        )
        spacing = round(min(1.0, max(0.375, max(spans) / 124.0)), 3)
        npts = (
            _even_pts(spans[0], spacing),
            _even_pts(spans[1], spacing),
            _even_pts(spans[2], spacing),
        )
        return center, npts, spacing

    center = extract_box_center(atom_coords, het_coords, box_mode, manual_center=manual_center)
    spacing = 0.375
    raw_n = max(16, min(126, int(round(box_size_angstrom / spacing))))
    n_even = min(126, raw_n + (raw_n % 2))
    return center, (n_even, n_even, n_even), spacing


def extract_pdbqt_atom_types(pdbqt_text: str) -> list[str]:
    """Collect unique valid AutoDock4 atom types present in PDBQT coordinate lines."""
    types: list[str] = []
    seen: set[str] = set()
    for line in pdbqt_text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        parts = line.split()
        if not parts:
            continue
        atype = parts[-1]
        if atype in _VALID_AD_TYPES and atype not in seen:
            seen.add(atype)
            types.append(atype)
    return types or ["C", "OA", "HD"]


def build_gpf_text(
    receptor_filename: str,
    ligand_types: list[str],
    receptor_types: list[str],
    center: tuple[float, float, float],
    box_size_angstrom: float,
    spacing: float = 0.375,
    npts: tuple[int, int, int] | None = None,
) -> str:
    """Build an AutoGrid4 .gpf parameter file relative to the work directory."""
    if npts is None:
        raw_n = max(16, min(126, int(round(box_size_angstrom / spacing))))
        n_even = min(126, raw_n + (raw_n % 2))
        nx, ny, nz = n_even, n_even, n_even
    else:
        nx, ny, nz = npts
    stem = Path(receptor_filename).stem
    lines = [
        f"npts {nx} {ny} {nz}",
        f"gridfld {stem}.maps.fld",
        f"spacing {spacing:.3f}",
        f"receptor_types {' '.join(receptor_types)}",
        f"ligand_types {' '.join(ligand_types)}",
        f"receptor {receptor_filename}",
        f"gridcenter {center[0]:.3f} {center[1]:.3f} {center[2]:.3f}",
        "smooth 0.5",
    ]
    for ltype in ligand_types:
        lines.append(f"map {stem}.{ltype}.map")
    lines.append(f"elecmap {stem}.e.map")
    lines.append(f"dsolvmap {stem}.d.map")
    lines.append("dielectric -0.1465")
    return "\n".join(lines) + "\n"


def _run(cmd: list[str], cwd: Path) -> None:
    res = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True)
    if res.returncode != 0:
        detail = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
        raise RuntimeError(f"Command {' '.join(cmd)} failed: {detail}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare PDBQT files and AutoGrid4 maps.")
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--ligand-file", default="")
    parser.add_argument("--pockets-table", default="")
    parser.add_argument("--pocket-rank", type=int, default=1)
    parser.add_argument("--auto-fit-pocket", default="true")
    parser.add_argument("--ligand-smiles", default="CC(=O)Oc1ccccc1C(=O)O")
    parser.add_argument("--box-mode", default="auto_ligand", choices=["auto_ligand", "fpocket", "whole_protein", "manual"])
    parser.add_argument("--center-x", type=float, default=0.0)
    parser.add_argument("--center-y", type=float, default=0.0)
    parser.add_argument("--center-z", type=float, default=0.0)
    parser.add_argument("--box-size", type=float, default=24.0)
    parser.add_argument("--box-padding", type=float, default=8.0)
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--receptor-pdbqt", type=Path, required=True)
    parser.add_argument("--ligand-pdbqt", type=Path, required=True)
    parser.add_argument("--grid-fld", type=Path, required=True)
    args = parser.parse_args()

    receptor_path = args.receptor.resolve()
    receptor_pdbqt_path = args.receptor_pdbqt.resolve()
    ligand_pdbqt_path = args.ligand_pdbqt.resolve()
    grid_fld_path = args.grid_fld.resolve()

    work_dir = grid_fld_path.parent
    work_dir.mkdir(parents=True, exist_ok=True)

    pdb_lines, atom_coords, het_coords = extract_receptor_and_coords(receptor_path)
    if not pdb_lines:
        raise RuntimeError(f"No protein ATOM coordinates found in receptor: {receptor_path}")

    clean_receptor = work_dir / "receptor_clean.pdb"
    clean_receptor.write_text("\n".join(pdb_lines) + "\nEND\n", encoding="utf-8")

    # 1. Receptor PDB -> PDBQT (-xr rigid macromolecule)
    rec_out = work_dir / receptor_pdbqt_path.name
    _run(
        [
            "obabel",
            "-ipdb",
            str(clean_receptor),
            "-opdbqt",
            "-O",
            str(rec_out),
            "-xr",
            "-p",
            f"{args.ph:.1f}",
            "--partialcharge",
            "gasteiger",
        ],
        cwd=work_dir,
    )
    if not rec_out.is_file():
        raise RuntimeError(f"OpenBabel did not produce receptor PDBQT at {rec_out}.")
    if rec_out.resolve() != receptor_pdbqt_path:
        shutil.copy2(rec_out, receptor_pdbqt_path)

    # 2. Ligand (.sdf / .mol2 / .pdbqt or SMILES) -> PDBQT
    lig_out = work_dir / ligand_pdbqt_path.name
    if args.ligand_file.strip() and Path(args.ligand_file.strip()).is_file():
        lig_in = Path(args.ligand_file.strip()).resolve()
        fmt = lig_in.suffix.lstrip(".").lower() or "sdf"
        if fmt == "pdbqt":
            if lig_in != lig_out.resolve():
                shutil.copy2(lig_in, lig_out)
        else:
            _run(
                [
                    "obabel",
                    f"-i{fmt}",
                    str(lig_in),
                    "-opdbqt",
                    "-O",
                    str(lig_out),
                    "-p",
                    f"{args.ph:.1f}",
                    "--partialcharge",
                    "gasteiger",
                ],
                cwd=work_dir,
            )
    else:
        smiles = _clean_smiles(args.ligand_smiles)
        _run(
            [
                "obabel",
                f"-:{smiles}",
                "-opdbqt",
                "-O",
                str(lig_out),
                "--gen3d",
                "-p",
                f"{args.ph:.1f}",
                "--partialcharge",
                "gasteiger",
            ],
            cwd=work_dir,
        )
    if not lig_out.is_file():
        raise RuntimeError(f"OpenBabel did not produce ligand PDBQT at {lig_out}.")
    if lig_out.resolve() != ligand_pdbqt_path:
        shutil.copy2(lig_out, ligand_pdbqt_path)

    # 3. AutoGrid4 GPF + map generation
    pocket_center: tuple[float, float, float] | None = None
    pocket_size: tuple[float, float, float] | None = None
    if args.pockets_table.strip():
        pockets_path = Path(args.pockets_table.strip())
        if not pockets_path.is_file():
            raise RuntimeError(f"Binding pockets TSV file not found: {pockets_path}")
        pocket_center, pocket_size = load_fpocket_box(pockets_path, args.pocket_rank)
    auto_fit_pocket = str(args.auto_fit_pocket).strip().lower() not in {"0", "false", "no"}

    center, npts, spacing = compute_grid_box(
        atom_coords,
        het_coords,
        args.box_mode,
        args.box_size,
        manual_center=(args.center_x, args.center_y, args.center_z),
        padding=args.box_padding,
        pocket_center=pocket_center,
        pocket_size=pocket_size,
        auto_fit_pocket=auto_fit_pocket,
    )
    lig_text = _sanitize_pdbqt_atom_types(lig_out)
    rec_text = _sanitize_pdbqt_atom_types(rec_out)
    if lig_out.resolve() != ligand_pdbqt_path:
        shutil.copy2(lig_out, ligand_pdbqt_path)
    if rec_out.resolve() != receptor_pdbqt_path:
        shutil.copy2(rec_out, receptor_pdbqt_path)
    ligand_types = extract_pdbqt_atom_types(lig_text)
    receptor_types = extract_pdbqt_atom_types(rec_text)
    gpf_path = work_dir / "receptor.gpf"
    gpf_path.write_text(
        build_gpf_text(
            receptor_filename=rec_out.name,
            ligand_types=ligand_types,
            receptor_types=receptor_types,
            center=center,
            box_size_angstrom=args.box_size,
            spacing=spacing,
            npts=npts,
        ),
        encoding="utf-8",
    )
    glg_path = work_dir / "receptor.glg"
    res_ag = subprocess.run(["autogrid4", "-p", gpf_path.name, "-l", glg_path.name], cwd=str(work_dir), capture_output=True, text=True)
    glg_errors = ""
    if glg_path.is_file():
        err_lines = [ln.strip() for ln in glg_path.read_text(encoding="utf-8", errors="replace").splitlines() if "ERROR" in ln.upper()]
        if err_lines:
            glg_errors = "; ".join(err_lines[:4])
    if res_ag.returncode != 0 or glg_errors:
        detail = glg_errors or res_ag.stderr.strip() or res_ag.stdout.strip() or f"exit code {res_ag.returncode}"
        raise RuntimeError(f"AutoGrid4 map generation failed: {detail}")
    if not grid_fld_path.is_file():
        expected = work_dir / f"{rec_out.stem}.maps.fld"
        if expected.is_file():
            shutil.copy2(expected, grid_fld_path)
        else:
            raise RuntimeError("autogrid4 completed without producing receptor.maps.fld.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
