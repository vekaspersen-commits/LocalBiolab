"""Lightweight structure (.cif/.pdb) and MSA (.fasta/.sto/.aln) parsers for the UI viewers."""

from __future__ import annotations

import struct
import zlib
from collections import Counter, OrderedDict
from math import cos, pi, sin, sqrt
from pathlib import Path
from typing import Any

_WATER_RESNAMES = frozenset({"HOH", "DOD", "WAT", "H2O"})
_HYDROGEN_ELEMS = frozenset({"H", "D", "T"})
_ALLOWED_ALTLOCS = frozenset({"", ".", "?", "A", "1"})
_BACKBONE_ATOMS = frozenset({"CA", "P"})
_MAX_LIGAND_ATOMS = 1500
_VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
# Kyte-Doolittle hydropathy normalized to [0.0 (polar/charged) .. 1.0 (hydrophobic)].
_KD_HYDRO = {
    "ILE": 1.00, "VAL": 0.97, "LEU": 0.92, "PHE": 0.81, "CYS": 0.78, "MET": 0.71,
    "ALA": 0.70, "GLY": 0.46, "THR": 0.42, "SER": 0.41, "TRP": 0.40, "TYR": 0.36,
    "PRO": 0.32, "HIS": 0.14, "GLU": 0.11, "GLN": 0.11, "ASP": 0.11, "ASN": 0.11,
    "LYS": 0.07, "ARG": 0.00,
}


def _build_fibonacci_sphere(n_pts: int = 26) -> list[tuple[float, float, float]]:
    pts: list[tuple[float, float, float]] = []
    golden = pi * (3.0 - sqrt(5.0))
    for i in range(n_pts):
        y = 1.0 - (i / float(max(1, n_pts - 1))) * 2.0
        r = sqrt(max(0.0, 1.0 - y * y))
        theta = golden * i
        pts.append((cos(theta) * r, y, sin(theta) * r))
    return pts


_SPHERE_DIRS = _build_fibonacci_sphere(26)


def _compute_surface_atoms_and_sasa(
    heavy_atoms: list[dict[str, Any]],
    cx: float,
    cy: float,
    cz: float,
    max_points: int = 4500,
) -> tuple[list[dict[str, Any]], float]:
    """Compute Shrake-Rupley SASA estimate and exposed surface atom shell in O(N)."""
    if not heavy_atoms:
        return [], 0.0

    # For very large complexes, stride symmetrically so interactive viewing stays responsive.
    step = max(1, (len(heavy_atoms) + 4499) // 4500)
    sampled = heavy_atoms[::step]
    scale_weight = len(heavy_atoms) / float(len(sampled))
    probe_r = 1.4
    cell_size = 6.2
    grid: dict[tuple[int, int, int], list[int]] = {}
    coords: list[tuple[float, float, float, float]] = []
    for idx, atom in enumerate(sampled):
        r = _VDW_RADII.get(atom["elem"], 1.70)
        x, y, z = atom["x"], atom["y"], atom["z"]
        coords.append((x, y, z, r))
        key = (int(x // cell_size), int(y // cell_size), int(z // cell_size))
        grid.setdefault(key, []).append(idx)

    exposed: list[dict[str, Any]] = []
    total_sasa = 0.0
    n_dirs = len(_SPHERE_DIRS)

    for idx, atom in enumerate(sampled):
        x, y, z, r = coords[idx]
        rp = r + probe_r
        gx, gy, gz = int(x // cell_size), int(y // cell_size), int(z // cell_size)
        nbrs: list[tuple[float, float, float, float]] = []
        for dx_c in (-1, 0, 1):
            for dy_c in (-1, 0, 1):
                for dz_c in (-1, 0, 1):
                    for n_i in grid.get((gx + dx_c, gy + dy_c, gz + dz_c), ()):
                        if n_i == idx:
                            continue
                        nx, ny, nz, nr = coords[n_i]
                        nbr_rp = nr + probe_r
                        if (nx - x) ** 2 + (ny - y) ** 2 + (nz - z) ** 2 < (rp + nbr_rp) ** 2:
                            nbrs.append((nx, ny, nz, nbr_rp * nbr_rp))

        unoccluded = 0
        for ux, uy, uz in _SPHERE_DIRS:
            px, py, pz = x + rp * ux, y + rp * uy, z + rp * uz
            occluded = False
            for nx, ny, nz, thr2 in nbrs:
                if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < thr2:
                    occluded = True
                    break
            if not occluded:
                unoccluded += 1

        if unoccluded > 0:
            frac = unoccluded / float(n_dirs)
            total_sasa += 4.0 * pi * (rp * rp) * frac * scale_weight
            exposed.append(
                {
                    "x": round(x - cx, 3),
                    "y": round(y - cy, 3),
                    "z": round(z - cz, 3),
                    "r": round(r, 2),
                    "chain_idx": atom["chain_idx"],
                    "b_factor": round(atom["b_factor"], 2),
                    "hydro": round(_KD_HYDRO.get(atom["comp"].upper(), 0.45), 2),
                }
            )

    if len(exposed) > max_points:
        keep_step = len(exposed) / float(max_points)
        exposed = [exposed[int(i * keep_step)] for i in range(max_points)]
    return exposed, round(total_sasa, 1)


def _paeth_predictor(a: int, b: int, c: int) -> int:
    p = a + b - c
    pa = abs(p - a)
    pb = abs(p - b)
    pc = abs(p - c)
    if pa <= pb and pa <= pc:
        return a
    if pb <= pc:
        return b
    return c


def decode_png_rgba(path: Path) -> tuple[int, int, bytes]:
    """Decode a non-interlaced 8-bit PNG (grayscale, RGB, palette, RGBA) to raw RGBA8888 bytes."""
    raw = path.read_bytes()
    if len(raw) < 33 or raw[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Not a valid PNG file: {path.name}")

    pos = 8
    width = height = 0
    bit_depth = color_type = interlace = 0
    palette: list[tuple[int, int, int]] = []
    trns = b""
    idat_chunks: list[bytes] = []

    while pos + 8 <= len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        ctype = raw[pos + 4 : pos + 8]
        data = raw[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR":
            width, height, bit_depth, color_type, _, _, interlace = struct.unpack(">IIBBBBB", data)
        elif ctype == b"PLTE":
            palette = [(data[i], data[i + 1], data[i + 2]) for i in range(0, len(data) - 2, 3)]
        elif ctype == b"tRNS":
            trns = data
        elif ctype == b"IDAT":
            idat_chunks.append(data)
        elif ctype == b"IEND":
            break

    if width <= 0 or height <= 0 or bit_depth != 8 or interlace != 0:
        raise ValueError(
            f"Unsupported PNG encoding ({width}x{height}, depth={bit_depth}, interlace={interlace}): {path.name}"
        )

    channels_map = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}
    bpp = channels_map.get(color_type)
    if bpp is None:
        raise ValueError(f"Unsupported PNG color type {color_type}: {path.name}")

    decompressed = zlib.decompress(b"".join(idat_chunks))
    stride = width * bpp
    expected = height * (stride + 1)
    if len(decompressed) < expected:
        raise ValueError(f"Truncated PNG image data: {path.name}")

    recon = bytearray(height * stride)
    src_i = 0
    for y in range(height):
        filt = decompressed[src_i]
        src_i += 1
        row_off = y * stride
        prev_off = (y - 1) * stride
        for x in range(stride):
            x_val = decompressed[src_i + x]
            a = recon[row_off + x - bpp] if x >= bpp else 0
            b = recon[prev_off + x] if y > 0 else 0
            c = recon[prev_off + x - bpp] if (y > 0 and x >= bpp) else 0
            if filt == 0:
                val = x_val
            elif filt == 1:
                val = (x_val + a) & 0xFF
            elif filt == 2:
                val = (x_val + b) & 0xFF
            elif filt == 3:
                val = (x_val + ((a + b) >> 1)) & 0xFF
            elif filt == 4:
                val = (x_val + _paeth_predictor(a, b, c)) & 0xFF
            else:
                raise ValueError(f"Unsupported PNG filter {filt}: {path.name}")
            recon[row_off + x] = val
        src_i += stride

    out = bytearray(width * height * 4)
    if color_type == 6:
        out[:] = recon
    elif color_type == 2:
        for i in range(width * height):
            si, di = i * 3, i * 4
            out[di] = recon[si]
            out[di + 1] = recon[si + 1]
            out[di + 2] = recon[si + 2]
            out[di + 3] = 255
    elif color_type == 0:
        for i in range(width * height):
            g = recon[i]
            di = i * 4
            out[di] = out[di + 1] = out[di + 2] = g
            out[di + 3] = 255
    elif color_type == 4:
        for i in range(width * height):
            si, di = i * 2, i * 4
            g = recon[si]
            out[di] = out[di + 1] = out[di + 2] = g
            out[di + 3] = recon[si + 1]
    elif color_type == 3:
        for i in range(width * height):
            idx = recon[i]
            di = i * 4
            r, g, b = palette[idx] if idx < len(palette) else (0, 0, 0)
            a = trns[idx] if idx < len(trns) else 255
            out[di], out[di + 1], out[di + 2], out[di + 3] = r, g, b, a
    return width, height, bytes(out)


def _tokenize_cif_line(line: str) -> list[str]:
    """Tokenize one mmCIF data line without breaking on internal apostrophes (e.g. C5')."""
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


def _unwrap_cif_value(val: str) -> str:
    if len(val) >= 2 and val[0] == val[-1] and val[0] in ("'", '"'):
        return val[1:-1]
    return val


def _safe_float(text: str, default: float = 0.0) -> float:
    try:
        return float(text)
    except (TypeError, ValueError):
        return default


def _first_valid(*candidates: str, fallback: str = "") -> str:
    for item in candidates:
        cleaned = item.strip()
        if cleaned and cleaned not in (".", "?"):
            return cleaned
    return fallback


def _is_cif_file(path: Path, lines: list[str]) -> bool:
    if path.suffix.lower() in {".cif", ".mmcif"}:
        return True
    for raw in lines[:40]:
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith(("data_", "loop_", "_atom_site.", "_struct.")):
            return True
        if s.startswith(("ATOM  ", "HETATM", "HEADER", "TITLE ")):
            return False
    return False


def _parse_mmcif_records(lines: list[str]) -> tuple[str, list[dict[str, Any]]]:
    title = ""
    records: list[dict[str, Any]] = []
    n = len(lines)
    i = 0

    while i < n:
        stripped = lines[i].strip()
        if not stripped or stripped.startswith("#"):
            i += 1
            continue

        if stripped.startswith("_struct.title") and not title:
            rest = stripped[len("_struct.title") :].strip()
            if rest:
                title = _unwrap_cif_value(rest)
                i += 1
            else:
                i += 1
                if i < n and lines[i].startswith(";"):
                    chunks = [lines[i][1:].rstrip("\r\n")]
                    i += 1
                    while i < n and not lines[i].startswith(";"):
                        chunks.append(lines[i].rstrip("\r\n"))
                        i += 1
                    title = " ".join(c.strip() for c in chunks if c.strip())
                    if i < n:
                        i += 1
            continue

        if stripped == "loop_":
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

            col_idx = {name: idx for idx, name in enumerate(cols)}

            def get(toks: list[str], key: str, default: str = "") -> str:
                idx = col_idx.get(key)
                if idx is None or idx >= len(toks):
                    return default
                return toks[idx]

            pending: list[str] = []
            while i < n:
                raw_line = lines[i]
                s_line = raw_line.strip()
                if not s_line or s_line.startswith("#"):
                    i += 1
                    continue
                if not pending and (
                    s_line == "loop_"
                    or s_line.startswith(("_", "data_", "save_", "stop_", "global_"))
                ):
                    break
                if raw_line.startswith(";"):
                    chunks = [raw_line[1:].rstrip("\r\n")]
                    i += 1
                    while i < n and not lines[i].startswith(";"):
                        chunks.append(lines[i].rstrip("\r\n"))
                        i += 1
                    pending.append(" ".join(chunks).strip())
                    if i < n:
                        i += 1
                else:
                    pending.extend(_tokenize_cif_line(raw_line))
                    i += 1

                if len(pending) < len(cols):
                    continue

                toks = pending[: len(cols)]
                pending = pending[len(cols) :]

                model_num = get(toks, "_atom_site.pdbx_PDB_model_num", "1").strip()
                if model_num not in ("", ".", "?", "1"):
                    if records:
                        break
                    continue

                altloc = get(toks, "_atom_site.label_alt_id", ".").strip()
                if altloc not in _ALLOWED_ALTLOCS:
                    continue

                try:
                    x = float(get(toks, "_atom_site.Cartn_x"))
                    y = float(get(toks, "_atom_site.Cartn_y"))
                    z = float(get(toks, "_atom_site.Cartn_z"))
                except (TypeError, ValueError):
                    continue

                group = get(toks, "_atom_site.group_PDB", "ATOM").strip().upper()
                atom = _first_valid(
                    get(toks, "_atom_site.auth_atom_id"),
                    get(toks, "_atom_site.label_atom_id"),
                )
                comp = _first_valid(
                    get(toks, "_atom_site.auth_comp_id"),
                    get(toks, "_atom_site.label_comp_id"),
                    fallback="UNK",
                )
                chain = _first_valid(
                    get(toks, "_atom_site.auth_asym_id"),
                    get(toks, "_atom_site.label_asym_id"),
                    fallback="A",
                )
                seq_id = _first_valid(
                    get(toks, "_atom_site.auth_seq_id"),
                    get(toks, "_atom_site.label_seq_id"),
                    fallback="0",
                )
                elem = _first_valid(
                    get(toks, "_atom_site.type_symbol"),
                    fallback=atom[:1],
                ).upper()
                b_fac = _safe_float(get(toks, "_atom_site.B_iso_or_equiv", "0"))

                records.append(
                    {
                        "group": group,
                        "atom": atom,
                        "comp": comp,
                        "chain": chain,
                        "seq_id": seq_id,
                        "elem": elem,
                        "x": x,
                        "y": y,
                        "z": z,
                        "b_factor": b_fac,
                    }
                )
            if records:
                break
            continue

        i += 1

    return title, records


def _parse_pdb_records(lines: list[str]) -> tuple[str, list[dict[str, Any]]]:
    title_parts: list[str] = []
    records: list[dict[str, Any]] = []

    for line in lines:
        rec = line[:6].strip().upper()
        if rec == "ENDMDL" and records:
            break
        if rec == "TITLE":
            part = line[10:].strip()
            if part:
                title_parts.append(part)
            continue
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue

        altloc = line[16].strip() if len(line) > 16 else ""
        if altloc not in _ALLOWED_ALTLOCS:
            continue

        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue

        atom = line[12:16].strip()
        comp = line[17:20].strip() or "UNK"
        chain = (line[21].strip() if len(line) > 21 else "") or "A"
        seq_id = (line[22:26].strip() if len(line) > 26 else "") or "0"
        b_fac = _safe_float(line[60:66]) if len(line) >= 66 else 0.0
        raw_elem = (line[76:79].strip() if len(line) >= 78 else "") or (
            "".join(c for c in atom if c.isalpha())[:1]
        )
        elem = {
            "OA": "O",
            "NA": "N",
            "SA": "S",
            "HD": "H",
            "A": "C",
        }.get(raw_elem.upper(), raw_elem.upper())

        records.append(
            {
                "group": rec,
                "atom": atom,
                "comp": comp,
                "chain": chain,
                "seq_id": seq_id,
                "elem": elem.upper(),
                "x": x,
                "y": y,
                "z": z,
                "b_factor": b_fac,
            }
        )

    return " ".join(title_parts), records


def _parse_sdf_records(lines: list[str]) -> tuple[str, list[dict[str, Any]], list[tuple[int, int]]]:
    """Parse first molecule from MDL SDF (V2000) into centered heavy atoms and explicit bonds."""
    if len(lines) < 4:
        return "", [], []
    title = lines[0].strip()
    counts_ln = lines[3]
    try:
        num_atoms = int(counts_ln[:3].strip())
        num_bonds = int(counts_ln[3:6].strip())
    except ValueError:
        parts = counts_ln.split()
        if len(parts) < 2:
            return title, [], []
        try:
            num_atoms, num_bonds = int(parts[0]), int(parts[1])
        except ValueError:
            return title, [], []

    records: list[dict[str, Any]] = []
    idx_map: dict[int, int] = {}
    atom_start = 4
    for raw_idx in range(num_atoms):
        ln_i = atom_start + raw_idx
        if ln_i >= len(lines):
            break
        parts = lines[ln_i].split()
        if len(parts) < 4:
            continue
        try:
            x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
        except ValueError:
            continue
        elem = parts[3].strip().upper()
        if elem in _HYDROGEN_ELEMS:
            continue
        heavy_idx = len(records)
        idx_map[raw_idx + 1] = heavy_idx
        records.append(
            {
                "group": "HETATM",
                "atom": f"{elem}{raw_idx + 1}",
                "comp": title[:3].upper() or "LIG",
                "chain": "L",
                "seq_id": "1",
                "elem": elem,
                "x": x,
                "y": y,
                "z": z,
                "b_factor": 0.0,
            }
        )

    bonds: list[tuple[int, int]] = []
    bond_start = atom_start + num_atoms
    for b_i in range(num_bonds):
        ln_i = bond_start + b_i
        if ln_i >= len(lines):
            break
        ln = lines[ln_i]
        try:
            a1 = int(ln[:3].strip())
            a2 = int(ln[3:6].strip())
        except ValueError:
            parts = ln.split()
            if len(parts) < 2:
                continue
            try:
                a1, a2 = int(parts[0]), int(parts[1])
            except ValueError:
                continue
        if a1 in idx_map and a2 in idx_map:
            bonds.append((idx_map[a1], idx_map[a2]))
    return title, records, bonds


def _parse_mol2_records(lines: list[str]) -> tuple[str, list[dict[str, Any]], list[tuple[int, int]]]:
    """Parse first molecule from SYBYL MOL2 into heavy atoms (normalized elements) and bonds."""
    title = ""
    records: list[dict[str, Any]] = []
    bonds: list[tuple[int, int]] = []
    idx_map: dict[int, int] = {}
    section = ""
    saw_mol = False

    for raw in lines:
        st = raw.strip()
        if st.startswith("@<TRIPOS>"):
            sec = st[len("@<TRIPOS>") :].upper()
            if sec == "MOLECULE":
                if saw_mol:
                    break
                saw_mol = True
                section = "MOLECULE"
            else:
                section = sec
            continue
        if not st or st.startswith("#"):
            continue
        if section == "MOLECULE" and not title:
            title = st
            section = "MOLECULE_META"
            continue
        if section == "ATOM":
            parts = st.split()
            if len(parts) < 6:
                continue
            try:
                orig_id = int(parts[0])
                atom_name = parts[1]
                x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
            except ValueError:
                continue
            raw_type = parts[5].split(".", 1)[0].upper()
            elem = "".join(c for c in raw_type if c.isalpha())[:2] or atom_name[:1].upper()
            if elem in _HYDROGEN_ELEMS:
                continue
            heavy_idx = len(records)
            idx_map[orig_id] = heavy_idx
            records.append(
                {
                    "group": "HETATM",
                    "atom": atom_name,
                    "comp": (parts[7][:3].upper() if len(parts) > 7 else title[:3].upper()) or "LIG",
                    "chain": "L",
                    "seq_id": "1",
                    "elem": elem,
                    "x": x,
                    "y": y,
                    "z": z,
                    "b_factor": 0.0,
                }
            )
        elif section == "BOND":
            parts = st.split()
            if len(parts) < 3:
                continue
            try:
                a1, a2 = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if a1 in idx_map and a2 in idx_map:
                bonds.append((idx_map[a1], idx_map[a2]))
    return title, records, bonds


def parse_structure_file(path: Path) -> dict[str, Any]:
    """Parse mmCIF (.cif/.mmcif), PDB/PDBQT (.pdb/.pdbqt), SDF (.sdf), or MOL2 (.mol2)."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    suffix = path.suffix.lower()
    explicit_bonds: list[tuple[int, int]] = []

    if suffix == ".sdf":
        title, records, explicit_bonds = _parse_sdf_records(lines)
    elif suffix == ".mol2":
        title, records, explicit_bonds = _parse_mol2_records(lines)
    elif _is_cif_file(path, lines):
        title, records = _parse_mmcif_records(lines)
    else:
        title, records = _parse_pdb_records(lines)

    if not records:
        raise ValueError(f"No atomic coordinates found in structure file: {path.name}")

    chains_map: OrderedDict[str, list[dict[str, Any]]] = OrderedDict()
    chain_order: dict[str, int] = {}
    protein_heavy: list[dict[str, Any]] = []
    seen_res: set[tuple[str, str]] = set()
    ligands_raw: list[dict[str, Any]] = []
    het_coords: list[tuple[float, float, float]] = []
    b_values: list[float] = []

    for rec in records:
        elem = rec["elem"]
        if elem in _HYDROGEN_ELEMS:
            continue
        if rec["group"] == "ATOM":
            cid = rec["chain"]
            c_idx = chain_order.setdefault(cid, len(chain_order))
            if rec["comp"].upper() not in _WATER_RESNAMES:
                protein_heavy.append(
                    {
                        "x": rec["x"],
                        "y": rec["y"],
                        "z": rec["z"],
                        "elem": elem or "C",
                        "comp": rec["comp"],
                        "chain_idx": c_idx,
                        "b_factor": rec["b_factor"],
                    }
                )
        if rec["group"] == "ATOM" and rec["atom"] in _BACKBONE_ATOMS:
            key = (rec["chain"], rec["seq_id"])
            if key in seen_res:
                continue
            seen_res.add(key)
            chains_map.setdefault(rec["chain"], []).append(
                {
                    "seq_id": rec["seq_id"],
                    "name": rec["comp"],
                    "x": rec["x"],
                    "y": rec["y"],
                    "z": rec["z"],
                    "b_factor": round(rec["b_factor"], 2),
                    "hydro": round(_KD_HYDRO.get(rec["comp"].upper(), 0.45), 2),
                }
            )
            b_values.append(rec["b_factor"])
        elif rec["group"] == "HETATM" and rec["comp"].upper() not in _WATER_RESNAMES:
            het_coords.append((rec["x"], rec["y"], rec["z"]))
            if len(ligands_raw) < _MAX_LIGAND_ATOMS:
                ligands_raw.append(
                    {
                        "chain": rec["chain"],
                        "res_name": rec["comp"],
                        "atom": rec["atom"],
                        "element": elem or "C",
                        "x": rec["x"],
                        "y": rec["y"],
                        "z": rec["z"],
                    }
                )

    # Small molecules or structures without CA/P backbone: render heavy atoms directly.
    if not chains_map and not ligands_raw:
        for rec in records:
            if rec["elem"] in _HYDROGEN_ELEMS or rec["comp"].upper() in _WATER_RESNAMES:
                continue
            if len(ligands_raw) >= _MAX_LIGAND_ATOMS:
                break
            ligands_raw.append(
                {
                    "chain": rec["chain"],
                    "res_name": rec["comp"],
                    "atom": rec["atom"],
                    "element": rec["elem"] or "C",
                    "x": rec["x"],
                    "y": rec["y"],
                    "z": rec["z"],
                }
            )

    # Point-grid surfaces (e.g. Cyscore CurvatureSurface where grid vertices use element 'H'):
    if not chains_map and not ligands_raw and records:
        stride = max(1, (len(records) + _MAX_LIGAND_ATOMS - 1) // _MAX_LIGAND_ATOMS)
        for rec in records[::stride][:_MAX_LIGAND_ATOMS]:
            b_values.append(rec["b_factor"])
            ligands_raw.append(
                {
                    "chain": rec["chain"],
                    "res_name": rec["comp"],
                    "atom": rec["atom"],
                    "element": "C",
                    "x": rec["x"],
                    "y": rec["y"],
                    "z": rec["z"],
                }
            )

    coords: list[tuple[float, float, float]] = [
        (r["x"], r["y"], r["z"]) for res_list in chains_map.values() for r in res_list
    ] + [(a["x"], a["y"], a["z"]) for a in ligands_raw]

    if not coords:
        raise ValueError(f"No displayable backbone or ligand atoms found in: {path.name}")

    count = len(coords)
    cx = sum(p[0] for p in coords) / count
    cy = sum(p[1] for p in coords) / count
    cz = sum(p[2] for p in coords) / count

    radius_sq = 1.0
    chains_out: list[dict[str, Any]] = []
    residue_count = 0
    for cid, res_list in chains_map.items():
        centered_res = []
        for r in res_list:
            dx = r["x"] - cx
            dy = r["y"] - cy
            dz = r["z"] - cz
            radius_sq = max(radius_sq, dx * dx + dy * dy + dz * dz)
            centered_res.append(
                {
                    "seq_id": r["seq_id"],
                    "name": r["name"],
                    "x": round(dx, 3),
                    "y": round(dy, 3),
                    "z": round(dz, 3),
                    "b_factor": r["b_factor"],
                    "hydro": r["hydro"],
                }
            )
        residue_count += len(centered_res)
        chains_out.append({"id": cid, "residues": centered_res})

    surface_atoms, surface_area_a2 = _compute_surface_atoms_and_sasa(protein_heavy, cx, cy, cz)

    ligands_out: list[dict[str, Any]] = []
    for a in ligands_raw:
        dx = a["x"] - cx
        dy = a["y"] - cy
        dz = a["z"] - cz
        radius_sq = max(radius_sq, dx * dx + dy * dy + dz * dz)
        ligands_out.append(
            {
                "chain": a["chain"],
                "res_name": a["res_name"],
                "atom": a["atom"],
                "element": a["element"],
                "x": round(dx, 3),
                "y": round(dy, 3),
                "z": round(dz, 3),
            }
        )

    bound_pts: list[tuple[float, float, float]] = (
        [(a["x"], a["y"], a["z"]) for a in protein_heavy] if protein_heavy else coords
    )
    bmin = [
        round(min(p[0] for p in bound_pts), 3),
        round(min(p[1] for p in bound_pts), 3),
        round(min(p[2] for p in bound_pts), 3),
    ]
    bmax = [
        round(max(p[0] for p in bound_pts), 3),
        round(max(p[1] for p in bound_pts), 3),
        round(max(p[2] for p in bound_pts), 3),
    ]
    lig_centroid = (
        [
            round(sum(p[0] for p in het_coords) / len(het_coords), 3),
            round(sum(p[1] for p in het_coords) / len(het_coords), 3),
            round(sum(p[2] for p in het_coords) / len(het_coords), 3),
        ]
        if het_coords
        else None
    )

    return {
        "title": title or path.stem,
        "atom_count": len(records),
        "residue_count": residue_count,
        "radius": round(max(1.0, sqrt(radius_sq)), 3),
        "centroid": [round(cx, 3), round(cy, 3), round(cz, 3)],
        "protein_bounds_min": bmin,
        "protein_bounds_max": bmax,
        "ligand_centroid": lig_centroid,
        "min_b": round(min(b_values), 2) if b_values else 0.0,
        "max_b": round(max(b_values), 2) if b_values else 0.0,
        "ligand_names": sorted({a["res_name"] for a in ligands_out}),
        "chains": chains_out,
        "ligands": ligands_out,
        "bonds": [[a, b] for a, b in explicit_bonds],
        "surface_atoms": surface_atoms,
        "surface_area_a2": surface_area_a2,
    }


def _parse_fasta_records(lines: list[str]) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    cur_id: str | None = None
    cur_desc = ""
    chunks: list[str] = []
    for raw in lines:
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, cur_desc, "".join(chunks)))
            header = s[1:].strip()
            if header:
                cur_id = header.split()[0]
                cur_desc = header[len(cur_id) :].strip(" |\t-")
            else:
                cur_id = f"seq_{len(records) + 1}"
                cur_desc = ""
            chunks = []
        elif cur_id is not None:
            chunks.append(s)
    if cur_id is not None:
        records.append((cur_id, cur_desc, "".join(chunks)))
    return records


def _parse_stockholm_records(lines: list[str]) -> list[tuple[str, str, str]]:
    seqs: OrderedDict[str, list[str]] = OrderedDict()
    descs: dict[str, str] = {}
    for raw in lines:
        s = raw.strip()
        if not s:
            continue
        if s.startswith("#=GS "):
            gs_parts = s.split(None, 3)
            if len(gs_parts) == 4 and gs_parts[2] == "DE":
                descs[gs_parts[1]] = gs_parts[3].strip()
            continue
        if s.startswith("#"):
            continue
        if s == "//":
            break
        parts = s.split(None, 1)
        if len(parts) == 2:
            seqs.setdefault(parts[0], []).append(parts[1].strip())
    return [(k, descs.get(k, ""), "".join(v)) for k, v in seqs.items()]


def _parse_clustal_records(lines: list[str]) -> list[tuple[str, str, str]]:
    seqs: OrderedDict[str, list[str]] = OrderedDict()
    for raw in lines[1:]:
        if not raw.strip():
            continue
        # Clustal consensus lines start with whitespace and contain only [*:. ] symbols.
        if raw[0].isspace():
            continue
        parts = raw.split()
        if len(parts) >= 2:
            seq_id = parts[0]
            frag = parts[1]
            seqs.setdefault(seq_id, []).append(frag)
    return [(k, "", "".join(v)) for k, v in seqs.items()]


def parse_alignment_file(
    path: Path,
    max_seqs: int = 300,
    max_cols: int = 4000,
) -> dict[str, Any]:
    """Parse FASTA, Stockholm (.sto), or Clustal (.aln) sequences into viewer JSON."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    suffix = path.suffix.lower()

    first_nonempty = next((ln.strip() for ln in lines if ln.strip()), "")
    if suffix == ".sto" or first_nonempty.startswith("# STOCKHOLM"):
        fmt = "stockholm"
        raw_records = _parse_stockholm_records(lines)
    elif first_nonempty.startswith(">") or suffix in {".fasta", ".fa", ".afa", ".faa", ".fna"}:
        fmt = "fasta"
        raw_records = _parse_fasta_records(lines)
    elif suffix == ".aln" or first_nonempty.upper().startswith(("CLUSTAL", "MUSCLE", "PROBCONS", "T-COFFEE")):
        fmt = "clustal"
        raw_records = _parse_clustal_records(lines)
    else:
        fmt = "fasta"
        raw_records = _parse_fasta_records(lines)

    if not raw_records:
        raise ValueError(f"No sequences found in alignment file: {path.name}")

    total_sequences = len(raw_records)
    total_columns = max((len(seq) for _, _, seq in raw_records), default=0)

    lengths = {len(seq) for _, _, seq in raw_records}
    has_gaps = any("-" in seq or "." in seq for _, _, seq in raw_records)
    is_aligned = total_sequences > 1 and (len(lengths) == 1 or has_gaps)

    shown_raw = raw_records[:max_seqs]
    shown_cols = min(total_columns, max_cols)
    sequences_out: list[dict[str, str]] = []
    for seq_id, desc, seq in shown_raw:
        clipped = seq[:shown_cols]
        if is_aligned and len(clipped) < shown_cols:
            clipped = clipped + "-" * (shown_cols - len(clipped))
        sequences_out.append({"id": seq_id, "description": desc, "seq": clipped})

    num_shown = len(sequences_out)
    consensus_chars: list[str] = []
    conservation: list[float] = []
    for col in range(shown_cols):
        counts: Counter[str] = Counter()
        for entry in sequences_out:
            s = entry["seq"]
            if col < len(s):
                ch = s[col].upper()
                if ch not in ("-", ".", " "):
                    counts[ch] += 1
        if not counts:
            consensus_chars.append("-")
            conservation.append(0.0)
        else:
            top_ch, top_count = counts.most_common(1)[0]
            consensus_chars.append(top_ch)
            conservation.append(round(top_count / max(1, num_shown), 2))

    return {
        "format": fmt,
        "total_sequences": total_sequences,
        "total_columns": total_columns,
        "is_aligned": is_aligned,
        "truncated_seqs": total_sequences > max_seqs,
        "truncated_cols": total_columns > max_cols,
        "consensus": "".join(consensus_chars),
        "conservation": conservation,
        "sequences": sequences_out,
    }
