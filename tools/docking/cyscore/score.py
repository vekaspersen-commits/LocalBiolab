"""Official Cao Lab Cyscore v2.0.3 wrapper with AddH, OpenBabel MOL2 prep, and CurvatureSurface."""

from __future__ import annotations

import argparse
import io
import json
import os
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from collections import OrderedDict
from pathlib import Path
from typing import Any

_CYSCORE_URL = "http://clab.labshare.cn/software/download/CyscorePackage.tar.xz"
_WATER_RESNAMES = frozenset({"HOH", "DOD", "WAT", "H2O"})
_PDBQT_ELEM_MAP = {"OA": "O", "NA": "N", "SA": "S", "HD": "H", "A": "C"}

_TERMS_RE = re.compile(
    r"Hydrophobic\s+([+-]?\d+(?:\.\d+)?)\s+"
    r"Vdw\s+([+-]?\d+(?:\.\d+)?)\s+"
    r"HBond\s+([+-]?\d+(?:\.\d+)?)\s+"
    r"Ent\s+([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
_CYSCORE_RE = re.compile(r"Cyscore\s*=\s*([+-]?\d+(?:\.\d+)?)", re.IGNORECASE)
_ADGPU_META_RE = re.compile(
    r"ADGPU_RANK=(\d+)\s+RUN=(\d+)\s+ENERGY=([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
_CLUSTER_META_RE = re.compile(r"CLUSTER_SIZE=(\d+)/(\d+)", re.IGNORECASE)


def _extract_adgpu_meta(text: str, default_idx: int) -> tuple[int, float | None, str]:
    m_meta = _ADGPU_META_RE.search(text)
    pose_idx = int(m_meta.group(1)) if m_meta else default_idx
    ad_energy = float(m_meta.group(3)) if m_meta else None
    m_cl = _CLUSTER_META_RE.search(text)
    if m_cl:
        cs, tot = int(m_cl.group(1)), int(m_cl.group(2))
        pct = round(100 * cs / max(1, tot))
        cluster_desc = f"{cs}/{tot} runs ({pct}%)"
    else:
        cluster_desc = "1/1"
    return pose_idx, ad_energy, cluster_desc


def split_ligand_models(path: Path, max_poses: int = 0) -> list[dict[str, Any]]:
    """Split multi-pose .pdbqt/.pdb, .sdf, or .mol2 ligand files into individual pose chunks."""
    text = path.read_text(encoding="utf-8", errors="replace")
    ext = path.suffix.lstrip(".").lower() or "mol2"
    cap = None if max_poses <= 0 else max(1, max_poses)
    chunks: list[dict[str, Any]] = []

    if ext in ("pdbqt", "pdb"):
        in_model = False
        cur: list[str] = []
        for raw in text.splitlines():
            st = raw.strip()
            if st.startswith("MODEL"):
                in_model = True
                cur = []
                continue
            if st.startswith("ENDMDL") and in_model:
                if cur:
                    body = "\n".join(cur) + "\n"
                    pose_idx, ad_energy, cluster_desc = _extract_adgpu_meta(body, len(chunks) + 1)
                    chunks.append(
                        {
                            "pose_index": pose_idx,
                            "ext": ext,
                            "content": body,
                            "label": f"{path.name}#pose{pose_idx}",
                            "adgpu_energy_kcal_mol": ad_energy,
                            "cluster_runs": cluster_desc,
                        }
                    )
                in_model = False
                if cap is not None and len(chunks) >= cap:
                    break
                continue
            if in_model:
                cur.append(raw)
        if not chunks and text.strip():
            chunks.append(
                {
                    "pose_index": 1,
                    "ext": ext,
                    "content": text,
                    "label": path.name,
                    "adgpu_energy_kcal_mol": None,
                    "cluster_runs": "1/1",
                }
            )
    elif ext == "sdf":
        for raw_blk in text.split("$$$$"):
            blk = raw_blk.strip("\r\n")
            if blk.strip():
                idx = len(chunks) + 1
                chunks.append(
                    {
                        "pose_index": idx,
                        "ext": "sdf",
                        "content": blk + "\n$$$$\n",
                        "label": f"{path.name}#pose{idx}",
                        "adgpu_energy_kcal_mol": None,
                        "cluster_runs": "1/1",
                    }
                )
                if cap is not None and len(chunks) >= cap:
                    break
    elif ext == "mol2":
        parts = text.split("@<TRIPOS>MOLECULE")
        for part in parts[1:]:
            blk = "@<TRIPOS>MOLECULE" + part
            idx = len(chunks) + 1
            chunks.append(
                {
                    "pose_index": idx,
                    "ext": "mol2",
                    "content": blk,
                    "label": f"{path.name}#pose{idx}",
                    "adgpu_energy_kcal_mol": None,
                    "cluster_runs": "1/1",
                }
            )
            if cap is not None and len(chunks) >= cap:
                break
    else:
        chunks.append(
            {
                "pose_index": 1,
                "ext": ext,
                "content": text,
                "label": path.name,
                "adgpu_energy_kcal_mol": None,
                "cluster_runs": "1/1",
            }
        )

    return chunks or [
        {
            "pose_index": 1,
            "ext": ext,
            "content": text,
            "label": path.name,
            "adgpu_energy_kcal_mol": None,
            "cluster_runs": "1/1",
        }
    ]


def ensure_cyscore_package() -> Path:
    """Return path to extracted CyscorePackage directory, downloading it if needed."""
    override = os.environ.get("CYSCORE_DIR", "").strip()
    pkg_dir = Path(override) if override else Path(sys.prefix) / "share" / "cyscore" / "CyscorePackage"
    cyscore_bin = pkg_dir / "bin" / "Cyscore"
    if cyscore_bin.is_file() and cyscore_bin.stat().st_size > 0:
        return pkg_dir

    pkg_dir.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(_CYSCORE_URL, timeout=60) as resp:
        raw = resp.read()

    base_resolved = pkg_dir.parent.resolve()
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:xz") as tf:
        for member in tf.getmembers():
            target = (base_resolved / member.name).resolve()
            if not target.is_relative_to(base_resolved):
                raise RuntimeError(f"Unsafe tar entry in Cyscore archive: {member.name!r}")
        tf.extractall(base_resolved, filter="data")

    for exe in ("Cyscore", "AddH", "CurvatureSurface", "RotaBond"):
        bin_p = pkg_dir / "bin" / exe
        if bin_p.is_file():
            bin_p.chmod(bin_p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    if not cyscore_bin.is_file():
        raise RuntimeError(f"Cyscore binary missing after extracting {_CYSCORE_URL}")
    return pkg_dir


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


def _normalize_pdb_or_pdbqt_line(line: str, rec: str, serial: int) -> str:
    padded = line.rstrip("\r\n").ljust(79)
    raw_elem = padded[76:79].strip().upper() or "".join(c for c in padded[12:16] if c.isalpha())[:1]
    elem = _PDBQT_ELEM_MAP.get(raw_elem, raw_elem[:2])
    return f"{rec:<6}{serial % 100000:5d}{padded[11:54]}  1.00  0.00          {elem:>2s}"


def split_complex_to_protein_and_ligand(
    path: Path,
    ligand_resname: str = "",
) -> tuple[list[str], list[str], str]:
    """Split a .pdb/.pdbqt/.cif file into protein ATOM lines and selected non-water HETATM ligand lines."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    is_cif = path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:30]
    )

    protein_lines: list[str] = []
    het_groups: OrderedDict[tuple[str, str, str], list[str]] = OrderedDict()

    if is_cif:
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
                    if protein_lines or het_groups:
                        break
                    continue
                alt = get(toks, "_atom_site.label_alt_id", ".").strip()
                if alt not in ("", ".", "?", "A", "1"):
                    continue

                group = get(toks, "_atom_site.group_PDB", "ATOM").strip().upper()
                comp = _first_valid(get(toks, "_atom_site.auth_comp_id"), get(toks, "_atom_site.label_comp_id"), default="UNK")
                if comp.upper() in _WATER_RESNAMES:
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
                elem = _first_valid(get(toks, "_atom_site.type_symbol"), default=atom[:1]).upper()
                serial += 1
                aname = f" {atom:<3}" if len(atom) < 4 else atom[:4]
                pdb_line = (
                    f"{group:<6}{serial % 100000:5d} {aname:4s} {comp[:3]:>3s} {chain:1s}{seq_i:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem[:2]:>2s}"
                )
                if group == "ATOM":
                    protein_lines.append(pdb_line)
                elif group == "HETATM":
                    het_groups.setdefault((chain, comp.upper(), seq_s), []).append(pdb_line)
            if protein_lines or het_groups:
                break
    else:
        serial = 0
        for raw in lines:
            rec = raw[:6].strip().upper()
            if rec == "ENDMDL" and (protein_lines or het_groups):
                break
            if rec not in ("ATOM", "HETATM") or len(raw) < 54:
                continue
            alt = raw[16].strip() if len(raw) > 16 else ""
            if alt not in ("", ".", "?", "A", "1"):
                continue
            comp = raw[17:20].strip().upper() or "UNK"
            if comp in _WATER_RESNAMES:
                continue
            chain = (raw[21].strip() if len(raw) > 21 else "") or "A"
            seq_s = (raw[22:26].strip() if len(raw) > 26 else "") or "1"
            serial += 1
            clean = _normalize_pdb_or_pdbqt_line(raw, rec, serial)
            if rec == "ATOM":
                protein_lines.append(clean)
            else:
                het_groups.setdefault((chain, comp, seq_s), []).append(clean)

    chosen_lines, chosen_label = _pick_het_ligand(het_groups, ligand_resname)
    return protein_lines, chosen_lines, chosen_label


def _pick_het_ligand(
    het_groups: OrderedDict[tuple[str, str, str], list[str]],
    ligand_resname: str = "",
) -> tuple[list[str], str]:
    if not het_groups:
        return [], ""
    target = ligand_resname.strip().upper()
    if target:
        matching = [grp for (_, rname, _), grp in het_groups.items() if rname == target]
        if matching:
            return max(matching, key=len), target
        return [], ""
    if any(rname == "LIG" for (_, rname, _) in het_groups):
        matching = [grp for (_, rname, _), grp in het_groups.items() if rname == "LIG"]
        return max(matching, key=len), "LIG"
    best_key = max(het_groups, key=lambda k: len(het_groups[k]))
    return het_groups[best_key], best_key[1]


def _extract_pdb_block(
    lines: list[str],
    ligand_resname: str = "",
) -> tuple[list[str], list[str], str]:
    protein_lines: list[str] = []
    het_groups: OrderedDict[tuple[str, str, str], list[str]] = OrderedDict()
    serial = 0
    for raw in lines:
        rec = raw[:6].strip().upper()
        if rec not in ("ATOM", "HETATM") or len(raw) < 54:
            continue
        alt = raw[16].strip() if len(raw) > 16 else ""
        if alt not in ("", ".", "?", "A", "1"):
            continue
        comp = raw[17:20].strip().upper() or "UNK"
        if comp in _WATER_RESNAMES:
            continue
        chain = (raw[21].strip() if len(raw) > 21 else "") or "A"
        seq_s = (raw[22:26].strip() if len(raw) > 26 else "") or "1"
        serial += 1
        clean = _normalize_pdb_or_pdbqt_line(raw, rec, serial)
        if rec == "ATOM":
            protein_lines.append(clean)
        else:
            het_groups.setdefault((chain, comp, seq_s), []).append(clean)
    chosen_lines, chosen_label = _pick_het_ligand(het_groups, ligand_resname)
    return protein_lines, chosen_lines, chosen_label


def split_complex_models(
    path: Path,
    ligand_resname: str = "",
    max_poses: int = 0,
) -> tuple[list[str], list[dict[str, Any]]]:
    """Extract protein ATOM lines and 1..N docked/bound ligand PDB chunks from PDB/PDBQT/mmCIF."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    is_cif = path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:30]
    )
    if not is_cif and any(ln.strip().startswith("MODEL") for ln in lines):
        cap = None if max_poses <= 0 else max(1, max_poses)
        protein_lines: list[str] = []
        pose_jobs: list[dict[str, Any]] = []
        in_model = False
        block: list[str] = []
        for raw in lines:
            st = raw.strip()
            if st.startswith("MODEL"):
                in_model = True
                block = []
                continue
            if st.startswith("ENDMDL") and in_model:
                in_model = False
                p_lines, lig_lines, lig_label = _extract_pdb_block(block, ligand_resname)
                if not protein_lines and p_lines:
                    protein_lines = p_lines
                if lig_lines and (cap is None or len(pose_jobs) < cap):
                    blk_txt = "\n".join(block)
                    pose_idx, ad_energy, cluster_desc = _extract_adgpu_meta(blk_txt, len(pose_jobs) + 1)
                    pose_jobs.append(
                        {
                            "pose_index": pose_idx,
                            "ext": "pdb",
                            "content": "\n".join(lig_lines) + "\nEND\n",
                            "label": f"{lig_label} ({path.name}#pose{pose_idx})",
                            "adgpu_energy_kcal_mol": ad_energy,
                            "cluster_runs": cluster_desc,
                        }
                    )
                if cap is not None and len(pose_jobs) >= cap and protein_lines:
                    break
                continue
            if in_model:
                block.append(raw)
        if protein_lines or pose_jobs:
            return protein_lines, pose_jobs

    prot_lines, lig_lines, lig_label = split_complex_to_protein_and_ligand(
        path, ligand_resname=ligand_resname
    )
    jobs: list[dict[str, Any]] = []
    if lig_lines:
        jobs.append(
            {
                "pose_index": 1,
                "ext": "pdb",
                "content": "\n".join(lig_lines) + "\nEND\n",
                "label": f"{lig_label} (extracted from {path.name})",
                "adgpu_energy_kcal_mol": None,
                "cluster_runs": "1/1",
            }
        )
    return prot_lines, jobs


def parse_cyscore_output(stdout: str) -> dict[str, float]:
    """Extract Cyscore total affinity and 4 energy components from CLI stdout."""
    if "not docked" in stdout.lower():
        raise RuntimeError(
            "Cyscore requires an already-docked or co-crystallized complex: the ligand coordinates do not contact "
            "the protein binding pocket. Dock your SMILES ligand first using AutoDock Receptor & Ligand Prep -> "
            "AutoDock-GPU Docking (see the 'Protein-Ligand Docking & Cyscore (GPU)' starter preset), or wire only "
            "a co-crystallized PDB/mmCIF structure into Cyscore."
        )
    m_terms = _TERMS_RE.search(stdout)
    m_total = _CYSCORE_RE.search(stdout)
    if not m_terms or not m_total:
        raise RuntimeError(f"Could not parse Cyscore output from CLI stdout:\n{stdout.strip()}")
    return {
        "cyscore": float(m_total.group(1)),
        "hydrophobic": float(m_terms.group(1)),
        "vdw": float(m_terms.group(2)),
        "hbond": float(m_terms.group(3)),
        "entropy": float(m_terms.group(4)),
    }


def _run(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=str(cwd) if cwd else None, capture_output=True, text=True)


def _interpret_cyscore(score: float) -> str:
    if score <= -7.0:
        return "Strong predicted binding affinity (more negative = tighter predicted binding)"
    if score <= -4.5:
        return "Moderate predicted binding affinity (more negative = tighter predicted binding)"
    return "Weak or borderline predicted binding affinity (more negative = tighter predicted binding)"


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute Cyscore protein-ligand binding affinity.")
    parser.add_argument("--complex", type=Path, required=True)
    parser.add_argument("--ligand", default="")
    parser.add_argument("--ligand-resname", default="")
    parser.add_argument("--add-hydrogens", default="true")
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--generate-surface", default="false")
    parser.add_argument("--max-poses", type=int, default=0)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--surface-out", type=Path, required=True)
    args = parser.parse_args()

    work_dir = args.table_out.parent
    work_dir.mkdir(parents=True, exist_ok=True)

    pkg_dir = ensure_cyscore_package()
    cyscore_bin = pkg_dir / "bin" / "Cyscore"
    addh_bin = pkg_dir / "bin" / "AddH"
    surface_bin = pkg_dir / "bin" / "CurvatureSurface"

    protein_lines, extracted_pose_jobs = split_complex_models(
        args.complex,
        ligand_resname=args.ligand_resname,
        max_poses=args.max_poses,
    )
    if not protein_lines:
        raise RuntimeError(f"No protein ATOM records found in {args.complex}")

    separate_lig = Path(args.ligand.strip()) if args.ligand.strip() else None
    if separate_lig is not None and separate_lig.is_file():
        pose_jobs = split_ligand_models(separate_lig, max_poses=args.max_poses)
    elif extracted_pose_jobs:
        pose_jobs = extracted_pose_jobs
    else:
        raise RuntimeError(
            "No ligand found to score. Either connect a Separate Ligand input (.mol2/.sdf/.pdbqt) "
            "or provide a docked protein-ligand complex containing non-water HETATM records."
        )

    do_addh = str(args.add_hydrogens).strip().lower() in ("true", "1", "yes")
    scored_rows: list[dict[str, Any]] = []
    pose_errors: list[str] = []
    surface_generated = False

    with tempfile.TemporaryDirectory(prefix="cyscore_tmp_") as tmp:
        scratch = Path(tmp)
        prot_raw = scratch / "protein_raw.pdb"
        prot_raw.write_text("\n".join(protein_lines) + "\nEND\n", encoding="utf-8")

        prot_for_cyscore = scratch / "protein_h.pdb"
        if do_addh:
            res_h = _run([str(addh_bin), str(prot_raw.resolve()), str(prot_for_cyscore.resolve())], cwd=pkg_dir / "bin")
            if not prot_for_cyscore.is_file() or prot_for_cyscore.stat().st_size == 0:
                res_ob = _run(["obabel", "-ipdb", str(prot_raw), "-opdb", "-O", str(prot_for_cyscore), "-h", "-p", f"{args.ph:.1f}"])
                if res_ob.returncode != 0 or not prot_for_cyscore.is_file():
                    raise RuntimeError(f"Failed adding hydrogens to protein: {res_h.stderr or res_ob.stderr}")
        else:
            prot_for_cyscore.write_text(prot_raw.read_text(encoding="utf-8"), encoding="utf-8")

        for job in pose_jobs:
            pidx = int(job["pose_index"])
            lig_in = scratch / f"ligand_pose_{pidx}.{job['ext']}"
            lig_in.write_text(job["content"], encoding="utf-8")
            lig_mol2 = scratch / f"ligand_pose_{pidx}_h.mol2"

            ob_cmd = ["obabel", f"-i{job['ext']}", str(lig_in), "-omol2", "-O", str(lig_mol2)]
            if do_addh:
                ob_cmd.extend(["-h", "-p", f"{args.ph:.1f}"])
            res_lig = _run(ob_cmd)
            if res_lig.returncode != 0 or not lig_mol2.is_file() or lig_mol2.stat().st_size == 0:
                detail = res_lig.stderr.strip() or res_lig.stdout.strip() or f"exit code {res_lig.returncode}"
                pose_errors.append(f"Pose {pidx}: OpenBabel MOL2 conversion failed: {detail}")
                continue

            # Official Cyscore v2.0.3 returns exit code 1 even after printing valid scores; validate parsed stdout!
            res_cy = _run([str(cyscore_bin), str(prot_for_cyscore), str(lig_mol2)], cwd=scratch)
            try:
                scores = parse_cyscore_output(res_cy.stdout + "\n" + res_cy.stderr)
            except RuntimeError as exc:
                pose_errors.append(f"Pose {pidx}: {exc}")
                continue

            c_runs = str(job.get("cluster_runs") or "1/1")
            note = f"{_interpret_cyscore(scores['cyscore'])}; cluster={c_runs}"
            scored_rows.append(
                {
                    "pose_index": pidx,
                    "ligand": job["label"],
                    "cluster_runs": c_runs,
                    "adgpu_energy_kcal_mol": job.get("adgpu_energy_kcal_mol"),
                    **scores,
                    "note": note,
                }
            )

        if not scored_rows:
            raise RuntimeError(pose_errors[0] if pose_errors else "Cyscore did not score any ligand poses.")

        scored_rows.sort(key=lambda r: r["cyscore"])
        for rank, row in enumerate(scored_rows, 1):
            row["cyscore_rank"] = rank

        if str(args.generate_surface).strip().lower() in ("true", "1", "yes"):
            res_surf = _run([str(surface_bin), str(prot_for_cyscore), str(args.surface_out.resolve())], cwd=scratch)
            surface_generated = args.surface_out.is_file() and args.surface_out.stat().st_size > 0
            if not surface_generated:
                detail = res_surf.stderr.strip() or res_surf.stdout.strip() or "CurvatureSurface produced no output"
                raise RuntimeError(f"CurvatureSurface failed: {detail}")

    best_row = scored_rows[0]
    args.table_out.parent.mkdir(parents=True, exist_ok=True)
    tsv_lines = [
        "cyscore_rank\tpose_index\treceptor\tligand\tcluster_runs\tadgpu_energy_kcal_mol\tcyscore\thydrophobic\tvdw\thbond\tentropy\tnote"
    ]
    for r in scored_rows:
        ad_str = f"{r['adgpu_energy_kcal_mol']:.3f}" if r["adgpu_energy_kcal_mol"] is not None else "n/a"
        tsv_lines.append(
            f"{r['cyscore_rank']}\t{r['pose_index']}\t{args.complex.name}\t{r['ligand']}\t"
            f"{r['cluster_runs']}\t{ad_str}\t{r['cyscore']:.4f}\t{r['hydrophobic']:.4f}\t"
            f"{r['vdw']:.4f}\t{r['hbond']:.4f}\t{r['entropy']:.4f}\t{r['note']}"
        )
    args.table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    summary: dict[str, Any] = {
        "tool": "Cyscore v2.0.3 (Cao Lab)",
        "citation": "Cao & Li, Bioinformatics 30(12):1674-1680, 2014",
        "receptor": args.complex.name,
        "ligand": best_row["ligand"],
        "cluster_runs": best_row["cluster_runs"],
        "poses_scored": len(scored_rows),
        "hydrogens_added": do_addh,
        "curvature_surface_generated": surface_generated,
        "cyscore": best_row["cyscore"],
        "hydrophobic": best_row["hydrophobic"],
        "vdw": best_row["vdw"],
        "hbond": best_row["hbond"],
        "entropy": best_row["entropy"],
        "interpretation": best_row["note"],
        "poses": scored_rows,
    }
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1)
