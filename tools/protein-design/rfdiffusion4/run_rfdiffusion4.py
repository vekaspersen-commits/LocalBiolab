"""Run RosettaCommons / NVIDIA RFD4-Proteina (RFdiffusion4) joint sequence-structure design."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

_WATER_RESNAMES = {"HOH", "DOD", "WAT", "H2O", "SOL"}
_CACHE_DIR = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "rfdiffusion4"
_HF_HOME = _CACHE_DIR / "hf_home"

_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}


def _normalize_resname(raw: str, default: str = "UNL") -> str:
    clean = "".join(ch for ch in raw.strip().upper() if ch.isalnum())
    if not clean or clean in ("AUTO", "NONE", "OFF", "FALSE"):
        return default
    return clean[:3]


def _ligand_file_to_pdb(ligand_path: Path, out_pdb: Path, resname: str = "UNL") -> tuple[Path, str]:
    """Convert a standalone SDF/MOL2/MOL/PDBQT/PDB ligand into a clean HETATM PDB."""
    resn = _normalize_resname(resname, default="UNL")
    resn_field = f"{resn:>3s}"
    suf = ligand_path.suffix.lower()

    if suf in (".sdf", ".mol2", ".mol"):
        from rdkit import Chem

        mol = None
        if suf == ".sdf":
            mols = [m for m in Chem.SDMolSupplier(str(ligand_path), removeHs=True) if m is not None]
            mol = mols[0] if mols else None
        elif suf == ".mol2":
            mol = Chem.MolFromMol2File(str(ligand_path), removeHs=True)
        else:
            mol = Chem.MolFromMolFile(str(ligand_path), removeHs=True)
        if mol is None:
            raise ValueError(f"Could not parse small-molecule ligand from {ligand_path.name}")
        mol = Chem.RemoveHs(mol)
        if mol.GetNumConformers() == 0:
            raise ValueError(f"Ligand {ligand_path.name} has no 3D coordinates; generate 3D conformers first.")
        elem_counts: dict[str, int] = {}
        for atom in mol.GetAtoms():
            sym = atom.GetSymbol().upper() or "C"
            elem_counts[sym] = elem_counts.get(sym, 0) + 1
            aname = f"{sym}{elem_counts[sym]}"[:4]
            atom_name = f" {aname:<3s}" if len(aname) <= 3 and len(sym) == 1 else f"{aname:<4s}"
            info = Chem.AtomPDBResidueInfo()
            info.SetName(atom_name)
            info.SetResidueName(resn_field)
            info.SetChainId("L")
            info.SetResidueNumber(1)
            info.SetIsHeteroAtom(True)
            atom.SetMonomerInfo(info)
        pdb_block = Chem.MolToPDBBlock(mol)
        lines = [
            ("HETATM" + ln[6:] if ln.startswith("ATOM  ") else ln)
            for ln in pdb_block.splitlines()
            if not ln.startswith("TER")
        ]
        if not any(ln.startswith("HETATM") for ln in lines):
            raise ValueError(f"Converted ligand PDB for {ligand_path.name} contained no atoms.")
        out_pdb.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
        return out_pdb, resn

    het_lines: list[str] = []
    serial = 0
    for ln in ligand_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")) or len(ln) < 54:
            continue
        atom_name = ln[12:16]
        elem = ln[76:78].strip() if len(ln) >= 78 else ""
        if not elem or not elem.isalpha():
            cleaned = "".join(ch for ch in atom_name if ch.isalpha())
            elem = cleaned[:2].capitalize() if cleaned else "C"
        if elem.upper() == "H":
            continue
        serial += 1
        het_lines.append(
            f"HETATM{serial:5d} {atom_name:<4s} {resn_field} L   1    {ln[30:54]}  1.00  0.00          {elem.upper():>2s}"
        )
    if not het_lines:
        raise ValueError(f"No ligand heavy atoms found in {ligand_path.name}")
    out_pdb.write_text("\n".join(het_lines) + "\nEND\n", encoding="utf-8")
    return out_pdb, resn


def _ligand_file_to_cif(ligand_path: Path, out_cif: Path, resname: str = "UNL") -> tuple[Path, str]:
    """Convert a standalone ligand (.sdf/.mol2/.mol/.pdb/.pdbqt) to mmCIF for RFdiffusion4."""
    import numpy as np
    from atomworks.io.utils.io_utils import to_cif_file

    resn = (resname or "").strip().upper()
    if not resn or resn in {"AUTO", "NONE"}:
        resn = "UNL"
    resn = resn[:3]

    suffix = ligand_path.suffix.lower()
    if suffix in {".sdf", ".mol2", ".mol"}:
        from atomworks.io.tools.rdkit import atom_array_from_rdkit
        from rdkit import Chem
        from rdkit.Chem import AllChem

        if suffix == ".mol2":
            mol = Chem.MolFromMol2File(str(ligand_path), removeHs=False)
        else:
            mol = next((m for m in Chem.SDMolSupplier(str(ligand_path), removeHs=False) if m is not None), None)
        if mol is None:
            raise RuntimeError(f"Could not read small molecule from {ligand_path}")
        if mol.GetNumConformers() == 0:
            mol_h = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol_h, AllChem.ETKDGv3())
            AllChem.UFFOptimizeMolecule(mol_h)
            mol = mol_h

        aa = atom_array_from_rdkit(mol, set_coord_if_available=True, remove_hydrogens=True)
        counts: dict[str, int] = {}
        atom_names: list[str] = []
        for elem in aa.element:
            sym = str(elem).strip().upper() or "X"
            counts[sym] = counts.get(sym, 0) + 1
            atom_names.append(f"{sym}{counts[sym]}"[:4])
        aa.atom_name = np.array(atom_names, dtype="U6")
    else:
        from atomworks.io.parser import parse

        tmp_pdb = out_cif.with_suffix(".pdb")
        _, resn = _ligand_file_to_pdb(ligand_path, tmp_pdb, resname=resn)
        parsed = parse(str(tmp_pdb))
        aa = parsed["assemblies"]["1"][0]

    aa.res_name = np.full(len(aa), resn, dtype="U5")
    aa.chain_id = np.full(len(aa), "L", dtype="U4")
    aa.res_id = np.ones(len(aa), dtype=int)
    aa.hetero = np.ones(len(aa), dtype=bool)
    to_cif_file(aa, out_cif, include_bonds=True)
    return out_cif, resn


def _ensure_cif_input(in_path: Path, tmp_dir: Path) -> Path:
    """Convert non-CIF inputs (.pdb, etc.) to mmCIF for rfd4-generate."""
    name_low = in_path.name.lower()
    if name_low.endswith((".cif", ".bcif", ".cif.gz", ".cif.zst", ".bcif.gz", ".bcif.zst")):
        return in_path

    from atomworks.io.parser import parse
    from atomworks.io.utils.io_utils import to_cif_file

    parsed = parse(str(in_path))
    aa = parsed["assemblies"]["1"][0]
    out_cif = tmp_dir / f"{in_path.stem}.cif"
    to_cif_file(aa, out_cif, include_bonds=True)
    return out_cif


def _detect_ligand_info(path: Path, preferred_resn: str = "auto") -> tuple[str, int, str] | None:
    """Return (chain_id, resseq, resname) of the matching or first non-water ligand."""
    pref = preferred_resn.strip().upper()
    want_pref = pref not in ("", "AUTO", "NONE", "OFF", "FALSE")
    suf = path.suffix.lower()
    if suf in (".cif", ".mmcif", ".zst"):
        if suf == ".zst":
            return None
        try:
            from Bio.PDB import MMCIFParser

            parser = MMCIFParser(QUIET=True)
            struct = parser.get_structure("inp", str(path))
            for model in struct:
                for chain in model:
                    for res in chain:
                        hetflag, resseq, _ = res.id
                        resn = res.get_resname().strip().upper()
                        if hetflag != " " and resn and resn not in _WATER_RESNAMES:
                            if not want_pref or resn == pref:
                                return (chain.id.strip() or "L", int(resseq), resn)
            return None
        except KeyError:
            from biotite.structure import residue_iter
            from biotite.structure.io.pdbx import CIFFile, get_structure

            cf = CIFFile.read(str(path))
            aa = get_structure(cf, model=1, use_author_fields=False)
            for res_arr in residue_iter(aa):
                if bool(res_arr.hetero[0]):
                    resn = str(res_arr.res_name[0]).strip().upper()
                    if resn and resn not in _WATER_RESNAMES:
                        if not want_pref or resn == pref:
                            return (str(res_arr.chain_id[0]).strip() or "L", int(res_arr.res_id[0]), resn)
            return None

    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("HETATM") and len(line) >= 26:
            resn = line[17:20].strip().upper()
            if resn and resn not in _WATER_RESNAMES:
                if want_pref and resn != pref:
                    continue
                chain_id = line[21].strip() or "L"
                try:
                    resseq = int(line[22:26].strip())
                except ValueError:
                    resseq = 1
                return (chain_id, resseq, resn)
    return None


def _build_rfd4_yaml(
    contigs: str,
    input_path: Path,
    ligand_info: tuple[str, int, str] | None,
    ligand_param: str,
) -> dict[str, dict]:
    """Build a YAML condition specification accepted by `rfd4-generate`."""
    contig_str = contigs.strip() or "120-120"
    spec: dict[str, object] = {"input": str(input_path)}
    lig_disabled = ligand_param.strip().lower() in ("none", "off", "false")

    if "/0" not in contig_str and ligand_info is not None and not lig_disabled:
        lig_chain, lig_resseq, _lig_resn = ligand_info
        spec["contig"] = f"{contig_str}, /0, {lig_chain}{lig_resseq}"
        sel_lig = f"sel('{lig_chain}/*/{lig_resseq}')"
        spec["conditions"] = {
            "C_CRD": {True: [{"select": sel_lig}]},
            "C_SEQ": {True: [{"select": sel_lig}]},
            "C_HOT": {True: [{"select": "is_ligand"}]},
        }
    else:
        spec["contig"] = contig_str
        chains = sorted(set(re.findall(r"(?<![A-Za-z0-9])([A-Za-z])\d+", contig_str)))
        if chains:
            spec["conditions"] = {
                "C_CRDGRP": {1: [{"select": f"sel('{c}/*/*/[N,CA,C,O]')"} for c in chains]},
                "C_SEQ": {True: [{"select": f"sel('{c}')"} for c in chains]},
            }

    return {"design_spec": spec}


def _find_cli_binary(name: str) -> Path | None:
    candidate = Path(sys.executable).resolve().parent / name
    if candidate.is_file():
        return candidate
    found = shutil.which(name)
    return Path(found) if found else None


def _detect_cuda_major() -> int | None:
    smi = shutil.which("nvidia-smi")
    if not smi:
        return None
    res = subprocess.run([smi], capture_output=True, text=True, check=False)
    if res.returncode != 0:
        return None
    m = re.search(r"CUDA Version:\s*(\d+)\.", res.stdout)
    return int(m.group(1)) if m else None


def _ensure_rfd4_installed(use_gpu: bool) -> Path:
    """Install `rfd4-proteina` matched to host CUDA driver inside the isolated Pixi env."""
    rfd4_bin = _find_cli_binary("rfd4-generate")
    if rfd4_bin is not None:
        return rfd4_bin

    cuda_major = _detect_cuda_major() if use_gpu else None
    if cuda_major is not None and cuda_major >= 13:
        pkg = "rfd4-proteina[all-cuda13]"
        torch_idx = "https://download.pytorch.org/whl/cu130"
    elif cuda_major is not None and cuda_major >= 12:
        pkg = "rfd4-proteina[all-cuda12]"
        torch_idx = "https://download.pytorch.org/whl/cu126"
    else:
        pkg = "rfd4-proteina"
        torch_idx = None

    uv_bin = _find_cli_binary("uv")
    if uv_bin is not None:
        cmd = [str(uv_bin), "pip", "install", "--python", sys.executable, pkg]
        if torch_idx:
            cmd.extend(["--extra-index-url", torch_idx])
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            # Fallback without extra-index-url in case uv resolver handles PyPI/nvidia indices directly
            res_fb = subprocess.run(
                [str(uv_bin), "pip", "install", "--python", sys.executable, pkg],
                capture_output=True,
                text=True,
                check=False,
            )
            if res_fb.returncode != 0:
                raise RuntimeError(
                    f"Failed installing {pkg} via uv:\n{res.stderr}\nFALLBACK STDERR:\n{res_fb.stderr}"
                )
    else:
        subprocess.run([sys.executable, "-m", "pip", "install", pkg], check=True)

    rfd4_bin = _find_cli_binary("rfd4-generate")
    if rfd4_bin is None:
        raise RuntimeError(
            f"{pkg} installation finished, but 'rfd4-generate' entrypoint was not found on PATH."
        )
    return rfd4_bin


def _read_cif_text(path: Path) -> str:
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="ignore")


def _cif_text_to_pdb_and_seq(cif_text: str) -> tuple[str, int, int, list[str], str]:
    """Convert mmCIF output to PDB text and extract residue counts, ligands, and protein sequence."""
    try:
        from Bio.PDB import MMCIFParser, PDBIO

        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("rfd4", io.StringIO(cif_text))

        alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"
        used_ids: set[str] = set()
        residues = 0
        ligands: list[str] = []
        chain_seqs: list[str] = []

        for model in structure:
            for chain in list(model.get_chains()):
                if len(chain.id) > 1 or chain.id in used_ids:
                    next_id = next((c for c in alpha if c not in used_ids), "A")
                    chain.id = next_id
                used_ids.add(chain.id)
                aa_chars: list[str] = []
                for res in chain:
                    if res.id[0] == " ":
                        resn = res.get_resname().strip().upper()
                        aa1 = _AA3_TO_1.get(resn)
                        if aa1 is not None:
                            residues += 1
                            aa_chars.append(aa1)
                    else:
                        resn = res.get_resname().strip().upper()
                        if resn and resn not in _WATER_RESNAMES and resn not in ligands:
                            ligands.append(resn)
                if aa_chars:
                    chain_seqs.append("".join(aa_chars))
            break  # First model only for sequence extraction

        buf = io.StringIO()
        pdb_io = PDBIO()
        pdb_io.set_structure(structure)
        pdb_io.save(buf)
        return buf.getvalue(), residues, len(ligands), ligands, ":".join(chain_seqs)
    except KeyError:
        import numpy as np
        from biotite.structure import chain_iter, residue_iter
        from biotite.structure.io.pdb import PDBFile
        from biotite.structure.io.pdbx import CIFFile, get_structure

        cf = CIFFile.read(io.StringIO(cif_text))
        aa = get_structure(cf, model=1, use_author_fields=False)

        alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"
        used_c: set[str] = set()
        chain_map: dict[str, str] = {}
        mapped_cids: list[str] = []
        for cid in aa.chain_id:
            s_cid = str(cid).strip() or "A"
            if s_cid not in chain_map:
                if len(s_cid) == 1 and s_cid not in used_c:
                    chain_map[s_cid] = s_cid
                else:
                    chain_map[s_cid] = next((c for c in alpha if c not in used_c), "A")
                used_c.add(chain_map[s_cid])
            mapped_cids.append(chain_map[s_cid])
        aa.chain_id = np.array(mapped_cids, dtype="U4")

        residues = 0
        ligands: list[str] = []
        chain_seqs: list[str] = []
        for ch_arr in chain_iter(aa):
            aa_chars: list[str] = []
            for res_arr in residue_iter(ch_arr):
                resn = str(res_arr.res_name[0]).strip().upper()
                if not bool(res_arr.hetero[0]):
                    aa1 = _AA3_TO_1.get(resn)
                    if aa1 is not None:
                        residues += 1
                        aa_chars.append(aa1)
                elif resn and resn not in _WATER_RESNAMES and resn not in ligands:
                    ligands.append(resn)
            if aa_chars:
                chain_seqs.append("".join(aa_chars))

        # Truncate 4+ char atom names if needed for strict PDB serialization
        atom_names = [str(n)[:4] for n in aa.atom_name]
        aa.atom_name = np.array(atom_names, dtype="U4")
        buf = io.StringIO()
        pf = PDBFile()
        pf.set_structure(aa)
        pf.write(buf)
        return buf.getvalue(), residues, len(ligands), ligands, ":".join(chain_seqs)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run RFD4-Proteina (RFdiffusion4) co-design.")
    parser.add_argument("--input", default="")
    parser.add_argument("--ligand-file", default="")
    parser.add_argument("--best-pdb-out", required=True)
    parser.add_argument("--best-cif-out", required=True)
    parser.add_argument("--sequences-out", required=True)
    parser.add_argument("--all-pdb-out", required=True)
    parser.add_argument("--metrics-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--contigs", default="120-120")
    parser.add_argument("--ligand", default="auto")
    parser.add_argument("--num-designs", type=int, default=2)
    parser.add_argument("--diffusion-steps", type=int, default=60)
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    import yaml

    in_path: Path | None = None
    if args.input and args.input.strip():
        cand = Path(args.input.strip()).resolve()
        if not cand.is_file():
            raise FileNotFoundError(f"Input structure not found: {cand}")
        in_path = cand

    lig_path: Path | None = None
    if args.ligand_file and args.ligand_file.strip():
        lcand = Path(args.ligand_file.strip()).resolve()
        if lcand.is_file():
            lig_path = lcand

    if in_path is None and lig_path is None:
        raise ValueError(
            "RFdiffusion4 requires either an Input Structure (PDB/mmCIF) or a Standalone Ligand (SDF/MOL2/PDBQT)."
        )

    use_gpu = args.compute_device in ("gpu", "auto")
    rfd4_bin = _ensure_rfd4_installed(use_gpu=use_gpu)

    _HF_HOME.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    env["HF_HOME"] = str(_HF_HOME)

    if args.compute_device == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory(prefix="rfd4_") as tmp:
        tmp_dir = Path(tmp)
        if lig_path is not None:
            if in_path is None:
                converted_cif, conv_resn = _ligand_file_to_cif(
                    lig_path, tmp_dir / "standalone_ligand.cif", resname=args.ligand
                )
                in_path = converted_cif
                lig_info = ("L", 1, conv_resn)
            else:
                converted_lig, conv_resn = _ligand_file_to_pdb(
                    lig_path, tmp_dir / "standalone_ligand.pdb", resname=args.ligand
                )
                if in_path.suffix.lower() == ".pdb" and _detect_ligand_info(in_path, args.ligand) is None:
                    prot_lines = [
                        ln
                        for ln in in_path.read_text(encoding="utf-8", errors="ignore").splitlines()
                        if not ln.startswith(("END", "ENDMDL"))
                    ]
                    lig_lines = [
                        ln
                        for ln in converted_lig.read_text(encoding="utf-8", errors="ignore").splitlines()
                        if ln.startswith(("HETATM", "CONECT"))
                    ]
                    merged_pdb = tmp_dir / "merged_input.pdb"
                    merged_pdb.write_text("\n".join(prot_lines + lig_lines) + "\nEND\n", encoding="utf-8")
                    in_path = merged_pdb
                lig_info = _detect_ligand_info(in_path, args.ligand)
        else:
            assert in_path is not None
            lig_info = _detect_ligand_info(in_path, args.ligand)

        assert in_path is not None
        in_path = _ensure_cif_input(in_path, tmp_dir)
        spec_payload = _build_rfd4_yaml(args.contigs, in_path, lig_info, args.ligand)

        spec_yaml = tmp_dir / "design_spec.yaml"
        spec_yaml.write_text(yaml.safe_dump(spec_payload, sort_keys=False), encoding="utf-8")
        out_dir = tmp_dir / "out"
        out_dir.mkdir(parents=True, exist_ok=True)

        nsteps = max(5, args.diffusion_steps)
        cmd = [
            str(rfd4_bin),
            "inference_experiment=quickstart",
            f"inputs={spec_yaml}",
            f"num_replicates={max(1, args.num_designs)}",
            "batch_size=1",
            f"generation.args.nsteps={nsteps}",
            f"out_dir={out_dir}",
        ]
        if nsteps != 60:
            # Top-level inference.yaml configures a 60-step recycle schedule; clear it for custom nsteps.
            cmd.append("generation.n_recycle_schedule=null")
            if nsteps < 20:
                tail = max(0, (nsteps - 2) // 2)
                cmd.append(f"generation.model.bb_ca.schedule.tail_steps={tail}")
                cmd.append(f"generation.model.local_latents.schedule.tail_steps={tail}")

        actual_device = "cpu" if args.compute_device == "cpu" else "gpu"
        res = subprocess.run(cmd, cwd=tmp_dir, env=env, capture_output=True, text=True, check=False)
        err_lower = f"{res.stderr}\n{res.stdout}".lower()
        gpu_err = any(
            tok in err_lower
            for tok in ("cuda", "no kernel image", "not compatible", "cublas", "cudnn", "out of memory")
        )
        if res.returncode != 0 and (args.compute_device == "auto" or (args.compute_device == "gpu" and gpu_err)):
            print("[rfdiffusion4] GPU/CUDA unavailable or unsupported; retrying on CPU.", file=sys.stderr)
            env_cpu = dict(env)
            env_cpu["CUDA_VISIBLE_DEVICES"] = ""
            res_cpu = subprocess.run(cmd, cwd=tmp_dir, env=env_cpu, capture_output=True, text=True, check=False)
            if res_cpu.returncode != 0:
                raise RuntimeError(
                    f"RFdiffusion4 failed on GPU and CPU:\nGPU STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
                )
            res = res_cpu
            actual_device = "cpu"
        elif res.returncode != 0:
            raise RuntimeError(
                f"RFdiffusion4 failed (exit {res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        samples_root = out_dir / "inference_samples" if (out_dir / "inference_samples").is_dir() else out_dir
        cif_files = sorted(
            [p for p in (list(samples_root.rglob("*.cif")) + list(samples_root.rglob("*.cif.gz"))) if p.is_file()]
        )
        if not cif_files:
            raise RuntimeError(
                f"RFdiffusion4 finished but produced no .cif designs in {out_dir}.\n"
                f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        best_pdb_out = Path(args.best_pdb_out).resolve()
        best_cif_out = Path(args.best_cif_out).resolve()
        seqs_out = Path(args.sequences_out).resolve()
        all_pdb_out = Path(args.all_pdb_out).resolve()
        metrics_out = Path(args.metrics_out).resolve()
        summary_out = Path(args.summary_out).resolve()
        for out_p in (best_pdb_out, best_cif_out, seqs_out, all_pdb_out, metrics_out, summary_out):
            out_p.parent.mkdir(parents=True, exist_ok=True)

        rows: list[dict[str, object]] = []
        multi_models: list[str] = []
        fasta_records: list[str] = []
        best_pdb_text = ""
        best_cif_text = ""

        for idx, cif_path in enumerate(cif_files, start=1):
            cif_text = _read_cif_text(cif_path)
            pdb_text, n_res, n_lig, lig_names, seq_str = _cif_text_to_pdb_and_seq(cif_text)
            if idx == 1:
                best_pdb_text = pdb_text
                best_cif_text = cif_text

            body_lines = [ln for ln in pdb_text.splitlines() if ln and not ln.startswith("END")]
            multi_models.append(f"MODEL     {idx:>4}\n" + "\n".join(body_lines) + "\nENDMDL\n")

            design_stem = cif_path.name.replace(".cif.gz", "").replace(".cif", "")
            if seq_str:
                fasta_records.append(f">{design_stem} rank={idx} length={n_res}\n{seq_str}\n")

            rows.append(
                {
                    "design_id": design_stem,
                    "rank": idx,
                    "residues": n_res,
                    "ligand_count": n_lig,
                    "ligands": ",".join(lig_names) if lig_names else "none",
                    "sequence_preview": seq_str[:32] + ("..." if len(seq_str) > 32 else ""),
                    "contig_spec": str(spec_payload["design_spec"]["contig"]),
                    "diffusion_steps": args.diffusion_steps,
                    "device": actual_device,
                }
            )

        best_pdb_out.write_text(best_pdb_text, encoding="utf-8")
        best_cif_out.write_text(best_cif_text, encoding="utf-8")
        seqs_out.write_text("".join(fasta_records) or ">empty_design\nM\n", encoding="utf-8")
        all_pdb_out.write_text("".join(multi_models) + "END\n", encoding="utf-8")

        fieldnames = [
            "design_id",
            "rank",
            "residues",
            "ligand_count",
            "ligands",
            "sequence_preview",
            "contig_spec",
            "diffusion_steps",
            "device",
        ]
        with metrics_out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

        summary = {
            "tool": "rfdiffusion4",
            "designs_generated": len(rows),
            "contig_spec": str(spec_payload["design_spec"]["contig"]),
            "ligand": lig_info[2] if lig_info else "none",
            "diffusion_steps": args.diffusion_steps,
            "device_used": actual_device,
            "hf_home": str(_HF_HOME),
            "top_design": rows[0],
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
