"""Run RosettaCommons RFdiffusion3 (rc-foundry[rfd3]) with automatic cu128 Blackwell GPU support."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

_WATER_RESNAMES = {"HOH", "DOD", "WAT"}
_CACHE_DIR = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "rfdiffusion3"
_CKPT_DIR = _CACHE_DIR / "checkpoints"


def _detect_ligand_resname(path: Path) -> str | None:
    """Return the first non-water hetero ligand residue name in a PDB or mmCIF file."""
    suf = path.suffix.lower()
    if suf in (".cif", ".mmcif"):
        from Bio.PDB import MMCIFParser

        parser = MMCIFParser(QUIET=True)
        struct = parser.get_structure("inp", str(path))
        for model in struct:
            for chain in model:
                for res in chain:
                    hetflag = res.id[0]
                    resn = res.get_resname().strip().upper()
                    if hetflag != " " and resn and resn not in _WATER_RESNAMES:
                        return resn
        return None

    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("HETATM") and len(line) >= 20:
            resn = line[17:20].strip().upper()
            if resn and resn not in _WATER_RESNAMES:
                return resn
    return None


def _normalize_resname(raw: str, default: str = "UNL") -> str:
    clean = "".join(ch for ch in raw.strip().upper() if ch.isalnum())
    if not clean or clean in ("AUTO", "NONE", "OFF", "FALSE"):
        return default
    return clean[:3]


def _ligand_file_to_pdb(ligand_path: Path, out_pdb: Path, resname: str = "UNL") -> tuple[Path, str]:
    """Convert a standalone SDF/MOL2/MOL/PDBQT/PDB ligand into a HETATM PDB for RFD3."""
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
        xyz = ln[30:54]
        het_lines.append(
            f"HETATM{serial:5d} {atom_name:<4s} {resn_field} L   1    {xyz}  1.00  0.00          {elem.upper():>2s}"
        )
    if not het_lines:
        raise ValueError(f"No ligand heavy atoms found in {ligand_path.name}")
    out_pdb.write_text("\n".join(het_lines) + "\nEND\n", encoding="utf-8")
    return out_pdb, resn


def _build_rfd3_spec(
    contigs: str,
    input_path: Path | None,
    ligand: str,
) -> dict[str, dict[str, str]]:
    """Build an inputs.json payload accepted by `rfd3 design`."""
    spec: dict[str, str] = {"contig": contigs.strip() or "120-120"}
    if input_path is not None:
        spec["input"] = str(input_path)
        lig = ligand.strip()
        if lig and lig.lower() not in ("none", "off", "false"):
            spec["ligand"] = ",".join(part.strip().upper() for part in lig.split(",") if part.strip())
    return {"design_spec": spec}


def _find_cli_binary(name: str) -> Path | None:
    candidate = Path(sys.executable).resolve().parent / name
    if candidate.is_file():
        return candidate
    found = shutil.which(name)
    return Path(found) if found else None


def _has_nvidia_gpu() -> bool:
    smi = shutil.which("nvidia-smi")
    if not smi:
        return False
    res = subprocess.run([smi, "-L"], capture_output=True, text=True, check=False)
    return res.returncode == 0 and bool(res.stdout.strip())


def _ensure_rfd3_installed(use_gpu: bool) -> tuple[Path, Path]:
    """Install rc-foundry[rfd3] (and cu128 PyTorch on NVIDIA GPUs) inside the isolated env."""
    rfd3_bin = _find_cli_binary("rfd3")
    foundry_bin = _find_cli_binary("foundry")
    if rfd3_bin and foundry_bin:
        return rfd3_bin, foundry_bin

    subprocess.run(
        [sys.executable, "-m", "pip", "install", "--quiet", "--upgrade", "pip"],
        check=True,
    )
    if use_gpu and _has_nvidia_gpu():
        # Install CUDA 12.8 wheels first so Blackwell (sm_120) / Ada / Ampere GPUs have native kernels.
        res_torch = subprocess.run(
            [
                sys.executable,
                "-m",
                "pip",
                "install",
                "--quiet",
                "torch",
                "--index-url",
                "https://download.pytorch.org/whl/cu128",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if res_torch.returncode != 0:
            print(
                f"[rfdiffusion3] Warning: cu128 PyTorch pre-install returned {res_torch.returncode}; "
                "continuing with rc-foundry default torch resolution.",
                file=sys.stderr,
            )

    subprocess.run(
        [sys.executable, "-m", "pip", "install", "rc-foundry[rfd3]"],
        check=True,
    )

    rfd3_bin = _find_cli_binary("rfd3")
    foundry_bin = _find_cli_binary("foundry")
    if not rfd3_bin or not foundry_bin:
        raise RuntimeError(
            "rc-foundry[rfd3] installation completed but 'rfd3' or 'foundry' CLI was not found on PATH."
        )
    return rfd3_bin, foundry_bin


def _ensure_rfd3_checkpoints(foundry_bin: Path, env: dict[str, str]) -> Path:
    _CKPT_DIR.mkdir(parents=True, exist_ok=True)
    has_ckpt = any(
        p.is_file() and p.suffix.lower() in (".ckpt", ".pt", ".pth", ".safetensors")
        for p in _CKPT_DIR.rglob("*")
    )
    if not has_ckpt:
        res = subprocess.run(
            [str(foundry_bin), "install", "rfd3", "--checkpoint-dir", str(_CKPT_DIR)],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(
                f"foundry install rfd3 failed (exit {res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )
    return _CKPT_DIR


def _read_cif_text(path: Path) -> str:
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="ignore")


def _cif_text_to_pdb_text(cif_text: str) -> tuple[str, int, int, list[str]]:
    """Convert mmCIF design text to single-char-chain PDB text and collect counts."""
    from Bio.PDB import MMCIFParser, PDBIO

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("rfd3", io.StringIO(cif_text))

    alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"
    used_ids: set[str] = set()
    residues = 0
    ligands: list[str] = []

    for model in structure:
        for chain in list(model.get_chains()):
            if len(chain.id) > 1 or chain.id in used_ids:
                next_id = next((c for c in alpha if c not in used_ids), "A")
                chain.id = next_id
            used_ids.add(chain.id)
            for res in chain:
                if res.id[0] == " ":
                    residues += 1
                else:
                    resn = res.get_resname().strip().upper()
                    if resn and resn not in _WATER_RESNAMES and resn not in ligands:
                        ligands.append(resn)

    buf = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    pdb_io.save(buf)
    return buf.getvalue(), residues, len(ligands), ligands


def main() -> int:
    parser = argparse.ArgumentParser(description="Run RosettaCommons RFdiffusion3 (rfd3 design).")
    parser.add_argument("--input", default="")
    parser.add_argument("--ligand-file", default="")
    parser.add_argument("--best-pdb-out", required=True)
    parser.add_argument("--best-cif-out", required=True)
    parser.add_argument("--all-pdb-out", required=True)
    parser.add_argument("--metrics-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--contigs", default="120-120")
    parser.add_argument("--ligand", default="auto")
    parser.add_argument("--num-designs", type=int, default=2)
    parser.add_argument("--diffusion-steps", type=int, default=50)
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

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

    lig_code = args.ligand.strip()
    if in_path is not None and lig_code.lower() == "auto":
        detected = _detect_ligand_resname(in_path)
        lig_code = detected or "none"

    use_gpu = args.compute_device in ("gpu", "auto")
    rfd3_bin, foundry_bin = _ensure_rfd3_installed(use_gpu=use_gpu)

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    ckpt_dir = _ensure_rfd3_checkpoints(foundry_bin, env)
    env["FOUNDRY_CHECKPOINT_DIRS"] = str(ckpt_dir)

    if args.compute_device == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory(prefix="rfd3_") as tmp:
        tmp_dir = Path(tmp)
        if lig_path is not None:
            converted_lig, conv_resn = _ligand_file_to_pdb(
                lig_path, tmp_dir / "standalone_ligand.pdb", resname=lig_code
            )
            if in_path is None:
                in_path = converted_lig
                if lig_code.lower() in ("auto", "none", ""):
                    lig_code = conv_resn
            elif in_path.suffix.lower() == ".pdb" and _detect_ligand_resname(in_path) is None:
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
                if lig_code.lower() in ("auto", "none", ""):
                    lig_code = conv_resn
        inputs_json = tmp_dir / "inputs.json"
        out_dir = tmp_dir / "out"
        out_dir.mkdir(parents=True, exist_ok=True)
        spec_payload = _build_rfd3_spec(args.contigs, in_path, lig_code)
        inputs_json.write_text(json.dumps(spec_payload, indent=2), encoding="utf-8")

        cmd = [
            str(rfd3_bin),
            "design",
            f"out_dir={out_dir}",
            f"inputs={inputs_json}",
            "n_batches=1",
            f"diffusion_batch_size={max(1, args.num_designs)}",
            f"inference_sampler.num_timesteps={max(4, args.diffusion_steps)}",
        ]

        actual_device = "cpu" if args.compute_device == "cpu" else "gpu"
        res = subprocess.run(cmd, cwd=tmp_dir, env=env, capture_output=True, text=True, check=False)
        err_lower = f"{res.stderr}\n{res.stdout}".lower()
        gpu_err = any(
            tok in err_lower
            for tok in ("cuda", "no kernel image", "not compatible", "cublas", "cudnn", "out of memory")
        )
        if res.returncode != 0 and (args.compute_device == "auto" or (args.compute_device == "gpu" and gpu_err)):
            print(
                "[rfdiffusion3] GPU/CUDA unavailable or unsupported; retrying on CPU.",
                file=sys.stderr,
            )
            env_cpu = dict(env)
            env_cpu["CUDA_VISIBLE_DEVICES"] = ""
            res_cpu = subprocess.run(cmd, cwd=tmp_dir, env=env_cpu, capture_output=True, text=True, check=False)
            if res_cpu.returncode != 0:
                raise RuntimeError(
                    f"RFdiffusion3 failed on GPU and CPU:\nGPU STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
                )
            res = res_cpu
            actual_device = "cpu"
        elif res.returncode != 0:
            raise RuntimeError(
                f"RFdiffusion3 failed (exit {res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        cif_files = sorted(list(out_dir.rglob("*.cif")) + list(out_dir.rglob("*.cif.gz")))
        if not cif_files:
            raise RuntimeError(
                f"RFdiffusion3 finished but produced no .cif designs in {out_dir}.\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        best_pdb_out = Path(args.best_pdb_out).resolve()
        best_cif_out = Path(args.best_cif_out).resolve()
        all_pdb_out = Path(args.all_pdb_out).resolve()
        metrics_out = Path(args.metrics_out).resolve()
        summary_out = Path(args.summary_out).resolve()
        for out_p in (best_pdb_out, best_cif_out, all_pdb_out, metrics_out, summary_out):
            out_p.parent.mkdir(parents=True, exist_ok=True)

        rows: list[dict[str, object]] = []
        multi_models: list[str] = []
        best_pdb_text = ""
        best_cif_text = ""

        for idx, cif_path in enumerate(cif_files, start=1):
            cif_text = _read_cif_text(cif_path)
            pdb_text, n_res, n_lig, lig_names = _cif_text_to_pdb_text(cif_text)
            if idx == 1:
                best_pdb_text = pdb_text
                best_cif_text = cif_text

            body_lines = [ln for ln in pdb_text.splitlines() if ln and not ln.startswith("END")]
            multi_models.append(f"MODEL     {idx:>4}\n" + "\n".join(body_lines) + "\nENDMDL\n")

            meta_stem = cif_path.name.replace(".cif.gz", "").replace(".cif", "")
            meta_json = cif_path.with_name(f"{meta_stem}.json")
            extra_metrics = ""
            if meta_json.is_file():
                try:
                    raw_meta = json.loads(meta_json.read_text(encoding="utf-8"))
                    if isinstance(raw_meta, dict):
                        extra_metrics = json.dumps(
                            {k: v for k, v in list(raw_meta.items())[:8]},
                            separators=(",", ":"),
                        )
                except Exception:
                    extra_metrics = ""

            rows.append(
                {
                    "design_id": meta_stem,
                    "rank": idx,
                    "residues": n_res,
                    "ligand_count": n_lig,
                    "ligands": ",".join(lig_names) if lig_names else "none",
                    "contigs": args.contigs,
                    "diffusion_steps": args.diffusion_steps,
                    "device": actual_device,
                    "extra_metrics": extra_metrics,
                }
            )

        best_pdb_out.write_text(best_pdb_text, encoding="utf-8")
        best_cif_out.write_text(best_cif_text, encoding="utf-8")
        all_pdb_out.write_text("".join(multi_models) + "END\n", encoding="utf-8")

        fieldnames = [
            "design_id",
            "rank",
            "residues",
            "ligand_count",
            "ligands",
            "contigs",
            "diffusion_steps",
            "device",
            "extra_metrics",
        ]
        with metrics_out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

        summary = {
            "tool": "rfdiffusion3",
            "designs_generated": len(rows),
            "contigs": args.contigs,
            "ligand": spec_payload["design_spec"].get("ligand", "none"),
            "diffusion_steps": args.diffusion_steps,
            "device_used": actual_device,
            "checkpoint_dir": str(ckpt_dir),
            "top_design": rows[0],
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
