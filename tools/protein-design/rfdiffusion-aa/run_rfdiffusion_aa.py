"""RFdiffusion All-Atom ligand-conditioned backbone generation wrapper."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

_WATER_RES = {"HOH", "WAT", "DOD", "H2O", "SOL"}
_WEIGHTS_URL = "http://files.ipd.uw.edu/pub/RF-All-Atom/weights/RFDiffusionAA_paper_weights.pt"


def _detect_ligand_resname(pdb_path: Path) -> str | None:
    """Return the first non-water HETATM residue name from a PDB file."""
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line[:6].strip().upper() == "HETATM" and len(line) >= 20:
            resname = line[17:20].strip().upper()
            if resname and resname not in _WATER_RES:
                return resname
    return None


def _format_contigs_override(raw: str) -> str:
    """Normalize user contig text into Hydra list syntax like ['40-60,A45-47,40-60']."""
    cleaned = raw.strip()
    if cleaned.startswith("[") and cleaned.endswith("]"):
        return cleaned
    parts = [p.strip().strip("'\"") for p in cleaned.split() if p.strip()]
    if not parts:
        parts = ["120-120"]
    inner = ",".join(f"'{p}'" for p in parts)
    return f"[{inner}]"


def _download_file(url: str, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "LocalBiolab/1.0"})
    with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:
        shutil.copyfileobj(resp, out)
    tmp.replace(dst)


def _ensure_rfdiffusion_aa_repo() -> tuple[Path, Path]:
    cache_root = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "rfdiffusion_aa"
    run_py = cache_root / "run_inference.py"
    if not run_py.is_file():
        cache_root.parent.mkdir(parents=True, exist_ok=True)
        if cache_root.exists():
            shutil.rmtree(cache_root)
        res = subprocess.run(
            [
                "git",
                "clone",
                "--depth",
                "1",
                "--recurse-submodules",
                "https://github.com/baker-laboratory/rf_diffusion_all_atom.git",
                str(cache_root),
            ],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0 or not run_py.is_file():
            raise RuntimeError(
                f"Failed cloning baker-laboratory/rf_diffusion_all_atom: {res.stderr.strip() or res.stdout.strip()}"
            )

    weights = cache_root / "weights" / "RFDiffusionAA_paper_weights.pt"
    if not weights.is_file():
        _download_file(_WEIGHTS_URL, weights)

    # Guard against SciPy >= 1.12 ValueError on singular ligand atom frames in get_next_frames()
    utils_py = cache_root / "inference" / "utils.py"
    if utils_py.is_file():
        utils_txt = utils_py.read_text(encoding="utf-8")
        old_block = (
            "    R_0 = scipy_R.from_matrix(rf2aa.tensor_util.assert_squeeze(R_0).numpy())\n"
            "    R_t = scipy_R.from_matrix(rf2aa.tensor_util.assert_squeeze(R_t).numpy())"
        )
        new_block = (
            "    _r0_arr = rf2aa.tensor_util.assert_squeeze(R_0).numpy().copy()\n"
            "    _rt_arr = rf2aa.tensor_util.assert_squeeze(R_t).numpy().copy()\n"
            "    for _arr in (_r0_arr, _rt_arr):\n"
            "        _bad = np.linalg.det(_arr) <= 1e-6\n"
            "        if np.any(_bad):\n"
            "            _arr[_bad] = np.eye(3)\n"
            "    R_0 = scipy_R.from_matrix(_r0_arr)\n"
            "    R_t = scipy_R.from_matrix(_rt_arr)"
        )
        if old_block in utils_txt:
            utils_py.write_text(utils_txt.replace(old_block, new_block, 1), encoding="utf-8")

    return cache_root, weights


def _score_design_pdb(pdb_path: Path) -> dict[str, int]:
    """Count residues, ligand heavy-atom contacts (<= 5.0 A), and severe clashes (< 2.0 A)."""
    ca_residues: set[tuple[str, str]] = set()
    prot_heavy: list[tuple[float, float, float]] = []
    lig_heavy: list[tuple[float, float, float]] = []

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6].strip().upper()
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        atom_name = line[12:16].strip()
        if atom_name.upper().startswith("H"):
            continue
        resname = line[17:20].strip().upper()
        if resname in _WATER_RES:
            continue
        chain = line[21].strip() or "A"
        resseq = line[22:26].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        if rec == "ATOM":
            prot_heavy.append((x, y, z))
            if atom_name == "CA":
                ca_residues.add((chain, resseq))
        else:
            lig_heavy.append((x, y, z))

    contacts_5a = 0
    clashes_2a = 0
    for px, py, pz in prot_heavy:
        for lx, ly, lz in lig_heavy:
            d2 = (px - lx) ** 2 + (py - ly) ** 2 + (pz - lz) ** 2
            if d2 <= 25.0:
                contacts_5a += 1
            if d2 < 4.0:
                clashes_2a += 1
    return {
        "residues": len(ca_residues),
        "ligand_atoms": len(lig_heavy),
        "pocket_contacts_5a": contacts_5a,
        "clashes_lt_2a": clashes_2a,
    }


def _convert_ligand_to_pdb(ligand_path: Path, out_pdb: Path, resname: str = "LIG") -> Path:
    """Convert an SDF/MOL2/PDBQT ligand file into a clean HETATM PDB via OpenBabel."""
    raw_clean = "".join(ch for ch in resname.strip().upper() if ch.isalnum())
    clean_resn = "LIG" if (not raw_clean or raw_clean in ("AUTO", "NONE", "OFF", "FALSE")) else raw_clean[:3]
    resn_field = f"{clean_resn:>3s}"
    tmp_pdb = out_pdb.with_suffix(".raw.pdb")
    res = subprocess.run(
        ["obabel", str(ligand_path), "-O", str(tmp_pdb), "-d"],
        capture_output=True,
        text=True,
        check=False,
    )
    src_text = tmp_pdb.read_text(encoding="utf-8", errors="ignore") if tmp_pdb.is_file() else ""
    tmp_pdb.unlink(missing_ok=True)
    if res.returncode != 0 or not src_text.strip():
        src_text = ligand_path.read_text(encoding="utf-8", errors="ignore")

    het_lines: list[str] = []
    serial = 0
    for ln in src_text.splitlines():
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
        raise ValueError(f"Could not extract ligand heavy atoms from {ligand_path.name}")
    out_pdb.write_text("\n".join(het_lines) + "\nEND\n", encoding="utf-8")
    return out_pdb


def main() -> int:
    parser = argparse.ArgumentParser(description="Run RFdiffusion All-Atom pocket generation.")
    parser.add_argument("--input-pdb", default="")
    parser.add_argument("--ligand-file", default="")
    parser.add_argument("--best-out", required=True)
    parser.add_argument("--all-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--ligand", default="auto")
    parser.add_argument("--contigs", default="120-120")
    parser.add_argument("--num-designs", type=int, default=2)
    parser.add_argument("--diffuser-t", type=int, default=50)
    parser.add_argument("--deterministic", default="true")
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    lig_code = args.ligand.strip().upper()
    in_pdb_raw = args.input_pdb.strip()
    lig_raw = args.ligand_file.strip()
    in_pdb_src: Path | None = (
        Path(in_pdb_raw).resolve() if (in_pdb_raw and Path(in_pdb_raw).is_file()) else None
    )
    lig_src: Path | None = (
        Path(lig_raw).resolve() if (lig_raw and Path(lig_raw).is_file()) else None
    )
    if in_pdb_src is None and lig_src is None:
        raise ValueError("Provide an Input Complex PDB or connect a Standalone Ligand (SDF/MOL2/PDBQT).")

    deterministic = str(args.deterministic).strip().lower() in ("1", "true", "yes")
    contigs_override = _format_contigs_override(args.contigs)

    repo_dir, weights_path = _ensure_rfdiffusion_aa_repo()

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    se3_dir = repo_dir / "env" / "SE3Transformer"
    py_paths = [str(repo_dir)]
    if se3_dir.is_dir():
        py_paths.append(str(se3_dir))
    if env.get("PYTHONPATH"):
        py_paths.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(py_paths)
    env["DGLBACKEND"] = "pytorch"

    if args.compute_device == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory(prefix="rfdaa_") as tmp:
        tmp_dir = Path(tmp)
        if in_pdb_src is not None:
            in_pdb = in_pdb_src
        else:
            assert lig_src is not None
            in_pdb = _convert_ligand_to_pdb(
                lig_src,
                tmp_dir / "standalone_ligand.pdb",
                resname=(lig_code if lig_code and lig_code != "AUTO" else "LIG"),
            )

        if not lig_code or lig_code == "AUTO":
            detected = _detect_ligand_resname(in_pdb)
            if not detected:
                raise ValueError(
                    f"No non-water HETATM ligand found in {in_pdb.name}. Supply a complex PDB or set ligand_resname."
                )
            lig_code = detected

        out_prefix = tmp_dir / "designs" / "sample"
        out_prefix.parent.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(repo_dir / "run_inference.py"),
            f"inference.deterministic={str(deterministic)}",
            f"diffuser.T={max(15, args.diffuser_t)}",
            f"inference.output_prefix={out_prefix}",
            f"inference.input_pdb={in_pdb}",
            f"contigmap.contigs={contigs_override}",
            f"inference.ligand={lig_code}",
            f"inference.num_designs={max(1, args.num_designs)}",
            f"inference.ckpt_path={weights_path}",
        ]

        actual_device = "cpu" if args.compute_device == "cpu" else "gpu"
        res = subprocess.run(cmd, cwd=repo_dir, env=env, capture_output=True, text=True)
        err_lower = f"{res.stderr}\n{res.stdout}".lower()
        gpu_err = any(
            tok in err_lower
            for tok in ("cuda", "no kernel image", "not compatible", "cublas", "cudnn", "out of memory")
        )
        if res.returncode != 0 and (args.compute_device == "auto" or (args.compute_device == "gpu" and gpu_err)):
            # Retry on CPU if CUDA kernel/VRAM/architecture (e.g. Blackwell sm_120 on PyTorch 2.2) failed
            print(
                "[rfdiffusion-aa] GPU/CUDA unavailable or unsupported on host "
                "(PyTorch 2.2 lacks Blackwell sm_120 kernels); falling back to CPU — "
                "consider lowering diffusion_steps (15-25) and num_designs (1) for faster CPU runs.",
                file=sys.stderr,
            )
            env_cpu = dict(env)
            env_cpu["CUDA_VISIBLE_DEVICES"] = ""
            res_cpu = subprocess.run(cmd, cwd=repo_dir, env=env_cpu, capture_output=True, text=True)
            if res_cpu.returncode == 0:
                res = res_cpu
                actual_device = "cpu (fallback)"
            else:
                raise RuntimeError(
                    f"RFdiffusionAA failed on both GPU and CPU fallback.\n"
                    f"GPU STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
                )
        elif res.returncode != 0:
            raise RuntimeError(
                f"RFdiffusionAA failed (exit {res.returncode}):\n"
                f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        pdb_designs = sorted(out_prefix.parent.glob("sample_*.pdb"))
        if not pdb_designs:
            raise RuntimeError("RFdiffusionAA finished without emitting sample_*.pdb designs.")

        scored: list[tuple[Path, dict[str, int]]] = [
            (p, _score_design_pdb(p)) for p in pdb_designs
        ]
        scored.sort(key=lambda item: (item[1]["clashes_lt_2a"], -item[1]["pocket_contacts_5a"]))

        best_out = Path(args.best_out)
        all_out = Path(args.all_out)
        table_out = Path(args.table_out)
        summary_out = Path(args.summary_out)
        for p in (best_out, all_out, table_out, summary_out):
            p.parent.mkdir(parents=True, exist_ok=True)

        shutil.copy2(scored[0][0], best_out)

        multi_lines: list[str] = []
        tsv_lines: list[str] = ["design_id\tresidues\tligand_atoms\tpocket_contacts_5a\tclashes_lt_2a"]
        for idx, (p, metrics) in enumerate(scored, start=1):
            multi_lines.append(f"MODEL     {idx:4d}")
            for ln in p.read_text(encoding="utf-8", errors="ignore").splitlines():
                if not ln.startswith(("MODEL", "ENDMDL", "END")):
                    multi_lines.append(ln)
            multi_lines.append("ENDMDL")
            tsv_lines.append(
                f"{p.stem}\t{metrics['residues']}\t{metrics['ligand_atoms']}\t"
                f"{metrics['pocket_contacts_5a']}\t{metrics['clashes_lt_2a']}"
            )
        multi_lines.append("END")

        all_out.write_text("\n".join(multi_lines) + "\n", encoding="utf-8")
        table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

        summary = {
            "ligand_resname": lig_code,
            "contigs": contigs_override,
            "num_designs": len(scored),
            "diffusion_steps": args.diffuser_t,
            "compute_device": actual_device,
            "best_design": scored[0][0].name,
            "best_metrics": scored[0][1],
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
