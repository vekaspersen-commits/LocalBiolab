"""CUDA AutoDock-GPU v1.6 runner, .dlg pose parser, and docked complex PDB exporter."""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path
from typing import Any

_ADGPU_RELEASE_URL = (
    "https://github.com/ccsb-scripps/AutoDock-GPU/releases/download/v1.6/"
    "adgpu-v1.6_linux_x64_cuda12_128wi"
)
_ADGPU_SRC_URL = "https://github.com/ccsb-scripps/AutoDock-GPU/archive/refs/tags/v1.6.tar.gz"
_ENERGY_RE = re.compile(
    r"Estimated\s+Free\s+Energy\s+of\s+Binding\s*=\s*([+-]?\d+(?:\.\d+)?)\s*kcal/mol",
    re.IGNORECASE,
)
_KI_RE = re.compile(
    r"Estimated\s+Inhibition\s+Constant,\s*Ki\s*=\s*([^\[\r\n]+)",
    re.IGNORECASE,
)
_RUN_RE = re.compile(r"Run\s*=\s*(\d+)", re.IGNORECASE)
_PDBQT_ELEM_MAP = {"OA": "O", "NA": "N", "SA": "S", "HD": "H", "HS": "H", "A": "C"}
_WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "H2O"})


def _detect_cuda_compute_cap() -> int | None:
    """Return GPU compute capability integer (e.g. 120 for SM 12.0), or None if unavailable."""
    nvsmi = shutil.which("nvidia-smi") or (
        "/usr/lib/wsl/lib/nvidia-smi" if Path("/usr/lib/wsl/lib/nvidia-smi").is_file() else None
    )
    if not nvsmi:
        return None
    try:
        res = subprocess.run(
            [nvsmi, "--query-gpu=compute_cap", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=5,
            check=True,
        )
        first = res.stdout.strip().splitlines()[0].strip()
        major, _, minor = first.partition(".")
        return int(major) * 10 + int(minor or "0")
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None


def _build_autodock_gpu_for_arch(cap: int, dest_bin: Path) -> Path:
    """Compile AutoDock-GPU v1.6 natively for sm_<cap> (e.g. Blackwell sm_120) and cache it."""
    prefix = Path(sys.prefix)
    nvcc = str(prefix / "bin" / "nvcc") if (prefix / "bin" / "nvcc").is_file() else (shutil.which("nvcc") or "")
    if not nvcc:
        raise RuntimeError(
            f"GPU compute capability sm_{cap} requires compiling AutoDock-GPU, but 'nvcc' is missing in {prefix / 'bin'}. "
            "Reinstall autodock-gpu in Settings/Tools to pull CUDA 12.8+ build dependencies."
        )
    gxx_conda = prefix / "bin" / "x86_64-conda-linux-gnu-g++"
    gxx = str(gxx_conda) if gxx_conda.is_file() else (shutil.which("g++") or "g++")
    make_bin = str(prefix / "bin" / "make") if (prefix / "bin" / "make").is_file() else (shutil.which("make") or "make")

    target_inc = prefix / "targets" / "x86_64-linux" / "include"
    target_lib = prefix / "targets" / "x86_64-linux" / "lib"
    gpu_inc = str(target_inc) if target_inc.is_dir() else str(prefix / "include")
    gpu_lib = str(target_lib) if target_lib.is_dir() else str(prefix / "lib")

    with tempfile.TemporaryDirectory() as tmp:
        with urllib.request.urlopen(_ADGPU_SRC_URL, timeout=60) as resp:
            raw_tgz = resp.read()
        with tarfile.open(fileobj=io.BytesIO(raw_tgz), mode="r:gz") as tf:
            tf.extractall(tmp, filter="data")

        src_dirs = [p for p in Path(tmp).iterdir() if p.is_dir()]
        if not src_dirs:
            raise RuntimeError("AutoDock-GPU source archive extracted without a root directory.")
        src_dir = src_dirs[0]
        (src_dir / "bin").mkdir(parents=True, exist_ok=True)

        env = os.environ.copy()
        env["PATH"] = f"{prefix / 'bin'}:{env.get('PATH', '')}"
        cmd = [
            make_bin,
            "-f",
            "Makefile.Cuda",
            "DEVICE=GPU",
            "NUMWI=128",
            f"TARGETS={cap}",
            f"CUDA_TARGETS=-gencode arch=compute_{cap},code=[sm_{cap},compute_{cap}]",
            f"CUDA_FLAGS=-use_fast_math -gencode arch=compute_{cap},code=[sm_{cap},compute_{cap}] -std=c++17",
            f"NVCC={nvcc}",
            f"CPP={gxx}",
            "GIT_VERSION=v1.6",
            f"GPU_INCLUDE_PATH={gpu_inc}",
            f"GPU_LIBRARY_PATH={gpu_lib}",
            "odock",
        ]
        res = subprocess.run(cmd, cwd=str(src_dir), env=env, capture_output=True, text=True)
        built = src_dir / "bin" / "autodock_gpu_128wi"
        if res.returncode != 0 or not built.is_file():
            detail = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            raise RuntimeError(f"Failed compiling AutoDock-GPU v1.6 for sm_{cap}: {detail}")

        dest_bin.parent.mkdir(parents=True, exist_ok=True)
        tmp_dest = dest_bin.with_suffix(".tmp")
        shutil.copy2(built, tmp_dest)
        tmp_dest.chmod(tmp_dest.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        tmp_dest.replace(dest_bin)
    return dest_bin


def _ensure_autodock_gpu_binary() -> Path:
    """Locate, compile (for SM > 90 such as Blackwell), or download AutoDock-GPU v1.6."""
    prefix_bin = Path(sys.prefix) / "bin"
    cap = _detect_cuda_compute_cap()
    if cap is not None and cap > 90:
        arch_bin = prefix_bin / f"autodock_gpu_128wi_sm{cap}"
        if arch_bin.is_file() and arch_bin.stat().st_size > 0:
            return arch_bin
        return _build_autodock_gpu_for_arch(cap, arch_bin)

    env_bin = prefix_bin / "autodock_gpu_128wi"
    if env_bin.is_file() and env_bin.stat().st_size > 0:
        return env_bin
    for name in ("autodock_gpu_128wi", "autodock_gpu_64wi"):
        found = shutil.which(name)
        if found:
            return Path(found)

    env_bin.parent.mkdir(parents=True, exist_ok=True)
    tmp_bin = env_bin.with_suffix(".tmp")
    with urllib.request.urlopen(_ADGPU_RELEASE_URL, timeout=60) as resp, tmp_bin.open("wb") as fh:
        shutil.copyfileobj(resp, fh)
    tmp_bin.chmod(tmp_bin.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    tmp_bin.replace(env_bin)
    return env_bin


def parse_dlg_poses(dlg_text: str) -> list[dict[str, Any]]:
    """Parse all DOCKED conformations from an AutoDock-GPU .dlg file and sort best-first."""
    poses: list[dict[str, Any]] = []
    in_model = False
    cur_run = 0
    cur_energy: float | None = None
    cur_ki = ""
    cur_lines: list[str] = []

    for raw in dlg_text.splitlines():
        if not raw.startswith("DOCKED:"):
            continue
        inner = raw[7:].lstrip(" ") if raw.startswith("DOCKED: ") else raw[7:]
        stripped = inner.strip()
        if stripped.startswith("MODEL"):
            in_model = True
            cur_run = len(poses) + 1
            cur_energy = None
            cur_ki = ""
            cur_lines = []
            continue
        if stripped.startswith("ENDMDL") and in_model:
            if cur_energy is not None and cur_lines:
                poses.append(
                    {
                        "run_id": cur_run,
                        "binding_energy_kcal_mol": round(cur_energy, 3),
                        "ki": cur_ki,
                        "atom_lines": cur_lines,
                    }
                )
            in_model = False
            continue
        if not in_model:
            continue

        if m_run := _RUN_RE.search(stripped):
            cur_run = int(m_run.group(1))
        if m_e := _ENERGY_RE.search(stripped):
            cur_energy = float(m_e.group(1))
        if m_ki := _KI_RE.search(stripped):
            cur_ki = m_ki.group(1).strip()
        if inner.startswith(("ATOM  ", "HETATM")):
            cur_lines.append(inner.rstrip("\r\n"))

    poses.sort(key=lambda item: item["binding_energy_kcal_mol"])
    return poses


def _pdbqt_line_to_pdb(line: str, force_hetatm_lig: bool = False) -> str:
    padded = line.ljust(79)
    raw_elem = padded[76:79].strip().upper()
    elem = _PDBQT_ELEM_MAP.get(raw_elem, raw_elem[:2])
    if force_hetatm_lig:
        atom_name = padded[12:16]
        coord_part = padded[26:54]
        return f"HETATM{padded[6:12]}{atom_name} LIG Z   1{coord_part}  1.00  0.00          {elem:>2s}"
    return f"{padded[:54]}  1.00  0.00          {elem:>2s}"


def _load_receptor_pdb_lines(receptor_path: Path | None) -> list[str]:
    if receptor_path is None or not receptor_path.is_file():
        return []
    return [
        _pdbqt_line_to_pdb(raw, force_hetatm_lig=False)
        for raw in receptor_path.read_text(encoding="utf-8", errors="replace").splitlines()
        if raw.startswith(("ATOM  ", "HETATM")) and len(raw) >= 54
    ]


def write_docked_complex_pdb(
    pose_atom_lines: list[str],
    receptor_path: Path | None,
    out_path: Path,
) -> None:
    """Merge prepared receptor PDBQT (converted to PDB) + top docked ligand atoms."""
    out_lines = _load_receptor_pdb_lines(receptor_path)
    for line in pose_atom_lines:
        if len(line) >= 54:
            out_lines.append(_pdbqt_line_to_pdb(line, force_hetatm_lig=True))
    out_lines.append("END")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def _extract_atom_coords(atom_lines: list[str]) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    for ln in atom_lines:
        if len(ln) >= 54:
            try:
                coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            except ValueError:
                continue
    return coords


def _pose_rmsd(coords_a: list[tuple[float, float, float]], coords_b: list[tuple[float, float, float]]) -> float:
    n = min(len(coords_a), len(coords_b))
    if n == 0:
        return 0.0
    sq = sum((ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2 for (ax, ay, az), (bx, by, bz) in zip(coords_a[:n], coords_b[:n]))
    return math.sqrt(sq / n)


def cluster_poses_by_rmsd(
    poses: list[dict[str, Any]],
    min_rmsd: float = 2.0,
) -> list[dict[str, Any]]:
    """Group sorted poses within < min_rmsd A into distinct clusters with counts and notes."""
    total_runs = len(poses)
    if total_runs == 0:
        return []
    clusters: list[dict[str, Any]] = []

    for pose in poses:
        coords = _extract_atom_coords(pose["atom_lines"])
        matched: dict[str, Any] | None = None
        if min_rmsd > 0.0:
            for cl in clusters:
                if _pose_rmsd(coords, cl["_rep_coords"]) < min_rmsd:
                    matched = cl
                    break
        if matched is not None:
            matched["cluster_size"] += 1
            matched["_energy_sum"] += pose["binding_energy_kcal_mol"]
        else:
            item = dict(pose)
            item["_rep_coords"] = coords
            item["cluster_size"] = 1
            item["_energy_sum"] = pose["binding_energy_kcal_mol"]
            clusters.append(item)

    result: list[dict[str, Any]] = []
    for cid, cl in enumerate(clusters, 1):
        c_size = int(cl["cluster_size"])
        mean_e = round(float(cl["_energy_sum"]) / max(1, c_size), 3)
        pct = round(100.0 * c_size / max(1, total_runs), 1)
        cl_out = {k: v for k, v in cl.items() if not k.startswith("_")}
        cl_out["cluster_id"] = cid
        cl_out["total_runs"] = total_runs
        cl_out["cluster_share_pct"] = pct
        cl_out["cluster_mean_energy_kcal_mol"] = mean_e
        cl_out["cluster_note"] = f"Represents {c_size} of {total_runs} docking runs ({round(pct)}%)"
        result.append(cl_out)
    return result


def write_multi_complex_pdb(
    selected_poses: list[dict[str, Any]],
    receptor_path: Path | None,
    out_path: Path,
) -> None:
    """Write top N docked protein+ligand complexes as a multi-MODEL PDB file."""
    receptor_lines = _load_receptor_pdb_lines(receptor_path)
    blocks: list[str] = []
    for rank, pose in enumerate(selected_poses, 1):
        csize = pose.get("cluster_size", 1)
        truns = pose.get("total_runs", len(selected_poses))
        blocks.append(f"MODEL        {rank}")
        blocks.append(
            f"REMARK ADGPU_RANK={rank} RUN={pose['run_id']} ENERGY={pose['binding_energy_kcal_mol']:.3f} "
            f"CLUSTER_SIZE={csize}/{truns}"
        )
        blocks.extend(receptor_lines)
        for line in pose["atom_lines"]:
            if len(line) >= 54:
                blocks.append(_pdbqt_line_to_pdb(line, force_hetatm_lig=True))
        blocks.append("ENDMDL")
    blocks.append("END")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(blocks) + "\n", encoding="utf-8")


def _is_hydrogen_line(line: str) -> bool:
    padded = line.ljust(79)
    raw_elem = padded[76:79].strip().upper()
    if raw_elem:
        elem = _PDBQT_ELEM_MAP.get(raw_elem, raw_elem[:2])
        return elem in ("H", "D", "T")
    atom_name = line[12:16].strip().upper()
    return atom_name.startswith("H") or (len(atom_name) >= 2 and atom_name[0].isdigit() and atom_name[1] == "H")


def _extract_heavy_coords(atom_lines: list[str]) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    for ln in atom_lines:
        if len(ln) >= 54 and not _is_hydrogen_line(ln):
            try:
                coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            except ValueError:
                continue
    return coords


def extract_pocket_residues(
    pose_atom_lines: list[str],
    receptor_path: Path | None,
    cutoff_angstrom: float = 4.5,
) -> list[dict[str, Any]]:
    """Identify receptor residues having any heavy atom within cutoff_angstrom of the docked ligand."""
    if receptor_path is None or not receptor_path.is_file():
        return []
    lig_coords = _extract_heavy_coords(pose_atom_lines)
    if not lig_coords:
        return []

    cutoff = max(0.5, float(cutoff_angstrom))
    cutoff_sq = cutoff * cutoff
    res_stats: dict[tuple[str, int, str], dict[str, Any]] = {}

    for raw in receptor_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not raw.startswith("ATOM  ") or len(raw) < 54 or _is_hydrogen_line(raw):
            continue
        resname = raw[17:20].strip().upper() or "UNK"
        if resname in _WATER_RESNAMES:
            continue
        chain = raw[21].strip() or "A"
        try:
            pos = int(raw[22:26].strip())
            rx, ry, rz = float(raw[30:38]), float(raw[38:46]), float(raw[46:54])
        except ValueError:
            continue

        min_d2 = cutoff_sq + 1.0
        for lx, ly, lz in lig_coords:
            dx = rx - lx
            dy = ry - ly
            dz = rz - lz
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < min_d2:
                min_d2 = d2

        if min_d2 <= cutoff_sq:
            key = (chain, pos, resname)
            entry = res_stats.get(key)
            dist = math.sqrt(min_d2)
            if entry is None:
                res_stats[key] = {
                    "pos": pos,
                    "chain": chain,
                    "resname": resname,
                    "min_distance_angstrom": dist,
                    "contact_atoms": 1,
                }
            else:
                entry["contact_atoms"] += 1
                if dist < entry["min_distance_angstrom"]:
                    entry["min_distance_angstrom"] = dist

    rows = sorted(
        res_stats.values(),
        key=lambda r: (r["min_distance_angstrom"], r["chain"], r["pos"]),
    )
    for row in rows:
        row["min_distance_angstrom"] = round(float(row["min_distance_angstrom"]), 3)
    return rows


def export_docking_results(
    dlg_path: Path,
    receptor_path: Path | None,
    scores_out: Path,
    pose_out: Path,
    summary_out: Path,
    meta: dict[str, Any] | None = None,
    best_ligand_out: Path | None = None,
    top_n: int = 5,
    top_complexes_out: Path | None = None,
    min_rmsd: float = 2.0,
    pocket_out: Path | None = None,
    pocket_cutoff: float = 4.5,
) -> dict[str, Any]:
    """Parse AutoDock-GPU .dlg output, deduplicate by RMSD cluster, and export PDBs + scores."""
    poses = parse_dlg_poses(dlg_path.read_text(encoding="utf-8", errors="replace"))
    if not poses:
        raise RuntimeError(f"AutoDock-GPU produced zero docked poses in {dlg_path}.")

    clustered = cluster_poses_by_rmsd(poses, min_rmsd=min_rmsd)

    scores_out.parent.mkdir(parents=True, exist_ok=True)
    score_lines = [
        "rank\tcluster_id\trun_id\tbinding_energy_kcal_mol\tcluster_mean_energy_kcal_mol\tcluster_size\ttotal_runs\testimated_ki\tligand_heavy_atoms\tnote"
    ]
    for rank, cl in enumerate(clustered, 1):
        score_lines.append(
            f"{rank}\t{cl['cluster_id']}\t{cl['run_id']}\t{cl['binding_energy_kcal_mol']:.3f}\t"
            f"{cl['cluster_mean_energy_kcal_mol']:.3f}\t{cl['cluster_size']}\t{cl['total_runs']}\t"
            f"{cl['ki'] or 'n/a'}\t{len(cl['atom_lines'])}\t{cl['cluster_note']}"
        )
    scores_out.write_text("\n".join(score_lines) + "\n", encoding="utf-8")

    selected = clustered[: max(1, top_n)]
    best = selected[0]
    write_docked_complex_pdb(best["atom_lines"], receptor_path, pose_out)
    for rank, pose in enumerate(selected, 1):
        pose_pdb = pose_out.parent / f"pose_{rank}_complex.pdb"
        write_docked_complex_pdb(pose["atom_lines"], receptor_path, pose_pdb)

    if top_complexes_out is not None:
        write_multi_complex_pdb(selected, receptor_path, top_complexes_out)

    if best_ligand_out is not None:
        best_ligand_out.parent.mkdir(parents=True, exist_ok=True)
        model_blocks: list[str] = []
        for rank, pose in enumerate(selected, 1):
            csize = pose.get("cluster_size", 1)
            truns = pose.get("total_runs", len(poses))
            model_blocks.append(f"MODEL        {rank}")
            model_blocks.append(
                f"REMARK ADGPU_RANK={rank} RUN={pose['run_id']} ENERGY={pose['binding_energy_kcal_mol']:.3f} "
                f"CLUSTER_SIZE={csize}/{truns}"
            )
            model_blocks.extend(pose["atom_lines"])
            model_blocks.append("ENDMDL")
        best_ligand_out.write_text("\n".join(model_blocks) + "\n", encoding="utf-8")

    pocket_rows = extract_pocket_residues(
        best["atom_lines"],
        receptor_path,
        cutoff_angstrom=pocket_cutoff,
    )
    if pocket_out is not None:
        pocket_out.parent.mkdir(parents=True, exist_ok=True)
        p_lines = ["pos\tchain\tresname\tmin_distance_angstrom\tcontact_atoms\tcutoff_angstrom"]
        for row in pocket_rows:
            p_lines.append(
                f"{row['pos']}\t{row['chain']}\t{row['resname']}\t"
                f"{row['min_distance_angstrom']:.3f}\t{row['contact_atoms']}\t{float(pocket_cutoff):.2f}"
            )
        pocket_out.write_text("\n".join(p_lines) + "\n", encoding="utf-8")

    summary = {
        **(meta or {}),
        "num_poses": len(poses),
        "num_clusters": len(clustered),
        "exported_poses": len(selected),
        "min_pose_rmsd": min_rmsd,
        "pocket_cutoff_angstrom": round(float(pocket_cutoff), 2),
        "pocket_residue_count": len(pocket_rows),
        "pocket_positions": [r["pos"] for r in pocket_rows],
        "best_run_id": best["run_id"],
        "best_binding_energy_kcal_mol": best["binding_energy_kcal_mol"],
        "best_cluster_size": best["cluster_size"],
        "best_ki": best["ki"],
        "top_poses": [
            {
                "rank": idx + 1,
                "cluster_id": p["cluster_id"],
                "run_id": p["run_id"],
                "binding_energy_kcal_mol": p["binding_energy_kcal_mol"],
                "cluster_mean_energy_kcal_mol": p["cluster_mean_energy_kcal_mol"],
                "cluster_size": p["cluster_size"],
                "total_runs": p["total_runs"],
                "cluster_note": p["cluster_note"],
                "ki": p["ki"],
            }
            for idx, p in enumerate(clustered[: max(10, len(selected))])
        ],
    }
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Run AutoDock-GPU CUDA docking and export ranked results.")
    parser.add_argument("--grid-fld", type=Path, required=True)
    parser.add_argument("--ligand", type=Path, required=True)
    parser.add_argument("--receptor", default="")
    parser.add_argument("--nrun", type=int, default=20)
    parser.add_argument("--nev", type=int, default=2500000)
    parser.add_argument("--heuristics", default="true")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--top-n", type=int, default=5)
    parser.add_argument("--min-rmsd", type=float, default=2.0)
    parser.add_argument("--pocket-cutoff", type=float, default=4.5)
    parser.add_argument("--scores-out", type=Path, required=True)
    parser.add_argument("--pose-out", type=Path, required=True)
    parser.add_argument("--top-complexes-out", type=Path, default=None)
    parser.add_argument("--best-ligand-out", type=Path, default=None)
    parser.add_argument("--pocket-out", type=Path, default=None)
    parser.add_argument("--summary-out", type=Path, required=True)
    args = parser.parse_args()

    grid_fld_path = args.grid_fld.resolve()
    ligand_path = args.ligand.resolve()
    scores_out_path = args.scores_out.resolve()
    pose_out_path = args.pose_out.resolve()
    top_complexes_path = args.top_complexes_out.resolve() if args.top_complexes_out is not None else None
    best_ligand_path = args.best_ligand_out.resolve() if args.best_ligand_out is not None else None
    pocket_out_path = args.pocket_out.resolve() if args.pocket_out is not None else None
    summary_out_path = args.summary_out.resolve()

    work_dir = scores_out_path.parent
    work_dir.mkdir(parents=True, exist_ok=True)
    adgpu_bin = _ensure_autodock_gpu_binary()

    resnam = work_dir / "docked"
    heur_flag = "1" if str(args.heuristics).strip().lower() in ("true", "1", "yes") else "0"
    cmd = [
        str(adgpu_bin),
        "--ffile",
        str(grid_fld_path),
        "--lfile",
        str(ligand_path),
        "--nrun",
        str(args.nrun),
        "--nev",
        str(args.nev),
        "--heuristics",
        heur_flag,
        "--resnam",
        str(resnam),
    ]
    if args.seed > 0:
        cmd.extend(["--seed", str(args.seed)])

    env = os.environ.copy()
    ld_parts = [
        str(Path(sys.prefix) / "lib"),
        str(Path(sys.prefix) / "targets" / "x86_64-linux" / "lib"),
        "/usr/lib/wsl/lib",
    ]
    if env.get("LD_LIBRARY_PATH"):
        ld_parts.append(env["LD_LIBRARY_PATH"])
    env["LD_LIBRARY_PATH"] = ":".join(ld_parts)

    res = subprocess.run(cmd, cwd=str(work_dir), env=env, capture_output=True, text=True)
    dlg_path = Path(f"{resnam}.dlg")
    if res.returncode != 0 or not dlg_path.is_file():
        combined = "\n".join(part for part in (res.stderr.strip(), res.stdout.strip()) if part)
        raise RuntimeError(f"AutoDock-GPU failed: {combined or f'exit code {res.returncode}'}")

    rec_path: Path | None = None
    if args.receptor.strip() and Path(args.receptor.strip()).is_file():
        rec_path = Path(args.receptor.strip()).resolve()
    else:
        sibling = grid_fld_path.parent / "receptor.pdbqt"
        if sibling.is_file():
            rec_path = sibling

    export_docking_results(
        dlg_path=dlg_path,
        receptor_path=rec_path,
        scores_out=scores_out_path,
        pose_out=pose_out_path,
        summary_out=summary_out_path,
        best_ligand_out=best_ligand_path,
        top_n=args.top_n,
        top_complexes_out=top_complexes_path,
        min_rmsd=args.min_rmsd,
        pocket_out=pocket_out_path,
        pocket_cutoff=args.pocket_cutoff,
        meta={
            "nrun": args.nrun,
            "max_evals": args.nev,
            "heuristics": heur_flag == "1",
            "seed": args.seed,
            "binary": str(adgpu_bin),
        },
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1)
