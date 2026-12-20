"""Automated 4-stage GROMACS MD pipeline (EM -> NVT -> NPT -> Production) with GPU/CPU fallback."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.mol_viewer import normalize_pdb_ligands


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


def _probe_gmx_info() -> tuple[str, str]:
    res = _run(["gmx", "--version"])
    version = "unknown"
    gpu_support = "disabled"
    for line in res.stdout.splitlines():
        if line.startswith("GROMACS version:"):
            version = line.split(":", 1)[1].strip()
        elif line.startswith("GPU support:"):
            gpu_support = line.split(":", 1)[1].strip()
    return version, gpu_support


def _run_mdrun_stage(
    deffnm: str,
    cwd: Path,
    threads: int,
    compute_device: str,
    gpu_backend: str,
    allow_gpu: bool,
) -> str:
    """Execute gmx mdrun for a stage and return the compute mode actually used."""
    base = ["gmx", "mdrun", "-deffnm", deffnm, "-ntomp", str(threads)]

    if not allow_gpu or compute_device == "cpu" or gpu_backend.lower() == "disabled":
        _run([*base, "-nb", "cpu"], cwd=cwd)
        return "cpu"

    if compute_device == "gpu":
        res_gpu = subprocess.run([*base, "-nb", "gpu"], cwd=cwd, capture_output=True, text=True)
        if res_gpu.returncode == 0:
            return f"gpu ({gpu_backend})"
        print(f"[gromacs-md] GPU mdrun failed for stage '{deffnm}'; falling back to CPU.", file=sys.stderr)
        res_cpu = subprocess.run([*base, "-nb", "cpu"], cwd=cwd, capture_output=True, text=True)
        if res_cpu.returncode != 0:
            raise RuntimeError(
                f"mdrun failed on both GPU and CPU fallback for stage '{deffnm}'.\n"
                f"GPU STDERR:\n{res_gpu.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
            )
        return "cpu (fallback)"

    # compute_device == "auto": let GROMACS use CUDA/OpenCL if present, otherwise fall back to CPU
    res = subprocess.run(base, cwd=cwd, capture_output=True, text=True)
    if res.returncode == 0:
        log_path = cwd / f"{deffnm}.log"
        if log_path.is_file():
            log_text = log_path.read_text(encoding="utf-8", errors="ignore")
            if re.search(r"1 GPU selected|GPU.*will be used|on GPU", log_text, re.IGNORECASE):
                return f"gpu ({gpu_backend})"
        return "cpu (auto)"

    # GPU init failed (e.g. driver/OpenCL unavailable in runtime); retry safely on CPU
    res_cpu = subprocess.run([*base, "-nb", "cpu"], cwd=cwd, capture_output=True, text=True)
    if res_cpu.returncode != 0:
        raise RuntimeError(
            f"mdrun failed on both auto and CPU fallback for stage '{deffnm}'.\n"
            f"AUTO STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
        )
    return "cpu (fallback)"


def _parse_performance_ns_day(log_path: Path) -> float | None:
    if not log_path.is_file():
        return None
    for line in log_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.strip().startswith("Performance:"):
            parts = line.split()
            if len(parts) >= 2:
                try:
                    return float(parts[1])
                except ValueError:
                    return None
    return None


def _write_mdp_files(
    work: Path,
    tc_grps: str,
    tau_t: str,
    ref_t: str,
    em_steps: int,
    nvt_steps: int,
    npt_steps: int,
    prod_steps: int,
    dt_ps: float,
    temp_k: float,
    pressure_bar: float,
) -> None:
    (work / "em.mdp").write_text(
        f"""integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = {em_steps}
nstlist     = 10
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
""",
        encoding="utf-8",
    )

    nvt_nst = max(1, min(500, nvt_steps // 10))
    (work / "nvt.mdp").write_text(
        f"""define                  = -DPOSRES
integrator              = md
dt                      = {dt_ps:.6f}
nsteps                  = {nvt_steps}
nstxout-compressed      = {nvt_nst}
nstenergy               = {nvt_nst}
nstlog                  = {nvt_nst}
continuation            = no
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = {tc_grps}
tau_t                   = {tau_t}
ref_t                   = {ref_t}
pcoupl                  = no
pbc                     = xyz
gen_vel                 = yes
gen_temp                = {temp_k:.2f}
gen_seed                = -1
""",
        encoding="utf-8",
    )

    npt_nst = max(1, min(500, npt_steps // 10))
    (work / "npt.mdp").write_text(
        f"""define                  = -DPOSRES
integrator              = md
dt                      = {dt_ps:.6f}
nsteps                  = {npt_steps}
nstxout-compressed      = {npt_nst}
nstenergy               = {npt_nst}
nstlog                  = {npt_nst}
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = {tc_grps}
tau_t                   = {tau_t}
ref_t                   = {ref_t}
pcoupl                  = C-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = {pressure_bar:.3f}
compressibility         = 4.5e-5
refcoord_scaling        = com
pbc                     = xyz
gen_vel                 = no
""",
        encoding="utf-8",
    )

    prod_xtc_nst = max(1, min(5000, prod_steps // 250 if prod_steps >= 250 else prod_steps // 10))
    prod_ene_nst = max(1, min(1000, prod_steps // 50 if prod_steps >= 50 else prod_steps // 10))
    (work / "md.mdp").write_text(
        f"""integrator              = md
dt                      = {dt_ps:.6f}
nsteps                  = {prod_steps}
nstxout-compressed      = {prod_xtc_nst}
compressed-x-grps       = System
nstenergy               = {prod_ene_nst}
nstlog                  = {prod_ene_nst}
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = {tc_grps}
tau_t                   = {tau_t}
ref_t                   = {ref_t}
pcoupl                  = C-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = {pressure_bar:.3f}
compressibility         = 4.5e-5
pbc                     = xyz
gen_vel                 = no
""",
        encoding="utf-8",
    )


def _xvg_to_thermo_tsv(xvg_path: Path, tsv_out: Path) -> int:
    rows: list[str] = ["time_ps\tpotential_kj_mol\ttemperature_k\tpressure_bar\tdensity_kg_m3"]
    count = 0
    for line in xvg_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        parts = s.split()
        if len(parts) >= 5:
            rows.append("\t".join(parts[:5]))
            count += 1
    tsv_out.parent.mkdir(parents=True, exist_ok=True)
    tsv_out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return count


def _split_pdb_models(pdb_text: str) -> list[list[str]]:
    """Split a GROMACS multi-MODEL PDB into per-frame line blocks (preserving TITLE lines)."""
    blocks: list[list[str]] = []
    preamble: list[str] = []
    current: list[str] | None = None
    for line in pdb_text.splitlines():
        rec = line[:6].strip().upper()
        if rec == "MODEL":
            current = [*preamble, line]
            preamble = []
        elif rec == "ENDMDL":
            if current is not None:
                current.append(line)
                blocks.append(current)
                current = None
        elif current is not None:
            current.append(line)
        elif rec == "TITLE":
            preamble.append(line)
    return blocks


def _export_trajectory_movie(
    work: Path,
    protein_group: str,
    production_ns: float,
    movie_frames: int,
    movie_out: Path,
) -> int:
    """Export an evenly spaced, PBC-centered, backbone-fitted multi-MODEL PDB for 3D playback."""
    _run(
        [
            "gmx",
            "trjconv",
            "-s",
            "prod.tpr",
            "-f",
            "prod.xtc",
            "-o",
            "prod_noPBC.xtc",
            "-pbc",
            "mol",
            "-center",
            "-n",
            "index.ndx",
        ],
        cwd=work,
        stdin_text=f"Protein\n{protein_group}\n",
    )

    dt_ps = (production_ns * 1000.0) / max(1, movie_frames - 1)
    movie_out.parent.mkdir(parents=True, exist_ok=True)
    _run(
        [
            "gmx",
            "trjconv",
            "-s",
            "prod.tpr",
            "-f",
            "prod_noPBC.xtc",
            "-o",
            str(movie_out),
            "-fit",
            "rot+trans",
            "-dt",
            f"{dt_ps:.6f}",
            "-n",
            "index.ndx",
        ],
        cwd=work,
        stdin_text=f"Backbone\n{protein_group}\n",
    )

    blocks = _split_pdb_models(movie_out.read_text(encoding="utf-8", errors="ignore"))
    if len(blocks) < 2:
        raw_movie = work / "movie_all.pdb"
        _run(
            [
                "gmx",
                "trjconv",
                "-s",
                "prod.tpr",
                "-f",
                "prod_noPBC.xtc",
                "-o",
                str(raw_movie),
                "-fit",
                "rot+trans",
                "-n",
                "index.ndx",
            ],
            cwd=work,
            stdin_text=f"Backbone\n{protein_group}\n",
        )
        blocks = _split_pdb_models(raw_movie.read_text(encoding="utf-8", errors="ignore"))

    if len(blocks) > movie_frames:
        indices = [round(i * (len(blocks) - 1) / (movie_frames - 1)) for i in range(movie_frames)]
        blocks = [blocks[idx] for idx in indices]

    if blocks:
        out_lines = [line for blk in blocks for line in blk] + ["END"]
        movie_out.write_text(normalize_pdb_ligands("\n".join(out_lines) + "\n"), encoding="utf-8")
    return len(blocks)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run GROMACS EM -> NVT -> NPT -> Production MD.")
    parser.add_argument("--system-bundle", required=True)
    parser.add_argument("--trajectory-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--movie-out", required=True)
    parser.add_argument("--thermo-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--production-ns", type=float, default=1.0)
    parser.add_argument("--nvt-ps", type=float, default=100.0)
    parser.add_argument("--npt-ps", type=float, default=100.0)
    parser.add_argument("--em-steps", type=int, default=50000)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--pressure", type=float, default=1.0)
    parser.add_argument("--timestep-fs", type=float, default=2.0)
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--movie-frames", type=int, default=50)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    bundle_path = Path(args.system_bundle).resolve()
    if not bundle_path.is_file():
        raise FileNotFoundError(f"System bundle not found: {bundle_path}")

    gmx_version, gpu_backend = _probe_gmx_info()
    dt_ps = args.timestep_fs / 1000.0
    nvt_steps = max(20, int(round(args.nvt_ps / dt_ps)))
    npt_steps = max(20, int(round(args.npt_ps / dt_ps)))
    prod_steps = max(20, int(round((args.production_ns * 1000.0) / dt_ps)))

    with tempfile.TemporaryDirectory(prefix="gmx_md_") as tmp:
        work = Path(tmp)
        with tarfile.open(bundle_path, "r:gz") as tf:
            tf.extractall(work)

        sys_meta = json.loads((work / "metadata.json").read_text(encoding="utf-8"))
        protein_group = str(sys_meta.get("protein_group", "Protein"))
        solvent_group = str(sys_meta.get("solvent_group", "Water_and_ions"))
        tc_grps = f"{protein_group} {solvent_group}"
        tau_t = "0.1 0.1"
        ref_t = f"{args.temperature:.2f} {args.temperature:.2f}"

        _write_mdp_files(
            work=work,
            tc_grps=tc_grps,
            tau_t=tau_t,
            ref_t=ref_t,
            em_steps=args.em_steps,
            nvt_steps=nvt_steps,
            npt_steps=npt_steps,
            prod_steps=prod_steps,
            dt_ps=dt_ps,
            temp_k=args.temperature,
            pressure_bar=args.pressure,
        )

        timings: dict[str, float] = {}

        # Stage 1: Energy Minimization (CPU steepest descent)
        t0 = time.monotonic()
        _run(["gmx", "grompp", "-f", "em.mdp", "-c", "solv_ions.gro", "-p", "topol.top", "-o", "em.tpr", "-maxwarn", "2"], cwd=work)
        _run_mdrun_stage("em", work, args.threads, args.compute_device, gpu_backend, allow_gpu=False)
        timings["em_sec"] = round(time.monotonic() - t0, 2)

        # Stage 2: NVT Equilibration
        t0 = time.monotonic()
        _run(["gmx", "grompp", "-f", "nvt.mdp", "-c", "em.gro", "-r", "em.gro", "-p", "topol.top", "-n", "index.ndx", "-o", "nvt.tpr", "-maxwarn", "2"], cwd=work)
        nvt_device = _run_mdrun_stage("nvt", work, args.threads, args.compute_device, gpu_backend, allow_gpu=True)
        timings["nvt_sec"] = round(time.monotonic() - t0, 2)

        # Stage 3: NPT Equilibration
        t0 = time.monotonic()
        _run(["gmx", "grompp", "-f", "npt.mdp", "-c", "nvt.gro", "-r", "nvt.gro", "-t", "nvt.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", "npt.tpr", "-maxwarn", "2"], cwd=work)
        npt_device = _run_mdrun_stage("npt", work, args.threads, args.compute_device, gpu_backend, allow_gpu=True)
        timings["npt_sec"] = round(time.monotonic() - t0, 2)

        # Stage 4: Production MD
        t0 = time.monotonic()
        _run(["gmx", "grompp", "-f", "md.mdp", "-c", "npt.gro", "-t", "npt.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", "prod.tpr", "-maxwarn", "2"], cwd=work)
        prod_device = _run_mdrun_stage("prod", work, args.threads, args.compute_device, gpu_backend, allow_gpu=True)
        timings["prod_sec"] = round(time.monotonic() - t0, 2)

        # Unwrap final coordinates centered on Protein
        pdb_out = Path(args.pdb_out).resolve()
        pdb_out.parent.mkdir(parents=True, exist_ok=True)
        _run(
            ["gmx", "trjconv", "-s", "prod.tpr", "-f", "prod.gro", "-o", str(pdb_out), "-pbc", "mol", "-center", "-n", "index.ndx"],
            cwd=work,
            stdin_text=f"Protein\n{protein_group}\n",
        )
        pdb_out.write_text(
            normalize_pdb_ligands(pdb_out.read_text(encoding="utf-8", errors="ignore")),
            encoding="utf-8",
        )

        movie_frames_exported = _export_trajectory_movie(
            work=work,
            protein_group=protein_group,
            production_ns=args.production_ns,
            movie_frames=max(2, args.movie_frames),
            movie_out=Path(args.movie_out).resolve(),
        )

        # Export production thermodynamics log
        _run(
            ["gmx", "energy", "-f", "prod.edr", "-o", "prod_thermo.xvg"],
            cwd=work,
            stdin_text="Potential\nTemperature\nPressure\nDensity\n0\n",
        )
        thermo_rows = _xvg_to_thermo_tsv(work / "prod_thermo.xvg", Path(args.thermo_out).resolve())

        perf_ns_day = _parse_performance_ns_day(work / "prod.log")

        traj_meta = {
            **sys_meta,
            "gmx_version": gmx_version,
            "gpu_backend_compiled": gpu_backend,
            "requested_compute_device": args.compute_device,
            "actual_device_nvt": nvt_device,
            "actual_device_npt": npt_device,
            "actual_device_prod": prod_device,
            "threads": args.threads,
            "production_ns": args.production_ns,
            "nvt_ps": args.nvt_ps,
            "npt_ps": args.npt_ps,
            "temperature_k": args.temperature,
            "pressure_bar": args.pressure,
            "timestep_fs": args.timestep_fs,
            "performance_ns_per_day": perf_ns_day,
            "movie_frames_exported": movie_frames_exported,
            "thermo_rows": thermo_rows,
            "timings_sec": timings,
        }
        (work / "metadata.json").write_text(json.dumps(traj_meta, indent=2), encoding="utf-8")

        stage = work / "bundle"
        stage.mkdir()
        for fname in ("prod.xtc", "prod.tpr", "prod.edr", "em.edr", "nvt.edr", "npt.edr", "index.ndx", "metadata.json"):
            src = work / fname
            if src.is_file():
                shutil.copy2(src, stage / fname)

        traj_out = Path(args.trajectory_out).resolve()
        traj_out.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(traj_out, "w:gz") as tf:
            for item in sorted(stage.iterdir()):
                tf.add(item, arcname=item.name)

        summary_out = Path(args.summary_out).resolve()
        summary_out.parent.mkdir(parents=True, exist_ok=True)
        summary_out.write_text(json.dumps(traj_meta, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
