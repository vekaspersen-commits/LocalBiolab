#!/usr/bin/env python3
"""OpenMM energy minimization and optional Langevin MD relaxation wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import openmm as mm
import openmm.app as app
import openmm.unit as unit


def _select_platform(requested: str, threads: int) -> tuple[mm.Platform, dict[str, str]]:
    available = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    if requested in ("auto", "CUDA"):
        order = ["CUDA", "OpenCL", "CPU", "Reference"]
    else:
        order = [requested, "CPU", "Reference"]

    for name in order:
        if name in available:
            plat = mm.Platform.getPlatformByName(name)
            props: dict[str, str] = {}
            if name == "CPU":
                props["Threads"] = str(max(1, threads))
            return plat, props

    return mm.Platform.getPlatformByName("Reference"), {}


def main() -> int:
    parser = argparse.ArgumentParser(description="Relax a protein PDB structure with OpenMM.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--forcefield", default="amber14-all.xml")
    parser.add_argument("--solvent", default="implicit_gbn2")
    parser.add_argument("--max-iterations", type=int, default=500)
    parser.add_argument("--md-steps", type=int, default=0)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--platform", default="CUDA")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    os.environ["OPENMM_CPU_THREADS"] = str(max(1, args.threads))

    in_path = Path(args.input)
    pdb_out = Path(args.pdb_out)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    for p in (pdb_out, table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    head = in_path.read_text(encoding="utf-8", errors="replace")[:4096]
    is_cif = in_path.suffix.lower() in {".cif", ".mmcif"} or "_atom_site." in head
    pdb = app.PDBxFile(str(in_path)) if is_cif else app.PDBFile(str(in_path))
    ff_files = [args.forcefield]
    if args.solvent == "implicit_gbn2":
        if "charmm" in args.forcefield.lower():
            ff_files.append("implicit/obc2.xml")
        else:
            ff_files.append("implicit/gbn2.xml")

    forcefield = app.ForceField(*ff_files)
    modeller = app.Modeller(pdb.topology, pdb.positions)

    # Helpful fallback: add hydrogens automatically if input PDB is missing them.
    try:
        system = forcefield.createSystem(
            modeller.topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
        )
        added_hydrogens = False
    except ValueError:
        modeller.addHydrogens(forcefield)
        system = forcefield.createSystem(
            modeller.topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
        )
        added_hydrogens = True

    integrator = mm.LangevinMiddleIntegrator(
        args.temperature * unit.kelvin,
        1.0 / unit.picosecond,
        0.002 * unit.picoseconds,
    )
    platform, props = _select_platform(args.platform, args.threads)
    try:
        simulation = app.Simulation(modeller.topology, system, integrator, platform, props)
    except Exception:
        # Fallback cleanly to CPU if CUDA/OpenCL initialization fails on host driver.
        cpu_plat = mm.Platform.getPlatformByName("CPU")
        simulation = app.Simulation(
            modeller.topology,
            system,
            mm.LangevinMiddleIntegrator(
                args.temperature * unit.kelvin,
                1.0 / unit.picosecond,
                0.002 * unit.picoseconds,
            ),
            cpu_plat,
            {"Threads": str(max(1, args.threads))},
        )
        platform = cpu_plat

    simulation.context.setPositions(modeller.positions)
    initial_state = simulation.context.getState(getEnergy=True)
    initial_energy = initial_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    simulation.minimizeEnergy(maxIterations=max(1, args.max_iterations))
    min_state = simulation.context.getState(getEnergy=True, getPositions=True)
    min_energy = min_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    log_rows: list[list[object]] = [
        ["initial", 0, f"{initial_energy:.4f}"],
        ["minimized", args.max_iterations, f"{min_energy:.4f}"],
    ]

    final_state = min_state
    if args.md_steps > 0:
        simulation.context.setVelocitiesToTemperature(args.temperature * unit.kelvin)
        chunk = max(1, min(100, args.md_steps))
        ran = 0
        while ran < args.md_steps:
            step_batch = min(chunk, args.md_steps - ran)
            simulation.step(step_batch)
            ran += step_batch
            st = simulation.context.getState(getEnergy=True, getPositions=(ran == args.md_steps))
            e_kj = st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            log_rows.append(["md", ran, f"{e_kj:.4f}"])
            final_state = st

    final_energy = final_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    with pdb_out.open("w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(
            simulation.topology,
            final_state.getPositions(),
            fh,
            keepIds=True,
        )

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["stage", "step", "potential_energy_kj_mol"])
        writer.writerows(log_rows)

    summary = {
        "input_file": str(in_path),
        "output_pdb": str(pdb_out),
        "platform_used": platform.getName(),
        "threads": args.threads,
        "forcefield": ff_files,
        "solvent_model": args.solvent,
        "atoms": simulation.topology.getNumAtoms(),
        "added_missing_hydrogens": added_hydrogens,
        "initial_energy_kj_mol": round(initial_energy, 3),
        "minimized_energy_kj_mol": round(min_energy, 3),
        "final_energy_kj_mol": round(final_energy, 3),
        "energy_drop_kj_mol": round(initial_energy - min_energy, 3),
        "md_steps": args.md_steps,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"[openmm-relax] Platform={platform.getName()} | Energy: {initial_energy:.1f} -> "
        f"{min_energy:.1f} kJ/mol"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
