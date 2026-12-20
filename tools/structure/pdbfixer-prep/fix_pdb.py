#!/usr/bin/env python3
"""Repair experimental PDB/mmCIF structures using PDBFixer."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from openmm.app import Modeller, PDBFile
from pdbfixer import PDBFixer


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _parse_chains(raw: str) -> list[str]:
    tokens = [t.strip() for t in re.split(r"[\s,;]+", raw.strip()) if t.strip()]
    return tokens


def main() -> int:
    parser = argparse.ArgumentParser(description="Repair a 3D structure with PDBFixer.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--ph", type=float, default=7.0)
    parser.add_argument("--remove-heterogens", default="remove_all")
    parser.add_argument("--add-missing-residues", default="true")
    parser.add_argument("--add-missing-atoms", default="true")
    parser.add_argument("--add-hydrogens", default="true")
    parser.add_argument("--replace-nonstandard", default="true")
    parser.add_argument("--keep-chains", default="")
    args = parser.parse_args()

    in_path = Path(args.input)
    pdb_out = Path(args.pdb_out)
    summary_out = Path(args.summary_out)
    pdb_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    fixer = PDBFixer(filename=str(in_path))
    initial_chains = [c.id for c in fixer.topology.chains()]
    initial_atoms = fixer.topology.getNumAtoms()
    initial_residues = fixer.topology.getNumResidues()

    keep_chains = _parse_chains(args.keep_chains)
    removed_chains: list[str] = []
    if keep_chains:
        keep_set = set(keep_chains)
        remove_indices = [
            idx for idx, chain in enumerate(fixer.topology.chains()) if chain.id not in keep_set
        ]
        removed_chains = [
            chain.id for chain in fixer.topology.chains() if chain.id not in keep_set
        ]
        if len(remove_indices) == len(initial_chains):
            print(
                f"[pdbfixer-prep] ERROR: None of requested chains {keep_chains} found in {initial_chains}.",
                file=sys.stderr,
            )
            return 1
        if remove_indices:
            fixer.removeChains(chainIndices=remove_indices)

    fixer.findMissingResidues()
    missing_residues_count = sum(len(v) for v in fixer.missingResidues.values())
    if not _parse_bool(args.add_missing_residues):
        fixer.missingResidues = {}

    nonstandard_count = 0
    if _parse_bool(args.replace_nonstandard):
        fixer.findNonstandardResidues()
        nonstandard_count = len(fixer.nonstandardResidues)
        fixer.replaceNonstandardResidues()

    if args.remove_heterogens == "remove_all":
        fixer.removeHeterogens(keepWater=False)
    elif args.remove_heterogens == "keep_water":
        fixer.removeHeterogens(keepWater=True)
    elif args.remove_heterogens == "keep_nonwater":
        modeller = Modeller(fixer.topology, fixer.positions)
        modeller.deleteWater()
        fixer.topology = modeller.topology
        fixer.positions = modeller.positions

    fixer.findMissingAtoms()
    missing_atoms_count = sum(len(v) for v in fixer.missingAtoms.values())
    missing_terminals_count = sum(len(v) for v in fixer.missingTerminals.values())
    if fixer.topology.getNumAtoms() == 0:
        print(
            "[pdbfixer-prep] ERROR: No polymer atoms remain after chain/heterogen filtering "
            f"(initial chains={initial_chains}, keep_chains={keep_chains!r}).",
            file=sys.stderr,
        )
        return 1
    if _parse_bool(args.add_missing_atoms):
        fixer.addMissingAtoms()

    if _parse_bool(args.add_hydrogens):
        fixer.addMissingHydrogens(args.ph)

    with pdb_out.open("w", encoding="utf-8") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    summary = {
        "input_file": str(in_path),
        "output_pdb": str(pdb_out),
        "ph": args.ph,
        "remove_heterogens": args.remove_heterogens,
        "initial_chains": initial_chains,
        "kept_chains": [c.id for c in fixer.topology.chains()],
        "removed_chains": removed_chains,
        "initial_residues": initial_residues,
        "final_residues": fixer.topology.getNumResidues(),
        "initial_atoms": initial_atoms,
        "final_atoms": fixer.topology.getNumAtoms(),
        "missing_residues_detected": missing_residues_count,
        "missing_residues_added": _parse_bool(args.add_missing_residues),
        "nonstandard_residues_replaced": nonstandard_count,
        "missing_heavy_atoms_detected": missing_atoms_count,
        "missing_terminal_atoms_detected": missing_terminals_count,
        "hydrogens_added": _parse_bool(args.add_hydrogens),
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"[pdbfixer-prep] Repaired structure: {initial_atoms} -> {fixer.topology.getNumAtoms()} atoms "
        f"({nonstandard_count} nonstandard, {missing_atoms_count} missing heavy atoms)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
