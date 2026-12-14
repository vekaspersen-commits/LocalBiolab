"""Boltz-2 protein and protein-ligand co-folding wrapper."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBIO


def _build_boltz_yaml(
    fasta_path: Path,
    ligand_smiles: str,
    predict_affinity: bool,
) -> tuple[dict, int]:
    records = list(SeqIO.parse(str(fasta_path), "fasta"))
    if not records:
        raise ValueError(f"No protein FASTA sequences found in {fasta_path}")

    chain_letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    sequences: list[dict] = []
    for idx, rec in enumerate(records[:24]):
        seq = "".join(c for c in str(rec.seq).upper() if c.isalpha())
        if not seq:
            continue
        sequences.append({"protein": {"id": chain_letters[idx], "sequence": seq}})

    if not sequences:
        raise ValueError("Input FASTA contains only empty sequences.")

    spec: dict = {"version": 1, "sequences": sequences}
    smiles = ligand_smiles.strip()
    if smiles:
        lig_id = chain_letters[len(sequences)]
        sequences.append({"ligand": {"id": lig_id, "smiles": smiles}})
        if predict_affinity:
            spec["properties"] = [{"affinity": {"binder": lig_id}}]
    return spec, len(sequences)


def _cif_to_pdb(cif_path: Path, pdb_out: Path) -> None:
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("boltz", str(cif_path))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_out))


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Boltz-2 co-folding prediction.")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--cif-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--report-out", required=True)
    parser.add_argument("--ligand-smiles", default="")
    parser.add_argument("--predict-affinity", default="true")
    parser.add_argument("--use-msa-server", default="true")
    parser.add_argument("--diffusion-samples", type=int, default=1)
    parser.add_argument("--recycling-steps", type=int, default=3)
    parser.add_argument("--compute-device", default="auto", choices=["auto", "gpu", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    fasta_path = Path(args.fasta).resolve()
    predict_aff = str(args.predict_affinity).strip().lower() in ("1", "true", "yes")
    use_msa = str(args.use_msa_server).strip().lower() in ("1", "true", "yes")

    spec, num_entities = _build_boltz_yaml(fasta_path, args.ligand_smiles, predict_aff)

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))

    with tempfile.TemporaryDirectory(prefix="boltz_") as tmp:
        work = Path(tmp)
        yaml_path = work / "complex.yaml"
        yaml_path.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
        out_dir = work / "out"
        out_dir.mkdir()

        def _make_cmd(accel: str) -> list[str]:
            cmd = [
                sys.executable,
                "-m",
                "boltz.main",
                "predict",
                str(yaml_path),
                "--out_dir",
                str(out_dir),
                "--accelerator",
                accel,
                "--recycling_steps",
                str(max(1, args.recycling_steps)),
                "--diffusion_samples",
                str(max(1, args.diffusion_samples)),
                "--output_format",
                "mmcif",
            ]
            if use_msa:
                cmd.append("--use_msa_server")
            return cmd

        if args.compute_device == "cpu":
            accel = "cpu"
            res = subprocess.run(_make_cmd("cpu"), env=env, capture_output=True, text=True)
        else:
            accel = "gpu"
            res = subprocess.run(_make_cmd("gpu"), env=env, capture_output=True, text=True)
            if res.returncode != 0 and args.compute_device == "auto":
                accel = "cpu (fallback)"
                res_cpu = subprocess.run(_make_cmd("cpu"), env=env, capture_output=True, text=True)
                if res_cpu.returncode == 0:
                    res = res_cpu
                else:
                    raise RuntimeError(
                        f"Boltz failed on both GPU and CPU.\nGPU STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
                    )

        if res.returncode != 0:
            raise RuntimeError(f"Boltz failed (exit {res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")

        cifs = sorted(out_dir.glob("**/predictions/**/*_model_0.cif")) or sorted(out_dir.glob("**/*.cif"))
        if not cifs:
            raise RuntimeError("Boltz completed without producing a .cif model.")

        cif_out = Path(args.cif_out).resolve()
        pdb_out = Path(args.pdb_out).resolve()
        report_out = Path(args.report_out).resolve()
        for p in (cif_out, pdb_out, report_out):
            p.parent.mkdir(parents=True, exist_ok=True)

        shutil.copy2(cifs[0], cif_out)
        _cif_to_pdb(cifs[0], pdb_out)

        conf_files = sorted(out_dir.glob("**/confidence_*_model_0.json")) or sorted(out_dir.glob("**/confidence_*.json"))
        aff_files = sorted(out_dir.glob("**/affinity_*.json"))
        conf_data = json.loads(conf_files[0].read_text(encoding="utf-8")) if conf_files else {}
        aff_data = json.loads(aff_files[0].read_text(encoding="utf-8")) if aff_files else {}

        report = {
            "entities_cofolded": num_entities,
            "has_ligand": bool(args.ligand_smiles.strip()),
            "accelerator": accel,
            "confidence": conf_data,
            "affinity": aff_data,
        }
        report_out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
