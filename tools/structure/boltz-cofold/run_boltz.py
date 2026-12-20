"""Boltz-2 protein and protein-ligand co-folding wrapper."""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.fasta_select import parse_fasta_records, select_design_fasta_records


def _purge_corrupted_boltz_checkpoints(cache_dir: Path | None = None) -> list[Path]:
    """Delete truncated or non-zip Boltz .ckpt files so Boltz can re-download them cleanly."""
    root = cache_dir if cache_dir is not None else Path(os.environ.get("BOLTZ_CACHE") or (Path.home() / ".boltz"))
    removed: list[Path] = []
    if not root.is_dir():
        return removed
    for ckpt in sorted(root.glob("*.ckpt")):
        if not zipfile.is_zipfile(ckpt):
            print(
                f"[boltz-cofold] Removing incomplete/corrupted checkpoint {ckpt.name} "
                "so Boltz can re-download it cleanly.",
                file=sys.stderr,
            )
            ckpt.unlink(missing_ok=True)
            removed.append(ckpt)
    return removed


def _build_boltz_yaml(
    fasta_path: Path,
    ligand_smiles: str,
    predict_affinity: bool,
    multi_record_mode: str = "auto",
) -> tuple[dict, int, dict[str, object]]:
    raw_records = parse_fasta_records(fasta_path.read_text(encoding="utf-8", errors="replace"))
    if not raw_records:
        raise ValueError(f"No protein FASTA sequences found in {fasta_path}")
    records, selected_single = select_design_fasta_records(raw_records, mode=multi_record_mode)

    chain_letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    sequences: list[dict] = []
    for idx, (_hdr, seq) in enumerate(records[:24]):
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
    meta: dict[str, object] = {
        "input_record_count": len(raw_records),
        "multi_record_mode": multi_record_mode,
        "selected_single_design": selected_single,
        "selected_sequence_id": records[0][0] if records else "",
    }
    return spec, len(sequences), meta


def _cif_to_pdb(cif_path: Path, pdb_out: Path) -> None:
    from Bio.PDB import MMCIFParser, PDBIO

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("boltz", str(cif_path))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_out))


def _run_to_logfile(cmd: list[str], env: dict[str, str], log_path: Path) -> tuple[int, str]:
    with log_path.open("w", encoding="utf-8", errors="replace") as log_fh:
        proc = subprocess.run(cmd, env=env, stdout=log_fh, stderr=subprocess.STDOUT)
    text = log_path.read_text(encoding="utf-8", errors="ignore") if log_path.is_file() else ""
    return proc.returncode, text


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
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument(
        "--multi-record-mode",
        choices=["auto", "top_design", "multimer"],
        default="auto",
    )
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    import yaml

    fasta_path = Path(args.fasta).resolve()
    predict_aff = str(args.predict_affinity).strip().lower() in ("1", "true", "yes")
    use_msa = str(args.use_msa_server).strip().lower() in ("1", "true", "yes")

    spec, num_entities, sel_meta = _build_boltz_yaml(
        fasta_path, args.ligand_smiles, predict_aff, multi_record_mode=args.multi_record_mode
    )
    if sel_meta["selected_single_design"]:
        print(
            f"[boltz-cofold] Multi-design FASTA detected ({sel_meta['input_record_count']} records); "
            f"co-folding top candidate: {str(sel_meta['selected_sequence_id'])[:80]}",
            file=sys.stderr,
        )

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    _purge_corrupted_boltz_checkpoints()

    with tempfile.TemporaryDirectory(prefix="boltz_") as tmp:
        work = Path(tmp)
        yaml_path = work / "complex.yaml"
        yaml_path.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
        out_dir = work / "out"
        out_dir.mkdir()
        log_path = work / "boltz.log"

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
            if accel == "cpu" or importlib.util.find_spec("cuequivariance_torch") is None:
                cmd.append("--no_kernels")
            return cmd

        if args.compute_device == "cpu":
            accel = "cpu"
            rc, log_text = _run_to_logfile(_make_cmd("cpu"), env, log_path)
        else:
            accel = "gpu"
            rc, log_text = _run_to_logfile(_make_cmd("gpu"), env, log_path)
            if rc != 0 and args.compute_device in ("gpu", "auto"):
                print("[boltz-cofold] GPU/CUDA execution failed; falling back to CPU.", file=sys.stderr)
                accel = "cpu (fallback)"
                rc_cpu, log_cpu = _run_to_logfile(_make_cmd("cpu"), env, log_path)
                if rc_cpu == 0:
                    rc, log_text = rc_cpu, log_cpu
                else:
                    raise RuntimeError(
                        "Boltz failed on both GPU and CPU.\n"
                        f"GPU LOG:\n{log_text[-2000:]}\nCPU LOG:\n{log_cpu[-2000:]}"
                    )

        if rc != 0:
            raise RuntimeError(f"Boltz failed (exit {rc}):\n{log_text[-2000:]}")

        cifs = sorted(out_dir.glob("**/predictions/**/*_model_0.cif")) or sorted(out_dir.glob("**/*.cif"))
        if not cifs:
            raise RuntimeError(
                f"Boltz completed without producing a .cif model.\nLOG:\n{log_text[-2000:]}"
            )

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
            "input_record_count": sel_meta["input_record_count"],
            "multi_record_mode": args.multi_record_mode,
            "selected_sequence_id": sel_meta["selected_sequence_id"],
            "has_ligand": bool(args.ligand_smiles.strip()),
            "accelerator": accel,
            "confidence": conf_data,
            "affinity": aff_data,
        }
        report_out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
