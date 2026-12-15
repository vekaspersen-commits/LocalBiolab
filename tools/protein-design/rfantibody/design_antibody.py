"""De novo antibody and nanobody CDR design wrapper using RosettaCommons RFantibody."""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path


def _format_hotspots(raw: str) -> str:
    tokens = [tok.strip().strip("'\"") for tok in re.split(r"[\s,;]+", raw.strip()) if tok.strip()]
    if not tokens:
        return ""
    return "[" + ",".join(tokens) + "]"


def _format_design_loops(raw: str) -> str:
    cleaned = raw.strip()
    if not cleaned:
        cleaned = "H1:7,H2:6,H3:5-13"
    if cleaned.startswith("[") and cleaned.endswith("]"):
        return cleaned
    parts = [p.strip() for p in re.split(r"[\s,]+", cleaned) if p.strip()]
    return "[" + ",".join(parts) + "]"


def _download_file(url: str, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "LocalBiolab/1.0"})
    with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:
        shutil.copyfileobj(resp, out)
    tmp.replace(dst)


def _ensure_rfantibody_repo() -> tuple[Path, Path]:
    cache_root = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "rfantibody"
    infer_py = cache_root / "scripts" / "rfdiffusion_inference.py"
    if not infer_py.is_file():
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
                "https://github.com/RosettaCommons/RFantibody.git",
                str(cache_root),
            ],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0 or not infer_py.is_file():
            raise RuntimeError(
                f"Failed cloning RosettaCommons/RFantibody: {res.stderr.strip() or res.stdout.strip()}"
            )

    weights = cache_root / "weights" / "RFdiffusion_Ab.pt"
    if not weights.is_file():
        dl_script = cache_root / "include" / "download_weights.sh"
        url = "https://files.ipd.uw.edu/pub/RFantibody/RFdiffusion_Ab.pt"
        if dl_script.is_file():
            m = re.search(r"https?://\S*RFdiffusion_Ab\.pt", dl_script.read_text(encoding="utf-8", errors="ignore"))
            if m:
                url = m.group(0).rstrip('"\')')
        _download_file(url, weights)

    return cache_root, weights


def _resolve_default_framework(repo_dir: Path, fmt: str) -> Path:
    examples = repo_dir / "scripts" / "examples" / "example_inputs"
    candidates = (
        ["h-NbBCII10.pdb", "nanobody.pdb"]
        if fmt == "nanobody"
        else ["hu-4D5-8_Fv.pdb", "scfv.pdb", "framework_HLT.pdb"]
    )
    for name in candidates:
        p = examples / name
        if p.is_file():
            return p
    all_pdbs = sorted(examples.glob("*.pdb")) if examples.is_dir() else []
    for p in all_pdbs:
        if "target" not in p.name.lower():
            return p
    raise FileNotFoundError(f"No built-in antibody framework PDB found in {examples}")


def _score_interface(pdb_path: Path) -> dict[str, int]:
    """Count antibody (H/L) vs antigen (T/other) heavy-atom contacts (<= 5 A) and clashes (< 2 A)."""
    ab_atoms: list[tuple[float, float, float]] = []
    ag_atoms: list[tuple[float, float, float]] = []
    ab_res: set[tuple[str, str]] = set()

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  ") or len(line) < 54:
            continue
        atom_name = line[12:16].strip()
        if atom_name.upper().startswith("H"):
            continue
        chain = line[21].strip() or "A"
        resseq = line[22:26].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        if chain in ("H", "L"):
            ab_atoms.append((x, y, z))
            if atom_name == "CA":
                ab_res.add((chain, resseq))
        else:
            ag_atoms.append((x, y, z))

    contacts = 0
    clashes = 0
    for ax, ay, az in ab_atoms:
        for gx, gy, gz in ag_atoms:
            d2 = (ax - gx) ** 2 + (ay - gy) ** 2 + (az - gz) ** 2
            if d2 <= 25.0:
                contacts += 1
            if d2 < 4.0:
                clashes += 1

    return {
        "antibody_residues": len(ab_res),
        "interface_contacts_5a": contacts,
        "clashes_lt_2a": clashes,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run RFantibody de novo CDR design.")
    parser.add_argument("--target-pdb", required=True)
    parser.add_argument("--framework-pdb", default="")
    parser.add_argument("--best-out", required=True)
    parser.add_argument("--all-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--format", default="nanobody", choices=["nanobody", "scfv"])
    parser.add_argument("--design-loops", default="H1:7,H2:6,H3:5-13")
    parser.add_argument("--hotspots", default="")
    parser.add_argument("--num-designs", type=int, default=2)
    parser.add_argument("--diffuser-t", type=int, default=50)
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    target_pdb = Path(args.target_pdb).resolve()
    if not target_pdb.is_file():
        raise FileNotFoundError(f"Target antigen PDB not found: {target_pdb}")

    repo_dir, weights_path = _ensure_rfantibody_repo()
    framework_pdb = (
        Path(args.framework_pdb).resolve()
        if args.framework_pdb.strip() and Path(args.framework_pdb.strip()).is_file()
        else _resolve_default_framework(repo_dir, args.format)
    )

    loops_arg = _format_design_loops(args.design_loops)
    hotspots_arg = _format_hotspots(args.hotspots)

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    py_paths = [str(repo_dir), str(repo_dir / "src")]
    se3_dir = repo_dir / "include" / "SE3Transformer"
    if se3_dir.is_dir():
        py_paths.append(str(se3_dir))
    if env.get("PYTHONPATH"):
        py_paths.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(py_paths)
    env["DGLBACKEND"] = "pytorch"
    if args.compute_device == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory(prefix="rfab_") as tmp:
        out_dir = Path(tmp) / "ab_out"
        out_dir.mkdir()
        out_prefix = out_dir / "ab_design"
        cmd = [
            sys.executable,
            str(repo_dir / "scripts" / "rfdiffusion_inference.py"),
            "--config-name",
            "antibody",
            f"antibody.target_pdb={target_pdb}",
            f"antibody.framework_pdb={framework_pdb}",
            f"inference.ckpt_override_path={weights_path}",
            f"antibody.design_loops={loops_arg}",
            f"inference.num_designs={max(1, args.num_designs)}",
            f"diffuser.T={max(15, args.diffuser_t)}",
            f"inference.output_prefix={out_prefix}",
        ]
        if hotspots_arg:
            cmd.append(f"ppi.hotspot_res={hotspots_arg}")

        actual_device = "cpu" if args.compute_device == "cpu" else "gpu"
        res = subprocess.run(cmd, cwd=repo_dir, env=env, capture_output=True, text=True)
        err_lower = f"{res.stderr}\n{res.stdout}".lower()
        gpu_err = any(
            tok in err_lower
            for tok in ("cuda", "no kernel image", "not compatible", "cublas", "cudnn", "out of memory")
        )
        if res.returncode != 0 and (args.compute_device == "auto" or (args.compute_device == "gpu" and gpu_err)):
            print(
                "[rfantibody] GPU/CUDA unavailable or unsupported on host; falling back to CPU.",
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
                    "RFantibody failed on both GPU and CPU fallback.\n"
                    f"GPU STDERR:\n{res.stderr[-1800:]}\nCPU STDERR:\n{res_cpu.stderr[-1800:]}"
                )
        elif res.returncode != 0:
            raise RuntimeError(
                f"RFantibody failed (exit {res.returncode}):\n"
                f"STDOUT:\n{res.stdout[-1200:]}\nSTDERR:\n{res.stderr[-1800:]}"
            )

        pdb_designs = sorted(out_dir.glob("ab_design_*.pdb"))
        if not pdb_designs:
            raise RuntimeError("RFantibody finished without producing ab_design_*.pdb files.")

        scored = [(p, _score_interface(p)) for p in pdb_designs]
        scored.sort(key=lambda item: (item[1]["clashes_lt_2a"], -item[1]["interface_contacts_5a"]))

        best_out = Path(args.best_out)
        all_out = Path(args.all_out)
        table_out = Path(args.table_out)
        summary_out = Path(args.summary_out)
        for p in (best_out, all_out, table_out, summary_out):
            p.parent.mkdir(parents=True, exist_ok=True)

        shutil.copy2(scored[0][0], best_out)

        multi_lines: list[str] = []
        tsv_lines: list[str] = ["design_id\tantibody_residues\tinterface_contacts_5a\tclashes_lt_2a"]
        for idx, (p, m) in enumerate(scored, start=1):
            multi_lines.append(f"MODEL     {idx:4d}")
            for ln in p.read_text(encoding="utf-8", errors="ignore").splitlines():
                if not ln.startswith(("MODEL", "ENDMDL", "END")):
                    multi_lines.append(ln)
            multi_lines.append("ENDMDL")
            tsv_lines.append(
                f"{p.stem}\t{m['antibody_residues']}\t{m['interface_contacts_5a']}\t{m['clashes_lt_2a']}"
            )
        multi_lines.append("END")

        all_out.write_text("\n".join(multi_lines) + "\n", encoding="utf-8")
        table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

        summary = {
            "antibody_format": args.format,
            "framework_pdb": framework_pdb.name,
            "design_loops": loops_arg,
            "hotspot_residues": hotspots_arg or "unguided",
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
