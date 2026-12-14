"""Generate 3D SDF, MOL2, and PDB ligand structures from a pasted SMILES string."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

_FORBIDDEN_CHARS = frozenset(";|&$`><\n\r")


def clean_smiles(raw: str) -> str:
    """Trim whitespace/optional title column from a pasted SMILES string and validate it."""
    stripped = raw.strip()
    if not stripped:
        raise ValueError("SMILES input is empty. Paste a valid SMILES notation string.")
    first_line = next((ln.strip() for ln in stripped.splitlines() if ln.strip()), "")
    token = first_line.split()[0] if first_line else ""
    if not token or not token.isascii() or any(ch in _FORBIDDEN_CHARS for ch in token):
        raise ValueError(f"Invalid SMILES notation: {raw!r}")
    return token


def _run_obabel(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Build 3D SDF/MOL2/PDB ligand from SMILES.")
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--name", default="ligand")
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--quality", default="med", choices=["med", "best", "fast"])
    parser.add_argument("--sdf-out", type=Path, required=True)
    parser.add_argument("--mol2-out", type=Path, required=True)
    parser.add_argument("--pdb-out", type=Path, required=True)
    args = parser.parse_args()

    smi = clean_smiles(args.smiles)
    title = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in args.name.strip()) or "ligand"

    for out_p in (args.sdf_out, args.mol2_out, args.pdb_out):
        out_p.parent.mkdir(parents=True, exist_ok=True)

    # 1. Generate 3D SDF conformer from SMILES
    sdf_cmd = [
        "obabel",
        f"-:{smi}",
        "-osdf",
        "-O",
        str(args.sdf_out),
        "--gen3d",
        args.quality,
        "-p",
        f"{args.ph:.1f}",
        "--title",
        title,
    ]
    res = _run_obabel(sdf_cmd)
    if res.returncode != 0 or not args.sdf_out.is_file() or args.sdf_out.stat().st_size == 0:
        fallback_cmd = [
            "obabel",
            f"-:{smi}",
            "-osdf",
            "-O",
            str(args.sdf_out),
            "--gen3d",
            "-p",
            f"{args.ph:.1f}",
            "--title",
            title,
        ]
        res = _run_obabel(fallback_cmd)
        if res.returncode != 0 or not args.sdf_out.is_file() or args.sdf_out.stat().st_size == 0:
            detail = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            raise RuntimeError(f"OpenBabel failed generating 3D structure from SMILES {smi!r}: {detail}")

    # 2. Convert SDF -> SYBYL MOL2 (with Gasteiger charges) & PDB (for 3D preview)
    for fmt, out_path, extra in (
        ("mol2", args.mol2_out, ["--partialcharge", "gasteiger"]),
        ("pdb", args.pdb_out, []),
    ):
        conv = _run_obabel(["obabel", "-isdf", str(args.sdf_out), f"-o{fmt}", "-O", str(out_path), *extra])
        if conv.returncode != 0 or not out_path.is_file() or out_path.stat().st_size == 0:
            detail = conv.stderr.strip() or conv.stdout.strip() or f"exit code {conv.returncode}"
            raise RuntimeError(f"OpenBabel failed converting SDF to {fmt.upper()}: {detail}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
