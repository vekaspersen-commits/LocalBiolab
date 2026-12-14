"""LigandMPNN active-site / binding-pocket design wrapper with ligand proximity auto-selection."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

_WATER_RES = {"HOH", "WAT", "DOD", "H2O", "SOL"}
_ION_RES = {"NA", "CL", "K", "MG", "CA", "ZN", "FE", "MN", "CU"}
_POLYMER_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "CYX", "GLN", "GLU", "GLY",
    "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "MSE",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "PYL",
}


def _parse_res_tokens(raw: str) -> list[str]:
    tokens = [tok.strip() for tok in re.split(r"[\s,;]+", raw.strip()) if tok.strip()]
    return list(dict.fromkeys(tokens))


def _detect_pocket_residues(pdb_path: Path, radius_a: float) -> tuple[list[str], list[str]]:
    """Return (pocket_residue_ids_like_A45, ligand_resnames) from PDB ATOM vs HETATM coordinates."""
    prot_atoms: list[tuple[str, float, float, float]] = []
    lig_atoms: list[tuple[float, float, float]] = []
    lig_resnames: list[str] = []

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6].strip().upper()
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        resname = line[17:20].strip().upper()
        if resname in _WATER_RES:
            continue
        atom_name = line[12:16].strip()
        if atom_name.upper().startswith("H"):
            continue
        chain = (line[21].strip() or "A")
        resseq = line[22:26].strip()
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue

        if rec == "ATOM" and resname in _POLYMER_RES:
            prot_atoms.append((f"{chain}{resseq}", x, y, z))
        elif rec == "HETATM":
            lig_atoms.append((x, y, z))
            if resname not in lig_resnames:
                lig_resnames.append(resname)

    if not lig_atoms:
        return [], []

    r2 = radius_a * radius_a
    pocket: list[str] = []
    seen: set[str] = set()
    for res_id, px, py, pz in prot_atoms:
        if res_id in seen:
            continue
        for lx, ly, lz in lig_atoms:
            d2 = (px - lx) ** 2 + (py - ly) ** 2 + (pz - lz) ** 2
            if d2 <= r2:
                seen.add(res_id)
                pocket.append(res_id)
                break
    return pocket, lig_resnames


def _parse_pocket_tsv(tsv_path: Path) -> list[str]:
    if not tsv_path.is_file():
        return []
    out: list[str] = []
    with tsv_path.open("r", encoding="utf-8", errors="ignore") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            norm = {str(k).strip().lower(): str(v).strip() for k, v in row.items() if k}
            if "residue_id" in norm and norm["residue_id"]:
                out.append(norm["residue_id"])
            elif "chain" in norm and ("resnum" in norm or "residue" in norm or "resseq" in norm):
                ch = norm["chain"] or "A"
                rn = norm.get("resnum") or norm.get("resseq") or norm.get("residue") or ""
                digits = "".join(c for c in rn if c.isdigit() or c == "-")
                if digits:
                    out.append(f"{ch}{digits}")
    return list(dict.fromkeys(out))


def _download_file(url: str, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "LocalBiolab/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
        shutil.copyfileobj(resp, out)
    tmp.replace(dst)


def _find_url_in_script(script_text: str, filename: str) -> str:
    m = re.search(rf"https?://\S*{re.escape(filename)}", script_text)
    if m:
        return m.group(0).rstrip('"\')')
    return f"https://files.ipd.uw.edu/pub/ligandmpnn/{filename}"


def _ensure_ligandmpnn_repo(need_sc_packer: bool) -> tuple[Path, Path, Path | None]:
    cache_root = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "ligandmpnn"
    run_py = cache_root / "run.py"
    if not run_py.is_file():
        cache_root.parent.mkdir(parents=True, exist_ok=True)
        if cache_root.exists():
            shutil.rmtree(cache_root)
        res = subprocess.run(
            ["git", "clone", "--depth", "1", "https://github.com/dauparas/LigandMPNN.git", str(cache_root)],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0 or not run_py.is_file():
            raise RuntimeError(f"Failed cloning dauparas/LigandMPNN: {res.stderr.strip() or res.stdout.strip()}")

    params_dir = cache_root / "model_params"
    params_dir.mkdir(parents=True, exist_ok=True)
    get_params = cache_root / "get_model_params.sh"
    script_text = get_params.read_text(encoding="utf-8", errors="ignore") if get_params.is_file() else ""

    lig_ckpt = params_dir / "ligandmpnn_v_32_010_25.pt"
    if not lig_ckpt.is_file():
        _download_file(_find_url_in_script(script_text, lig_ckpt.name), lig_ckpt)

    sc_ckpt: Path | None = None
    if need_sc_packer:
        sc_ckpt = params_dir / "ligandmpnn_sc_v_32_002_16.pt"
        if not sc_ckpt.is_file():
            _download_file(_find_url_in_script(script_text, sc_ckpt.name), sc_ckpt)

    return cache_root, lig_ckpt, sc_ckpt


def _parse_fasta_records(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []

    def _flush() -> None:
        if cur_hdr is None:
            return
        seq = "".join(chunks)
        id_m = re.search(r"\bid=(\d+)", cur_hdr)
        ov_m = re.search(r"overall_confidence=([0-9eE.+-]+)", cur_hdr)
        lc_m = re.search(r"ligand_confidence=([0-9eE.+-]+)", cur_hdr)
        sr_m = re.search(r"seq_rec=([0-9eE.+-]+)", cur_hdr)
        idx = id_m.group(1) if id_m else str(len(rows))
        is_native = not rows and ("id=" not in cur_hdr or idx == "0" and "overall_confidence" not in cur_hdr)
        tag = "native_ref" if is_native else f"ligandmpnn_design_{idx}"
        rows.append(
            {
                "id": tag,
                "sample_idx": idx,
                "header": cur_hdr,
                "seq": seq,
                "overall_confidence": ov_m.group(1) if ov_m else "-",
                "ligand_confidence": lc_m.group(1) if lc_m else "-",
                "seq_recovery": sr_m.group(1) if sr_m else "-",
            }
        )

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            cur_hdr = line[1:].strip()
            chunks = []
        elif cur_hdr is not None:
            chunks.append(line)
    _flush()
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Run LigandMPNN enzyme pocket design.")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--pocket-tsv", default="")
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--design-scope", default="auto_ligand_pocket")
    parser.add_argument("--pocket-radius", type=float, default=6.0)
    parser.add_argument("--locked", default="")
    parser.add_argument("--explicit", default="")
    parser.add_argument("--num-designs", type=int, default=8)
    parser.add_argument("--temp", type=float, default=0.1)
    parser.add_argument("--pack-sc", default="true")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    pdb_path = Path(args.pdb).resolve()
    if not pdb_path.is_file():
        raise FileNotFoundError(f"Input structure PDB not found: {pdb_path}")

    pack_sc = str(args.pack_sc).strip().lower() in ("1", "true", "yes")
    locked_set = set(_parse_res_tokens(args.locked))

    detected_pocket, lig_resnames = _detect_pocket_residues(pdb_path, args.pocket_radius)
    tsv_pocket = _parse_pocket_tsv(Path(args.pocket_tsv).resolve()) if args.pocket_tsv.strip() else []

    redesigned_list: list[str] = []
    if args.design_scope == "auto_ligand_pocket":
        raw_pocket = tsv_pocket if tsv_pocket else detected_pocket
        redesigned_list = [r for r in raw_pocket if r not in locked_set]
    elif args.design_scope == "explicit_residues":
        redesigned_list = [r for r in _parse_res_tokens(args.explicit) if r not in locked_set]

    repo_dir, lig_ckpt, sc_ckpt = _ensure_ligandmpnn_repo(need_sc_packer=pack_sc)
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))

    with tempfile.TemporaryDirectory(prefix="ligmpnn_") as tmp:
        out_dir = Path(tmp) / "out"
        out_dir.mkdir()
        cmd = [
            sys.executable,
            str(repo_dir / "run.py"),
            "--model_type",
            "ligand_mpnn",
            "--checkpoint_ligand_mpnn",
            str(lig_ckpt),
            "--pdb_path",
            str(pdb_path),
            "--out_folder",
            str(out_dir),
            "--batch_size",
            "1",
            "--number_of_batches",
            str(max(1, args.num_designs)),
            "--temperature",
            f"{args.temp:.3f}",
            "--seed",
            str(args.seed),
            "--ligand_mpnn_use_atom_context",
            "1",
        ]
        if redesigned_list:
            cmd.extend(["--redesigned_residues", " ".join(redesigned_list)])
        elif locked_set:
            cmd.extend(["--fixed_residues", " ".join(sorted(locked_set))])

        if pack_sc and sc_ckpt is not None:
            cmd.extend([
                "--pack_side_chains",
                "1",
                "--checkpoint_path_sc",
                str(sc_ckpt),
                "--pack_with_ligand_context",
                "1",
                "--number_of_packs_per_design",
                "1",
            ])

        res = subprocess.run(cmd, cwd=repo_dir, env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(
                f"LigandMPNN failed (exit {res.returncode}):\n"
                f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

        fa_files = sorted((out_dir / "seqs").glob("*.fa"))
        if not fa_files:
            raise RuntimeError("LigandMPNN finished without producing a FASTA file in seqs/.")
        rows = _parse_fasta_records(fa_files[0].read_text(encoding="utf-8", errors="ignore"))

        designs = [r for r in rows if r["id"] != "native_ref"]
        def _sort_key(r: dict[str, str]) -> float:
            try:
                return float(r["ligand_confidence"])
            except ValueError:
                try:
                    return float(r["overall_confidence"])
                except ValueError:
                    return -999.0

        designs.sort(key=_sort_key, reverse=True)

        fasta_out = Path(args.fasta_out)
        table_out = Path(args.table_out)
        pdb_out = Path(args.pdb_out)
        summary_out = Path(args.summary_out)
        for p in (fasta_out, table_out, pdb_out, summary_out):
            p.parent.mkdir(parents=True, exist_ok=True)

        fasta_lines: list[str] = []
        tsv_lines: list[str] = ["design_id\toverall_confidence\tligand_confidence\tseq_recovery\tlength\tsequence"]
        for r in designs:
            fasta_lines.append(f">{r['id']} {r['header']}\n{r['seq']}")
            tsv_lines.append(
                f"{r['id']}\t{r['overall_confidence']}\t{r['ligand_confidence']}\t{r['seq_recovery']}\t{len(r['seq'])}\t{r['seq']}"
            )
        fasta_out.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
        table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

        # Select best packed PDB (if packing ran) or backbone PDB
        best_idx = designs[0]["sample_idx"] if designs else "1"
        packed_pdbs = sorted((out_dir / "packed").glob("*.pdb")) if (out_dir / "packed").is_dir() else []
        bb_pdbs = sorted((out_dir / "backbones").glob("*.pdb")) if (out_dir / "backbones").is_dir() else []
        chosen_pdb: Path | None = None
        for cand in packed_pdbs + bb_pdbs:
            if f"_{best_idx}_" in cand.name or cand.stem.endswith(f"_{best_idx}"):
                chosen_pdb = cand
                break
        if chosen_pdb is None:
            chosen_pdb = packed_pdbs[0] if packed_pdbs else (bb_pdbs[0] if bb_pdbs else pdb_path)
        shutil.copy2(chosen_pdb, pdb_out)

        summary = {
            "design_scope": args.design_scope,
            "detected_ligands": lig_resnames,
            "pocket_radius_angstrom": args.pocket_radius,
            "redesigned_residues": redesigned_list,
            "locked_residues": sorted(locked_set),
            "num_designs": len(designs),
            "pack_side_chains": pack_sc,
            "best_design_id": designs[0]["id"] if designs else None,
            "best_ligand_confidence": designs[0]["ligand_confidence"] if designs else None,
            "best_overall_confidence": designs[0]["overall_confidence"] if designs else None,
            "best_pdb_source": chosen_pdb.name,
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
