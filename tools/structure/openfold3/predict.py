"""OpenFold3 biomolecular structure prediction wrapper with FASTA-to-query-JSON builder."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in ("1", "true", "yes", "on")


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, "".join(chunks)))
            cur_id = line[1:].strip().split()[0] if line[1:].strip() else f"chain_{len(records) + 1}"
            chunks = []
        elif cur_id is not None:
            chunks.append(line)
    if cur_id is not None:
        records.append((cur_id, "".join(chunks)))
    return records


def _nw_align(seq_a: str, seq_b: str) -> tuple[str, str]:
    n, m = len(seq_a), len(seq_b)
    gap = -2
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap
    for j in range(1, m + 1):
        dp[0][j] = j * gap
    for i in range(1, n + 1):
        ai = seq_a[i - 1]
        row = dp[i]
        prev = dp[i - 1]
        for j in range(1, m + 1):
            sub = 2 if ai == seq_b[j - 1] else -1
            diag = prev[j - 1] + sub
            up = prev[j] + gap
            left = row[j - 1] + gap
            row[j] = diag if diag >= up and diag >= left else (up if up >= left else left)
    out_a: list[str] = []
    out_b: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            sub = 2 if seq_a[i - 1] == seq_b[j - 1] else -1
            if dp[i][j] == dp[i - 1][j - 1] + sub:
                out_a.append(seq_a[i - 1])
                out_b.append(seq_b[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            out_a.append(seq_a[i - 1])
            out_b.append("-")
            i -= 1
        else:
            out_a.append("-")
            out_b.append(seq_b[j - 1])
            j -= 1
    out_a.reverse()
    out_b.reverse()
    return "".join(out_a), "".join(out_b)


def prepare_local_msa(msa_path: Path, query_seq: str, work_dir: Path) -> Path:
    """Normalize local MSA (.sto, .a3m, or aligned FASTA) into OpenFold3-ready .sto or .a3m."""
    suf = msa_path.suffix.lower()
    if suf in (".sto", ".stk"):
        dst = work_dir / "colabfold_main.sto"
        shutil.copy2(msa_path, dst)
        return dst
    if suf == ".a3m":
        dst = work_dir / "colabfold_main.a3m"
        shutil.copy2(msa_path, dst)
        return dst

    records = _parse_fasta(msa_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise ValueError(f"Precomputed MSA '{msa_path}' contains no sequences.")

    q_clean = "".join(c for c in query_seq.upper() if c.isalpha())

    # Locate exact or closest row matching query_seq (MUSCLE may reorder sequences)
    match_idx: int | None = None
    if q_clean:
        for idx, (_, seq) in enumerate(records):
            ug = "".join(c for c in seq.upper() if c not in ("-", ".", " ", "*"))
            if ug == q_clean:
                match_idx = idx
                break

    if match_idx is None and q_clean:
        # Thread query_seq onto best k-mer homolog in MSA so match columns align 1:1 to query_seq
        k = 5
        q_kmers = {q_clean[i : i + k] for i in range(max(0, len(q_clean) - k + 1))}
        best_idx = 0
        best_score = -1.0
        for idx, (_, seq) in enumerate(records):
            ug = "".join(c for c in seq.upper() if c not in ("-", ".", " ", "*"))
            if len(ug) >= k and q_kmers:
                ug_kmers = {ug[i : i + k] for i in range(len(ug) - k + 1)}
                sc = len(q_kmers & ug_kmers) / max(1, min(len(q_kmers), len(ug_kmers)))
            else:
                sc = 0.0
            if sc > best_score:
                best_score = sc
                best_idx = idx
        tpl_aligned = records[best_idx][1]
        tpl_cols = [c for c, ch in enumerate(tpl_aligned) if ch not in ("-", ".", " ", "*")]
        tpl_ug = "".join(tpl_aligned[c].upper() for c in tpl_cols)
        aln_q, aln_tpl = _nw_align(q_clean, tpl_ug)
        max_w = max(len(s) for _, s in records)
        col_q = ["-"] * max_w
        ins_after: dict[int, list[str]] = {}
        t_ptr = 0
        last_col = -1
        for qc, tc in zip(aln_q, aln_tpl):
            if tc != "-":
                col = tpl_cols[t_ptr]
                t_ptr += 1
                col_q[col] = qc
                last_col = col
            else:
                ins_after.setdefault(last_col, []).append(qc)
        padded_records = [(h, s if len(s) >= max_w else s + "-" * (max_w - len(s))) for h, s in records]
        q_full: list[str] = []
        if -1 in ins_after:
            q_full.extend(ins_after[-1])
        for c in range(max_w):
            q_full.append(col_q[c])
            if c in ins_after:
                q_full.extend(ins_after[c])
        rebuilt: list[tuple[str, str]] = [("query", "".join(q_full))]
        for h, s in padded_records:
            row_chars: list[str] = []
            if -1 in ins_after:
                row_chars.extend("-" * len(ins_after[-1]))
            for c in range(max_w):
                row_chars.append(s[c])
                if c in ins_after:
                    row_chars.extend("-" * len(ins_after[c]))
            rebuilt.append((h, "".join(row_chars)))
        records = rebuilt
        match_idx = 0
    elif match_idx is None:
        match_idx = 0

    ref_aligned = records[match_idx][1]
    keep_cols = [idx for idx, ch in enumerate(ref_aligned) if ch not in ("-", ".", " ", "*")]
    if not keep_cols:
        raise ValueError(f"Reference row in precomputed MSA '{msa_path}' contains only gaps.")
    keep_set = set(keep_cols)

    q_out = q_clean or "".join(ref_aligned[idx].upper() for idx in keep_cols)
    out_lines = [f">query\n{q_out}\n"]

    for idx, (hdr, seq) in enumerate(records):
        if idx == match_idx:
            continue
        pieces: list[str] = []
        has_match_aa = False
        for c, ch in enumerate(seq):
            if c in keep_set:
                if ch in ("-", ".", " ", "*"):
                    pieces.append("-")
                else:
                    up = ch.upper()
                    pieces.append(up)
                    has_match_aa = True
            else:
                if ch.isalpha():
                    pieces.append(ch.lower())
        if len(seq) < len(ref_aligned):
            for c in range(len(seq), len(ref_aligned)):
                if c in keep_set:
                    pieces.append("-")
        if has_match_aa:
            out_lines.append(f">{hdr}\n{''.join(pieces)}\n")

    dst = work_dir / "colabfold_main.a3m"
    dst.write_text("".join(out_lines), encoding="utf-8")
    return dst


def build_query_json(
    fasta_text: str,
    ligand_smiles: str = "",
    precomputed_msa_path: str | None = None,
) -> dict[str, Any]:
    """Build strict OpenFold3 InferenceQuerySet JSON from FASTA protein chains plus optional SMILES/MSA."""
    records = _parse_fasta(fasta_text)
    if not records:
        raise ValueError("Input FASTA contains no protein sequences for OpenFold3.")

    chains: list[dict[str, Any]] = []
    for idx, (_seq_id, seq) in enumerate(records):
        chain_letter = chr(ord("A") + (idx % 26))
        if idx >= 26:
            chain_letter = f"{chain_letter}{idx // 26}"
        clean_seq = "".join(ch for ch in seq.upper() if ch.isalpha())
        if not clean_seq:
            continue
        chain_obj: dict[str, Any] = {
            "chain_ids": [chain_letter],
            "molecule_type": "protein",
            "sequence": clean_seq,
        }
        if idx == 0 and precomputed_msa_path and str(precomputed_msa_path).strip():
            chain_obj["main_msa_file_paths"] = [str(precomputed_msa_path).strip()]
        chains.append(chain_obj)

    if not chains:
        raise ValueError("Input FASTA sequences contain no valid amino-acid characters.")

    smiles = ligand_smiles.strip()
    if smiles:
        lig_id = chr(ord("A") + (len(chains) % 26))
        if len(chains) >= 26:
            lig_id = f"{lig_id}{len(chains) // 26}"
        chains.append(
            {
                "chain_ids": [lig_id],
                "molecule_type": "ligand",
                "smiles": smiles,
            }
        )

    return {"queries": {"localbiolab_query": {"chains": chains}}}


def build_runner_yaml(memory_mode: str) -> dict[str, Any]:
    """Build OpenFold3 runner.yaml overriding precision, low_mem preset, and CPU/GPU accelerator."""
    mode = memory_mode.strip().lower()
    if mode == "cpu_ram_only":
        return {
            "pl_trainer_args": {
                "accelerator": "cpu",
                "devices": 1,
                "precision": "32-true",
            },
            "model_update": {
                "presets": ["predict", "low_mem"],
                "custom": {
                    "settings": {
                        "memory": {
                            "eval": {
                                "use_triton_triangle_kernels": False,
                            }
                        }
                    }
                },
            },
            "data_module_args": {
                "num_workers": 1,
            },
        }
    if mode == "standard_gpu":
        return {
            "pl_trainer_args": {
                "accelerator": "gpu",
                "devices": 1,
                "precision": "bf16-mixed",
            },
            "model_update": {
                "presets": ["predict"],
            },
        }
    return {
        "pl_trainer_args": {
            "accelerator": "gpu",
            "devices": 1,
            "precision": "bf16-mixed",
        },
        "model_update": {
            "presets": ["predict", "low_mem"],
        },
        "data_module_args": {
            "num_workers": 1,
        },
    }


def _cif_to_pdb(cif_path: Path, pdb_out: Path) -> None:
    try:
        import biotite.structure.io.pdb as pdb_io
        import biotite.structure.io.pdbx as pdbx

        cf = pdbx.CIFFile.read(str(cif_path))
        atoms = pdbx.get_structure(cf, model=1, extra_fields=["b_factor"])
        pf = pdb_io.PDBFile()
        pf.set_structure(atoms)
        pf.write(str(pdb_out))
        return
    except Exception:
        pass

    from Bio.PDB import MMCIFParser, PDBIO

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("openfold3", str(cif_path))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_out))


def main() -> int:
    parser = argparse.ArgumentParser(description="Run OpenFold3 prediction.")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--precomputed-msa", default="")
    parser.add_argument("--cif-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--report-out", required=True)
    parser.add_argument("--use-msa-server", default="true")
    parser.add_argument("--use-templates", default="false")
    parser.add_argument("--diffusion-samples", type=int, default=1)
    parser.add_argument("--model-seeds", type=int, default=1)
    parser.add_argument("--ligand-smiles", default="")
    parser.add_argument("--checkpoint-path", default="")
    parser.add_argument(
        "--memory-mode",
        choices=["low_mem_gpu", "standard_gpu", "cpu_ram_only"],
        default="low_mem_gpu",
    )
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    if not shutil.which("run_openfold"):
        print(
            "OpenFold3 CLI 'run_openfold' not found. Install the OpenFold3 environment and setup weights first.",
            file=sys.stderr,
        )
        return 1

    ckpt = args.checkpoint_path.strip()
    cache_dir = Path(os.environ.get("OPENFOLD_CACHE") or (Path.home() / ".openfold3"))
    if not ckpt and not any(cache_dir.glob("*.pt")):
        setup_bin = shutil.which("setup_openfold")
        if setup_bin:
            setup_res = subprocess.run(
                [setup_bin, "--non-interactive"],
                shell=False,
                capture_output=True,
                text=True,
            )
            if setup_res.returncode != 0:
                msg = setup_res.stderr.strip() or setup_res.stdout.strip() or f"exit {setup_res.returncode}"
                print(f"OpenFold3 parameter setup failed: {msg}", file=sys.stderr)
                return setup_res.returncode or 1

    cif_out = Path(args.cif_out)
    pdb_out = Path(args.pdb_out)
    report_out = Path(args.report_out)
    for p in (cif_out, pdb_out, report_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    fasta_text = Path(args.fasta).read_text(encoding="utf-8", errors="replace")
    active_memory_mode = args.memory_mode
    runner_cfg = build_runner_yaml(active_memory_mode)

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    env["MKL_NUM_THREADS"] = str(max(1, args.threads))
    if active_memory_mode == "cpu_ram_only":
        env["CUDA_VISIBLE_DEVICES"] = ""
    else:
        env.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")

    import yaml

    msa_raw = args.precomputed_msa.strip()
    msa_file = Path(msa_raw) if msa_raw else None
    has_local_msa = msa_file is not None and msa_file.is_file()

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        staged_msa: str | None = None
        if has_local_msa:
            first_recs = _parse_fasta(fasta_text)
            q_seq = "".join(c for c in first_recs[0][1].upper() if c.isalpha()) if first_recs else ""
            staged_msa = str(prepare_local_msa(msa_file, q_seq, work))

        query_obj = build_query_json(
            fasta_text,
            args.ligand_smiles,
            precomputed_msa_path=staged_msa,
        )
        use_msa_server = False if has_local_msa else _parse_bool(args.use_msa_server)

        q_json = work / "queries.json"
        r_yaml = work / "runner.yaml"
        out_dir = work / "of3_out"
        q_json.write_text(json.dumps(query_obj, indent=2), encoding="utf-8")
        r_yaml.write_text(yaml.safe_dump(runner_cfg, sort_keys=False), encoding="utf-8")

        cmd = [
            "run_openfold",
            "predict",
            f"--query-json={q_json}",
            f"--runner-yaml={r_yaml}",
            f"--output-dir={out_dir}",
            f"--use-msa-server={'true' if use_msa_server else 'false'}",
            f"--use-templates={'true' if _parse_bool(args.use_templates) else 'false'}",
            "--num-diffusion-samples",
            str(max(1, args.diffusion_samples)),
            "--num-model-seeds",
            str(max(1, args.model_seeds)),
        ]
        if ckpt:
            cmd.extend(["--inference-ckpt-path", ckpt])

        res = subprocess.run(cmd, env=env, shell=False, capture_output=True, text=True)
        if res.returncode != 0 and active_memory_mode != "cpu_ram_only":
            err_text = f"{res.stderr}\n{res.stdout}".lower()
            if any(
                tok in err_text
                for tok in ("out of memory", "cuda", "no kernel image", "cublas", "cudnn", "triton")
            ):
                print(
                    f"OpenFold3 GPU execution failed ({active_memory_mode}); retrying with cpu_ram_only...",
                    file=sys.stderr,
                )
                active_memory_mode = "cpu_ram_only"
                r_yaml.write_text(yaml.safe_dump(build_runner_yaml(active_memory_mode), sort_keys=False), encoding="utf-8")
                cpu_env = dict(env)
                cpu_env["CUDA_VISIBLE_DEVICES"] = ""
                res = subprocess.run(cmd, env=cpu_env, shell=False, capture_output=True, text=True)

        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"OpenFold3 failed: {msg}", file=sys.stderr)
            return res.returncode or 1

        cifs = sorted(out_dir.rglob("*.cif"))
        if not cifs:
            detail = (res.stderr or res.stdout or "").strip()
            tail = detail[-1200:] if len(detail) > 1200 else detail
            print(
                f"OpenFold3 finished without producing a .cif structure.{(' Details: ' + tail) if tail else ''}",
                file=sys.stderr,
            )
            return 1

        shutil.copy2(cifs[0], cif_out)
        _cif_to_pdb(cifs[0], pdb_out)

        conf_files = sorted(out_dir.rglob("*confidence*.json"))
        conf_data: dict[str, Any] = {
            "chains": len(query_obj["queries"]["localbiolab_query"]["chains"]),
            "num_diffusion_samples": args.diffusion_samples,
            "num_model_seeds": args.model_seeds,
            "memory_mode": active_memory_mode,
            "msa_source": "precomputed_local"
            if has_local_msa
            else ("colabfold_server" if use_msa_server else "none"),
            "predicted_cif_file": cifs[0].name,
        }
        if conf_files:
            try:
                conf_data["openfold3_metrics"] = json.loads(
                    conf_files[0].read_text(encoding="utf-8", errors="replace")
                )
            except json.JSONDecodeError:
                pass
        report_out.write_text(json.dumps(conf_data, indent=2), encoding="utf-8")

    print(f"OpenFold3 prediction complete ({cif_out.name}, {pdb_out.name}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
