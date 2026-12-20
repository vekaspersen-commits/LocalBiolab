"""Predict enzyme kcat, Km, and kcat/Km from protein FASTA and substrate SMILES/SDF using CataPro."""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import SeqIO

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_CATAPRO_REPO = "https://github.com/zchwang/CataPro.git"


def _short_label(eid: str, max_len: int = 26) -> str:
    """Shorten long sequence IDs from the middle so trailing variant indices stay distinct."""
    return eid if len(eid) <= max_len else f"{eid[:12]}…{eid[-11:]}"


def _cache_dir() -> Path:
    return Path.home() / ".local" / "share" / "localbiolab" / "cache" / "catapro"


def _resolve_substrate_smiles(ligand_arg: str, smiles_arg: str) -> str:
    lp = Path(ligand_arg.strip()) if ligand_arg.strip() else None
    if lp is not None and lp.is_file():
        from rdkit import Chem

        ext = lp.suffix.lower()
        mol = None
        if ext == ".sdf":
            mols = [m for m in Chem.SDMolSupplier(str(lp), removeHs=True) if m is not None]
            mol = mols[0] if mols else None
        elif ext == ".mol2":
            mol = Chem.MolFromMol2File(str(lp), removeHs=True)
        else:
            mol = Chem.MolFromMolFile(str(lp), removeHs=True)
        if mol is not None:
            return Chem.MolToSmiles(mol)
    sm = smiles_arg.strip()
    if not sm:
        raise ValueError("Provide a substrate SMILES string or connect a valid SDF/MOL2 ligand file.")
    return sm


def _ensure_catapro_assets() -> tuple[Path, Path, Path]:
    try:
        import google.protobuf  # noqa: F401
    except ImportError:
        subprocess.run(
            [sys.executable, "-m", "pip", "install", "--quiet", "protobuf>=4.25"],
            check=True,
        )

    cache = _cache_dir()
    repo_dir = cache / "CataPro"
    if not (repo_dir / ".git").exists():
        cache.mkdir(parents=True, exist_ok=True)
        res = subprocess.run(
            ["git", "clone", "--depth", "1", _CATAPRO_REPO, str(repo_dir)],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            raise RuntimeError(f"Failed to clone CataPro: {res.stderr.strip()}")

    pred_script = repo_dir / "inference" / "predict.py"
    if not pred_script.is_file():
        pred_script = repo_dir / "predict.py"
    if not pred_script.is_file():
        raise FileNotFoundError(f"CataPro inference script not found inside {repo_dir}.")

    utils_py = pred_script.parent / "utils.py"
    if utils_py.is_file():
        u_txt = utils_py.read_text(encoding="utf-8", errors="ignore")
        if "tokenizer.batch_encode_plus(" in u_txt:
            utils_py.write_text(
                u_txt.replace("tokenizer.batch_encode_plus(", "tokenizer("),
                encoding="utf-8",
            )

    models_dir = repo_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    # Ensure ProtT5 and MolT5 HuggingFace encoder weights are cached under models_dir
    from huggingface_hub import snapshot_download

    prot_t5_dir = models_dir / "prot_t5_xl_uniref50"
    if not (prot_t5_dir / "config.json").is_file():
        snapshot_download(repo_id="Rostlab/prot_t5_xl_uniref50", local_dir=str(prot_t5_dir))
    mol_t5_dir = models_dir / "molt5-base-smiles2caption"
    if not (mol_t5_dir / "config.json").is_file():
        snapshot_download(repo_id="laituan245/molt5-base-smiles2caption", local_dir=str(mol_t5_dir))

    return repo_dir, pred_script, models_dir


def main() -> int:
    parser = argparse.ArgumentParser(description="Predict kcat, Km, and kcat/Km with CataPro.")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--ligand", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--smiles", default="")
    parser.add_argument("--substrate-name", default="")
    parser.add_argument("--seq-type", default="wild", choices=["wild", "mutant"])
    parser.add_argument("--compute-device", default="gpu", choices=["gpu", "auto", "cpu"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    records = list(SeqIO.parse(str(Path(args.fasta).resolve()), "fasta"))
    if not records:
        raise ValueError(f"No protein sequences found in {args.fasta}")

    smiles = _resolve_substrate_smiles(args.ligand, args.smiles)
    sub_label = args.substrate_name.strip() or smiles[:24]

    repo_dir, pred_script, models_dir = _ensure_catapro_assets()

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))

    with tempfile.TemporaryDirectory(prefix="catapro_") as tmp:
        work = Path(tmp)
        inp_csv = work / "catapro_inp.csv"
        out_csv = work / "catapro_out.csv"

        with inp_csv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            # Upstream CataPro inference/predict.py reads with pd.read_csv(..., index_col=0).
            w.writerow(["", "Enzyme_id", "type", "sequence", "smiles"])
            for idx, rec in enumerate(records, start=1):
                seq = "".join(c for c in str(rec.seq).upper() if c.isalpha())
                if seq:
                    w.writerow([idx - 1, rec.id or f"enz_{idx}", args.seq_type, seq, smiles])

        def _make_cmd(dev: str) -> list[str]:
            return [
                sys.executable,
                str(pred_script),
                "-inp_fpath",
                str(inp_csv),
                "-model_dpath",
                str(models_dir),
                "-batch_size",
                "16",
                "-device",
                dev,
                "-out_fpath",
                str(out_csv),
            ]

        if args.compute_device == "cpu":
            actual_device = "cpu"
            env_cpu = dict(env)
            env_cpu["CUDA_VISIBLE_DEVICES"] = ""
            res = subprocess.run(_make_cmd("cpu"), cwd=pred_script.parent, env=env_cpu, capture_output=True, text=True)
        else:
            actual_device = "gpu"
            res = subprocess.run(_make_cmd("cuda:0"), cwd=pred_script.parent, env=env, capture_output=True, text=True)
            if res.returncode != 0 and args.compute_device in ("gpu", "auto"):
                print("[catapro-kinetics] GPU/CUDA execution failed; falling back to CPU.", file=sys.stderr)
                env_cpu = dict(env)
                env_cpu["CUDA_VISIBLE_DEVICES"] = ""
                res_cpu = subprocess.run(_make_cmd("cpu"), cwd=pred_script.parent, env=env_cpu, capture_output=True, text=True)
                if res_cpu.returncode == 0:
                    res = res_cpu
                    actual_device = "cpu (fallback)"
                else:
                    raise RuntimeError(
                        f"CataPro failed on both GPU and CPU fallback.\n"
                        f"GPU STDERR:\n{res.stderr}\nCPU STDERR:\n{res_cpu.stderr}"
                    )

        if res.returncode != 0 or not out_csv.is_file():
            raise RuntimeError(f"CataPro failed (exit {res.returncode}):\n{res.stderr.strip()}")

        raw_rows = list(csv.DictReader(out_csv.open("r", encoding="utf-8")))

    parsed_rows = []
    for r in raw_rows:
        eid = r.get("fasta_id") or r.get("Enzyme_id") or r.get("enzyme_id") or "enzyme"
        # CataPro outputs log10 values or linear values depending on columns (`pred_log10[kcat(s^-1)]` etc.)
        kcat_val = None
        km_val = None
        eff_val = None
        for key, val in r.items():
            kl = key.lower()
            try:
                f = float(val)
            except (TypeError, ValueError):
                continue
            if "kcat/km" in kl or "act" in kl:
                eff_val = 10 ** f if "log10" in kl else f
            elif "kcat" in kl:
                kcat_val = 10 ** f if "log10" in kl else f
            elif "km" in kl:
                km_val = 10 ** f if "log10" in kl else f
        if eff_val is None and kcat_val is not None and km_val is not None and km_val > 0:
            eff_val = kcat_val / km_val
        parsed_rows.append({
            "enzyme_id": eid,
            "substrate": sub_label,
            "smiles": smiles,
            "predicted_kcat_s_inv": round(float(kcat_val or 0.0), 4),
            "predicted_km_mM": round(float(km_val or 0.0), 4),
            "predicted_kcat_over_km_s_mM": round(float(eff_val or 0.0), 4),
        })

    parsed_rows.sort(key=lambda x: -x["predicted_kcat_over_km_s_mM"])

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["enzyme_id", "substrate", "smiles", "predicted_kcat_s_inv", "predicted_km_mM", "predicted_kcat_over_km_s_mM"]
    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(parsed_rows)

    plot_p = Path(args.plot_out).resolve()
    table_p = Path(args.table_out).resolve()
    apply_publication_style(despine=True, grid_axis="x")
    top_rows = parsed_rows[:20]
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        sharey=True,
        figsize=(10.6, max(4.0, 0.48 * len(top_rows) + 1.8)),
        dpi=300,
        facecolor="#FFFFFF",
    )
    apply_publication_style(despine=True, grid_axis="x", ax=ax1)
    apply_publication_style(despine=True, grid_axis="x", ax=ax2)

    labels = [_short_label(r["enzyme_id"]) for r in top_rows]
    y_pos = list(range(len(top_rows)))
    kcats = [r["predicted_kcat_s_inv"] for r in top_rows]
    kms = [r["predicted_km_mM"] for r in top_rows]

    for ax, vals, col, xl, ttl in [
        (ax1, kcats, "#0D9488", "Predicted kcat (s^-1)", "Turnover Number (kcat)"),
        (ax2, kms, "#2563EB", "Predicted Km (mM; lower = tighter binding)", "Michaelis Constant (Km)"),
    ]:
        ax.barh(y_pos, vals, height=0.58, color=col, edgecolor="#111827", lw=0.6)
        max_v = max(vals) if vals and max(vals) > 0 else 1.0
        ax.set_xlim(0.0, max_v * 1.18)
        for y_idx, val in zip(y_pos, vals):
            ax.text(val + max_v * 0.02, y_idx, f"{val:.2f}", va="center", ha="left", fontsize=8.5, color="#1E293B")
        ax.set_xlabel(xl, fontsize=10.0, fontweight="bold")
        ax.set_title(ttl, fontsize=11.0, fontweight="bold")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=9.0)
    ax1.invert_yaxis()
    ax2.tick_params(axis="y", labelleft=False)
    fig.subplots_adjust(wspace=0.14)
    fig.suptitle(f"CataPro Enzyme Kinetics Prediction ({sub_label})", fontsize=12.0, fontweight="bold", y=0.98)

    repro_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the CataPro Kinetics Prediction Chart."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt


def _short_label(eid: str, max_len: int = 26) -> str:
    return eid if len(eid) <= max_len else f"{{eid[:12]}}…{{eid[-11:]}}"


HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / {table_p.name!r}).open("r", encoding="utf-8"), delimiter="\\t"))[:20]
labels = [_short_label(r["enzyme_id"]) for r in rows]
y_pos = list(range(len(rows)))
kcats = [float(r["predicted_kcat_s_inv"]) for r in rows]
kms = [float(r["predicted_km_mM"]) for r in rows]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, figsize=(10.6, max(4.0, 0.48 * len(rows) + 1.8)), dpi=300, facecolor="#FFFFFF")
for ax, vals, col, xl, ttl in [
    (ax1, kcats, "#0D9488", "Predicted kcat (s^-1)", "Turnover Number (kcat)"),
    (ax2, kms, "#2563EB", "Predicted Km (mM; lower = tighter binding)", "Michaelis Constant (Km)"),
]:
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="x", color="#E2E8F0", lw=0.65)
    ax.barh(y_pos, vals, height=0.58, color=col, edgecolor="#111827", lw=0.6)
    max_v = max(vals) if vals and max(vals) > 0 else 1.0
    ax.set_xlim(0.0, max_v * 1.18)
    for y_idx, val in zip(y_pos, vals):
        ax.text(val + max_v * 0.02, y_idx, f"{{val:.2f}}", va="center", ha="left", fontsize=8.5, color="#1E293B")
    ax.set_xlabel(xl, fontweight="bold"); ax.set_title(ttl, fontweight="bold")
ax1.set_yticks(y_pos)
ax1.set_yticklabels(labels, fontsize=9.0)
ax1.invert_yaxis()
ax2.tick_params(axis="y", labelleft=False)
fig.subplots_adjust(wspace=0.14)
fig.suptitle({f"CataPro Enzyme Kinetics Prediction ({sub_label})"!r}, fontsize=12.0, fontweight="bold", y=0.98)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=repro_script, close=True)

    summary = {
        "substrate_name": sub_label,
        "substrate_smiles": smiles,
        "sequences_evaluated": len(parsed_rows),
        "compute_device_used": actual_device,
        "top_variant": parsed_rows[0] if parsed_rows else None,
        "predictions": parsed_rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
