"""ThermoMPNN site-saturation ddG wrapper with conserved-position masking and heatmap rendering."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_MUT_RE = re.compile(r"^([A-Za-z])(\d+)([A-Za-z])$")
_AA_ORDER = list("ACDEFGHIKLMNPQRSTVWY")


def parse_manual_positions(spec: str) -> set[int]:
    """Parse comma/whitespace-separated integer residue numbers and 'start-end' ranges."""
    out: set[int] = set()
    cleaned = spec.strip()
    if not cleaned:
        return out
    for tok in re.split(r"[\s,;]+", cleaned):
        if not tok:
            continue
        if "-" in tok:
            a_str, _, b_str = tok.partition("-")
            try:
                lo, hi = int(a_str), int(b_str)
            except ValueError as exc:
                raise ValueError(f"Invalid residue range {tok!r} in extra_fixed_positions.") from exc
            if hi < lo:
                lo, hi = hi, lo
            for pos in range(lo, hi + 1):
                out.add(pos)
        else:
            try:
                out.add(int(tok))
            except ValueError as exc:
                raise ValueError(f"Invalid residue number {tok!r} in extra_fixed_positions.") from exc
    return out


def extract_shannon_protected(tsv_path: Path, max_bits: float) -> set[int]:
    """Return alignment positions with Shannon entropy <= max_bits (strongly conserved)."""
    lines = [ln for ln in tsv_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        return set()
    reader = csv.DictReader(lines, delimiter="\t")
    fields = reader.fieldnames or []
    pos_col = "pos" if "pos" in fields else None
    if pos_col is None:
        return set()

    has_entropy = "shannon_entropy_bits" in fields
    has_cons = "conservation_score" in fields
    if not has_entropy and not has_cons:
        return set()

    fallback_cons_min = max(0.0, min(1.0, 1.0 - max_bits / 4.3219))
    locked: set[int] = set()
    for row in reader:
        try:
            pos = int(str(row[pos_col]).strip())
        except (KeyError, TypeError, ValueError):
            continue
        if has_entropy:
            try:
                ent = float(str(row["shannon_entropy_bits"]).strip())
            except (KeyError, TypeError, ValueError):
                continue
            if ent <= max_bits + 1e-6:
                locked.add(pos)
        elif has_cons:
            try:
                cons = float(str(row["conservation_score"]).strip())
            except (KeyError, TypeError, ValueError):
                continue
            if cons >= fallback_cons_min - 1e-6:
                locked.add(pos)
    return locked


def extract_dca_protected(tsv_path: Path, min_score: float) -> set[int]:
    """Return coupled pair positions (pos_i, pos_j) or hub residues scoring >= min_score."""
    lines = [ln for ln in tsv_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        return set()
    reader = csv.DictReader(lines, delimiter="\t")
    fields = set(reader.fieldnames or [])
    locked: set[int] = set()

    if {"pos_i", "pos_j", "dca_apc_score"}.issubset(fields):
        for row in reader:
            try:
                score = float(str(row["dca_apc_score"]).strip())
                if score >= min_score - 1e-6:
                    locked.add(int(str(row["pos_i"]).strip()))
                    locked.add(int(str(row["pos_j"]).strip()))
            except (KeyError, TypeError, ValueError):
                continue
        return locked

    if {"pos", "normalized_hub_score"}.issubset(fields):
        for row in reader:
            try:
                score = float(str(row["normalized_hub_score"]).strip())
                if score >= min_score - 1e-6:
                    locked.add(int(str(row["pos"]).strip()))
            except (KeyError, TypeError, ValueError):
                continue
    return locked


def extract_pocket_protected(
    tsv_path: Path,
    max_distance: float = 0.0,
    target_chain: str = "",
) -> set[int]:
    """Return PDB residue positions from a binding-pocket TSV (optionally filtered by chain/distance)."""
    lines = [ln for ln in tsv_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        return set()
    reader = csv.DictReader(lines, delimiter="\t")
    fields = list(reader.fieldnames or [])
    pos_col = next(
        (c for c in ("pos", "residue_number", "resseq", "resnum", "residue_label") if c in fields),
        None,
    )
    if pos_col is None:
        return set()

    chain_col = next((c for c in ("chain", "protein_chain") if c in fields), None)
    dist_col = next((c for c in ("min_distance_angstrom", "distance_a") if c in fields), None)
    has_pocket_col = "pocket" in fields
    want_chain = target_chain.strip()[:1].upper()
    locked: set[int] = set()
    for row in reader:
        if has_pocket_col:
            raw_pocket = str(row.get("pocket", "")).strip()
            if raw_pocket in {"", "0", "0.0", "NA", "nan", "None"}:
                continue
        if chain_col is not None and want_chain:
            row_chain = str(row.get(chain_col, "")).strip()
            if row_chain and row_chain[0].upper() != want_chain:
                continue
        if dist_col is not None and max_distance > 0.0:
            try:
                dist = float(str(row[dist_col]).strip())
            except (KeyError, TypeError, ValueError):
                continue
            if dist > max_distance + 1e-6:
                continue
        try:
            locked.add(int(float(str(row[pos_col]).strip())))
        except (KeyError, TypeError, ValueError):
            continue
    return locked


def collect_protected_positions(
    shannon_tsv: str | Path | None = None,
    dca_tsv: str | Path | None = None,
    shannon_max_bits: float = 1.0,
    dca_min_score: float = 0.50,
    fixed_spec: str = "",
    pos_offset: int = 0,
    pocket_tsv: str | Path | None = None,
    pocket_max_distance: float = 4.5,
    target_chain: str = "",
) -> tuple[set[int], dict[str, list[int]]]:
    """Merge conserved positions from Shannon TSV, DCA TSV, pocket TSV, and manual overrides."""
    shannon_pos: set[int] = set()
    if shannon_tsv:
        sp = Path(str(shannon_tsv).strip())
        if str(shannon_tsv).strip() and sp.is_file():
            shannon_pos = {p + pos_offset for p in extract_shannon_protected(sp, shannon_max_bits)}

    dca_pos: set[int] = set()
    if dca_tsv:
        dp = Path(str(dca_tsv).strip())
        if str(dca_tsv).strip() and dp.is_file():
            dca_pos = {p + pos_offset for p in extract_dca_protected(dp, dca_min_score)}

    pocket_pos: set[int] = set()
    if pocket_tsv:
        pp = Path(str(pocket_tsv).strip())
        if str(pocket_tsv).strip() and pp.is_file():
            pocket_pos = extract_pocket_protected(
                pp,
                max_distance=pocket_max_distance,
                target_chain=target_chain,
            )

    manual_pos = parse_manual_positions(fixed_spec)
    merged = shannon_pos | dca_pos | pocket_pos | manual_pos
    by_source = {
        "shannon": sorted(shannon_pos),
        "dca": sorted(dca_pos),
        "pocket": sorted(pocket_pos),
        "manual": sorted(manual_pos),
    }
    return merged, by_source


def filter_mutations(
    parsed: list[dict[str, Any]],
    protected_positions: set[int],
) -> tuple[list[dict[str, Any]], int]:
    """Exclude all mutations at protected positions; return (retained, excluded_count)."""
    if not protected_positions:
        return list(parsed), 0
    retained = [row for row in parsed if int(row["pos"]) not in protected_positions]
    return retained, len(parsed) - len(retained)


def _wrap_fasta(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def build_stabilized_fasta(
    all_rows: list[dict[str, Any]],
    retained_rows: list[dict[str, Any]],
    protected_positions: set[int],
    chain: str,
    stabilizing_cutoff: float,
    max_mutations: int = 5,
) -> tuple[str, str, list[dict[str, Any]]]:
    """Build single combined stabilized FASTA and multi-FASTA variant set respecting locked sites."""
    wt_by_pos: dict[int, str] = {}
    for r in all_rows:
        pos = int(r["pos"])
        wt_by_pos.setdefault(pos, str(r["wt_aa"]).upper())

    if not wt_by_pos:
        raise ValueError("Cannot reconstruct wildtype sequence from empty ThermoMPNN predictions.")

    ordered_pos = sorted(wt_by_pos.keys())
    wt_seq = "".join(wt_by_pos[p] for p in ordered_pos)

    candidates = [
        r
        for r in retained_rows
        if r["wt_aa"] != r["mut_aa"]
        and float(r["ddg"]) <= stabilizing_cutoff + 1e-9
        and int(r["pos"]) not in protected_positions
    ]
    candidates.sort(key=lambda r: (float(r["ddg"]), int(r["pos"]), str(r["mut_aa"])))

    chosen: list[dict[str, Any]] = []
    used_pos: set[int] = set()
    limit = max(1, int(max_mutations))
    for r in candidates:
        pos = int(r["pos"])
        if pos in used_pos or pos in protected_positions:
            continue
        used_pos.add(pos)
        chosen.append(r)
        if len(chosen) >= limit:
            break

    seq_by_pos = dict(wt_by_pos)
    for r in chosen:
        seq_by_pos[int(r["pos"])] = str(r["mut_aa"]).upper()
    combined_seq = "".join(seq_by_pos[p] for p in ordered_pos)

    mut_tag = "+".join(r["mutation"] for r in chosen) if chosen else "wildtype_no_stabilizing_hits"
    designed_header = (
        f">thermompnn_chain_{chain}_stabilized mutations={mut_tag} "
        f"locked_positions={len(protected_positions)} len={len(combined_seq)}"
    )
    single_fasta = f"{designed_header}\n{_wrap_fasta(combined_seq)}\n"

    variant_chunks = [
        f">thermompnn_chain_{chain}_WT len={len(wt_seq)}\n{_wrap_fasta(wt_seq)}\n",
        single_fasta,
    ]
    for r in chosen:
        pos = int(r["pos"])
        point_map = dict(wt_by_pos)
        point_map[pos] = str(r["mut_aa"]).upper()
        pseq = "".join(point_map[p] for p in ordered_pos)
        variant_chunks.append(
            f">thermompnn_chain_{chain}_{r['mutation']} ddg={float(r['ddg']):.4f} kcal/mol\n"
            f"{_wrap_fasta(pseq)}\n"
        )

    applied_meta = [
        {
            "mutation": r["mutation"],
            "pos": int(r["pos"]),
            "ddg_kcal_mol": round(float(r["ddg"]), 4),
        }
        for r in chosen
    ]
    return single_fasta, "".join(variant_chunks), applied_meta


def _ensure_thermompnn_repo() -> Path:
    cache_root = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "thermompnn"
    script_path = cache_root / "analysis" / "custom_inference.py"
    model_path = cache_root / "models" / "thermoMPNN_default.pt"
    if script_path.is_file() and model_path.is_file():
        return cache_root

    cache_root.parent.mkdir(parents=True, exist_ok=True)
    if cache_root.exists():
        shutil.rmtree(cache_root)
    res = subprocess.run(
        ["git", "clone", "--depth", "1", "https://github.com/Kuhlman-Lab/ThermoMPNN.git", str(cache_root)],
        shell=False,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 or not script_path.is_file():
        raise RuntimeError(
            f"Failed cloning Kuhlman-Lab/ThermoMPNN: {res.stderr.strip() or res.stdout.strip()}"
        )
    if not model_path.is_file():
        raise RuntimeError(f"Expected model checkpoint not found at {model_path}.")
    return cache_root


def _classify_ddg(ddg: float, wt_aa: str, mut_aa: str, cutoff: float) -> str:
    if wt_aa == mut_aa:
        return "Wildtype"
    if ddg <= cutoff:
        return "Stabilizing"
    if ddg <= abs(cutoff):
        return "Neutral"
    return "Destabilizing"


def parse_thermompnn_csv(csv_path: Path, cutoff: float) -> list[dict[str, Any]]:
    """Parse ThermoMPNN CSV predictions (supports both custom_inference.py and combined A42G formats)."""
    with csv_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = list(reader.fieldnames or [])
        lower_map = {c.lower(): c for c in fields}
        ddg_col = next((c for c in fields if c.lower().startswith("ddg")), "ddG")
        mut_col = next((c for c in fields if "mut" in c.lower()), "mutation")
        wt_col = lower_map.get("wildtype") or lower_map.get("wt_aa")
        pos_col = lower_map.get("position") or lower_map.get("pos")

        raw_records: list[tuple[str, int, str, float]] = []
        for row in reader:
            try:
                ddg = float(row[ddg_col])
            except (KeyError, TypeError, ValueError):
                continue
            mut_raw = str(row.get(mut_col, "")).strip()
            m = _MUT_RE.match(mut_raw)
            if m:
                wt_aa, pos_int, mut_aa = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
                raw_records.append((wt_aa, pos_int, mut_aa, ddg))
            elif wt_col and pos_col and len(mut_raw) == 1 and mut_raw.isalpha():
                wt_aa = str(row.get(wt_col, "")).strip().upper()
                if len(wt_aa) != 1 or not wt_aa.isalpha():
                    continue
                try:
                    pos_int = int(float(str(row[pos_col]).strip()))
                except (KeyError, TypeError, ValueError):
                    continue
                raw_records.append((wt_aa, pos_int, mut_raw.upper(), ddg))

    if not raw_records:
        return []

    # upstream SSM.get_ssm_mutations() generates 0-based seq_pos; shift to 1-based PDB/alignment numbering
    min_pos = min(pos for _, pos, _, _ in raw_records)
    pos_shift = 1 if min_pos == 0 else 0

    parsed: list[dict[str, Any]] = []
    for wt_aa, raw_pos, mut_aa, ddg in raw_records:
        pos = raw_pos + pos_shift
        parsed.append(
            {
                "mutation": f"{wt_aa}{pos}{mut_aa}",
                "pos": pos,
                "wt_aa": wt_aa,
                "mut_aa": mut_aa,
                "ddg": ddg,
                "effect": _classify_ddg(ddg, wt_aa, mut_aa, cutoff),
            }
        )
    return parsed


def _render_heatmap(
    all_positions: list[int],
    mutable_rows: list[dict[str, Any]],
    protected_positions: set[int],
    heatmap_out: Path,
    chain: str,
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402
    import numpy as np  # noqa: E402

    positions = sorted(set(all_positions))
    if not positions:
        return
    pos_to_col = {p: i for i, p in enumerate(positions)}
    aa_to_row = {aa: i for i, aa in enumerate(_AA_ORDER)}
    grid = np.zeros((len(_AA_ORDER), len(positions)), dtype=np.float32)

    for p in protected_positions:
        ci = pos_to_col.get(p)
        if ci is not None:
            grid[:, ci] = np.nan

    for r in mutable_rows:
        ri = aa_to_row.get(r["mut_aa"])
        ci = pos_to_col.get(int(r["pos"]))
        if ri is not None and ci is not None:
            grid[ri, ci] = float(r["ddg"])

    hm_p = Path(heatmap_out).resolve()
    hm_p.parent.mkdir(parents=True, exist_ok=True)
    # Export site-saturation matrix sidecar TSV for standalone reproduction
    ddg_lines = ["\t".join(["mut_aa"] + [str(p) for p in positions])]
    for ri, aa in enumerate(_AA_ORDER):
        vals = "\t".join("nan" if np.isnan(grid[ri, ci]) else f"{grid[ri, ci]:.4f}" for ci in range(len(positions)))
        ddg_lines.append(f"{aa}\t{vals}")
    (hm_p.parent / "ddg_matrix.tsv").write_text("\n".join(ddg_lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=False, grid_axis=None)
    fig_w = min(22.0, max(9.2, 0.09 * len(positions) + 2.6))
    fig, ax = plt.subplots(figsize=(fig_w, 5.6), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=False, grid_axis=None, ax=ax)
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#3a424d")
    im = ax.imshow(grid, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax.set_yticks(range(len(_AA_ORDER)))
    ax.set_yticklabels(_AA_ORDER, fontsize=8.8, fontweight="bold")
    step = max(1, len(positions) // 18)
    xticks = list(range(0, len(positions), step))
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(positions[i]) for i in xticks], fontsize=8.5)
    ax.set_xlabel(f"Residue Position (Chain {chain})", fontsize=11.0, fontweight="bold")
    ax.set_ylabel("Mutant Amino Acid", fontsize=11.0, fontweight="bold")
    n_locked = len([p for p in positions if p in protected_positions])
    title = "ThermoMPNN Site-Saturation Stability Landscape (ddG, kcal/mol)"
    if n_locked > 0:
        title += f" — {n_locked} Conserved/Coupled Pos Locked (Gray)"
    ax.set_title(title, fontsize=12.0, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.88, pad=0.02)
    cbar.set_label(r"$\Delta\Delta G$ (kcal/mol; negative = stabilizing)", fontsize=9.5, fontweight="bold")

    tmpnn_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the ThermoMPNN Site-Saturation ddG Heatmap."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
lines = (HERE / "ddg_matrix.tsv").read_text(encoding="utf-8").splitlines()
positions = [int(x) for x in lines[0].split("\\t")[1:]]
aas, rows_m = [], []
for ln in lines[1:]:
    parts = ln.split("\\t")
    aas.append(parts[0])
    rows_m.append([float(v) if v != "nan" else np.nan for v in parts[1:]])
grid = np.array(rows_m, dtype=float)

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(min(22.0, max(9.2, 0.09 * len(positions) + 2.6)), 5.6), dpi=300, facecolor="#FFFFFF")
cmap = plt.get_cmap("coolwarm").copy()
cmap.set_bad("#3a424d")
im = ax.imshow(grid, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
ax.set_yticks(range(len(aas))); ax.set_yticklabels(aas, fontsize=8.8, fontweight="bold")
step = max(1, len(positions) // 18)
xticks = list(range(0, len(positions), step))
ax.set_xticks(xticks); ax.set_xticklabels([str(positions[i]) for i in xticks], fontsize=8.5)
ax.set_xlabel("Residue Position (Chain {chain})", fontsize=11.0, fontweight="bold")
ax.set_ylabel("Mutant Amino Acid", fontsize=11.0, fontweight="bold")
ax.set_title({title!r}, fontsize=12.0, fontweight="bold", pad=10)
cbar = fig.colorbar(im, ax=ax, shrink=0.88, pad=0.02)
cbar.set_label(r"$\\Delta\\Delta G$ (kcal/mol; negative = stabilizing)", fontsize=9.5, fontweight="bold")
fig.savefig(HERE / {hm_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {hm_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, hm_p, script_code=tmpnn_script, close=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run ThermoMPNN custom inference.")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--chain", default="A")
    parser.add_argument("--cutoff", type=float, default=-0.5)
    parser.add_argument("--device", choices=["cuda", "auto", "cpu"], default="cuda")
    parser.add_argument("--shannon-tsv", default="")
    parser.add_argument("--dca-tsv", default="")
    parser.add_argument("--pocket-tsv", default="")
    parser.add_argument("--shannon-max-bits", type=float, default=1.0)
    parser.add_argument("--dca-min-score", type=float, default=0.50)
    parser.add_argument("--pocket-max-distance", type=float, default=4.5)
    parser.add_argument("--fixed-positions", default="")
    parser.add_argument("--pos-offset", type=int, default=0)
    parser.add_argument("--max-mutations", type=int, default=5)
    parser.add_argument("--tsv-out", required=True)
    parser.add_argument("--heatmap-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--variants-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    tsv_out = Path(args.tsv_out)
    heatmap_out = Path(args.heatmap_out)
    fasta_out = Path(args.fasta_out)
    variants_out = Path(args.variants_out)
    summary_out = Path(args.summary_out)
    for p in (tsv_out, heatmap_out, fasta_out, variants_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    chain = (args.chain.strip() or "A")[0]
    protected_positions, protected_by_source = collect_protected_positions(
        shannon_tsv=args.shannon_tsv,
        dca_tsv=args.dca_tsv,
        shannon_max_bits=args.shannon_max_bits,
        dca_min_score=args.dca_min_score,
        fixed_spec=args.fixed_positions,
        pos_offset=args.pos_offset,
        pocket_tsv=args.pocket_tsv,
        pocket_max_distance=args.pocket_max_distance,
        target_chain=chain,
    )

    repo_dir = _ensure_thermompnn_repo()
    model_path = repo_dir / "models" / "thermoMPNN_default.pt"

    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(max(1, args.threads))
    env["PYTHONPATH"] = f"{repo_dir}{os.pathsep}{env.get('PYTHONPATH', '')}".rstrip(os.pathsep)
    if args.device == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp) / "thermo_out"
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(repo_dir / "analysis" / "custom_inference.py"),
            "--pdb",
            str(Path(args.pdb).resolve()),
            "--chain",
            chain,
            "--model_path",
            str(model_path),
            "--out_dir",
            str(out_dir),
        ]
        res = subprocess.run(cmd, cwd=repo_dir, env=env, shell=False, capture_output=True, text=True)
        if res.returncode != 0 and args.device in ("auto", "cuda") and "CUDA_VISIBLE_DEVICES" not in env:
            err_text = f"{res.stderr}\n{res.stdout}".lower()
            if any(tok in err_text for tok in ("cuda", "no kernel image", "not compatible", "cublas", "cudnn", "out of memory")):
                print("CUDA inference failed on this GPU; retrying ThermoMPNN on CPU...", file=sys.stderr)
                cpu_env = dict(env)
                cpu_env["CUDA_VISIBLE_DEVICES"] = ""
                res = subprocess.run(cmd, cwd=repo_dir, env=cpu_env, shell=False, capture_output=True, text=True)

        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"ThermoMPNN failed: {msg}", file=sys.stderr)
            return res.returncode or 1

        csv_files = sorted(out_dir.rglob("*.csv"))
        if not csv_files:
            print("ThermoMPNN finished without producing a CSV predictions file.", file=sys.stderr)
            return 1

        parsed = parse_thermompnn_csv(csv_files[0], args.cutoff)

        if not parsed:
            print("No valid ddG mutation rows were parsed from ThermoMPNN output.", file=sys.stderr)
            return 1

        all_positions = [int(r["pos"]) for r in parsed]
        retained, excluded_count = filter_mutations(parsed, protected_positions)
        retained.sort(key=lambda r: (r["ddg"], r["pos"], r["mut_aa"]))

        lines = ["mutation\tpos\twt_aa\tmut_aa\tddg_kcal_mol\teffect\n"]
        for r in retained:
            lines.append(
                f"{r['mutation']}\t{r['pos']}\t{r['wt_aa']}\t{r['mut_aa']}\t{r['ddg']:.4f}\t{r['effect']}\n"
            )
        tsv_out.write_text("".join(lines), encoding="utf-8")

        _render_heatmap(all_positions, retained, protected_positions, heatmap_out, chain)
        single_fa, variants_fa, applied_muts = build_stabilized_fasta(
            all_rows=parsed,
            retained_rows=retained,
            protected_positions=protected_positions,
            chain=chain,
            stabilizing_cutoff=args.cutoff,
            max_mutations=args.max_mutations,
        )
        fasta_out.write_text(single_fa, encoding="utf-8")
        variants_out.write_text(variants_fa, encoding="utf-8")

        stab = [r for r in retained if r["effect"] == "Stabilizing"]
        summary = {
            "chain": chain,
            "total_mutations": len(retained),
            "mutations_excluded": excluded_count,
            "protected_positions_count": len(protected_positions),
            "protected_positions": sorted(protected_positions),
            "protected_by_source": protected_by_source,
            "stabilizing_cutoff_kcal_mol": args.cutoff,
            "stabilizing_count": len(stab),
            "max_mutations": args.max_mutations,
            "applied_mutations": applied_muts,
            "designed_sequence_length": len(set(all_positions)),
            "top_stabilizing": retained[0]["mutation"] if retained else None,
            "top_ddg_kcal_mol": round(retained[0]["ddg"], 4) if retained else None,
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(
        f"ThermoMPNN scanned {len(retained)} mutable mutations on chain {chain} "
        f"({len(protected_positions)} locked position(s), {excluded_count} mutations excluded): "
        f"{len(stab)} stabilizing (<= {args.cutoff:.2f} kcal/mol)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
