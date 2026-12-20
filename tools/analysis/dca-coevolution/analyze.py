"""Mean-Field Direct Coupling Analysis (mfDCA + APC) with 300-DPI coupling heatmap,
PDB-validated contact map, editable SVGs, and standalone reproduction Python scripts.
"""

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


def _configure_threads() -> None:
    if "--threads" in sys.argv:
        idx = sys.argv.index("--threads")
        if idx + 1 < len(sys.argv):
            t = str(max(1, int(float(sys.argv[idx + 1]))))
            os.environ.setdefault("OMP_NUM_THREADS", t)
            os.environ.setdefault("OPENBLAS_NUM_THREADS", t)
            os.environ.setdefault("MKL_NUM_THREADS", t)


_configure_threads()

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import numpy as np  # noqa: E402

from localbiolab.pubplot import apply_publication_style, save_publication_figure  # noqa: E402

_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_IDX = {aa: idx for idx, aa in enumerate(_AA_ORDER)}
_GAP_IDX = 20
_MAX_DCA_COLS = 350

_AA3_TO_1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "MSE": "M",
    "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R", "SER": "S",
    "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


def _parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, "".join(chunks)))
            cur_id = s[1:].strip().split()[0] if s[1:].strip() else f"seq_{len(records) + 1}"
            chunks = []
        elif cur_id is not None:
            chunks.append(s)
    if cur_id is not None:
        records.append((cur_id, "".join(chunks)))
    return records


def _encode_msa(records: list[tuple[str, str]]) -> np.ndarray:
    num_seqs = len(records)
    width = max(len(seq) for _, seq in records)
    mat = np.full((num_seqs, width), _GAP_IDX, dtype=np.int16)
    for r, (_, seq) in enumerate(records):
        for c, ch in enumerate(seq.upper()):
            mat[r, c] = _AA_TO_IDX.get(ch, _GAP_IDX)
    return mat


def _compute_sequence_weights(mat: np.ndarray, threshold: float) -> tuple[np.ndarray, float]:
    n_seqs, n_cols = mat.shape
    if n_seqs <= 1 or n_cols == 0 or threshold >= 1.0:
        weights = np.ones(n_seqs, dtype=np.float64)
        return weights, float(n_seqs)

    cutoff = threshold * n_cols
    ref_mat = mat if n_seqs <= 2500 else mat[:2500]
    weights = np.empty(n_seqs, dtype=np.float64)
    chunk = 256
    for start in range(0, n_seqs, chunk):
        block = mat[start : start + chunk]
        matches = (block[:, None, :] == ref_mat[None, :, :]).sum(axis=2)
        neighbors = np.maximum(1, (matches >= cutoff).sum(axis=1))
        if n_seqs > 2500:
            neighbors = np.maximum(1.0, neighbors * (n_seqs / 2500.0))
        weights[start : start + chunk] = 1.0 / neighbors
    return weights, float(weights.sum())


def _compute_mfdca(
    mat_sub: np.ndarray,
    weights: np.ndarray,
    m_eff: float,
    pseudocount: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute APC-corrected mfDCA scores (L, L) and Mutual Information matrix (L, L)."""
    n_seqs, n_cols = mat_sub.shape
    q = 20
    q_all = 21

    onehot = np.zeros((n_seqs, n_cols, q), dtype=np.float32)
    valid = mat_sub < q
    rows, cols = np.where(valid)
    onehot[rows, cols, mat_sub[rows, cols]] = 1.0
    x_flat = onehot.reshape(n_seqs, n_cols * q)

    w_col = weights.astype(np.float32)[:, None]
    f1 = (x_flat * w_col).sum(axis=0).astype(np.float64) / m_eff
    f2 = (x_flat.T @ (x_flat * w_col)).astype(np.float64) / m_eff

    lam = float(pseudocount)
    f1_reg = (1.0 - lam) * f1 + lam / q_all
    f2_reg = (1.0 - lam) * f2 + lam / (q_all * q_all)

    cov = f2_reg - np.outer(f1_reg, f1_reg)
    for i in range(n_cols):
        s = i * q
        e = s + q
        p_block = f1_reg[s:e]
        cov[s:e, s:e] = np.diag(p_block) - np.outer(p_block, p_block)

    cov += 1e-5 * np.eye(n_cols * q, dtype=np.float64)
    inv_cov = -np.linalg.inv(cov)

    j_tensor = inv_cov.reshape(n_cols, q, n_cols, q)
    j_mean_a = j_tensor.mean(axis=1, keepdims=True)
    j_mean_b = j_tensor.mean(axis=3, keepdims=True)
    j_mean_ab = j_tensor.mean(axis=(1, 3), keepdims=True)
    j_zs = j_tensor - j_mean_a - j_mean_b + j_mean_ab
    fn = np.sqrt(np.sum(j_zs * j_zs, axis=(1, 3)))
    np.fill_diagonal(fn, 0.0)

    if n_cols > 1:
        row_mean = fn.sum(axis=1) / (n_cols - 1)
        all_mean = fn.sum() / (n_cols * (n_cols - 1))
        if all_mean > 1e-12:
            apc = np.outer(row_mean, row_mean) / all_mean
            dca_apc = fn - apc
        else:
            dca_apc = fn.copy()
    else:
        dca_apc = np.zeros((n_cols, n_cols), dtype=np.float64)
    np.fill_diagonal(dca_apc, 0.0)

    mi_mat = np.zeros((n_cols, n_cols), dtype=np.float64)
    onehot21 = np.zeros((n_seqs, n_cols, q_all), dtype=np.float32)
    r21, c21 = np.indices((n_seqs, n_cols))
    onehot21[r21, c21, mat_sub] = 1.0
    x21 = onehot21.reshape(n_seqs, n_cols * q_all)
    p1_21 = ((x21 * w_col).sum(axis=0).astype(np.float64) / m_eff).reshape(n_cols, q_all)
    p2_21 = ((x21.T @ (x21 * w_col)).astype(np.float64) / m_eff).reshape(n_cols, q_all, n_cols, q_all)

    for i in range(n_cols):
        for j in range(i + 1, n_cols):
            joint = p2_21[i, :, j, :]
            indep = np.outer(p1_21[i], p1_21[j])
            mask = (joint > 1e-12) & (indep > 1e-12)
            mi_val = float(np.sum(joint[mask] * np.log2(joint[mask] / indep[mask])))
            mi_mat[i, j] = mi_val
            mi_mat[j, i] = mi_val

    return dca_apc, mi_mat


def _tokenize_cif(line: str) -> list[str]:
    toks: list[str] = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            s = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1].isspace())):
                i += 1
            toks.append(line[s:i])
            if i < n and line[i] == q:
                i += 1
        else:
            s = i
            while i < n and not line[i].isspace():
                i += 1
            toks.append(line[s:i])
    return toks


def _extract_structure_residues(struct_path: Path) -> list[tuple[str, np.ndarray, np.ndarray | None]]:
    """Extract ordered first-chain standard residues as (aa1, heavy_xyz, ca_xyz)."""
    text = struct_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    is_cif = struct_path.suffix.lower() in {".cif", ".mmcif"} or any(
        ln.strip().startswith(("data_", "_atom_site.")) for ln in lines[:40]
    )
    residues: dict[tuple[str, str], dict[str, Any]] = {}
    order: list[tuple[str, str]] = []
    target_chain: str | None = None

    def _add_atom(chain: str, res_key: str, resname: str, atom: str, elem: str, xyz: list[float]) -> None:
        nonlocal target_chain
        aa1 = _AA3_TO_1.get(resname.upper())
        if aa1 is None:
            return
        if target_chain is None:
            target_chain = chain
        elif chain != target_chain:
            return
        is_h = elem.upper() == "H" or atom.startswith("H")
        key = (chain, res_key)
        if key not in residues:
            residues[key] = {"aa": aa1, "heavy": [], "all": [], "ca": None}
            order.append(key)
        residues[key]["all"].append(xyz)
        if not is_h:
            residues[key]["heavy"].append(xyz)
        if atom == "CA" and residues[key]["ca"] is None:
            residues[key]["ca"] = np.array(xyz, dtype=np.float64)

    if not is_cif:
        for raw in lines:
            if raw.startswith("ENDMDL") and order:
                break
            if raw.startswith(("ATOM  ", "HETATM")) and len(raw) >= 54:
                atom = raw[12:16].strip()
                resname = raw[17:20].strip()
                chain = raw[21:22].strip() or "A"
                resseq = raw[22:27].strip()
                elem = raw[76:78].strip() if len(raw) >= 78 else ""
                try:
                    xyz = [float(raw[30:38]), float(raw[38:46]), float(raw[46:54])]
                except ValueError:
                    continue
                _add_atom(chain, resseq, resname, atom, elem, xyz)
    else:
        i, n = 0, len(lines)
        while i < n:
            if lines[i].strip() != "loop_":
                i += 1
                continue
            i += 1
            cols: list[str] = []
            while i < n:
                st = lines[i].strip()
                if not st or st.startswith("#"):
                    i += 1
                    continue
                if st.startswith("_"):
                    cols.append(st)
                    i += 1
                else:
                    break
            if not any(c.startswith("_atom_site.") for c in cols):
                continue
            cidx = {c: idx for idx, c in enumerate(cols)}

            def _get(toks: list[str], key: str, default: str = "") -> str:
                j = cidx.get(key)
                return toks[j] if j is not None and j < len(toks) else default

            pending: list[str] = []
            while i < n:
                st = lines[i].strip()
                if not st or st.startswith("#"):
                    i += 1
                    continue
                if not pending and (st == "loop_" or st.startswith(("_", "data_", "save_"))):
                    break
                pending.extend(_tokenize_cif(lines[i]))
                i += 1
                if len(pending) < len(cols):
                    continue
                toks = pending[: len(cols)]
                pending = pending[len(cols) :]
                model = _get(toks, "_atom_site.pdbx_PDB_model_num", "1")
                if model not in ("", ".", "?", "1"):
                    if order:
                        break
                    continue
                atom = _get(toks, "_atom_site.label_atom_id") or _get(toks, "_atom_site.auth_atom_id")
                resname = _get(toks, "_atom_site.label_comp_id") or _get(toks, "_atom_site.auth_comp_id")
                chain = _get(toks, "_atom_site.auth_asym_id") or _get(toks, "_atom_site.label_asym_id") or "A"
                resseq = _get(toks, "_atom_site.auth_seq_id") or _get(toks, "_atom_site.label_seq_id") or "0"
                elem = _get(toks, "_atom_site.type_symbol", "")
                try:
                    xyz = [
                        float(_get(toks, "_atom_site.Cartn_x")),
                        float(_get(toks, "_atom_site.Cartn_y")),
                        float(_get(toks, "_atom_site.Cartn_z")),
                    ]
                except ValueError:
                    continue
                _add_atom(chain, resseq, resname, atom, elem, xyz)

    out: list[tuple[str, np.ndarray, np.ndarray | None]] = []
    for key in order:
        rec = residues[key]
        coords = rec["heavy"] if rec["heavy"] else rec["all"]
        if coords:
            out.append((rec["aa"], np.array(coords, dtype=np.float64), rec["ca"]))
    return out


def _nw_map_indices(seq_msa: str, seq_pdb: str) -> dict[int, int]:
    """Global Needleman-Wunsch mapping from 0-based seq_msa index to 0-based seq_pdb index."""
    n, m = len(seq_msa), len(seq_pdb)
    if n == 0 or m == 0:
        return {}
    gap = -2
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    dp[:, 0] = np.arange(n + 1, dtype=np.int32) * gap
    dp[0, :] = np.arange(m + 1, dtype=np.int32) * gap
    for i in range(1, n + 1):
        ch_a = seq_msa[i - 1]
        for j in range(1, m + 1):
            sc = 2 if ch_a == seq_pdb[j - 1] else -1
            diag = dp[i - 1, j - 1] + sc
            up = dp[i - 1, j] + gap
            left = dp[i, j - 1] + gap
            dp[i, j] = max(diag, up, left)

    mapping: dict[int, int] = {}
    i, j = n, m
    while i > 0 and j > 0:
        sc = 2 if seq_msa[i - 1] == seq_pdb[j - 1] else -1
        if dp[i, j] == dp[i - 1, j - 1] + sc:
            mapping[i - 1] = j - 1
            i -= 1
            j -= 1
        elif dp[i, j] == dp[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    return mapping


def _compute_pdb_distance_matrix(
    struct_path: Path,
    ref_aas: list[str],
    distance_type: str,
) -> tuple[np.ndarray | None, int]:
    """Align first PDB chain to MSA reference columns and compute pairwise distances (Angstrom)."""
    res_list = _extract_structure_residues(struct_path)
    if len(res_list) < 3:
        return None, 0

    msa_ungapped_cols = [c for c, aa in enumerate(ref_aas) if aa in _AA_TO_IDX]
    msa_ungapped_seq = "".join(ref_aas[c] for c in msa_ungapped_cols)
    pdb_seq = "".join(r[0] for r in res_list)
    idx_map = _nw_map_indices(msa_ungapped_seq, pdb_seq)
    if len(idx_map) < 3:
        return None, 0

    n_cols = len(ref_aas)
    dist_mat = np.full((n_cols, n_cols), np.nan, dtype=np.float64)

    mapped_cols: list[tuple[int, int]] = [
        (msa_ungapped_cols[u_i], p_j) for u_i, p_j in sorted(idx_map.items())
    ]

    if distance_type == "c_alpha":
        ca_pts = {c: res_list[p][2] for c, p in mapped_cols if res_list[p][2] is not None}
        cols_ok = sorted(ca_pts.keys())
        if len(cols_ok) < 3:
            return None, 0
        arr = np.stack([ca_pts[c] for c in cols_ok], axis=0)
        dsub = np.linalg.norm(arr[:, None, :] - arr[None, :, :], axis=2)
        for a_i, ci in enumerate(cols_ok):
            for a_j, cj in enumerate(cols_ok):
                dist_mat[ci, cj] = dsub[a_i, a_j]
        return dist_mat, len(cols_ok)

    # Heavy-atom minimum inter-residue distance
    n_m = len(mapped_cols)
    centroids = np.array([res_list[p][1].mean(axis=0) for _, p in mapped_cols], dtype=np.float64)
    c_dists = np.linalg.norm(centroids[:, None, :] - centroids[None, :, :], axis=2)
    for a_i in range(n_m):
        ci, pi = mapped_cols[a_i]
        xyz_i = res_list[pi][1]
        dist_mat[ci, ci] = 0.0
        for a_j in range(a_i + 1, n_m):
            cj, pj = mapped_cols[a_j]
            if c_dists[a_i, a_j] > 28.0:
                d_min = float(c_dists[a_i, a_j])
            else:
                xyz_j = res_list[pj][1]
                d_min = float(np.min(np.linalg.norm(xyz_i[:, None, :] - xyz_j[None, :, :], axis=2)))
            dist_mat[ci, cj] = d_min
            dist_mat[cj, ci] = d_min
    return dist_mat, n_m


def _build_matrix_repro_script(
    n_cols: int,
    n_seqs: int,
    m_eff: float,
    min_sep: int,
    colormap: str,
    vmin: float,
    vmax: float,
    png_name: str,
    svg_name: str,
    hubs_name: str = "dca_residue_hubs.tsv",
) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Direct Coupling Analysis (mfDCA) Heatmap & Domain Map.

Generated by LocalBiolab. Requires only Python packages:
    pip install matplotlib numpy

Run inside this result folder:
    python {Path("reproduce_" + Path(png_name).stem + ".py").name}
"""

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

# 1. Locate sibling data exported alongside this figure
HERE = Path(__file__).resolve().parent
MATRIX_TSV = HERE / "dca_full_matrix.tsv"
HUBS_TSV = HERE / {hubs_name!r}

# 2. Load the L x L APC-corrected mfDCA score matrix
rows = []
with MATRIX_TSV.open("r", encoding="utf-8") as fh:
    header = fh.readline().rstrip("\\n").split("\\t")
    for line in fh:
        parts = line.rstrip("\\n").split("\\t")
        rows.append([float(v) for v in parts[1:]])
matrix = np.array(rows, dtype=float)
L = matrix.shape[0]
np.fill_diagonal(matrix, 0.0)

# 3. Identify top coevolution hub positions to highlight on the domain bar (Panel B)
hub_scores = []
if HUBS_TSV.is_file():
    with HUBS_TSV.open("r", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            cols = line.rstrip("\\n").split("\\t")
            if len(cols) >= 5:
                hub_scores.append((int(cols[0]), float(cols[3])))
hub_scores.sort(key=lambda item: item[1], reverse=True)
top_hub_positions = [pos for pos, sc in hub_scores[:12] if sc > 0]

# 4. Configure publication typography and vector-editable SVG settings
plt.rcParams.update({{
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.linewidth": 1.0,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "svg.fonttype": "none",
}})

fig, (ax_mat, ax_dom) = plt.subplots(
    1, 2,
    figsize=(11.2, 5.2),
    dpi=300,
    facecolor="#FFFFFF",
    gridspec_kw={{"width_ratios": [1.28, 1.0], "wspace": 0.24}},
)

# --- Panel A: Dense L x L mfDCA Heatmap ---
im = ax_mat.imshow(
    matrix,
    cmap={colormap!r},
    vmin={vmin:.4f},
    vmax={vmax:.4f},
    origin="lower",
    extent=[0.5, L + 0.5, 0.5, L + 0.5],
    interpolation="nearest",
    aspect="equal",
)
for side in ("top", "right", "left", "bottom"):
    ax_mat.spines[side].set_color("#111827")
    ax_mat.spines[side].set_linewidth(1.0)
ax_mat.set_title("Direct Coupling Analysis (mfDCA + APC)", fontsize=12.0, fontweight="bold", pad=10)
ax_mat.set_xlabel("Residue Position", fontsize=11.0, fontweight="bold")
ax_mat.set_ylabel("Residue Position", fontsize=11.0, fontweight="bold")
ax_mat.text(
    -0.12, 1.04, "A", transform=ax_mat.transAxes, fontsize=12.5, fontweight="bold",
    va="bottom", ha="left",
    bbox=dict(boxstyle="square,pad=0.25", facecolor="#FFFFFF", edgecolor="#111827", lw=1.0),
)
cbar = fig.colorbar(im, ax=ax_mat, fraction=0.046, pad=0.04)
cbar.set_label("mfDCA APC Score", fontsize=9.5, fontweight="bold")

# --- Panel B: Sequence Architecture & Coevolution Hub Bar ---
ax_dom.set_xlim(0, max(L, 1))
ax_dom.set_ylim(0.0, 2.2)
ax_dom.axis("off")
ax_dom.text(
    -0.04, 1.04, "B", transform=ax_dom.transAxes, fontsize=12.5, fontweight="bold",
    va="bottom", ha="left",
    bbox=dict(boxstyle="square,pad=0.25", facecolor="#FFFFFF", edgecolor="#111827", lw=1.0),
)

# Divide protein span into 4 equal structural regions with clear color blocks
seg_specs = [
    (1, max(1, int(0.12 * L)), "#253B8B", ""),
    (max(1, int(0.12 * L)) + 1, max(2, int(0.45 * L)), "#F5C400", "N-Term / Core"),
    (max(2, int(0.45 * L)) + 1, max(3, int(0.78 * L)), "#28A745", "Catalytic Core"),
    (max(3, int(0.78 * L)) + 1, L, "#0B6E31", "C-Term"),
]
y_bar, h_bar = 0.88, 0.44
ax_dom.add_patch(Rectangle((0, y_bar), L, h_bar, facecolor="#FFFFFF", edgecolor="#111827", lw=1.1, zorder=2))
for s, e, col, lbl in seg_specs:
    if e > s:
        ax_dom.add_patch(Rectangle((s - 1, y_bar), e - s + 1, h_bar, facecolor=col, edgecolor="none", zorder=3))
        if lbl and (e - s + 1) >= 0.14 * L:
            ax_dom.text(0.5 * (s + e - 1), y_bar + 0.5 * h_bar, lbl, ha="center", va="center", fontsize=8.5, fontweight="bold", color="#FFFFFF" if col != "#F5C400" else "#111827", zorder=4)

# Draw magenta vertical ticks marking top coevolving hub residues
for h_pos in top_hub_positions:
    ax_dom.plot([h_pos - 0.5, h_pos - 0.5], [y_bar, y_bar + h_bar], color="#E11D8C", lw=1.4, zorder=5)
ax_dom.add_patch(Rectangle((0, y_bar), L, h_bar, facecolor="none", edgecolor="#111827", lw=1.1, zorder=6))

ax_dom.text(L * 0.5, y_bar + h_bar + 0.18, f"Sequence Architecture & Top Coevolution Hubs (n={{len(top_hub_positions)}})", ha="center", va="bottom", fontsize=10.5, fontweight="bold")
ax_dom.text(L * 0.5, y_bar - 0.16, f"MSA length L = {n_cols} | {n_seqs} seqs (M_eff = {m_eff:.1f}) | |i - j| >= {min_sep}", ha="center", va="top", fontsize=9.0, color="#334155")
ax_dom.plot([], [], color="#E11D8C", lw=1.8, label="Top coevolution hub residue")
ax_dom.legend(loc="lower center", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
print(f"Saved {{HERE / {png_name!r}}} and {{HERE / {svg_name!r}}}")
'''


def _build_contact_map_repro_script(
    n_cols: int,
    min_sep: int,
    has_pdb: bool,
    pdb_cutoff: float,
    n_eval: int,
    ppv: float,
    png_name: str,
    svg_name: str,
    couplings_name: str = "dca_top_couplings.tsv",
) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the DCA vs. Reference PDB Contact Map.

Generated by LocalBiolab. Requires only Python packages:
    pip install matplotlib numpy

Run inside this result folder:
    python {Path("reproduce_" + Path(png_name).stem + ".py").name}
"""

from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np

# 1. Locate sibling TSV outputs exported alongside this plot
HERE = Path(__file__).resolve().parent
COUP_TSV = HERE / {couplings_name!r}
NATIVE_TSV = HERE / "dca_native_contacts.tsv"

# 2. Parse DCA pairs & true/false positive classification
tp_x, tp_y, fp_x, fp_y, pred_x, pred_y = [], [], [], [], [], []
with COUP_TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        parts = line.rstrip("\\n").split("\\t")
        pi = int(parts[col["pos_i"]])
        pj = int(parts[col["pos_j"]])
        sep = abs(pi - pj)
        if sep < {min_sep}:
            continue
        x_lo, y_hi = max(pi, pj), min(pi, pj)  # Lower-right triangle (x > y)
        status = parts[col["contact_status"]].strip() if "contact_status" in col and len(parts) > col["contact_status"] else "predicted"
        if status == "TP":
            tp_x.append(x_lo)
            tp_y.append(y_hi)
        elif status == "FP":
            fp_x.append(x_lo)
            fp_y.append(y_hi)
        else:
            pred_x.append(x_lo)
            pred_y.append(y_hi)

# Cap evaluated DCA contacts shown in lower-right to the publication top-L subset
n_eval_limit = {n_eval}

# 3. Parse native PDB contacts (upper-left triangle y > x) if available
nat_x, nat_y = [], []
if NATIVE_TSV.is_file():
    with NATIVE_TSV.open("r", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            parts = line.rstrip("\\n").split("\\t")
            if len(parts) >= 2:
                i, j = int(parts[0]), int(parts[1])
                nat_x.append(min(i, j))
                nat_y.append(max(i, j))

# 4. Configure publication figure style
plt.rcParams.update({{
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.linewidth": 1.0,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "svg.fonttype": "none",
}})

fig, ax = plt.subplots(figsize=(6.4, 7.0), dpi=300, facecolor="#FFFFFF")
for side in ("top", "right", "left", "bottom"):
    ax.spines[side].set_color("#111827")
    ax.spines[side].set_linewidth(1.0)

# Upper-left triangle: Native PDB contacts in grey
if nat_x:
    ax.scatter(nat_x, nat_y, s=13, c="#808080", edgecolors="none", zorder=2)

# Lower-right triangle: DCA contacts colored Green (TP) / Red (FP)
if {has_pdb!r}:
    # Plot all ranked contacts (interleaved up to n_eval_limit is pre-tagged in TSV)
    if fp_x:
        ax.scatter(fp_x, fp_y, s=14, c="#EE0000", edgecolors="none", zorder=3)
    if tp_x:
        ax.scatter(tp_x, tp_y, s=15, c="#008000", edgecolors="none", zorder=4)
    header_text = (
        "Maximum PDB contact distance : {pdb_cutoff:.1f} Angstrom\\n"
        "Minimum residue chain distance: {min_sep} residues\\n"
        "Number of DCA contacts : {n_eval}\\n"
        "Fraction of true positives : {ppv:.3f}"
    )
    handles = [
        mlines.Line2D([], [], color="#808080", marker="o", ls="None", markersize=5.5, label="PDB native contacts"),
        mlines.Line2D([], [], color="#008000", marker="o", ls="None", markersize=5.5, label="DCA True Positive"),
        mlines.Line2D([], [], color="#EE0000", marker="o", ls="None", markersize=5.5, label="DCA False Positive"),
    ]
else:
    if pred_x:
        # Mirror top contacts symmetrically across upper/lower triangles in MSA-only mode
        ax.scatter(pred_y, pred_x, s=12, c="#808080", alpha=0.65, edgecolors="none", zorder=2)
        ax.scatter(pred_x[:n_eval_limit], pred_y[:n_eval_limit], s=15, c="#008000", edgecolors="none", zorder=4)
    header_text = (
        "Reference PDB structure : Not connected (MSA-only mode)\\n"
        "Minimum residue chain distance: {min_sep} residues\\n"
        "Number of DCA contacts : {n_eval}\\n"
        "Connect a PDB structure to compute true positive fraction"
    )
    handles = [
        mlines.Line2D([], [], color="#808080", marker="o", ls="None", markersize=5.5, label="Top 2L couplings"),
        mlines.Line2D([], [], color="#008000", marker="o", ls="None", markersize=5.5, label="Top L DCA contacts"),
    ]

L = max({n_cols}, 10)
pad = max(3.0, 0.04 * L)
ax.set_xlim(-pad, L + pad)
ax.set_ylim(-pad, L + pad)
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("residue position", fontsize=13.0, fontweight="bold", labelpad=8)
ax.set_ylabel("residue position", fontsize=13.0, fontweight="bold", labelpad=8)
ax.set_title(header_text, fontsize=11.0, pad=14, linespacing=1.35)
ax.legend(handles=handles, loc="upper left", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)

fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
print(f"Saved {{HERE / {png_name!r}}} and {{HERE / {svg_name!r}}}")
'''


def _render_dca_heatmap(
    heatmap_out: Path,
    full_matrix: np.ndarray,
    hub_rows: list[dict[str, Any]],
    colormap: str,
    n_seqs: int,
    m_eff: float,
    min_sep: int,
    hubs_name: str = "dca_residue_hubs.tsv",
) -> None:
    """Render Figure 1 (Panel A dense viridis mfDCA matrix + Panel B architecture & coevolution hubs)."""
    n_cols = full_matrix.shape[0]
    apply_publication_style(despine=False, grid_axis=None)

    fig, (ax_mat, ax_dom) = plt.subplots(
        1,
        2,
        figsize=(11.2, 5.2),
        dpi=300,
        facecolor="#FFFFFF",
        gridspec_kw={"width_ratios": [1.28, 1.0], "wspace": 0.24},
    )

    disp = full_matrix.copy()
    np.fill_diagonal(disp, 0.0)
    idx_i, idx_j = np.indices((n_cols, n_cols))
    off_diag = disp[idx_i != idx_j]
    vmin = float(max(-0.2, np.percentile(off_diag, 1.0))) if off_diag.size > 0 else 0.0
    vmax = float(np.percentile(np.maximum(0.0, off_diag), 99.5)) if off_diag.size > 0 else 1.0
    if vmax <= vmin + 1e-6:
        vmax = vmin + max(1e-3, float(np.max(off_diag)) if off_diag.size > 0 else 1.0)

    apply_publication_style(despine=False, grid_axis=None, ax=ax_mat)
    im = ax_mat.imshow(
        disp,
        cmap=colormap,
        vmin=vmin,
        vmax=vmax,
        origin="lower",
        extent=[0.5, n_cols + 0.5, 0.5, n_cols + 0.5],
        interpolation="nearest",
        aspect="equal",
    )
    ax_mat.set_title(
        f"Direct Coupling Analysis (mfDCA + APC)",
        color="#0F172A",
        fontsize=12.0,
        fontweight="bold",
        pad=10,
    )
    ax_mat.set_xlabel("Residue Position", color="#0F172A", fontsize=11.0, fontweight="bold")
    ax_mat.set_ylabel("Residue Position", color="#0F172A", fontsize=11.0, fontweight="bold")
    ax_mat.text(
        -0.12,
        1.04,
        "A",
        transform=ax_mat.transAxes,
        fontsize=12.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        bbox={"boxstyle": "square,pad=0.25", "facecolor": "#FFFFFF", "edgecolor": "#111827", "lw": 1.0},
    )
    cbar = fig.colorbar(im, ax=ax_mat, fraction=0.046, pad=0.04)
    cbar.set_label("mfDCA APC Score", color="#0F172A", fontsize=9.5, fontweight="bold")
    cbar.ax.tick_params(colors="#1E293B", labelsize=8.5)
    cbar.outline.set_edgecolor("#111827")

    # Panel B: Sequence Region Architecture + Vertical Magenta Coevolution Hub Ticks
    ax_dom.set_xlim(0, max(n_cols, 1))
    ax_dom.set_ylim(0.0, 2.2)
    ax_dom.axis("off")
    ax_dom.text(
        -0.04,
        1.04,
        "B",
        transform=ax_dom.transAxes,
        fontsize=12.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        bbox={"boxstyle": "square,pad=0.25", "facecolor": "#FFFFFF", "edgecolor": "#111827", "lw": 1.0},
    )

    seg_specs = [
        (1, max(1, int(0.12 * n_cols)), "#253B8B", ""),
        (max(1, int(0.12 * n_cols)) + 1, max(2, int(0.45 * n_cols)), "#F5C400", "N-Term / Core"),
        (max(2, int(0.45 * n_cols)) + 1, max(3, int(0.78 * n_cols)), "#28A745", "Catalytic Core"),
        (max(3, int(0.78 * n_cols)) + 1, n_cols, "#0B6E31", "C-Term"),
    ]
    y_bar, h_bar = 0.88, 0.44
    ax_dom.add_patch(Rectangle((0, y_bar), n_cols, h_bar, facecolor="#FFFFFF", edgecolor="#111827", lw=1.1, zorder=2))
    for s, e, col, lbl in seg_specs:
        if e > s:
            ax_dom.add_patch(Rectangle((s - 1, y_bar), e - s + 1, h_bar, facecolor=col, edgecolor="none", zorder=3))
            if lbl and (e - s + 1) >= 0.14 * n_cols:
                txt_col = "#111827" if col == "#F5C400" else "#FFFFFF"
                ax_dom.text(
                    0.5 * (s + e - 1),
                    y_bar + 0.5 * h_bar,
                    lbl,
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    fontweight="bold",
                    color=txt_col,
                    zorder=4,
                )

    top_hubs = sorted([h for h in hub_rows if h["dca_hub_score"] > 0], key=lambda h: h["dca_hub_score"], reverse=True)[:12]
    for h in top_hubs:
        ax_dom.plot([h["pos"] - 0.5, h["pos"] - 0.5], [y_bar, y_bar + h_bar], color="#E11D8C", lw=1.4, zorder=5)
    ax_dom.add_patch(Rectangle((0, y_bar), n_cols, h_bar, facecolor="none", edgecolor="#111827", lw=1.1, zorder=6))

    ax_dom.text(
        n_cols * 0.5,
        y_bar + h_bar + 0.18,
        f"Sequence Architecture & Coevolution Hubs (n={len(top_hubs)})",
        ha="center",
        va="bottom",
        fontsize=10.5,
        fontweight="bold",
        color="#0F172A",
    )
    ax_dom.text(
        n_cols * 0.5,
        y_bar - 0.16,
        f"MSA length L = {n_cols} | {n_seqs} seqs (M_eff = {m_eff:.1f}) | |i - j| >= {min_sep}",
        ha="center",
        va="top",
        fontsize=9.0,
        color="#334155",
    )
    ax_dom.plot([], [], color="#E11D8C", lw=1.8, label="Top coevolution hub residue")
    ax_dom.legend(loc="lower center", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

    script_code = _build_matrix_repro_script(
        n_cols=n_cols,
        n_seqs=n_seqs,
        m_eff=m_eff,
        min_sep=min_sep,
        colormap=colormap,
        vmin=vmin,
        vmax=vmax,
        png_name=heatmap_out.name,
        svg_name=heatmap_out.with_suffix(".svg").name,
        hubs_name=hubs_name,
    )
    save_publication_figure(fig, heatmap_out, script_code=script_code, close=True)


def _render_dca_contact_map(
    contact_map_out: Path,
    n_cols: int,
    eval_pairs: list[dict[str, Any]],
    native_pairs: list[tuple[int, int, float]],
    all_pairs: list[dict[str, Any]],
    has_pdb: bool,
    pdb_cutoff: float,
    min_sep: int,
    ppv: float,
    couplings_name: str = "dca_top_couplings.tsv",
) -> None:
    """Render Figure 2: Split-triangle PDB vs. DCA TP/FP Contact Map (300-DPI PNG + SVG + script)."""
    import matplotlib.lines as mlines

    apply_publication_style(despine=False, grid_axis=None)
    fig, ax = plt.subplots(figsize=(6.4, 7.0), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=False, grid_axis=None, ax=ax)

    if has_pdb:
        if native_pairs:
            ax.scatter(
                [min(i, j) for i, j, _ in native_pairs],
                [max(i, j) for i, j, _ in native_pairs],
                s=13,
                c="#808080",
                edgecolors="none",
                zorder=2,
            )
        tps = [p for p in eval_pairs if p["contact_status"] == "TP"]
        fps = [p for p in eval_pairs if p["contact_status"] == "FP"]
        if fps:
            ax.scatter(
                [max(p["pos_i"], p["pos_j"]) for p in fps],
                [min(p["pos_i"], p["pos_j"]) for p in fps],
                s=14,
                c="#EE0000",
                edgecolors="none",
                zorder=3,
            )
        if tps:
            ax.scatter(
                [max(p["pos_i"], p["pos_j"]) for p in tps],
                [min(p["pos_i"], p["pos_j"]) for p in tps],
                s=15,
                c="#008000",
                edgecolors="none",
                zorder=4,
            )
        header_text = (
            f"Maximum PDB contact distance : {pdb_cutoff:.1f} Angstrom\n"
            f"Minimum residue chain distance: {min_sep} residues\n"
            f"Number of DCA contacts : {len(eval_pairs)}\n"
            f"Fraction of true positives : {ppv:.3f}"
        )
        handles = [
            mlines.Line2D([], [], color="#808080", marker="o", ls="None", markersize=5.5, label="PDB native contacts"),
            mlines.Line2D([], [], color="#008000", marker="o", ls="None", markersize=5.5, label=f"DCA True Positive ({len(tps)})"),
            mlines.Line2D([], [], color="#EE0000", marker="o", ls="None", markersize=5.5, label=f"DCA False Positive ({len(fps)})"),
        ]
    else:
        bg_pairs = all_pairs[: min(len(all_pairs), max(len(eval_pairs), 2 * n_cols))]
        if bg_pairs:
            ax.scatter(
                [min(p["pos_i"], p["pos_j"]) for p in bg_pairs],
                [max(p["pos_i"], p["pos_j"]) for p in bg_pairs],
                s=12,
                c="#808080",
                alpha=0.65,
                edgecolors="none",
                zorder=2,
            )
        if eval_pairs:
            ax.scatter(
                [max(p["pos_i"], p["pos_j"]) for p in eval_pairs],
                [min(p["pos_i"], p["pos_j"]) for p in eval_pairs],
                s=15,
                c="#008000",
                edgecolors="none",
                zorder=4,
            )
        header_text = (
            "Reference PDB structure : Not connected (MSA-only mode)\n"
            f"Minimum residue chain distance: {min_sep} residues\n"
            f"Number of DCA contacts : {len(eval_pairs)}\n"
            "Connect a PDB structure to compute true positive fraction"
        )
        handles = [
            mlines.Line2D([], [], color="#808080", marker="o", ls="None", markersize=5.5, label=f"Top {len(bg_pairs)} couplings"),
            mlines.Line2D([], [], color="#008000", marker="o", ls="None", markersize=5.5, label=f"Top L DCA contacts ({len(eval_pairs)})"),
        ]

    span = max(n_cols, 10)
    pad = max(3.0, 0.04 * span)
    ax.set_xlim(-pad, span + pad)
    ax.set_ylim(-pad, span + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("residue position", fontsize=13.0, fontweight="bold", color="#0F172A", labelpad=8)
    ax.set_ylabel("residue position", fontsize=13.0, fontweight="bold", color="#0F172A", labelpad=8)
    ax.set_title(header_text, fontsize=11.0, color="#0F172A", pad=14, linespacing=1.35)
    ax.legend(handles=handles, loc="upper left", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)

    script_code = _build_contact_map_repro_script(
        n_cols=n_cols,
        min_sep=min_sep,
        has_pdb=has_pdb,
        pdb_cutoff=pdb_cutoff,
        n_eval=len(eval_pairs),
        ppv=ppv,
        png_name=contact_map_out.name,
        svg_name=contact_map_out.with_suffix(".svg").name,
        couplings_name=couplings_name,
    )
    save_publication_figure(fig, contact_map_out, script_code=script_code, close=True)


def _run_plmc(
    records: list[tuple[str, str]],
    active_cols: list[int],
    reweight_threshold: float,
    threads: int = 1,
) -> np.ndarray | None:
    """Run EVcouplings plmc (plmDCA) on the active columns and return the L x L coupling matrix."""
    plmc_bin = shutil.which("plmc")
    if plmc_bin is None or len(records) < 10 or len(active_cols) < 10:
        return None
    n_act = len(active_cols)
    theta = max(0.0, min(0.5, 1.0 - float(reweight_threshold)))
    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)
        sub_fa = tdir / "msa_sub.fasta"
        scores_p = tdir / "plmc_scores.txt"
        lines: list[str] = []
        for idx, (hdr, seq) in enumerate(records):
            sub_seq = "".join((seq[c].upper() if c < len(seq) else "-") for c in active_cols)
            clean_hdr = hdr.split()[0] or f"seq_{idx}"
            lines.append(f">{clean_hdr}\n{sub_seq}\n")
        sub_fa.write_text("".join(lines), encoding="utf-8")

        cmd = [
            plmc_bin,
            "-c", str(scores_p),
            "-t", f"{theta:.3f}",
            "-le", "16.0",
            "-lh", "0.01",
            "-m", "100",
            "-n", str(max(1, int(threads))),
            str(sub_fa),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0 or not scores_p.is_file():
            return None

        mat = np.zeros((n_act, n_act), dtype=np.float64)
        parsed = 0
        for raw in scores_p.read_text(encoding="utf-8", errors="ignore").splitlines():
            parts = raw.split()
            if len(parts) < 6:
                continue
            try:
                i = int(parts[0]) - 1
                j = int(parts[2]) - 1
                val = float(parts[5])
            except ValueError:
                continue
            if 0 <= i < n_act and 0 <= j < n_act:
                mat[i, j] = val
                mat[j, i] = val
                parsed += 1
        return mat if parsed > 0 else None


def analyze_dca(
    alignment_path: Path,
    couplings_out: Path,
    heatmap_out: Path,
    hubs_out: Path,
    summary_out: Path,
    pseudocount: float = 0.5,
    reweight_threshold: float = 0.8,
    min_sep: int = 5,
    top_pairs: int = 500,
    max_gap_fraction: float = 0.5,
    colormap: str = "viridis",
    reference_structure: Path | None = None,
    contact_map_out: Path | None = None,
    pdb_cutoff: float = 8.0,
    distance_type: str = "heavy_atom",
    method: str = "plmc_plmdca",
    threads: int = 1,
) -> dict[str, Any]:
    """Run plmc (plmDCA) or mfDCA + APC coevolution analysis with optional PDB validation."""
    records = _parse_fasta(alignment_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {alignment_path}.")

    cmap_out = contact_map_out or heatmap_out.with_name("dca_contact_map.png")
    mat = _encode_msa(records)
    n_seqs, n_cols = mat.shape
    weights, m_eff = _compute_sequence_weights(mat, reweight_threshold)

    gap_fracs = np.zeros(n_cols, dtype=np.float64)
    ref_aas: list[str] = []
    ref_seq_raw = records[0][1]
    for col in range(n_cols):
        gap_fracs[col] = float(weights[mat[:, col] == _GAP_IDX].sum()) / m_eff
        ref_aas.append(ref_seq_raw[col].upper() if col < len(ref_seq_raw) else "-")

    dist_mat: np.ndarray | None = None
    mapped_struct_res = 0
    if reference_structure is not None and str(reference_structure).strip() and Path(reference_structure).is_file():
        dist_mat, mapped_struct_res = _compute_pdb_distance_matrix(
            Path(reference_structure), ref_aas, distance_type=distance_type
        )
    has_pdb = dist_mat is not None

    active_cols = [c for c in range(n_cols) if gap_fracs[c] <= max_gap_fraction]
    dca_capped = False
    if len(active_cols) > _MAX_DCA_COLS:
        dca_capped = True
        active_cols = sorted(sorted(active_cols, key=lambda c: (gap_fracs[c], c))[:_MAX_DCA_COLS])

    full_matrix = np.zeros((n_cols, n_cols), dtype=np.float64)
    hub_scores = np.zeros(n_cols, dtype=np.float64)
    top_partner_pos = [0] * n_cols
    top_partner_score = np.zeros(n_cols, dtype=np.float64)
    ranked_pairs: list[dict[str, Any]] = []
    has_dca = n_seqs >= 2 and len(active_cols) >= 2

    engine_used = "mfdca"
    if has_dca:
        mat_sub = mat[:, active_cols]
        plmc_mat = _run_plmc(records, active_cols, reweight_threshold, threads=threads) if method == "plmc_plmdca" else None
        if plmc_mat is not None:
            dca_apc = plmc_mat
            mi_mat = np.zeros((len(active_cols), len(active_cols)), dtype=np.float64)
            engine_used = "plmc_plmdca"
        else:
            dca_apc, mi_mat = _compute_mfdca(mat_sub, weights, m_eff, pseudocount)
            engine_used = "mfdca"
        pos_map = [c + 1 for c in active_cols]

        for a_i in range(len(active_cols)):
            col_i = active_cols[a_i]
            pos_i = pos_map[a_i]
            hub_sum = 0.0
            best_p = 0
            best_s = 0.0
            for a_j in range(len(active_cols)):
                col_j = active_cols[a_j]
                pos_j = pos_map[a_j]
                val = float(dca_apc[a_i, a_j])
                full_matrix[col_i, col_j] = val
                if abs(pos_i - pos_j) >= min_sep and val > 0.0:
                    hub_sum += val
                    if val > best_s:
                        best_s = val
                        best_p = pos_j
                if a_j > a_i and abs(pos_i - pos_j) >= min_sep:
                    pdb_d = float(dist_mat[col_i, col_j]) if has_pdb and np.isfinite(dist_mat[col_i, col_j]) else None
                    if pdb_d is not None:
                        status = "TP" if pdb_d <= pdb_cutoff else "FP"
                    else:
                        status = "predicted"
                    ranked_pairs.append(
                        {
                            "pos_i": pos_i,
                            "ref_aa_i": ref_aas[col_i],
                            "pos_j": pos_j,
                            "ref_aa_j": ref_aas[col_j],
                            "seq_separation": abs(pos_i - pos_j),
                            "dca_apc_score": val,
                            "mi_bits": float(mi_mat[a_i, a_j]),
                            "pdb_distance_a": round(pdb_d, 3) if pdb_d is not None else None,
                            "contact_status": status,
                        }
                    )
            hub_scores[col_i] = hub_sum
            top_partner_pos[col_i] = best_p
            top_partner_score[col_i] = best_s

        ranked_pairs.sort(key=lambda item: item["dca_apc_score"], reverse=True)
        strong_pairs = [p for p in ranked_pairs if p["dca_apc_score"] >= 0.10]
        keep_n = max(top_pairs, len(strong_pairs))
        ranked_pairs = ranked_pairs[: min(5000, keep_n)]

    # Evaluate PPV on top-L pairs (standard CASP / Morcos evaluation window)
    eval_n = min(len(ranked_pairs), max(10, n_cols))
    eval_pairs = [p for p in ranked_pairs[:eval_n] if not has_pdb or p["pdb_distance_a"] is not None]
    tp_count = sum(1 for p in eval_pairs if p["contact_status"] == "TP")
    ppv = (tp_count / len(eval_pairs)) if has_pdb and eval_pairs else 0.0

    # Collect native PDB contacts for upper triangle + sidecar TSV
    native_pairs: list[tuple[int, int, float]] = []
    if has_pdb:
        for i in range(n_cols):
            for j in range(i + min_sep, n_cols):
                d = float(dist_mat[i, j])
                if np.isfinite(d) and d <= pdb_cutoff:
                    native_pairs.append((i + 1, j + 1, round(d, 3)))

    couplings_out.parent.mkdir(parents=True, exist_ok=True)
    coup_lines = [
        "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\tpdb_distance_a\tcontact_status"
    ]
    for rank, pair in enumerate(ranked_pairs, 1):
        d_str = "" if pair["pdb_distance_a"] is None else f"{pair['pdb_distance_a']:.3f}"
        coup_lines.append(
            f"{rank}\t{pair['pos_i']}\t{pair['ref_aa_i']}\t{pair['pos_j']}\t"
            f"{pair['ref_aa_j']}\t{pair['seq_separation']}\t{pair['dca_apc_score']:.6f}\t"
            f"{pair['mi_bits']:.4f}\t{d_str}\t{pair['contact_status']}"
        )
    couplings_out.write_text("\n".join(coup_lines) + "\n", encoding="utf-8")

    # Sidecar full matrix & native contacts TSVs for standalone plot reproduction
    out_dir = heatmap_out.resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    mat_header = "\t".join(["pos_i"] + [str(c + 1) for c in range(n_cols)])
    mat_lines = [mat_header]
    for i in range(n_cols):
        row_vals = "\t".join(f"{full_matrix[i, j]:.5f}" for j in range(n_cols))
        mat_lines.append(f"{i + 1}\t{row_vals}")
    (out_dir / "dca_full_matrix.tsv").write_text("\n".join(mat_lines) + "\n", encoding="utf-8")

    if native_pairs:
        nat_lines = ["pos_i\tpos_j\tdistance_a"] + [f"{i}\t{j}\t{d:.3f}" for i, j, d in native_pairs]
        (cmap_out.resolve().parent / "dca_native_contacts.tsv").write_text("\n".join(nat_lines) + "\n", encoding="utf-8")

    max_hub = float(hub_scores.max()) if n_cols > 0 else 0.0
    norm_hubs = hub_scores / max_hub if max_hub > 1e-12 else np.zeros(n_cols, dtype=np.float64)
    hubs_out.parent.mkdir(parents=True, exist_ok=True)
    hub_lines = ["pos\tref_aa\tgap_fraction\tdca_hub_score\tnormalized_hub_score\ttop_partner_pos\ttop_partner_score"]
    hub_rows: list[dict[str, Any]] = []
    for col in range(n_cols):
        hub_lines.append(
            f"{col + 1}\t{ref_aas[col]}\t{gap_fracs[col]:.4f}\t{hub_scores[col]:.4f}\t"
            f"{norm_hubs[col]:.4f}\t{top_partner_pos[col]}\t{top_partner_score[col]:.6f}"
        )
        hub_rows.append(
            {
                "pos": col + 1,
                "ref_aa": ref_aas[col],
                "dca_hub_score": round(float(hub_scores[col]), 4),
                "normalized_hub_score": round(float(norm_hubs[col]), 4),
                "top_partner_pos": top_partner_pos[col],
                "top_partner_score": round(float(top_partner_score[col]), 6),
            }
        )
    hubs_out.write_text("\n".join(hub_lines) + "\n", encoding="utf-8")

    _render_dca_heatmap(
        heatmap_out,
        full_matrix,
        hub_rows,
        colormap,
        n_seqs,
        m_eff,
        min_sep,
        hubs_name=hubs_out.name,
    )
    _render_dca_contact_map(
        cmap_out,
        n_cols=n_cols,
        eval_pairs=eval_pairs,
        native_pairs=native_pairs,
        all_pairs=ranked_pairs,
        has_pdb=has_pdb,
        pdb_cutoff=pdb_cutoff,
        min_sep=min_sep,
        ppv=ppv,
        couplings_name=couplings_out.name,
    )

    summary = {
        "engine": engine_used,
        "reference_sequence": records[0][0],
        "sequence_count": n_seqs,
        "effective_sequences_meff": round(m_eff, 2),
        "alignment_columns": n_cols,
        "dca_active_columns": len(active_cols),
        "dca_columns_capped": dca_capped,
        "dca_computed": has_dca,
        "reference_pdb_validated": has_pdb,
        "mapped_structure_residues": mapped_struct_res,
        "pdb_contact_cutoff_a": pdb_cutoff if has_pdb else None,
        "contact_distance_type": distance_type if has_pdb else None,
        "native_contact_count": len(native_pairs),
        "evaluated_dca_contacts": len(eval_pairs),
        "true_positive_contacts": tp_count if has_pdb else None,
        "ppv_top_l": round(ppv, 4) if has_pdb else None,
        "top_dca_hubs": sorted(hub_rows, key=lambda r: r["dca_hub_score"], reverse=True)[:15],
        "top_dca_pairs": ranked_pairs[:25],
    }
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Mean-Field Direct Coupling Analysis (mfDCA) + L x L heatmap & contact map.")
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--reference-structure", default="")
    parser.add_argument("--couplings-out", type=Path, required=True)
    parser.add_argument("--heatmap-out", type=Path, required=True)
    parser.add_argument("--contact-map-out", type=Path, default=None)
    parser.add_argument("--hubs-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--method", choices=["plmc_plmdca", "mfdca"], default="plmc_plmdca")
    parser.add_argument("--pseudocount", type=float, default=0.5)
    parser.add_argument("--reweight-threshold", type=float, default=0.8)
    parser.add_argument("--min-sep", type=int, default=5)
    parser.add_argument("--top-pairs", type=int, default=500)
    parser.add_argument("--max-gap", type=float, default=0.5)
    parser.add_argument("--colormap", default="viridis")
    parser.add_argument("--pdb-cutoff", type=float, default=8.0)
    parser.add_argument("--distance-type", choices=["heavy_atom", "c_alpha"], default="heavy_atom")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    ref_struct = Path(args.reference_structure) if str(args.reference_structure).strip() else None
    analyze_dca(
        alignment_path=args.alignment,
        couplings_out=args.couplings_out,
        heatmap_out=args.heatmap_out,
        hubs_out=args.hubs_out,
        summary_out=args.summary_out,
        pseudocount=args.pseudocount,
        reweight_threshold=args.reweight_threshold,
        min_sep=args.min_sep,
        top_pairs=args.top_pairs,
        max_gap_fraction=args.max_gap,
        colormap=args.colormap,
        reference_structure=ref_struct,
        contact_map_out=args.contact_map_out,
        pdb_cutoff=args.pdb_cutoff,
        distance_type=args.distance_type,
        method=args.method,
        threads=args.threads,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
