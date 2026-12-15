"""Post-MD GROMACS trajectory unwrapping, RMSD/RMSF/Rg/H-bond analysis, and stability plotting."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _run(
    cmd: list[str],
    cwd: Path | None = None,
    stdin_text: str | None = None,
) -> subprocess.CompletedProcess[str]:
    res = subprocess.run(cmd, cwd=cwd, input=stdin_text, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def _parse_xvg(xvg_path: Path) -> list[list[float]]:
    rows: list[list[float]] = []
    if not xvg_path.is_file():
        return rows
    for line in xvg_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        try:
            rows.append([float(tok) for tok in s.split()])
        except ValueError:
            continue
    return rows


def _hb_time_scale(hb_rows: list[list[float]], times_ns: list[float]) -> float:
    """Return divisor (1000.0 for ps -> ns, 1.0 if already ns) uniformly for all H-bond rows."""
    if not hb_rows:
        return 1000.0
    max_hb = max(r[0] for r in hb_rows)
    max_ref = max(times_ns) if times_ns else 0.0
    if max_ref > 0.0 and max_hb <= max_ref * 1.5:
        return 1.0
    return 1000.0


def _compute_hbonds(work: Path, ref_group: str, target_group: str) -> list[list[float]]:
    xvg_out = work / "hbonds.xvg"
    # GROMACS 2024+ uses -r / -t selection strings; fallback to hbond-legacy for older/other builds
    res = subprocess.run(
        [
            "gmx",
            "hbond",
            "-s",
            "prod.tpr",
            "-f",
            "prod_noPBC.xtc",
            "-n",
            "index.ndx",
            "-r",
            ref_group,
            "-t",
            target_group,
            "-num",
            str(xvg_out),
        ],
        cwd=work,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 or not xvg_out.is_file():
        res_leg = subprocess.run(
            [
                "gmx",
                "hbond-legacy",
                "-s",
                "prod.tpr",
                "-f",
                "prod_noPBC.xtc",
                "-n",
                "index.ndx",
                "-num",
                str(xvg_out),
            ],
            cwd=work,
            input=f"{ref_group}\n{target_group}\n",
            capture_output=True,
            text=True,
        )
        if res_leg.returncode != 0 or not xvg_out.is_file():
            return []
    return _parse_xvg(xvg_out)


def _stats(values: list[float], skip_pct: float) -> dict[str, float]:
    if not values:
        return {"mean": 0.0, "std": 0.0, "min": 0.0, "max": 0.0}
    arr = np.asarray(values, dtype=float)
    start = int(len(arr) * (skip_pct / 100.0))
    if start >= len(arr):
        start = 0
    sub = arr[start:]
    return {
        "mean": round(float(np.mean(sub)), 4),
        "std": round(float(np.std(sub)), 4),
        "min": round(float(np.min(sub)), 4),
        "max": round(float(np.max(sub)), 4),
    }


_SOLVENT_RES = {"SOL", "HOH", "WAT", "TIP3", "NA", "CL", "K", "MG", "ZN", "ION"}
_PROTEIN_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID", "HIE", "HIP",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "ASH", "GLH", "LYN", "CYX", "MSE",
}


def _parse_pdb_models(pdb_path: Path) -> list[list[dict[str, object]]]:
    frames: list[list[dict[str, object]]] = []
    cur: list[dict[str, object]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6].strip()
        if rec == "ENDMDL":
            if cur:
                frames.append(cur)
                cur = []
            continue
        if rec not in ("ATOM", "HETATM"):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip().upper()
        if resname in _SOLVENT_RES:
            continue
        elem = line[76:78].strip().upper() or (aname[0].upper() if aname else "C")
        if elem.startswith("H") or aname.startswith("H"):
            continue
        chain = line[21:22].strip() or "A"
        try:
            resnum = int(line[22:26].strip())
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        except ValueError:
            continue
        cur.append({"rec": rec, "atom": aname, "resname": resname, "chain": chain, "resnum": resnum, "xyz": xyz, "elem": elem})
    if cur:
        frames.append(cur)
    return frames


def analyze_md_contacts(
    work: Path,
    lig_resname: str,
    has_ligand: bool,
    skip_pct: float,
    contact_cutoff: float,
    contacts_out: Path,
    contacts_plot_out: Path,
) -> dict[str, object]:
    """Compute equilibrated per-residue pocket contact occupancy & H-bond persistence from md_traj.pdb or prod_noPBC.xtc."""
    pdb_traj = None
    for cand in ("md_traj.pdb", "traj.pdb", "prod_traj.pdb"):
        if (work / cand).is_file():
            pdb_traj = work / cand
            break
    if pdb_traj is None and (work / "prod.tpr").is_file() and (work / "prod_noPBC.xtc").is_file():
        cmd_pdb = ["gmx", "trjconv", "-s", "prod.tpr", "-f", "prod_noPBC.xtc", "-o", "md_traj.pdb"]
        if (work / "index.ndx").is_file():
            cmd_pdb.extend(["-n", "index.ndx"])
        sel = "Protein_LIG\n" if has_ligand else "Protein\n"
        res = subprocess.run(cmd_pdb, cwd=work, input=sel, text=True, capture_output=True, check=False)
        if res.returncode != 0 or not (work / "md_traj.pdb").is_file():
            subprocess.run(cmd_pdb, cwd=work, input="System\n", text=True, capture_output=True, check=False)
        if (work / "md_traj.pdb").is_file():
            pdb_traj = work / "md_traj.pdb"

    frames = _parse_pdb_models(pdb_traj) if pdb_traj is not None else []
    skip_idx = min(max(0, len(frames) - 1), int(len(frames) * max(0.0, min(50.0, skip_pct)) / 100.0)) if frames else 0
    n_eq = max(1, len(frames) - skip_idx)
    res_contacts: dict[tuple[str, int, str], int] = {}
    res_hbonds: dict[tuple[str, int, str], int] = {}
    res_min_dists: dict[tuple[str, int, str], list[float]] = {}
    trace: list[tuple[int, float]] = []

    for f_i, atoms in enumerate(frames, start=1):
        prot = [a for a in atoms if a["resname"] in _PROTEIN_RES]
        lig = [a for a in atoms if (lig_resname and a["resname"] == lig_resname) or (a["rec"] == "HETATM" and a["resname"] not in _PROTEIN_RES)]
        if has_ligand and lig and prot:
            lig_xyz = np.vstack([a["xyz"] for a in lig])
            lig_pol = np.array([a["elem"] in ("N", "O", "S") for a in lig], dtype=bool)
            by_res: dict[tuple[str, int, str], list[dict[str, object]]] = {}
            for a in prot:
                by_res.setdefault((str(a["chain"]), int(a["resnum"]), str(a["resname"])), []).append(a)
            fmin = 999.0
            for rkey, ratoms in by_res.items():
                r_xyz = np.vstack([a["xyz"] for a in ratoms])
                dmat = np.linalg.norm(r_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
                dmin = float(np.min(dmat))
                fmin = min(fmin, dmin)
                r_pol = np.array([a["elem"] in ("N", "O", "S") for a in ratoms], dtype=bool)
                hb_here = int(np.sum(dmat[np.ix_(r_pol, lig_pol)] <= 3.5)) if (np.any(r_pol) and np.any(lig_pol)) else 0
                if (f_i - 1) >= skip_idx:
                    res_min_dists.setdefault(rkey, []).append(dmin)
                    if dmin <= contact_cutoff:
                        res_contacts[rkey] = res_contacts.get(rkey, 0) + 1
                    if hb_here > 0:
                        res_hbonds[rkey] = res_hbonds.get(rkey, 0) + 1
            trace.append((f_i, round(fmin, 3)))
        else:
            ca = [a for a in prot if a["atom"] == "CA"]
            if len(ca) >= 10:
                c_xyz = np.vstack([a["xyz"] for a in ca])
                dmat = np.linalg.norm(c_xyz[:, None, :] - c_xyz[None, :, :], axis=2)
                seq_sep = np.abs(np.arange(len(ca))[:, None] - np.arange(len(ca))[None, :])
                long_d = np.where(seq_sep >= 8, dmat, 999.0)
                trace.append((f_i, round(float(np.min(long_d)), 3)))
                if (f_i - 1) >= skip_idx:
                    for ir, a in enumerate(ca):
                        rkey = (str(a["chain"]), int(a["resnum"]), str(a["resname"]))
                        dmin = float(np.min(long_d[ir]))
                        res_min_dists.setdefault(rkey, []).append(dmin)
                        if dmin <= max(contact_cutoff * 2.0, 8.0):
                            res_contacts[rkey] = res_contacts.get(rkey, 0) + 1

    c_rows: list[dict[str, object]] = []
    for (ch, rnum, rname), dists_r in res_min_dists.items():
        occ = 100.0 * res_contacts.get((ch, rnum, rname), 0) / float(n_eq)
        if occ <= 0.0 and len(res_min_dists) > 20:
            continue
        c_rows.append({
            "chain": ch,
            "resnum": rnum,
            "residue": f"{rname}{rnum}",
            "contact_occupancy_pct": round(occ, 1),
            "hbond_occupancy_pct": round(100.0 * res_hbonds.get((ch, rnum, rname), 0) / float(n_eq), 1),
            "mean_min_dist_a": round(float(np.mean(dists_r)), 2),
        })
    c_rows.sort(key=lambda r: (-float(r["contact_occupancy_pct"]), float(r["mean_min_dist_a"])))

    contacts_out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["chain\tresnum\tresidue\tcontact_occupancy_pct\thbond_occupancy_pct\tmean_min_dist_a"]
    for r in c_rows:
        lines.append(f"{r['chain']}\t{r['resnum']}\t{r['residue']}\t{r['contact_occupancy_pct']}\t{r['hbond_occupancy_pct']}\t{r['mean_min_dist_a']}")
    contacts_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="x")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.6), dpi=300, facecolor="#FFFFFF", gridspec_kw={"width_ratios": [1.1, 1.2]})
    apply_publication_style(despine=True, grid_axis="x", ax=ax1)
    apply_publication_style(despine=True, grid_axis="y", ax=ax2)
    top = c_rows[:20][::-1]
    if top:
        lbls = [f"{r['chain']}:{r['residue']}" for r in top]
        pcts = [float(r["contact_occupancy_pct"]) for r in top]
        ax1.barh(range(len(lbls)), pcts, color="#2563EB", edgecolor="#0F172A", lw=0.55)
        ax1.set_yticks(range(len(lbls))); ax1.set_yticklabels(lbls, fontsize=8.0)
    ax1.set_xlim(0, 105); ax1.set_xlabel("Equilibrated Occupancy (%)", fontweight="bold")
    ax1.set_title(f"Top Pocket Contacts (<= {contact_cutoff:.1f} A)" if has_ligand else "Top Long-Range Contacts", fontweight="bold")
    if trace:
        ax2.plot([t[0] for t in trace], [t[1] for t in trace], color="#16A34A", lw=1.6, label="Min heavy-atom distance")
    ax2.axhline(contact_cutoff, color="#DC2626", ls="--", lw=1.1, label=f"Cutoff ({contact_cutoff:.1f} A)")
    ax2.set_xlabel("Frame", fontweight="bold"); ax2.set_ylabel("Minimum Distance (A)", fontweight="bold")
    ax2.set_title("Frame-by-Frame Contact Trace", fontweight="bold"); ax2.legend(fontsize=8.0)
    fig.tight_layout()

    c_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for GROMACS MD Contact Persistence Plot."""
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
lbls, pcts = [], []
with (HERE / {contacts_out.name!r}).open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            lbls.append(f"{{p[col['chain']]}}:{{p[col['residue']]}}")
            pcts.append(float(p[col["contact_occupancy_pct"]]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(7.6, 4.6), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.grid(axis="x", color="#E2E8F0", lw=0.65, zorder=0)
sub_l, sub_p = lbls[:20][::-1], pcts[:20][::-1]
ax.barh(range(len(sub_l)), sub_p, color="#2563EB", edgecolor="#0F172A", lw=0.55)
ax.set_yticks(range(len(sub_l))); ax.set_yticklabels(sub_l, fontsize=8.0)
ax.set_xlim(0, 105); ax.set_xlabel("Equilibrated Contact Occupancy (%)", fontweight="bold")
ax.set_title("MD Contact Persistence (<= {contact_cutoff:.1f} A)", fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / {contacts_plot_out.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {contacts_plot_out.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, contacts_plot_out, script_code=c_script, close=True)
    return {
        "frames_analyzed": len(frames),
        "persistent_residues_gt50pct": sum(1 for r in c_rows if float(r["contact_occupancy_pct"]) >= 50.0),
        "top_contact_residue": c_rows[0] if c_rows else None,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze GROMACS MD trajectory stability.")
    parser.add_argument("--trajectory-bundle", required=True)
    parser.add_argument("--rmsd-out", required=True)
    parser.add_argument("--rmsf-out", required=True)
    parser.add_argument("--metrics-out", required=True)
    parser.add_argument("--contacts-out", default="")
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--contacts-plot-out", default="")
    parser.add_argument("--report-out", required=True)
    parser.add_argument("--skip-pct", type=float, default=10.0)
    parser.add_argument("--rmsd-cutoff", type=float, default=0.35)
    parser.add_argument("--contact-cutoff", type=float, default=4.0)
    args = parser.parse_args()

    bundle_path = Path(args.trajectory_bundle).resolve()
    if not bundle_path.is_file():
        raise FileNotFoundError(f"Trajectory bundle not found: {bundle_path}")

    with tempfile.TemporaryDirectory(prefix="gmx_stab_") as tmp:
        work = Path(tmp)
        with tarfile.open(bundle_path, "r:gz") as tf:
            if hasattr(tarfile, "data_filter"):
                tf.extractall(work, filter="data")
            else:
                tf.extractall(work)

        meta = json.loads((work / "metadata.json").read_text(encoding="utf-8"))
        protein_group = str(meta.get("protein_group", "Protein"))
        has_ligand = bool(meta.get("has_ligand", False))
        lig_resname = str(meta.get("ligand_residue_name") or "LIG")

        # 1. PBC unwrapping centered on Protein
        _run(
            [
                "gmx",
                "trjconv",
                "-s",
                "prod.tpr",
                "-f",
                "prod.xtc",
                "-o",
                "prod_noPBC.xtc",
                "-pbc",
                "mol",
                "-center",
                "-n",
                "index.ndx",
            ],
            cwd=work,
            stdin_text=f"Protein\n{protein_group}\n",
        )

        # 2. Backbone RMSD
        _run(
            [
                "gmx",
                "rms",
                "-s",
                "prod.tpr",
                "-f",
                "prod_noPBC.xtc",
                "-n",
                "index.ndx",
                "-o",
                "rmsd_backbone.xvg",
                "-tu",
                "ns",
            ],
            cwd=work,
            stdin_text="Backbone\nBackbone\n",
        )
        bb_rows = _parse_xvg(work / "rmsd_backbone.xvg")

        # 3. Ligand RMSD (fitted on Backbone, measured on ligand) if ligand is present
        lig_rows: list[list[float]] = []
        if has_ligand:
            _run(
                [
                    "gmx",
                    "rms",
                    "-s",
                    "prod.tpr",
                    "-f",
                    "prod_noPBC.xtc",
                    "-n",
                    "index.ndx",
                    "-o",
                    "rmsd_ligand.xvg",
                    "-tu",
                    "ns",
                ],
                cwd=work,
                stdin_text=f"Backbone\n{lig_resname}\n",
            )
            lig_rows = _parse_xvg(work / "rmsd_ligand.xvg")

        # 4. Per-residue C-alpha RMSF
        _run(
            [
                "gmx",
                "rmsf",
                "-s",
                "prod.tpr",
                "-f",
                "prod_noPBC.xtc",
                "-n",
                "index.ndx",
                "-o",
                "rmsf.xvg",
                "-res",
            ],
            cwd=work,
            stdin_text="C-alpha\n",
        )
        rmsf_rows = _parse_xvg(work / "rmsf.xvg")

        # 5. Radius of gyration (Protein)
        _run(
            [
                "gmx",
                "gyrate",
                "-s",
                "prod.tpr",
                "-f",
                "prod_noPBC.xtc",
                "-n",
                "index.ndx",
                "-o",
                "gyrate.xvg",
            ],
            cwd=work,
            stdin_text="Protein\n",
        )
        gyr_rows = _parse_xvg(work / "gyrate.xvg")

        # 6. Hydrogen bonds (Protein-Ligand if ligand present, else intra-Protein)
        hb_rows = _compute_hbonds(work, "Protein", lig_resname if has_ligand else "Protein")

        # 7. Temperature & Potential Energy from prod.edr
        _run(
            ["gmx", "energy", "-f", "prod.edr", "-o", "energy.xvg"],
            cwd=work,
            stdin_text="Potential\nTemperature\n0\n",
        )
        ene_rows = _parse_xvg(work / "energy.xvg")

        # Write rmsd_trace.tsv
        times_ns = [r[0] for r in bb_rows]
        bb_rmsd = [r[1] for r in bb_rows]
        lig_rmsd = [lig_rows[i][1] if i < len(lig_rows) else None for i in range(len(bb_rows))]
        rg_vals = [gyr_rows[i][1] if i < len(gyr_rows) else None for i in range(len(bb_rows))]
        hb_vals = [hb_rows[i][1] if i < len(hb_rows) else None for i in range(len(bb_rows))]

        rmsd_lines = ["time_ns\tbackbone_rmsd_nm\tligand_rmsd_nm\tradius_of_gyration_nm\thbonds"]
        for i, t in enumerate(times_ns):
            l_str = f"{lig_rmsd[i]:.4f}" if lig_rmsd[i] is not None else "NA"
            r_str = f"{rg_vals[i]:.4f}" if rg_vals[i] is not None else "NA"
            h_str = f"{int(round(hb_vals[i]))}" if hb_vals[i] is not None else "NA"
            rmsd_lines.append(f"{t:.6f}\t{bb_rmsd[i]:.4f}\t{l_str}\t{r_str}\t{h_str}")

        rmsd_out = Path(args.rmsd_out).resolve()
        rmsd_out.parent.mkdir(parents=True, exist_ok=True)
        rmsd_out.write_text("\n".join(rmsd_lines) + "\n", encoding="utf-8")

        # Write rmsf_per_residue.tsv
        rmsf_lines = ["residue_id\tca_rmsf_nm"]
        res_ids: list[float] = []
        rmsf_vals: list[float] = []
        for r in rmsf_rows:
            if len(r) >= 2:
                res_ids.append(r[0])
                rmsf_vals.append(r[1])
                rmsf_lines.append(f"{int(round(r[0]))}\t{r[1]:.4f}")
        rmsf_out = Path(args.rmsf_out).resolve()
        rmsf_out.parent.mkdir(parents=True, exist_ok=True)
        rmsf_out.write_text("\n".join(rmsf_lines) + "\n", encoding="utf-8")

        # Compute summary stats
        bb_stats = _stats(bb_rmsd, args.skip_pct)
        lig_stats = _stats([v for v in lig_rmsd if v is not None], args.skip_pct) if has_ligand else None
        rg_stats = _stats([v for v in rg_vals if v is not None], args.skip_pct)
        hb_stats = _stats([v for v in hb_vals if v is not None], args.skip_pct)
        rmsf_stats = _stats(rmsf_vals, 0.0)
        pot_stats = _stats([r[1] for r in ene_rows if len(r) >= 3], args.skip_pct)
        temp_stats = _stats([r[2] for r in ene_rows if len(r) >= 3], args.skip_pct)

        # Write stability_metrics.tsv
        metric_rows = [
            "metric\tmean\tstd\tmin\tmax\tunit",
            f"Backbone_RMSD\t{bb_stats['mean']}\t{bb_stats['std']}\t{bb_stats['min']}\t{bb_stats['max']}\tnm",
        ]
        if lig_stats is not None:
            metric_rows.append(
                f"Ligand_RMSD\t{lig_stats['mean']}\t{lig_stats['std']}\t{lig_stats['min']}\t{lig_stats['max']}\tnm"
            )
        metric_rows.extend([
            f"CA_RMSF\t{rmsf_stats['mean']}\t{rmsf_stats['std']}\t{rmsf_stats['min']}\t{rmsf_stats['max']}\tnm",
            f"Radius_of_Gyration\t{rg_stats['mean']}\t{rg_stats['std']}\t{rg_stats['min']}\t{rg_stats['max']}\tnm",
            f"{'Ligand_HBonds' if has_ligand else 'IntraProtein_HBonds'}\t{hb_stats['mean']}\t{hb_stats['std']}\t{hb_stats['min']}\t{hb_stats['max']}\tcount",
            f"Temperature\t{temp_stats['mean']}\t{temp_stats['std']}\t{temp_stats['min']}\t{temp_stats['max']}\tK",
            f"Potential_Energy\t{pot_stats['mean']}\t{pot_stats['std']}\t{pot_stats['min']}\t{pot_stats['max']}\tkJ/mol",
        ])
        metrics_out = Path(args.metrics_out).resolve()
        metrics_out.parent.mkdir(parents=True, exist_ok=True)
        metrics_out.write_text("\n".join(metric_rows) + "\n", encoding="utf-8")

        plot_out = Path(args.plot_out).resolve()
        plot_out.parent.mkdir(parents=True, exist_ok=True)
        rmsd_p = Path(args.rmsd_out).resolve()
        rmsf_p = Path(args.rmsf_out).resolve()

        # Export sidecar Rg / H-bond / Temperature TSV so reproduce script runs standalone
        hb_scale = _hb_time_scale(hb_rows, times_ns)
        extra_lines = ["series\tx\ty"]
        if gyr_rows:
            for r in gyr_rows:
                extra_lines.append(f"rg\t{r[0] / 1000.0:.5f}\t{r[1]:.5f}")
        if hb_rows:
            for r in hb_rows:
                extra_lines.append(f"hbonds\t{r[0] / hb_scale:.5f}\t{r[1]:.5f}")
        if ene_rows:
            for r in ene_rows:
                extra_lines.append(f"temp\t{r[0] / 1000.0:.5f}\t{r[2]:.5f}")
        (plot_out.parent / "gyration_hbonds.tsv").write_text("\n".join(extra_lines) + "\n", encoding="utf-8")

        # Render 2x2 300-DPI Publication Stability Dashboard
        apply_publication_style(despine=True, grid_axis="y")
        fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), dpi=300, facecolor="#FFFFFF")
        fig.suptitle("GROMACS MD Trajectory Stability Analysis", fontsize=13.0, fontweight="bold", color="#0F172A")
        eq_end_ns = (times_ns[-1] * (args.skip_pct / 100.0)) if times_ns else 0.0

        # Panel A: RMSD
        ax = axes[0, 0]
        apply_publication_style(despine=True, grid_axis="y", ax=ax)
        if eq_end_ns > 0.0:
            ax.axvspan(times_ns[0], eq_end_ns, color="#94A3B8", alpha=0.14, label=f"Equilibration ({args.skip_pct:.0f}%)", zorder=1)
        ax.plot(times_ns, bb_rmsd, color="#2563EB", lw=1.6, label="Protein Backbone", zorder=4)
        if has_ligand and any(v is not None for v in lig_rmsd):
            valid_t = [t for t, v in zip(times_ns, lig_rmsd) if v is not None]
            valid_l = [v for v in lig_rmsd if v is not None]
            ax.plot(valid_t, valid_l, color="#DB2777", lw=1.5, label=f"Ligand ({lig_resname})", zorder=4)
        ax.axhline(args.rmsd_cutoff, color="#475569", ls="--", lw=1.0, label="Cutoff", zorder=3)
        ax.set_title("A. Backbone & Ligand RMSD", fontsize=11.0, fontweight="bold", loc="left")
        ax.set_xlabel("Time (ns)", fontsize=10.5, fontweight="bold")
        ax.set_ylabel("RMSD (nm)", fontsize=10.5, fontweight="bold")
        ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0)

        # Panel B: C-alpha RMSF
        ax = axes[0, 1]
        apply_publication_style(despine=True, grid_axis="y", ax=ax)
        if res_ids:
            ax.plot(res_ids, rmsf_vals, color="#0D9488", lw=1.45, zorder=4)
            ax.fill_between(res_ids, rmsf_vals, color="#0D9488", alpha=0.18, zorder=2)
        ax.set_title("B. Per-Residue C-alpha Flexibility (RMSF)", fontsize=11.0, fontweight="bold", loc="left")
        ax.set_xlabel("Residue Index", fontsize=10.5, fontweight="bold")
        ax.set_ylabel("RMSF (nm)", fontsize=10.5, fontweight="bold")

        # Panel C: Radius of Gyration
        ax = axes[1, 0]
        apply_publication_style(despine=True, grid_axis="y", ax=ax)
        if gyr_rows:
            gyr_t_ns = [r[0] / 1000.0 for r in gyr_rows]
            gyr_rg = [r[1] for r in gyr_rows]
            ax.plot(gyr_t_ns, gyr_rg, color="#D97706", lw=1.6, zorder=4)
        ax.set_title("C. Protein Compactness (Radius of Gyration)", fontsize=11.0, fontweight="bold", loc="left")
        ax.set_xlabel("Time (ns)", fontsize=10.5, fontweight="bold")
        ax.set_ylabel("Rg (nm)", fontsize=10.5, fontweight="bold")

        # Panel D: H-bonds & Temperature
        ax = axes[1, 1]
        apply_publication_style(despine=False, grid_axis="y", ax=ax)
        ax.spines["top"].set_visible(False)
        d_handles, d_labels = [], []
        if hb_rows:
            hb_t_ns = [r[0] / hb_scale for r in hb_rows]
            hb_cnt = [r[1] for r in hb_rows]
            (ln_hb,) = ax.plot(
                hb_t_ns,
                hb_cnt,
                color="#7C3AED",
                lw=1.35,
                alpha=0.85,
                drawstyle="steps-post",
                label="H-bonds",
                zorder=4,
            )
            d_handles.append(ln_hb)
            d_labels.append("H-bonds")
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
            ax.set_ylabel("H-bonds", color="#7C3AED", fontsize=10.5, fontweight="bold")
        if ene_rows:
            ax2 = ax.twinx()
            ax2.spines["top"].set_visible(False)
            ene_t_ns = [r[0] / 1000.0 for r in ene_rows]
            ene_temp = [r[2] for r in ene_rows]
            (ln_tmp,) = ax2.plot(ene_t_ns, ene_temp, color="#DC2626", lw=1.05, alpha=0.55, label="Temp (K)", zorder=3)
            t_mean = float(np.mean(ene_temp))
            (ln_ref,) = ax2.plot(
                [ene_t_ns[0], ene_t_ns[-1]],
                [t_mean, t_mean],
                color="#991B1B",
                ls="--",
                lw=1.0,
                alpha=0.85,
                label=f"Mean {t_mean:.1f} K",
                zorder=3,
            )
            d_handles.extend([ln_tmp, ln_ref])
            d_labels.extend(["Temp (K)", f"Mean {t_mean:.1f} K"])
            ax2.set_ylabel("Temperature (K)", color="#DC2626", fontsize=10.5, fontweight="bold")
        if d_handles:
            ax.legend(d_handles, d_labels, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0, loc="upper right")
        ax.set_title("D. H-Bonds & Thermostat Stability", fontsize=11.0, fontweight="bold", loc="left")
        ax.set_xlabel("Time (ns)", fontsize=10.5, fontweight="bold")

        fig.tight_layout(rect=[0, 0, 1, 0.96])
        gmx_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the GROMACS MD Trajectory Stability Dashboard."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
rmsd_df = pd.read_csv(HERE / {rmsd_p.name!r}, sep="\\t")
rmsf_df = pd.read_csv(HERE / {rmsf_p.name!r}, sep="\\t")
extra_df = pd.read_csv(HERE / "gyration_hbonds.tsv", sep="\\t")

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), dpi=300, facecolor="#FFFFFF")
fig.suptitle("GROMACS MD Trajectory Stability Analysis", fontsize=13.0, fontweight="bold")

ax = axes[0, 0]
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.plot(rmsd_df.iloc[:, 0], rmsd_df.iloc[:, 1], color="#2563EB", lw=1.6, label="Protein Backbone")
if rmsd_df.shape[1] >= 3 and rmsd_df.iloc[:, 2].notna().any():
    ax.plot(rmsd_df.iloc[:, 0], rmsd_df.iloc[:, 2], color="#DB2777", lw=1.5, label="Ligand")
ax.axhline({args.rmsd_cutoff}, color="#475569", ls="--", lw=1.0, label="Cutoff")
ax.set_title("A. Backbone & Ligand RMSD", fontsize=11.0, fontweight="bold", loc="left")
ax.set_xlabel("Time (ns)"); ax.set_ylabel("RMSD (nm)"); ax.legend(fontsize=8.0)

ax = axes[0, 1]
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.plot(rmsf_df.iloc[:, 0], rmsf_df.iloc[:, 1], color="#0D9488", lw=1.45)
ax.fill_between(rmsf_df.iloc[:, 0], rmsf_df.iloc[:, 1], color="#0D9488", alpha=0.18)
ax.set_title("B. Per-Residue C-alpha Flexibility (RMSF)", fontsize=11.0, fontweight="bold", loc="left")
ax.set_xlabel("Residue Index"); ax.set_ylabel("RMSF (nm)")

ax = axes[1, 0]
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
rg_sub = extra_df[extra_df["series"] == "rg"]
ax.plot(rg_sub["x"], rg_sub["y"], color="#D97706", lw=1.6)
ax.set_title("C. Protein Compactness (Radius of Gyration)", fontsize=11.0, fontweight="bold", loc="left")
ax.set_xlabel("Time (ns)"); ax.set_ylabel("Rg (nm)")

ax = axes[1, 1]
ax.spines["top"].set_visible(False)
hb_sub = extra_df[extra_df["series"] == "hbonds"]
tmp_sub = extra_df[extra_df["series"] == "temp"]
d_h, d_l = [], []
if len(hb_sub):
    (l1,) = ax.plot(hb_sub["x"], hb_sub["y"], color="#7C3AED", lw=1.35, alpha=0.85, drawstyle="steps-post")
    d_h.append(l1); d_l.append("H-bonds")
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_ylabel("H-bonds", color="#7C3AED")
if len(tmp_sub):
    ax2 = ax.twinx(); ax2.spines["top"].set_visible(False)
    (l2,) = ax2.plot(tmp_sub["x"], tmp_sub["y"], color="#DC2626", lw=1.05, alpha=0.55)
    t_m = float(tmp_sub["y"].mean())
    (l3,) = ax2.plot([tmp_sub["x"].min(), tmp_sub["x"].max()], [t_m, t_m], color="#991B1B", ls="--", lw=1.0)
    d_h.extend([l2, l3]); d_l.extend(["Temp (K)", f"Mean {{t_m:.1f}} K"])
    ax2.set_ylabel("Temperature (K)", color="#DC2626")
if d_h:
    ax.legend(d_h, d_l, fontsize=8.0, loc="upper right")
ax.set_title("D. H-Bonds & Thermostat Stability", fontsize=11.0, fontweight="bold", loc="left")
ax.set_xlabel("Time (ns)")

fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(HERE / {plot_out.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_out.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
        save_publication_figure(fig, plot_out, script_code=gmx_script, close=True)

        is_stable = bb_stats["mean"] <= args.rmsd_cutoff
        verdict = (
            f"Backbone RMSD stabilized at {bb_stats['mean']:.3f} +/- {bb_stats['std']:.3f} nm "
            f"(within the {args.rmsd_cutoff:.2f} nm stability threshold)."
            if is_stable
            else f"Backbone RMSD averaged {bb_stats['mean']:.3f} +/- {bb_stats['std']:.3f} nm "
            f"(above the {args.rmsd_cutoff:.2f} nm threshold; consider extending equilibration or checking clashes)."
        )
        if lig_stats is not None:
            verdict += f" Ligand ({lig_resname}) RMSD averaged {lig_stats['mean']:.3f} +/- {lig_stats['std']:.3f} nm with {hb_stats['mean']:.2f} average H-bonds."

        contact_summary = {}
        if args.contacts_out and args.contacts_plot_out:
            contact_summary = analyze_md_contacts(
                work=work,
                lig_resname=lig_resname,
                has_ligand=has_ligand,
                skip_pct=args.skip_pct,
                contact_cutoff=args.contact_cutoff,
                contacts_out=Path(args.contacts_out).resolve(),
                contacts_plot_out=Path(args.contacts_plot_out).resolve(),
            )

        report = {
            "stable_backbone": is_stable,
            "verdict": verdict,
            "equilibration_skip_pct": args.skip_pct,
            "rmsd_cutoff_nm": args.rmsd_cutoff,
            "has_ligand": has_ligand,
            "ligand_residue_name": lig_resname if has_ligand else None,
            "gmx_version": meta.get("gmx_version"),
            "actual_device_prod": meta.get("actual_device_prod"),
            "performance_ns_per_day": meta.get("performance_ns_per_day"),
            "backbone_rmsd_nm": bb_stats,
            "ligand_rmsd_nm": lig_stats,
            "ca_rmsf_nm": rmsf_stats,
            "radius_of_gyration_nm": rg_stats,
            "hbonds": hb_stats,
            "temperature_k": temp_stats,
            "potential_energy_kj_mol": pot_stats,
            "contacts_summary": contact_summary,
        }
        report_out = Path(args.report_out).resolve()
        report_out.parent.mkdir(parents=True, exist_ok=True)
        report_out.write_text(json.dumps(report, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
