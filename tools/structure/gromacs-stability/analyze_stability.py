"""Post-MD GROMACS trajectory unwrapping, RMSD/RMSF/Rg/H-bond analysis, and stability plotting."""

from __future__ import annotations

import argparse
import json
import subprocess
import tarfile
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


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


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze GROMACS MD trajectory stability.")
    parser.add_argument("--trajectory-bundle", required=True)
    parser.add_argument("--rmsd-out", required=True)
    parser.add_argument("--rmsf-out", required=True)
    parser.add_argument("--metrics-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--report-out", required=True)
    parser.add_argument("--skip-pct", type=float, default=10.0)
    parser.add_argument("--rmsd-cutoff", type=float, default=0.35)
    args = parser.parse_args()

    bundle_path = Path(args.trajectory_bundle).resolve()
    if not bundle_path.is_file():
        raise FileNotFoundError(f"Trajectory bundle not found: {bundle_path}")

    with tempfile.TemporaryDirectory(prefix="gmx_stab_") as tmp:
        work = Path(tmp)
        with tarfile.open(bundle_path, "r:gz") as tf:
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

        # Render 2x2 Stability Dashboard PNG
        plt.style.use("seaborn-v0_8-whitegrid")
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), dpi=140)
        fig.suptitle("GROMACS MD Trajectory Stability Dashboard", fontsize=13, fontweight="bold")

        # Panel 1: RMSD
        ax = axes[0, 0]
        ax.plot(times_ns, bb_rmsd, color="#2563EB", lw=1.6, label="Protein Backbone")
        if has_ligand and any(v is not None for v in lig_rmsd):
            valid_t = [t for t, v in zip(times_ns, lig_rmsd) if v is not None]
            valid_l = [v for v in lig_rmsd if v is not None]
            ax.plot(valid_t, valid_l, color="#EC4899", lw=1.5, label=f"Ligand ({lig_resname})")
        ax.axhline(args.rmsd_cutoff, color="#94A3B8", ls="--", lw=1.0, label="Cutoff")
        ax.set_title("RMSD vs Time")
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("RMSD (nm)")
        ax.legend(fontsize=8)

        # Panel 2: C-alpha RMSF
        ax = axes[0, 1]
        if res_ids:
            ax.plot(res_ids, rmsf_vals, color="#0D9488", lw=1.4)
            ax.fill_between(res_ids, rmsf_vals, color="#0D9488", alpha=0.18)
        ax.set_title("Per-Residue C-alpha Flexibility (RMSF)")
        ax.set_xlabel("Residue Index")
        ax.set_ylabel("RMSF (nm)")

        # Panel 3: Radius of Gyration
        ax = axes[1, 0]
        if gyr_rows:
            gyr_t_ns = [r[0] / 1000.0 for r in gyr_rows]
            gyr_rg = [r[1] for r in gyr_rows]
            ax.plot(gyr_t_ns, gyr_rg, color="#F59E0B", lw=1.6)
        ax.set_title("Protein Compactness (Radius of Gyration)")
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel("Rg (nm)")

        # Panel 4: H-bonds & Temperature
        ax = axes[1, 1]
        if hb_rows:
            hb_t_ns = [r[0] / 1000.0 if r[0] > max(times_ns or [1.0]) * 5 else r[0] for r in hb_rows]
            hb_cnt = [r[1] for r in hb_rows]
            ax.plot(hb_t_ns, hb_cnt, color="#8B5CF6", lw=1.4, label="H-bonds")
            ax.set_ylabel("H-bonds", color="#8B5CF6")
        if ene_rows:
            ax2 = ax.twinx()
            ene_t_ns = [r[0] / 1000.0 for r in ene_rows]
            ene_temp = [r[2] for r in ene_rows]
            ax2.plot(ene_t_ns, ene_temp, color="#EF4444", lw=1.1, alpha=0.65, label="Temp (K)")
            ax2.set_ylabel("Temperature (K)", color="#EF4444")
        ax.set_title("H-Bonds & Thermostat Stability")
        ax.set_xlabel("Time (ns)")

        fig.tight_layout(rect=[0, 0, 1, 0.96])
        plot_out = Path(args.plot_out).resolve()
        plot_out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(plot_out)
        plt.close(fig)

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
        }
        report_out = Path(args.report_out).resolve()
        report_out.parent.mkdir(parents=True, exist_ok=True)
        report_out.write_text(json.dumps(report, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
