"""Check catalytic residue distances, H-bond geometry, steric clashes, and active-site packing."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_SOLVENT_RES = {"HOH", "WAT", "DOD", "NA", "CL", "K", "MG", "ZN", "CA", "SO4", "PO4", "GOL", "EDO", "PEG"}
_FUNCTIONAL_ATOMS = {
    "SER": {"OG"}, "THR": {"OG1"}, "CYS": {"SG"}, "TYR": {"OH"},
    "HIS": {"ND1", "NE2"}, "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"},
    "ASN": {"OD1", "ND2"}, "GLN": {"OE1", "NE2"}, "LYS": {"NZ"},
    "ARG": {"NH1", "NH2", "NE"}, "TRP": {"NE1"},
}
_BACKBONE = {"N", "CA", "C", "O", "OXT"}


def _parse_pdb_or_pdbqt(path: Path) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    prot_atoms: list[dict[str, object]] = []
    lig_atoms: list[dict[str, object]] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6].strip()
        if rec == "ENDMDL" and prot_atoms:
            break
        if rec not in ("ATOM", "HETATM"):
            continue
        atom_name = line[12:16].strip()
        resname = line[17:20].strip().upper()
        chain = line[21:22].strip() or "A"
        try:
            resnum = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        elem = line[76:78].strip().upper() or (atom_name[0].upper() if atom_name else "C")
        if elem.startswith("H") or atom_name.startswith("H"):
            continue
        entry = {
            "atom": atom_name,
            "resname": resname,
            "chain": chain,
            "resnum": resnum,
            "xyz": np.array([x, y, z], dtype=float),
            "elem": elem,
        }
        if rec == "ATOM":
            prot_atoms.append(entry)
        elif resname not in _SOLVENT_RES:
            lig_atoms.append(entry)
    return prot_atoms, lig_atoms


def _parse_ligand_file(path: Path) -> list[dict[str, object]]:
    suf = path.suffix.lower()
    if suf in (".pdb", ".pdbqt"):
        p_atoms, l_atoms = _parse_pdb_or_pdbqt(path)
        return l_atoms if l_atoms else p_atoms
    if suf == ".sdf":
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
        out: list[dict[str, object]] = []
        if len(lines) < 5:
            return out
        try:
            natoms = int(lines[3][:3].strip())
        except ValueError:
            parts = lines[3].split()
            natoms = int(parts[0]) if parts else 0
        for row in lines[4 : 4 + natoms]:
            parts = row.split()
            if len(parts) < 4:
                continue
            elem = parts[3].upper()
            if elem == "H":
                continue
            out.append({
                "atom": elem,
                "resname": "LIG",
                "chain": "L",
                "resnum": 1,
                "xyz": np.array([float(parts[0]), float(parts[1]), float(parts[2])], dtype=float),
                "elem": elem,
            })
        return out
    if suf == ".mol2":
        out = []
        in_atoms = False
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if s.startswith("@<TRIPOS>ATOM"):
                in_atoms = True
                continue
            if s.startswith("@<TRIPOS>"):
                in_atoms = False
                continue
            if in_atoms and s:
                parts = s.split()
                if len(parts) >= 6:
                    elem = parts[5].split(".")[0].upper()
                    if elem != "H":
                        out.append({
                            "atom": parts[1],
                            "resname": "LIG",
                            "chain": "L",
                            "resnum": 1,
                            "xyz": np.array([float(parts[2]), float(parts[3]), float(parts[4])], dtype=float),
                            "elem": elem,
                        })
        return out
    return []


def _parse_cif(path: Path) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    prot_atoms: list[dict[str, object]] = []
    lig_atoms: list[dict[str, object]] = []
    cols: list[str] = []
    in_atom_loop = False
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if s.startswith("_atom_site."):
            in_atom_loop = True
            cols.append(s.split(".", 1)[1])
            continue
        if in_atom_loop and (not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_")):
            if cols and prot_atoms:
                break
            in_atom_loop = False
            cols = []
            continue
        if in_atom_loop and cols:
            parts = s.split()
            if len(parts) < len(cols):
                continue
            row = dict(zip(cols, parts))
            group = row.get("group_PDB", "ATOM")
            resname = row.get("label_comp_id", "UNK").upper()
            atom = row.get("label_atom_id", "CA").strip('"')
            elem = row.get("type_symbol", atom[0]).upper()
            if elem == "H":
                continue
            chain = row.get("auth_asym_id") or row.get("label_asym_id") or "A"
            try:
                resnum = int(row.get("auth_seq_id") or row.get("label_seq_id") or 0)
                xyz = np.array([float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], dtype=float)
            except (KeyError, ValueError):
                continue
            entry = {"atom": atom, "resname": resname, "chain": chain, "resnum": resnum, "xyz": xyz, "elem": elem}
            if group == "ATOM":
                prot_atoms.append(entry)
            elif resname not in _SOLVENT_RES:
                lig_atoms.append(entry)
    return prot_atoms, lig_atoms


def _build_repro_script(tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Enzyme Active-Site Catalytic Geometry Plot."""

from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

labels, dists, statuses = [], [], []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= len(headers):
            labels.append(f"{{p[col['chain']]}}:{{p[col['residue']]}}")
            dists.append(float(p[col["min_heavy_dist_a"]]))
            statuses.append(p[col["qc_status"]])

COLORS = {{"PASS": "#16A34A", "WARN_LONG": "#D97706", "FAIL_CLASH": "#DC2626"}}
cols = [COLORS.get(s, "#2563EB") for s in statuses]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(8.6, 4.8), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", color="#E2E8F0", linewidth=0.65, zorder=0)
ax.set_axisbelow(True)
ax.barh(range(len(labels)), dists, color=cols, edgecolor="#1E293B", linewidth=0.6)
ax.axvline(3.5, color="#16A34A", linestyle="--", lw=1.2, label="H-bond / catalytic reach (3.5 A)")
ax.axvline(2.2, color="#DC2626", linestyle=":", lw=1.2, label="Steric clash cutoff (2.2 A)")
ax.set_yticks(range(len(labels)))
ax.set_yticklabels(labels, fontsize=8.5)
ax.set_xlabel("Closest Sidechain-to-Ligand Heavy-Atom Distance (A)", fontsize=10.5, fontweight="bold")
ax.set_title("Active-Site Catalytic Residue Geometry QC", fontsize=11.5, fontweight="bold")
ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="Active-site catalytic geometry checker.")
    parser.add_argument("--complex", required=True)
    parser.add_argument("--ligand", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--catalytic-residues", default="")
    parser.add_argument("--shell-radius", type=float, default=5.0)
    parser.add_argument("--clash-cutoff", type=float, default=2.2)
    parser.add_argument("--hbond-max", type=float, default=3.5)
    args = parser.parse_args()

    comp_path = Path(args.complex).resolve()
    prot_atoms, lig_atoms = _parse_cif(comp_path) if comp_path.suffix.lower() in (".cif", ".mmcif") else _parse_pdb_or_pdbqt(comp_path)
    if args.ligand and Path(args.ligand).is_file():
        ext_lig = _parse_ligand_file(Path(args.ligand).resolve())
        if ext_lig:
            lig_atoms = ext_lig
    if not prot_atoms:
        raise ValueError(f"No protein atoms parsed from {comp_path}")

    # Group protein atoms by (chain, resnum, resname)
    by_res: dict[tuple[str, int, str], list[dict[str, object]]] = {}
    for a in prot_atoms:
        by_res.setdefault((str(a["chain"]), int(a["resnum"]), str(a["resname"])), []).append(a)

    all_prot_xyz = np.vstack([a["xyz"] for a in prot_atoms])
    lig_xyz = np.vstack([a["xyz"] for a in lig_atoms]) if lig_atoms else None
    polar_lig_xyz = (
        np.vstack([a["xyz"] for a in lig_atoms if a["elem"] in ("N", "O", "S", "P")])
        if lig_atoms and any(a["elem"] in ("N", "O", "S", "P") for a in lig_atoms)
        else lig_xyz
    )

    explicit_targets: set[tuple[str, int]] = set()
    if args.catalytic_residues.strip():
        for tok in args.catalytic_residues.replace(";", ",").split(","):
            t = tok.strip()
            if not t:
                continue
            if ":" in t:
                ch, rn = t.split(":", 1)
                explicit_targets.add((ch.strip(), int(rn)))
            else:
                explicit_targets.add(("A", int(t)))

    rows: list[dict[str, object]] = []
    for (chain, resnum, resname), atoms in sorted(by_res.items()):
        if explicit_targets and (chain, resnum) not in explicit_targets:
            continue
        sc_atoms = [a for a in atoms if a["atom"] not in _BACKBONE] or atoms
        sc_xyz = np.vstack([a["xyz"] for a in sc_atoms])
        func_set = _FUNCTIONAL_ATOMS.get(resname)
        func_atoms = [a for a in sc_atoms if a["atom"] in func_set] if func_set else sc_atoms
        func_xyz = np.vstack([a["xyz"] for a in func_atoms])

        center = np.mean(func_xyz, axis=0)
        neighbors_8a = int(np.sum(np.linalg.norm(all_prot_xyz - center, axis=1) <= 8.0)) - len(atoms)

        if lig_xyz is not None:
            dmat = np.linalg.norm(sc_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
            min_dist = float(np.min(dmat))
            clashes = int(np.sum(dmat < args.clash_cutoff))
            fmat = np.linalg.norm(func_xyz[:, None, :] - polar_lig_xyz[None, :, :], axis=2)
            func_dist = float(np.min(fmat))
            if not explicit_targets and min_dist > args.shell_radius:
                continue
        else:
            # Apo pocket mode: distance from center of catalytic cluster
            min_dist = 0.0
            func_dist = 0.0
            clashes = 0

        if clashes > 0:
            status = "FAIL_CLASH"
        elif lig_xyz is not None and func_dist > args.hbond_max:
            status = "WARN_LONG"
        else:
            status = "PASS"

        rows.append({
            "chain": chain,
            "resnum": resnum,
            "residue": f"{resname}{resnum}",
            "min_heavy_dist_a": round(min_dist, 2),
            "functional_polar_dist_a": round(func_dist, 2),
            "clash_atom_pairs": clashes,
            "packing_neighbors_8a": max(0, neighbors_8a),
            "qc_status": status,
        })

    rows.sort(key=lambda r: float(r["min_heavy_dist_a"]))
    cols = ["chain", "resnum", "residue", "min_heavy_dist_a", "functional_polar_dist_a", "clash_atom_pairs", "packing_neighbors_8a", "qc_status"]
    lines = ["\t".join(cols)]
    for r in rows:
        lines.append("\t".join(str(r[c]) for c in cols))
    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    table_out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(8.6, 4.8), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)

    plot_rows = rows[:20][::-1]
    if plot_rows:
        labels = [f"{r['chain']}:{r['residue']}" for r in plot_rows]
        dists = [float(r["min_heavy_dist_a"]) for r in plot_rows]
        color_map = {"PASS": "#16A34A", "WARN_LONG": "#D97706", "FAIL_CLASH": "#DC2626"}
        cols_bar = [color_map.get(str(r["qc_status"]), "#2563EB") for r in plot_rows]
        ax.barh(range(len(labels)), dists, color=cols_bar, edgecolor="#1E293B", linewidth=0.6)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=8.5)
    ax.axvline(args.hbond_max, color="#16A34A", linestyle="--", lw=1.2, label=f"Catalytic H-bond reach ({args.hbond_max:.1f} A)")
    ax.axvline(args.clash_cutoff, color="#DC2626", linestyle=":", lw=1.2, label=f"Steric clash cutoff ({args.clash_cutoff:.1f} A)")
    ax.set_xlabel("Closest Sidechain-to-Ligand Heavy-Atom Distance (A)", fontsize=10.5, fontweight="bold")
    ax.set_title("Active-Site Catalytic Residue Geometry QC", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    summary = {
        "ligand_atoms_detected": len(lig_atoms),
        "residues_audited": len(rows),
        "pass_count": sum(1 for r in rows if r["qc_status"] == "PASS"),
        "clash_residues": sum(1 for r in rows if r["qc_status"] == "FAIL_CLASH"),
        "overall_verdict": "FAIL" if any(r["qc_status"] == "FAIL_CLASH" for r in rows) else ("PASS" if rows else "NO_POCKET_RESIDUES"),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
