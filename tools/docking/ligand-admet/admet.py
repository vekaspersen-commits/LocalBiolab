"""RDKit Lipinski, Veber, QED, and PAINS druglikeness evaluator + 2D card PNG."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _load_rdkit_mol(ligand_path: Path | None, smiles: str):
    from rdkit import Chem

    if ligand_path is not None and ligand_path.is_file():
        ext = ligand_path.suffix.lower()
        if ext == ".sdf":
            suppl = Chem.SDMolSupplier(str(ligand_path), removeHs=False)
            mols = [m for m in suppl if m is not None]
            if mols:
                return mols[0]
        elif ext == ".mol2":
            m = Chem.MolFromMol2File(str(ligand_path), removeHs=False)
            if m is not None:
                return m
        elif ext == ".pdbqt":
            pdb_lines = []
            for ln in ligand_path.read_text(encoding="utf-8", errors="replace").splitlines():
                if ln.startswith(("ATOM  ", "HETATM")):
                    pdb_lines.append(ln[:66])
                elif ln.startswith("ENDMDL"):
                    break
            m = Chem.MolFromPDBBlock("\n".join(pdb_lines), removeHs=False)
            if m is not None:
                return m
        else:
            m = Chem.MolFromMolFile(str(ligand_path), removeHs=False)
            if m is not None:
                return m
        raise RuntimeError(f"Could not parse valid molecule from ligand file: {ligand_path}")

    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise RuntimeError(f"Invalid SMILES string: {smiles!r}")
    return mol


def compute_admet_metrics(mol, name: str) -> dict[str, Any]:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

    no_h = Chem.RemoveHs(mol)
    mw = float(Descriptors.MolWt(no_h))
    clogp = float(Descriptors.MolLogP(no_h))
    hbd = int(Lipinski.NumHDonors(no_h))
    hba = int(Lipinski.NumHAcceptors(no_h))
    tpsa = float(rdMolDescriptors.CalcTPSA(no_h))
    rot_bonds = int(Lipinski.NumRotatableBonds(no_h))
    rings = int(rdMolDescriptors.CalcNumRings(no_h))
    heavy = int(no_h.GetNumHeavyAtoms())
    qed = float(QED.qed(no_h))
    formula = rdMolDescriptors.CalcMolFormula(no_h)
    canonical_smiles = Chem.MolToSmiles(no_h)

    lipinski_violations = sum(
        [
            mw > 500.0,
            clogp > 5.0,
            hbd > 5,
            hba > 10,
        ]
    )
    veber_pass = (rot_bonds <= 10) and (tpsa <= 140.0)

    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog.FilterCatalog(params)
    pains_matches = [m.GetDescription() for m in catalog.GetMatches(no_h)]

    return {
        "ligand_name": name,
        "formula": formula,
        "canonical_smiles": canonical_smiles,
        "mw_g_mol": round(mw, 2),
        "clogp": round(clogp, 2),
        "hbd": hbd,
        "hba": hba,
        "tpsa_a2": round(tpsa, 2),
        "rotatable_bonds": rot_bonds,
        "ring_count": rings,
        "heavy_atoms": heavy,
        "qed_score": round(qed, 3),
        "lipinski_violations": lipinski_violations,
        "lipinski_pass": lipinski_violations <= 1,
        "veber_oral_pass": veber_pass,
        "pains_alerts": len(pains_matches),
        "pains_details": "; ".join(pains_matches) if pains_matches else "None",
    }


def render_molecule_card(mol, metrics: dict[str, Any], plot_out: Path, table_name: str = "ligand_admet.tsv") -> None:
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402
    from matplotlib.patches import FancyBboxPatch  # noqa: E402
    from PIL import Image
    from rdkit import Chem
    from rdkit.Chem import Draw, rdDepictor

    no_h = Chem.Mol(Chem.RemoveHs(mol))
    no_h.RemoveAllConformers()
    try:
        rdDepictor.SetPreferCoordGen(True)
    except Exception:
        pass
    rdDepictor.Compute2DCoords(no_h)
    try:
        no_h = Draw.PrepareMolForDrawing(no_h)
    except Exception:
        pass

    pil_img = None
    try:
        from rdkit.Chem.Draw import rdMolDraw2D

        drawer = rdMolDraw2D.MolDraw2DCairo(620, 500)
        opts = drawer.drawOptions()
        opts.padding = 0.08
        opts.addStereoAnnotation = True
        opts.bondLineWidth = 2.0
        drawer.DrawMolecule(no_h)
        drawer.FinishDrawing()
        png_bytes = drawer.GetDrawingText()
        pil_img = Image.open(io.BytesIO(png_bytes)).convert("RGBA")
    except Exception:
        img = Draw.MolToImage(no_h, size=(620, 500))
        buf = io.BytesIO()
        img.save(buf, format="PNG")
        buf.seek(0)
        pil_img = Image.open(buf).convert("RGBA")

    apply_publication_style(despine=True, grid_axis=None)
    fig, (ax_mol, ax_txt) = plt.subplots(
        1,
        2,
        figsize=(11.4, 4.9),
        dpi=300,
        facecolor="#FFFFFF",
        gridspec_kw={"width_ratios": [1.0, 1.32], "wspace": 0.08},
    )
    ax_mol.imshow(pil_img)
    ax_mol.axis("off")
    ax_mol.set_title(
        f"{metrics['ligand_name']} ({metrics['formula']})",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
        pad=8,
    )

    ax_txt.set_xlim(0.0, 1.0)
    ax_txt.set_ylim(0.0, 1.0)
    ax_txt.axis("off")
    status_lip = "PASS" if metrics["lipinski_pass"] else f"FAIL ({metrics['lipinski_violations']} violations)"
    status_veb = "PASS" if metrics["veber_oral_pass"] else "FAIL"
    pains_txt = f"{metrics['pains_alerts']} ({metrics['pains_details']})"
    lines = [
        ("Molecular Weight", f"{metrics['mw_g_mol']} g/mol  (<= 500)", "#0F172A"),
        ("cLogP (Lipophilicity)", f"{metrics['clogp']}  (<= 5.0)", "#0F172A"),
        ("H-Bond Donors / Acceptors", f"{metrics['hbd']} / {metrics['hba']}  (<= 5 / <= 10)", "#0F172A"),
        ("Polar Surface Area (TPSA)", f"{metrics['tpsa_a2']} A^2  (<= 140)", "#0F172A"),
        ("Rotatable Bonds / Rings", f"{metrics['rotatable_bonds']} / {metrics['ring_count']}", "#0F172A"),
        ("QED Druglikeness Score", f"{metrics['qed_score']}  (0-1 scale)", "#0F172A"),
        ("Lipinski Rule of 5", status_lip, "#059669" if metrics["lipinski_pass"] else "#DC2626"),
        ("Veber Oral Bioavailability", status_veb, "#059669" if metrics["veber_oral_pass"] else "#DC2626"),
        ("PAINS Alerts", pains_txt, "#059669" if metrics["pains_alerts"] == 0 else "#DC2626"),
    ]

    ax_txt.text(0.02, 0.96, "ADMET & Druglikeness Scorecard", fontsize=12.0, fontweight="bold", va="top", color="#0F172A")
    ax_txt.plot([0.02, 0.98], [0.895, 0.895], color="#CBD5E1", lw=1.0)

    row_h = 0.088
    y_top = 0.865
    for idx, (k, v, val_col) in enumerate(lines):
        y_center = y_top - idx * row_h - row_h * 0.42
        if idx % 2 == 0:
            band = FancyBboxPatch(
                (0.01, y_top - (idx + 1) * row_h + 0.006),
                0.98,
                row_h - 0.010,
                boxstyle="round,pad=0.0,rounding_size=0.015",
                facecolor="#F8FAFC",
                edgecolor="none",
            )
            ax_txt.add_patch(band)
        ax_txt.text(0.03, y_center, f"{k}:", fontsize=9.2, fontweight="bold", va="center", color="#334155")
        ax_txt.text(
            0.57,
            y_center,
            v,
            fontsize=9.2,
            fontweight="bold" if val_col != "#0F172A" else "normal",
            va="center",
            color=val_col,
        )

    admet_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Ligand ADMET Scorecard & Threshold Chart."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / {table_name!r}).open("r", encoding="utf-8"), delimiter="\\t"))
m = rows[0]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
labels = ["MW / 500", "cLogP / 5", "HBD / 5", "HBA / 10", "TPSA / 140", "RotBonds / 10"]
ratios = [
    float(m["mw_g_mol"]) / 500.0,
    float(m["clogp"]) / 5.0,
    float(m["hbd"]) / 5.0,
    float(m["hba"]) / 10.0,
    float(m["tpsa_a2"]) / 140.0,
    float(m["rotatable_bonds"]) / 10.0,
]
cols = ["#059669" if r <= 1.0 else "#DC2626" for r in ratios]
ax.barh(labels, ratios, color=cols, edgecolor="#111827", lw=0.6)
ax.axvline(1.0, color="#DC2626", ls="--", lw=1.1, label="Rule-of-5 / Veber limit (1.0)")
ax.invert_yaxis()
ax.set_xlabel("Fraction of Druglikeness Limit", fontsize=10.5, fontweight="bold")
ax.set_title(f"{{m['ligand_name']}} ({{m['formula']}}) — QED {{m['qed_score']}}", fontsize=11.5, fontweight="bold")
ax.legend(fontsize=8.5)
fig.savefig(HERE / {plot_out.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_out.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_out, script_code=admet_script, close=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Evaluate ligand ADMET and druglikeness.")
    parser.add_argument("--ligand", default="")
    parser.add_argument("--smiles", default="CC(=O)Oc1ccccc1C(=O)O")
    parser.add_argument("--name", default="Ligand")
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    args = parser.parse_args()

    lig_path = Path(args.ligand.strip()) if args.ligand.strip() else None
    mol = _load_rdkit_mol(lig_path, args.smiles)
    metrics = compute_admet_metrics(mol, args.name.strip() or "Ligand")

    for p in (args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(metrics.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(metrics)

    render_molecule_card(mol, metrics, args.plot_out, table_name=args.table_out.name)
    args.summary_out.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"ligand-admet evaluated {metrics['ligand_name']}: MW={metrics['mw_g_mol']}, QED={metrics['qed_score']}, Lipinski={metrics['lipinski_pass']}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
