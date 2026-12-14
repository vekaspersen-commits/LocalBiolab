"""RDKit Lipinski, Veber, QED, and PAINS druglikeness evaluator + 2D card PNG."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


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


def render_molecule_card(mol, metrics: dict[str, Any], plot_out: Path) -> None:
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402
    from PIL import Image
    from rdkit import Chem
    from rdkit.Chem import Draw

    no_h = Chem.RemoveHs(mol)
    img = Draw.MolToImage(no_h, size=(520, 420))
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    buf.seek(0)
    pil_img = Image.open(buf)

    fig, (ax_mol, ax_txt) = plt.subplots(1, 2, figsize=(10.2, 4.4), dpi=220, gridspec_kw={"width_ratios": [1.15, 1.0]})
    ax_mol.imshow(pil_img)
    ax_mol.axis("off")
    ax_mol.set_title(f"{metrics['ligand_name']} ({metrics['formula']})", fontsize=11, fontweight="bold")

    ax_txt.axis("off")
    status_lip = "PASS" if metrics["lipinski_pass"] else f"FAIL ({metrics['lipinski_violations']} violations)"
    status_veb = "PASS" if metrics["veber_oral_pass"] else "FAIL"
    lines = [
        ("Molecular Weight", f"{metrics['mw_g_mol']} g/mol  (<=500)"),
        ("cLogP (Lipophilicity)", f"{metrics['clogp']}  (<=5.0)"),
        ("H-Bond Donors / Acceptors", f"{metrics['hbd']} / {metrics['hba']}  (<=5 / <=10)"),
        ("Polar Surface Area (TPSA)", f"{metrics['tpsa_a2']} A^2  (<=140)"),
        ("Rotatable Bonds / Rings", f"{metrics['rotatable_bonds']} / {metrics['ring_count']}"),
        ("QED Druglikeness Score", f"{metrics['qed_score']}  (0-1 scale)"),
        ("Lipinski Rule of 5", status_lip),
        ("Veber Oral Bioavailability", status_veb),
        ("PAINS Alerts", f"{metrics['pains_alerts']} ({metrics['pains_details']})"),
    ]
    y = 0.92
    ax_txt.text(0.02, 0.98, "ADMET & Druglikeness Scorecard", fontsize=11, fontweight="bold", va="top", color="#0F172A")
    for k, v in lines:
        ax_txt.text(0.02, y, f"{k}:", fontsize=8.8, fontweight="bold", va="top", color="#334155")
        ax_txt.text(0.54, y, v, fontsize=8.8, va="top", color="#0F172A")
        y -= 0.095

    fig.tight_layout()
    fig.savefig(plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)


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

    render_molecule_card(mol, metrics, args.plot_out)
    args.summary_out.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"ligand-admet evaluated {metrics['ligand_name']}: MW={metrics['mw_g_mol']}, QED={metrics['qed_score']}, Lipinski={metrics['lipinski_pass']}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
