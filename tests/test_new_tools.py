"""Tests for reference trimming, Shannon entropy/mfDCA, AutoDock prep/GPU docking, and new presets."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.registry import ToolRegistry
from localbiolab.runner import render_command
from localbiolab.types import is_compatible

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESETS_DIR = ROOT / "presets"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class NewToolsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_optional_input_rendering_and_structure_any_port(self) -> None:
        self.assertTrue(is_compatible("structure.mmcif", "structure.any", "single", "single")[0])
        self.assertTrue(is_compatible("structure.pdb", "structure.any", "single", "single")[0])
        self.assertFalse(is_compatible("sequence.protein.fasta", "structure.any", "single", "single")[0])

        trimal = self.registry.get("trimal-trim")
        opt_inputs = {p["name"] for p in trimal.ports["inputs"] if not p["required"]}
        self.assertIn("reference_sequence", opt_inputs)

        argv = render_command(
            trimal.backends["local"]["command"],
            inputs={"alignment": Path("/tmp/msa.fasta")},
            outputs={"trimmed_alignment": Path("/tmp/trimmed.fasta")},
            params={"mode": "-automated1", "trim_to_reference": True, "reference_id": ""},
            cpu_cores=1,
            tool_dir=trimal.directory,
            optional_inputs=opt_inputs,
        )
        self.assertEqual(argv[-1], "")

    def test_cuda_pixi_toml_renders_system_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            hw = HostHardware("Linux", True, 8, 16.0, 50.0, "NVIDIA RTX PRO 2000", 8.0, "pixi", "/bin/pixi")
            em = EnvManager(env_root=Path(tmp) / "envs", state_path=Path(tmp) / "state.json", hw=hw)
            adgpu = self.registry.get("autodock-gpu")
            toml_text = em.render_pixi_toml(adgpu)
            self.assertNotIn("[system-requirements]", toml_text)
            self.assertIn('name = "cuda-linux-64"', toml_text)
            self.assertIn('cuda = "12.0"', toml_text)

    def test_validates_and_compiles_all_starter_presets(self) -> None:
        preset_files = sorted(PRESETS_DIR.glob("*.localbiolab.yaml"))
        self.assertGreaterEqual(len(preset_files), 7)
        for pfile in preset_files:
            preset = load_preset(pfile)
            order = validate_graph(preset, self.registry)
            self.assertGreaterEqual(len(order), 3)
            src = compile_script(preset, self.registry)
            compile(src, pfile.name, "exec")

    def test_trimal_reference_trimming(self) -> None:
        trim_mod = _load_module("trim_mod", self.registry.get("trimal-trim").directory / "trim.py")
        msa = (
            ">homolog_a\nXMK-TLG\n"
            ">target_ref PDB:4HHB\n-MKV-LG\n"
            ">homolog_b\nYMK-ALG\n"
        )
        ref_fasta = ">4HHB_1\nMKVLG\n"
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            in_fa = tp / "in.fasta"
            ref_fa = tp / "ref.fasta"
            out_fa = tp / "out.fasta"
            in_fa.write_text(msa, encoding="utf-8")
            ref_fa.write_text(ref_fasta, encoding="utf-8")

            res = trim_mod.trim_to_reference_fasta(in_fa, out_fa, reference_file=str(ref_fa))
            self.assertEqual(res["kept_columns"], 5)
            lines = out_fa.read_text(encoding="utf-8").splitlines()
            # Columns kept where target_ref had residues: M, K, V, L, G (cols 1,2,3,5,6)
            self.assertEqual(lines[1], "MK-LG")
            self.assertEqual(lines[3], "MKVLG")
            self.assertEqual(lines[5], "MK-LG")

            # Test reference_id matching when no reference_file is given
            out_id = tp / "out_id.fasta"
            res_id = trim_mod.trim_to_reference_fasta(in_fa, out_id, reference_id="homolog_a")
            self.assertEqual(res_id["kept_columns"], 6)
            self.assertEqual(out_id.read_text(encoding="utf-8").splitlines()[1], "XMKTLG")

    def test_trimal_cli_accepts_hyphen_mode(self) -> None:
        trimal = self.registry.get("trimal-trim")
        opt_inputs = {p["name"] for p in trimal.ports["inputs"] if not p["required"]}
        msa = ">ref\n-MKV-LG\n>homolog\nXMK-TLG\n"
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            in_fa = tp / "in.fasta"
            out_fa = tp / "out.fasta"
            out_legacy = tp / "out_legacy.fasta"
            in_fa.write_text(msa, encoding="utf-8")

            argv = render_command(
                trimal.backends["local"]["command"],
                inputs={"alignment": in_fa},
                outputs={"trimmed_alignment": out_fa},
                params={"mode": "-automated1", "trim_to_reference": True, "reference_id": ""},
                cpu_cores=1,
                tool_dir=trimal.directory,
                optional_inputs=opt_inputs,
            )
            self.assertIn("--mode=-automated1", argv)
            proc = subprocess.run([sys.executable, *argv[1:]], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)
            self.assertEqual(out_fa.read_text(encoding="utf-8").splitlines()[1], "MKVLG")

            # Legacy two-token ["--mode", "-automated1"] calls must also succeed
            trim_mod = _load_module("trim_cli_mod", self.registry.get("trimal-trim").directory / "trim.py")
            rc = trim_mod.main(
                [
                    "--in",
                    str(in_fa),
                    "--out",
                    str(out_legacy),
                    "--mode",
                    "-automated1",
                    "--trim-to-reference",
                    "true",
                    "--reference-id",
                    "",
                    "--reference-file",
                    "",
                ]
            )
            self.assertEqual(rc, 0)
            self.assertEqual(out_legacy.read_text(encoding="utf-8").splitlines()[1], "MKVLG")

    def test_autodock_prep_helpers_and_pdbqt_atom_types(self) -> None:
        prep = _load_module("prep_mod", self.registry.get("autodock-prep").directory / "prepare.py")
        pdb_text = (
            "ATOM      1  CA  ALA A   1      10.000  20.000  30.000  1.00 10.00           C\n"
            "HETATM    2  C1  LIG A 101       2.000   4.000   6.000  1.00 12.00           C\n"
            "HETATM    3  O1  LIG A 101       4.000   6.000   8.000  1.00 12.00           O\n"
            "HETATM    4  O   HOH A 201      99.000  99.000  99.000  1.00 40.00           O\n"
        )
        pdbqt_text = (
            "ATOM      1  C1  UNL     1       1.000   2.000   3.000  0.00  0.00     0.123 A \n"
            "ATOM      2  O1  UNL     1       2.000   2.000   3.000  0.00  0.00    -0.321 OA\n"
            "ATOM      3  H1  UNL     1       2.500   2.000   3.000  0.00  0.00     0.210 HD\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            pdb_path = Path(tmp) / "demo.pdb"
            pdb_path.write_text(pdb_text, encoding="utf-8")
            lines, atom_c, het_c = prep.extract_receptor_and_coords(pdb_path)
            self.assertEqual(len(lines), 1)
            self.assertEqual(len(het_c), 2)
            self.assertEqual(prep.extract_box_center(atom_c, het_c, "auto_ligand"), (3.0, 5.0, 7.0))
            self.assertEqual(prep.extract_box_center(atom_c, het_c, "whole_protein"), (10.0, 20.0, 30.0))

        ltypes = prep.extract_pdbqt_atom_types(pdbqt_text)
        self.assertEqual(ltypes, ["A", "OA", "HD"])
        gpf = prep.build_gpf_text("receptor.pdbqt", ltypes, ["C", "OA"], (3.0, 5.0, 7.0), 24.0)
        self.assertIn("npts 64 64 64", gpf)
        self.assertIn("ligand_types A OA HD", gpf)
        self.assertIn("gridcenter 3.000 5.000 7.000", gpf)

        # Asymmetric full-protein tight-fit bounding box test (68 x 46 x 69 A)
        prot_pts = [(-40.0, -53.0, -44.0), (28.0, -7.0, 25.0)]
        center, (nx, ny, nz), spacing = prep.compute_grid_box(
            prot_pts, [], "whole_protein", 24.0, padding=8.0
        )
        self.assertEqual(center, (-6.0, -30.0, -9.5))
        self.assertGreater(spacing, 0.375)
        self.assertLessEqual(max(nx, ny, nz), 126)
        self.assertGreater(nx, ny)  # anisotropic rectangular fit, not oversized cube
        self.assertGreaterEqual(nx * spacing, 68.0 + 8.0)
        self.assertGreaterEqual(ny * spacing, 46.0 + 8.0)
        self.assertGreaterEqual(nz * spacing, 69.0 + 8.0)

    def test_autodock_gpu_dlg_parser_and_complex_export(self) -> None:
        dock = _load_module("dock_mod", self.registry.get("autodock-gpu").directory / "dock.py")
        dlg_text = """
DOCKED: MODEL        1
DOCKED: USER    Run = 1
DOCKED: USER    Estimated Free Energy of Binding    =   -5.10 kcal/mol  [=(1)+(2)+(3)-(4)]
DOCKED: USER    Estimated Inhibition Constant, Ki   =   182.4 uM
DOCKED: ATOM      1  C1  UNL     1       1.000   2.000   3.000  0.00  0.00     0.100 A
DOCKED: ENDMDL
DOCKED: MODEL        2
DOCKED: USER    Run = 2
DOCKED: USER    Estimated Free Energy of Binding    =   -8.45 kcal/mol  [=(1)+(2)+(3)-(4)]
DOCKED: USER    Estimated Inhibition Constant, Ki   =   635.2 nM
DOCKED: ATOM      1  C1  UNL     1      14.000  15.000  16.000  0.00  0.00     0.100 A
DOCKED: ATOM      2  O1  UNL     1      15.000  15.000  16.000  0.00  0.00    -0.300 OA
DOCKED: ENDMDL
DOCKED: MODEL        3
DOCKED: USER    Run = 3
DOCKED: USER    Estimated Free Energy of Binding    =   -8.40 kcal/mol  [=(1)+(2)+(3)-(4)]
DOCKED: USER    Estimated Inhibition Constant, Ki   =   680.0 nM
DOCKED: ATOM      1  C1  UNL     1      14.100  15.000  16.000  0.00  0.00     0.100 A
DOCKED: ATOM      2  O1  UNL     1      15.100  15.000  16.000  0.00  0.00    -0.300 OA
DOCKED: ENDMDL
"""
        rec_pdbqt = (
            "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00  0.00     0.000 C \n"
            "ATOM      2  N   HIS A  84      12.500  15.000  16.000  1.00  0.00     0.000 NA\n"
            "ATOM      3  H   HIS A  84      13.200  15.000  16.000  1.00  0.00     0.000 HD\n"
            "ATOM      4  CA  GLY B   5      14.200  15.000  16.000  1.00  0.00     0.000 C \n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            dlg_p = tp / "docked.dlg"
            rec_p = tp / "receptor.pdbqt"
            scores_p = tp / "scores.tsv"
            pose_p = tp / "complex.pdb"
            lig_p = tp / "top_poses.pdbqt"
            multi_cplx_p = tp / "top_complexes.pdb"
            pocket_p = tp / "pocket_residues.tsv"
            sum_p = tp / "summary.json"
            dlg_p.write_text(dlg_text, encoding="utf-8")
            rec_p.write_text(rec_pdbqt, encoding="utf-8")

            summary = dock.export_docking_results(
                dlg_p,
                rec_p,
                scores_p,
                pose_p,
                sum_p,
                best_ligand_out=lig_p,
                top_n=2,
                top_complexes_out=multi_cplx_p,
                min_rmsd=2.0,
                pocket_out=pocket_p,
                pocket_cutoff=4.5,
            )
            self.assertEqual(summary["best_run_id"], 2)
            self.assertEqual(summary["num_poses"], 3)
            self.assertEqual(summary["num_clusters"], 2)
            self.assertEqual(summary["best_cluster_size"], 2)
            self.assertEqual(summary["exported_poses"], 2)
            self.assertAlmostEqual(summary["best_binding_energy_kcal_mol"], -8.45, places=2)
            self.assertEqual(summary["pocket_residue_count"], 2)
            self.assertEqual(summary["pocket_positions"], [5, 84])
            pocket_txt = pocket_p.read_text(encoding="utf-8")
            self.assertIn("84\tA\tHIS\t1.500\t1\t4.50", pocket_txt)
            self.assertIn("5\tB\tGLY\t0.200\t1\t4.50", pocket_txt)
            self.assertNotIn("ALA", pocket_txt)
            scores_txt = scores_p.read_text(encoding="utf-8")
            self.assertIn("Represents 2 of 3 docking runs", scores_txt)
            complex_txt = pose_p.read_text(encoding="utf-8")
            self.assertIn("ATOM      1  CA  ALA A   1", complex_txt)
            self.assertIn("HETATM    1  C1  LIG Z   1", complex_txt)
            self.assertTrue((tp / "pose_1_complex.pdb").is_file())
            self.assertTrue((tp / "pose_2_complex.pdb").is_file())
            mc_txt = multi_cplx_p.read_text(encoding="utf-8")
            self.assertEqual(mc_txt.count("MODEL        "), 2)
            self.assertEqual(mc_txt.count("ATOM      1  CA  ALA A   1"), 2)
            self.assertIn("ADGPU_RANK=1 RUN=2 ENERGY=-8.450 CLUSTER_SIZE=2/3", mc_txt)

            cy_mod = _load_module("cyscore_mod", self.registry.get("cyscore").directory / "score.py")
            p_lines, c_jobs = cy_mod.split_complex_models(multi_cplx_p, max_poses=0)
            self.assertEqual(len(p_lines), 4)
            self.assertEqual(len(c_jobs), 2)
            self.assertEqual(c_jobs[0]["cluster_runs"], "2/3 runs (67%)")
            self.assertEqual(c_jobs[1]["cluster_runs"], "1/3 runs (33%)")
            self.assertAlmostEqual(c_jobs[0]["adgpu_energy_kcal_mol"], -8.45, places=3)
            self.assertAlmostEqual(c_jobs[1]["adgpu_energy_kcal_mol"], -5.10, places=3)
            lig_txt = lig_p.read_text(encoding="utf-8")
            self.assertIn("MODEL        1", lig_txt)
            self.assertIn("MODEL        2", lig_txt)
            self.assertIn("ADGPU_RANK=2 RUN=1 ENERGY=-5.100", lig_txt)
            self.assertIn("-8.450", scores_p.read_text(encoding="utf-8"))

    def test_smiles_ligand_and_cyscore_helpers(self) -> None:
        self.assertTrue(is_compatible("ligand.sdf", "ligand.any", "single", "single")[0])
        self.assertTrue(is_compatible("ligand.mol2", "ligand.any", "single", "single")[0])
        self.assertTrue(is_compatible("ligand.pdbqt", "ligand.any", "single", "single")[0])
        self.assertFalse(is_compatible("structure.pdb", "ligand.any", "single", "single")[0])

        smi_mod = _load_module("smiles_mod", self.registry.get("smiles-ligand").directory / "build_ligand.py")
        self.assertEqual(smi_mod.clean_smiles("  CC(=O)Oc1ccccc1C(=O)O\tAspirin\n"), "CC(=O)Oc1ccccc1C(=O)O")
        with self.assertRaises(ValueError):
            smi_mod.clean_smiles("   ")

        cy_mod = _load_module("cyscore_mod", self.registry.get("cyscore").directory / "score.py")
        parsed = cy_mod.parse_cyscore_output(
            "Protein: p.pdb Ligand: l.mol2\n"
            "Hydrophobic -2.4808 Vdw -3.8910 HBond -0.0092 Ent 0.2520\n"
            "Cyscore= -6.1290\n"
        )
        self.assertAlmostEqual(parsed["cyscore"], -6.1290, places=4)
        self.assertAlmostEqual(parsed["hydrophobic"], -2.4808, places=4)
        self.assertAlmostEqual(parsed["vdw"], -3.8910, places=4)
        self.assertAlmostEqual(parsed["hbond"], -0.0092, places=4)
        self.assertAlmostEqual(parsed["entropy"], 0.2520, places=4)
        with self.assertRaises(RuntimeError) as ctx_err:
            cy_mod.parse_cyscore_output("Error: The two molecules are not docked!")
        self.assertIn("AutoDock-GPU Docking", str(ctx_err.exception))

        with tempfile.TemporaryDirectory() as tmp:
            comp_pdb = Path(tmp) / "complex.pdb"
            comp_pdb.write_text(
                "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
                "HETATM    2  C1  LIG Z   1       4.000   5.000   6.000  1.00  0.00           A\n"
                "HETATM    3  O   HOH A 101      99.000  99.000  99.000  1.00  0.00           O\n",
                encoding="utf-8",
            )
            prot, lig, label = cy_mod.split_complex_to_protein_and_ligand(comp_pdb)
            self.assertEqual(len(prot), 1)
            self.assertEqual(len(lig), 1)
            self.assertEqual(label, "LIG")
            self.assertTrue(lig[0].endswith(" C"))

            multi_qt = Path(tmp) / "top_poses.pdbqt"
            multi_qt.write_text(
                "MODEL        1\nREMARK ADGPU_RANK=1 RUN=2 ENERGY=-8.450\nATOM      1  C1  UNL     1       1.0\nENDMDL\n"
                "MODEL        2\nREMARK ADGPU_RANK=2 RUN=1 ENERGY=-5.100\nATOM      1  C1  UNL     1       2.0\nENDMDL\n"
                "MODEL        3\nREMARK ADGPU_RANK=3 RUN=4 ENERGY=-4.000\nATOM      1  C1  UNL     1       3.0\nENDMDL\n",
                encoding="utf-8",
            )
            chunks = cy_mod.split_ligand_models(multi_qt, max_poses=2)
            self.assertEqual(len(chunks), 2)
            self.assertAlmostEqual(chunks[0]["adgpu_energy_kcal_mol"], -8.45, places=3)
            self.assertAlmostEqual(chunks[1]["adgpu_energy_kcal_mol"], -5.10, places=3)

            multi_sdf = Path(tmp) / "poses.sdf"
            multi_sdf.write_text("mol1\n$$$$\nmol2\n$$$$\nmol3\n$$$$\n", encoding="utf-8")
            self.assertEqual(len(cy_mod.split_ligand_models(multi_sdf, max_poses=2)), 2)

            multi_mol2 = Path(tmp) / "poses.mol2"
            multi_mol2.write_text("@<TRIPOS>MOLECULE\na\n@<TRIPOS>MOLECULE\nb\n", encoding="utf-8")
            self.assertEqual(len(cy_mod.split_ligand_models(multi_mol2, max_poses=5)), 2)

    def test_shannon_entropy_and_dca_coevolution_in_isolated_envs(self) -> None:
        envs_base = Path.home() / ".local" / "share" / "localbiolab" / "envs"
        shannon_py = envs_base / "shannon-entropy" / ".pixi" / "envs" / "default" / "bin" / "python"
        dca_py = envs_base / "dca-coevolution" / ".pixi" / "envs" / "default" / "bin" / "python"
        if not shannon_py.is_file() or not dca_py.is_file():
            self.skipTest("shannon-entropy or dca-coevolution Pixi environment not installed yet.")

        # 24 sequences x 14 columns:
        # - Pos 1 (idx 0): 100% conserved 'H' -> entropy 0, conservation 1.0
        # - Pos 2 (idx 1) and Pos 12 (idx 11): strongly coevolving (D<->K or K<->D salt bridge)
        # - All other columns vary noisily so APC isolates (2, 12) clearly at rank 1
        noise_aas = "ACDEFGHIKLMNPQRSTVWY"
        msa_lines = []
        for i in range(24):
            row = ["A"] * 14
            row[0] = "H"
            if i < 12:
                row[1] = "D"
                row[11] = "K"
            else:
                row[1] = "K"
                row[11] = "D"
            for c in range(2, 14):
                if c == 11:
                    continue
                row[c] = noise_aas[(i * 7 + c * 3) % len(noise_aas)]
            msa_lines.append(f">seq_{i}\n{''.join(row)}")

        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            ali_p = tp / "synth.fasta"
            ali_p.write_text("\n".join(msa_lines) + "\n", encoding="utf-8")

            # 1. Run Shannon Entropy & Conservation
            s_tbl = tp / "shannon.tsv"
            s_png = tp / "shannon.png"
            s_sum = tp / "shannon.json"
            res_s = subprocess.run(
                [
                    str(shannon_py),
                    str(self.registry.get("shannon-entropy").directory / "analyze.py"),
                    "--alignment", str(ali_p),
                    "--table-out", str(s_tbl),
                    "--plot-out", str(s_png),
                    "--summary-out", str(s_sum),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertEqual(res_s.returncode, 0)
            self.assertEqual(s_png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
            cons_rows = s_tbl.read_text(encoding="utf-8").splitlines()[1:]
            pos1_cols = cons_rows[0].split("\t")
            self.assertEqual(pos1_cols[1], "H")
            self.assertAlmostEqual(float(pos1_cols[4]), 0.0, places=3)
            self.assertAlmostEqual(float(pos1_cols[5]), 1.0, places=3)

            # 2. Run DCA Coevolution
            d_coup = tp / "dca_coup.tsv"
            d_png = tp / "dca_heatmap.png"
            d_hubs = tp / "dca_hubs.tsv"
            d_sum = tp / "dca.json"
            res_d = subprocess.run(
                [
                    str(dca_py),
                    str(self.registry.get("dca-coevolution").directory / "analyze.py"),
                    "--alignment", str(ali_p),
                    "--couplings-out", str(d_coup),
                    "--heatmap-out", str(d_png),
                    "--hubs-out", str(d_hubs),
                    "--summary-out", str(d_sum),
                    "--min-sep", "5",
                    "--threads", "2",
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertEqual(res_d.returncode, 0)
            self.assertEqual(d_png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
            summary = json.loads(d_sum.read_text(encoding="utf-8"))
            self.assertEqual(summary["sequence_count"], 24)
            self.assertEqual(summary["alignment_columns"], 14)
            self.assertTrue(summary["dca_computed"])
            top_pair = summary["top_dca_pairs"][0]
            self.assertEqual((top_pair["pos_i"], top_pair["pos_j"]), (2, 12))
            self.assertGreater(len(d_hubs.read_text(encoding="utf-8").splitlines()), 5)

    def test_seq_reformat_strips_gaps_and_local_jackhmmer_flags(self) -> None:
        # 1. Verify Stockholm -> protein_fasta strips '-' and '.' gap characters
        reformat_py = self.registry.get("seq-reformat").directory / "reformat.py"
        if hasattr(sys, "executable"):
            # Load reformat module using isolated seq-reformat python if installed, or check directly if Bio available
            try:
                import Bio  # noqa: F401
                ref_mod = _load_module("reformat_mod", reformat_py)
                with tempfile.TemporaryDirectory() as tmp:
                    tp = Path(tmp)
                    sto = tp / "in.sto"
                    out_fa = tp / "out.fasta"
                    sto.write_text("# STOCKHOLM 1.0\ns1 M-K.T--A\n//\n", encoding="utf-8")
                    ref_mod.convert_file(sto, "stockholm", out_fa, "protein_fasta")
                    seq_txt = out_fa.read_text(encoding="utf-8")
                    self.assertIn("MKTA", seq_txt)
                    self.assertNotIn("-", seq_txt)
                    self.assertNotIn(".", seq_txt)
            except ImportError:
                pass

        # 2. Verify local jackhmmer wrapper builds evalue vs bitscore flags and parses Stockholm
        jh_local = _load_module("jh_local_mod", self.registry.get("jackhmmer").directory / "run_local.py")
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            sto = tp / "aln.sto"
            q = tp / "q.fasta"
            sto.write_text("# STOCKHOLM 1.0\nhitA M-K.V\n//\n", encoding="utf-8")
            q.write_text(">q\nMKV\n", encoding="utf-8")
            fasta_txt = jh_local._extract_fasta_from_stockholm(sto, q)
            self.assertEqual(fasta_txt.splitlines(), [">hitA", "MKV"])

            import argparse
            ns_eval = argparse.Namespace(
                cpu=4, iterations=3, cutoff_mode="evalue",
                evalue=1e-4, dom_evalue=1.0, inc_evalue=1e-3, inc_dom_evalue=0.03,
                bitscore_t=7.0, bitscore_dom_t=5.0, bitscore_inc_t=25.0, bitscore_inc_dom_t=22.0,
                gap_open=0.02, gap_extend=0.4, scoring_matrix="BLOSUM62",
                alignment_out=sto, table_out=tp / "tbl.tsv", query=q, db=tp / "db.fasta",
            )
            cmd_eval = jh_local.build_jackhmmer_command(ns_eval)
            self.assertIn("-E", cmd_eval)
            self.assertNotIn("-T", cmd_eval)

            ns_bit = argparse.Namespace(**{**vars(ns_eval), "cutoff_mode": "bitscore"})
            cmd_bit = jh_local.build_jackhmmer_command(ns_bit)
            self.assertIn("-T", cmd_bit)
            self.assertIn("--incdomT", cmd_bit)
            self.assertNotIn("-E", cmd_bit)

        # 3. Verify hyphen-safe '=' rendering for ligand/coord/reference params
        smi = self.registry.get("smiles-ligand")
        smi_argv = render_command(
            smi.backends["local"]["command"],
            inputs={},
            outputs={"ligand_sdf": Path("/tmp/a.sdf"), "ligand_mol2": Path("/tmp/a.mol2"), "ligand_pdb": Path("/tmp/a.pdb")},
            params={**smi.default_params(), "smiles": "-invalid"},
            cpu_cores=1,
            tool_dir=smi.directory,
        )
        self.assertIn("--smiles=-invalid", smi_argv)

        prep = self.registry.get("autodock-prep")
        prep_opt = {p["name"] for p in prep.ports["inputs"] if not p["required"]}
        prep_argv = render_command(
            prep.backends["local"]["command"],
            inputs={"receptor_structure": Path("/tmp/rec.pdb")},
            outputs={"receptor_pdbqt": Path("/tmp/r.pdbqt"), "ligand_pdbqt": Path("/tmp/l.pdbqt"), "grid_fld": Path("/tmp/r.maps.fld")},
            params={**prep.default_params(), "center_x": -12.5},
            cpu_cores=1,
            tool_dir=prep.directory,
            optional_inputs=prep_opt,
        )
        self.assertIn("--center-x=-12.5", prep_argv)

    def test_dynamic_output_extensions_autogrid_sanitizer_and_curvature_grid(self) -> None:
        from localbiolab.mol_viewer import prepare_structure_payload
        from localbiolab.runner import _default_output_paths
        from localbiolab.viewers import parse_structure_file

        # 1. Dynamic output filename extensions follow resolved type_from_param
        rcsb = self.registry.get("rcsb-pdb-fetch")
        outs_cif = _default_output_paths(rcsb, Path("/tmp/w"), {"structure_format": "cif"})
        outs_pdb = _default_output_paths(rcsb, Path("/tmp/w"), {"structure_format": "pdb"})
        self.assertEqual(outs_cif["structure"].name, "structure.cif")
        self.assertEqual(outs_pdb["structure"].name, "structure.pdb")

        reformat = self.registry.get("seq-reformat")
        outs_fa = _default_output_paths(reformat, Path("/tmp/w"), {"output_format": "protein_fasta"})
        outs_sto = _default_output_paths(reformat, Path("/tmp/w"), {"output_format": "stockholm"})
        self.assertEqual(outs_fa["output_file"].name, "reformatted.fasta")
        self.assertEqual(outs_sto["output_file"].name, "reformatted.sto")

        # 2. AutoGrid4 sanitizer maps Se/O to valid AD4 atom_par types while preserving Zn/Mg/Fe
        prep_mod = _load_module("prep_san_mod", self.registry.get("autodock-prep").directory / "prepare.py")
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            pdbqt = tp / "rec.pdbqt"
            pdbqt.write_text(
                "ATOM      1  SE  MSE A   1       1.000   2.000   3.000  1.00  0.00    -0.120 Se\n"
                "ATOM      2  O   ALA A   2       2.000   3.000   4.000  1.00  0.00    -0.250 O \n"
                "HETATM    3 ZN   ZN  A  99       5.000   5.000   5.000  1.00  0.00    +2.000 Zn\n",
                encoding="utf-8",
            )
            san_txt = prep_mod._sanitize_pdbqt_atom_types(pdbqt)
            types = prep_mod.extract_pdbqt_atom_types(san_txt)
            self.assertEqual(types, ["SA", "OA", "Zn"])

            # 3. CurvatureSurface point-grid PDB parses cleanly in both 3Dmol and fallback viewers
            surf_pdb = tp / "curvature_surface.pdb"
            surf_pdb.write_text(
                "REMARK The PDB FILE IS CREATED BY CurvatureSurface AT Mon Nov 30 12:14:56 2026\n"
                "ATOM      0  N   ALA A   1       0.000   0.000   2.850  1.00  1.65           H  \n"
                "ATOM      0  N   ALA A   1       0.216   0.666   2.763  1.00  1.68           H  \n",
                encoding="utf-8",
            )
            payload = prepare_structure_payload(surf_pdb)
            self.assertTrue(payload["is_point_grid"])
            self.assertFalse(payload["has_polymer"])
            self.assertIn("HETATM    1  C   SRF S   1", payload["data"])
            parsed_struct = parse_structure_file(surf_pdb)
            self.assertEqual(len(parsed_struct["ligands"]), 2)

    def test_new_catalog_tools_helpers_pixi_pypi_and_graph_wiring(self) -> None:
        from localbiolab.compiler import validate_graph
        from localbiolab.env_manager import EnvManager
        from localbiolab.hardware import HostHardware

        # 1. Sequence Length Filter: target from reference FASTA + gap stripping + TSV report
        len_mod = _load_module("seq_len_mod", self.registry.get("seq-length-filter").directory / "filter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            in_fa = tp / "hits.fasta"
            ref_fa = tp / "ref.fasta"
            kept_fa = tp / "kept.fasta"
            rem_fa = tp / "removed.fasta"
            sum_tsv = tp / "summary.tsv"
            ref_fa.write_text(">ref\n" + ("A" * 100) + "\n", encoding="utf-8")
            in_fa.write_text(
                ">hit_short\n" + ("A" * 50) + "\n"
                ">hit_ok_gapped\n" + ("-" * 10) + ("A" * 95) + "\n"
                ">hit_long\n" + ("A" * 160) + "\n",
                encoding="utf-8",
            )
            stats = len_mod.filter_sequences(
                in_path=in_fa,
                filtered_out=kept_fa,
                removed_out=rem_fa,
                summary_out=sum_tsv,
                min_pct=80.0,
                max_pct=120.0,
                target_length=0,
                reference_path=ref_fa,
                strip_gaps=True,
                keep_reference=False,
            )
            self.assertEqual(stats["target_length"], 100)
            self.assertEqual(stats["kept"], 1)
            self.assertEqual(stats["removed"], 2)
            self.assertIn(">hit_ok_gapped", kept_fa.read_text(encoding="utf-8"))
            self.assertIn(">hit_short", rem_fa.read_text(encoding="utf-8"))
            self.assertIn("hit_long\t160\t100\t160.00\tremoved", sum_tsv.read_text(encoding="utf-8"))

        # 2. CD-HIT helpers: automatic word size selection & .clstr parsing
        cdhit_mod = _load_module("cdhit_mod", self.registry.get("cd-hit").directory / "cluster.py")
        self.assertEqual(cdhit_mod.select_word_size(0.95), 5)
        self.assertEqual(cdhit_mod.select_word_size(0.65), 4)
        self.assertEqual(cdhit_mod.select_word_size(0.55), 3)
        self.assertEqual(cdhit_mod.select_word_size(0.42), 2)
        clusters = cdhit_mod.parse_clstr_file(
            ">Cluster 0\n"
            "0\t210aa, >sp|P001|REP... *\n"
            "1\t208aa, >sp|Q002|DUP... at 94.2%\n"
        )
        self.assertEqual(len(clusters), 1)
        self.assertEqual(clusters[0]["representative"], "sp|P001|REP")
        self.assertEqual(clusters[0]["size"], 2)

        # 3. OpenFold3 strict query JSON builder, local MSA A3M/STO prep, & low_mem/CPU runner presets
        of3_mod = _load_module("of3_mod", self.registry.get("openfold3").directory / "predict.py")
        q = of3_mod.build_query_json(
            ">enzA\nMKT-L*\n>enzB\nGAV\n",
            ligand_smiles="CCO",
            precomputed_msa_path="/tmp/chain_A.a3m",
        )
        chains = q["queries"]["localbiolab_query"]["chains"]
        self.assertEqual([c["chain_ids"] for c in chains], [["A"], ["B"], ["C"]])
        self.assertEqual(chains[0]["sequence"], "MKTL")
        self.assertEqual(chains[0]["main_msa_file_paths"], ["/tmp/chain_A.a3m"])
        self.assertEqual(chains[2], {"chain_ids": ["C"], "molecule_type": "ligand", "smiles": "CCO"})
        with tempfile.TemporaryDirectory() as tmp_msa:
            mp = Path(tmp_msa)
            aln_fa = mp / "msa.fasta"
            aln_fa.write_text(">ref\nMK-TL\n>hom1\nMKgTV\n", encoding="utf-8")
            a3m_out = of3_mod.prepare_local_msa(aln_fa, "MKTL", mp)
            self.assertEqual(a3m_out.name, "colabfold_main.a3m")
            a3m_txt = a3m_out.read_text(encoding="utf-8")
            self.assertIn(">query\nMKTL\n", a3m_txt)
            self.assertIn(">hom1\nMKgTV\n", a3m_txt)

            sto_in = mp / "hits.sto"
            sto_in.write_text("# STOCKHOLM 1.0\nq MKTL\n//\n", encoding="utf-8")
            sto_out = of3_mod.prepare_local_msa(sto_in, "MKTL", mp)
            self.assertEqual(sto_out.name, "colabfold_main.sto")
        low_cfg = of3_mod.build_runner_yaml("low_mem_gpu")
        self.assertIn("low_mem", low_cfg["model_update"]["presets"])
        self.assertEqual(low_cfg["pl_trainer_args"]["accelerator"], "gpu")
        self.assertEqual(low_cfg["pl_trainer_args"]["precision"], "bf16-mixed")
        cpu_cfg = of3_mod.build_runner_yaml("cpu_ram_only")
        self.assertEqual(cpu_cfg["pl_trainer_args"]["accelerator"], "cpu")
        self.assertEqual(cpu_cfg["pl_trainer_args"]["precision"], "32-true")
        self.assertFalse(cpu_cfg["model_update"]["custom"]["settings"]["memory"]["eval"]["use_triton_triangle_kernels"])
        std_cfg = of3_mod.build_runner_yaml("standard_gpu")
        self.assertEqual(std_cfg["model_update"]["presets"], ["predict"])

        # Verify every {params.*} and {outputs.*} placeholder in openfold3 & thermompnn resolves cleanly
        from localbiolab.runner import _default_output_paths, render_command

        for tid, in_map in (
            ("openfold3", {"sequence": Path("/tmp/in.fasta")}),
            ("thermompnn", {"structure": Path("/tmp/in.pdb")}),
        ):
            pl = self.registry.get(tid)
            outs = _default_output_paths(pl, Path("/tmp/out"))
            opt_in = {p["name"] for p in pl.ports["inputs"] if not p["required"]}
            argv = render_command(
                pl.backends["local"]["command"],
                in_map,
                outs,
                pl.default_params(),
                4,
                pl.directory,
                optional_inputs=opt_in,
            )
            self.assertGreater(len(argv), 5)

        # 4. PyPI dependencies render in Pixi manifest & dry_run install never writes an env
        with tempfile.TemporaryDirectory() as tmp_env:
            hw = HostHardware(
                os_name="Linux",
                is_wsl2=False,
                cpu_cores=8,
                ram_gb=32.0,
                free_disk_gb=100.0,
                gpu_name="NVIDIA RTX 4090",
                gpu_vram_gb=24.0,
                env_backend="pixi",
                env_binary="/usr/bin/pixi",
            )
            mgr = EnvManager(env_root=Path(tmp_env) / "envs", hw=hw)
            of3_toml = mgr.render_pixi_toml(self.registry.get("openfold3"))
            self.assertIn("[pypi-dependencies]", of3_toml)
            self.assertIn('"openfold3" = "*"', of3_toml)
            cmd = mgr.install_local_env(self.registry.get("thermompnn"), dry_run=True)
            self.assertIn("--manifest-path", cmd)
            self.assertFalse(mgr.is_env_installed("thermompnn"))

        # 5. End-to-end graph wiring check across all newly added tool types
        preset_a = {
            "schema_version": "1.0",
            "metadata": {"name": "QC + Phylogeny + Structure + Design", "description": "test"},
            "nodes": [
                {"id": "fetch", "tool_id": "rcsb-pdb-fetch", "parameters": {"pdb_id": "1EMA"}},
                {"id": "jh", "tool_id": "jackhmmer"},
                {"id": "lenflt", "tool_id": "seq-length-filter"},
                {"id": "cdhit", "tool_id": "cd-hit"},
                {"id": "musc", "tool_id": "muscle-align"},
                {"id": "iqtree", "tool_id": "iqtree-phylo"},
                {"id": "fpocket", "tool_id": "fpocket-detect"},
                {"id": "of3", "tool_id": "openfold3"},
                {"id": "t_mpnn", "tool_id": "thermompnn"},
                {"id": "p_mpnn", "tool_id": "proteinmpnn"},
            ],
            "edges": [
                {"from_node": "fetch", "from_port": "sequence", "to_node": "jh", "to_port": "query"},
                {"from_node": "jh", "from_port": "hits_fasta", "to_node": "lenflt", "to_port": "sequences"},
                {"from_node": "fetch", "from_port": "sequence", "to_node": "lenflt", "to_port": "reference_sequence"},
                {"from_node": "lenflt", "from_port": "filtered_fasta", "to_node": "cdhit", "to_port": "sequences"},
                {"from_node": "cdhit", "from_port": "clustered_fasta", "to_node": "musc", "to_port": "sequences"},
                {"from_node": "musc", "from_port": "alignment", "to_node": "iqtree", "to_port": "alignment"},
                {"from_node": "fetch", "from_port": "structure", "to_node": "fpocket", "to_port": "structure"},
                {"from_node": "fetch", "from_port": "sequence", "to_node": "of3", "to_port": "sequence"},
                {"from_node": "of3", "from_port": "predicted_pdb", "to_node": "t_mpnn", "to_port": "structure"},
                {"from_node": "of3", "from_port": "predicted_pdb", "to_node": "p_mpnn", "to_port": "structure"},
            ],
        }
        order = validate_graph(preset_a, self.registry)
        self.assertEqual(len(order), 10)

    def test_thermompnn_protects_conserved_shannon_and_dca_positions(self) -> None:
        from localbiolab.compiler import validate_graph

        thermo_mod = _load_module("thermompnn_mod", self.registry.get("thermompnn").directory / "predict.py")
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            shannon_tsv = tp / "shannon_conservation.tsv"
            shannon_tsv.write_text(
                "pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification\n"
                "5\tH\tH\t0.0\t0.15\t0.96\tHighly Conserved\n"
                "12\tA\tG\t0.1\t2.40\t0.44\tVariable\n",
                encoding="utf-8",
            )
            dca_coup_tsv = tp / "dca_top_couplings.tsv"
            dca_coup_tsv.write_text(
                "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\n"
                "1\t10\tD\t40\tK\t30\t0.720000\t0.8500\n"
                "2\t15\tA\t30\tV\t15\t0.220000\t0.3100\n",
                encoding="utf-8",
            )
            dca_hub_tsv = tp / "dca_residue_hubs.tsv"
            dca_hub_tsv.write_text(
                "pos\tref_aa\tgap_fraction\tnormalized_hub_score\n"
                "22\tW\t0.0\t0.65\n"
                "28\tL\t0.0\t0.12\n",
                encoding="utf-8",
            )

            self.assertEqual(thermo_mod.extract_shannon_protected(shannon_tsv, 1.0), {5})
            self.assertEqual(thermo_mod.extract_dca_protected(dca_coup_tsv, 0.50), {10, 40})
            self.assertEqual(thermo_mod.extract_dca_protected(dca_hub_tsv, 0.50), {22})
            self.assertEqual(thermo_mod.parse_manual_positions("42, 65-67"), {42, 65, 66, 67})

            # Position offset (+100) shifts Shannon/DCA alignment positions into PDB numbering, keeping manual exact
            locked, by_src = thermo_mod.collect_protected_positions(
                shannon_tsv=shannon_tsv,
                dca_tsv=dca_coup_tsv,
                shannon_max_bits=1.0,
                dca_min_score=0.50,
                fixed_spec="99-100",
                pos_offset=100,
            )
            self.assertEqual(by_src["shannon"], [105])
            self.assertEqual(by_src["dca"], [110, 140])
            self.assertEqual(by_src["manual"], [99, 100])
            self.assertEqual(locked, {99, 100, 105, 110, 140})

            rows = [
                {"mutation": "H105A", "pos": 105, "wt_aa": "H", "mut_aa": "A", "ddg": -1.4, "effect": "Stabilizing"},
                {"mutation": "D110E", "pos": 110, "wt_aa": "D", "mut_aa": "E", "ddg": -0.9, "effect": "Stabilizing"},
                {"mutation": "L112V", "pos": 112, "wt_aa": "L", "mut_aa": "V", "ddg": -0.8, "effect": "Stabilizing"},
                {"mutation": "K140R", "pos": 140, "wt_aa": "K", "mut_aa": "R", "ddg": -0.6, "effect": "Stabilizing"},
            ]
            retained, excluded = thermo_mod.filter_mutations(rows, locked)
            self.assertEqual(excluded, 3)
            self.assertEqual([r["mutation"] for r in retained], ["L112V"])

            # Verify conserved-aware FASTA generation leaves locked sites intact & mutates unprotected stabilizing site
            single_fa, variants_fa, applied = thermo_mod.build_stabilized_fasta(
                all_rows=rows,
                retained_rows=retained,
                protected_positions=locked,
                chain="A",
                stabilizing_cutoff=-0.5,
                max_mutations=5,
            )
            self.assertEqual([m["mutation"] for m in applied], ["L112V"])
            seq_line = [ln for ln in single_fa.splitlines() if ln and not ln.startswith(">")][0]
            # Ordered positions are [105 (H locked), 110 (D locked), 112 (L->V mutable), 140 (K locked)]
            self.assertEqual(seq_line, "HDVK")
            self.assertIn(">thermompnn_chain_A_WT", variants_fa)
            self.assertIn(">thermompnn_chain_A_L112V", variants_fa)

        # Graph wiring: shannon-entropy + dca-coevolution -> thermompnn -> openfold3 (designed_sequence)
        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Conserved-Protected ThermoMPNN to OpenFold3", "description": "test"},
            "nodes": [
                {"id": "fetch", "tool_id": "rcsb-pdb-fetch", "parameters": {"structure_format": "pdb"}},
                {"id": "msa", "tool_id": "mafft-align"},
                {"id": "shan", "tool_id": "shannon-entropy"},
                {"id": "dca", "tool_id": "dca-coevolution"},
                {"id": "t_mpnn", "tool_id": "thermompnn"},
                {"id": "of3", "tool_id": "openfold3"},
            ],
            "edges": [
                {"from_node": "fetch", "from_port": "sequence", "to_node": "msa", "to_port": "sequences"},
                {"from_node": "msa", "from_port": "alignment", "to_node": "shan", "to_port": "alignment"},
                {"from_node": "msa", "from_port": "alignment", "to_node": "dca", "to_port": "alignment"},
                {"from_node": "fetch", "from_port": "structure", "to_node": "t_mpnn", "to_port": "structure"},
                {"from_node": "shan", "from_port": "conservation_table", "to_node": "t_mpnn", "to_port": "shannon_conservation"},
                {"from_node": "dca", "from_port": "dca_couplings", "to_node": "t_mpnn", "to_port": "dca_table"},
                {"from_node": "t_mpnn", "from_port": "designed_sequence", "to_node": "of3", "to_port": "sequence"},
                {"from_node": "msa", "from_port": "alignment", "to_node": "of3", "to_port": "precomputed_msa"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 6)

    def test_thermompnn_parses_custom_inference_zero_based_csv(self) -> None:
        thermo_mod = _load_module("thermompnn_mod_csv", self.registry.get("thermompnn").directory / "predict.py")
        with tempfile.TemporaryDirectory() as tmp:
            csv_path = Path(tmp) / "ThermoMPNN_inference_test.csv"
            csv_path.write_text(
                ",Model,Dataset,ddG_pred,position,wildtype,mutation,pdb,chain\n"
                "0,ThermoMPNN,test,-1.25,0,M,L,test,A\n"
                "1,ThermoMPNN,test,0.05,0,M,M,test,A\n"
                "2,ThermoMPNN,test,-0.65,4,H,Y,test,A\n",
                encoding="utf-8",
            )
            rows = thermo_mod.parse_thermompnn_csv(csv_path, cutoff=-0.5)
            self.assertEqual(len(rows), 3)
            self.assertEqual(rows[0]["mutation"], "M1L")
            self.assertEqual(rows[0]["pos"], 1)
            self.assertEqual(rows[0]["effect"], "Stabilizing")
            self.assertEqual(rows[1]["effect"], "Wildtype")
            self.assertEqual(rows[2]["mutation"], "H5Y")
            self.assertEqual(rows[2]["pos"], 5)
            self.assertEqual(rows[2]["effect"], "Stabilizing")

    def test_thermompnn_locks_docked_pocket_residues(self) -> None:
        from localbiolab.compiler import validate_graph

        thermo_mod = _load_module("thermompnn_mod_pocket", self.registry.get("thermompnn").directory / "predict.py")
        with tempfile.TemporaryDirectory() as tmp:
            pocket_tsv = Path(tmp) / "pocket_residues.tsv"
            pocket_tsv.write_text(
                "pos\tchain\tresname\tmin_distance_angstrom\tcontact_atoms\tcutoff_angstrom\n"
                "84\tA\tHIS\t2.410\t4\t4.50\n"
                "163\tA\tASP\t4.490\t2\t4.50\n"
                "205\tA\tPHE\t5.200\t1\t6.00\n"
                "5\tB\tGLY\t1.900\t1\t4.50\n",
                encoding="utf-8",
            )
            self.assertEqual(
                thermo_mod.extract_pocket_protected(pocket_tsv, max_distance=4.5, target_chain="A"),
                {84, 163},
            )
            self.assertEqual(
                thermo_mod.extract_pocket_protected(pocket_tsv, max_distance=0.0, target_chain="A"),
                {84, 163, 205},
            )
            locked, by_src = thermo_mod.collect_protected_positions(
                fixed_spec="12",
                pos_offset=100,
                pocket_tsv=pocket_tsv,
                pocket_max_distance=4.5,
                target_chain="A",
            )
            self.assertEqual(by_src["pocket"], [84, 163])
            self.assertEqual(locked, {12, 84, 163})

        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Pocket-Locked ThermoMPNN", "description": "test"},
            "nodes": [
                {"id": "fetch", "tool_id": "rcsb-pdb-fetch", "parameters": {"structure_format": "pdb"}},
                {"id": "prep", "tool_id": "autodock-prep"},
                {"id": "dock", "tool_id": "autodock-gpu"},
                {"id": "t_mpnn", "tool_id": "thermompnn"},
            ],
            "edges": [
                {"from_node": "fetch", "from_port": "structure", "to_node": "prep", "to_port": "receptor_structure"},
                {"from_node": "prep", "from_port": "grid_fld", "to_node": "dock", "to_port": "grid_fld"},
                {"from_node": "prep", "from_port": "ligand_pdbqt", "to_node": "dock", "to_port": "ligand_pdbqt"},
                {"from_node": "prep", "from_port": "receptor_pdbqt", "to_node": "dock", "to_port": "receptor_pdbqt"},
                {"from_node": "fetch", "from_port": "structure", "to_node": "t_mpnn", "to_port": "structure"},
                {"from_node": "dock", "from_port": "pocket_residues", "to_node": "t_mpnn", "to_port": "pocket_residues"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 4)

    def test_seq_stats_bins_formats_and_pipeline_wiring(self) -> None:
        from localbiolab.compiler import merge_node_params, validate_graph
        from localbiolab.runner import _default_output_paths, render_command

        stats_mod = _load_module("seq_stats_mod", self.registry.get("seq-stats").directory / "stats.py")

        fasta_text = ">s1\n" + ("A" * 490) + "\n>s2\n" + ("M" * 460) + "\n>s3\n" + ("V" * 530) + "\n"
        recs = stats_mod.parse_bio_sequences(fasta_text)
        self.assertEqual(len(recs), 3)

        bins = stats_mod.build_length_bins([490, 460, 530], bin_width=40, unit="aa", ref_len=500)
        by_lbl = {r["range_label"]: r for r in bins}
        self.assertEqual(by_lbl["440-480 aa"]["sequence_count"], 1)
        self.assertEqual(by_lbl["480-520 aa"]["sequence_count"], 1)
        self.assertAlmostEqual(by_lbl["480-520 aa"]["share_pct"], 33.33, places=2)
        self.assertIn("33.3% of sequences (1/3) are in 480-520 aa", by_lbl["480-520 aa"]["summary"])
        self.assertIn("contains reference", by_lbl["480-520 aa"]["note"])

        custom = stats_mod.build_length_bins(
            [420, 480, 520, 610],
            custom_ranges="<450, 450-520, >520",
            unit="aa",
        )
        self.assertEqual([(c["range_label"], c["sequence_count"]) for c in custom], [("<450 aa", 1), ("450-520 aa", 2), (">520 aa", 1)])

        sto_text = "# STOCKHOLM 1.0\ns1   M-KTL\ns2   M-KTL\ns3   MGK-L\n//\n"
        sto_recs = stats_mod.parse_bio_sequences(sto_text)
        self.assertEqual(len(sto_recs), 3)
        stat_rows, summary = stats_mod.compute_general_stats(
            sto_recs,
            strip_gaps=True,
            unit_override="auto",
            bin_rows=stats_mod.build_length_bins([4, 4, 4], bin_width=40, unit="aa"),
            ref_record=("s1", "M-KTL"),
        )
        self.assertEqual(summary["total_sequences"], 3)
        self.assertEqual(summary["unique_sequences"], 2)
        self.assertEqual(summary["duplicate_sequences"], 1)
        self.assertTrue(summary["is_uniform_alignment"])
        self.assertGreater(summary["gap_fraction_pct"], 0.0)
        self.assertTrue(any(r["metric"].startswith("Within +/-10% of Reference") for r in stat_rows))

        plugin = self.registry.get("seq-stats")
        params = merge_node_params(plugin, {})
        outs = _default_output_paths(plugin, Path("/tmp/seq_stats_out"), params)
        cmd = render_command(
            plugin.backends["local"]["command"],
            inputs={"sequences": Path("/tmp/hits.fasta")},
            outputs=outs,
            params=params,
            cpu_cores=1,
            tool_dir=plugin.directory,
            optional_inputs={p["name"] for p in plugin.ports["inputs"] if not p["required"]},
        )
        self.assertIn("--reference=", cmd)
        self.assertIn("--custom-ranges=", cmd)

        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Pipeline With Sequence Stats", "description": "test"},
            "nodes": [
                {"id": "uf", "tool_id": "uniprot-fetch"},
                {"id": "jh", "tool_id": "jackhmmer"},
                {"id": "lf", "tool_id": "seq-length-filter"},
                {"id": "cd", "tool_id": "cd-hit"},
                {"id": "aln", "tool_id": "muscle-align"},
                {"id": "trim", "tool_id": "trimal-trim"},
                {"id": "qc_raw", "tool_id": "seq-stats"},
                {"id": "qc_trim", "tool_id": "seq-stats"},
            ],
            "edges": [
                {"from_node": "uf", "from_port": "sequence", "to_node": "jh", "to_port": "query"},
                {"from_node": "jh", "from_port": "hits_fasta", "to_node": "qc_raw", "to_port": "sequences"},
                {"from_node": "uf", "from_port": "sequence", "to_node": "qc_raw", "to_port": "reference_sequence"},
                {"from_node": "jh", "from_port": "hits_fasta", "to_node": "lf", "to_port": "sequences"},
                {"from_node": "lf", "from_port": "filtered_fasta", "to_node": "cd", "to_port": "sequences"},
                {"from_node": "cd", "from_port": "clustered_fasta", "to_node": "aln", "to_port": "sequences"},
                {"from_node": "aln", "from_port": "alignment", "to_node": "trim", "to_port": "alignment"},
                {"from_node": "trim", "from_port": "trimmed_alignment", "to_node": "qc_trim", "to_port": "sequences"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 8)

        # Far-tail outlier (>2000 aa above bulk) should be grouped into a continuous >600 aa overflow bin
        outlier_lens = ([460] * 40) + ([500] * 50) + ([540] * 50) + ([580] * 59) + [2501]
        out_bins = stats_mod.build_length_bins(outlier_lens, bin_width=40, unit="aa", ref_len=520)
        labels = [b["range_label"] for b in out_bins]
        self.assertEqual(labels, ["440-480 aa", "480-520 aa", "520-560 aa", "560-600 aa", ">600 aa"])
        self.assertEqual(out_bins[-1]["sequence_count"], 1)
        self.assertIn("outliers up to 2501 aa", out_bins[-1]["note"])

    def test_local_file_import_autodetect_path_translation_and_wiring(self) -> None:
        mod = _load_module("import_mod", self.registry.get("local-file-import").directory / "import_file.py")

        self.assertEqual(
            mod.translate_path_for_host(r'"C:\Users\Alice\shannon_scores.tsv"', is_windows=False),
            "/mnt/c/Users/Alice/shannon_scores.tsv",
        )
        self.assertEqual(
            mod.translate_path_for_host(
                r"\\wsl.localhost\Ubuntu\home\vekaspersen\Project_1\runs\x\trajectory_bundle.tar.gz",
                is_windows=False,
            ),
            "/home/vekaspersen/Project_1/runs/x/trajectory_bundle.tar.gz",
        )
        self.assertEqual(
            mod.translate_path_for_host(r'"\\wsl$\Ubuntu-22.04\home\alice\seqs.fasta"', is_windows=False),
            "/home/alice/seqs.fasta",
        )
        self.assertEqual(
            mod.translate_path_for_host(r"\\wsl.localhost\Ubuntu", is_windows=False),
            "/",
        )
        self.assertEqual(
            mod.translate_path_for_host("/mnt/d/data/hits.fasta", is_windows=True),
            r"D:\data\hits.fasta",
        )

        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("scores.tsv", b"pos\tscore\n1\t0.42\n"),
            "table_tsv",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("summary.csv", b"pos,score\n1,0.42\n"),
            "table_csv",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("protein.fasta", b">sp1\nMSKGEELFTGVVPIL\n"),
            "protein_fasta",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("gene.fasta", b">cds1\nATGGCCCTGTGGATGCGC\n"),
            "dna_fasta",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes(
                "aligned.fasta", b">s1\nMK-LVV\n>s2\nMKALVV\n>s3\nMKAL-V\n"
            ),
            "msa_fasta",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("homologs.sto", b"# STOCKHOLM 1.0\ns1 ACDE\n//\n"),
            "stockholm",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("receptor.pdb", b"ATOM      1  CA  ALA A   1\n"),
            "structure_pdb",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes("ligand.mol2", b"@<TRIPOS>MOLECULE\n"),
            "ligand_mol2",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes(
                "lig.pdbqt", b"ROOT\nATOM      1  C   LIG     1\nENDROOT\n"
            ),
            "ligand_pdbqt",
        )
        self.assertEqual(
            mod.detect_bio_file_type_from_bytes(
                "rec.pdbqt", b"ATOM      1  CA  ALA A   1\nTER\n"
            ),
            "structure_pdbqt",
        )

        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            src_tsv = tp / "conservation.tsv"
            src_tsv.write_text("position\tshannon_bits\n12\t0.12\n", encoding="utf-8")
            staged = tp / "out.tsv"
            summary_p = tp / "summary.json"
            summary = mod.run_import(
                raw_path=f'"{src_tsv}"',
                selected_file_type="protein_fasta",
                auto_detect=True,
                out_path=staged,
                summary_out=summary_p,
            )
            self.assertEqual(summary["detected_file_type"], "table_tsv")
            self.assertEqual(summary["effective_file_type"], "table_tsv")
            self.assertEqual(summary["port_type"], "table.tsv")
            self.assertEqual(summary["record_count"], 1)
            self.assertEqual(staged.read_text(encoding="utf-8"), "position\tshannon_bits\n12\t0.12\n")

        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Resume From Imported Data", "description": "test"},
            "nodes": [
                {
                    "id": "imp_tsv",
                    "tool_id": "local-file-import",
                    "parameters": {"file_type": "table_tsv"},
                },
                {
                    "id": "imp_pdb",
                    "tool_id": "local-file-import",
                    "parameters": {"file_type": "structure_pdb"},
                },
                {
                    "id": "imp_fasta",
                    "tool_id": "local-file-import",
                    "parameters": {"file_type": "protein_fasta"},
                },
                {
                    "id": "imp_msa",
                    "tool_id": "local-file-import",
                    "parameters": {"file_type": "msa_fasta"},
                },
                {"id": "th", "tool_id": "thermompnn"},
                {"id": "cd", "tool_id": "cd-hit"},
                {"id": "tr", "tool_id": "trimal-trim"},
            ],
            "edges": [
                {"from_node": "imp_pdb", "from_port": "imported_file", "to_node": "th", "to_port": "structure"},
                {"from_node": "imp_tsv", "from_port": "imported_file", "to_node": "th", "to_port": "shannon_conservation"},
                {"from_node": "imp_fasta", "from_port": "imported_file", "to_node": "cd", "to_port": "sequences"},
                {"from_node": "imp_msa", "from_port": "imported_file", "to_node": "tr", "to_port": "alignment"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 7)

    def test_cd_hit_accepts_alignments_and_exports_aligned_representatives(self) -> None:
        cluster_mod = _load_module("cdhit_mod", self.registry.get("cd-hit").directory / "cluster.py")

        aligned_fa = ">seqA desc A\nMK--TLLV-AAK\n>seqB desc B\nMK--TLLV-AAK\n>seqC desc C\nMR--SIIW-AAK\n"
        recs, is_aln = cluster_mod.parse_sequences_or_alignment(aligned_fa)
        self.assertTrue(is_aln)
        self.assertEqual(len(recs), 3)
        self.assertEqual(recs[0][0], "seqA")
        self.assertEqual(recs[0][2], "MK--TLLV-AAK")

        sto_text = "# STOCKHOLM 1.0\n# GF AU jackhmmer\ns1/1-10   MKT-LLVAAK\ns2/1-10   MKT-LLVAAK\n//\n"
        sto_recs, sto_aln = cluster_mod.parse_sequences_or_alignment(sto_text)
        self.assertTrue(sto_aln)
        self.assertEqual(len(sto_recs), 2)
        self.assertEqual(sto_recs[1][2], "MKT-LLVAAK")

        unaligned_fa = ">p1\nMKTLLVAAK\n>p2\nMRSIIWAAKGY\n"
        u_recs, u_aln = cluster_mod.parse_sequences_or_alignment(unaligned_fa)
        self.assertFalse(u_aln)
        self.assertEqual(len(u_recs), 2)

        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "CD-HIT Alignment Pipeline", "description": "test"},
            "nodes": [
                {"id": "uf", "tool_id": "uniprot-fetch"},
                {"id": "jh", "tool_id": "jackhmmer"},
                {"id": "cd_sto", "tool_id": "cd-hit"},
                {"id": "aln", "tool_id": "mafft-align"},
                {"id": "cd_msa", "tool_id": "cd-hit"},
                {"id": "trim", "tool_id": "trimal-trim"},
            ],
            "edges": [
                {"from_node": "uf", "from_port": "sequence", "to_node": "jh", "to_port": "query"},
                {"from_node": "jh", "from_port": "alignment", "to_node": "cd_sto", "to_port": "sequences"},
                {"from_node": "cd_sto", "from_port": "clustered_fasta", "to_node": "aln", "to_port": "sequences"},
                {"from_node": "aln", "from_port": "alignment", "to_node": "cd_msa", "to_port": "sequences"},
                {"from_node": "cd_msa", "from_port": "clustered_alignment", "to_node": "trim", "to_port": "alignment"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 6)

    def test_fpocket_coordinates_feed_autodock_prep(self) -> None:
        prep = _load_module("prep_fpocket_mod", self.registry.get("autodock-prep").directory / "prepare.py")
        with tempfile.TemporaryDirectory() as tmp:
            tsv_path = Path(tmp) / "fpocket_pockets.tsv"
            tsv_path.write_text(
                "pocket_rank\tscore\tdruggability_score\tvolume_a3\tnb_alpha_spheres\t"
                "hydrophobicity_score\tpolarity_score\tcenter_x\tcenter_y\tcenter_z\t"
                "size_x\tsize_y\tsize_z\n"
                "1\t0.9200\t0.8100\t540.00\t48\t32.5000\t5.00\t12.345\t-4.500\t27.125\t18.00\t22.50\t14.00\n"
                "2\t0.4100\t0.1900\t210.00\t22\t18.0000\t3.00\t-8.000\t15.250\t3.500\t12.00\t12.00\t12.00\n",
                encoding="utf-8",
            )
            center, size = prep.load_fpocket_box(tsv_path, pocket_rank=1)
            self.assertEqual(center, (12.345, -4.5, 27.125))
            self.assertEqual(size, (18.0, 22.5, 14.0))

            c2, _ = prep.load_fpocket_box(tsv_path, pocket_rank=2)
            self.assertEqual(c2, (-8.0, 15.25, 3.5))

            box_center, (nx, ny, nz), spacing = prep.compute_grid_box(
                [],
                [],
                "fpocket",
                20.0,
                padding=8.0,
                pocket_center=center,
                pocket_size=size,
                auto_fit_pocket=True,
            )
            self.assertEqual(box_center, (12.345, -4.5, 27.125))
            self.assertGreater(ny, nx)
            self.assertGreaterEqual(ny * spacing, 22.5 + 8.0)

            with self.assertRaises(RuntimeError):
                prep.compute_grid_box([], [], "fpocket", 24.0, pocket_center=None)

        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "fpocket to AutoDock-GPU", "description": "test"},
            "nodes": [
                {"id": "pdb", "tool_id": "rcsb-pdb-fetch"},
                {"id": "fp", "tool_id": "fpocket-detect"},
                {"id": "prep", "tool_id": "autodock-prep", "parameters": {"box_mode": "fpocket", "pocket_rank": 1}},
                {"id": "dock", "tool_id": "autodock-gpu"},
            ],
            "edges": [
                {"from_node": "pdb", "from_port": "structure", "to_node": "fp", "to_port": "structure"},
                {"from_node": "pdb", "from_port": "structure", "to_node": "prep", "to_port": "receptor_structure"},
                {"from_node": "fp", "from_port": "pockets_table", "to_node": "prep", "to_port": "pockets_table"},
                {"from_node": "prep", "from_port": "grid_fld", "to_node": "dock", "to_port": "grid_fld"},
                {"from_node": "prep", "from_port": "ligand_pdbqt", "to_node": "dock", "to_port": "ligand_pdbqt"},
                {"from_node": "prep", "from_port": "receptor_pdbqt", "to_node": "dock", "to_port": "receptor_pdbqt"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, self.registry)), 4)


if __name__ == "__main__":
    unittest.main()
