"""Targeted tests for LigandMPNN and RFdiffusion All-Atom pocket design tools."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.registry import ToolRegistry

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESETS_DIR = ROOT / "presets"


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class PocketDesignToolsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_tools_discovered_and_preset_compiles(self) -> None:
        lig = self.registry.get("ligandmpnn")
        rfd = self.registry.get("rfdiffusion-aa")
        self.assertEqual(lig.category, "protein-design")
        self.assertEqual(rfd.category, "protein-design")

        preset_path = PRESETS_DIR / "flagship-3-denovo-enzyme-design.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 8)
        self.assertLess(order.index("fetch_ligand_complex"), order.index("generate_pocket"))
        self.assertLess(order.index("generate_pocket"), order.index("design_pocket_seqs"))
        self.assertLess(order.index("design_pocket_seqs"), order.index("cofold_complex"))
        self.assertLess(order.index("design_pocket_seqs"), order.index("predict_kinetics"))
        self.assertLess(order.index("cofold_complex"), order.index("check_active_site_qc"))
        self.assertLess(order.index("cofold_complex"), order.index("rank_self_consistency"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")

    def test_pocket_residue_detection_and_locked_exclusion(self) -> None:
        lig_mod = _load_mod("lig_mod", self.registry.get("ligandmpnn").directory / "design_pocket.py")
        pdb_text = (
            "ATOM      1  CA  ALA A  45       0.000   0.000   0.000  1.00  0.00           C\n"
            "ATOM      2  CA  SER A  48       4.500   0.000   0.000  1.00  0.00           C\n"
            "ATOM      3  CA  LEU A 120      20.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM    4  C1  FMD A 201       2.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM    5  O1  FMD A 201       3.200   0.000   0.000  1.00  0.00           O\n"
            "HETATM    6  O   HOH A 301       1.000   1.000   1.000  1.00  0.00           O\n"
            "END\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "enzyme_fmd.pdb"
            p.write_text(pdb_text, encoding="utf-8")
            pocket, ligs = lig_mod._detect_pocket_residues(p, radius_a=6.0)
            self.assertEqual(pocket, ["A45", "A48"])
            self.assertEqual(ligs, ["FMD"])

            rfd_mod = _load_mod("rfd_mod", self.registry.get("rfdiffusion-aa").directory / "run_rfdiffusion_aa.py")
            self.assertEqual(rfd_mod._detect_ligand_resname(p), "FMD")
            self.assertEqual(rfd_mod._format_contigs_override("40-60,A45-47,40-60"), "['40-60,A45-47,40-60']")

    def test_hardware_adaptive_pixi_toml_for_pocket_design_tools(self) -> None:
        rfd = self.registry.get("rfdiffusion-aa")
        with tempfile.TemporaryDirectory() as tmp:
            nv_hw = HostHardware("Linux", True, 16, 32.0, 100.0, "NVIDIA RTX 4070", 12.0, "pixi", "/bin/pixi")
            em_nv = EnvManager(env_root=Path(tmp) / "nv", state_path=Path(tmp) / "s1.json", hw=nv_hw)
            toml_nv = em_nv.render_pixi_toml(rfd)
            self.assertIn('name = "cuda-linux-64"', toml_nv)
            self.assertIn('"cuda-version" = ">=12.0,<13"', toml_nv)

            cpu_hw = HostHardware("Linux", False, 16, 32.0, 100.0, None, 0.0, "pixi", "/bin/pixi")
            em_cpu = EnvManager(env_root=Path(tmp) / "cpu", state_path=Path(tmp) / "s2.json", hw=cpu_hw)
            toml_cpu = em_cpu.render_pixi_toml(rfd)
            self.assertIn('platforms = ["linux-64"]', toml_cpu)
            self.assertNotIn("cuda-version", toml_cpu)

    def test_rfantibody_discovered_helpers_and_preset_compile(self) -> None:
        rfab = self.registry.get("rfantibody")
        self.assertEqual(rfab.category, "protein-design")

        rfab_mod = _load_mod("rfab_mod", rfab.directory / "design_antibody.py")
        self.assertEqual(rfab_mod._format_hotspots("T146, T170 T177"), "[T146,T170,T177]")
        self.assertEqual(rfab_mod._format_hotspots(""), "")
        self.assertEqual(rfab_mod._format_design_loops("H1:7,H2:6,H3:5-13"), "[H1:7,H2:6,H3:5-13]")

        preset_path = PRESETS_DIR / "flagship-4-denovo-nanobody-design.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 9)
        self.assertLess(order.index("fetch_framework"), order.index("prep_hlt"))
        self.assertLess(order.index("prep_hlt"), order.index("design_nanobody"))
        self.assertLess(order.index("fetch_antigen"), order.index("clean_antigen"))
        self.assertLess(order.index("clean_antigen"), order.index("design_nanobody"))
        self.assertLess(order.index("design_nanobody"), order.index("design_cdr_seqs"))
        self.assertLess(order.index("design_cdr_seqs"), order.index("annotate_cdrs"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")

    def test_rfdiffusion3_discovery_helpers_and_pixi_toml(self) -> None:
        rfd3 = self.registry.get("rfdiffusion3")
        self.assertEqual(rfd3.category, "protein-design")

        rfd3_mod = _load_mod("rfd3_mod", rfd3.directory / "run_rfdiffusion3.py")
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            pdb = tpath / "complex.pdb"
            pdb.write_text(
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
                "HETATM    2  C1  OQO A 201       2.000   0.000   0.000  1.00  0.00           C\n"
                "HETATM    3  O   HOH A 301       1.000   1.000   1.000  1.00  0.00           O\n"
                "END\n",
                encoding="utf-8",
            )
            self.assertEqual(rfd3_mod._detect_ligand_resname(pdb), "OQO")
            spec = rfd3_mod._build_rfd3_spec("40-60,A45-47,40-60", pdb, "oqo")
            self.assertEqual(
                spec["design_spec"],
                {
                    "contig": "40-60,A45-47,40-60",
                    "input": str(pdb),
                    "ligand": "OQO",
                },
            )
            uncond = rfd3_mod._build_rfd3_spec("120-120", None, "auto")
            self.assertEqual(uncond["design_spec"], {"contig": "120-120"})

            nv_hw = HostHardware("Linux", True, 16, 32.0, 100.0, "NVIDIA RTX PRO 2000 Blackwell", 8.0, "pixi", "/bin/pixi")
            em_nv = EnvManager(env_root=tpath / "nv", state_path=tpath / "s.json", hw=nv_hw)
            toml_nv = em_nv.render_pixi_toml(rfd3)
            self.assertIn('name = "cuda-linux-64"', toml_nv)
            self.assertIn('"cuda-version" = ">=12.0,<13"', toml_nv)

            # Standalone ligand_file (ligand.sdf -> ligand.any) wiring & PDB conversion without input_structure
            from localbiolab.types import is_compatible

            smiles = self.registry.get("smiles-ligand")
            rfdaa = self.registry.get("rfdiffusion-aa")
            lig_out_type = next(p["type"] for p in smiles.ports["outputs"] if p["name"] == "ligand_sdf")
            rfd3_lig_in = next(p for p in rfd3.ports["inputs"] if p["name"] == "ligand_file")
            rfdaa_lig_in = next(p for p in rfdaa.ports["inputs"] if p["name"] == "ligand_file")
            self.assertTrue(is_compatible(lig_out_type, rfd3_lig_in["type"], "single", "single")[0])
            self.assertTrue(is_compatible(lig_out_type, rfdaa_lig_in["type"], "single", "single")[0])
            self.assertFalse(rfd3_lig_in["required"])
            self.assertFalse(rfdaa_lig_in["required"])

            lig_only_preset = {
                "schema_version": "1.0",
                "metadata": {"name": "Ligand-Only Pocket", "description": "No protein structure"},
                "nodes": [
                    {"id": "lig", "tool_id": "smiles-ligand", "mode": "local"},
                    {"id": "rfd3", "tool_id": "rfdiffusion3", "mode": "local"},
                ],
                "edges": [
                    {"from_node": "lig", "from_port": "ligand_sdf", "to_node": "rfd3", "to_port": "ligand_file"},
                ],
            }
            order = validate_graph(lig_only_preset, self.registry)
            self.assertEqual(order, ["lig", "rfd3"])

            lig_pdb_in = tpath / "raw_lig.pdb"
            lig_pdb_in.write_text(
                "ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00           C\n"
                "ATOM      2  O1  UNL     1       2.200   2.000   3.000  1.00  0.00           O\n"
                "HETATM    3  H1  UNL     1       0.500   2.000   3.000  1.00  0.00           H\n",
                encoding="utf-8",
            )
            conv_pdb, conv_resn = rfd3_mod._ligand_file_to_pdb(lig_pdb_in, tpath / "conv.pdb", resname="auto")
            conv_txt = conv_pdb.read_text(encoding="utf-8")
            self.assertEqual(conv_resn, "UNL")
            self.assertEqual(conv_txt.count("HETATM"), 2)
            self.assertIn(" UNL L   1", conv_txt)

    def test_rfdiffusion4_discovery_helpers_and_ligand_wiring(self) -> None:
        rfd4 = self.registry.get("rfdiffusion4")
        self.assertEqual(rfd4.category, "protein-design")

        rfd4_mod = _load_mod("rfd4_mod", rfd4.directory / "run_rfdiffusion4.py")
        from localbiolab.types import is_compatible

        smiles = self.registry.get("smiles-ligand")
        lig_out_type = next(p["type"] for p in smiles.ports["outputs"] if p["name"] == "ligand_sdf")
        rfd4_lig_in = next(p for p in rfd4.ports["inputs"] if p["name"] == "ligand_file")
        self.assertTrue(is_compatible(lig_out_type, rfd4_lig_in["type"], "single", "single")[0])
        self.assertFalse(rfd4_lig_in["required"])

        lig_only_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "RFD4 Ligand Co-Design", "description": "No protein input"},
            "nodes": [
                {"id": "lig", "tool_id": "smiles-ligand", "mode": "local"},
                {"id": "rfd4", "tool_id": "rfdiffusion4", "mode": "local"},
            ],
            "edges": [
                {"from_node": "lig", "from_port": "ligand_sdf", "to_node": "rfd4", "to_port": "ligand_file"},
            ],
        }
        self.assertEqual(validate_graph(lig_only_preset, self.registry), ["lig", "rfd4"])

        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            lig_pdb_in = tpath / "raw_lig.pdb"
            lig_pdb_in.write_text(
                "ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00           C\n"
                "HETATM    2  O1  UNL     1       2.200   2.000   3.000  1.00  0.00           O\n",
                encoding="utf-8",
            )
            conv_pdb, conv_resn = rfd4_mod._ligand_file_to_pdb(lig_pdb_in, tpath / "conv.pdb", resname="auto")
            self.assertEqual(conv_resn, "UNL")
            lig_info = rfd4_mod._detect_ligand_info(conv_pdb, "auto")
            self.assertEqual(lig_info, ("L", 1, "UNL"))
            yaml_spec = rfd4_mod._build_rfd4_yaml("120-120", conv_pdb, lig_info, "auto")["design_spec"]
            self.assertEqual(yaml_spec["contig"], "120-120, /0, L1")
            self.assertIn("C_HOT", yaml_spec["conditions"])

            nv_hw = HostHardware("Linux", True, 16, 32.0, 100.0, "NVIDIA RTX PRO 2000 Blackwell", 8.0, "pixi", "/bin/pixi")
            em_nv = EnvManager(env_root=tpath / "nv", state_path=tpath / "s.json", hw=nv_hw)
            toml_nv = em_nv.render_pixi_toml(rfd4)
            self.assertIn('name = "cuda-linux-64"', toml_nv)
            self.assertIn('"cuda-version" = ">=12.0,<13"', toml_nv)


if __name__ == "__main__":
    unittest.main()
