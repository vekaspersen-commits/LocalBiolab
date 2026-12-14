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

        preset_path = PRESETS_DIR / "fullstack-denovo-protein-antibody-design.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 12)
        self.assertLess(order.index("fetch_ligand_complex"), order.index("generate_pocket"))
        self.assertLess(order.index("generate_pocket"), order.index("design_pocket_seqs"))
        self.assertLess(order.index("design_pocket_seqs"), order.index("cofold_boltz"))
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

        preset_path = PRESETS_DIR / "fullstack-denovo-protein-antibody-design.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertLess(order.index("fetch_antigen"), order.index("clean_antigen"))
        self.assertLess(order.index("clean_antigen"), order.index("design_nanobody"))
        self.assertLess(order.index("design_nanobody"), order.index("design_cdr_seqs"))
        self.assertLess(order.index("design_cdr_seqs"), order.index("annotate_cdrs"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")


if __name__ == "__main__":
    unittest.main()
