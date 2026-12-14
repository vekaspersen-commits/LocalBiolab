"""Tests for the GROMACS MD tool suite, hardware-adaptive CUDA/CPU env rendering, and preset."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.mol_viewer import _extract_pose_labels, prepare_structure_payload, render_structure_viewer_html
from localbiolab.registry import ToolRegistry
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


class GromacsSuiteTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_four_gromacs_tools_discovered_and_valid(self) -> None:
        for tid in (
            "gromacs-ligand-prep",
            "gromacs-system-prep",
            "gromacs-md",
            "gromacs-stability",
        ):
            plugin = self.registry.get(tid)
            self.assertEqual(plugin.category, "structure")

    def test_hardware_adaptive_pixi_toml_cuda_vs_non_cuda(self) -> None:
        gmx_md = self.registry.get("gromacs-md")
        with tempfile.TemporaryDirectory() as tmp:
            nvidia_hw = HostHardware(
                "Linux", True, 16, 32.0, 100.0, "NVIDIA RTX 4070", 12.0, "pixi", "/bin/pixi"
            )
            em_nv = EnvManager(env_root=Path(tmp) / "e1", state_path=Path(tmp) / "s1.json", hw=nvidia_hw)
            toml_nv = em_nv.render_pixi_toml(gmx_md)
            self.assertIn('name = "cuda-linux-64"', toml_nv)
            self.assertIn('cuda = "12.0"', toml_nv)
            self.assertIn('build = "nompi_cuda*"', toml_nv)
            self.assertIn('"cuda-version" = ">=12.0,<13"', toml_nv)

            amd_or_cpu_hw = HostHardware(
                "Linux", False, 16, 32.0, 100.0, None, 0.0, "pixi", "/bin/pixi"
            )
            em_cpu = EnvManager(env_root=Path(tmp) / "e2", state_path=Path(tmp) / "s2.json", hw=amd_or_cpu_hw)
            toml_cpu = em_cpu.render_pixi_toml(gmx_md)
            self.assertIn('platforms = ["linux-64"]', toml_cpu)
            self.assertNotIn("cuda-linux-64", toml_cpu)
            self.assertNotIn("nompi_cuda", toml_cpu)
            self.assertNotIn("cuda-version", toml_cpu)
            self.assertIn('"gromacs" = ">=2026.0"', toml_cpu)

    def test_hardware_adaptive_micromamba_dry_run_command(self) -> None:
        gmx_md = self.registry.get("gromacs-md")
        with tempfile.TemporaryDirectory() as tmp:
            nvidia_hw = HostHardware(
                "Linux", False, 8, 16.0, 50.0, "NVIDIA A10", 24.0, "micromamba", "/bin/micromamba"
            )
            em_nv = EnvManager(env_root=Path(tmp) / "e1", state_path=Path(tmp) / "s1.json", hw=nvidia_hw)
            cmd_nv = em_nv.install_local_env(gmx_md, dry_run=True)
            self.assertIn("gromacs[version='>=2026.0',build='nompi_cuda*']", cmd_nv)

            cpu_hw = HostHardware(
                "Linux", False, 8, 16.0, 50.0, None, 0.0, "micromamba", "/bin/micromamba"
            )
            em_cpu = EnvManager(env_root=Path(tmp) / "e2", state_path=Path(tmp) / "s2.json", hw=cpu_hw)
            cmd_cpu = em_cpu.install_local_env(gmx_md, dry_run=True)
            self.assertIn("gromacs>=2026.0", cmd_cpu)
            self.assertFalse(any("nompi_cuda" in tok for tok in cmd_cpu))

    def test_md_port_types_compatibility(self) -> None:
        self.assertTrue(is_compatible("md.ligand_bundle", "md.ligand_bundle", "single", "single")[0])
        self.assertTrue(is_compatible("md.system_bundle", "md.system_bundle", "single", "single")[0])
        self.assertTrue(is_compatible("md.trajectory_bundle", "md.trajectory_bundle", "single", "single")[0])
        self.assertFalse(is_compatible("md.ligand_bundle", "md.system_bundle", "single", "single")[0])

    def test_gromacs_preset_validates_and_compiles(self) -> None:
        preset_path = PRESETS_DIR / "fullstack-drug-discovery-docking-gromacs-md.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 15)
        self.assertLess(order.index("detect_p2rank"), order.index("prep_docking"))
        self.assertLess(order.index("dock_gpu"), order.index("prep_md_ligand"))
        self.assertLess(order.index("prep_md_ligand"), order.index("prep_md_system"))
        self.assertLess(order.index("prep_md_system"), order.index("run_md"))
        self.assertLess(order.index("run_md"), order.index("analyze_stability"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")

    def test_apo_enzyme_gromacs_pipeline_validates_without_ligand(self) -> None:
        apo_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Apo Enzyme MD", "description": "Enzyme MD without ligand"},
            "nodes": [
                {"id": "fetch", "tool_id": "rcsb-pdb-fetch", "mode": "online", "parameters": {"pdb_id": "1UBQ", "structure_format": "cif"}},
                {"id": "repair", "tool_id": "pdbfixer-prep", "mode": "local", "parameters": {}},
                {"id": "prep_sys", "tool_id": "gromacs-system-prep", "mode": "local", "parameters": {}},
                {"id": "run_md", "tool_id": "gromacs-md", "mode": "local", "parameters": {}},
                {"id": "analyze", "tool_id": "gromacs-stability", "mode": "local", "parameters": {}},
            ],
            "edges": [
                {"from_node": "fetch", "from_port": "structure", "to_node": "repair", "to_port": "structure"},
                {"from_node": "repair", "from_port": "fixed_pdb", "to_node": "prep_sys", "to_port": "enzyme"},
                {"from_node": "prep_sys", "from_port": "system_bundle", "to_node": "run_md", "to_port": "system_bundle"},
                {"from_node": "run_md", "from_port": "trajectory_bundle", "to_node": "analyze", "to_port": "trajectory_bundle"},
            ],
        }
        order = validate_graph(apo_preset, self.registry)
        self.assertEqual(order, ["fetch", "repair", "prep_sys", "run_md", "analyze"])
        src = compile_script(apo_preset, self.registry)
        compile(src, "apo_gromacs.py", "exec")

    def test_split_acpype_itp_and_patch_topol(self) -> None:
        prep_lig = _load_module("prep_lig", self.registry.get("gromacs-ligand-prep").directory / "prep_ligand.py")
        prep_sys = _load_module("prep_sys", self.registry.get("gromacs-system-prep").directory / "prep_system.py")

        sample_itp = (
            "; header\n"
            "[ atomtypes ]\n"
            "c3  c3  0.0  0.0  A  3.39e-01  4.57e-01\n\n"
            "[ moleculetype ]\n"
            "MOL 3\n\n"
            "[ atoms ]\n"
            "1 c3 1 MOL C1 1 0.1 12.01\n"
        )
        atomtypes, mol = prep_lig._split_acpype_itp(sample_itp, "LIG")
        self.assertIn("[ atomtypes ]", atomtypes)
        self.assertNotIn("[ atomtypes ]", mol)
        self.assertIn("LIG", mol)
        self.assertNotIn("MOL", mol)

        with tempfile.TemporaryDirectory() as tmp:
            topol = Path(tmp) / "topol.top"
            topol.write_text(
                '; Forcefield\n#include "amber99sb-ildn.ff/forcefield.itp"\n'
                '; Include water topology\n#include "amber99sb-ildn.ff/tip3p.itp"\n'
                "[ molecules ]\nProtein_chain_A     1\n",
                encoding="utf-8",
            )
            prep_sys._patch_topol_for_ligand(topol, "LIG", has_atomtypes=True)
            patched = topol.read_text(encoding="utf-8")
            self.assertLess(patched.index("forcefield.itp"), patched.index("ligand_atomtypes.itp"))
            self.assertLess(patched.index("ligand_atomtypes.itp"), patched.index("ligand.itp"))
            self.assertLess(patched.index("ligand.itp"), patched.index("tip3p.itp"))
            self.assertIn("LIG              1", patched)

    def test_mol_viewer_extracts_md_frame_timestamps_and_renders_playback_controls(self) -> None:
        gmx_movie = (
            "TITLE     Protein in water t=   0.00000\n"
            "MODEL        1\n"
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
            "ENDMDL\n"
            "TITLE     Protein in water t= 500.00000\n"
            "MODEL        2\n"
            "ATOM      1  CA  ALA A   1       1.100   2.000   3.000  1.00  0.00           C\n"
            "ENDMDL\n"
            "TITLE     Protein in water t=1000.00000\n"
            "MODEL        3\n"
            "ATOM      1  CA  ALA A   1       1.200   2.000   3.000  1.00  0.00           C\n"
            "ENDMDL\n"
        )
        labels = _extract_pose_labels(gmx_movie, "pdb")
        self.assertEqual(
            labels,
            ["Frame 1 (0.00 ns)", "Frame 2 (0.50 ns)", "Frame 3 (1.00 ns)"],
        )

        docking_pdb = (
            "MODEL        1\n"
            "REMARK VINA RESULT:   -8.4      0.000      0.000\n"
            "ATOM      1  C   LIG A   1       1.000   2.000   3.000  1.00  0.00           C\n"
            "ENDMDL\n"
            "MODEL        2\n"
            "REMARK VINA RESULT:   -7.9      0.000      0.000\n"
            "ATOM      1  C   LIG A   1       1.500   2.000   3.000  1.00  0.00           C\n"
            "ENDMDL\n"
        )
        self.assertEqual(
            _extract_pose_labels(docking_pdb, "pdb"),
            ["Pose 1 (-8.4 kcal/mol)", "Pose 2 (-7.9 kcal/mol)"],
        )

        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "trajectory_movie.pdb"
            p.write_text(gmx_movie, encoding="utf-8")
            payload = prepare_structure_payload(p)
            self.assertEqual(payload["pose_labels"], labels)
            html_doc = render_structure_viewer_html(
                run_id="run1",
                rel_path="run_md/trajectory_movie.pdb",
                filename="trajectory_movie.pdb",
                fmt="pdb",
                pose_labels=payload["pose_labels"],
                has_polymer=payload["has_polymer"],
                has_ligand=payload["has_ligand"],
                theme="dark",
            )
            self.assertIn('id="playPauseBtn"', html_doc)
            self.assertIn('id="frameSlider"', html_doc)
            self.assertIn('id="speedSelect"', html_doc)


if __name__ == "__main__":
    unittest.main()
