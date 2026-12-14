"""Tests for preset validation, script compilation, hardware checks, env manager, and runner."""

from __future__ import annotations

import copy
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from localbiolab.compiler import GraphValidationError, compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware, check_requirements, clamp_cpu_cores, detect_hardware
from localbiolab.registry import ToolRegistry
from localbiolab.runner import render_command, run_preset

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESET_PATH = ROOT / "presets" / "quickstart-structure-repair-qc.localbiolab.yaml"


class CompilerAndRunnerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])
        self.preset = load_preset(PRESET_PATH)

    def test_validates_and_compiles_starter_preset(self) -> None:
        order = validate_graph(self.preset, self.registry)
        self.assertEqual(len(order), 11)
        self.assertLess(order.index("fetch_pdb_ubq"), order.index("repair_pdb"))
        self.assertLess(order.index("repair_pdb"), order.index("relax_structure"))
        self.assertLess(order.index("relax_structure"), order.index("assign_dssp"))
        self.assertLess(order.index("relax_structure"), order.index("compute_sasa"))
        self.assertLess(order.index("relax_structure"), order.index("check_ramachandran"))
        with tempfile.TemporaryDirectory() as tmp:
            out_py = Path(tmp) / "pipeline.py"
            source = compile_script(self.preset, self.registry, output_path=out_py)
            self.assertTrue(out_py.is_file())
            compile(source, str(out_py), "exec")
            self.assertIn("Quick Start: AlphaFold vs Experimental Structure Repair, Relax & Homology QC", source)

    def test_rejects_cycle_and_incompatible_edge(self) -> None:
        cyclic = copy.deepcopy(self.preset)
        cyclic["edges"].append(
            {
                "from_node": "relax_structure",
                "from_port": "relaxed_pdb",
                "to_node": "repair_pdb",
                "to_port": "structure",
            }
        )
        with self.assertRaises(GraphValidationError):
            validate_graph(cyclic, self.registry)

        bad_edge = copy.deepcopy(self.preset)
        bad_edge["edges"][0]["from_port"] = "sequence"
        with self.assertRaises(GraphValidationError):
            validate_graph(bad_edge, self.registry)

    def test_hardware_clamping_and_preflight_warnings(self) -> None:
        hw = detect_hardware()
        self.assertGreaterEqual(hw.cpu_cores, 1)

        fake_hw = HostHardware("Linux", True, 8, 8.0, 50.0, None, 0.0, "micromamba", "/bin/mm")
        jackhmmer = self.registry.get("jackhmmer")
        local_reqs = jackhmmer.backends["local"]["requirements"]
        self.assertEqual(clamp_cpu_cores(32, local_reqs, fake_hw), 8)
        self.assertEqual(clamp_cpu_cores(0, local_reqs, fake_hw), 1)
        warnings = check_requirements(local_reqs, fake_hw, mode="local")
        self.assertTrue(any("Insufficient disk space" in w for w in warnings))
        self.assertEqual(check_requirements(jackhmmer.backends["online"]["requirements"], fake_hw, "online"), [])

    def test_env_manager_pixi_toml_micromamba_and_mode_persistence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hw_pixi = HostHardware("Linux", False, 8, 16.0, 100.0, None, 0.0, "pixi", "/usr/bin/pixi")
            em_pixi = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw_pixi)

            jackhmmer = self.registry.get("jackhmmer")
            self.assertEqual(em_pixi.get_tool_mode(jackhmmer), "online")
            em_pixi.set_tool_mode("jackhmmer", "local")
            self.assertEqual(em_pixi.get_tool_mode(jackhmmer), "local")

            mafft = self.registry.get("mafft-align")
            install_cmd = em_pixi.install_local_env(mafft, dry_run=True)
            self.assertEqual(install_cmd[:3], ["/usr/bin/pixi", "install", "--manifest-path"])
            toml_text = (tmp_path / "envs" / "mafft-align" / "pixi.toml").read_text(encoding="utf-8")
            self.assertIn('"mafft" = "7.525.*"', toml_text)

            hw_mm = HostHardware("Linux", True, 8, 16.0, 100.0, None, 0.0, "micromamba", "/usr/bin/micromamba")
            em_mm = EnvManager(env_root=tmp_path / "mm_envs", state_path=tmp_path / "mm_state.json", hw=hw_mm)
            mm_cmd = em_mm.install_local_env(mafft, dry_run=True)
            self.assertEqual(mm_cmd[:4], ["/usr/bin/micromamba", "create", "-y", "-p"])
            run_cmd = em_mm.build_run_command(mafft, ["mafft", "--version"])
            self.assertEqual(run_cmd[:3], ["/usr/bin/micromamba", "run", "-p"])

    def test_render_command_and_runner_dry_run(self) -> None:
        mafft = self.registry.get("mafft-align")
        argv = render_command(
            mafft.backends["local"]["command"],
            inputs={"sequences": Path("/tmp/in.fa")},
            outputs={"alignment": Path("/tmp/out.fa")},
            params={**mafft.default_params(), "strategy": "--auto"},
            cpu_cores=4,
            tool_dir=mafft.directory,
        )
        self.assertEqual(
            argv,
            [
                "sh",
                str(mafft.directory / "run_mafft.sh"),
                "--threads=4",
                "--strategy=--auto",
                "--maxiterate=1000",
                "--in=/tmp/in.fa",
            ],
        )

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hw = HostHardware("Linux", False, 8, 16.0, 100.0, None, 0.0, "pixi", "/usr/bin/pixi")
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)
            manifest = run_preset(self.preset, self.registry, em, tmp_path / "run", dry_run=True)
            self.assertTrue(manifest["dry_run"])
            self.assertTrue((tmp_path / "run" / "run_manifest.json").is_file())
            self.assertEqual(manifest["nodes"]["relax_structure"]["cpu_cores"], 4)

    def test_runner_stdout_capture_local_node_with_mock_subprocess(self) -> None:
        mafft = self.registry.get("mafft-align")
        mini_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Mini MAFFT", "description": "Test stdout_to"},
            "nodes": [
                {
                    "id": "align",
                    "tool_id": "mafft-align",
                    "mode": "local",
                    "cpu_cores": 2,
                    "inputs": {"sequences": str(ROOT / "tests" / "__init__.py")},  # dummy placeholder replaced below
                }
            ],
            "edges": [],
        }
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            seq_file = tmp_path / "in.fasta"
            seq_file.write_text(">a\nMKT\n>b\nMKA\n", encoding="utf-8")
            mini_preset["nodes"][0]["inputs"]["sequences"] = str(seq_file)

            hw = HostHardware("Linux", False, 4, 8.0, 50.0, None, 0.0, "micromamba", "/usr/bin/micromamba")
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)

            fake_proc = subprocess.CompletedProcess(args=[], returncode=0, stdout=">a\nMKT\n>b\nMKA\n", stderr="")
            with patch("localbiolab.runner.subprocess.run", return_value=fake_proc) as mock_run:
                manifest = run_preset(mini_preset, self.registry, em, tmp_path / "run", dry_run=False)
                self.assertFalse(mock_run.call_args.kwargs["shell"])
                out_file = Path(manifest["outputs"]["align"]["alignment"])
                self.assertEqual(out_file.read_text(encoding="utf-8"), ">a\nMKT\n>b\nMKA\n")
                self.assertEqual(mafft.id, "mafft-align")


if __name__ == "__main__":
    unittest.main()
