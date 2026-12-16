"""Tests for preset validation, script compilation, hardware checks, env manager, and runner."""

from __future__ import annotations

import copy
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from localbiolab import __version__ as LOCALBIOLAB_VERSION
from localbiolab.compiler import GraphValidationError, compile_script, load_preset, parse_extra_args, validate_graph
from localbiolab.env_manager import EnvManager, EnvManagerError
from localbiolab.hardware import HostHardware, check_requirements, clamp_cpu_cores, detect_hardware
from localbiolab.registry import ToolRegistry
from localbiolab.runner import ExecutionError, RunController, render_command, run_preset

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESET_PATH = ROOT / "presets" / "flagship-1-enzyme-engineering.localbiolab.yaml"


class CompilerAndRunnerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])
        self.preset = load_preset(PRESET_PATH)

    def test_validates_and_compiles_starter_preset(self) -> None:
        order = validate_graph(self.preset, self.registry)
        self.assertEqual(len(order), 19)
        self.assertLess(order.index("fetch_enzyme"), order.index("repair_structure"))
        self.assertLess(order.index("repair_structure"), order.index("relax_structure"))
        self.assertLess(order.index("relax_structure"), order.index("predict_pka"))
        self.assertLess(order.index("relax_structure"), order.index("calc_coevolution"))
        self.assertLess(order.index("calc_coevolution"), order.index("scan_stability_ddg"))
        with tempfile.TemporaryDirectory() as tmp:
            out_py = Path(tmp) / "pipeline.py"
            source = compile_script(self.preset, self.registry, output_path=out_py)
            self.assertTrue(out_py.is_file())
            self.assertIn("1. Enzyme Engineering: Evolution-Guided Stabilization & Cloning (1LYZ)", source)
            self.assertIn("STEPS = [", source)
            self.assertIn("CONNECTIONS = [", source)
            self.assertNotIn("'layout':", source)

            ns: dict[str, object] = {}
            exec(compile(source, str(out_py), "exec"), ns)
            reconstructed = ns["PRESET"]
            self.assertEqual(validate_graph(reconstructed, self.registry), order)

    def test_rejects_cycle_and_incompatible_edge(self) -> None:
        cyclic = copy.deepcopy(self.preset)
        cyclic["edges"].append(
            {
                "from_node": "relax_structure",
                "from_port": "relaxed_pdb",
                "to_node": "repair_structure",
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

            class _FakePopen:
                pid = 99999
                returncode = 0

                def poll(self):
                    return 0

                def communicate(self, timeout=None):
                    return (">a\nMKT\n>b\nMKA\n", "")

            with patch("localbiolab.runner.subprocess.Popen", return_value=_FakePopen()) as mock_popen:
                manifest = run_preset(mini_preset, self.registry, em, tmp_path / "run", dry_run=False)
                self.assertFalse(mock_popen.call_args.kwargs["shell"])
                out_file = Path(manifest["outputs"]["align"]["alignment"])
                self.assertEqual(out_file.read_text(encoding="utf-8"), ">a\nMKT\n>b\nMKA\n")
                self.assertEqual(mafft.id, "mafft-align")

    def test_cancel_terminates_active_subprocess_immediately(self) -> None:
        mini_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Slow Step", "description": "Test immediate Stop cancellation"},
            "nodes": [
                {
                    "id": "align",
                    "tool_id": "mafft-align",
                    "mode": "local",
                    "cpu_cores": 2,
                    "inputs": {"sequences": str(ROOT / "tests" / "__init__.py")},
                }
            ],
            "edges": [],
        }
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            seq_file = tmp_path / "in.fasta"
            seq_file.write_text(">a\nMKT\n>b\nMKA\n", encoding="utf-8")
            mini_preset["nodes"][0]["inputs"]["sequences"] = str(seq_file)

            hw = HostHardware("Linux", False, 4, 8.0, 50.0, None, 0.0, "pixi", "/usr/bin/pixi")
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)
            controller = RunController()
            events: list[dict] = []

            def _cancel_soon() -> None:
                time.sleep(0.3)
                controller.request_cancel()

            canceller = threading.Thread(target=_cancel_soon, daemon=True)
            canceller.start()
            t0 = time.monotonic()
            with patch.object(
                em,
                "build_run_command",
                return_value=[sys.executable, "-c", "import time; time.sleep(30)"],
            ):
                manifest = run_preset(
                    mini_preset,
                    self.registry,
                    em,
                    tmp_path / "run",
                    dry_run=False,
                    on_progress=events.append,
                    controller=controller,
                )
            elapsed = time.monotonic() - t0
            canceller.join(timeout=1.0)
            self.assertLess(elapsed, 5.0)
            self.assertEqual(manifest["status"], "cancelled")
            self.assertEqual(events[-1]["state"], "cancelled")
            self.assertEqual(events[-1]["node_states"]["align"], "cancelled")

    def test_compile_script_stamps_versions_defaults_extra_args_and_commands(self) -> None:
        mini_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Provenance Export", "description": "Verify full flags and versions"},
            "nodes": [
                {
                    "id": "align",
                    "tool_id": "mafft-align",
                    "mode": "local",
                    "cpu_cores": 2,
                    "parameters": {"strategy": "--auto"},
                    "extra_args": "--quiet '--ep' 0.123",
                    "inputs": {"sequences": "/tmp/example.fasta"},
                }
            ],
            "edges": [],
        }
        mafft = self.registry.get("mafft-align")
        source = compile_script(mini_preset, self.registry)
        self.assertIn(f"LocalBiolab version: {LOCALBIOLAB_VERSION}", source)
        self.assertIn(f"'tool_version': {mafft.version!r}", source)
        self.assertIn("'maxiterate': 1000", source)
        self.assertIn("'extra_args': \"--quiet '--ep' 0.123\"", source)
        self.assertIn("# Command:", source)
        self.assertIn("--quiet --ep 0.123", source)
        self.assertIn("--print-commands", source)

        ns: dict[str, object] = {}
        exec(compile(source, "provenance_export.py", "exec"), ns)
        reconstructed = ns["PRESET"]
        self.assertEqual(validate_graph(reconstructed, self.registry), ["align"])

    def test_runner_appends_extra_args_and_rejects_bad_quotes(self) -> None:
        self.assertEqual(parse_extra_args("  --quiet  --label 'a b' "), ["--quiet", "--label", "a b"])
        mafft = self.registry.get("mafft-align")
        mini_preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Extra Flags Run", "description": "Verify extra_args passed to argv"},
            "nodes": [
                {
                    "id": "align",
                    "tool_id": "mafft-align",
                    "mode": "local",
                    "cpu_cores": 2,
                    "extra_args": "--quiet --ep 0.25",
                    "inputs": {"sequences": ""},
                }
            ],
            "edges": [],
        }
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            seq_file = tmp_path / "in.fasta"
            seq_file.write_text(">a\nMKT\n>b\nMKA\n", encoding="utf-8")
            mini_preset["nodes"][0]["inputs"]["sequences"] = str(seq_file)

            hw = HostHardware("Linux", False, 4, 8.0, 50.0, None, 0.0, "pixi", "/usr/bin/pixi")
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)

            manifest = run_preset(mini_preset, self.registry, em, tmp_path / "dry", dry_run=True)
            rec = manifest["nodes"]["align"]
            self.assertEqual(rec["tool_version"], mafft.version)
            self.assertEqual(rec["extra_args"], ["--quiet", "--ep", "0.25"])
            self.assertEqual(rec["command"][-3:], ["--quiet", "--ep", "0.25"])

            bad_preset = copy.deepcopy(mini_preset)
            bad_preset["nodes"][0]["extra_args"] = '--unclosed "quote'
            with self.assertRaises(GraphValidationError):
                validate_graph(bad_preset, self.registry)
            with self.assertRaises((GraphValidationError, ExecutionError)):
                run_preset(bad_preset, self.registry, em, tmp_path / "bad", dry_run=True)

    def test_env_manager_retries_transient_dns_failures_and_adds_wsl_hint(self) -> None:
        mafft = self.registry.get("mafft-align")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hw = HostHardware("Linux", True, 8, 16.0, 100.0, None, 0.0, "pixi", "/usr/bin/pixi")
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)

            dns_fail = subprocess.CompletedProcess(
                ["pixi"],
                1,
                "",
                "Error: Request failed after 3 retries\ndns error\nfailed to lookup address information: Try again",
            )
            ok_res = subprocess.CompletedProcess(["pixi"], 0, "ok", "")

            with (
                patch("localbiolab.env_manager.time.sleep") as mock_sleep,
                patch("localbiolab.env_manager.subprocess.run", side_effect=[dns_fail, ok_res]) as mock_run,
            ):
                cmd = em.install_local_env(mafft, dry_run=False)
                self.assertEqual(cmd[:3], ["/usr/bin/pixi", "install", "--manifest-path"])
                self.assertEqual(mock_run.call_count, 2)
                self.assertEqual(mock_sleep.call_count, 1)

            with (
                patch("localbiolab.env_manager.time.sleep"),
                patch("localbiolab.env_manager.subprocess.run", return_value=dns_fail),
            ):
                with self.assertRaises(EnvManagerError) as ctx:
                    em.install_local_env(mafft, dry_run=False)
                self.assertIn("wsl --shutdown", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
