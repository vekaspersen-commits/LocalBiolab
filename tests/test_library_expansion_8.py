"""Targeted tests for the 8 new bioinformatics tools."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.registry import ToolRegistry

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class LibraryExpansion8Tests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_all_8_new_tools_discovered_and_valid(self) -> None:
        expected = {
            "autodock-vina": "docking",
            "viennarna-fold": "dna-cloning",
            "ostir-rbs": "dna-cloning",
            "sanger-verify": "dna-cloning",
            "abnumber-cdr": "protein-design",
            "antifold": "protein-design",
            "protein-solubility": "analysis",
            "boltz-cofold": "structure",
        }
        for tid, cat in expected.items():
            plugin = self.registry.get(tid)
            self.assertEqual(plugin.category, cat)

    def test_autodock_vina_fld_box_parser(self) -> None:
        vina_mod = _load_mod("vina_mod", self.registry.get("autodock-vina").directory / "dock_vina.py")
        with tempfile.TemporaryDirectory() as tmp:
            fld = Path(tmp) / "receptor.maps.fld"
            fld.write_text(
                "#SPACING 0.375\n#NELEMENTS 64 48 56\n#CENTER 10.5 -2.0 3.25\n",
                encoding="utf-8",
            )
            parsed = vina_mod._parse_fld_box(fld)
            self.assertIsNotNone(parsed)
            center, size = parsed
            self.assertEqual(center, [10.5, -2.0, 3.25])
            self.assertEqual(size, [24.0, 18.0, 21.0])

    def test_boltz_hardware_adaptive_pixi_toml(self) -> None:
        boltz = self.registry.get("boltz-cofold")
        with tempfile.TemporaryDirectory() as tmp:
            nv_hw = HostHardware("Linux", True, 16, 32.0, 100.0, "NVIDIA RTX 4070", 12.0, "pixi", "/bin/pixi")
            em_nv = EnvManager(env_root=Path(tmp) / "nv", state_path=Path(tmp) / "s1.json", hw=nv_hw)
            toml_nv = em_nv.render_pixi_toml(boltz)
            self.assertIn('name = "cuda-linux-64"', toml_nv)
            self.assertIn('"cuda-version" = ">=12.0,<13"', toml_nv)

            cpu_hw = HostHardware("Linux", False, 16, 32.0, 100.0, None, 0.0, "pixi", "/bin/pixi")
            em_cpu = EnvManager(env_root=Path(tmp) / "cpu", state_path=Path(tmp) / "s2.json", hw=cpu_hw)
            toml_cpu = em_cpu.render_pixi_toml(boltz)
            self.assertIn('platforms = ["linux-64"]', toml_cpu)
            self.assertNotIn("cuda-version", toml_cpu)


if __name__ == "__main__":
    unittest.main()
