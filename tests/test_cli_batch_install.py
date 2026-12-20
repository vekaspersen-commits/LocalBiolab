"""Targeted tests for batch tool installation in localbiolab.cli."""

from __future__ import annotations

import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from localbiolab import cli
from localbiolab.registry import ToolRegistry

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"


class CliBatchInstallTests(unittest.TestCase):
    def test_install_multiple_explicit_tools_skips_installed(self) -> None:
        installed_calls: list[str] = []

        def fake_install(self, plugin, dry_run=False):
            installed_calls.append(plugin.id)
            return ["pixi", "install"]

        def fake_is_installed(self, tool_id: str) -> bool:
            return tool_id == "seq-stats"

        buf = io.StringIO()
        with (
            patch("localbiolab.env_manager.EnvManager.install_local_env", fake_install),
            patch("localbiolab.env_manager.EnvManager.is_env_installed", fake_is_installed),
            redirect_stdout(buf),
        ):
            rc = cli.main(["--tools-dir", str(TOOLS_DIR), "install", "seq-stats", "gromacs-md"])

        self.assertEqual(rc, 0)
        self.assertEqual(installed_calls, ["gromacs-md"])
        out = buf.getvalue()
        self.assertIn("[1/2] Already installed seq-stats", out)
        self.assertIn("[2/2] Installing gromacs-md...", out)
        self.assertIn("[2/2] Installed gromacs-md", out)

    def test_install_category_and_all_local_exclude_heavy_db_by_default(self) -> None:
        installed_calls: list[str] = []

        def fake_install(self, plugin, dry_run=False):
            installed_calls.append(plugin.id)
            return ["pixi", "install"]

        buf = io.StringIO()
        with (
            patch("localbiolab.env_manager.EnvManager.install_local_env", fake_install),
            patch("localbiolab.env_manager.EnvManager.is_env_installed", return_value=False),
            redirect_stdout(buf),
        ):
            rc = cli.main(["--tools-dir", str(TOOLS_DIR), "install", "--category", "protein-design"])

        self.assertEqual(rc, 0)
        registry = ToolRegistry.discover([TOOLS_DIR])
        expected_protein_design = sorted(
            t.id
            for t in registry.list_tools()
            if t.category == "protein-design" and "local" in t.backends
        )
        self.assertGreaterEqual(len(expected_protein_design), 7)
        self.assertEqual(sorted(installed_calls), expected_protein_design)

        installed_calls.clear()
        with (
            patch("localbiolab.env_manager.EnvManager.install_local_env", fake_install),
            patch("localbiolab.env_manager.EnvManager.is_env_installed", return_value=False),
            redirect_stdout(io.StringIO()),
        ):
            rc_all = cli.main(["--tools-dir", str(TOOLS_DIR), "install", "--all-local"])

        self.assertEqual(rc_all, 0)
        self.assertNotIn("jackhmmer", installed_calls)
        self.assertIn("gromacs-md", installed_calls)


if __name__ == "__main__":
    unittest.main()
