"""Offline tests for the 13 open-source engine upgrades, tmbed plugin, and license sync."""

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.registry import ToolRegistry

REPO_ROOT = Path(__file__).resolve().parents[1]
TOOLS_DIR = REPO_ROOT / "tools"

UPGRADED_AND_NEW = (
    "seq-stats",
    "dna-revcomp",
    "dna-translate",
    "insilico-pcr",
    "plasmid-assemble",
    "sanger-verify",
    "variant-effect-annotate",
    "crispr-grna-finder",
    "motif-scan",
    "mrna-stability-design",
    "shannon-entropy",
    "plasmid-map",
    "ramachandran-qc",
    "tmbed",
)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class OpenSourceUpgradesTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_all_14_tools_render_pixi_toml_and_dry_run_install(self) -> None:
        hw = HostHardware(
            os_name="linux",
            is_wsl2=False,
            cpu_cores=8,
            ram_gb=16.0,
            free_disk_gb=100.0,
            gpu_name=None,
            gpu_vram_gb=0.0,
            env_backend="pixi",
            env_binary="/usr/bin/pixi",
        )
        with tempfile.TemporaryDirectory() as td:
            em = EnvManager(env_root=Path(td) / "envs", state_path=Path(td) / "state.json", hw=hw)
            for tid in UPGRADED_AND_NEW:
                plugin = self.registry.get(tid)
                toml_text = em.render_pixi_toml(plugin)
                self.assertIn("[workspace]", toml_text, f"{tid} missing [workspace]")
                self.assertIn("[dependencies]", toml_text, f"{tid} missing [dependencies]")
                cmd = em.install_local_env(plugin, dry_run=True)
                self.assertTrue(cmd and cmd[0] == "/usr/bin/pixi", f"{tid} dry_run failed: {cmd}")

    def test_tmbed_3line_parser_and_outputs(self) -> None:
        mod = _load_module("run_tmbed", TOOLS_DIR / "analysis" / "tmbed" / "run_tmbed.py")
        sample = (
            ">sp_tm_prot\n"
            "MKKTAIAIAVALAGFATVAQA" + "A" * 10 + "LLLLLLLLLLLLLLLLLLLL" + "G" * 10 + "\n"
            "SSSSSSSSSSSSSSSSSSSSS" + "." * 10 + "HHHHHHHHHHHHHHHHHHHH" + "." * 10 + "\n"
            ">soluble_prot\n"
            "MKTLLLTLVV\n"
            "..........\n"
        )
        recs = mod.parse_tmbed_3line(sample)
        self.assertEqual(len(recs), 2)
        self.assertTrue(recs[0]["has_signal_peptide"])
        self.assertEqual(recs[0]["n_tm_helices"], 1)
        self.assertEqual(recs[0]["topology_class"], "alpha_TM+SP")
        self.assertEqual(recs[1]["topology_class"], "soluble")

        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            has_mpl = importlib.util.find_spec("matplotlib") is not None
            if has_mpl:
                summary = mod.write_outputs(
                    recs,
                    topology_out=out / "tmbed_topology.tsv",
                    residues_out=out / "tmbed_residues.tsv",
                    plot_out=out / "tmbed_topology.png",
                    summary_out=out / "tmbed_summary.json",
                )
                self.assertEqual(summary["sequences_predicted"], 2)
                self.assertEqual(summary["signal_peptide_count"], 1)
                self.assertTrue((out / "tmbed_topology.tsv").is_file())
                self.assertTrue((out / "tmbed_residues.tsv").is_file())
                self.assertTrue((out / "tmbed_topology.png").is_file())
                self.assertEqual((out / "tmbed_topology.png").read_bytes()[:4], b"\x89PNG")
                self.assertTrue((out / "tmbed_topology.svg").is_file())
                self.assertEqual(json.loads((out / "tmbed_summary.json").read_text())["engine"], "tmbed")
            else:
                with mock.patch.object(mod, "_render_topology_plot") as plot_mock:
                    summary = mod.write_outputs(
                        recs,
                        topology_out=out / "tmbed_topology.tsv",
                        residues_out=out / "tmbed_residues.tsv",
                        plot_out=out / "tmbed_topology.png",
                        summary_out=out / "tmbed_summary.json",
                    )
                    plot_mock.assert_called_once()
                self.assertEqual(summary["sequences_predicted"], 2)
                self.assertEqual(summary["signal_peptide_count"], 1)
                self.assertTrue((out / "tmbed_topology.tsv").is_file())
                self.assertTrue((out / "tmbed_residues.tsv").is_file())
                self.assertEqual(json.loads((out / "tmbed_summary.json").read_text())["engine"], "tmbed")

    def test_motif_scan_interpro_online_adapter_mocked(self) -> None:
        adapter = _load_module("motif_adapter", TOOLS_DIR / "homology" / "motif-scan" / "adapter.py")
        fake_payload = {
            "results": [
                {
                    "sequence": "MKTLLLTLVVGAKGKTAA",
                    "xref": [{"id": "Q9TEST", "name": "Q9TEST"}],
                    "matches": [
                        {
                            "signature": {
                                "accession": "PS00017",
                                "name": "ATP_GTP_A",
                                "description": "ATP/GTP-binding site motif A",
                                "signatureLibraryRelease": {"library": "PROSITE_PATTERNS"},
                            },
                            "locations": [{"start": 10, "end": 17}],
                        }
                    ],
                }
            ]
        }

        def fake_req(method, url, **kwargs):
            resp = mock.MagicMock()
            resp.status_code = 200
            if url.endswith("/run"):
                resp.text = "iprscan5-JOB123"
            elif "/status/" in url:
                resp.text = "FINISHED"
            else:
                resp.json.return_value = fake_payload
            return resp

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            in_fa = td_p / "q.fasta"
            in_fa.write_text(">Q9TEST\nMKTLLLTLVVGAKGKTAA\n", encoding="utf-8")
            outputs = {
                "motif_hits": td_p / "motif_hits.tsv",
                "summary_report": td_p / "motif_summary.json",
            }
            with mock.patch.object(adapter, "_http_request", side_effect=fake_req):
                meta = adapter.run(
                    {"sequences": in_fa},
                    outputs,
                    {"interpro_email": "test@example.org", "poll_interval_s": 0},
                    {},
                )
            self.assertEqual(meta["engine"], "interproscan5_rest")
            self.assertEqual(meta["total_hits"], 1)
            tsv = outputs["motif_hits"].read_text(encoding="utf-8")
            self.assertIn("PS00017", tsv)
            self.assertIn("ATP_GTP_A", tsv)
            summary = json.loads(outputs["summary_report"].read_text(encoding="utf-8"))
            self.assertEqual(summary["engine"], "interproscan5_rest")

    def test_third_party_notices_matches_all_90_tools(self) -> None:
        import yaml

        notices_text = (REPO_ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
        rows: dict[str, str] = {}
        for line in notices_text.splitlines():
            if line.startswith("| `") and line.count("|") >= 6:
                parts = [p.strip() for p in line.strip("|").split("|")]
                tid = parts[1].strip("`")
                lic = parts[3].strip("`")
                rows[tid] = lic
        all_tools = self.registry.list_tools()
        self.assertEqual(len(all_tools), 90)
        self.assertEqual(len(rows), 90)
        for plugin in all_tools:
            manifest_lic = yaml.safe_load((plugin.directory / "tool.yaml").read_text(encoding="utf-8"))["license"]
            self.assertIn(plugin.id, rows, f"{plugin.id} missing from THIRD_PARTY_NOTICES.md")
            self.assertEqual(
                rows[plugin.id],
                manifest_lic,
                f"License mismatch for {plugin.id}: notice={rows[plugin.id]!r} vs tool.yaml={manifest_lic!r}",
            )


if __name__ == "__main__":
    unittest.main()
