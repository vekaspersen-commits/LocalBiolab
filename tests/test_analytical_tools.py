"""Targeted tests for analytical/omics tools, table.any wildcard, and the 80-tool expansion."""

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.registry import ToolRegistry
from localbiolab.runner import resolve_port_type
from localbiolab.types import is_compatible

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESETS_DIR = ROOT / "presets"


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class AnalyticalToolsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_five_analytical_tools_and_table_any_compatibility(self) -> None:
        for tid in (
            "diff-expr-stats",
            "volcano-plot",
            "pca-heatmap",
            "pathway-enrichment",
            "enzyme-kinetics-assay",
        ):
            plugin = self.registry.get(tid)
            self.assertEqual(plugin.category, "analysis")

        self.assertTrue(is_compatible("table.tsv", "table.any", "single", "single")[0])
        self.assertTrue(is_compatible("table.csv", "table.any", "single", "single")[0])
        self.assertFalse(is_compatible("sequence.protein.fasta", "table.any", "single", "single")[0])

    def test_differential_expression_preset_validates_and_compiles(self) -> None:
        preset_path = PRESETS_DIR / "benchmark-airway-deseq2-volcano.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 5)
        self.assertLess(order.index("import_airway"), order.index("calc_de"))
        self.assertLess(order.index("calc_de"), order.index("plot_volcano"))
        self.assertLess(order.index("plot_volcano"), order.index("enrich_pathways"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")

    def test_four_new_tools_discovery_ports_and_alphafold_mock(self) -> None:
        expected = {
            "alphafold-db-fetch": "data-input",
            "rnaseq-quant": "genomics-ngs",
            "wetlab-group-stats": "analysis",
            "protein-topology": "analysis",
        }
        for tid, cat in expected.items():
            plugin = self.registry.get(tid)
            self.assertEqual(plugin.category, cat)

        # Port compatibility across pipelines
        fastp = self.registry.get("fastp-qc")
        salmon = self.registry.get("rnaseq-quant")
        de = self.registry.get("diff-expr-stats")
        af = self.registry.get("alphafold-db-fetch")
        relax = self.registry.get("openmm-relax")
        wgs = self.registry.get("wetlab-group-stats")

        self.assertTrue(
            is_compatible(
                fastp.ports["outputs"][0]["type"],
                salmon.ports["inputs"][0]["type"],
                "single",
                "single",
            )[0]
        )
        self.assertTrue(
            is_compatible(
                salmon.ports["outputs"][1]["type"],
                de.ports["inputs"][0]["type"],
                "single",
                "single",
            )[0]
        )
        self.assertTrue(
            is_compatible(
                resolve_port_type(af.ports["outputs"][1], {"structure_format": "pdb"}),
                relax.ports["inputs"][0]["type"],
                "single",
                "single",
            )[0]
        )
        self.assertEqual(resolve_port_type(af.ports["outputs"][1], {"structure_format": "cif"}), "structure.mmcif")
        self.assertEqual(resolve_port_type(af.ports["outputs"][1], {"structure_format": "pdb"}), "structure.pdb")
        self.assertTrue(is_compatible("table.csv", wgs.ports["inputs"][0]["type"], "single", "single")[0])
        self.assertTrue(is_compatible("table.tsv", wgs.ports["inputs"][0]["type"], "single", "single")[0])

        # Mock AlphaFold DB API + download
        mod = _load_mod("af_mod", af.directory / "adapter.py")

        def _fake_get(url, timeout=30.0):
            if "api/prediction" in url:
                return SimpleNamespace(
                    status_code=200,
                    json=lambda: [
                        {
                            "uniprotAccession": "P69905",
                            "entryId": "AF-P69905-F1",
                            "gene": "HBA1",
                            "organismScientificName": "Homo sapiens",
                            "latestVersion": 4,
                            "globalMetricValue": 94.2,
                            "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v4.cif",
                            "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v4.pdb",
                            "uniprotSequence": "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH",
                        }
                    ],
                )
            return SimpleNamespace(status_code=200, text="data_AF-P69905-F1\n# mock mmcif\n")

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            outputs = {
                "sequence": tdir / "seq.fasta",
                "structure": tdir / "struct.cif",
                "summary_report": tdir / "sum.json",
            }
            with patch.object(mod.requests, "get", side_effect=_fake_get):
                meta = mod.run(
                    inputs={},
                    outputs=outputs,
                    params={"uniprot_accession": "p69905", "structure_format": "cif"},
                    context={},
                )
            self.assertEqual(meta["uniprot_accession"], "P69905")
            self.assertEqual(meta["gene"], "HBA1")
            self.assertIn(">P69905|HBA1|Homo sapiens", outputs["sequence"].read_text())
            self.assertIn("data_AF-P69905-F1", outputs["structure"].read_text())
            summary_json = json.loads(outputs["summary_report"].read_text())
            self.assertAlmostEqual(summary_json["global_plddt"], 94.2)

    def test_all_starter_presets_validate_and_compile(self) -> None:
        preset_paths = sorted(PRESETS_DIR.glob("*.localbiolab.yaml"))
        self.assertEqual(len(preset_paths), 9)
        used_tools: set[str] = set()
        for ppath in preset_paths:
            preset = load_preset(ppath)
            order = validate_graph(preset, self.registry)
            self.assertGreaterEqual(len(order), 2, f"Preset {ppath.name} has too few nodes")
            used_tools.update(n["tool_id"] for n in preset["nodes"])
            src = compile_script(preset, self.registry)
            compile(src, ppath.name, "exec")
        all_tools = {t.id for t in self.registry.list_tools()}
        self.assertEqual(sorted(all_tools - used_tools), [])


if __name__ == "__main__":
    unittest.main()
