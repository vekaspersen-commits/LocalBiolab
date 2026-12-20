"""Targeted tests for analytical/omics tools, table.any wildcard, and the 80-tool expansion."""

from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import ModuleType, SimpleNamespace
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
        bench_dir = ROOT / "benchmarks"
        preset_path = bench_dir / "benchmark-airway-deseq2-volcano.localbiolab.yaml"
        self.assertTrue(preset_path.is_file())
        preset = load_preset(preset_path)
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 5)
        self.assertLess(order.index("import_airway"), order.index("calc_de"))
        self.assertLess(order.index("calc_de"), order.index("plot_volcano"))
        self.assertLess(order.index("plot_volcano"), order.index("enrich_pathways"))
        src = compile_script(preset, self.registry)
        compile(src, preset_path.name, "exec")

        ptc_path = bench_dir / "benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml"
        self.assertTrue(ptc_path.is_file())
        ptc_preset = load_preset(ptc_path)
        self.assertEqual(len(validate_graph(ptc_preset, self.registry)), 7)
        compile(compile_script(ptc_preset, self.registry), ptc_path.name, "exec")

    def test_four_new_tools_discovery_ports_and_alphafold_mock(self) -> None:
        expected = {
            "alphafold-db-fetch": "data-input",
            "rnaseq-quant": "genomics-ngs",
            "wetlab-group-stats": "analysis",
            "protein-props": "analysis",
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
        from collections import deque

        preset_paths = sorted(PRESETS_DIR.glob("*.localbiolab.yaml"))
        self.assertEqual(len(preset_paths), 7)
        source_tools = {
            "local-file-import",
            "rcsb-pdb-fetch",
            "ncbi-entrez-fetch",
            "uniprot-fetch",
            "alphafold-db-fetch",
            "smiles-ligand",
        }
        for ppath in preset_paths:
            preset = load_preset(ppath)
            order = validate_graph(preset, self.registry)
            self.assertGreaterEqual(len(order), 8, f"Preset {ppath.name} has too few nodes")

            # Enforce a single connected undirected component (no orphaned sub-pipelines)
            nodes = {n["id"]: n["tool_id"] for n in preset["nodes"]}
            adj: dict[str, set[str]] = {nid: set() for nid in nodes}
            for edge in preset["edges"]:
                adj[edge["from_node"]].add(edge["to_node"])
                adj[edge["to_node"]].add(edge["from_node"])
            start = next(iter(nodes))
            visited = {start}
            queue = deque([start])
            while queue:
                cur = queue.popleft()
                for nxt in adj[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        queue.append(nxt)
            self.assertEqual(
                len(visited),
                len(nodes),
                f"Preset {ppath.name} has disconnected subgraphs ({len(visited)}/{len(nodes)} reached).",
            )

            # Enforce zero redundant processing tools within any flagship preset
            proc_tools = [tid for tid in nodes.values() if tid not in source_tools]
            duplicates = sorted({t for t in proc_tools if proc_tools.count(t) > 1})
            self.assertEqual(
                duplicates,
                [],
                f"Preset {ppath.name} has redundant duplicate processing tools: {duplicates}",
            )

            src = compile_script(preset, self.registry)
            compile(src, ppath.name, "exec")

    def test_pathway_enrichment_offline_fallback_on_dns_error(self) -> None:
        enr_path = self.registry.get("pathway-enrichment").directory / "run_enrichment.py"
        fake_gp = ModuleType("gseapy")
        fake_mpl = ModuleType("matplotlib")
        fake_mpl.use = lambda *_args, **_kwargs: None  # type: ignore[attr-defined]
        fake_plt = ModuleType("matplotlib.pyplot")
        fake_pd = ModuleType("pandas")

        class _FakeDF:
            def __init__(self, rows: list[dict[str, object]]) -> None:
                self._rows = rows
                self.columns = (
                    list(rows[0].keys())
                    if rows
                    else ["Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes"]
                )

            def copy(self) -> "_FakeDF":
                return _FakeDF([dict(r) for r in self._rows])

            def __getitem__(self, key: str) -> list[object]:
                return [r[key] for r in self._rows]

        fake_pd.DataFrame = _FakeDF  # type: ignore[attr-defined]

        def _failing_enrichr(**_kwargs):
            raise ConnectionError(
                "HTTPSConnectionPool(host='maayanlab.cloud', port=443): "
                "Failed to resolve 'maayanlab.cloud' ([Errno -3] Temporary failure in name resolution)"
            )

        def _offline_enrich(gene_list=None, gene_sets=None, **_kwargs):
            rows = []
            gset = set(gene_list or [])
            for term, members in (gene_sets or {}).items():
                hits = [g for g in members if g in gset]
                if hits:
                    rows.append(
                        {
                            "Gene_set": "gs_ind_0",
                            "Term": term,
                            "Overlap": f"{len(hits)}/{len(members)}",
                            "P-value": 1e-4,
                            "Adjusted P-value": 5e-4,
                            "Odds Ratio": 25.0,
                            "Combined Score": 120.0,
                            "Genes": ";".join(hits),
                        }
                    )
            return SimpleNamespace(results=_FakeDF(rows))

        fake_gp.enrichr = _failing_enrichr  # type: ignore[attr-defined]
        fake_gp.enrich = _offline_enrich  # type: ignore[attr-defined]

        with patch.dict(
            sys.modules,
            {
                "gseapy": fake_gp,
                "pandas": fake_pd,
                "numpy": ModuleType("numpy"),
                "matplotlib": fake_mpl,
                "matplotlib.pyplot": fake_plt,
            },
        ):
            mod = _load_mod("enr_fallback_mod", enr_path)
            res_df, backend, label, reason = mod._run_ora(
                gene_list=["HSPA1A", "HSP90AA1", "DNAJB1", "SOD2", "CAT"],
                gene_sets="GO_Biological_Process_2023",
                organism="Human",
                gmt_path="",
            )

        self.assertEqual(backend, "offline_builtin_fallback")
        self.assertEqual(label, "GO_Biological_Process_2023 (Offline Built-in)")
        self.assertIn("maayanlab.cloud", reason or "")
        for col in ("Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes"):
            self.assertIn(col, res_df.columns)
        self.assertIn("Heat Shock & Chaperone Response", res_df["Term"])

    def test_openfold3_wsl2_alloc_conf_and_zero_exit_cuda_fallback(self) -> None:
        of3_path = self.registry.get("openfold3").directory / "predict.py"
        mod = _load_mod("of3_predict_mod", of3_path)
        self.assertEqual(mod._cuda_alloc_conf(True), "max_split_size_mb:128")
        self.assertEqual(mod._cuda_alloc_conf(False), "expandable_segments:True")
        self.assertTrue(
            mod._should_fallback_to_cpu(
                0,
                [],
                "CUDA driver error: device not ready\nFailed to create GPU mapping",
            )
        )
        self.assertFalse(mod._should_fallback_to_cpu(0, [Path("a.cif")], ""))

    def test_openfold3_and_boltz_select_top_design_from_mpnn_fasta(self) -> None:
        mpnn_fasta = (
            ">structure, score=1.4051, global_score=1.4051, fixed_chains=[], designed_chains=['A']\n"
            "MKTAYIAKQRQISFVKSHFSRQ\n"
            ">T=0.1, sample=1, score=0.7195, global_score=0.7195, seq_recovery=0.5212\n"
            "IVGGRDTKPGEYPSVVAIYDTY\n"
            ">T=0.1, sample=2, score=0.7111, global_score=0.7111, seq_recovery=0.5297\n"
            "VVGGTPTKKGEYPWVVAIYTTY\n"
        )
        of3_mod = _load_mod("of3_sel_mod", self.registry.get("openfold3").directory / "predict.py")
        q_auto = of3_mod.build_query_json(mpnn_fasta, multi_record_mode="auto")
        chains_auto = q_auto["queries"]["localbiolab_query"]["chains"]
        self.assertEqual(len(chains_auto), 1)
        self.assertEqual(chains_auto[0]["sequence"], "VVGGTPTKKGEYPWVVAIYTTY")

        q_multimer = of3_mod.build_query_json(mpnn_fasta, multi_record_mode="multimer")
        self.assertEqual(len(q_multimer["queries"]["localbiolab_query"]["chains"]), 3)

        boltz_mod = _load_mod("boltz_sel_mod", self.registry.get("boltz-cofold").directory / "run_boltz.py")
        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "lig_designs.fasta"
            fa.write_text(
                ">native, id=0\n"
                "MKTAYIAKQRQISFVKSHFSRQ\n"
                ">design, id=1, overall_confidence=0.412, ligand_confidence=0.39\n"
                "AAAGTPTKKGEYPWVVAIYTTY\n"
                ">design, id=2, overall_confidence=0.615, ligand_confidence=0.52\n"
                "CCGGTPTKKGEYPWVVAIYTTY\n",
                encoding="utf-8",
            )
            spec, num_entities, meta = boltz_mod._build_boltz_yaml(fa, "CO", True, multi_record_mode="auto")
            self.assertEqual(num_entities, 2)  # 1 selected protein chain + 1 ligand chain
            self.assertEqual(spec["sequences"][0]["protein"]["sequence"], "CCGGTPTKKGEYPWVVAIYTTY")
            self.assertTrue(meta["selected_single_design"])

    def test_boltz_purges_corrupted_checkpoint_and_keeps_valid(self) -> None:
        import zipfile

        boltz_mod = _load_mod("boltz_ckpt_mod", self.registry.get("boltz-cofold").directory / "run_boltz.py")
        with tempfile.TemporaryDirectory() as tmp:
            cache_dir = Path(tmp)
            bad_ckpt = cache_dir / "boltz2_aff.ckpt"
            bad_ckpt.write_bytes(b"truncated-not-a-zip")
            good_ckpt = cache_dir / "boltz2_conf.ckpt"
            with zipfile.ZipFile(good_ckpt, "w") as zf:
                zf.writestr("version", "1")
            removed = boltz_mod._purge_corrupted_boltz_checkpoints(cache_dir)
            self.assertEqual([p.name for p in removed], ["boltz2_aff.ckpt"])
            self.assertFalse(bad_ckpt.exists())
            self.assertTrue(good_ckpt.exists())

    def test_pathway_enrichment_clean_term_label_strips_long_go_id(self) -> None:
        enr_path = self.registry.get("pathway-enrichment").directory / "run_enrichment.py"
        fake_mpl = ModuleType("matplotlib")
        fake_mpl.use = lambda *_args, **_kwargs: None  # type: ignore[attr-defined]
        with patch.dict(
            sys.modules,
            {
                "gseapy": ModuleType("gseapy"),
                "pandas": ModuleType("pandas"),
                "numpy": ModuleType("numpy"),
                "matplotlib": fake_mpl,
                "matplotlib.pyplot": ModuleType("matplotlib.pyplot"),
            },
        ):
            mod = _load_mod("enr_label_mod", enr_path)
            term = "Cellular Response To Zinc Ion And Heavy Metal Stress Signaling (GO:0071294)"
            cleaned = mod._clean_term_label(term)
            self.assertLessEqual(len(cleaned), 56)
            self.assertNotIn("GO:0071294", cleaned)
            short_term = "Cellular Response To Zinc Ion (GO:0071294)"
            self.assertEqual(mod._clean_term_label(short_term), short_term)


if __name__ == "__main__":
    unittest.main()
