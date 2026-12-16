"""Unit tests covering all 15 expanded common & niche tools + reorganized category layout."""

from __future__ import annotations

import importlib.util
import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from localbiolab.compiler import compile_script, merge_node_params, validate_graph
from localbiolab.registry import ToolRegistry
from localbiolab.runner import _default_output_paths, render_command, resolve_port_type

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class ExpandedToolsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_reorganized_category_distribution_has_zero_orphans(self) -> None:
        counts: dict[str, int] = {}
        for plugin in self.registry.list_tools():
            counts[plugin.category] = counts.get(plugin.category, 0) + 1
        self.assertEqual(
            counts,
            {
                "data-input": 6,
                "dna-cloning": 16,
                "sequence-qc": 4,
                "genomics-ngs": 7,
                "homology": 6,
                "alignment": 4,
                "analysis": 11,
                "structure": 16,
                "protein-design": 11,
                "docking": 8,
            },
        )
        self.assertNotIn("converter", counts)

    def test_ncbi_entrez_fetch_mock_adapter_and_dynamic_port_type(self) -> None:
        plugin = self.registry.get("ncbi-entrez-fetch")
        out_port = plugin.ports["outputs"][0]
        self.assertEqual(resolve_port_type(out_port, {"database": "nuccore"}), "sequence.dna.fasta")
        self.assertEqual(resolve_port_type(out_port, {"database": "protein"}), "sequence.protein.fasta")

        mod = _load_mod("ncbi_mod", self.registry.get("ncbi-entrez-fetch").directory / "adapter.py")

        def _fake_get(url, params=None, timeout=30.0):
            if params.get("rettype") == "fasta":
                return SimpleNamespace(status_code=200, text=">NM_000546.6 Homo sapiens TP53\nATGGAGGAGCCGCAGTCAGAT\n")
            return SimpleNamespace(status_code=200, text="LOCUS       NM_000546   21 bp\nORIGIN\n        1 atggaggagc\n//\n")

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            outputs = {
                "sequence": tdir / "seq.fasta",
                "genbank_record": tdir / "rec.gb",
                "fetch_summary": tdir / "sum.json",
            }
            with patch.object(mod.requests, "get", side_effect=_fake_get):
                meta = mod.run(
                    inputs={},
                    outputs=outputs,
                    params={"accession": "NM_000546", "database": "nuccore", "timeout_s": 20},
                    context={},
                )
            self.assertEqual(meta["records_returned"], 1)
            self.assertEqual(meta["lengths"], [21])
            self.assertIn("NM_000546.6", outputs["sequence"].read_text())
            self.assertIn("LOCUS", outputs["genbank_record"].read_text())

    def test_dna_revcomp_translate_and_codon_optimize(self) -> None:
        rc_mod = _load_mod("dna_rc_mod", self.registry.get("dna-revcomp").directory / "revcomp.py")
        self.assertEqual(rc_mod.transform_dna("ATGGCTAA", "reverse_complement"), "TTAGCCAT")
        m = rc_mod.dna_metrics("GGGGCCCCAAAA")
        self.assertEqual(round(m["gc_pct"], 1), 66.7)
        xs, ys = rc_mod.sliding_gc("ATGCATGCATGCATGC", 4)
        self.assertTrue(len(xs) >= 4 and all(49.0 <= y <= 51.0 for y in ys))

        tr_mod = _load_mod("dna_tr_mod", self.registry.get("dna-translate").directory / "translate.py")
        dna = "AAA" + "ATGGCTGAATTCGGTAAATTTCCCTAA" + "TTT"
        orfs = tr_mod.find_orfs(dna, "gene1", genetic_code="standard", min_aa=5, include_reverse=True)
        self.assertTrue(any(o["strand"] == "+" and o["protein"] == "MAEFGKFP" for o in orfs))
        self.assertEqual(tr_mod.translate_frame1("ATGGCTAAATGA"), "MAK")

        opt_mod = _load_mod("codon_opt_mod", self.registry.get("codon-optimize").directory / "optimize.py")
        opt_dna, metrics = opt_mod.optimize_protein_sequence(
            "MAEFGKFP", host="e_coli_k12", avoid_biobrick=True, avoid_golden_gate=True, add_stop=True
        )
        self.assertTrue(opt_mod.is_dna_coding(opt_dna))
        self.assertEqual(opt_mod.dna_to_protein(opt_dna), "MAEFGKFP*")
        self.assertEqual(metrics["remaining_forbidden_sites"], 0)
        self.assertNotIn("GAATTC", opt_dna)

    def test_restriction_digest_primers_and_crispr_guides(self) -> None:
        dig_mod = _load_mod("digest_mod", self.registry.get("restriction-digest").directory / "digest.py")
        plasmid = ("A" * 100) + "GAATTC" + ("C" * 200) + "GGATCC" + ("T" * 94)
        res = dig_mod.digest_sequence(plasmid, "EcoRI", circular=True)
        self.assertEqual(res["cut_count"], 1)
        self.assertEqual(res["fragments_bp"], [len(plasmid)])
        lin_res = dig_mod.digest_sequence(plasmid, "EcoRI", circular=False)
        self.assertEqual(lin_res["fragments_bp"], [305, 101])

        prm_mod = _load_mod("primer_mod", self.registry.get("primer-design").directory / "design_primers.py")
        tmpl = "ATGGCTAGCGATCGATCGATCGATCGATCGATCGAT" + ("ACGTACGT" * 25) + "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAA"
        pairs = prm_mod.design_pairs(tmpl, target_start=1, target_end=0, target_tm=60.0, min_len=18, max_len=24, max_pairs=3)
        self.assertGreaterEqual(len(pairs), 1)
        self.assertGreater(pairs[0]["amplicon_bp"], 100)
        self.assertGreater(pairs[0]["fwd_tm_c"], 45.0)

        cr_mod = _load_mod("crispr_mod", self.registry.get("crispr-grna-finder").directory / "find_grnas.py")
        target = "AACCGGTTAACCGGTTAACC" + "AGG" + "TTTTTTTTTTTTTTTTTTTTTTT" + "CCGGTCAACCGGTTAAACCG" + "TGG"
        guides = cr_mod.scan_grnas(target, nuclease="SpCas9_NGG", spacer_len=20, min_gc=30.0, max_gc=75.0, top_n=10)
        self.assertGreaterEqual(len(guides), 2)
        self.assertEqual(guides[0]["pam"][1:], "GG")

    def test_protein_props_motif_pairwise_hmmer_and_logo(self) -> None:
        prop_mod = _load_mod("props_mod", self.registry.get("protein-props").directory / "props.py")
        p = prop_mod.compute_protein_properties("MKTLLVAAKHHHHHHWYNKDEL", ph=7.4, window=9)
        self.assertGreater(p["mw_da"], 2000.0)
        self.assertTrue(3.0 <= p["theoretical_pi"] <= 12.0)
        self.assertEqual(p["ext_280_reduced"], 5500 + 1490)

        mot_mod = _load_mod("motif_mod", self.registry.get("motif-scan").directory / "scan_motifs.py")
        hits = mot_mod.scan_sequences(
            [("lac1", "MVKNKTLAHCHIVDHSHHHHHHKDEL")],
            use_builtin=True,
            custom_pattern="H-x-H",
            custom_name="TestHXH",
        )
        names = {h["motif_name"] for h in hits}
        self.assertIn("ASN_GLYCOSYLATION", names)
        self.assertIn("POLYHIS_6X_TAG", names)
        self.assertIn("ER_TARGET_KDEL", names)
        self.assertIn("TestHXH", names)

        pair_mod = _load_mod("pair_mod", self.registry.get("pairwise-align").directory / "align_pair.py")
        aln_res = pair_mod.align_pair("MKTLLVAAK", "MKTILVAAK", algorithm="global_nw")
        self.assertGreater(aln_res["identity_pct"], 85.0)
        self.assertEqual(aln_res["aligned_length"], 9)

        hmmer_mod = _load_mod("hmmer_mod", self.registry.get("hmmer-profile").directory / "run_hmmer.py")
        with tempfile.TemporaryDirectory() as tmp:
            tbl = Path(tmp) / "hits.tblout"
            tbl.write_text("# comment\nseq1 - custom_profile - 1.2e-15 55.2 0.1 1.5e-15 54.9 0.1 1 1 0 1 1 1 1 1 1 1 Demo hit\n")
            parsed = hmmer_mod.parse_hmmsearch_tblout(tbl)
            self.assertEqual(len(parsed), 1)
            self.assertEqual(parsed[0]["target_name"], "seq1")

        # Verify hmmer-profile multithreaded CLI rendering binds cpu_cores
        hmmer_plugin = self.registry.get("hmmer-profile")
        h_params = merge_node_params(hmmer_plugin, {})
        h_outs = _default_output_paths(hmmer_plugin, Path("/tmp/hmmer"), h_params)
        h_cmd = render_command(
            hmmer_plugin.backends["local"]["command"],
            inputs={"alignment": Path("/tmp/aln.fasta")},
            outputs=h_outs,
            params=h_params,
            cpu_cores=6,
            tool_dir=hmmer_plugin.directory,
            optional_inputs={pt["name"] for pt in hmmer_plugin.ports["inputs"] if not pt["required"]},
        )
        self.assertEqual(h_cmd[h_cmd.index("--threads") + 1], "6")
        self.assertIn("--targets=", h_cmd)

        logo_mod = _load_mod("logo_mod", self.registry.get("shannon-entropy").directory / "analyze.py")
        cons, cols, is_dna = logo_mod.analyze_consensus([("s1", "MKT-"), ("s2", "MKT-"), ("s3", "MRTV")], threshold=0.6)
        self.assertFalse(is_dna)
        self.assertEqual(cons, "MKT")
        self.assertEqual(cols[0]["consensus"], "M")
        self.assertAlmostEqual(cols[0]["top_freq"], 1.0, places=2)

    def test_structure_rmsd_ramachandran_and_admet_manifest_and_math(self) -> None:
        # Validate CLI rendering for all 3 structure/ligand tools unconditionally
        for tid, inputs in (
            ("structure-rmsd", {"reference_structure": Path("/tmp/ref.pdb"), "mobile_structure": Path("/tmp/mob.cif")}),
            ("ramachandran-qc", {"structure": Path("/tmp/model.cif")}),
            ("ligand-admet", {}),
        ):
            plugin = self.registry.get(tid)
            params = merge_node_params(plugin, {})
            outs = _default_output_paths(plugin, Path(f"/tmp/{tid}"), params)
            cmd = render_command(
                plugin.backends["local"]["command"],
                inputs=inputs,
                outputs=outs,
                params=params,
                cpu_cores=1,
                tool_dir=plugin.directory,
                optional_inputs={pt["name"] for pt in plugin.ports["inputs"] if not pt["required"]},
            )
            self.assertEqual(cmd[0], "python")
            if tid == "ligand-admet":
                self.assertIn("--ligand=", cmd)
                self.assertIn("--name=Aspirin", cmd)

        envs_base = Path.home() / ".local" / "share" / "localbiolab" / "envs"
        np_py = next(
            (
                envs_base / env_name / ".pixi" / "envs" / "default" / "bin" / "python"
                for env_name in ("structure-rmsd", "ramachandran-qc", "dca-coevolution")
                if (envs_base / env_name / ".pixi" / "envs" / "default" / "bin" / "python").is_file()
            ),
            None,
        )
        if np_py is not None:
            script = (
                "import importlib.util, numpy as np\n"
                "from pathlib import Path\n"
                "def ld(n, p):\n"
                " s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m\n"
                f"rmsd_mod = ld('rmsd_mod', Path({str(self.registry.get('structure-rmsd').directory / 'rmsd.py')!r}))\n"
                "ref = np.array([[0.0, 0.0, 0.0], [3.8, 0.0, 0.0], [3.8, 3.8, 0.0], [0.0, 3.8, 2.0]])\n"
                "R_true = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])\n"
                "mob = ref @ R_true.T + np.array([10.0, -5.0, 3.0])\n"
                "_R, _rm, _mm, rmsd, tm = rmsd_mod.kabsch_align(ref, mob)\n"
                "assert rmsd < 1e-3 and abs(tm - 1.0) < 1e-3\n"
                f"rama_mod = ld('rama_mod', Path({str(self.registry.get('ramachandran-qc').directory / 'rama.py')!r}))\n"
                "assert rama_mod.classify_ramachandran(-63.0, -43.0, 'ALA') == 'favored'\n"
                "assert rama_mod.classify_ramachandran(60.0, 40.0, 'GLY') == 'favored'\n"
                "assert rama_mod.classify_ramachandran(0.0, 0.0, 'ALA') == 'outlier'\n"
                "di = rama_mod.dihedral_deg(np.array([1.0,0.0,0.0]), np.array([0.0,0.0,0.0]), np.array([0.0,1.0,0.0]), np.array([0.0,1.0,1.0]))\n"
                "assert abs(abs(di) - 90.0) < 1e-2\n"
            )
            res = subprocess.run([str(np_py), "-c", script], capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, res.stderr or res.stdout)

    def test_end_to_end_dna_to_protein_to_structure_and_cloning_preset_validates_and_compiles(self) -> None:
        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "Expanded Student Bench Workflow", "description": "DNA fetch -> cloning/protein/structure/ADMET"},
            "nodes": [
                {"id": "ncbi", "tool_id": "ncbi-entrez-fetch", "parameters": {"database": "nuccore"}},
                {"id": "rc", "tool_id": "dna-revcomp"},
                {"id": "dig", "tool_id": "restriction-digest"},
                {"id": "prm", "tool_id": "primer-design"},
                {"id": "crispr", "tool_id": "crispr-grna-finder"},
                {"id": "orf", "tool_id": "dna-translate"},
                {"id": "opt", "tool_id": "codon-optimize"},
                {"id": "props", "tool_id": "protein-props"},
                {"id": "motifs", "tool_id": "motif-scan"},
                {"id": "of3", "tool_id": "openfold3"},
                {"id": "rama", "tool_id": "ramachandran-qc"},
                {"id": "pdb", "tool_id": "rcsb-pdb-fetch"},
                {"id": "rmsd", "tool_id": "structure-rmsd"},
                {"id": "lig", "tool_id": "smiles-ligand"},
                {"id": "admet", "tool_id": "ligand-admet"},
            ],
            "edges": [
                {"from_node": "ncbi", "from_port": "sequence", "to_node": "rc", "to_port": "dna_sequences"},
                {"from_node": "rc", "from_port": "output_dna", "to_node": "dig", "to_port": "dna_sequence"},
                {"from_node": "rc", "from_port": "output_dna", "to_node": "prm", "to_port": "template_dna"},
                {"from_node": "rc", "from_port": "output_dna", "to_node": "crispr", "to_port": "target_dna"},
                {"from_node": "rc", "from_port": "output_dna", "to_node": "orf", "to_port": "dna_sequences"},
                {"from_node": "orf", "from_port": "protein_fasta", "to_node": "opt", "to_port": "input_sequence"},
                {"from_node": "orf", "from_port": "protein_fasta", "to_node": "props", "to_port": "sequences"},
                {"from_node": "orf", "from_port": "protein_fasta", "to_node": "motifs", "to_port": "sequences"},
                {"from_node": "orf", "from_port": "protein_fasta", "to_node": "of3", "to_port": "sequence"},
                {"from_node": "of3", "from_port": "predicted_cif", "to_node": "rama", "to_port": "structure"},
                {"from_node": "pdb", "from_port": "structure", "to_node": "rmsd", "to_port": "reference_structure"},
                {"from_node": "of3", "from_port": "predicted_cif", "to_node": "rmsd", "to_port": "mobile_structure"},
                {"from_node": "lig", "from_port": "ligand_sdf", "to_node": "admet", "to_port": "ligand_file"},
            ],
        }
        order = validate_graph(preset, self.registry)
        self.assertEqual(len(order), 15)
        script = compile_script(preset, self.registry)
        self.assertIn("ncbi-entrez-fetch", script)
        self.assertIn("ramachandran-qc", script)


if __name__ == "__main__":
    unittest.main()
