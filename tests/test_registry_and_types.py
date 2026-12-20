"""Tests for dynamic tool discovery, manifest validation, and semantic port types."""

from __future__ import annotations

import shutil
import tempfile
import unittest
from pathlib import Path

import yaml

from localbiolab.registry import RegistryError, ToolRegistry
from localbiolab.types import is_compatible

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"


class RegistryAndTypesTests(unittest.TestCase):
    def test_discovers_all_starter_tools_cleanly(self) -> None:
        registry = ToolRegistry.discover([TOOLS_DIR])
        ids = [t.id for t in registry.list_tools()]
        self.assertEqual(
            ids,
            [
                "abnumber-cdr",
                "alphafold-db-fetch",
                "antibody-hlt-prep",
                "antifold",
                "autodock-gpu",
                "autodock-prep",
                "autodock-vina",
                "bcftools-call",
                "blast-dna",
                "boltz-cofold",
                "catapro-kinetics",
                "cd-hit",
                "codon-optimize",
                "crispr-grna-finder",
                "cyscore",
                "dca-coevolution",
                "diff-expr-stats",
                "dna-revcomp",
                "dna-translate",
                "dssp-secstruct",
                "enzyme-active-site-qc",
                "enzyme-kinetics-assay",
                "fastp-qc",
                "foldseek-search",
                "fpocket-detect",
                "freesasa-sasa",
                "gromacs-ligand-prep",
                "gromacs-md",
                "gromacs-stability",
                "gromacs-system-prep",
                "hmmer-profile",
                "insilico-pcr",
                "iqtree-phylo",
                "jackhmmer",
                "ligand-admet",
                "ligandmpnn",
                "local-file-import",
                "mafft-align",
                "minimap2-align",
                "mmseqs2-search",
                "motif-scan",
                "mrna-stability-design",
                "muscle-align",
                "mutagenesis-primer-design",
                "ncbi-entrez-fetch",
                "openfold3",
                "openmm-relax",
                "ostir-rbs",
                "p2rank-pockets",
                "pairwise-align",
                "pathway-enrichment",
                "pca-heatmap",
                "pdbfixer-prep",
                "plasmid-assemble",
                "plasmid-map",
                "plip-interactions",
                "primer-design",
                "prodigal-orf-predict",
                "prodigy-affinity",
                "promoter-terminator-scan",
                "propka-pka",
                "protein-props",
                "proteinmpnn",
                "ramachandran-qc",
                "rcsb-pdb-fetch",
                "restriction-digest",
                "rfantibody",
                "rfdiffusion-aa",
                "rfdiffusion3",
                "rfdiffusion4",
                "rna-alifold",
                "rna-duplex-hybrid",
                "rnaseq-quant",
                "samtools-bam",
                "sanger-verify",
                "seq-length-filter",
                "seq-reformat",
                "seq-stats",
                "shannon-entropy",
                "smiles-ligand",
                "structure-rmsd",
                "thermompnn",
                "tmbed",
                "trimal-trim",
                "uniprot-fetch",
                "usalign-align",
                "variant-effect-annotate",
                "viennarna-fold",
                "volcano-plot",
                "wetlab-group-stats",
            ],
        )
        for plugin in registry.list_tools():
            self.assertEqual(
                plugin.directory.parent.name,
                plugin.category,
                f"Tool '{plugin.id}' folder '{plugin.directory.parent.name}' does not match category '{plugin.category}'",
            )

    def test_zero_coupling_add_and_remove_tool_folder(self) -> None:
        base_reg = ToolRegistry.discover([TOOLS_DIR])
        with tempfile.TemporaryDirectory() as tmp:
            tmp_tools = Path(tmp) / "tools"
            shutil.copytree(base_reg.get("trimal-trim").directory, tmp_tools / "trimal-trim")
            custom_dir = tmp_tools / "custom-echo"
            custom_dir.mkdir(parents=True)
            manifest = yaml.safe_load((base_reg.get("trimal-trim").directory / "tool.yaml").read_text())
            manifest["id"] = "custom-echo"
            manifest["name"] = "Custom Echo"
            (custom_dir / "tool.yaml").write_text(yaml.safe_dump(manifest), encoding="utf-8")

            reg = ToolRegistry.discover([tmp_tools])
            self.assertEqual([t.id for t in reg.list_tools()], ["custom-echo", "trimal-trim"])

            shutil.rmtree(custom_dir)
            reg_after = ToolRegistry.discover([tmp_tools])
            self.assertEqual([t.id for t in reg_after.list_tools()], ["trimal-trim"])

    def test_rejects_multithreaded_tool_missing_cpu_cores_token(self) -> None:
        base_reg = ToolRegistry.discover([TOOLS_DIR])
        with tempfile.TemporaryDirectory() as tmp:
            bad_dir = Path(tmp) / "bad-tool"
            bad_dir.mkdir()
            manifest = yaml.safe_load((base_reg.get("mafft-align").directory / "tool.yaml").read_text())
            manifest["backends"]["local"]["command"] = ["mafft", "{inputs.sequences}"]
            (bad_dir / "tool.yaml").write_text(yaml.safe_dump(manifest), encoding="utf-8")

            with self.assertRaises(RegistryError):
                ToolRegistry.discover([Path(tmp)])

    def test_rejects_adapter_path_traversal(self) -> None:
        base_reg = ToolRegistry.discover([TOOLS_DIR])
        with tempfile.TemporaryDirectory() as tmp:
            bad_dir = Path(tmp) / "bad-online"
            bad_dir.mkdir()
            manifest = yaml.safe_load((base_reg.get("rcsb-pdb-fetch").directory / "tool.yaml").read_text())
            manifest["backends"]["online"]["adapter"] = "../outside.py"
            (bad_dir / "tool.yaml").write_text(yaml.safe_dump(manifest), encoding="utf-8")

            with self.assertRaises(RegistryError):
                ToolRegistry.discover([Path(tmp)])

    def test_port_compatibility_and_cardinality_rules(self) -> None:
        self.assertTrue(is_compatible("sequence.protein.fasta", "sequence.any.fasta", "multi", "multi")[0])
        self.assertTrue(is_compatible("sequence.protein.fasta", "bio.any", "single", "multi")[0])

        ok_type, msg_type = is_compatible("structure.pdb", "sequence.protein.fasta", "single", "single")
        self.assertFalse(ok_type)
        self.assertIn("Incompatible types", msg_type)

        ok_card, msg_card = is_compatible("sequence.protein.fasta", "sequence.protein.fasta", "multi", "single")
        self.assertFalse(ok_card)
        self.assertIn("Cardinality mismatch", msg_card)

        registry = ToolRegistry.discover([TOOLS_DIR])
        targets = registry.compatible_targets("rcsb-pdb-fetch", "sequence")
        self.assertIn(("jackhmmer", "query"), targets)
        self.assertIn(("mafft-align", "sequences"), targets)

        # NGS read & variant port compatibility
        self.assertTrue(is_compatible("reads.fastq", "reads.fastq", "single", "single")[0])
        self.assertTrue(is_compatible("reads.sam", "reads.alignment.any", "single", "single")[0])
        self.assertTrue(is_compatible("reads.bam", "reads.alignment.any", "single", "single")[0])
        self.assertFalse(is_compatible("alignment.msa.fasta", "reads.alignment.any", "multi", "single")[0])
        self.assertTrue(is_compatible("variants.vcf", "variants.vcf", "single", "single")[0])

        fastp_targets = registry.compatible_targets("fastp-qc", "trimmed_reads")
        self.assertIn(("minimap2-align", "reads"), fastp_targets)
        sam_targets = registry.compatible_targets("minimap2-align", "alignment_sam")
        self.assertIn(("samtools-bam", "alignment"), sam_targets)
        bam_targets = registry.compatible_targets("samtools-bam", "sorted_bam")
        self.assertIn(("bcftools-call", "alignment_bam"), bam_targets)

    def test_new_tools_render_commands_and_import_detects_ngs_formats(self) -> None:
        from localbiolab.compiler import merge_node_params
        from localbiolab.runner import _default_output_paths, render_command
        import importlib.util

        registry = ToolRegistry.discover([TOOLS_DIR])
        new_ids = (
            "pdbfixer-prep",
            "openmm-relax",
            "freesasa-sasa",
            "dssp-secstruct",
            "usalign-align",
            "plip-interactions",
            "p2rank-pockets",
            "prodigy-affinity",
            "foldseek-search",
            "mmseqs2-search",
            "fastp-qc",
            "minimap2-align",
            "samtools-bam",
            "bcftools-call",
        )
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            for tid in new_ids:
                plugin = registry.get(tid)
                params = merge_node_params(plugin, {})
                inputs = {p["name"]: tp / f"{p['name']}.in" for p in plugin.ports["inputs"] if p["required"]}
                outputs = _default_output_paths(plugin, tp / tid, params)
                opt_inputs = {p["name"] for p in plugin.ports["inputs"] if not p["required"]}
                argv = render_command(
                    plugin.backends["local"]["command"],
                    inputs=inputs,
                    outputs=outputs,
                    params=params,
                    cpu_cores=2,
                    tool_dir=plugin.directory,
                    optional_inputs=opt_inputs,
                )
                self.assertTrue(len(argv) >= 2 and Path(argv[1]).is_file(), f"Missing script for {tid}")

        spec = importlib.util.spec_from_file_location(
            "imp_mod", registry.get("local-file-import").directory / "import_file.py"
        )
        assert spec and spec.loader
        imp_mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(imp_mod)
        self.assertEqual(imp_mod.detect_bio_file_type_from_bytes("reads.fq.gz", b"\x1f\x8b"), "reads_fastq")
        self.assertEqual(imp_mod.detect_bio_file_type_from_bytes("aln.sam", b"@HD\tVN:1.6\n"), "reads_sam")
        self.assertEqual(imp_mod.detect_bio_file_type_from_bytes("aln.bam", b"\x1f\x8b"), "reads_bam")
        self.assertEqual(
            imp_mod.detect_bio_file_type_from_bytes("calls.vcf", b"##fileformat=VCFv4.2\n"),
            "variants_vcf",
        )
        self.assertEqual(
            imp_mod.detect_bio_file_type_from_bytes("trajectory_bundle.tar.gz", b"\x1f\x8b"),
            "md_trajectory_bundle",
        )
        self.assertEqual(
            imp_mod.detect_bio_file_type_from_bytes("system_bundle.tar.gz", b"\x1f\x8b"),
            "md_system_bundle",
        )
        self.assertEqual(
            imp_mod.detect_bio_file_type_from_bytes("ligand_bundle.tar.gz", b"\x1f\x8b"),
            "md_ligand_bundle",
        )
        self.assertEqual(
            imp_mod.detect_bio_file_type_from_bytes("report.html", b"<html></html>"),
            "report_html",
        )

    def test_cross_tool_chaining_compatibility_and_tsv_schemas(self) -> None:
        import importlib.util
        from localbiolab.registry import resolve_port_type

        registry = ToolRegistry.discover([TOOLS_DIR])

        def check_edge(src_id: str, src_port: str, dst_id: str, dst_port: str, src_params=None) -> None:
            sp = next(p for p in registry.get(src_id).ports["outputs"] if p["name"] == src_port)
            dp = next(p for p in registry.get(dst_id).ports["inputs"] if p["name"] == dst_port)
            src_type = resolve_port_type(sp, src_params or {})
            ok, msg = is_compatible(src_type, dp["type"], sp["cardinality"], dp["cardinality"])
            self.assertTrue(ok, f"{src_id}.{src_port} -> {dst_id}.{dst_port}: {msg}")

        # Structure prep & analysis chains (both PDB and mmCIF)
        check_edge("rcsb-pdb-fetch", "structure", "pdbfixer-prep", "structure")
        check_edge("rcsb-pdb-fetch", "structure", "openmm-relax", "structure")
        check_edge("rcsb-pdb-fetch", "structure", "plip-interactions", "complex_structure")
        check_edge("openfold3", "predicted_cif", "openmm-relax", "structure")
        check_edge("openfold3", "predicted_cif", "plip-interactions", "complex_structure")
        check_edge("pdbfixer-prep", "fixed_pdb", "openmm-relax", "structure")
        check_edge("openmm-relax", "relaxed_pdb", "freesasa-sasa", "structure")
        check_edge("openmm-relax", "relaxed_pdb", "dssp-secstruct", "structure")
        check_edge("openmm-relax", "relaxed_pdb", "p2rank-pockets", "structure")
        check_edge("p2rank-pockets", "pockets_table", "autodock-prep", "pockets_table")
        check_edge("p2rank-pockets", "residues_table", "thermompnn", "pocket_residues")
        check_edge("plip-interactions", "interactions_table", "thermompnn", "pocket_residues")

        # Dynamic protein vs DNA sequence chaining
        check_edge("mmseqs2-search", "rep_sequences", "muscle-align", "sequences", {"sequence_type": "protein"})
        check_edge("mmseqs2-search", "rep_sequences", "openfold3", "sequence", {"sequence_type": "protein"})
        check_edge("mmseqs2-search", "rep_sequences", "protein-props", "sequences", {"sequence_type": "protein"})
        check_edge("mmseqs2-search", "rep_sequences", "dna-translate", "dna_sequences", {"sequence_type": "dna"})
        check_edge("shannon-entropy", "consensus_fasta", "jackhmmer", "query", {"sequence_type": "protein"})
        check_edge("shannon-entropy", "consensus_fasta", "openfold3", "sequence", {"sequence_type": "protein"})
        check_edge("shannon-entropy", "consensus_fasta", "primer-design", "template_dna", {"sequence_type": "dna"})

        # NGS & DNA alignment chains
        check_edge("fastp-qc", "trimmed_reads", "minimap2-align", "reads")
        check_edge("ncbi-entrez-fetch", "sequence", "minimap2-align", "reads")
        check_edge("dna-revcomp", "output_dna", "minimap2-align", "reads")
        check_edge("minimap2-align", "alignment_sam", "samtools-bam", "alignment")
        check_edge("samtools-bam", "sorted_bam", "bcftools-call", "alignment_bam")
        check_edge("bcftools-call", "variants_vcf", "variant-effect-annotate", "variants_vcf")
        check_edge("variant-effect-annotate", "mutated_protein", "openfold3", "sequence")
        check_edge("primer-design", "primers_fasta", "insilico-pcr", "primers_fasta")
        check_edge("insilico-pcr", "amplicons_fasta", "plasmid-assemble", "insert_dna")
        check_edge("plasmid-assemble", "assembled_genbank", "plasmid-map", "plasmid_sequence")
        check_edge("plasmid-assemble", "assembled_fasta", "restriction-digest", "dna_sequence")
        check_edge("blast-dna", "hits_fasta", "mafft-align", "sequences", {"program": "blastn"})
        check_edge("blast-dna", "hits_fasta", "mafft-align", "sequences", {"program": "blastx"})

        # Verify P2Rank TSV -> AutoDock-Prep load_fpocket_box
        prep_spec = importlib.util.spec_from_file_location(
            "prep_mod", registry.get("autodock-prep").directory / "prepare.py"
        )
        assert prep_spec and prep_spec.loader
        prep_mod = importlib.util.module_from_spec(prep_spec)
        prep_spec.loader.exec_module(prep_mod)

        # Verify PLIP & P2Rank TSV -> ThermoMPNN extract_pocket_protected
        th_spec = importlib.util.spec_from_file_location(
            "th_mod", registry.get("thermompnn").directory / "predict.py"
        )
        assert th_spec and th_spec.loader
        th_mod = importlib.util.module_from_spec(th_spec)
        th_spec.loader.exec_module(th_mod)

        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            p2rank_tsv = tp / "p2rank_pockets.tsv"
            p2rank_tsv.write_text(
                "name\trank\tscore\tprobability\tsas_points\tsurf_atoms\tcenter_x\tcenter_y\tcenter_z\n"
                "pocket1\t1\t15.4\t0.78\t52\t28\t10.5\t-2.25\t4.75\n",
                encoding="utf-8",
            )
            center, size = prep_mod.load_fpocket_box(p2rank_tsv, pocket_rank=1)
            self.assertEqual(center, (10.5, -2.25, 4.75))
            self.assertEqual(size, (0.0, 0.0, 0.0))

            plip_tsv = tp / "plip_interactions.tsv"
            plip_tsv.write_text(
                "ligand\tinteraction_type\tprotein_chain\tresnum\tresname\tdistance_a\n"
                "LIG:A:1\thydrogen_bonds\tA\t42\tTYR\t2.9\n"
                "LIG:A:1\thydrophobic_interactions\tB\t99\tLEU\t3.8\n"
                "LIG:A:1\thydrophobic_interactions\tA\t105\tTRP\t6.1\n",
                encoding="utf-8",
            )
            self.assertEqual(
                th_mod.extract_pocket_protected(plip_tsv, max_distance=4.5, target_chain="A"),
                {42},
            )

            p2_res_tsv = tp / "p2rank_residues.tsv"
            p2_res_tsv.write_text(
                "chain\tresidue_label\tresidue_name\tscore\tprobability\tpocket\n"
                "A\t15\tALA\t0.1\t0.02\t0\n"
                "A\t42\tTYR\t8.4\t0.72\t1\n"
                "B\t88\tASP\t7.1\t0.61\t1\n",
                encoding="utf-8",
            )
            self.assertEqual(
                th_mod.extract_pocket_protected(p2_res_tsv, max_distance=4.5, target_chain="A"),
                {42},
            )


if __name__ == "__main__":
    unittest.main()
