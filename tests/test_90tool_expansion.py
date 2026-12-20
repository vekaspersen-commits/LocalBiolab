"""Tests for the consolidated 85-tool catalog, 14 focused presets, real runs, and standalone reproduction."""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.registry import ToolRegistry
from localbiolab.runner import execute_node
from localbiolab.types import is_valid_port_type

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
PRESETS_DIR = ROOT / "presets"
ENVS_DIR = Path.home() / ".local" / "share" / "localbiolab" / "envs"

NEW_TOOLS = {
    "mutagenesis-primer-design": "dna-cloning",
    "promoter-terminator-scan": "dna-cloning",
    "prodigal-orf-predict": "genomics-ngs",
    "mrna-stability-design": "dna-cloning",
    "rna-duplex-hybrid": "dna-cloning",
    "rna-alifold": "alignment",
    "propka-pka": "structure",
    "enzyme-active-site-qc": "protein-design",
    "catapro-kinetics": "analysis",
    "antibody-hlt-prep": "protein-design",
    "rfdiffusion3": "protein-design",
}


def _find_python_with(modules: tuple[str, ...], preferred_envs: tuple[str, ...]) -> str | None:
    candidates: list[Path] = []
    for env_name in preferred_envs:
        candidates.append(ENVS_DIR / env_name / ".pixi" / "envs" / "default" / "bin" / "python")
        candidates.append(ENVS_DIR / env_name / "prefix" / "bin" / "python")
    candidates.append(Path(sys.executable))
    probe = "; ".join(f"import {m}" for m in modules)
    for py in candidates:
        if not py.exists():
            continue
        res = subprocess.run([str(py), "-c", probe], capture_output=True, text=True, check=False)
        if res.returncode == 0:
            return str(py)
    return None


def _run_tool_and_repro(
    testcase: unittest.TestCase,
    py_exe: str,
    script_path: Path,
    args: list[str],
    work_dir: Path,
    repro_name: str,
    stem: str,
) -> None:
    env = os.environ.copy()
    prev = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{ROOT}{os.pathsep}{prev}" if prev else str(ROOT)
    env["MPLBACKEND"] = "Agg"
    proc = subprocess.run(
        [py_exe, str(script_path), *args],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    testcase.assertEqual(
        proc.returncode,
        0,
        f"{script_path} failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
    )
    testcase.assertTrue((work_dir / f"{stem}.png").is_file())
    testcase.assertTrue((work_dir / f"{stem}.svg").is_file())
    repro_src = work_dir / repro_name
    testcase.assertTrue(repro_src.is_file())
    testcase.assertNotIn("localbiolab", repro_src.read_text(encoding="utf-8"))

    # Copy ONLY data files + standalone script to clean temp dir and execute with PYTHONPATH=""
    with tempfile.TemporaryDirectory() as repro_tmp:
        repro_dir = Path(repro_tmp)
        for item in work_dir.iterdir():
            if item.is_file() and item.suffix.lower() not in {".png", ".svg"}:
                shutil.copy2(item, repro_dir / item.name)
        env_clean = os.environ.copy()
        env_clean["PYTHONPATH"] = ""
        env_clean["MPLBACKEND"] = "Agg"
        proc2 = subprocess.run(
            [py_exe, str(repro_dir / repro_name)],
            cwd=str(repro_dir),
            env=env_clean,
            capture_output=True,
            text=True,
            check=False,
        )
        testcase.assertEqual(
            proc2.returncode,
            0,
            f"Standalone {repro_name} failed:\nSTDOUT:\n{proc2.stdout}\nSTDERR:\n{proc2.stderr}",
        )
        png_out = repro_dir / f"{stem}.png"
        svg_out = repro_dir / f"{stem}.svg"
        testcase.assertTrue(png_out.is_file() and png_out.stat().st_size > 1000)
        testcase.assertEqual(png_out.read_bytes()[:4], b"\x89PNG")
        testcase.assertTrue(svg_out.is_file() and "<svg" in svg_out.read_text(encoding="utf-8")[:512])


class Consolidated85ToolsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.registry = ToolRegistry.discover([TOOLS_DIR])

    def test_consolidated_catalog_and_all_new_tools_discover_cleanly(self) -> None:
        all_tools = self.registry.list_tools()
        self.assertEqual(len(all_tools), 90)
        for tid, expected_cat in NEW_TOOLS.items():
            plugin = self.registry.get(tid)
            self.assertEqual(plugin.category, expected_cat)
            self.assertTrue((TOOLS_DIR / expected_cat / tid / "tool.yaml").is_file())
            self.assertTrue(plugin.description.get("summary"))
            self.assertTrue(plugin.description.get("when_to_use"))
            for direction in ("inputs", "outputs"):
                for port in plugin.ports[direction]:
                    self.assertTrue(is_valid_port_type(port["type"]), f"{tid}: invalid port {port['type']}")

    def test_focused_starter_presets_validate_and_compile(self) -> None:
        expected = [
            "flagship-1-enzyme-engineering.localbiolab.yaml",
            "flagship-2-drug-discovery-gromacs-md.localbiolab.yaml",
            "flagship-3-denovo-enzyme-design.localbiolab.yaml",
            "flagship-4-denovo-nanobody-design.localbiolab.yaml",
            "flagship-5-rnaseq-transcriptomics.localbiolab.yaml",
            "flagship-6-microbial-genomics-variants.localbiolab.yaml",
            "flagship-7-synbio-mrna-cloning.localbiolab.yaml",
        ]
        for fname in expected:
            p = PRESETS_DIR / fname
            self.assertTrue(p.is_file(), f"Missing preset {fname}")
            preset = load_preset(p)
            order = validate_graph(preset, self.registry)
            self.assertGreaterEqual(len(order), 8)
            code = compile_script(preset, self.registry)
            compile(code, fname, "exec")

    def test_optional_input_dry_runs_render_cleanly(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            env_mgr = EnvManager(env_root=tpath / "envs", state_path=tpath / "state.json")
            for tid, in_name in (
                ("mutagenesis-primer-design", "dna_sequence"),
                ("enzyme-active-site-qc", "complex_structure"),
                ("structure-rmsd", "reference_structure"),
                ("catapro-kinetics", "protein_fasta"),
                ("antibody-hlt-prep", "antibody_pdb"),
                ("rfdiffusion3", None),
            ):
                plugin = self.registry.get(tid)
                inputs = {in_name: tpath / "in_file.dat"} if in_name else {}
                if tid == "structure-rmsd":
                    inputs["mobile_structure"] = tpath / "refold.pdb"
                outputs = {o["name"]: tpath / o["filename"] for o in plugin.ports["outputs"]}
                res = execute_node(
                    plugin=plugin,
                    mode="local",
                    inputs=inputs,
                    outputs=outputs,
                    params={p["name"]: p["default"] for p in plugin.parameters},
                    cpu_cores=1,
                    env_manager=env_mgr,
                    work_dir=tpath / tid,
                    dry_run=True,
                )
                self.assertTrue(res["dry_run"])
                self.assertTrue(res["command"])

            # Verify seq-reformat converts FASTQ -> dna_fasta cleanly if Biopython is present
            py_bio = _find_python_with(("Bio",), ("seq-reformat",))
            if py_bio:
                fq_in = tpath / "reads.fastq"
                fa_out = tpath / "reads.fasta"
                fq_in.write_text("@r1\nATGCGTAC\n+\nIIIIIIII\n", encoding="utf-8")
                res_rf = subprocess.run(
                    [
                        py_bio,
                        str(TOOLS_DIR / "sequence-qc" / "seq-reformat" / "reformat.py"),
                        "--in", str(fq_in),
                        "--in-fmt", "fastq",
                        "--out", str(fa_out),
                        "--out-fmt", "dna_fasta",
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(res_rf.returncode, 0, res_rf.stderr)
                self.assertIn(">r1", fa_out.read_text(encoding="utf-8"))

    def test_consolidated_protein_props_and_shannon_logo_end_to_end(self) -> None:
        py = _find_python_with(("numpy", "matplotlib"), ("dca-coevolution", "shannon-entropy", "seq-stats"))
        if not py:
            self.skipTest("No python with numpy+matplotlib available.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            # 1. Consolidated protein-props (ProtParam + solubility + Sec SP / TM topology)
            p_dir = w / "props"
            p_dir.mkdir()
            prot_fa = p_dir / "prots.fasta"
            # Construct protein with cationic n-region + hydrophobic h-region + Ala-X-Ala cleavage + TM segment
            sec_seq = "MKKKLLLLLLLLLLLLAAQAAEEDDDKKKRRRSSSSGGGG" + ("ILVFILVFILVFILVFILVF" * 2) + "DEKDRK"
            prot_fa.write_text(f">engineered_enzyme\n{sec_seq}\n", encoding="utf-8")
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "analysis" / "protein-props" / "props.py",
                [
                    "--in", str(prot_fa),
                    "--table-out", str(p_dir / "protein_properties.tsv"),
                    "--plot-out", str(p_dir / "kyte_doolittle_hydropathy.png"),
                    "--summary-out", str(p_dir / "protein_properties_summary.json"),
                ],
                p_dir,
                "reproduce_kyte_doolittle_hydropathy.py",
                "kyte_doolittle_hydropathy",
            )
            p_sum = json.loads((p_dir / "protein_properties_summary.json").read_text(encoding="utf-8"))["primary"]
            self.assertIn("ecoli_solubility_score", p_sum)
            self.assertIn("tm_helix_count", p_sum)
            self.assertGreaterEqual(p_sum["tm_helix_count"], 1)

            # 2. Consolidated shannon-entropy + consensus FASTA + MSA sequence logo
            s_dir = w / "shannon"
            s_dir.mkdir()
            msa = s_dir / "aln.afa"
            msa.write_text(">s1\nMKTAYIAKQRQ\n>s2\nMKTAYVAKQRQ\n>s3\nMKTAYIAKPRQ\n", encoding="utf-8")
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "analysis" / "shannon-entropy" / "analyze.py",
                [
                    "--alignment", str(msa),
                    "--table-out", str(s_dir / "shannon_conservation.tsv"),
                    "--plot-out", str(s_dir / "shannon_entropy.png"),
                    "--consensus-out", str(s_dir / "consensus_sequence.fasta"),
                    "--logo-out", str(s_dir / "msa_consensus_logo.png"),
                    "--summary-out", str(s_dir / "entropy_summary.json"),
                ],
                s_dir,
                "reproduce_msa_consensus_logo.py",
                "msa_consensus_logo",
            )
            self.assertTrue((s_dir / "consensus_sequence.fasta").is_file())
            self.assertIn(">msa_consensus", (s_dir / "consensus_sequence.fasta").read_text(encoding="utf-8"))

    def test_mutagenesis_primer_design_end_to_end_and_repro(self) -> None:
        py = _find_python_with(("numpy", "matplotlib"), ("dca-coevolution", "seq-stats", "thermompnn"))
        if not py:
            self.skipTest("No python with numpy+matplotlib available.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            cds = w / "enzyme_cds.fasta"
            dna = "ATGGCTGGTAGTACCGTTAAAGATGAACTG" + "GCGGGTAAAGATCTGGTTGAACGTCATCTG" + "TAA"
            cds.write_text(f">test_enzyme\n{dna}\n", encoding="utf-8")
            ddg_tsv = w / "thermompnn_ddg.tsv"
            ddg_tsv.write_text(
                "mutation\tpos\twt\tmut\tddg_kcal_mol\n"
                "A2V\t2\tA\tV\t-1.42\n"
                "K7R\t7\tK\tR\t-0.95\n"
                "L10I\t10\tL\tI\t+0.40\n",
                encoding="utf-8",
            )
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "dna-cloning" / "mutagenesis-primer-design" / "design_sdm.py",
                [
                    "--dna", str(cds),
                    "--mutation-table", str(ddg_tsv),
                    "--primers-out", str(w / "sdm_primers.tsv"),
                    "--fasta-out", str(w / "mutant_sequences.fasta"),
                    "--plot-out", str(w / "sdm_overview.png"),
                    "--summary-out", str(w / "sdm_summary.json"),
                    "--mutations=G3A",
                    "--protocol=q5_back_to_back",
                ],
                w,
                "reproduce_sdm_overview.py",
                "sdm_overview",
            )
            summary = json.loads((w / "sdm_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["designs_generated"], 4)

    def test_rna_tools_and_promoter_scanner_end_to_end(self) -> None:
        py = _find_python_with(("RNA", "numpy", "matplotlib"), ("viennarna-fold", "ostir-rbs"))
        if not py:
            self.skipTest("No python with ViennaRNA+numpy+matplotlib available.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            construct = w / "operon.fasta"
            dna = (
                "AAAAATTGACATAGATAGATAGATAGATATAATGGGG"
                "AGGAGGTAAATA"
                "ATGAAAGCGATTTTCGTGCTGAAAGGTTCCCTGGATCCGCTGAAAGATGAACTGGCGGGTAAACGTCTGGTTGAACGTCTGGTGCCGGATGGCACCTTTCTGGCGACCTAA"
                "AAACCCGCCGTTTTTCGGCGGGTTTTTTTAAAA"
            )
            construct.write_text(f">synbio_operon\n{dna}\n", encoding="utf-8")
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "dna-cloning" / "promoter-terminator-scan" / "scan_regulatory.py",
                [
                    "--input", str(construct),
                    "--table-out", str(w / "regulatory_features.tsv"),
                    "--gb-out", str(w / "annotated_construct.gb"),
                    "--plot-out", str(w / "operon_map.png"),
                    "--summary-out", str(w / "scan_summary.json"),
                    "--min-orf-aa=30",
                ],
                w,
                "reproduce_operon_map.py",
                "operon_map",
            )
            self.assertTrue((w / "annotated_construct.gb").is_file())
            scan_rep = json.loads((w / "scan_summary.json").read_text(encoding="utf-8"))
            self.assertGreaterEqual(scan_rep["feature_counts"]["promoter"], 1)
            self.assertGreaterEqual(scan_rep["feature_counts"]["CDS"], 1)
            self.assertGreaterEqual(scan_rep["feature_counts"]["terminator"], 1)

            mrna_dir = w / "mrna"
            mrna_dir.mkdir()
            cds_in = mrna_dir / "cds.fasta"
            cds_in.write_text(
                ">gfp_frag\nATGAGTAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGC\n",
                encoding="utf-8",
            )
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "dna-cloning" / "mrna-stability-design" / "design_mrna.py",
                [
                    "--input", str(cds_in),
                    "--fasta-out", str(mrna_dir / "optimized_mrna.fasta"),
                    "--table-out", str(mrna_dir / "mrna_design_metrics.tsv"),
                    "--plot-out", str(mrna_dir / "mrna_folding_profile.png"),
                    "--summary-out", str(mrna_dir / "mrna_design_summary.json"),
                    "--candidates=8",
                ],
                mrna_dir,
                "reproduce_mrna_folding_profile.py",
                "mrna_folding_profile",
            )

            dup_dir = w / "duplex"
            dup_dir.mkdir()
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "dna-cloning" / "rna-duplex-hybrid" / "design_duplex.py",
                [
                    "--input", str(mrna_dir / "optimized_mrna.fasta"),
                    "--table-out", str(dup_dir / "rna_oligo_candidates.tsv"),
                    "--fasta-out", str(dup_dir / "top_oligos.fasta"),
                    "--plot-out", str(dup_dir / "rna_accessibility_profile.png"),
                    "--summary-out", str(dup_dir / "rna_duplex_summary.json"),
                ],
                dup_dir,
                "reproduce_rna_accessibility_profile.py",
                "rna_accessibility_profile",
            )

            ali_dir = w / "alifold"
            ali_dir.mkdir()
            msa = ali_dir / "rna_msa.afa"
            msa.write_text(">s1\nGGGGAAAACCCC\n>s2\nGCGGAAAACCGC\n>s3\nGGAGAAAACUCC\n", encoding="utf-8")
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "alignment" / "rna-alifold" / "run_alifold.py",
                [
                    "--msa", str(msa),
                    "--table-out", str(ali_dir / "consensus_structure.tsv"),
                    "--sto-out", str(ali_dir / "rnaalifold_consensus.sto"),
                    "--plot-out", str(ali_dir / "rna_consensus_arc.png"),
                    "--summary-out", str(ali_dir / "rnaalifold_summary.json"),
                ],
                ali_dir,
                "reproduce_rna_consensus_arc.py",
                "rna_consensus_arc",
            )
            self.assertIn("#=GC SS_cons", (ali_dir / "rnaalifold_consensus.sto").read_text(encoding="utf-8"))

    def test_enzyme_qc_consolidated_rmsd_self_consistency_and_md_contacts(self) -> None:
        py = _find_python_with(("numpy", "matplotlib"), ("dca-coevolution", "structure-rmsd", "seq-stats"))
        if not py:
            self.skipTest("No python with numpy+matplotlib available.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            des_pdb = w / "design.pdb"
            ref_pdb = w / "refold.pdb"
            pdb_lines: list[str] = []
            ref_lines: list[str] = []
            for idx in range(1, 11):
                resn = "SER" if idx == 1 else ("HIS" if idx == 2 else "ALA")
                x, y, z = idx * 3.8, (idx % 2) * 1.2, 0.0
                pdb_lines.append(
                    f"ATOM  {idx*2-1:5d}  CA  {resn} A{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 91.50           C\n"
                )
                ref_lines.append(
                    f"ATOM  {idx*2-1:5d}  CA  {resn} A{idx:4d}    {x+0.15:8.3f}{y-0.1:8.3f}{z+0.05:8.3f}  1.00 90.00           C\n"
                )
                if idx == 1:
                    pdb_lines.append(
                        f"ATOM  {idx*2:5d}  OG  SER A{idx:4d}    {x:8.3f}{y+2.0:8.3f}{z:8.3f}  1.00 91.50           O\n"
                    )
                elif idx == 2:
                    pdb_lines.append(
                        f"ATOM  {idx*2:5d}  NE2 HIS A{idx:4d}    {x:8.3f}{y+2.1:8.3f}{z:8.3f}  1.00 91.50           N\n"
                    )
            pdb_lines.append("HETATM   99  O1  LIG L 200       5.200   5.800   0.000  1.00 50.00           O\n")
            pdb_lines.append("END\n")
            ref_lines.append("END\n")
            des_pdb.write_text("".join(pdb_lines), encoding="utf-8")
            ref_pdb.write_text("".join(ref_lines), encoding="utf-8")

            qc_dir = w / "active_site"
            qc_dir.mkdir()
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "protein-design" / "enzyme-active-site-qc" / "check_active_site.py",
                [
                    "--complex", str(des_pdb),
                    "--table-out", str(qc_dir / "catalytic_geometry_qc.tsv"),
                    "--plot-out", str(qc_dir / "catalytic_geometry_plot.png"),
                    "--summary-out", str(qc_dir / "active_site_qc_summary.json"),
                ],
                qc_dir,
                "reproduce_catalytic_geometry_plot.py",
                "catalytic_geometry_plot",
            )
            qc_sum = json.loads((qc_dir / "active_site_qc_summary.json").read_text(encoding="utf-8"))
            self.assertGreaterEqual(qc_sum["residues_audited"], 2)
            self.assertEqual(qc_sum["overall_verdict"], "PASS")

            # Consolidated structure-rmsd with scRMSD + pLDDT designability gate
            sc_dir = w / "self_cons"
            sc_dir.mkdir()
            _run_tool_and_repro(
                self,
                py,
                TOOLS_DIR / "structure" / "structure-rmsd" / "rmsd.py",
                [
                    "--ref", str(des_pdb),
                    "--mob", str(ref_pdb),
                    "--pdb-out", str(sc_dir / "superposed_mobile.pdb"),
                    "--table-out", str(sc_dir / "per_residue_rmsd.tsv"),
                    "--plot-out", str(sc_dir / "structure_rmsd_profile.png"),
                    "--summary-out", str(sc_dir / "rmsd_summary.json"),
                    "--motif-residues=1,2,3",
                ],
                sc_dir,
                "reproduce_structure_rmsd_profile.py",
                "structure_rmsd_profile",
            )
            sc_sum = json.loads((sc_dir / "rmsd_summary.json").read_text(encoding="utf-8"))
            self.assertTrue(sc_sum["designable"])
            self.assertLess(sc_sum["global_ca_rmsd_a"], 0.5)
            self.assertGreaterEqual(sc_sum["mean_refold_plddt"], 80.0)

            # Consolidated gromacs-stability analyze_md_contacts helper via Pixi python + isolated repro
            md_dir = w / "md_contacts"
            md_dir.mkdir()
            traj_pdb = md_dir / "md_traj.pdb"
            frames_txt: list[str] = []
            for m in range(1, 5):
                frames_txt.append(f"MODEL     {m:4d}\n")
                frames_txt.extend([ln for ln in pdb_lines if ln != "END\n"])
                frames_txt.append("ENDMDL\n")
            traj_pdb.write_text("".join(frames_txt), encoding="utf-8")

            runner_py = (
                "import importlib.util, json\n"
                "from pathlib import Path\n"
                f"spec = importlib.util.spec_from_file_location('stab', {str(TOOLS_DIR / 'structure' / 'gromacs-stability' / 'analyze_stability.py')!r})\n"
                "mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)\n"
                f"res = mod.analyze_md_contacts(Path({str(md_dir)!r}), 'LIG', True, 10.0, 4.0, Path({str(md_dir / 'md_contact_persistence.tsv')!r}), Path({str(md_dir / 'md_contacts_plot.png')!r}))\n"
                f"Path({str(md_dir / 'contacts_sum.json')!r}).write_text(json.dumps(res))\n"
            )
            env_py = os.environ.copy()
            env_py["PYTHONPATH"] = str(ROOT)
            env_py["MPLBACKEND"] = "Agg"
            proc_md = subprocess.run([py, "-c", runner_py], env=env_py, capture_output=True, text=True, check=False)
            self.assertEqual(proc_md.returncode, 0, proc_md.stderr)
            c_sum = json.loads((md_dir / "contacts_sum.json").read_text(encoding="utf-8"))
            self.assertEqual(c_sum["frames_analyzed"], 4)
            self.assertGreaterEqual(c_sum["persistent_residues_gt50pct"], 1)
            self.assertTrue((md_dir / "reproduce_md_contacts_plot.py").is_file())
            with tempfile.TemporaryDirectory() as rtmp:
                rdir = Path(rtmp)
                shutil.copy2(md_dir / "md_contact_persistence.tsv", rdir / "md_contact_persistence.tsv")
                shutil.copy2(md_dir / "reproduce_md_contacts_plot.py", rdir / "reproduce_md_contacts_plot.py")
                env_c = os.environ.copy()
                env_c["PYTHONPATH"] = ""
                env_c["MPLBACKEND"] = "Agg"
                pr2 = subprocess.run([py, str(rdir / "reproduce_md_contacts_plot.py")], cwd=str(rdir), env=env_c, capture_output=True, text=True, check=False)
                self.assertEqual(pr2.returncode, 0, pr2.stderr)
                self.assertTrue((rdir / "md_contacts_plot.png").is_file())
                self.assertTrue((rdir / "md_contacts_plot.svg").is_file())

    def test_propka_excludes_disulfide_and_extreme_sentinel_shifts(self) -> None:
        propka_py = _find_python_with(("propka", "matplotlib"), ("propka-pka",))
        if not propka_py:
            self.skipTest("propka-pka Pixi environment not installed yet.")

        script_path = TOOLS_DIR / "structure" / "propka-pka" / "run_propka.py"
        check_code = (
            "import importlib.util, math, subprocess, sys, tempfile\n"
            "from pathlib import Path\n"
            f"spec = importlib.util.spec_from_file_location('rp', {str(script_path)!r})\n"
            "rp = importlib.util.module_from_spec(spec); spec.loader.exec_module(rp)\n"
            "assert rp._is_non_titratable(99.99)\n"
            "assert rp._is_non_titratable(-99.99)\n"
            "assert rp._is_non_titratable(105.0)\n"
            "assert rp._is_non_titratable(4.2, titratable=False)\n"
            "assert rp._is_non_titratable(float('nan'))\n"
            "assert not rp._is_non_titratable(6.62, titratable=True)\n"
            "r_ss = rp._build_row('CYS', 6, 'A', 9.0, 99.99, 0.0, 7.0, 1.5)\n"
            "assert r_ss['delta_pka'] == 0.0 and r_ss['recommended_state'] == 'CYX' and r_ss['catalytic_shift_flag'] == 'Disulfide'\n"
            "r_nt = rp._build_row('ASP', 12, 'A', 3.8, 105.0, 0.0, 7.0, 1.5)\n"
            "assert r_nt['delta_pka'] == 0.0 and r_nt['catalytic_shift_flag'] == 'Non-titratable'\n"
            "r_glu = rp._build_row('GLU', 35, 'A', 4.5, 6.62, 63.9, 7.0, 1.5)\n"
            "assert r_glu['delta_pka'] == 2.12 and r_glu['catalytic_shift_flag'] == 'SHIFTED'\n"
            "with tempfile.TemporaryDirectory() as tmp:\n"
            "    td = Path(tmp)\n"
            "    tsv = td / 'propka_pka.tsv'\n"
            "    tsv.write_text(\n"
            "        'residue\\tresname\\tresnum\\tchain\\tmodel_pka\\tpredicted_pka\\tdelta_pka\\tburied_pct\\trecommended_state\\tcharge_at_ph\\tcatalytic_shift_flag\\n'\n"
            "        'CYS6\\tCYS\\t6\\tA\\t9.0\\t99.99\\t90.99\\t0.0\\tCYS\\tthiol(0)\\tSHIFTED\\n'\n"
            "        'GLU35\\tGLU\\t35\\tA\\t4.5\\t6.62\\t2.12\\t63.9\\tGLU\\tanionic(-1)\\tSHIFTED\\n',\n"
            "        encoding='utf-8',\n"
            "    )\n"
            "    repro = td / 'reproduce.py'\n"
            "    repro.write_text(rp._build_repro_script(1.5, 7.0, 'propka_pka.tsv', 'out.png', 'out.svg'), encoding='utf-8')\n"
            "    p = subprocess.run([sys.executable, str(repro)], cwd=str(td), capture_output=True, text=True)\n"
            "    assert p.returncode == 0, p.stderr\n"
            "    assert (td / 'out.png').is_file() and (td / 'out.svg').is_file()\n"
            "    svg = (td / 'out.svg').read_text(encoding='utf-8')\n"
            "    assert 'CYS6' not in svg and 'GLU35' in svg\n"
        )
        env = os.environ.copy()
        env["PYTHONPATH"] = str(ROOT)
        env["MPLBACKEND"] = "Agg"
        proc = subprocess.run([propka_py, "-c", check_code], env=env, capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)

    def test_freesasa_fmt_num_and_cif_tokenizer_apostrophes(self) -> None:
        import importlib.util

        sample = "ATOM 1 C C1' . DA A 1 1 ? 1.0 2.0 3.0 1.0 50.0 ? 1 DA A C1' 1"
        for rel in (
            "tools/structure/freesasa-sasa/run_freesasa.py",
            "tools/docking/plip-interactions/run_plip.py",
            "tools/structure/usalign-align/run_usalign.py",
        ):
            src = (ROOT / rel).read_text(encoding="utf-8")
            ns: dict[str, object] = {}
            # Extract and execute only _tokenize_cif_line without importing heavy tool deps
            start = src.index("def _tokenize_cif_line(")
            end = src.index("    return tokens\n", start) + len("    return tokens\n")
            exec(src[start:end], ns)
            toks = ns["_tokenize_cif_line"](sample)  # type: ignore[operator]
            self.assertEqual(len(toks), 21, f"{rel} split apostrophe line incorrectly: {toks}")
            self.assertEqual(toks[3], "C1'")
            self.assertEqual(toks[19], "C1'")

        fs_py = _find_python_with(("freesasa",), ("freesasa-sasa",))
        if fs_py:
            fs_script = TOOLS_DIR / "structure" / "freesasa-sasa" / "run_freesasa.py"
            code = (
                f"import importlib.util\n"
                f"spec = importlib.util.spec_from_file_location('rf', {str(fs_script)!r})\n"
                f"rf = importlib.util.module_from_spec(spec); spec.loader.exec_module(rf)\n"
                f"assert rf._fmt_num(float('nan')) == 'NA'\n"
                f"assert rf._fmt_num(float('inf')) == 'NA'\n"
                f"assert rf._fmt_num(None) == 'NA'\n"
                f"assert rf._fmt_num(12.345) == '12.35'\n"
            )
            p = subprocess.run([fs_py, "-c", code], capture_output=True, text=True, check=False)
            self.assertEqual(p.returncode, 0, p.stderr or p.stdout)

    def test_pca_heatmap_zero_variance_writes_valid_json(self) -> None:
        pca_py = _find_python_with(("numpy", "pandas", "sklearn", "scipy", "matplotlib"), ("pca-heatmap",))
        if not pca_py:
            self.skipTest("pca-heatmap Pixi environment not installed.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            mat = w / "const.tsv"
            mat.write_text("gene\ts1\ts2\ts3\ts4\nG1\t5\t5\t5\t5\nG2\t0\t0\t0\t0\nG3\t1\t1\t1\t1\n", encoding="utf-8")
            out_json = w / "summary.json"
            env = os.environ.copy()
            env["PYTHONPATH"] = str(ROOT)
            env["MPLBACKEND"] = "Agg"
            p = subprocess.run(
                [
                    pca_py,
                    str(TOOLS_DIR / "analysis" / "pca-heatmap" / "plot_pca_heatmap.py"),
                    "--input", str(mat),
                    "--pca-out", str(w / "pca.png"),
                    "--heatmap-out", str(w / "heat.png"),
                    "--coords-out", str(w / "coords.tsv"),
                    "--summary-out", str(out_json),
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p.returncode, 0, p.stderr or p.stdout)
            raw = out_json.read_text(encoding="utf-8")
            self.assertNotIn("NaN", raw)
            self.assertNotIn("Infinity", raw)
            data = json.loads(raw)
            self.assertEqual(data["pc1_variance_pct"], 0.0)
            self.assertEqual(data["pc2_variance_pct"], 0.0)

    def test_dna_tools_preserve_n_coordinates_and_sdm_warns_terminal_primers(self) -> None:
        py = _find_python_with(("numpy", "matplotlib"), ("dca-coevolution", "seq-stats", "thermompnn"))
        if not py:
            self.skipTest("No python with numpy+matplotlib available.")
        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            n_cds = w / "n_cds.fasta"
            # Codon 1: ATG (M), Codon 2: NNN (X), Codon 3: GCT (A), Codon 4: TAA (*)
            n_cds.write_text(">n_cds\nATGNNNGCTTAA\n", encoding="utf-8")
            sdm_script = TOOLS_DIR / "dna-cloning" / "mutagenesis-primer-design" / "design_sdm.py"
            env = os.environ.copy()
            env["PYTHONPATH"] = str(ROOT)
            env["MPLBACKEND"] = "Agg"
            p = subprocess.run(
                [
                    py, str(sdm_script),
                    "--dna", str(n_cds),
                    "--primers-out", str(w / "sdm_primers.tsv"),
                    "--fasta-out", str(w / "mutant.fasta"),
                    "--plot-out", str(w / "sdm.png"),
                    "--summary-out", str(w / "sdm.json"),
                    "--mutations=A3V",
                    "--protocol=q5_back_to_back",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p.returncode, 0, p.stderr or p.stdout)
            rows = (w / "sdm_primers.tsv").read_text(encoding="utf-8").splitlines()
            self.assertIn("GCT", rows[1])
            # Terminal 12 bp CDS yields short/low-Tm primer and must NOT silently PASS
            self.assertIn("WARN_", rows[1])

            # scan_regulatory must preserve length when DNA contains N bases
            scan_script = TOOLS_DIR / "dna-cloning" / "promoter-terminator-scan" / "scan_regulatory.py"
            code = (
                f"import importlib.util\n"
                f"from pathlib import Path\n"
                f"spec = importlib.util.spec_from_file_location('sr', {str(scan_script)!r})\n"
                f"sr = importlib.util.module_from_spec(spec); spec.loader.exec_module(sr)\n"
                f"hdr, seq = sr._read_first_fasta(Path({str(n_cds)!r}))\n"
                f"assert seq == 'ATGNNNGCTTAA' and len(seq) == 12, repr(seq)\n"
            )
            p2 = subprocess.run([py, "-c", code], env=env, capture_output=True, text=True, check=False)
            self.assertEqual(p2.returncode, 0, p2.stderr or p2.stdout)


if __name__ == "__main__":
    unittest.main()
