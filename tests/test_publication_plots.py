"""End-to-end tests for publication-grade plots, vector SVG export, and standalone reproduction scripts."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = ROOT / "tools"
ENVS_DIR = Path.home() / ".local" / "share" / "localbiolab" / "envs"


def _find_tool_python(tool_id: str, required_modules: tuple[str, ...]) -> str | None:
    """Return an interpreter capable of running *tool_id* and its standalone plot script."""
    candidates = [
        ENVS_DIR / tool_id / ".pixi" / "envs" / "default" / "bin" / "python",
        ENVS_DIR / tool_id / "prefix" / "bin" / "python",
        Path(sys.executable),
    ]
    probe = "; ".join(f"import {mod}" for mod in required_modules)
    for py in candidates:
        if not py.exists():
            continue
        res = subprocess.run(
            [str(py), "-c", probe],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0:
            return str(py)
    return None


def _run_standalone_repro(
    testcase: unittest.TestCase,
    tool_py: str,
    src_dir: Path,
    script_name: str,
    expected_stem: str,
) -> None:
    """Copy data files + script to a fresh directory with PYTHONPATH='' and run it standalone."""
    script_src = src_dir / script_name
    testcase.assertTrue(script_src.is_file(), f"Missing standalone script: {script_src}")
    script_text = script_src.read_text(encoding="utf-8")
    testcase.assertNotIn("localbiolab", script_text)

    with tempfile.TemporaryDirectory() as repro_tmp:
        repro_dir = Path(repro_tmp)
        for item in src_dir.iterdir():
            if item.is_file() and item.suffix.lower() not in {".png", ".svg"}:
                shutil.copy2(item, repro_dir / item.name)

        env = os.environ.copy()
        env["PYTHONPATH"] = ""
        env["MPLBACKEND"] = "Agg"
        proc = subprocess.run(
            [tool_py, str(repro_dir / script_name)],
            cwd=str(repro_dir),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        testcase.assertEqual(
            proc.returncode,
            0,
            f"Standalone script {script_name} failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        png_out = repro_dir / f"{expected_stem}.png"
        svg_out = repro_dir / f"{expected_stem}.svg"
        testcase.assertTrue(png_out.is_file() and png_out.stat().st_size > 1000)
        testcase.assertEqual(png_out.read_bytes()[:4], b"\x89PNG")
        testcase.assertTrue(svg_out.is_file() and "<svg" in svg_out.read_text(encoding="utf-8")[:512])


class PublicationPlotTests(unittest.TestCase):
    def _run_tool_script(self, tool_py: str, script_path: Path, args: list[str]) -> None:
        env = os.environ.copy()
        prev = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{ROOT}{os.pathsep}{prev}" if prev else str(ROOT)
        env["MPLBACKEND"] = "Agg"
        proc = subprocess.run(
            [tool_py, str(script_path), *args],
            cwd=str(ROOT),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"{script_path.name} failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )

    def test_dca_coevolution_plots_pdb_validation_and_standalone_scripts(self) -> None:
        tool_py = _find_tool_python("dca-coevolution", ("numpy", "matplotlib"))
        if not tool_py:
            self.skipTest("No Python environment with numpy+matplotlib available for dca-coevolution")

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            msa_path = out_dir / "toy.afa"
            pdb_path = out_dir / "toy.pdb"

            # 24-position MSA with clear covariation between (3, 18) and (5, 20)
            aa_pairs = [("A", "V"), ("C", "W"), ("D", "K"), ("E", "R"), ("F", "Y")]
            lines: list[str] = []
            base = list("MKTAYIAKQRQISFVKSHFSRQLE")
            for idx in range(30):
                seq = list(base)
                a1, b1 = aa_pairs[idx % len(aa_pairs)]
                a2, b2 = aa_pairs[(idx * 2 + 1) % len(aa_pairs)]
                seq[2] = a1
                seq[17] = b1
                seq[4] = a2
                seq[19] = b2
                if idx % 7 == 0:
                    seq[10] = "L" if seq[10] != "L" else "I"
                lines.append(f">seq_{idx:02d}\n{''.join(seq)}\n")
            msa_path.write_text("".join(lines), encoding="utf-8")

            # Synthetic 24-residue CA trace bringing residues 3 & 18 close (< 12 A) and 5 & 20 apart
            pdb_lines: list[str] = []
            for pos, aa in enumerate(base, start=1):
                if pos == 3:
                    x, y, z = 10.0, 0.0, 0.0
                elif pos == 18:
                    x, y, z = 14.5, 1.0, 0.0
                else:
                    x, y, z = pos * 3.8, (pos % 3) * 1.5, 0.0
                pdb_lines.append(
                    f"ATOM  {pos:5d}  CA  ALA A{pos:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 50.00           C\n"
                )
            pdb_lines.append("END\n")
            pdb_path.write_text("".join(pdb_lines), encoding="utf-8")

            couplings_tsv = out_dir / "dca_top_couplings.tsv"
            heatmap_png = out_dir / "dca_coupling_matrix.png"
            contact_png = out_dir / "dca_contact_map.png"
            hubs_tsv = out_dir / "dca_hubs.tsv"
            summary_json = out_dir / "dca_summary.json"

            self._run_tool_script(
                tool_py,
                TOOLS_DIR / "analysis" / "dca-coevolution" / "analyze.py",
                [
                    "--alignment", str(msa_path),
                    "--reference-structure", str(pdb_path),
                    "--couplings-out", str(couplings_tsv),
                    "--heatmap-out", str(heatmap_png),
                    "--contact-map-out", str(contact_png),
                    "--hubs-out", str(hubs_tsv),
                    "--summary-out", str(summary_json),
                    "--min-sep", "4",
                    "--top-pairs", "25",
                    "--pdb-cutoff", "16.0",
                ],
            )

            self.assertTrue(heatmap_png.is_file())
            self.assertTrue((out_dir / "dca_coupling_matrix.svg").is_file())
            self.assertTrue(contact_png.is_file())
            self.assertTrue((out_dir / "dca_contact_map.svg").is_file())
            self.assertTrue((out_dir / "dca_full_matrix.tsv").is_file())
            self.assertTrue((out_dir / "dca_native_contacts.tsv").is_file())

            header = couplings_tsv.read_text(encoding="utf-8").splitlines()[0]
            self.assertIn("pdb_distance_a", header)
            self.assertIn("contact_status", header)

            summary = json.loads(summary_json.read_text(encoding="utf-8"))
            self.assertIn("ppv_top_l", summary)

            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_dca_coupling_matrix.py", "dca_coupling_matrix"
            )
            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_dca_contact_map.py", "dca_contact_map"
            )

    def test_shannon_entropy_plot_and_standalone_script(self) -> None:
        tool_py = _find_tool_python("shannon-entropy", ("numpy", "matplotlib"))
        if not tool_py:
            self.skipTest("No Python environment with numpy+matplotlib available for shannon-entropy")

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            msa_path = out_dir / "msa.afa"
            seqs = [
                "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE",
                "MKTAYIAKPRQISFVKSKFSRQLEDRLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE",
                "MKTVYIAKQRQISLVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE",
                "MKTAYIAKQRQISFVKSNFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE",
            ]
            msa_path.write_text(
                "".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs)),
                encoding="utf-8",
            )
            table_out = out_dir / "shannon_conservation.tsv"
            plot_out = out_dir / "shannon_entropy.png"
            summary_out = out_dir / "shannon_summary.json"

            self._run_tool_script(
                tool_py,
                TOOLS_DIR / "analysis" / "shannon-entropy" / "analyze.py",
                [
                    "--alignment", str(msa_path),
                    "--table-out", str(table_out),
                    "--plot-out", str(plot_out),
                    "--summary-out", str(summary_out),
                    "--color-scheme", "sequence_regions",
                ],
            )
            self.assertTrue(plot_out.is_file())
            self.assertTrue((out_dir / "shannon_entropy.svg").is_file())
            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_shannon_entropy.py", "shannon_entropy"
            )

    def test_seq_stats_histogram_and_standalone_script(self) -> None:
        tool_py = _find_tool_python("seq-stats", ("numpy", "matplotlib"))
        if not tool_py:
            self.skipTest("No Python environment with numpy+matplotlib available for seq-stats")

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            fasta_path = out_dir / "seqs.fasta"
            lengths = [18, 22, 27, 29, 31, 33, 34, 35, 36, 38, 42, 48, 55]
            fasta_path.write_text(
                "".join(f">seq_{i}\n{'M' + 'A' * (ln - 1)}\n" for i, ln in enumerate(lengths)),
                encoding="utf-8",
            )
            bins_out = out_dir / "length_bins.tsv"
            stats_out = out_dir / "sequence_stats.tsv"
            plot_out = out_dir / "seq_stats_distribution.png"
            summary_out = out_dir / "stats_summary.json"

            self._run_tool_script(
                tool_py,
                TOOLS_DIR / "sequence-qc" / "seq-stats" / "stats.py",
                [
                    "--in", str(fasta_path),
                    "--bins-out", str(bins_out),
                    "--stats-out", str(stats_out),
                    "--plot-out", str(plot_out),
                    "--summary-out", str(summary_out),
                    "--lower-bound", "25",
                    "--upper-bound", "45",
                ],
            )
            self.assertTrue(plot_out.is_file())
            self.assertTrue((out_dir / "seq_stats_distribution.svg").is_file())
            self.assertTrue((out_dir / "sequence_lengths.tsv").is_file())
            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_seq_stats_distribution.py", "seq_stats_distribution"
            )

    def test_volcano_plot_and_standalone_scripts(self) -> None:
        tool_py = _find_tool_python("volcano-plot", ("numpy", "pandas", "matplotlib"))
        if not tool_py:
            self.skipTest("No Python environment with numpy+pandas+matplotlib available for volcano-plot")

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            de_tsv = out_dir / "de_results.tsv"
            de_tsv.write_text(
                "gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj\n"
                "CAT\t850\t2.45\t1.2e-7\t8.4e-6\n"
                "HSPA1A\t620\t2.10\t4.5e-6\t2.1e-4\n"
                "E2F1\t510\t-2.20\t2.8e-6\t1.6e-4\n"
                "TP53\t740\t-1.85\t9.1e-5\t3.2e-3\n"
                "HMOX1\t340\t1.65\t0.32\t0.48\n"
                "SOD2\t410\t0.35\t1.0e-4\t4.0e-3\n"
                "GAPDH\t1200\t0.10\t0.72\t0.85\n"
                "ACTB\t1100\t-0.08\t0.81\t0.90\n",
                encoding="utf-8",
            )
            volcano_out = out_dir / "volcano_plot.png"
            ma_out = out_dir / "ma_plot.png"
            hits_out = out_dir / "volcano_top_hits.tsv"
            summary_out = out_dir / "volcano_summary.json"

            self._run_tool_script(
                tool_py,
                TOOLS_DIR / "analysis" / "volcano-plot" / "plot_volcano.py",
                [
                    "--input", str(de_tsv),
                    "--volcano-out", str(volcano_out),
                    "--ma-out", str(ma_out),
                    "--hits-out", str(hits_out),
                    "--summary-out", str(summary_out),
                ],
            )
            self.assertTrue(volcano_out.is_file())
            self.assertTrue((out_dir / "volcano_plot.svg").is_file())
            self.assertTrue(ma_out.is_file())
            self.assertTrue((out_dir / "ma_plot.svg").is_file())
            self.assertTrue((out_dir / "volcano_data.tsv").is_file())

            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_volcano_plot.py", "volcano_plot"
            )
            _run_standalone_repro(
                self, tool_py, out_dir, "reproduce_ma_plot.py", "ma_plot"
            )


if __name__ == "__main__":
    unittest.main()
