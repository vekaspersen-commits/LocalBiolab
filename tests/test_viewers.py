"""Unit tests for localbiolab.viewers structure and alignment parsers."""

from __future__ import annotations

import struct
import tempfile
import unittest
import zlib
from pathlib import Path

from localbiolab.mol_viewer import prepare_structure_payload, render_structure_viewer_html
from localbiolab.viewers import decode_png_rgba, parse_alignment_file, parse_structure_file


def _make_png(w: int, h: int, rows_rgb: list[bytes]) -> bytes:
    def chunk(ctype: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + ctype + data + struct.pack(">I", zlib.crc32(ctype + data) & 0xFFFFFFFF)

    ihdr = struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)
    raw = b"".join(b"\x00" + r for r in rows_rgb)
    return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b"")


class ViewerParserTests(unittest.TestCase):
    def test_parse_mmcif_chains_ligands_and_apostrophe_atoms(self) -> None:
        cif_text = """data_demo
_struct.title 'Hemoglobin + Ligand Demo'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 0.0 0.0 0.0 12.5 1 ALA A CA 1
ATOM 2 C CA . GLY A 2 3.8 0.0 0.0 25.0 2 GLY A CA 1
ATOM 3 C CA B GLY A 2 9.9 9.9 9.9 99.0 2 GLY A CA 1
ATOM 4 N N . VAL B 5 0.0 4.0 0.0 10.0 5 VAL B N 1
ATOM 5 C CA . VAL B 5 2.0 4.0 0.0 30.0 5 VAL B CA 1
HETATM 6 FE FE . HEM A . 2.0 2.0 2.0 15.0 200 HEM A FE 1
HETATM 7 C C5' . HEM A . 3.2 2.0 2.0 18.0 200 HEM A C5' 1
HETATM 8 O O . HOH A . 9.0 9.0 9.0 40.0 300 HOH A O 1
"""
        with tempfile.TemporaryDirectory() as tmp:
            fp = Path(tmp) / "demo.cif"
            fp.write_text(cif_text, encoding="utf-8")
            res = parse_structure_file(fp)

        self.assertEqual(res["title"], "Hemoglobin + Ligand Demo")
        self.assertEqual(res["residue_count"], 3)
        self.assertEqual([c["id"] for c in res["chains"]], ["A", "B"])
        self.assertEqual([r["name"] for r in res["chains"][0]["residues"]], ["ALA", "GLY"])
        self.assertEqual(res["ligand_names"], ["HEM"])
        self.assertEqual(len(res["ligands"]), 2)
        self.assertEqual(res["ligands"][1]["atom"], "C5'")
        self.assertGreater(res["surface_area_a2"], 0.0)
        self.assertGreater(len(res["surface_atoms"]), 0)
        # Verify centroid centering: mean coordinate across 5 kept points is near (0,0,0).
        xs = [r["x"] for c in res["chains"] for r in c["residues"]] + [a["x"] for a in res["ligands"]]
        self.assertAlmostEqual(sum(xs), 0.0, places=2)

    def test_parse_pdb_stops_at_endmdl(self) -> None:
        pdb_text = """TITLE     DEMO PDB STRUCTURE
ATOM      1  CA  MET A   1       1.000   2.000   3.000  1.00 10.00           C
ATOM      2  CA  LYS A   2       4.800   2.000   3.000  1.00 20.00           C
HETATM    3  FE  HEM A 101       2.900   4.000   3.000  1.00 15.00          FE
HETATM    4  O   HOH A 201      12.000  12.000  12.000  1.00 40.00           O
ENDMDL
MODEL        2
ATOM      5  CA  MET A   1      99.000  99.000  99.000  1.00 10.00           C
ENDMDL
"""
        with tempfile.TemporaryDirectory() as tmp:
            fp = Path(tmp) / "demo.pdb"
            fp.write_text(pdb_text, encoding="utf-8")
            res = parse_structure_file(fp)

        self.assertEqual(res["title"], "DEMO PDB STRUCTURE")
        self.assertEqual(res["residue_count"], 2)
        self.assertEqual(len(res["ligands"]), 1)
        self.assertEqual(res["ligands"][0]["element"], "FE")
        self.assertGreater(res["surface_area_a2"], 0.0)
        self.assertEqual(len(res["surface_atoms"]), 2)
        self.assertEqual(len(res["centroid"]), 3)
        self.assertEqual(res["protein_bounds_min"], [1.0, 2.0, 3.0])
        self.assertEqual(res["protein_bounds_max"], [4.8, 2.0, 3.0])
        self.assertEqual(res["ligand_centroid"], [2.9, 4.0, 3.0])

    def test_parse_fasta_alignment_and_conservation(self) -> None:
        fasta_text = ">seq1 first\nMKT-A\n>seq2 second\nMKA-A\n>seq3 third\nMKT-G\n"
        with tempfile.TemporaryDirectory() as tmp:
            fp = Path(tmp) / "aligned.fasta"
            fp.write_text(fasta_text, encoding="utf-8")
            res = parse_alignment_file(fp)

        self.assertEqual(res["format"], "fasta")
        self.assertTrue(res["is_aligned"])
        self.assertEqual(res["total_sequences"], 3)
        self.assertEqual(res["total_columns"], 5)
        self.assertEqual(res["consensus"], "MKT-A")
        self.assertEqual(res["conservation"], [1.0, 1.0, 0.67, 0.0, 0.67])
        self.assertEqual(res["sequences"][0]["description"], "first")

        header_fasta = ">4HHB_1|Chains A, C|Hemoglobin subunit alpha|Homo sapiens (9606)\nVLSPADKTNVKAAWGKVGAH\n"
        with tempfile.TemporaryDirectory() as tmp:
            hf = Path(tmp) / "entry.fasta"
            hf.write_text(header_fasta, encoding="utf-8")
            hres = parse_alignment_file(hf)
        self.assertFalse(hres["is_aligned"])
        self.assertEqual(hres["sequences"][0]["id"], "4HHB_1|Chains")
        self.assertIn("Hemoglobin subunit alpha", hres["sequences"][0]["description"])

    def test_parse_stockholm_and_clustal_alignments(self) -> None:
        sto_text = """# STOCKHOLM 1.0
#=GF ID demo
seqA   MKT
seqB   MKT

seqA   -AA
seqB   -AG
//
"""
        aln_text = """CLUSTAL W (1.83) multiple sequence alignment

seqA      MKT-AA
seqB      MKT-AG
          *** *.
"""
        with tempfile.TemporaryDirectory() as tmp:
            sto = Path(tmp) / "hits.sto"
            sto.write_text(sto_text, encoding="utf-8")
            sto_res = parse_alignment_file(sto)
            self.assertEqual(sto_res["format"], "stockholm")
            self.assertEqual(sto_res["sequences"][0]["seq"], "MKT-AA")
            self.assertEqual(sto_res["consensus"], "MKT-AA")

            aln = Path(tmp) / "hits.aln"
            aln.write_text(aln_text, encoding="utf-8")
            aln_res = parse_alignment_file(aln)
            self.assertEqual(aln_res["format"], "clustal")
            self.assertEqual(aln_res["total_sequences"], 2)
            self.assertEqual(aln_res["sequences"][1]["seq"], "MKT-AG")

    def test_parse_sdf_and_mol2_with_explicit_bonds(self) -> None:
        sdf_text = (
            "Aspirin\n"
            "  LocalBiolab\n\n"
            "  3  2  0  0  0  0            999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0\n"
            "    1.4000    0.0000    0.0000 O   0  0  0  0\n"
            "    2.0000    0.8000    0.0000 H   0  0  0  0\n"
            "  1  2  1  0\n"
            "  2  3  1  0\n"
            "M  END\n$$$$\n"
        )
        mol2_text = (
            "@<TRIPOS>MOLECULE\n"
            "Linker\n"
            " 2 1 0 0 0\n"
            "SMALL\n"
            "@<TRIPOS>ATOM\n"
            "      1 C1          0.0000    0.0000    0.0000 C.ar      1 LIG1       0.0000\n"
            "      2 N1          1.3500    0.0000    0.0000 N.am      1 LIG1      -0.3000\n"
            "@<TRIPOS>BOND\n"
            "     1     1     2    am\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            sdf_p = Path(tmp) / "lig.sdf"
            sdf_p.write_text(sdf_text, encoding="utf-8")
            sdf_res = parse_structure_file(sdf_p)
            self.assertEqual(len(sdf_res["ligands"]), 2)
            self.assertEqual(sdf_res["bonds"], [[0, 1]])

            mol2_p = Path(tmp) / "lig.mol2"
            mol2_p.write_text(mol2_text, encoding="utf-8")
            mol2_res = parse_structure_file(mol2_p)
            self.assertEqual([a["element"] for a in mol2_res["ligands"]], ["C", "N"])
            self.assertEqual(mol2_res["bonds"], [[0, 1]])

            payload = prepare_structure_payload(mol2_p)
            self.assertEqual(payload["format"], "mol2")
            self.assertFalse(payload["has_polymer"])
            self.assertTrue(payload["has_ligand"])
            html = render_structure_viewer_html(
                run_id="r1",
                rel_path="node/lig.mol2",
                filename=payload["filename"],
                fmt=payload["format"],
                pose_labels=payload["pose_labels"],
                has_polymer=payload["has_polymer"],
                has_ligand=payload["has_ligand"],
            )
            self.assertIn('"defaultStyle": "stick"', html)
            self.assertIn('"defaultColor": "elem"', html)
            self.assertIn("if (!CFG.hasPolymer || a.hetflag)", html)

    def test_decode_png_rgba(self) -> None:
        png_bytes = _make_png(2, 2, [b"\xff\x00\x00\x00\xff\x00", b"\x00\x00\xff\xff\xff\xff"])
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "test.png"
            p.write_bytes(png_bytes)
            w, h, rgba = decode_png_rgba(p)
        self.assertEqual((w, h), (2, 2))
        self.assertEqual(len(rgba), 16)
        self.assertEqual(rgba[:4], b"\xff\x00\x00\xff")
        self.assertEqual(rgba[4:8], b"\x00\xff\x00\xff")
        self.assertEqual(rgba[8:12], b"\x00\x00\xff\xff")
        self.assertEqual(rgba[12:16], b"\xff\xff\xff\xff")

    def test_gromacs_atom_ligand_promoted_to_hetatm_with_elements(self) -> None:
        gmx_pdb = (
            "MODEL        1\n"
            "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00  0.00           C\n"
            "ATOM      2  C   LIG B 130      57.820  55.890  28.350  1.00  0.00            \n"
            "ATOM      3  O1  LIG B 130      55.660  54.050  29.290  1.00  0.00            \n"
            "ATOM      4  N   LIG B 130      56.530  56.090  29.020  1.00  0.00            \n"
            "ENDMDL\nEND\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "trajectory_movie.pdb"
            p.write_text(gmx_pdb, encoding="utf-8")
            payload = prepare_structure_payload(p)
        self.assertTrue(payload["has_polymer"])
        self.assertTrue(payload["has_ligand"])
        self.assertIn("ATOM      1  CA  ALA", payload["data"])
        self.assertIn("HETATM    2  C   LIG B 130", payload["data"])
        self.assertTrue(
            any(ln.startswith("HETATM") and ln.rstrip().endswith("O") for ln in payload["data"].splitlines())
        )
        self.assertTrue(
            any(ln.startswith("HETATM") and ln.rstrip().endswith("N") for ln in payload["data"].splitlines())
        )


if __name__ == "__main__":
    unittest.main()
