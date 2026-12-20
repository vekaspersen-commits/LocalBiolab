"""Mocked integration tests for RCSB PDB and EMBL-EBI jackhmmer online adapters."""

from __future__ import annotations

import gzip
import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, Mock, patch

ROOT = Path(__file__).resolve().parent.parent


def _load_adapter(rel_path: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(f"test_mod_{path.parent.name}", path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _resp(
    status_code: int = 200,
    text: str = "",
    json_data: dict | list | None = None,
    content: bytes | None = None,
) -> Mock:
    mock = Mock()
    mock.status_code = status_code
    mock.text = text
    mock.content = content if content is not None else text.encode("utf-8")
    if json_data is not None:
        mock.json.return_value = json_data
    return mock


class OnlineAdaptersTests(unittest.TestCase):
    def test_rcsb_pdb_adapter_downloads_single_sequence_and_structure(self) -> None:
        adapter = _load_adapter("tools/data-input/rcsb-pdb-fetch/adapter.py")
        fasta_body = ">4HHB_1|Chain A\nMVLSPAD\n>4HHB_2|Chain B\nMVHLTPE\n"
        cif_body = "data_4HHB\n_entry.id 4HHB\n"

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            outputs = {"sequence": tmp_path / "entry.fasta", "structure": tmp_path / "structure.cif"}
            with patch("requests.get", side_effect=[_resp(200, fasta_body), _resp(200, cif_body)]):
                meta = adapter.run({}, outputs, {"pdb_id": "4hhb", "structure_format": "cif", "chain_index": 2}, {})
            self.assertEqual(meta["pdb_id"], "4HHB")
            self.assertEqual(meta["total_chains"], 2)
            self.assertEqual(meta["selected_header"], "4HHB_2|Chain B")
            self.assertEqual(outputs["sequence"].read_text(encoding="utf-8"), ">4HHB_2|Chain B\nMVHLTPE\n")
            self.assertEqual(outputs["structure"].read_text(encoding="utf-8"), cif_body)

    def test_rcsb_pdb_adapter_sorts_unordered_fasta_entities_deterministically(self) -> None:
        adapter = _load_adapter("tools/data-input/rcsb-pdb-fetch/adapter.py")
        unordered_fasta = ">9N8Q_2|Chain B|Light chain\nDIQMTQS\n>9N8Q_1|Chain A|Heavy chain\nEVQLVES\n"
        cif_body = "data_9N8Q\n_entry.id 9N8Q\n"

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            outputs = {"sequence": tmp_path / "entry.fasta", "structure": tmp_path / "structure.cif"}
            with patch("requests.get", side_effect=[_resp(200, unordered_fasta), _resp(200, cif_body)]):
                meta = adapter.run({}, outputs, {"pdb_id": "9n8q", "structure_format": "cif", "chain_index": 1}, {})
            self.assertEqual(meta["total_chains"], 2)
            self.assertEqual(meta["selected_header"], "9N8Q_1|Chain A|Heavy chain")
            self.assertEqual(
                outputs["sequence"].read_text(encoding="utf-8"),
                ">9N8Q_1|Chain A|Heavy chain\nEVQLVES\n",
            )

    def test_rcsb_pdb_adapter_rejects_bad_id_and_404(self) -> None:
        adapter = _load_adapter("tools/data-input/rcsb-pdb-fetch/adapter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            outputs = {"sequence": tmp_path / "entry.fasta", "structure": tmp_path / "structure.cif"}
            with self.assertRaises(ValueError):
                adapter.run({}, outputs, {"pdb_id": "TOO_LONG"}, {})
            with patch("requests.get", return_value=_resp(404, "Not Found")):
                with self.assertRaises(RuntimeError):
                    adapter.run({}, outputs, {"pdb_id": "9ZZZ"}, {})

    def test_jackhmmer_adapter_submits_polls_and_downloads_all_outputs(self) -> None:
        adapter = _load_adapter("tools/homology/jackhmmer/adapter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.fasta"
            query.write_text(">4HHB_1\nMVLSPAD\n", encoding="utf-8")
            outputs = {
                "hits_fasta": tmp_path / "hits.fasta",
                "alignment": tmp_path / "alignment.sto",
                "hits_table": tmp_path / "hits.tsv",
            }
            get_side_effects = [
                _resp(200, json_data={"id": "job-root", "iteration": 0, "next_job_id": "job-iter1"}),
                _resp(200, json_data={"id": "job-iter1", "iteration": 1, "next_job_id": None}),
                _resp(200, json_data={"status": "PENDING"}),
                _resp(200, json_data={"id": "job-iter1", "iteration": 1, "next_job_id": None}),
                _resp(200, json_data={"status": "SUCCESS"}),
                _resp(200, json_data={"id": "job-iter1", "iteration": 1, "next_job_id": None}),
                _resp(
                    200,
                    json_data=[
                        {"format": "fullfasta", "status": "NOT_GENERATED"},
                        {"format": "stockholm", "status": "AVAILABLE"},
                        {"format": "tsv", "status": "NOT_GENERATED"},
                    ],
                ),
                _resp(
                    200,
                    json_data=[
                        {"format": "fullfasta", "status": "AVAILABLE"},
                        {"format": "stockholm", "status": "AVAILABLE"},
                        {"format": "tsv", "status": "NOT_GENERATED"},
                    ],
                ),
                _resp(200, content=gzip.compress(b">hit1\nMVLSPAD\n")),
                _resp(200, content=gzip.compress(b"# STOCKHOLM 1.0\nhit1 MVLSPAD\n//\n")),
                _resp(
                    200,
                    json_data=[
                        {"format": "fullfasta", "status": "AVAILABLE"},
                        {"format": "stockholm", "status": "AVAILABLE"},
                        {"format": "tsv", "status": "AVAILABLE"},
                    ],
                ),
                _resp(200, text="target\tevalue\nhit1\t1e-10\n"),
            ]
            post_side_effects = [
                _resp(200, json_data={"id": "job-root"}),
                _resp(204),
                _resp(204),
            ]
            with (
                patch("requests.post", side_effect=post_side_effects) as mock_post,
                patch("requests.get", side_effect=get_side_effects),
                patch("time.sleep"),
            ):
                meta = adapter.run(
                    {"query": query},
                    outputs,
                    {
                        "database": "uniprotkb",
                        "cutoff_mode": "evalue",
                        "evalue": 1e-5,
                        "dom_evalue": 0.5,
                        "inc_evalue": 1e-4,
                        "inc_dom_evalue": 0.02,
                        "gap_open": 0.03,
                        "gap_extend": 0.5,
                        "scoring_matrix": "BLOSUM90",
                        "iterations": 4,
                        "poll_interval_s": 1,
                    },
                    {},
                )
            sent_payload = mock_post.call_args_list[0].kwargs["json"]
            self.assertEqual(sent_payload["database"], "uniprot")
            self.assertEqual(sent_payload["E"], 1e-5)
            self.assertEqual(sent_payload["domE"], 0.5)
            self.assertEqual(sent_payload["incE"], 1e-4)
            self.assertEqual(sent_payload["incdomE"], 0.02)
            self.assertEqual(sent_payload["popen"], 0.03)
            self.assertEqual(sent_payload["pextend"], 0.5)
            self.assertEqual(sent_payload["mx"], "BLOSUM90")
            self.assertEqual(sent_payload["iterations"], 4)
            self.assertEqual(sent_payload["threshold"], "evalue")
            self.assertEqual(sent_payload["input_type"], "sequence")
            self.assertEqual(meta["job_id"], "job-iter1")
            self.assertIn(">hit1", outputs["hits_fasta"].read_text(encoding="utf-8"))
            self.assertIn("STOCKHOLM", outputs["alignment"].read_text(encoding="utf-8"))
            self.assertIn("1e-10", outputs["hits_table"].read_text(encoding="utf-8"))

    def test_jackhmmer_adapter_bitscore_cutoff_payload(self) -> None:
        adapter = _load_adapter("tools/homology/jackhmmer/adapter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.fasta"
            query.write_text(">q\nMVL\n", encoding="utf-8")
            outputs = {
                "hits_fasta": tmp_path / "hits.fasta",
                "alignment": tmp_path / "alignment.sto",
                "hits_table": tmp_path / "hits.tsv",
            }
            get_side_effects = [
                _resp(200, json_data={"id": "job-bit", "iteration": 1, "next_job_id": None}),
                _resp(200, json_data={"status": "SUCCESS"}),
                _resp(
                    200,
                    json_data=[
                        {"format": "fullfasta", "status": "AVAILABLE"},
                        {"format": "stockholm", "status": "AVAILABLE"},
                        {"format": "tsv", "status": "AVAILABLE"},
                    ],
                ),
                _resp(200, text=">h\nMVL\n"),
                _resp(200, text="# STOCKHOLM 1.0\n//\n"),
                _resp(200, text="t\ts\n"),
            ]
            with (
                patch("requests.post", return_value=_resp(200, json_data={"id": "job-bit"})) as mock_post,
                patch("requests.get", side_effect=get_side_effects),
            ):
                adapter.run(
                    {"query": query},
                    outputs,
                    {
                        "cutoff_mode": "bitscore",
                        "bitscore_t": 12.0,
                        "bitscore_dom_t": 9.0,
                        "bitscore_inc_t": 30.0,
                        "bitscore_inc_dom_t": 25.0,
                        "iterations": 1,
                    },
                    {},
                )
            sent_payload = mock_post.call_args.kwargs["json"]
            self.assertEqual(sent_payload["threshold"], "bitscore")
            self.assertEqual(sent_payload["T"], 12.0)
            self.assertEqual(sent_payload["domT"], 9.0)
            self.assertEqual(sent_payload["incT"], 30.0)
            self.assertEqual(sent_payload["incdomT"], 25.0)
            self.assertNotIn("E", sent_payload)

    def test_jackhmmer_adapter_raises_on_failed_job(self) -> None:
        adapter = _load_adapter("tools/homology/jackhmmer/adapter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.fasta"
            query.write_text(">q\nMVL\n", encoding="utf-8")
            outputs = {
                "hits_fasta": tmp_path / "hits.fasta",
                "alignment": tmp_path / "alignment.sto",
                "hits_table": tmp_path / "hits.tsv",
            }
            get_side_effects = [
                _resp(200, json_data={"id": "job-fail", "iteration": 1, "next_job_id": None}),
                _resp(200, json_data={"status": "FAILURE"}),
            ]
            with (
                patch("requests.post", return_value=_resp(200, json_data={"id": "job-fail"})),
                patch("requests.get", side_effect=get_side_effects),
            ):
                with self.assertRaises(RuntimeError):
                    adapter.run({"query": query}, outputs, {}, {})

    def test_jackhmmer_adapter_retries_transient_503_and_fails_on_root_error(self) -> None:
        adapter = _load_adapter("tools/homology/jackhmmer/adapter.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.fasta"
            query.write_text(">q\nMVLSPAD\n", encoding="utf-8")
            outputs = {
                "hits_fasta": tmp_path / "hits.fasta",
                "alignment": tmp_path / "alignment.sto",
                "hits_table": tmp_path / "hits.tsv",
            }
            # Transient 503 during polling followed by SUCCESS + downloads
            get_ok = [
                _resp(503, text="Service Unavailable"),
                _resp(200, json_data={"id": "job-r1", "iteration": 1, "next_job_id": None}),
                _resp(200, json_data={"status": "SUCCESS"}),
                _resp(
                    200,
                    json_data=[
                        {"format": "fullfasta", "status": "AVAILABLE"},
                        {"format": "stockholm", "status": "AVAILABLE"},
                        {"format": "tsv", "status": "AVAILABLE"},
                    ],
                ),
                _resp(200, text=">hit\nMVLSPAD\n"),
                _resp(200, text="# STOCKHOLM 1.0\nhit MVLSPAD\n//\n"),
                _resp(200, text="t\ts\n"),
            ]
            with (
                patch("requests.post", return_value=_resp(200, json_data={"id": "job-r1"})),
                patch("requests.get", side_effect=get_ok),
                patch("time.sleep"),
            ):
                meta = adapter.run({"query": query}, outputs, {"iterations": 1}, {})
            self.assertEqual(meta["job_id"], "job-r1")

            # Iteration-0 FAILURE must fail immediately without waiting for timeout
            with (
                patch("requests.post", return_value=_resp(200, json_data={"id": "job-root-fail"})),
                patch(
                    "requests.get",
                    return_value=_resp(
                        200,
                        json_data={
                            "id": "job-root-fail",
                            "iteration": 0,
                            "next_job_id": None,
                            "task": {"status": "FAILURE"},
                        },
                    ),
                ),
            ):
                with self.assertRaises(RuntimeError):
                    adapter.run({"query": query}, outputs, {"timeout_s": 60}, {})

    def test_online_adapters_honor_cancel_and_guard_non_json(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.fasta"
            query.write_text(">q\nATGGCCATTTAA\n", encoding="utf-8")
            pdb = tmp_path / "query.pdb"
            pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 50.00           C\nEND\n", encoding="utf-8")

            for rel_path, in_map, out_map in [
                (
                    "tools/homology/jackhmmer/adapter.py",
                    {"query": query},
                    {"hits_fasta": tmp_path / "h.fa", "alignment": tmp_path / "a.sto", "hits_table": tmp_path / "h.tsv"},
                ),
                (
                    "tools/homology/blast-dna/adapter.py",
                    {"query_dna": query},
                    {"hits_table": tmp_path / "b.tsv", "hits_fasta": tmp_path / "b.fa", "summary_report": tmp_path / "b.json"},
                ),
                (
                    "tools/structure/foldseek-search/adapter.py",
                    {"query_structure": pdb},
                    {"hits_table": tmp_path / "f.tsv", "summary_report": tmp_path / "f.json"},
                ),
            ]:
                adapter = _load_adapter(rel_path)
                with patch("requests.post") as mock_post:
                    with self.assertRaisesRegex(RuntimeError, "cancelled"):
                        adapter.run(in_map, out_map, {}, {"is_cancelled": lambda: True})
                    mock_post.assert_not_called()

            # Non-JSON HTML error page must raise clean RuntimeError (not JSONDecodeError)
            bad_json_resp = MagicMock(status_code=200, text="<html>502 Bad Gateway</html>")
            bad_json_resp.json.side_effect = ValueError("No JSON object could be decoded")
            fs_adapter = _load_adapter("tools/structure/foldseek-search/adapter.py")
            with patch("requests.post", return_value=bad_json_resp):
                with self.assertRaisesRegex(RuntimeError, "non-JSON"):
                    fs_adapter.run(
                        {"query_structure": pdb},
                        {"hits_table": tmp_path / "f.tsv", "summary_report": tmp_path / "f.json"},
                        {},
                        {},
                    )
            jh_adapter = _load_adapter("tools/homology/jackhmmer/adapter.py")
            with patch("requests.post", return_value=bad_json_resp):
                with self.assertRaisesRegex(RuntimeError, "non-JSON"):
                    jh_adapter.run(
                        {"query": query},
                        {"hits_fasta": tmp_path / "h.fa", "alignment": tmp_path / "a.sto", "hits_table": tmp_path / "h.tsv"},
                        {},
                        {},
                    )

    def test_uniprot_fetch_accession_and_search_modes(self) -> None:
        from localbiolab.compiler import validate_graph
        from localbiolab.registry import ToolRegistry

        adapter = _load_adapter("tools/data-input/uniprot-fetch/adapter.py")
        gfp_entry = {
            "primaryAccession": "P42212",
            "uniProtkbId": "GFP_AEQVI",
            "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "proteinDescription": {
                "recommendedName": {
                    "fullName": {"value": "Green fluorescent protein"},
                    "ecNumbers": [{"value": "1.13.12.-"}],
                }
            },
            "genes": [{"geneName": {"value": "GFP"}}],
            "organism": {"scientificName": "Aequorea victoria", "taxonId": 6100},
            "sequence": {"value": "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKL", "length": 42},
            "uniProtKBCrossReferences": [
                {
                    "database": "PDB",
                    "id": "2B3P",
                    "properties": [{"key": "Resolution", "value": "2.60 A"}],
                },
                {
                    "database": "PDB",
                    "id": "1EMA",
                    "properties": [{"key": "Resolution", "value": "1.90 A"}],
                },
            ],
        }
        p53_entry = {
            "primaryAccession": "P04637",
            "uniProtkbId": "P53_HUMAN",
            "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "proteinDescription": {
                "recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}
            },
            "genes": [{"geneName": {"value": "TP53"}}],
            "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
            "sequence": {"value": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDD", "length": 42},
        }
        sample_pdb = "HEADER    MOCK PDB\nATOM      1  CA  MET A   1       1.000   2.000   3.000  1.00 95.00           C\nEND\n"

        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            outputs = {
                "sequence": tp / "uniprot_primary.fasta",
                "sequences": tp / "uniprot_entries.fasta",
                "structure": tp / "uniprot_structure.pdb",
                "metadata_table": tp / "uniprot_metadata.tsv",
                "entry_json": tp / "uniprot_summary.json",
            }

            # 1. Accession mode (comma-separated) + auto_alphafold_first PDB fetch
            with patch(
                "requests.get",
                side_effect=[
                    _resp(200, json_data=gfp_entry),
                    _resp(200, json_data=p53_entry),
                    _resp(
                        200,
                        json_data=[
                            {
                                "entryId": "AF-P42212-F1",
                                "latestVersion": 6,
                                "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P42212-F1-model_v6.pdb",
                            }
                        ],
                    ),
                    _resp(200, text=sample_pdb),
                ],
            ) as mock_get:
                meta = adapter.run(
                    {},
                    outputs,
                    {"fetch_mode": "accession", "accession_or_query": "P42212, P04637"},
                    {},
                )
            self.assertEqual(meta["entries_fetched"], 2)
            self.assertEqual(meta["accessions"], ["P42212", "P04637"])
            self.assertTrue(meta["structure"]["downloaded"])
            self.assertEqual(meta["structure"]["source"], "alphafold_db")
            self.assertIn("HEADER    MOCK PDB", outputs["structure"].read_text(encoding="utf-8"))
            self.assertIn("P42212", outputs["sequence"].read_text(encoding="utf-8"))
            self.assertNotIn("P04637", outputs["sequence"].read_text(encoding="utf-8"))
            all_txt = outputs["sequences"].read_text(encoding="utf-8")
            self.assertIn("sp|P42212|GFP_AEQVI", all_txt)
            self.assertIn("sp|P04637|P53_HUMAN", all_txt)
            tsv_txt = outputs["metadata_table"].read_text(encoding="utf-8")
            self.assertIn("Aequorea victoria", tsv_txt)
            self.assertIn("1.13.12.-", tsv_txt)
            self.assertIn("1EMA", tsv_txt)
            self.assertIn("P42212.json", mock_get.call_args_list[0].args[0])

            # 1b. auto_pdb_first picks highest-resolution PDB cross-reference (1EMA at 1.90 A over 2B3P at 2.60 A)
            with patch(
                "requests.get",
                side_effect=[
                    _resp(200, json_data=gfp_entry),
                    _resp(200, text=sample_pdb),
                ],
            ) as mock_pdb:
                pdb_meta = adapter.run(
                    {},
                    outputs,
                    {
                        "fetch_mode": "accession",
                        "accession_or_query": "P42212",
                        "structure_source": "auto_pdb_first",
                    },
                    {},
                )
            self.assertEqual(pdb_meta["structure"]["source"], "rcsb_pdb")
            self.assertEqual(pdb_meta["structure"]["pdb_id"], "1EMA")
            self.assertIn("1EMA.pdb", mock_pdb.call_args_list[1].args[0])

            # 2. Search mode injects reviewed:true and skips structure download when structure_source=none
            with patch(
                "requests.get",
                return_value=_resp(200, json_data={"results": [p53_entry]}),
            ) as mock_search:
                smeta = adapter.run(
                    {},
                    outputs,
                    {
                        "fetch_mode": "search",
                        "accession_or_query": "gene:TP53 AND organism_id:9606",
                        "structure_source": "none",
                        "reviewed_only": True,
                        "max_results": 10,
                    },
                    {},
                )
            self.assertEqual(smeta["entries_fetched"], 1)
            self.assertFalse(smeta["structure"]["downloaded"])
            q_sent = mock_search.call_args.kwargs["params"]["query"]
            self.assertIn("reviewed:true", q_sent)

            # 3. Invalid accession rejected cleanly
            with self.assertRaises(ValueError):
                adapter.run(
                    {},
                    outputs,
                    {"fetch_mode": "accession", "accession_or_query": "bad/id!"},
                    {},
                )

        # 4. Graph wiring compatibility: uniprot-fetch -> jackhmmer + cd-hit + thermompnn (.pdb)
        registry = ToolRegistry.discover([ROOT / "tools"])
        preset = {
            "schema_version": "1.0",
            "metadata": {"name": "UniProt to Homologs & Stability", "description": "test"},
            "nodes": [
                {"id": "up", "tool_id": "uniprot-fetch"},
                {"id": "jh", "tool_id": "jackhmmer"},
                {"id": "cdh", "tool_id": "cd-hit"},
                {"id": "tmpnn", "tool_id": "thermompnn"},
            ],
            "edges": [
                {"from_node": "up", "from_port": "sequence", "to_node": "jh", "to_port": "query"},
                {"from_node": "up", "from_port": "sequences", "to_node": "cdh", "to_port": "sequences"},
                {"from_node": "up", "from_port": "structure", "to_node": "tmpnn", "to_port": "structure"},
            ],
        }
        self.assertEqual(len(validate_graph(preset, registry)), 4)


if __name__ == "__main__":
    unittest.main()
