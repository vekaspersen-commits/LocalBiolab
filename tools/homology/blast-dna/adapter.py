"""Online NCBI QBlast API adapter for blastn and blastx."""

from __future__ import annotations

import csv
import json
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import requests

_QBLAST_URL = "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi"
_COLS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "stitle",
]


def _check_cancelled(is_cancelled: Any) -> None:
    if callable(is_cancelled) and is_cancelled():
        raise RuntimeError("Run cancelled by user.")


def _sleep_cancellable(seconds: float, is_cancelled: Any) -> None:
    remaining = max(0.0, float(seconds))
    while remaining > 0.0:
        _check_cancelled(is_cancelled)
        step = min(1.0, remaining)
        time.sleep(step)
        remaining -= step
    _check_cancelled(is_cancelled)


def _txt(elem: ET.Element, tag: str, default: str = "") -> str:
    node = elem.find(tag)
    return node.text.strip() if node is not None and node.text else default


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Submit query DNA FASTA to NCBI QBlast, poll until READY, and export hits TSV + FASTA."""
    query_path = inputs["query_dna"]
    table_out = outputs["hits_table"]
    fasta_out = outputs["hits_fasta"]
    summary_out = outputs["summary_report"]
    for p in (table_out, fasta_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    program = "blastx" if str(params.get("program", "blastn")) == "blastx" else "blastn"
    default_db = "swissprot" if program == "blastx" else "core_nt"
    database = str(params.get("database", default_db))
    if program == "blastx" and database in {"core_nt", "nt", "refseq_rna"}:
        database = "swissprot"
    elif program == "blastn" and database in {"swissprot", "pdb"}:
        database = "core_nt"

    evalue = float(params.get("evalue", 0.001))
    max_hits = int(params.get("max_hits", 50))
    poll_s = max(2, int(params.get("poll_interval_s", 8)))
    timeout_s = max(30, int(params.get("timeout_s", 600)))
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)

    query_text = query_path.read_text(encoding="utf-8", errors="replace")
    if progress:
        progress(f"Submitting {query_path.name} to NCBI QBlast ({program} vs {database})...")

    put_resp = requests.post(
        _QBLAST_URL,
        data={
            "CMD": "Put",
            "PROGRAM": program,
            "DATABASE": database,
            "QUERY": query_text,
            "EXPECT": str(evalue),
            "HITLIST_SIZE": str(max(1, max_hits)),
            "FORMAT_TYPE": "XML",
        },
        timeout=60,
    )
    if put_resp.status_code >= 400:
        raise RuntimeError(f"NCBI QBlast Put failed (HTTP {put_resp.status_code}).")

    m_rid = re.search(r"RID = ([A-Z0-9]+)", put_resp.text)
    if not m_rid:
        raise RuntimeError("NCBI QBlast response did not return a valid RID.")
    rid = m_rid.group(1)

    deadline = time.monotonic() + timeout_s
    status = "WAITING"
    while time.monotonic() < deadline:
        _sleep_cancellable(poll_s, is_cancelled)
        st_resp = requests.get(
            _QBLAST_URL,
            params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid},
            timeout=30,
        )
        if st_resp.status_code >= 400:
            raise RuntimeError(f"NCBI QBlast status check failed (HTTP {st_resp.status_code}).")
        m_st = re.search(r"Status=(\w+)", st_resp.text)
        status = m_st.group(1) if m_st else "UNKNOWN"
        if status == "READY":
            break
        if status in {"FAILED", "UNKNOWN"}:
            raise RuntimeError(f"NCBI QBlast job {rid} ended with status {status}.")
        if progress:
            progress(f"NCBI QBlast {rid} status: {status}...")

    if status != "READY":
        raise RuntimeError(f"NCBI QBlast job {rid} timed out after {timeout_s}s.")

    xml_resp = requests.get(
        _QBLAST_URL,
        params={"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid},
        timeout=120,
    )
    if xml_resp.status_code >= 400:
        raise RuntimeError(f"NCBI QBlast XML fetch failed (HTTP {xml_resp.status_code}).")

    root = ET.fromstring(xml_resp.text)
    rows: list[list[str]] = []
    hit_seqs: list[tuple[str, str]] = []
    seen_ids: set[str] = set()

    for iteration in root.findall(".//Iteration"):
        qid = _txt(iteration, "Iteration_query-def", query_path.stem).split()[0]
        for hit in iteration.findall(".//Hit"):
            acc = _txt(hit, "Hit_accession") or _txt(hit, "Hit_id")
            title = _txt(hit, "Hit_def")
            for hsp in hit.findall(".//Hsp"):
                ident = int(_txt(hsp, "Hsp_identity", "0"))
                alen = max(1, int(_txt(hsp, "Hsp_align-len", "1")))
                pident = f"{100.0 * ident / alen:.2f}"
                gaps = int(_txt(hsp, "Hsp_gaps", "0"))
                mismatch = str(max(0, alen - ident - gaps))
                rows.append(
                    [
                        qid,
                        acc,
                        pident,
                        str(alen),
                        mismatch,
                        str(gaps),
                        _txt(hsp, "Hsp_query-from", "1"),
                        _txt(hsp, "Hsp_query-to", "1"),
                        _txt(hsp, "Hsp_hit-from", "1"),
                        _txt(hsp, "Hsp_hit-to", "1"),
                        _txt(hsp, "Hsp_evalue", "1"),
                        _txt(hsp, "Hsp_bit-score", "0"),
                        title,
                    ]
                )
                hseq = _txt(hsp, "Hsp_hseq").replace("-", "")
                if acc not in seen_ids and hseq:
                    seen_ids.add(acc)
                    hit_seqs.append((f"{acc} {title[:60]}", hseq))
                break

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(_COLS)
        writer.writerows(rows)

    if hit_seqs:
        fasta_out.write_text("".join(f">{h}\n{s}\n" for h, s in hit_seqs), encoding="utf-8")
    else:
        fasta_out.write_text(">no_hits_matched\nNNNN\n" if program == "blastn" else ">no_hits_matched\nXXXX\n", encoding="utf-8")

    summary = {
        "mode": "online",
        "rid": rid,
        "program": program,
        "database": database,
        "hits_count": len(rows),
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
