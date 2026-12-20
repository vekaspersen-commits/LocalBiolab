"""Online adapter for fetching pre-computed AlphaFold DB structures and sequences."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import requests

_ACC_RE = re.compile(r"^[A-Za-z0-9_-]{4,16}$")


def _check_cancelled(is_cancelled: Any) -> None:
    if callable(is_cancelled) and is_cancelled():
        raise RuntimeError("Run cancelled by user.")


def _get_with_retry(url: str, timeout: float = 30.0, is_cancelled: Any = None) -> requests.Response:
    """GET with 1 retry on transient connection or 5xx errors; return 2xx/4xx immediately."""
    last_exc: Exception | None = None
    last_resp: requests.Response | None = None
    for attempt in range(2):
        _check_cancelled(is_cancelled)
        try:
            resp = requests.get(url, timeout=timeout)
            last_resp = resp
            if resp.status_code < 500:
                return resp
        except requests.RequestException as exc:
            last_exc = exc
        if attempt == 0:
            _check_cancelled(is_cancelled)
            time.sleep(1.0)
    if last_resp is not None:
        return last_resp
    assert last_exc is not None
    raise last_exc


def _wrap_fasta(header: str, seq: str, width: int = 80) -> str:
    clean = re.sub(r"\s+", "", seq).upper()
    lines = [clean[i : i + width] for i in range(0, len(clean), width)]
    return f">{header}\n" + "\n".join(lines) + "\n"


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Download AlphaFold DB metadata, structure (.cif/.pdb), and FASTA sequence."""
    del inputs
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)
    accession = str(params["uniprot_accession"]).strip().upper()
    if not _ACC_RE.match(accession):
        raise ValueError(
            f"Invalid UniProt accession {accession!r}: expected 4-16 alphanumeric/dash/underscore characters."
        )

    fmt = str(params.get("structure_format", "cif")).lower()
    if fmt not in ("cif", "pdb"):
        raise ValueError(f"Unsupported structure_format {fmt!r}: expected 'cif' or 'pdb'.")

    if callable(progress):
        progress(f"Querying AlphaFold DB for {accession}...")

    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
    meta_resp = _get_with_retry(api_url, timeout=30.0, is_cancelled=is_cancelled)
    if meta_resp.status_code != 200:
        raise RuntimeError(
            f"AlphaFold DB API lookup failed for {accession} (HTTP {meta_resp.status_code})."
        )

    payload = meta_resp.json()
    if not isinstance(payload, list) or not payload:
        raise RuntimeError(f"AlphaFold DB returned no prediction entries for {accession}.")

    entry = payload[0]
    struct_url = entry.get("cifUrl") if fmt == "cif" else entry.get("pdbUrl")
    if not struct_url:
        raise RuntimeError(f"AlphaFold DB entry for {accession} did not provide a .{fmt} URL.")

    if callable(progress):
        progress(f"Downloading AlphaFold .{fmt} structure for {accession}...")

    struct_resp = _get_with_retry(str(struct_url), timeout=45.0, is_cancelled=is_cancelled)
    if struct_resp.status_code != 200:
        raise RuntimeError(
            f"AlphaFold DB structure download failed for {accession}.{fmt} (HTTP {struct_resp.status_code})."
        )

    gene = str(entry.get("gene") or "unknown_gene").strip()
    organism = str(entry.get("organismScientificName") or "unknown_organism").strip()
    uniprot_seq = str(entry.get("uniprotSequence") or "").strip()

    if uniprot_seq:
        fasta_text = _wrap_fasta(f"{accession}|{gene}|{organism}", uniprot_seq)
    elif entry.get("fastaUrl"):
        fasta_resp = _get_with_retry(str(entry["fastaUrl"]), timeout=30.0, is_cancelled=is_cancelled)
        if fasta_resp.status_code != 200 or not fasta_resp.text.strip():
            raise RuntimeError(f"Failed to retrieve sequence for {accession} from AlphaFold DB.")
        fasta_text = fasta_resp.text if fasta_resp.text.endswith("\n") else fasta_resp.text + "\n"
    else:
        raise RuntimeError(f"AlphaFold DB entry for {accession} did not include a sequence.")

    outputs["sequence"].write_text(fasta_text, encoding="utf-8")
    outputs["structure"].write_text(struct_resp.text, encoding="utf-8")

    summary = {
        "uniprot_accession": str(entry.get("uniprotAccession") or accession),
        "entry_id": entry.get("entryId"),
        "gene": gene,
        "organism": organism,
        "latest_version": entry.get("latestVersion"),
        "global_plddt": entry.get("globalMetricValue"),
        "structure_format": fmt,
        "structure_url": str(struct_url),
        "sequence_length": len(re.sub(r"\s+", "", uniprot_seq)) if uniprot_seq else None,
    }
    outputs["summary_report"].write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
