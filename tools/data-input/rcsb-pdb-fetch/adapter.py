"""Online adapter for fetching protein sequence and 3D structure from RCSB PDB."""

from __future__ import annotations

import re
import time
from pathlib import Path
from typing import Any

import requests

_PDB_RE = re.compile(r"^[A-Za-z0-9]{4}$")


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


def _entity_sort_key(record: str) -> tuple[int, int, str]:
    header = record.splitlines()[0]
    first_field = header.split("|", 1)[0]
    if "_" in first_field:
        suffix = first_field.rsplit("_", 1)[1]
        if suffix.isdigit():
            return (0, int(suffix), header)
    return (1, 0, header)


def _pick_fasta_record(raw_fasta: str, chain_index: int) -> tuple[str, str, int]:
    records = [chunk.strip() for chunk in raw_fasta.split(">") if chunk.strip()]
    if not records:
        raise ValueError("RCSB returned an empty FASTA response.")
    # RCSB FASTA entity order can vary across responses; sort deterministically by entity ID.
    records.sort(key=_entity_sort_key)
    idx = min(max(1, chain_index), len(records)) - 1
    selected = records[idx]
    selected_header = selected.splitlines()[0]
    return ">" + selected + "\n", selected_header, len(records)


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Download structure (.cif or .pdb) and single-entry FASTA from RCSB PDB."""
    del inputs
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)
    pdb_id = str(params["pdb_id"]).strip().upper()
    if not _PDB_RE.match(pdb_id):
        raise ValueError(f"Invalid PDB ID {pdb_id!r}: expected exactly 4 alphanumeric characters.")

    fmt = str(params.get("structure_format", "cif")).lower()
    if fmt not in ("cif", "pdb"):
        raise ValueError(f"Unsupported structure_format {fmt!r}: expected 'cif' or 'pdb'.")

    if callable(progress):
        progress(f"Downloading {pdb_id} sequence & .{fmt} structure from RCSB PDB...")

    fasta_url = f"https://www.rcsb.org/fasta/entry/{pdb_id}"
    struct_url = f"https://files.rcsb.org/download/{pdb_id}.{fmt}"

    fasta_resp = _get_with_retry(fasta_url, timeout=30.0, is_cancelled=is_cancelled)
    if fasta_resp.status_code != 200:
        raise RuntimeError(
            f"RCSB FASTA fetch failed for {pdb_id} (HTTP {fasta_resp.status_code})."
        )

    struct_resp = _get_with_retry(struct_url, timeout=30.0, is_cancelled=is_cancelled)
    if struct_resp.status_code != 200:
        raise RuntimeError(
            f"RCSB structure fetch failed for {pdb_id}.{fmt} (HTTP {struct_resp.status_code})."
        )

    single_fasta, selected_header, total_chains = _pick_fasta_record(
        fasta_resp.text, int(params.get("chain_index", 1))
    )
    outputs["sequence"].write_text(single_fasta, encoding="utf-8")
    outputs["structure"].write_text(struct_resp.text, encoding="utf-8")
    return {
        "pdb_id": pdb_id,
        "structure_format": fmt,
        "selected_header": selected_header,
        "total_chains": total_chains,
        "fasta_url": fasta_url,
        "struct_url": struct_url,
    }
