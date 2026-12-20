"""Online adapter for fetching UniProtKB sequences, annotations, and 3D PDB structures."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import requests

_BASE_URL = "https://rest.uniprot.org/uniprotkb"
_ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction"
_RCSB_DOWNLOAD = "https://files.rcsb.org/download"
_ACC_RE = re.compile(r"^[A-Za-z0-9_-]{4,15}$")
_VALID_STRUCTURE_SOURCES = (
    "auto_alphafold_first",
    "auto_pdb_first",
    "alphafold_only",
    "pdb_only",
    "none",
)


def _check_cancelled(is_cancelled: Any) -> None:
    if callable(is_cancelled) and is_cancelled():
        raise RuntimeError("Run cancelled by user.")


def _get_with_retry(
    url: str,
    params: dict[str, Any] | None = None,
    timeout: float = 30.0,
    is_cancelled: Any = None,
) -> requests.Response:
    """GET with 1 retry on transient connection or 5xx errors."""
    last_exc: Exception | None = None
    last_resp: requests.Response | None = None
    for attempt in range(2):
        _check_cancelled(is_cancelled)
        try:
            resp = requests.get(url, params=params, timeout=timeout)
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


def _wrap_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def _extract_pdb_xrefs(entry: dict[str, Any]) -> list[tuple[str, float | None]]:
    """Extract cross-referenced RCSB PDB IDs sorted by best resolution (lowest Angstroms first)."""
    xrefs: list[tuple[str, float | None]] = []
    seen: set[str] = set()
    for xref in entry.get("uniProtKBCrossReferences") or []:
        if not isinstance(xref, dict) or xref.get("database") != "PDB":
            continue
        pdb_id = str(xref.get("id") or "").strip().upper()
        if not pdb_id or pdb_id in seen:
            continue
        seen.add(pdb_id)
        res_val: float | None = None
        for prop in xref.get("properties") or []:
            if isinstance(prop, dict) and str(prop.get("key") or "") == "Resolution":
                raw_res = str(prop.get("value") or "").replace("A", "").strip()
                try:
                    res_val = float(raw_res)
                except ValueError:
                    pass
                break
        xrefs.append((pdb_id, res_val))
    xrefs.sort(key=lambda item: (item[1] is None, item[1] if item[1] is not None else 9999.0, item[0]))
    return xrefs


def _extract_entry_row(entry: dict[str, Any]) -> dict[str, Any]:
    acc = str(entry.get("primaryAccession") or "").strip()
    uni_id = str(entry.get("uniProtkbId") or "").strip()
    entry_type = str(entry.get("entryType") or "")
    reviewed = (
        "reviewed"
        if "swiss-prot" in entry_type.lower() and "unreviewed" not in entry_type.lower()
        else "unreviewed"
    )

    prot_desc = entry.get("proteinDescription") or {}
    rec_name = prot_desc.get("recommendedName") or {}
    sub_names = prot_desc.get("submissionNames") or []
    if rec_name.get("fullName", {}).get("value"):
        prot_name = str(rec_name["fullName"]["value"])
    elif sub_names and isinstance(sub_names[0], dict):
        prot_name = str(sub_names[0].get("fullName", {}).get("value") or "")
    else:
        prot_name = uni_id or acc

    ec_nums: list[str] = []
    for ec in rec_name.get("ecNumbers") or []:
        if isinstance(ec, dict) and ec.get("value"):
            ec_nums.append(str(ec["value"]))

    genes_list: list[str] = []
    for g in entry.get("genes") or []:
        if isinstance(g, dict):
            val = (g.get("geneName") or {}).get("value")
            if val:
                genes_list.append(str(val))

    organism = str((entry.get("organism") or {}).get("scientificName") or "")
    tax_id = (entry.get("organism") or {}).get("taxonId") or ""
    seq_obj = entry.get("sequence") or {}
    seq_val = str(seq_obj.get("value") or "").strip().upper()
    seq_len = int(seq_obj.get("length") or len(seq_val))
    pdb_xrefs = _extract_pdb_xrefs(entry)

    return {
        "accession": acc,
        "entry_name": uni_id,
        "protein_name": prot_name.replace("\t", " "),
        "genes": ", ".join(genes_list) or "-",
        "organism": organism.replace("\t", " ") or "-",
        "taxon_id": str(tax_id) if tax_id else "-",
        "length": seq_len,
        "status": reviewed,
        "ec_numbers": ", ".join(ec_nums) or "-",
        "pdb_ids": ", ".join(pid for pid, _ in pdb_xrefs[:5]) or "-",
        "pdb_xrefs": pdb_xrefs,
        "sequence": seq_val,
    }


def _format_fasta_record(row: dict[str, Any]) -> str:
    prefix = "sp" if row["status"] == "reviewed" else "tr"
    desc_parts = [row["protein_name"]]
    if row["organism"] != "-":
        desc_parts.append(f"OS={row['organism']}")
    if row["genes"] != "-":
        desc_parts.append(f"GN={row['genes'].split(',')[0].strip()}")
    header = f">{prefix}|{row['accession']}|{row['entry_name']} {' '.join(desc_parts)}".strip()
    return f"{header}\n{_wrap_seq(row['sequence'])}\n"


def _parse_accessions(raw: str) -> list[str]:
    tokens = [tok.strip() for tok in re.split(r"[\s,;]+", raw.strip()) if tok.strip()]
    if not tokens:
        raise ValueError("Please provide at least one UniProt accession ID.")
    cleaned: list[str] = []
    for tok in tokens:
        acc = tok.upper()
        if not _ACC_RE.match(acc):
            raise ValueError(
                f"Invalid UniProt accession {tok!r}: expected 4-15 alphanumeric/hyphen characters (e.g. P42212)."
            )
        if acc not in cleaned:
            cleaned.append(acc)
    return cleaned


def _fetch_alphafold_pdb(
    accession: str,
    progress: Any = None,
    is_cancelled: Any = None,
) -> tuple[str, dict[str, Any]] | None:
    if callable(progress):
        progress(f"Querying AlphaFold DB structure for {accession}...")
    api_url = f"{_ALPHAFOLD_API}/{accession}"
    resp = _get_with_retry(api_url, timeout=30.0, is_cancelled=is_cancelled)
    if resp.status_code != 200:
        return None
    try:
        items = resp.json()
    except ValueError:
        return None
    if not isinstance(items, list) or not items:
        return None

    # Use dynamic pdbUrl from AlphaFold API (prefer canonical full/F1 model first).
    chosen = next(
        (it for it in items if isinstance(it, dict) and str(it.get("pdbUrl") or "").strip()),
        None,
    )
    if chosen is None:
        return None
    pdb_url = str(chosen["pdbUrl"]).strip()
    if callable(progress):
        progress(f"Downloading AlphaFold PDB ({chosen.get('entryId', accession)})...")
    pdb_resp = _get_with_retry(pdb_url, timeout=45.0, is_cancelled=is_cancelled)
    if pdb_resp.status_code != 200 or not pdb_resp.text.strip():
        return None
    meta = {
        "downloaded": True,
        "source": "alphafold_db",
        "entry_id": chosen.get("entryId") or f"AF-{accession}-F1",
        "latest_version": chosen.get("latestVersion"),
        "pdb_url": pdb_url,
    }
    return pdb_resp.text, meta


def _fetch_rcsb_pdb(
    pdb_xrefs: list[tuple[str, float | None]],
    progress: Any = None,
    is_cancelled: Any = None,
) -> tuple[str, dict[str, Any]] | None:
    for pdb_id, res_angstrom in pdb_xrefs[:5]:
        if callable(progress):
            progress(f"Downloading cross-referenced RCSB PDB {pdb_id}.pdb...")
        url = f"{_RCSB_DOWNLOAD}/{pdb_id}.pdb"
        resp = _get_with_retry(url, timeout=30.0, is_cancelled=is_cancelled)
        if resp.status_code == 200 and resp.text.strip():
            meta = {
                "downloaded": True,
                "source": "rcsb_pdb",
                "pdb_id": pdb_id,
                "resolution_a": res_angstrom,
                "pdb_url": url,
            }
            return resp.text, meta
    return None


def _fetch_structure(
    primary_row: dict[str, Any],
    structure_source: str,
    progress: Any = None,
    is_cancelled: Any = None,
) -> tuple[str | None, dict[str, Any]]:
    if structure_source == "none":
        return None, {"downloaded": False, "source": "disabled"}

    acc = primary_row["accession"]
    xrefs: list[tuple[str, float | None]] = primary_row.get("pdb_xrefs") or []

    if structure_source == "alphafold_only":
        order = ("alphafold",)
    elif structure_source == "pdb_only":
        order = ("pdb",)
    elif structure_source == "auto_pdb_first":
        order = ("pdb", "alphafold")
    else:
        order = ("alphafold", "pdb")

    for provider in order:
        if provider == "alphafold":
            got = _fetch_alphafold_pdb(acc, progress=progress, is_cancelled=is_cancelled)
            if got is not None:
                return got
        elif provider == "pdb" and xrefs:
            got = _fetch_rcsb_pdb(xrefs, progress=progress, is_cancelled=is_cancelled)
            if got is not None:
                return got

    return None, {"downloaded": False, "source": "unavailable", "tried": list(order)}


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Fetch FASTA sequences, annotations, and optional .pdb structure from UniProtKB."""
    del inputs
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)
    mode = str(params.get("fetch_mode", "accession")).strip().lower()
    if mode == "query":
        mode = "search"
    if mode not in ("accession", "search"):
        raise ValueError(f"Unsupported fetch_mode {mode!r}: expected 'accession' or 'search'.")

    structure_source = str(params.get("structure_source", "auto_alphafold_first")).strip().lower()
    if structure_source not in _VALID_STRUCTURE_SOURCES:
        raise ValueError(
            f"Unsupported structure_source {structure_source!r}: expected one of {_VALID_STRUCTURE_SOURCES}."
        )

    raw_input = str(params.get("accession_or_query") or "").strip()
    if not raw_input:
        raise ValueError("accession_or_query cannot be empty.")

    reviewed_only = bool(params.get("reviewed_only", True))
    max_results = min(500, max(1, int(params.get("max_results", 25))))
    include_isoforms = bool(params.get("include_isoforms", False))

    entries: list[dict[str, Any]] = []
    isoform_fasta_chunks: list[str] = []

    if mode == "accession":
        accessions = _parse_accessions(raw_input)
        for idx, acc in enumerate(accessions, start=1):
            if callable(progress):
                progress(f"Fetching UniProt entry {acc} ({idx}/{len(accessions)})...")
            url = f"{_BASE_URL}/{acc}.json"
            resp = _get_with_retry(url, timeout=30.0, is_cancelled=is_cancelled)
            if resp.status_code != 200:
                raise RuntimeError(f"UniProtKB fetch failed for '{acc}' (HTTP {resp.status_code}).")
            data = resp.json()
            row = _extract_entry_row(data)
            if not row["sequence"]:
                raise RuntimeError(f"UniProtKB returned an empty sequence for '{acc}'.")
            entries.append(row)

            if include_isoforms:
                iso_resp = _get_with_retry(
                    f"{_BASE_URL}/{acc}.fasta",
                    params={"includeIsoform": "true"},
                    timeout=30.0,
                    is_cancelled=is_cancelled,
                )
                if iso_resp.status_code == 200 and iso_resp.text.strip():
                    isoform_fasta_chunks.append(iso_resp.text.strip() + "\n")
    else:
        query = raw_input
        if reviewed_only and "reviewed:" not in query.lower():
            query = f"({query}) AND (reviewed:true)"
        if callable(progress):
            progress(f"Searching UniProtKB for {query!r} (max {max_results})...")
        resp = _get_with_retry(
            f"{_BASE_URL}/search",
            params={"query": query, "format": "json", "size": str(max_results)},
            timeout=45.0,
            is_cancelled=is_cancelled,
        )
        if resp.status_code != 200:
            raise RuntimeError(f"UniProtKB search failed (HTTP {resp.status_code}): {resp.text[:240]}")
        payload = resp.json()
        for item in payload.get("results") or []:
            row = _extract_entry_row(item)
            if row["accession"] and row["sequence"]:
                entries.append(row)

    if not entries:
        raise RuntimeError(f"UniProtKB returned no protein entries for {raw_input!r}.")

    pdb_text, struct_meta = _fetch_structure(
        entries[0],
        structure_source,
        progress=progress,
        is_cancelled=is_cancelled,
    )
    if pdb_text is not None and "structure" in outputs:
        outputs["structure"].write_text(pdb_text, encoding="utf-8")

    primary_fasta = _format_fasta_record(entries[0])
    if isoform_fasta_chunks:
        all_fasta = "\n".join(chunk.rstrip("\n") for chunk in isoform_fasta_chunks) + "\n"
    else:
        all_fasta = "".join(_format_fasta_record(r) for r in entries)

    tsv_lines = [
        "accession\tentry_name\tprotein_name\tgenes\torganism\ttaxon_id\tlength\tstatus\tec_numbers\tpdb_ids\n"
    ]
    for r in entries:
        tsv_lines.append(
            f"{r['accession']}\t{r['entry_name']}\t{r['protein_name']}\t{r['genes']}\t"
            f"{r['organism']}\t{r['taxon_id']}\t{r['length']}\t{r['status']}\t{r['ec_numbers']}\t{r['pdb_ids']}\n"
        )

    summary = {
        "fetch_mode": mode,
        "query": raw_input,
        "entries_fetched": len(entries),
        "primary_accession": entries[0]["accession"],
        "reviewed_only": reviewed_only if mode == "search" else None,
        "include_isoforms": include_isoforms if mode == "accession" else False,
        "structure_source": structure_source,
        "structure": struct_meta,
        "accessions": [r["accession"] for r in entries],
    }

    outputs["sequence"].write_text(primary_fasta, encoding="utf-8")
    outputs["sequences"].write_text(all_fasta, encoding="utf-8")
    outputs["metadata_table"].write_text("".join(tsv_lines), encoding="utf-8")
    outputs["entry_json"].write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
