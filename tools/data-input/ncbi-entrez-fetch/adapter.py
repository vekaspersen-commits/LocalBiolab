"""Online adapter for fetching FASTA and GenBank/GenPept records from NCBI Entrez E-utilities."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import requests

_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
_ACC_RE = re.compile(r"^[A-Za-z0-9_.]{3,32}$")
_VALID_DBS = ("nuccore", "protein")


def parse_accessions(raw: str) -> list[str]:
    tokens = [tok.strip() for tok in re.split(r"[\s,;]+", raw) if tok.strip()]
    if not tokens:
        raise ValueError("Enter at least one NCBI accession ID (e.g. NM_000546).")
    cleaned: list[str] = []
    seen: set[str] = set()
    for tok in tokens:
        if not _ACC_RE.match(tok):
            raise ValueError(f"Invalid NCBI accession format: {tok!r}")
        if tok not in seen:
            seen.add(tok)
            cleaned.append(tok)
    return cleaned[:50]


def _check_cancelled(is_cancelled: Any) -> None:
    if callable(is_cancelled) and is_cancelled():
        raise RuntimeError("Run cancelled by user.")


def _get_with_retry(
    url: str,
    params: dict[str, Any],
    timeout: float,
    is_cancelled: Any = None,
) -> requests.Response:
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


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Download FASTA + GenBank/GenPept records for one or more NCBI accessions."""
    del inputs
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)
    db = str(params.get("database", "nuccore")).strip().lower()
    if db not in _VALID_DBS:
        raise ValueError(f"Unsupported database {db!r}; expected one of {_VALID_DBS}.")

    accessions = parse_accessions(str(params.get("accession") or ""))
    timeout = float(min(300, max(5, int(params.get("timeout_s", 45)))))
    ids_arg = ",".join(accessions)

    if callable(progress):
        progress(f"Fetching FASTA from NCBI {db} for {', '.join(accessions[:3])}...")
    fa_resp = _get_with_retry(
        _EFETCH_URL,
        params={"db": db, "id": ids_arg, "rettype": "fasta", "retmode": "text"},
        timeout=timeout,
        is_cancelled=is_cancelled,
    )
    if fa_resp.status_code != 200 or not fa_resp.text.strip().startswith(">"):
        raise RuntimeError(
            f"NCBI Entrez FASTA fetch failed (HTTP {fa_resp.status_code}): {fa_resp.text[:240]}"
        )
    fasta_text = fa_resp.text.strip() + "\n"

    if callable(progress):
        progress(f"Fetching GenBank annotations from NCBI {db}...")
    gb_rettype = "gb" if db == "nuccore" else "gp"
    gb_resp = _get_with_retry(
        _EFETCH_URL,
        params={"db": db, "id": ids_arg, "rettype": gb_rettype, "retmode": "text"},
        timeout=timeout,
        is_cancelled=is_cancelled,
    )
    if gb_resp.status_code != 200 or not gb_resp.text.strip():
        raise RuntimeError(
            f"NCBI Entrez GenBank fetch failed (HTTP {gb_resp.status_code}): {gb_resp.text[:240]}"
        )
    gb_text = gb_resp.text.strip() + "\n"

    headers = [ln[1:].strip() for ln in fasta_text.splitlines() if ln.startswith(">")]
    seq_lens: list[int] = []
    cur_len = 0
    in_rec = False
    for ln in fasta_text.splitlines():
        st = ln.strip()
        if not st:
            continue
        if st.startswith(">"):
            if in_rec:
                seq_lens.append(cur_len)
            cur_len = 0
            in_rec = True
        elif in_rec:
            cur_len += len(st)
    if in_rec:
        seq_lens.append(cur_len)

    outputs["sequence"].write_text(fasta_text, encoding="utf-8")
    outputs["genbank_record"].write_text(gb_text, encoding="utf-8")
    summary = {
        "database": db,
        "accessions": accessions,
        "records_returned": len(headers),
        "lengths": seq_lens,
        "headers": headers,
        "unit": "nt" if db == "nuccore" else "aa",
    }
    outputs["fetch_summary"].write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
