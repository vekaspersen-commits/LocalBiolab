"""Online EMBL-EBI InterProScan 5 REST API adapter for motif-scan."""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Any

import requests

_BASE_URL = "https://www.ebi.ac.uk/Tools/services/rest/iprscan5"
_TRANSIENT_STATUSES = frozenset({429, 500, 502, 503, 504})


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


def _http_request(
    method: str,
    url: str,
    *,
    timeout: float = 45.0,
    max_attempts: int = 3,
    is_cancelled: Any = None,
    **kwargs: Any,
) -> requests.Response:
    fn = requests.post if method.upper() == "POST" else requests.get
    last_exc: Exception | None = None
    for attempt in range(1, max_attempts + 1):
        _check_cancelled(is_cancelled)
        try:
            resp = fn(url, timeout=timeout, **kwargs)
            if resp.status_code not in _TRANSIENT_STATUSES or attempt == max_attempts:
                return resp
        except requests.RequestException as exc:
            last_exc = exc
            if attempt == max_attempts:
                raise RuntimeError(f"EMBL-EBI InterProScan 5 request failed: {exc}") from exc
        _sleep_cancellable(2.0 * attempt, is_cancelled)
    raise RuntimeError(f"EMBL-EBI InterProScan 5 request failed: {last_exc}")


def parse_interpro_json(payload: dict[str, Any]) -> tuple[list[dict[str, Any]], int]:
    """Flatten InterProScan 5 JSON response into motif_hits rows."""
    results = payload.get("results") or []
    hits: list[dict[str, Any]] = []
    for entry in results:
        xrefs = entry.get("xref") or []
        seq_id = str(xrefs[0].get("id") or xrefs[0].get("name") or "query") if xrefs else "query"
        for match in entry.get("matches") or []:
            sig = match.get("signature") or {}
            acc = str(sig.get("accession") or "")
            name = str(sig.get("name") or acc or "InterPro_Match")
            desc = str(sig.get("description") or "")
            lib = str((sig.get("signatureLibraryRelease") or {}).get("library") or "")
            if lib and desc:
                full_desc = f"[{lib}] {desc}"
            else:
                full_desc = desc or lib
            seq_str = str(entry.get("sequence") or "")
            for loc in match.get("locations") or []:
                start = int(loc.get("start") or 1)
                end = int(loc.get("end") or start)
                frag = seq_str[max(0, start - 1) : end] if seq_str else ""
                hits.append(
                    {
                        "sequence_id": seq_id,
                        "motif_id": acc,
                        "motif_name": name,
                        "start_aa": start,
                        "end_aa": end,
                        "matched_sequence": frag,
                        "description": full_desc,
                    }
                )
    return hits, len(results)


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Submit protein FASTA sequences to EMBL-EBI InterProScan 5 REST API and write TSV/JSON."""
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")

    fasta_text = inputs["sequences"].read_text(encoding="utf-8", errors="replace").strip()
    if not fasta_text:
        raise ValueError("Input protein FASTA is empty.")

    email = str(params.get("interpro_email") or "localbiolab@users.noreply.github.com").strip()
    appl_raw = str(params.get("applications") or "ProSitePatterns,ProSiteProfiles,Pfam").strip()
    appl_list = [a.strip() for a in appl_raw.split(",") if a.strip()]
    poll_interval = float(params.get("poll_interval_s", 5))
    timeout_s = float(params.get("timeout_s", 600))

    form_data: list[tuple[str, str]] = [
        ("email", email),
        ("title", "LocalBiolab_InterProScan5"),
        ("sequence", fasta_text),
    ]
    for app in appl_list:
        form_data.append(("appl", app))

    if callable(progress):
        progress("Submitting protein sequence(s) to EMBL-EBI InterProScan 5...")

    submit_resp = _http_request(
        "POST",
        f"{_BASE_URL}/run",
        data=form_data,
        headers={"Accept": "text/plain"},
        is_cancelled=is_cancelled,
    )
    if submit_resp.status_code >= 400:
        raise RuntimeError(
            f"EMBL-EBI InterProScan 5 submit failed (HTTP {submit_resp.status_code}): {submit_resp.text[:300]}"
        )
    job_id = submit_resp.text.strip()
    if not job_id:
        raise RuntimeError("EMBL-EBI InterProScan 5 did not return a job ID.")

    started = time.monotonic()
    deadline = started + timeout_s
    while True:
        _check_cancelled(is_cancelled)
        st_resp = _http_request(
            "GET",
            f"{_BASE_URL}/status/{job_id}",
            headers={"Accept": "text/plain"},
            timeout=30.0,
            is_cancelled=is_cancelled,
        )
        if st_resp.status_code >= 400:
            raise RuntimeError(
                f"EMBL-EBI InterProScan 5 status check failed for {job_id} (HTTP {st_resp.status_code})."
            )
        state = st_resp.text.strip().upper()
        if state == "FINISHED":
            break
        if state in ("ERROR", "FAILURE", "NOT_FOUND"):
            raise RuntimeError(f"EMBL-EBI InterProScan 5 job {job_id} ended with status {state}.")
        if callable(progress):
            elapsed = int(time.monotonic() - started)
            progress(f"InterProScan 5 job {job_id[:16]}: {state} ({elapsed}s)")
        if time.monotonic() >= deadline:
            raise TimeoutError(
                f"EMBL-EBI InterProScan 5 job {job_id} timed out after {timeout_s:.0f}s (status={state})."
            )
        _sleep_cancellable(poll_interval, is_cancelled)

    if callable(progress):
        progress("Downloading InterProScan 5 JSON results...")

    res_resp = _http_request(
        "GET",
        f"{_BASE_URL}/result/{job_id}/json",
        headers={"Accept": "application/json"},
        timeout=60.0,
        is_cancelled=is_cancelled,
    )
    if res_resp.status_code >= 400:
        raise RuntimeError(
            f"EMBL-EBI InterProScan 5 result download failed (HTTP {res_resp.status_code})."
        )
    payload = res_resp.json()
    hits, seq_count = parse_interpro_json(payload)

    for key in ("motif_hits", "summary_report"):
        outputs[key].parent.mkdir(parents=True, exist_ok=True)

    with outputs["motif_hits"].open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sequence_id", "motif_id", "motif_name", "start_aa", "end_aa", "matched_sequence", "description"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(hits)

    by_motif: dict[str, int] = {}
    for h in hits:
        by_motif[h["motif_name"]] = by_motif.get(h["motif_name"], 0) + 1
    summary = {
        "engine": "interproscan5_rest",
        "job_id": job_id,
        "applications": appl_list,
        "sequences_scanned": seq_count,
        "total_hits": len(hits),
        "hits_by_motif": by_motif,
    }
    outputs["summary_report"].write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return {"job_id": job_id, "engine": "interproscan5_rest", "total_hits": len(hits)}
