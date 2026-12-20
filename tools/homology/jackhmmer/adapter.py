"""Online EMBL-EBI HMMER API (v1) adapter for jackhmmer with automatic file download."""

from __future__ import annotations

import gzip
import time
from pathlib import Path
from typing import Any

import requests

_BASE_URL = "https://www.ebi.ac.uk/Tools/hmmer/api/v1"
_HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}
_DB_ALIASES = {"uniprotkb": "uniprot", "reference_proteomes": "refprot"}
_TRANSIENT_STATUSES = frozenset({429, 500, 502, 503, 504})
_FORMAT_CANDIDATES = {
    "hits_fasta": ["fullfasta", "fasta"],
    "alignment": ["stockholm", "afa"],
    "hits_table": ["tsv", "text"],
}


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


def _safe_json(resp: requests.Response, label: str, expected_type: type = dict) -> Any:
    try:
        data = resp.json()
    except ValueError as exc:
        raise RuntimeError(f"{label} returned non-JSON response: {resp.text[:240]}") from exc
    if not isinstance(data, expected_type):
        raise RuntimeError(f"{label} returned unexpected JSON payload: {str(data)[:240]}")
    return data


def _http_request(
    method: str,
    url: str,
    *,
    deadline: float | None = None,
    timeout: float = 45.0,
    max_attempts: int = 4,
    is_cancelled: Any = None,
    **kwargs: Any,
) -> requests.Response:
    """Issue HTTP request retrying transient network errors and 429/5xx server responses."""
    fn = requests.post if method.upper() == "POST" else requests.get
    last_exc: Exception | None = None
    last_resp: requests.Response | None = None

    for attempt in range(max_attempts):
        _check_cancelled(is_cancelled)
        try:
            resp = fn(url, timeout=timeout, **kwargs)
            last_resp = resp
            if resp.status_code not in _TRANSIENT_STATUSES:
                return resp
        except requests.RequestException as exc:
            last_exc = exc

        if attempt + 1 >= max_attempts:
            break
        if deadline is not None and time.monotonic() >= deadline:
            break
        wait_s = min(4.0, float(1 << attempt))
        if deadline is not None:
            wait_s = min(wait_s, max(0.1, deadline - time.monotonic()))
        _sleep_cancellable(wait_s, is_cancelled)

    if last_resp is not None:
        return last_resp
    assert last_exc is not None
    raise last_exc


def _follow_latest_job(
    active_id: str,
    timeout: float = 30.0,
    deadline: float | None = None,
    is_cancelled: Any = None,
) -> tuple[str, dict[str, Any]]:
    seen = {active_id}
    while True:
        _check_cancelled(is_cancelled)
        resp = _http_request(
            "GET",
            f"{_BASE_URL}/search/{active_id}",
            deadline=deadline,
            headers={"Accept": "application/json"},
            timeout=timeout,
            is_cancelled=is_cancelled,
        )
        if resp.status_code >= 400:
            raise RuntimeError(
                f"EMBL-EBI search status check failed for {active_id} (HTTP {resp.status_code})."
            )
        data = _safe_json(resp, f"EMBL-EBI search status for {active_id}", dict)
        next_id = data.get("next_job_id")
        if next_id and next_id not in seen:
            seen.add(next_id)
            active_id = str(next_id)
            continue
        return active_id, data


def _fetch_download_statuses(
    job_id: str,
    deadline: float | None = None,
    is_cancelled: Any = None,
) -> dict[str, str]:
    dl_list = _http_request(
        "GET",
        f"{_BASE_URL}/download/{job_id}",
        deadline=deadline,
        headers={"Accept": "application/json"},
        timeout=30.0,
        is_cancelled=is_cancelled,
    )
    if dl_list.status_code != 200:
        return {}
    avail: dict[str, str] = {}
    for entry in _safe_json(dl_list, f"EMBL-EBI download list for {job_id}", list):
        if isinstance(entry, dict) and "format" in entry:
            avail[str(entry["format"])] = str(entry.get("status", ""))
    return avail


def _decode_response_text(resp: requests.Response) -> str:
    raw = getattr(resp, "content", None)
    if isinstance(raw, (bytes, bytearray)) and raw:
        if raw[:2] == b"\x1f\x8b":
            return gzip.decompress(raw).decode("utf-8", errors="replace")
        return bytes(raw).decode("utf-8", errors="replace")
    return resp.text


def _download_result_file(
    job_id: str,
    port_name: str,
    avail: dict[str, str],
    deadline: float,
    query_seq: str = "",
    zero_hits: bool = False,
    is_cancelled: Any = None,
) -> str:
    candidates = _FORMAT_CANDIDATES[port_name]
    fmt = next((c for c in candidates if c in avail), candidates[0])
    status = avail.get(fmt, "NOT_GENERATED").upper()

    if status not in ("AVAILABLE", "GENERATING", "SUCCESS", "READY"):
        gen = _http_request(
            "POST",
            f"{_BASE_URL}/download/{job_id}/{fmt}",
            deadline=deadline,
            headers={"Accept": "application/json"},
            timeout=45.0,
            is_cancelled=is_cancelled,
        )
        if gen.status_code >= 400:
            if zero_hits:
                return _zero_hit_fallback(port_name, query_seq)
            raise RuntimeError(
                f"Failed requesting '{fmt}' download for job {job_id} (HTTP {gen.status_code})."
            )
        status = "GENERATING"

    while status not in ("AVAILABLE", "SUCCESS", "READY"):
        _check_cancelled(is_cancelled)
        if status in ("FAILED", "ERROR"):
            if zero_hits:
                return _zero_hit_fallback(port_name, query_seq)
            raise RuntimeError(f"EMBL-EBI download generation failed for '{fmt}' ({status}).")
        if time.monotonic() >= deadline:
            raise TimeoutError(f"Timed out waiting for EMBL-EBI '{fmt}' download for job {job_id}.")
        _sleep_cancellable(2.0, is_cancelled)
        refreshed = _fetch_download_statuses(job_id, deadline=deadline, is_cancelled=is_cancelled)
        if refreshed:
            avail.update(refreshed)
        status = avail.get(fmt, status).upper()

    dl = _http_request(
        "GET",
        f"{_BASE_URL}/download/{job_id}/{fmt}",
        deadline=deadline,
        timeout=90.0,
        is_cancelled=is_cancelled,
    )
    if dl.status_code != 200:
        if zero_hits:
            return _zero_hit_fallback(port_name, query_seq)
        raise RuntimeError(
            f"Failed downloading '{fmt}' results for job {job_id} (HTTP {dl.status_code})."
        )
    return _decode_response_text(dl)


def _ensure_query_in_fasta(hits_fasta: str, query_fasta: str) -> str:
    """Prepend the query sequence to hits_fasta if its ungapped sequence is absent."""
    q_lines = [ln.strip() for ln in query_fasta.splitlines() if ln.strip()]
    if not q_lines:
        return hits_fasta
    q_hdr = q_lines[0] if q_lines[0].startswith(">") else ">query"
    q_seq = "".join(ln for ln in q_lines if not ln.startswith(">")).replace("-", "").replace(".", "").upper()
    if not q_seq:
        return hits_fasta

    # Check whether query sequence already exists in hits_fasta
    cur_chunks: list[str] = []
    for raw in hits_fasta.splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_chunks and "".join(cur_chunks).replace("-", "").replace(".", "").upper() == q_seq:
                return hits_fasta
            cur_chunks = []
        else:
            cur_chunks.append(s)
    if cur_chunks and "".join(cur_chunks).replace("-", "").replace(".", "").upper() == q_seq:
        return hits_fasta

    wrapped = "\n".join(q_seq[i : i + 80] for i in range(0, len(q_seq), 80))
    body = hits_fasta.lstrip("\n")
    return f"{q_hdr}\n{wrapped}\n{body}" if body else f"{q_hdr}\n{wrapped}\n"


def _zero_hit_fallback(port_name: str, query_seq: str) -> str:
    if port_name == "hits_fasta":
        return query_seq if query_seq.endswith("\n") else query_seq + "\n"
    if port_name == "alignment":
        return "# STOCKHOLM 1.0\n#=GF ID zero_hits\n//\n"
    return "target\taccession\tquery\tevalue\tscore\tdescription\n"


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Submit a jackhmmer search to EMBL-EBI, follow iteration jobs, and download outputs."""
    progress = context.get("progress")
    is_cancelled = context.get("is_cancelled")
    _check_cancelled(is_cancelled)
    query_seq = inputs["query"].read_text(encoding="utf-8")
    raw_db = str(params.get("database", "uniprot"))
    db = _DB_ALIASES.get(raw_db, raw_db)
    target_iterations = int(params.get("iterations", 3))
    cutoff_mode = str(params.get("cutoff_mode", "evalue")).lower()
    if cutoff_mode not in ("evalue", "bitscore"):
        cutoff_mode = "evalue"

    if callable(progress):
        progress(f"Submitting jackhmmer search ({db}, {cutoff_mode}) to EMBL-EBI...")

    payload: dict[str, Any] = {
        "database": db,
        "input": query_seq,
        "input_type": "sequence",
        "threshold": cutoff_mode,
        "iterations": target_iterations,
        "popen": float(params.get("gap_open", 0.02)),
        "pextend": float(params.get("gap_extend", 0.4)),
        "mx": str(params.get("scoring_matrix", "BLOSUM62")),
    }
    if cutoff_mode == "bitscore":
        payload.update(
            {
                "T": float(params.get("bitscore_t", 7.0)),
                "domT": float(params.get("bitscore_dom_t", 5.0)),
                "incT": float(params.get("bitscore_inc_t", 25.0)),
                "incdomT": float(params.get("bitscore_inc_dom_t", 22.0)),
            }
        )
    else:
        payload.update(
            {
                "E": float(params.get("evalue", 0.001)),
                "domE": float(params.get("dom_evalue", 1.0)),
                "incE": float(params.get("inc_evalue", 0.001)),
                "incdomE": float(params.get("inc_dom_evalue", 0.03)),
            }
        )

    submit = _http_request(
        "POST",
        f"{_BASE_URL}/search/jackhmmer",
        json=payload,
        headers=_HEADERS,
        timeout=30.0,
        is_cancelled=is_cancelled,
    )
    if submit.status_code >= 400:
        raise RuntimeError(
            f"EMBL-EBI jackhmmer submit failed (HTTP {submit.status_code}): {submit.text[:300]}"
        )
    job_id = _safe_json(submit, "EMBL-EBI jackhmmer submit", dict).get("id")
    if not job_id:
        raise RuntimeError("EMBL-EBI jackhmmer response did not include a job 'id'.")

    poll_interval = float(params.get("poll_interval_s", 5))
    timeout_s = float(params.get("timeout_s", 1200))
    started = time.monotonic()
    deadline = started + timeout_s
    active_id = str(job_id)
    last_state = "PENDING"
    last_hits: int | None = None

    while True:
        _check_cancelled(is_cancelled)
        active_id, search_data = _follow_latest_job(active_id, deadline=deadline, is_cancelled=is_cancelled)
        iteration = int(search_data.get("iteration") or 0)
        task_state = str((search_data.get("task") or {}).get("status") or "").upper()
        if search_data.get("number_of_hits") is not None:
            last_hits = int(search_data["number_of_hits"])

        if iteration == 0 and task_state in ("FAILURE", "ERROR", "REVOKED"):
            raise RuntimeError(
                f"EMBL-EBI jackhmmer job {active_id} ended with status {task_state}."
            )

        if iteration > 0:
            res_resp = _http_request(
                "GET",
                f"{_BASE_URL}/result/{active_id}",
                deadline=deadline,
                headers={"Accept": "application/json"},
                timeout=30.0,
                is_cancelled=is_cancelled,
            )
            if res_resp.status_code >= 400:
                raise RuntimeError(
                    f"EMBL-EBI result check failed for {active_id} (HTTP {res_resp.status_code})."
                )
            res_data = _safe_json(res_resp, f"EMBL-EBI result for {active_id}", dict)
            state = str(res_data.get("status") or task_state or "PENDING").upper()
            last_state = state

            if state == "SUCCESS":
                if iteration < target_iterations and search_data.get("number_of_gained") != 0:
                    next_id, _ = _follow_latest_job(active_id, deadline=deadline, is_cancelled=is_cancelled)
                    if next_id != active_id:
                        active_id = next_id
                        continue
                break
            if state in ("FAILURE", "ERROR", "REVOKED"):
                raise RuntimeError(
                    f"EMBL-EBI jackhmmer job {active_id} ended with status {state}."
                )

        if callable(progress):
            elapsed = int(time.monotonic() - started)
            hits_note = f", {last_hits} hits" if last_hits is not None else ""
            progress(
                f"EMBL-EBI job {active_id[:8]}: {last_state} (iter {iteration}/{target_iterations}{hits_note}, {elapsed}s)"
            )

        if time.monotonic() >= deadline:
            raise TimeoutError(
                f"EMBL-EBI jackhmmer job {active_id} stayed {last_state} after {timeout_s:.0f}s "
                "(EMBL-EBI's public queue may be busy). Try a smaller database (e.g. swissprot/pdb), fewer iterations, or raise timeout_s."
            )
        _sleep_cancellable(poll_interval, is_cancelled)

    zero_hits = last_hits == 0
    avail = _fetch_download_statuses(active_id, deadline=deadline, is_cancelled=is_cancelled)
    dl_deadline = max(deadline, time.monotonic() + 180.0)
    for port_name in _FORMAT_CANDIDATES:
        if callable(progress):
            progress(f"Downloading {port_name} from EMBL-EBI...")
        text = _download_result_file(
            active_id,
            port_name,
            avail,
            dl_deadline,
            query_seq=query_seq,
            zero_hits=zero_hits,
            is_cancelled=is_cancelled,
        )
        if port_name == "hits_fasta" and not zero_hits:
            text = _ensure_query_in_fasta(text, query_seq)
        outputs[port_name].write_text(text, encoding="utf-8")

    return {"job_id": active_id, "database": db, "threshold": cutoff_mode}
