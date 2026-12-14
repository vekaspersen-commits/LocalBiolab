"""Online Foldseek Public API adapter (search.foldseek.com)."""

from __future__ import annotations

import csv
import io
import json
import tarfile
import time
from pathlib import Path
from typing import Any

import requests

_BASE_URL = "https://search.foldseek.com/api"
_DEFAULT_COLS = [
    "database",
    "query",
    "target",
    "fident",
    "alnlen",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "evalue",
    "bits",
    "alntmscore",
]


def run(
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    context: dict[str, Any],
) -> dict[str, Any]:
    """Submit a 3D structure to Foldseek web server and download tabular hits."""
    query_path = inputs["query_structure"]
    table_out = outputs["hits_table"]
    summary_out = outputs["summary_report"]
    for p in (table_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    database = str(params.get("database", "afdb50"))
    search_mode = str(params.get("search_mode", "3diaa"))
    max_hits = int(params.get("max_hits", 100))
    poll_s = max(1, int(params.get("poll_interval_s", 5)))
    timeout_s = max(30, int(params.get("timeout_s", 600)))
    progress = context.get("progress")

    if progress:
        progress(f"Submitting {query_path.name} to Foldseek ({database})...")

    with query_path.open("rb") as fh:
        resp = requests.post(
            f"{_BASE_URL}/ticket",
            files={"q": (query_path.name, fh, "application/octet-stream")},
            data={"mode": search_mode, "database[]": [database]},
            timeout=60,
        )
    if resp.status_code >= 400:
        raise RuntimeError(f"Foldseek submission failed (HTTP {resp.status_code}): {resp.text[:300]}")
    ticket_id = resp.json().get("id")
    if not ticket_id:
        raise RuntimeError(f"Foldseek response missing ticket id: {resp.text[:300]}")

    deadline = time.monotonic() + timeout_s
    status = "PENDING"
    while time.monotonic() < deadline:
        st_resp = requests.get(f"{_BASE_URL}/ticket/{ticket_id}", timeout=30)
        if st_resp.status_code >= 400:
            raise RuntimeError(f"Foldseek status check failed (HTTP {st_resp.status_code}).")
        status = str(st_resp.json().get("status", "")).upper()
        if status == "COMPLETE":
            break
        if status in {"ERROR", "FAILED"}:
            raise RuntimeError(f"Foldseek job {ticket_id} failed on server: {st_resp.text[:300]}")
        if progress:
            progress(f"Foldseek job {ticket_id} status: {status}...")
        time.sleep(poll_s)

    if status != "COMPLETE":
        raise RuntimeError(f"Foldseek job {ticket_id} timed out after {timeout_s}s.")

    dl_resp = requests.get(f"{_BASE_URL}/result/download/{ticket_id}", timeout=120)
    if dl_resp.status_code >= 400:
        raise RuntimeError(f"Foldseek result download failed (HTTP {dl_resp.status_code}).")

    rows: list[list[str]] = []
    with tarfile.open(fileobj=io.BytesIO(dl_resp.content), mode="r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith(".m8"):
                continue
            db_name = Path(member.name).stem
            extracted = tf.extractfile(member)
            if extracted is None:
                continue
            text = extracted.read().decode("utf-8", errors="replace")
            for line in text.splitlines():
                if not line.strip():
                    continue
                parts = line.split("\t")
                rows.append([db_name, *parts[: len(_DEFAULT_COLS) - 1]])
                if len(rows) >= max_hits:
                    break
            if len(rows) >= max_hits:
                break

    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(_DEFAULT_COLS)
        writer.writerows(rows)

    summary = {
        "mode": "online",
        "ticket_id": ticket_id,
        "database": database,
        "search_mode": search_mode,
        "hits_count": len(rows),
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
