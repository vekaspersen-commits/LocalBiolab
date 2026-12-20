"""Shared FASTA design-candidate selection for structure folding tools."""

from __future__ import annotations

import re

_DESIGN_HEADER_RE = re.compile(
    r"(?:\bsample\s*=|\boverall_confidence\s*=|\bligand_confidence\s*=|\bseq_recovery\s*=|\bscore\s*=|\bT\s*=\s*[0-9])",
    re.IGNORECASE,
)
_SAMPLE_TAG_RE = re.compile(r"(?:\bsample\s*=|\bid\s*=|\bT\s*=\s*[0-9])", re.IGNORECASE)
_TAG_NUM_RE = {
    "overall_confidence": re.compile(r"\boverall_confidence\s*=\s*([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", re.IGNORECASE),
    "ligand_confidence": re.compile(r"\bligand_confidence\s*=\s*([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", re.IGNORECASE),
    "score": re.compile(r"\bscore\s*=\s*([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", re.IGNORECASE),
}


def parse_fasta_records(text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into ``(full_header, clean_alpha_sequence)`` tuples."""
    records: list[tuple[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_hdr is not None:
                seq = "".join(ch for ch in "".join(chunks).upper() if ch.isalpha())
                if seq:
                    records.append((cur_hdr, seq))
            cur_hdr = line[1:].strip() or f"chain_{len(records) + 1}"
            chunks = []
        elif cur_hdr is not None:
            chunks.append(line)
    if cur_hdr is not None:
        seq = "".join(ch for ch in "".join(chunks).upper() if ch.isalpha())
        if seq:
            records.append((cur_hdr, seq))
    return records


def _extract_metric(header: str, name: str) -> float | None:
    m = _TAG_NUM_RE[name].search(header)
    if not m:
        return None
    try:
        return float(m.group(1))
    except ValueError:
        return None


def select_design_fasta_records(
    records: list[tuple[str, str]],
    mode: str = "auto",
) -> tuple[list[tuple[str, str]], bool]:
    """Select the single top designed sequence when given MPNN/AntiFold candidate FASTA.

    Each item in ``records`` is ``(header_without_gt, clean_sequence)``.
    Returns ``(selected_records, selected_single_design)``.
    In ``auto`` mode, multi-sequence FASTA files without design-scoring tags
    are preserved as a multi-chain complex (multimer).
    """
    norm_mode = (mode or "auto").strip().lower()
    if len(records) <= 1 or norm_mode == "multimer":
        return records, False

    if norm_mode == "auto":
        has_design_tags = any(_DESIGN_HEADER_RE.search(hdr) for hdr, _ in records)
        if not has_design_tags:
            return records, False

    # ProteinMPNN / LigandMPNN put the native scaffold at index 0 without sample=/T=/id=.
    sample_candidates = [(idx, rec) for idx, rec in enumerate(records) if _SAMPLE_TAG_RE.search(rec[0])]
    pool = sample_candidates if sample_candidates else list(enumerate(records))

    # Rank by overall_confidence (desc), ligand_confidence (desc), or score (asc, lower NLL is better).
    has_overall = any(_extract_metric(rec[0], "overall_confidence") is not None for _, rec in pool)
    has_ligand = any(_extract_metric(rec[0], "ligand_confidence") is not None for _, rec in pool)
    has_score = any(_extract_metric(rec[0], "score") is not None for _, rec in pool)

    if has_overall:
        best_idx, best_rec = max(
            pool,
            key=lambda item: (
                _extract_metric(item[1][0], "overall_confidence")
                if _extract_metric(item[1][0], "overall_confidence") is not None
                else float("-inf"),
                -item[0],
            ),
        )
    elif has_ligand:
        best_idx, best_rec = max(
            pool,
            key=lambda item: (
                _extract_metric(item[1][0], "ligand_confidence")
                if _extract_metric(item[1][0], "ligand_confidence") is not None
                else float("-inf"),
                -item[0],
            ),
        )
    elif has_score:
        best_idx, best_rec = min(
            pool,
            key=lambda item: (
                _extract_metric(item[1][0], "score")
                if _extract_metric(item[1][0], "score") is not None
                else float("inf"),
                item[0],
            ),
        )
    else:
        best_idx, best_rec = pool[0]

    _ = best_idx
    return [best_rec], True
