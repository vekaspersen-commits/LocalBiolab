"""Sequence & alignment dataset QC statistics, length-range shares, and plot generator."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
import math
import re
from pathlib import Path
from typing import Any

_GAP_CHARS = frozenset("-. \t\r\n*")
_NT_LETTERS = frozenset("ACGTUN")
_HYDROPHOBIC_AA = frozenset("AILMFWV")
_POLAR_AA = frozenset("STNQYC")
_CHARGED_AA = frozenset("DEKRH")
_STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_NICE_STEPS = (
    1, 2, 5, 10, 20, 25, 40, 50, 75, 100,
    150, 200, 250, 300, 400, 500, 750, 1000,
    1500, 2000, 2500, 5000,
)
_RANGE_TOKEN_RE = re.compile(
    r"^(<=|>=|<|>)?\s*(\d+)(?:\s*-\s*(\d+))?$"
)


def parse_bio_sequences(text: str) -> list[tuple[str, str]]:
    """Parse FASTA, Stockholm, Clustal, or GenBank sequence records into (id, raw_sequence)."""
    lines = text.splitlines()
    non_empty = [ln.strip() for ln in lines if ln.strip()]
    if not non_empty:
        return []

    first = non_empty[0]
    if first.startswith(">"):
        records: list[tuple[str, str]] = []
        cur_id: str | None = None
        chunks: list[str] = []
        for raw in lines:
            st = raw.strip()
            if not st:
                continue
            if st.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(chunks)))
                cur_id = st[1:].strip().split()[0] if st[1:].strip() else f"seq_{len(records) + 1}"
                chunks = []
            elif cur_id is not None:
                chunks.append(st)
        if cur_id is not None:
            records.append((cur_id, "".join(chunks)))
        return records

    if first.upper().startswith("# STOCKHOLM"):
        seq_order: list[str] = []
        seq_parts: dict[str, list[str]] = {}
        for raw in lines:
            st = raw.strip()
            if not st or st.startswith("#"):
                continue
            if st == "//":
                break
            parts = st.split()
            if len(parts) < 2:
                continue
            sid, frag = parts[0], "".join(parts[1:])
            if sid not in seq_parts:
                seq_order.append(sid)
                seq_parts[sid] = []
            seq_parts[sid].append(frag)
        return [(sid, "".join(seq_parts[sid])) for sid in seq_order]

    if first.upper().startswith("CLUSTAL"):
        seq_order = []
        seq_parts = {}
        for raw in lines[1:]:
            if not raw.strip():
                continue
            if raw[0].isspace():
                continue
            parts = raw.strip().split()
            if len(parts) < 2:
                continue
            sid, frag = parts[0], parts[1]
            if sid not in seq_parts:
                seq_order.append(sid)
                seq_parts[sid] = []
            seq_parts[sid].append(frag)
        return [(sid, "".join(seq_parts[sid])) for sid in seq_order]

    if first.upper().startswith("LOCUS "):
        records = []
        cur_id = "genbank_entry"
        in_origin = False
        chunks = []
        for raw in lines:
            up = raw.strip().upper()
            if up.startswith("LOCUS "):
                parts = raw.split()
                cur_id = parts[1] if len(parts) > 1 else f"entry_{len(records) + 1}"
                in_origin = False
                chunks = []
            elif up.startswith("ORIGIN"):
                in_origin = True
            elif up == "//":
                if chunks:
                    records.append((cur_id, "".join(chunks)))
                in_origin = False
                chunks = []
            elif in_origin:
                chunks.append("".join(ch for ch in raw if ch.isalpha()))
        if chunks:
            records.append((cur_id, "".join(chunks)))
        return records

    return []


def detect_alphabet_unit(ungapped_seqs: list[str], unit_override: str = "auto") -> tuple[str, str]:
    """Return ('protein'|'nucleotide', 'aa'|'nt') based on override or residue letters."""
    norm = unit_override.strip().lower()
    if norm == "aa":
        return "protein", "aa"
    if norm == "nt":
        return "nucleotide", "nt"

    total = 0
    nt_like = 0
    for seq in ungapped_seqs[:200]:
        for ch in seq.upper():
            if ch.isalpha():
                total += 1
                if ch in _NT_LETTERS:
                    nt_like += 1
    if total > 0 and (nt_like / total) >= 0.90:
        return "nucleotide", "nt"
    return "protein", "aa"


def _choose_auto_step(min_len: int, max_len: int) -> int:
    span = max(1, max_len - min_len)
    raw = max(1.0, span / 8.0)
    for cand in _NICE_STEPS:
        if cand >= raw:
            return cand
    return max(1000, int(math.ceil(raw / 1000.0) * 1000))


def _parse_custom_ranges(spec: str, unit: str) -> list[dict[str, Any]]:
    raw_tokens = [tok.strip() for tok in spec.split(",") if tok.strip()]
    if not raw_tokens:
        return []

    parsed: list[dict[str, Any]] = []
    for raw in raw_tokens:
        cleaned = re.sub(r"\s*(aa|nt|bp)$", "", raw, flags=re.IGNORECASE).strip()
        m = _RANGE_TOKEN_RE.match(cleaned)
        if not m:
            raise ValueError(
                f"Invalid custom length range {raw!r}. Use tokens like '<440, 440-480, 480-520, >520'."
            )
        op, a_str, b_str = m.group(1), m.group(2), m.group(3)
        a_val = int(a_str)
        if b_str is not None:
            if op is not None:
                raise ValueError(f"Cannot combine operator '{op}' with range '{a_str}-{b_str}'.")
            b_val = int(b_str)
            lo, hi = (a_val, b_val) if a_val <= b_val else (b_val, a_val)
            parsed.append({"kind": "band", "lo": lo, "hi": hi, "label": f"{lo}-{hi} {unit}"})
        elif op == "<":
            parsed.append({"kind": "lt", "lo": None, "hi": a_val, "inc_hi": False, "label": f"<{a_val} {unit}"})
        elif op == "<=":
            parsed.append({"kind": "lt", "lo": None, "hi": a_val, "inc_hi": True, "label": f"<={a_val} {unit}"})
        elif op == ">":
            parsed.append({"kind": "gt", "lo": a_val, "hi": None, "inc_lo": False, "label": f">{a_val} {unit}"})
        elif op == ">=":
            parsed.append({"kind": "gt", "lo": a_val, "hi": None, "inc_lo": True, "label": f">={a_val} {unit}"})
        else:
            parsed.append({"kind": "band", "lo": a_val, "hi": a_val, "label": f"{a_val} {unit}"})

    # Make adjacent closed bands [A, B], [B, C] non-overlapping on boundary B unless standalone/final
    for idx, bkt in enumerate(parsed):
        if bkt["kind"] == "band":
            bkt["inc_lo"] = True
            next_bkt = parsed[idx + 1] if idx + 1 < len(parsed) else None
            if (
                next_bkt is not None
                and bkt["lo"] < bkt["hi"]
                and next_bkt.get("lo") == bkt["hi"]
                and next_bkt.get("inc_lo", True)
            ):
                bkt["inc_hi"] = False
            else:
                bkt["inc_hi"] = True
    return parsed


def _bucket_matches(length: int, bkt: dict[str, Any]) -> bool:
    kind = bkt["kind"]
    if kind == "lt":
        return length <= bkt["hi"] if bkt["inc_hi"] else length < bkt["hi"]
    if kind == "gt":
        return length >= bkt["lo"] if bkt["inc_lo"] else length > bkt["lo"]
    lo, hi = bkt["lo"], bkt["hi"]
    low_ok = length >= lo
    high_ok = length <= hi if bkt.get("inc_hi", True) else length < hi
    return low_ok and high_ok


def build_length_bins(
    lengths: list[int],
    bin_width: int = 40,
    custom_ranges: str = "",
    unit: str = "aa",
    ref_len: int | None = None,
) -> list[dict[str, Any]]:
    """Compute per-length-range sequence counts, percentage shares, and readable summaries."""
    if not lengths:
        return []

    total = len(lengths)
    min_len = min(lengths)
    max_len = max(lengths)
    ordered_sorted = sorted(lengths)
    median_val = float(ordered_sorted[total // 2]) if total % 2 == 1 else (ordered_sorted[total // 2 - 1] + ordered_sorted[total // 2]) / 2.0

    buckets: list[dict[str, Any]]
    if custom_ranges.strip():
        buckets = _parse_custom_ranges(custom_ranges, unit)
        counts = [0] * len(buckets)
        other_count = 0
        for length in lengths:
            hit = False
            for idx, bkt in enumerate(buckets):
                if _bucket_matches(length, bkt):
                    counts[idx] += 1
                    hit = True
                    break
            if not hit:
                other_count += 1
        if other_count > 0:
            buckets.append({"kind": "other", "lo": None, "hi": None, "label": "Outside custom ranges"})
            counts.append(other_count)
    else:
        step = int(bin_width) if int(bin_width) > 0 else _choose_auto_step(min_len, max_len)
        start = (min_len // step) * step
        raw_bin_estimate = ((max_len - start) // step) + 1
        use_underflow = False
        use_overflow = False
        reg_start = start
        reg_end_max = max_len

        if raw_bin_estimate > 16:
            p1 = _percentile(ordered_sorted, 0.01)
            p99 = _percentile(ordered_sorted, 0.99)
            main_lo = (int(math.floor(p1)) // step) * step
            main_hi = int(math.ceil(p99 / step)) * step
            if main_hi <= main_lo:
                main_hi = main_lo + step
            if min_len < main_lo and (main_lo - min_len) >= 3 * step:
                use_underflow = True
                reg_start = main_lo
            if max_len > main_hi and (max_len - main_hi) >= 3 * step:
                use_overflow = True
                reg_end_max = main_hi

        if int(bin_width) <= 0 and (((reg_end_max - reg_start) // step) + 1) > 24:
            step = _choose_auto_step(reg_start, reg_end_max)
            reg_start = (reg_start // step) * step

        buckets = []
        if use_underflow:
            buckets.append(
                {
                    "kind": "lt",
                    "lo": None,
                    "hi": reg_start,
                    "inc_hi": False,
                    "label": f"<{reg_start} {unit}",
                    "outlier_note": f"outliers down to {min_len} {unit}",
                }
            )

        lo = reg_start
        overflow_lo = reg_end_max
        while lo <= reg_end_max:
            hi = lo + (step - 1 if step == 1 else step)
            is_last_regular = (step == 1) or (hi >= reg_end_max)
            label = f"{lo} {unit}" if step == 1 else f"{lo}-{hi} {unit}"
            buckets.append(
                {
                    "kind": "band",
                    "lo": lo,
                    "hi": hi,
                    "inc_hi": is_last_regular,
                    "label": label,
                }
            )
            if is_last_regular:
                overflow_lo = hi
                break
            lo += step

        if use_overflow:
            buckets.append(
                {
                    "kind": "gt",
                    "lo": overflow_lo,
                    "hi": None,
                    "inc_lo": False,
                    "label": f">{overflow_lo} {unit}",
                    "outlier_note": f"outliers up to {max_len} {unit}",
                }
            )

        counts = [0] * len(buckets)
        for length in lengths:
            for idx, bkt in enumerate(buckets):
                if _bucket_matches(length, bkt):
                    counts[idx] += 1
                    break

    max_count = max(counts) if counts else 0
    rows: list[dict[str, Any]] = []
    cum_count = 0
    for bkt, count in zip(buckets, counts):
        cum_count += count
        share_pct = round(100.0 * count / total, 2)
        cum_pct = round(100.0 * cum_count / total, 2)
        notes: list[str] = []
        if count == max_count and count > 0:
            notes.append("modal bin")
        if bkt["kind"] != "other":
            if _bucket_matches(int(round(median_val)), bkt):
                notes.append("contains median")
            if ref_len is not None and _bucket_matches(ref_len, bkt):
                notes.append("contains reference")
        if count > 0 and bkt.get("outlier_note"):
            notes.append(bkt["outlier_note"])

        lo_val = bkt.get("lo")
        hi_val = bkt.get("hi")
        summary_text = f"{share_pct:.1f}% of sequences ({count}/{total}) are in {bkt['label']}"
        rows.append(
            {
                "range_label": bkt["label"],
                "min_len": "" if lo_val is None else str(lo_val),
                "max_len": "" if hi_val is None else str(hi_val),
                "sequence_count": count,
                "share_pct": share_pct,
                "cumulative_pct": cum_pct,
                "summary": summary_text,
                "note": "; ".join(notes),
            }
        )
    return rows


def _percentile(sorted_vals: list[int], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return 0.0
    if n == 1:
        return float(sorted_vals[0])
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return float(sorted_vals[lo]) * (1.0 - frac) + float(sorted_vals[hi]) * frac


def compute_general_stats(
    records: list[tuple[str, str]],
    strip_gaps: bool,
    unit_override: str,
    bin_rows: list[dict[str, Any]],
    ref_record: tuple[str, str] | None = None,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Compute comprehensive sequence/alignment QC metrics and composition summary."""
    raw_widths = [len(seq) for _, seq in records]
    proc_seqs = [
        ("".join(ch for ch in seq if ch not in _GAP_CHARS) if strip_gaps else seq)
        for _, seq in records
    ]
    lengths = [len(s) for s in proc_seqs]
    seq_type, unit = detect_alphabet_unit(proc_seqs, unit_override)

    ref_len: int | None = None
    ref_id = ""
    if ref_record is not None:
        ref_id = ref_record[0]
        ref_clean = "".join(ch for ch in ref_record[1] if ch not in _GAP_CHARS) if strip_gaps else ref_record[1]
        ref_len = len(ref_clean)

    total = len(lengths)
    sorted_lens = sorted(lengths)
    unique_count = len({s.upper() for s in proc_seqs})
    dup_count = total - unique_count
    dup_pct = round(100.0 * dup_count / total, 2) if total else 0.0

    mean_len = sum(lengths) / total if total else 0.0
    var_len = sum((x - mean_len) ** 2 for x in lengths) / total if total else 0.0
    std_len = math.sqrt(var_len)
    median_len = _percentile(sorted_lens, 0.50)
    q1 = _percentile(sorted_lens, 0.25)
    q3 = _percentile(sorted_lens, 0.75)
    p5 = _percentile(sorted_lens, 0.05)
    p95 = _percentile(sorted_lens, 0.95)
    iqr = q3 - q1

    min_idx = min(range(total), key=lambda i: lengths[i])
    max_idx = max(range(total), key=lambda i: lengths[i])

    # Raw alignment / gap metrics (even when strip_gaps=True)
    raw_min = min(raw_widths)
    raw_max = max(raw_widths)
    is_aligned = (total > 1 and raw_min == raw_max and raw_min > 0)
    total_raw_chars = sum(raw_widths)
    total_gap_chars = sum(sum(1 for ch in seq if ch in "-.") for _, seq in records)
    gap_pct = round(100.0 * total_gap_chars / total_raw_chars, 2) if total_raw_chars else 0.0
    mean_gaps_per_seq = round(total_gap_chars / total, 2) if total else 0.0

    # Residue / nucleotide composition across processed sequences
    aa_counts: Counter[str] = Counter()
    total_res = 0
    for s in proc_seqs:
        up = s.upper()
        total_res += len(up)
        aa_counts.update(ch for ch in up if ch.isalpha())
    total_alpha = sum(aa_counts.values())

    top5_str = ", ".join(
        f"{ch} ({100.0 * cnt / total_alpha:.1f}%)"
        for ch, cnt in aa_counts.most_common(5)
    ) if total_alpha else "n/a"

    if seq_type == "nucleotide":
        gc_cnt = aa_counts.get("G", 0) + aa_counts.get("C", 0)
        ambig_cnt = sum(cnt for ch, cnt in aa_counts.items() if ch not in _NT_LETTERS) + aa_counts.get("N", 0)
        comp_metrics = {
            "gc_content_pct": round(100.0 * gc_cnt / total_alpha, 2) if total_alpha else 0.0,
            "ambiguous_pct": round(100.0 * ambig_cnt / total_alpha, 2) if total_alpha else 0.0,
        }
    else:
        hydro_cnt = sum(aa_counts.get(a, 0) for a in _HYDROPHOBIC_AA)
        polar_cnt = sum(aa_counts.get(a, 0) for a in _POLAR_AA)
        charged_cnt = sum(aa_counts.get(a, 0) for a in _CHARGED_AA)
        ambig_cnt = sum(cnt for ch, cnt in aa_counts.items() if ch not in _STANDARD_AA)
        comp_metrics = {
            "hydrophobic_pct": round(100.0 * hydro_cnt / total_alpha, 2) if total_alpha else 0.0,
            "polar_pct": round(100.0 * polar_cnt / total_alpha, 2) if total_alpha else 0.0,
            "charged_pct": round(100.0 * charged_cnt / total_alpha, 2) if total_alpha else 0.0,
            "ambiguous_pct": round(100.0 * ambig_cnt / total_alpha, 2) if total_alpha else 0.0,
        }

    modal_bin = max(bin_rows, key=lambda r: int(r["sequence_count"])) if bin_rows else None

    stat_rows: list[dict[str, str]] = [
        {"metric": "Total Sequences", "value": str(total), "unit": "sequences", "note": "Total parsed records in input"},
        {"metric": "Unique Sequences", "value": f"{unique_count} ({100.0 - dup_pct:.1f}%)", "unit": "sequences", "note": f"{dup_count} exact duplicate(s) ({dup_pct:.1f}%)"},
        {"metric": "Sequence Type", "value": seq_type, "unit": unit, "note": f"Measured length in {'ungapped residues/bases' if strip_gaps else 'raw columns'}"},
        {"metric": "Total Residues / Bases", "value": str(total_res), "unit": unit, "note": "Sum of lengths across all sequences"},
        {"metric": "Min Length", "value": str(sorted_lens[0]), "unit": unit, "note": f"Shortest: {records[min_idx][0]}"},
        {"metric": "P5 Length", "value": f"{p5:.1f}", "unit": unit, "note": "5th percentile length"},
        {"metric": "Q1 (25th Percentile)", "value": f"{q1:.1f}", "unit": unit, "note": "Lower quartile length"},
        {"metric": "Median Length", "value": f"{median_len:.1f}", "unit": unit, "note": "50th percentile length"},
        {"metric": "Mean Length", "value": f"{mean_len:.2f} +/- {std_len:.2f}", "unit": unit, "note": "Arithmetic mean +/- SD"},
        {"metric": "Q3 (75th Percentile)", "value": f"{q3:.1f}", "unit": unit, "note": "Upper quartile length"},
        {"metric": "P95 Length", "value": f"{p95:.1f}", "unit": unit, "note": "95th percentile length"},
        {"metric": "IQR (Q3 - Q1)", "value": f"{iqr:.1f}", "unit": unit, "note": "Interquartile spread of lengths"},
        {"metric": "Max Length", "value": str(sorted_lens[-1]), "unit": unit, "note": f"Longest: {records[max_idx][0]}"},
        {"metric": "Alignment Width", "value": f"{raw_min}" if raw_min == raw_max else f"{raw_min}-{raw_max}", "unit": "cols", "note": "Uniform aligned MSA" if is_aligned else "Unaligned / variable-width FASTA"},
        {"metric": "Gap Characters ('-' / '.')", "value": f"{gap_pct:.2f}%", "unit": "%", "note": f"Mean {mean_gaps_per_seq:.1f} gap chars per sequence"},
    ]

    if modal_bin is not None:
        stat_rows.append(
            {
                "metric": "Most Common Length Range",
                "value": f"{modal_bin['range_label']} ({modal_bin['share_pct']:.1f}%)",
                "unit": "%",
                "note": modal_bin["summary"],
            }
        )

    if ref_len is not None and ref_len > 0:
        within_10 = sum(1 for x in lengths if 0.90 * ref_len <= x <= 1.10 * ref_len)
        within_15 = sum(1 for x in lengths if 0.85 * ref_len <= x <= 1.15 * ref_len)
        stat_rows.append(
            {
                "metric": f"Within +/-10% of Reference ({ref_len} {unit})",
                "value": f"{100.0 * within_10 / total:.1f}% ({within_10}/{total})",
                "unit": "%",
                "note": f"Reference {ref_id}: {round(0.9 * ref_len)}-{round(1.1 * ref_len)} {unit}",
            }
        )
        stat_rows.append(
            {
                "metric": f"Within +/-15% of Reference ({ref_len} {unit})",
                "value": f"{100.0 * within_15 / total:.1f}% ({within_15}/{total})",
                "unit": "%",
                "note": f"Reference {ref_id}: {round(0.85 * ref_len)}-{round(1.15 * ref_len)} {unit}",
            }
        )

    if seq_type == "nucleotide":
        stat_rows.append({"metric": "GC Content", "value": f"{comp_metrics['gc_content_pct']:.2f}%", "unit": "%", "note": f"Top bases: {top5_str}"})
    else:
        stat_rows.append(
            {
                "metric": "Amino Acid Classes",
                "value": (
                    f"Hydrophobic {comp_metrics['hydrophobic_pct']:.1f}% | "
                    f"Polar {comp_metrics['polar_pct']:.1f}% | "
                    f"Charged {comp_metrics['charged_pct']:.1f}%"
                ),
                "unit": "%",
                "note": f"Top residues: {top5_str}",
            }
        )
    stat_rows.append(
        {"metric": "Ambiguous / Non-Standard Residues", "value": f"{comp_metrics['ambiguous_pct']:.2f}%", "unit": "%", "note": "X, B, Z, U, O, or N letters"}
    )

    summary_json: dict[str, Any] = {
        "total_sequences": total,
        "unique_sequences": unique_count,
        "duplicate_sequences": dup_count,
        "duplicate_pct": dup_pct,
        "sequence_type": seq_type,
        "unit": unit,
        "strip_gaps": strip_gaps,
        "is_uniform_alignment": is_aligned,
        "raw_width_min": raw_min,
        "raw_width_max": raw_max,
        "gap_fraction_pct": gap_pct,
        "mean_gaps_per_seq": mean_gaps_per_seq,
        "length_stats": {
            "min": sorted_lens[0],
            "p5": round(p5, 2),
            "q1": round(q1, 2),
            "median": round(median_len, 2),
            "mean": round(mean_len, 2),
            "std_dev": round(std_len, 2),
            "q3": round(q3, 2),
            "p95": round(p95, 2),
            "iqr": round(iqr, 2),
            "max": sorted_lens[-1],
            "total_residues": total_res,
            "shortest_id": records[min_idx][0],
            "longest_id": records[max_idx][0],
        },
        "reference": {"id": ref_id, "length": ref_len} if ref_len is not None else None,
        "composition": {**comp_metrics, "top_5": dict(aa_counts.most_common(5))},
        "length_bins": bin_rows,
        "general_stats": stat_rows,
        "_aa_counts": dict(aa_counts.most_common(12)),
    }
    return stat_rows, summary_json


def render_distribution_plot(
    bin_rows: list[dict[str, Any]],
    summary: dict[str, Any],
    plot_out: Path,
) -> None:
    """Render a 2-panel sequence length-share and composition PNG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    labels = [r["range_label"] for r in bin_rows]
    shares = [float(r["share_pct"]) for r in bin_rows]
    counts = [int(r["sequence_count"]) for r in bin_rows]
    notes = [r.get("note", "") for r in bin_rows]

    colors = []
    for n in notes:
        if "contains reference" in n:
            colors.append("#10B981")
        elif "modal bin" in n:
            colors.append("#3B82F6")
        else:
            colors.append("#64748B")

    fig_w = min(15.5, max(12.2, 0.55 * len(labels) + 7.0))
    fig, (ax_len, ax_comp) = plt.subplots(
        1,
        2,
        figsize=(fig_w, 5.6),
        dpi=220,
        gridspec_kw={"width_ratios": [1.35, 1.0]},
    )

    x_pos = list(range(len(labels)))
    bars = ax_len.bar(x_pos, shares, color=colors, edgecolor="none", width=0.66)
    ax_len.set_xticks(x_pos)
    rot = 32 if len(labels) >= 5 else 0
    ha = "right" if rot > 0 else "center"
    ax_len.set_xticklabels(labels, fontsize=8.5, rotation=rot, ha=ha)
    max_share = max(shares) if shares else 10.0
    ax_len.set_ylim(0, max(12.0, max_share * 1.24))
    unit = summary["unit"]
    ax_len.set_xlabel(f"Length Range ({unit})", fontsize=10)
    ax_len.set_ylabel("Share of Sequences (%)", fontsize=10)
    ls = summary["length_stats"]
    ax_len.set_title(
        f"Length Distribution ({summary['total_sequences']} seqs | median {ls['median']:.0f} {unit})",
        fontsize=11,
        fontweight="bold",
    )
    ax_len.grid(axis="y", linestyle="--", alpha=0.3)
    for bar, cnt, sh in zip(bars, counts, shares):
        val_label = f"{sh:.1f}%\n({cnt})" if len(labels) <= 10 else f"{sh:.1f}%"
        ax_len.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() + max_share * 0.015 + 0.35,
            val_label,
            va="bottom",
            ha="center",
            fontsize=8.0,
            color="#1E293B",
        )

    aa_items = list((summary.get("_aa_counts") or {}).items())[:10]
    aa_total = max(1, sum((summary.get("_aa_counts") or {}).values()))
    if aa_items:
        res_labels = [k for k, _ in aa_items]
        res_pcts = [100.0 * v / aa_total for _, v in aa_items]
        x_pos = list(range(len(res_labels)))
        ax_comp.bar(x_pos, res_pcts, color="#0EA5E9", width=0.65)
        ax_comp.set_xticks(x_pos)
        ax_comp.set_xticklabels(res_labels, fontsize=9, fontweight="bold")
        ax_comp.set_ylabel("Residue Frequency (%)", fontsize=10)
    ax_comp.set_title("Top Residue Composition & QC Summary", fontsize=11, fontweight="bold")
    ax_comp.grid(axis="y", linestyle="--", alpha=0.3)

    ref_info = summary.get("reference")
    qc_lines = [
        f"Total seqs: {summary['total_sequences']}  (Unique: {summary['unique_sequences']})",
        f"Range: {ls['min']}-{ls['max']} {unit}  (IQR: {ls['iqr']:.1f})",
        f"Mean +/- SD: {ls['mean']:.1f} +/- {ls['std_dev']:.1f} {unit}",
        f"Aligned: {'Yes' if summary['is_uniform_alignment'] else 'No'}  |  Gaps: {summary['gap_fraction_pct']:.2f}%",
    ]
    if ref_info:
        qc_lines.append(f"Ref ({ref_info['id'][:18]}): {ref_info['length']} {unit}")
    ax_comp.text(
        0.97,
        0.97,
        "\n".join(qc_lines),
        transform=ax_comp.transAxes,
        va="top",
        ha="right",
        fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "alpha": 0.94},
    )

    fig.tight_layout()
    fig.savefig(plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute sequence/MSA length shares and QC statistics.")
    parser.add_argument("--in", dest="input_path", type=Path, required=True)
    parser.add_argument("--reference", default="")
    parser.add_argument("--bins-out", type=Path, required=True)
    parser.add_argument("--stats-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--bin-width", type=int, default=40)
    parser.add_argument("--custom-ranges", default="")
    parser.add_argument("--strip-gaps", default="true")
    parser.add_argument("--unit", choices=["auto", "aa", "nt"], default="auto")
    args = parser.parse_args()

    raw_text = args.input_path.read_text(encoding="utf-8", errors="replace")
    records = parse_bio_sequences(raw_text)
    if not records:
        raise RuntimeError(f"No sequence records could be parsed from '{args.input_path}'.")

    strip_gaps = str(args.strip_gaps).strip().lower() in ("true", "1", "yes", "on")
    proc_seqs = [
        ("".join(ch for ch in seq if ch not in _GAP_CHARS) if strip_gaps else seq)
        for _, seq in records
    ]
    lengths = [len(s) for s in proc_seqs]
    _, unit = detect_alphabet_unit(proc_seqs, args.unit)

    ref_record: tuple[str, str] | None = None
    ref_len: int | None = None
    ref_arg = args.reference.strip()
    if ref_arg and Path(ref_arg).is_file():
        ref_recs = parse_bio_sequences(Path(ref_arg).read_text(encoding="utf-8", errors="replace"))
        if ref_recs:
            ref_record = ref_recs[0]
            ref_clean = "".join(ch for ch in ref_record[1] if ch not in _GAP_CHARS) if strip_gaps else ref_record[1]
            ref_len = len(ref_clean)

    bin_rows = build_length_bins(
        lengths=lengths,
        bin_width=args.bin_width,
        custom_ranges=args.custom_ranges,
        unit=unit,
        ref_len=ref_len,
    )
    stat_rows, summary = compute_general_stats(
        records=records,
        strip_gaps=strip_gaps,
        unit_override=args.unit,
        bin_rows=bin_rows,
        ref_record=ref_record,
    )

    for p in (args.bins_out, args.stats_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.bins_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["range_label", "min_len", "max_len", "sequence_count", "share_pct", "cumulative_pct", "summary", "note"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(bin_rows)

    with args.stats_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["metric", "value", "unit", "note"], delimiter="\t")
        writer.writeheader()
        writer.writerows(stat_rows)

    render_distribution_plot(bin_rows, summary, args.plot_out)

    clean_summary = {k: v for k, v in summary.items() if not k.startswith("_")}
    args.summary_out.write_text(json.dumps(clean_summary, indent=2) + "\n", encoding="utf-8")

    modal = max(bin_rows, key=lambda r: int(r["sequence_count"]))
    print(f"seq-stats analyzed {summary['total_sequences']} sequences; modal bin: {modal['summary']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
