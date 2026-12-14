"""MSA consensus sequence builder, per-column frequency table, and conservation logo plotter."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from typing import Any

_GAP_CHARS = frozenset("-. \t\r\n")
_CHEM_COLORS = {
    "K": "#2563EB", "R": "#2563EB", "H": "#60A5FA",
    "D": "#DC2626", "E": "#DC2626",
    "S": "#10B981", "T": "#10B981", "N": "#10B981", "Q": "#10B981", "C": "#14B8A6",
    "A": "#F59E0B", "V": "#F59E0B", "I": "#F59E0B", "L": "#F59E0B", "M": "#F59E0B",
    "F": "#D97706", "W": "#D97706", "Y": "#D97706", "P": "#64748B", "G": "#475569",
}


def parse_alignment(text: str) -> list[tuple[str, str]]:
    lines = text.splitlines()
    non_empty = [ln.strip() for ln in lines if ln.strip()]
    if not non_empty:
        return []
    first = non_empty[0]
    if first.startswith(">"):
        records: list[tuple[str, str]] = []
        cur: str | None = None
        chunks: list[str] = []
        for raw in lines:
            st = raw.strip()
            if not st:
                continue
            if st.startswith(">"):
                if cur is not None:
                    records.append((cur, "".join(chunks)))
                cur = st[1:].strip().split()[0] if st[1:].strip() else f"seq_{len(records) + 1}"
                chunks = []
            elif cur is not None:
                chunks.append(st)
        if cur is not None:
            records.append((cur, "".join(chunks)))
        return records
    if first.upper().startswith("# STOCKHOLM"):
        order: list[str] = []
        parts_map: dict[str, list[str]] = {}
        for raw in lines:
            st = raw.strip()
            if not st or st.startswith("#") or st == "//":
                continue
            sp = st.split()
            if len(sp) >= 2:
                if sp[0] not in parts_map:
                    order.append(sp[0])
                    parts_map[sp[0]] = []
                parts_map[sp[0]].append("".join(sp[1:]))
        return [(sid, "".join(parts_map[sid])) for sid in order]
    if first.upper().startswith("CLUSTAL"):
        order = []
        parts_map = {}
        for raw in lines[1:]:
            if not raw.strip() or raw[0].isspace():
                continue
            sp = raw.strip().split()
            if len(sp) >= 2:
                if sp[0] not in parts_map:
                    order.append(sp[0])
                    parts_map[sp[0]] = []
                parts_map[sp[0]].append(sp[1])
        return [(sid, "".join(parts_map[sid])) for sid in order]
    return []


def analyze_consensus(records: list[tuple[str, str]], threshold: float = 0.5) -> tuple[str, list[dict[str, Any]], bool]:
    width = max(len(s) for _, s in records)
    n_seqs = len(records)
    sample = "".join(ch for _, s in records[:50] for ch in s.upper() if ch.isalpha())
    is_dna = bool(sample) and (sum(1 for c in sample if c in "ACGTUN") / len(sample)) >= 0.90
    max_bits = 2.0 if is_dna else math.log2(20.0)
    ambig = "N" if is_dna else "X"

    consensus_chars: list[str] = []
    cols: list[dict[str, Any]] = []
    for c in range(width):
        counts: Counter[str] = Counter()
        gaps = 0
        for _, seq in records:
            ch = seq[c].upper() if c < len(seq) else "-"
            if ch in _GAP_CHARS:
                gaps += 1
            else:
                counts[ch] += 1
        non_gap = n_seqs - gaps
        gap_pct = 100.0 * gaps / max(1, n_seqs)
        if non_gap == 0:
            cols.append(
                {
                    "col": c + 1, "consensus": "-", "top_residue": "-",
                    "top_freq": 0.0, "info_bits": 0.0, "gap_pct": round(gap_pct, 2),
                    "top3": "-", "_stacks": [],
                }
            )
            continue

        top_res, top_cnt = counts.most_common(1)[0]
        top_freq = top_cnt / non_gap
        entropy = -sum((cnt / non_gap) * math.log2(cnt / non_gap) for cnt in counts.values() if cnt > 0)
        info_bits = max(0.0, max_bits - entropy) * (non_gap / max(1, n_seqs))
        call = top_res if top_freq >= threshold - 1e-6 else ambig
        if gap_pct <= 50.0:
            consensus_chars.append(call)

        top3 = ", ".join(f"{aa}:{100.0*cnt/non_gap:.0f}%" for aa, cnt in counts.most_common(3))
        stacks = [(aa, (cnt / non_gap) * info_bits) for aa, cnt in reversed(counts.most_common(4))]
        cols.append(
            {
                "col": c + 1,
                "consensus": call,
                "top_residue": top_res,
                "top_freq": round(top_freq, 3),
                "info_bits": round(info_bits, 3),
                "gap_pct": round(gap_pct, 2),
                "top3": top3,
                "_stacks": stacks,
            }
        )
    return "".join(consensus_chars), cols, is_dna


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute MSA consensus sequence and conservation logo.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--fasta-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--window-start", type=int, default=1)
    parser.add_argument("--window-len", type=int, default=60)
    args = parser.parse_args()

    records = parse_alignment(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No MSA sequences could be parsed from '{args.in_path}'.")

    consensus, cols, is_dna = analyze_consensus(records, threshold=args.threshold)
    for p in (args.fasta_out, args.table_out, args.plot_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    wrapped = "\n".join(consensus[i : i + 80] for i in range(0, len(consensus), 80))
    args.fasta_out.write_text(f">msa_consensus threshold={args.threshold:.2f} seqs={len(records)}\n{wrapped}\n", encoding="utf-8")

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["col", "consensus", "top_residue", "top_freq", "info_bits", "gap_pct", "top3"],
            delimiter="\t",
        )
        writer.writeheader()
        for r in cols:
            writer.writerow({k: v for k, v in r.items() if not k.startswith("_")})

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    s_idx = min(max(0, args.window_start - 1), max(0, len(cols) - 1))
    win = cols[s_idx : s_idx + max(10, args.window_len)]

    fig, ax = plt.subplots(figsize=(max(9.5, 0.19 * len(win) + 2.0), 4.4), dpi=220)
    for idx, col in enumerate(win):
        x = col["col"]
        bottom = 0.0
        for aa, height in col["_stacks"]:
            color = _CHEM_COLORS.get(aa, "#64748B")
            ax.bar(x, height, bottom=bottom, width=0.82, color=color, edgecolor="none")
            if height >= 0.55:
                ax.text(x, bottom + height * 0.5, aa, ha="center", va="center", fontsize=6.5, fontweight="bold", color="#FFFFFF")
            bottom += height

    max_y = 2.2 if is_dna else 4.5
    ax.set_ylim(0, max_y)
    ax.set_xlabel("Alignment Column (1-based)", fontsize=10)
    ax.set_ylabel("Information Content (bits)", fontsize=10)
    ax.set_title(
        f"MSA Conservation Logo ({len(records)} seqs | cols {win[0]['col']}-{win[-1]['col']} of {len(cols)})",
        fontsize=10.5,
        fontweight="bold",
    )
    ax.grid(axis="y", linestyle="--", alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)

    print(f"msa-consensus-logo generated {len(consensus)}-char consensus across {len(cols)} columns.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
