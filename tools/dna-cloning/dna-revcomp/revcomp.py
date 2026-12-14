"""DNA reverse-complement, complement, reverse, and sliding-window GC% plotter."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

_COMP_TABLE = str.maketrans(
    "ACGTURYKMSWBDHVNacgturykmswbdhvn",
    "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn",
)


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur_hdr is not None:
                records.append((cur_hdr, "".join(chunks)))
            cur_hdr = st[1:].strip() or f"dna_{len(records) + 1}"
            chunks = []
        elif cur_hdr is not None:
            chunks.append(st.replace(" ", ""))
    if cur_hdr is not None:
        records.append((cur_hdr, "".join(chunks)))
    return records


def transform_dna(seq: str, operation: str) -> str:
    clean = "".join(ch for ch in seq if ch.isalpha())
    if operation == "reverse_complement":
        return clean.translate(_COMP_TABLE)[::-1]
    if operation == "complement":
        return clean.translate(_COMP_TABLE)
    if operation == "reverse":
        return clean[::-1]
    return clean


def dna_metrics(seq: str) -> dict[str, float | int]:
    up = seq.upper()
    n = len(up)
    if n == 0:
        return {"length_nt": 0, "gc_pct": 0.0, "at_pct": 0.0, "n_count": 0, "approx_tm_c": 0.0}
    a = up.count("A")
    t = up.count("T") + up.count("U")
    g = up.count("G")
    c = up.count("C")
    gc = g + c
    at = a + t
    n_cnt = n - (gc + at)
    gc_pct = 100.0 * gc / n
    at_pct = 100.0 * at / n
    tm = (2.0 * at + 4.0 * gc) if n < 14 else (64.9 + 41.0 * (gc - 16.4) / n)
    return {
        "length_nt": n,
        "gc_pct": round(gc_pct, 2),
        "at_pct": round(at_pct, 2),
        "n_count": n_cnt,
        "approx_tm_c": round(tm, 1),
    }


def sliding_gc(seq: str, window: int) -> tuple[list[int], list[float]]:
    up = seq.upper()
    n = len(up)
    if n == 0:
        return [1], [0.0]
    w = min(max(1, window), n)
    step = max(1, (n - w) // 400 + 1)
    xs: list[int] = []
    ys: list[float] = []
    for start in range(0, n - w + 1, step):
        sub = up[start : start + w]
        gc = sub.count("G") + sub.count("C")
        xs.append(start + 1 + w // 2)
        ys.append(100.0 * gc / w)
    if not xs:
        gc = up.count("G") + up.count("C")
        return [1], [100.0 * gc / n]
    return xs, ys


def _wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> int:
    parser = argparse.ArgumentParser(description="DNA reverse complement and GC% profiler.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--dna-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument(
        "--operation",
        choices=["reverse_complement", "complement", "reverse", "gc_only"],
        default="reverse_complement",
    )
    parser.add_argument("--window", type=int, default=25)
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No FASTA DNA sequences found in '{args.in_path}'.")

    for p in (args.dna_out, args.table_out, args.plot_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    out_fa: list[str] = []
    rows: list[dict[str, object]] = []
    first_seq = ""
    first_id = ""
    for idx, (hdr, seq) in enumerate(records):
        transformed = transform_dna(seq, args.operation)
        sid = hdr.split()[0]
        m = dna_metrics(transformed)
        if idx == 0:
            first_seq = transformed
            first_id = sid
        out_fa.append(f">{hdr} [{args.operation}]\n{_wrap(transformed)}\n")
        rows.append(
            {
                "sequence_id": sid,
                "operation": args.operation,
                "length_nt": m["length_nt"],
                "gc_pct": m["gc_pct"],
                "at_pct": m["at_pct"],
                "n_ambig": m["n_count"],
                "approx_tm_c": m["approx_tm_c"],
            }
        )

    args.dna_out.write_text("".join(out_fa), encoding="utf-8")
    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sequence_id", "operation", "length_nt", "gc_pct", "at_pct", "n_ambig", "approx_tm_c"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    xs, ys = sliding_gc(first_seq, args.window)
    overall_gc = float(rows[0]["gc_pct"]) if rows else 0.0
    fig, ax = plt.subplots(figsize=(9.5, 4.2), dpi=220)
    ax.plot(xs, ys, color="#2563EB", linewidth=1.6, label=f"Windowed GC% (w={args.window} bp)")
    ax.axhline(overall_gc, color="#10B981", linestyle="--", linewidth=1.2, label=f"Mean GC: {overall_gc:.1f}%")
    ax.set_ylim(0, 100)
    ax.set_xlabel("Nucleotide Position (bp)", fontsize=10)
    ax.set_ylabel("GC Content (%)", fontsize=10)
    ax.set_title(f"GC% Profile: {first_id} ({len(first_seq)} bp | {args.operation})", fontsize=11, fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(loc="upper right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(args.plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)

    print(f"dna-revcomp processed {len(records)} DNA sequence(s) ({args.operation}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
