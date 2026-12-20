"""DNA reverse-complement, complement, reverse, and sliding-window GC% plotter."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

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


def transform_dna_batch_seqkit(records: list[tuple[str, str]], operation: str) -> tuple[list[tuple[str, str]], str]:
    """Use SeqKit (`seqkit seq`) for IUPAC-compliant reverse/complement transforms when available."""
    cleaned = [(hdr, "".join(ch for ch in seq if ch.isalpha())) for hdr, seq in records]
    if operation == "gc_only":
        return cleaned, "seqkit" if shutil.which("seqkit") else "python_fallback"
    seqkit_bin = shutil.which("seqkit")
    if not seqkit_bin:
        return [(hdr, transform_dna(seq, operation)) for hdr, seq in cleaned], "python_fallback"
    flags = {
        "reverse_complement": ["-r", "-p"],
        "complement": ["-p"],
        "reverse": ["-r"],
    }.get(operation, [])
    try:
        with tempfile.TemporaryDirectory() as tmp:
            t_in = Path(tmp) / "in.fasta"
            t_out = Path(tmp) / "out.fasta"
            t_in.write_text("".join(f">{i}\n{seq}\n" for i, (_, seq) in enumerate(cleaned)), encoding="utf-8")
            proc = subprocess.run(
                [seqkit_bin, "seq", "--seq-type", "dna", *flags, "-w", "0", "-o", str(t_out), str(t_in)],
                capture_output=True,
                text=True,
                timeout=120,
            )
            if proc.returncode == 0 and t_out.is_file():
                out_recs = parse_fasta(t_out.read_text(encoding="utf-8", errors="replace"))
                if len(out_recs) == len(cleaned):
                    return [(hdr, out_seq) for (hdr, _), (_, out_seq) in zip(cleaned, out_recs)], "seqkit"
    except (OSError, subprocess.SubprocessError):
        pass
    return [(hdr, transform_dna(seq, operation)) for hdr, seq in cleaned], "python_fallback"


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

    transformed_batch, engine_used = transform_dna_batch_seqkit(records, args.operation)
    out_fa: list[str] = []
    rows: list[dict[str, object]] = []
    first_seq = ""
    first_id = ""
    for idx, (hdr, transformed) in enumerate(transformed_batch):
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
    plot_p = args.plot_out.resolve()
    (plot_p.parent / "gc_profile.tsv").write_text(
        "pos_bp\tgc_pct\n" + "\n".join(f"{x}\t{y:.3f}" for x, y in zip(xs, ys)) + "\n",
        encoding="utf-8",
    )

    apply_publication_style(despine=True, grid_axis="y")
    fig, ax = plt.subplots(figsize=(9.8, 4.4), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="y", ax=ax)
    ax.plot(xs, ys, color="#2563EB", linewidth=1.7, label=f"Windowed GC% (w={args.window} bp)", zorder=4)
    ax.axhline(overall_gc, color="#059669", linestyle="--", linewidth=1.3, label=f"Mean GC: {overall_gc:.1f}%", zorder=3)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Nucleotide Position (bp)", fontsize=11.0, fontweight="bold")
    ax.set_ylabel("GC Content (%)", fontsize=11.0, fontweight="bold")
    ax.set_title(f"GC% Profile: {first_id} ({len(first_seq)} bp | {args.operation})", fontsize=11.5, fontweight="bold", pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.6)

    gc_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Sliding-Window DNA GC% Profile."""
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = [ln.split("\\t") for ln in (HERE / "gc_profile.tsv").read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
xs = [int(r[0]) for r in rows]; ys = [float(r[1]) for r in rows]

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(9.8, 4.4), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#E2E8F0", lw=0.65, zorder=0)
ax.plot(xs, ys, color="#2563EB", lw=1.7, label="Windowed GC% (w={args.window} bp)")
ax.axhline({overall_gc}, color="#059669", ls="--", lw=1.3, label="Mean GC: {overall_gc:.1f}%")
ax.set_ylim(0, 100)
ax.set_xlabel("Nucleotide Position (bp)", fontsize=11.0, fontweight="bold")
ax.set_ylabel("GC Content (%)", fontsize=11.0, fontweight="bold")
ax.set_title({f"GC% Profile: {first_id} ({len(first_seq)} bp | {args.operation})"!r}, fontsize=11.5, fontweight="bold")
ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.6)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=gc_script, close=True)

    print(f"dna-revcomp processed {len(records)} DNA sequence(s) ({args.operation}, engine={engine_used}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
