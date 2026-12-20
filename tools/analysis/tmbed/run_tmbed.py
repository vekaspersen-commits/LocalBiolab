#!/usr/bin/env python3
"""Run TMbed (ProtT5-XL-U50) transmembrane & signal peptide prediction."""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_TMBED_REPO_URL = "https://github.com/BernhoferM/TMbed.git"
_LABEL_DESC = {
    "H": "TM_helix_in_to_out",
    "h": "TM_helix_out_to_in",
    "B": "TM_strand_in_to_out",
    "b": "TM_strand_out_to_in",
    "S": "signal_peptide",
    ".": "non_transmembrane",
    "i": "inside_cytoplasmic",
    "o": "outside_extracellular",
}


def _extract_segments(labels: str, target_chars: set[str]) -> list[tuple[int, int, str]]:
    """Collapse contiguous residue runs matching target_chars into 1-based (start, end, code)."""
    segs: list[tuple[int, int, str]] = []
    start: int | None = None
    cur_code = ""
    for idx, ch in enumerate(labels, start=1):
        if ch in target_chars:
            if start is None:
                start = idx
                cur_code = ch
            elif ch != cur_code:
                segs.append((start, idx - 1, cur_code))
                start = idx
                cur_code = ch
        elif start is not None:
            segs.append((start, idx - 1, cur_code))
            start = None
            cur_code = ""
    if start is not None:
        segs.append((start, len(labels), cur_code))
    return segs


def parse_tmbed_3line(text: str) -> list[dict[str, Any]]:
    """Parse TMbed 3-line output format (>header, sequence, labels) into structured records."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    records: list[dict[str, Any]] = []
    i = 0
    while i + 2 < len(lines):
        if not lines[i].startswith(">"):
            i += 1
            continue
        seq_id = lines[i][1:].split()[0]
        seq = lines[i + 1]
        labels = lines[i + 2]
        i += 3

        sp_segs = _extract_segments(labels, {"S"})
        helix_segs = _extract_segments(labels, {"H", "h"})
        strand_segs = _extract_segments(labels, {"B", "b"})
        has_sp = len(sp_segs) > 0
        sp_end = sp_segs[0][1] if has_sp else 0

        if helix_segs:
            topo_class = "alpha_TM" + ("+SP" if has_sp else "")
        elif strand_segs:
            topo_class = "beta_barrel_TM" + ("+SP" if has_sp else "")
        elif has_sp:
            topo_class = "secreted_SP"
        else:
            topo_class = "soluble"

        all_segs = sorted(sp_segs + helix_segs + strand_segs, key=lambda t: t[0])
        seg_str = ";".join(f"{code}:{s}-{e}" for s, e, code in all_segs) if all_segs else "none"
        records.append(
            {
                "sequence_id": seq_id,
                "length_aa": len(seq),
                "has_signal_peptide": has_sp,
                "sp_end_aa": sp_end,
                "n_tm_helices": len(helix_segs),
                "n_tm_strands": len(strand_segs),
                "topology_class": topo_class,
                "segment_ranges": seg_str,
                "sequence": seq,
                "labels": labels,
            }
        )
    return records


def _ensure_tmbed_installed(cache_dir: Path) -> None:
    """Install TMbed from GitHub into the active isolated Pixi env on first run."""
    try:
        import tmbed  # noqa: F401
        return
    except ImportError:
        pass
    repo_dir = cache_dir / "TMbed"
    if not repo_dir.is_dir():
        subprocess.run(["git", "clone", "--depth", "1", _TMBED_REPO_URL, str(repo_dir)], check=True)
    subprocess.run([sys.executable, "-m", "pip", "install", "--no-deps", str(repo_dir)], check=True)


def _render_topology_plot(records: list[dict[str, Any]], plot_out: Path) -> None:
    """Render a publication-grade horizontal TM / Signal Peptide domain track figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    shown = records[:20]
    n_seq = max(1, len(shown))
    max_len = max((int(r["length_aa"]) for r in shown), default=100)

    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(10.2, max(3.2, 0.55 * n_seq + 1.8)), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)

    colors = {"S": "#F59E0B", "H": "#2563EB", "h": "#3B82F6", "B": "#7C3AED", "b": "#8B5CF6"}
    for row_idx, rec in enumerate(shown):
        y = n_seq - 1 - row_idx
        length = int(rec["length_aa"])
        ax.plot([1, length], [y, y], color="#CBD5E1", lw=4.5, solid_capstyle="butt", zorder=1)
        labels = str(rec["labels"])
        for s, e, code in _extract_segments(labels, {"S", "H", "h", "B", "b"}):
            col = colors.get(code, "#475569")
            ax.add_patch(
                Rectangle((s, y - 0.24), max(1, e - s + 1), 0.48, facecolor=col, edgecolor="#0F172A", lw=0.6, zorder=3)
            )

    ax.set_yticks([n_seq - 1 - i for i in range(len(shown))])
    ax.set_yticklabels([str(r["sequence_id"])[:28] for r in shown], fontsize=8.8)
    ax.set_xlim(1, max(10, max_len * 1.03))
    ax.set_ylim(-0.7, n_seq - 0.3)
    ax.set_xlabel("Residue Position (aa)", fontsize=10.5, fontweight="bold")
    ax.set_title("TMbed Transmembrane & Signal Peptide Topology", fontsize=11.5, fontweight="bold", pad=10)
    handles = [
        Patch(facecolor="#F59E0B", edgecolor="#0F172A", lw=0.6, label="Signal Peptide (S)"),
        Patch(facecolor="#2563EB", edgecolor="#0F172A", lw=0.6, label="TM Alpha-Helix (H/h)"),
        Patch(facecolor="#7C3AED", edgecolor="#0F172A", lw=0.6, label="TM Beta-Strand (B/b)"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, frameon=False, fontsize=8.8)
    fig.tight_layout()
    save_publication_figure(fig, plot_out, close=True)


def write_outputs(
    records: list[dict[str, Any]],
    topology_out: Path,
    residues_out: Path,
    plot_out: Path,
    summary_out: Path,
    engine: str = "tmbed",
) -> dict[str, Any]:
    """Write TSV topology/residue tables, PNG/SVG plot, and JSON summary."""
    for p in (topology_out, residues_out, plot_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with topology_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "sequence_id",
                "length_aa",
                "has_signal_peptide",
                "sp_end_aa",
                "n_tm_helices",
                "n_tm_strands",
                "topology_class",
                "segment_ranges",
            ],
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(records)

    with residues_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["sequence_id", "pos_aa", "aa", "label", "annotation"])
        for rec in records:
            for pos, (aa, lbl) in enumerate(zip(rec["sequence"], rec["labels"]), start=1):
                writer.writerow([rec["sequence_id"], pos, aa, lbl, _LABEL_DESC.get(lbl, lbl)])

    _render_topology_plot(records, plot_out)

    class_counts: dict[str, int] = {}
    for rec in records:
        tc = str(rec["topology_class"])
        class_counts[tc] = class_counts.get(tc, 0) + 1
    summary = {
        "engine": engine,
        "sequences_predicted": len(records),
        "signal_peptide_count": sum(1 for r in records if r["has_signal_peptide"]),
        "alpha_tm_count": sum(1 for r in records if int(r["n_tm_helices"]) > 0),
        "beta_tm_count": sum(1 for r in records if int(r["n_tm_strands"]) > 0),
        "topology_counts": class_counts,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Predict transmembrane regions and signal peptides with TMbed.")
    parser.add_argument("--in", dest="in_fasta", type=Path, required=True)
    parser.add_argument("--topology-out", type=Path, required=True)
    parser.add_argument("--residues-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--compute-device", choices=["auto", "gpu", "cpu"], default="auto")
    parser.add_argument("--batch-size", type=int, default=1000)
    parser.add_argument("--out-format", choices=["0", "1", "2", "3"], default="0")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    cache_dir = Path.home() / ".local" / "share" / "localbiolab" / "cache" / "tmbed"
    cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("HF_HOME", str(cache_dir / "hf"))
    os.environ.setdefault("TORCH_HOME", str(cache_dir / "torch"))
    os.environ.setdefault("OMP_NUM_THREADS", str(max(1, args.threads)))

    _ensure_tmbed_installed(cache_dir)

    pred_3line = args.topology_out.resolve().parent / "tmbed_predictions.3line"
    pred_3line.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable,
        "-m",
        "tmbed",
        "predict",
        "-f",
        str(args.in_fasta.resolve()),
        "-p",
        str(pred_3line),
        "--out-format",
        str(args.out_format),
        "--batch-size",
        str(max(100, args.batch_size)),
        "--cpu-fallback" if args.compute_device == "auto" else ("--no-use-gpu" if args.compute_device == "cpu" else "--use-gpu"),
    ]
    subprocess.run(cmd, check=True)

    records = parse_tmbed_3line(pred_3line.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"TMbed produced no valid 3-line predictions in '{pred_3line}'.")

    summary = write_outputs(
        records,
        topology_out=args.topology_out,
        residues_out=args.residues_out,
        plot_out=args.plot_out,
        summary_out=args.summary_out,
        engine="tmbed",
    )
    print(f"[tmbed] Predicted topology for {summary['sequences_predicted']} sequence(s): {summary['topology_counts']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
