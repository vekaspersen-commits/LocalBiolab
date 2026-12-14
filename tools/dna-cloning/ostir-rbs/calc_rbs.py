"""Calculate bacterial RBS translation initiation rates using OSTIR."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ostir import run_ostir


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(chunks)))
            hdr = s[1:].strip().split()[0] or f"seq_{len(records) + 1}"
            chunks = []
        elif hdr is not None:
            chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks)))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description="Run OSTIR RBS translation initiation rate prediction.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--asd", default="ACCTCCTTA")
    parser.add_argument("--end-pos", type=int, default=120)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    records = _read_fasta(Path(args.input).resolve())
    if not records:
        raise ValueError("No FASTA DNA sequences found.")

    all_hits: list[dict] = []
    tsv_lines = [
        "sequence_id\tstart_position\tstart_codon\texpression\tdG_total\tdG_mRNA_rRNA\tdG_spacing\tdG_standby\tdG_start\tdG_mRNA"
    ]
    for seq_id, raw_seq in records:
        dna = "".join(c for c in raw_seq.upper() if c in "ATGCNU").replace("U", "T")
        if len(dna) < 10:
            continue
        end_pos = min(len(dna), max(10, args.end_pos))
        res = run_ostir(dna, start=1, end=end_pos, aSD=args.asd.strip().upper(), threads=max(1, args.threads))
        for hit in res:
            entry = {
                "sequence_id": seq_id,
                "start_position": hit.get("start_position"),
                "start_codon": hit.get("start_codon"),
                "expression": round(float(hit.get("expression", 0.0)), 2),
                "dG_total": round(float(hit.get("dG_total", 0.0)), 3),
                "dG_mRNA_rRNA": round(float(hit.get("dG_mRNA_rRNA", 0.0)), 3),
                "dG_spacing": round(float(hit.get("dG_spacing", 0.0)), 3),
                "dG_standby": round(float(hit.get("dG_standby", 0.0)), 3),
                "dG_start": round(float(hit.get("dG_start", 0.0)), 3),
                "dG_mRNA": round(float(hit.get("dG_mRNA", 0.0)), 3),
            }
            all_hits.append(entry)
            tsv_lines.append(
                f"{entry['sequence_id']}\t{entry['start_position']}\t{entry['start_codon']}\t"
                f"{entry['expression']:.2f}\t{entry['dG_total']:.3f}\t{entry['dG_mRNA_rRNA']:.3f}\t"
                f"{entry['dG_spacing']:.3f}\t{entry['dG_standby']:.3f}\t{entry['dG_start']:.3f}\t{entry['dG_mRNA']:.3f}"
            )

    all_hits.sort(key=lambda h: h["expression"], reverse=True)
    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(8.5, 4.5), dpi=140)
    top = all_hits[:15]
    if top:
        lbls = [f"{h['sequence_id'][:14]} @{h['start_position']} ({h['start_codon']})" for h in top]
        vals = [h["expression"] for h in top]
        ax.barh(lbls, vals, color="#2563EB")
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.set_xlabel("Predicted Translation Initiation Rate (au, log scale)")
    else:
        ax.text(0.5, 0.5, "No start codons found in window", ha="center", va="center")
    ax.set_title("OSTIR Predicted RBS Expression")
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    summary = {
        "asd_sequence": args.asd.strip().upper(),
        "total_start_sites": len(all_hits),
        "top_site": all_hits[0] if all_hits else None,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
