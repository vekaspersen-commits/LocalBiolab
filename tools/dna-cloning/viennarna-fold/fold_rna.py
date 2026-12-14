"""Predict minimum free energy RNA secondary structures using ViennaRNA."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import RNA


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
    parser = argparse.ArgumentParser(description="Fold RNA secondary structures with ViennaRNA.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--temp", type=float, default=37.0)
    parser.add_argument("--window-5prime", type=int, default=0)
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    records = _read_fasta(in_path)
    if not records:
        raise ValueError(f"No FASTA sequences found in {in_path}")

    RNA.cvar.temperature = float(args.temp)

    rows = []
    tsv_lines = ["sequence_id\tlength_nt\tmfe_kcal_mol\tmfe_per_nt\tpaired_fraction\tdot_bracket"]
    for seq_id, raw_seq in records:
        rna_seq = "".join(c for c in raw_seq.upper() if c.isalpha()).replace("T", "U")
        if args.window_5prime > 0:
            rna_seq = rna_seq[: args.window_5prime]
        if not rna_seq:
            continue
        fc = RNA.fold_compound(rna_seq)
        ss, mfe = fc.mfe()
        paired = (ss.count("(") + ss.count(")")) / max(1, len(rna_seq))
        mfe_per_nt = mfe / max(1, len(rna_seq))
        rows.append({
            "sequence_id": seq_id,
            "length_nt": len(rna_seq),
            "mfe_kcal_mol": round(float(mfe), 2),
            "mfe_per_nt": round(float(mfe_per_nt), 4),
            "paired_fraction": round(float(paired), 4),
            "dot_bracket": ss,
        })
        tsv_lines.append(
            f"{seq_id}\t{len(rna_seq)}\t{mfe:.2f}\t{mfe_per_nt:.4f}\t{paired:.4f}\t{ss}"
        )

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(8.5, 4.5), dpi=140)
    labels = [r["sequence_id"][:18] for r in rows[:20]]
    mfes = [r["mfe_kcal_mol"] for r in rows[:20]]
    colors = ["#EF4444" if m < -25.0 else "#0D9488" for m in mfes]
    ax.barh(labels, mfes, color=colors)
    ax.invert_yaxis()
    ax.set_xlabel("Minimum Free Energy (kcal/mol; more negative = stronger hairpins)")
    ax.set_title(f"ViennaRNA Folding MFE at {args.temp:.1f} C")
    fig.tight_layout()
    fig.savefig(args.plot_out)
    plt.close(fig)

    summary = {
        "temperature_c": args.temp,
        "window_5prime_nt": args.window_5prime,
        "sequences_folded": len(rows),
        "most_stable_hairpin": min(rows, key=lambda r: r["mfe_kcal_mol"]) if rows else None,
        "results": rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
