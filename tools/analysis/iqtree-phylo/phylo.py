"""IQ-TREE 2 phylogenetic reconstruction wrapper with Newick parsing and Matplotlib plot."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from Bio import Phylo  # noqa: E402


def _find_iqtree_bin() -> str:
    for candidate in ("iqtree2", "iqtree"):
        found = shutil.which(candidate)
        if found:
            return found
    raise FileNotFoundError("Neither 'iqtree2' nor 'iqtree' executable was found in PATH.")


def _extract_best_model(log_text: str, fallback: str) -> str:
    for pat in (
        r"Best-fit model:\s*([^\s]+)\s+chosen according to",
        r"Model of substitution:\s*([^\s]+)",
    ):
        m = re.search(pat, log_text)
        if m:
            return m.group(1).strip()
    return fallback


def _render_tree_plot(tree, plot_out: Path, best_model: str) -> None:
    terminals = tree.get_terminals()
    n_tips = max(4, len(terminals))
    fig_h = min(22.0, max(5.2, 0.24 * n_tips + 1.8))
    fig, ax = plt.subplots(figsize=(10.5, fig_h), dpi=300)
    tree.ladderize()
    label_fn = lambda clade: clade.name if clade.is_terminal() else (clade.name or "")
    Phylo.draw(
        tree,
        axes=ax,
        do_show=False,
        label_func=label_fn,
    )
    ax.set_title(f"Maximum-Likelihood Phylogeny ({best_model})", fontsize=12, fontweight="bold", pad=10)
    ax.set_xlabel("Substitutions per site", fontsize=10)
    ax.set_ylabel("")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(plot_out, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run IQ-TREE 2 on a protein MSA.")
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--model", default="MFP")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--alrt", type=int, default=1000)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    aln_path = Path(args.alignment)
    summary_out = Path(args.summary_out)
    table_out = Path(args.table_out)
    plot_out = Path(args.plot_out)
    for p in (summary_out, table_out, plot_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    iqbin = _find_iqtree_bin()
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "iqtree_run"
        cmd = [
            iqbin,
            "-s",
            str(aln_path),
            "-m",
            args.model,
            "-T",
            str(max(1, args.threads)),
            "-pre",
            str(prefix),
            "-redo",
        ]
        if args.bootstrap > 0:
            cmd.extend(["-B", str(max(1000, args.bootstrap))])
        if args.alrt > 0:
            cmd.extend(["-alrt", str(args.alrt)])

        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"IQ-TREE failed: {msg}", file=sys.stderr)
            return res.returncode or 1

        treefile = Path(f"{prefix}.treefile")
        if not treefile.is_file():
            print("IQ-TREE finished without writing a .treefile.", file=sys.stderr)
            return 1

        newick_str = treefile.read_text(encoding="utf-8", errors="replace").strip()
        logfile = Path(f"{prefix}.log")
        log_text = logfile.read_text(encoding="utf-8", errors="replace") if logfile.is_file() else ""
        best_model = _extract_best_model(log_text, args.model)

        tree = Phylo.read(treefile, "newick")
        _render_tree_plot(tree, plot_out, best_model)

        tsv_lines = ["node_type\tlabel\tbranch_length\tsupport\n"]
        for clade in tree.find_clades():
            kind = "tip" if clade.is_terminal() else "internal"
            lbl = clade.name or "-"
            bl = f"{clade.branch_length:.6f}" if clade.branch_length is not None else "0.000000"
            sup = str(clade.confidence) if clade.confidence is not None else "-"
            tsv_lines.append(f"{kind}\t{lbl}\t{bl}\t{sup}\n")
        table_out.write_text("".join(tsv_lines), encoding="utf-8")

        summary = {
            "requested_model": args.model,
            "best_fit_model": best_model,
            "bootstrap_replicates": max(1000, args.bootstrap) if args.bootstrap > 0 else 0,
            "alrt_replicates": args.alrt,
            "tips": len(tree.get_terminals()),
            "total_tree_length": round(float(tree.total_branch_length()), 6),
            "newick": newick_str,
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"IQ-TREE 2 finished ({best_model}, {summary['tips']} taxa).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
