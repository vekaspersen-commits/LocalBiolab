"""Pairwise sequence aligner powered by Biopython PairwiseAligner (BLOSUM62 / DNA) + k-mer dotplot."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any

try:
    from Bio.Align import PairwiseAligner as _BioPairwiseAligner
    from Bio.Align import substitution_matrices as _bio_sub_mats
except ImportError:  # pragma: no cover - fallback when host Python lacks biopython
    _BioPairwiseAligner = None  # type: ignore[assignment]
    _bio_sub_mats = None  # type: ignore[assignment]

_ENGINE = "biopython_pairwise_aligner" if _BioPairwiseAligner is not None else "python_dp_fallback"

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

_AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
# Standard upper-triangle values packed symmetrically for BLOSUM62
_B62_ROWS = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
_BLOSUM62: dict[tuple[str, str], float] = {
    (_AA_ORDER[i], _AA_ORDER[j]): float(_B62_ROWS[i][j])
    for i in range(len(_AA_ORDER))
    for j in range(len(_AA_ORDER))
}


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur is not None:
                records.append((cur, "".join(chunks)))
            cur = st[1:].strip() or f"seq_{len(records) + 1}"
            chunks = []
        elif cur is not None:
            chunks.append(st)
    if cur is not None:
        records.append((cur, "".join(chunks)))
    return records


def _is_dna(a: str, b: str) -> bool:
    comb = (a + b).upper()
    alpha = [ch for ch in comb if ch.isalpha()]
    if not alpha:
        return False
    nt = sum(1 for ch in alpha if ch in "ACGTUN")
    return (nt / len(alpha)) >= 0.90


def _sub_score(ca: str, cb: str, dna_mode: bool) -> float:
    if dna_mode:
        return 5.0 if ca == cb else -4.0
    if ca == cb and ca not in _AA_ORDER:
        return 4.0
    return _BLOSUM62.get((ca, cb), -1.0)


def align_pair(
    seq_a: str,
    seq_b: str,
    algorithm: str = "global_nw",
    gap_open: float = -10.0,
    gap_extend: float = -1.0,
) -> dict[str, Any]:
    a = "".join(ch for ch in seq_a.upper() if ch.isalpha())
    b = "".join(ch for ch in seq_b.upper() if ch.isalpha())
    dna_mode = _is_dna(a, b)
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        raise ValueError("Both input sequences must be non-empty.")

    is_local = algorithm == "local_sw"
    if _BioPairwiseAligner is not None and _bio_sub_mats is not None:
        aligner = _BioPairwiseAligner()
        aligner.mode = "local" if is_local else "global"
        if dna_mode:
            aligner.match_score = 5.0
            aligner.mismatch_score = -4.0
        else:
            aligner.substitution_matrix = _bio_sub_mats.load("BLOSUM62")
        aligner.open_gap_score = float(gap_open)
        aligner.extend_gap_score = float(gap_extend)
        aln = next(iter(aligner.align(a, b)))
        sa = str(aln[0])
        sb = str(aln[1])
        aln_len = max(1, len(sa))
        identical = sum(1 for x, y in zip(sa, sb) if x == y and x != "-")
        similar = sum(
            1 for x, y in zip(sa, sb) if x != "-" and y != "-" and _sub_score(x, y, dna_mode) > 0
        )
        gaps = sum(1 for x, y in zip(sa, sb) if x == "-" or y == "-")
        return {
            "aligned_a": sa,
            "aligned_b": sb,
            "dna_mode": dna_mode,
            "engine": _ENGINE,
            "score": round(float(aln.score), 1),
            "aligned_length": len(sa),
            "identical_positions": identical,
            "identity_pct": round(100.0 * identical / aln_len, 2),
            "similarity_pct": round(100.0 * similar / aln_len, 2),
            "gaps": gaps,
            "gaps_pct": round(100.0 * gaps / aln_len, 2),
        }

    # Gotoh-style linear/affine hybrid traceback using average gap step for huge inputs or exact affine DP
    neg_inf = -1e15
    M = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    I = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    D = [[neg_inf] * (m + 1) for _ in range(n + 1)]

    if is_local:
        for i in range(n + 1):
            M[i][0] = 0.0
        for j in range(m + 1):
            M[0][j] = 0.0
    else:
        M[0][0] = 0.0
        for i in range(1, n + 1):
            D[i][0] = gap_open + (i - 1) * gap_extend
        for j in range(1, m + 1):
            I[0][j] = gap_open + (j - 1) * gap_extend

    best_score = 0.0 if is_local else neg_inf
    best_pos = (n, m)
    for i in range(1, n + 1):
        ai = a[i - 1]
        M_i, M_prev = M[i], M[i - 1]
        I_i, D_i, D_prev = I[i], D[i], D[i - 1]
        for j in range(1, m + 1):
            d_val = max(M_prev[j] + gap_open, D_prev[j] + gap_extend)
            i_val = max(M_i[j - 1] + gap_open, I_i[j - 1] + gap_extend)
            m_prev_best = max(M_prev[j - 1], D[i - 1][j - 1], I[i - 1][j - 1])
            m_val = m_prev_best + _sub_score(ai, b[j - 1], dna_mode)
            if is_local:
                d_val = max(0.0, d_val)
                i_val = max(0.0, i_val)
                m_val = max(0.0, m_val)
            D_i[j] = d_val
            I_i[j] = i_val
            M_i[j] = m_val
            if is_local:
                cell_max = max(m_val, d_val, i_val)
                if cell_max >= best_score:
                    best_score = cell_max
                    best_pos = (i, j)

    if not is_local:
        end_opts = [("M", M[n][m]), ("D", D[n][m]), ("I", I[n][m])]
        state, best_score = max(end_opts, key=lambda kv: kv[1])
        i, j = n, m
    else:
        i, j = best_pos
        end_opts = [("M", M[i][j]), ("D", D[i][j]), ("I", I[i][j])]
        state, best_score = max(end_opts, key=lambda kv: kv[1])

    aln_a: list[str] = []
    aln_b: list[str] = []
    while (i > 0 or j > 0) and (not is_local or max(M[i][j], D[i][j], I[i][j]) > 0.0):
        if is_local and ((state == "M" and M[i][j] <= 0.0) or (state == "D" and D[i][j] <= 0.0) or (state == "I" and I[i][j] <= 0.0)):
            break
        if i == 0:
            aln_a.append("-")
            aln_b.append(b[j - 1])
            j -= 1
            continue
        if j == 0:
            aln_a.append(a[i - 1])
            aln_b.append("-")
            i -= 1
            continue

        if state == "M":
            sc = _sub_score(a[i - 1], b[j - 1], dna_mode)
            target = M[i][j] - sc
            aln_a.append(a[i - 1])
            aln_b.append(b[j - 1])
            if abs(M[i - 1][j - 1] - target) < 1e-6:
                state = "M"
            elif abs(D[i - 1][j - 1] - target) < 1e-6:
                state = "D"
            else:
                state = "I"
            i -= 1
            j -= 1
        elif state == "D":
            cur = D[i][j]
            aln_a.append(a[i - 1])
            aln_b.append("-")
            state = "M" if abs((M[i - 1][j] + gap_open) - cur) < 1e-6 else "D"
            i -= 1
        else:
            cur = I[i][j]
            aln_a.append("-")
            aln_b.append(b[j - 1])
            state = "M" if abs((M[i][j - 1] + gap_open) - cur) < 1e-6 else "I"
            j -= 1

    sa = "".join(reversed(aln_a))
    sb = "".join(reversed(aln_b))
    aln_len = max(1, len(sa))
    identical = sum(1 for x, y in zip(sa, sb) if x == y and x != "-")
    similar = sum(
        1 for x, y in zip(sa, sb) if x != "-" and y != "-" and _sub_score(x, y, dna_mode) > 0
    )
    gaps = sum(1 for x, y in zip(sa, sb) if x == "-" or y == "-")
    return {
        "aligned_a": sa,
        "aligned_b": sb,
        "dna_mode": dna_mode,
        "score": round(best_score, 1),
        "aligned_length": len(sa),
        "identical_positions": identical,
        "identity_pct": round(100.0 * identical / aln_len, 2),
        "similarity_pct": round(100.0 * similar / aln_len, 2),
        "gaps": gaps,
        "gaps_pct": round(100.0 * gaps / aln_len, 2),
    }


def _wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> int:
    parser = argparse.ArgumentParser(description="Pairwise sequence aligner and dotplot.")
    parser.add_argument("--seq-a", type=Path, required=True)
    parser.add_argument("--seq-b", default="")
    parser.add_argument("--aln-out", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--algorithm", choices=["global_nw", "local_sw"], default="global_nw")
    parser.add_argument("--gap-open", type=float, default=-10.0)
    parser.add_argument("--gap-extend", type=float, default=-1.0)
    parser.add_argument("--word-size", type=int, default=7)
    args = parser.parse_args()

    recs_a = parse_fasta(args.seq_a.read_text(encoding="utf-8", errors="replace"))
    if not recs_a:
        raise RuntimeError(f"No FASTA sequence found in '{args.seq_a}'.")

    if args.seq_b.strip() and Path(args.seq_b.strip()).is_file():
        recs_b = parse_fasta(Path(args.seq_b.strip()).read_text(encoding="utf-8", errors="replace"))
        if not recs_b:
            raise RuntimeError(f"No FASTA sequence found in '{args.seq_b}'.")
        id_a, s_a = recs_a[0]
        id_b, s_b = recs_b[0]
    elif len(recs_a) >= 2:
        id_a, s_a = recs_a[0]
        id_b, s_b = recs_a[1]
    else:
        raise RuntimeError("Connect a second FASTA to 'Comparison Sequence B' or provide a 2-sequence FASTA in 'seq_a'.")

    res = align_pair(s_a, s_b, args.algorithm, args.gap_open, args.gap_extend)
    sid_a = id_a.split()[0]
    sid_b = id_b.split()[0]

    for p in (args.aln_out, args.table_out, args.plot_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    args.aln_out.write_text(
        f">{sid_a}\n{_wrap(res['aligned_a'])}\n>{sid_b}\n{_wrap(res['aligned_b'])}\n",
        encoding="utf-8",
    )
    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["seq_a", "seq_b", "algorithm", "score", "aligned_length", "identical_positions", "identity_pct", "similarity_pct", "gaps", "gaps_pct"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerow(
            {
                "seq_a": sid_a,
                "seq_b": sid_b,
                "algorithm": args.algorithm,
                "score": res["score"],
                "aligned_length": res["aligned_length"],
                "identical_positions": res["identical_positions"],
                "identity_pct": res["identity_pct"],
                "similarity_pct": res["similarity_pct"],
                "gaps": res["gaps"],
                "gaps_pct": res["gaps_pct"],
            }
        )

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    a_clean = "".join(ch for ch in s_a.upper() if ch.isalpha())
    b_clean = "".join(ch for ch in s_b.upper() if ch.isalpha())
    w = max(1, min(args.word_size, len(a_clean), len(b_clean)))
    kmap: dict[str, list[int]] = {}
    for pos_b in range(0, len(b_clean) - w + 1):
        kmap.setdefault(b_clean[pos_b : pos_b + w], []).append(pos_b + 1)
    xs: list[int] = []
    ys: list[int] = []
    for pos_a in range(0, len(a_clean) - w + 1):
        hits = kmap.get(a_clean[pos_a : pos_a + w])
        if hits:
            for pb in hits:
                xs.append(pos_a + 1)
                ys.append(pb)

    plot_p = args.plot_out.resolve()
    pts_lines = ["pos_a\tpos_b"] + [f"{xv}\t{yv}" for xv, yv in zip(xs, ys)]
    (plot_p.parent / "dotplot_points.tsv").write_text("\n".join(pts_lines) + "\n", encoding="utf-8")

    apply_publication_style(despine=False, grid_axis="both")
    fig, ax = plt.subplots(figsize=(6.4, 6.0), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=False, grid_axis="both", ax=ax)
    ax.scatter(xs, ys, s=8, color="#2563EB", alpha=0.82, edgecolors="none", zorder=3)
    ax.set_xlim(0, max(2, len(a_clean)) + 1)
    ax.set_ylim(0, max(2, len(b_clean)) + 1)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(f"{sid_a} ({len(a_clean)} res)", fontsize=11.0, fontweight="bold")
    ax.set_ylabel(f"{sid_b} ({len(b_clean)} res)", fontsize=11.0, fontweight="bold")
    ax.set_title(
        f"Pairwise Dotplot (w={w}) | Identity: {res['identity_pct']}% | Score: {res['score']}",
        fontsize=11.5,
        fontweight="bold",
        pad=10,
    )

    dot_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Pairwise Sequence Identity Dotplot."""
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
xs, ys = [], []
with (HERE / "dotplot_points.tsv").open("r", encoding="utf-8") as fh:
    _ = fh.readline()
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= 2:
            xs.append(int(p[0])); ys.append(int(p[1]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(6.4, 6.0), dpi=300, facecolor="#FFFFFF")
ax.grid(True, color="#D1D5DB", lw=0.65, zorder=0)
ax.scatter(xs, ys, s=8, color="#2563EB", alpha=0.82, edgecolors="none", zorder=3)
ax.set_xlim(0, {max(2, len(a_clean)) + 1}); ax.set_ylim(0, {max(2, len(b_clean)) + 1})
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("{sid_a} ({len(a_clean)} res)", fontsize=11.0, fontweight="bold")
ax.set_ylabel("{sid_b} ({len(b_clean)} res)", fontsize=11.0, fontweight="bold")
ax.set_title("Pairwise Dotplot (w={w}) | Identity: {res['identity_pct']}%", fontsize=11.5, fontweight="bold")
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=dot_script, close=True)

    print(f"pairwise-align completed: {res['identity_pct']}% identity across {res['aligned_length']} cols.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
