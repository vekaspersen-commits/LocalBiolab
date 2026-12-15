"""Scan bacterial sigma-70 promoters, Shine-Dalgarno RBS sites, ORFs, and Rho-independent terminators."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

from localbiolab.pubplot import apply_publication_style, save_publication_figure

try:
    import RNA  # ViennaRNA
except ImportError:
    RNA = None


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _read_first_fasta(path: Path) -> tuple[str, str]:
    hdr = "construct"
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if chunks:
                break
            hdr = s[1:].strip().split()[0] or hdr
        else:
            chunks.append(s.upper().replace("U", "T"))
    dna = re.sub(r"[^ACGT]", "", "".join(chunks))
    if not dna:
        raise ValueError(f"No DNA sequence found in {path}")
    return hdr, dna


def _motif_score(subseq: str, consensus: str) -> float:
    return sum(1.0 for a, b in zip(subseq, consensus) if a == b) / float(len(consensus))


def _fold_mfe(dna_window: str) -> tuple[str, float]:
    rna_seq = dna_window.replace("T", "U")
    if RNA is not None:
        ss, mfe = RNA.fold(rna_seq)
        return ss, float(mfe)
    # Minimal stem-complement fallback if ViennaRNA is unavailable
    best_bp = 0
    for loop in range(3, 9):
        max_arm = (len(dna_window) - loop) // 2
        bp = 0
        for arm in range(4, min(max_arm + 1, 14)):
            left = dna_window[0:arm]
            right = _revcomp(dna_window[-arm:])
            matches = sum(1 for a, b in zip(left, right) if a == b)
            if matches >= arm - 1:
                bp = max(bp, matches)
        best_bp = max(best_bp, bp)
    est_mfe = -1.9 * best_bp if best_bp >= 4 else 0.0
    return "." * len(dna_window), est_mfe


def _scan_strand(seq: str, strand: str, seq_len: int, min_prom: float, max_term_mfe: float, min_orf_aa: int) -> list[dict[str, object]]:
    feats: list[dict[str, object]] = []
    n = len(seq)

    def _to_fwd(s0: int, e0: int) -> tuple[int, int]:
        return (s0 + 1, e0) if strand == "+" else (seq_len - e0 + 1, seq_len - s0)

    # 1. Sigma-70 promoters (-35 TTGACA + 15..19 bp + -10 TATAAT)
    i = 0
    while i <= n - 30:
        s35 = _motif_score(seq[i : i + 6], "TTGACA")
        if s35 >= 0.5:
            best = None
            for sp in range(15, 20):
                p10 = i + 6 + sp
                if p10 + 6 > n:
                    break
                s10 = _motif_score(seq[p10 : p10 + 6], "TATAAT")
                combo = 0.45 * s35 + 0.55 * s10
                if combo >= min_prom and (best is None or combo > best[0]):
                    best = (combo, p10 + 6)
            if best is not None:
                fs, fe = _to_fwd(i, best[1])
                feats.append({
                    "feature_type": "promoter",
                    "name": f"sigma70_P_{fs}",
                    "strand": strand,
                    "start_bp": fs,
                    "end_bp": fe,
                    "score": round(best[0], 3),
                    "detail": f"-35/{seq[i:i+6]} -10/{seq[best[1]-6:best[1]]}",
                })
                i = best[1]
                continue
        i += 1

    # 2. ORFs (ATG/GTG -> stop) and upstream Shine-Dalgarno RBS
    stops = {"TAA", "TAG", "TGA"}
    starts = {"ATG", "GTG"}
    used_ends: set[tuple[int, int]] = set()
    for frame in range(3):
        pos = frame
        while pos <= n - 3:
            codon = seq[pos : pos + 3]
            if codon in starts:
                k = pos + 3
                found_stop = None
                while k <= n - 3:
                    if seq[k : k + 3] in stops:
                        found_stop = k + 3
                        break
                    k += 3
                if found_stop is not None:
                    aa_len = (found_stop - pos) // 3 - 1
                    if aa_len >= min_orf_aa and (frame, found_stop) not in used_ends:
                        used_ends.add((frame, found_stop))
                        fs, fe = _to_fwd(pos, found_stop)
                        feats.append({
                            "feature_type": "CDS",
                            "name": f"ORF_{aa_len}aa_{fs}",
                            "strand": strand,
                            "start_bp": fs,
                            "end_bp": fe,
                            "score": aa_len,
                            "detail": f"{aa_len} aa",
                        })
                        # Scan 18 bp upstream for Shine-Dalgarno AGGAGG / GGAGG
                        up_s = max(0, pos - 18)
                        up_win = seq[up_s:pos]
                        for m_sd in re.finditer(r"[AG]{4,6}G[AG]", up_win):
                            if "GGAG" in m_sd.group(0) or "AGGA" in m_sd.group(0):
                                r_s, r_e = _to_fwd(up_s + m_sd.start(), up_s + m_sd.end())
                                feats.append({
                                    "feature_type": "RBS",
                                    "name": f"SD_RBS_{r_s}",
                                    "strand": strand,
                                    "start_bp": r_s,
                                    "end_bp": r_e,
                                    "score": 1.0,
                                    "detail": m_sd.group(0),
                                })
                                break
                        pos = found_stop
                        continue
            pos += 3

    # 3. Rho-independent intrinsic terminators (hairpin + T-rich tail)
    for m_poly in re.finditer(r"T{5,}|[CT]T{4,}[CT]T{2,}", seq):
        t_start = m_poly.start()
        if t_start < 22:
            continue
        stem_win = seq[max(0, t_start - 36) : t_start]
        ss, mfe = _fold_mfe(stem_win)
        if mfe <= max_term_mfe and (ss.count("(") >= 5 or mfe <= max_term_mfe):
            fs, fe = _to_fwd(max(0, t_start - 36), m_poly.end())
            feats.append({
                "feature_type": "terminator",
                "name": f"rho_indep_T_{fs}",
                "strand": strand,
                "start_bp": fs,
                "end_bp": fe,
                "score": round(mfe, 2),
                "detail": f"MFE={mfe:.1f} kcal/mol + {m_poly.group(0)}",
            })

    return feats


def _write_genbank(path: Path, name: str, dna: str, feats: list[dict[str, object]]) -> None:
    lines = [
        f"LOCUS       {name[:16]:<16} {len(dna):>8d} bp    DNA     linear   SYN 14-DEC-2026",
        f"DEFINITION  {name} annotated by LocalBiolab promoter-terminator-scan.",
        "FEATURES             Location/Qualifiers",
    ]
    for f in feats:
        loc = f"{f['start_bp']}..{f['end_bp']}"
        if f["strand"] == "-":
            loc = f"complement({loc})"
        ftype = str(f["feature_type"])[:15]
        lines.append(f"     {ftype:<16}{loc}")
        lines.append(f'                     /label="{f["name"]}"')
        lines.append(f'                     /note="{f["detail"]}"')
    lines.append("ORIGIN")
    for idx in range(0, len(dna), 60):
        chunk = dna[idx : idx + 60].lower()
        blocks = " ".join(chunk[k : k + 10] for k in range(0, len(chunk), 10))
        lines.append(f"{idx + 1:>9d} {blocks}")
    lines.append("//")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _build_repro_script(seq_name: str, seq_len: int, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Operon Architecture Map."""

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

rows = []
with TSV.open("r", encoding="utf-8") as fh:
    _ = fh.readline()
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        if len(p) >= 6:
            rows.append((p[0], p[1], p[2], int(p[3]), int(p[4])))

COLORS = {{"promoter": "#2563EB", "RBS": "#D97706", "CDS": "#16A34A", "terminator": "#DC2626"}}

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(10.2, 3.6), dpi=300, facecolor="#FFFFFF")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.set_yticks([])
ax.axhline(0.0, color="#334155", linewidth=1.8, zorder=1)
for ftype, name, strand, s, e in rows:
    y = 0.22 if strand == "+" else -0.44
    col = COLORS.get(ftype, "#64748B")
    ax.add_patch(Rectangle((s, y), max(e - s, 12), 0.22, facecolor=col, edgecolor="#0F172A", lw=0.7, zorder=3))
ax.set_xlim(0, max({seq_len}, 50))
ax.set_ylim(-0.85, 0.85)
ax.set_xlabel("Nucleotide Position (bp)", fontsize=10.5, fontweight="bold")
ax.set_title("Regulatory Operon Architecture — " + {seq_name!r}, fontsize=11.5, fontweight="bold")
for k, col in COLORS.items():
    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor=col, label=k))
ax.legend(loc="upper right", ncol=4, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="Scan promoters, RBS, ORFs, and terminators.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--gb-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-promoter-score", type=float, default=0.70)
    parser.add_argument("--max-term-mfe", type=float, default=-6.0)
    parser.add_argument("--min-orf-aa", type=int, default=50)
    args = parser.parse_args()

    seq_name, dna = _read_first_fasta(Path(args.input).resolve())
    n = len(dna)
    feats = _scan_strand(dna, "+", n, args.min_promoter_score, args.max_term_mfe, args.min_orf_aa)
    feats.extend(_scan_strand(_revcomp(dna), "-", n, args.min_promoter_score, args.max_term_mfe, args.min_orf_aa))
    feats.sort(key=lambda r: (int(r["start_bp"]), int(r["end_bp"])))

    cols = ["feature_type", "name", "strand", "start_bp", "end_bp", "score", "detail"]
    tsv_lines = ["\t".join(cols)]
    for f in feats:
        tsv_lines.append("\t".join(str(f[c]) for c in cols))
    table_out = Path(args.table_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    table_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    _write_genbank(Path(args.gb_out), seq_name, dna, feats)

    # Render linear operon map
    colors = {"promoter": "#2563EB", "RBS": "#D97706", "CDS": "#16A34A", "terminator": "#DC2626"}
    apply_publication_style(despine=True, grid_axis="x")
    fig, ax = plt.subplots(figsize=(10.2, 3.8), dpi=300, facecolor="#FFFFFF")
    apply_publication_style(despine=True, grid_axis="x", ax=ax)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.axhline(0.0, color="#334155", linewidth=1.8, zorder=1)
    min_w = max(8.0, 0.012 * n)
    for idx, f in enumerate(feats):
        s, e = int(f["start_bp"]), int(f["end_bp"])
        strand = str(f["strand"])
        ftype = str(f["feature_type"])
        y = 0.22 if strand == "+" else -0.46
        ax.add_patch(
            FancyBboxPatch(
                (s, y),
                max(float(e - s), min_w),
                0.24,
                boxstyle="round,pad=0.02",
                facecolor=colors.get(ftype, "#64748B"),
                edgecolor="#0F172A",
                linewidth=0.7,
                zorder=3,
            )
        )
        if ftype in ("CDS", "promoter", "terminator") and idx < 18:
            ty = 0.56 if strand == "+" else -0.64
            ax.text(0.5 * (s + e), ty, str(f["name"]), ha="center", va="center", fontsize=7.5, color="#0F172A", rotation=18)

    ax.set_xlim(0, max(n, 50))
    ax.set_ylim(-0.92, 0.92)
    ax.set_xlabel("Nucleotide Position (bp)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"Regulatory Operon Architecture — {seq_name} ({n} bp)", fontsize=11.5, fontweight="bold", pad=10)
    for k, col in colors.items():
        ax.add_patch(Rectangle((0, 0), 0, 0, facecolor=col, edgecolor="#0F172A", lw=0.6, label=k))
    ax.legend(loc="upper right", ncol=4, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)
    fig.tight_layout()

    plot_out = Path(args.plot_out)
    repro = _build_repro_script(seq_name, n, table_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    counts = {k: sum(1 for f in feats if f["feature_type"] == k) for k in colors}
    summary = {
        "sequence_id": seq_name,
        "length_bp": n,
        "viennarna_used": RNA is not None,
        "feature_counts": counts,
        "total_features": len(feats),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
