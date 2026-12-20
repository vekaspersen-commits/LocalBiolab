"""Sanger .ab1 chromatogram & FASTA clone verification against a reference DNA sequence."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

from localbiolab.pubplot import apply_publication_style, save_publication_figure


def _trim_by_phred(seq_str: str, quals: list[int], min_q: int) -> tuple[str, list[int], int, int]:
    """Trim low-quality 5' and 3' ends using a sliding 5-bp window average >= min_q."""
    n = len(seq_str)
    if n < 10 or not quals:
        return seq_str, quals, 0, n
    win = 5
    start = 0
    for i in range(0, max(1, n - win + 1)):
        if sum(quals[i : i + win]) / win >= min_q:
            start = i
            break
    end = n
    for j in range(n, max(start + win, win) - 1, -1):
        if sum(quals[j - win : j]) / win >= min_q:
            end = j
            break
    if end <= start:
        return seq_str, quals, 0, n
    return seq_str[start:end], quals[start:end], start, end


def _align_and_find_variants(
    ref_seq: str, read_seq: str
) -> tuple[str, list[dict], float, int, int, int, list[tuple[int, int]]]:
    """Align read (both + and - strands) to reference and extract SNPs/indels + match trace."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    # Free end gaps on reference so partial Sanger reads align cleanly inside a full plasmid
    aligner.target_end_gap_score = 0.0

    fwd_aln = aligner.align(ref_seq, read_seq)[0]
    rc_read = str(Seq(read_seq).reverse_complement())
    rc_aln = aligner.align(ref_seq, rc_read)[0]

    if rc_aln.score > fwd_aln.score:
        strand = "reverse_complement"
        aln = rc_aln
        aligned_read = rc_read
    else:
        strand = "forward"
        aln = fwd_aln
        aligned_read = read_seq

    ref_blocks, qry_blocks = aln.aligned
    variants: list[dict] = []
    match_profile: list[tuple[int, int]] = []
    matches = 0
    aligned_len = 0

    for b_idx, ((r_s, r_e), (q_s, q_e)) in enumerate(zip(ref_blocks, qry_blocks)):
        # Check gap before this aligned block
        if b_idx > 0:
            prev_r_e = ref_blocks[b_idx - 1][1]
            prev_q_e = qry_blocks[b_idx - 1][1]
            r_gap = r_s - prev_r_e
            q_gap = q_s - prev_q_e
            if r_gap > 0 and q_gap == 0:
                del_bases = ref_seq[prev_r_e:r_s]
                variants.append({
                    "ref_pos_1based": prev_r_e + 1,
                    "type": "DELETION",
                    "ref_base": del_bases,
                    "read_base": "-",
                    "frameshift": len(del_bases) % 3 != 0,
                })
                aligned_len += len(del_bases)
                for p in range(prev_r_e + 1, r_s + 1):
                    match_profile.append((p, 0))
            elif q_gap > 0 and r_gap == 0:
                ins_bases = aligned_read[prev_q_e:q_s]
                variants.append({
                    "ref_pos_1based": r_s + 1,
                    "type": "INSERTION",
                    "ref_base": "-",
                    "read_base": ins_bases,
                    "frameshift": len(ins_bases) % 3 != 0,
                })
                aligned_len += len(ins_bases)
                match_profile.append((r_s + 1, 0))
            elif r_gap > 0 and q_gap > 0:
                variants.append({
                    "ref_pos_1based": prev_r_e + 1,
                    "type": "COMPLEX",
                    "ref_base": ref_seq[prev_r_e:r_s],
                    "read_base": aligned_read[prev_q_e:q_s],
                    "frameshift": abs(r_gap - q_gap) % 3 != 0,
                })
                aligned_len += max(r_gap, q_gap)
                for p in range(prev_r_e + 1, r_s + 1):
                    match_profile.append((p, 0))

        for offset in range(r_e - r_s):
            rb = ref_seq[r_s + offset]
            qb = aligned_read[q_s + offset]
            ref_pos = r_s + offset + 1
            aligned_len += 1
            if rb == qb:
                matches += 1
                match_profile.append((ref_pos, 1))
            else:
                match_profile.append((ref_pos, 0))
                variants.append({
                    "ref_pos_1based": ref_pos,
                    "type": "SNP",
                    "ref_base": rb,
                    "read_base": qb,
                    "frameshift": False,
                })

    ref_start = int(ref_blocks[0][0]) + 1 if len(ref_blocks) else 1
    ref_end = int(ref_blocks[-1][1]) if len(ref_blocks) else len(ref_seq)
    pct_id = round((matches / max(1, aligned_len)) * 100.0, 2)
    return strand, variants, pct_id, aligned_len, ref_start, ref_end, match_profile


def _compute_sliding_identity(match_profile: list[tuple[int, int]], window: int = 25) -> tuple[list[int], list[float]]:
    if not match_profile:
        return [], []
    n = len(match_profile)
    w = min(window, max(3, n // 5))
    half = w // 2
    xs = [p for p, _ in match_profile]
    vals = [m for _, m in match_profile]
    ys: list[float] = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        ys.append(100.0 * sum(vals[lo:hi]) / max(1, hi - lo))
    return xs, ys


def _draw_variant_map(ax, ref_len: int, ref_start: int, ref_end: int, variants: list[dict], pct_id: float) -> None:
    from matplotlib.patches import FancyBboxPatch

    ax.set_xlim(1, max(2, ref_len))
    ax.set_ylim(-0.32, 0.85)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)

    # Reference backbone & aligned read bar
    ax.plot([1, ref_len], [0.0, 0.0], color="#CBD5E1", lw=4.0, solid_capstyle="butt", zorder=1, label="Reference")
    bar_col = "#059669" if not variants else "#0D9488"
    ax.plot([ref_start, ref_end], [0.0, 0.0], color=bar_col, lw=7.0, solid_capstyle="butt", zorder=2, label=f"Aligned Read ({ref_start}-{ref_end} bp)")

    type_colors = {"SNP": "#D97706", "INSERTION": "#2563EB", "DELETION": "#DC2626", "COMPLEX": "#9333EA"}
    if not variants:
        badge = FancyBboxPatch(
            (0.32, 0.42),
            0.36,
            0.22,
            boxstyle="round,pad=0.02,rounding_size=0.04",
            transform=ax.transAxes,
            facecolor="#ECFDF5",
            edgecolor="#059669",
            lw=1.2,
            zorder=4,
        )
        ax.add_patch(badge)
        ax.text(
            0.50,
            0.53,
            f"EXACT CLONE MATCH ({pct_id:.2f}% identity, 0 variants)",
            transform=ax.transAxes,
            ha="center",
            va="center",
            fontsize=9.5,
            fontweight="bold",
            color="#065F46",
            zorder=5,
        )
    else:
        heights = [0.24, 0.46, 0.68]
        shown = variants[:12]
        for idx, v in enumerate(shown):
            pos = int(v["ref_pos_1based"])
            vtype = str(v["type"])
            col = type_colors.get(vtype, "#DC2626")
            h = heights[idx % len(heights)]
            ax.plot([pos, pos], [0.0, h], color=col, lw=1.4, zorder=3)
            ax.scatter([pos], [h], color=col, edgecolor="#FFFFFF", linewidth=0.7, s=46, zorder=4)
            lbl = (
                f"{pos}: {v['ref_base']}>{v['read_base']}"
                if vtype == "SNP"
                else f"{pos}: {vtype[:3]}"
            )
            ha = "left" if pos < ref_len * 0.85 else "right"
            x_off = max(2.0, ref_len * 0.01) * (1 if ha == "left" else -1)
            ax.text(
                pos + x_off,
                h + 0.02,
                lbl,
                fontsize=8.2,
                fontweight="bold",
                color=col,
                ha=ha,
                va="bottom",
                bbox={"boxstyle": "round,pad=0.16", "fc": "#FFFFFF", "ec": col, "alpha": 0.92, "lw": 0.6},
                zorder=5,
            )
    ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2, ncol=2)


def _try_tracy_align(ref_path: Path, ab1_path: Path, trim_flag: bool) -> dict | None:
    """Run EMBL Tracy (`tracy align`) on an .ab1 chromatogram when available."""
    tracy_bin = shutil.which("tracy")
    if not tracy_bin or not ab1_path.is_file():
        return None
    try:
        with tempfile.TemporaryDirectory() as tmp:
            out_prefix = Path(tmp) / "tracy_out"
            cmd = [tracy_bin, "align", "-r", str(ref_path), "-o", str(out_prefix)]
            if not trim_flag:
                cmd.extend(["-p", "0"])
            cmd.append(str(ab1_path))
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
            if proc.returncode != 0:
                return None
            json_path = Path(f"{out_prefix}.json")
            if not json_path.is_file():
                return None
            data = json.loads(json_path.read_text(encoding="utf-8", errors="replace"))
            # Parse basecalled read / trace qualities if emitted by Tracy
            return {
                "engine": "tracy",
                "json": data,
                "out_dir": tmp,
            }
    except (OSError, ValueError, json.JSONDecodeError, subprocess.SubprocessError):
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Sanger .ab1 or FASTA read against reference plasmid.")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--query", default="")
    parser.add_argument("--ab1-path", default="")
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-q", type=int, default=20)
    parser.add_argument("--trim-ends", default="true")
    args = parser.parse_args()

    ref_rec = next(SeqIO.parse(str(Path(args.reference).resolve()), "fasta"), None)
    if ref_rec is None:
        raise ValueError("Reference FASTA contains no sequence.")
    ref_seq = str(ref_rec.seq).upper()

    ab1_str = args.ab1_path.strip()
    qry_str = args.query.strip()
    quals: list[int] = []
    source_kind = "fasta"

    if ab1_str and Path(ab1_str).is_file():
        rec = SeqIO.read(ab1_str, "abi")
        raw_read = str(rec.seq).upper()
        quals = list(rec.letter_annotations.get("phred_quality", []))
        source_kind = "ab1"
    elif qry_str and Path(qry_str).is_file():
        rec = next(SeqIO.parse(qry_str, "fasta"), None)
        if rec is None:
            raise ValueError("Query FASTA contains no sequence.")
        raw_read = str(rec.seq).upper()
    else:
        raise ValueError("Provide either a valid Sanger .ab1 file path or connect Query Sanger Read FASTA.")

    trim_flag = str(args.trim_ends).strip().lower() in ("1", "true", "yes")
    engine_used = "biopython"
    tracy_res = _try_tracy_align(Path(args.reference).resolve(), Path(ab1_str), trim_flag) if source_kind == "ab1" else None
    if tracy_res is not None:
        engine_used = "tracy"
        tj = tracy_res["json"]
        if isinstance(tj.get("basecall"), dict) and isinstance(tj["basecall"].get("seq"), str):
            raw_read = tj["basecall"]["seq"].upper()
        if isinstance(tj.get("peak"), dict) and isinstance(tj.get("qual"), list) and tj["qual"]:
            quals = [int(q) for q in tj["qual"]]
    elif source_kind == "ab1" and shutil.which("tracy"):
        engine_used = "biopython"

    if source_kind == "ab1" and trim_flag and quals:
        trimmed_read, trimmed_quals, t_start, t_end = _trim_by_phred(raw_read, quals, args.min_q)
    else:
        trimmed_read, trimmed_quals, t_start, t_end = raw_read, quals, 0, len(raw_read)

    strand, variants, pct_id, aligned_len, ref_start, ref_end, match_profile = _align_and_find_variants(ref_seq, trimmed_read)

    for p in (args.table_out, args.plot_out, args.summary_out):
        Path(p).resolve().parent.mkdir(parents=True, exist_ok=True)

    tsv_lines = ["ref_pos_1based\tvariant_type\tref_base\tread_base\tframeshift_risk"]
    for v in variants:
        tsv_lines.append(
            f"{v['ref_pos_1based']}\t{v['type']}\t{v['ref_base']}\t{v['read_base']}\t{v['frameshift']}"
        )
    Path(args.table_out).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    plot_p = Path(args.plot_out).resolve()
    table_p = Path(args.table_out).resolve()
    id_xs, id_ys = _compute_sliding_identity(match_profile, window=25)
    (plot_p.parent / "sanger_identity_profile.tsv").write_text(
        "ref_pos_1based\tlocal_identity_pct\n" + "\n".join(f"{x}\t{y:.2f}" for x, y in zip(id_xs, id_ys)) + "\n",
        encoding="utf-8",
    )

    apply_publication_style(despine=True, grid_axis="both")
    fig, (ax_top, ax_bot) = plt.subplots(
        2,
        1,
        figsize=(10.2, 5.2),
        dpi=300,
        facecolor="#FFFFFF",
        gridspec_kw={"height_ratios": [1.15, 1.0], "hspace": 0.28},
    )
    apply_publication_style(despine=True, grid_axis="x", ax=ax_top)
    apply_publication_style(despine=True, grid_axis="both", ax=ax_bot)

    title_s = f"Sanger Verification ({strand}): {pct_id:.2f}% identity, {len(variants)} variant(s)"

    if quals:
        xs = list(range(1, len(quals) + 1))
        (plot_p.parent / "sanger_phred_trace.tsv").write_text(
            "base_pos\tphred_q\n" + "\n".join(f"{x}\t{q}" for x, q in zip(xs, quals)) + "\n",
            encoding="utf-8",
        )
        ax_top.plot(xs, quals, color="#2563EB", lw=1.2, label="Phred Quality", zorder=4)
        ax_top.fill_between(xs, 0, quals, where=[q >= args.min_q for q in quals], color="#10B981", alpha=0.14, zorder=2)
        ax_top.axhline(args.min_q, color="#DC2626", ls="--", lw=1.0, label=f"Q{args.min_q} cutoff", zorder=3)
        if t_start > 0:
            ax_top.axvspan(1, t_start, color="#94A3B8", alpha=0.22, label="Trimmed 5'", zorder=2)
        if t_end < len(quals):
            ax_top.axvspan(t_end, len(quals), color="#94A3B8", alpha=0.22, label="Trimmed 3'", zorder=2)
        ax_top.set_ylabel("Phred Q", fontsize=10.0, fontweight="bold")
        ax_top.set_xlabel("Read Base Position (bp)", fontsize=9.5, fontweight="bold")
        ax_top.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.0, ncol=3)

        _draw_variant_map(ax_bot, len(ref_seq), ref_start, ref_end, variants, pct_id)
        ax_bot.set_xlabel(f"Reference Position (bp, total {len(ref_seq)} bp)", fontsize=10.0, fontweight="bold")
    else:
        _draw_variant_map(ax_top, len(ref_seq), ref_start, ref_end, variants, pct_id)
        ax_top.set_title(
            f"Aligned Read Span: {ref_start}-{ref_end} bp / {len(ref_seq)} bp",
            fontsize=9.2,
            color="#334155",
            pad=5,
        )

        prof_col = "#059669" if not variants else "#0D9488"
        ax_bot.plot(id_xs, id_ys, color=prof_col, lw=1.5, zorder=4, label="25-bp sliding identity (%)")
        ax_bot.fill_between(id_xs, 0.0, id_ys, color=prof_col, alpha=0.14, zorder=2)
        ax_bot.axhline(100.0, color="#64748B", ls="--", lw=0.9, zorder=3)
        for v in variants:
            ax_bot.axvline(int(v["ref_pos_1based"]), color="#DC2626", ls=":", lw=1.1, alpha=0.8, zorder=3)
        min_id = min(id_ys, default=95.0)
        ax_bot.set_xlim(1, max(2, len(ref_seq)))
        ax_bot.set_ylim(max(0.0, min(85.0, min_id - 6.0)), 103.5)
        ax_bot.set_ylabel("Local Identity (%)", fontsize=10.0, fontweight="bold")
        ax_bot.set_xlabel(f"Reference Position (bp, total {len(ref_seq)} bp)", fontsize=10.0, fontweight="bold")
        ax_bot.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.2)

    fig.suptitle(title_s, fontsize=12.0, fontweight="bold", y=0.985, color="#0F172A")

    sanger_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Sanger Clone Verification Map."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
variants = list(csv.DictReader((HERE / {table_p.name!r}).open("r", encoding="utf-8"), delimiter="\\t"))
id_rows = list(csv.DictReader((HERE / "sanger_identity_profile.tsv").open("r", encoding="utf-8"), delimiter="\\t"))
id_xs = [int(r["ref_pos_1based"]) for r in id_rows]
id_ys = [float(r["local_identity_pct"]) for r in id_rows]
phred_p = HERE / "sanger_phred_trace.tsv"

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, (ax_top, ax_bot) = plt.subplots(2, 1, figsize=(10.2, 5.2), dpi=300, facecolor="#FFFFFF", gridspec_kw={{"height_ratios": [1.15, 1.0], "hspace": 0.28}})
ref_len = {len(ref_seq)}
ref_start, ref_end = {ref_start}, {ref_end}

if phred_p.is_file():
    p_rows = list(csv.DictReader(phred_p.open("r", encoding="utf-8"), delimiter="\\t"))
    px = [int(r["base_pos"]) for r in p_rows]; py = [float(r["phred_q"]) for r in p_rows]
    ax_top.spines["top"].set_visible(False); ax_top.spines["right"].set_visible(False)
    ax_top.plot(px, py, color="#2563EB", lw=1.2, label="Phred Quality")
    ax_top.axhline({args.min_q}, color="#DC2626", ls="--", lw=1.0, label="Q{args.min_q} cutoff")
    ax_top.set_ylabel("Phred Q", fontweight="bold"); ax_top.set_xlabel("Read Base Position (bp)", fontweight="bold")
    ax_map = ax_bot
else:
    ax_map = ax_top
    ax_bot.spines["top"].set_visible(False); ax_bot.spines["right"].set_visible(False)
    ax_bot.plot(id_xs, id_ys, color="#0D9488", lw=1.5); ax_bot.fill_between(id_xs, 0.0, id_ys, color="#0D9488", alpha=0.14)
    for v in variants: ax_bot.axvline(int(v["ref_pos_1based"]), color="#DC2626", ls=":", lw=1.1)
    ax_bot.set_xlim(1, max(2, ref_len)); ax_bot.set_ylim(max(0.0, min(85.0, min(id_ys, default=95.0) - 6.0)), 103.5)
    ax_bot.set_ylabel("Local Identity (%)", fontweight="bold"); ax_bot.set_xlabel("Reference Position (bp)", fontweight="bold")

ax_map.spines["top"].set_visible(False); ax_map.spines["right"].set_visible(False); ax_map.spines["left"].set_visible(False)
ax_map.set_xlim(1, max(2, ref_len)); ax_map.set_ylim(-0.32, 0.85); ax_map.set_yticks([])
ax_map.plot([1, ref_len], [0.0, 0.0], color="#CBD5E1", lw=4.0)
ax_map.plot([ref_start, ref_end], [0.0, 0.0], color="#0D9488" if variants else "#059669", lw=7.0)
for idx, v in enumerate(variants[:12]):
    pos = int(v["ref_pos_1based"]); h = [0.24, 0.46, 0.68][idx % 3]
    ax_map.plot([pos, pos], [0.0, h], color="#D97706", lw=1.4); ax_map.scatter([pos], [h], color="#D97706", s=46, zorder=4)
    ax_map.text(pos + max(2.0, ref_len * 0.01), h + 0.02, f"{{pos}}: {{v['ref_base']}}>{{v['read_base']}}", fontsize=8.2, fontweight="bold", color="#D97706")
fig.suptitle({title_s!r}, fontsize=12.0, fontweight="bold", y=0.985)
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=sanger_script, close=True)

    has_frameshift = any(v["frameshift"] for v in variants)
    verdict = (
        "EXACT MATCH: 100% clone sequence verification."
        if not variants and pct_id == 100.0
        else (
            f"FRAMESHIFT ALERT: {len(variants)} variant(s) detected ({pct_id:.2f}% identity)."
            if has_frameshift
            else f"{len(variants)} variant(s) detected ({pct_id:.2f}% identity, in-frame)."
        )
    )
    summary = {
        "engine": engine_used,
        "source_kind": source_kind,
        "strand": strand,
        "raw_read_length": len(raw_read),
        "trimmed_read_length": len(trimmed_read),
        "aligned_length": aligned_len,
        "identity_percent": pct_id,
        "variant_count": len(variants),
        "has_frameshift": has_frameshift,
        "mean_phred_q": round(sum(trimmed_quals) / len(trimmed_quals), 1) if trimmed_quals else None,
        "verdict": verdict,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
