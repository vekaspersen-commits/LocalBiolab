"""Restriction enzyme digest simulator (REBASE via Biopython Bio.Restriction) and virtual gel."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

try:
    from Bio import Restriction as _BioRestriction
    from Bio.Seq import Seq as _BioSeq
except ImportError:  # pragma: no cover - fallback when host Python lacks biopython
    _BioRestriction = None  # type: ignore[assignment]
    _BioSeq = None  # type: ignore[assignment]

_ENGINE = "biopython_rebase" if _BioRestriction is not None else "builtin_table"

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from localbiolab.pubplot import apply_publication_style, save_publication_figure

# enzyme_name -> (recognition_5_to_3, cut_offset_top_strand)
ENZYMES: dict[str, tuple[str, int]] = {
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "XbaI": ("TCTAGA", 1),
    "SpeI": ("ACTAGT", 1),
    "PstI": ("CTGCAG", 5),
    "XhoI": ("CTCGAG", 1),
    "NdeI": ("CATATG", 2),
    "NcoI": ("CCATGG", 1),
    "SalI": ("GTCGAC", 1),
    "KpnI": ("GGTACC", 5),
    "SacI": ("GAGCTC", 5),
    "NotI": ("GCGGCCGC", 2),
    "PacI": ("TTAATTAA", 5),
    "AscI": ("GGCGCGCC", 2),
    "SmaI": ("CCCGGG", 3),
    "EcoRV": ("GATATC", 3),
    "ScaI": ("AGTACT", 3),
    "PvuII": ("CAGCTG", 3),
    "BglII": ("AGATCT", 1),
    "AvrII": ("CCTAGG", 1),
    "NheI": ("GCTAGC", 1),
    "AgeI": ("ACCGGT", 1),
    "MluI": ("ACGCGT", 1),
    "SphI": ("GCATGC", 5),
    "AflII": ("CTTAAG", 1),
    "ApaI": ("GGGCCC", 5),
    "ClaI": ("ATCGAT", 2),
    "BsaI": ("GGTCTC", 7),
    "BsmBI": ("CGTCTC", 7),
    "BbsI": ("GAAGAC", 8),
    "SapI": ("GCTCTTC", 8),
}

_REV_MAP = str.maketrans("ACGTacgt", "TGCAtgca")
_LADDER_1KB = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500, 250]


def _revcomp(s: str) -> str:
    return s.translate(_REV_MAP)[::-1]


def parse_first_dna(text: str) -> tuple[str, str]:
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        st = raw.strip()
        if not st:
            continue
        if st.startswith(">"):
            if cur_hdr is not None:
                break
            cur_hdr = st[1:].strip().split()[0] if st[1:].strip() else "dna_1"
        elif cur_hdr is not None:
            chunks.append(st)
    if cur_hdr is None:
        return "dna_1", "".join(ch for ch in text.upper() if ch.isalpha())
    return cur_hdr, "".join(ch for ch in "".join(chunks).upper() if ch.isalpha())


def resolve_enzyme_list(spec: str) -> list[str]:
    norm = spec.strip()
    if not norm or norm.upper() == "ALL":
        return list(ENZYMES.keys())
    lookup = {k.lower(): k for k in ENZYMES}
    rebase_lookup = (
        {str(e).lower(): str(e) for e in _BioRestriction.AllEnzymes}
        if _BioRestriction is not None
        else {}
    )
    out: list[str] = []
    for tok in re.split(r"[\s,;]+", norm):
        if not tok:
            continue
        matched = lookup.get(tok.lower()) or rebase_lookup.get(tok.lower())
        if matched is None:
            raise ValueError(
                f"Unknown restriction enzyme {tok!r}. Built-in enzymes: {', '.join(sorted(ENZYMES))}"
            )
        if matched not in out:
            out.append(matched)
    return out or list(ENZYMES.keys())[:6]


def digest_sequence(seq: str, enzyme_name: str, circular: bool = True) -> dict[str, Any]:
    n = len(seq)
    if _BioRestriction is not None and _BioSeq is not None and hasattr(_BioRestriction, enzyme_name):
        enz = getattr(_BioRestriction, enzyme_name)
        site = str(enz.site)
        if n == 0:
            return {"enzyme": enzyme_name, "site": site, "cut_count": 0, "cut_positions": [], "fragments_bp": []}
        raw_cuts = list(enz.search(_BioSeq(seq.upper()), linear=not circular))
        # Biopython returns 1-based position of the first base *after* the cut
        sorted_cuts = sorted({(pos - 1) if not circular else ((pos - 1) if pos > 1 else n) for pos in raw_cuts if 1 <= pos <= n})
        if not sorted_cuts:
            frags = [n]
        elif circular:
            frags = [sorted_cuts[i + 1] - sorted_cuts[i] for i in range(len(sorted_cuts) - 1)]
            frags.append((n - sorted_cuts[-1]) + sorted_cuts[0])
        else:
            pts = [0] + sorted_cuts + [n]
            frags = [pts[i + 1] - pts[i] for i in range(len(pts) - 1) if pts[i + 1] > pts[i]]
        return {
            "enzyme": enzyme_name,
            "site": site,
            "cut_count": len(sorted_cuts),
            "cut_positions": sorted_cuts,
            "fragments_bp": sorted(frags, reverse=True),
        }

    site, offset = ENZYMES[enzyme_name]
    n = len(seq)
    if n == 0:
        return {"enzyme": enzyme_name, "site": site, "cut_count": 0, "cut_positions": [], "fragments_bp": []}

    rc_site = _revcomp(site)
    search_seq = seq + (seq[: len(site) - 1] if circular and n >= len(site) else "")
    cuts: set[int] = set()

    for idx in range(0, len(search_seq) - len(site) + 1):
        sub = search_seq[idx : idx + len(site)]
        if sub == site:
            pos = (idx + offset) % n if circular else (idx + offset)
            if 0 < pos < n or circular:
                cuts.add(pos if pos > 0 else n)
        elif rc_site != site and sub == rc_site:
            rc_cut = idx + len(site) - offset
            pos = rc_cut % n if circular else rc_cut
            if 0 < pos < n or circular:
                cuts.add(pos if pos > 0 else n)

    sorted_cuts = sorted(cuts)
    if not sorted_cuts:
        frags = [n]
    elif circular:
        frags = [sorted_cuts[i + 1] - sorted_cuts[i] for i in range(len(sorted_cuts) - 1)]
        frags.append((n - sorted_cuts[-1]) + sorted_cuts[0])
    else:
        pts = [0] + sorted_cuts + [n]
        frags = [pts[i + 1] - pts[i] for i in range(len(pts) - 1) if pts[i + 1] > pts[i]]

    frags_desc = sorted(frags, reverse=True)
    return {
        "enzyme": enzyme_name,
        "site": site,
        "cut_count": len(sorted_cuts),
        "cut_positions": sorted_cuts,
        "fragments_bp": frags_desc,
    }


def _migration_y(bp: int, gel_pct: float) -> float:
    clamped = max(80.0, float(bp))
    return 1.0 - (math.log10(clamped) - 1.9) / (2.3 + 0.25 * (gel_pct - 1.0))


def render_virtual_gel(
    results: list[dict[str, Any]],
    seq_id: str,
    seq_len: int,
    topology: str,
    gel_pct: float,
    plot_out: Path,
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    apply_publication_style(despine=False, grid_axis=None)
    display_lanes = [r for r in results if r["cut_count"] > 0][:12] or results[:8]
    n_lanes = 1 + len(display_lanes)
    fig, ax = plt.subplots(figsize=(max(7.6, 0.88 * n_lanes + 2.6), 5.4), dpi=300, facecolor="#FFFFFF")
    ax.set_facecolor("#0B1120")

    for bp in _LADDER_1KB:
        y = _migration_y(bp, gel_pct)
        ax.hlines(y, -0.32, 0.32, colors="#E2E8F0", linewidth=2.6 if bp in (3000, 1000) else 1.8)
        ax.text(-0.42, y, f"{bp/1000:.1f}k" if bp >= 1000 else f"{bp}", va="center", ha="right", fontsize=8.5, fontweight="semibold", color="#CBD5E1")

    gel_rows = ["enzyme\tcut_count\tfragment_bp"]
    for lane_idx, res in enumerate(display_lanes, start=1):
        for bp in res["fragments_bp"]:
            y = _migration_y(bp, gel_pct)
            lw = max(1.4, min(3.4, 1.3 + math.log10(max(100, bp)) * 0.45))
            ax.hlines(y, lane_idx - 0.32, lane_idx + 0.32, colors="#34D399", linewidth=lw)
            gel_rows.append(f"{res['enzyme']}\t{res['cut_count']}\t{bp}")

    plot_p = Path(plot_out).resolve()
    (plot_p.parent / "gel_fragments.tsv").write_text("\n".join(gel_rows) + "\n", encoding="utf-8")

    labels = ["Ladder"] + [f"{r['enzyme']}\n({r['cut_count']})" for r in display_lanes]
    ax.set_xticks(list(range(n_lanes)))
    ax.set_xticklabels(labels, fontsize=8.8, rotation=25 if n_lanes > 7 else 0, ha="right" if n_lanes > 7 else "center")
    ax.set_xlim(-0.85, n_lanes - 0.35)
    ax.set_ylim(-0.05, 1.05)
    ax.invert_yaxis()
    ax.set_yticks([])
    ax.set_title(
        f"Virtual {gel_pct:.1f}% Agarose Gel: {seq_id} ({seq_len} bp, {topology})",
        fontsize=11.5,
        fontweight="bold",
        color="#0F172A",
        pad=10,
    )

    gel_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Virtual Agarose Restriction Digest Gel."""
import csv, math
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / "gel_fragments.tsv").open("r", encoding="utf-8"), delimiter="\\t"))
ladder = {_LADDER_1KB!r}
gel_pct = {gel_pct}
def mig_y(bp): return 1.0 - (math.log10(max(80.0, float(bp))) - 1.9) / (2.3 + 0.25 * (gel_pct - 1.0))

lanes = []
by_enz = {{}}
for r in rows:
    if r["enzyme"] not in by_enz:
        lanes.append((r["enzyme"], int(r["cut_count"])))
        by_enz[r["enzyme"]] = []
    by_enz[r["enzyme"]].append(int(r["fragment_bp"]))

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
n_lanes = 1 + len(lanes)
fig, ax = plt.subplots(figsize=(max(7.6, 0.88 * n_lanes + 2.6), 5.4), dpi=300, facecolor="#FFFFFF")
ax.set_facecolor("#0B1120")
for bp in ladder:
    y = mig_y(bp); ax.hlines(y, -0.32, 0.32, colors="#E2E8F0", lw=2.6 if bp in (3000, 1000) else 1.8)
    ax.text(-0.42, y, f"{{bp/1000:.1f}}k" if bp >= 1000 else f"{{bp}}", va="center", ha="right", fontsize=8.5, fontweight="semibold", color="#CBD5E1")
for li, (enz, _) in enumerate(lanes, 1):
    for bp in by_enz[enz]:
        ax.hlines(mig_y(bp), li - 0.32, li + 0.32, colors="#34D399", lw=max(1.4, min(3.4, 1.3 + math.log10(max(100, bp)) * 0.45)))
ax.set_xticks(range(n_lanes)); ax.set_xticklabels(["Ladder"] + [f"{{e}}\\n({{c}})" for e, c in lanes], fontsize=8.8)
ax.set_xlim(-0.85, n_lanes - 0.35); ax.set_ylim(-0.05, 1.05); ax.invert_yaxis(); ax.set_yticks([])
ax.set_title("Virtual {gel_pct:.1f}% Agarose Gel: {seq_id} ({seq_len} bp, {topology})", fontsize=11.5, fontweight="bold")
fig.savefig(HERE / {plot_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {plot_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, plot_p, script_code=gel_script, close=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Simulate restriction digest and virtual agarose gel.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--enzymes", default="EcoRI, BamHI, HindIII, XbaI, SpeI, PstI")
    parser.add_argument("--topology", choices=["circular", "linear"], default="circular")
    parser.add_argument("--gel-pct", type=float, default=1.0)
    args = parser.parse_args()

    seq_id, seq = parse_first_dna(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not seq:
        raise RuntimeError(f"No DNA sequence found in '{args.in_path}'.")

    enzyme_names = resolve_enzyme_list(args.enzymes)
    circular = args.topology == "circular"
    results = [digest_sequence(seq, enz, circular=circular) for enz in enzyme_names]

    for p in (args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["enzyme", "recognition_site", "cut_count", "cut_positions_bp", "fragment_sizes_bp"],
            delimiter="\t",
        )
        writer.writeheader()
        for r in results:
            writer.writerow(
                {
                    "enzyme": r["enzyme"],
                    "recognition_site": r["site"],
                    "cut_count": r["cut_count"],
                    "cut_positions_bp": ",".join(str(x) for x in r["cut_positions"]) or "none",
                    "fragment_sizes_bp": ",".join(str(x) for x in r["fragments_bp"]),
                }
            )

    render_virtual_gel(results, seq_id, len(seq), args.topology, args.gel_pct, args.plot_out)
    summary = {
        "engine": _ENGINE,
        "sequence_id": seq_id,
        "length_bp": len(seq),
        "topology": args.topology,
        "enzymes_tested": len(results),
        "single_cutters": [r["enzyme"] for r in results if r["cut_count"] == 1],
        "non_cutters": [r["enzyme"] for r in results if r["cut_count"] == 0],
        "results": results,
    }
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"restriction-digest analyzed {len(results)} enzyme(s) on {seq_id} ({len(seq)} bp).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
