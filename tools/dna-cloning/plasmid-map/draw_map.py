#!/usr/bin/env python3
"""Parse FASTA/GenBank plasmid, annotate ORFs/motifs/cut sites, and render circular map PNG."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge

_MOTIFS = [
    ("T7_promoter", "promoter", "TAATACGACTCACTATAGGG"),
    ("lac_promoter", "promoter", "TTTACACTTTATGCTTCCGGCTCGTATGTT"),
    ("RBS_ShineDalgarno", "RBS", "AAGGAG"),
    ("His6_tag", "tag", "CATCATCATCATCATCAT"),
    ("T7_terminator", "terminator", "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG"),
]

_ENZYME_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "XbaI": "TCTAGA",
    "SpeI": "ACTAGT",
    "PstI": "CTGCAG",
    "NcoI": "CCATGG",
    "XhoI": "CTCGAG",
    "BsaI": "GGTCTC",
    "NotI": "GCGGCCGC",
    "SalI": "GTCGAC",
    "KpnI": "GGTACC",
}

_KIND_COLORS = {
    "CDS": "#38BDF8",
    "ORF": "#60A5FA",
    "promoter": "#34D399",
    "RBS": "#A7F3D0",
    "tag": "#F472B6",
    "terminator": "#FB7185",
    "misc_feature": "#FBBF24",
}

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _parse_input(path: Path) -> tuple[str, str, list[dict[str, object]]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    stripped = text.lstrip()
    features: list[dict[str, object]] = []
    if stripped.startswith("LOCUS "):
        name = path.stem
        m_loc = re.match(r"LOCUS\s+(\S+)", stripped)
        if m_loc:
            name = m_loc.group(1)
        # Parse FEATURES
        in_feat = False
        cur_feat: dict[str, object] | None = None
        seq_lines: list[str] = []
        in_origin = False
        for line in text.splitlines():
            if line.startswith("FEATURES"):
                in_feat = True
                continue
            if line.startswith("ORIGIN"):
                in_feat = False
                in_origin = True
                continue
            if line.startswith("//"):
                break
            if in_origin:
                seq_lines.append("".join(c for c in line.upper() if c in "ACGTN"))
            elif in_feat:
                m_f = re.match(r"^\s{5}(\S+)\s+(complement\()?(\d+)\.\.(\d+)\)?", line)
                if m_f:
                    if cur_feat:
                        features.append(cur_feat)
                    kind, comp, s_str, e_str = m_f.groups()
                    cur_feat = {
                        "kind": kind,
                        "label": kind,
                        "start": int(s_str),
                        "end": int(e_str),
                        "strand": "-" if comp else "+",
                        "source": "genbank",
                    }
                elif cur_feat:
                    m_lbl = re.search(r'/(?:label|gene|product)="([^"]+)"', line)
                    if m_lbl:
                        cur_feat["label"] = m_lbl.group(1)
        if cur_feat:
            features.append(cur_feat)
        return name, "".join(seq_lines), features

    # FASTA
    name = path.stem
    seq: list[str] = []
    for raw in text.splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if seq:
                break
            name = s[1:].split()[0]
        else:
            seq.append(s.upper().replace("U", "T"))
    return name, "".join(seq), features


def _find_orfs(seq: str, min_aa: int) -> list[dict[str, object]]:
    found: list[dict[str, object]] = []
    stops = {"TAA", "TAG", "TGA"}
    n = len(seq)
    for strand, s in (("+", seq), ("-", _revcomp(seq))):
        for frame in range(3):
            i = frame
            while i + 3 <= n:
                if s[i : i + 3] == "ATG":
                    j = i + 3
                    while j + 3 <= n:
                        if s[j : j + 3] in stops:
                            aa_len = (j - i) // 3
                            if aa_len >= min_aa:
                                start_1 = (i + 1) if strand == "+" else (n - (j + 2))
                                end_1 = (j + 3) if strand == "+" else (n - i)
                                found.append(
                                    {
                                        "kind": "ORF",
                                        "label": f"ORF_{aa_len}aa",
                                        "start": start_1,
                                        "end": end_1,
                                        "strand": strand,
                                        "source": "auto_orf",
                                    }
                                )
                            i = j + 3
                            break
                        j += 3
                    else:
                        i += 3
                else:
                    i += 3
    return found


def _format_genbank(name: str, seq: str, features: list[dict[str, object]]) -> str:
    clean = "".join(c if c.isalnum() or c == "_" else "_" for c in name)[:16] or "PLASMID"
    total = len(seq)
    lines = [
        f"LOCUS       {clean:<16} {total:>7} bp    DNA     circular SYN 02-DEC-2026",
        f"DEFINITION  Annotated plasmid map for {name}.",
        "FEATURES             Location/Qualifiers",
    ]
    for feat in features:
        loc = f"{feat['start']}..{feat['end']}"
        if feat["strand"] == "-":
            loc = f"complement({loc})"
        lines.append(f"     {str(feat['kind']):<15} {loc}")
        lines.append(f'                     /label="{feat["label"]}"')
    lines.append("ORIGIN")
    lower = seq.lower()
    for i in range(0, total, 60):
        chunk = lower[i : i + 60]
        blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {blocks}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def _draw_map(
    title: str,
    seq_len: int,
    features: list[dict[str, object]],
    cuts: list[tuple[str, int]],
    png_out: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(8, 8), dpi=180)
    fig.patch.set_facecolor("#0F172A")
    ax.set_facecolor("#0F172A")
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    ax.set_aspect("equal")
    ax.axis("off")

    # Backbone circle
    theta = [2 * math.pi * k / 360.0 for k in range(361)]
    ax.plot([0.85 * math.cos(t) for t in theta], [0.85 * math.sin(t) for t in theta], color="#64748B", lw=3.0, zorder=1)

    # Feature arcs (0 deg at 12 o'clock, clockwise)
    for idx, feat in enumerate(features):
        s_bp = int(feat["start"])
        e_bp = int(feat["end"])
        ang1 = 90.0 - 360.0 * (e_bp / seq_len)
        ang2 = 90.0 - 360.0 * ((s_bp - 1) / seq_len)
        if abs(ang2 - ang1) < 1.2:
            ang1 = ang2 - 1.2
        r_outer = 0.93 if feat["strand"] == "+" else 0.83
        width = 0.08
        color = _KIND_COLORS.get(str(feat["kind"]), "#94A3B8")
        wedge = Wedge((0, 0), r_outer, ang1, ang2, width=width, facecolor=color, edgecolor="#0F172A", lw=1.0, zorder=3)
        ax.add_patch(wedge)

        mid_rad = math.radians(0.5 * (ang1 + ang2))
        r_lbl = 0.62 if (idx % 2 == 0) else 0.50
        ax.text(
            r_lbl * math.cos(mid_rad),
            r_lbl * math.sin(mid_rad),
            str(feat["label"])[:20],
            color="#E2E8F0",
            fontsize=8,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#1E293B", edgecolor=color, lw=0.8),
            zorder=5,
        )

    # Restriction enzyme ticks
    for idx, (enz, pos) in enumerate(cuts[:24]):
        ang = math.radians(90.0 - 360.0 * ((pos - 1) / seq_len))
        x1, y1 = 0.94 * math.cos(ang), 0.94 * math.sin(ang)
        r_text = 1.07 + (0.09 if idx % 2 else 0.0)
        x2, y2 = r_text * math.cos(ang), r_text * math.sin(ang)
        ax.plot([x1, x2], [y1, y2], color="#F8FAFC", lw=0.9, alpha=0.8, zorder=2)
        ha = "left" if math.cos(ang) >= 0 else "right"
        ax.text(
            (r_text + 0.03) * math.cos(ang),
            (r_text + 0.03) * math.sin(ang),
            f"{enz} ({pos})",
            color="#CBD5E1",
            fontsize=7.5,
            ha=ha,
            va="center",
            zorder=4,
        )

    ax.text(0, 0.06, title[:28], color="#F8FAFC", fontsize=13, fontweight="bold", ha="center", va="center")
    ax.text(0, -0.07, f"{seq_len:,} bp", color="#94A3B8", fontsize=10, ha="center", va="center")

    fig.tight_layout()
    fig.savefig(png_out, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Annotate plasmid features and draw circular map PNG.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--png-out", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--gbk-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--title", default="")
    parser.add_argument("--min-orf", type=int, default=80)
    parser.add_argument("--enzymes", default="EcoRI, BamHI, HindIII, XbaI, SpeI, PstI, NcoI, XhoI")
    parser.add_argument("--show-cuts", default="true")
    args = parser.parse_args()

    src = Path(args.input)
    name, seq, features = _parse_input(src)
    if len(seq) < 30:
        print("[plasmid-map] ERROR: Plasmid sequence is empty or < 30 bp.", file=sys.stderr)
        return 1

    title = args.title.strip() or name
    # Motif scan
    for m_label, m_kind, motif in _MOTIFS:
        idx = seq.find(motif)
        if idx >= 0:
            features.append({"kind": m_kind, "label": m_label, "start": idx + 1, "end": idx + len(motif), "strand": "+", "source": "motif_scan"})
        rc_idx = seq.find(_revcomp(motif))
        if rc_idx >= 0:
            features.append({"kind": m_kind, "label": m_label, "start": rc_idx + 1, "end": rc_idx + len(motif), "strand": "-", "source": "motif_scan"})

    # Auto-ORF detection if no CDS already annotated
    if not any(f["kind"] == "CDS" for f in features):
        features.extend(_find_orfs(seq, max(30, args.min_orf)))

    cuts: list[tuple[str, int]] = []
    if _parse_bool(args.show_cuts):
        for raw_enz in args.enzymes.split(","):
            enz = raw_enz.strip()
            site = _ENZYME_SITES.get(enz)
            if not site:
                continue
            pos = 0
            while True:
                idx = seq.find(site, pos)
                if idx < 0:
                    break
                cuts.append((enz, idx + 1))
                pos = idx + 1
    cuts.sort(key=lambda c: c[1])

    for p_out in (Path(args.png_out), Path(args.table_out), Path(args.gbk_out), Path(args.summary_out)):
        p_out.parent.mkdir(parents=True, exist_ok=True)

    _draw_map(title, len(seq), features, cuts, Path(args.png_out))
    Path(args.gbk_out).write_text(_format_genbank(title, seq, features), encoding="utf-8")

    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["category", "name", "start_1based", "end_1based", "strand", "source"])
        for f in features:
            writer.writerow([f["kind"], f["label"], f["start"], f["end"], f["strand"], f["source"]])
        for enz, pos in cuts:
            writer.writerow(["restriction_site", enz, pos, pos + len(_ENZYME_SITES[enz]) - 1, "+", "enzyme_scan"])

    summary = {
        "plasmid_title": title,
        "length_bp": len(seq),
        "gc_pct": round(100.0 * (seq.count("G") + seq.count("C")) / len(seq), 2),
        "features_count": len(features),
        "restriction_cuts_count": len(cuts),
        "unique_cutters": sorted({e for e, _ in cuts if sum(1 for e2, _ in cuts if e2 == e) == 1}),
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[plasmid-map] Rendered {title} ({len(seq)} bp, {len(features)} features, {len(cuts)} cut sites).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
