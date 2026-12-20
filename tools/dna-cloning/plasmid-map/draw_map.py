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

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge

from localbiolab.pubplot import apply_publication_style, save_publication_figure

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


def _place_plasmid_labels(
    raw_items: list[tuple[float, str, str]],
    cuts: list[tuple[str, int]],
    seq_len: int,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Compute collision-free inner feature label boxes and fanned outer restriction cut ticks."""
    inner: list[dict[str, object]] = []
    for mid_rad, label, color in raw_items:
        inner.append({
            "rx": 0.80 * math.cos(mid_rad),
            "ry": 0.80 * math.sin(mid_rad),
            "x": 0.56 * math.cos(mid_rad),
            "y": 0.56 * math.sin(mid_rad),
            "label": label,
            "color": color,
        })

    for _ in range(90):
        for i in range(len(inner)):
            xi, yi = float(inner[i]["x"]), float(inner[i]["y"])
            for j in range(i + 1, len(inner)):
                xj, yj = float(inner[j]["x"]), float(inner[j]["y"])
                dx, dy = xi - xj, yi - yj
                if abs(dx) < 0.48 and abs(dy) < 0.17:
                    sign_y = 1.0 if dy >= 0 else -1.0
                    sign_x = 1.0 if dx >= 0 else -1.0
                    push_y = (0.17 - abs(dy)) * 0.35
                    push_x = (0.48 - abs(dx)) * 0.12
                    yi += sign_y * push_y
                    yj -= sign_y * push_y
                    xi += sign_x * push_x
                    xj -= sign_x * push_x
                    inner[j]["x"], inner[j]["y"] = xj, yj
            # Keep clear of center title/size block
            if abs(xi) < 0.60 and abs(yi) < 0.22:
                yi = 0.23 if yi >= 0 else -0.23
            r_now = math.hypot(xi, yi)
            if r_now > 0.70:
                scale = 0.70 / r_now
                xi, yi = xi * scale, yi * scale
            inner[i]["x"], inner[i]["y"] = xi, yi

    sorted_cuts = sorted(cuts[:24], key=lambda c: c[1])
    raw_degs = [90.0 - 360.0 * ((pos - 1) / seq_len) for _, pos in sorted_cuts]
    adj_degs = list(raw_degs)
    min_gap = 14.0
    for _ in range(12):
        for k in range(1, len(adj_degs)):
            if adj_degs[k - 1] - adj_degs[k] < min_gap:
                shift = 0.5 * (min_gap - (adj_degs[k - 1] - adj_degs[k]))
                adj_degs[k - 1] += shift
                adj_degs[k] -= shift

    outer: list[dict[str, object]] = []
    for (enz, pos), raw_d, adj_d in zip(sorted_cuts, raw_degs, adj_degs):
        outer.append({
            "raw_rad": math.radians(raw_d),
            "adj_rad": math.radians(adj_d),
            "text": f"{enz} ({pos})",
        })
    return inner, outer


def _try_draw_pycirclize(
    title: str,
    seq_len: int,
    features: list[dict[str, object]],
    cuts: list[tuple[str, int]],
    png_out: Path,
) -> bool:
    """Render circular plasmid map with pyCirclize when installed."""
    try:
        from pycirclize import Circos
    except ImportError:
        return False
    try:
        circos = Circos(sectors={title[:24]: seq_len})
        sector = circos.sectors[0]
        outer_track = sector.add_track((90, 96))
        outer_track.axis(fc="#E2E8F0", ec="#334155", lw=0.8)
        outer_track.xticks_by_interval(
            interval=max(100, seq_len // 10),
            label_formatter=lambda v: f"{int(v)} bp",
            label_size=7.5,
        )
        feat_fwd = sector.add_track((78, 88))
        feat_rev = sector.add_track((66, 76))
        for feat in features:
            s_bp = max(0, min(seq_len - 1, int(feat["start"]) - 1))
            e_bp = max(s_bp + 1, min(seq_len, int(feat["end"])))
            color = _KIND_COLORS.get(str(feat["kind"]), "#64748B")
            track = feat_fwd if feat["strand"] == "+" else feat_rev
            track.rect(s_bp, e_bp, fc=color, ec="#0F172A", lw=0.6)
            track.annotate(
                (s_bp + e_bp) / 2.0,
                str(feat["label"])[:18],
                label_size=7.5,
                shorten=18,
            )
        if cuts:
            cut_track = sector.add_track((96, 100))
            pos_list = [max(0, min(seq_len - 1, pos - 1)) for _, pos in cuts[:24]]
            lbl_list = [f"{enz} ({pos})" for enz, pos in cuts[:24]]
            cut_track.xticks(pos_list, labels=lbl_list, label_size=6.8, label_orientation="vertical", line_kws={"color": "#475569", "lw": 0.8})
        circos.text(f"{title[:28]}\n{seq_len:,} bp", size=11.0, r=0)
        fig = circos.plotfig(figsize=(8.6, 8.6))
        png_p = Path(png_out).resolve()
        cuts_tsv = png_p.parent / "plasmid_cuts.tsv"
        with cuts_tsv.open("w", encoding="utf-8", newline="") as fh:
            w_c = csv.writer(fh, delimiter="\t")
            w_c.writerow(["enzyme", "position_bp"])
            for enz, pos in cuts[:24]:
                w_c.writerow([enz, pos])
        save_publication_figure(fig, png_p, close=True)
        return True
    except Exception:
        return False


def _draw_map(
    title: str,
    seq_len: int,
    features: list[dict[str, object]],
    cuts: list[tuple[str, int]],
    png_out: Path,
) -> None:
    apply_publication_style(despine=False, grid_axis=None)
    fig, ax = plt.subplots(figsize=(8.6, 8.6), dpi=300, facecolor="#FFFFFF")
    fig.patch.set_facecolor("#FFFFFF")
    ax.set_facecolor("#FFFFFF")
    ax.set_xlim(-1.62, 1.62)
    ax.set_ylim(-1.62, 1.62)
    ax.set_aspect("equal")
    ax.axis("off")

    theta = [2 * math.pi * k / 360.0 for k in range(361)]
    ax.plot([0.85 * math.cos(t) for t in theta], [0.85 * math.sin(t) for t in theta], color="#334155", lw=2.6, zorder=1)
    ax.plot([0.83 * math.cos(t) for t in theta], [0.83 * math.sin(t) for t in theta], color="#94A3B8", lw=0.9, zorder=1)

    raw_labels: list[tuple[float, str, str]] = []
    for feat in features:
        s_bp = int(feat["start"])
        e_bp = int(feat["end"])
        ang1 = 90.0 - 360.0 * (e_bp / seq_len)
        ang2 = 90.0 - 360.0 * ((s_bp - 1) / seq_len)
        if abs(ang2 - ang1) < 1.4:
            ang1 = ang2 - 1.4
        r_outer = 0.92 if feat["strand"] == "+" else 0.82
        color = _KIND_COLORS.get(str(feat["kind"]), "#64748B")
        ax.add_patch(Wedge((0, 0), r_outer, ang1, ang2, width=0.08, facecolor=color, edgecolor="#111827", lw=0.85, zorder=3))
        raw_labels.append((math.radians(0.5 * (ang1 + ang2)), str(feat["label"])[:20], color))

    inner_boxes, outer_ticks = _place_plasmid_labels(raw_labels, cuts, seq_len)
    for item in inner_boxes:
        ax.plot([item["rx"], item["x"]], [item["ry"], item["y"]], color="#94A3B8", lw=0.75, zorder=2)
        ax.text(
            item["x"],
            item["y"],
            item["label"],
            color="#0F172A",
            fontsize=8.0,
            fontweight="semibold",
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#F8FAFC", edgecolor=item["color"], lw=1.0),
            zorder=5,
        )

    for tick in outer_ticks:
        ra, aa = float(tick["raw_rad"]), float(tick["adj_rad"])
        x1, y1 = 0.93 * math.cos(ra), 0.93 * math.sin(ra)
        x2, y2 = 1.01 * math.cos(ra), 1.01 * math.sin(ra)
        x3, y3 = 1.12 * math.cos(aa), 1.12 * math.sin(aa)
        ax.plot([x1, x2, x3], [y1, y2, y3], color="#475569", lw=0.9, alpha=0.88, zorder=2)
        ha = "left" if math.cos(aa) >= 0 else "right"
        ax.text(
            1.15 * math.cos(aa),
            1.15 * math.sin(aa),
            str(tick["text"]),
            color="#1E293B",
            fontsize=7.8,
            ha=ha,
            va="center",
            zorder=4,
        )

    title_disp = title[:30]
    title_fs = 12.5 if len(title_disp) <= 18 else (10.5 if len(title_disp) <= 26 else 9.0)
    ax.text(0, 0.06, title_disp, color="#0F172A", fontsize=title_fs, fontweight="bold", ha="center", va="center")
    ax.text(0, -0.07, f"{seq_len:,} bp", color="#475569", fontsize=10.5, ha="center", va="center")

    png_p = Path(png_out).resolve()
    cuts_tsv = png_p.parent / "plasmid_cuts.tsv"
    with cuts_tsv.open("w", encoding="utf-8", newline="") as fh:
        w_c = csv.writer(fh, delimiter="\t")
        w_c.writerow(["enzyme", "position_bp"])
        for enz, pos in cuts[:24]:
            w_c.writerow([enz, pos])

    map_script = f'''#!/usr/bin/env python3
"""Standalone reproduction script for the Circular Plasmid Vector Map."""
import csv, math
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge

HERE = Path(__file__).resolve().parent
features = list(csv.DictReader((HERE / "plasmid_features.tsv").open("r", encoding="utf-8"), delimiter="\\t"))
cuts = list(csv.DictReader((HERE / "plasmid_cuts.tsv").open("r", encoding="utf-8"), delimiter="\\t"))
COLORS = {_KIND_COLORS!r}
seq_len = {seq_len}

plt.rcParams.update({{"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"}})
fig, ax = plt.subplots(figsize=(8.6, 8.6), dpi=300, facecolor="#FFFFFF")
ax.set_xlim(-1.62, 1.62); ax.set_ylim(-1.62, 1.62); ax.set_aspect("equal"); ax.axis("off")

theta = [2 * math.pi * k / 360.0 for k in range(361)]
ax.plot([0.85 * math.cos(t) for t in theta], [0.85 * math.sin(t) for t in theta], color="#334155", lw=2.6)
ax.plot([0.83 * math.cos(t) for t in theta], [0.83 * math.sin(t) for t in theta], color="#94A3B8", lw=0.9)

inner = []
for f in features:
    kind = f.get("category") or f.get("kind", "")
    if kind == "restriction_site":
        continue
    ang1 = 90.0 - 360.0 * (int(f.get("end_1based") or f["end"]) / seq_len)
    ang2 = 90.0 - 360.0 * ((int(f.get("start_1based") or f["start"]) - 1) / seq_len)
    if abs(ang2 - ang1) < 1.4: ang1 = ang2 - 1.4
    col = COLORS.get(kind, "#64748B")
    lbl = f.get("name") or f.get("label", "")
    ax.add_patch(Wedge((0, 0), 0.92 if f["strand"] == "+" else 0.82, ang1, ang2, width=0.08, facecolor=col, edgecolor="#111827", lw=0.85, zorder=3))
    mid = math.radians(0.5 * (ang1 + ang2))
    inner.append({{"rx": 0.80 * math.cos(mid), "ry": 0.80 * math.sin(mid), "x": 0.56 * math.cos(mid), "y": 0.56 * math.sin(mid), "label": lbl[:20], "col": col}})

for _ in range(90):
    for i in range(len(inner)):
        xi, yi = inner[i]["x"], inner[i]["y"]
        for j in range(i + 1, len(inner)):
            xj, yj = inner[j]["x"], inner[j]["y"]
            dx, dy = xi - xj, yi - yj
            if abs(dx) < 0.48 and abs(dy) < 0.17:
                sy = 1.0 if dy >= 0 else -1.0; sx = 1.0 if dx >= 0 else -1.0
                py = (0.17 - abs(dy)) * 0.35; px = (0.48 - abs(dx)) * 0.12
                yi += sy * py; yj -= sy * py; xi += sx * px; xj -= sx * px
                inner[j]["x"], inner[j]["y"] = xj, yj
        if abs(xi) < 0.60 and abs(yi) < 0.22:
            yi = 0.23 if yi >= 0 else -0.23
        rn = math.hypot(xi, yi)
        if rn > 0.70:
            xi, yi = xi * 0.70 / rn, yi * 0.70 / rn
        inner[i]["x"], inner[i]["y"] = xi, yi

for it in inner:
    ax.plot([it["rx"], it["x"]], [it["ry"], it["y"]], color="#94A3B8", lw=0.75, zorder=2)
    ax.text(it["x"], it["y"], it["label"], color="#0F172A", fontsize=8.0, fontweight="semibold", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#F8FAFC", edgecolor=it["col"], lw=1.0), zorder=5)

sorted_cuts = sorted(cuts[:24], key=lambda c: int(c["position_bp"]))
raw_degs = [90.0 - 360.0 * ((int(c["position_bp"]) - 1) / seq_len) for c in sorted_cuts]
adj_degs = list(raw_degs)
for _ in range(12):
    for k in range(1, len(adj_degs)):
        if adj_degs[k - 1] - adj_degs[k] < 14.0:
            sh = 0.5 * (14.0 - (adj_degs[k - 1] - adj_degs[k]))
            adj_degs[k - 1] += sh; adj_degs[k] -= sh
for c, rd, ad in zip(sorted_cuts, raw_degs, adj_degs):
    ra, aa = math.radians(rd), math.radians(ad)
    ax.plot([0.93 * math.cos(ra), 1.01 * math.cos(ra), 1.12 * math.cos(aa)], [0.93 * math.sin(ra), 1.01 * math.sin(ra), 1.12 * math.sin(aa)], color="#475569", lw=0.9)
    ax.text(1.15 * math.cos(aa), 1.15 * math.sin(aa), f"{{c['enzyme']}} ({{c['position_bp']}})", color="#1E293B", fontsize=7.8,
            ha="left" if math.cos(aa) >= 0 else "right", va="center")
ax.text(0, 0.06, {title_disp!r}, color="#0F172A", fontsize={title_fs}, fontweight="bold", ha="center", va="center")
ax.text(0, -0.07, "{seq_len:,} bp", color="#475569", fontsize=10.5, ha="center", va="center")
fig.savefig(HERE / {png_p.name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {png_p.with_suffix(".svg").name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''
    save_publication_figure(fig, png_p, script_code=map_script, close=True)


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
    # Motif scan (skip auto-scanned kinds already annotated in GenBank to avoid duplicates)
    annotated_kinds = {str(f["kind"]).upper() for f in features}
    for m_label, m_kind, motif in _MOTIFS:
        if m_kind.upper() in annotated_kinds:
            continue
        idx = seq.find(motif)
        if idx >= 0:
            features.append({"kind": m_kind, "label": m_label, "start": idx + 1, "end": idx + len(motif), "strand": "+", "source": "motif_scan"})
        rc_idx = seq.find(_revcomp(motif))
        if rc_idx >= 0 and m_kind.upper() != "RBS":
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

    if _try_draw_pycirclize(title, len(seq), features, cuts, Path(args.png_out)):
        engine_used = "pycirclize"
    else:
        _draw_map(title, len(seq), features, cuts, Path(args.png_out))
        engine_used = "matplotlib_fallback"
    Path(args.gbk_out).write_text(_format_genbank(title, seq, features), encoding="utf-8")

    with Path(args.table_out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["category", "name", "start_1based", "end_1based", "strand", "source"])
        for f in features:
            writer.writerow([f["kind"], f["label"], f["start"], f["end"], f["strand"], f["source"]])
        for enz, pos in cuts:
            writer.writerow(["restriction_site", enz, pos, pos + len(_ENZYME_SITES[enz]) - 1, "+", "enzyme_scan"])

    summary = {
        "engine": engine_used,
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
