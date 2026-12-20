"""Site-Directed Mutagenesis (SDM) primer designer (Q5 back-to-back & QuikChange overlapping)."""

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
import numpy as np

from localbiolab.pubplot import apply_publication_style, save_publication_figure

try:
    import primer3
except ImportError:  # pragma: no cover - fallback when host Python lacks primer3-py
    primer3 = None  # type: ignore[assignment]

_THERMO_ENGINE = "primer3-py" if primer3 is not None else "fallback_santalucia"

_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_HOST_PREFERRED_CODONS: dict[str, dict[str, str]] = {
    "e_coli": {
        "A": "GCG", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTT",
        "G": "GGC", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
        "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
        "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT", "*": "TAA",
    },
    "s_cerevisiae": {
        "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTC",
        "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAG", "L": "TTG",
        "M": "ATG", "N": "AAC", "P": "CCA", "Q": "CAA", "R": "AGA",
        "S": "TCT", "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAC", "*": "TAA",
    },
    "human": {
        "A": "GCC", "C": "TGC", "D": "GAC", "E": "GAG", "F": "TTC",
        "G": "GGC", "H": "CAC", "I": "ATC", "K": "AAG", "L": "CTG",
        "M": "ATG", "N": "AAC", "P": "CCC", "Q": "CAG", "R": "CGG",
        "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAC", "*": "TGA",
    },
}

# Unified SantaLucia 1998 DNA nearest-neighbor parameters (dH kcal/mol, dS cal/(mol*K))
_NN_DH_DS = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}

_MUT_RE = re.compile(r"^\s*([A-Za-z\*])\s*(\d+)\s*([A-Za-z\*])\s*$")


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _read_first_fasta(path: Path) -> tuple[str, str]:
    hdr = "template_cds"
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
    raw_dna = re.sub(r"\s+", "", "".join(chunks))
    dna = re.sub(r"[^ACGTN]", "N", raw_dna)
    if len(dna) < 9:
        raise ValueError(f"Template DNA in {path} is too short ({len(dna)} bp).")
    return hdr, dna


def _santalucia_tm(seq: str, na_molar: float = 0.05, primer_nM: float = 250.0) -> float:
    seq = seq.upper()
    if primer3 is not None and len(seq) >= 2:
        return round(float(primer3.calc_tm(seq, mv_conc=na_molar * 1000.0, dna_conc=primer_nM)), 2)
    if len(seq) < 8:
        return 2.0 * (seq.count("A") + seq.count("T")) + 4.0 * (seq.count("G") + seq.count("C"))
    dh = 0.1 if seq[0] in "GC" else 2.3
    ds = -2.8 if seq[0] in "GC" else 4.1
    dh += 0.1 if seq[-1] in "GC" else 2.3
    ds += -2.8 if seq[-1] in "GC" else 4.1
    for i in range(len(seq) - 1):
        pair = seq[i : i + 2]
        p_dh, p_ds = _NN_DH_DS.get(pair, (-8.0, -21.5))
        dh += p_dh
        ds += p_ds
    ds_salt = ds + 0.368 * (len(seq) - 1) * math.log(na_molar)
    ct = primer_nM * 1e-9
    tm_k = (dh * 1000.0) / (ds_salt + 1.987 * math.log(ct / 4.0))
    return round(tm_k - 273.15, 2)


def _gc_pct(seq: str) -> float:
    return round(100.0 * (seq.count("G") + seq.count("C")) / max(len(seq), 1), 1)


def _self_complement_max(seq: str) -> int:
    rc = _revcomp(seq)
    best = 0
    for shift in range(-len(seq) + 4, len(seq) - 3):
        run = 0
        for i in range(len(seq)):
            j = i + shift
            if 0 <= j < len(rc) and seq[i] == rc[j]:
                run += 1
                best = max(best, run)
            else:
                run = 0
    return best


def _parse_mutations(explicit: str, table_path: str, max_muts: int) -> list[tuple[str, int, str, float | None]]:
    items: list[tuple[str, int, str, float | None]] = []
    seen: set[tuple[int, str]] = set()

    if table_path and Path(table_path).is_file():
        p = Path(table_path)
        delim = "," if p.suffix.lower() == ".csv" else "\t"
        with p.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            rows = list(reader)
        parsed_rows: list[tuple[str, int, str, float]] = []
        for row in rows:
            lower = {str(k).strip().lower(): str(v).strip() for k, v in row.items() if k is not None}
            ddg_val = 0.0
            for key in ("ddg_kcal_mol", "ddg", "predicted_ddg", "score"):
                if key in lower and lower[key]:
                    try:
                        ddg_val = float(lower[key])
                        break
                    except ValueError:
                        pass
            mut_str = lower.get("mutation") or lower.get("variant") or lower.get("mut") or ""
            m = _MUT_RE.match(mut_str)
            if m:
                wt, pos_s, mut = m.group(1).upper(), m.group(2), m.group(3).upper()
                if wt != mut:
                    parsed_rows.append((wt, int(pos_s), mut, ddg_val))
                    continue
            pos_str = lower.get("pos") or lower.get("position") or lower.get("resnum") or ""
            wt_aa = (lower.get("wt") or lower.get("wt_aa") or lower.get("ref_aa") or "").upper()
            mut_aa = (lower.get("mut") or lower.get("mut_aa") or lower.get("alt_aa") or "").upper()
            if pos_str.isdigit() and len(wt_aa) == 1 and len(mut_aa) == 1 and wt_aa != mut_aa:
                parsed_rows.append((wt_aa, int(pos_str), mut_aa, ddg_val))

        parsed_rows.sort(key=lambda r: r[3])
        for wt, pos, mut, ddg_val in parsed_rows:
            if (pos, mut) not in seen:
                seen.add((pos, mut))
                items.append((wt, pos, mut, ddg_val))

    if explicit.strip():
        for tok in re.split(r"[\s,;]+", explicit.strip()):
            if not tok:
                continue
            m = _MUT_RE.match(tok)
            if not m:
                raise ValueError(f"Invalid mutation token '{tok}'. Expected format like A10V or G25D.")
            wt, pos, mut = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
            if wt != mut and (pos, mut) not in seen:
                seen.add((pos, mut))
                items.append((wt, pos, mut, None))

    if not items:
        raise ValueError("Provide either explicit mutations (e.g. 'A10V') or wire a mutation_table TSV.")
    return items[:max_muts]


def _pick_arm(dna: str, start: int, step_dir: int, min_len: int, max_len: int, target_tm: float) -> tuple[str, float]:
    best_seq = ""
    best_tm = 0.0
    best_diff = 999.0
    for arm_len in range(min_len, max_len + 1):
        if step_dir > 0:
            if start + arm_len > len(dna):
                break
            seq = dna[start : start + arm_len]
        else:
            if start - arm_len < 0:
                break
            seq = dna[start - arm_len : start]
        tm = _santalucia_tm(seq)
        diff = abs(tm - target_tm)
        if diff < best_diff:
            best_diff = diff
            best_seq = seq
            best_tm = tm
        if tm >= target_tm and arm_len >= min_len:
            break
    if not best_seq:
        best_seq = dna[start : min(len(dna), start + min_len)] if step_dir > 0 else dna[max(0, start - min_len) : start]
        best_tm = _santalucia_tm(best_seq)
    return best_seq, best_tm


def _build_repro_script(protocol: str, tsv_name: str, png_name: str, svg_name: str) -> str:
    return f'''#!/usr/bin/env python3
"""Standalone reproduction script for the SDM Primer Design QC Plot.

Generated by LocalBiolab. Requires:
    pip install matplotlib numpy
"""

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
TSV = HERE / {tsv_name!r}

labels, fwd_tms, rev_tms, fwd_lens, rev_lens = [], [], [], [], []
with TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {{h: i for i, h in enumerate(headers)}}
    for line in fh:
        parts = line.rstrip("\\n").split("\\t")
        if len(parts) < len(headers):
            continue
        labels.append(parts[col["mutation"]])
        fwd_tms.append(float(parts[col["fwd_tm_c"]]))
        rev_tms.append(float(parts[col["rev_tm_c"]]))
        fwd_lens.append(int(parts[col["fwd_len_nt"]]))
        rev_lens.append(int(parts[col["rev_len_nt"]]))

plt.rcParams.update({{
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.linewidth": 0.95,
    "svg.fonttype": "none",
}})

x = np.arange(len(labels))
w = 0.36
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 6.2), dpi=300, facecolor="#FFFFFF", sharex=True)
for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.65, zorder=0)
    ax.set_axisbelow(True)

ax1.bar(x - w / 2, fwd_tms, width=w, color="#2563EB", edgecolor="#1E293B", linewidth=0.6, label="Forward Tm (C)")
ax1.bar(x + w / 2, rev_tms, width=w, color="#16A34A", edgecolor="#1E293B", linewidth=0.6, label="Reverse Tm (C)")
ax1.set_ylim(0, max(fwd_tms + rev_tms + [65.0]) * 1.24)
ax1.set_ylabel("Annealing Tm (C)", fontsize=10.5, fontweight="bold")
ax1.set_title("Site-Directed Mutagenesis Primer QC (" + {protocol!r} + ")", fontsize=11.5, fontweight="bold", pad=10)
ax1.legend(loc="upper right", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

ax2.bar(x - w / 2, fwd_lens, width=w, color="#60A5FA", edgecolor="#1E293B", linewidth=0.6, label="Forward length (nt)")
ax2.bar(x + w / 2, rev_lens, width=w, color="#4ADE80", edgecolor="#1E293B", linewidth=0.6, label="Reverse length (nt)")
ax2.set_ylim(0, max(fwd_lens + rev_lens + [25]) * 1.26)
ax2.set_ylabel("Primer Length (nt)", fontsize=10.5, fontweight="bold")
ax2.set_xlabel("Engineered Mutation", fontsize=10.5, fontweight="bold")
ax2.set_xticks(x)
ax2.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.5)
ax2.legend(loc="upper right", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

fig.tight_layout()
fig.savefig(HERE / {png_name!r}, dpi=300, facecolor="#FFFFFF", bbox_inches="tight")
fig.savefig(HERE / {svg_name!r}, facecolor="#FFFFFF", bbox_inches="tight")
'''


def main() -> int:
    parser = argparse.ArgumentParser(description="Site-Directed Mutagenesis Primer Designer.")
    parser.add_argument("--dna", required=True)
    parser.add_argument("--mutation-table", default="")
    parser.add_argument("--primers-out", required=True)
    parser.add_argument("--fasta-out", required=True)
    parser.add_argument("--plot-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--mutations", default="")
    parser.add_argument("--max-mutations", type=int, default=10)
    parser.add_argument("--protocol", choices=["q5_back_to_back", "quikchange_overlapping"], default="q5_back_to_back")
    parser.add_argument("--host", choices=["e_coli", "s_cerevisiae", "human"], default="e_coli")
    parser.add_argument("--target-tm", type=float, default=62.0)
    args = parser.parse_args()

    seq_name, dna = _read_first_fasta(Path(args.dna).resolve())
    muts = _parse_mutations(args.mutations, args.mutation_table, args.max_mutations)
    codon_map = _HOST_PREFERRED_CODONS[args.host]

    n_codons = len(dna) // 3
    rows: list[dict[str, object]] = []
    fasta_entries: list[str] = []

    for wt_aa, pos, mut_aa, ddg in muts:
        if pos < 1 or pos > n_codons:
            raise ValueError(f"Mutation {wt_aa}{pos}{mut_aa} is outside template CDS length ({n_codons} codons).")
        idx0 = (pos - 1) * 3
        wt_codon = dna[idx0 : idx0 + 3]
        translated_wt = _CODON_TABLE.get(wt_codon, "X")
        if wt_aa != "*" and translated_wt != wt_aa:
            raise ValueError(
                f"Residue mismatch at codon {pos}: CDS translates to '{translated_wt}' ({wt_codon}), expected '{wt_aa}'."
            )
        new_codon = codon_map[mut_aa]
        mut_dna = dna[:idx0] + new_codon + dna[idx0 + 3 :]
        fasta_entries.append(f">{seq_name}_{wt_aa}{pos}{mut_aa}\n{mut_dna}\n")

        if args.protocol == "q5_back_to_back":
            right_arm, fwd_tm = _pick_arm(dna, idx0 + 3, +1, 15, 30, args.target_tm)
            left_arm_rev_tpl, rev_tm = _pick_arm(dna, idx0, -1, 16, 30, args.target_tm)
            fwd_seq = new_codon + right_arm
            rev_seq = _revcomp(left_arm_rev_tpl)
        else:
            left_arm = dna[max(0, idx0 - 15) : idx0]
            right_arm = dna[idx0 + 3 : min(len(dna), idx0 + 18)]
            fwd_seq = left_arm + new_codon + right_arm
            rev_seq = _revcomp(fwd_seq)
            fwd_tm = _santalucia_tm(fwd_seq)
            rev_tm = fwd_tm

        dimer_score = max(_self_complement_max(fwd_seq), _self_complement_max(rev_seq))
        if min(len(fwd_seq), len(rev_seq)) < 15:
            qc_flag = "WARN_SHORT_PRIMER"
        elif min(fwd_tm, rev_tm) < args.target_tm - 8.0:
            qc_flag = "WARN_LOW_TM"
        elif dimer_score >= 6:
            qc_flag = "WARN_SELF_DIMER"
        elif abs(fwd_tm - rev_tm) > 5.0:
            qc_flag = "WARN_TM_DIFF"
        else:
            qc_flag = "PASS"

        if primer3 is not None:
            kw = {"mv_conc": 50.0, "dna_conc": 250.0}
            fwd_hp = round(float(primer3.calc_hairpin(fwd_seq, **kw).tm), 2)
            rev_hp = round(float(primer3.calc_hairpin(rev_seq, **kw).tm), 2)
            fwd_hd = round(float(primer3.calc_homodimer(fwd_seq, **kw).tm), 2)
            rev_hd = round(float(primer3.calc_homodimer(rev_seq, **kw).tm), 2)
            het_tm = round(float(primer3.calc_heterodimer(fwd_seq, rev_seq, **kw).tm), 2)
        else:
            fwd_hp = rev_hp = fwd_hd = rev_hd = het_tm = 0.0

        rows.append(
            {
                "mutation": f"{wt_aa}{pos}{mut_aa}",
                "wt_codon": wt_codon,
                "mut_codon": new_codon,
                "ddg_kcal_mol": "" if ddg is None else f"{ddg:.3f}",
                "fwd_primer_5to3": fwd_seq,
                "fwd_len_nt": len(fwd_seq),
                "fwd_tm_c": f"{fwd_tm:.1f}",
                "fwd_gc_pct": _gc_pct(fwd_seq),
                "fwd_hairpin_tm_c": f"{fwd_hp:.1f}",
                "fwd_homodimer_tm_c": f"{fwd_hd:.1f}",
                "rev_primer_5to3": rev_seq,
                "rev_len_nt": len(rev_seq),
                "rev_tm_c": f"{rev_tm:.1f}",
                "rev_gc_pct": _gc_pct(rev_seq),
                "rev_hairpin_tm_c": f"{rev_hp:.1f}",
                "rev_homodimer_tm_c": f"{rev_hd:.1f}",
                "heterodimer_tm_c": f"{het_tm:.1f}",
                "qc_status": qc_flag,
            }
        )

    cols = list(rows[0].keys())
    tsv_lines = ["\t".join(cols)]
    for r in rows:
        tsv_lines.append("\t".join(str(r[c]) for c in cols))
    primers_out = Path(args.primers_out)
    primers_out.parent.mkdir(parents=True, exist_ok=True)
    primers_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    fasta_out = Path(args.fasta_out)
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    fasta_out.write_text("".join(fasta_entries), encoding="utf-8")

    # Render publication QC chart
    apply_publication_style(despine=True, grid_axis="y")
    x = np.arange(len(rows))
    w = 0.36
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 6.2), dpi=300, facecolor="#FFFFFF", sharex=True)
    apply_publication_style(despine=True, grid_axis="y", ax=ax1)
    apply_publication_style(despine=True, grid_axis="y", ax=ax2)

    labels = [str(r["mutation"]) for r in rows]
    fwd_tms = [float(r["fwd_tm_c"]) for r in rows]
    rev_tms = [float(r["rev_tm_c"]) for r in rows]
    fwd_lens = [int(r["fwd_len_nt"]) for r in rows]
    rev_lens = [int(r["rev_len_nt"]) for r in rows]

    ax1.bar(x - w / 2, fwd_tms, width=w, color="#2563EB", edgecolor="#1E293B", linewidth=0.6, label="Forward Tm (C)")
    ax1.bar(x + w / 2, rev_tms, width=w, color="#16A34A", edgecolor="#1E293B", linewidth=0.6, label="Reverse Tm (C)")
    ax1.axhline(args.target_tm, color="#DC2626", linestyle="--", linewidth=1.1, label=f"Target Tm ({args.target_tm:.1f} C)")
    ax1.set_ylim(0, max(fwd_tms + rev_tms + [args.target_tm, 65.0]) * 1.24)
    ax1.set_ylabel("Annealing Tm (C)", fontsize=10.5, fontweight="bold")
    ax1.set_title(f"Site-Directed Mutagenesis Primer QC ({args.protocol})", fontsize=11.5, fontweight="bold", pad=10)
    ax1.legend(loc="upper right", ncol=3, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

    ax2.bar(x - w / 2, fwd_lens, width=w, color="#60A5FA", edgecolor="#1E293B", linewidth=0.6, label="Forward length (nt)")
    ax2.bar(x + w / 2, rev_lens, width=w, color="#4ADE80", edgecolor="#1E293B", linewidth=0.6, label="Reverse length (nt)")
    ax2.set_ylim(0, max(fwd_lens + rev_lens + [25]) * 1.26)
    ax2.set_ylabel("Primer Length (nt)", fontsize=10.5, fontweight="bold")
    ax2.set_xlabel("Engineered Mutation", fontsize=10.5, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.5)
    ax2.legend(loc="upper right", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=8.5)

    fig.tight_layout()
    plot_out = Path(args.plot_out)
    repro = _build_repro_script(args.protocol, primers_out.name, plot_out.name, plot_out.with_suffix(".svg").name)
    save_publication_figure(fig, plot_out, script_code=repro, close=True)

    summary = {
        "thermodynamics_engine": _THERMO_ENGINE,
        "template_id": seq_name,
        "template_bp": len(dna),
        "protocol": args.protocol,
        "host_organism": args.host,
        "designs_generated": len(rows),
        "pass_count": sum(1 for r in rows if r["qc_status"] == "PASS"),
        "primers": rows,
    }
    Path(args.summary_out).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
