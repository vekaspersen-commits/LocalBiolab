"""ProtParam-style protein physicochemical calculator and Kyte-Doolittle hydropathy plotter."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

_AA_MASS: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018, "X": 110.0,
}
_KD_HYDROPATHY: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
_PKA_POS = {"K": 10.5, "R": 12.4, "H": 6.0}
_PKA_NEG = {"D": 3.9, "E": 4.2, "C": 8.3, "Y": 10.1}
_PKA_NTERM = 8.0
_PKA_CTERM = 3.6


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
            cur = st[1:].strip() or f"prot_{len(records) + 1}"
            chunks = []
        elif cur is not None:
            chunks.append(st)
    if cur is not None:
        records.append((cur, "".join(chunks)))
    return records


def net_charge_at_ph(seq: str, ph: float) -> float:
    n_q = (10.0 ** _PKA_NTERM) / ((10.0 ** _PKA_NTERM) + (10.0 ** ph))
    c_q = -(10.0 ** ph) / ((10.0 ** _PKA_CTERM) + (10.0 ** ph))
    total = n_q + c_q
    for aa, pka in _PKA_POS.items():
        cnt = seq.count(aa)
        if cnt:
            total += cnt * ((10.0 ** pka) / ((10.0 ** pka) + (10.0 ** ph)))
    for aa, pka in _PKA_NEG.items():
        cnt = seq.count(aa)
        if cnt:
            total -= cnt * ((10.0 ** ph) / ((10.0 ** pka) + (10.0 ** ph)))
    return total


def theoretical_pi(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(50):
        mid = (lo + hi) * 0.5
        if net_charge_at_ph(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) * 0.5, 2)


def compute_protein_properties(seq_raw: str, ph: float = 7.4, window: int = 19) -> dict[str, Any]:
    seq = "".join(ch for ch in seq_raw.upper() if ch.isalpha())
    n = len(seq)
    if n == 0:
        raise ValueError("Empty protein sequence.")
    mw_da = sum(_AA_MASS.get(ch, 110.0) for ch in seq) + 18.01528
    pi_val = theoretical_pi(seq)
    q_ph = net_charge_at_ph(seq, ph)
    gravy = sum(_KD_HYDROPATHY.get(ch, 0.0) for ch in seq) / n
    arom = 100.0 * sum(seq.count(a) for a in ("F", "W", "Y")) / n

    nw, ny, nc = seq.count("W"), seq.count("Y"), seq.count("C")
    ext_reduced = nw * 5500 + ny * 1490
    ext_oxidized = ext_reduced + (nc // 2) * 125

    w = max(5, min(n, window if window % 2 == 1 else window + 1))
    kd_vals = [_KD_HYDROPATHY.get(ch, 0.0) for ch in seq]
    profile: list[float] = []
    if n >= w:
        for i in range(n - w + 1):
            profile.append(sum(kd_vals[i : i + w]) / w)
    else:
        profile = [gravy]

    tm_windows = sum(1 for v in profile if v >= 1.6)
    return {
        "length_aa": n,
        "mw_da": round(mw_da, 1),
        "mw_kda": round(mw_da / 1000.0, 2),
        "theoretical_pi": pi_val,
        "net_charge_at_ph": round(q_ph, 2),
        "gravy": round(gravy, 3),
        "aromaticity_pct": round(arom, 2),
        "ext_280_reduced": ext_reduced,
        "ext_280_cystines": ext_oxidized,
        "abs_0_1_pct_reduced": round(ext_reduced / max(1.0, mw_da), 3),
        "hydrophobic_windows_ge_1_6": tm_windows,
        "_profile": profile,
        "_offset": w // 2 + 1,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Calculate ProtParam physicochemical metrics.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--plot-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--window", type=int, default=19)
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No protein sequences found in '{args.in_path}'.")

    for p in (args.table_out, args.plot_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    first_profile: list[float] = []
    first_offset = 1
    first_id = ""
    for idx, (hdr, seq) in enumerate(records):
        sid = hdr.split()[0]
        res = compute_protein_properties(seq, ph=args.ph, window=args.window)
        prof = res.pop("_profile")
        off = res.pop("_offset")
        if idx == 0:
            first_profile = prof
            first_offset = off
            first_id = sid
        rows.append({"sequence_id": sid, **res})

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "sequence_id", "length_aa", "mw_da", "mw_kda", "theoretical_pi",
                "net_charge_at_ph", "gravy", "aromaticity_pct", "ext_280_reduced",
                "ext_280_cystines", "abs_0_1_pct_reduced", "hydrophobic_windows_ge_1_6",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: E402

    xs = [first_offset + i for i in range(len(first_profile))]
    fig, ax = plt.subplots(figsize=(9.5, 4.3), dpi=220)
    ax.plot(xs, first_profile, color="#0EA5E9", linewidth=1.6, label=f"Kyte-Doolittle (w={args.window})")
    ax.fill_between(xs, first_profile, 0.0, where=[v >= 0 for v in first_profile], color="#F59E0B", alpha=0.22, label="Hydrophobic (>0)")
    ax.fill_between(xs, first_profile, 0.0, where=[v < 0 for v in first_profile], color="#3B82F6", alpha=0.18, label="Hydrophilic (<0)")
    ax.axhline(1.6, color="#DC2626", linestyle="--", linewidth=1.1, label="TM helix cutoff (+1.6)")
    ax.axhline(0.0, color="#64748B", linewidth=0.9)
    ax.set_xlabel("Residue Position", fontsize=10)
    ax.set_ylabel("Kyte-Doolittle Score", fontsize=10)
    ax.set_title(
        f"Hydropathy Profile: {first_id} ({rows[0]['mw_kda']} kDa | pI {rows[0]['theoretical_pi']} | GRAVY {rows[0]['gravy']})",
        fontsize=10.5,
        fontweight="bold",
    )
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(args.plot_out, dpi=220, bbox_inches="tight")
    plt.close(fig)

    summary = {"ph": args.ph, "hydropathy_window": args.window, "sequences_analyzed": len(rows), "primary": rows[0]}
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"protein-props analyzed {len(rows)} protein(s); {first_id}: {rows[0]['mw_kda']} kDa, pI={rows[0]['theoretical_pi']}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
