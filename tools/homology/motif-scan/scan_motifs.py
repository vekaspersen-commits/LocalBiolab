"""PROSITE-pattern protein motif scanner."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

BUILTIN_MOTIFS: list[tuple[str, str, str, str]] = [
    ("PS00001", "ASN_GLYCOSYLATION", "N-{P}-[ST]-{P}", "N-linked glycosylation site"),
    ("PS00017", "ATP_GTP_A_PLOOP", "[AG]-x(4)-G-K-[ST]", "ATP/GTP-binding P-loop (Walker A)"),
    ("PS00005", "PKC_PHOSPHO_SITE", "[ST]-x-[RK]", "Protein kinase C phosphorylation site"),
    ("PS00006", "CK2_PHOSPHO_SITE", "[ST]-x(2)-[DE]", "Casein kinase II phosphorylation site"),
    ("PS00008", "MYRISTYL", "G-{EDRKHPFYW}-x(2)-[STAGCN]-{P}", "N-myristoylation motif"),
    ("PS00014", "ER_TARGET_KDEL", "[KRHQSA]-[DENQ]-E-L>", "Endoplasmic reticulum retention (KDEL/HDEL)"),
    ("PS00016", "RGD_ATTACHMENT", "R-G-D", "Cell attachment integrin-binding motif"),
    ("PS00190", "CYTOCHROME_C_HEME", "C-x(2)-C-H", "Cytochrome c family heme-binding site"),
    ("PS00194", "THIOREDOXIN_CXXC", "C-x(2)-C", "Redox-active CXXC disulfide center"),
    ("PS00079", "MULTICOPPER_OXIDASE_1", "H-C-H-x(3)-H-x(3)-[AG]-[LM]", "Multicopper oxidase (laccase) Cu-binding signature"),
    ("LB_HXH_CU", "MCO_HXH_HISTIDINE_MOTIF", "H-x-H", "Tandem histidine copper-coordination triad motif"),
    ("PS00120", "LIPASE_SER", "[LIV]-{KG}-[LIVFY]-[LIVMST]-G-[HYWV]-S-{YAG}-G-[GSTAC]", "Lipase / serine-hydrolase catalytic triad Ser"),
    ("LB_HIS_TAG", "POLYHIS_6X_TAG", "H(6)", "Hexahistidine affinity purification tag"),
]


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


def prosite_to_regex(pattern: str) -> str:
    """Translate PROSITE notation (e.g. 'N-{P}-[ST]-x(2)>') into a Python regex string."""
    s = pattern.strip()
    if not s:
        raise ValueError("Pattern cannot be empty.")
    # If user entered a raw regex with regex-only markers and no PROSITE '-' separators, compile directly
    if "-" not in s and any(ch in s for ch in ("\\", "^", "+", "?", "|", ".")):
        re.compile(s)
        return s

    out: list[str] = []
    if s.startswith("<"):
        out.append("^")
        s = s[1:]
    end_anchor = s.endswith(">")
    if end_anchor:
        s = s[:-1]

    for tok in s.split("-"):
        tok = tok.strip()
        if not tok:
            continue
        m_rep = re.match(r"^(.+?)\((\d+)(?:,(\d+))?\)$", tok)
        if m_rep:
            core = m_rep.group(1)
            q = f"{{{m_rep.group(2)},{m_rep.group(3)}}}" if m_rep.group(3) else f"{{{m_rep.group(2)}}}"
        else:
            core = tok
            q = ""

        c_low = core.lower()
        if c_low == "x":
            piece = "[A-Z]"
        elif core.startswith("[") and core.endswith("]"):
            piece = f"[{core[1:-1].upper()}]"
        elif core.startswith("{") and core.endswith("}"):
            piece = f"[^{core[1:-1].upper()}]"
        elif core.isalpha():
            piece = core.upper()
        else:
            raise ValueError(f"Unsupported PROSITE token {tok!r} in pattern {pattern!r}.")
        out.append(f"{piece}{q}")

    if end_anchor:
        out.append("$")
    regex_str = "".join(out)
    re.compile(regex_str)
    return regex_str


def scan_sequences(
    records: list[tuple[str, str]],
    use_builtin: bool = True,
    custom_pattern: str = "",
    custom_name: str = "Custom_Motif",
) -> list[dict[str, Any]]:
    motifs: list[tuple[str, str, re.Pattern[str], str]] = []
    if use_builtin:
        for acc, name, pat, desc in BUILTIN_MOTIFS:
            motifs.append((acc, name, re.compile(prosite_to_regex(pat)), desc))
    if custom_pattern.strip():
        rx = re.compile(prosite_to_regex(custom_pattern))
        motifs.append(("CUSTOM", custom_name.strip() or "Custom_Motif", rx, f"User pattern: {custom_pattern.strip()}"))

    hits: list[dict[str, Any]] = []
    for hdr, seq_raw in records:
        sid = hdr.split()[0]
        seq = "".join(ch for ch in seq_raw.upper() if ch.isalpha())
        for acc, name, rx, desc in motifs:
            for m in rx.finditer(seq):
                hits.append(
                    {
                        "sequence_id": sid,
                        "motif_id": acc,
                        "motif_name": name,
                        "start_aa": m.start() + 1,
                        "end_aa": m.end(),
                        "matched_sequence": m.group(0),
                        "description": desc,
                    }
                )
    return hits


def main() -> int:
    parser = argparse.ArgumentParser(description="Scan proteins for PROSITE and functional motifs.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--table-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--use-builtin", default="true")
    parser.add_argument("--custom-pattern", default="")
    parser.add_argument("--custom-name", default="Custom_Motif")
    args = parser.parse_args()

    records = parse_fasta(args.in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise RuntimeError(f"No protein sequences found in '{args.in_path}'.")

    use_builtin = str(args.use_builtin).strip().lower() in ("true", "1", "yes", "on")
    hits = scan_sequences(records, use_builtin=use_builtin, custom_pattern=args.custom_pattern, custom_name=args.custom_name)

    for p in (args.table_out, args.summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with args.table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sequence_id", "motif_id", "motif_name", "start_aa", "end_aa", "matched_sequence", "description"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(hits)

    by_motif: dict[str, int] = {}
    for h in hits:
        by_motif[h["motif_name"]] = by_motif.get(h["motif_name"], 0) + 1
    summary = {"sequences_scanned": len(records), "total_hits": len(hits), "hits_by_motif": by_motif}
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"motif-scan found {len(hits)} motif match(es) across {len(records)} protein(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
