"""Alignment trimming wrapper supporting standard trimAl modes or reference-protein column anchoring."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_hdr: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_hdr is not None:
                records.append((cur_hdr, "".join(chunks)))
            cur_hdr = s[1:].strip() or f"seq_{len(records) + 1}"
            chunks = []
        elif cur_hdr is not None:
            chunks.append(s)
    if cur_hdr is not None:
        records.append((cur_hdr, "".join(chunks)))
    return records


def _ungapped(seq: str) -> str:
    return "".join(ch for ch in seq.upper() if ch not in ("-", ".", " ", "*"))


def _nw_align(seq_a: str, seq_b: str) -> tuple[str, str]:
    """Global Needleman-Wunsch alignment for inserting a reference sequence onto its closest MSA homolog."""
    n, m = len(seq_a), len(seq_b)
    gap = -2
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap
    for j in range(1, m + 1):
        dp[0][j] = j * gap
    for i in range(1, n + 1):
        ai = seq_a[i - 1]
        row = dp[i]
        prev = dp[i - 1]
        for j in range(1, m + 1):
            sub = 2 if ai == seq_b[j - 1] else -1
            diag = prev[j - 1] + sub
            up = prev[j] + gap
            left = row[j - 1] + gap
            row[j] = diag if diag >= up and diag >= left else (up if up >= left else left)

    out_a: list[str] = []
    out_b: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            sub = 2 if seq_a[i - 1] == seq_b[j - 1] else -1
            if dp[i][j] == dp[i - 1][j - 1] + sub:
                out_a.append(seq_a[i - 1])
                out_b.append(seq_b[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            out_a.append(seq_a[i - 1])
            out_b.append("-")
            i -= 1
        else:
            out_a.append("-")
            out_b.append(seq_b[j - 1])
            j -= 1
    out_a.reverse()
    out_b.reverse()
    return "".join(out_a), "".join(out_b)


def _thread_reference_onto_msa(
    records: list[tuple[str, str]],
    ref_hdr: str,
    ref_ug: str,
) -> list[tuple[str, str]]:
    """Thread missing reference protein onto best MSA homolog so all reference positions stay exact."""
    k = 5
    ref_kmers = {ref_ug[i : i + k] for i in range(max(0, len(ref_ug) - k + 1))}
    best_idx = 0
    best_score = -1.0
    for idx, (_, seq) in enumerate(records):
        ug = _ungapped(seq)
        if len(ug) < k or not ref_kmers:
            score = 0.0
        else:
            ug_kmers = {ug[i : i + k] for i in range(len(ug) - k + 1)}
            score = len(ref_kmers & ug_kmers) / max(1, min(len(ref_kmers), len(ug_kmers)))
        if score > best_score:
            best_score = score
            best_idx = idx

    template_aligned = records[best_idx][1]
    template_cols = [c for c, ch in enumerate(template_aligned) if ch not in ("-", ".", " ", "*")]
    template_ug = "".join(template_aligned[c].upper() for c in template_cols)
    aln_ref, aln_tpl = _nw_align(ref_ug, template_ug)

    # Walk aligned pairs and project into MSA columns (inserting gap columns for ref-only insertions)
    max_w = max(len(s) for _, s in records)
    padded_records = [(h, s if len(s) >= max_w else s + "-" * (max_w - len(s))) for h, s in records]

    # Map each column index `c` in 0..max_w-1 to either char at match, '-' before, or insertion list
    col_ref: list[str] = ["-"] * max_w
    ins_after: dict[int, list[str]] = {}
    t_ptr = 0
    last_col = -1
    for rc, tc in zip(aln_ref, aln_tpl):
        if tc != "-":
            col = template_cols[t_ptr]
            t_ptr += 1
            col_ref[col] = rc
            last_col = col
        else:
            ins_after.setdefault(last_col, []).append(rc)

    new_records: list[tuple[str, str]] = []
    ref_out: list[str] = []
    if -1 in ins_after:
        ref_out.extend(ins_after[-1])
    for c in range(max_w):
        ref_out.append(col_ref[c])
        if c in ins_after:
            ref_out.extend(ins_after[c])
    new_records.append((ref_hdr, "".join(ref_out)))

    for h, s in padded_records:
        row_out: list[str] = []
        if -1 in ins_after:
            row_out.extend("-" * len(ins_after[-1]))
        for c in range(max_w):
            row_out.append(s[c])
            if c in ins_after:
                row_out.extend("-" * len(ins_after[c]))
        new_records.append((h, "".join(row_out)))
    return new_records


def _resolve_reference_index(
    records: list[tuple[str, str]],
    reference_file: str,
    reference_id: str,
) -> tuple[int, list[tuple[str, str]]]:
    if reference_file.strip():
        ref_path = Path(reference_file.strip())
        if ref_path.is_file():
            ref_recs = _parse_fasta(ref_path.read_text(encoding="utf-8", errors="replace"))
            if not ref_recs:
                raise ValueError(f"Reference FASTA file '{ref_path}' contains no sequences.")
            ref_hdr, ref_raw_seq = ref_recs[0]
            ref_tok = ref_hdr.split()[0].lower()
            ref_ug = _ungapped(ref_raw_seq)

            # 1. Exact ID or token match
            for idx, (hdr, _) in enumerate(records):
                tok = hdr.split()[0].lower()
                if tok == ref_tok or ref_tok in tok or tok in ref_tok:
                    return idx, records

            # 2. Exact ungapped sequence match or containment
            for idx, (_, seq) in enumerate(records):
                msa_ug = _ungapped(seq)
                if msa_ug == ref_ug or (ref_ug and (ref_ug in msa_ug or msa_ug in ref_ug)):
                    return idx, records

            # 3. Thread missing reference sequence cleanly onto best homolog in MSA
            if ref_ug:
                return 0, _thread_reference_onto_msa(records, ref_hdr, ref_ug)

            raise ValueError(
                f"Could not find wired reference sequence '{ref_hdr.split()[0]}' inside the alignment."
            )

    if reference_id.strip():
        needle = reference_id.strip().lower()
        for idx, (hdr, _) in enumerate(records):
            if needle in hdr.lower():
                return idx, records
        raise ValueError(f"No sequence header matching reference_id={reference_id!r} found in alignment.")

    return 0, records


def trim_to_reference_fasta(
    in_path: Path,
    out_path: Path,
    reference_file: str = "",
    reference_id: str = "",
) -> dict[str, int | str]:
    """Keep only alignment columns where the reference protein is non-gap."""
    records = _parse_fasta(in_path.read_text(encoding="utf-8", errors="replace"))
    if not records:
        raise ValueError(f"Alignment file {in_path} contains no FASTA records.")

    ref_idx, records = _resolve_reference_index(records, reference_file, reference_id)
    ref_hdr, ref_seq = records[ref_idx]
    keep_cols = [i for i, ch in enumerate(ref_seq) if ch not in ("-", ".", " ")]
    if not keep_cols:
        raise ValueError(f"Reference sequence '{ref_hdr}' has zero non-gap columns.")

    max_width = max(len(s) for _, s in records)
    out_lines: list[str] = []
    for hdr, seq in records:
        padded = seq if len(seq) >= max_width else seq + "-" * (max_width - len(seq))
        sliced = "".join(padded[c] for c in keep_cols)
        out_lines.append(f">{hdr}")
        for pos in range(0, len(sliced), 80):
            out_lines.append(sliced[pos : pos + 80])

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return {
        "reference": ref_hdr.split()[0],
        "kept_columns": len(keep_cols),
        "total_columns": len(ref_seq),
        "sequences": len(records),
    }


def _normalize_argv(raw_argv: list[str]) -> list[str]:
    """Attach hyphen-prefixed values (e.g. -automated1) directly to --mode= so argparse keeps them as values."""
    normalized: list[str] = []
    i = 0
    while i < len(raw_argv):
        tok = raw_argv[i]
        if tok == "--mode" and i + 1 < len(raw_argv):
            normalized.append(f"--mode={raw_argv[i + 1]}")
            i += 2
            continue
        normalized.append(tok)
        i += 1
    return normalized


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Trim MSA with trimAl or anchor columns to a reference protein.")
    parser.add_argument("--in", dest="in_path", type=Path, required=True)
    parser.add_argument("--out", dest="out_path", type=Path, required=True)
    parser.add_argument("--mode", default="-automated1")
    parser.add_argument("--trim-to-reference", default="false")
    parser.add_argument("--reference-id", default="")
    parser.add_argument("--reference-file", default="")
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(_normalize_argv(raw_argv))

    use_ref = str(args.trim_to_reference).strip().lower() in ("true", "1", "yes")
    if use_ref:
        trim_to_reference_fasta(
            args.in_path,
            args.out_path,
            reference_file=args.reference_file,
            reference_id=args.reference_id,
        )
        return 0

    mode_flag = args.mode if str(args.mode).startswith("-") else f"-{args.mode}"
    args.out_path.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        [
            "trimal",
            "-in",
            str(args.in_path),
            "-out",
            str(args.out_path),
            "-fasta",
            "-keepheader",
            mode_flag,
        ],
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(res.stderr.strip() or f"trimal exited with code {res.returncode}")
    if not args.out_path.is_file() or not _parse_fasta(
        args.out_path.read_text(encoding="utf-8", errors="replace")
    ):
        raise RuntimeError(
            f"trimAl ({mode_flag}) removed all alignment columns from {args.in_path.name}. "
            "Switch Trimming Preset to '-automated1' or '-gappyout', or enable 'Trim to Reference Protein'."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
