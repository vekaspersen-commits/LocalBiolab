#!/usr/bin/env python3
"""Stage an existing local file into a LocalBiolab pipeline port with type auto-detection."""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import tarfile
from pathlib import Path

FILE_TYPE_TO_PORT: dict[str, str] = {
    "auto": "bio.any",
    "table_tsv": "table.tsv",
    "table_csv": "table.csv",
    "protein_fasta": "sequence.protein.fasta",
    "dna_fasta": "sequence.dna.fasta",
    "msa_fasta": "alignment.msa.fasta",
    "stockholm": "alignment.stockholm",
    "genbank": "sequence.genbank",
    "structure_pdb": "structure.pdb",
    "structure_mmcif": "structure.mmcif",
    "structure_pdbqt": "structure.pdbqt",
    "ligand_sdf": "ligand.sdf",
    "ligand_mol2": "ligand.mol2",
    "ligand_pdbqt": "ligand.pdbqt",
    "md_ligand_bundle": "md.ligand_bundle",
    "md_system_bundle": "md.system_bundle",
    "md_trajectory_bundle": "md.trajectory_bundle",
    "profile_hmm": "profile.hmm",
    "reads_fastq": "reads.fastq",
    "reads_sam": "reads.sam",
    "reads_bam": "reads.bam",
    "variants_vcf": "variants.vcf",
    "report_json": "report.json",
    "report_html": "report.html",
    "image_png": "image.png",
}

_WIN_DRIVE_RE = re.compile(r"^([A-Za-z]):[\\/](.*)$")
_WSL_UNC_RE = re.compile(
    r"^(?:\\\\|//)(?:wsl\.localhost|wsl\$)[\\/][^\\/]+(?:[\\/](.*))?$",
    re.IGNORECASE,
)
_MNT_DRIVE_RE = re.compile(r"^/mnt/([a-zA-Z])(?:/(.*))?$")
_DNA_CHARS = set("ACGUTNacgutn")


def strip_wrapping_quotes(raw: str) -> str:
    """Trim whitespace and matching outer quotes (e.g. Windows Copy as path)."""
    text = raw.strip()
    if len(text) >= 2 and (
        (text[0] == '"' and text[-1] == '"') or (text[0] == "'" and text[-1] == "'")
    ):
        return text[1:-1].strip()
    return text


def translate_path_for_host(raw: str, is_windows: bool | None = None) -> str:
    """Convert between Windows drive paths and WSL /mnt/<drive> paths."""
    cleaned = strip_wrapping_quotes(raw)
    if not cleaned:
        return ""
    target_windows = (os.name == "nt") if is_windows is None else is_windows
    if not target_windows:
        m_wsl = _WSL_UNC_RE.match(cleaned)
        if m_wsl:
            rest = (m_wsl.group(1) or "").replace("\\", "/").lstrip("/")
            return f"/{rest}" if rest else "/"
        m = _WIN_DRIVE_RE.match(cleaned)
        if m:
            drive = m.group(1).lower()
            rest = m.group(2).replace("\\", "/").lstrip("/")
            return f"/mnt/{drive}/{rest}" if rest else f"/mnt/{drive}"
    else:
        m = _MNT_DRIVE_RE.match(cleaned)
        if m:
            drive = m.group(1).upper()
            rest = (m.group(2) or "").replace("/", "\\").lstrip("\\")
            return f"{drive}:\\{rest}" if rest else f"{drive}:\\"
    return cleaned


def resolve_input_path(raw_path: str) -> Path:
    """Resolve user-entered Linux or Windows path to an existing readable local file."""
    cleaned = strip_wrapping_quotes(raw_path)
    if not cleaned:
        raise ValueError(
            "No file path provided. Select a file with 'Browse...' or paste a path in 'Local File Path'."
        )
    direct = Path(cleaned).expanduser()
    if direct.exists():
        return direct

    translated_str = translate_path_for_host(cleaned)
    translated = Path(translated_str).expanduser()
    if translated.exists():
        return translated

    raise FileNotFoundError(
        f"Imported file not found: {cleaned}"
        + (f" (also checked {translated_str})" if translated_str != cleaned else "")
    )


def _sniff_fasta_variant(text: str, ext_hint: str) -> str:
    """Classify FASTA content as msa_fasta, dna_fasta, or protein_fasta."""
    complete_lengths: list[int] = []
    partial_len = 0
    in_record = False
    has_gaps = False
    alpha_total = 0
    dna_total = 0

    lines = text.splitlines()
    for idx, line in enumerate(lines):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            if in_record:
                complete_lengths.append(partial_len)
            in_record = True
            partial_len = 0
            continue
        if not in_record:
            continue
        for ch in stripped:
            if ch in "-.":
                has_gaps = True
                partial_len += 1
            elif ch.isalpha():
                alpha_total += 1
                if ch in _DNA_CHARS:
                    dna_total += 1
                partial_len += 1
            elif ch == "*":
                partial_len += 1
        # If this is the last line and head likely didn't cut mid-record cleanly, don't force complete_lengths unless file is short
        if idx == len(lines) - 1 and partial_len > 0 and len(text.encode("utf-8", errors="ignore")) < 32768:
            complete_lengths.append(partial_len)

    if has_gaps:
        return "msa_fasta"
    if len(complete_lengths) >= 3 and min(complete_lengths) >= 15 and len(set(complete_lengths)) == 1:
        return "msa_fasta"

    if ext_hint in {".faa"}:
        return "protein_fasta"
    if ext_hint in {".fna", ".ffn"}:
        return "dna_fasta"
    if alpha_total >= 8 and (dna_total / alpha_total) >= 0.90:
        return "dna_fasta"
    return "protein_fasta"


def detect_bio_file_type_from_bytes(filename: str, head: bytes) -> str:
    """Infer LocalBiolab file_type key from filename extension and up to 32 KB of header bytes."""
    lower_name = filename.lower()
    ext = Path(filename).suffix.lower()
    if head.startswith(b"\x89PNG\r\n\x1a\n") or ext == ".png":
        return "image_png"
    if ext in {".fastq", ".fq"} or lower_name.endswith((".fastq.gz", ".fq.gz")):
        return "reads_fastq"
    if ext == ".bam":
        return "reads_bam"
    if ext in {".vcf", ".bcf"} or lower_name.endswith(".vcf.gz"):
        return "variants_vcf"
    if ext == ".sam":
        return "reads_sam"
    if lower_name.endswith((".tar.gz", ".tgz")):
        if "traj" in lower_name or "md_" in lower_name:
            return "md_trajectory_bundle"
        if "system" in lower_name or "solv" in lower_name:
            return "md_system_bundle"
        if "lig" in lower_name:
            return "md_ligand_bundle"
        return "md_trajectory_bundle"
    if ext in {".html", ".htm"}:
        return "report_html"

    text = head.decode("utf-8", errors="replace")
    stripped = text.lstrip()
    upper_head = stripped[:4096].upper()

    if stripped.startswith("##fileformat=VCF"):
        return "variants_vcf"
    if stripped.startswith(("@HD\t", "@SQ\t")):
        return "reads_sam"

    if stripped.startswith("# STOCKHOLM") or ext in {".sto", ".stk"}:
        return "stockholm"
    if stripped.startswith("HMMER3/") or ext == ".hmm":
        return "profile_hmm"
    if "@<TRIPOS>MOLECULE" in text or ext == ".mol2":
        return "ligand_mol2"
    if ext in {".sdf", ".mol"} or ("M  END" in text and ("V2000" in text or "V3000" in text or "$$$$" in text)):
        return "ligand_sdf"
    if ext == ".pdbqt":
        for line in text.splitlines():
            tag = line.strip().split(None, 1)[0] if line.strip() else ""
            if tag in {"ROOT", "BRANCH", "TORSDOF"}:
                return "ligand_pdbqt"
        return "structure_pdbqt"
    if ext in {".cif", ".mmcif"} or ("data_" in stripped[:256] and "_atom_site." in text):
        return "structure_mmcif"
    if ext in {".pdb", ".ent"}:
        return "structure_pdb"
    if stripped.startswith("LOCUS ") or ext in {".gb", ".gbk", ".genbank"}:
        return "genbank"

    if ext in {".afa", ".aln", ".a3m"}:
        return "msa_fasta"
    if ext in {".fa", ".fasta", ".fas", ".faa", ".fna", ".ffn", ".seq"} or stripped.startswith(">"):
        return _sniff_fasta_variant(text, ext)

    if ext in {".tsv", ".tab"}:
        return "table_tsv"
    if ext == ".csv":
        return "table_csv"
    if ext == ".json":
        return "report_json"

    # Generic fallback sniffing for .txt / .dat / extensionless files
    if any(line.startswith(("ATOM  ", "HETATM", "HEADER", "CRYST1")) for line in text.splitlines()[:25]):
        for line in text.splitlines():
            tag = line.strip().split(None, 1)[0] if line.strip() else ""
            if tag in {"ROOT", "BRANCH", "TORSDOF"}:
                return "ligand_pdbqt"
        return "structure_pdb"
    if upper_head.startswith("{") or upper_head.startswith("["):
        return "report_json"

    non_empty = [ln for ln in text.splitlines()[:10] if ln.strip()]
    if non_empty:
        if "\t" in non_empty[0]:
            return "table_tsv"
        if non_empty[0].count(",") >= 1:
            return "table_csv"

    return "table_tsv"


def detect_bio_file_type(path: Path) -> str:
    """Read up to 32 KB (or tar member names) from path and classify its LocalBiolab file_type."""
    lower_name = path.name.lower()
    if lower_name.endswith((".tar.gz", ".tgz")):
        try:
            with tarfile.open(path, "r:*") as tf:
                names = {Path(m.name).name.lower() for m in tf.getmembers()}
            if "traj_bundle_meta.json" in names or any(n.endswith((".xtc", ".trr")) for n in names):
                return "md_trajectory_bundle"
            if "system_meta.json" in names or "topol.top" in names or any(n.endswith(".tpr") for n in names):
                return "md_system_bundle"
            if "ligand.itp" in names or "ligand_atomtypes.itp" in names or "ligand.gro" in names:
                return "md_ligand_bundle"
        except Exception:
            pass
    with path.open("rb") as fh:
        head = fh.read(32768)
    return detect_bio_file_type_from_bytes(path.name, head)


def _count_text_stats(path: Path, file_type: str) -> tuple[int | None, int | None]:
    """Return (line_count, record_count) for text-based biological formats."""
    if (
        file_type in {"image_png", "reads_bam", "md_ligand_bundle", "md_system_bundle", "md_trajectory_bundle"}
        or path.suffix.lower() in {".gz", ".tgz", ".bcf", ".bam"}
    ):
        return None, None
    line_count = 0
    record_count = 0
    is_fasta = file_type in {"protein_fasta", "dna_fasta", "msa_fasta"}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line_count += 1
            if is_fasta and line.startswith(">"):
                record_count += 1
            elif file_type in {"table_tsv", "table_csv"} and line.strip():
                record_count += 1
    if file_type in {"table_tsv", "table_csv"} and record_count > 0:
        # Subtract header row when at least header + 1 data row exist
        record_count = max(0, record_count - 1) if line_count > 1 else record_count
    return line_count, (record_count if (is_fasta or file_type in {"table_tsv", "table_csv"}) else None)


def _parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def run_import(
    raw_path: str,
    selected_file_type: str,
    auto_detect: bool,
    out_path: Path,
    summary_out: Path,
) -> dict[str, object]:
    """Resolve, validate, and stage an existing local file plus its import summary JSON."""
    src_path = resolve_input_path(raw_path)
    if not src_path.is_file():
        raise ValueError(f"Imported path is not a regular file: {src_path}")
    size_bytes = src_path.stat().st_size
    if size_bytes == 0:
        raise ValueError(f"Imported file is empty (0 bytes): {src_path}")

    detected_type = detect_bio_file_type(src_path)
    if selected_file_type not in FILE_TYPE_TO_PORT:
        raise ValueError(f"Unsupported file_type '{selected_file_type}'.")

    effective_type = detected_type if (auto_detect or selected_file_type == "auto") else selected_file_type
    port_type = FILE_TYPE_TO_PORT[effective_type]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src_path, out_path)

    line_count, record_count = _count_text_stats(src_path, effective_type)
    warning: str | None = None
    if selected_file_type != "auto" and detected_type != selected_file_type:
        if auto_detect:
            warning = (
                f"Auto-detected '{detected_type}' ({FILE_TYPE_TO_PORT[detected_type]}), "
                f"overriding stale selection '{selected_file_type}'."
            )
        else:
            warning = (
                f"Manual override kept '{selected_file_type}' ({port_type}), "
                f"although content looked like '{detected_type}'."
            )

    summary: dict[str, object] = {
        "source_path": raw_path,
        "resolved_path": str(src_path),
        "filename": src_path.name,
        "staged_output": str(out_path),
        "size_bytes": size_bytes,
        "line_count": line_count,
        "record_count": record_count,
        "auto_detect_type": auto_detect,
        "detected_file_type": detected_type,
        "selected_file_type": selected_file_type,
        "effective_file_type": effective_type,
        "port_type": port_type,
        "warning": warning,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Import an existing local file into a LocalBiolab port.")
    parser.add_argument("--path", required=True, help="Local path (Linux or Windows) to import.")
    parser.add_argument("--file-type", default="table_tsv", help="Selected/detected output file_type.")
    parser.add_argument("--auto-detect", default="true", help="Whether to auto-detect type from contents.")
    parser.add_argument("--out", required=True, help="Output file path assigned by runner.")
    parser.add_argument("--summary-out", required=True, help="Summary JSON output path.")
    args = parser.parse_args()

    try:
        summary = run_import(
            raw_path=args.path,
            selected_file_type=args.file_type,
            auto_detect=_parse_bool(args.auto_detect),
            out_path=Path(args.out),
            summary_out=Path(args.summary_out),
        )
    except Exception as exc:
        print(f"[local-file-import] ERROR: {exc}", file=sys.stderr)
        return 1

    print(
        f"[local-file-import] Staged '{summary['filename']}' ({summary['size_bytes']} bytes) "
        f"as {summary['port_type']}."
    )
    if summary.get("warning"):
        print(f"[local-file-import] Note: {summary['warning']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
