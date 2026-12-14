"""Semantic biological port types and connection compatibility rules."""

from __future__ import annotations

CORE_PORT_TYPES: tuple[str, ...] = (
    "sequence.protein.fasta",
    "sequence.dna.fasta",
    "sequence.any.fasta",
    "sequence.genbank",
    "sequence.any",
    "reads.fastq",
    "reads.query.any",
    "reads.sam",
    "reads.bam",
    "reads.alignment.any",
    "variants.vcf",
    "alignment.msa.fasta",
    "alignment.stockholm",
    "alignment.any",
    "bio.any",
    "structure.pdb",
    "structure.mmcif",
    "structure.pdbqt",
    "structure.any",
    "ligand.sdf",
    "ligand.pdbqt",
    "ligand.mol2",
    "ligand.any",
    "docking.grid_fld",
    "md.ligand_bundle",
    "md.system_bundle",
    "md.trajectory_bundle",
    "profile.hmm",
    "table.tsv",
    "table.csv",
    "table.any",
    "report.json",
    "report.html",
    "image.png",
)

_CARDINALITIES = {"single", "multi"}


def is_valid_port_type(port_type: str) -> bool:
    """Return True if port_type is in the registered core biological type set."""
    return port_type in CORE_PORT_TYPES


def _types_match(src_type: str, dst_type: str) -> bool:
    if src_type == dst_type:
        return True
    if dst_type == "bio.any":
        return src_type.startswith(("sequence.", "alignment."))
    if dst_type == "sequence.any":
        return src_type.startswith("sequence.")
    if dst_type == "sequence.any.fasta":
        return src_type in ("sequence.protein.fasta", "sequence.dna.fasta")
    if dst_type == "alignment.any":
        return src_type.startswith("alignment.")
    if dst_type == "reads.alignment.any":
        return src_type in ("reads.sam", "reads.bam")
    if dst_type == "reads.query.any":
        return src_type in ("reads.fastq", "sequence.dna.fasta")
    if dst_type == "structure.any":
        return src_type.startswith("structure.")
    if dst_type == "ligand.any":
        return src_type.startswith("ligand.")
    if dst_type == "table.any":
        return src_type in ("table.tsv", "table.csv")
    return False


def is_compatible(
    src_type: str,
    dst_type: str,
    src_card: str = "single",
    dst_card: str = "multi",
) -> tuple[bool, str]:
    """Check semantic port type and cardinality compatibility between two ports."""
    if not is_valid_port_type(src_type) or not is_valid_port_type(dst_type):
        return False, f"Unknown port type in connection: {src_type!r} -> {dst_type!r}."
    if src_card not in _CARDINALITIES or dst_card not in _CARDINALITIES:
        return False, f"Invalid cardinality: {src_card!r} -> {dst_card!r}."
    if not _types_match(src_type, dst_type):
        return (
            False,
            f"Incompatible types: output '{src_type}' cannot connect to input '{dst_type}'.",
        )
    if src_card == "multi" and dst_card == "single":
        return (
            False,
            "Cardinality mismatch: multi-record output cannot feed a single-record input directly.",
        )
    return True, ""
