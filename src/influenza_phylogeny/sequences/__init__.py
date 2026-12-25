"""
/sequences/

Sequence acquisition, validation, and alignment utilities.

Provides tools for accession metadata handling, NCBI Entrez retrieval,
FASTA processing, and multiple sequence alignment.
"""

# Accession metadata and NCBI retrieval
from .accessions import (
    ACCESSION_CSV_COLUMNS,
    create_accession_template,
    fetch_sequences,
    read_accession_csv,
    validate_accessions,
)

# FASTA I/O, validation, and diagnostics
from .fasta import (
    SEQUENCE_SUMMARY_COLUMNS,
    SequenceSummary,
    read_fasta,
    write_fasta,
    validate_sequences,
    summarize_sequences,
    write_sequence_summary,
)

# Metadata utilities
from .metadata import (
    reconcile_metadata,
    enrich_metadata,
    write_metadata_csv,
    read_metadata_csv,
    apply_review_csv,
    fetch_ncbi_metadata,
)

# Multiple Sequence Alignment
from .alignment import (
    align_sequences,
    validate_alignment,
    summarize_alignment,
    )

__all__ = [
    # Accession utilities
    "ACCESSION_CSV_COLUMNS",
    "create_accession_template",
    "fetch_sequences",
    "read_accession_csv",
    "validate_accessions",
    
    # FASTA utilities
    "read_fasta",
    "write_fasta",
    "validate_sequences",

    # Sequence diagnostics
    "SequenceSummary",
    "SEQUENCE_SUMMARY_COLUMNS",
    "summarize_sequences",
    "write_sequence_summary",

    # Metadata utilities
    "reconcile_metadata",
    "enrich_metadata",
    "write_metadata_csv",
    "read_metadata_csv",
    "apply_review_csv",
    "fetch_ncbi_metadata",

    # Sequence Alignment
    "align_sequences",
    "validate_alignment",
    "summarize_alignment",
]