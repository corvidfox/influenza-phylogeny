"""
/sequences/

Sequence acquisition, validation, and alignment utilities.

Provides tools for accession metadata handling, NCBI Entrez retrieval,
FASTA processing, and multiple sequence alignment.
"""

from .accessions import (
    ACCESSION_CSV_COLUMNS,
    create_accession_template,
    fetch_sequences,
    read_accession_csv,
    validate_accessions,
)

__all__ = [
    "ACCESSION_CSV_COLUMNS",
    "create_accession_template",
    "fetch_sequences",
    "read_accession_csv",
    "validate_accessions",
]