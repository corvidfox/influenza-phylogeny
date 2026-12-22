# sequences/accessions.py
# RESPONSIBILITIES: Multiple sequence alignment
# Should NOT handle: Tree construction, plotting; Accessions and FASTA separate

# DEPENDENCIES
from pathlib import Path
from typing import Literal, cast
from collections.abc import Collection, Sequence

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

AlignmentBackend = Literal[
    "pymuscle5",
    "pyfamsa",
]

def align_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
    backend: AlignmentBackend = "pyfamsa",
) -> MultipleSeqAlignment:
    """Align biological sequences using the selected backend."""
    # Perform multiple sequence alignment
    # Input: Sequence records, MUSCLE configuration
    # Output: MultipleSeqAlignment

    # Wrapper, not a re-implementation!

    # Validate input
    # Select backend 
    # Execute alignment
    # Validate output
    # RETURN ALIGNMENT

    # Placeholder
    raise NotImplementedError

def validate_alignment(
    alignment: MultipleSeqAlignment,
    original_sequences: Sequence[SeqRecord],
) -> MultipleSeqAlignment:
    # Verify output from MUSCLE is suitable for downstream analyses
    # Input: MultipleSeqAlignment, list of expected IDs
    # Output: Validated MultipleSeqAlignment

    # ALL ALIGNED SEQUENCES ARE OF EQUAL LENGTH
    # EXPECTED SEQUENCE IDENTIFIERS ARE PRESENT
    # NO UNEXPECTED RECORDS INTRODUCED
    # NO RECORDS LOST
    # ALIGNMENT IS NONEMPTY
    # ALIGNMENT INTRODUCES GAPS, NOT SILENTLY ALTER UNDERLYING STRUCTURE

    # Placeholder
    raise NotImplementedError

def _align_pyfamsa(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> MultipleSeqAlignment:
    """Run alignment using the pyfamsa Python bindings."""

    # Standardize for pyfamsa input...
    # Run pyfamsa
    # Clean up/standardize the output and return

    raise NotImplementedError

def _align_pymuscle5(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> MultipleSeqAlignment:
    """Run alignment using the pymuscle5 Python bindings."""

    # Standardize for pymuscle5 input...
    # Run pyfamsa
    # Clean up/standardize the output and return

    raise NotImplementedError
