# sequences/alignment/validation.py
# RESPONSIBILITIES: Multiple sequence alignment (Validation)
# Should NOT handle: Tree construction, plotting; Accessions and FASTA separate

# DEPENDENCIES
from pathlib import Path
from typing import Literal, cast
from collections.abc import Collection, Sequence

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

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