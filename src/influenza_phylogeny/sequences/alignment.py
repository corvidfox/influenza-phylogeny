# sequences/accessions.py
# RESPONSIBILITIES: Multiple sequence alignment
# Should NOT handle: Tree construction, plotting; Accessions and FASTA separate

# DEPENDENCIES
from pathlib import Path
from typing import Literal, cast
from collections.abc import Collection, Sequence

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

def align_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
    backend: Literal["pymuscle5", "muscle_cli"] = "pymuscle5", # stretch goal -- allow either, but building for pymuscle5 at first
    muscle_executable: str | Path = "muscle",
) -> MultipleSeqAlignment:
    # Perform multiple sequence alignment
    # Input: Sequence records, MUSCLE configuration
    # Output: MultipleSeqAlignment

    # Wrapper, not a re-implementation!

    # PREPARE MUSCLE-COMPATIBLE INPUT
    # EXECUTE THE ALIGNMENT
    # DETECT EXECUTION FAILURES
    # PARSE THE RESULTING ALIGNMENT
    # VERIFY THAT THE EXPECTED SEQUENCES ARE REPRESENTED
    # RETURN ALIGNMENT

    # Placeholder
    raise NotImplementedError

def validate_alignment(
    alignment: MultipleSeqAlignment,
    expected_ids: Collection[str],
) -> MultipleSeqAlignment:
    # Verify output from MUSCLE is suitable for downstream analyses
    # Input: MultipleSeqAlignment, list of expected IDs
    # Output: Validated MultipleSeqAlignment

    # ALL ALIGNED SEQUENCES ARE OF EQUAL LENGTH
    # EXPECTED SEQUENCE IDENTIFIERS ARE PRESENT
    # NO UNEXPECTED RECORDS INTRODUCED
    # NO RECORDS LOST
    # ALIGNMENT IS NONEMPTY

    # Placeholder
    raise NotImplementedError


def _align_pymuscle5(
    sequences: Sequence[SeqRecord],
) -> MultipleSeqAlignment:
    """Run alignment using the pymuscle5 Python bindings."""
    raise NotImplementedError

# STRETCH GOAL FUNCTION~~~
def _align_muscle_cli(
    sequences: Sequence[SeqRecord],
    executable: str | Path,
) -> MultipleSeqAlignment:
    """Run alignment using an external MUSCLE executable."""
    raise NotImplementedError