"""
/sequences/alignment/backend/pymuscle5.py

Multiple Sequence Alignment with pyMUSCLE5
"""

def align(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> MultipleSeqAlignment:
    """Run alignment using the pymuscle5 Python bindings."""

    # Standardize for pymuscle5 input...
    # Run pyfamsa
    # Clean up/standardize the output and return

    raise NotImplementedError

def _to_pymuscle_sequences(
    sequences: Sequence[SeqRecord],
):
    """Convert Biopython records to pyMUSCLE5 sequence objects."""

def _from_pymuscle_alignment(
    alignment,
) -> MultipleSeqAlignment:
    """Convert pyMUSCLE5 output into a Biopython alignment."""