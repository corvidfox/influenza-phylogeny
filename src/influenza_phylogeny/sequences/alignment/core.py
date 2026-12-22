# sequences/alignment/core.py
# RESPONSIBILITIES: Multiple sequence alignment (Wrapper)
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