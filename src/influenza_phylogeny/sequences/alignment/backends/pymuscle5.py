"""
/sequences/alignment/backend/pymuscle5.py

pyMUSCLE5 backend for multiple sequence PROTEIN alignment.

Converts Biopython sequence records to pyMUSCLE5 objects, executes
protein alignment, and returns a standardized Biopython alignment.

Mote: As of 2026-12-22, pyMUSCLE5 only facilitates protein alignment.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from collections.abc import Sequence
from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    import pymuscle5

def _to_pymuscle_sequences(
    sequences: Sequence[SeqRecord],
) -> list[pymuscle5.Sequence]:
    """Convert Biopython records into pyMUSCLE5 sequence objects."""

    import pymuscle5

    muscle_sequences: list[pymuscle5.Sequence] = []

    for record in sequences:

        sequence_id = record.id
        sequence_data = record.seq

        if sequence_id is None or not sequence_id.strip():
            raise ValueError(
                "Cannot align a sequence with a missing or empty identifier."
            )

        if sequence_data is None:
            raise ValueError(
                f"Sequence {sequence_id!r} has no biological sequence."
            )

        muscle_sequences.append(
            pymuscle5.Sequence(
                sequence_id.encode("utf-8"),
                bytes(sequence_data),
            )
        )

    return muscle_sequences

def _from_pymuscle_alignment(
    alignment: pymuscle5.Alignment,
) -> MultipleSeqAlignment:
    """Convert pyMUSCLE5 output into a standardized Biopython alignment."""

    records: list[SeqRecord] = []

    for sequence in alignment.sequences:

        identifier: str = sequence.name.decode("utf-8")
        aligned_sequence: str = sequence.sequence.decode("utf-8")

        # Normalize backend-specific gap representations.
        aligned_sequence = aligned_sequence.replace(".", "-")

        records.append(
            SeqRecord(
                Seq(aligned_sequence),
                id=identifier,
                description="",
            )
        )

    return MultipleSeqAlignment(records)

def align(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> MultipleSeqAlignment:
    """
    Align protein sequences using pyMUSCLE5.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Unaligned biological sequences.
    sequence_type : {"nucleotide", "protein"}
        Biological sequence type. Only protein alignment is supported.

    Returns
    -------
    MultipleSeqAlignment
        Aligned sequences in standardized Biopython format.

    Raises
    ------
    ValueError
        If nucleotide alignment is requested.

    Notes
    -----
    pyMUSCLE5 uses an amino-acid alphabet internally and does not expose
    nucleotide-specific alignment configuration.

    The backend may exhibit reproducibility differences due to internal
    random number generation.
    """

    if sequence_type != "protein":
        raise ValueError(
            "The pyMUSCLE5 backend supports protein alignment only. "
            "Use a nucleotide-compatible backend for nucleotide sequences."
        )

    import pymuscle5 # pyright: ignore[reportMissingTypeStubs]

    muscle_sequences = _to_pymuscle_sequences(sequences)

    aligner = pymuscle5.Aligner()

    muscle_alignment = aligner.align(muscle_sequences)

    return _from_pymuscle_alignment(muscle_alignment)
