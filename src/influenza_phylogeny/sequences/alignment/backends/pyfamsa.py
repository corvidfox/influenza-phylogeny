"""
/sequences/alignment/backend/pyfamsa.py

pyFAMSA backend for multiple sequence PROTEIN alignment.

Converts Biopython sequence records to pyFAMSA objects, executes
alignment, and returns a standardized Biopython alignment.

Mote: FAMSA is a protein-only alignment algorithm
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Literal

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

if TYPE_CHECKING:
    import pyfamsa


def _to_pyfamsa_sequences(
    sequences: Sequence[SeqRecord],
) -> list[pyfamsa.Sequence]:
    """Convert Biopython records into PyFAMSA sequence objects."""

    import pyfamsa

    famsa_sequences: list[pyfamsa.Sequence] = []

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

        famsa_sequences.append(
            pyfamsa.Sequence(
                sequence_id.encode("utf-8"),
                bytes(sequence_data),
            )
        )

    return famsa_sequences


def _from_pyfamsa_alignment(
    alignment: pyfamsa.Alignment,
) -> MultipleSeqAlignment:
    """Convert PyFAMSA output into a standardized Biopython alignment."""

    records: list[SeqRecord] = []

    for sequence in alignment:
        identifier: str = sequence.id.decode("utf-8")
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
    Align protein sequences using PyFAMSA.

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
    PyFAMSA uses the FAMSA2 protein alignment algorithm.

    Backend-specific configuration is intentionally deferred to keep
    the initial alignment interface consistent across implementations.
    """

    if sequence_type != "protein":
        raise ValueError(
            "The PyFAMSA backend supports protein alignment only. "
            "Use a nucleotide-compatible backend for nucleotide sequences."
        )

    import pyfamsa

    famsa_sequences = _to_pyfamsa_sequences(sequences)

    aligner = pyfamsa.Aligner()

    famsa_alignment = aligner.align(famsa_sequences)

    return _from_pyfamsa_alignment(famsa_alignment)
