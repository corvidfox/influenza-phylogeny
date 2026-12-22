"""
/sequences/alignment/validation.py

Backend-independent multiple sequence alignment validation.

Ensures alignments preserve sequence identity and biological content,
regardless of the alignment algorithm used.
"""

from collections.abc import Sequence, Iterator
from typing import cast

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord


def validate_alignment(
    alignment: MultipleSeqAlignment,
    original_sequences: Sequence[SeqRecord],
) -> MultipleSeqAlignment:
    """
    Validate the structural and biological integrity of an alignment.

    Parameters
    ----------
    alignment : MultipleSeqAlignment
        Alignment produced by a supported backend.
    original_sequences : Sequence[SeqRecord]
        Original, unaligned biological sequences supplied to the backend.

    Returns
    -------
    MultipleSeqAlignment
        The validated alignment, unchanged.

    Raises
    ------
    TypeError
        If alignment is not a MultipleSeqAlignment.
    ValueError
        If the alignment is empty, contains zero-length sequences,
        has inconsistent sequence lengths, contains missing, duplicate,
        or unexpected identifiers, or alters original sequence residues.

    Notes
    -----
    Validation is independent of the alignment algorithm.

    Alignment gaps ("-") are removed before comparing aligned residues
    with the corresponding original sequence.

    Comparisons are case-insensitive to accommodate backend-specific
    capitalization.

    Record ordering may differ from the original input. Ordering is
    restored separately by the public alignment wrapper.

    This function does not modify the alignment or original sequences.
    """

    # --------------------------------------------------------
    # Validate alignment type and presence
    # --------------------------------------------------------

    if not isinstance(alignment, MultipleSeqAlignment):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError(
            "alignment must be a Biopython MultipleSeqAlignment."
        )

    if len(alignment) == 0:
        raise ValueError("Alignment contains no sequence records.")

    if not original_sequences:
        raise ValueError("Original sequence collection is empty.")

    aligned_records: list[SeqRecord] = list(
        cast(Iterator[SeqRecord], iter(alignment))
    )

    # --------------------------------------------------------
    # Validate alignment dimensions
    # --------------------------------------------------------

    aligned_lengths: set[int] = set()

    for record in aligned_records:

        if record.seq is None:
            raise ValueError(
                f"Aligned record {record.id!r} has no sequence."
            )

        aligned_lengths.add(len(record.seq))

    if len(aligned_lengths) != 1:
        raise ValueError(
            "Aligned sequences have inconsistent lengths."
        )

    alignment_length = next(iter(aligned_lengths))

    if alignment_length == 0:
        raise ValueError(
            "Alignment contains zero-length sequences."
        )

    # --------------------------------------------------------
    # Validate identifiers
    # --------------------------------------------------------

    expected_ids: list[str] = []

    for record in original_sequences:

        sequence_id = record.id

        if sequence_id is None or not sequence_id.strip():
            raise ValueError(
                "Original sequence contains a missing or empty identifier."
            )

        if any(char.isspace() for char in sequence_id):
            raise ValueError(
                f"Original sequence identifier contains whitespace: "
                f"{sequence_id!r}."
            )

        expected_ids.append(sequence_id)

    aligned_ids: list[str] = []

    for record in aligned_records:

        sequence_id = record.id

        if sequence_id is None or not sequence_id.strip():
            raise ValueError(
                "Alignment contains a missing or empty identifier."
            )

        if any(char.isspace() for char in sequence_id):
            raise ValueError(
                f"Aligned sequence identifier contains whitespace: "
                f"{sequence_id!r}."
            )

        aligned_ids.append(sequence_id)

    if len(expected_ids) != len(set(expected_ids)):
        raise ValueError(
            "Original sequences contain duplicate identifiers."
        )

    if len(aligned_ids) != len(set(aligned_ids)):
        raise ValueError(
            "Alignment contains duplicate identifiers."
        )

    expected_set = set(expected_ids)
    aligned_set = set(aligned_ids)

    missing_ids = expected_set - aligned_set
    unexpected_ids = aligned_set - expected_set

    if missing_ids:
        raise ValueError(
            "Alignment is missing expected sequences: "
            + ", ".join(sorted(missing_ids))
        )

    if unexpected_ids:
        raise ValueError(
            "Alignment contains unexpected sequences: "
            + ", ".join(sorted(unexpected_ids))
        )

    # --------------------------------------------------------
    # Validate biological residue preservation
    # --------------------------------------------------------

    original_map: dict[str, str] = dict(
        zip(
            expected_ids,
            (str(record.seq).upper() for record in original_sequences),
        )
    )

    for record in aligned_records:

        if record.id is None:
            raise ValueError(
                "Alignment contains a record without an identifier."
            )

        aligned_residues = str(record.seq).replace("-", "").upper()

        original_residues = original_map[record.id]

        if aligned_residues != original_residues:
            raise ValueError(
                f"Aligned sequence {record.id!r} does not preserve "
                "the original biological residues."
            )

    return alignment