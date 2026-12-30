"""
/sequences/alignment/core.py

Public orchestration for backend-independent multiple sequence alignment.
"""

from collections.abc import Iterator, Sequence
from typing import Literal, get_args, cast

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

from .validation import validate_alignment

AlignmentBackend = Literal["pymuscle5", "pyfamsa", "skbio", "biotite"]
SequenceType = Literal["nucleotide", "protein"]

PROTEIN_BACKENDS = Literal["pymuscle5", "pyfamsa", "skbio", "biotite"]
NUCLEOTIDE_BACKENDS = Literal["skbio", "biotite"]


def _validate_input_sequences(sequences: Sequence[SeqRecord]) -> None:
    """Check basic input integrity before invoking an alignment backend."""
    if not sequences:
        raise ValueError("No sequences were provided for alignment.")

    seen: set[str] = set()
    for record in sequences:
        identifier = record.id
        residues = record.seq

        if identifier is None or not identifier.strip():
            raise ValueError("Original sequence contains a missing or empty identifier.")
        if any(character.isspace() for character in identifier):
            raise ValueError(f"Original sequence identifier contains whitespace: {identifier!r}.")
        if identifier in seen:
            raise ValueError(f"Duplicate original sequence identifier: {identifier!r}.")
        seen.add(identifier)

        if residues is None or len(residues) == 0:
            raise ValueError(f"Original sequence {identifier!r} is empty or missing.")
        if "-" in str(residues) or "." in str(residues):
            raise ValueError(f"Original sequence {identifier!r} appears to contain alignment gaps.")


def align_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: SequenceType,
    backend: AlignmentBackend = "biotite",
) -> MultipleSeqAlignment:
    """Align sequences with a selected backend and validate the result.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Original, unaligned records with unique, whitespace-free identifiers.
    sequence_type : {"nucleotide", "protein"}
        Type of biological sequences. The scikit-bio backend supports both
        nucleotide and protein alignment; the other backends support proteins 
        only.
    backend : {"pymuscle5", "pyfamsa", "skbio", "biotite"}, default "biotite"
        Alignment implementation to use. The aligners "pyMUSCLE5" and "pyFAMSA"
        are protein-only. The aligners "skbio" and "biotite" can process 
        protein or nucleotide.

    Returns
    -------
    MultipleSeqAlignment
        Validated alignment in input order, with original record metadata.

    Raises
    ------
    ValueError
        If arguments or input records are invalid, or output fails validation.
    ImportError
        If the requested optional alignment backend is not installed.

    Notes
    -----
    The backend determines gap placement; this function does not modify residues.
    """
    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(f"Unsupported sequence type: {sequence_type!r}.")

    _validate_input_sequences(sequences)

    valid_nuc_backends = "`, `".join(get_args(NUCLEOTIDE_BACKENDS))

    match backend:
        case "pymuscle5":
            if sequence_type != "protein":
                raise ValueError(
                    f"The `{backend}` backend supports protein alignment only. "
                    "Use a configured nucleotide alignment backend: "
                    f"`{valid_nuc_backends}`."
                )
            
            from .backends.pymuscle5 import align
        case "pyfamsa":
            if sequence_type != "protein":
                raise ValueError(
                    f"The `{backend}` backend supports protein alignment only. "
                    "Use a configured nucleotide alignment backend: "
                    f"`{valid_nuc_backends}`."
                )
            
            from .backends.pyfamsa import align
        case "skbio":
            from .backends.skbio import align
        case "biotite":
            from .backends.biotite import align
        case _: # Default fall back
            raise ValueError(f"Unsupported alignment backend: {backend!r}.")

    alignment = align(sequences, sequence_type)
    validate_alignment(alignment, sequences)

    aligned_records = cast(Iterator[SeqRecord], iter(alignment))
    aligned_by_id = {record.id: record for record in aligned_records}

    # Reconstruct records in caller order without mutating input or backend output.
    ordered: list[SeqRecord] = []

    for original in sequences:
        aligned = aligned_by_id[original.id]

        aligned_sequence = aligned.seq

        if aligned_sequence is None:
            raise ValueError(
                f"Aligned sequence {original.id!r} has no biological sequence."
            )

        restored = original[:]
        restored.seq = aligned_sequence

        ordered.append(restored)

    return MultipleSeqAlignment(ordered)
