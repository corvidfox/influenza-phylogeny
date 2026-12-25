"""
/sequences/alignment/diagnostics.py

Descriptive diagnostics for multiple sequence alignments.

Summarizes alignment dimensions, gap occupancy, sequence spans, and
pairwise comparable-site overlap without modifying the alignment.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import combinations
from statistics import mean
from typing import cast, Literal

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from influenza_phylogeny.constants import (
    NUCLEOTIDE_ALPHABET,
    NUCLEOTIDE_AMBIGUITY,
    PROTEIN_ALPHABET,
    PROTEIN_AMBIGUITY,
)


@dataclass(frozen=True)
class SequenceDiagnostics:
    """Alignment occupancy statistics for one sequence."""

    identifier: str
    ungapped_length: int
    gap_count: int
    gap_fraction: float
    span_start: int | None
    span_end: int | None


@dataclass(frozen=True)
class PairwiseDiagnostics:
    """Comparable-site statistics for one sequence pair."""

    first: str
    second: str
    comparable_sites: int
    overlap_fraction: float


@dataclass(frozen=True)
class AlignmentDiagnostics:
    """Descriptive summary of a multiple sequence alignment."""

    sequence_count: int
    column_count: int
    mean_gap_fraction: float
    minimum_comparable_sites: int
    maximum_comparable_sites: int
    mean_comparable_sites: float
    zero_overlap_pairs: int
    sequences: tuple[SequenceDiagnostics, ...]
    pairs: tuple[PairwiseDiagnostics, ...]


def summarize_alignment(
    alignment: MultipleSeqAlignment,
    *,
    sequence_type: Literal["nucleotide", "protein"],
) -> AlignmentDiagnostics:
    """Calculate descriptive alignment and pairwise overlap statistics.

    Parameters
    ----------
    alignment : MultipleSeqAlignment
        Alignment to summarize.
    sequence_type : {"nucleotide", "protein"}
        Expected biological sequence type.

    Returns
    -------
    AlignmentDiagnostics
        Immutable summary containing alignment-level, sequence-level,
        and pairwise overlap statistics.

    Notes
    -----
    Gaps are counted using the standard "-" character. Pairwise comparable
    sites require both sequences to contain a character in ``alphabet``.
    Ambiguous residues are excluded from comparable-site counts.

    These statistics describe alignment occupancy and overlap; they do
    not independently establish biological alignment accuracy.
    """

    match sequence_type:
        case "nucleotide":
            canonical = NUCLEOTIDE_ALPHABET - NUCLEOTIDE_AMBIGUITY - {"U"}
        case "protein":
            canonical = PROTEIN_ALPHABET - PROTEIN_AMBIGUITY
        case _:
            raise ValueError(
                "sequence_type must be 'nucleotide' or 'protein'."
            )

    if not isinstance(alignment, MultipleSeqAlignment):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("alignment must be a MultipleSeqAlignment.")

    records = list(cast(Iterator[SeqRecord], iter(alignment)))

    if not records:
        raise ValueError("Cannot summarize an empty alignment.")

    strings = [str(record.seq).upper() for record in records]
    columns = len(strings[0])

    if columns == 0:
        raise ValueError("Cannot summarize a zero-length alignment.")

    if any(len(seq) != columns for seq in strings):
        raise ValueError("Aligned sequences have inconsistent lengths.")

    sequence_stats: list[SequenceDiagnostics] = []

    for record, seq in zip(records, strings, strict=True):
        gap_count = seq.count("-")
        occupied = [
            index
            for index, residue in enumerate(seq)
            if residue != "-"
        ]

        sequence_stats.append(
            SequenceDiagnostics(
                identifier=cast(str, record.id),
                ungapped_length=columns - gap_count,
                gap_count=gap_count,
                gap_fraction=gap_count / columns,
                span_start=occupied[0] if occupied else None,
                span_end=occupied[-1] + 1 if occupied else None,
            )
        )

    pair_stats: list[PairwiseDiagnostics] = []

    for (first_record, first_seq), (second_record, second_seq) in combinations(
        zip(records, strings, strict=True),
        2,
    ):
        comparable = sum(
            first in canonical and second in canonical
            for first, second in zip(first_seq, second_seq, strict=True)
        )

        pair_stats.append(
            PairwiseDiagnostics(
                first=cast(str, first_record.id),
                second=cast(str, second_record.id),
                comparable_sites=comparable,
                overlap_fraction=comparable / columns,
            )
        )

    overlaps = [pair.comparable_sites for pair in pair_stats]

    return AlignmentDiagnostics(
        sequence_count=len(records),
        column_count=columns,
        mean_gap_fraction=mean(
            item.gap_fraction for item in sequence_stats
        ),
        minimum_comparable_sites=min(overlaps) if overlaps else 0,
        maximum_comparable_sites=max(overlaps) if overlaps else 0,
        mean_comparable_sites=mean(overlaps) if overlaps else 0.0,
        zero_overlap_pairs=sum(value == 0 for value in overlaps),
        sequences=tuple(sequence_stats),
        pairs=tuple(pair_stats),
    )

