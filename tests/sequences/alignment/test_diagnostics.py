"""
Unit tests for influenza_phylogeny.sequences.alignment.diagnostics.

Verifies alignment occupancy, canonical-site overlap, edge cases,
and preservation of caller-owned alignments.
"""

from collections.abc import Iterator
from copy import deepcopy
from typing import cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.diagnostics import (
    summarize_alignment,
)

def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic aligned sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic diagnostic test")


def make_alignment(*records: SeqRecord) -> MultipleSeqAlignment:
    """Create an alignment with Biopython's length checks."""
    return MultipleSeqAlignment(list(records))


class TestAlignmentSummary:
    """Verify alignment-level and per-sequence occupancy statistics."""

    def test_dimensions_gaps_and_spans(self) -> None:
        """Report zero-based, half-open spans and gap fractions."""
        alignment = make_alignment(
            make_record("--ACGT--", "A"),
            make_record("A-AC-T--", "B"),
            make_record("----GTAA", "C"),
        )
        summary = summarize_alignment(alignment, sequence_type="nucleotide")
        assert summary.sequence_count == 3
        assert summary.column_count == 8
        assert summary.mean_gap_fraction == pytest.approx(0.5)
        assert [(s.identifier, s.ungapped_length, s.gap_count, s.span_start, s.span_end)
                for s in summary.sequences] == [
                    ("A", 4, 4, 2, 6),
                    ("B", 4, 4, 0, 6),
                    ("C", 4, 4, 4, 8),
                ]

    def test_all_gap_sequence_has_no_span(self) -> None:
        """Represent a gap-only sequence with absent span boundaries."""
        summary = summarize_alignment(
            make_alignment(make_record("----", "A"), make_record("ACGT", "B")),
            sequence_type="nucleotide"
        )
        assert summary.sequences[0].span_start is None
        assert summary.sequences[0].span_end is None
        assert summary.sequences[0].gap_fraction == 1.0
        assert summary.zero_overlap_pairs == 1

    def test_single_sequence_has_no_pairs(self) -> None:
        """Return zero pair statistics when no comparisons exist."""
        summary = summarize_alignment(
            make_alignment(make_record("ACGT", "A")),
            sequence_type = "nucleotide"
        )
        assert summary.pairs == ()
        assert summary.minimum_comparable_sites == 0
        assert summary.maximum_comparable_sites == 0
        assert summary.mean_comparable_sites == 0.0
        assert summary.zero_overlap_pairs == 0


class TestPairwiseOverlap:
    """Verify canonical-site overlap independently of gap occupancy."""

    def test_pairwise_counts_and_aggregates(self) -> None:
        """Count comparable canonical positions for each unordered pair."""
        alignment = make_alignment(
            make_record("ACGT----", "A"),
            make_record("AC-T----", "B"),
            make_record("----ACGT", "C"),
        )
        summary = summarize_alignment(alignment, sequence_type="nucleotide")
        counts = {(p.first, p.second): p.comparable_sites for p in summary.pairs}
        assert counts == {("A", "B"): 3, ("A", "C"): 0, ("B", "C"): 0}
        assert summary.minimum_comparable_sites == 0
        assert summary.maximum_comparable_sites == 3
        assert summary.mean_comparable_sites == pytest.approx(1.0)
        assert summary.zero_overlap_pairs == 2
        assert summary.pairs[0].overlap_fraction == pytest.approx(3 / 8)

    def test_ambiguous_symbols_are_not_comparable(self) -> None:
        """Exclude ambiguous residues even though they are not gaps."""
        alignment = make_alignment(
            make_record("ACNT-", "A"),
            make_record("ACGTN", "B"),
        )
        summary = summarize_alignment(alignment, sequence_type="nucleotide")
        assert summary.pairs[0].comparable_sites == 3
        assert summary.sequences[0].ungapped_length == 4
        assert summary.sequences[1].ungapped_length == 5

    def test_protein_alphabet(self) -> None:
        """Use a caller-supplied protein alphabet for comparable sites."""
        alignment = make_alignment(
            make_record("MKX-I", "A"),
            make_record("MKTLI", "B"),
        )
        summary = summarize_alignment(
            alignment, sequence_type="protein"
        )
        assert summary.pairs[0].comparable_sites == 3
        assert summary.pairs[0].overlap_fraction == pytest.approx(3 / 5)

    def test_lowercase_is_canonical(self) -> None:
        """Normalize case when evaluating comparable positions."""
        summary = summarize_alignment(
            make_alignment(make_record("acgt", "A"), make_record("ACGT", "B")),
            sequence_type="nucleotide")
        assert summary.pairs[0].comparable_sites == 4


class TestInputValidation:
    """Reject malformed inputs and invalid alphabets."""

    def test_wrong_type(self) -> None:
        """Require a Biopython multiple sequence alignment."""
        with pytest.raises(TypeError, match="MultipleSeqAlignment"):
            summarize_alignment("ACGT", sequence_type="nucleotide")  # pyright: ignore[reportArgumentType]

    def test_empty_alignment(self) -> None:
        """Reject alignments without records."""
        with pytest.raises(ValueError, match="empty alignment"):
            summarize_alignment(make_alignment(), sequence_type="nucleotide")

    def test_zero_length_alignment(self) -> None:
        """Reject alignments without columns."""
        with pytest.raises(ValueError, match="zero-length"):
            summarize_alignment(
                make_alignment(make_record("", "A")), 
                sequence_type="nucleotide"
            )

    @pytest.mark.parametrize(
        "sequence_type",
        ["", "dna", "rna", "invalid"],
    )
    def test_invalid_sequence_type(self, sequence_type: str) -> None:
        """Reject unsupported biological sequence types."""
        with pytest.raises(ValueError, match="sequence_type"):
            summarize_alignment(
                make_alignment(make_record("ACGT", "A")),
                sequence_type=sequence_type,  # pyright: ignore[reportArgumentType]
            )


class TestNonMutation:
    """Verify diagnostics do not change the source alignment."""

    def test_preserves_alignment(self) -> None:
        """Leave sequence records, ordering, and descriptions untouched."""
        alignment = make_alignment(
            make_record("A-CN", "A"), make_record("ATCG", "B")
        )
        records = list(cast(Iterator[SeqRecord], iter(alignment)))
        snapshot = deepcopy([(r.id, str(r.seq), r.description) for r in records])
        summarize_alignment(alignment, sequence_type="nucleotide")
        after = list(cast(Iterator[SeqRecord], iter(alignment)))
        assert [(r.id, str(r.seq), r.description) for r in after] == snapshot
        assert all(a is b for a, b in zip(records, after, strict=True))

