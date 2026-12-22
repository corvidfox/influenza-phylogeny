"""
Unit tests for influenza_phylogeny.sequences.alignment.validation.

Tests verify alignment structure, identifier integrity, biological
residue preservation, and non-mutating validation behavior.
"""

from copy import deepcopy

import pytest

from collections.abc import Iterator
from typing import cast

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.validation import (
    validate_alignment,
)

def make_record(
    sequence: str,
    identifier: str,
) -> SeqRecord:
    """Create a synthetic biological sequence record."""

    return SeqRecord(
        Seq(sequence),
        id=identifier,
        description="Synthetic alignment test sequence",
    )


def make_alignment(
    *records: SeqRecord,
) -> MultipleSeqAlignment:
    """Construct a Biopython alignment from sequence records."""

    return MultipleSeqAlignment(list(records))

# ============================================================
# validate_alignment()
# ============================================================

class TestValidateAlignment:
    """Tests for backend-independent alignment integrity."""

    # --------------------------------------------------------
    # Valid alignments
    # --------------------------------------------------------

    def test_accepts_identical_sequences(self):
        """Accept aligned sequences without inserted gaps."""

        originals = [
            make_record("ATGC", "SEQ_A"),
            make_record("ATGC", "SEQ_B"),
        ]

        alignment = make_alignment(
            make_record("ATGC", "SEQ_A"),
            make_record("ATGC", "SEQ_B"),
        )

        result = validate_alignment(alignment, originals)

        assert result is alignment

    def test_accepts_inserted_gaps(self):
        """Accept gaps that preserve original biological residues."""

        originals = [
            make_record("ATGCTA", "SEQ_A"),
            make_record("ATGTA", "SEQ_B"),
        ]

        alignment = make_alignment(
            make_record("ATGCTA", "SEQ_A"),
            make_record("ATG-TA", "SEQ_B"),
        )

        assert validate_alignment(alignment, originals) is alignment

    def test_accepts_reordered_records(self):
        """Allow backend-specific sequence ordering."""

        originals = [
            make_record("ATGC", "SEQ_A"),
            make_record("GGCC", "SEQ_B"),
        ]

        alignment = make_alignment(
            make_record("GGCC", "SEQ_B"),
            make_record("ATGC", "SEQ_A"),
        )

        assert validate_alignment(alignment, originals) is alignment

    def test_accepts_lowercase_alignment(self):
        """Compare residues without regard to capitalization."""

        originals = [
            make_record("ATGC", "SEQ_A"),
            make_record("GGCC", "SEQ_B"),
        ]

        alignment = make_alignment(
            make_record("atgc", "SEQ_A"),
            make_record("ggcc", "SEQ_B"),
        )

        assert validate_alignment(alignment, originals) is alignment

    def test_accepts_protein_alignment(self):
        """Validate protein alignments using the same integrity rules."""

        originals = [
            make_record("MKTII", "PROTEIN_A"),
            make_record("MKII", "PROTEIN_B"),
        ]

        alignment = make_alignment(
            make_record("MKTII", "PROTEIN_A"),
            make_record("MK-II", "PROTEIN_B"),
        )

        assert validate_alignment(alignment, originals) is alignment

    def test_accepts_single_record(self):
        """Alignment validation does not enforce phylogenetic sample size."""

        originals = [make_record("ATGC", "SEQ_A")]

        alignment = make_alignment(
            make_record("ATGC", "SEQ_A"),
        )

        assert validate_alignment(alignment, originals) is alignment



    def test_rejects_invalid_alignment_type(self):
        """Rejects objects that are not Biopython MultipleSeqAlignment instances."""
        with pytest.raises(TypeError, match="MultipleSeqAlignment"):
            validate_alignment("not an alignment", [make_record("ATGC", "A")])  # pyright: ignore[reportArgumentType]

    def test_rejects_empty_alignment(self):
        """Rejects alignments containing no sequence records."""
        with pytest.raises(ValueError, match="no sequence records"):
            validate_alignment(make_alignment(), [make_record("ATGC", "A")])

    def test_rejects_empty_original_collection(self):
        """Rejects validation when no original sequences are provided."""
        with pytest.raises(ValueError, match="Original sequence collection is empty"):
            validate_alignment(make_alignment(make_record("ATGC", "A")), [])

    def test_rejects_zero_length_alignment(self):
        """Rejects alignments containing zero-length sequences."""
        with pytest.raises(ValueError, match="zero-length"):
            validate_alignment(make_alignment(make_record("", "A")), [make_record("", "A")])

    @pytest.mark.parametrize("invalid_id", ["", "   "])
    def test_rejects_blank_original_identifier(self, invalid_id: str):
        """Rejects original sequences with empty or whitespace-only identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            validate_alignment(make_alignment(make_record("ATGC", "A")), [make_record("ATGC", invalid_id)])

    @pytest.mark.parametrize("invalid_id", ["", "   "])
    def test_rejects_blank_aligned_identifier(self, invalid_id: str):
        """Rejects aligned sequences with empty or whitespace-only identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            validate_alignment(make_alignment(make_record("ATGC", invalid_id)), [make_record("ATGC", "A")])

    @pytest.mark.parametrize("invalid_id", [" A", "A ", "A B", "A\tB", "A\nB"])
    def test_rejects_original_identifier_whitespace(self, invalid_id: str):
        """Rejects original sequence identifiers containing whitespace."""
        with pytest.raises(ValueError, match="contains whitespace"):
            validate_alignment(make_alignment(make_record("ATGC", "A")), [make_record("ATGC", invalid_id)])

    @pytest.mark.parametrize("invalid_id", [" A", "A ", "A B", "A\tB", "A\nB"])
    def test_rejects_aligned_identifier_whitespace(self, invalid_id: str):
        """Rejects aligned sequence identifiers containing whitespace."""
        with pytest.raises(ValueError, match="contains whitespace"):
            validate_alignment(make_alignment(make_record("ATGC", invalid_id)), [make_record("ATGC", "A")])

    def test_rejects_duplicate_original_identifiers(self):
        """Rejects duplicate identifiers in the original sequence collection."""
        originals = [make_record("ATGC", "A"), make_record("GGCC", "A")]
        alignment = make_alignment(make_record("ATGC", "A"), make_record("GGCC", "B"))
        with pytest.raises(ValueError, match="Original sequences contain duplicate"):
            validate_alignment(alignment, originals)

    def test_rejects_duplicate_aligned_identifiers(self):
        """Rejects duplicate identifiers in the alignment."""
        originals = [make_record("ATGC", "A"), make_record("GGCC", "B")]
        alignment = make_alignment(make_record("ATGC", "A"), make_record("GGCC", "A"))
        with pytest.raises(ValueError, match="Alignment contains duplicate"):
            validate_alignment(alignment, originals)

    def test_rejects_missing_expected_record(self):
        """Rejects alignments that omit an expected sequence."""
        originals = [make_record("ATGC", "A"), make_record("GGCC", "B")]
        with pytest.raises(ValueError, match="missing expected sequences"):
            validate_alignment(make_alignment(make_record("ATGC", "A")), originals)

    def test_rejects_unexpected_record(self):
        """Rejects alignments containing an unexpected sequence."""
        originals = [make_record("ATGC", "A")]
        alignment = make_alignment(make_record("ATGC", "A"), make_record("GGCC", "EXTRA"))
        with pytest.raises(ValueError, match="unexpected sequences"):
            validate_alignment(alignment, originals)

    @pytest.mark.parametrize("changed", ["ATGT", "ATG-", "ATGCA"])
    def test_rejects_changed_biological_content(self, changed: str):
        """Rejects alignments that alter the original biological residues."""
        originals = [make_record("ATGC", "A")]
        alignment = make_alignment(make_record(changed, "A"))
        with pytest.raises(ValueError, match="does not preserve"):
            validate_alignment(alignment, originals)

    def test_rejects_swapped_identifier_mapping(self):
        """Rejects alignments that associate sequences with incorrect identifiers."""
        originals = [make_record("ATGC", "A"), make_record("GGCC", "B")]
        alignment = make_alignment(make_record("GGCC", "A"), make_record("ATGC", "B"))
        with pytest.raises(ValueError, match="does not preserve"):
            validate_alignment(alignment, originals)

    def test_does_not_modify_original_sequences(self):
        """Preserves the original sequence records during validation."""
        originals = [make_record("atgc", "A"), make_record("ggcc", "B")]
        before = deepcopy(originals)
        alignment = make_alignment(make_record("ATGC", "A"), make_record("GGCC", "B"))
        validate_alignment(alignment, originals)
        assert [(r.id, str(r.seq), r.description) for r in originals] == [
            (r.id, str(r.seq), r.description) for r in before
        ]

    def test_does_not_modify_alignment(self):
        """Returns the original alignment without modifying its records."""

        originals = [make_record("ATGC", "A"), make_record("GGCC", "B")]
        alignment = make_alignment(make_record("ATGC", "A"), make_record("GGCC", "B"))

        before_records = list(cast(Iterator[SeqRecord], iter(alignment)))
        before = [(r.id, str(r.seq), r.description) for r in before_records]

        result = validate_alignment(alignment, originals)

        after_records = list(cast(Iterator[SeqRecord], iter(alignment)))
        after = [(r.id, str(r.seq), r.description) for r in after_records]

        assert result is alignment
        assert after == before
        assert all(
            before_record is after_record
            for before_record, after_record in zip(
                before_records, after_records, strict=True
            )
        )

    @pytest.mark.parametrize("gap_symbol", [".", "~"])
    def test_rejects_unstandardized_gap_symbols(self, gap_symbol: str):
        """Rejects alignments containing nonstandard gap representations."""

        originals = [make_record("ATGC", "A")]

        alignment = make_alignment(
            make_record(f"AT{gap_symbol}GC", "A")
        )

        with pytest.raises(ValueError, match="does not preserve"):
            validate_alignment(alignment, originals)
