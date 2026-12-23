"""
Unit tests for influenza_phylogeny.sequences.alignment.backends.skbio.

Tests the scikit-bio nucleotide/protein alignment adapter.
"""
# pyright: reportPrivateUsage=false

from __future__ import annotations

from collections.abc import Iterator
from typing import Literal, cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.backends import skbio as backend
from influenza_phylogeny.sequences.alignment.validation import validate_alignment


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic biological sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic record")


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Expose Biopython alignment records with explicit iterator typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))

class TestInputValidation:
    """Test the adapter's input checks independently of the aligner."""

    @pytest.mark.parametrize("sequence_type", ["nucleotide", "protein"])
    def test_rejects_fewer_than_two_records(self, sequence_type: str):
        """Reject inputs that cannot form a multiple alignment."""
        with pytest.raises(ValueError, match="at least two"):
            backend.align([make_record("ACGT", "A")], cast(Literal["nucleotide", "protein"], sequence_type))

    @pytest.mark.parametrize("identifier", ["", "  "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject empty and whitespace-only identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            backend.align([make_record("ACGT", identifier), make_record("ACGA", "B")], "nucleotide")

    @pytest.mark.parametrize("identifier", [" A", "A B", "A\tB"])
    def test_rejects_identifier_whitespace(self, identifier: str):
        """Reject whitespace within sequence identifiers."""
        with pytest.raises(ValueError, match="contains whitespace"):
            backend.align([make_record("ACGT", identifier), make_record("ACGA", "B")], "nucleotide")

    def test_rejects_duplicate_identifiers(self):
        """Reject repeated identifiers before alignment."""
        with pytest.raises(ValueError, match="Duplicate sequence identifier"):
            backend.align([make_record("ACGT", "A"), make_record("ACGA", "A")], "nucleotide")

    @pytest.mark.parametrize("sequence", ["", "AC-G", "AC.G"])
    def test_rejects_empty_or_gapped_input(self, sequence: str):
        """Reject empty or previously aligned input sequences."""
        with pytest.raises(ValueError, match="empty or missing|alignment gaps"):
            backend.align([make_record(sequence, "A"), make_record("ACGT", "B")], "nucleotide")

    def test_rejects_missing_sequence(self):
        """Reject a record whose sequence is missing."""
        record = make_record("ACGT", "A")
        record.seq = None  # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="empty or missing"):
            backend.align([record, make_record("ACGA", "B")], "nucleotide")

    def test_rejects_unsupported_type(self):
        """Reject unsupported sequence types."""
        with pytest.raises(ValueError, match="Unsupported sequence type"):
            backend.align([make_record("ACGT", "A"), make_record("ACGA", "B")], "other")  # pyright: ignore[reportArgumentType]


class TestAlphabetSelection:
    """Verify nucleotide alphabet policy and dispatch."""

    @pytest.mark.parametrize("sequences", [
        ("ACTG", "ACUG"),
        ("ACtG", "ACuG"),
        ("ACTU", "ACGU"),
    ])
    def test_rejects_mixed_dna_rna(self, sequences: tuple[str, str]):
        """Reject T and U occurring anywhere in the same input collection."""
        pytest.importorskip("skbio")
        originals = [make_record(text, f"S{i}") for i, text in enumerate(sequences)]
        with pytest.raises(ValueError, match="Cannot mix DNA"):
            backend.align(originals, "nucleotide")

    @pytest.mark.parametrize("sequence_type,sequences,expected_function,expected_class", [
        ("nucleotide", ("ACTG", "ACAG"), "multi_align_nucl", "DNA"),
        ("nucleotide", ("ACUG", "ACAG"), "multi_align_nucl", "RNA"),
        ("nucleotide", ("ACGG", "ACAG"), "multi_align_nucl", "DNA"),
        ("protein", ("MKTII", "MKLII"), "multi_align_prot", "Protein"),
    ])
    def test_dispatches_and_converts_output(
        self,
        monkeypatch: pytest.MonkeyPatch,
        sequence_type: str,
        sequences: tuple[str, str],
        expected_function: str,
        expected_class: str,
    ):
        """Select the proper scikit-bio sequence class and alignment preset."""
        pytest.importorskip("skbio")
        import skbio.alignment as sk_alignment

        calls: list[tuple[str, list[str], list[str]]] = []

        class FakePath:
            def to_aligned(self, native: object) -> list[str]:
                """Return aligned text without running progressive alignment."""
                return [str(item) for item in cast("list[object]", native)]

        class FakeResult:
            path = FakePath()

        def fake_nucl(native: object) -> FakeResult:
            items = cast("list[object]", native)
            calls.append(("multi_align_nucl", [type(x).__name__ for x in items], [str(x) for x in items]))
            return FakeResult()

        def fake_prot(native: object) -> FakeResult:
            items = cast("list[object]", native)
            calls.append(("multi_align_prot", [type(x).__name__ for x in items], [str(x) for x in items]))
            return FakeResult()

        monkeypatch.setattr(sk_alignment, "multi_align_nucl", fake_nucl)
        monkeypatch.setattr(sk_alignment, "multi_align_prot", fake_prot)
        originals = [make_record(text, f"S{i}") for i, text in enumerate(sequences)]
        result = backend.align(originals, cast(Literal["nucleotide", "protein"], sequence_type))
        assert calls == [(expected_function, [expected_class, expected_class], list(sequences))]
        assert validate_alignment(result, originals) is result
        assert [r.id for r in alignment_records(result)] == ["S0", "S1"]
        assert [r.description for r in alignment_records(result)] == ["", ""]


class TestOutputConversion:
    """Verify conversion and normalization of aligned output."""

    def test_normalizes_dot_gaps_and_preserves_ids(self, monkeypatch: pytest.MonkeyPatch):
        """Convert dot gaps to hyphens without changing record identities."""
        pytest.importorskip("skbio")
        import skbio.alignment as sk_alignment

        class FakePath:
            def to_aligned(self, native: object) -> list[str]:
                """Provide a controlled gapped alignment."""
                return ["MKTII", "MK.II"]

        class FakeResult:
            path = FakePath()

        def fake_align(native: object) -> FakeResult:
            """Return a controlled alignment result without executing scikit-bio."""
            return FakeResult()

        monkeypatch.setattr(sk_alignment, "multi_align_prot", fake_align)

        originals = [make_record("MKTII", "A"), make_record("MKII", "B")]
        result = backend.align(originals, "protein")
        assert [(r.id, str(r.seq), r.description) for r in alignment_records(result)] == [
            ("A", "MKTII", ""), ("B", "MK-II", "")
        ]
        assert validate_alignment(result, originals) is result

    def test_does_not_modify_original_records(self, monkeypatch: pytest.MonkeyPatch):
        """Keep caller-owned identifiers, residues, and descriptions unchanged."""
        pytest.importorskip("skbio")
        import skbio.alignment as sk_alignment

        class FakePath:
            def to_aligned(self, native: object) -> list[str]:
                """Return the input sequences without gaps."""
                return [str(item) for item in cast("list[object]", native)]

        class FakeResult:
            path = FakePath()

        def fake_align(native: object) -> FakeResult:
            """Return a controlled alignment result without executing scikit-bio."""
            return FakeResult()

        monkeypatch.setattr(sk_alignment, "multi_align_nucl", fake_align)

        originals = [make_record("ACGT", "A"), make_record("ACGA", "B")]
        before = [(r.id, str(r.seq), r.description) for r in originals]
        backend.align(originals, "nucleotide")
        assert [(r.id, str(r.seq), r.description) for r in originals] == before
