"""
Unit tests for influenza_phylogeny.sequences.alignment.backends.pymuscle5.

Tests the pyMUSCLE5 protein alignment adapter.
"""
# pyright: reportPrivateUsage=false

from __future__ import annotations

from collections.abc import Iterator
from types import SimpleNamespace
from typing import TYPE_CHECKING, cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.backends import pymuscle5 as backend
from influenza_phylogeny.sequences.alignment.validation import validate_alignment

if TYPE_CHECKING:
    import pymuscle5

def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic protein record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic protein")

def alignment_records(
    alignment: MultipleSeqAlignment,
) -> list[SeqRecord]:
    """Return alignment records with explicit Biopython typing."""

    return list(cast(Iterator[SeqRecord], iter(alignment)))


class TestToPymuscleSequences:
    """Test conversion from Biopython records to native pyMUSCLE5 sequences."""

    def test_converts_identifiers_and_residues(self):
        """Preserve identifiers and residues as UTF-8 encoded bytes."""
        pytest.importorskip("pymuscle5")
        records = [make_record("MKTII", "A"), make_record("MKII", "B")]
        converted = backend._to_pymuscle_sequences(records)
        assert [(s.name, s.sequence) for s in converted] == [
            (b"A", b"MKTII"), (b"B", b"MKII")
        ]

    def test_accepts_empty_collection(self):
        """Convert an empty input collection to an empty list."""
        pytest.importorskip("pymuscle5")
        assert backend._to_pymuscle_sequences([]) == []

    @pytest.mark.parametrize("identifier", ["", "   "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject missing or whitespace-only identifiers."""
        pytest.importorskip("pymuscle5")
        with pytest.raises(ValueError, match="missing or empty identifier"):
            backend._to_pymuscle_sequences([make_record("MKT", identifier)])

    def test_rejects_missing_sequence(self):
        """Reject a record whose sequence is None."""
        pytest.importorskip("pymuscle5")
        record = make_record("MKT", "A")
        record.seq = None # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="has no biological sequence"):
            backend._to_pymuscle_sequences([record])


class TestFromPymuscleAlignment:
    """Test conversion from pyMUSCLE5 output to Biopython alignment."""

    def test_decodes_and_normalizes_gaps(self):
        """Decode byte fields and normalize dot gaps to hyphens."""

        fake = SimpleNamespace(sequences=[
            SimpleNamespace(name=b"A", sequence=b"MKTII"),
            SimpleNamespace(name=b"B", sequence=b"MK.II"),
        ])

        # A lightweight stand-in exercises conversion without executing MUSCLE.
        result = backend._from_pymuscle_alignment(
            cast("pymuscle5.Alignment", fake)
        )

        assert isinstance(result, MultipleSeqAlignment)

        aligned_records = alignment_records(result)

        assert [(r.id, str(r.seq), r.description) for r in aligned_records] == [
            ("A", "MKTII", ""),
            ("B", "MK-II", ""),
        ]

    def test_preserves_output_order(self):
        """Keep the backend's record order for core.py to restore later."""

        fake = SimpleNamespace(sequences=[
            SimpleNamespace(name=b"B", sequence=b"MK-II"),
            SimpleNamespace(name=b"A", sequence=b"MKTII"),
        ])

        result = backend._from_pymuscle_alignment(
            cast("pymuscle5.Alignment", fake)
        )

        aligned_records = alignment_records(result)

        assert [r.id for r in aligned_records] == ["B", "A"]


class TestAlign:
    """Test backend capability checks and execution."""

    def test_rejects_nucleotide_alignment(self):
        """Reject nucleotide alignment before loading the optional dependency."""
        with pytest.raises(ValueError, match="protein alignment only"):
            backend.align([make_record("ATGC", "A")], "nucleotide")

    def test_executes_aligner_and_converts_result(
        self,
        monkeypatch: pytest.MonkeyPatch,
    ):
        """Pass converted records to Aligner and return standardized output."""

        pymuscle5 = pytest.importorskip("pymuscle5")

        calls: list[list[tuple[bytes, bytes]]] = []

        class FakeAligner:
            def align(
                self,
                sequences: list[pymuscle5.Sequence],
            ) -> SimpleNamespace:
                calls.append([
                    (s.name, s.sequence)
                    for s in sequences
                ])

                return SimpleNamespace(sequences=[
                    SimpleNamespace(name=b"A", sequence=b"MKTII"),
                    SimpleNamespace(name=b"B", sequence=b"MK.II"),
                ])

        monkeypatch.setattr(pymuscle5, "Aligner", FakeAligner)

        originals = [
            make_record("MKTII", "A"),
            make_record("MKII", "B"),
        ]

        result = backend.align(originals, "protein")

        assert calls == [
            [(b"A", b"MKTII"), (b"B", b"MKII")]
        ]

        assert validate_alignment(result, originals) is result

        aligned_records = alignment_records(result)

        assert str(aligned_records[1].seq) == "MK-II"


@pytest.mark.integration
@pytest.mark.parametrize("protein_sequences", [
    ("MKTII", "MKII", "MKTLI"),
])
def test_real_protein_alignment(protein_sequences: tuple[str, str, str]):
    """Run the installed MUSCLE engine and verify residue preservation."""
    pytest.importorskip("pymuscle5")
    originals = [make_record(seq, f"P{i}") for i, seq in enumerate(protein_sequences)]
    result = backend.align(originals, "protein")
    assert isinstance(result, MultipleSeqAlignment)
    assert validate_alignment(result, originals) is result

