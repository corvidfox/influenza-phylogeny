"""
Unit tests for influenza_phylogeny.sequences.alignment.backends.pyfamsa.

Tests the pyFAMSA protein alignment adapter.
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

from influenza_phylogeny.sequences.alignment.backends import pyfamsa as backend
from influenza_phylogeny.sequences.alignment.validation import validate_alignment

if TYPE_CHECKING:
    import pyfamsa


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic protein sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic protein")


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Return Biopython alignment records with explicit iterator typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


class TestToPyfamsaSequences:
    """Test conversion of Biopython records to PyFAMSA sequences."""

    def test_converts_identifiers_and_residues(self):
        """Preserve identifiers and residues as encoded bytes."""
        pytest.importorskip("pyfamsa")
        records = [make_record("MKTII", "A"), make_record("MKII", "B")]
        converted = backend._to_pyfamsa_sequences(records)
        assert [(s.id, s.sequence) for s in converted] == [
            (b"A", b"MKTII"), (b"B", b"MKII")
        ]

    def test_accepts_empty_collection(self):
        """Convert an empty record collection into an empty list."""
        pytest.importorskip("pyfamsa")
        assert backend._to_pyfamsa_sequences([]) == []

    @pytest.mark.parametrize("identifier", ["", " "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject records with empty or whitespace-only identifiers."""
        pytest.importorskip("pyfamsa")
        with pytest.raises(ValueError, match="missing or empty identifier"):
            backend._to_pyfamsa_sequences([make_record("MKT", identifier)])

    def test_rejects_missing_sequence(self):
        """Reject records without biological sequence data."""
        pytest.importorskip("pyfamsa")
        record = make_record("MKT", "A")
        record.seq = None  # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="has no biological sequence"):
            backend._to_pyfamsa_sequences([record])


class TestFromPyfamsaAlignment:
    """Test conversion of PyFAMSA results into Biopython alignments."""

    def test_decodes_and_normalizes_gaps(self):
        """Decode byte identifiers and normalize dot gaps to hyphens."""
        fake = [
            SimpleNamespace(id=b"A", sequence=b"MKTII"),
            SimpleNamespace(id=b"B", sequence=b"MK.II"),
        ]
        result = backend._from_pyfamsa_alignment(cast("pyfamsa.Alignment", fake))
        assert isinstance(result, MultipleSeqAlignment)
        assert [(r.id, str(r.seq), r.description) for r in alignment_records(result)] == [
            ("A", "MKTII", ""), ("B", "MK-II", "")
        ]

    def test_preserves_output_order(self):
        """Preserve backend output order for later restoration by core.py."""
        fake = [
            SimpleNamespace(id=b"B", sequence=b"MK-II"),
            SimpleNamespace(id=b"A", sequence=b"MKTII"),
        ]
        result = backend._from_pyfamsa_alignment(cast("pyfamsa.Alignment", fake))
        assert [r.id for r in alignment_records(result)] == ["B", "A"]


class TestAlign:
    """Test backend restrictions and alignment orchestration."""

    def test_rejects_nucleotide_alignment(self):
        """Reject nucleotide requests before importing the optional backend."""
        with pytest.raises(ValueError, match="protein alignment only"):
            backend.align([make_record("ATGC", "A")], "nucleotide")

    def test_executes_aligner_and_converts_result(self, monkeypatch: pytest.MonkeyPatch):
        """Pass converted records to PyFAMSA and standardize its output."""
        pyfamsa = pytest.importorskip("pyfamsa")
        calls: list[list[tuple[bytes, bytes]]] = []

        class FakeAligner:
            def align(self, sequences: list[pyfamsa.Sequence]) -> object:
                calls.append([(s.id, s.sequence) for s in sequences])
                return [
                    SimpleNamespace(id=b"A", sequence=b"MKTII"),
                    SimpleNamespace(id=b"B", sequence=b"MK.II"),
                ]

        monkeypatch.setattr(pyfamsa, "Aligner", FakeAligner)
        originals = [make_record("MKTII", "A"), make_record("MKII", "B")]
        result = backend.align(originals, "protein")
        assert calls == [[(b"A", b"MKTII"), (b"B", b"MKII")]]
        assert validate_alignment(result, originals) is result
        assert str(alignment_records(result)[1].seq) == "MK-II"


@pytest.mark.integration
def test_real_protein_alignment():
    """Verify real PyFAMSA output satisfies shared residue validation."""
    pytest.importorskip("pyfamsa")
    originals = [
        make_record("MKTII", "P0"),
        make_record("MKII", "P1"),
        make_record("MKTLI", "P2"),
    ]
    result = backend.align(originals, "protein")
    assert isinstance(result, MultipleSeqAlignment)
    assert validate_alignment(result, originals) is result
