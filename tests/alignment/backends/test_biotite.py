"""
Unit tests for influenza_phylogeny.sequences.alignment.backends.biotite.

Tests the Biotite nucleotide/protein alignment adapter.
"""
# pyright: reportPrivateUsage=false

from __future__ import annotations

from collections.abc import Iterator
from typing import Literal, cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.backends import biotite as backend
from influenza_phylogeny.sequences.alignment.validation import validate_alignment


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic biological sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic record")


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Expose Biopython alignment records with explicit iterator typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


class TestInputValidation:
    """Test the adapter's input checks before alignment execution."""

    @pytest.mark.parametrize("sequence_type", ["nucleotide", "protein"])
    def test_rejects_fewer_than_two_records(self, sequence_type: str):
        """Reject inputs containing fewer than two sequences."""
        with pytest.raises(ValueError, match="at least two"):
            backend.align([make_record("ACGT", "A")], cast(Literal["nucleotide", "protein"], sequence_type))

    @pytest.mark.parametrize("identifier", ["", " "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject missing and whitespace-only identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            backend.align([make_record("ACGT", identifier), make_record("ACGA", "B")], "nucleotide")

    @pytest.mark.parametrize("identifier", [" A", "A B", "A\tB"])
    def test_rejects_identifier_whitespace(self, identifier: str):
        """Reject identifiers containing whitespace."""
        with pytest.raises(ValueError, match="contains whitespace"):
            backend.align([make_record("ACGT", identifier), make_record("ACGA", "B")], "nucleotide")

    def test_rejects_duplicate_identifiers(self):
        """Reject repeated sequence identifiers."""
        with pytest.raises(ValueError, match="Duplicate sequence identifier"):
            backend.align([make_record("ACGT", "A"), make_record("ACGA", "A")], "nucleotide")

    @pytest.mark.parametrize("sequence", ["", "AC-G", "AC.G"])
    def test_rejects_empty_or_gapped_input(self, sequence: str):
        """Reject empty or already-aligned sequences."""
        with pytest.raises(ValueError, match="empty or missing|alignment gaps"):
            backend.align([make_record(sequence, "A"), make_record("ACGT", "B")], "nucleotide")

    def test_rejects_missing_sequence(self):
        """Reject records with missing biological sequence data."""
        record = make_record("ACGT", "A")
        record.seq = None  # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="empty or missing"):
            backend.align([record, make_record("ACGA", "B")], "nucleotide")

    def test_rejects_unsupported_type(self):
        """Reject unsupported biological sequence types."""
        with pytest.raises(ValueError, match="Unsupported sequence type"):
            backend.align([make_record("ACGT", "A"), make_record("ACGA", "B")], "other")  # pyright: ignore[reportArgumentType]


class TestAlphabetSelection:
    """Verify nucleotide alphabet policy and Biotite sequence construction."""

    @pytest.mark.parametrize("sequences", [
        ("ACTG", "ACUG"),
        ("ACtG", "ACuG"),
        ("ACTU", "ACGU"),
    ])
    def test_rejects_mixed_dna_rna(self, sequences: tuple[str, str]):
        """Reject T and U occurring anywhere in the same collection."""
        pytest.importorskip("biotite")
        originals = [make_record(text, f"S{i}") for i, text in enumerate(sequences)]
        with pytest.raises(ValueError, match="Cannot mix DNA"):
            backend.align(originals, "nucleotide")

    @pytest.mark.parametrize("sequence_type,sequences,expected_class,expected_native", [
        ("nucleotide", ("ACTG", "ACAG"), "NucleotideSequence", ("ACTG", "ACAG")),
        ("nucleotide", ("ACUG", "ACAG"), "NucleotideSequence", ("ACTG", "ACAG")),
        ("nucleotide", ("ACGG", "ACAG"), "NucleotideSequence", ("ACGG", "ACAG")),
        ("protein", ("MKTII", "MKLII"), "ProteinSequence", ("MKTII", "MKLII")),
    ])
    def test_constructs_native_sequences(
        self,
        monkeypatch: pytest.MonkeyPatch,
        sequence_type: str,
        sequences: tuple[str, str],
        expected_class: str,
        expected_native: tuple[str, str],
    ):
        """Use the correct Biotite alphabet and reversible RNA conversion."""
        pytest.importorskip("biotite")
        import biotite.sequence.align as bt_align

        calls: list[tuple[list[str], list[str]]] = []

        class FakeAlignment:
            def __init__(self, sequence_length: int):
                """Construct an identity alignment trace for two sequences."""

                self.trace = [
                    [position, position]
                    for position in range(sequence_length)
                ]

        def fake_align(
            native: object,
        ) -> tuple[FakeAlignment, object, object, object]:
            """Record native inputs and return a complete identity alignment."""

            items = cast(list[object], native)

            calls.append((
                [type(item).__name__ for item in items],
                [str(item) for item in items],
            ))

            return FakeAlignment(len(str(items[0]))), None, None, None

        monkeypatch.setattr(bt_align, "align_multiple", fake_align)
        originals = [make_record(text, f"S{i}") for i, text in enumerate(sequences)]
        result = backend.align(originals, cast(Literal["nucleotide", "protein"], sequence_type))
        assert calls == [([expected_class, expected_class], list(expected_native))]
        assert validate_alignment(result, originals) is result
        assert [r.id for r in alignment_records(result)] == ["S0", "S1"]


class TestOutputConversion:
    """Verify trace reconstruction, gap handling, and non-mutation."""

    def test_reconstructs_gaps_and_identifiers(self, monkeypatch: pytest.MonkeyPatch):
        """Use trace indices to insert gaps and retain original identifiers."""
        pytest.importorskip("biotite")
        import biotite.sequence.align as bt_align

        class FakeAlignment:
            trace = [[0, 0], [1, 1], [2, -1], [3, 2], [4, 3]]

        def fake_align(native: object) -> tuple[FakeAlignment, object, object, object]:
            """Return a controlled alignment with one inserted gap."""
            return FakeAlignment(), None, None, None

        monkeypatch.setattr(bt_align, "align_multiple", fake_align)
        originals = [make_record("MKTII", "A"), make_record("MKII", "B")]
        result = backend.align(originals, "protein")
        assert [(r.id, str(r.seq), r.description) for r in alignment_records(result)] == [
            ("A", "MKTII", ""), ("B", "MK-II", "")
        ]
        assert validate_alignment(result, originals) is result

    def test_preserves_rna_residues(self, monkeypatch: pytest.MonkeyPatch):
        """Restore original U residues after internal DNA-style alignment."""
        pytest.importorskip("biotite")
        import biotite.sequence.align as bt_align

        class FakeAlignment:
            trace = [[0, 0], [1, 1], [2, -1], [3, 2], [4, 3]]

        def fake_align(native: object) -> tuple[FakeAlignment, object, object, object]:
            """Return a controlled RNA alignment trace."""
            return FakeAlignment(), None, None, None

        monkeypatch.setattr(bt_align, "align_multiple", fake_align)
        originals = [make_record("ACUGU", "A"), make_record("ACGU", "B")]
        result = backend.align(originals, "nucleotide")
        assert [str(r.seq) for r in alignment_records(result)] == ["ACUGU", "AC-GU"]
        assert validate_alignment(result, originals) is result

    def test_does_not_modify_original_records(self, monkeypatch: pytest.MonkeyPatch):
        """Keep caller-owned sequences, identifiers, and descriptions unchanged."""
        pytest.importorskip("biotite")
        import biotite.sequence.align as bt_align

        class FakeAlignment:
            trace = [[0, 0], [1, 1], [2, 2], [3, 3]]

        def fake_align(native: object) -> tuple[FakeAlignment, object, object, object]:
            """Return an identity trace without executing the real aligner."""
            return FakeAlignment(), None, None, None

        monkeypatch.setattr(bt_align, "align_multiple", fake_align)
        originals = [make_record("ACGT", "A"), make_record("ACGA", "B")]
        before = [(r.id, str(r.seq), r.description) for r in originals]
        backend.align(originals, "nucleotide")
        assert [(r.id, str(r.seq), r.description) for r in originals] == before

