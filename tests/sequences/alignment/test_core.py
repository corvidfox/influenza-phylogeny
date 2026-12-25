"""
Unit tests for influenza_phylogeny.sequences.alignment.core.

Tests independent of any backend aligners. Verifies rejection of invalid 
or otherwise unexpected alignment results, no unexpected record behavior
occurs, and that metadata and ordering are maintained for reproducibility.
"""

from collections.abc import Iterator, Sequence
from typing import cast, Literal

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment.core import (
    AlignmentBackend, 
    align_sequences, 
    validate_alignment
    )
from influenza_phylogeny.sequences.alignment.backends import (
    pyfamsa, 
    pymuscle5, 
    skbio,
    biotite
    )


def make_record(sequence: str, identifier: str, description: str = "original") -> SeqRecord:
    """Create a synthetic sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description=description)


def make_alignment(*records: SeqRecord) -> MultipleSeqAlignment:
    """Build a Biopython alignment from synthetic records."""
    return MultipleSeqAlignment(list(records))


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Expose typed alignment records for assertions."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


class TestInputValidation:
    """Reject malformed input before calling an aligner."""

    def test_rejects_empty_input(self):
        """Reject an empty sequence collection."""
        with pytest.raises(ValueError, match="No sequences"):
            align_sequences([], "protein")

    @pytest.mark.parametrize("identifier", ["", "  "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject empty or whitespace-only identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            align_sequences([make_record("MKT", identifier)], "protein")

    @pytest.mark.parametrize("identifier", [" A", "A ", "A B", "A\tB"])
    def test_rejects_identifier_whitespace(self, identifier: str):
        """Reject identifiers containing whitespace."""
        with pytest.raises(ValueError, match="contains whitespace"):
            align_sequences([make_record("MKT", identifier)], "protein")

    def test_rejects_duplicate_identifiers(self):
        """Reject repeated input identifiers."""
        with pytest.raises(ValueError, match="Duplicate original sequence identifier"):
            align_sequences([make_record("MKT", "A"), make_record("MKL", "A")], "protein")

    @pytest.mark.parametrize("sequence", ["", "MK-T", "MK.T"])
    def test_rejects_empty_or_prealigned_input(self, sequence: str):
        """Reject empty or already gapped input sequences."""
        with pytest.raises(ValueError, match="empty or missing|alignment gaps"):
            align_sequences([make_record(sequence, "A")], "protein")

    def test_rejects_missing_sequence(self):
        """Reject a record with missing biological sequence data."""
        record = make_record("MKT", "A")
        record.seq = None  # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="empty or missing"):
            align_sequences([record], "protein")

    def test_rejects_unknown_backend(self):
        """Reject unsupported backend names."""
        with pytest.raises(ValueError, match="Unsupported alignment backend"):
            align_sequences([make_record("MKT", "A")], "protein", "other")  # pyright: ignore[reportArgumentType]

    def test_rejects_unknown_sequence_type(self):
        """Reject unsupported sequence types."""
        with pytest.raises(ValueError, match="Unsupported sequence type"):
            align_sequences([make_record("MKT", "A")], "other")  # pyright: ignore[reportArgumentType]

    @pytest.mark.parametrize("backend", ["pymuscle5", "pyfamsa"])
    def test_rejects_nucleotide_alignment(self, backend: str):
        """Reject nucleotide requests for protein-only alignment backends."""
        with pytest.raises(ValueError, match="protein alignment only"):
            align_sequences([make_record("ATGC", "A")], "nucleotide", cast("AlignmentBackend", backend))


class TestBackendSelection:
    """Verify the requested backend is called with the correct arguments."""

    @pytest.mark.parametrize(
        "backend_name",
        ["pymuscle5", "pyfamsa", "skbio", "biotite"],
    )
    def test_selects_backend(
        self,
        monkeypatch: pytest.MonkeyPatch,
        backend_name: str,
    ):
        """Call only the selected backend with original records and protein type."""

        originals = [
            make_record("MKTII", "A"),
            make_record("MKII", "B"),
        ]

        calls: list[tuple[Sequence[SeqRecord], str]] = []

        def fake_align(
            records: Sequence[SeqRecord],
            sequence_type: str,
        ) -> MultipleSeqAlignment:
            """Return a controlled protein alignment."""

            calls.append((records, sequence_type))

            return make_alignment(
                make_record("MKTII", "A"),
                make_record("MK-II", "B"),
            )

        backends = {
            "pymuscle5": pymuscle5,
            "pyfamsa": pyfamsa,
            "skbio": skbio,
            "biotite": biotite,
        }

        monkeypatch.setattr(
            backends[backend_name],
            "align",
            fake_align,
        )

        result = align_sequences(
            originals,
            "protein",
            cast("AlignmentBackend", backend_name),
        )

        assert calls == [(originals, "protein")]

        assert [
            str(record.seq)
            for record in alignment_records(result)
        ] == ["MKTII", "MK-II"]

    @pytest.mark.parametrize(
        "sequence_type,sequences",
        [
            ("protein", ("MKTII", "MKTLI")),
            ("nucleotide", ("ACGTTACG", "ACGTCACG")),
        ],
    )
    def test_defaults_to_biotite(
        self,
        monkeypatch: pytest.MonkeyPatch,
        sequence_type: str,
        sequences: tuple[str, str],
    ):
        """Use biotite by default for protein and nucleotide alignment."""

        calls: list[str] = []

        def fake_align(
            records: Sequence[SeqRecord],
            requested_type: str,
        ) -> MultipleSeqAlignment:
            """Return a controlled alignment from the default backend."""

            calls.append(requested_type)

            return make_alignment(
                make_record(sequences[0], "A"),
                make_record(sequences[1], "B"),
            )

        monkeypatch.setattr(biotite, "align", fake_align)

        originals = [
            make_record(sequences[0], "A"),
            make_record(sequences[1], "B"),
        ]

        alignment = align_sequences(
            originals,
            cast(Literal["nucleotide", "protein"], sequence_type),
        )

        assert calls == [sequence_type]
        assert validate_alignment(alignment, originals) is alignment

    @pytest.mark.parametrize(
        "backend_name",
        ["skbio", "biotite"],
    )
    @pytest.mark.parametrize(
        "sequences",
        [
            ("ACGTTACG", "ACGTACG"),
            ("ACGUUACG", "ACGUACG"),
        ],
    )
    def test_executes_nucleotide_backend(
        self,
        monkeypatch: pytest.MonkeyPatch,
        backend_name: str,
        sequences: tuple[str, str],
    ):
        """Execute explicitly selected nucleotide-compatible backends."""

        originals = [
            make_record(sequence, f"SEQ_{i}")
            for i, sequence in enumerate(sequences)
        ]

        calls: list[str] = []

        def fake_align(
            records: Sequence[SeqRecord],
            sequence_type: str,
        ) -> MultipleSeqAlignment:
            """Return a controlled nucleotide alignment."""

            calls.append(sequence_type)

            return make_alignment(
                make_record(sequences[0], "SEQ_0"),
                make_record(
                    sequences[1][:4] + "-" + sequences[1][4:],
                    "SEQ_1",
                ),
            )

        backends = {
            "skbio": skbio,
            "biotite": biotite,
        }

        monkeypatch.setattr(
            backends[backend_name],
            "align",
            fake_align,
        )

        alignment = align_sequences(
            originals,
            sequence_type="nucleotide",
            backend=cast(AlignmentBackend, backend_name),
        )

        assert calls == ["nucleotide"]
        assert validate_alignment(alignment, originals) is alignment


class TestOutputHandling:
    """Verify output validation, ordering, and metadata preservation."""

    def test_restores_order_and_metadata(self, monkeypatch: pytest.MonkeyPatch):
        """Restore caller order and original record descriptions."""
        originals = [make_record("MKTII", "A", "first"), make_record("MKII", "B", "second")]

        def fake_align(records: Sequence[SeqRecord], sequence_type: str) -> MultipleSeqAlignment:
            return make_alignment(make_record("MK-II", "B", "backend"), make_record("MKTII", "A", "backend"))

        monkeypatch.setattr(biotite, "align", fake_align)
        result = align_sequences(originals, "protein")
        assert [(r.id, str(r.seq), r.description) for r in alignment_records(result)] == [
            ("A", "MKTII", "first"), ("B", "MK-II", "second")
        ]

    @pytest.mark.parametrize("invalid", ["missing", "altered", "unexpected"])
    def test_rejects_invalid_backend_output(self, monkeypatch: pytest.MonkeyPatch, invalid: str):
        """Reject backend results that violate shared alignment integrity."""
        originals = [make_record("MKTII", "A"), make_record("MKII", "B")]
        outputs = {
            "missing": make_alignment(make_record("MKTII", "A")),
            "altered": make_alignment(make_record("MKTII", "A"), make_record("MK-LI", "B")),
            "unexpected": make_alignment(make_record("MKTII", "A"), make_record("MK-II", "B"), make_record("MK-II", "C")),
        }

        def fake_align(records: Sequence[SeqRecord], sequence_type: str) -> MultipleSeqAlignment:
            return outputs[invalid]

        monkeypatch.setattr(biotite, "align", fake_align)
        with pytest.raises(ValueError, match="missing expected|does not preserve|unexpected sequences"):
            align_sequences(originals, "protein")

    def test_does_not_mutate_original_records(self, monkeypatch: pytest.MonkeyPatch):
        """Leave caller-owned records and sequences unchanged."""
        originals = [make_record("MKTII", "A", "first"), make_record("MKII", "B", "second")]
        before = [(r.id, str(r.seq), r.description) for r in originals]

        def fake_align(records: Sequence[SeqRecord], sequence_type: str) -> MultipleSeqAlignment:
            return make_alignment(make_record("MKTII", "A"), make_record("MK-II", "B"))

        monkeypatch.setattr(biotite, "align", fake_align)
        result = align_sequences(originals, "protein")
        assert [(r.id, str(r.seq), r.description) for r in originals] == before
        assert all(a is not b for a, b in zip(alignment_records(result), originals, strict=True))

