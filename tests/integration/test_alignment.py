"""
Integration tests for the multiple sequence alignment pipeline.

Verifies real backend execution through the public alignment interface.
"""

from collections.abc import Iterator
from typing import cast

import pytest

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment import align_sequences
from influenza_phylogeny.sequences.alignment.core import AlignmentBackend
from influenza_phylogeny.sequences.alignment.validation import (
    validate_alignment,
)


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic protein sequence record."""

    return SeqRecord(
        Seq(sequence),
        id=identifier,
        description="Synthetic integration test sequence",
    )


def alignment_records(
    alignment: MultipleSeqAlignment,
) -> list[SeqRecord]:
    """Return alignment records with explicit Biopython typing."""

    return list(cast(Iterator[SeqRecord], iter(alignment)))


@pytest.mark.integration
class TestAlignmentIntegration:
    """Verify real alignment execution through the public interface."""

    @pytest.mark.parametrize("backend", ["pymuscle5", "pyfamsa", "skbio"])
    def test_real_protein_alignment(self, backend: str):
        """Execute real protein alignment and verify biological integrity."""

        pytest.importorskip(backend)

        originals = [
            make_record("MKTII", "SEQ_A"),
            make_record("MKII", "SEQ_B"),
            make_record("MKTLI", "SEQ_C"),
        ]

        alignment = align_sequences(
            originals,
            sequence_type="protein",
            backend=cast(AlignmentBackend, backend),
        )

        assert validate_alignment(alignment, originals) is alignment

    @pytest.mark.parametrize(
        "sequences",
        [
            ("ACGTTACG", "ACGTACG", "ACGTCACG"),
            ("ACGUUACG", "ACGUACG", "ACGUCACG"),
        ],
    )
    def test_real_nucleotide_alignment(
        self,
        sequences: tuple[str, str, str],
    ):
        """Execute real DNA and RNA alignments through the public interface."""

        pytest.importorskip("skbio")

        originals = [
            make_record(sequence, f"SEQ_{i}")
            for i, sequence in enumerate(sequences)
        ]

        alignment = align_sequences(
            originals,
            sequence_type="nucleotide",
            backend="skbio",
        )

        aligned_records = alignment_records(alignment)

        assert [record.id for record in aligned_records] == [
            "SEQ_0",
            "SEQ_1",
            "SEQ_2",
        ]

        assert validate_alignment(alignment, originals) is alignment

    def test_rejects_mixed_nucleotide_alphabets(self):
        """Reject mixed DNA and RNA alphabets through the public interface."""

        pytest.importorskip("skbio")

        originals = [
            make_record("ACGTTACG", "SEQ_A"),
            make_record("ACGUUACG", "SEQ_B"),
        ]

        with pytest.raises(ValueError, match="Cannot mix DNA"):
            align_sequences(
                originals,
                sequence_type="nucleotide",
                backend="skbio",
            )