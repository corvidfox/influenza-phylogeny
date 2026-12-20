"""
Unit tests for influenza_phylogeny.sequences.fasta.

Tests cover FASTA parsing, file validation, record ordering,
and preservation of sequence content.
"""

from pathlib import Path

import pytest

from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.fasta import read_fasta


# ============================================================
# read_fasta()
# ============================================================

class TestReadFasta:
    """Tests for local FASTA file parsing and structural validation."""

    # --------------------------------------------------------
    # Valid FASTA files
    # --------------------------------------------------------

    def test_reads_single_record(self, tmp_path: Path):
        """Read a FASTA file containing one sequence."""

        path = tmp_path / "single.fasta"

        path.write_text(
            ">EU124177.1 Influenza A hemagglutinin\n"
            "ATGCGTACGTAG\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert len(records) == 1
        assert records[0].id == "EU124177.1"
        assert str(records[0].seq) == "ATGCGTACGTAG"

    def test_reads_multiple_records(self, tmp_path: Path):
        """Read all sequences from a multi-record FASTA file."""

        path = tmp_path / "multiple.fasta"

        path.write_text(
            ">SEQ_A\nATGC\n"
            ">SEQ_B\nGGCC\n"
            ">SEQ_C\nTTAA\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert len(records) == 3

        assert [record.id for record in records] == [
            "SEQ_A",
            "SEQ_B",
            "SEQ_C",
        ]

    def test_preserves_record_order(self, tmp_path: Path):
        """Preserve the original order of FASTA records."""

        path = tmp_path / "unordered.fasta"

        path.write_text(
            ">Z_SEQUENCE\nAAAA\n"
            ">A_SEQUENCE\nCCCC\n"
            ">M_SEQUENCE\nGGGG\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert [record.id for record in records] == [
            "Z_SEQUENCE",
            "A_SEQUENCE",
            "M_SEQUENCE",
        ]

    def test_accepts_string_path(self, tmp_path: Path):
        """Accept string paths as well as Path objects."""

        path = tmp_path / "string_path.fasta"

        path.write_text(
            ">SEQ_A\nATGC\n",
            encoding="utf-8",
        )

        records = read_fasta(str(path))

        assert len(records) == 1

    def test_returns_seqrecord_objects(self, tmp_path: Path):
        """Return Biopython SeqRecord objects."""

        path = tmp_path / "records.fasta"

        path.write_text(
            ">SEQ_A\nATGC\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert isinstance(records, list)
        assert all(isinstance(record, SeqRecord) for record in records)

    def test_reads_protein_sequences(self, tmp_path: Path):
        """Parse protein FASTA files without nucleotide assumptions."""

        path = tmp_path / "proteins.fasta"

        path.write_text(
            ">PROTEIN_A\nMKTIIALSYIFCLVFA\n"
            ">PROTEIN_B\nMKAILVVLLYTFATAN\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert len(records) == 2
        assert str(records[0].seq) == "MKTIIALSYIFCLVFA"

    def test_preserves_lowercase_residues(self, tmp_path: Path):
        """Do not normalize sequence capitalization."""

        path = tmp_path / "lowercase.fasta"

        path.write_text(
            ">SEQ_A\natgcNNnn\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert str(records[0].seq) == "atgcNNnn"

    def test_preserves_identifiers_and_descriptions(self, tmp_path: Path):
        """Preserve FASTA identifiers and descriptive headers."""

        path = tmp_path / "descriptions.fasta"

        path.write_text(
            ">EU124177.1 Influenza A virus HA segment\n"
            "ATGCGT\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert records[0].id == "EU124177.1"
        assert "Influenza A virus HA segment" in records[0].description

    def test_reads_multiline_sequence(self, tmp_path: Path):
        """Combine sequence residues distributed across multiple lines."""

        path = tmp_path / "multiline.fasta"

        path.write_text(
            ">SEQ_A\n"
            "ATGC\n"
            "GTAC\n"
            "TTAA\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert str(records[0].seq) == "ATGCGTACTTAA"

    # --------------------------------------------------------
    # File validation
    # --------------------------------------------------------

    def test_rejects_missing_file(self, tmp_path: Path):
        """Raise FileNotFoundError for nonexistent files."""

        path = tmp_path / "missing.fasta"

        with pytest.raises(FileNotFoundError, match="not found"):
            read_fasta(path)

    def test_rejects_directory_path(self, tmp_path: Path):
        """Reject directories supplied instead of FASTA files."""

        with pytest.raises(ValueError, match="not a regular file"):
            read_fasta(tmp_path)

    def test_rejects_empty_file(self, tmp_path: Path):
        """Reject completely empty FASTA files."""

        path = tmp_path / "empty.fasta"
        path.write_text("", encoding="utf-8")

        with pytest.raises(ValueError, match="FASTA file is empty"):
            read_fasta(path)

    def test_rejects_whitespace_only_file(self, tmp_path: Path):
        """Reject files containing only whitespace."""

        path = tmp_path / "whitespace.fasta"
        path.write_text("  \n\n\t\n", encoding="utf-8")

        with pytest.raises(ValueError, match="FASTA file is empty"):
            read_fasta(path)

    def test_rejects_missing_initial_header(self, tmp_path: Path):
        """Reject sequence data without an initial FASTA header."""

        path = tmp_path / "no_header.fasta"

        path.write_text(
            "ATGCGTACGTAG\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="first nonempty line"):
            read_fasta(path)

    def test_rejects_invalid_utf8(self, tmp_path: Path):
        """Reject FASTA files containing invalid UTF-8 bytes."""

        path = tmp_path / "invalid_encoding.fasta"
        path.write_bytes(b"\xff\xfe\x00")

        with pytest.raises(UnicodeError):
            read_fasta(path)

    # --------------------------------------------------------
    # Parsing behavior and boundaries
    # --------------------------------------------------------

    def test_accepts_header_only_record(self, tmp_path: Path):
        """Document current behavior for FASTA headers without residues."""

        path = tmp_path / "header_only.fasta"

        path.write_text(
            ">SEQ_A\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert len(records) == 1
        assert records[0].id == "SEQ_A"
        assert records[0].seq is not None
        assert len(records[0].seq) == 0

    def test_does_not_validate_biological_alphabet(self, tmp_path: Path):
        """Leave biological sequence validation to validate_sequences()."""

        path = tmp_path / "invalid_residues.fasta"

        path.write_text(
            ">SEQ_A\nATGCXYZ\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert str(records[0].seq) == "ATGCXYZ"

    def test_does_not_remove_duplicate_identifiers(self, tmp_path: Path):
        """Preserve duplicate IDs for subsequent structural validation."""

        path = tmp_path / "duplicate_ids.fasta"

        path.write_text(
            ">SEQ_A\nATGC\n"
            ">SEQ_A\nGGCC\n",
            encoding="utf-8",
        )

        records = read_fasta(path)

        assert len(records) == 2
        assert [record.id for record in records] == ["SEQ_A", "SEQ_A"]

    def test_does_not_modify_source_file(self, tmp_path: Path):
        """Reading must not change the original FASTA file."""

        path = tmp_path / "unchanged.fasta"

        original = (
            ">SEQ_A\n"
            "atgcNNnn\n"
        )

        path.write_text(original, encoding="utf-8")

        read_fasta(path)

        assert path.read_text(encoding="utf-8") == original