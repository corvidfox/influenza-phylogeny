"""
Unit tests for influenza_phylogeny.sequences.fasta.

Tests cover FASTA parsing, file validation, record ordering,
and preservation of sequence content.
"""
# pyright: reportPrivateUsage=false

import pytest
import os
import csv

from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.fasta import (
    SEQUENCE_SUMMARY_COLUMNS,
    SequenceSummary,
    read_fasta,
    write_fasta,
    summarize_sequences,
    write_sequence_summary,
    validate_sequences,
    _validate_record_structure,
    _validate_sequence_alphabet,
    _validate_nucleotide_collection,
    _normalize_sequence,
)

@pytest.fixture
def sample_fasta_records() -> list[SeqRecord]:
    """Create synthetic nucleotide records for FASTA writing tests."""

    return [
        SeqRecord(
            Seq("ATGCGTACGTAG"),
            id="SEQ_A",
            description="First synthetic sequence",
        ),
        SeqRecord(
            Seq("GGGAAATTTCCC"),
            id="SEQ_B",
            description="Second synthetic sequence",
        ),
    ]

@pytest.fixture
def sample_summaries() -> list[SequenceSummary]:
    """Create representative sequence-quality diagnostics."""

    return [
        {
            "sequence_id": "SEQ_A",
            "sequence_type": "nucleotide",
            "length": 6,
            "ambiguous_count": 2,
            "ambiguous_fraction": 2 / 6,
            "gc_fraction": 2 / 4,
            "representation": "DNA",
            "invalid_count": 0,
            "invalid_symbols": "",
            "mixed_t_u": False,
        },
        {
            "sequence_id": "SEQ_B",
            "sequence_type": "protein",
            "length": 8,
            "ambiguous_count": 1,
            "ambiguous_fraction": 1 / 8,
            "gc_fraction": None,
            "representation": None,
            "invalid_count": 0,
            "invalid_symbols": "",
            "mixed_t_u": False,
        },
    ]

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

# ============================================================
# write_fasta()
# ============================================================

class TestWriteFasta:
    """Tests for safe FASTA serialization and file publication."""

    # --------------------------------------------------------
    # Successful writes
    # --------------------------------------------------------

    def test_writes_single_record(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Write a single SeqRecord to FASTA."""

        output_path = tmp_path / "single.fasta"

        result = write_fasta(
            [sample_fasta_records[0]],
            output_path,
        )

        assert result == output_path
        assert output_path.is_file()

        records = read_fasta(output_path)

        assert len(records) == 1
        assert records[0].id == "SEQ_A"
        assert str(records[0].seq) == "ATGCGTACGTAG"

    def test_writes_multiple_records(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Write multiple FASTA records in their original order."""

        output_path = tmp_path / "multiple.fasta"

        write_fasta(sample_fasta_records, output_path)

        records = read_fasta(output_path)

        assert [record.id for record in records] == [
            "SEQ_A",
            "SEQ_B",
        ]

        assert [str(record.seq) for record in records] == [
            "ATGCGTACGTAG",
            "GGGAAATTTCCC",
        ]

    def test_preserves_descriptions(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Preserve FASTA-compatible sequence descriptions."""

        output_path = tmp_path / "descriptions.fasta"

        write_fasta(sample_fasta_records, output_path)

        records = read_fasta(output_path)

        assert "First synthetic sequence" in records[0].description
        assert "Second synthetic sequence" in records[1].description

    def test_accepts_string_path(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Accept string destinations as well as Path objects."""

        output_path = tmp_path / "string_path.fasta"

        result = write_fasta(
            sample_fasta_records,
            str(output_path),
        )

        assert result == output_path
        assert output_path.is_file()

    def test_preserves_input_records(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Writing must not modify the supplied SeqRecord objects."""

        original_ids = [record.id for record in sample_fasta_records]
        original_sequences = [
            str(record.seq) for record in sample_fasta_records
        ]

        write_fasta(
            sample_fasta_records,
            tmp_path / "unchanged.fasta",
        )

        assert [record.id for record in sample_fasta_records] == original_ids
        assert [
            str(record.seq) for record in sample_fasta_records
        ] == original_sequences

    # --------------------------------------------------------
    # Input and filesystem validation
    # --------------------------------------------------------

    def test_rejects_empty_collection(self, tmp_path: Path):
        """Reject empty sequence collections."""

        with pytest.raises(ValueError, match="empty collection"):
            write_fasta([], tmp_path / "empty.fasta")

    def test_rejects_missing_parent_directory(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Do not automatically create missing parent directories."""

        output_path = tmp_path / "missing" / "output.fasta"

        with pytest.raises(FileNotFoundError, match="Output directory"):
            write_fasta(sample_fasta_records, output_path)

        assert not output_path.parent.exists()

    def test_rejects_existing_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Protect existing FASTA files unless overwrite=True."""

        output_path = tmp_path / "existing.fasta"

        output_path.write_text(
            ">ORIGINAL\nAAAA\n",
            encoding="utf-8",
        )

        original = output_path.read_bytes()

        with pytest.raises(FileExistsError):
            write_fasta(sample_fasta_records, output_path)

        assert output_path.read_bytes() == original

    def test_overwrite_replaces_existing_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Replace existing FASTA files when explicitly requested."""

        output_path = tmp_path / "existing.fasta"

        output_path.write_text(
            ">ORIGINAL\nAAAA\n",
            encoding="utf-8",
        )

        write_fasta(
            sample_fasta_records,
            output_path,
            overwrite=True,
        )

        records = read_fasta(output_path)

        assert [record.id for record in records] == [
            "SEQ_A",
            "SEQ_B",
        ]

    # --------------------------------------------------------
    # Failure recovery
    # --------------------------------------------------------

    def test_failed_serialization_preserves_existing_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """A failed write must not damage an existing FASTA file."""

        output_path = tmp_path / "existing.fasta"

        output_path.write_text(
            ">ORIGINAL\nAAAA\n",
            encoding="utf-8",
        )

        original = output_path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.fasta.SeqIO.write",
            side_effect=OSError("Simulated serialization failure"),
        ):
            with pytest.raises(OSError, match="Simulated serialization failure"):
                write_fasta(
                    sample_fasta_records,
                    output_path,
                    overwrite=True,
                )

        assert output_path.read_bytes() == original

    def test_failed_serialization_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Remove temporary files after a serialization failure."""

        with patch(
            "influenza_phylogeny.sequences.fasta.SeqIO.write",
            side_effect=OSError("Simulated write failure"),
        ):
            with pytest.raises(OSError):
                write_fasta(
                    sample_fasta_records,
                    tmp_path / "output.fasta",
                )

        assert list(tmp_path.glob(".fasta_*.tmp")) == []

    def test_incomplete_write_is_rejected(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Reject writes reporting fewer records than expected."""

        with patch(
            "influenza_phylogeny.sequences.fasta.SeqIO.write",
            return_value=1,
        ):
            with pytest.raises(OSError, match="FASTA write incomplete"):
                write_fasta(
                    sample_fasta_records,
                    tmp_path / "incomplete.fasta",
                )

        assert not (tmp_path / "incomplete.fasta").exists()
        assert list(tmp_path.glob(".fasta_*.tmp")) == []

    def test_failed_replacement_preserves_existing_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """A failed atomic replacement must preserve the old file."""

        output_path = tmp_path / "existing.fasta"

        output_path.write_text(
            ">ORIGINAL\nAAAA\n",
            encoding="utf-8",
        )

        original = output_path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.fasta.os.replace",
            side_effect=OSError("Simulated replacement failure"),
        ):
            with pytest.raises(OSError, match="Simulated replacement failure"):
                write_fasta(
                    sample_fasta_records,
                    output_path,
                    overwrite=True,
                )

        assert output_path.read_bytes() == original

    def test_failed_publication_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Remove temporary files if publishing the output fails."""

        with patch(
            "influenza_phylogeny.sequences.fasta.os.link",
            side_effect=OSError("Simulated publication failure"),
        ):
            with pytest.raises(OSError, match="Simulated publication failure"):
                write_fasta(
                    sample_fasta_records,
                    tmp_path / "output.fasta",
                )

        assert list(tmp_path.glob(".fasta_*.tmp")) == []

    def test_concurrent_file_creation_does_not_overwrite(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Protect a destination created after the initial existence check."""

        output_path = tmp_path / "concurrent.fasta"

        original_link = os.link

        def simulate_concurrent_creation(
            source: str | os.PathLike[str],
            target: str | os.PathLike[str],
        ) -> None:
            output_path.write_text(
                ">OTHER_PROCESS\nCCCC\n",
                encoding="utf-8",
            )

            original_link(source, target)

        with patch(
            "influenza_phylogeny.sequences.fasta.os.link",
            side_effect=simulate_concurrent_creation,
        ):
            with pytest.raises(FileExistsError):
                write_fasta(sample_fasta_records, output_path)

        assert output_path.read_text(encoding="utf-8") == (
            ">OTHER_PROCESS\nCCCC\n"
        )

    def test_successful_write_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_fasta_records: list[SeqRecord],
    ):
        """Successful writes must leave no temporary files behind."""

        write_fasta(
            sample_fasta_records,
            tmp_path / "output.fasta",
        )

        assert list(tmp_path.glob(".fasta_*.tmp")) == []

# ============================================================
# _validate_record_structure()
# ============================================================

class TestValidateRecordStructure:
    """Tests for structural integrity of sequence collections."""

    def test_accepts_valid_records(self):
        """Accept records with unique identifiers and nonempty sequences."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("GGCC"), id="SEQ_B"),
        ]

        assert _validate_record_structure(records) is None

    def test_accepts_single_record(self):
        """Structural validation does not enforce phylogenetic sample size."""

        records = [SeqRecord(Seq("ATGC"), id="SEQ_A")]

        assert _validate_record_structure(records) is None

    def test_rejects_empty_collection(self):
        """Reject collections containing no records."""

        with pytest.raises(ValueError, match="At least one sequence"):
            _validate_record_structure([])

    def test_rejects_non_seqrecord(self):
        """Reject objects that are not Biopython SeqRecords."""

        records = [ # pyright: ignore[reportUnknownVariableType]
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            "ATGC",
        ]

        with pytest.raises(TypeError, match="must be a SeqRecord"):
            _validate_record_structure(
                records,   # pyright: ignore[reportArgumentType]
            )

    @pytest.mark.parametrize(
        "invalid_id",
        [
            "",
            " ",
            "\t\n",
        ],
    )
    def test_rejects_empty_identifiers(self, invalid_id: str):
        """Reject missing or whitespace-only record identifiers."""

        record = SeqRecord(Seq("ATGC"), id=invalid_id)

        with pytest.raises(ValueError, match="missing or empty identifier"):
            _validate_record_structure([record])

    @pytest.mark.parametrize(
        "invalid_id",
        [
            " SEQ_A",
            "SEQ_A ",
            "SEQ A",
            "SEQ\tA",
            "SEQ\nA",
        ],
    )
    def test_rejects_identifier_whitespace(self, invalid_id: str):
        """Reject whitespace anywhere within a sequence identifier."""

        record = SeqRecord(Seq("ATGC"), id=invalid_id)

        with pytest.raises(ValueError, match="containing whitespace"):
            _validate_record_structure([record])

    def test_rejects_duplicate_identifiers(self):
        """Reject duplicate record identifiers."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("GGCC"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="Duplicate sequence identifier"):
            _validate_record_structure(records)

    def test_rejects_empty_sequence(self):
        """Reject records with zero sequence residues."""

        record = SeqRecord(Seq(""), id="SEQ_A")

        with pytest.raises(ValueError, match="missing or empty"):
            _validate_record_structure([record])

    def test_rejects_missing_sequence(self):
        """Reject records without a sequence object."""

        record = SeqRecord(None, id="SEQ_A")

        with pytest.raises(ValueError, match="missing or empty"):
            _validate_record_structure([record])

    def test_does_not_modify_records(self):
        """Structural validation must not modify input records."""

        records = [
            SeqRecord(Seq("atgc"), id="SEQ_A"),
            SeqRecord(Seq("ggcc"), id="SEQ_B"),
        ]

        original = deepcopy(records)

        _validate_record_structure(records)

        assert [record.id for record in records] == [
            record.id for record in original
        ]

        assert [str(record.seq) for record in records] == [
            str(record.seq) for record in original
        ]

# ============================================================
# _validate_sequence_alphabet()
# ============================================================

class TestValidateSequenceAlphabet:
    """Tests for nucleotide and protein residue alphabets."""

    @pytest.mark.parametrize(
        "sequence",
        [
            "ACGT",
            "acgt",
            "AcGt",
            "ACGTRYSWKMBDHVN",
            "ACGU",
            "acgu",
        ],
    )
    def test_accepts_valid_nucleotides(self, sequence: str):
        """Accept DNA, RNA, and standard IUPAC ambiguity codes."""

        assert _validate_sequence_alphabet(
            sequence,
            "nucleotide",
        ) is None

    @pytest.mark.parametrize(
        "sequence",
        [
            "ACDEFGHIKLMNPQRSTVWY",
            "acdefghiklmnpqrstvwy",
            "BJZX",
            "UO",
            "MKTIIALSYIFCLVFA",
        ],
    )
    def test_accepts_valid_proteins(self, sequence: str):
        """Accept standard, ambiguous, and special amino-acid symbols."""

        assert _validate_sequence_alphabet(
            sequence,
            "protein",
        ) is None

    def test_rejects_empty_sequence(self):
        """Reject empty sequence strings."""

        with pytest.raises(ValueError, match="empty sequence"):
            _validate_sequence_alphabet("", "nucleotide")

    @pytest.mark.parametrize(
        "sequence",
        [
            "ATGC-",
            "ATGC123",
            "ATGC?",
            "ATGC*",
            "ATGC XYZ",
        ],
    )
    def test_rejects_invalid_nucleotide_residues(self, sequence: str):
        """Reject gaps, digits, stops, and other invalid characters."""

        with pytest.raises(ValueError, match="invalid residues"):
            _validate_sequence_alphabet(sequence, "nucleotide")

    @pytest.mark.parametrize(
        "sequence",
        [
            "MKT-",
            "MKT*",
            "MKT123",
            "MKT?",
            "MKT ABC",
        ],
    )
    def test_rejects_invalid_protein_residues(self, sequence: str):
        """Reject invalid protein sequence characters."""

        with pytest.raises(ValueError, match="invalid residues"):
            _validate_sequence_alphabet(sequence, "protein")

    @pytest.mark.parametrize(
        "sequence",
        [
            "ATGU",
            "AUGT",
            "TTUU",
            "atgu",
        ],
    )
    def test_rejects_mixed_t_and_u(self, sequence: str):
        """Reject individual nucleotide sequences mixing T and U."""

        with pytest.raises(ValueError, match="both T and U"):
            _validate_sequence_alphabet(sequence, "nucleotide")

    def test_rejects_invalid_sequence_type(self):
        """Reject unsupported biological sequence types."""

        with pytest.raises(ValueError, match="sequence_type"):
            _validate_sequence_alphabet(
                "ATGC",
                "invalid",  # pyright: ignore[reportArgumentType]
            )

    def test_does_not_modify_sequence(self):
        """Alphabet validation must not normalize the supplied string."""

        sequence = "aTgCn"

        _validate_sequence_alphabet(sequence, "nucleotide")

        assert sequence == "aTgCn"

# ============================================================
# _validate_nucleotide_collection()
# ============================================================

class TestValidateNucleotideCollection:
    """Tests for DNA/RNA representation consistency."""

    def test_accepts_dna_collection(self):
        """Accept collections containing thymine but no uracil."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("TTAA"), id="SEQ_B"),
        ]

        assert _validate_nucleotide_collection(records) is None

    def test_accepts_rna_collection(self):
        """Accept collections containing uracil but no thymine."""

        records = [
            SeqRecord(Seq("AUGC"), id="SEQ_A"),
            SeqRecord(Seq("UUAA"), id="SEQ_B"),
        ]

        assert _validate_nucleotide_collection(records) is None

    def test_accepts_sequences_without_t_or_u(self):
        """Accept sequences compatible with either DNA or RNA."""

        records = [
            SeqRecord(Seq("ACGACG"), id="SEQ_A"),
            SeqRecord(Seq("GGCCAA"), id="SEQ_B"),
        ]

        assert _validate_nucleotide_collection(records) is None

    def test_accepts_ambiguous_sequence_with_dna(self):
        """Accept a sequence lacking T/U alongside DNA records."""

        records = [
            SeqRecord(Seq("ACGACG"), id="SEQ_A"),
            SeqRecord(Seq("ATGCTT"), id="SEQ_B"),
        ]

        assert _validate_nucleotide_collection(records) is None

    def test_accepts_ambiguous_sequence_with_rna(self):
        """Accept a sequence lacking T/U alongside RNA records."""

        records = [
            SeqRecord(Seq("ACGACG"), id="SEQ_A"),
            SeqRecord(Seq("AUGCUU"), id="SEQ_B"),
        ]

        assert _validate_nucleotide_collection(records) is None

    def test_rejects_mixed_dna_rna_collection(self):
        """Reject collections containing both DNA and RNA representations."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("AUGC"), id="SEQ_B"),
        ]

        with pytest.raises(ValueError, match="mixes DNA and RNA"):
            _validate_nucleotide_collection(records)

    def test_rejects_mixed_t_u_within_record(self):
        """Reject a collection containing an individual mixed T/U record."""

        records = [
            SeqRecord(Seq("ACGA"), id="SEQ_A"),
            SeqRecord(Seq("ATGU"), id="SEQ_B"),
        ]

        with pytest.raises(ValueError, match="both T and U"):
            _validate_nucleotide_collection(records)

    def test_is_case_insensitive(self):
        """Detect DNA/RNA mixing regardless of capitalization."""

        records = [
            SeqRecord(Seq("atgc"), id="SEQ_A"),
            SeqRecord(Seq("augc"), id="SEQ_B"),
        ]

        with pytest.raises(ValueError, match="mixes DNA and RNA"):
            _validate_nucleotide_collection(records)

    def test_does_not_modify_records(self):
        """Collection validation must preserve original sequences."""

        records = [
            SeqRecord(Seq("atgc"), id="SEQ_A"),
            SeqRecord(Seq("ggcc"), id="SEQ_B"),
        ]

        original = [str(record.seq) for record in records]

        _validate_nucleotide_collection(records)

        assert [str(record.seq) for record in records] == original

# ============================================================
# _normalize_sequence()
# ============================================================

class TestNormalizeSequence:
    """Tests for non-mutating sequence capitalization."""

    def test_converts_lowercase_to_uppercase(self):
        """Normalize lowercase residues."""

        record = SeqRecord(Seq("atgcnn"), id="SEQ_A")

        result = _normalize_sequence(record)

        assert str(result.seq) == "ATGCNN"

    def test_converts_mixed_case_to_uppercase(self):
        """Normalize mixed-case residues."""

        record = SeqRecord(Seq("aTgCnN"), id="SEQ_A")

        result = _normalize_sequence(record)

        assert str(result.seq) == "ATGCNN"

    def test_preserves_uppercase_sequence(self):
        """Leave already-uppercase sequence content unchanged."""

        record = SeqRecord(Seq("ATGCNN"), id="SEQ_A")

        result = _normalize_sequence(record)

        assert str(result.seq) == "ATGCNN"

    def test_preserves_identifier_and_description(self):
        """Preserve identifying information."""

        record = SeqRecord(
            Seq("atgc"),
            id="SEQ_A",
            name="Influenza_HA",
            description="Synthetic influenza sequence",
        )

        result = _normalize_sequence(record)

        assert result.id == record.id
        assert result.name == record.name
        assert result.description == record.description

    def test_does_not_modify_original(self):
        """Normalization must not mutate the caller's SeqRecord."""

        record = SeqRecord(Seq("atgc"), id="SEQ_A")

        result = _normalize_sequence(record)

        assert str(record.seq) == "atgc"
        assert str(result.seq) == "ATGC"
        assert result is not record

    def test_preserves_annotations(self):
        """Preserve general sequence annotations."""

        record = SeqRecord(
            Seq("atgc"),
            id="SEQ_A",
            annotations={"organism": "Influenza A virus"},
        )

        result = _normalize_sequence(record)

        assert result.annotations == record.annotations
        assert result.annotations is not record.annotations

    def test_preserves_database_cross_references(self):
        """Preserve database cross-references."""

        record = SeqRecord(
            Seq("atgc"),
            id="SEQ_A",
            dbxrefs=["GenBank:ABC123"],
        )

        result = _normalize_sequence(record)

        assert result.dbxrefs == record.dbxrefs
        assert result.dbxrefs is not record.dbxrefs

    def test_preserves_letter_annotations(self):
        """Preserve per-residue annotations during normalization."""

        record = SeqRecord(Seq("atgc"), id="SEQ_A")

        record.letter_annotations["quality"] = [30, 31, 32, 33]

        result = _normalize_sequence(record)

        assert result.letter_annotations["quality"] == [30, 31, 32, 33]
        assert result.letter_annotations is not record.letter_annotations

    def test_rejects_missing_sequence(self):
        """Reject records without sequence content."""

        record = SeqRecord(None, id="SEQ_A")

        with pytest.raises(ValueError, match="without sequence content"):
            _normalize_sequence(record)

# ============================================================
# summarize_sequences()
# ============================================================

class TestSummarizeSequences:
    """Tests for non-destructive biological sequence diagnostics."""

    # --------------------------------------------------------
    # Nucleotide representation
    # --------------------------------------------------------

    def test_identifies_dna(self):
        """Identify nucleotide sequences containing T but not U."""

        records = [
            SeqRecord(Seq("ATGCTT"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["representation"] == "DNA"
        assert result[0]["mixed_t_u"] is False

    def test_identifies_rna(self):
        """Identify nucleotide sequences containing U but not T."""

        records = [
            SeqRecord(Seq("AUGCUU"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["representation"] == "RNA"
        assert result[0]["mixed_t_u"] is False

    def test_identifies_indeterminate_representation(self):
        """Identify sequences containing neither T nor U."""

        records = [
            SeqRecord(Seq("ACGACG"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["representation"] == "indeterminate"
        assert result[0]["mixed_t_u"] is False

    def test_identifies_mixed_t_u(self):
        """Flag nucleotide sequences containing both T and U."""

        records = [
            SeqRecord(Seq("ATGCUU"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["representation"] == "mixed"
        assert result[0]["mixed_t_u"] is True

    def test_representation_is_case_insensitive(self):
        """Recognize nucleotide representation regardless of case."""

        records = [
            SeqRecord(Seq("augcuu"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["representation"] == "RNA"

    # --------------------------------------------------------
    # Ambiguity diagnostics
    # --------------------------------------------------------

    def test_counts_nucleotide_ambiguity(self):
        """Count standard IUPAC nucleotide ambiguity symbols."""

        records = [
            SeqRecord(Seq("ACGTRYSWKMBDHVN"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["length"] == 15
        assert result[0]["ambiguous_count"] == 11
        assert result[0]["ambiguous_fraction"] == pytest.approx(11 / 15)

    def test_counts_protein_ambiguity(self):
        """Count B, J, Z, and X as ambiguous amino-acid symbols."""

        records = [
            SeqRecord(Seq("ACDEBJZX"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "protein")

        assert result[0]["ambiguous_count"] == 4
        assert result[0]["ambiguous_fraction"] == pytest.approx(4 / 8)

    def test_does_not_count_u_o_as_protein_ambiguity(self):
        """Treat U and O as specific amino acids, not ambiguity codes."""

        records = [
            SeqRecord(Seq("ACDEUO"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "protein")

        assert result[0]["ambiguous_count"] == 0
        assert result[0]["ambiguous_fraction"] == 0.0

    def test_handles_lowercase_ambiguity(self):
        """Count ambiguity symbols regardless of capitalization."""

        records = [
            SeqRecord(Seq("acgtnn"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["ambiguous_count"] == 2
        assert result[0]["ambiguous_fraction"] == pytest.approx(2 / 6)

    # --------------------------------------------------------
    # GC fraction
    # --------------------------------------------------------

    def test_calculates_gc_fraction(self):
        """Calculate GC fraction among unambiguous nucleotide positions."""

        records = [
            SeqRecord(Seq("ACGTTG"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["gc_fraction"] == pytest.approx(3 / 6)

    def test_excludes_ambiguous_bases_from_gc_denominator(self):
        """Exclude ambiguity symbols from GC calculations."""

        records = [
            SeqRecord(Seq("ACGNN"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["gc_fraction"] == pytest.approx(2 / 3)

    def test_excludes_invalid_residues_from_gc_denominator(self):
        """Exclude invalid characters from GC calculations."""

        records = [
            SeqRecord(Seq("ACG--"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["gc_fraction"] == pytest.approx(2 / 3)

    def test_returns_none_when_gc_cannot_be_calculated(self):
        """Return None when no unambiguous nucleotide positions exist."""

        records = [
            SeqRecord(Seq("NNNN"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["gc_fraction"] is None

    def test_protein_gc_fraction_is_none(self):
        """Do not calculate GC fraction for protein sequences."""

        records = [
            SeqRecord(Seq("MKTIIALSY"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "protein")

        assert result[0]["gc_fraction"] is None

    # --------------------------------------------------------
    # Invalid-residue diagnostics
    # --------------------------------------------------------

    def test_counts_invalid_residues(self):
        """Count all invalid residue occurrences."""

        records = [
            SeqRecord(Seq("ATGC--123"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["invalid_count"] == 5

    def test_reports_unique_invalid_symbols(self):
        """Report each distinct invalid symbol once."""

        records = [
            SeqRecord(Seq("ATGC--11"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["invalid_symbols"] == "-, 1"

    def test_valid_sequence_has_no_invalid_residues(self):
        """Return zero invalid residues for valid sequences."""

        records = [
            SeqRecord(Seq("ATGCNN"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert result[0]["invalid_count"] == 0
        assert result[0]["invalid_symbols"] == ""

    def test_reports_invalid_protein_residues(self):
        """Identify invalid symbols in protein sequences."""

        records = [
            SeqRecord(Seq("MKT-*"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "protein")

        assert result[0]["invalid_count"] == 2
        assert result[0]["invalid_symbols"] == "*, -"

    # --------------------------------------------------------
    # Output structure and ordering
    # --------------------------------------------------------

    def test_preserves_record_order(self):
        """Return summaries in the original sequence order."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_Z"),
            SeqRecord(Seq("GGCC"), id="SEQ_A"),
            SeqRecord(Seq("TTAA"), id="SEQ_M"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert [summary["sequence_id"] for summary in result] == [
            "SEQ_Z",
            "SEQ_A",
            "SEQ_M",
        ]

    def test_returns_expected_fields(self):
        """Return the complete SequenceSummary schema."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "nucleotide")

        assert set(result[0]) == {
            "sequence_id",
            "sequence_type",
            "length",
            "ambiguous_count",
            "ambiguous_fraction",
            "gc_fraction",
            "representation",
            "invalid_count",
            "invalid_symbols",
            "mixed_t_u",
        }

    def test_protein_representation_is_none(self):
        """Do not assign DNA/RNA representation to protein sequences."""

        records = [
            SeqRecord(Seq("MKTIIALSY"), id="SEQ_A"),
        ]

        result = summarize_sequences(records, "protein")

        assert result[0]["representation"] is None
        assert result[0]["mixed_t_u"] is False

    def test_does_not_modify_original_records(self):
        """Diagnostics must not alter sequence content or identifiers."""

        records = [
            SeqRecord(Seq("atgcNN"), id="SEQ_A"),
            SeqRecord(Seq("ggcc"), id="SEQ_B"),
        ]

        original_sequences = [str(record.seq) for record in records]
        original_ids = [record.id for record in records]

        summarize_sequences(records, "nucleotide")

        assert [str(record.seq) for record in records] == original_sequences
        assert [record.id for record in records] == original_ids

    # --------------------------------------------------------
    # Input validation
    # --------------------------------------------------------

    def test_rejects_invalid_sequence_type(self):
        """Reject unsupported biological sequence types."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="sequence_type"):
            summarize_sequences(
                records,
                "invalid",  # pyright: ignore[reportArgumentType]
            )

    def test_rejects_empty_collection(self):
        """Reject empty sequence collections."""

        with pytest.raises(ValueError, match="At least one sequence"):
            summarize_sequences([], "nucleotide")

    def test_rejects_duplicate_identifiers(self):
        """Propagate structural validation errors."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("GGCC"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="Duplicate sequence identifier"):
            summarize_sequences(records, "nucleotide")

# ============================================================
# write_sequence_summary()
# ============================================================

class TestWriteSequenceSummary:
    """Tests for safe CSV export of sequence-quality diagnostics."""

    # --------------------------------------------------------
    # Successful writes
    # --------------------------------------------------------

    def test_creates_csv_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Create a CSV file at the requested destination."""

        output_path = tmp_path / "summary.csv"

        result = write_sequence_summary(
            sample_summaries,
            output_path,
        )

        assert result == output_path
        assert output_path.is_file()

    def test_writes_expected_headers(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Write the exact diagnostic schema in the defined order."""

        output_path = tmp_path / "summary.csv"

        write_sequence_summary(sample_summaries, output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            reader = csv.reader(handle)
            headers = next(reader)

        assert headers == list(SEQUENCE_SUMMARY_COLUMNS)

    def test_preserves_summary_order(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Preserve the original order of diagnostic summaries."""

        output_path = tmp_path / "summary.csv"

        write_sequence_summary(sample_summaries, output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.DictReader(handle))

        assert [row["sequence_id"] for row in rows] == [
            "SEQ_A",
            "SEQ_B",
        ]

    def test_preserves_numeric_values(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Preserve numeric diagnostic values without rounding."""

        output_path = tmp_path / "summary.csv"

        write_sequence_summary(sample_summaries, output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.DictReader(handle))

        assert int(rows[0]["length"]) == 6
        assert int(rows[0]["ambiguous_count"]) == 2

        assert float(rows[0]["ambiguous_fraction"]) == pytest.approx(2 / 6)
        assert float(rows[0]["gc_fraction"]) == pytest.approx(2 / 4)

    def test_writes_none_as_empty_field(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Represent missing optional values as empty CSV fields."""

        output_path = tmp_path / "summary.csv"

        write_sequence_summary(sample_summaries, output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.DictReader(handle))

        assert rows[1]["gc_fraction"] == ""
        assert rows[1]["representation"] == ""

    def test_preserves_boolean_values(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Serialize Boolean diagnostics consistently."""

        output_path = tmp_path / "summary.csv"

        write_sequence_summary(sample_summaries, output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.DictReader(handle))

        assert rows[0]["mixed_t_u"] == "False"
        assert rows[1]["mixed_t_u"] == "False"

    def test_accepts_string_path(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Accept string paths as well as Path objects."""

        output_path = tmp_path / "summary.csv"

        result = write_sequence_summary(
            sample_summaries,
            str(output_path),
        )

        assert result == output_path

    def test_does_not_modify_summaries(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Writing must not mutate the supplied diagnostic dictionaries."""

        from copy import deepcopy

        original = deepcopy(sample_summaries)

        write_sequence_summary(
            sample_summaries,
            tmp_path / "summary.csv",
        )

        assert sample_summaries == original

    # --------------------------------------------------------
    # Input validation
    # --------------------------------------------------------

    def test_rejects_empty_collection(self, tmp_path: Path):
        """Reject empty diagnostic collections."""

        with pytest.raises(ValueError, match="empty collection"):
            write_sequence_summary([], tmp_path / "summary.csv")

    def test_rejects_missing_fields(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Reject summaries missing required schema fields."""

        incomplete = dict(sample_summaries[0])
        del incomplete["gc_fraction"]

        with pytest.raises(ValueError, match="missing required fields"):
            write_sequence_summary(
                [incomplete],  # pyright: ignore[reportArgumentType]
                tmp_path / "summary.csv",
            )

    def test_rejects_unexpected_fields(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Reject summaries containing fields outside the schema."""

        unexpected = dict(sample_summaries[0])
        unexpected["extra_field"] = "unexpected"

        with pytest.raises(ValueError, match="unexpected fields"):
            write_sequence_summary(
                [unexpected],  # pyright: ignore[reportArgumentType]
                tmp_path / "summary.csv",
            )

    def test_rejects_missing_parent_directory(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Do not automatically create missing output directories."""

        output_path = tmp_path / "missing" / "summary.csv"

        with pytest.raises(FileNotFoundError):
            write_sequence_summary(sample_summaries, output_path)

        assert not output_path.parent.exists()

    # --------------------------------------------------------
    # Overwrite protection
    # --------------------------------------------------------

    def test_rejects_existing_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Do not overwrite existing reports by default."""

        output_path = tmp_path / "existing.csv"
        output_path.write_text("ORIGINAL CONTENT", encoding="utf-8")

        original = output_path.read_bytes()

        with pytest.raises(FileExistsError):
            write_sequence_summary(sample_summaries, output_path)

        assert output_path.read_bytes() == original

    def test_overwrite_replaces_existing_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Allow explicit replacement of an existing report."""

        output_path = tmp_path / "existing.csv"
        output_path.write_text("ORIGINAL CONTENT", encoding="utf-8")

        write_sequence_summary(
            sample_summaries,
            output_path,
            overwrite=True,
        )

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.DictReader(handle))

        assert len(rows) == 2
        assert rows[0]["sequence_id"] == "SEQ_A"

    # --------------------------------------------------------
    # Failure recovery
    # --------------------------------------------------------

    def test_failed_serialization_preserves_existing_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """A failed CSV write must preserve existing output."""

        output_path = tmp_path / "existing.csv"
        output_path.write_text("ORIGINAL CONTENT", encoding="utf-8")

        original = output_path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.fasta.csv.DictWriter.writerow",
            side_effect=OSError("Simulated CSV write failure"),
        ):
            with pytest.raises(OSError, match="Simulated CSV write failure"):
                write_sequence_summary(
                    sample_summaries,
                    output_path,
                    overwrite=True,
                )

        assert output_path.read_bytes() == original

    def test_failed_serialization_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Remove temporary files after a CSV write failure."""

        with patch(
            "influenza_phylogeny.sequences.fasta.csv.DictWriter.writerow",
            side_effect=OSError("Simulated CSV write failure"),
        ):
            with pytest.raises(OSError):
                write_sequence_summary(
                    sample_summaries,
                    tmp_path / "summary.csv",
                )

        assert list(tmp_path.glob(".summary_*.tmp")) == []

    def test_failed_replacement_preserves_existing_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """A failed atomic replacement must preserve previous output."""

        output_path = tmp_path / "existing.csv"
        output_path.write_text("ORIGINAL CONTENT", encoding="utf-8")

        original = output_path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.fasta.os.replace",
            side_effect=OSError("Simulated replacement failure"),
        ):
            with pytest.raises(OSError, match="Simulated replacement failure"):
                write_sequence_summary(
                    sample_summaries,
                    output_path,
                    overwrite=True,
                )

        assert output_path.read_bytes() == original

    def test_failed_publication_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Remove temporary files when publication fails."""

        with patch(
            "influenza_phylogeny.sequences.fasta.os.link",
            side_effect=OSError("Simulated publication failure"),
        ):
            with pytest.raises(OSError, match="Simulated publication failure"):
                write_sequence_summary(
                    sample_summaries,
                    tmp_path / "summary.csv",
                )

        assert list(tmp_path.glob(".summary_*.tmp")) == []

    def test_successful_write_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_summaries: list[SequenceSummary],
    ):
        """Successful writes must leave no temporary files."""

        write_sequence_summary(
            sample_summaries,
            tmp_path / "summary.csv",
        )

        assert list(tmp_path.glob(".summary_*.tmp")) == []

# ============================================================
# validate_sequences()
# ============================================================

class TestValidateSequences:
    """Integration tests for biological sequence validation and normalization."""

    # --------------------------------------------------------
    # Valid nucleotide collections
    # --------------------------------------------------------

    def test_accepts_valid_dna_collection(self):
        """Validate DNA sequences containing standard nucleotide residues."""

        records = [
            SeqRecord(Seq("ATGCTT"), id="SEQ_A"),
            SeqRecord(Seq("GGCCAA"), id="SEQ_B"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert len(result) == 2
        assert [record.id for record in result] == ["SEQ_A", "SEQ_B"]

    def test_accepts_valid_rna_collection(self):
        """Validate RNA sequences containing uracil instead of thymine."""

        records = [
            SeqRecord(Seq("AUGCUU"), id="SEQ_A"),
            SeqRecord(Seq("GGCCAA"), id="SEQ_B"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert len(result) == 2
        assert str(result[0].seq) == "AUGCUU"

    def test_accepts_nucleotide_ambiguity_codes(self):
        """Accept standard IUPAC nucleotide ambiguity symbols."""

        records = [
            SeqRecord(Seq("ACGTRYSWKMBDHVN"), id="SEQ_A"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert str(result[0].seq) == "ACGTRYSWKMBDHVN"

    # --------------------------------------------------------
    # Valid protein collections
    # --------------------------------------------------------

    def test_accepts_standard_protein_sequence(self):
        """Accept sequences containing standard amino acids."""

        records = [
            SeqRecord(Seq("MKTIIALSYIFCLVFA"), id="PROTEIN_A"),
        ]

        result = validate_sequences(records, "protein")

        assert str(result[0].seq) == "MKTIIALSYIFCLVFA"

    def test_accepts_protein_ambiguity_and_special_residues(self):
        """Accept B, J, Z, X, U, and O in protein sequences."""

        records = [
            SeqRecord(Seq("ACDEBJZXUO"), id="PROTEIN_A"),
        ]

        result = validate_sequences(records, "protein")

        assert str(result[0].seq) == "ACDEBJZXUO"

    # --------------------------------------------------------
    # Normalization and preservation
    # --------------------------------------------------------

    def test_normalizes_lowercase_sequences(self):
        """Convert lowercase residues to uppercase."""

        records = [
            SeqRecord(Seq("atgcnn"), id="SEQ_A"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert str(result[0].seq) == "ATGCNN"

    def test_normalizes_mixed_case_sequences(self):
        """Convert mixed-case residues to uppercase."""

        records = [
            SeqRecord(Seq("aTgCnN"), id="SEQ_A"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert str(result[0].seq) == "ATGCNN"

    def test_preserves_original_records(self):
        """Validation must not modify caller-owned records."""

        records = [
            SeqRecord(Seq("atgc"), id="SEQ_A"),
            SeqRecord(Seq("ggcc"), id="SEQ_B"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert str(records[0].seq) == "atgc"
        assert str(records[1].seq) == "ggcc"

        assert str(result[0].seq) == "ATGC"
        assert str(result[1].seq) == "GGCC"

        assert result[0] is not records[0]
        assert result[1] is not records[1]

    def test_preserves_record_order(self):
        """Return validated records in their original order."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_Z"),
            SeqRecord(Seq("GGCC"), id="SEQ_A"),
            SeqRecord(Seq("TTAA"), id="SEQ_M"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert [record.id for record in result] == [
            "SEQ_Z",
            "SEQ_A",
            "SEQ_M",
        ]

    def test_preserves_metadata(self):
        """Preserve sequence annotations during normalization."""

        record = SeqRecord(
            Seq("atgc"),
            id="SEQ_A",
            description="Synthetic influenza sequence",
            annotations={"organism": "Influenza A virus"},
        )

        result = validate_sequences([record], "nucleotide")

        assert result[0].description == record.description
        assert result[0].annotations == record.annotations
        assert result[0].annotations is not record.annotations

    # --------------------------------------------------------
    # Error propagation
    # --------------------------------------------------------

    def test_rejects_invalid_sequence_type(self):
        """Reject unsupported sequence types before processing records."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="sequence_type"):
            validate_sequences(
                records,
                "invalid",  # pyright: ignore[reportArgumentType]
            )

    def test_rejects_empty_collection(self):
        """Propagate structural validation errors."""

        with pytest.raises(ValueError, match="At least one sequence"):
            validate_sequences([], "nucleotide")

    def test_rejects_duplicate_identifiers(self):
        """Reject records with duplicate identifiers."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("GGCC"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="Duplicate sequence identifier"):
            validate_sequences(records, "nucleotide")

    def test_rejects_identifier_whitespace(self):
        """Reject identifiers containing whitespace."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ A"),
        ]

        with pytest.raises(ValueError, match="containing whitespace"):
            validate_sequences(records, "nucleotide")

    def test_rejects_invalid_nucleotide_residues(self):
        """Propagate nucleotide alphabet validation errors."""

        records = [
            SeqRecord(Seq("ATGC-123"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="invalid residues"):
            validate_sequences(records, "nucleotide")

    def test_rejects_invalid_protein_residues(self):
        """Reject alignment gaps and stop symbols in protein inputs."""

        records = [
            SeqRecord(Seq("MKT-*"), id="PROTEIN_A"),
        ]

        with pytest.raises(ValueError, match="invalid residues"):
            validate_sequences(records, "protein")

    def test_rejects_mixed_t_u_within_sequence(self):
        """Reject individual nucleotide sequences containing T and U."""

        records = [
            SeqRecord(Seq("ATGU"), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="both T and U"):
            validate_sequences(records, "nucleotide")

    def test_rejects_mixed_dna_rna_collection(self):
        """Reject collections mixing DNA and RNA representations."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
            SeqRecord(Seq("AUGC"), id="SEQ_B"),
        ]

        with pytest.raises(ValueError, match="mixes DNA and RNA"):
            validate_sequences(records, "nucleotide")

    def test_rejects_empty_sequence(self):
        """Reject records without sequence residues."""

        records = [
            SeqRecord(Seq(""), id="SEQ_A"),
        ]

        with pytest.raises(ValueError, match="missing or empty"):
            validate_sequences(records, "nucleotide")

    def test_accepts_single_record(self):
        """Allow single-record validation without requiring phylogenetic sample size."""

        records = [
            SeqRecord(Seq("ATGC"), id="SEQ_A"),
        ]

        result = validate_sequences(records, "nucleotide")

        assert len(result) == 1
        assert result[0].id == "SEQ_A"