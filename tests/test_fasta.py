"""
Unit tests for influenza_phylogeny.sequences.fasta.

Tests cover FASTA parsing, file validation, record ordering,
and preservation of sequence content.
"""

import pytest
import os

from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.fasta import (
    read_fasta,
    write_fasta,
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
                records,  # pyright: ignore[reportUnknownArgumentType]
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