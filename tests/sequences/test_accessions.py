"""
Unit tests for influenza_phylogeny.sequences.accessions.

Tests are organized by function as the module is developed.
"""
# pyright: reportPrivateUsage=false

import pytest

import csv

from io import StringIO
from unittest.mock import patch

from pathlib import Path
from typing import Literal

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.accessions import (
    ACCESSION_CSV_COLUMNS,
    create_accession_template,
    read_accession_csv,
    validate_accessions,
    fetch_sequences,
    _fetch_batch
)

@pytest.fixture(scope="module")
def original_csv_dir() -> Path:
    """Return the directory containing original coursework CSV fixtures."""

    return Path(__file__).resolve().parent.parent / "fixtures"

# Helper for tests on fetch_sequence()
def make_sequence_record(
    accession: str,
    sequence: str = "ATGCGTACGTAG",
) -> SeqRecord:
    """Create a synthetic SeqRecord for retrieval tests."""

    return SeqRecord(
        Seq(sequence),
        id=accession,
        description="Synthetic retrieval test sequence",
    )

# ============================================================
# validate_accessions()
# ============================================================

class TestValidateAccessions:
    """Tests for accession identifier validation and normalization."""

    # --------------------------------------------------------
    # Valid inputs
    # --------------------------------------------------------

    def test_valid_accessions(self):
        """Accept valid accession strings without modification."""

        accessions = ["CY123456", "AB123456", "NP_123456"]

        result = validate_accessions(accessions)

        assert result == accessions

    def test_strips_surrounding_whitespace(self):
        """Remove surrounding whitespace from accession identifiers."""

        accessions = [" CY123456 ", "\tAB123456\n"]

        result = validate_accessions(accessions)

        assert result == ["CY123456", "AB123456"]

    def test_preserves_order(self):
        """Preserve accession order during validation."""

        accessions = ["NP_123456", "CY123456", "AB123456"]

        result = validate_accessions(accessions)

        assert result == accessions

    def test_accepts_tuple(self):
        """Accept tuples as ordered collections."""

        accessions = ("CY123456", "AB123456")

        result = validate_accessions(accessions)

        assert result == ["CY123456", "AB123456"]

    def test_accepts_single_accession(self):
        """Accept a collection containing one accession."""

        result = validate_accessions(["CY123456"])

        assert result == ["CY123456"]

    # --------------------------------------------------------
    # Invalid input containers
    # --------------------------------------------------------

    @pytest.mark.parametrize(
        "invalid_input",
        [
            "CY123456",
            b"CY123456",
            12345,
            None,
            {"CY123456", "AB123456"},
            {"accession": "CY123456"},
        ],
    )
    def test_rejects_invalid_container(self, invalid_input: object):
        """Reject non-sequences and strings passed as containers."""

        with pytest.raises(TypeError, match="ordered sequence"):
            validate_accessions(invalid_input) # pyright: ignore[reportArgumentType]

    def test_rejects_empty_sequence(self):
        """Reject empty accession collections."""

        with pytest.raises(ValueError, match="At least one accession"):
            validate_accessions([])

    # --------------------------------------------------------
    # Invalid accession values
    # --------------------------------------------------------

    @pytest.mark.parametrize(
        "invalid_accession",
        [
            "",
            " ",
            "\t\n",
        ],
    )
    def test_rejects_blank_accession(self, invalid_accession: str):
        """Reject empty or whitespace-only accession values."""

        with pytest.raises(ValueError, match="empty or contains"):
            validate_accessions(["CY123456", invalid_accession])

    @pytest.mark.parametrize(
        "invalid_accession",
        [
            12345,
            None,
            3.14,
            ["AB123456"],
        ],
    )
    def test_rejects_non_string_accession(self, invalid_accession: object):
        """Reject accession values that are not strings."""

        with pytest.raises(TypeError, match="must be a string"):
            validate_accessions(["CY123456", invalid_accession]) # pyright: ignore[reportArgumentType]

    @pytest.mark.parametrize(
        "invalid_accession",
        [
            "CY 123456",
            "CY\t123456",
            "CY\n123456",
        ],
    )
    def test_rejects_embedded_whitespace(self, invalid_accession: str):
        """Reject whitespace occurring within accession identifiers."""

        with pytest.raises(ValueError, match="embedded whitespace"):
            validate_accessions([invalid_accession])

    # --------------------------------------------------------
    # Duplicate detection
    # --------------------------------------------------------

    def test_rejects_exact_duplicates(self):
        """Reject identical accession identifiers."""

        with pytest.raises(ValueError, match="Duplicate accession"):
            validate_accessions(["CY123456", "CY123456"])

    def test_rejects_duplicates_after_normalization(self):
        """Detect duplicates after surrounding whitespace is removed."""

        with pytest.raises(ValueError, match="Duplicate accession"):
            validate_accessions(["CY123456", " CY123456 "])

    def test_preserves_case(self):
        """Do not silently modify accession capitalization."""

        result = validate_accessions(["CY123456", "cy123456"])

        assert result == ["CY123456", "cy123456"]

    # --------------------------------------------------------
    # Mutation and return behavior
    # --------------------------------------------------------

    def test_does_not_modify_original_input(self):
        """Ensure normalization does not mutate the caller's list."""

        accessions = [" CY123456 ", "AB123456"]
        original = accessions.copy()

        result = validate_accessions(accessions)

        assert accessions == original
        assert result == ["CY123456", "AB123456"]
        assert result is not accessions

    def test_returns_list(self):
        """Return a list regardless of the input sequence type."""

        result = validate_accessions(("CY123456",))

        assert isinstance(result, list)

# ============================================================
# read_accession_csv()
# ============================================================

class TestReadAccessionCSV:
    """Tests for CSV-based accession extraction and metadata validation."""

    # --------------------------------------------------------
    # Test fixtures
    # --------------------------------------------------------

    @pytest.fixture
    def valid_csv(self, tmp_path: Path) -> Path:
        """Create a valid influenza strain CSV for testing."""

        csv_path = tmp_path / "influenza_strains.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "A/Solomon Islands/3/2006,464623,EU124177.1,ABU50586.1,TRUE\n"
            "A/Brisbane/59/2007,504904,CY163864.1,AHG96683.1,FALSE\n"
            "B/Malaysia/2506/2004,464417,CY040449.1,ACR15732.1,TRUE\n",
            encoding="utf-8",
        )

        return csv_path

    # --------------------------------------------------------
    # Valid inputs
    # --------------------------------------------------------

    def test_reads_nucleotide_accessions(self, valid_csv: Path):
        """Extract nucleotide accessions in their original order."""

        accessions, metadata = read_accession_csv(
            valid_csv,
            sequence_type="nucleotide",
        )

        assert accessions == [
            "EU124177.1",
            "CY163864.1",
            "CY040449.1",
        ]

        assert len(metadata) == 3

    def test_reads_protein_accessions(self, valid_csv: Path):
        """Extract protein accessions in their original order."""

        accessions, metadata = read_accession_csv(
            valid_csv,
            sequence_type="protein",
        )

        assert accessions == [
            "ABU50586.1",
            "AHG96683.1",
            "ACR15732.1",
        ]

        assert len(metadata) == 3

    def test_preserves_metadata(self, valid_csv: Path):
        """Preserve strain name, taxonomy ID, and vaccine status."""

        _, metadata = read_accession_csv(
            valid_csv,
            sequence_type="nucleotide",
        )

        assert metadata["EU124177.1"] == {
            "name": "A/Solomon Islands/3/2006",
            "taxonomy_id": "464623",
            "vaccine_component": "TRUE",
        }

        assert metadata["CY163864.1"]["vaccine_component"] == "FALSE"

    def test_accepts_string_path(self, valid_csv: Path):
        """Accept string paths as well as Path objects."""

        accessions, _ = read_accession_csv(
            str(valid_csv),
            sequence_type="nucleotide",
        )

        assert len(accessions) == 3

    def test_accepts_reordered_columns(self, tmp_path: Path):
        """Identify columns by header rather than position."""

        csv_path = tmp_path / "reordered.csv"

        csv_path.write_text(
            "protein,vaccine component,name,nucleotide,taxonomy\n"
            "ABU50586.1,TRUE,A/Solomon Islands/3/2006,EU124177.1,464623\n",
            encoding="utf-8",
        )

        accessions, metadata = read_accession_csv(
            csv_path,
            sequence_type="nucleotide",
        )

        assert accessions == ["EU124177.1"]
        assert metadata["EU124177.1"]["taxonomy_id"] == "464623"

    def test_normalizes_header_whitespace(self, tmp_path: Path):
        """Strip surrounding whitespace from column headers."""

        csv_path = tmp_path / "whitespace_headers.csv"

        csv_path.write_text(
            " name , taxonomy , nucleotide , protein , vaccine component \n"
            "Strain A,123,CY123456,AB123456,TRUE\n",
            encoding="utf-8",
        )

        accessions, _ = read_accession_csv(
            csv_path,
            sequence_type="nucleotide",
        )

        assert accessions == ["CY123456"]

    def test_normalizes_field_values(self, tmp_path: Path):
        """Normalize accession and metadata whitespace."""

        csv_path = tmp_path / "whitespace_values.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            " Strain A , 123 , CY123456 , AB123456 , true \n",
            encoding="utf-8",
        )

        accessions, metadata = read_accession_csv(
            csv_path,
            sequence_type="nucleotide",
        )

        assert accessions == ["CY123456"]
        assert metadata["CY123456"] == {
            "name": "Strain A",
            "taxonomy_id": "123",
            "vaccine_component": "TRUE",
        }

    # --------------------------------------------------------
    # File and input validation
    # --------------------------------------------------------

    def test_rejects_missing_file(self, tmp_path: Path):
        """Raise FileNotFoundError when the CSV does not exist."""

        csv_path = tmp_path / "missing.csv"

        with pytest.raises(FileNotFoundError, match="not found"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_invalid_sequence_type(self, valid_csv: Path):
        """Reject unsupported sequence types."""

        with pytest.raises(ValueError, match="sequence_type"):
            read_accession_csv(valid_csv, "invalid")  # type: ignore[arg-type]

    def test_rejects_empty_file(self, tmp_path: Path):
        """Reject a completely empty CSV."""

        csv_path = tmp_path / "empty.csv"
        csv_path.write_text("", encoding="utf-8")

        with pytest.raises(ValueError, match="empty or missing a header"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_header_only_file(self, tmp_path: Path):
        """Reject CSV files containing no strain records."""

        csv_path = tmp_path / "header_only.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="no strain records"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_missing_columns(self, tmp_path: Path):
        """Reject CSV files missing required metadata columns."""

        csv_path = tmp_path / "missing_columns.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein\n"
            "Strain A,123,CY123456,AB123456\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="missing required columns"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_duplicate_headers(self, tmp_path: Path):
        """Reject duplicate column names after normalization."""

        csv_path = tmp_path / "duplicate_headers.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide, nucleotide ,protein,vaccine component\n"
            "Strain A,123,CY123456,CY999999,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="duplicate column headers"):
            read_accession_csv(csv_path, "nucleotide")

    # --------------------------------------------------------
    # Malformed records
    # --------------------------------------------------------

    def test_rejects_too_few_columns(self, tmp_path: Path):
        """Reject rows containing fewer fields than the header."""

        csv_path = tmp_path / "too_few.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,CY123456\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Malformed CSV row 2"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_too_many_columns(self, tmp_path: Path):
        """Reject rows containing more fields than the header."""

        csv_path = tmp_path / "too_many.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,CY123456,AB123456,TRUE,EXTRA\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Malformed CSV row 2"):
            read_accession_csv(csv_path, "nucleotide")

    # --------------------------------------------------------
    # Accession validation
    # --------------------------------------------------------

    def test_rejects_missing_accession(self, tmp_path: Path):
        """Reject rows missing the selected accession type."""

        csv_path = tmp_path / "missing_accession.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Invalid nucleotide accession"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_duplicate_accessions(self, tmp_path: Path):
        """Reject duplicates before they can overwrite metadata."""

        csv_path = tmp_path / "duplicate_accessions.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,CY123456,AB123456,TRUE\n"
            "Strain B,456, CY123456 ,DEF456,FALSE\n",
            encoding="utf-8",
        )

        with pytest.raises(
            ValueError,
            match="Duplicate nucleotide accession",
        ):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_embedded_accession_whitespace(self, tmp_path: Path):
        """Reject malformed accession strings."""

        csv_path = tmp_path / "invalid_accession.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,CY 123456,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="embedded whitespace"):
            read_accession_csv(csv_path, "nucleotide")

    # --------------------------------------------------------
    # Metadata validation
    # --------------------------------------------------------

    def test_rejects_missing_name(self, tmp_path: Path):
        """Reject missing strain names."""

        csv_path = tmp_path / "missing_name.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            ",123,CY123456,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Missing strain name"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_missing_taxonomy(self, tmp_path: Path):
        """Reject missing taxonomy identifiers."""

        csv_path = tmp_path / "missing_taxonomy.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,,CY123456,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Missing taxonomy ID"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_invalid_taxonomy(self, tmp_path: Path):
        """Reject nonnumeric taxonomy identifiers."""

        csv_path = tmp_path / "invalid_taxonomy.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,ABC123,CY123456,AB123456,TRUE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Invalid taxonomy ID"):
            read_accession_csv(csv_path, "nucleotide")

    def test_rejects_invalid_vaccine_status(self, tmp_path: Path):
        """Reject vaccine-component values other than TRUE or FALSE."""

        csv_path = tmp_path / "invalid_vaccine.csv"

        csv_path.write_text(
            "name,taxonomy,nucleotide,protein,vaccine component\n"
            "Strain A,123,CY123456,AB123456,MAYBE\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="Invalid vaccine-component"):
            read_accession_csv(csv_path, "nucleotide")

# ============================================================
# Original coursework CSV regression tests
# ============================================================

class TestOriginalInfluenzaCSVs:
    """Regression tests using the original influenza strain datasets."""

    @pytest.mark.parametrize(
        "filename, sequence_type, expected_first",
        [
            (
                "influenza_strains_07-08_hemagglutinin.csv",
                "nucleotide",
                "EU124177.1",
            ),
            (
                "influenza_strains_07-08_hemagglutinin.csv",
                "protein",
                "ABU50586.1",
            ),
            (
                "influenza_strains_07-08_neuraminidase.csv",
                "nucleotide",
                "EU124136.1",
            ),
            (
                "influenza_strains_07-08_neuraminidase.csv",
                "protein",
                "ABU99068.1",
            ),
        ],
    )
    def test_original_csv_parsing(
        self,
        original_csv_dir: Path,
        filename: str,
        sequence_type: Literal["nucleotide", "protein"],
        expected_first: str,
    ):
        """Verify accession extraction from original coursework CSVs."""

        csv_path = original_csv_dir / filename

        accessions, metadata = read_accession_csv(
            csv_path,
            sequence_type,
        )

        assert len(accessions) == 7
        assert len(metadata) == 7

        assert accessions[0] == expected_first
        assert list(metadata) == accessions

    @pytest.mark.parametrize(
        "filename",
        [
            "influenza_strains_07-08_hemagglutinin.csv",
            "influenza_strains_07-08_neuraminidase.csv",
        ],
    )
    def test_original_vaccine_component_counts(
        self,
        original_csv_dir: Path,
        filename: str,
    ):
        """Verify vaccine-component metadata from original datasets."""

        csv_path = original_csv_dir / filename

        _, metadata = read_accession_csv(
            csv_path,
            sequence_type="nucleotide",
        )

        vaccine_count = sum(
            record["vaccine_component"] == "TRUE"
            for record in metadata.values()
        )

        assert vaccine_count == 3

    @pytest.mark.parametrize(
        "filename",
        [
            "influenza_strains_07-08_hemagglutinin.csv",
            "influenza_strains_07-08_neuraminidase.csv",
        ],
    )
    def test_original_strain_names(
        self,
        original_csv_dir: Path,
        filename: str,
    ):
        """Verify that strain names are preserved."""

        csv_path = original_csv_dir / filename

        _, metadata = read_accession_csv(
            csv_path,
            sequence_type="nucleotide",
        )

        names = [record["name"] for record in metadata.values()]

        assert "A/Solomon Islands/3/2006" in names
        assert "A/Brisbane/59/2007" in names
        assert "B/Malaysia/2506/2004" in names

    def test_same_strains_have_different_gene_accessions(
        self,
        original_csv_dir: Path,
    ):
        """
        Verify that HA and NA files retain distinct accession identifiers
        for corresponding influenza strains.
        """

        ha_path = (
            original_csv_dir
            / "influenza_strains_07-08_hemagglutinin.csv"
        )

        na_path = (
            original_csv_dir
            / "influenza_strains_07-08_neuraminidase.csv"
        )

        ha_accessions, ha_metadata = read_accession_csv(
            ha_path,
            sequence_type="nucleotide",
        )

        na_accessions, na_metadata = read_accession_csv(
            na_path,
            sequence_type="nucleotide",
        )

        ha_names = {record["name"] for record in ha_metadata.values()}
        na_names = {record["name"] for record in na_metadata.values()}

        assert ha_names == na_names
        assert set(ha_accessions).isdisjoint(na_accessions)

    @pytest.mark.parametrize(
        "filename, sequence_type, expected_accessions",
        [
            (
                "influenza_strains_07-08_hemagglutinin.csv",
                "nucleotide",
                [
                    "EU124177.1",
                    "CY163864.1",
                    "KM821341.1",
                    "KM978061.1",
                    "EU515992.1",
                    "EF473448.1",
                    "CY040449.1",
                ],
            ),
            (
                "influenza_strains_07-08_hemagglutinin.csv",
                "protein",
                [
                    "ABU50586.1",
                    "AHG96683.1",
                    "AIU46082.1",
                    "AIW60702.1",
                    "ACA33493.1",
                    "ABO37784.1",
                    "ACR15732.1",
                ],
            ),
            (
                "influenza_strains_07-08_neuraminidase.csv",
                "nucleotide",
                [
                    "EU124136.1",
                    "CY163866.1",
                    "CY164114.1",
                    "KM978075.1",
                    "EU515938.1",
                    "EF541478.1",
                    "EF566434.1",
                ],
            ),
            (
                "influenza_strains_07-08_neuraminidase.csv",
                "protein",
                [
                    "ABU99068.1",
                    "AHG96686.1",
                    "AHG97058.1",
                    "AIW60716.1",
                    "ACA33351.1",
                    "ABP52021.1",
                    "ABQ10065.1",
                ],
            ),
        ],
    )
    def test_preserves_complete_accession_order(
        self,
        original_csv_dir: Path,
        filename: str,
        sequence_type: Literal["nucleotide", "protein"],
        expected_accessions: list[str],
    ):
        """
        Verify that all accessions are returned in their original CSV order.

        This protects against unintended sorting, omission, or reordering
        during input parsing.
        """

        csv_path = original_csv_dir / filename

        accessions, metadata = read_accession_csv(
            csv_path,
            sequence_type,
        )

        assert accessions == expected_accessions

        # Metadata insertion order should match accession order.
        assert list(metadata.keys()) == expected_accessions

# ============================================================
# create_accession_template()
# ============================================================

class TestCreateAccessionTemplate:
    """Tests for safe generation of accession CSV templates."""

    # --------------------------------------------------------
    # Successful template creation
    # --------------------------------------------------------

    def test_creates_template_file(self, tmp_path: Path):
        """Create a CSV template at the requested path."""

        output_path = tmp_path / "template.csv"

        result = create_accession_template(output_path)

        assert output_path.is_file()
        assert result == output_path

    def test_creates_header_only_template(self, tmp_path: Path):
        """Generate only the required column headers."""

        output_path = tmp_path / "template.csv"

        create_accession_template(output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            rows = list(csv.reader(handle))

        assert rows == [list(ACCESSION_CSV_COLUMNS)]

    def test_preserves_column_order(self, tmp_path: Path):
        """Preserve the defined CSV schema order."""

        output_path = tmp_path / "template.csv"

        create_accession_template(output_path)

        with output_path.open(
            mode="r",
            encoding="utf-8",
            newline="",
        ) as handle:
            reader = csv.reader(handle)
            headers = next(reader)

        assert headers == [
            "name",
            "taxonomy",
            "nucleotide",
            "protein",
            "vaccine component",
        ]

    def test_accepts_string_path(self, tmp_path: Path):
        """Accept string paths as well as Path objects."""

        output_path = tmp_path / "template.csv"

        result = create_accession_template(str(output_path))

        assert result == output_path
        assert output_path.is_file()

    def test_returns_path_object(self, tmp_path: Path):
        """Return a pathlib.Path instance."""

        output_path = tmp_path / "template.csv"

        result = create_accession_template(output_path)

        assert isinstance(result, Path)

    # --------------------------------------------------------
    # Filesystem safety
    # --------------------------------------------------------

    def test_rejects_existing_file(self, tmp_path: Path):
        """Never overwrite an existing file."""

        output_path = tmp_path / "existing.csv"
        original_content = "DO NOT OVERWRITE"

        output_path.write_text(
            original_content,
            encoding="utf-8",
        )

        with pytest.raises(FileExistsError):
            create_accession_template(output_path)

        assert output_path.read_text(encoding="utf-8") == original_content

    def test_rejects_missing_parent_directory(self, tmp_path: Path):
        """Reject output paths whose parent directory does not exist."""

        output_path = tmp_path / "missing" / "template.csv"

        with pytest.raises(
            FileNotFoundError,
            match="Output directory does not exist",
        ):
            create_accession_template(output_path)

        assert not output_path.exists()

    def test_does_not_create_parent_directories(self, tmp_path: Path):
        """Do not silently create missing directories."""

        parent = tmp_path / "new_directory"
        output_path = parent / "template.csv"

        with pytest.raises(FileNotFoundError):
            create_accession_template(output_path)

        assert not parent.exists()

    def test_rejects_invalid_path_type(self):
        """Reject values that cannot represent filesystem paths."""

        with pytest.raises(TypeError):
            create_accession_template(12345)  # type: ignore[arg-type]

    # --------------------------------------------------------
    # Compatibility with read_accession_csv()
    # --------------------------------------------------------

    def test_template_uses_parser_schema(self, tmp_path: Path):
        """Generate headers recognized by the accession CSV parser."""

        output_path = tmp_path / "template.csv"

        create_accession_template(output_path)

        # A header-only template is structurally valid but contains
        # no strain records, so the parser should reject it for analysis.
        with pytest.raises(
            ValueError,
            match="CSV contains no strain records",
        ):
            read_accession_csv(
                output_path,
                sequence_type="nucleotide",
            )

    def test_populated_template_parses_successfully(self, tmp_path: Path):
        """Verify that adding valid strain data produces a usable CSV."""

        output_path = tmp_path / "template.csv"

        create_accession_template(output_path)

        with output_path.open(
            mode="a",
            encoding="utf-8",
            newline="",
        ) as handle:
            writer = csv.writer(handle)

            writer.writerow(
                [
                    "A/Solomon Islands/3/2006",
                    "464623",
                    "EU124177.1",
                    "ABU50586.1",
                    "TRUE",
                ]
            )

        accessions, metadata = read_accession_csv(
            output_path,
            sequence_type="nucleotide",
        )

        assert accessions == ["EU124177.1"]

        assert metadata["EU124177.1"] == {
            "name": "A/Solomon Islands/3/2006",
            "taxonomy_id": "464623",
            "vaccine_component": "TRUE",
        }

# ============================================================
# _fetch_batch()
# ============================================================

class TestFetchBatch:
    """Tests for batched NCBI Entrez retrieval and response validation."""

    def test_retrieves_nucleotide_sequences(self):
        """Retrieve and parse nucleotide FASTA records."""

        fasta = (
            ">EU124177.1 Influenza A HA\nATGCGTACGTAG\n"
            ">CY163864.1 Influenza A HA\nATGCGTACGAAG\n"
        )

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ) as mock_fetch:

            records = _fetch_batch(
                ["EU124177.1", "CY163864.1"],
                email="researcher@example.org",
                database="nuccore",
            )

        assert len(records) == 2
        assert records[0].id == "EU124177.1"
        assert records[1].id == "CY163864.1"

        assert str(records[0].seq) == "ATGCGTACGTAG"

        mock_fetch.assert_called_once_with(
            db="nuccore",
            id="EU124177.1,CY163864.1",
            rettype="fasta",
            retmode="text",
            email="researcher@example.org",
        )

    def test_retrieves_protein_sequences(self):
        """Retrieve protein FASTA records from the correct database."""

        fasta = ">ABU50586.1 Influenza HA protein\nMKTIIALSYIFCLVFA\n"

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ) as mock_fetch:

            records = _fetch_batch(
                ["ABU50586.1"],
                email="researcher@example.org",
                database="protein",
            )

        assert len(records) == 1
        assert str(records[0].seq) == "MKTIIALSYIFCLVFA"

        assert mock_fetch.call_args.kwargs["db"] == "protein"

    def test_passes_api_key(self):
        """Forward an optional API key to Entrez."""

        fasta = ">EU124177.1\nATGC\n"

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ) as mock_fetch:

            _fetch_batch(
                ["EU124177.1"],
                email="researcher@example.org",
                database="nuccore",
                api_key="test-api-key",
            )

        assert mock_fetch.call_args.kwargs["api_key"] == "test-api-key"

    def test_preserves_requested_order(self):
        """Restore accession order when NCBI returns records out of order."""

        fasta = (
            ">CY163864.1\nAAAA\n"
            ">EU124177.1\nCCCC\n"
        )

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            records = _fetch_batch(
                ["EU124177.1", "CY163864.1"],
                email="researcher@example.org",
                database="nuccore",
            )

        assert [record.id for record in records] == [
            "EU124177.1",
            "CY163864.1",
        ]

    def test_rejects_empty_batch(self):
        """Reject empty accession batches before contacting NCBI."""

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch"
        ) as mock_fetch:

            with pytest.raises(ValueError, match="empty accession batch"):
                _fetch_batch(
                    [],
                    email="researcher@example.org",
                    database="nuccore",
                )

        mock_fetch.assert_not_called()

    def test_rejects_invalid_database(self):
        """Reject unsupported NCBI databases."""

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch"
        ) as mock_fetch:

            with pytest.raises(ValueError, match="Unsupported NCBI database"):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="invalid",
                )

        mock_fetch.assert_not_called()

    def test_rejects_empty_response(self):
        """Reject responses containing no FASTA records."""

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(""),
        ):
            with pytest.raises(ValueError, match="returned no sequences"):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_rejects_missing_records(self):
        """Reject responses missing a requested accession."""

        fasta = ">EU124177.1\nATGC\n"

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            with pytest.raises(
                ValueError,
                match="did not return sequences for",
            ):
                _fetch_batch(
                    ["EU124177.1", "CY163864.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_rejects_unexpected_records(self):
        """Reject records that were not requested."""

        fasta = (
            ">EU124177.1\nATGC\n"
            ">UNEXPECTED.1\nGGCC\n"
        )

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            with pytest.raises(
                ValueError,
                match="unexpected sequence identifiers",
            ):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_rejects_duplicate_records(self):
        """Reject duplicate identifiers in the Entrez response."""

        fasta = (
            ">EU124177.1\nATGC\n"
            ">EU124177.1\nGGCC\n"
        )

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            with pytest.raises(
                ValueError,
                match="duplicate sequence identifiers",
            ):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_rejects_unversioned_response(self):
        """Require exact accession matches, including version suffixes."""

        fasta = ">EU124177\nATGC\n"

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            with pytest.raises(ValueError, match="did not return sequences"):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_handles_entrez_failure(self):
        """Wrap Entrez request failures in RuntimeError."""

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            side_effect=OSError("Simulated network failure"),
        ):
            with pytest.raises(
                RuntimeError,
                match="NCBI Entrez retrieval failed",
            ):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )

    def test_handles_fasta_parsing_failure(self):
        """Wrap FASTA parser exceptions in RuntimeError."""

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(">EU124177.1\nATGC\n"),
        ):
            with patch(
                "influenza_phylogeny.sequences.accessions.SeqIO.parse",
                side_effect=ValueError("Simulated parsing failure"),
            ):
                with pytest.raises(
                    RuntimeError,
                    match="NCBI Entrez retrieval failed",
                ):
                    _fetch_batch(
                        ["EU124177.1"],
                        email="researcher@example.org",
                        database="nuccore",
                    )

    def test_rejects_empty_sequence(self):
        """Reject retrieved FASTA records without sequence content."""

        fasta = ">EU124177.1\n"

        with patch(
            "influenza_phylogeny.sequences.accessions.Entrez.efetch",
            return_value=StringIO(fasta),
        ):
            with pytest.raises(ValueError, match="empty sequence"):
                _fetch_batch(
                    ["EU124177.1"],
                    email="researcher@example.org",
                    database="nuccore",
                )  

# ============================================================
# fetch_sequences()
# ============================================================

class TestFetchSequences:
    """Tests for batched, cached, and resumable sequence retrieval."""

    # --------------------------------------------------------
    # Basic retrieval and batching
    # --------------------------------------------------------

    def test_single_batch_retrieval(self):
        """Retrieve a small accession collection in one batch."""

        accessions = ["A.1", "B.1", "C.1"]

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[
                make_sequence_record(accession)
                for accession in accessions
            ],
        ) as mock_fetch:

            result = fetch_sequences(
                accessions,
                email="researcher@example.org",
            )

        assert [record.id for record in result] == accessions
        assert mock_fetch.call_count == 1

    def test_multiple_batches(self):
        """Divide retrieval into batches of the requested size."""

        accessions = ["A.1", "B.1", "C.1", "D.1", "E.1"]

        def fake_fetch(
            accessions: list[str],
            **kwargs: object,
        ) -> list[SeqRecord]:
            return [
                make_sequence_record(accession)
                for accession in accessions
            ]

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            side_effect=fake_fetch,
        ) as mock_fetch:

            result = fetch_sequences(
                accessions,
                email="researcher@example.org",
                batch_size=2,
            )

        assert [record.id for record in result] == accessions
        assert mock_fetch.call_count == 3

        batches = [
            call.kwargs["accessions"]
            for call in mock_fetch.call_args_list
        ]

        assert batches == [
            ["A.1", "B.1"],
            ["C.1", "D.1"],
            ["E.1"],
        ]

    def test_exact_batch_boundary(self):
        """Do not create an empty batch when the count divides evenly."""

        accessions = ["A.1", "B.1", "C.1", "D.1"]

        def fake_fetch(
            accessions: list[str],
            **kwargs: object,
        ) -> list[SeqRecord]:
            return [
                make_sequence_record(accession)
                for accession in accessions
            ]

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            side_effect=fake_fetch,
        ) as mock_fetch:

            fetch_sequences(
                accessions,
                email="researcher@example.org",
                batch_size=2,
            )

        assert mock_fetch.call_count == 2

    def test_preserves_requested_order(self):
        """Return records in the original requested accession order."""

        accessions = ["C.1", "A.1", "B.1"]

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[
                make_sequence_record(accession)
                for accession in accessions
            ],
        ):
            result = fetch_sequences(
                accessions,
                email="researcher@example.org",
            )

        assert [record.id for record in result] == accessions

    def test_selects_protein_database(self):
        """Use the protein database when requested."""

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[make_sequence_record("P.1", "MKTIIALSY")],
        ) as mock_fetch:

            fetch_sequences(
                ["P.1"],
                email="researcher@example.org",
                sequence_type="protein",
            )

        assert mock_fetch.call_args.kwargs["database"] == "protein"

    def test_forwards_api_key(self):
        """Pass an API key to the batch retrieval helper."""

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[make_sequence_record("A.1")],
        ) as mock_fetch:

            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                api_key="test-api-key",
            )

        assert mock_fetch.call_args.kwargs["api_key"] == "test-api-key"

    # --------------------------------------------------------
    # Cache behavior
    # --------------------------------------------------------

    def test_all_cached_skips_entrez(self, tmp_path: Path):
        """Do not contact NCBI when every requested sequence is cached."""

        from influenza_phylogeny.sequences.cache import _save_cached_sequence

        accessions = ["A.1", "B.1"]

        for accession in accessions:
            _save_cached_sequence(
                make_sequence_record(accession),
                accession,
                "nucleotide",
                tmp_path,
            )

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch"
        ) as mock_fetch:

            result = fetch_sequences(
                accessions,
                email="researcher@example.org",
                cache_dir=tmp_path,
            )

        mock_fetch.assert_not_called()
        assert [record.id for record in result] == accessions

    def test_partially_cached_retrieves_only_missing(
        self,
        tmp_path: Path,
    ):
        """Retrieve only accessions absent from the cache."""

        from influenza_phylogeny.sequences.cache import _save_cached_sequence

        _save_cached_sequence(
            make_sequence_record("A.1"),
            "A.1",
            "nucleotide",
            tmp_path,
        )

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[
                make_sequence_record("B.1"),
                make_sequence_record("C.1"),
            ],
        ) as mock_fetch:

            result = fetch_sequences(
                ["A.1", "B.1", "C.1"],
                email="researcher@example.org",
                cache_dir=tmp_path,
            )

        assert mock_fetch.call_args.kwargs["accessions"] == [
            "B.1",
            "C.1",
        ]

        assert [record.id for record in result] == [
            "A.1",
            "B.1",
            "C.1",
        ]

    def test_retrieved_sequences_are_cached(self, tmp_path: Path):
        """Persist successfully retrieved records for subsequent runs."""

        from influenza_phylogeny.sequences.cache import _load_cached_sequence

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[make_sequence_record("A.1")],
        ):
            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                cache_dir=tmp_path,
            )

        cached = _load_cached_sequence(
            "A.1",
            "nucleotide",
            tmp_path,
        )

        assert cached is not None
        assert cached.id == "A.1"

    def test_force_refresh_replaces_cached_record(self, tmp_path: Path):
        """Replace cached sequences when force_refresh=True."""

        from influenza_phylogeny.sequences.cache import (
            _save_cached_sequence,
            _load_cached_sequence,
        )

        _save_cached_sequence(
            make_sequence_record("A.1", "AAAA"),
            "A.1",
            "nucleotide",
            tmp_path,
        )

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[make_sequence_record("A.1", "CCCC")],
        ):
            result = fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                cache_dir=tmp_path,
                force_refresh=True,
            )

        cached = _load_cached_sequence(
            "A.1",
            "nucleotide",
            tmp_path,
        )

        assert cached is not None
        assert str(cached.seq) == "CCCC"
        assert str(result[0].seq) == "CCCC"

    def test_corrupted_cache_raises_error(self, tmp_path: Path):
        """Reject invalid existing cache entries rather than hiding them."""

        from influenza_phylogeny.sequences.cache import _cache_path

        path = _cache_path("A.1", "nucleotide", tmp_path)
        path.parent.mkdir(parents=True)
        path.write_text("", encoding="utf-8")

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch"
        ) as mock_fetch:

            with pytest.raises(ValueError, match="exactly one FASTA record"):
                fetch_sequences(
                    ["A.1"],
                    email="researcher@example.org",
                    cache_dir=tmp_path,
                )

        mock_fetch.assert_not_called()

    # --------------------------------------------------------
    # Recovery from failures
    # --------------------------------------------------------

    def test_later_batch_failure_preserves_earlier_cache(
        self,
        tmp_path: Path,
    ):
        """Keep successful downloads when a later batch fails."""

        from influenza_phylogeny.sequences.cache import _load_cached_sequence

        call_count = 0

        def fake_fetch(
            accessions: list[str],
            **kwargs: object,
        ) -> list[SeqRecord]:
            nonlocal call_count
            call_count += 1

            if call_count == 2:
                raise RuntimeError("Simulated network failure")

            return [
                make_sequence_record(accession)
                for accession in accessions
            ]

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            side_effect=fake_fetch,
        ):
            with pytest.raises(RuntimeError, match="batch 2"):
                fetch_sequences(
                    ["A.1", "B.1", "C.1", "D.1"],
                    email="researcher@example.org",
                    batch_size=2,
                    cache_dir=tmp_path,
                )

        assert _load_cached_sequence(
            "A.1", "nucleotide", tmp_path
        ) is not None

        assert _load_cached_sequence(
            "B.1", "nucleotide", tmp_path
        ) is not None

        assert _load_cached_sequence(
            "C.1", "nucleotide", tmp_path
        ) is None

    def test_resume_after_failed_batch(self, tmp_path: Path):
        """Resume retrieval without redownloading completed batches."""

        from influenza_phylogeny.sequences.cache import _save_cached_sequence

        for accession in ["A.1", "B.1"]:
            _save_cached_sequence(
                make_sequence_record(accession),
                accession,
                "nucleotide",
                tmp_path,
            )

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[
                make_sequence_record("C.1"),
                make_sequence_record("D.1"),
            ],
        ) as mock_fetch:

            result = fetch_sequences(
                ["A.1", "B.1", "C.1", "D.1"],
                email="researcher@example.org",
                batch_size=2,
                cache_dir=tmp_path,
            )

        assert mock_fetch.call_count == 1
        assert mock_fetch.call_args.kwargs["accessions"] == [
            "C.1",
            "D.1",
        ]

        assert [record.id for record in result] == [
            "A.1",
            "B.1",
            "C.1",
            "D.1",
        ]

    # --------------------------------------------------------
    # Input validation
    # --------------------------------------------------------

    @pytest.mark.parametrize(
        "invalid_email",
        [
            "",
            "   ",
            123,
            None,
        ],
    )
    def test_rejects_invalid_email(self, invalid_email: object):
        """Reject blank or non-string email values."""

        with pytest.raises((TypeError, ValueError)):
            fetch_sequences(
                ["A.1"],
                email=invalid_email,  # pyright: ignore[reportArgumentType]
            )

    @pytest.mark.parametrize(
        "invalid_batch_size",
        [
            0,
            -1,
            True,
            1.5,
            "100",
        ],
    )
    def test_rejects_invalid_batch_size(self, invalid_batch_size: object):
        """Reject invalid batch sizes."""

        with pytest.raises((TypeError, ValueError)):
            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                batch_size=invalid_batch_size,  # pyright: ignore[reportArgumentType]
            )

    def test_rejects_invalid_sequence_type(self):
        """Reject unsupported biological sequence types."""

        with pytest.raises(ValueError, match="sequence_type"):
            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                sequence_type="invalid",  # pyright: ignore[reportArgumentType]
            )

    def test_rejects_blank_api_key(self):
        """Reject empty API keys."""

        with pytest.raises(ValueError, match="api_key"):
            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                api_key="   ",
            )

    def test_rejects_invalid_force_refresh(self):
        """Reject non-Boolean refresh values."""

        with pytest.raises(TypeError, match="force_refresh"):
            fetch_sequences(
                ["A.1"],
                email="researcher@example.org",
                force_refresh="yes",  # pyright: ignore[reportArgumentType]
            )

    def test_concurrent_cache_creation_reuses_existing_entry(
        self,
        tmp_path: Path,
    ):
        """
        Reuse a valid cache entry if another process creates it
        while the current retrieval is in progress.
        """

        from influenza_phylogeny.sequences.cache import (
            _save_cached_sequence,
            _load_cached_sequence,
        )

        accession = "A.1"

        downloaded_record = make_sequence_record(
            accession,
            sequence="AAAA",
        )

        concurrent_record = make_sequence_record(
            accession,
            sequence="CCCC",
        )

        def simulate_concurrent_creation(
            record: SeqRecord,
            accession: str,
            sequence_type: str,
            cache_dir: Path,
            overwrite: bool = False,
        ) -> Path:
            """Simulate another process saving the accession first."""

            # Write the competing record using the real cache helper.
            _save_cached_sequence(
                record=concurrent_record,
                accession=accession,
                sequence_type="nucleotide",
                cache_dir=cache_dir,
            )

            # Simulate the current process losing the race.
            raise FileExistsError("Cache entry already exists.")

        with patch(
            "influenza_phylogeny.sequences.accessions._fetch_batch",
            return_value=[downloaded_record],
        ):
            with patch(
                "influenza_phylogeny.sequences.accessions._save_cached_sequence",
                side_effect=simulate_concurrent_creation,
            ):
                result = fetch_sequences(
                    accessions=[accession],
                    email="researcher@example.org",
                    cache_dir=tmp_path,
                )

        # The existing cache entry should take precedence.
        assert len(result) == 1
        assert result[0].id == accession
        assert str(result[0].seq) == "CCCC"

        # Verify that the cached record was not overwritten.
        cached = _load_cached_sequence(
            accession,
            "nucleotide",
            tmp_path,
        )

        assert cached is not None
        assert str(cached.seq) == "CCCC"                  