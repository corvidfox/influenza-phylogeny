"""
Unit tests for influenza_phylogeny.sequences.accessions

Tests are organized by function as the module is developed.
"""

import pytest

from influenza_phylogeny.sequences.accessions import validate_accessions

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
            validate_accessions(invalid_input)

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
            validate_accessions(["CY123456", invalid_accession])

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