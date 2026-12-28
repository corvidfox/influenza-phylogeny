"""
Unit tests for influenza_phylogeny.sequences.cache.

Tests cover deterministic cache paths, atomic FASTA persistence,
cache integrity, and recovery from failed filesystem operations.
"""
# pyright: reportPrivateUsage=false

import hashlib
import os

from pathlib import Path
from typing import cast, Iterator
from unittest.mock import patch

import pytest

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.cache import (
    _cache_path,
    _save_cached_sequence,
    _load_cached_sequence,
)

@pytest.fixture
def sample_record() -> SeqRecord:
    """Create a small nucleotide sequence for cache testing."""

    return SeqRecord(
        Seq("ATGCGTACGTAG"),
        id="EU124177.1",
        description="Synthetic test sequence",
    )

# ============================================================
# _cache_path()
# ============================================================

class TestCachePath:
    """Tests for deterministic accession-based cache paths."""

    def test_generates_expected_hash(self, tmp_path: Path):
        """Use SHA-256 of the accession as the cache filename."""

        accession = "EU124177.1"

        expected_hash = hashlib.sha256(
            accession.encode("utf-8")
        ).hexdigest()

        result = _cache_path(
            accession,
            "nucleotide",
            tmp_path,
        )

        assert result == (
            tmp_path / "nucleotide" / "sequences" / f"{expected_hash}.fasta"
        )

    def test_path_is_deterministic(self, tmp_path: Path):
        """Repeated calls must produce identical cache paths."""

        first = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        second = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert first == second

    def test_separates_sequence_types(self, tmp_path: Path):
        """Nucleotide and protein records must use separate directories."""

        nucleotide = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        protein = _cache_path(
            "EU124177.1",
            "protein",
            tmp_path,
        )

        assert nucleotide != protein
        assert nucleotide.parent == tmp_path / "nucleotide" / "sequences"
        assert protein.parent == tmp_path / "protein" / "sequences"

    def test_normalizes_surrounding_whitespace(self, tmp_path: Path):
        """Surrounding whitespace must not change the cache identity."""

        first = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        second = _cache_path(
            " EU124177.1 ",
            "nucleotide",
            tmp_path,
        )

        assert first == second

    def test_rejects_empty_accession(self, tmp_path: Path):
        """Reject empty and whitespace-only accession identifiers."""

        for accession in ("", " ", "\t\n"):
            with pytest.raises(ValueError, match="nonempty"):
                _cache_path(
                    accession,
                    "nucleotide",
                    tmp_path,
                )

    def test_rejects_invalid_sequence_type(self, tmp_path: Path):
        """Reject unsupported biological sequence types."""

        with pytest.raises(ValueError, match="sequence_type"):
            _cache_path(
                "EU124177.1",
                "invalid",  # pyright: ignore[reportArgumentType]
                tmp_path,
            )

    def test_does_not_create_directories(self, tmp_path: Path):
        """Constructing a cache path must not modify the filesystem."""

        result = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert not result.exists()
        assert not result.parent.exists()

# ============================================================
# _save_cached_sequence()
# ============================================================

class TestSaveCachedSequence:
    """Tests for safe and atomic FASTA cache persistence."""

    def test_saves_valid_record(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Save a SeqRecord as a single-record FASTA file."""

        result = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert result.is_file()

        records: list[SeqRecord] = list(
            cast(Iterator[SeqRecord], SeqIO.parse(result, "fasta")) # type: ignore (Pylance)
        )

        assert len(records) == 1
        assert records[0].id == "EU124177.1"
        assert str(records[0].seq) == "ATGCGTACGTAG"

    def test_creates_cache_directory(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Create the required sequence-type directory."""

        cache_root = tmp_path / "new_cache"

        result = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            cache_root,
        )

        assert result.is_file()
        assert result.parent == cache_root / "nucleotide" / "sequences"

    def test_returns_expected_path(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Return the deterministic path of the saved record."""

        expected = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        result = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert result == expected

    def test_rejects_mismatched_identifier(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Reject records whose IDs differ from the cache accession."""

        with pytest.raises(ValueError, match="does not match"):
            _save_cached_sequence(
                sample_record,
                "CY163864.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_empty_sequence(self, tmp_path: Path):
        """Reject records containing no sequence residues."""

        record = SeqRecord(
            Seq(""),
            id="EU124177.1",
        )

        with pytest.raises(ValueError, match="empty sequence"):
            _save_cached_sequence(
                record,
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_existing_entry(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Do not overwrite existing entries by default."""

        path = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        original_content = path.read_bytes()

        with pytest.raises(FileExistsError):
            _save_cached_sequence(
                sample_record,
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

        assert path.read_bytes() == original_content

    def test_overwrite_replaces_entry(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Replace existing entries only when explicitly requested."""

        path = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        replacement = SeqRecord(
            Seq("GGGAAATTTCCC"),
            id="EU124177.1",
            description="Replacement sequence",
        )

        _save_cached_sequence(
            replacement,
            "EU124177.1",
            "nucleotide",
            tmp_path,
            overwrite=True,
        )

        records: list[SeqRecord] = list(
            cast(Iterator[SeqRecord], SeqIO.parse(path, "fasta")) # type: ignore (Pylance)
        )

        assert len(records) == 1
        assert str(records[0].seq) == "GGGAAATTTCCC"

    def test_failed_serialization_preserves_existing_entry(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """A serialization failure must not destroy existing data."""

        path = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        original_content = path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.cache.SeqIO.write",
            side_effect=OSError("Simulated write failure"),
        ):
            with pytest.raises(OSError, match="Simulated write failure"):
                _save_cached_sequence(
                    sample_record,
                    "EU124177.1",
                    "nucleotide",
                    tmp_path,
                    overwrite=True,
                )

        assert path.read_bytes() == original_content

    def test_failed_serialization_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Remove temporary files after a failed FASTA write."""

        with patch(
            "influenza_phylogeny.sequences.cache.SeqIO.write",
            side_effect=OSError("Simulated write failure"),
        ):
            with pytest.raises(OSError):
                _save_cached_sequence(
                    sample_record,
                    "EU124177.1",
                    "nucleotide",
                    tmp_path,
                )

        temporary_files = list(
            (tmp_path / "nucleotide").glob(".cache_*.tmp")
        )

        assert temporary_files == []

    def test_failed_replacement_preserves_existing_entry(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """A failed atomic replacement must preserve the old cache."""

        path = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        original_content = path.read_bytes()

        with patch(
            "influenza_phylogeny.sequences.cache.os.replace",
            side_effect=OSError("Simulated replacement failure"),
        ):
            with pytest.raises(OSError, match="Simulated replacement failure"):
                _save_cached_sequence(
                    sample_record,
                    "EU124177.1",
                    "nucleotide",
                    tmp_path,
                    overwrite=True,
                )

        assert path.read_bytes() == original_content

    def test_failed_publication_cleans_temporary_file(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Remove temporary files when cache publication fails."""

        with patch(
            "influenza_phylogeny.sequences.cache.os.link",
            side_effect=OSError("Simulated hard-link failure"),
        ):
            with pytest.raises(OSError, match="Simulated hard-link failure"):
                _save_cached_sequence(
                    sample_record,
                    "EU124177.1",
                    "nucleotide",
                    tmp_path,
                )

        assert list(
            (tmp_path / "nucleotide").glob(".cache_*.tmp")
        ) == []

    def test_no_overwrite_when_file_created_concurrently(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Protect a destination created after the initial existence check."""

        destination = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        original_link = os.link

        def simulate_concurrent_creation(
            source: str | os.PathLike[str],
            target: str | os.PathLike[str],
        ) -> None:
            destination.write_text(
                ">EU124177.1\nAAAA\n",
                encoding="utf-8",
            )
            original_link(source, target)

        with patch(
            "influenza_phylogeny.sequences.cache.os.link",
            side_effect=simulate_concurrent_creation,
        ):
            with pytest.raises(FileExistsError):
                _save_cached_sequence(
                    sample_record,
                    "EU124177.1",
                    "nucleotide",
                    tmp_path,
                )

        assert destination.read_text(encoding="utf-8") == (
            ">EU124177.1\nAAAA\n"
        )

    def test_successful_save_leaves_no_temporary_files(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Successful writes must clean up their temporary files."""

        _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert list(
            (tmp_path / "nucleotide").glob(".cache_*.tmp")
        ) == []

# ============================================================
# _load_cached_sequence()
# ============================================================

class TestLoadCachedSequence:
    """Tests for loading and validating cached FASTA records."""

    def test_cache_miss_returns_none(self, tmp_path: Path):
        """Return None when no cache entry exists."""

        result = _load_cached_sequence(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert result is None

    def test_loads_saved_record(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Load a sequence previously saved by the cache writer."""

        _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        result = _load_cached_sequence(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert result is not None
        assert result.id == sample_record.id
        assert str(result.seq) == str(sample_record.seq)

    def test_preserves_sequence_description(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Preserve FASTA-compatible record descriptions."""

        _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        result = _load_cached_sequence(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert result is not None
        assert "Synthetic test sequence" in result.description

    def test_rejects_empty_cache_file(self, tmp_path: Path):
        """Reject cache files containing no FASTA records."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.parent.mkdir(parents=True)
        path.write_text("", encoding="utf-8")

        with pytest.raises(ValueError, match="exactly one FASTA record"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_multiple_records(self, tmp_path: Path):
        """Reject cache files containing more than one sequence."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.parent.mkdir(parents=True)

        path.write_text(
            ">EU124177.1\nATGC\n"
            ">CY163864.1\nGGCC\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="exactly one FASTA record"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_mismatched_identifier(self, tmp_path: Path):
        """Reject cached records with unexpected accession IDs."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.parent.mkdir(parents=True)

        path.write_text(
            ">CY163864.1\nATGC\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="does not match"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_empty_sequence(self, tmp_path: Path):
        """Reject FASTA records without sequence residues."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.parent.mkdir(parents=True)

        path.write_text(
            ">EU124177.1\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="empty"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_invalid_utf8(self, tmp_path: Path):
        """Reject cache files containing invalid UTF-8 bytes."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.parent.mkdir(parents=True)

        path.write_bytes(b"\xff\xfe\x00")

        with pytest.raises(ValueError, match="Invalid FASTA cache entry"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_rejects_directory_as_cache_entry(self, tmp_path: Path):
        """Reject a directory where a FASTA cache file is expected."""

        path = _cache_path(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        path.mkdir(parents=True)

        with pytest.raises(ValueError, match="not a regular file"):
            _load_cached_sequence(
                "EU124177.1",
                "nucleotide",
                tmp_path,
            )

    def test_separates_nucleotide_and_protein_cache(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Do not retrieve nucleotide records from the protein cache."""

        _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        result = _load_cached_sequence(
            "EU124177.1",
            "protein",
            tmp_path,
        )

        assert result is None

    def test_loading_does_not_modify_cache(
        self,
        tmp_path: Path,
        sample_record: SeqRecord,
    ):
        """Reading a cache entry must not alter its contents."""

        path = _save_cached_sequence(
            sample_record,
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        original_content = path.read_bytes()

        _load_cached_sequence(
            "EU124177.1",
            "nucleotide",
            tmp_path,
        )

        assert path.read_bytes() == original_content