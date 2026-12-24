"""
Unit tests for influenza_phylogeny.sequences.metadata.

Verifies conservative metadata reconciliation, auditable conflict decisions,
offline CSV review, and preservation of user-supplied information.
"""

import csv
from collections.abc import Sequence
from pathlib import Path

import pytest

from influenza_phylogeny.sequences.metadata import (
    MetadataTable,
    apply_review_csv,
    enrich_metadata,
    read_metadata_csv,
    reconcile_metadata,
    write_metadata_csv,
)


@pytest.fixture
def user_records() -> dict[str, dict[str, str | None]]:
    """Provide incomplete metadata with one meaningful user-defined name."""
    return {
        "ACC_A": {"name": "Preferred strain", "host": None},
        "ACC_B": {"name": "  ", "host": "avian"},
    }


@pytest.fixture
def external_records() -> dict[str, dict[str, str | None]]:
    """Provide competing metadata and fields missing from the user data."""
    return {
        "ACC_A": {"name": "NCBI strain", "host": "human"},
        "ACC_B": {"name": "NCBI B", "host": "avian"},
        "EXTRA": {"name": "Unrequested"},
    }


class TestReconciliation:
    """Verify merging policies and explicit per-field decisions."""

    def test_preserves_user_values_by_default(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Keep meaningful user values while filling missing fields."""
        result = reconcile_metadata(user_records, external_records)
        assert result.records["ACC_A"] == {"name": "Preferred strain", "host": "human"}
        assert result.records["ACC_B"] == {"name": "NCBI B", "host": "avian"}
        assert "EXTRA" not in result.records
        assert len(result.conflicts) == 1
        assert result.conflicts[0].chosen_source == "user"

    def test_replace_policy(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Select external values for conflicting nonblank fields."""
        result = reconcile_metadata(user_records, external_records, policy="replace")
        assert result.records["ACC_A"]["name"] == "NCBI strain"
        assert result.conflicts[0].chosen_source == "external"

    def test_review_policy_with_override(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Accept one external name without replacing unrelated values."""
        result = reconcile_metadata(
            user_records, external_records, policy="review",
            decisions={("ACC_A", "name"): "external"},
        )
        assert result.records["ACC_A"]["name"] == "NCBI strain"
        assert result.records["ACC_A"]["host"] == "human"

    def test_user_decision_overrides_replace(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Allow an explicit user decision to override replacement policy."""
        result = reconcile_metadata(
            user_records, external_records, policy="replace",
            decisions={("ACC_A", "name"): "user"},
        )
        assert result.records["ACC_A"]["name"] == "Preferred strain"

    def test_does_not_mutate_sources(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Keep both original metadata mappings unchanged."""
        before_user = {k: dict(v) for k, v in user_records.items()}
        before_external = {k: dict(v) for k, v in external_records.items()}
        reconcile_metadata(user_records, external_records)
        assert user_records == before_user
        assert external_records == before_external

    @pytest.mark.parametrize("policy", ["invalid", "", "PRESERVE"])
    def test_rejects_invalid_policy(self, user_records: MetadataTable, external_records: MetadataTable, policy: str) -> None:
        """Reject unsupported conflict policies."""
        with pytest.raises(ValueError, match="Unsupported conflict policy"):
            reconcile_metadata(user_records, external_records, policy=policy)  # pyright: ignore[reportArgumentType]

    def test_rejects_invalid_decision(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Reject unknown decision values."""
        with pytest.raises(ValueError, match="Conflict decisions"):
            reconcile_metadata(
                user_records, external_records,
                decisions={("ACC_A", "name"): "maybe"},  # pyright: ignore[reportArgumentType]
            )

    def test_rejects_nonstring_value(self) -> None:
        """Reject metadata values outside the declared schema."""
        with pytest.raises(TypeError, match="str or None"):
            reconcile_metadata({"ACC_A": {"name": 123}}, {})  # pyright: ignore[reportArgumentType]


class TestMetadataCSV:
    """Verify reproducible, accession-keyed metadata snapshots."""

    def test_round_trip(self, tmp_path: Path, user_records: MetadataTable) -> None:
        """Preserve values and represent missing fields as None on reload."""
        path = tmp_path / "metadata.csv"
        assert write_metadata_csv(user_records, path) == path
        loaded = read_metadata_csv(path)
        assert loaded["ACC_A"] == {"host": None, "name": "Preferred strain"}
        assert loaded["ACC_B"]["name"] is None

    def test_rejects_duplicate_accessions(self, tmp_path: Path) -> None:
        """Reject repeated accession identifiers in a CSV."""
        path = tmp_path / "duplicate.csv"
        path.write_text("accession,name\nACC_A,one\nACC_A,two\n", encoding="utf-8")
        with pytest.raises(ValueError, match="duplicate accession"):
            read_metadata_csv(path)

    def test_rejects_missing_accession_column(self, tmp_path: Path) -> None:
        """Require an explicit accession column."""
        path = tmp_path / "invalid.csv"
        path.write_text("name\nexample\n", encoding="utf-8")
        with pytest.raises(ValueError, match="accession"):
            read_metadata_csv(path)

    def test_rejects_extra_csv_columns(self, tmp_path: Path) -> None:
        """Reject malformed rows with more cells than headers."""
        path = tmp_path / "invalid.csv"
        path.write_text("accession,name\nACC_A,one,extra\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Extra columns"):
            read_metadata_csv(path)


class TestOfflineReview:
    """Verify that human adjudication requires no additional fetching."""

    def test_apply_review_and_export_final(self, tmp_path: Path, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Apply an edited decision and save the final metadata CSV."""
        user_path = write_metadata_csv(user_records, tmp_path / "user.csv")
        external_path = write_metadata_csv(external_records, tmp_path / "external.csv")
        user = read_metadata_csv(user_path)
        external = read_metadata_csv(external_path)
        review_path = tmp_path / "review.csv"
        reconcile_metadata(user, external, policy="review").write_conflicts(review_path)
        with review_path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        assert len(rows) == 1
        rows[0]["chosen_source"] = "external"
        with review_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        final = apply_review_csv(user, external, review_path)
        assert final.records["ACC_A"]["name"] == "NCBI strain"
        assert final.records["ACC_B"]["name"] == "NCBI B"
        final_path = write_metadata_csv(final.records, tmp_path / "final.csv")
        assert read_metadata_csv(final_path)["ACC_A"]["name"] == "NCBI strain"

    def test_rejects_stale_review(self, tmp_path: Path, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Reject decisions made against changed source metadata."""
        path = tmp_path / "review.csv"
        reconcile_metadata(user_records, external_records).write_conflicts(path)
        changed = {k: dict(v) for k, v in external_records.items()}
        changed["ACC_A"]["name"] = "Different NCBI name"
        with pytest.raises(ValueError, match="Stale conflict values"):
            apply_review_csv(user_records, changed, path)

    def test_rejects_missing_review_row(self, tmp_path: Path, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Require an explicit review entry for each disagreement."""
        path = tmp_path / "review.csv"
        path.write_text("accession,field,user_value,external_value,chosen_source\n", encoding="utf-8")
        with pytest.raises(ValueError, match="missing 1 conflicts"):
            apply_review_csv(user_records, external_records, path)

    def test_rejects_invalid_review_choice(self, tmp_path: Path, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Reject choices other than user or external."""
        path = tmp_path / "review.csv"
        reconcile_metadata(user_records, external_records).write_conflicts(path)
        text = path.read_text(encoding="utf-8").replace(",user\n", ",maybe\n")
        path.write_text(text, encoding="utf-8")
        with pytest.raises(ValueError, match="Invalid review choice"):
            apply_review_csv(user_records, external_records, path)


class TestEnrichment:
    """Verify that the optional fetcher is called only when requested."""

    def test_fetches_unique_accessions_once(self, user_records: MetadataTable, external_records: MetadataTable) -> None:
        """Deduplicate identifiers and call the supplied fetcher once."""
        calls: list[list[str]] = []

        def fetcher(accessions: Sequence[str]) -> MetadataTable:
            """Return synthetic external metadata while recording calls."""
            calls.append(list(accessions))
            return external_records

        result = enrich_metadata(
            ["ACC_A", "ACC_B", "ACC_A"], fetcher, user_records=user_records
        )
        assert calls == [["ACC_A", "ACC_B"]]
        assert result.records["ACC_A"]["name"] == "Preferred strain"

    def test_empty_accessions_do_not_fetch(self) -> None:
        """Avoid calling a fetcher when there are no accessions."""
        def fetcher(accessions: Sequence[str]) -> MetadataTable:
            """Fail if fetching occurs for an empty request."""
            raise AssertionError("Fetcher should not be called")

        assert enrich_metadata([], fetcher).records == {}

