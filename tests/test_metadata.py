"""
Unit tests for influenza_phylogeny.sequences.metadata.

Verifies conservative metadata reconciliation, auditable conflict decisions,
offline CSV review, and preservation of user-supplied information.
"""

import csv
from collections.abc import Sequence
from pathlib import Path

import pytest

from io import StringIO
from unittest.mock import patch

from Bio import Entrez
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.metadata import (
    MetadataTable,
    apply_review_csv,
    enrich_metadata,
    read_metadata_csv,
    reconcile_metadata,
    write_metadata_csv,
    fetch_ncbi_metadata,
)

def make_genbank_fixture() -> str:
    """Generate a synthetic GenBank record with influenza metadata."""

    record = SeqRecord(
        Seq("ACGTTACG"),
        id="TEST0001.1",
        name="TEST0001",
        description="Influenza A virus synthetic record.",
    )

    record.annotations["molecule_type"] = "DNA"
    record.annotations["organism"] = "Influenza A virus"

    record.features = [
        SeqFeature(
            location=SimpleLocation(0, len(record.seq)), # pyright: ignore[reportArgumentType]
            type="source",
            qualifiers={
                "organism": ["Influenza A virus"],
                "strain": ["A/example/2020"],
                "host": ["Homo sapiens"],
                "collection_date": ["2020"],
                "geo_loc_name": ["USA: Texas"],
                "db_xref": ["taxon:11320"],
            },
        )
    ]

    handle = StringIO()

    SeqIO.write( # pyright: ignore[reportUnknownMemberType]
        [record],
        handle,
        "genbank",
    )  # pyright: ignore[reportUnknownMemberType]

    return handle.getvalue()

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


class TestFieldPolicies:
    """Verify field-level defaults and precedence over global policies."""

    def test_field_policy_overrides_global_policy(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Preserve a preferred name even when global replacement is enabled."""
        result = reconcile_metadata(
            user_records,
            external_records,
            policy="replace",
            field_policies={"name": "preserve"},
        )
        assert result.records["ACC_A"]["name"] == "Preferred strain"
        assert result.conflicts[0].chosen_source == "user"

    def test_replace_selected_field_only(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Replace a selected field while retaining other user values."""
        user = {accession: dict(fields) for accession, fields in user_records.items()}
        user["ACC_A"]["host"] = "unknown"
        result = reconcile_metadata(
            user,
            external_records,
            field_policies={"host": "replace", "name": "preserve"},
        )
        assert result.records["ACC_A"] == {
            "name": "Preferred strain", "host": "human",
        }
        assert {(c.field, c.chosen_source) for c in result.conflicts} == {
            ("name", "user"), ("host", "external"),
        }

    def test_explicit_decision_overrides_field_policy(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Allow accession-specific exceptions to field-wide preservation."""
        result = reconcile_metadata(
            user_records,
            external_records,
            field_policies={"name": "preserve"},
            decisions={("ACC_A", "name"): "external"},
        )
        assert result.records["ACC_A"]["name"] == "NCBI strain"
        assert result.conflicts[0].chosen_source == "external"

    def test_explicit_user_decision_overrides_field_replacement(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Allow a user to reject an otherwise automatic replacement."""
        result = reconcile_metadata(
            user_records,
            external_records,
            field_policies={"name": "replace"},
            decisions={("ACC_A", "name"): "user"},
        )
        assert result.records["ACC_A"]["name"] == "Preferred strain"

    def test_review_field_preserves_until_decided(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Treat review as a conservative default, not automatic replacement."""
        result = reconcile_metadata(
            user_records,
            external_records,
            policy="replace",
            field_policies={"name": "review"},
        )
        assert result.records["ACC_A"]["name"] == "Preferred strain"
        assert result.conflicts[0].chosen_source == "user"

    def test_missing_values_are_filled_regardless_of_field_policy(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Fill blank names and absent hosts even under preserve and review."""
        result = reconcile_metadata(
            user_records,
            external_records,
            field_policies={"name": "preserve", "host": "review"},
        )
        assert result.records["ACC_A"]["host"] == "human"
        assert result.records["ACC_B"]["name"] == "NCBI B"

    def test_unlisted_fields_use_global_policy(self) -> None:
        """Apply the global policy to fields without specific rules."""
        user: MetadataTable = {"ACC_A": {"name": "Mine", "country": "USA"}}
        external: MetadataTable = {"ACC_A": {"name": "NCBI", "country": "Canada"}}
        result = reconcile_metadata(
            user, external, policy="replace", field_policies={"name": "preserve"},
        )
        assert result.records["ACC_A"] == {"name": "Mine", "country": "Canada"}

    @pytest.mark.parametrize("field", ["", " "])
    def test_rejects_invalid_field_names(self, field: str) -> None:
        """Reject blank field-policy keys."""
        with pytest.raises(ValueError, match="Field policy keys"):
            reconcile_metadata({}, {}, field_policies={field: "preserve"})

    def test_rejects_unsupported_field_policy(self) -> None:
        """Reject field-level values outside the supported policy literals."""
        with pytest.raises(ValueError, match="Unsupported conflict policy for field"):
            reconcile_metadata(
                {}, {}, field_policies={"name": "maybe"},  # pyright: ignore[reportArgumentType]
            )

    def test_enrichment_passes_field_policies_through(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Apply field policies through the injected-fetcher interface."""
        calls: list[list[str]] = []

        def fetcher(accessions: Sequence[str]) -> MetadataTable:
            """Record requested accessions and return synthetic metadata."""
            calls.append(list(accessions))
            return external_records

        result = enrich_metadata(
            ["ACC_A", "ACC_B"],
            fetcher,
            user_records=user_records,
            field_policies={"name": "replace"},
        )
        assert calls == [["ACC_A", "ACC_B"]]
        assert result.records["ACC_A"]["name"] == "NCBI strain"

    def test_field_policy_does_not_mutate_sources(
        self,
        user_records: MetadataTable,
        external_records: MetadataTable,
    ) -> None:
        """Leave user and external mappings unchanged after field resolution."""
        before_user = {key: dict(row) for key, row in user_records.items()}
        before_external = {key: dict(row) for key, row in external_records.items()}
        policies = {"name": "replace", "host": "preserve"}
        reconcile_metadata(
            user_records, external_records, field_policies=policies, # pyright: ignore[reportArgumentType]
        )
        assert user_records == before_user
        assert external_records == before_external
        assert policies == {"name": "replace", "host": "preserve"}



class TestNCBIMetadataRetrieval:
    """Verify GenBank parsing and accession validation without network calls."""

    def test_extracts_genbank_qualifiers(self) -> None:
        """Extract structured source metadata from a mocked Entrez response."""
        with patch.object(Entrez, "efetch", return_value=StringIO(make_genbank_fixture())) as mocked:
            result = fetch_ncbi_metadata(["TEST0001.1"], email="test@example.org")
        assert result["TEST0001.1"]["name"] == "A/example/2020"
        assert result["TEST0001.1"]["host"] == "Homo sapiens"
        assert result["TEST0001.1"]["country"] == "USA: Texas"
        assert result["TEST0001.1"]["taxonomy_id"] == "11320"
        assert result["TEST0001.1"]["isolate"] is None
        assert mocked.call_args.kwargs["rettype"] == "gb"

    def test_rejects_missing_accession(self) -> None:
        """Reject responses that omit requested accessions."""
        with patch.object(Entrez, "efetch", return_value=StringIO(make_genbank_fixture())):
            with pytest.raises(ValueError, match="omitted requested"):
                fetch_ncbi_metadata(["TEST0001.1", "TEST0002.1"], email="test@example.org")

    def test_rejects_invalid_batch_size(self) -> None:
        """Reject invalid batch sizes before contacting NCBI."""
        with pytest.raises(ValueError, match="at least 1"):
            fetch_ncbi_metadata(["TEST0001.1"], email="test@example.org", batch_size=0)

    def test_mocked_retrieval_can_be_reconciled(self) -> None:
        """Preserve a preferred user name while enriching missing fields."""
        with patch.object(Entrez, "efetch", return_value=StringIO(make_genbank_fixture())):
            external = fetch_ncbi_metadata(["TEST0001.1"], email="test@example.org")
        result = reconcile_metadata({"TEST0001.1": {"name": "My name"}}, external)
        assert result.records["TEST0001.1"]["name"] == "My name"
        assert result.records["TEST0001.1"]["host"] == "Homo sapiens"

