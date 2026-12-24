"""
Optional live integration tests for NCBI GenBank metadata retrieval.

Requires network access and environment variables:
    RUN_NCBI_TESTS=1
    NCBI_EMAIL

They are skipped unless explicitly enabled.
"""

import os
from pathlib import Path

import pytest

from influenza_phylogeny.sequences.metadata import (
    fetch_ncbi_metadata,
    read_metadata_csv,
    reconcile_metadata,
    write_metadata_csv,
)

@pytest.mark.integration
class TestMetadataLive:
    """Verify real Entrez metadata retrieval and offline snapshot reuse."""

    def test_live_genbank_metadata_and_offline_reconciliation(self, tmp_path: Path) -> None:
        """Fetch real records once, save them, and reconcile locally."""
        if os.getenv("RUN_NCBI_TESTS") != "1":
            pytest.skip("Live NCBI tests are disabled.")
        email = os.getenv("NCBI_EMAIL")
        if not email:
            pytest.skip("NCBI_EMAIL is not configured.")
        accessions = ["EU124177.1", "CY163864.1"]
        external = fetch_ncbi_metadata(
            accessions,
            email=email,
            sequence_type="nucleotide",
            batch_size=1,
            api_key=os.getenv("NCBI_API_KEY") or None,
        )
        assert list(external) == accessions
        assert all(external[accession]["description"] for accession in accessions)

        snapshot = write_metadata_csv(external, tmp_path / "ncbi_metadata.csv")
        reloaded = read_metadata_csv(snapshot)
        assert list(reloaded) == accessions
        assert reloaded == external

        preferred = {accession: {"name": f"Preferred {index}"} for index, accession in enumerate(accessions)}
        result = reconcile_metadata(preferred, reloaded, field_policies={"name": "preserve"})
        assert all(result.records[accession]["name"] == preferred[accession]["name"] for accession in accessions)
        final_path = write_metadata_csv(result.records, tmp_path / "final_metadata.csv")
        reloaded_final = read_metadata_csv(final_path)

        assert set(reloaded_final) == set(result.records)

        for accession, original_fields in result.records.items():
            reloaded_fields = reloaded_final[accession]

            for field, original_value in original_fields.items():
                assert reloaded_fields[field] == original_value

            for field, reloaded_value in reloaded_fields.items():
                if field not in original_fields:
                    assert reloaded_value is None

