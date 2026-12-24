"""
Optional live integration tests for NCBI Entrez retrieval.

Requires network access and environment variables:
    RUN_NCBI_TESTS=1
    NCBI_EMAIL

They are skipped unless explicitly enabled.
"""

import os

from pathlib import Path

import pytest

from unittest.mock import patch

from influenza_phylogeny.sequences.accessions import fetch_sequences


@pytest.mark.integration
def test_live_entrez_retrieval(tmp_path: Path):
    """Retrieve real influenza sequences and verify caching."""

    # KEY SWITCH -- keeps this test "opt in"
    if os.getenv("RUN_NCBI_TESTS") != "1":
        pytest.skip("Live NCBI tests are disabled.")

    email = os.getenv("NCBI_EMAIL")

    if not email:
        pytest.skip("NCBI_EMAIL is not configured.")

    api_key = os.getenv("NCBI_API_KEY") or None

    accessions = [
        "EU124177.1",
        "CY163864.1",
    ]

    # First run: retrieve from NCBI and populate the cache.
    records = fetch_sequences(
        accessions=accessions,
        email=email,
        sequence_type="nucleotide",
        batch_size=1,
        cache_dir=tmp_path,
        api_key=api_key,
    )

    assert [record.id for record in records] == accessions
    assert all(record.seq is not None and len(record.seq) > 0 for record in records)

    # Second run: verify that cached records are usable.
    with patch(
        "influenza_phylogeny.sequences.accessions._fetch_batch",
        side_effect=AssertionError("Cache unexpectedly contacted NCBI"),
    ):
        cached_records = fetch_sequences(
            accessions=accessions,
            email=email,
            sequence_type="nucleotide",
            batch_size=1,
            cache_dir=tmp_path,
            api_key=api_key,
        )

    assert [record.id for record in cached_records] == accessions

    assert [
        str(record.seq) for record in cached_records
    ] == [
        str(record.seq) for record in records
    ]

    