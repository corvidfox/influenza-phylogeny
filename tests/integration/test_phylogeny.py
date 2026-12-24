"""
Integration tests for the alignment-to-phylogeny pipeline.

Verifies real alignment backend execution followed by Biopython tree
construction through the public interfaces.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from collections.abc import Iterator
from pathlib import Path
from typing import Literal, cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.BaseTree import Tree
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.sequences.alignment import align_sequences
from influenza_phylogeny.sequences.alignment.core import AlignmentBackend
from influenza_phylogeny.sequences.alignment.validation import validate_alignment
from influenza_phylogeny.phylogeny.construction import construct_tree
from influenza_phylogeny.phylogeny.io import (
    read_tree, 
    write_tree
    )
from influenza_phylogeny.phylogeny.validation import validate_tree
from influenza_phylogeny.phylogeny.annotation import (
    annotate_tree, 
    get_tree_annotations,
    )
from influenza_phylogeny.sequences.metadata import reconcile_metadata


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic sequence record for pipeline testing."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic integration test sequence")


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Return alignment records with explicit Biopython typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


@pytest.mark.integration
class TestPhylogenyIntegration:
    """Verify alignment output can be used directly for tree construction."""

    @pytest.mark.parametrize("backend", ["pymuscle5", "pyfamsa", "skbio", "biotite"])
    @pytest.mark.parametrize("method", ["nj", "upgma"])
    def test_real_protein_alignment_to_tree(self, backend: str, method: Literal["nj", "upgma"]):
        """Build a protein alignment and infer a tree without file conversion."""
        pytest.importorskip(backend)
        originals = [
            make_record("MKTII", "SEQ_A"),
            make_record("MKII", "SEQ_B"),
            make_record("MKTLI", "SEQ_C"),
        ]
        alignment = align_sequences(
            originals, sequence_type="protein", backend=cast(AlignmentBackend, backend)
        )
        assert validate_alignment(alignment, originals) is alignment
        before = [(record.id, str(record.seq)) for record in alignment_records(alignment)]

        tree = construct_tree(alignment, method=method)

        assert isinstance(tree, Tree)
        assert sorted(tip.name for tip in tree.get_terminals()) == sorted(record.id for record in originals) # pyright: ignore[reportArgumentType, reportUnknownVariableType, reportUnknownArgumentType, reportUnknownMemberType]
        assert [(record.id, str(record.seq)) for record in alignment_records(alignment)] == before
        assert validate_tree(
            tree,
            expected_ids=[record.id for record in originals], # pyright: ignore[reportArgumentType]
        ) is tree

    @pytest.mark.parametrize("backend", ["skbio", "biotite"])
    @pytest.mark.parametrize("method", ["nj", "upgma"])
    @pytest.mark.parametrize(
        "sequences",
        [
            ("ACGTTACG", "ACGTACG", "ACGTCACG"),
            ("ACGUUACG", "ACGUACG", "ACGUCACG"),
        ],
    )
    def test_real_nucleotide_alignment_to_tree(
        self,
        backend: str,
        method: Literal["nj", "upgma"],
        sequences: tuple[str, str, str],
    ):
        """Infer NJ and UPGMA trees from real DNA and RNA alignments."""
        pytest.importorskip(backend)
        originals = [make_record(sequence, f"SEQ_{i}") for i, sequence in enumerate(sequences)]
        alignment = align_sequences(
            originals, sequence_type="nucleotide", backend=cast(AlignmentBackend, backend)
        )
        assert validate_alignment(alignment, originals) is alignment
        before = [(record.id, str(record.seq)) for record in alignment_records(alignment)]

        tree = construct_tree(alignment, method=method)

        assert isinstance(tree, Tree)
        assert sorted(tip.name for tip in tree.get_terminals()) == sorted(record.id for record in originals) # pyright: ignore[reportArgumentType, reportUnknownVariableType, reportUnknownArgumentType, reportUnknownMemberType]
        assert [(record.id, str(record.seq)) for record in alignment_records(alignment)] == before
        assert validate_tree(
            tree,
            expected_ids=[record.id for record in originals], # pyright: ignore[reportArgumentType]
        ) is tree


@pytest.mark.integration
class TestPhylogenyIOIntegration:
    """Verify real alignment, inference, serialization, and reloading."""

    @pytest.mark.parametrize("backend", ["skbio", "biotite"])
    @pytest.mark.parametrize("method", ["nj", "upgma"])
    def test_alignment_tree_newick_round_trip(
        self,
        tmp_path: Path,
        backend: str,
        method: Literal["nj", "upgma"],
    ):
        """Round-trip an inferred tree through Newick without losing leaf identities."""
        pytest.importorskip(backend)
        originals = [
            make_record("ACGTTACG", "SEQ_A"),
            make_record("ACGTACG", "SEQ_B"),
            make_record("ACGTCACG", "SEQ_C"),
        ]
        alignment = align_sequences(
            originals, sequence_type="nucleotide", backend=cast(AlignmentBackend, backend)
        )
        assert validate_alignment(alignment, originals) is alignment
        tree = construct_tree(alignment, method=method)
        expected_ids = [record.id for record in originals]
        assert validate_tree(tree, expected_ids=expected_ids) is tree # pyright: ignore[reportArgumentType]

        path = tmp_path / "inferred.nwk"
        assert write_tree(tree, path) == path
        reloaded = read_tree(path, expected_ids=expected_ids) # pyright: ignore[reportArgumentType]

        assert isinstance(reloaded, Tree)
        assert {tip.name for tip in reloaded.get_terminals()} == set(expected_ids) # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        assert len(reloaded.get_terminals()) == len(tree.get_terminals()) # pyright: ignore[reportUnknownArgumentType]
        assert validate_tree(
            tree,
            expected_ids=[record.id for record in originals], # pyright: ignore[reportArgumentType]
        ) is tree


@pytest.mark.integration
class TestPhylogenyAnnotationIntegration:
    """Verify reconciled metadata can annotate a real inferred tree."""

    @pytest.mark.parametrize("backend", ["skbio", "biotite"])
    def test_reconciled_metadata_on_inferred_tree(self, backend: str) -> None:
        """Preserve preferred strain names through alignment and annotation."""
        pytest.importorskip(backend)
        originals = [
            make_record("ACGTTACG", "SEQ_A"),
            make_record("ACGTACG", "SEQ_B"),
            make_record("ACGTCACG", "SEQ_C"),
        ]
        alignment = align_sequences(
            originals,
            sequence_type="nucleotide",
            backend=cast(AlignmentBackend, backend),
        )
        assert validate_alignment(alignment, originals) is alignment
        tree = construct_tree(alignment)

        user = {
            "SEQ_A": {"name": "Preferred A"},
            "SEQ_B": {"name": "Preferred B"},
            "SEQ_C": {"name": "Preferred C"},
        }
        external = {
            "SEQ_A": {"name": "External A", "host": "human"},
            "SEQ_B": {"name": "External B", "host": "avian"},
            "SEQ_C": {"name": "External C", "host": "human"},
        }
        reconciled = reconcile_metadata(user, external, field_policies={"name": "preserve"})
        annotated = annotate_tree(tree, reconciled.records)
        annotations = get_tree_annotations(annotated)

        assert annotated is not tree
        assert {tip.name for tip in annotated.get_terminals()} == set(user) # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        assert all(annotations[accession]["name"] == user[accession]["name"] for accession in user)
        assert annotations["SEQ_B"]["host"] == "avian"
        assert get_tree_annotations(tree) == {accession: {} for accession in user}

