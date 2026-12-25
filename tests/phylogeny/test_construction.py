"""
Unit tests for influenza_phylogeny.phylogeny.construction.

Verifies structural validation, distance-based NJ/UPGMA inference,
method dispatch, and preservation of caller-owned alignments.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from collections.abc import Iterator
from copy import deepcopy
from typing import Literal, cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator, 
    DistanceTreeConstructor, 
    DistanceMatrix,
    )
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.phylogeny.construction import construct_tree
from influenza_phylogeny.phylogeny.distance import DistanceModel


def make_record(sequence: str, identifier: str) -> SeqRecord:
    """Create a synthetic aligned sequence record."""
    return SeqRecord(Seq(sequence), id=identifier, description="Synthetic tree test")


def make_alignment(*records: SeqRecord) -> MultipleSeqAlignment:
    """Construct an alignment using Biopython's length checks."""
    return MultipleSeqAlignment(list(records))


def alignment_records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Return alignment records with explicit Biopython iterator typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


@pytest.fixture
def example_alignment() -> MultipleSeqAlignment:
    """Provide a small alignment with unique sequences and identifiers."""
    return make_alignment(
        make_record("AAAAAA", "A"),
        make_record("AAAAAT", "B"),
        make_record("CCCCCC", "C"),
        make_record("CCCCCT", "D"),
    )


class TestInputValidation:
    """Reject structurally invalid alignments before distance calculation."""

    def test_rejects_wrong_type(self):
        """Reject objects that are not multiple sequence alignments."""
        with pytest.raises(TypeError, match="MultipleSeqAlignment"):
            construct_tree("not an alignment")  # pyright: ignore[reportArgumentType]

    @pytest.mark.parametrize("records", [[], [make_record("AAAA", "A")]])
    def test_rejects_too_few_records(self, records: list[SeqRecord]):
        """Require at least two aligned sequences."""
        with pytest.raises(ValueError, match="at least two"):
            construct_tree(make_alignment(*records))

    @pytest.mark.parametrize("identifier", ["", "  "])
    def test_rejects_blank_identifier(self, identifier: str):
        """Reject empty and whitespace-only sequence identifiers."""
        with pytest.raises(ValueError, match="missing or empty identifier"):
            construct_tree(make_alignment(make_record("AAAA", identifier), make_record("AAAT", "B")))

    @pytest.mark.parametrize("identifier", [" A", "A ", "A B", "A\tB"])
    def test_rejects_identifier_whitespace(self, identifier: str):
        """Reject identifiers containing whitespace."""
        with pytest.raises(ValueError, match="contains whitespace"):
            construct_tree(make_alignment(make_record("AAAA", identifier), make_record("AAAT", "B")))

    def test_rejects_duplicate_identifiers(self):
        """Reject duplicate leaf identifiers."""
        with pytest.raises(ValueError, match="Duplicate alignment identifier"):
            construct_tree(make_alignment(make_record("AAAA", "A"), make_record("AAAT", "A")))

    def test_rejects_missing_sequence(self):
        """Reject aligned records with missing sequence data."""
        alignment = make_alignment(make_record("AAAA", "A"), make_record("AAAT", "B"))
        alignment_records(alignment)[0].seq = None  # pyright: ignore[reportAttributeAccessIssue]
        with pytest.raises(ValueError, match="has no sequence"):
            construct_tree(alignment)

    def test_rejects_gap_only_record(self):
        """Reject records that contain no biological residues."""
        with pytest.raises(ValueError, match="only gaps"):
            construct_tree(make_alignment(make_record("----", "A"), make_record("AA--", "B")))

    def test_rejects_zero_length_alignment(self):
        """Reject zero-length aligned records."""
        with pytest.raises(ValueError, match="only gaps|zero-length"):
            construct_tree(make_alignment(make_record("", "A"), make_record("", "B")))

    def test_rejects_unsupported_method(self, example_alignment: MultipleSeqAlignment):
        """Reject tree-construction methods other than NJ and UPGMA."""
        with pytest.raises(ValueError, match="Unsupported tree-construction method"):
            construct_tree(example_alignment, "maximum_likelihood")  # pyright: ignore[reportArgumentType]


class TestTreeConstruction:
    """Verify Biopython inference and identity-distance behavior."""

    @pytest.mark.parametrize("method", ["nj", "upgma"])
    def test_returns_tree_with_expected_leaves(self, example_alignment: MultipleSeqAlignment, method: str):
        """Return a tree with exactly the input identifiers as leaves."""
        tree = construct_tree(example_alignment, cast(Literal["nj", "upgma"], method))
        assert isinstance(tree, Tree)
        assert sorted(t.name for t in tree.get_terminals()) == ["A", "B", "C", "D"] # pyright: ignore[reportUnknownVariableType, reportUnknownArgumentType, reportUnknownMemberType]

    def test_default_is_neighbor_joining(self, monkeypatch: pytest.MonkeyPatch, example_alignment: MultipleSeqAlignment):
        """Dispatch to NJ when no construction method is specified."""
        calls: list[str] = []
        original_nj = DistanceTreeConstructor.nj # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

        def tracking_nj(self: DistanceTreeConstructor, dm: object) -> Tree:
            """Record the selected method while invoking the real constructor."""
            calls.append("nj")
            return original_nj(self, dm)  # pyright: ignore[reportUnknownMemberType,reportArgumentType]

        monkeypatch.setattr(DistanceTreeConstructor, "nj", tracking_nj)
        construct_tree(example_alignment)
        assert calls == ["nj"]

    def test_upgma_dispatch(self, monkeypatch: pytest.MonkeyPatch, example_alignment: MultipleSeqAlignment):
        """Dispatch to UPGMA when explicitly requested."""
        calls: list[str] = []
        original_upgma = DistanceTreeConstructor.upgma # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]

        def tracking_upgma(self: DistanceTreeConstructor, dm: object) -> Tree:
            """Record the selected method while invoking the real constructor."""
            calls.append("upgma")
            return original_upgma(self, dm)  # pyright: ignore[reportUnknownMemberType,reportArgumentType]

        monkeypatch.setattr(DistanceTreeConstructor, "upgma", tracking_upgma)
        construct_tree(example_alignment, "upgma")
        assert calls == ["upgma"]

    def test_identity_distance_on_known_sequences(self):
        """Verify the underlying uncorrected identity distance calculation."""
        alignment = make_alignment(make_record("AAAA", "A"), make_record("AAAT", "B"))
        matrix = DistanceCalculator("identity").get_distance(alignment) # pyright: ignore[reportUnknownMemberType]
        assert matrix["A", "B"] == pytest.approx(0.25)
        assert matrix["A", "A"] == pytest.approx(0.0)

    def test_upgma_groups_identical_sequences(self):
        """Place identical sequences in a common UPGMA clade."""
        alignment = make_alignment(
            make_record("AAAAAA", "A"), make_record("AAAAAA", "B"),
            make_record("CCCCCC", "C"), make_record("CCCCCC", "D"),
        )
        tree = construct_tree(alignment, "upgma")
        assert {tip.name for tip in tree.common_ancestor("A", "B").get_terminals()} == {"A", "B"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        assert {tip.name for tip in tree.common_ancestor("C", "D").get_terminals()} == {"C", "D"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]


class TestNonMutation:
    """Verify tree inference leaves the original alignment unchanged."""

    @pytest.mark.parametrize("method", ["nj", "upgma"])
    def test_does_not_modify_alignment(self, example_alignment: MultipleSeqAlignment, method: str):
        """Preserve alignment records, order, and biological residues."""
        original_records = alignment_records(example_alignment)
        snapshot = deepcopy([(r.id, str(r.seq), r.description) for r in original_records])
        construct_tree(example_alignment, cast(Literal["nj", "upgma"], method))
        after_records = alignment_records(example_alignment)
        assert [(r.id, str(r.seq), r.description) for r in after_records] == snapshot
        assert all(a is b for a, b in zip(original_records, after_records, strict=True))


class TestDistanceMatrixConstruction:
    """Verify precomputed matrices and explicit evolutionary models."""

    @pytest.mark.parametrize("method", ["nj", "upgma"])
    def test_precomputed_matrix(self, method: Literal["nj", "upgma"]) -> None:
        """Infer a tree directly from a validated distance matrix."""
        matrix = DistanceMatrix(["A", "B", "C"], [[0], [0.1, 0], [0.2, 0.3, 0]])
        tree = construct_tree(matrix, method=method)
        assert isinstance(tree, Tree)
        assert {tip.name for tip in tree.get_terminals()} == {"A", "B", "C"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    @pytest.mark.parametrize("model", ["identity", "jc69", "k80", "tn93"])
    def test_explicit_nucleotide_model(self, model: str) -> None:
        """Use a selected nucleotide distance model to infer a tree."""
        alignment = make_alignment(
            make_record("ACGTACGT", "A"),
            make_record("ACGTACGA", "B"),
            make_record("ACGTTCGT", "C"),
        )
        tree = construct_tree(alignment, distance_model=cast(DistanceModel, model))
        assert {tip.name for tip in tree.get_terminals()} == {"A", "B", "C"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    def test_explicit_protein_model(self) -> None:
        """Infer a tree using Poisson-corrected protein distances."""
        alignment = make_alignment(
            make_record("ACDEFG", "A"),
            make_record("ACDEFA", "B"),
            make_record("ACDFFG", "C"),
        )
        tree = construct_tree(alignment, distance_model="poisson", sequence_type="protein")
        assert {tip.name for tip in tree.get_terminals()} == {"A", "B", "C"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    def test_matrix_rejects_distance_options(self) -> None:
        """Reject model options that cannot change precomputed distances."""
        matrix = DistanceMatrix(["A", "B"], [[0], [0.1, 0]])
        with pytest.raises(ValueError, match="Distance options"):
            construct_tree(matrix, distance_model="jc69")

    def test_rejects_negative_matrix_distance(self) -> None:
        """Reject invalid negative evolutionary distances."""
        matrix = DistanceMatrix(["A", "B"], [[0], [-0.1, 0]])
        with pytest.raises(ValueError, match="negative"):
            construct_tree(matrix)

    def test_rejects_nonfinite_matrix_distance(self) -> None:
        """Reject nonfinite precomputed distances."""
        matrix = DistanceMatrix(["A", "B"], [[0], [float("nan"), 0]])
        with pytest.raises(ValueError, match="nonfinite"):
            construct_tree(matrix)

    def test_does_not_modify_matrix(self) -> None:
        """Leave caller-owned matrices unchanged during inference."""
        matrix = DistanceMatrix(["A", "B", "C"], [[0], [0.1, 0], [0.2, 0.3, 0]])
        original = deepcopy(matrix.matrix) # pyright: ignore[reportUnknownMemberType, reportUnknownArgumentType, reportUnknownVariableType]
        construct_tree(matrix)
        assert matrix.matrix == original # pyright: ignore[reportUnknownMemberType]

