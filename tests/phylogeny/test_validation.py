"""
Unit tests for influenza_phylogeny.phylogeny.validation.

Verifies tree structure, leaf identifiers, branch lengths, and preservation
of caller-owned Biopython trees.
"""

# Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
# with incomplete/partially unknown upstream type annotations (producing
# "partially unknown" errors under Pylance strict mode). Targeted
# `# pyright: ignore[...]` suppressions are used below to keep strict
# checking intact for the rest of this module.

from copy import deepcopy
from math import inf, nan

import pytest
from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.phylogeny.validation import validate_tree


def make_tree(*identifiers: str) -> Tree:
    """Create a synthetic tree with the specified terminal identifiers."""
    return Tree(root=Clade(clades=[Clade(name=identifier) for identifier in identifiers]))


class TestTreeValidation:
    """Accept valid Biopython trees and reject malformed structures."""

    def test_accepts_valid_tree(self):
        """Return a valid tree without wrapping or copying it."""
        tree = make_tree("SEQ_A", "SEQ_B", "SEQ_C")
        assert validate_tree(tree) is tree

    def test_accepts_unnamed_internal_nodes(self):
        """Allow internal clades without names."""
        tree = Tree(root=Clade(clades=[Clade(clades=[Clade(name="A"), Clade(name="B")]), Clade(name="C")]))
        assert validate_tree(tree) is tree

    @pytest.mark.parametrize("length", [None, 0.0, -0.25, 0.25])
    def test_accepts_finite_or_missing_branch_lengths(self, length: float | None):
        """Allow missing, zero, negative, and positive branch lengths."""
        tree = make_tree("A", "B")
        tree.root.clades[0].branch_length = length # pyright: ignore[reportUnknownMemberType]
        assert validate_tree(tree) is tree

    def test_rejects_wrong_type(self):
        """Reject objects that are not Biopython trees."""
        with pytest.raises(TypeError, match="Biopython Tree"):
            validate_tree("not a tree")  # pyright: ignore[reportArgumentType]

    def test_rejects_missing_root(self):
        """Reject trees without a root clade."""
        tree = make_tree("A", "B")
        tree.root = None  # pyright: ignore[reportAttributeAccessIssue,reportAssignmentType]
        with pytest.raises(ValueError, match="no root"):
            validate_tree(tree)

    @pytest.mark.parametrize("identifiers, message", [((), "missing or empty identifier"), (("A",), "at least two leaves")])
    def test_rejects_too_few_leaves(self, identifiers: tuple[str, ...], message: str):
        """Require at least two terminal clades."""
        with pytest.raises(ValueError, match=message):
            validate_tree(make_tree(*identifiers))

    @pytest.mark.parametrize("identifier", ["", " ", "A B", "A\tB", "A\nB"])
    def test_rejects_invalid_leaf_names(self, identifier: str):
        """Reject empty and whitespace-containing leaf identifiers."""
        with pytest.raises(ValueError, match="identifier"):
            validate_tree(make_tree("VALID", identifier))

    def test_rejects_missing_leaf_name(self):
        """Reject terminal clades without an identifier."""
        tree = make_tree("A", "B")
        tree.root.clades[1].name = None # pyright: ignore[reportUnknownMemberType]
        with pytest.raises(ValueError, match="missing or empty"):
            validate_tree(tree)

    def test_rejects_duplicate_leaf_names(self):
        """Reject repeated terminal identifiers."""
        with pytest.raises(ValueError, match="duplicate"):
            validate_tree(make_tree("A", "A"))

    @pytest.mark.parametrize("length", [nan, inf, -inf])
    def test_rejects_nonfinite_branch_lengths(self, length: float):
        """Reject NaN and infinite branch lengths, including on internal nodes."""
        tree = make_tree("A", "B")
        tree.root.branch_length = length # pyright: ignore[reportUnknownMemberType]
        with pytest.raises(ValueError, match="nonfinite"):
            validate_tree(tree)

    def test_rejects_cycle(self):
        """Detect cycles without relying on recursive tree traversal."""
        tree = make_tree("A", "B")
        tree.root.clades.append(tree.root) # pyright: ignore[reportUnknownMemberType]
        with pytest.raises(ValueError, match="cycle or a shared clade"):
            validate_tree(tree)

    def test_rejects_shared_clade(self):
        """Reject a clade referenced by two different parents."""
        shared = Clade(name="A")
        tree = Tree(root=Clade(clades=[Clade(clades=[shared]), Clade(clades=[shared])]))
        with pytest.raises(ValueError, match="cycle or a shared clade"):
            validate_tree(tree)


class TestExpectedIdentifiers:
    """Verify optional exact matching against expected leaf identifiers."""

    def test_accepts_matching_ids_in_any_order(self):
        """Compare expected identifiers without requiring traversal order."""
        tree = make_tree("A", "B", "C")
        assert validate_tree(tree, expected_ids=["C", "A", "B"]) is tree

    def test_rejects_empty_expected_ids(self):
        """Reject an explicitly empty expected collection."""
        with pytest.raises(ValueError, match="empty"):
            validate_tree(make_tree("A", "B"), expected_ids=[])

    @pytest.mark.parametrize("expected", [["A", ""], ["A", " "], ["A", None]])
    def test_rejects_invalid_expected_ids(self, expected: list[str | None]):
        """Reject missing and blank expected identifiers."""
        with pytest.raises(ValueError, match="nonempty strings"):
            validate_tree(make_tree("A", "B"), expected_ids=expected)  # pyright: ignore[reportArgumentType]

    def test_rejects_duplicate_expected_ids(self):
        """Reject duplicate entries in the expected collection."""
        with pytest.raises(ValueError, match="duplicates"):
            validate_tree(make_tree("A", "B"), expected_ids=["A", "A"])

    def test_reports_missing_and_unexpected_ids(self):
        """Report both missing and unexpected terminal identifiers."""
        with pytest.raises(ValueError, match="missing=.*C.*unexpected=.*B"):
            validate_tree(make_tree("A", "B"), expected_ids=["A", "C"])


class TestNonMutation:
    """Ensure validation never modifies the supplied tree."""

    def test_preserves_tree(self):
        """Preserve topology, metadata, and the original tree identity."""
        tree = make_tree("A", "B", "C")
        tree.root.clades[0].branch_length = -0.1 # pyright: ignore[reportUnknownMemberType]
        snapshot = deepcopy(tree)
        original_root = tree.root # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        original_tips = tree.get_terminals() # pyright: ignore[reportUnknownVariableType]

        assert validate_tree(tree, expected_ids=["A", "B", "C"]) is tree
        assert tree.root is original_root # pyright: ignore[reportUnknownMemberType]
        assert all(before is after for before, after in zip(original_tips, tree.get_terminals(), strict=True)) # pyright: ignore[reportUnknownArgumentType, reportUnknownVariableType]
        assert [(tip.name, tip.branch_length) for tip in tree.get_terminals()] == [ # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType] 
            (tip.name, tip.branch_length) for tip in snapshot.get_terminals() # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        ]

