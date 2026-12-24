"""
Unit tests for influenza_phylogeny.phylogeny.io.

Verifies Newick round trips, validation at I/O boundaries, safe file
replacement, and preservation of caller-owned trees.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from copy import deepcopy
from pathlib import Path

import pytest
from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.phylogeny.io import read_tree, write_tree


def make_tree() -> Tree:
    """Create a synthetic tree with identifiable topology and branch lengths."""
    return Tree(root=Clade(clades=[
        Clade(clades=[Clade(name="A", branch_length=0.1), Clade(name="B", branch_length=0.2)], branch_length=0.3),
        Clade(name="C", branch_length=0.4),
    ]))


def leaf_lengths(tree: Tree) -> dict[str, float | None]:
    """Return terminal branch lengths indexed by sequence identifier."""
    return {tip.name: tip.branch_length for tip in tree.get_terminals() if tip.name is not None} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]


class TestReadTree:
    """Verify single-tree Newick input and structural validation."""

    def test_reads_newick_tree(self, tmp_path: Path):
        """Load a valid Newick file as a canonical Biopython tree."""
        path = tmp_path / "tree.nwk"
        path.write_text("((A:0.1,B:0.2):0.3,C:0.4);\n", encoding="utf-8")
        tree = read_tree(path)
        assert isinstance(tree, Tree)
        assert set(leaf_lengths(tree)) == {"A", "B", "C"}
        assert leaf_lengths(tree)["A"] == pytest.approx(0.1)

    def test_accepts_string_path_and_expected_ids(self, tmp_path: Path):
        """Accept string paths and order-independent expected identifiers."""
        path = tmp_path / "tree.nwk"
        path.write_text("(A,B,C);\n", encoding="utf-8")
        assert len(read_tree(str(path), expected_ids=["C", "A", "B"]).get_terminals()) == 3 # pyright: ignore[reportUnknownArgumentType]

    def test_rejects_missing_file(self, tmp_path: Path):
        """Raise FileNotFoundError when the source does not exist."""
        with pytest.raises(FileNotFoundError, match="not found"):
            read_tree(tmp_path / "missing.nwk")

    def test_rejects_multiple_trees(self, tmp_path: Path):
        """Reject a file containing more than one Newick tree."""
        path = tmp_path / "multiple.nwk"
        path.write_text("(A,B);\n(C,D);\n", encoding="utf-8")
        with pytest.raises(ValueError):
            read_tree(path)

    def test_rejects_empty_file(self, tmp_path: Path):
        """Reject a file containing no trees."""
        path = tmp_path / "empty.nwk"
        path.write_text("", encoding="utf-8")
        with pytest.raises(ValueError):
            read_tree(path)

    def test_rejects_invalid_tree(self, tmp_path: Path):
        """Validate parsed leaves before returning the tree."""
        path = tmp_path / "duplicate.nwk"
        path.write_text("(A,A);\n", encoding="utf-8")
        with pytest.raises(ValueError, match="duplicate"):
            read_tree(path)

    def test_rejects_unexpected_identifiers(self, tmp_path: Path):
        """Reject trees whose leaves differ from the expected identifiers."""
        path = tmp_path / "tree.nwk"
        path.write_text("(A,B);\n", encoding="utf-8")
        with pytest.raises(ValueError, match="do not match"):
            read_tree(path, expected_ids=["A", "C"])


class TestWriteTree:
    """Verify Newick output and explicit overwrite protection."""

    def test_writes_newick_and_returns_path(self, tmp_path: Path):
        """Write one Newick tree and return its destination."""
        path = tmp_path / "tree.nwk"
        assert write_tree(make_tree(), path) == path
        assert path.is_file()
        assert path.read_text(encoding="utf-8").strip().endswith(";")

    def test_rejects_existing_file_by_default(self, tmp_path: Path):
        """Protect an existing file from accidental replacement."""
        path = tmp_path / "tree.nwk"
        path.write_text("original content", encoding="utf-8")
        with pytest.raises(FileExistsError):
            write_tree(make_tree(), path)
        assert path.read_text(encoding="utf-8") == "original content"

    def test_explicit_overwrite(self, tmp_path: Path):
        """Replace an existing file only when overwrite is enabled."""
        path = tmp_path / "tree.nwk"
        path.write_text("original content", encoding="utf-8")
        assert write_tree(make_tree(), path, overwrite=True) == path
        assert set(leaf_lengths(read_tree(path))) == {"A", "B", "C"}

    def test_rejects_invalid_tree_before_creating_file(self, tmp_path: Path):
        """Avoid creating output when validation fails."""
        path = tmp_path / "invalid.nwk"
        tree = Tree(root=Clade(clades=[Clade(name="A"), Clade(name="A")]))
        with pytest.raises(ValueError, match="duplicate"):
            write_tree(tree, path)
        assert not path.exists()

    def test_requires_existing_parent_directory(self, tmp_path: Path):
        """Do not silently create missing output directories."""
        with pytest.raises(FileNotFoundError):
            write_tree(make_tree(), tmp_path / "missing" / "tree.nwk")


class TestTreeRoundTrip:
    """Verify serialization integrity without requiring exact Newick text."""

    def test_preserves_leaf_ids_branch_lengths_and_clade(self, tmp_path: Path):
        """Preserve identifiers, numeric lengths, and a known grouping."""
        original = make_tree()
        path = tmp_path / "roundtrip.nwk"
        write_tree(original, path)
        loaded = read_tree(path, expected_ids=["C", "B", "A"])
        assert set(leaf_lengths(loaded)) == set(leaf_lengths(original))
        for name, length in leaf_lengths(original).items():
            assert leaf_lengths(loaded)[name] == pytest.approx(length)
        assert {tip.name for tip in loaded.common_ancestor("A", "B").get_terminals()} == {"A", "B"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    def test_does_not_mutate_input_tree(self, tmp_path: Path):
        """Keep the original topology and branch lengths unchanged."""
        tree = make_tree()
        snapshot = deepcopy(tree)
        original_root = tree.root # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        original_tips = tree.get_terminals() # pyright: ignore[reportUnknownVariableType]
        write_tree(tree, tmp_path / "tree.nwk")
        assert tree.root is original_root # pyright: ignore[reportUnknownMemberType]
        assert all(a is b for a, b in zip(original_tips, tree.get_terminals(), strict=True)) # pyright: ignore[reportUnknownArgumentType, reportUnknownVariableType]
        assert leaf_lengths(tree) == leaf_lengths(snapshot)

