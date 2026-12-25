"""
Unit tests for influenza_phylogeny.phylogeny.annotation.

Verifies accession-based annotation, conflict handling, strict matching,
and preservation of caller-owned Biopython trees.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from copy import deepcopy

import pytest
from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.phylogeny.annotation import annotate_tree, get_tree_annotations
from influenza_phylogeny.sequences.metadata import MetadataTable


def make_tree() -> Tree:
    """Create a synthetic tree with stable accession identifiers."""
    return Tree(root=Clade(clades=[Clade(name="ACC_A"), Clade(name="ACC_B")]))


def make_metadata() -> MetadataTable:
    """Create accession-keyed metadata with one missing field."""
    return {
        "ACC_A": {"name": "Preferred A", "host": "human"},
        "ACC_B": {"name": "Preferred B", "host": None},
    }


class TestTreeAnnotation:
    """Verify annotation assignment and accession identity preservation."""

    def test_attaches_metadata_by_accession(self) -> None:
        """Associate metadata with matching terminal names."""
        tree = annotate_tree(make_tree(), make_metadata())
        annotations = get_tree_annotations(tree)
        assert annotations["ACC_A"] == {"name": "Preferred A", "host": "human"}
        assert annotations["ACC_B"] == {"name": "Preferred B"}
        assert {tip.name for tip in tree.get_terminals()} == {"ACC_A", "ACC_B"} # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    def test_returns_empty_mapping_for_unannotated_leaves(self) -> None:
        """Include unannotated leaves in annotation retrieval."""
        assert get_tree_annotations(make_tree()) == {"ACC_A": {}, "ACC_B": {}}

    def test_rejects_missing_metadata_by_default(self) -> None:
        """Reject missing metadata for a tree terminal."""
        with pytest.raises(ValueError, match="identifiers differ"):
            annotate_tree(make_tree(), {"ACC_A": {"host": "human"}})

    def test_rejects_extra_metadata_by_default(self) -> None:
        """Reject metadata identifiers not represented by a tree terminal."""
        metadata = {**make_metadata(), "EXTRA": {"host": "avian"}}
        with pytest.raises(ValueError, match="unexpected"):
            annotate_tree(make_tree(), metadata)

    def test_ignore_unmatched_metadata(self) -> None:
        """Allow partial annotation when explicitly requested."""
        tree = annotate_tree(
            make_tree(), {"ACC_A": {"host": "human"}, "EXTRA": {"host": "avian"}},
            missing="ignore",
        )
        assert get_tree_annotations(tree) == {"ACC_A": {"host": "human"}, "ACC_B": {}}

    @pytest.mark.parametrize("missing", ["", "skip"])
    def test_rejects_invalid_missing_policy(self, missing: str) -> None:
        """Reject unsupported missing-metadata policies."""
        with pytest.raises(ValueError, match="Unsupported missing"):
            annotate_tree(make_tree(), make_metadata(), missing=missing)  # pyright: ignore[reportArgumentType]

    def test_rejects_invalid_metadata_field(self) -> None:
        """Reject blank annotation keys."""
        metadata: MetadataTable = {"ACC_A": {" ": "value"}, "ACC_B": {}}
        with pytest.raises(ValueError, match="Invalid metadata field"):
            annotate_tree(make_tree(), metadata)

    def test_rejects_invalid_metadata_value(self) -> None:
        """Reject nonstring metadata values."""
        metadata: MetadataTable = {"ACC_A": {"host": 123}, "ACC_B": {}}  # pyright: ignore[reportAssignmentType]
        with pytest.raises(TypeError, match="str or None"):
            annotate_tree(make_tree(), metadata)

    def test_preserves_vaccine_component_flags(self) -> None:
        """Preserve vaccine-component flags for downstream tree styling."""
        metadata: MetadataTable = {
            "ACC_A": {
                "name": "Vaccine strain",
                "vaccine component": "TRUE",
            },
            "ACC_B": {
                "name": "Circulating strain",
                "vaccine component": "FALSE",
            },
        }

        original = make_tree()
        annotated = annotate_tree(original, metadata)
        annotations = get_tree_annotations(annotated)

        assert annotations["ACC_A"]["vaccine component"] == "TRUE"
        assert annotations["ACC_B"]["vaccine component"] == "FALSE"

        vaccine_accessions = {
            accession
            for accession, fields in annotations.items()
            if fields.get("vaccine component") == "TRUE"
        }

        assert vaccine_accessions == {"ACC_A"}
        assert get_tree_annotations(original) == {
            "ACC_A": {},
            "ACC_B": {},
        }


class TestAnnotationConflicts:
    """Verify repeated annotation uses explicit conflict policies."""

    def test_preserves_existing_annotation_by_default(self) -> None:
        """Keep an existing meaningful value during subsequent annotation."""
        tree = annotate_tree(make_tree(), make_metadata())
        updated = annotate_tree(tree, {"ACC_A": {"name": "External A"}}, missing="ignore")
        assert get_tree_annotations(updated)["ACC_A"]["name"] == "Preferred A"

    def test_replaces_conflicting_annotation(self) -> None:
        """Replace a value only when explicitly requested."""
        tree = annotate_tree(make_tree(), make_metadata())
        updated = annotate_tree(
            tree, {"ACC_A": {"name": "External A"}},
            missing="ignore", conflicts="replace",
        )
        assert get_tree_annotations(updated)["ACC_A"]["name"] == "External A"
        assert get_tree_annotations(tree)["ACC_A"]["name"] == "Preferred A"

    def test_rejects_conflict(self) -> None:
        """Raise an error when conflicting annotations are forbidden."""
        tree = annotate_tree(make_tree(), make_metadata())
        with pytest.raises(ValueError, match="Annotation conflict"):
            annotate_tree(tree, {"ACC_A": {"name": "External A"}}, missing="ignore", conflicts="error")

    def test_fills_missing_values_without_erasing_existing(self) -> None:
        """Fill missing annotations while ignoring blank incoming values."""
        tree = annotate_tree(make_tree(), make_metadata())
        updated = annotate_tree(
            tree, {"ACC_A": {"name": None, "country": "USA"}, "ACC_B": {"host": "avian"}},
        )
        assert get_tree_annotations(updated)["ACC_A"] == {
            "name": "Preferred A", "host": "human", "country": "USA",
        }
        assert get_tree_annotations(updated)["ACC_B"]["host"] == "avian"

    def test_rejects_invalid_conflict_policy(self) -> None:
        """Reject unsupported annotation conflict policies."""
        with pytest.raises(ValueError, match="Unsupported annotation conflict"):
            annotate_tree(make_tree(), make_metadata(), conflicts="merge")  # pyright: ignore[reportArgumentType]


class TestNonMutation:
    """Verify tree and metadata ownership boundaries."""

    def test_default_returns_independent_tree(self) -> None:
        """Keep the original tree unannotated and preserve topology."""
        original = make_tree()
        snapshot = deepcopy(original)
        annotated = annotate_tree(original, make_metadata())
        assert annotated is not original
        assert annotated.root is not original.root # pyright: ignore[reportUnknownMemberType]
        assert get_tree_annotations(original) == {"ACC_A": {}, "ACC_B": {}}
        assert [tip.name for tip in annotated.get_terminals()] == [tip.name for tip in snapshot.get_terminals()] # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]

    def test_inplace_updates_original(self) -> None:
        """Allow explicit modification of the original tree."""
        original = make_tree()
        assert annotate_tree(original, make_metadata(), inplace=True) is original
        assert get_tree_annotations(original)["ACC_A"]["host"] == "human"

    def test_failed_inplace_update_is_atomic(self) -> None:
        """Reject a late conflict without partially updating earlier leaves."""
        tree = annotate_tree(make_tree(), make_metadata())
        before = get_tree_annotations(tree)
        with pytest.raises(ValueError, match="Annotation conflict"):
            annotate_tree(
                tree,
                {"ACC_A": {"country": "USA"}, "ACC_B": {"name": "Changed B"}},
                inplace=True, conflicts="error",
            )
        assert get_tree_annotations(tree) == before

    def test_get_annotations_returns_copies(self) -> None:
        """Prevent callers from mutating clade metadata through snapshots."""
        tree = annotate_tree(make_tree(), make_metadata())
        snapshot = get_tree_annotations(tree)
        snapshot["ACC_A"]["host"] = "modified"
        assert get_tree_annotations(tree)["ACC_A"]["host"] == "human"

    def test_does_not_mutate_input_metadata(self) -> None:
        """Preserve the caller's authoritative metadata mapping."""
        metadata = make_metadata()
        before = deepcopy(metadata)
        annotate_tree(make_tree(), metadata)
        assert metadata == before

