"""
/phylogeny/validation.py

Validation of canonical Biopython phylogenetic trees.

Checks tree structure and terminal identifiers without changing the tree.
"""

# Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
# with incomplete/partially unknown upstream type annotations (producing
# "partially unknown" errors under Pylance strict mode). Targeted
# `# pyright: ignore[...]` suppressions are used below to keep strict
# checking intact for the rest of this module.

from collections.abc import Collection
from math import isfinite

from Bio.Phylo.BaseTree import Tree


def validate_tree(
    tree: Tree,
    expected_ids: Collection[str] | None = None,
) -> Tree:
    """Validate a Biopython tree and optionally its expected leaf identifiers.

    Parameters
    ----------
    tree : Tree
        Canonical Biopython phylogenetic tree.
    expected_ids : Collection[str] | None, default None
        Optional identifiers expected to occur exactly once among the leaves.
        An empty collection is invalid.

    Returns
    -------
    Tree
        The original tree object, unchanged.

    Raises
    ------
    TypeError
        If the input is not a Biopython Tree.
    ValueError
        If the tree is malformed, contains fewer than two leaves, has
        invalid leaf identifiers or nonfinite branch lengths, or its leaves
        differ from the expected identifiers.

    Notes
    -----
    Internal nodes need not be named. Zero and negative branch lengths are
    allowed because distance-based reconstruction can produce them.
    This is structural validation, not a test of evolutionary plausibility.
    """
    if not isinstance(tree, Tree):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("tree must be a Biopython Tree.")

    if tree.root is None: # pyright: ignore[reportUnknownMemberType]
        raise ValueError("Tree has no root clade.")

    # Track object identities to reject shared clades and cycles before
    # traversing with Biopython's recursive tree utilities.
    seen: set[int] = set()
    pending = [tree.root] # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
    terminals: list[str] = []

    while pending:
        clade = pending.pop() # pyright: ignore[reportUnknownVariableType]
        identity = id(clade) # pyright: ignore[reportUnknownArgumentType]
        if identity in seen:
            raise ValueError("Tree contains a cycle or a shared clade.")
        seen.add(identity)

        length = clade.branch_length # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        if length is not None and not isfinite(length): # pyright: ignore[reportUnknownArgumentType]
            raise ValueError("Tree contains a nonfinite branch length.")

        if not clade.clades: # pyright: ignore[reportUnknownMemberType]
            identifier = clade.name # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            if identifier is None or not identifier.strip(): # pyright: ignore[reportUnknownMemberType]
                raise ValueError("Tree contains a leaf with a missing or empty identifier.")
            if any(character.isspace() for character in identifier): # pyright: ignore[reportUnknownVariableType, reportUnknownArgumentType, reportUnknownMemberType]
                raise ValueError(f"Tree leaf identifier contains whitespace: {identifier!r}.")
            terminals.append(identifier) # pyright: ignore[reportUnknownArgumentType]
        else:
            pending.extend(clade.clades) # pyright: ignore[reportUnknownMemberType]

    if len(terminals) < 2:
        raise ValueError("Tree must contain at least two leaves.")
    if len(set(terminals)) != len(terminals):
        raise ValueError("Tree contains duplicate leaf identifiers.")

    if expected_ids is not None:
        expected = list(expected_ids)
        if not expected:
            raise ValueError("Expected leaf identifier collection is empty.")
        if any(not isinstance(identifier, str) or not identifier.strip() for identifier in expected): # pyright: ignore[reportUnnecessaryIsInstance]
            raise ValueError("Expected leaf identifiers must be nonempty strings.")
        if len(set(expected)) != len(expected):
            raise ValueError("Expected leaf identifiers contain duplicates.")
        if set(terminals) != set(expected):
            missing = sorted(set(expected) - set(terminals))
            unexpected = sorted(set(terminals) - set(expected))
            raise ValueError(
                f"Tree leaf identifiers do not match expected identifiers; "
                f"missing={missing}, unexpected={unexpected}."
            )

    return tree

