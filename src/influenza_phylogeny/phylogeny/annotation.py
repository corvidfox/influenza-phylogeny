"""
/phylogeny/annotation.py

Associate accession-keyed metadata with Biopython tree terminals.

The external metadata table remains authoritative. Annotations attached to
clades are in-memory conveniences and are not preserved by Newick export.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from collections.abc import Mapping
from copy import deepcopy
from typing import Literal, cast

from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.phylogeny.validation import validate_tree
from influenza_phylogeny.sequences.metadata import MetadataTable


MissingPolicy = Literal["error", "ignore"]
ConflictPolicy = Literal["preserve", "replace", "error"]

# Namespaced attribute to avoid replacing Biopython's built-in clade fields.
_ANNOTATION_ATTRIBUTE = "_influenza_phylogeny_metadata"


def _annotations(clade: Clade) -> dict[str, str | None]:
    """Read our namespaced metadata without changing the clade."""
    existing: object = getattr(clade, _ANNOTATION_ATTRIBUTE, None)
    if existing is None:
        return {}
    if not isinstance(existing, dict):
        raise ValueError("Clade metadata attribute has an unexpected type.")
    if any(not isinstance(key, str) or (value is not None and not isinstance(value, str))
           for key, value in existing.items()): # pyright: ignore[reportUnknownVariableType]
        raise ValueError("Clade metadata contains invalid keys or values.")
    return cast(dict[str, str | None], existing).copy()


def annotate_tree(
    tree: Tree,
    metadata: Mapping[str, Mapping[str, str | None]],
    *,
    inplace: bool = False,
    missing: MissingPolicy = "error",
    conflicts: ConflictPolicy = "preserve",
) -> Tree:
    """Attach metadata to terminal clades, keyed by stable leaf identifiers.

    Parameters
    ----------
    tree : Tree
        Canonical Biopython tree with unique, nonblank terminal names.
    metadata : Mapping[str, Mapping[str, str | None]]
        Accession-keyed metadata, typically ``MetadataResult.records``.
    inplace : bool, default False
        If False, annotate a deep copy rather than the caller's tree.
    missing : {"error", "ignore"}, default "error"
        How to handle missing metadata for tree leaves or metadata keys that
        do not correspond to any tree leaf.
    conflicts : {"preserve", "replace", "error"}, default "preserve"
        How to resolve different existing versus incoming nonblank values.
        Missing existing values are filled, and missing incoming values do
        not erase existing values.

    Returns
    -------
    Tree
        Annotated Biopython tree, with original terminal names unchanged.

    Notes
    -----
    Attached metadata is stored in a namespaced in-memory clade attribute.
    Newick serialization will not preserve it. Save the authoritative
    metadata separately with ``write_metadata_csv``.
    """
    validate_tree(tree)
    if missing not in ("error", "ignore"):
        raise ValueError(f"Unsupported missing metadata policy: {missing!r}.")
    if conflicts not in ("preserve", "replace", "error"):
        raise ValueError(f"Unsupported annotation conflict policy: {conflicts!r}.")

    tips = tree.get_terminals() # pyright: ignore[reportUnknownVariableType]
    names = {tip.name for tip in tips} # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
    supplied = set(metadata)
    if missing == "error" and names != supplied:
        raise ValueError(
            "Tree and metadata identifiers differ: "
            f"missing={sorted(names - supplied)}, " # pyright: ignore[reportUnknownArgumentType]
            f"unexpected={sorted(supplied - names)}."
        )

    # Prepare every update before mutating anything, including inplace mode.
    prepared: dict[str, dict[str, str | None]] = {}
    for tip in tips: # pyright: ignore[reportUnknownVariableType]
        identifier = tip.name # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        if identifier is None or identifier not in metadata:
            continue
        existing = _annotations(tip) # pyright: ignore[reportUnknownArgumentType]
        updated = existing.copy()
        for field, incoming in metadata[identifier].items():
            if not isinstance(field, str) or not field.strip(): # pyright: ignore[reportUnnecessaryIsInstance]
                raise ValueError(f"Invalid metadata field for {identifier!r}: {field!r}.")
            if incoming is not None and not isinstance(incoming, str): # pyright: ignore[reportUnnecessaryIsInstance]
                raise TypeError(f"Metadata value for {identifier!r}/{field!r} must be str or None.")
            if incoming is None or not incoming.strip():
                continue
            previous = updated.get(field)
            if previous is not None and previous.strip() and previous != incoming:
                if conflicts == "error":
                    raise ValueError(f"Annotation conflict for {identifier!r}/{field!r}.")
                if conflicts == "preserve":
                    continue
            updated[field] = incoming
        prepared[identifier] = updated

    output = tree if inplace else deepcopy(tree)
    for tip in output.get_terminals(): # pyright: ignore[reportUnknownVariableType]
        if tip.name in prepared: # pyright: ignore[reportUnknownMemberType]
            setattr(tip, _ANNOTATION_ATTRIBUTE, prepared[cast(str, tip.name)]) # pyright: ignore[reportUnknownMemberType, reportUnknownArgumentType]
    return output


def get_tree_annotations(tree: Tree) -> MetadataTable:
    """Return independent copies of annotations keyed by terminal identifier.

    Unannotated terminals are included with empty dictionaries. This is a
    snapshot of in-memory annotations, not a replacement for the original
    accession-keyed metadata table.
    """
    validate_tree(tree)
    result: MetadataTable = {}
    for tip in tree.get_terminals(): # pyright: ignore[reportUnknownVariableType]
        if tip.name is not None: # pyright: ignore[reportUnknownMemberType]
            result[tip.name] = _annotations(tip) # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    return result

