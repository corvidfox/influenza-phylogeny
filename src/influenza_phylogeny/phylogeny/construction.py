"""
/phylogeny/construction.py

Distance-based phylogenetic tree construction using Biopython.

Constructs neighbor-joining (NJ) or UPGMA trees from an existing
multiple sequence alignment without requiring file I/O or ETE4.
"""

from collections.abc import Iterator
from typing import Literal, cast

from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor,
    )
from Bio.SeqRecord import SeqRecord


TreeMethod = Literal["nj", "upgma"]


def _validate_tree_alignment(alignment: MultipleSeqAlignment) -> None:
    """Check the minimum structural requirements for tree construction."""

    if not isinstance(alignment, MultipleSeqAlignment):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("alignment must be a Biopython MultipleSeqAlignment.")

    records = list(cast(Iterator[SeqRecord], iter(alignment)))

    if len(records) < 2:
        raise ValueError("Tree construction requires at least two aligned sequences.")

    identifiers: set[str] = set()
    lengths: set[int] = set()

    for record in records:
        identifier = record.id
        residues = record.seq

        if identifier is None or not identifier.strip():
            raise ValueError("Alignment contains a missing or empty identifier.")
        if any(character.isspace() for character in identifier):
            raise ValueError(f"Alignment identifier contains whitespace: {identifier!r}.")
        if identifier in identifiers:
            raise ValueError(f"Duplicate alignment identifier: {identifier!r}.")
        identifiers.add(identifier)

        if residues is None:
            raise ValueError(f"Aligned record {identifier!r} has no sequence.")
        lengths.add(len(residues))
        if not str(residues).replace("-", ""):
            raise ValueError(f"Aligned record {identifier!r} contains only gaps or is empty.")

    if len(lengths) != 1:
        raise ValueError("Aligned sequences have inconsistent lengths.")
    if next(iter(lengths)) == 0:
        raise ValueError("Alignment contains zero-length sequences.")


def construct_tree(
    alignment: MultipleSeqAlignment,
    method: TreeMethod = "nj",
) -> Tree:
    """Construct a distance-based phylogenetic tree from an alignment.

    Parameters
    ----------
    alignment : MultipleSeqAlignment
        Aligned biological sequences with unique identifiers. May originate
        from this package or an external alignment tool.
    method : {"nj", "upgma"}, default "nj"
        Tree-construction algorithm: neighbor joining or UPGMA.

    Returns
    -------
    Tree
        Biopython tree containing the input sequence identifiers as leaves.

    Raises
    ------
    TypeError
        If alignment is not a Biopython MultipleSeqAlignment.
    ValueError
        If method is unsupported or alignment structure is invalid.

    Notes
    -----
    Uses Biopython's identity distance calculator (uncorrected sequence
    dissimilarity). This is not a substitution-model-corrected evolutionary
    distance and may underestimate divergence. UPGMA assumes an ultrametric
    distance structure; NJ does not require that assumption.

    This function does not perform alignment, rooting, bootstrapping,
    taxonomy annotation, serialization, or visualization.
    """

    if method not in ("nj", "upgma"):
        raise ValueError(f"Unsupported tree-construction method: {method!r}.")

    _validate_tree_alignment(alignment)

    """
    Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
    with incomplete/partially unknown upstream type annotations (producing
    "partially unknown" errors under Pylance strict mode). Targeted
    `# pyright: ignore[...]` suppressions are used below to keep strict
    checking intact for the rest of this module.
    """

    calculator = DistanceCalculator("identity")
    distance_matrix = calculator.get_distance(alignment) # pyright: ignore[reportUnknownMemberType]
    constructor = DistanceTreeConstructor()

    if method == "nj":
        return constructor.nj(distance_matrix) # pyright: ignore[reportUnknownMemberType]

    return constructor.upgma(distance_matrix) # pyright: ignore[reportUnknownMemberType]

