"""
/phylogeny/construction.py

Distance-based phylogenetic tree construction using Biopython.

Constructs neighbor-joining (NJ) or UPGMA trees from an existing
multiple sequence alignment without requiring file I/O or ETE4.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from collections.abc import Iterator
from typing import Literal, cast

from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceMatrix, DistanceTreeConstructor
from Bio.SeqRecord import SeqRecord
from influenza_phylogeny.phylogeny.distance import (
    DistanceModel, GapPolicy, SequenceType, calculate_distances,
)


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


def _matrix_names(matrix: DistanceMatrix) -> list[str]:
    """Return taxon identifiers from a Biopython distance matrix."""
    return cast(list[str], matrix.names)  # pyright: ignore[reportUnknownMemberType]


def _matrix_value(
    matrix: DistanceMatrix,
    i: int,
    j: int,
) -> float:
    """Return a scalar distance from a Biopython distance matrix."""
    return cast(float, matrix[i, j])  # pyright: ignore[reportUnknownMemberType]


def _validate_distance_matrix(matrix: DistanceMatrix) -> None:
    """Check that a supplied distance matrix is usable for tree inference."""
    from math import isfinite

    names = _matrix_names(matrix)

    if len(names) < 2:
        raise ValueError("Tree construction requires at least two taxa.")

    if any(
        not name
        or not name.strip()
        or any(c.isspace() for c in name)
        for name in names
    ):
        raise ValueError("Distance matrix contains invalid taxon identifiers.")

    if len(set(names)) != len(names):
        raise ValueError("Distance matrix contains duplicate taxon identifiers.")

    for i in range(len(names)):
        if _matrix_value(matrix, i, i) != 0:
            raise ValueError("Distance matrix diagonal must be zero.")

        for j in range(i):
            value = _matrix_value(matrix, i, j)

            if not isfinite(value) or value < 0:
                raise ValueError(
                    "Distance matrix contains nonfinite or negative distances."
                )


def construct_tree(
    alignment: MultipleSeqAlignment | DistanceMatrix,
    method: TreeMethod = "nj",
    *,
    distance_model: DistanceModel | None = None,
    sequence_type: SequenceType = "nucleotide",
    gap_policy: GapPolicy = "pairwise",
) -> Tree:
    """Infer a Biopython NJ or UPGMA tree from an alignment or distance matrix.

    Parameters
    ----------
    alignment : MultipleSeqAlignment | DistanceMatrix
        Existing aligned sequences or a precomputed Biopython distance matrix.
    method : {"nj", "upgma"}, default "nj"
        Tree inference algorithm.
    distance_model : DistanceModel | None, default None
        When an alignment is supplied, None retains the original Biopython
        identity-distance behavior for backward compatibility. Otherwise,
        use ``calculate_distances`` with the selected model.
    sequence_type : {"nucleotide", "protein"}, default "nucleotide"
        Passed to ``calculate_distances`` for an explicit distance model.
    gap_policy : {"pairwise", "complete", "error"}, default "pairwise"
        Passed to ``calculate_distances`` for an explicit distance model.

    Returns
    -------
    Tree
        Biopython tree with the original accession identifiers as leaves.

    Notes
    -----
    For precomputed matrices, distance_model must be None and gap_policy and
    sequence_type must remain at their defaults; distances are not recomputed.
    Biopython's original identity calculation may differ from the package's
    explicit identity p-distance in how missing sites are handled.
    No rooting, support estimation, or model selection is performed.
    """
    if method not in ("nj", "upgma"):
        raise ValueError(f"Unsupported tree-construction method: {method!r}.")

    if isinstance(alignment, DistanceMatrix):
        if distance_model is not None or sequence_type != "nucleotide" or gap_policy != "pairwise":
            raise ValueError("Distance options cannot be applied to a precomputed matrix.")
        distance_matrix = alignment
    elif isinstance(alignment, MultipleSeqAlignment): # pyright: ignore[reportUnnecessaryIsInstance]
        _validate_tree_alignment(alignment)
        if distance_model is None:
            calculator = DistanceCalculator("identity")
            distance_matrix = calculator.get_distance(alignment)  # pyright: ignore[reportUnknownMemberType]
        else:
            distance_matrix = calculate_distances(
                alignment, model=distance_model,
                sequence_type=sequence_type, gap_policy=gap_policy,
            )
    else:
        raise TypeError("Input must be a Biopython MultipleSeqAlignment or DistanceMatrix.")

    _validate_distance_matrix(distance_matrix)
    constructor = DistanceTreeConstructor()
    if method == "nj":
        return constructor.nj(distance_matrix)  # pyright: ignore[reportUnknownMemberType]
    return constructor.upgma(distance_matrix)  # pyright: ignore[reportUnknownMemberType]

