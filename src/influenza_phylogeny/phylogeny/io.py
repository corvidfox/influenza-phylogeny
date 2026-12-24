"""
/phylogeny/io.py

Read and write canonical Biopython phylogenetic trees in Newick format.

Tree validation is applied at both I/O boundaries. ETE4 is not required.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). 

Additionally, for this module, methods such as `Phylo.read` are dynamically
imported from Bio.Phylo without an explicit __all__ export list, causing
additional Pylance flags.

Targeted `# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from collections.abc import Collection
from pathlib import Path
from os import PathLike

from Bio import Phylo
from Bio.Phylo.BaseTree import Tree

from influenza_phylogeny.phylogeny.validation import validate_tree

TreePath = str | PathLike[str]


def read_tree(
    path: TreePath,
    expected_ids: Collection[str] | None = None,
) -> Tree:
    """Read and validate a single Newick tree from a file.

    Parameters
    ----------
    path : str | PathLike[str]
        Path to an existing Newick file containing exactly one tree.
    expected_ids : Collection[str] | None, default None
        Optional expected terminal identifiers, matched without regard to order.

    Returns
    -------
    Tree
        Validated canonical Biopython tree.

    Raises
    ------
    FileNotFoundError
        If the input path does not exist.
    ValueError
        If the file does not contain exactly one valid tree, or the tree
        fails structural or identifier validation.

    Notes
    -----
    Newick does not preserve all Biopython-specific metadata. This function
    does not infer rooting or reconstruct annotations lost in serialization.
    """
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"Newick tree file not found: {source}")

    # Phylo.read enforces the single-tree contract (unlike Phylo.parse).
    tree: Tree = Phylo.read(str(source), "newick") # pyright: ignore[reportUnknownMemberType, reportPrivateImportUsage]
    return validate_tree(tree, expected_ids=expected_ids)


def write_tree(
    tree: Tree,
    path: TreePath,
    *,
    overwrite: bool = False,
) -> Path:
    """Validate and write one Biopython tree to a Newick file.

    Parameters
    ----------
    tree : Tree
        Canonical Biopython tree to serialize.
    path : str | PathLike[str]
        Destination path. Parent directory must already exist.
    overwrite : bool, default False
        Permit replacement of an existing file when True.

    Returns
    -------
    Path
        Destination path used for writing.

    Raises
    ------
    ValueError
        If the tree fails validation.
    FileExistsError
        If the destination exists and overwrite is False.

    Notes
    -----
    Writing does not modify the supplied tree. Newick may not retain all
    tree metadata; use another format if metadata preservation is required.
    """
    validate_tree(tree)
    destination = Path(path)

    # Exclusive creation prevents accidental replacement, including races
    # between checking and opening the destination.
    mode = "w" if overwrite else "x"
    with destination.open(mode, encoding="utf-8") as handle:
        Phylo.write([tree], handle, "newick") # pyright: ignore[reportUnknownMemberType, reportPrivateImportUsage]

    return destination

