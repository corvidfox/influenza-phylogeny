"""
/phylogeny/

Phylogenetic tree construction, validation, and annotation utilities.

Provides tools for distance calculation, phylogenetic tree construction,
accession metadata handling, NCBI Entrez retrieval, and related file handling.
"""

# Distance Calculation
from .distance import (
    calculate_distances,
)

# Tree Construction
from .construction import (
    construct_tree,
)

# Annotation utilities
from .annotation import (
    annotate_tree,
    get_tree_annotations,
)

# File handling utilities
from .io import (
    read_tree,
    write_tree,
    )

# Tree validation utilities
from .validation import (
    validate_tree,
    )

__all__ = [
    # Distance Calculation
    "calculate_distances",

    # Tree Construction
    "construct_tree",

    # Annotation utilities
    "annotate_tree",
    "get_tree_annotations",

    # File handling utilities
    "read_tree",
    "write_tree",

    # Tree validation utilities
    "validate_tree",
]