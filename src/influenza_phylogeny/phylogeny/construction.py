"""
/phylogeny/construction.py

Phase 1:
Initial tree construction
"""
# Neighbor joining (NJ) and UPGMA methods -- NJ default
# We should also expose the distance model explicitly rather than silently treating identity distance as universally appropriate.
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor,
)

def construct_tree(
    alignment: MultipleSeqAlignment,
    method: Literal["nj", "upgma"] = "nj",
) -> Tree:
    # Accept output from align_sequences()
    raise NotImplementedError