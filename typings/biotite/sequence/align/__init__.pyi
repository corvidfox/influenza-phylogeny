"""
Minimal type declarations for the Biotite API. used by the alignment adapter.

Covers the interfaces used by influenza_phylogeny.

Minimal typing for Biotite's progressive alignment API.
"""

from collections.abc import Sequence

from numpy import ndarray

from biotite.sequence import NucleotideSequence, ProteinSequence


class Alignment:
    @property
    def trace(self) -> ndarray: ...


def align_multiple(
    sequences: Sequence[NucleotideSequence] | Sequence[ProteinSequence],
    matrix: tuple[int, int] = (1, -1),
    gap_penalty: int | tuple[int, int] = -1,
    terminal_penalty: bool = True,
) -> tuple[Alignment, ndarray, object, ndarray]: ...