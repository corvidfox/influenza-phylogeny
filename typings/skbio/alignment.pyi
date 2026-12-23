"""
Minimal scikit-bio progressive alignment type declarations.

Only the APIs consumed by influenza_phylogeny are represented.
"""

from collections.abc import Sequence
from typing import TypeAlias

from .sequence import DNA, RNA, Protein

BiologicalSequence: TypeAlias = DNA | RNA | Protein

class AlignPath:
    def to_aligned(
        self, sequences: Sequence[BiologicalSequence]
    ) -> list[BiologicalSequence]: ...

class MultiAlignResult:
    @property
    def path(self) -> AlignPath: ...


def multi_align_nucl(
    sequences: Sequence[DNA] | Sequence[RNA], /, **kwargs: object
) -> MultiAlignResult: ...


def multi_align_prot(
    sequences: Sequence[Protein], /, **kwargs: object
) -> MultiAlignResult: ...
