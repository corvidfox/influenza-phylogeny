"""
Minimal type declarations for the pyMUSCLE5 API.

Covers the interfaces used by influenza_phylogeny.
"""

from collections.abc import Iterable, Iterator


class Sequence:
    def __init__(
        self,
        name: bytes,
        sequence: bytes,
    ) -> None: ...

    @property
    def name(self) -> bytes: ...

    @property
    def sequence(self) -> bytes: ...

    def __len__(self) -> int: ...

    def copy(self) -> Sequence: ...


class Alignment:
    @property
    def names(self) -> tuple[bytes, ...]: ...

    @property
    def sequences(self) -> _AlignmentSequences: ...

    def copy(self) -> Alignment: ...


class _AlignmentSequences:
    def __len__(self) -> int: ...

    def __getitem__(self, index: int) -> Sequence: ...

    def __iter__(self) -> Iterator[Sequence]: ...


class Aligner:
    def __init__(
        self,
        *,
        consistency_iterations: int | None = None,
        refine_iterations: int | None = None,
        threads: int = 0,
    ) -> None: ...

    def align(
        self,
        sequences: Iterable[Sequence],
    ) -> Alignment: ...