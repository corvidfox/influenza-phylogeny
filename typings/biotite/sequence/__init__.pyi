"""
Minimal type declarations for the Biotite API. used by the alignment adapter.

Covers the interfaces used by influenza_phylogeny.

Sequence types used by the Biotite alignment backend.
"""


class NucleotideSequence:
    def __init__(self, sequence: str) -> None: ...


class ProteinSequence:
    def __init__(self, sequence: str) -> None: ...
