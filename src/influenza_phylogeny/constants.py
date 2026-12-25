"""
/constants.py

Constants, including canonical and IUPAC biological sequence alphabets, 
shared across the package.
"""
from typing import Final
from types import MappingProxyType

# Standard IUPAC nucleotide symbols, including ambiguity codes.
# T and U are both recognized but cannot coexist within a collection.
NUCLEOTIDE_ALPHABET: frozenset[str] = frozenset(
    "ACGTURYSWKMBDHVN"
)

# Standard amino acids, ambiguity codes, and special residues.
# B = D/N, Z = E/Q, J = I/L, X = unknown.
# U = selenocysteine, O = pyrrolysine.
PROTEIN_ALPHABET: frozenset[str] = frozenset(
    "ACDEFGHIKLMNPQRSTVWYBJZXUO"
)

# Nucleotide ambiguity symbols, excluding standard A/C/G/T/U.
NUCLEOTIDE_AMBIGUITY: frozenset[str] = frozenset(
    "RYSWKMBDHVN"
)

# Protein ambiguity symbols.
# U and O are specific amino acids, not ambiguity codes.
PROTEIN_AMBIGUITY: frozenset[str] = frozenset(
    "BJZX"
)

# Map biological sequence types to NCBI Entrez databases.
from types import MappingProxyType
from typing import Final

# Map biological sequence types to NCBI Entrez databases.
NCBI_DBS: Final[MappingProxyType[str, str]] = MappingProxyType(
    {
        "nucleotide": "nuccore",
        "protein": "protein",
    }
)
