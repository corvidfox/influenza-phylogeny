"""
/sequences/alignment

Multiple sequence alignment interfaces and implementations.
"""

from .core import align_sequences
from .validation import validate_alignment

__all__ = ["align_sequences", "validate_alignment"]