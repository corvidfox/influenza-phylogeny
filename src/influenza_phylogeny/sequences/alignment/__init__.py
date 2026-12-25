"""
/sequences/alignment

Multiple sequence alignment interfaces and implementations.
"""

from .core import align_sequences
from .validation import validate_alignment
from .diagnostics import (
    AlignmentDiagnostics,
    PairwiseDiagnostics,
    SequenceDiagnostics,
    summarize_alignment,
)

__all__ = [
    # Core function
    "align_sequences",

    # Validation tool
    "validate_alignment",

    # Diagnostic tools
    "AlignmentDiagnostics", 
    "PairwiseDiagnostics", 
    "SequenceDiagnostics", 
    "summarize_alignment", 
    ]