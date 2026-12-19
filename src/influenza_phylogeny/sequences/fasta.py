# sequences/fasta.py
# RESPONSIBILITIES: FASTA preparation
# Should NOT handle: Tree construction, plotting; Accessions and Alignment 
# separate

# DEPENDENCIES
from pathlib import Path
from typing import Literal, cast
from collections.abc import Collection, Sequence

from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

def read_fasta(
    path: str | Path,
) -> list[SeqRecord]:
    # Load previously downloaded sequences
    # Input: FASTA file path
    # Output: list[SeqRecord]
    
    # Allow use of previously retrieved data without contacting NCBI -- also
    # would allow users to supply their own sequences vs relying on Entrez

    # VERIFY FILE EXISTS
    # PARSE FASTA RECORDS WITH BIOPYTHON
    # RETURN SEQUENCE OBJECTS
    # RAISE INFORMATIVE ERRORS IF PARSING FAILS

    # Placeholder
    raise NotImplementedError

def write_fasta(
    sequences: Sequence[SeqRecord],
    path: str | Path,
) -> Path:
    # Save sequences in FASTA format
    # Input: Sequence records, output path
    # Output: Path to written FASTA file

    # Make directory creation an explicit policy rather than creating something
    # abritrary

    # WRITE RECORDS IN FASTA FORMAT
    # PRESERVE SEQUENCE IDENTIFIERS
    # CREATE OUTPUT FILE
    # RETURN THE PATH OF THE OUTPUT FILE

    # Placeholder
    raise NotImplementedError

def validate_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> list[SeqRecord]:
    # Check sequence suitability against assumptions
    # Input: list[SeqRecord]
    # Output: Validated list[SeqRecord]

    # Differentiate between invalid and ambiguous sequence characters
    # Invalid == rejected, standard ambiguity codes allowed

    # CHECK THAT SEQUENCES ARE NONEMPTY
    # DETECT DUPLICATE RECORD IDENTIFIERS
    # VALIDATE ALLOWABLE SEQUENCE CHARACTERS
    # IDENTIFY UNEXPECTED OR AMBIGUOUS RESIDUES

    # Placeholder
    raise NotImplementedError
