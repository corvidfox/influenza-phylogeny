# sequences.py
# RESPONSIBILITIES: Entrez retrieval, sequence validation, FASTA preparation, MUSCLE alignment
# Should NOT handle: Tree construction, plotting

# DEPENDENCIES
from pathlib import Path
from typing import Collection, Literal, Sequence
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

def read_accession_csv(
    path: str | Path,
    sequence_type: Literal["nucleotide", "protein"],
) -> tuple[list[str], dict[str, dict[str, str]]]:
    # Read CSV files with information (original project implementation)
    # Input: filepath to CSV with strain information, requested sequence type
    # Output: Ordered list of accessions, metadata dictionary keyed by accession
    
    # Content of original CSV files:
    # NCBI taxonomy identifiers
    # Nucleotide accessions
    # Protein accessions
    # Vaccine-component status

    # Placeholder
    raise NotImplementedError


def validate_accessions(
    accessions: Sequence[str],
) -> list[str]:
    # Validate accession input structure
    # Input: sequence of accession strings
    # Output: cleaned accession list
    # Don't attempt to determine if an accession actually exists in GenBank at this step -- assume NCBI met that responsibility.
    
    # REJECT EMPTY OUTPUTS
    # STRIP SURROUNDING WHITESPACE
    # DETECT DUPLICATE ACCESSIONS
    # REJECT MALFORMED INPUT TYPES
    # PRESERVE ORIGINAL ORDERING

    # Placeholder
    raise NotImplementedError

def fetch_sequences(
        accessions: Sequence[str],
        email: str,
        sequence_type: Literal["nucleotide", "protein"] = "nucleotide",
#        database: str = "nuccore", # user-friendliness, don't rely on NCBI DB names
    ) -> list[SeqRecord]:
    # Retrieve NCBI records via ENTREZ API
    # Input: accessions, in ENTREZ configuration (?) -- or do this separately?
    # Output: list[SeqRecord]

    # Works with both nucleotide and protein sequences
    # consider an optional batching parameter later
    
    # QUERY NCBI ENTREZ
    # RETRIEVE REQUESTED SEQUENCES
    # PARSE RETURNED RECORDS
    # DETECT MISSING OR UNSUCCESSFUL RETRIEVALS
    # PRESERVE ACCESSION-TO-RECORD RELATIONSHIPS

    # Placeholder
    raise NotImplementedError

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

def align_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
    backend: Literal["pymuscle5", "muscle_cli"] = "pymuscle5", # stretch goal -- allow either, but building for pymuscle5 at first
    muscle_executable: str | Path = "muscle",
) -> MultipleSeqAlignment:
    # Perform multiple sequence alignment
    # Input: Sequence records, MUSCLE configuration
    # Output: MultipleSeqAlignment

    # Wrapper, not a re-implementation!

    # PREPARE MUSCLE-COMPATIBLE INPUT
    # EXECUTE THE ALIGNMENT
    # DETECT EXECUTION FAILURES
    # PARSE THE RESULTING ALIGNMENT
    # VERIFY THAT THE EXPECTED SEQUENCES ARE REPRESENTED
    # RETURN ALIGNMENT

    # Placeholder
    raise NotImplementedError

def validate_alignment(
    alignment: MultipleSeqAlignment,
    expected_ids: Collection[str],
) -> MultipleSeqAlignment:
    # Verify output from MUSCLE is suitable for downstream analyses
    # Input: MultipleSeqAlignment, list of expected IDs
    # Output: Validated MultipleSeqAlignment

    # ALL ALIGNED SEQUENCES ARE OF EQUAL LENGTH
    # EXPECTED SEQUENCE IDENTIFIERS ARE PRESENT
    # NO UNEXPECTED RECORDS INTRODUCED
    # NO RECORDS LOST
    # ALIGNMENT IS NONEMPTY

    # Placeholder
    raise NotImplementedError


def _align_pymuscle5(
    sequences: Sequence[SeqRecord],
) -> MultipleSeqAlignment:
    """Run alignment using the pymuscle5 Python bindings."""
    raise NotImplementedError

# STRETCH GOAL FUNCTION~~~
def _align_muscle_cli(
    sequences: Sequence[SeqRecord],
    executable: str | Path,
) -> MultipleSeqAlignment:
    """Run alignment using an external MUSCLE executable."""
    raise NotImplementedError