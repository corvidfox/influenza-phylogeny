# sequences/accessions.py
# RESPONSIBILITIES: Entrez retrieval, sequence validation
# Should NOT handle: Tree construction, plotting; FASTA and Alignment separate

# DEPENDENCIES
from pathlib import Path
from typing import Literal, cast
from collections.abc import Collection, Sequence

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
    accessions: object,
) -> list[str]:
    """
    Validate and normalize a collection of NCBI accession identifiers.

    Parameters
    ----------
    accessions : Sequence[str]
        Ordered collection of accession identifiers.

    Returns
    -------
    list[str]
        Validated accession identifiers with surrounding whitespace removed,
        preserving the original order.

    Raises
    ------
    TypeError
        If the input is not a sequence of strings.
    ValueError
        If the input is empty, contains blank or malformed identifiers,
        or contains duplicate accessions.

    Notes
    -----
    This function performs structural validation only. It does not query
    NCBI to verify that accession identifiers exist.
    """

    # Reject strings as the outer container.
    if isinstance(accessions, (str, bytes)) or not isinstance(
        accessions, Sequence
    ):
        raise TypeError(
            "accessions must be an ordered sequence of strings, "
            "such as a list or tuple."
        )

    if not accessions:
        raise ValueError("At least one accession identifier is required.")

    accession_values = cast(Sequence[object], accessions)
    validated: list[str] = []
    seen: set[str] = set()

    for index, accession in enumerate(accession_values):

        if not isinstance(accession, str):
            raise TypeError(
                f"Accession at index {index} must be a string; "
                f"received {type(accession).__name__}."
            )

        cleaned = accession.strip()

        if not cleaned:
            raise ValueError(
                f"Accession at index {index} is empty or contains "
                "only whitespace."
            )

        if any(char.isspace() for char in cleaned):
            raise ValueError(
                f"Accession '{cleaned}' contains embedded whitespace."
            )

        # Deliberate choice: rejection, not silent deduplication
        # Duplicate accessions might indicate errors in original strain metadata
        if cleaned in seen:
            raise ValueError(
                f"Duplicate accession identifier: '{cleaned}'."
            )

        validated.append(cleaned)
        seen.add(cleaned)

    return validated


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
