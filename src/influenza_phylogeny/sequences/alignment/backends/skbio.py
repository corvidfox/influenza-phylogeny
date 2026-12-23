"""
/sequences/alignment/backend/scikit-bio.py

scikit-bio backend for nucleotide and protein multiple sequence alignment.

Accepts DNA-style or RNA-style nucleotide records, but never mixes T and U.
Returns a standardized Biopython MultipleSeqAlignment without file I/O.
"""

from collections.abc import Sequence
from typing import Literal

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def align(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> MultipleSeqAlignment:
    """Align sequences with scikit-bio's nucleotide or protein presets.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        At least two unaligned records with nonempty, unique identifiers.
    sequence_type : {"nucleotide", "protein"}
        Select nucleotide or protein scoring. Nucleotide inputs may use T or U,
        but must not mix them within the same alignment.

    Returns
    -------
    MultipleSeqAlignment
        Aligned records with original identifiers and standardized '-' gaps.

    Raises
    ------
    ValueError
        If input is invalid or DNA and RNA alphabets are mixed.
    ImportError
        If scikit-bio is not installed.

    Notes
    -----
    Uses scikit-bio's default progressive alignment scoring presets.
    No nucleotide conversion is performed. Metadata restoration and final
    biological-integrity validation belong to the public alignment wrapper.
    """
    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(f"Unsupported sequence type: {sequence_type!r}.")
    if len(sequences) < 2:
        raise ValueError("scikit-bio alignment requires at least two sequences.")

    identifiers: list[str] = []
    residues: list[str] = []
    seen: set[str] = set()

    for record in sequences:
        identifier = record.id
        sequence_data = record.seq
        if identifier is None or not identifier.strip():
            raise ValueError("Cannot align a sequence with a missing or empty identifier.")
        if any(character.isspace() for character in identifier):
            raise ValueError(f"Sequence identifier contains whitespace: {identifier!r}.")
        if identifier in seen:
            raise ValueError(f"Duplicate sequence identifier: {identifier!r}.")
        if sequence_data is None or len(sequence_data) == 0:
            raise ValueError(f"Sequence {identifier!r} is empty or missing.")
        text = str(sequence_data)
        if "-" in text or "." in text:
            raise ValueError(f"Sequence {identifier!r} contains alignment gaps.")
        seen.add(identifier)
        identifiers.append(identifier)
        residues.append(text)

    from skbio.alignment import multi_align_nucl, multi_align_prot
    from skbio.sequence import DNA, RNA, Protein

    if sequence_type == "nucleotide":
        has_t = any("T" in text.upper() for text in residues)
        has_u = any("U" in text.upper() for text in residues)
        if has_t and has_u:
            raise ValueError("Cannot mix DNA (T) and RNA (U) within one alignment.")
        if has_u:
            native = [RNA(text) for text in residues]
        else:
            # An alphabet with neither T nor U is ambiguous; DNA is the
            # representation default, without modifying input residues.
            native = [DNA(text) for text in residues]
        path = multi_align_nucl(native).path
    else:
        native = [Protein(text) for text in residues]
        path = multi_align_prot(native).path

    aligned = path.to_aligned(native)
    records: list[SeqRecord] = []
    for identifier, sequence in zip(identifiers, aligned, strict=True):
        text = str(sequence).replace(".", "-")
        records.append(SeqRecord(Seq(text), id=identifier, description=""))

    return MultipleSeqAlignment(records)
