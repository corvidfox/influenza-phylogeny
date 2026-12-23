"""
/sequences/alignment/backend/biotite.py

Biotite backend for DNA, RNA, and protein multiple sequence alignment.

Uses Biotite's progressive alignment algorithm in memory and returns a
standardized Biopython MultipleSeqAlignment. RNA is represented internally
with DNA symbols for alignment, but original U residues are restored exactly.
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
    """Align nucleotide or protein sequences with Biotite.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        At least two nonempty, unaligned sequences with unique identifiers.
    sequence_type : {"nucleotide", "protein"}
        Biological sequence type. Nucleotide inputs may contain T or U,
        but the two alphabets cannot be mixed within an alignment.

    Returns
    -------
    MultipleSeqAlignment
        Aligned sequences in original input order with standardized '-' gaps.

    Raises
    ------
    ValueError
        If inputs are invalid or Biotite cannot construct an alignment.
    ImportError
        If Biotite is not installed.

    Notes
    -----
    Uses Biotite's progressive alignment with its default match/mismatch
    scores and gap penalty. RNA U is converted to T only for Biotite's
    internal nucleotide representation; output is reconstructed from the
    original residues, so the returned RNA alphabet is unchanged.

    Metadata restoration and biological integrity validation are handled
    by the public alignment wrapper.
    """
    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(f"Unsupported sequence type: {sequence_type!r}.")
    if len(sequences) < 2:
        raise ValueError("Biotite alignment requires at least two sequences.")

    identifiers: list[str] = []
    residues: list[str] = []
    seen: set[str] = set()

    for record in sequences:
        identifier = record.id
        sequence_data = record.seq

        if identifier is None or not identifier.strip():
            raise ValueError("Cannot align a sequence with a missing or empty identifier.")
        if any(char.isspace() for char in identifier):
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

    from biotite.sequence import NucleotideSequence, ProteinSequence
    from biotite.sequence.align import align_multiple

    if sequence_type == "nucleotide":
        has_t = any("T" in text.upper() for text in residues)
        has_u = any("U" in text.upper() for text in residues)
        if has_t and has_u:
            raise ValueError("Cannot mix DNA (T) and RNA (U) within one alignment.")

        # Biotite's nucleotide alphabet uses T. The trace is subsequently
        # applied to original input strings, preserving RNA U in the output.
        native = [NucleotideSequence(text.upper().replace("U", "T")) for text in residues]
    else:
        native = [ProteinSequence(text.upper()) for text in residues]

    biotite_alignment, _order, _tree, _distances = align_multiple(native)

    # Alignment.trace is shaped (alignment columns, input sequences).
    # A value of -1 denotes a gap; otherwise it is a zero-based position
    # in the corresponding original sequence.
    columns: list[list[str]] = [[] for _ in residues]
    for trace_row in biotite_alignment.trace:
        for index, position in enumerate(trace_row):
            position = int(position)
            columns[index].append("-" if position == -1 else residues[index][position])

    aligned_records = [
        SeqRecord(Seq("".join(columns[index])), id=identifier, description="")
        for index, identifier in enumerate(identifiers)
    ]
    return MultipleSeqAlignment(aligned_records)

