"""
/sequences/fasta.py

FASTA file I/O and biological sequence validation.

Provides utilities for reading, writing, and validating nucleotide
and protein sequences independently of their original data source.
"""

import os
import tempfile
from copy import deepcopy

from collections.abc import Sequence, Iterator
from pathlib import Path
from typing import Literal, cast

from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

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

def read_fasta(
    path: str | Path,
) -> list[SeqRecord]:
    """
    Read biological sequence records from a FASTA file.

    Parameters
    ----------
    path : str or Path
        Path to a FASTA file containing nucleotide or protein sequences.

    Returns
    -------
    list[SeqRecord]
        Parsed Biopython sequence records in their original file order.

    Raises
    ------
    FileNotFoundError
        If the specified file does not exist.
    ValueError
        If the path is not a regular file, the file is empty,
        contains no FASTA records, or contains malformed FASTA content.
    OSError
        If the file cannot be read.
    UnicodeError
        If the file cannot be decoded as UTF-8.

    Notes
    -----
    This function performs file-level validation and FASTA parsing only.

    It does not validate biological sequence alphabets, check for
    duplicate identifiers, or modify sequence contents.

    Biological validation should be performed separately using
    validate_sequences().
    """

    # --------------------------------------------------------
    # Validate file path
    # --------------------------------------------------------

    fasta_path = Path(path)

    if not fasta_path.exists():
        raise FileNotFoundError(
            f"FASTA file not found: {fasta_path}"
        )

    if not fasta_path.is_file():
        raise ValueError(
            f"FASTA path is not a regular file: {fasta_path}"
        )

    # --------------------------------------------------------
    # Verify recognizable FASTA structure
    # --------------------------------------------------------

    try:
        with fasta_path.open(
            mode="r",
            encoding="utf-8",
        ) as handle:

            # Check that the first nonempty line begins with ">".
            first_content_line = None

            for line in handle:
                if line.strip():
                    first_content_line = line.strip()
                    break

            if first_content_line is None:
                raise ValueError(
                    f"FASTA file is empty: {fasta_path}"
                )

            if not first_content_line.startswith(">"):
                raise ValueError(
                    f"Invalid FASTA format in {fasta_path}: "
                    "first nonempty line must begin with '>'."
                )

            # Return to the beginning before parsing.
            handle.seek(0)

            records: list[SeqRecord] = list(
                cast(
                    Iterator[SeqRecord],
                    SeqIO.parse(  # pyright: ignore[reportUnknownMemberType]
                        handle,
                        "fasta",
                    ),
                )
            )

    except (ValueError, UnicodeError):
        # Preserve informative validation errors.
        raise

    except OSError as exc:
        raise OSError(
            f"Failed to read FASTA file {fasta_path}: {exc}"
        ) from exc

    # --------------------------------------------------------
    # Verify records were parsed
    # --------------------------------------------------------

    if not records:
        raise ValueError(
            f"No FASTA records found in {fasta_path}."
        )

    return records

def write_fasta(
    sequences: Sequence[SeqRecord],
    path: str | Path,
    overwrite: bool = False,
) -> Path:
    """
    Write biological sequence records to a FASTA file.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Ordered collection of Biopython sequence records.
    path : str or Path
        Destination FASTA file path.
    overwrite : bool, default False
        Whether an existing destination file may be replaced.

    Returns
    -------
    Path
        Path to the written FASTA file.

    Raises
    ------
    ValueError
        If the collection is empty, identifiers are missing, contain
        whitespace, or are duplicated, or sequence content is missing
        or empty.
    FileNotFoundError
        If the destination directory does not exist.
    FileExistsError
        If the destination already exists and overwrite is False.
    OSError
        If the file cannot be written or published.
   
    Notes
    -----
    Records are written in their original order without modifying
    identifiers or biological sequence contents.

    Biological sequence validation is the caller's responsibility.

    Output is first serialized to a temporary file in the destination
    directory, then published using filesystem operations that protect
    against partially written output files.

    Existing files are never overwritten unless overwrite=True.
    """

    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    if not sequences:
        raise ValueError(
            "Cannot write an empty collection of sequences."
        )

    output_path = Path(path)

    if not output_path.parent.is_dir():
        raise FileNotFoundError(
            f"Output directory does not exist: {output_path.parent}"
        )

    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"FASTA destination already exists: {output_path}"
        )

    # --------------------------------------------------------
    # Write temporary FASTA file
    # --------------------------------------------------------

    temporary_path: Path | None = None

    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            suffix=".tmp",
            prefix=".fasta_",
            dir=output_path.parent,
            delete=False,
        ) as handle:

            temporary_path = Path(handle.name)

            written_count: int = SeqIO.write( # pyright: ignore[reportUnknownMemberType]
                sequences,
                handle,
                "fasta",
            )

            if written_count != len(sequences):
                raise OSError(
                    f"FASTA write incomplete: expected {len(sequences)} records, "
                    f"wrote {written_count}."
                )

            handle.flush()
            os.fsync(handle.fileno())

        # ----------------------------------------------------
        # Publish completed FASTA file
        # ----------------------------------------------------

        if overwrite:
            # Atomically replace the destination after successful writing.
            os.replace(temporary_path, output_path)

        else:
            # Create the destination only if it does not already exist.
            # Prevents overwriting files created by another process.
            os.link(temporary_path, output_path)

    finally:
        # Remove temporary files after success or failure.
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)

    return output_path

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

def _validate_record_structure(
    sequences: Sequence[SeqRecord],
) -> None:
    """
    Validate the structure of a biological sequence collection.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Ordered collection of biological sequence records.

    Raises
    ------
    TypeError
        If an element is not a Biopython SeqRecord.
    ValueError
        If the collection is empty, identifiers are missing or
        duplicated, or sequence content is missing or empty.

    Notes
    -----
    This function performs structural validation only.

    It does not validate biological alphabets, normalize residues,
    or modify the supplied records.
    """

    if not sequences:
        raise ValueError(
            "At least one sequence record is required."
        )

    seen: set[str] = set()

    for index, record in enumerate(sequences):

        if not isinstance(record, SeqRecord):  # pyright: ignore[reportUnnecessaryIsInstance]
            raise TypeError(
                f"Record at index {index} must be a SeqRecord."
            )

        # Reject missing, blank, or whitespace-containing identifiers.
        if record.id is None or not record.id.strip():
            raise ValueError(
                f"Record at index {index} has a missing or empty identifier."
            )

        if any(char.isspace() for char in record.id):
            raise ValueError(
                f"Record at index {index} has an identifier containing "
                f"whitespace: {record.id!r}."
            )

        if record.id in seen:
            raise ValueError(
                f"Duplicate sequence identifier: {record.id!r}."
            )

        if record.seq is None or len(record.seq) == 0:
            raise ValueError(
                f"Sequence for record {record.id!r} is missing or empty."
            )

        seen.add(record.id)

def _validate_sequence_alphabet(
    sequence: str,
    sequence_type: Literal["nucleotide", "protein"],
) -> None:
    """
    Validate biological sequence characters against an allowed alphabet.

    Parameters
    ----------
    sequence : str
        Biological sequence represented as a string.
    sequence_type : {"nucleotide", "protein"}
        Expected biological sequence type.

    Raises
    ------
    ValueError
        If the sequence type is unsupported, the sequence is empty,
        contains invalid residues, or mixes T and U in nucleotide data.

    Notes
    -----
    Validation is case-insensitive but does not modify the sequence.

    Standard IUPAC ambiguity codes are permitted.

    Alignment gaps and stop symbols are not permitted in unaligned
    sequence inputs.
    """

    if sequence_type == "nucleotide":
        allowed = NUCLEOTIDE_ALPHABET

    elif sequence_type == "protein":
        allowed = PROTEIN_ALPHABET

    else:
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    if not sequence:
        raise ValueError("Cannot validate an empty sequence.")

    normalized = sequence.upper()

    invalid = set(normalized) - allowed

    if invalid:
        raise ValueError(
            "Sequence contains invalid residues: "
            + ", ".join(sorted(repr(char) for char in invalid))
        )

    if sequence_type == "nucleotide":
        if "T" in normalized and "U" in normalized:
            raise ValueError(
                "Nucleotide sequence contains both T and U residues."
            )

def _validate_nucleotide_collection(
    sequences: Sequence[SeqRecord],
) -> None:
    """
    Validate nucleotide representation consistency across records.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Collection of structurally validated nucleotide records.

    Raises
    ------
    ValueError
        If the collection contains both thymine (T) and uracil (U).

    Notes
    -----
    Sequences containing neither T nor U are compatible with either
    DNA or RNA representation.

    This function does not convert between DNA and RNA alphabets.

    Individual sequence structure and residue alphabets should be
    validated before calling this helper.
    """

    contains_t = False
    contains_u = False

    for record in sequences:

        sequence = str(record.seq).upper()

        contains_t = contains_t or "T" in sequence
        contains_u = contains_u or "U" in sequence

        if contains_t and contains_u:
            raise ValueError(
                "Nucleotide collection mixes DNA and RNA representations "
                "(both T and U are present)."
            )

def _normalize_sequence(
    record: SeqRecord,
) -> SeqRecord:
    """
    Return an independent copy of a sequence record with uppercase residues.

    Parameters
    ----------
    record : SeqRecord
        Biological sequence record to normalize.

    Returns
    -------
    SeqRecord
        Deep-copied record with uppercase biological sequence content.

    Raises
    ------
    ValueError
        If the record has no sequence content.

    Notes
    -----
    The original SeqRecord is not modified.

    Identifiers, descriptions, annotations, features, and other
    metadata are preserved through deep copying.

    Only sequence capitalization is changed.
    """

    if record.seq is None:
        raise ValueError(
            "Cannot normalize a record without sequence content."
        )

    normalized = deepcopy(record)

    normalized.seq = Seq(str(record.seq).upper())

    return normalized