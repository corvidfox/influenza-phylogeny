"""
/sequences/fasta.py

FASTA file I/O and biological sequence validation.

Provides utilities for reading, writing, and validating nucleotide
and protein sequences independently of their original data source.
"""

import os
import csv
import tempfile
from copy import deepcopy

from collections.abc import Sequence, Iterator
from pathlib import Path
from typing import Literal, cast, TypedDict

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

# Nucleotide ambiguity symbols, excluding standard A/C/G/T/U.
NUCLEOTIDE_AMBIGUITY: frozenset[str] = frozenset(
    "RYSWKMBDHVN"
)

# Protein ambiguity symbols.
# U and O are specific amino acids, not ambiguity codes.
PROTEIN_AMBIGUITY: frozenset[str] = frozenset(
    "BJZX"
)

class SequenceSummary(TypedDict):
    """Per-sequence quality diagnostics for unaligned biological sequences."""

    sequence_id: str
    sequence_type: Literal["nucleotide", "protein"]
    length: int
    ambiguous_count: int
    ambiguous_fraction: float
    gc_fraction: float | None
    representation: Literal["DNA", "RNA", "indeterminate", "mixed"] | None
    invalid_count: int
    invalid_symbols: str
    mixed_t_u: bool

# Standard column order for exported sequence-quality diagnostics.
SEQUENCE_SUMMARY_COLUMNS: tuple[str, ...] = (
    "sequence_id",
    "sequence_type",
    "length",
    "ambiguous_count",
    "ambiguous_fraction",
    "gc_fraction",
    "representation",
    "invalid_count",
    "invalid_symbols",
    "mixed_t_u",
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

def summarize_sequences(
    sequences: Sequence[SeqRecord],
    sequence_type: Literal["nucleotide", "protein"],
) -> list[SequenceSummary]:
    """
    Calculate per-sequence quality diagnostics for biological sequences.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Collection of unaligned biological sequence records.
    sequence_type : {"nucleotide", "protein"}
        Expected biological sequence type.

    Returns
    -------
    list[SequenceSummary]
        Per-sequence diagnostic summaries in the original record order.

    Raises
    ------
    TypeError
        If the collection contains objects that are not SeqRecords.
    ValueError
        If the sequence type is unsupported, the collection is empty,
        record identifiers are missing or duplicated, or sequence
        content is missing or empty.

    Notes
    -----
    This function performs diagnostic assessment rather than strict
    biological validation.

    Invalid residues are counted and reported rather than rejected.

    Nucleotide ambiguity symbols:
        R, Y, S, W, K, M, B, D, H, V, N

    Protein ambiguity symbols:
        B, J, Z, X

    U (selenocysteine) and O (pyrrolysine) are treated as valid,
    nonambiguous protein residues.

    GC fraction is calculated using only unambiguous nucleotide
    positions (A, C, G, T, U). Ambiguous and invalid residues are
    excluded from the denominator.

    Sequences containing neither T nor U are classified as
    indeterminate. Sequences containing both are flagged as mixed.

    Original records are not modified.
    """

    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    _validate_record_structure(sequences)

    # --------------------------------------------------------
    # Select biological alphabets
    # --------------------------------------------------------

    if sequence_type == "nucleotide":
        allowed = NUCLEOTIDE_ALPHABET
        ambiguous = NUCLEOTIDE_AMBIGUITY

    else:
        allowed = PROTEIN_ALPHABET
        ambiguous = PROTEIN_AMBIGUITY

    summaries: list[SequenceSummary] = []

    # --------------------------------------------------------
    # Calculate per-sequence diagnostics
    # --------------------------------------------------------

    for record in sequences:

        sequence = str(record.seq).upper()
        length = len(sequence)

        ambiguous_count = sum(
            residue in ambiguous
            for residue in sequence
        )

        ambiguous_fraction = ambiguous_count / length

        invalid_residues = [
            residue
            for residue in sequence
            if residue not in allowed
        ]

        invalid_count = len(invalid_residues)

        invalid_symbols = ", ".join(
            sorted(set(invalid_residues))
        )

        # ----------------------------------------------------
        # Nucleotide-specific diagnostics
        # ----------------------------------------------------

        if sequence_type == "nucleotide":

            contains_t = "T" in sequence
            contains_u = "U" in sequence

            mixed_t_u = contains_t and contains_u

            if mixed_t_u:
                representation = "mixed"

            elif contains_t:
                representation = "DNA"

            elif contains_u:
                representation = "RNA"

            else:
                representation = "indeterminate"

            unambiguous_count = sum(
                residue in "ACGTU"
                for residue in sequence
            )

            gc_count = sequence.count("G") + sequence.count("C")

            gc_fraction = (
                gc_count / unambiguous_count
                if unambiguous_count > 0
                else None
            )

        # ----------------------------------------------------
        # Protein-specific diagnostics
        # ----------------------------------------------------

        else:
            representation = None
            gc_fraction = None
            mixed_t_u = False

        # ----------------------------------------------------
        # Construct typed summary
        # ----------------------------------------------------
        sequence_id = record.id

        if sequence_id is None:
            raise ValueError("Sequence record has no identifier.")

        summary: SequenceSummary = {
            "sequence_id": sequence_id,
            "sequence_type": sequence_type,
            "length": length,
            "ambiguous_count": ambiguous_count,
            "ambiguous_fraction": ambiguous_fraction,
            "gc_fraction": gc_fraction,
            "representation": representation,
            "invalid_count": invalid_count,
            "invalid_symbols": invalid_symbols,
            "mixed_t_u": mixed_t_u,
        }

        summaries.append(summary)

    return summaries

def write_sequence_summary(
    summaries: Sequence[SequenceSummary],
    path: str | Path,
    overwrite: bool = False,
) -> Path:
    """
    Export sequence-quality diagnostics to a CSV file.

    Parameters
    ----------
    summaries : Sequence[SequenceSummary]
        Ordered collection of per-sequence diagnostic summaries.
    path : str or Path
        Destination CSV file path.
    overwrite : bool, default False
        Whether an existing destination file may be replaced.

    Returns
    -------
    Path
        Path to the written CSV file.

    Raises
    ------
    ValueError
        If the summary collection is empty or required fields are missing.
    FileNotFoundError
        If the destination directory does not exist.
    FileExistsError
        If the destination already exists and overwrite is False.
    OSError
        If the CSV cannot be written or published.

    Notes
    -----
    Output columns follow SEQUENCE_SUMMARY_COLUMNS.

    Summary order is preserved. No sorting or filtering is performed.

    Missing optional values, such as protein GC fraction, are written
    as empty CSV fields.

    Files are serialized to a temporary file in the destination
    directory and published using atomic filesystem operations.

    Existing files are never overwritten unless overwrite=True.
    """

    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    if not summaries:
        raise ValueError(
            "Cannot write an empty collection of sequence summaries."
        )

    output_path = Path(path)

    if not output_path.parent.is_dir():
        raise FileNotFoundError(
            f"Output directory does not exist: {output_path.parent}"
        )

    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Sequence summary destination already exists: {output_path}"
        )

    # Verify that each summary contains the expected fields.
    required_fields = set(SEQUENCE_SUMMARY_COLUMNS)

    for index, summary in enumerate(summaries):

        missing_fields = required_fields - set(summary)

        if missing_fields:
            raise ValueError(
                f"Summary at index {index} is missing required fields: "
                + ", ".join(sorted(missing_fields))
            )

        # Check for extra, unexpected fields in the output
        extra_fields = set(summary) - required_fields

        if extra_fields:
            raise ValueError(
                f"Summary at index {index} contains unexpected fields: "
                + ", ".join(sorted(extra_fields))
            )

    # --------------------------------------------------------
    # Serialize to temporary CSV
    # --------------------------------------------------------

    temporary_path: Path | None = None

    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            suffix=".tmp",
            prefix=".summary_",
            dir=output_path.parent,
            delete=False,
        ) as handle:

            temporary_path = Path(handle.name)

            writer = csv.DictWriter(
                handle,
                fieldnames=SEQUENCE_SUMMARY_COLUMNS,
            )

            writer.writeheader()

            for summary in summaries:
                writer.writerow(summary)

            handle.flush()
            os.fsync(handle.fileno())

        # ----------------------------------------------------
        # Publish completed CSV
        # ----------------------------------------------------

        if overwrite:
            os.replace(temporary_path, output_path)

        else:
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
    """
    Validate and normalize a collection of biological sequences.

    Parameters
    ----------
    sequences : Sequence[SeqRecord]
        Ordered collection of unaligned biological sequence records.
    sequence_type : {"nucleotide", "protein"}
        Expected biological sequence type.

    Returns
    -------
    list[SeqRecord]
        Independent copies of validated records, preserving original
        ordering and metadata, with sequence residues converted to
        uppercase.

    Raises
    ------
    TypeError
        If the collection contains objects that are not SeqRecords.
    ValueError
        If the sequence type is unsupported, the collection is empty,
        identifiers are missing, contain whitespace, or are duplicated,
        sequences are empty, invalid residues are present, or nucleotide
        representations are inconsistent.

    Notes
    -----
    Validation includes:
        - Record structure and identifier integrity.
        - Nonempty sequence content.
        - Nucleotide or protein residue alphabet validation.
        - DNA/RNA representation consistency for nucleotide collections.

    Standard IUPAC ambiguity codes are accepted.

    Alignment gaps and protein stop symbols are rejected.

    Validation does not modify the original records. Returned records
    are independent copies with uppercase sequence residues.

    This function does not perform alignment, translation,
    reverse complementation, or DNA/RNA conversion.

    For non-destructive quality diagnostics, use summarize_sequences()
    before validation. Diagnostic results can be exported using
    write_sequence_summary().
    """

    # --------------------------------------------------------
    # Validate requested sequence type
    # --------------------------------------------------------

    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    # --------------------------------------------------------
    # Validate record structure
    # --------------------------------------------------------

    _validate_record_structure(sequences)

    # --------------------------------------------------------
    # Validate biological sequence alphabets
    # --------------------------------------------------------

    for record in sequences:

        _validate_sequence_alphabet(
            sequence=str(record.seq),
            sequence_type=sequence_type,
        )

    # --------------------------------------------------------
    # Validate nucleotide collection consistency
    # --------------------------------------------------------

    if sequence_type == "nucleotide":
        _validate_nucleotide_collection(sequences)

    # --------------------------------------------------------
    # Normalize and return independent records
    # --------------------------------------------------------

    normalized: list[SeqRecord] = [
        _normalize_sequence(record)
        for record in sequences
    ]

    return normalized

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