"""
/sequences/accessions.py

Accession metadata parsing and NCBI Entrez sequence retrieval.

Provides:
- CSV-based accession and strain metadata parsing.
- Input template generation.
- Accession normalization and validation.
- Batched nucleotide and protein sequence retrieval.
- Optional persistent caching and interrupted-run recovery.

Biological sequence validation, FASTA utilities, alignment,
and phylogenetic reconstruction are handled by separate modules.
"""

import csv
from pathlib import Path
from typing import Final, Literal, cast
from collections.abc import Sequence, Iterator

from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from .cache import _load_cached_sequence, _save_cached_sequence  # pyright: ignore[reportPrivateUsage]

# Standard input schema for influenza strain metadata CSV files.
# Shared by CSV parsing and template generation.
ACCESSION_CSV_COLUMNS: tuple[str, ...] = (
    "name",
    "taxonomy",
    "nucleotide",
    "protein",
    "vaccine component",
)

# Map biological sequence types to NCBI Entrez databases.
NCBI_DBS: Final[dict[str, str]] = {
    "nucleotide": "nuccore",
    "protein": "protein",
}

def read_accession_csv(
    path: str | Path,
    sequence_type: Literal["nucleotide", "protein"],
) -> tuple[list[str], dict[str, dict[str, str]]]:
    """
    Read influenza strain metadata and extract NCBI accession identifiers.

    Parameters
    ----------
    path : str or Path
        Path to a CSV containing influenza strain metadata.
    sequence_type : {"nucleotide", "protein"}
        Determines which accession column to extract.

    Returns
    -------
    tuple[list[str], dict[str, dict[str, str]]]
        A tuple containing:

        - Ordered accession identifiers for the selected sequence type.
        - Metadata keyed by accession identifier, including strain name,
          NCBI taxonomy ID, and vaccine-component status.

    Raises
    ------
    FileNotFoundError
        If the specified CSV file does not exist.
    ValueError
        If the sequence type is invalid, required columns are missing,
        column headers are duplicated, rows are malformed, or required
        metadata values are missing or invalid.
    TypeError
        If path is not a valid filesystem path interpretation.

    Notes
    -----
    Expected CSV columns:
        - name
        - taxonomy
        - nucleotide
        - protein
        - vaccine component

    Column order is unrestricted. Leading and trailing whitespace in
    column headers is ignored.

    The selected accession column determines which identifiers are
    returned. Metadata includes the strain name, taxonomy identifier,
    and vaccine-component status ("TRUE" or "FALSE").

    Accession identifiers are structurally validated using
    validate_accessions(). No NCBI queries are performed.
    """

    # Validate sequence type.
    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    # Validate file path.
    csv_path = Path(path)

    if not csv_path.is_file():
        raise FileNotFoundError(
            f"Accession CSV file not found: {csv_path}"
        )

    accessions: list[str] = []
    metadata: dict[str, dict[str, str]] = {}
    seen: set[str] = set()

    required_columns = set(ACCESSION_CSV_COLUMNS)

    with csv_path.open(
        mode="r",
        encoding="utf-8-sig",
        newline="",
    ) as handle:

        reader = csv.DictReader(handle)

        if reader.fieldnames is None:
            raise ValueError("CSV file is empty or missing a header.")

        # Normalize header whitespace.
        reader.fieldnames = [
            column.strip() for column in reader.fieldnames
        ]

        # Reject duplicate headers to prevent silent column overwrites.
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(
                "CSV contains duplicate column headers."
            )

        missing_columns = required_columns - set(reader.fieldnames)

        if missing_columns:
            raise ValueError(
                "CSV is missing required columns: "
                + ", ".join(sorted(missing_columns))
            )

        for row_number, row in enumerate(reader, start=2):
            # Reject malformed rows with too many or too few fields.
            if None in row or any(value is None for value in row.values()):
                raise ValueError(
                    f"Malformed CSV row {row_number}: "
                    "column count does not match the header."
                )

            # Normalize and validate before using the accession as a dictionary 
            # key.
            try:
                accession = validate_accessions([row[sequence_type]])[0]
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Invalid {sequence_type} accession at CSV row "
                    f"{row_number}: {exc}"
                ) from exc


            # Reject duplicates before they can overwrite metadata.
            if accession in seen:
                raise ValueError(
                    f"Duplicate {sequence_type} accession "
                    f"{accession!r} at CSV row {row_number}."
                )
            name = (row["name"] or "").strip()
            taxonomy = (row["taxonomy"] or "").strip()
            vaccine = (row["vaccine component"] or "").strip().upper()

            # Validate 'name' column content
            if not name:
                raise ValueError(
                    f"Missing strain name at CSV row {row_number}."
                )

            # Validate 'taxonomy' column content
            if not taxonomy:
                raise ValueError(
                    f"Missing taxonomy ID at CSV row {row_number}."
                )
            if not taxonomy.isascii() or not taxonomy.isdecimal():
                raise ValueError(
                    f"Invalid taxonomy ID at CSV row {row_number}: "
                    f"{taxonomy!r}"
                )

            # Validate 'vaccine' column content
            if vaccine not in ("TRUE", "FALSE"):
                raise ValueError(
                    f"Invalid vaccine-component value at CSV row "
                    f"{row_number}: {vaccine!r}"
                )

            seen.add(accession)
            accessions.append(accession)

            metadata[accession] = {
                "name": name,
                "taxonomy_id": taxonomy,
                "vaccine_component": vaccine,
            }

    # Reject CSV files containing a header but no data records.
    if not accessions:
        raise ValueError(
            "CSV contains no strain records."
        )

    return accessions, metadata

def create_accession_template(
    path: str | Path,
) -> Path:
    """
    Create a header-only CSV template for influenza strain metadata.

    Parameters
    ----------
    path : str or Path
        Destination for the template CSV.

    Returns
    -------
    Path
        Path to the generated CSV template.

    Raises
    ------
    FileNotFoundError
        If the destination directory does not exist.
    FileExistsError
        If the destination file already exists.
    TypeError
        If path is not a valid filesystem path.

    Notes
    -----
    The template uses the column schema defined by ACCESSION_CSV_COLUMNS
    and expected by read_accession_csv().

    The template contains only column headers and must be populated
    before it can be used for analysis.

    Existing files are never overwritten.
    """

    output_path = Path(path)

    if not output_path.parent.is_dir():
        raise FileNotFoundError(
            f"Output directory does not exist: {output_path.parent}"
        )

    if output_path.exists():
        raise FileExistsError(
            f"Template destination already exists: {output_path}"
        )

    with output_path.open(
        mode="x",
        encoding="utf-8",
        newline="",
    ) as handle:

        writer = csv.writer(handle)
        writer.writerow(ACCESSION_CSV_COLUMNS)

    return output_path

def validate_accessions(
    accessions: Sequence[str],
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
    ): # pyright: ignore[reportUnnecessaryIsInstance]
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
    batch_size: int = 100,
    cache_dir: str | Path | None = None,
    api_key: str | None = None,
    force_refresh: bool = False,
) -> list[SeqRecord]:
    """
    Retrieve biological sequences from NCBI Entrez with optional caching.

    Parameters
    ----------
    accessions : Sequence[str]
        Ordered collection of NCBI accession identifiers.
    email : str
        Contact email address required for Entrez requests.
    sequence_type : {"nucleotide", "protein"}, default "nucleotide"
        Biological sequence type to retrieve.
    batch_size : int, default 100
        Maximum number of accessions requested per Entrez call.
    cache_dir : str, Path, or None, default None
        Root directory for persistent FASTA caching. If None, caching
        is disabled.
    api_key : str or None, default None
        Optional NCBI API key.
    force_refresh : bool, default False
        If True, retrieve sequences from NCBI even when cached copies
        exist. Successfully retrieved records replace cached entries.

    Returns
    -------
    list[SeqRecord]
        Retrieved sequences in the original requested accession order.

    Raises
    ------
    TypeError
        If email, batch_size, api_key, or force_refresh has an invalid type.
    ValueError
        If accessions, email, sequence_type, batch_size, or api_key
        are invalid, or retrieval returns incomplete or invalid data.
    RuntimeError
        If an Entrez request or FASTA parsing fails.
    OSError
        If cache files cannot be read or written.

    Notes
    -----
    Accession identifiers are normalized and validated before retrieval.

    When caching is enabled, existing records are reused unless
    force_refresh=True. Successfully retrieved records are persisted
    after each batch, allowing interrupted retrievals to resume.

    Biopython manages Entrez request throttling and retry behavior.

    Versioned accession identifiers are recommended. Returned identifiers
    must exactly match requested identifiers.

    A failed forced refresh may leave a mixture of older and newly
    refreshed cache entries. Rerunning without force_refresh reuses
    available cached records.

    If another process creates a valid cache entry during retrieval,
    that entry is reused rather than overwritten.
    """

    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    validated_accessions = validate_accessions(accessions)

    # Defensive runtime validation is intentional.
    # Type annotations are not enforced by Python at runtime.
    if not isinstance(email, str):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("email must be a string.")

    email = email.strip()

    if not email:
        raise ValueError(
            "An email address is required for Entrez requests."
        )

    if sequence_type not in NCBI_DBS:
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    if isinstance(batch_size, bool) or not isinstance(batch_size, int):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("batch_size must be an integer.")

    if batch_size < 1:
        raise ValueError("batch_size must be at least 1.")

    if not isinstance(force_refresh, bool):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("force_refresh must be a Boolean value.")

    if api_key is not None:
        if not isinstance(api_key, str):  # pyright: ignore[reportUnnecessaryIsInstance]
            raise TypeError("api_key must be a string or None.")

        api_key = api_key.strip()

        if not api_key:
            raise ValueError("api_key cannot be blank.")

    database = NCBI_DBS[sequence_type]

    # --------------------------------------------------------
    # Initialize cache and retrieval collections
    # --------------------------------------------------------

    cache_root = Path(cache_dir) if cache_dir is not None else None

    retrieved_records: dict[str, SeqRecord] = {}
    missing_accessions: list[str] = []

    # --------------------------------------------------------
    # Identify cached and uncached sequences
    # --------------------------------------------------------

    for accession in validated_accessions:

        if cache_root is not None and not force_refresh:

            cached_record = _load_cached_sequence(
                accession=accession,
                sequence_type=sequence_type,
                cache_dir=cache_root,
            )

            if cached_record is not None:
                retrieved_records[accession] = cached_record
                continue

        missing_accessions.append(accession)

    # --------------------------------------------------------
    # Retrieve missing sequences in batches
    # --------------------------------------------------------

    for start in range(0, len(missing_accessions), batch_size):

        batch = missing_accessions[start:start + batch_size]
        batch_number = start // batch_size + 1

        try:
            batch_records = _fetch_batch(
                accessions=batch,
                email=email,
                database=database,
                api_key=api_key,
            )

        except (ValueError, RuntimeError) as exc:
            raise type(exc)(
                f"Retrieval failed for batch {batch_number}: {exc}"
            ) from exc

        # ----------------------------------------------------
        # Persist successfully retrieved records
        # ----------------------------------------------------

        for record in batch_records:

            # Capture and validate the identifier before using it.
            accession = record.id

            if accession is None:
                raise ValueError(
                    f"Batch {batch_number} returned a record "
                    "without an accession identifier."
                )

            if cache_root is not None:

                try:
                    _save_cached_sequence(
                        record=record,
                        accession=accession,
                        sequence_type=sequence_type,
                        cache_dir=cache_root,
                        overwrite=force_refresh,
                    )

                except FileExistsError:
                    # Another process may have cached this accession
                    # while the current batch was being retrieved.
                    if force_refresh:
                        raise

                    cached_record = _load_cached_sequence(
                        accession=accession,
                        sequence_type=sequence_type,
                        cache_dir=cache_root,
                    )

                    if cached_record is None:
                        raise RuntimeError(
                            f"Cache entry for {accession!r} disappeared "
                            "during concurrent retrieval."
                        )

                    # Prefer the existing valid cache entry.
                    record = cached_record

                except OSError as exc:
                    raise OSError(
                        f"Failed to cache accession {accession!r} "
                        f"from batch {batch_number}: {exc}"
                    ) from exc

            retrieved_records[accession] = record

    # --------------------------------------------------------
    # Restore original requested accession order
    # --------------------------------------------------------

    return [
        retrieved_records[accession]
        for accession in validated_accessions
    ]

def _fetch_batch(
    accessions: Sequence[str],
    email: str,
    database: str,
    api_key: str | None = None,
) -> list[SeqRecord]:
    """
    Retrieve and validate one batch of sequences from NCBI Entrez.

    Parameters
    ----------
    accessions : Sequence[str]
        Ordered collection of validated NCBI accession identifiers.
    email : str
        Contact email address for Entrez requests.
    database : str
        NCBI database name, such as "nuccore" or "protein".
    api_key : str or None, default None
        Optional NCBI API key.

    Returns
    -------
    list[SeqRecord]
        Retrieved sequences in the same order as the requested
        accession identifiers.

    Raises
    ------
    ValueError
        If the response contains missing, duplicated, or unexpected
        accession identifiers, or contains no records.
    RuntimeError
        If the Entrez request or FASTA parsing fails.

    Notes
    -----
    This function performs one Entrez request. Request batching,
    caching, and recovery are handled by fetch_sequences().

    Returned accession identifiers must exactly match the requested
    identifiers, including version suffixes.

    Biopython manages Entrez request throttling and retry behavior.
    """

    if not accessions:
        raise ValueError("Cannot retrieve an empty accession batch.")

    if database not in NCBI_DBS.values():
        raise ValueError(
            f"Unsupported NCBI database: {database!r}"
        )
    
    # --------------------------------------------------------
    # Retrieve FASTA records
    # --------------------------------------------------------

    try:
        request_options: dict[str, str] = {
            "db": database,
            "id": ",".join(accessions),
            "rettype": "fasta",
            "retmode": "text",
            "email": email,
        }

        if api_key is not None:
            request_options["api_key"] = api_key

        with Entrez.efetch(**request_options) as handle: # pyright: ignore[reportUnknownMemberType]
            records: list[SeqRecord] = list(
                cast(
                    Iterator[SeqRecord],
                    SeqIO.parse( # pyright: ignore[reportUnknownMemberType]
                        handle,
                        "fasta",
                    ),  
                )
            )

    except Exception as exc:
        raise RuntimeError(
            f"NCBI Entrez retrieval failed for database "
            f"{database!r}: {exc}"
        ) from exc

    # --------------------------------------------------------
    # Validate returned records
    # --------------------------------------------------------

    if not records:
        raise ValueError(
            "NCBI returned no sequences for the requested accessions."
        )

    requested_ids: set[str] = set(accessions)
    returned_ids: list[str] = []

    # Validate identifiers before using them in comparisons.
    for index, record in enumerate(records):

        if record.id is None or not record.id.strip():
            raise ValueError(
                f"NCBI returned a sequence without a valid identifier "
                f"at position {index}."
            )

        if record.seq is None or len(record.seq) == 0:
            raise ValueError(
                f"NCBI returned an empty sequence for accession "
                f"{record.id!r}."
            )

        returned_ids.append(record.id)

    returned_id_set: set[str] = set(returned_ids)

    # Reject duplicate records.
    if len(returned_ids) != len(returned_id_set):
        raise ValueError(
            "NCBI returned duplicate sequence identifiers."
        )

    # Identify missing or unexpected records.
    missing_ids = requested_ids - returned_id_set
    unexpected_ids = returned_id_set - requested_ids

    if missing_ids:
        raise ValueError(
            "NCBI did not return sequences for: "
            + ", ".join(sorted(missing_ids))
        )

    if unexpected_ids:
        raise ValueError(
            "NCBI returned unexpected sequence identifiers: "
            + ", ".join(sorted(unexpected_ids))
        )

    # --------------------------------------------------------
    # Restore requested accession order
    # --------------------------------------------------------

    record_map: dict[str, SeqRecord] = dict(
        zip(returned_ids, records)
    )

    return [
        record_map[accession]
        for accession in accessions
    ]