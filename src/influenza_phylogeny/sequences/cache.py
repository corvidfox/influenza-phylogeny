"""
/sequences/cache.py

Persistent sequence caching for NCBI Entrez retrieval.

Cache entries are stored as individual FASTA files, organized by
biological sequence type and identified by deterministic accession hashes.
"""

import hashlib
import os
import tempfile

from pathlib import Path
from collections.abc import Iterator
from typing import Literal, cast

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


SequenceType = Literal["nucleotide", "protein"]


def _cache_path(
    accession: str,
    sequence_type: SequenceType,
    cache_dir: str | Path,
) -> Path:
    """
    Construct the deterministic cache path for an accession.

    Parameters
    ----------
    accession : str
        NCBI accession identifier.
    sequence_type : {"nucleotide", "protein"}
        Biological sequence type.
    cache_dir : str or Path
        Root directory of the sequence cache.

    Returns
    -------
    Path
        Expected location of the cached FASTA record.
    """

    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(
            "sequence_type must be 'nucleotide' or 'protein'."
        )

    if not accession.strip():
        raise ValueError("accession must be a nonempty string.")

    accession = accession.strip()

    accession_hash = hashlib.sha256(
        accession.encode("utf-8")
    ).hexdigest()

    return (
        Path(cache_dir)
        / sequence_type
        / "sequences"
        / f"{accession_hash}.fasta"
    )


def _save_cached_sequence( # pyright: ignore[reportUnusedFunction]
    record: SeqRecord,
    accession: str,
    sequence_type: SequenceType,
    cache_dir: str | Path,
    overwrite: bool = False,
) -> Path:
    """
    Atomically save a single biological sequence to the local cache.

    Parameters
    ----------
    record : SeqRecord
        Biological sequence record to cache.
    accession : str
        Expected NCBI accession identifier.
    sequence_type : {"nucleotide", "protein"}
        Biological sequence type.
    cache_dir : str or Path
        Root directory of the sequence cache.
    overwrite : bool, default False
        Whether an existing cache entry may be replaced.

    Returns
    -------
    Path
        Path to the saved FASTA cache file.

    Raises
    ------
    ValueError
        If the accession is empty, the sequence is empty, the sequence
        type is unsupported, or the record identifier does not match
        the requested accession.
    FileExistsError
        If the cache entry already exists and overwrite is False.
    OSError
        If the cache directory or file cannot be created or written.

    Notes
    -----
    Each cache entry contains exactly one FASTA record.

    Records are serialized to temporary files in the destination
    directory and published using atomic filesystem operations.

    Existing entries are preserved unless overwrite=True. Failed
    serialization does not replace an existing cache entry.

    Biological sequence validation is the caller's responsibility.
    """

    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    # This is an internal helper so we're more trusting than normal.

    cache_path = _cache_path(
        accession=accession,
        sequence_type=sequence_type,
        cache_dir=cache_dir,
    )

    accession = accession.strip()

    if record.id != accession:
        raise ValueError(
            f"Record identifier {record.id!r} does not match "
            f"requested accession {accession!r}."
        )

    if record.seq is None or len(record.seq) == 0:
        raise ValueError(
            f"Cannot cache an empty sequence for accession "
            f"{accession!r}."
        )

    # --------------------------------------------------------
    # Prepare destination
    # --------------------------------------------------------

    cache_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if cache_path.exists() and not overwrite:
        raise FileExistsError(
            f"Cache entry already exists: {cache_path}"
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
            prefix=".cache_",
            dir=cache_path.parent,
            delete=False,
        ) as handle:

            temporary_path = Path(handle.name)

            SeqIO.write( # pyright: ignore[reportUnknownMemberType]
                record,
                handle,
                "fasta",
            ) 

            handle.flush()
            os.fsync(handle.fileno())

        # ----------------------------------------------------
        # Atomically publish completed cache entry
        # ----------------------------------------------------

        if overwrite:
            # Replace the destination only after successful serialization.
            os.replace(temporary_path, cache_path)

        else:
            # Create the destination only if it does not already exist.
            # Raises FileExistsError if another process created it.
            os.link(temporary_path, cache_path)

    finally:
        # Remove abandoned temporary files if writing or replacement fails.
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)

    return cache_path


def _load_cached_sequence( # pyright: ignore[reportUnusedFunction]
    accession: str,
    sequence_type: SequenceType,
    cache_dir: str | Path,
) -> SeqRecord | None:
    """
    Load and validate a previously cached biological sequence.

    Parameters
    ----------
    accession : str
        Expected NCBI accession identifier.
    sequence_type : {"nucleotide", "protein"}
        Biological sequence type.
    cache_dir : str or Path
        Root directory of the sequence cache.

    Returns
    -------
    SeqRecord or None
        The cached Biopython sequence record if a valid cache entry
        exists, or None if the cache entry is absent.

    Raises
    ------
    ValueError
        If an existing cache entry is empty, malformed, contains
        multiple records, or has an unexpected sequence identifier.
    OSError
        If an existing cache file cannot be read.

    Notes
    -----
    Cache paths are constructed using _cache_path(), ensuring
    consistency with _save_cached_sequence().

    Missing cache entries return None so the calling retrieval
    workflow can request them from NCBI.

    Existing invalid cache entries raise an exception rather than
    being silently ignored or overwritten.

    Biological sequence validation is the caller's responsibility.
    """

    # --------------------------------------------------------
    # Resolve expected cache location
    # --------------------------------------------------------

    cache_path = _cache_path(
        accession=accession,
        sequence_type=sequence_type,
        cache_dir=cache_dir,
    )

    accession = accession.strip()

    # --------------------------------------------------------
    # Handle cache miss
    # --------------------------------------------------------

    if not cache_path.exists():
        return None

    if not cache_path.is_file():
        raise ValueError(
            f"Cache entry is not a regular file: {cache_path}"
        )

    # --------------------------------------------------------
    # Parse cached FASTA
    # --------------------------------------------------------

    try:
        with cache_path.open(
            mode="r",
            encoding="utf-8",
        ) as handle:
            records: list[SeqRecord] = list(
                cast(Iterator[SeqRecord], SeqIO.parse(handle, "fasta"))  # pyright: ignore[reportUnknownMemberType]
            )

    except (ValueError, UnicodeError) as exc:
        raise ValueError(
            f"Invalid FASTA cache entry for accession "
            f"{accession!r}: {cache_path}"
        ) from exc

    # --------------------------------------------------------
    # Validate record count
    # --------------------------------------------------------

    if len(records) != 1:
        raise ValueError(
            f"Expected exactly one FASTA record for accession "
            f"{accession!r}, found {len(records)} in {cache_path}."
        )

    record = records[0]

    # --------------------------------------------------------
    # Validate record identity and content
    # --------------------------------------------------------

    if record.id != accession:
        raise ValueError(
            f"Cached record identifier {record.id!r} does not match "
            f"requested accession {accession!r}: {cache_path}"
        )

    if record.seq is None or len(record.seq) == 0:
        raise ValueError(
            f"Cached sequence is empty for accession "
            f"{accession!r}: {cache_path}"
        )

    return record