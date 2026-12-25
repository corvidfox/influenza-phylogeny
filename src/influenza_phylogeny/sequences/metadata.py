"""
/sequences/metadata.py

Reconcile user-provided sequence metadata with external record metadata.

User values are authoritative by default. Fetching is delegated to the
existing accession/Entrez layer through an injected callable, avoiding a
second network or cache implementation.
"""

import csv
from collections.abc import Callable, Iterable, Mapping, Sequence, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, TypeAlias, cast

from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from influenza_phylogeny.sequences.accessions import validate_accessions
from influenza_phylogeny.constants import NCBI_DBS


ConflictPolicy: TypeAlias = Literal["preserve", "replace", "review"]
Decision: TypeAlias = Literal["user", "external"]
Metadata: TypeAlias = dict[str, str | None]
MetadataTable: TypeAlias = dict[str, Metadata]
MetadataFetcher: TypeAlias = Callable[[Sequence[str]], Mapping[str, Mapping[str, str | None]]]


@dataclass(frozen=True)
class MetadataConflict:
    """Describe a competing nonblank value for one accession and field."""

    accession: str
    field: str
    user_value: str
    external_value: str
    chosen_source: Decision


@dataclass
class MetadataResult:
    """Hold reconciled records and an auditable list of disagreements."""

    records: MetadataTable
    conflicts: list[MetadataConflict]

    def write_conflicts(self, path: str | Path) -> Path:
        """Export all disagreements for spreadsheet-based review."""
        destination = Path(path)
        with destination.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["accession", "field", "user_value", "external_value", "chosen_source"])
            for item in self.conflicts:
                writer.writerow([
                    item.accession, item.field, item.user_value,
                    item.external_value, item.chosen_source,
                ])
        return destination


def _clean(value: str | None) -> str | None:
    """Treat empty or whitespace-only values as missing without rewriting content."""
    if value is None or not value.strip():
        return None
    return value


def _normalize(
    records: Mapping[str, Mapping[str, str | None]],
) -> MetadataTable:
    """Copy records and reject invalid accessions or field values."""
    normalized: MetadataTable = {}
    for accession, fields in records.items():
        if not accession or not accession.strip() or any(c.isspace() for c in accession):
            raise ValueError(f"Invalid accession identifier: {accession!r}.")
        row: Metadata = {}
        for field, value in fields.items():
            if not isinstance(field, str) or not field.strip(): # pyright: ignore[reportUnnecessaryIsInstance]
                raise ValueError(f"Invalid metadata field for {accession!r}: {field!r}.")
            if value is not None and not isinstance(value, str): # pyright: ignore[reportUnnecessaryIsInstance]
                raise TypeError(f"Metadata value for {accession!r}/{field!r} must be str or None.")
            row[field] = _clean(value)
        normalized[accession] = row
    return normalized


def reconcile_metadata(
    user_records: Mapping[str, Mapping[str, str | None]],
    external_records: Mapping[str, Mapping[str, str | None]],
    *,
    policy: ConflictPolicy = "preserve",
    field_policies: Mapping[str, ConflictPolicy] | None = None,
    decisions: Mapping[tuple[str, str], Decision] | None = None,
) -> MetadataResult:
    """Merge metadata without silently replacing user-provided values.

    Blank user values are filled from external records under every policy.
    Equal nonblank values are retained. For conflicting nonblank values:

    - ``preserve``: keep the user value (default).
    - ``replace``: use the external value.
    - ``review``: keep the user value unless explicitly decided otherwise.

    ``field_policies`` overrides the global policy for named fields.
    ``decisions`` takes highest precedence for specific ``(accession, field)``
    pairs. Every disagreement is recorded, including automatically resolved
    ones. External-only accessions are excluded from the result.
    """
    if policy not in ("preserve", "replace", "review"):
        raise ValueError(f"Unsupported conflict policy: {policy!r}.")
    fields = dict(field_policies or {})
    if any(not isinstance(field, str) or not field.strip() for field in fields): # pyright: ignore[reportUnnecessaryIsInstance]
        raise ValueError("Field policy keys must be nonempty strings.")
    for field, field_policy in fields.items():
        if field_policy not in ("preserve", "replace", "review"):
            raise ValueError(f"Unsupported conflict policy for field {field!r}: {field_policy!r}.")
    choices = dict(decisions or {})
    if any(value not in ("user", "external") for value in choices.values()):
        raise ValueError("Conflict decisions must be 'user' or 'external'.")
    users = _normalize(user_records)
    external = _normalize(external_records)
    result: MetadataTable = {}
    conflicts: list[MetadataConflict] = []

    for accession, user_fields in users.items():
        row = dict(user_fields)
        for field, incoming in external.get(accession, {}).items():
            existing = row.get(field)
            if incoming is None:
                continue
            if existing is None:
                row[field] = incoming
                continue
            if existing == incoming:
                continue
            effective_policy = fields.get(field, policy)
            default_source: Decision = "external" if effective_policy == "replace" else "user"
            source: Decision = cast(Decision, choices.get((accession, field), default_source))
            conflicts.append(MetadataConflict(accession, field, existing, incoming, source))
            if source == "external":
                row[field] = incoming
        result[accession] = row
    return MetadataResult(records=result, conflicts=conflicts)


def enrich_metadata(
    accessions: Iterable[str],
    fetcher: MetadataFetcher,
    *,
    user_records: Mapping[str, Mapping[str, str | None]] | None = None,
    policy: ConflictPolicy = "preserve",
    field_policies: Mapping[str, ConflictPolicy] | None = None,
    decisions: Mapping[tuple[str, str], Decision] | None = None,
) -> MetadataResult:
    """Fetch metadata using an existing Entrez adapter and reconcile it.

    ``fetcher`` receives unique accessions in their original order and must
    return a mapping keyed by accession. The caller controls network access,
    caching, batching, and any NCBI-specific record parsing.
    Field policies override the global policy; explicit decisions override both.
    """
    identifiers = list(dict.fromkeys(accessions))
    if any(not isinstance(a, str) or not a.strip() or any(c.isspace() for c in a) for a in identifiers): # pyright: ignore[reportUnnecessaryIsInstance]
        raise ValueError("Accessions must be nonempty strings without whitespace.")
    supplied = _normalize(user_records or {})
    unknown = set(supplied) - set(identifiers)
    if unknown:
        raise ValueError(f"User metadata includes unrequested accessions: {sorted(unknown)}.")
    base = {accession: dict(supplied.get(accession, {})) for accession in identifiers}
    if not identifiers:
        return reconcile_metadata(
            base, {}, policy=policy, field_policies=field_policies, decisions=decisions
        )
    fetched = fetcher(identifiers)
    return reconcile_metadata(
        base, fetched, policy=policy, field_policies=field_policies, decisions=decisions
    )


def write_metadata_csv(
    records: Mapping[str, Mapping[str, str | None]], path: str | Path,
) -> Path:
    """Save a reusable accession-keyed metadata snapshot without API calls."""
    data = _normalize(records)
    fields = sorted({field for row in data.values() for field in row})
    destination = Path(path)
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["accession", *fields])
        writer.writeheader()
        for accession, row in data.items():
            writer.writerow({"accession": accession, **{key: value or "" for key, value in row.items()}})
    return destination


def read_metadata_csv(path: str | Path) -> MetadataTable:
    """Load an accession-keyed CSV snapshot, rejecting duplicate accessions."""
    records: MetadataTable = {}
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        if "accession" not in fields or len(fields) != len(set(fields)):
            raise ValueError("Metadata CSV requires unique headers including 'accession'.")
        for row in reader:
            accession = row.pop("accession")
            if accession is None or accession in records:
                raise ValueError(f"Missing or duplicate accession: {accession!r}.")
            if None in row:
                raise ValueError(f"Extra columns in metadata row for {accession!r}.")
            records[accession] = row
    return _normalize(records)


def apply_review_csv(
    user_records: Mapping[str, Mapping[str, str | None]],
    external_records: Mapping[str, Mapping[str, str | None]],
    review_path: str | Path,
) -> MetadataResult:
    """Apply edited review choices to saved metadata, without network access.

    The review CSV is produced by ``MetadataResult.write_conflicts``.
    Set ``chosen_source`` to ``user`` or ``external`` for each disagreement.
    All conflicts must appear exactly once; unexpected or stale values are
    rejected rather than silently applying decisions to different records.
    """
    baseline = reconcile_metadata(user_records, external_records, policy="review")
    expected = {(c.accession, c.field): c for c in baseline.conflicts}
    choices: dict[tuple[str, str], Decision] = {}
    with Path(review_path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"accession", "field", "user_value", "external_value", "chosen_source"}
        if set(reader.fieldnames or []) != required:
            raise ValueError("Review CSV must contain the five conflict-review columns.")
        for row in reader:
            key = (row["accession"], row["field"])
            if key not in expected or key in choices:
                raise ValueError(f"Unknown or duplicate review entry: {key!r}.")
            conflict = expected[key]
            if row["user_value"] != conflict.user_value or row["external_value"] != conflict.external_value:
                raise ValueError(f"Stale conflict values for {key!r}; regenerate the review CSV.")
            decision = row["chosen_source"]
            if decision not in ("user", "external"):
                raise ValueError(f"Invalid review choice for {key!r}: {decision!r}.")
            choices[key] = decision
    if set(choices) != set(expected):
        raise ValueError(f"Review CSV is missing {len(set(expected) - set(choices))} conflicts.")
    return reconcile_metadata(user_records, external_records, policy="review", decisions=choices)


def fetch_ncbi_metadata(
    accessions: Sequence[str],
    email: str,
    sequence_type: Literal["nucleotide", "protein"] = "nucleotide",
    batch_size: int = 100,
    api_key: str | None = None,
) -> MetadataTable:
    """Fetch GenBank metadata for versioned NCBI accessions.

    Uses batched Entrez GenBank requests. Returns accession-keyed metadata
    without changing user data or performing reconciliation. Save the result
    with ``write_metadata_csv`` to avoid repeated retrieval during review.

    Missing qualifiers are represented by None. Unexpected, duplicate, or
    missing accessions are rejected rather than silently matched by position.
    """
    validated = validate_accessions(accessions)
    if not isinstance(email, str) or not email.strip(): # pyright: ignore[reportUnnecessaryIsInstance]
        raise ValueError("A nonempty NCBI contact email is required.")
    if sequence_type not in NCBI_DBS:
        raise ValueError(f"Unsupported sequence type: {sequence_type!r}.")
    if isinstance(batch_size, bool) or not isinstance(batch_size, int): # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("batch_size must be an integer.")
    if batch_size < 1:
        raise ValueError("batch_size must be at least 1.")
    if api_key is not None and (not isinstance(api_key, str) or not api_key.strip()): # pyright: ignore[reportUnnecessaryIsInstance]
        raise ValueError("api_key must be a nonempty string or None.")

    def first(qualifiers: Mapping[str, list[str]], key: str) -> str | None:
        """Return the first nonblank qualifier value."""
        values = qualifiers.get(key, [])
        return next((value.strip() for value in values if value.strip()), None)

    result: MetadataTable = {}
    for start in range(0, len(validated), batch_size):
        batch = validated[start : start + batch_size]
        options: dict[str, str] = {
            "db": NCBI_DBS[sequence_type],
            "id": ",".join(batch),
            "rettype": "gb" if sequence_type == "nucleotide" else "gp",
            "retmode": "text",
            "email": email.strip(),
        }
        if api_key is not None:
            options["api_key"] = api_key.strip()
        try:
            with Entrez.efetch(**options) as handle:  # pyright: ignore[reportUnknownMemberType]
                records = list(cast(Iterator[SeqRecord], SeqIO.parse(handle, "genbank")))  # pyright: ignore[reportUnknownMemberType]
        except Exception as exc:
            raise RuntimeError(f"NCBI GenBank metadata retrieval failed: {exc}") from exc

        if not records:
            raise ValueError(f"NCBI returned no GenBank records for batch {batch!r}.")
        batch_data: MetadataTable = {}
        for record in records:
            accession = record.id
            if accession not in batch or accession in batch_data:
                raise ValueError(f"Unexpected or duplicate GenBank accession: {accession!r}.")
            qualifiers: dict[str, list[str]] = {}
            for feature in record.features:
                if feature.type == "source":
                    source_qualifiers = cast(
                        dict[str, list[str]],
                        feature.qualifiers, # pyright: ignore[reportUnknownMemberType]
                    )

                    qualifiers = {
                        key: [str(value) for value in values]
                        for key, values in source_qualifiers.items()
                    }
                    break

            annotation_organism = record.annotations.get("organism")
            organism = annotation_organism if isinstance(annotation_organism, str) else None
            taxonomy_id: str | None = None
            for reference in qualifiers.get("db_xref", []):
                if reference.startswith("taxon:"):
                    taxonomy_id = reference.partition(":")[2]
                    break
            batch_data[accession] = {
                "name": first(qualifiers, "strain") or first(qualifiers, "isolate") or record.description,
                "description": record.description,
                "organism": organism,
                "taxonomy_id": taxonomy_id,
                "strain": first(qualifiers, "strain"),
                "isolate": first(qualifiers, "isolate"),
                "host": first(qualifiers, "host"),
                "collection_date": first(qualifiers, "collection_date"),
                "country": first(qualifiers, "geo_loc_name") or first(qualifiers, "country"),
                "isolation_source": first(qualifiers, "isolation_source"),
            }
        missing = set(batch) - set(batch_data)
        if missing:
            raise ValueError(f"NCBI omitted requested GenBank accessions: {sorted(missing)}.")
        result.update(batch_data)
    return {accession: result[accession] for accession in validated}

