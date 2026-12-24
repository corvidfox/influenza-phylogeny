"""
/sequences/metadata.py

Reconcile user-provided sequence metadata with external record metadata.

User values are authoritative by default. Fetching is delegated to the
existing accession/Entrez layer through an injected callable, avoiding a
second network or cache implementation.
"""

import csv
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, TypeAlias, cast 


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
    decisions: Mapping[tuple[str, str], Decision] | None = None,
) -> MetadataResult:
    """Merge metadata without silently replacing user-provided values.

    Blank user values are filled from external records under every policy.
    Equal nonblank values are retained. For conflicting nonblank values:

    - ``preserve``: keep the user value (default).
    - ``replace``: use the external value.
    - ``review``: keep the user value unless explicitly decided otherwise.

    ``decisions`` overrides the policy for specific ``(accession, field)``
    pairs. Every disagreement is recorded, including automatically resolved
    ones. External-only accessions are excluded from the result.
    """
    if policy not in ("preserve", "replace", "review"):
        raise ValueError(f"Unsupported conflict policy: {policy!r}.")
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
            source: Decision = cast(
                Decision, 
                choices.get(
                    (accession, field), "external" if policy == "replace" else "user"
                )
            )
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
    decisions: Mapping[tuple[str, str], Decision] | None = None,
) -> MetadataResult:
    """Fetch metadata using an existing Entrez adapter and reconcile it.

    ``fetcher`` receives unique accessions in their original order and must
    return a mapping keyed by accession. The caller controls network access,
    caching, batching, and any NCBI-specific record parsing.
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
        return reconcile_metadata(base, {}, policy=policy, decisions=decisions)
    fetched = fetcher(identifiers)
    return reconcile_metadata(base, fetched, policy=policy, decisions=decisions)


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
            choices[key] = decision  # type: ignore[assignment]
    if set(choices) != set(expected):
        raise ValueError(f"Review CSV is missing {len(set(expected) - set(choices))} conflicts.")
    return reconcile_metadata(user_records, external_records, policy="review", decisions=choices)

