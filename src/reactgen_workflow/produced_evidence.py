"""Limit automatic analysis evidence to declared outputs of bound provider jobs."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields
from hashlib import sha256
from pathlib import Path

from acquire.results import record_quantities
from reactgen import SNAPSHOT_VERSION, yamlio
from reactgen.chemistry import declared_state_target, parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, source_quantity
from reactgen.evidence import (
    EvidenceCatalog,
    SnapshotReader,
    reaction_record_candidate,
    snapshot_state,
)
from reactgen.records import (
    STANDARD_REACTION_DEFINITIONS,
    Property,
    calculation_record_reference,
    normalized_formation_reference,
    normalized_number,
    parse_reaction_record,
    remove_reaction_dataset,
    snapshot_content,
    source_information,
)
from reactgen.scientific_assets import rebase_scientific_record
from reactgen.structure import physical_state_id, physical_state_key, state_reference_id


@dataclass
class _Snapshot:
    records: list[dict]
    source: dict
    sha256: str
    selected: dict[int, set[str]] = field(default_factory=dict)
    catalog: EvidenceCatalog | None = None
    reader: SnapshotReader = field(default_factory=SnapshotReader)


class ProducedEvidence:
    """Retain captured declarations and the quantities authorized by complete requests."""

    def __init__(self, directory: Path) -> None:
        self.directory = directory.resolve()
        self._snapshots: dict[Path, _Snapshot] = {}
        self._verified_assets: dict[Path, str] = {}
        self._calculation_outputs: dict[str, tuple[DataRequest, tuple[tuple[Path, int], ...]]] = {}

    def add(
        self, result: DataResult, expected_sha256: str | None, *, bind_calculation: bool = False
    ) -> bool:
        changed = False
        if bind_calculation:
            for attempt in result.attempts:
                if attempt.status != "produced":
                    changed |= self._calculation_outputs.pop(attempt.request.key, None) is not None
        attempts = tuple(
            attempt
            for attempt in result.attempts
            if attempt.status == "produced" and attempt.request.quantity != "identity"
        )
        if not attempts:
            return changed
        if "snapshot" not in result.artifacts or not expected_sha256:
            raise ValueError("a produced quantity requires a published snapshot")
        path = result.artifacts["snapshot"].resolve()
        captured = self._capture(path, expected_sha256)
        for attempt in attempts:
            quantity = source_quantity(attempt.request.quantity)
            indices = _matching_records(captured, quantity, attempt)
            for index in indices:
                selected = captured.selected.setdefault(index, set())
                if quantity not in selected:
                    selected.add(quantity)
                    captured.catalog = None
                    changed = True
            if bind_calculation:
                binding = attempt.request, tuple((path, index) for index in indices)
                changed |= self._calculation_outputs.get(attempt.request.key) != binding
                self._calculation_outputs[attempt.request.key] = binding
        return changed

    def _capture(self, path: Path, expected_sha256: str) -> _Snapshot:
        if not path.is_relative_to(self.directory):
            raise ValueError("provider snapshot is outside the run")
        if path not in self._snapshots:
            content = path.read_bytes()
            if sha256(content).hexdigest() != expected_sha256:
                raise ValueError("provider snapshot changed after publication")
            rows, source, _ = snapshot_content(yamlio.load(content))
            self._snapshots[path] = _Snapshot(rows, source, expected_sha256)
        captured = self._snapshots[path]
        if captured.sha256 != expected_sha256:
            raise ValueError("provider snapshot identity changed within the run")
        return captured

    @property
    def has_records(self) -> bool:
        return any(snapshot.selected for snapshot in self._snapshots.values())

    def calculation_records(self) -> dict[str, tuple[DataRequest, tuple[str, ...]]]:
        """Bind each requested calculation to the declarations emitted by its own job.

        A source may put multiple quantities in one record. Compute its reference
        after projection, so that it identifies the declaration the analysis read.
        """
        refs: dict[tuple[Path, int], str] = {}
        for _, locations in self._calculation_outputs.values():
            for path, index in locations:
                if (path, index) not in refs:
                    snapshot = self._snapshots[path]
                    entry = _project(
                        snapshot.records[index], snapshot.source, snapshot.selected[index]
                    )
                    record = (
                        parse_reaction_record(entry)
                        if entry.get("reaction")
                        else snapshot_state(entry, {})
                    )
                    if record is None:
                        raise ValueError("calculation output has an unidentified physical target")
                    refs[path, index] = calculation_record_reference(record)
        return {
            key: (request, tuple(sorted({refs[location] for location in locations})))
            for key, (request, locations) in self._calculation_outputs.items()
        }

    def _records(self, path: Path, snapshot: _Snapshot, checked: dict[Path, str]) -> list[dict]:
        return [
            rebase_scientific_record(
                _project(snapshot.records[index], snapshot.source, quantities),
                path.parent,
                self.directory,
                checked,
            )
            for index, quantities in sorted(snapshot.selected.items())
        ]

    @staticmethod
    def _document(records: list[dict]) -> dict:
        return {
            "snapshot_version": SNAPSHOT_VERSION,
            "kind": "provided_quantities",
            "candidate_scope": "reference_only",
            "records": records,
        }

    def catalog_with(self, initial: EvidenceCatalog) -> EvidenceCatalog:
        """Combine only current projections, retaining verified, unchanged job catalogs."""
        catalogs = [initial]
        for path, snapshot in self._snapshots.items():
            if snapshot.selected:
                if snapshot.catalog is None:
                    records = self._records(path, snapshot, self._verified_assets)
                    snapshot.catalog = snapshot.reader.read(self._document(records), self.directory)
                catalogs.append(snapshot.catalog)
        return EvidenceCatalog.combine(tuple(catalogs))

    def document(self) -> dict:
        """Verify each selected original again before publishing the combined snapshot."""
        checked: dict[Path, str] = {}
        return self._document(
            [
                record
                for path, snapshot in self._snapshots.items()
                for record in self._records(path, snapshot, checked)
            ]
        )


def _matching_records(snapshot: _Snapshot, quantity: str, attempt: DataAttempt) -> list[int]:
    if not attempt.records or any(index >= len(snapshot.records) for index in attempt.records):
        raise ValueError(f"produced output has no declared snapshot record: {attempt.output}")
    indices = []
    for index in attempt.records:
        record = snapshot.records[index]
        if not _bound_target(record, attempt):
            raise ValueError(
                f"produced snapshot record identifies a different target: {attempt.request.target}"
            )
        if _bound_quantity(record, quantity, attempt.request):
            indices.append(index)
    return indices


def _declared_target(record: dict) -> str | None:
    if record.get("reaction"):
        reaction = parse_reaction_record(record)
        return reaction_record_candidate(reaction).id if reaction is not None else None
    state = declared_state_target(str(record.get("species", "")), record)
    return physical_state_id(state.id) if state is not None else None


def _bound_target(record: dict, attempt: DataAttempt) -> bool:
    identified = physical_state_id(attempt.identified_target or attempt.request.target)
    if _declared_target(record) != identified:
        return False
    if identified == physical_state_id(attempt.request.target):
        return True
    # A provider can identify the requested physical state's graph. The
    # association may only refine its unassigned structure.
    target = parse_state_id(attempt.request.target)
    resolved = parse_state_id(identified)
    if target is None or resolved is None:
        return False
    written = physical_state_key(target)
    bound = physical_state_key(resolved)
    return written._replace(structure=bound.structure) == bound and written.structure in {
        None,
        bound.structure,
    }


def _bound_quantity(record: dict, quantity: str, request: DataRequest) -> bool:
    """Keep legal source alternatives while excluding a different named quantity target."""
    if quantity not in record_quantities(record, ""):
        raise ValueError(f"produced snapshot record does not declare {quantity}")
    offered = (
        record
        if record.get("property") == quantity
        else record.get("properties", {}).get(quantity)
        or record.get("energy_properties", {}).get(quantity)
        or {}
    )
    definition = offered.get("definition")
    if (
        definition is not None
        and request.definition is not None
        and definition != request.definition
    ):
        return False
    if (
        request.reference
        and (reference := normalized_formation_reference(offered.get("formation_reference")))
        and any(
            getattr(reference, name) not in {None, value}
            for name, value in request.reference.items()
        )
    ):
        return False
    if quantity in STANDARD_REACTION_DEFINITIONS and not _standard_point_matches(offered, request):
        return False
    related = offered.get("related_state")
    return (
        related is None
        or request.related_state is None
        or state_reference_id(related) == state_reference_id(request.related_state)
    )


def _standard_point_matches(offered: dict, request: DataRequest) -> bool:
    """The declared standard reaction scalar belongs to one temperature and pressure."""
    point = offered.get("reaction_conditions", {})
    return all(
        normalized_number(point.get(name), f"reaction_conditions.{name}") in {None, value}
        for name, key in (
            ("temperature_K", "gas_temperature_K"),
            ("standard_pressure_Pa", "thermochemistry_standard_pressure_Pa"),
        )
        if (value := request.conditions.get(key)) is not None
    )


def _project(original: dict, source: dict, quantities: set[str]) -> dict:
    """Preserve source declarations and validity, exposing only the selected claims."""
    provenance, declaration = source_information(
        original, source, native_record_id=original.get("record_id")
    )
    declared_source = original.get("source") or {}
    if isinstance(declared_source, str):
        declared_source = {"citation": declared_source}
    record = original | {
        "source": source | declared_source,
        "source_declaration": declaration,
        "provenance": asdict(provenance),
        "candidate_scope": "reference_only",
        "review_scope": sorted(quantities.intersection(original.get("review_scope", ()))),
    }
    if original.get("reaction"):
        remove_reaction_dataset(record)
    for section in ("properties", "energy_properties"):
        if section in original:
            record[section] = {
                name: prop for name, prop in original[section].items() if name in quantities
            }
    if "property" in original and original["property"] not in quantities:
        shared = {
            "source",
            "provenance",
            "source_declaration",
            "method",
            "status",
            "tier",
            "review_scope",
        }
        for name in {field.name for field in fields(Property)} - shared | {"property"}:
            record.pop(name, None)
    for claim, names in {
        "thermochemical_model": ("thermo",),
        "state_existence": ("existence", "existence_source"),
        "state_membership_complete": ("members",),
        "lifetime_s": ("lifetime_s",),
        "channel_assertion": ("transformation",),
    }.items():
        if claim not in quantities:
            for name in names:
                record.pop(name, None)
    return record
