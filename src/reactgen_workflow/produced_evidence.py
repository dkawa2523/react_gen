"""Limit automatic analysis evidence to declared outputs of bound provider jobs."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields
from hashlib import sha256
from pathlib import Path

from acquire.results import record_quantities
from reactgen import SNAPSHOT_VERSION, yamlio
from reactgen.chemistry import declared_state_target, parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, source_quantity
from reactgen.evidence import reaction_record_candidate, snapshot_reaction
from reactgen.records import (
    STANDARD_REACTION_DEFINITIONS,
    Property,
    normalized_formation_reference,
    normalized_number,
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


class ProducedEvidence:
    """Retain captured declarations and the quantities authorized by complete requests."""

    def __init__(self, directory: Path) -> None:
        self.directory = directory.resolve()
        self._snapshots: dict[Path, _Snapshot] = {}
        self._verified_assets: dict[Path, str] = {}

    def add(self, result: DataResult, expected_sha256: str | None) -> bool:
        attempts = tuple(
            attempt
            for attempt in result.attempts
            if attempt.status == "produced" and attempt.quantity != "identity"
        )
        if not attempts:
            return False
        if "snapshot" not in result.artifacts or not expected_sha256:
            raise ValueError("a produced quantity requires a published snapshot")
        path = result.artifacts["snapshot"].resolve()
        captured = self._capture(path, expected_sha256)
        changed = False
        for attempt in attempts:
            quantity = source_quantity(attempt.quantity)
            if not attempt.records or any(
                index >= len(captured.records) for index in attempt.records
            ):
                raise ValueError(
                    f"produced output has no declared snapshot record: {attempt.output}"
                )
            for index in attempt.records:
                record = captured.records[index]
                if not _bound_target(record, attempt):
                    raise ValueError(
                        f"produced snapshot record identifies a different target: {attempt.target}"
                    )
                if not _bound_quantity(record, quantity, attempt.request):
                    continue
                selected = captured.selected.setdefault(index, set())
                changed |= quantity not in selected
                selected.add(quantity)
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

    def document(self, *, recheck_originals: bool = False) -> dict:
        checked = {} if recheck_originals else self._verified_assets
        return {
            "snapshot_version": SNAPSHOT_VERSION,
            "kind": "provided_quantities",
            "candidate_scope": "reference_only",
            "records": [
                rebase_scientific_record(
                    _project(snapshot.records[index], snapshot.source, quantities),
                    path.parent,
                    self.directory,
                    checked,
                )
                for path, snapshot in self._snapshots.items()
                for index, quantities in sorted(snapshot.selected.items())
            ],
        }


def _declared_target(record: dict) -> str | None:
    if record.get("reaction"):
        reaction = snapshot_reaction(record)
        return reaction_record_candidate(reaction).id if reaction is not None else None
    state = declared_state_target(str(record.get("species", "")), record)
    return physical_state_id(state.id) if state is not None else None


def _bound_target(record: dict, attempt: DataAttempt) -> bool:
    identified = physical_state_id(attempt.identified_target or attempt.target)
    if _declared_target(record) != identified:
        return False
    if identified == physical_state_id(attempt.target):
        return True
    # A provider can identify the requested physical state's graph. The
    # association may only refine its unassigned structure.
    target = parse_state_id(attempt.target)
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
