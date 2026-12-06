"""Source acquisition results, physical request binding, and original-file publication."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from acquire import http, snapshot
from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataResult
from reactgen.structure import physical_state_id


@dataclass
class Acquired:
    kind: str = "state_property"
    source: dict = field(default_factory=dict)
    records: list[dict] = field(default_factory=list)
    failures: dict[tuple[str, str | None], tuple[str, str]] = field(default_factory=dict)
    targets: list[str] = field(default_factory=list)
    raw: snapshot.RawInput | None = None
    pages: tuple[snapshot.RawInput, ...] = ()
    artifacts: dict[str, Path] = field(default_factory=dict)
    identities: set[str] = field(default_factory=set)
    origins: dict[int, str] = field(default_factory=dict)

    def add(self, records: list[dict], target: str) -> None:
        """Retain the request association at conversion, never parse it from prose."""
        self.records.extend(records)
        self.origins.update((id(record), canonical(target)) for record in records)


def read_thermochemistry_input(adapter: str, inputs: dict) -> tuple[Acquired, bytes]:
    """Read the explicit converter input with its acquisition manifest and originals."""
    file = inputs.get("file")
    if not isinstance(file, str | Path):
        raise ValueError(f"{adapter} requires an explicit local source file")
    path = Path(file)
    raw = snapshot.input_acquisition(path)
    return (
        Acquired(
            kind="state_thermochemistry",
            raw=raw,
            pages=snapshot.acquisition_pages(path, raw[1]),
            source={
                "provider": adapter,
                "source_type": adapter,
                "citation": inputs.get("citation", f"{adapter}; cite the original source records"),
            },
        ),
        raw[0],
    )


def source_issue(
    value: Any, reason: str | None = None, *, default: str = "failed"
) -> tuple[str, str]:
    """Use the outcome assigned at the source boundary, never parse its explanation."""
    return value.attempt_status or default, reason or value.error or "source acquisition failed"


def canonical(target: str) -> str:
    state = parse_state_id(target)
    return physical_state_id(state.id) if state is not None else target


def record_quantities(record: dict, kind: str) -> set[str]:
    found = {
        name
        for collection in ("properties", "energy_properties")
        for name, prop in record.get(collection, {}).items()
        if isinstance(prop, dict) and prop.get("value") is not None
    }
    if record.get("property") and record.get("value") is not None:
        found.add(record["property"])
    if record.get("thermo") is not None:
        found.add("thermochemical_model")
    if "structure_identity" in record.get("review_scope", ()):
        found.add("structure_identity")
    if record.get("term") and "electronic_state_assignment" in record.get("review_scope", ()):
        found.add("electronic_state_assignment")
    if record.get("reaction"):
        found.add(record.get("kind", kind))
    return found


def http_originals(
    transfers: tuple[http.Response, ...],
    provider: str,
    originals: tuple[snapshot.RawInput, ...] = (),
) -> tuple[tuple[snapshot.RawInput, ...], list[dict]]:
    """Point each HTTP attempt at an existing original or stage its additional bytes once."""
    stored = dict(originals)
    pages: list[snapshot.RawInput] = []
    attempts = []
    for transfer in transfers:
        for attempt in transfer.attempts:
            entry = attempt.document()
            if attempt.body is not None:
                location = stored.get(attempt.body)
                if location is None:
                    raw, location = snapshot.raw_input("http-response.bin", attempt.body)
                    pages.append((raw, location))
                    stored[raw] = location
                acquisition = {key: location[key] for key in ("input_name", "raw_path", "sha256")}
                acquisition["source_manifest"] = {
                    "provider": provider,
                    "requested_url": attempt.url,
                    "final_url": attempt.final_url or attempt.url,
                    "retrieved_at": attempt.started_at,
                    "file": location["input_name"],
                    "sha256": acquisition["sha256"],
                    "http_status": attempt.status,
                }
                entry["acquisition"] = acquisition
            attempts.append(entry)
    return tuple(pages), attempts


def finish(out: Path, source: str, data: Acquired, attempts: tuple[DataAttempt, ...]) -> DataResult:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    artifacts = dict(data.artifacts)
    artifacts["snapshot"] = snapshot.write(
        out,
        data.kind,
        data.source or {"provider": source},
        data.records,
        input_data=data.raw,
        raw_pages=data.pages,
    )
    path = out / "attempts.yaml"
    path.write_text(
        yamlio.dump(
            {
                "source": source,
                "attempts": [item.document() for item in attempts],
            },
            sort_keys=False,
            allow_unicode=True,
        ),
        encoding="utf-8",
    )
    artifacts["attempts"] = path
    return DataResult(
        artifacts,
        attempts,
        "failed" if any(item.status == "failed" for item in attempts) else "completed",
    )
