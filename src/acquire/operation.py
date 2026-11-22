"""Explicit acquisition operations shared by the CLI and configured workflows.

Produced means a source declaration was obtained, not that it was reviewed or
applicable to a model. Every attempted target/quantity is retained separately
from the scientific snapshot, including unsuccessful searches.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from acquire import (
    additivity,
    asd,
    atoms,
    cccbdb,
    chemkin,
    collisiondb,
    download,
    exomol,
    ideal_gas,
    lxcat,
    molecular,
    nasa,
    pubchem,
    targets,
    thermo,
    umist,
    vibration,
    webbook,
)
from acquire.results import Acquired, canonical, finish, record_quantities
from acquire.sources import BULK_SOURCES, CAPABILITIES, canonical_source
from acquire.sources import supports as supports
from reactgen.chemistry import declared_state_target
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.evidence import reaction_record_candidate, snapshot_reaction


def prepare_jobs(
    source: str, requests: tuple[DataRequest, ...], inputs: dict
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    """Prepare explicit quantity lookups; bulk imports use the independent API."""
    adapter = canonical_source(source)
    if adapter in BULK_SOURCES:
        raise ValueError(f"{adapter} is a bulk import; acquire a snapshot and add it to evidence")
    if "symbols" in inputs:
        raise ValueError(
            "quantity providers derive atomic targets from requests; use queries for lookup names"
        )
    validate_inputs(adapter, inputs)
    blocked = tuple(
        DataAttempt(request, "not_supported", "source does not supply this request", adapter)
        for request in requests
        if not supports(adapter, request)
    )
    active = tuple(request for request in requests if supports(adapter, request))
    if not active:
        return (), blocked
    entries = {canonical(str(item["id"])): item for item in targets.items(inputs, active)}
    groups: dict[str, list[DataRequest]] = {}
    for request in active:
        groups.setdefault(canonical(request.target), []).append(request)
    jobs = []
    for target, group in groups.items():
        entry = entries.get(target, {"id": target})
        declared = {
            key: value
            for key, value in inputs.items()
            if key not in {"species", "queries", "symbols"}
        }
        declared["species"] = [entry]
        operation = f"acquire.{adapter}"
        payload = {
            "source": adapter,
            "inputs": declared,
            "quantities": sorted({request.quantity for request in group}),
        }
        input_keys = tuple(
            PreparedJob(
                operation,
                payload | {"quantities": [request.quantity]},
                (request,),
                (request.quantity,),
            ).key
            for request in group
        )
        jobs.append(
            PreparedJob(
                operation,
                payload,
                tuple(group),
                tuple(request.quantity for request in group),
                input_keys=input_keys,
            )
        )
    return tuple(jobs), blocked


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    """Produce one explicit outcome per declared output slot."""
    unique = dict(zip(job.outputs, job.requests, strict=True))
    result = run(job.payload["source"], job.payload["inputs"], out, tuple(unique.values()))
    by_request = {attempt.request.key: attempt for attempt in result.attempts}
    attempts = tuple(
        replace(by_request[request.key], output=slot) for slot, request in unique.items()
    )
    return replace(result, attempts=attempts)


def run(source: str, inputs: dict, out: Path, requests: tuple[DataRequest, ...] = ()) -> DataResult:
    """Acquire declared source data and save successful and unsuccessful attempts.

    Species can be an inline list, a result mapping, or a YAML path. Adapter
    options retain their existing meanings; a source route never supplies a
    missing physical identity or changes the qualification of a declaration.
    """
    if not isinstance(source, str) or not source.strip() or not isinstance(inputs, dict):
        raise ValueError("acquisition requires a source name and an input mapping")
    if source == "fetch":
        if set(inputs) != {"source_id", "catalog"}:
            raise ValueError("fetch inputs require exactly source_id and catalog")
        source_id = inputs["source_id"]
        if not isinstance(source_id, str) or not source_id.strip():
            raise ValueError("fetch source_id must be nonempty text")
        if not isinstance(inputs["catalog"], str | Path):
            raise ValueError("fetch catalog must be a file path")
        return download.fetch_file(source_id, Path(inputs["catalog"]), Path(out), requests)
    adapter = canonical_source(source)
    supported = CAPABILITIES.get(adapter, ())
    if not supported:
        if not requests:
            raise ValueError(f"no executable source adapter: {source}")
        return finish(
            Path(out),
            source,
            Acquired(),
            tuple(
                DataAttempt(request, "not_supported", "no executable source adapter", source)
                for request in requests
            ),
        )
    validate_inputs(adapter, inputs)
    unsupported = tuple(
        DataAttempt(r, "not_supported", "source does not provide this quantity", source)
        for r in requests
        if r.quantity not in supported
    )
    active = tuple(r for r in requests if r.quantity in supported)
    if requests and not active:
        return finish(out, source, Acquired(), unsupported)
    data = (
        molecular.acquire_combined(inputs, active, Path(out))
        if adapter == "chemicals"
        else ADAPTERS[adapter].acquire(inputs, active, Path(out))
    )
    wanted = active or _default_requests(adapter, data)
    attempts = _production_outcomes(wanted, source, data) + unsupported
    attempts += data.source_attempts
    return finish(Path(out), source, data, attempts)


def _record_target(record: dict) -> str | None:
    if record.get("species"):
        state = declared_state_target(record["species"], record)
        return canonical(state.id) if state is not None else None
    if record.get("reaction"):
        reaction = snapshot_reaction(record, datasets=())
        return reaction_record_candidate(reaction).id if reaction is not None else None
    return None


def _default_requests(adapter: str, data: Acquired) -> tuple[DataRequest, ...]:
    found = {
        (str(_record_target(record) or record.get("species") or adapter), quantity)
        for record in data.records
        for quantity in record_quantities(record, data.kind)
    }
    defaults = ("identity",) if adapter == "pubchem" else CAPABILITIES[adapter]
    for target in data.targets:
        for quantity in defaults:
            found.add((canonical(target), quantity))
    return tuple(DataRequest(target, quantity) for target, quantity in sorted(found))


def _production_outcomes(
    requests: tuple[DataRequest, ...], source: str, data: Acquired
) -> tuple[DataAttempt, ...]:
    """Project declared bindings once, retaining each complete request."""
    declarations: dict[tuple[str, str], set[str]] = {}
    for record in data.records:
        actual = _record_target(record)
        if actual is None:
            continue
        subjects = {actual}
        if (origin := data.origins.get(id(record))) is not None:
            subjects.add(origin)
        for subject in subjects:
            for quantity in record_quantities(record, data.kind):
                declarations.setdefault((subject, quantity), set()).add(actual)
    failures = {
        (canonical(target), quantity): issue for (target, quantity), issue in data.failures.items()
    }
    identities = {canonical(target) for target in data.identities}
    results = []
    for request in requests:
        target = canonical(request.target)
        matches = declarations.get((target, request.quantity), set())
        identified = next(iter(matches)) if len(matches) == 1 else None
        if len(matches) > 1:
            status, reason = (
                "identity_unresolved",
                "the source produced more than one distinct physical target",
            )
        elif (target, request.quantity) in failures:
            status, reason = failures[target, request.quantity]
        elif matches or (request.quantity == "identity" and target in identities):
            status, reason = "produced", ""
        else:
            status, reason = failures.get(
                (target, None), ("not_found", "no matching declaration in the queried source")
            )
        results.append(
            DataAttempt(
                request,
                status,
                reason,
                source,
                identified_target=identified if identified != request.target else None,
            )
        )
    return tuple(results)


ADAPTERS = {
    "lxcat": lxcat,
    "collisiondb": collisiondb,
    "umist": umist,
    "chemkin": chemkin,
    "atoms": atoms,
    "asd": asd,
    "exomol": exomol,
    "pubchem": pubchem,
    "chemicals": molecular,
    "molecular": molecular,
    "thermo": thermo,
    "nasa": nasa,
    "additivity": additivity,
    "webbook": webbook,
    "cccbdb": cccbdb,
    "idealgas": ideal_gas,
    "vibration": vibration,
}


def validate_inputs(adapter: str, inputs: dict) -> None:
    if adapter not in ADAPTERS:
        return
    if unknown := set(inputs) - ADAPTERS[adapter].INPUT_FIELDS:
        raise ValueError(f"{adapter}: unsupported acquisition inputs: {', '.join(sorted(unknown))}")


def bind_inputs(source: str, inputs: dict, base: Path) -> dict:
    adapter = canonical_source(source)
    return {
        key: str((base / value).resolve())
        if key in ADAPTERS[adapter].FILE_FIELDS and isinstance(value, str)
        else value
        for key, value in inputs.items()
    }
