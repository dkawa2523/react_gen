"""Explicit acquisition operations shared by the CLI and configured workflows.

Produced means a source declaration was obtained, not that it was reviewed or
applicable to a model. Every attempted target/quantity is retained separately
from the scientific snapshot, including unsuccessful searches.
"""

from __future__ import annotations

from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from acquire import snapshot, targets
from acquire.results import Acquired, canonical, finish, record_quantities
from acquire.sources import capabilities, load_adapter, supports
from reactgen.chemistry import declared_state_target
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.evidence import reaction_record_candidate, snapshot_reaction
from reactgen.output import require_empty_output
from reactgen.scientific_assets import ScientificAsset


def prepare_jobs(
    source: str, requests: tuple[DataRequest, ...], inputs: dict
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    """Prepare explicit quantity lookups; bulk imports use the independent API."""
    capability = capabilities(source)
    if capability is not None and capability.bulk:
        raise ValueError(f"{source} is a bulk import; acquire a snapshot and add it to evidence")
    validate_inputs(source, inputs)
    blocked = []
    active = []
    for request in requests:
        if supports(source, request):
            active.append(request)
        else:
            blocked.append(
                DataAttempt(request, "not_supported", "source does not supply this request", source)
            )
    if not active:
        return (), tuple(blocked)
    entries = {canonical(str(item["id"])): item for item in targets.items(inputs, tuple(active))}
    fields = load_adapter(source).FILE_FIELDS - {"species"}
    declared_inputs = {
        key: str(Path(value).resolve()) if key in fields else value
        for key, value in inputs.items()
        if key not in {"species", "queries"}
    }
    local_inputs, _ = _capture_file_inputs(declared_inputs, fields)
    groups: dict[str, list[DataRequest]] = {}
    for request in active:
        groups.setdefault(canonical(request.target), []).append(request)
    jobs = []
    for target, group in groups.items():
        entry = entries.get(target, {"id": target})
        declared = dict(declared_inputs)
        declared["species"] = [entry]
        operation = f"acquire.{source}"
        payload = {
            "source": source,
            "inputs": declared,
            "local_inputs": local_inputs,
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
    return tuple(jobs), tuple(blocked)


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    """Produce one explicit outcome per declared output slot."""
    unique = dict(zip(job.outputs, job.requests, strict=True))
    payload = job.payload
    inputs = payload["inputs"]
    fields = load_adapter(payload["source"]).FILE_FIELDS - {"species"}
    local_inputs, contents = _capture_file_inputs(inputs, fields)
    if local_inputs != payload["local_inputs"]:
        raise ValueError("prepared acquisition inputs changed; prepare the operation again")
    # Adapters read only these owned copies. Checking the originals and then
    # passing their paths would allow different bytes to be parsed afterwards.
    with TemporaryDirectory(prefix="reactgen-acquire-") as temporary:
        bound = dict(inputs)
        for field, files in contents.items():
            root = Path(temporary) / field
            for relative, content in files.items():
                destination = root / relative
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(content)
            bound[field] = str(root / Path(inputs[field]).name)
        result = run(payload["source"], bound, out, tuple(unique.values()))
    by_request = {attempt.request.key: attempt for attempt in result.attempts}
    attempts = tuple(
        replace(by_request[request.key], output=slot) for slot, request in unique.items()
    )
    return replace(result, attempts=attempts)


def _capture_file_inputs(
    inputs: dict, fields: frozenset[str]
) -> tuple[dict[str, dict], dict[str, dict[str, bytes]]]:
    """Capture the local primary input and originals actually consumed with it.

    A matching acquisition declaration and its HTTP originals affect source
    meaning as well as values. An absent or unrelated declaration contributes
    no bytes; a later matching declaration therefore changes this identity.
    Species entries have already been projected into the prepared payload.
    """
    references, contents = {}, {}
    for field in sorted(fields & inputs.keys()):
        path = Path(inputs[field]).resolve()
        raw = snapshot.input_acquisition(path)
        pages = snapshot.acquisition_pages(path, raw[1])
        files = {path.name: raw[0]}
        if manifest := raw[1].get("source_manifest"):
            files["acquisition.yaml"] = pages[0][0]
            originals = (
                attempt["acquisition"]["raw_path"]
                for attempt in manifest.get("http_attempts", ())
                if attempt.get("acquisition") is not None
            )
            for written, (content, _) in zip(originals, pages[1:], strict=True):
                relative = (path.parent / written).resolve().relative_to(path.parent).as_posix()
                files[relative] = content
        references[field] = {
            "path": str(path),
            "assets": [
                ScientificAsset(relative, sha256(content).hexdigest()).payload()
                for relative, content in sorted(files.items())
            ],
        }
        contents[field] = files
    return references, contents


def run(source: str, inputs: dict, out: Path, requests: tuple[DataRequest, ...] = ()) -> DataResult:
    """Acquire declared source data and save successful and unsuccessful attempts.

    Species can be an inline list, a result mapping, or a YAML path. Adapter
    options retain their existing meanings; a source route never supplies a
    missing physical identity or changes the qualification of a declaration.
    """
    if not isinstance(source, str) or not source.strip() or not isinstance(inputs, dict):
        raise ValueError("acquisition requires a source name and an input mapping")
    out = Path(out)
    require_empty_output(out)
    if source == "fetch":
        from acquire import download

        if set(inputs) != {"source_id", "catalog"}:
            raise ValueError("fetch inputs require exactly source_id and catalog")
        source_id = inputs["source_id"]
        if not isinstance(source_id, str) or not source_id.strip():
            raise ValueError("fetch source_id must be nonempty text")
        if not isinstance(inputs["catalog"], str | Path):
            raise ValueError("fetch catalog must be a file path")
        return download.fetch_file(source_id, Path(inputs["catalog"]), Path(out), requests)
    capability = capabilities(source)
    if capability is None:
        raise ValueError(f"no executable source adapter: {source}")
    supported = capability.quantities
    validate_inputs(source, inputs)
    unsupported = tuple(
        DataAttempt(r, "not_supported", "source does not provide this quantity", source)
        for r in requests
        if r.quantity not in supported
    )
    active = tuple(r for r in requests if r.quantity in supported)
    if requests and not active:
        return finish(out, source, Acquired(), unsupported)
    data = load_adapter(source).acquire(inputs, active, Path(out))
    wanted = active or _default_requests(source, data, supported)
    attempts = _production_outcomes(wanted, source, data) + unsupported
    return finish(Path(out), source, data, attempts)


def _record_target(record: dict) -> str | None:
    if record.get("species"):
        state = declared_state_target(record["species"], record)
        return canonical(state.id) if state is not None else None
    if record.get("reaction"):
        reaction = snapshot_reaction(record, datasets=())
        return reaction_record_candidate(reaction).id if reaction is not None else None
    return None


def _default_requests(
    adapter: str, data: Acquired, supported: tuple[str, ...]
) -> tuple[DataRequest, ...]:
    found = {
        (str(_record_target(record) or record.get("species") or adapter), quantity)
        for record in data.records
        for quantity in record_quantities(record, data.kind)
    }
    # PubChem identity is a compound-record receipt, including native lookup
    # names. It does not assert a usable model graph; structure_identity is
    # produced and evaluated separately from that source-level outcome.
    defaults = ("identity",) if adapter == "pubchem" else supported
    for target in data.targets:
        for quantity in defaults:
            found.add((canonical(target), quantity))
    return tuple(DataRequest(target, quantity) for target, quantity in sorted(found))


def _production_outcomes(
    requests: tuple[DataRequest, ...], source: str, data: Acquired
) -> tuple[DataAttempt, ...]:
    """Project declared bindings once, retaining each complete request."""
    declarations: dict[tuple[str, str], dict[str, list[int]]] = {}
    for index, record in enumerate(data.records):
        actual = _record_target(record)
        if actual is None:
            continue
        subjects = {actual}
        if (origin := data.origins.get(id(record))) is not None:
            subjects.add(origin)
        for subject in subjects:
            for quantity in record_quantities(record, data.kind):
                declarations.setdefault((subject, quantity), {}).setdefault(actual, []).append(
                    index
                )
    failures = {
        (canonical(target), quantity): issue for (target, quantity), issue in data.failures.items()
    }
    identities = {canonical(target) for target in data.identities}
    results = []
    for request in requests:
        target = canonical(request.target)
        matches = declarations.get((target, request.quantity), {})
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
                records=tuple(matches[identified]) if status == "produced" and identified else (),
            )
        )
    return tuple(results)


def validate_inputs(adapter: str, inputs: dict) -> None:
    if unknown := set(inputs) - load_adapter(adapter).INPUT_FIELDS:
        raise ValueError(f"{adapter}: unsupported acquisition inputs: {', '.join(sorted(unknown))}")


def bind_inputs(source: str, inputs: dict, base: Path) -> dict:
    fields = load_adapter(source).FILE_FIELDS
    return {
        key: str((base / value).resolve()) if key in fields and isinstance(value, str) else value
        for key, value in inputs.items()
    }
