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
from acquire.sources import SourceCapabilities, capabilities, load_adapter, supports
from reactgen.chemistry import declared_state_target
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.output import require_empty_output
from reactgen.scientific_assets import ScientificAsset


def _select_requests(
    source: str, capability: SourceCapabilities, requests: tuple[DataRequest, ...], inputs: dict
) -> tuple[tuple[DataRequest, ...], tuple[DataAttempt, ...], tuple[DataAttempt, ...]]:
    targets_in_scope = targets.target_scope(inputs)
    active, excluded, unsupported = [], [], []
    for request in requests:
        if request.quantity not in capability.quantities or (
            not capability.bulk and not supports(source, request, inputs)
        ):
            unsupported.append(
                DataAttempt(request, "not_supported", "source does not supply this request", source)
            )
        elif targets_in_scope is not None and canonical(request.target) not in targets_in_scope:
            excluded.append(
                DataAttempt(
                    request, "not_supported", "target outside the specified species", source
                )
            )
        else:
            active.append(request)
    return tuple(active), tuple(excluded), tuple(unsupported)


def prepare_jobs(
    source: str, requests: tuple[DataRequest, ...], inputs: dict
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    """Prepare explicit quantity lookups; bulk imports use the independent API."""
    capability = capabilities(source)
    if capability is None:
        raise ValueError(f"no executable source adapter: {source}")
    if capability.bulk:
        raise ValueError(f"{source} is a bulk import; acquire a snapshot and add it to evidence")
    inputs = validate_inputs(source, inputs, one_per_target=True)
    active, excluded, unsupported = _select_requests(source, capability, requests, inputs)
    blocked = excluded + unsupported
    if not active:
        return (), blocked
    groups: dict[str, list[DataRequest]] = {}
    for request in active:
        groups.setdefault(canonical(request.target), []).append(request)
    entries = {targets.input_target(entry): entry for entry in targets.items(inputs, active)}
    fields = load_adapter(source).FILE_FIELDS - {"species"}
    declared_inputs = {
        key: str(Path(value).resolve()) if key in fields else value
        for key, value in inputs.items()
        if key not in {"species", "queries"}
    }
    local_inputs, _ = _capture_file_inputs(declared_inputs, fields)
    jobs = []
    for target, group in groups.items():
        entry = entries.get(target, {"id": target})
        declared = dict(declared_inputs)
        if source == "asd" and "assign" in declared:
            from acquire.asd import level_assignments

            declared["assign"] = [[target, level_assignments(declared["assign"])[target]]]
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
    return tuple(jobs), blocked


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

    Species can be an inline list, a current analysis result, or a YAML path. Adapter
    options retain their existing meanings; a source route never supplies a
    missing physical identity or changes the qualification of a declaration.
    """
    if not isinstance(source, str) or not source.strip() or not isinstance(inputs, dict):
        raise ValueError("acquisition requires a source name and an input mapping")
    out = Path(out)
    require_empty_output(out)
    capability = capabilities(source)
    if capability is None:
        raise ValueError(f"no executable source adapter: {source}")
    inputs = validate_inputs(source, inputs)
    active, excluded, unsupported = _select_requests(source, capability, requests, inputs)
    if requests and not active:
        return finish(out, source, Acquired(), excluded + unsupported)
    if source == "asd" and "assign" in inputs and active:
        from acquire.asd import level_assignments

        rows = level_assignments(inputs["assign"])
        inputs = inputs | {
            "assign": [
                [target, rows[target]] for target in sorted({canonical(r.target) for r in active})
            ]
        }
    data = load_adapter(source).acquire(inputs, active, Path(out))
    # A permitted lookup can identify a more specific physical target (e.g.
    # the molecular graph). Bind that declaration without another source query.
    for item in excluded:
        data.failures.setdefault((item.request.target, None), (item.status, item.reason))
    wanted = active + tuple(item.request for item in excluded) or _default_requests(
        source, data, capability.quantities
    )
    attempts = _production_outcomes(wanted, source, data) + unsupported
    return finish(Path(out), source, data, attempts)


def _record_target(record: dict) -> str | None:
    if record.get("species"):
        state = declared_state_target(record["species"], record)
        return canonical(state.id) if state is not None else None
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


def validate_inputs(adapter: str, inputs: dict, *, one_per_target: bool = False) -> dict:
    """Bind declared option values before deciding which physical requests an adapter can serve."""
    module = load_adapter(adapter)
    if not isinstance(inputs, dict):
        raise ValueError(f"{adapter}: acquisition inputs must be a mapping")
    if unknown := set(inputs) - module.INPUT_FIELDS:
        raise ValueError(
            f"{adapter}: unsupported acquisition inputs: {', '.join(sorted(map(str, unknown)))}"
        )
    for field in (module.FILE_FIELDS - {"species"}) & inputs.keys():
        if not isinstance(inputs[field], str | Path) or not str(inputs[field]).strip():
            raise ValueError(f"{adapter}: {field} must be a nonempty file path")
    if "citation" in inputs and (
        not isinstance(inputs["citation"], str) or not inputs["citation"].strip()
    ):
        raise ValueError(f"{adapter}: citation must be nonempty text")
    if adapter == "asd":
        from acquire.asd import validate_level_scope

        validate_level_scope(inputs)
    return targets.lookup_inputs(inputs, one_per_target=one_per_target)


def bind_inputs(source: str, inputs: dict, base: Path) -> dict:
    fields = load_adapter(source).FILE_FIELDS
    bound = {
        key: str((base / value).resolve())
        if key in fields and isinstance(value, str | Path) and str(value).strip()
        else value
        for key, value in inputs.items()
    }
    bound = validate_inputs(source, bound, one_per_target=True)
    for field in sorted((fields - {"species"}) & bound.keys()):
        if not Path(bound[field]).is_file():
            raise ValueError(f"{source}: {field} must reference an existing file: {bound[field]}")
    if source == "webbook":
        from acquire import webbook

        # Every URL needs a native identifier. A query map is the complete
        # lookup domain, including when a method applies to several states.
        if "queries" in bound:
            bound["species"] = [
                {"id": state, "query": query} for state, query in bound.pop("queries").items()
            ]
        if not bound.get("species"):
            raise ValueError("supply a CAS number or WebBook ID for each target in inputs.species")
        for entry in bound["species"]:
            webbook.url(entry.get("query") or entry["id"])
    return bound
