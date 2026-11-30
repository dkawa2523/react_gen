"""Resolve one set of scientific requirements through ordered providers."""

from __future__ import annotations

import os
import tempfile
from dataclasses import asdict, dataclass
from hashlib import sha256
from pathlib import Path

from acquire import http
from acquire.operation import execute_job as acquire_job
from acquire.operation import prepare_jobs as prepare_acquisition
from acquire.sources import supports as acquisition_supports
from reactgen import RUN_MANIFEST_VERSION, adopt, export, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.evidence import EvidenceCatalog
from reactgen.output import require_empty_output
from reactgen.selection import NUMERICAL_QUANTITIES
from reactgen.structure import physical_state_id
from reactgen.views import view
from reactgen_compute.operations import CalculationProcessError as CalculationProcessError
from reactgen_compute.resolver import execute_job as calculate_job
from reactgen_compute.resolver import prepare_jobs as prepare_calculation
from reactgen_compute.resolver import supports as calculation_supports
from reactgen_workflow import work
from reactgen_workflow.config import Config, Provider
from reactgen_workflow.produced_evidence import ProducedEvidence


@dataclass(frozen=True)
class RunResult:
    directory: Path
    report: dict

    @property
    def complete(self) -> bool:
        return self.report["status"] == "complete"


def run(config: Config) -> RunResult:
    """Supply quantities, preserve source records, then publish one evaluated result."""
    _fresh_output(config)
    initial = EvidenceCatalog.load_paths(config.evidence)
    current = work.evaluate(config, initial)
    supplied = ProducedEvidence(config.output)
    config.output.mkdir(parents=True, exist_ok=True)
    report = _initial_report(config, current)
    coverage: dict[tuple[str, str], DataAttempt] = {}
    try:
        with http.session():
            current = _resolve(config, initial, supplied, current, coverage, report)
        _finish(config, current, report, coverage, supplied)
    except Exception as error:
        # This boundary records an operation failure and re-raises it. It never
        # converts an implementation error into missing scientific evidence.
        partial = isinstance(error, export.PartialOutputError)
        report.update(status="incomplete" if partial else "failed", error=str(error))
        if report["providers"] and report["providers"][-1]["status"] == "running":
            report["providers"][-1].update(status="failed", reason=str(error))
        manifest = config.output / "run.yaml"
        try:
            _save(manifest, report)
        except OSError as manifest_error:
            if partial:
                raise export.PartialOutputError(
                    f"{error}; cannot publish run manifest at {manifest}: {manifest_error}"
                ) from error
            raise
        raise
    return RunResult(config.output, report)


def _resolve(
    config: Config,
    initial: EvidenceCatalog,
    supplied: ProducedEvidence,
    current: work.Work,
    coverage: dict[tuple[str, str], DataAttempt],
    report: dict,
) -> work.Work:
    executions: dict[tuple[str, str], tuple[DataResult, str | None]] = {}
    attempted: dict[tuple[str, str], str] = {}
    pending: dict[tuple[str, str], dict] = {}
    while True:
        changed = False
        for provider in config.providers:
            if not provider.enabled:
                continue
            requested = work.needed(current, always=provider.when == "always")
            if not requested:
                continue
            requests = tuple(request for request in requested if _supports(provider, request))
            unsupported = tuple(
                DataAttempt(
                    request,
                    "not_supported",
                    (
                        "match collision datasets to the saved physical result separately; "
                        "numerical matching does not update physical-analysis evidence"
                        if request.quantity in NUMERICAL_QUANTITIES
                        else "provider does not supply this physical target and quantity"
                    ),
                    provider.source or provider.operation,
                )
                for request in requested
                if not _supports(provider, request)
            )
            jobs, blocked = (
                _prepare_pending(provider, requests, current, attempted) if requests else ((), ())
            )
            for attempt in (*unsupported, *blocked):
                coverage[provider.id, attempt.request.key] = attempt
                pending[provider.id, attempt.request.key] = {
                    "id": provider.id,
                    "operation": provider.operation,
                    "when": provider.when,
                    "status": "blocked",
                    "attempts": [attempt.document()],
                }
            for job in jobs:
                identifier = provider.id, job.key
                if identifier not in executions:
                    executions[identifier] = _produce(config, provider, job, report)
                produced, digest = executions[identifier]
                result = produced.bind(job)
                evaluated = _refresh(config, initial, supplied, current, result, digest)
                changed |= evaluated is not current
                current = evaluated
                for attempt in result.attempts:
                    coverage[provider.id, attempt.request.key] = attempt
                    pending.pop((provider.id, attempt.request.key), None)
                    report["coverage"].setdefault(provider.id, {})[attempt.request.key] = {
                        "request": attempt.request.document(),
                        "job": job.key,
                        "output": attempt.output,
                    }
                attempted.update(
                    ((provider.id, request.key), input_key)
                    for request, input_key in zip(job.requests, job.input_keys, strict=True)
                )
                _save(config.output / "run.yaml", report)
        if not changed:
            report["preparation"] = _current_preparation(config, current, pending, coverage)
            return current


def _refresh(
    config: Config,
    initial: EvidenceCatalog,
    supplied: ProducedEvidence,
    current: work.Work,
    result: DataResult,
    digest: str | None,
) -> work.Work:
    if not supplied.add(result, digest):
        return current
    delta = EvidenceCatalog.from_snapshot(supplied.document(), config.output)
    catalog = EvidenceCatalog.combine((initial, delta))
    return (
        work.evaluate(config, catalog)
        if catalog.fingerprint != current.catalog.fingerprint
        else current
    )


def _current_preparation(
    config: Config,
    current: work.Work,
    pending: dict[tuple[str, str], dict],
    coverage: dict[tuple[str, str], DataAttempt],
) -> list[dict]:
    """Keep only outstanding data work or an independently required operation."""
    requests = current.requests | current.forced_requests
    providers = {provider.id: provider for provider in config.providers}
    preparation = []
    for (provider_id, key), row in pending.items():
        if key not in requests:
            continue
        provider = providers[provider_id]
        if current.analysis.quantity_results[key].status in {"available", "not_applicable"} and (
            not _forced_execution_required(provider, requests[key], coverage)
        ):
            continue
        preparation.append(row)
    return preparation


def _forced_execution_required(
    provider: Provider, request: DataRequest, coverage: dict[tuple[str, str], DataAttempt]
) -> bool:
    """An operation's authoritative outcome refines its coarse dispatch capability."""
    if not provider.enabled or provider.when != "always":
        return False
    attempt = coverage.get((provider.id, request.key))
    return attempt is None or attempt.status != "not_supported"


def _prepare_pending(
    provider: Provider,
    requests: tuple[DataRequest, ...],
    current: work.Work,
    attempted: dict[tuple[str, str], str],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    jobs, blocked = _prepare(provider, requests, current)
    declared = {request.key for job in jobs for request in job.requests}
    pending = {
        request.key
        for job in jobs
        for request, input_key in zip(job.requests, job.input_keys, strict=True)
        if attempted.get((provider.id, request.key)) != input_key
    }
    if pending == declared:
        return jobs, blocked
    # Rebuild a shared batch using only requests whose scientific inputs have
    # not been executed. A partial failure is not an instruction to recompute
    # the same failed endpoint in a smaller batch.
    remaining = tuple(request for request in requests if request.key in pending)
    fresh, unavailable = _prepare(provider, remaining, current) if remaining else ((), ())
    return fresh, (*blocked, *unavailable)


def _prepare(
    provider: Provider, requests: tuple[DataRequest, ...], current: work.Work
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    if provider.operation == "acquire":
        inputs = dict(provider.inputs)
        if isinstance(inputs.get("queries"), dict):
            aliases = current.analysis.target_aliases
            queries: dict[str, str] = {}
            for key, value in inputs["queries"].items():
                state = parse_state_id(key) if isinstance(key, str) else None
                target = state.id if state is not None else key
                target = aliases.get(target, target)
                if target in queries and queries[target] != value:
                    raise ValueError(f"conflicting queries for the same physical target: {target}")
                queries[target] = value
            inputs["queries"] = queries
        return prepare_acquisition(provider.source or "", requests, inputs)
    return prepare_calculation(
        provider.operation.removeprefix("compute."),
        requests,
        _calculation_inputs(provider.inputs, current),
        provider.resources,
        candidates=current.analysis.candidates.reactions,
    )


def _supports(provider: Provider, request: DataRequest) -> bool:
    # This loop enriches physical knowledge and re-analyzes it. Collision
    # datasets belong to the subsequent matching step: merging them here can
    # change candidates or energy claims through their parent declarations.
    if request.quantity in NUMERICAL_QUANTITIES:
        return False
    if provider.operation == "acquire":
        return acquisition_supports(provider.source or "", request)
    return calculation_supports(
        provider.operation.removeprefix("compute."),
        request,
    )


def _produce(
    config: Config, provider: Provider, job: PreparedJob, report: dict
) -> tuple[DataResult, str | None]:
    number = 1 + sum(row["id"] == provider.id for row in report["providers"])
    directory = config.output / "providers" / provider.id / str(number)
    row = {
        "id": provider.id,
        "operation": provider.operation,
        "when": provider.when,
        "status": "running",
        "job": job.document(),
    }
    report["providers"].append(row)
    _save(config.output / "run.yaml", report)
    execute = acquire_job if provider.operation == "acquire" else calculate_job
    result = execute(job, directory)
    bound = result.bind(job)
    row["attempts"] = [attempt.document() for attempt in bound.attempts]
    artifacts = {name: _artifact(path, config.output) for name, path in result.artifacts.items()}
    row["artifacts"] = artifacts
    row["status"] = result.status
    return result, artifacts.get("snapshot", {}).get("sha256")


def _calculation_inputs(inputs: dict, current: work.Work) -> dict:
    """Bind declared calculation inputs to the same physical IDs as the analysis."""
    aliases = current.analysis.target_aliases
    result = dict(inputs)
    states = inputs.get("states")
    if isinstance(states, dict):
        bound = {}
        references = {
            outcome["identified_target"]: outcome["record_refs"]
            for outcome in current.analysis.structure_resolutions.values()
            if outcome["status"] == "available"
        }
        for written, value in states.items():
            state = parse_state_id(written) if isinstance(written, str) else None
            identifier = aliases.get(state.id, state.id) if state is not None else written
            if identifier in bound:
                raise ValueError(
                    f"duplicate calculation state after structure binding: {identifier}"
                )
            if isinstance(value, dict) and isinstance(value.get("initial_geometry"), dict):
                refs = references.get(physical_state_id(identifier), ())
                if refs:
                    value = value | {
                        "initial_geometry": value["initial_geometry"]
                        | {"structure_record": refs[0]}
                    }
            bound[identifier] = value
        result["states"] = bound
    if isinstance(inputs.get("paths"), dict):
        paths = {}
        for key, value in inputs["paths"].items():
            identifier = aliases.get(key, key)
            if identifier in paths:
                raise ValueError(
                    f"duplicate calculation path after structure binding: {identifier}"
                )
            paths[identifier] = value
        result["paths"] = paths
    return result


def _persist(registry: Path, snapshot: Path, digest: str, row: dict) -> None:
    try:
        registry.mkdir(parents=True, exist_ok=True)
        adoption = adopt.adopt(snapshot, registry, expected_sha256=digest)
    except adopt.AdoptionRecoveryError as error:
        row.update(status="recovery_required", reason=str(error))
        raise
    except (OSError, adopt.AdoptionConflict) as error:
        row.update(status="failed", reason=str(error))
    else:
        row.update(status="incomplete" if adoption.unplaced else "completed", **asdict(adoption))


def _fresh_output(config: Config) -> None:
    output = config.output
    require_empty_output(output)
    for source in (config.path, *config.evidence, *config.input_files):
        if source == output or output in source.parents:
            raise ValueError("run output cannot contain its inputs")
    if config.persist is not None and (
        config.persist == output or output in config.persist.parents
    ):
        raise ValueError("persistent records must be stored outside the disposable run directory")


def _initial_report(config: Config, current: work.Work) -> dict:
    original = config.output / "config.yaml"
    original.write_bytes(config.raw)
    inputs = []
    for index, (source, raw) in enumerate(config.input_files.items(), 1):
        path = config.output / "inputs" / str(index) / source.name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        inputs.append({"source": str(source), **_artifact(path, config.output)})
    return {
        "format": RUN_MANIFEST_VERSION,
        "status": "running",
        "config": _artifact(original, config.output),
        "inputs": inputs,
        "evidence": [str(path) for path in config.evidence],
        "evidence_inputs": [item.document() for item in current.catalog.input_files],
        "initial_evidence_fingerprint": current.catalog.fingerprint,
        "providers": [],
        "coverage": {},
        "persistence": [],
    }


def _finish(
    config: Config,
    current: work.Work,
    report: dict,
    coverage: dict[tuple[str, str], DataAttempt],
    supplied: ProducedEvidence,
) -> None:
    canonical = config.output / "result" / "result.yaml"
    publication_error = None
    try:
        payload = export.write(canonical.parent, current.analysis)
    except export.PartialOutputError as error:
        publication_error = error
    try:
        report["artifacts"] = {"result": _artifact(canonical, config.output)}
        persistence: dict = {"registry": str(config.persist), "status": "pending"}
        if config.persist is not None and supplied.has_records:
            report["persistence"].append(persistence)
        _finish_report(config, current, report, coverage)
        if supplied.has_records:
            snapshot = config.output / "evidence-supplement.yaml"
            digest = _publish_supplement(snapshot, supplied)
            report["artifacts"]["supplement"] = {"path": snapshot.name, "sha256": digest}
            if config.persist is not None:
                _persist(config.persist, snapshot, digest, persistence)
                _finish_report(config, current, report, coverage)
        if publication_error is not None:
            raise publication_error
        _write_views(config, payload)
        _save(config.output / "run.yaml", report)
    except OSError as error:
        for row in report["persistence"]:
            if row["status"] == "pending":
                row.update(status="failed", reason=str(error))
        raise export.PartialOutputError(
            f"canonical result saved at {canonical}; run outputs incomplete: {error}"
        ) from error


def _publish_supplement(snapshot: Path, supplied: ProducedEvidence) -> str:
    try:
        document = supplied.document(recheck_originals=True)
    except ValueError as error:
        raise OSError(f"cannot publish the evidence supplement: {error}") from error
    return _save(snapshot, document)


def _finish_report(
    config: Config,
    current: work.Work,
    report: dict,
    coverage: dict[tuple[str, str], DataAttempt],
) -> None:
    report["final_evidence_fingerprint"] = current.catalog.fingerprint
    report["completion"] = {
        **current.delivery.completion,
        "generation": current.analysis.candidates.complete,
        "persistence": all(row["status"] == "completed" for row in report["persistence"]),
        "forced_providers": all(
            (attempt := coverage.get((provider.id, request.key))) is not None
            and attempt.status == "produced"
            for provider in config.providers
            if provider.enabled and provider.when == "always"
            for request in work.needed(current, always=True)
            if _forced_execution_required(provider, request, coverage)
        ),
    }
    report["status"] = "complete" if all(report["completion"].values()) else "incomplete"


def _write_views(config: Config, payload: dict) -> None:
    for index, options in enumerate(config.views, 1):
        destination = config.output / "views" / str(index)
        if options["kind"] == "dnt":
            export.write_dnt(destination, payload, scope="delivered")
        else:
            query = {key: value for key, value in options.items() if key != "kind"}
            if "seeds" in query:
                query["seeds"] = tuple(query["seeds"])
            view(
                payload,
                destination,
                options["kind"],
                scope="delivered",
                **query,
            )


def _artifact(path: Path, root: Path) -> dict[str, str]:
    path = path.resolve()
    if not path.is_relative_to(root.resolve()):
        raise ValueError(f"provider returned an artifact outside its run: {path}")
    return {
        "path": path.relative_to(root).as_posix(),
        "sha256": sha256(path.read_bytes()).hexdigest(),
    }


def _save(path: Path, document: dict) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    content = yamlio.dump(document, sort_keys=False, allow_unicode=True).encode()
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=path.parent, prefix=".run-", suffix=".tmp", delete=False
        ) as stream:
            temporary = Path(stream.name)
            stream.write(content)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return sha256(content).hexdigest()
