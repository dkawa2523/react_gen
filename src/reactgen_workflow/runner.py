"""Resolve one set of scientific requirements through ordered providers."""

from __future__ import annotations

import os
import tempfile
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
from pathlib import Path

from acquire import http, targets
from acquire.operation import execute_job as acquire_job
from acquire.operation import prepare_jobs as prepare_acquisition
from reactgen import RUN_MANIFEST_VERSION, adopt, export, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    DataAttempt,
    DataRequest,
    DataResult,
    PreparedJob,
    required_operation_satisfied,
)
from reactgen.evidence import EvidenceCatalog
from reactgen.output import require_empty_output
from reactgen.structure import physical_state_id
from reactgen.view_request import ViewSelectionError
from reactgen.views import publish_view
from reactgen_compute.operations import CalculationProcessError as CalculationProcessError
from reactgen_compute.resolver import CompletedOutputs
from reactgen_compute.resolver import execute_job as calculate_job
from reactgen_compute.resolver import prepare_jobs as prepare_calculation
from reactgen_workflow import state_inputs, work
from reactgen_workflow.assessment_methods import AssessmentMethod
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
    executions: dict[tuple[str | None, str], tuple[DataResult, str | None, dict]] = {}
    computed = CompletedOutputs()
    attempted: dict[tuple[str, str], str] = {}
    pending: dict[tuple[str, str], dict] = {}
    used_assignments: set[str] = set()
    groups = _provider_groups(config.providers)
    while True:
        changed = False
        for group in groups:
            provider = group[0]
            assigned = [(r, op) for op in group for r in work.needed(current, op)]
            if not assigned:
                continue
            required_by_owner = {op.id: current.required_requests(op) for op in group}
            owners = {r.key: op for r, op in assigned}
            jobs, blocked = _prepare_pending(
                provider,
                tuple(request for request, _ in assigned),
                current,
                attempted,
                owners,
                computed,
            )
            for attempt in blocked:
                owner = owners[attempt.request.key]
                required = required_by_owner[owner.id]
                coverage[owner.id, attempt.request.key] = attempt
                pending[owner.id, attempt.request.key] = {
                    "id": owner.id,
                    "operation": owner.operation,
                    **_method_origin(owner, required.get(attempt.request.key)),
                    "when": "always" if attempt.request.key in required else owner.when,
                    "status": "blocked",
                    "attempts": [attempt.document()],
                }
            for job in jobs:
                used_assignments.update(state_inputs.used_targets(job))
                identifier = (provider.id if provider.operation == "acquire" else None, job.key)
                cached = executions.get(identifier)
                if cached is None or (
                    provider.operation == "acquire"
                    and set(job.outputs) - {a.output for a in cached[0].attempts}
                ):
                    owner = owners[job.requests[0].key]
                    cached = _produce(config, owner, job, report, required_by_owner[owner.id])
                    executions[identifier] = cached
                    computed.remember(job, cached[0])
                produced, digest, row = cached
                result = produced.bind(job)
                _record_bindings(row, result, owners)
                row["status"] = produced.status
                evaluated = _refresh(config, initial, supplied, current, result, digest, provider)
                changed |= evaluated is not current
                current = evaluated
                for attempt in result.attempts:
                    owner = owners[attempt.request.key]
                    coverage[owner.id, attempt.request.key] = attempt
                    pending.pop((owner.id, attempt.request.key), None)
                    report["coverage"].setdefault(owner.id, {})[attempt.request.key] = {
                        "request": attempt.request.document(),
                        "job": job.key,
                        "output": attempt.output,
                        "required": attempt.request.key in required_by_owner[owner.id],
                    }
                attempted.update(
                    ((owners[request.key].id, request.key), input_key)
                    for request, input_key in zip(job.requests, job.input_keys, strict=True)
                )
                _save(config.output / "run.yaml", report)
        if not changed:
            state_inputs.retain_assignments(used_assignments, current.analysis)
            report["preparation"] = _current_preparation(config, current, pending, coverage)
            return current


def _provider_groups(providers: tuple[Provider, ...]) -> list[list[Provider]]:
    """Pass compatible requested RRHO outputs to the shared endpoint calculation."""
    groups: list[list[Provider]] = []
    for provider in providers:
        if not provider.enabled:
            continue
        if provider.operation == "compute.thermal" and provider.method is not None:
            for group in groups:
                other = group[0]
                if (
                    other.operation == provider.operation
                    and other.method is not None
                    and other.inputs == provider.inputs
                    and other.resources == provider.resources
                ):
                    group.append(provider)
                    break
            else:
                groups.append([provider])
        else:
            groups.append([provider])
    return groups


def _refresh(
    config: Config,
    initial: EvidenceCatalog,
    supplied: ProducedEvidence,
    current: work.Work,
    result: DataResult,
    digest: str | None,
    provider: Provider,
) -> work.Work:
    routed_calculation = provider.method is not None
    if not supplied.add(result, digest, bind_calculation=routed_calculation):
        return current
    catalog = supplied.catalog_with(initial)
    if catalog.fingerprint == current.catalog.fingerprint and not routed_calculation:
        return current
    pins = supplied.calculation_records()
    if not pins:
        return work.evaluate(config, catalog)
    selection = config.case.data_selection
    current_selection = current.analysis.evaluation.data_selection
    if current_selection is None:
        raise ValueError("a configured calculation requires a scientific judgment policy")
    exact = [
        (request, policy)
        for request, policy in selection.requests
        if current.analysis.bind_request(request).key not in pins
    ]
    for request, refs in pins.values():
        policy = current_selection.for_request(request)
        if policy is None or not policy.judge_by:
            raise ValueError("calculation was scheduled without its scientific judgment policy")
        exact.append((request, replace(policy, calculation_records=refs)))
    selection = replace(selection, requests=tuple(exact))
    return work.evaluate(
        replace(config, case=replace(config.case, data_selection=selection)), catalog
    )


def _current_preparation(
    config: Config,
    current: work.Work,
    pending: dict[tuple[str, str], dict],
    coverage: dict[tuple[str, str], DataAttempt],
) -> list[dict]:
    """Keep only outstanding data work or an independently required operation."""
    required = {
        provider.id: current.required_requests(provider)
        for provider in config.providers
        if provider.enabled
    }
    preparation = []
    for (provider_id, key), row in pending.items():
        if key not in current.operation_requests.get(provider_id, {}):
            continue
        attempt = coverage[provider_id, key]
        if attempt.status == "not_supported" and required[provider_id].get(key) is None:
            continue
        if key not in required[provider_id] and current.analysis.quantity_results[key].status in {
            "available",
            "not_applicable",
        }:
            continue
        preparation.append(row)
    return preparation


def _prepare_pending(
    provider: Provider,
    requests: tuple[DataRequest, ...],
    current: work.Work,
    attempted: dict[tuple[str, str], str],
    owners: dict[str, Provider],
    computed: CompletedOutputs,
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    jobs, blocked = _prepare(provider, requests, current)
    reused: dict[PreparedJob, list[tuple[DataRequest, str, str]]] = {}
    while jobs:
        remaining = []
        narrowed = False
        for job in jobs:
            for request, slot, key in zip(job.requests, job.outputs, job.input_keys, strict=True):
                if attempted.get((owners[request.key].id, request.key)) == key:
                    narrowed = True
                elif previous := computed.find(job.operation, key, slot):
                    original, original_slot = previous
                    reused.setdefault(original, []).append((request, original_slot, key))
                    narrowed = True
                else:
                    remaining.append(request)
        if not narrowed:
            break
        # Preparing the residual batch keeps completed and failed calculations
        # out of its endpoint inputs. A state point can also become independent
        # when its enclosing reaction was removed from this batch.
        jobs, pending = _prepare(provider, tuple(remaining), current) if remaining else ((), ())
        blocked = (*blocked, *pending)
    bindings = []
    for original, entries in reused.items():
        bindings.append(
            PreparedJob(
                original.operation,
                original.payload,
                tuple(r for r, _, _ in entries),
                tuple(slot for _, slot, _ in entries),
                original.resources,
                tuple(key for _, _, key in entries),
            )
        )
    return (*bindings, *jobs), blocked


def _prepare(
    provider: Provider, requests: tuple[DataRequest, ...], current: work.Work
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    if provider.operation == "acquire":
        inputs = targets.bind_aliases(provider.inputs, current.analysis.target_aliases)
        return prepare_acquisition(provider.source or "", requests, inputs)
    inputs, active, missing = state_inputs.bind(
        provider, requests, _calculation_inputs(provider.inputs, current), current.analysis
    )
    jobs, blocked = prepare_calculation(
        provider.operation.removeprefix("compute."),
        active,
        inputs,
        provider.resources,
        candidates=current.analysis.candidates.reactions,
    )
    return jobs, (*missing, *blocked)


def _produce(
    config: Config,
    provider: Provider,
    job: PreparedJob,
    report: dict,
    required: dict[str, AssessmentMethod | None],
) -> tuple[DataResult, str | None, dict]:
    number = 1 + sum(row["id"] == provider.id for row in report["providers"])
    directory = config.output / "providers" / provider.id / str(number)
    bindings = {required.get(request.key) for request in job.requests}
    method = bindings.pop() if len(bindings) == 1 else None
    row = {
        "id": provider.id,
        "operation": provider.operation,
        **({"source": provider.source} if provider.source else {}),
        **_method_origin(provider, method),
        "when": "always"
        if all(request.key in required for request in job.requests)
        else provider.when,
        "status": "running",
        "job": job.document(),
    }
    report["providers"].append(row)
    _save(config.output / "run.yaml", report)
    execute = acquire_job if provider.operation == "acquire" else calculate_job
    result = execute(job, directory)
    artifacts = {name: _artifact(path, config.output) for name, path in result.artifacts.items()}
    row["artifacts"] = artifacts
    return result, artifacts.get("snapshot", {}).get("sha256"), row


def _record_bindings(row: dict, result: DataResult, owners: dict[str, Provider]) -> None:
    """Keep one execution receipt and every operation's actual use of its outputs."""
    by_provider = row.setdefault("provider_requests", {})
    attempts = row.setdefault("attempts", [])
    previous = {owner: set(keys) for owner, keys in by_provider.items()}
    recorded = {key for keys in previous.values() for key in keys}
    for attempt in result.attempts:
        key = attempt.request.key
        owner = owners[key].id
        if key not in previous.get(owner, ()):
            by_provider.setdefault(owner, []).append(key)
        if key not in recorded:
            attempts.append(attempt.document())


def _method_origin(provider: Provider, method: AssessmentMethod | None = None) -> dict:
    method = provider.method or method
    if method is None:
        return {}
    return {"layer": method.layer, "route": _method_route(provider)}


def _method_route(provider: Provider) -> str:
    return "calculation" if provider.method is not None else "reference"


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
    original = config.output / "inputs" / "config.yaml"
    original.parent.mkdir(parents=True, exist_ok=True)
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
    canonical = config.output / "candidates" / "result.yaml"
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
        export.write_selection_tables(config.output, payload)
        export.write_family_tables(config.output / "families", payload)
        _write_views(config, payload, report)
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
        document = supplied.document()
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
    report["operation_activity"] = _operation_activity(config, current, report, coverage)
    if current.method_requests:
        aliases = current.analysis.target_aliases
        report["assessment_methods"] = [
            {
                "layer": rule.layer,
                "quantity": rule.quantity,
                **({"target": aliases.get(rule.target, rule.target)} if rule.target else {}),
                **(
                    {"related_state": aliases.get(rule.related_state, rule.related_state)}
                    if rule.related_state
                    else {}
                ),
                "judge_by": rule.judge_by,
                **(
                    {"reference": "loaded_records"}
                    if rule.reference_enabled and not rule.reference_provider
                    else {}
                ),
                **(
                    {"reference_provider": rule.reference_provider}
                    if rule.reference_provider
                    else {}
                ),
                **(
                    {"reference_providers": list(rule.reference_providers)}
                    if rule.reference_providers is not None
                    else {}
                ),
                **(
                    {"calculation_provider": rule.calculation_provider}
                    if rule.calculation_provider
                    else {}
                ),
                "request_keys": sorted(requests),
                **({"reason": reason} if (reason := current.method_scope_reason(rule)) else {}),
            }
            for rule, requests in current.method_requests.items()
        ]
    report["completion"] = {
        **current.delivery.completion,
        "generation": current.analysis.candidates.complete,
        "persistence": all(row["status"] == "completed" for row in report["persistence"]),
        "forced_providers": all(
            current.method_scope_reason(rule) != "no_matching_stage_quantity"
            for rule in current.method_requests
            if rule.reference_provider or rule.calculation_provider
        )
        and all(
            (attempt := coverage.get((provider.id, key))) is not None
            and required_operation_satisfied(
                attempt.status,
                _method_route(provider) if method else None,
                method.judge_by if method else None,
            )
            for provider in config.providers
            if provider.enabled
            for key, method in current.required_requests(provider).items()
        ),
    }
    report["status"] = "complete" if all(report["completion"].values()) else "incomplete"


def _operation_activity(
    config: Config,
    current: work.Work,
    report: dict,
    coverage: dict[tuple[str, str], DataAttempt],
) -> list[dict]:
    """Account for configured operations even when there was no job to execute."""
    activity = []
    for provider in config.providers:
        requests = current.operation_requests.get(provider.id, {})
        mandatory = (
            {
                key
                for key, method in current.required_requests(provider).items()
                if method is not None
            }
            if provider.enabled
            else set()
        )
        jobs = [row for row in report["providers"] if provider.id in row["provider_requests"]]
        executed = {
            current.analysis.bind_request(DataRequest(**binding["request"])).key
            for binding in report["coverage"].get(provider.id, {}).values()
        }
        matched = executed | mandatory
        available = set()
        for key, request in requests.items():
            attempt = coverage.get((provider.id, key))
            if attempt is not None and attempt.status == "not_supported":
                continue
            subject = current.analysis.bind_request(request).key
            matched.add(subject)
            if (
                not attempt
                and subject not in executed
                and current.analysis.quantity_results[key].status == "available"
            ):
                available.add(subject)
        blocked = sum(
            len(row["attempts"]) for row in report["preparation"] if row["id"] == provider.id
        )
        activity.append(
            {
                "id": provider.id,
                "operation": provider.operation,
                **({"source": provider.source} if provider.source else {}),
                "status": _activity_status(
                    provider.enabled, len(jobs), blocked, len(matched), len(available)
                ),
                "matched_requests": len(matched),
                "already_available": len(available),
                "jobs": len(jobs),
                "blocked": blocked,
            }
        )
    return activity


def _activity_status(enabled: bool, jobs: int, blocked: int, matched: int, available: int) -> str:
    if not enabled:
        return "disabled"
    if jobs:
        return "attempted"
    if blocked:
        return "preparation_required"
    if not matched:
        return "no_matching_request"
    return "already_available" if available == matched else "not_required"


def _write_views(config: Config, payload: dict, report: dict) -> None:
    source = report["artifacts"]["result"]["sha256"]
    failures = []
    for entry in config.views:
        kind = entry["kind"]
        options = {k: v for k, v in entry.items() if k != "kind"}
        try:
            if kind == "dnt":
                (inputs, *_), _pairs = export.publish_dnt(
                    payload, options, config.output / "candidates", config.output
                )
                report.setdefault("dnt", []).append(
                    {"selection": options, **_artifact(inputs, config.output)}
                )
            else:
                output = publish_view(payload, config.output, kind, options, source)
                result = {"kind": kind, "omissions": output.omissions}
                if output.path:
                    result.update(_artifact(output.path, config.output))
                report.setdefault("figures", []).append(result)
        except (OSError, ViewSelectionError) as error:
            failures.append(f"output.views {entry}: {error}")
    if failures:
        raise OSError("\n".join(failures))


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
