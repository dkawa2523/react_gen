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
from reactgen import adopt, dnt, export, needs, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.evidence import EvidenceCatalog
from reactgen.reaction_tables import reaction_table
from reactgen.structure import physical_state_id
from reactgen.views import view
from reactgen_compute.operations import CalculationProcessError as CalculationProcessError
from reactgen_compute.resolver import execute_job as calculate_job
from reactgen_compute.resolver import prepare_jobs as prepare_calculation
from reactgen_compute.resolver import supports as calculation_supports
from reactgen_workflow import work
from reactgen_workflow.config import Config, Provider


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
    paths = list(config.evidence)
    if config.persist is not None:
        config.persist.mkdir(parents=True, exist_ok=True)
        if (config.persist / "species").is_dir() and config.persist not in paths:
            paths.append(config.persist)
    current = work.evaluate(config, EvidenceCatalog.load_paths(tuple(paths)))
    config.output.mkdir(parents=True, exist_ok=True)
    report = _initial_report(config, current)
    coverage: dict[tuple[str, str], DataAttempt] = {}
    try:
        with http.session():
            current = _resolve(config, paths, current, coverage, report)
        _finish(config, current, report, coverage)
    except Exception as error:
        # This boundary records an operation failure and re-raises it. It never
        # converts an implementation error into missing scientific evidence.
        report.update(status="failed", error=str(error))
        if report["providers"] and report["providers"][-1]["status"] == "running":
            report["providers"][-1].update(status="failed", reason=str(error))
        _save(config.output / "run.yaml", report)
        raise
    return RunResult(config.output, report)


def _resolve(
    config: Config,
    paths: list[Path],
    current: work.Work,
    coverage: dict[tuple[str, str], DataAttempt],
    report: dict,
) -> work.Work:
    executions: dict[tuple[str, str], DataResult] = {}
    attempted: dict[tuple[str, str], str] = {}
    pending: dict[tuple[str, str], dict] = {}
    while True:
        changed = False
        for provider in config.providers:
            if not provider.enabled:
                continue
            requests = tuple(
                request
                for request in work.needed(current, always=provider.when == "always")
                if _supports(provider, request, current)
            )
            if not requests:
                continue
            jobs, blocked = _prepare_pending(provider, requests, current, attempted)
            for attempt in blocked:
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
                    result = _produce(config, provider, job, report)
                    executions[identifier] = result
                    changed = True
                    current = _integrate(config, provider, result, paths, current, report)
                result = executions[identifier].bind(job)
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
            report["preparation"] = [
                row
                for (_, request), row in pending.items()
                if request in current.requests or request in current.forced_requests
            ]
            return current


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


def _integrate(
    config: Config,
    provider: Provider,
    result: DataResult,
    paths: list[Path],
    current: work.Work,
    report: dict,
) -> work.Work:
    snapshot = result.artifacts.get("snapshot")
    if snapshot is None:
        return current
    catalog = EvidenceCatalog.load_paths((*paths, snapshot))
    _persist(config, provider, snapshot, catalog, report)
    paths.append(snapshot)
    if (
        config.persist is not None
        and (config.persist / "species").is_dir()
        and config.persist not in paths
    ):
        paths.append(config.persist)
    return work.evaluate(config, EvidenceCatalog.load_paths(tuple(paths)))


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


def _supports(provider: Provider, request: DataRequest, current: work.Work) -> bool:
    if provider.operation == "acquire":
        return acquisition_supports(provider.source or "", request)
    return calculation_supports(
        provider.operation.removeprefix("compute."),
        request,
        candidates=current.analysis.candidates.reactions,
    )


def _produce(config: Config, provider: Provider, job: PreparedJob, report: dict) -> DataResult:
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
    row["artifacts"] = {
        name: _artifact(path, config.output) for name, path in result.artifacts.items()
    }
    row["status"] = result.status
    return result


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


def _persist(
    config: Config, provider: Provider, snapshot: Path, catalog: EvidenceCatalog, report: dict
) -> None:
    if config.persist is None or not (
        catalog.state_records or catalog.reaction_records or catalog.overlay_datasets
    ):
        return
    # Only an actual scientific result is saved. A skipped or empty acquisition
    # has no imaginary artifact for a separate persistence step to depend on.
    source = yamlio.load(snapshot.read_bytes())
    if not source.get("records"):
        return
    adoption = adopt.adopt(snapshot, config.persist)
    report["persistence"].append({"provider": provider.id, **asdict(adoption)})


def _fresh_output(config: Config) -> None:
    output = config.output
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"run output must be a new or empty directory: {output}")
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
        "format": 3,
        "status": "running",
        "config": _artifact(original, config.output),
        "inputs": inputs,
        "case": config.case.document(),
        "evidence": [str(path) for path in config.evidence],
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
) -> None:
    payload = export.write(config.output / "result", current.analysis)
    decision = current.delivery
    by_id = {row["id"]: row for row in payload["reactions"]}
    selected = [by_id[row["id"]] for row in decision.reactions]
    excluded = decision.excluded
    destination = config.output / "selected"
    export.write_tables(destination, {"reactions.csv": reaction_table(payload, reactions=selected)})
    outcomes = current.outcomes
    values = {name: outcomes[name] for name in current.goals}
    _save(
        destination / "data.yaml",
        _quantity_delivery(current, payload, values),
    )
    _save(
        destination / "reactions.yaml",
        {
            "source_result": "../result/result.yaml",
            "quantities": "data.yaml",
            "selection": config.selection,
            "reactions": selected,
            "reaction_ids": [row["id"] for row in selected],
        },
    )
    summary = needs.build(
        payload, detail=True, reactions=[by_id[row["id"]] for row in current.scope]
    )
    summary["required_quantities"] = [
        value for value in values.values() if value["status"] != "available"
    ]
    _save(config.output / "needs.yaml", summary)
    _write_views(config, payload, selected)
    report["requirements"] = values
    report["unresolved_selection_targets"] = current.pending_targets
    report["selection_pending"] = current.selection_pending
    report["excluded_from_delivery"] = excluded
    report["delivery"] = decision.document()
    report["generation"] = payload["metadata"]["generation"]
    report["final_evidence_fingerprint"] = current.catalog.fingerprint
    report["selection"] = {
        "criteria": config.selection,
        "reaction_ids": [row["id"] for row in selected],
    }
    report["completion"] = {
        **decision.completion,
        "generation": current.analysis.candidates.complete,
        "persistence": not any(row["unplaced"] for row in report["persistence"]),
        "forced_providers": all(
            (attempt := coverage.get((provider.id, request.key))) is not None
            and attempt.status == "produced"
            for provider in config.providers
            if provider.enabled and provider.when == "always"
            for request in work.needed(current, always=True)
            if _supports(provider, request, current)
        ),
    }
    report["status"] = "complete" if all(report["completion"].values()) else "incomplete"
    report["artifacts"] = {
        name: _artifact(config.output / file, config.output)
        for name, file in {
            "result": "result/result.yaml",
            "reactions": "selected/reactions.yaml",
            "data": "selected/data.yaml",
            "csv": "selected/reactions.csv",
            "needs": "needs.yaml",
        }.items()
    }
    _save(config.output / "run.yaml", report)


def _quantity_delivery(current: work.Work, payload: dict, values: dict[str, dict]) -> dict:
    # The canonical result owns every requested quantity and its scientific
    # originals, including foreign targets and unsuccessful source choices.
    return {
        "source_result": "../result/result.yaml",
        "conditions": payload["input"]["conditions"],
        "data_selection": current.data_selection.document(),
        "quantities": [value for value in values.values() if value["status"] == "available"],
    }


def _write_views(config: Config, payload: dict, selected: list[dict]) -> None:
    for index, options in enumerate(config.views, 1):
        destination = config.output / "views" / str(index)
        if options["kind"] == "dnt":
            inputs = dnt.dnt_inputs(
                payload, reactions=selected, selection=yamlio.dump(config.selection)
            )
            export.write_tables(
                destination,
                {
                    "dnt_inputs.yaml": yamlio.dump(inputs, sort_keys=False, allow_unicode=True),
                    **dnt.dnt_tables(payload, inputs),
                },
            )
        else:
            query = {key: value for key, value in options.items() if key != "kind"}
            if "seeds" in query:
                query["seeds"] = tuple(query["seeds"])
            view(
                payload,
                destination,
                options["kind"],
                reactions=selected,
                selection=yamlio.dump(config.selection),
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


def _save(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, prefix=".run-", suffix=".tmp", delete=False
        ) as stream:
            temporary = Path(stream.name)
            stream.write(yamlio.dump(document, sort_keys=False, allow_unicode=True))
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
