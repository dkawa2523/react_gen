"""Resolve requested physical quantities using declared calculation inputs."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from types import ModuleType

from reactgen import yamlio
from reactgen.data_requests import (
    DataAttempt,
    DataRequest,
    DataResult,
    PreparedJob,
    normalize_request,
)
from reactgen.model import ReactionCandidate
from reactgen.output import require_empty_output
from reactgen.scientific_assets import ScientificAsset, verified_asset
from reactgen_compute import operations, prepare, thermal_jobs
from reactgen_compute.archive import collect_results, publish_new_files


def bind_inputs(operation: str, inputs: dict, base: Path) -> dict:
    """Resolve file references declared by the calculation that consumes them."""
    producer = operations.PRODUCERS[operation]
    return {
        key: str((base / value).resolve())
        if key in producer.FILE_FIELDS and isinstance(value, str) and value.strip()
        else value
        for key, value in inputs.items()
    }


def bind_shared_states(operation: str, inputs: dict, states: dict[str, dict]) -> dict:
    """Project one state catalog onto the physical fields consumed by this producer."""
    if "states" in inputs:
        raise ValueError("specify state inputs once in calculations.states")
    if operation == "levels":
        return inputs
    if operation == "thermal" and "endpoint_report" not in inputs:
        return inputs | {"states": states}
    # A thermal calculation from an archive consumes statistical weights.
    # Producers calculating endpoints instead consume geometry and electronic input.
    statistics_only = operation == "thermal"
    selected = {
        state: {
            name: value
            for name, value in declared.items()
            if (name in thermal_jobs.STATISTICAL_FIELDS) == statistics_only
        }
        for state, declared in states.items()
    }
    return inputs | {"states": {state: fields for state, fields in selected.items() if fields}}


def supports(
    operation: str,
    request: DataRequest,
) -> bool:
    """Describe supplied quantities, without claiming that their required inputs exist."""
    producer = operations.PRODUCERS.get(operation)
    return producer is not None and producer.supports(request)


def _model_states(
    operation: str, request: DataRequest, inputs: dict, candidates: Mapping[str, ReactionCandidate]
) -> set[str]:
    """Bind the model's physical subject before preparing jobs or opening an archive."""
    if operation == "endpoints":
        quantity = prepare.endpoint_projection(request, inputs, candidates)
        return prepare.endpoint_targets(quantity)
    if operation == "thermal":
        point = thermal_jobs.thermal_request(request, candidates)
        if not inputs.get("endpoint_report"):
            return set(thermal_jobs.thermal.contributing_states(point))
    elif operation == "electronic":
        from reactgen_compute import electronic

        return {state.id for state in electronic.term_gap_targets(request, inputs)}
    elif operation == "barrier":
        from reactgen_compute import path

        path.validate_barrier_request(request)
        _, sides = path.barrier_subject(request.target, candidates)
        return {s for side in sides.values() for s in side}
    elif operation == "levels":
        from reactgen_compute import levels

        levels.level_subject(request)
    return set()


def applicable_request(
    operation: str, request: DataRequest, inputs: dict, candidates: Mapping[str, ReactionCandidate]
) -> bool:
    """General operations skip known model exclusions and keep unresolved prerequisites."""
    if not supports(operation, request):
        return False
    try:
        _model_states(operation, request, inputs, candidates)
    except prepare.RequestUnavailable as error:
        return error.status != "not_supported"
    return True


def assignment_targets(
    operation: str, request: DataRequest, inputs: dict, candidates: Mapping[str, ReactionCandidate]
) -> set[str]:
    """Physical states whose electronic inputs this calculation consumes."""
    if not supports(operation, request):
        return set()
    try:
        return _model_states(operation, request, inputs, candidates)
    except prepare.RequestUnavailable:
        return set()


def _preparer(operation: str) -> ModuleType:
    if operation == "endpoints":
        return prepare
    if operation == "thermal":
        return thermal_jobs
    if operation not in operations.PRODUCERS:
        raise ValueError(f"unknown calculation operation: {operation}")
    return operations.PRODUCERS[operation]


def validate_settings(operation: str, inputs: dict, resources: dict | None = None) -> None:
    """Validate an explicit provider declaration without selecting targets or starting an engine."""
    preparer = _preparer(operation)
    preparer.validate_inputs(inputs)
    resource_operation = (
        "endpoints" if operation == "thermal" and "endpoint_report" not in inputs else operation
    )
    operations.validated_resources(resource_operation, resources)


def prepare_jobs(
    operation: str,
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None = None,
    *,
    candidates: Mapping[str, ReactionCandidate] | None = None,
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    """Prepare concrete operations without loading geometries or executing native code."""
    if not isinstance(inputs, dict) or any(not isinstance(item, DataRequest) for item in requests):
        raise ValueError("calculation inputs and physical requests must be validated mappings")
    validate_settings(operation, inputs, resources)
    requested = {item.key: item for item in map(normalize_request, requests)}
    active, blocked = [], []
    for request in requested.values():
        if supports(operation, request):
            active.append(request)
        else:
            blocked.append(
                prepare.unavailable(
                    request, operation, "quantity or definition is outside this calculation"
                )
            )
    if not active:
        return (), tuple(blocked)
    jobs, pending = _preparer(operation).prepare_jobs(
        tuple(active), inputs, resources, candidates or {}
    )
    return jobs, (*blocked, *pending)


class CompletedOutputs:
    """Index executed thermal points and endpoint quantities across batch boundaries."""

    def __init__(self) -> None:
        self._outputs: dict[tuple[str, str], tuple[PreparedJob, str]] = {}

    def remember(self, job: PreparedJob, result: DataResult) -> None:
        if job.operation == "compute.thermal":
            # Each receipt slot names both the point inputs and the RRHO observable.
            self._outputs.update(
                ((job.operation, attempt.output), (job, attempt.output))
                for attempt in result.attempts
                if attempt.output
            )
        elif job.operation == "compute.endpoints":
            # The single-quantity input already includes its observable. The
            # native quantity:N slot is local to the archive that produced it.
            for key, slot in zip(job.input_keys, job.outputs, strict=True):
                self._outputs[job.operation, key] = job, slot

    def find(self, operation: str, input_key: str, slot: str) -> tuple[PreparedJob, str] | None:
        key = input_key if operation == "compute.endpoints" else slot
        return self._outputs.get((operation, key))


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    """Execute declared inputs, returning unique output slots before request binding."""
    namespace, _, operation = job.operation.partition(".")
    if namespace != "compute" or operation not in operations.PRODUCERS:
        raise ValueError("prepared calculation requires a compute operation")
    output = Path(out).resolve()
    require_empty_output(output)
    _verify_prepared_parent(job)
    publish_new_files(
        output, {"request.yaml": yamlio.dump(job.document(), sort_keys=False).encode()}
    )
    if operation == "thermal":
        return thermal_jobs.execute_job(job, output)
    scientific = job.payload["job"]
    if "parent_sha256" in job.payload:
        scientific["endpoint_report_sha256"] = job.payload["parent_sha256"]
    result = operations.run(
        operation,
        scientific,
        output / "calculation",
        job.resources or None,
    )
    return collect_results(output, [(result, result.attempts)])


def _verify_prepared_parent(job: PreparedJob) -> None:
    """Reject a parent replaced since preparation, before publishing any output.

    The report fixes the referenced input and endpoint logs by their checksums;
    the quantity-specific reader still verifies the contributing files and stage.
    """
    parent = job.payload.get("endpoint_report", job.payload.get("job", {}).get("endpoint_report"))
    if parent is not None:
        path = Path(parent)
        verified_asset(
            ScientificAsset(path.name, job.payload.get("parent_sha256", "")),
            path.parent,
            {},
            kind="prepared endpoint",
            read_content=False,
        )


def resolve(
    operation: str,
    requests: tuple[DataRequest, ...],
    inputs: dict,
    out: Path,
    resources: dict | None = None,
    *,
    candidates: Mapping[str, ReactionCandidate] | None = None,
) -> DataResult:
    """Standalone composition of the same pure preparation and explicit execution."""
    output = Path(out).resolve()
    require_empty_output(output)
    jobs, pending = prepare_jobs(operation, requests, inputs, resources, candidates=candidates)
    publish_new_files(
        output,
        {
            "request.yaml": yamlio.dump(
                {
                    "operation": operation,
                    "requests": [request.document() for request in requests],
                    "inputs": inputs,
                    "resources": resources or {},
                },
                sort_keys=False,
            ).encode()
        },
    )
    results = []
    for index, job in enumerate(jobs, 1):
        result = execute_job(job, output / f"operation-{index}")
        results.append((result, result.bind(job).attempts))
    return collect_results(output, results, pending)
