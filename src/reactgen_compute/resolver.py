"""Resolve requested physical quantities using declared calculation inputs."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from reactgen import yamlio
from reactgen.data_requests import (
    DataAttempt,
    DataRequest,
    DataResult,
    PreparedJob,
    normalize_request,
)
from reactgen.model import ReactionCandidate
from reactgen.scientific_assets import ScientificAsset, verified_asset
from reactgen_compute import operations, prepare, thermal_jobs
from reactgen_compute.archive import collect_results, publish_new_files


def bind_inputs(operation: str, inputs: dict, base: Path) -> dict:
    """Resolve file references declared by the calculation that consumes them."""
    producer = operations.PRODUCERS[operation.removeprefix("compute.")]
    return {
        key: str((base / value).resolve())
        if key in producer.FILE_FIELDS and isinstance(value, str)
        else value
        for key, value in inputs.items()
    }


def supports(
    operation: str,
    request: DataRequest,
    *,
    candidates: Mapping[str, ReactionCandidate] | None = None,
) -> bool:
    """Describe supplied quantities, without claiming that their required inputs exist."""
    operation = operation.removeprefix("compute.")
    producer = operations.PRODUCERS.get(operation)
    return producer is not None and producer.supports(request)


def prepare_jobs(
    operation: str,
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None = None,
    *,
    candidates: Mapping[str, ReactionCandidate] | None = None,
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    """Prepare concrete operations without loading geometries or executing native code."""
    operation = operation.removeprefix("compute.")
    if operation not in operations.OPERATIONS:
        raise ValueError(f"unknown calculation operation: {operation}")
    if not isinstance(inputs, dict) or any(not isinstance(item, DataRequest) for item in requests):
        raise ValueError("calculation inputs and physical requests must be validated mappings")
    if operation != "thermal":
        operations.validated_resources(operation, resources)
    requested = {item.key: item for item in map(normalize_request, requests)}
    active, blocked = [], []
    for request in requested.values():
        if supports(operation, request, candidates=candidates):
            active.append(request)
        else:
            blocked.append(
                prepare.unavailable(request, operation, "quantity is outside this calculation")
            )
    if not active:
        return (), tuple(blocked)
    jobs, pending = _prepare_operation(
        operation, tuple(active), inputs, resources, candidates or {}
    )
    return jobs, (*blocked, *pending)


def _prepare_operation(
    operation: str,
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    if operation in {"endpoints", "prepare"}:
        return prepare.prepare_jobs(operation, requests, inputs, resources, candidates)
    if operation == "thermal":
        return thermal_jobs.prepare_jobs(requests, inputs, resources, candidates)
    return operations.PRODUCERS[operation].prepare_jobs(requests, inputs, resources, candidates)


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    """Execute declared inputs, returning unique output slots before request binding."""
    operation = job.operation.removeprefix("compute.")
    output = Path(out).resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"calculation output directory must be new or empty: {output}")
    _verify_prepared_parent(job)
    publish_new_files(
        output, {"request.yaml": yamlio.dump(job.document(), sort_keys=False).encode()}
    )
    if operation == "prepare":
        path = output / "job.yaml"
        publish_new_files(
            output, {path.name: yamlio.dump(job.payload["job"], sort_keys=False).encode()}
        )
        return DataResult({"input": output / "request.yaml", "job": path})
    if operation == "thermal":
        return thermal_jobs.execute_job(job, output)
    result = operations.run(
        operation,
        job.payload["job"],
        output / "calculation",
        job.resources or None,
        requests=job.requests,
        outputs=job.outputs,
    )
    return collect_results(output, [result], result.attempts)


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
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"calculation output directory must be new or empty: {output}")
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
    results, attempts = [], list(pending)
    for index, job in enumerate(jobs, 1):
        result = execute_job(job, output / f"operation-{index}")
        results.append(result)
        if job.operation != "compute.prepare":
            attempts.extend(result.bind(job).attempts)
    return collect_results(output, results, tuple(attempts))
