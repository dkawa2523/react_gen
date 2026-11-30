"""Prepare and execute the endpoint prerequisite owned by ideal-gas thermal sums."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, DataResult, PreparedJob
from reactgen.model import ReactionCandidate
from reactgen.scientific_assets import sha256_file
from reactgen.structure import physical_state_id
from reactgen_compute import operations, prepare, thermal
from reactgen_compute.archive import collect_results

_GEOMETRY_FIELDS = {
    "atoms",
    "geometry",
    "units",
    "multiplicity",
    "mass_numbers",
    "charge",
    "electronic_state",
    "geometry_source",
    "initial_geometry",
}


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    declared = yamlio.mapping(
        inputs,
        "RRHO inputs",
        set(prepare.INPUT_FIELDS - {"atomic_references"}) | {"endpoint_report", "endpoint_stage"},
    )
    _thermal_parent_inputs(declared, resources)
    groups, blocked = _thermal_groups(requests, candidates)
    thermal_states = _thermal_state_inputs(declared, groups)
    prepared: list[dict] = []
    valid: list[DataRequest] = []
    outputs: list[str] = []
    contributions: list[tuple[dict, tuple[DataRequest, ...]]] = []
    endpoint_states: dict = {}
    for scientific, group in groups.values():
        missing = [
            f"{state}.{name}"
            for state in thermal._reaction(scientific["equation"])
            for name in ("symmetry_number", "electronic_degeneracy")
            if name not in thermal_states.get(physical_state_id(state), {})
        ]
        if missing:
            blocked.extend(
                prepare.unavailable(item, "thermal", "specify " + ", ".join(missing), "needs_input")
                for item in group
            )
            continue
        if declared.get("endpoint_report") is None:
            try:
                endpoint_states.update(_thermal_endpoint_inputs(scientific, declared))
            except prepare.RequestUnavailable as error:
                blocked.extend(
                    prepare.unavailable(item, "thermal", str(error), error.status) for item in group
                )
                continue
        scientific = scientific | {
            "states": {
                state: thermal_states[physical_state_id(state)]
                for state in thermal._reaction(scientific["equation"])
            }
        }
        if "endpoint_stage" in declared:
            scientific["endpoint_stage"] = declared["endpoint_stage"]
        index = len(prepared)
        prepared.append(scientific)
        contributions.append((scientific, tuple(group)))
        valid.extend(group)
        outputs.extend(
            f"thermal:{index}:"
            + ("delta_g_standard_eV" if item.quantity == "delta_g_eV" else item.quantity)
            for item in group
        )
    if not valid:
        return (), tuple(blocked)
    parent = declared.get("endpoint_report")
    payload: dict = {"thermal_jobs": prepared}
    if parent is not None:
        payload["endpoint_report"] = prepare.parent_path(parent)
        payload["parent_sha256"] = sha256_file(Path(parent))
        options = {}
    else:
        # RRHO consumes state archives, not a different reaction quantity.  An
        # archive-only endpoint job also supports fractional extensive relations.
        payload["endpoint_job"] = {
            **{
                key: declared[key]
                for key in ("model", "electronic_model", "optimization_coordinates")
                if key in declared
            },
            "states": endpoint_states,
            "quantities": [],
            "archive_states": sorted(endpoint_states),
        }
        operations.validated_resources("endpoints", resources)
        options = dict(resources or {})
    input_keys = []
    for scientific, contribution_requests in contributions:
        single = {key: value for key, value in payload.items() if key != "thermal_jobs"}
        single["thermal_jobs"] = [scientific]
        if "endpoint_job" in single:
            needed = set(thermal._reaction(scientific["equation"]))
            single["endpoint_job"] = single["endpoint_job"] | {
                "states": {state: endpoint_states[state] for state in sorted(needed)},
                "archive_states": sorted(needed),
            }
        identity = PreparedJob("compute.thermal", single, (), (), options).key
        input_keys.extend([identity] * len(contribution_requests))
    return (
        PreparedJob(
            "compute.thermal", payload, tuple(valid), tuple(outputs), options, tuple(input_keys)
        ),
    ), tuple(blocked)


def _thermal_endpoint_inputs(scientific: dict, inputs: dict) -> dict:
    """Prepare precisely the state endpoints contributing to this RRHO sum."""
    needed = set(thermal._reaction(scientific["equation"]))
    if not needed:
        raise prepare.RequestUnavailable(
            "a net-zero thermal relation needs no endpoint calculation"
        )
    prepare.require_model(inputs)
    geometry = {
        key: {name: value for name, value in state.items() if name in _GEOMETRY_FIELDS}
        for key, state in prepare.state_documents(inputs).items()
        if key in {physical_state_id(state) for state in needed}
    }
    return prepare.state_inputs(geometry, needed)


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    results: list[tuple[DataResult, tuple[DataAttempt, ...]]] = []
    attempts: list[DataAttempt] = []
    parent = job.payload.get("endpoint_report")
    parent_digest = job.payload.get("parent_sha256")
    endpoints_report = {}
    if parent is None:
        endpoint = operations.run(
            "endpoints", job.payload["endpoint_job"], out / "endpoints", job.resources
        )
        results.append((endpoint, ()))
        parent = endpoint.artifacts.get("report")
        if parent is not None:
            raw = Path(parent).read_bytes()
            endpoints_report = yamlio.load(raw)
            parent_digest = sha256(raw).hexdigest()
    for index, scientific in enumerate(job.payload["thermal_jobs"]):
        coverage = [
            (request, output)
            for request, output in zip(job.requests, job.outputs, strict=True)
            if output.startswith(f"thermal:{index}:")
        ]
        if not coverage:
            continue
        failed = [
            (state, endpoints_report.get("states", {}).get(state, {}))
            for state in thermal._reaction(scientific["equation"])
            if endpoints_report
            and endpoints_report.get("states", {}).get(state, {}).get("status") != "computed"
        ]
        if parent is None or failed:
            reason = (
                "; ".join(
                    f"{state}: {point.get('reason', 'endpoint unavailable')}"
                    for state, point in failed
                )
                or "endpoint calculation did not produce an archive"
            )
            status = (
                "identity_unresolved"
                if any(point.get("failure_stage") == "state_identity" for _, point in failed)
                else "failed"
            )
            attempts.extend(
                DataAttempt(request, status, reason, "compute.thermal", output=output)
                for request, output in {
                    output: (request, output) for request, output in coverage
                }.values()
            )
            continue
        actual = scientific | {
            "endpoint_report": str(Path(parent).resolve()),
            "endpoint_report_sha256": parent_digest,
        }
        low_outputs = tuple(output.split(":", 2)[2] for _, output in coverage)
        result = operations.run(
            "thermal",
            actual,
            out / f"thermal-{index + 1}",
            requests=tuple(request for request, _ in coverage),
            outputs=low_outputs,
        )
        results.append(
            (
                result,
                tuple(
                    replace(item, output=f"thermal:{index}:{item.output}")
                    for item in result.attempts
                ),
            )
        )
    return collect_results(out, results, tuple(attempts))


def _thermal_request(request: DataRequest, candidates: Mapping[str, ReactionCandidate]) -> dict:
    reaction = candidates.get(request.target)
    if reaction is None:
        raise prepare.RequestUnavailable(
            "the reaction target has no identified candidate", "identity_unresolved"
        )
    if reaction.third_body is not None or reaction.surface is not None:
        raise prepare.RequestUnavailable("RRHO does not model third-body or surface exchange")
    if request.related_state is not None:
        raise prepare.RequestUnavailable("standard reaction quantities do not take related_state")
    expected = (
        "standard_reaction_enthalpy"
        if request.quantity == "delta_h_standard_eV"
        else "standard_reaction_gibbs_energy"
    )
    if request.definition not in {None, expected}:
        raise prepare.RequestUnavailable("the standard reaction quantity definition differs")
    allowed = {"gas_temperature_K", "thermochemistry_standard_pressure_Pa"}
    if set(request.conditions) - allowed:
        raise prepare.RequestUnavailable(
            "RRHO does not consume the additional requested conditions"
        )
    temperature = request.conditions.get("gas_temperature_K")
    pressure = request.conditions.get("thermochemistry_standard_pressure_Pa")
    if temperature is None or pressure is None:
        raise prepare.RequestUnavailable(
            "specify temperature and standard pressure for RRHO", "needs_input"
        )
    if any(
        key not in {"temperature_K", "standard_pressure_Pa"}
        or value != {"temperature_K": temperature, "standard_pressure_Pa": pressure}.get(key)
        for key, value in request.reference.items()
    ):
        raise prepare.RequestUnavailable(
            "the requested thermal reference differs from its evaluation point"
        )
    thermal._positive(temperature, "gas_temperature_K")
    thermal._positive(pressure, "thermochemistry_standard_pressure_Pa")
    equation = reaction.equation
    try:
        contributing = thermal._reaction(equation)
    except ValueError as error:
        raise prepare.RequestUnavailable(str(error)) from error
    if any(
        (state := parse_state_id(identifier)) is None or state.state.kind != "ground"
        for identifier in contributing
    ):
        raise prepare.RequestUnavailable("RRHO requires material gas ground-state endpoints")
    return {
        "equation": equation,
        "process": reaction.process,
        **({"stabilization": reaction.stabilization} if reaction.stabilization is not None else {}),
        "temperature_K": temperature,
        "standard_pressure_Pa": pressure,
    }


def _thermal_parent_inputs(inputs: dict, resources: dict | None) -> None:
    parent = inputs.get("endpoint_report")
    if parent is None:
        return
    prepare.parent_path(parent)
    if resources:
        raise ValueError("RRHO with an existing parent does not use engine resources")
    if set(inputs) - {"endpoint_report", "endpoint_stage", "states"}:
        raise ValueError("an existing endpoint archive supplies its own model and geometry")


def _thermal_state_inputs(inputs: dict, groups: dict) -> dict:
    fields = {"symmetry_number", "electronic_degeneracy"}
    allowed = fields | (_GEOMETRY_FIELDS if inputs.get("endpoint_report") is None else set())
    needed = {
        physical_state_id(state)
        for job, _ in groups.values()
        for state in thermal._reaction(job["equation"])
    }
    return {
        key: {
            name: value
            for name, value in yamlio.mapping(state, key, allowed).items()
            if name in fields
        }
        for key, state in prepare.state_documents(inputs).items()
        if key in needed
    }


def _thermal_groups(
    requests: tuple[DataRequest, ...], candidates: Mapping[str, ReactionCandidate]
) -> tuple[dict[str, tuple[dict, list[DataRequest]]], list[DataAttempt]]:
    groups: dict[str, tuple[dict, list[DataRequest]]] = {}
    attempts = []
    for request in requests:
        try:
            job = _thermal_request(request, candidates)
        except prepare.RequestUnavailable as error:
            attempts.append(prepare.unavailable(request, "thermal", str(error), error.status))
        else:
            groups.setdefault(str(job), (job, []))[1].append(request)
    return groups, attempts
