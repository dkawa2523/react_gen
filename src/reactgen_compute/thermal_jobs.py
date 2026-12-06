"""Prepare and execute the endpoint prerequisite owned by ideal-gas thermal sums."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

from reactgen import yamlio
from reactgen.data_requests import (
    RRHO_STATE_POINTS,
    DataAttempt,
    DataRequest,
    DataResult,
    PreparedJob,
)
from reactgen.model import ReactionCandidate
from reactgen.scientific_assets import sha256_file
from reactgen.structure import physical_state_id
from reactgen.thermo import _count
from reactgen_compute import operations, prepare, thermal
from reactgen_compute.archive import collect_results
from reactgen_compute.states import validate_state_fields

STATISTICAL_FIELDS = frozenset({"symmetry_number", "electronic_degeneracy"})


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    declared: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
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
            for state in thermal.contributing_states(scientific)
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
                for state in thermal.contributing_states(scientific)
            }
        }
        if "endpoint_stage" in declared:
            scientific["endpoint_stage"] = declared["endpoint_stage"]
        prepared.append(scientific)
        contributions.append((scientific, tuple(group)))
        valid.extend(group)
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
        options = dict(resources or {})
    input_keys = []
    for scientific, contribution_requests in contributions:
        identity = _point_key(payload, scientific, options)
        input_keys.extend([identity] * len(contribution_requests))
        outputs.extend(f"{identity}:{thermal.output_name(item)}" for item in contribution_requests)
    return (
        PreparedJob(
            "compute.thermal", payload, tuple(valid), tuple(outputs), options, tuple(input_keys)
        ),
    ), tuple(blocked)


def _point_key(payload: dict, scientific: dict, resources: dict) -> str:
    """Identify a thermal point independently of other points in the same engine run."""
    single = payload | {"thermal_jobs": [scientific]}
    if endpoint := single.get("endpoint_job"):
        needed = sorted(thermal.contributing_states(scientific))
        single["endpoint_job"] = endpoint | {
            "states": {state: endpoint["states"][state] for state in needed},
            "archive_states": needed,
        }
    return PreparedJob("compute.thermal", single, (), (), resources).key


def _thermal_endpoint_inputs(scientific: dict, inputs: dict) -> dict:
    """Prepare precisely the state endpoints contributing to this RRHO sum."""
    needed = set(thermal.contributing_states(scientific))
    if not needed:
        raise prepare.RequestUnavailable(
            "a net-zero thermal relation needs no endpoint calculation"
        )
    prepare.require_model(inputs)
    geometry = {
        key: {name: value for name, value in state.items() if name not in STATISTICAL_FIELDS}
        for key, state in prepare.state_documents(inputs).items()
        if key in {physical_state_id(state) for state in needed}
    }
    return prepare.state_inputs(geometry, needed)


def execute_job(job: PreparedJob, out: Path) -> DataResult:
    results: list[tuple[DataResult, tuple[DataAttempt, ...]]] = []
    attempts: list[DataAttempt] = []
    payload = job.payload
    resources = job.resources
    parent = payload.get("endpoint_report")
    parent_digest = payload.get("parent_sha256")
    endpoints_report = {}
    endpoint_failure = None
    if parent is None:
        endpoint = operations.run(
            "endpoints", payload["endpoint_job"], out / "endpoints", resources
        )
        results.append((endpoint, ()))
        endpoint_failure = endpoint.failure_reason
        parent = endpoint.artifacts.get("report")
        if parent is not None:
            raw = Path(parent).read_bytes()
            endpoints_report = yamlio.load(raw)
            parent_digest = sha256(raw).hexdigest()
    for index, scientific in enumerate(payload["thermal_jobs"]):
        identity = _point_key(payload, scientific, resources)
        failed = [
            (state, endpoints_report.get("states", {}).get(state, {}))
            for state in thermal.contributing_states(scientific)
            if endpoints_report
            and endpoints_report.get("states", {}).get(state, {}).get("status") != "computed"
        ]
        if parent is None or failed:
            requests, outputs = thermal.declared_requests(scientific)
            reason = (
                "; ".join(
                    f"{state}: {point.get('reason', 'endpoint unavailable')}"
                    for state, point in failed
                )
                or endpoint_failure
                or "endpoint calculation did not produce an archive"
            )
            status = (
                "identity_unresolved"
                if any(point.get("failure_stage") == "state_identity" for _, point in failed)
                else "failed"
            )
            attempts.extend(
                DataAttempt(request, status, reason, "compute.thermal", output=f"{identity}:{slot}")
                for request, slot in zip(requests, outputs, strict=True)
            )
            continue
        actual = scientific | {
            "endpoint_report": str(Path(parent).resolve()),
            "endpoint_report_sha256": parent_digest,
        }
        result = operations.run("thermal", actual, out / f"thermal-{index + 1}")
        results.append(
            (
                result,
                tuple(
                    replace(item, output=f"{identity}:{item.output}") for item in result.attempts
                ),
            )
        )
    return collect_results(out, results, tuple(attempts))


def thermal_request(request: DataRequest, candidates: Mapping[str, ReactionCandidate]) -> dict:
    subject, expected = _thermal_subject(request, candidates)
    if request.related_state is not None:
        raise prepare.RequestUnavailable(
            "thermal points and standard reaction quantities do not take related_state"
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
    try:
        thermal.contributing_states(subject)
    except ValueError as error:
        raise prepare.RequestUnavailable(str(error)) from error
    return {
        **subject,
        "temperature_K": temperature,
        "standard_pressure_Pa": pressure,
    }


def _thermal_subject(
    request: DataRequest, candidates: Mapping[str, ReactionCandidate]
) -> tuple[dict, str]:
    reaction = candidates.get(request.target)
    if request.quantity in RRHO_STATE_POINTS:
        subject = {"state": request.target}
        expected = "gas_ideal_rrho"
    else:
        if reaction is None:
            raise prepare.RequestUnavailable(
                "the reaction target has no identified candidate", "identity_unresolved"
            )
        if reaction.third_body is not None or reaction.surface is not None:
            raise prepare.RequestUnavailable("RRHO does not model third-body or surface exchange")
        subject = {"equation": reaction.equation, "process": reaction.process}
        if reaction.stabilization is not None:
            subject["stabilization"] = reaction.stabilization
        expected = (
            "standard_reaction_enthalpy"
            if request.quantity == "delta_h_standard_eV"
            else "standard_reaction_gibbs_energy"
        )
    return subject, expected


def validate_inputs(inputs: dict) -> None:
    yamlio.mapping(
        inputs,
        "RRHO inputs",
        set(prepare.INPUT_FIELDS - {"atomic_references"}) | {"endpoint_report", "endpoint_stage"},
    )
    thermal.endpoint_stage(inputs)
    parent = "endpoint_report" in inputs
    if parent:
        prepare.declared_parent(inputs["endpoint_report"])
        if set(inputs) - {"endpoint_report", "endpoint_stage", "states"}:
            raise ValueError("an existing endpoint archive supplies its own model and geometry")
    prepare.validate_model_inputs(inputs)
    for identifier, value in prepare.declared_states(inputs).items():
        for key in value.keys() & STATISTICAL_FIELDS:
            _count(value[key], key)
        geometry = {key: field for key, field in value.items() if key not in STATISTICAL_FIELDS}
        if parent and geometry:
            raise ValueError("an existing endpoint archive supplies its own model and geometry")
        validate_state_fields(identifier, geometry)


def _thermal_state_inputs(inputs: dict, groups: dict) -> dict:
    needed = {
        physical_state_id(state)
        for job, _ in groups.values()
        for state in thermal.contributing_states(job)
    }
    return {
        key: {name: value for name, value in state.items() if name in STATISTICAL_FIELDS}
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
            job = thermal_request(request, candidates)
        except prepare.RequestUnavailable as error:
            attempts.append(prepare.unavailable(request, "thermal", str(error), error.status))
        else:
            groups.setdefault(str(job), (job, []))[1].append(request)
    # A reaction evaluation already emits the four point properties of each endpoint.
    # Reuse that same report when an explicit state goal has the same T and pressure.
    # Stable point order also fixes the output slots and identity across callers.
    groups = dict(sorted(groups.items()))
    reactions = [(job, members) for job, members in groups.values() if "equation" in job]
    for key, (job, members) in list(groups.items()):
        if "state" not in job:
            continue
        for parent, grouped in reactions:
            if (parent["temperature_K"], parent["standard_pressure_Pa"]) == (
                job["temperature_K"],
                job["standard_pressure_Pa"],
            ) and job["state"] in thermal.contributing_states(parent):
                grouped.extend(members)
                del groups[key]
                break
    return groups, attempts
