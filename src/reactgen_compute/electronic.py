"""Electronic gaps from specified local minima."""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import asdict
from hashlib import sha256
from math import isfinite
from pathlib import Path
from time import perf_counter
from typing import cast

from reactgen import yamlio
from reactgen.calculation_inputs import Model
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.model import ReactionCandidate, StateCandidate
from reactgen.stationary_models import (
    SPIN_SQUARED_TOLERANCE,
    electronic_term_problem,
    singlet_pi_scope,
    zero_point_eV,
)
from reactgen.structure import same_nuclear_system
from reactgen.units import energy_eV
from reactgen_compute import diatomic_eom, prepare
from reactgen_compute.archive import (
    archive_input,
    asset_reference,
    calculation_files,
    publish_calculation,
)
from reactgen_compute.errors import CalculationInputError
from reactgen_compute.psi4 import BackendError, Psi4, StationaryPoint
from reactgen_compute.states import (
    StateInput,
    load_state_input,
    match_geometry,
)

DEFINITION = "adiabatic_0k_term_gap"
HARTREE_EV = cast(float, energy_eV(1.0, "Hartree"))


def _endpoint(value: object, role: str, multiplicity: int) -> StateInput:
    if not isinstance(value, dict):
        raise ValueError(f"{role} must declare a molecular state and geometry")
    identifier = value.get("state")
    state = parse_state_id(identifier) if isinstance(identifier, str) else None
    if issue := electronic_term_problem(state, ground=role == "ground"):
        raise ValueError(f"{role}: {issue[1]}")
    state = cast(StateCandidate, state)
    if role == "lowest_singlet_pi" and not singlet_pi_scope(state):
        raise ValueError("the singlet Pi calculation requires a heteronuclear diatomic")
    _require_multiplicity(value.get("multiplicity"), role, multiplicity)
    item = load_state_input(state, {key: val for key, val in value.items() if key != "state"})
    return item


def _require_multiplicity(value: object, role: str, expected: int) -> None:
    if type(value) is not int or value != expected:
        raise ValueError(f"{role} requires multiplicity {expected}")


def _same_nuclei(ground: StateInput, excited: StateInput) -> None:
    a, b = ground.geometry, excited.geometry
    if (
        a.atoms != b.atoms
        or a.mass_numbers != b.mass_numbers
        or not same_nuclear_system(ground.state, excited.state)
    ):
        raise ValueError("ground and excited state must have the same nuclear graph and atom order")


def _minimum(
    backend: Psi4, item: StateInput, log: Path, out: Path
) -> tuple[StationaryPoint | None, dict]:
    start = perf_counter()
    details: dict = {
        "state": item.state.id,
        "electronic_state": item.electronic_state,
        **(
            {"electronic_state_records": item.electronic_state_records}
            if item.electronic_state_records
            else {}
        ),
        "options": backend.options(item.geometry),
    }
    point = None
    stage = "stationary_point"
    try:
        computed = backend.minimum(item.geometry, log)
        details.update(asdict(computed))
        stage = "state_identity"
        try:
            match_geometry(item.state, item.geometry, computed.geometry_bohr, units="bohr")
        except ValueError as error:
            raise BackendError(str(error)) from error
        stage = "reference_spin"
        computed.require_reference_spin(item.geometry.multiplicity)
        if not log.is_file():
            raise BackendError("the optimized endpoint log is absent")
        point = computed
    except BackendError as error:
        details.update(status="unavailable", reason=str(error), failure_stage=stage)
    else:
        details.update(status="computed", zpe_eV=zero_point_eV(computed.frequencies_cm))
    if log.is_file():
        details["output"] = asset_reference(log, out)
    details["wall_time_s"] = perf_counter() - start
    return point, details


def _gap(ground: StationaryPoint | None, triplet: StationaryPoint | None) -> dict:
    if ground is None or triplet is None:
        return {"status": "unavailable", "reason": "both minima must pass the state checks"}
    if ground.masses_amu != triplet.masses_amu:
        return {"status": "unavailable", "reason": "the computed endpoint masses differ"}
    electronic = (triplet.energy_hartree - ground.energy_hartree) * HARTREE_EV
    zpe = zero_point_eV(triplet.frequencies_cm) - zero_point_eV(ground.frequencies_cm)
    components = {"electronic_gap_eV": electronic, "delta_harmonic_zpe_eV": zpe}
    if electronic + zpe <= 0:
        return {
            **components,
            "status": "unavailable",
            "reason": "the computed gap does not support the declared singlet ground ordering",
        }
    return {**components, "status": "computed", "excitation_energy_eV": electronic + zpe}


def _radial_method(method: str) -> None:
    if method.lower() != "eom-ccsd":
        raise ValueError("lowest_singlet_pi requires model.method eom-ccsd")


def _bond_increment(value: object) -> float:
    if (
        not isinstance(value, int | float)
        or isinstance(value, bool)
        or not isfinite(value)
        or value <= 0
    ):
        raise ValueError("lowest_singlet_pi requires a positive finite bond_step_angstrom")
    return float(value)


def _bond_step(value: object, model: Model, ground: StateInput, upper: StateInput) -> float:
    _radial_method(model.method)
    step = _bond_increment(value)
    for item in (ground, upper):
        center = diatomic_eom.bond_length(item)
        if center <= step or center - step / 2 >= center or center + step / 2 <= center:
            raise ValueError("bond_step_angstrom must give distinct and positive bond lengths")
    return step


def _radial_minimum(
    backend: Psi4, item: StateInput, out: Path, role: str, step: float
) -> tuple[StationaryPoint | None, dict]:
    start = perf_counter()
    details: dict = {"state": item.state.id, "electronic_state": item.electronic_state}
    try:
        computed, fit = diatomic_eom.minimum(
            backend, item, out, role, step, excited=role == "lowest_singlet_pi"
        )
    except BackendError as error:
        point = None
        details.update(status="unavailable", reason=str(error))
    else:
        point = computed
        details.update(
            **asdict(computed),
            **fit,
            status="computed",
            zpe_eV=zero_point_eV(computed.frequencies_cm),
        )
    details["output"] = [
        asset_reference(path, out) for path in sorted((out / "logs").glob(f"{role}-*.out"))
    ]
    details["wall_time_s"] = perf_counter() - start
    return point, details


def _job_inputs(raw: bytes) -> tuple[Model, StateInput, StateInput, str, float | None]:
    document = yamlio.mapping(
        yamlio.load(raw),
        "electronic job",
        {"model", "ground", "lowest_triplet", "lowest_singlet_pi", "bond_step_angstrom"},
    )
    model = Model.from_document(document.get("model"))
    if ("lowest_triplet" in document) == ("lowest_singlet_pi" in document):
        raise ValueError("declare exactly one of lowest_triplet or lowest_singlet_pi")
    ground = _endpoint(document.get("ground"), "ground", 1)
    same_spin = "lowest_singlet_pi" in document
    role = "lowest_singlet_pi" if same_spin else "lowest_triplet"
    upper = _endpoint(document[role], role, 1 if same_spin else 3)
    _same_nuclei(ground, upper)
    step = None
    if same_spin:
        step = _bond_step(document.get("bond_step_angstrom"), model, ground, upper)
    elif "bond_step_angstrom" in document:
        raise ValueError("bond_step_angstrom applies only to lowest_singlet_pi")
    return model, ground, upper, role, step


def run_job(job: Path, out: Path, *, threads: int, memory: str) -> int:
    raw = job.read_bytes()
    try:
        model, ground, upper, role, step = _job_inputs(raw)
    except ValueError as error:
        raise CalculationInputError(str(error)) from error
    backend = Psi4(model, threads=threads, memory=memory)
    input_reference = archive_input(out, raw)
    logs = out / "logs"
    logs.mkdir()
    if step is None:
        reference, ground_details = _minimum(backend, ground, logs / "ground.out", out)
        excited, excited_details = _minimum(backend, upper, logs / "triplet.out", out)
        scope = (
            "Two state-specific local minima with separate geometry relaxation and harmonic ZPE. "
            "Term assignments and the lowest-triplet ordering are supplied by the requester. "
            "Spin checks apply to the reference determinant; fine structure is unresolved."
        )
        settings = {"spin_squared_tolerance": SPIN_SQUARED_TOLERANCE}
    else:
        reference, ground_details = _radial_minimum(backend, ground, out, "ground", step)
        excited, excited_details = _radial_minimum(backend, upper, out, role, step)
        scope = (
            "Closed-shell ground and assigned lowest singlet Pi of a neutral "
            "heteronuclear diatomic. "
            "Local parabolic CCSD and EOM-CCSD bond curves with harmonic ZPE and frozen cores. "
            "B1/B2 degeneracy and the next B1 gap are checked at the sampled radii. "
            "Electronic term assignments and the applicability of the single-reference model "
            "are supplied by the requester; rotation and fine structure are unresolved."
        )
        settings = {
            "bond_step_angstrom": step,
            "root_resolution_hartree": diatomic_eom.ROOT_RESOLUTION_HARTREE,
        }
    result = _gap(reference, excited)
    report = {
        "version": 1,
        "definition": DEFINITION,
        "model": asdict(model),
        "engine": {
            "name": "Psi4",
            "version": backend.engine.__version__,
            "threads": threads,
            "memory": memory,
        },
        "input": input_reference,
        "scope": scope,
        **settings,
        "ground": ground_details,
        role: excited_details,
        **result,
    }
    return _publish_gap(out, upper, ground, role, report)


def _publish_gap(out: Path, upper: StateInput, ground: StateInput, role: str, report: dict) -> int:
    path = out / "electronic.json"
    content = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    source = {"provider": "psi4_calculation", "collection": "gas_phase_electronic_terms"}
    records = []
    if report["status"] == "computed":
        original_report = {"path": path.name, "sha256": sha256(content).hexdigest()}
        records = [
            {
                "species": upper.state.id,
                "related_state": ground.state.id,
                "phase": "gas",
                "property": "excitation_energy_eV",
                "value": report["excitation_energy_eV"],
                "unit": "eV",
                "definition": DEFINITION,
                "method": "calculated",
                "tier": "imported",
                "status": "imported",
                "review_scope": ["excitation_energy_eV"],
                "calculation_assets": calculation_files(
                    original_report,
                    report["input"],
                    report["ground"].get("output"),
                    report[role].get("output"),
                ),
                "source_declaration": {
                    "report": original_report,
                    "model": report["model"],
                    "engine": report["engine"],
                    "input": report["input"],
                    "terms": {
                        role: {
                            key: report[role][key]
                            for key in ("state", "electronic_state", "spin_squared", "output")
                            if report[role].get(key) is not None
                        }
                        for role in ("ground", role)
                    },
                    "electronic_gap_eV": report["electronic_gap_eV"],
                    "delta_harmonic_zpe_eV": report["delta_harmonic_zpe_eV"],
                    "scope": report["scope"],
                },
            }
        ]
    publish_calculation(out, {path.name: content}, source, records)
    print(f"Electronic term gap: {report['status']}; report: {path}")
    return 0 if report["status"] == "computed" else 1


INPUT_FILE = "job.yaml"
REPORT_FILE = "electronic.json"
USES_ENGINE = True


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    upper = job.get("lowest_triplet", job.get("lowest_singlet_pi", {}))
    if not isinstance(upper, dict) or not isinstance(job.get("ground"), dict):
        raise ValueError("electronic job requires ground and upper-state declarations")
    state_name, ground_name = upper.get("state"), job["ground"].get("state")
    state = parse_state_id(state_name) if isinstance(state_name, str) else None
    ground = parse_state_id(ground_name) if isinstance(ground_name, str) else None
    if state is None or ground is None:
        raise ValueError("electronic job requires identified ground and upper states")
    return (DataRequest(state.id, "excitation_energy_eV", ground.id, DEFINITION),), ("gap",)


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    report = json.loads((out / REPORT_FILE).read_bytes())
    status = "produced" if report["status"] == "computed" else "failed"
    details = (report["ground"], report.get("lowest_triplet", report.get("lowest_singlet_pi")))
    reason = "; ".join(
        item["reason"] for item in details if item and item.get("reason")
    ) or report.get("reason", "")
    if status == "failed" and any(
        item and item.get("failure_stage") == "state_identity" for item in details
    ):
        status = "identity_unresolved"
    return tuple(
        DataAttempt(
            request,
            status,
            reason,
            "compute.electronic",
            output=output,
            records=(0,) if status == "produced" else (),
        )
        for request, output in zip(requests, outputs, strict=True)
    )


def term_gap_targets(request: DataRequest, inputs: dict) -> tuple[StateCandidate, StateCandidate]:
    if (
        request.reference
        or request.definition not in {None, DEFINITION}
        or (request.conditions and request.conditions != {"gas_temperature_K": 0})
    ):
        raise prepare.RequestUnavailable("this electronic model supplies an adiabatic 0 K term gap")
    upper, ground = parse_state_id(request.target), parse_state_id(request.related_state or "")
    for state, is_ground in ((upper, False), (ground, True)):
        if issue := electronic_term_problem(state, ground=is_ground):
            raise prepare.RequestUnavailable(issue[1], issue[0])
    upper, ground = cast(StateCandidate, upper), cast(StateCandidate, ground)
    if not same_nuclear_system(ground, upper):
        raise prepare.RequestUnavailable(
            "electronic term and reference identify different particles", "identity_unresolved"
        )
    if inputs.get("state_model") == "lowest_singlet_pi" and not singlet_pi_scope(upper):
        raise prepare.RequestUnavailable(
            "the singlet Pi calculation requires a heteronuclear diatomic"
        )
    return ground, upper


def _electronic_job(request: DataRequest, inputs: dict) -> dict:
    ground, upper = term_gap_targets(request, inputs)
    role = inputs.get("state_model")
    if role is None:
        raise prepare.RequestUnavailable(
            "specify state_model lowest_triplet or lowest_singlet_pi", "needs_input"
        )
    prepare.require_model(inputs)
    if role == "lowest_singlet_pi" and "bond_step_angstrom" not in inputs:
        raise prepare.RequestUnavailable(
            "specify bond_step_angstrom for the radial EOM model", "needs_input"
        )
    geometries = prepare.state_inputs(inputs.get("states"), {ground.id, upper.id})
    _require_multiplicity(geometries[ground.id].get("multiplicity"), "ground", 1)
    _require_multiplicity(
        geometries[upper.id].get("multiplicity"), role, 3 if role == "lowest_triplet" else 1
    )
    job = {
        "model": inputs["model"],
        "ground": {"state": ground.id, **geometries[ground.id]},
        role: {"state": upper.id, **geometries[upper.id]},
    }
    if "bond_step_angstrom" in inputs:
        job["bond_step_angstrom"] = inputs["bond_step_angstrom"]
    return job


def validate_inputs(inputs: dict) -> None:
    yamlio.mapping(
        inputs, "electronic inputs", {"model", "states", "state_model", "bond_step_angstrom"}
    )
    prepare.validate_molecular_inputs(inputs)
    if "state_model" in inputs and inputs["state_model"] not in (
        "lowest_triplet",
        "lowest_singlet_pi",
    ):
        raise ValueError("state_model must be lowest_triplet or lowest_singlet_pi")
    if inputs.get("state_model") == "lowest_singlet_pi":
        method = inputs.get("model", {}).get("method")
        if method is not None:
            _radial_method(method)
    if "bond_step_angstrom" in inputs:
        if inputs.get("state_model") == "lowest_triplet":
            raise ValueError("bond_step_angstrom applies only to lowest_singlet_pi")
        _bond_increment(inputs["bond_step_angstrom"])


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    jobs, blocked = [], []
    for request in requests:
        try:
            scientific = _electronic_job(request, inputs)
        except prepare.RequestUnavailable as error:
            blocked.append(prepare.unavailable(request, "electronic", str(error), error.status))
            continue
        jobs.append(
            PreparedJob(
                "compute.electronic",
                prepare.job_payload(scientific),
                (request,),
                ("gap",),
                resources,
            )
        )
    return tuple(jobs), tuple(blocked)


FILE_FIELDS: frozenset[str] = frozenset()


DESCRIPTION = "compute a specified relaxed electronic term gap"


def supports(request: DataRequest) -> bool:
    state = parse_state_id(request.target)
    return (
        request.quantity == "excitation_energy_eV"
        and state is not None
        and state.state.manifold == "electronic"
    )
