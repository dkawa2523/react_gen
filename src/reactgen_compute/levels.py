"""Assign approximate vibrational and rotational energies from one gas endpoint."""

from __future__ import annotations

import json
from collections.abc import Mapping
from hashlib import sha256
from math import dist
from pathlib import Path
from typing import cast

from reactgen import yamlio
from reactgen.calculation_inputs import state_input_mapping
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.energy import ground_reference_state
from reactgen.model import ReactionCandidate, StateCandidate
from reactgen.stationary_models import (
    finite_scalar,
    harmonic_fundamental,
    level_component_model,
    rigid_rotor_quantum,
    rotational_levels,
    rotational_model_problem,
)
from reactgen.structure import physical_state_id
from reactgen_compute import prepare
from reactgen_compute.archive import (
    archived_endpoint_files,
    calculation_files,
    endpoint_report_checksum,
    publish_calculation,
    read_endpoint_report,
)
from reactgen_compute.errors import CalculationFailed, CalculationModelUnavailable


def _ground(value: object) -> StateCandidate:
    state = parse_state_id(value) if isinstance(value, str) else None
    if (
        state is None
        or state.phase != "gas"
        or state.state.kind != "ground"
        or state.state.scope not in {"level", "term"}
        or state.identity_scope != "state"
        or sum(state.composition.values()) < 2
    ):
        raise ValueError("state must identify a gas-phase molecular ground endpoint")
    return state


def _snapshot_record(ground: StateCandidate, level: dict, source: dict, declaration: dict) -> dict:
    # Mode assignments and complete v/J levels have different state scopes;
    # a transition classification is not part of the level's physical identity.
    kind = "vibrational" if level["kind"] == "vibrational" else "rovibronic"
    record = {
        "species": state_id(
            ground.composition,
            ground.charge,
            kind,
            level["label"],
            scope="level",
            structure=ground.structure,
        ),
        "related_state": ground.id,
        "phase": "gas",
        "property": "excitation_energy_eV",
        "value": level["energy_eV"],
        "unit": "eV",
        "definition": level["definition"],
        "method": "calculated",
        "tier": "imported",
        "status": "imported",
        "review_scope": ["excitation_energy_eV"],
        "source": source,
        "source_declaration": {**declaration, "level": level},
    }
    if "J" in level:
        record["J"] = str(level["J"])
    return record


def _positive_integers(value: object, name: str) -> list[int]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"{name} must list distinct positive integers")
    if any(type(item) is not int or item < 1 for item in value) or len(set(value)) != len(value):
        raise ValueError(f"{name} must list distinct positive integers")
    return sorted(value)


def _vibration_levels(value: object, frequencies: list[float], resolution: float) -> list[dict]:
    if not isinstance(value, list) or not value:
        raise ValueError("vibrations must list the assigned mode and indices for each fundamental")
    levels = []
    assigned_modes: set[str] = set()
    assigned_indices: set[int] = set()
    for item in value:
        entry = yamlio.mapping(item, "vibration", {"mode", "indices"})
        mode = cast(str, entry.get("mode"))
        indices = _positive_integers(entry.get("indices"), f"{mode} indices")
        level = harmonic_fundamental(mode, indices, frequencies, resolution)
        if mode in assigned_modes or assigned_indices.intersection(indices):
            raise ValueError(f"{mode}: a level label and each mode index can be used only once")
        levels.append(level)
        assigned_modes.add(mode)
        assigned_indices.update(indices)
    return levels


def _rotation_levels(value: object, ground: StateCandidate, endpoint: dict) -> list[dict]:
    entry = yamlio.mapping(value, "rotation", {"electronic_symmetry", "J"})
    geometry, masses = endpoint.get("geometry_bohr"), endpoint.get("masses_amu")
    if (
        not isinstance(geometry, list)
        or len(geometry) != 2
        or any(not isinstance(row, list) or len(row) != 3 for row in geometry)
        or not isinstance(masses, list)
        or len(masses) != 2
    ):
        raise ValueError("rotation requires the archived bond geometry and masses")
    symmetry = entry.get("electronic_symmetry")
    if not isinstance(symmetry, str):
        raise ValueError("rotation.electronic_symmetry must name the electronic symmetry")
    if problem := rotational_model_problem(
        composition=ground.composition,
        charge=ground.charge,
        multiplicity=endpoint["multiplicity"],
        electronic_symmetry=symmetry,
    ):
        raise CalculationModelUnavailable(problem)
    return rotational_levels(
        _positive_integers(entry.get("J"), "rotation.J"),
        composition=ground.composition,
        charge=ground.charge,
        multiplicity=endpoint["multiplicity"],
        electronic_symmetry=symmetry,
        bond_length_bohr=dist(
            *([finite_scalar(x, "endpoint coordinate") for x in row] for row in geometry)
        ),
        masses_amu=masses,
    )


def run_job(job: Path, out: Path) -> Path:
    original = job.read_bytes()
    data = yamlio.mapping(
        yamlio.load(original),
        "levels job",
        {
            "endpoint_report",
            "endpoint_report_sha256",
            "state",
            "vibrations",
            "mode_resolution_cm",
            "rotation",
        },
    )
    ground = _ground(data.get("state"))
    source_file = data.get("endpoint_report")
    if not isinstance(source_file, str) or not source_file.strip():
        raise ValueError("endpoint_report must identify a completed endpoint report file")
    archive_path = (job.parent / source_file).resolve()
    archive, digest = read_endpoint_report(
        archive_path,
        required_states=(ground.id,),
        stage="baseline",
        expected_sha256=endpoint_report_checksum(data),
    )
    endpoint = archive["states"].get(ground.id)
    if not endpoint or endpoint.get("status") != "computed":
        reason = endpoint.get("reason") if endpoint else None
        raise CalculationFailed(
            f"{ground.id}: {reason or 'a completed stationary endpoint in the archive is required'}"
        )
    frequencies = cast(list[float], endpoint["frequencies_cm"])
    resolution = _resolution(data.get("mode_resolution_cm", 0))
    if "mode_resolution_cm" in data and "vibrations" not in data:
        raise ValueError("mode_resolution_cm must be nonnegative and applies to vibrations")
    levels = []
    if "vibrations" in data:
        levels.extend(_vibration_levels(data["vibrations"], frequencies, resolution))
    if "rotation" in data:
        levels.extend(_rotation_levels(data["rotation"], ground, endpoint))
    if not levels:
        raise ValueError("specify vibrations or rotation to calculate")
    references, copies = archived_endpoint_files(archive_path, digest, archive)
    provenance = {
        "state": ground.id,
        "endpoint_report": {
            "path": references[0]["path"],
            "sha256": digest,
            "engine": archive.get("engine"),
            "stationary_model": archive.get("model"),
            "calculation_stage": "baseline",
            "input": archive.get("input"),
            "stationary_output": endpoint["output"],
        },
        "electronic_state": endpoint.get("electronic_state"),
        "mass_numbers": endpoint.get("mass_numbers"),
        "masses_amu": endpoint.get("masses_amu"),
    }
    source = {"provider": "psi4_calculation", "collection": "gas_state_levels"}
    input_reference = {"path": "levels-input.yaml", "sha256": sha256(original).hexdigest()}
    report = (
        json.dumps(
            {**provenance, "input": input_reference, "levels": levels}, indent=2, allow_nan=False
        )
        + "\n"
    ).encode()
    copies["levels-input.yaml"] = original
    copies["levels.json"] = report
    declaration = {
        "input": input_reference,
        "report": {"path": "levels.json", "sha256": sha256(report).hexdigest()},
        "calculation": provenance,
    }
    references = calculation_files(declaration["input"], declaration["report"], references)
    records = [
        _snapshot_record(ground, level, source, declaration) | {"calculation_assets": references}
        for level in levels
    ]
    publish_calculation(out, copies, source, records)
    return out / "levels.json"


INPUT_FILE = "levels-input.yaml"
REPORT_FILE = "levels.json"
USES_ENGINE = False


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    ground = _ground(job.get("state"))
    targets = []
    vibrations = job.get("vibrations", [])
    if not isinstance(vibrations, list):
        raise ValueError("vibrations must list the assigned modes")
    for vibration in vibrations:
        if not isinstance(vibration, dict) or not isinstance(vibration.get("mode"), str):
            raise ValueError("each vibration must name its assigned mode")
        targets.append(
            state_id(
                ground.composition,
                ground.charge,
                "vibrational",
                f"{vibration['mode']}=1",
                scope="level",
                structure=ground.structure,
            )
        )
    rotation = yamlio.mapping(job.get("rotation", {}), "rotation", {"electronic_symmetry", "J"})
    for quantum in _positive_integers(rotation.get("J"), "rotation.J") if rotation else []:
        targets.append(
            state_id(
                ground.composition,
                ground.charge,
                "rovibronic",
                f"v=0, J={quantum}",
                scope="level",
                structure=ground.structure,
            )
        )
    return tuple(
        DataRequest(target, "excitation_energy_eV", ground.id) for target in targets
    ), tuple(f"level:{i}" for i in range(len(targets)))


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    report = json.loads((out / REPORT_FILE).read_bytes())
    attempts = []
    for request, output in zip(requests, outputs, strict=True):
        index = int(output.removeprefix("level:"))
        item = report["levels"][index]
        status, reason = (
            ("produced", "")
            if "energy_eV" in item
            else ("failed", item.get("reason", "level unavailable"))
        )
        attempts.append(
            DataAttempt(
                request,
                status,
                reason,
                "compute.levels",
                output=output,
                records=(index,) if status == "produced" else (),
            )
        )
    return tuple(attempts)


def level_subject(request: DataRequest) -> tuple[str, StateCandidate, StateCandidate]:
    state, ground = parse_state_id(request.target), parse_state_id(request.related_state or "")
    model = _component_model(request, state)
    if model is None:
        raise prepare.RequestUnavailable("the requested level is outside the component models")
    if state is None or ground is None or ground.state.kind != "ground":
        raise prepare.RequestUnavailable(
            "identify the level and its ground-state reference", "identity_unresolved"
        )
    if (
        state.charge != ground.charge
        or ground_reference_state(state, {ground.id: ground}, state.charge) is None
    ):
        raise prepare.RequestUnavailable(
            "level and ground reference identify different particles", "identity_unresolved"
        )
    if request.conditions or request.reference:
        raise prepare.RequestUnavailable(
            "these level differences have no condition-dependent model"
        )
    try:
        _ground(ground.id)
    except ValueError as error:
        raise prepare.RequestUnavailable(str(error)) from error
    if model == "rigid_rotor_at_equilibrium_geometry" and (
        problem := rotational_model_problem(
            composition=ground.composition,
            charge=ground.charge,
        )
    ):
        raise prepare.RequestUnavailable(problem)
    return model, state, ground


def _level_job(request: DataRequest, inputs: dict) -> dict:
    model, state, ground = level_subject(request)
    parent = prepare.parent_path(inputs.get("endpoint_report"))
    job: dict = {"endpoint_report": parent, "state": ground.id}
    if model == "harmonic_fundamental":
        mode = state.state.label.removesuffix("=1")
        indices = _mode_indices(inputs.get("mode_indices", {}), request.target)
        job["vibrations"] = [{"mode": mode, "indices": indices}]
        if "mode_resolution_cm" in inputs:
            job["mode_resolution_cm"] = inputs["mode_resolution_cm"]
    else:
        job["rotation"] = _rotation_input(state, ground, inputs, parent)
    return job


def _rotation_input(
    state: StateCandidate, ground: StateCandidate, inputs: dict, parent: str
) -> dict:
    if "electronic_symmetry" not in inputs:
        raise prepare.RequestUnavailable("specify the rotor electronic_symmetry", "needs_input")
    symmetry = inputs["electronic_symmetry"]
    if not isinstance(symmetry, str) or not symmetry.strip():
        raise ValueError("electronic_symmetry must name the electronic symmetry")
    archive, _ = read_endpoint_report(Path(parent), required_states=(ground.id,), stage="baseline")
    endpoint = archive["states"].get(ground.id)
    if endpoint is None:
        raise ValueError(f"{ground.id}: the parent does not contain the required endpoint")
    if endpoint.get("status") != "computed":
        reason = endpoint.get("reason") or "the endpoint calculation did not complete"
        raise prepare.RequestUnavailable(f"{ground.id}: {reason}", "failed")
    if problem := rotational_model_problem(
        composition=ground.composition,
        charge=ground.charge,
        multiplicity=endpoint["multiplicity"],
        electronic_symmetry=symmetry,
    ):
        raise prepare.RequestUnavailable(problem)
    return {
        "electronic_symmetry": symmetry,
        "J": [cast(int, rigid_rotor_quantum(state.state.label))],
    }


def _mode_indices(modes: object, target: str) -> object:
    if not isinstance(modes, dict):
        raise ValueError("mode_indices must map level targets to archived mode numbers")
    indexed = {physical_state_id(key): value for key, value in modes.items()}
    if len(indexed) != len(modes):
        raise ValueError("mode_indices must not duplicate a physical level")
    indices = indexed.get(physical_state_id(target))
    if indices is None:
        raise prepare.RequestUnavailable(
            "assign archived vibration indices to the requested mode", "needs_input"
        )
    return indices


def _resolution(value: object) -> float:
    resolution = finite_scalar(value, "mode_resolution_cm")
    if resolution < 0:
        raise ValueError("mode_resolution_cm must be nonnegative")
    return resolution


def validate_inputs(inputs: dict) -> None:
    yamlio.mapping(
        inputs,
        "levels inputs",
        {"endpoint_report", "mode_indices", "mode_resolution_cm", "electronic_symmetry"},
    )
    if "endpoint_report" in inputs:
        prepare.declared_parent(inputs["endpoint_report"])
    if "mode_resolution_cm" in inputs:
        _resolution(inputs["mode_resolution_cm"])
    if "electronic_symmetry" in inputs and (
        not isinstance(inputs["electronic_symmetry"], str)
        or not inputs["electronic_symmetry"].strip()
    ):
        raise ValueError("electronic_symmetry must name the electronic symmetry")
    if "mode_indices" in inputs:
        for target, indices in state_input_mapping(inputs["mode_indices"]).items():
            _positive_integers(indices, f"{target} indices")


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    jobs, blocked = [], []
    for request in requests:
        try:
            scientific = _level_job(request, inputs)
        except prepare.RequestUnavailable as error:
            blocked.append(prepare.unavailable(request, "levels", str(error), error.status))
            continue
        jobs.append(
            PreparedJob(
                "compute.levels",
                prepare.job_payload(scientific),
                (request,),
                ("level:0",),
                resources,
            )
        )
    return tuple(jobs), tuple(blocked)


FILE_FIELDS = frozenset(["endpoint_report"])


DESCRIPTION = "calculate assigned harmonic or rigid-rotor levels from an endpoint archive"


def _component_model(request: DataRequest, state: StateCandidate | None) -> str | None:
    """Select the actual assigned component model, independently of display axes.

    A v/J description is rovibronic even when this model computes only the
    explicitly requested rigid-rotor component. No omitted v, electronic term,
    parity, coupling or population is supplied by this dispatch.
    """
    if request.quantity != "excitation_energy_eV":
        return None
    return level_component_model(state, request.definition)


def supports(request: DataRequest) -> bool:
    return _component_model(request, parse_state_id(request.target)) is not None
