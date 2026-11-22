"""Assign approximate vibrational and rotational energies from one gas endpoint."""

from __future__ import annotations

import json
import re
from collections.abc import Mapping
from hashlib import sha256
from pathlib import Path
from typing import cast

from reactgen import yamlio
from reactgen.calculation_checks import _number, _positive_integers, _rotation, _vibrations
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.energy import ground_reference_state
from reactgen.model import ReactionCandidate, StateCandidate
from reactgen.structure import physical_state_id
from reactgen_compute import prepare
from reactgen_compute.archive import (
    archived_endpoint_files,
    calculation_files,
    publish_calculation,
    read_endpoint_report,
)


def _ground(value: object) -> StateCandidate:
    state = parse_state_id(value) if isinstance(value, str) else None
    if (
        state is None
        or state.phase != "gas"
        or state.state.kind != "ground"
        or state.state.resolution != "resolved"
        or sum(state.composition.values()) < 2
    ):
        raise ValueError("state must identify a gas-phase molecular ground endpoint")
    return state


def _snapshot_record(ground: StateCandidate, level: dict, source: dict, provenance: dict) -> dict:
    # Use the same identity as a named Registry vibration such as SiH4@v4=1.
    # Rotational records carry an explicit kind because their labels also start with v.
    kind = "resolved" if level["kind"] == "vibrational" else level["kind"]
    record = {
        "species": state_id(
            ground.composition,
            ground.charge,
            kind,
            level["label"],
            resolution="resolved",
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
        "source_declaration": {**provenance, "level": level},
    }
    if "J" in level:
        record["J"] = str(level["J"])
    return record


def run_job(job: Path, out: Path) -> Path:
    original = job.read_bytes()
    data = yamlio.mapping(
        yamlio.load(original),
        "levels job",
        {"endpoint_report", "state", "vibrations", "mode_resolution_cm", "rotation"},
    )
    ground = _ground(data.get("state"))
    source_file = data.get("endpoint_report")
    if not isinstance(source_file, str) or not source_file.strip():
        raise ValueError("endpoint_report must identify a completed endpoint report.json")
    archive_path = (job.parent / source_file).resolve()
    if archive_path.is_dir():
        archive_path = archive_path / "report.json"
    archive, digest = read_endpoint_report(
        archive_path, required_states=(ground.id,), stage="baseline"
    )
    endpoint = archive["states"].get(ground.id)
    if not endpoint or endpoint.get("status") != "computed":
        raise ValueError(f"{ground.id}: a completed stationary endpoint in the archive is required")
    frequencies = cast(list[float], endpoint["frequencies_cm"])
    resolution = _number(data.get("mode_resolution_cm", 0), "mode_resolution_cm")
    if resolution < 0 or ("mode_resolution_cm" in data and "vibrations" not in data):
        raise ValueError("mode_resolution_cm must be nonnegative and applies to vibrations")
    levels = []
    if "vibrations" in data:
        levels.extend(_vibrations(data["vibrations"], frequencies, resolution))
    if "rotation" in data:
        levels.extend(_rotation(data["rotation"], ground, endpoint))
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
    report = (
        json.dumps({**provenance, "levels": levels}, indent=2, allow_nan=False) + "\n"
    ).encode()
    copies["levels-input.yaml"] = original
    copies["levels.json"] = report
    references = calculation_files(
        {"path": "levels-input.yaml", "sha256": sha256(original).hexdigest()},
        {"path": "levels.json", "sha256": sha256(report).hexdigest()},
        references,
    )
    records = [
        _snapshot_record(ground, level, source, provenance) | {"calculation_assets": references}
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
                "resolved",
                f"{vibration['mode']}=1",
                resolution="resolved",
                structure=ground.structure,
            )
        )
    rotation = yamlio.mapping(job.get("rotation", {}), "rotation", {"electronic_symmetry", "J"})
    for quantum in _positive_integers(rotation.get("J"), "rotation.J") if rotation else []:
        targets.append(
            state_id(
                ground.composition,
                ground.charge,
                "rotational",
                f"v=0, J={quantum}",
                resolution="resolved",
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
        item = report["levels"][int(output.removeprefix("level:"))]
        status, reason = (
            ("produced", "")
            if "energy_eV" in item
            else ("failed", item.get("reason", "level unavailable"))
        )
        attempts.append(DataAttempt(request, status, reason, "compute.levels", output=output))
    return tuple(attempts)


def _level_job(request: DataRequest, inputs: dict) -> dict:
    state, ground = parse_state_id(request.target), parse_state_id(request.related_state or "")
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
    parent = prepare.parent_path(inputs.get("endpoint_report"))
    job: dict = {"endpoint_report": parent, "state": ground.id}
    if state.state.manifold == "vibrational":
        if request.definition not in {
            None,
            "harmonic_fundamental",
        } or not state.state.label.endswith("=1"):
            raise prepare.RequestUnavailable(
                "only assigned one-quantum harmonic levels are supported"
            )
        mode = state.state.label.removesuffix("=1")
        indices = _mode_indices(inputs.get("mode_indices", {}), request.target)
        job["vibrations"] = [{"mode": mode, "indices": indices}]
        if "mode_resolution_cm" in inputs:
            job["mode_resolution_cm"] = inputs["mode_resolution_cm"]
    else:
        matched = re.fullmatch(r"v=0, J=(\d+)", state.state.label)
        if (
            request.definition not in {None, "rigid_rotor_at_equilibrium_geometry"}
            or matched is None
        ):
            raise prepare.RequestUnavailable("the requested rigid-rotor level is not supported")
        if "electronic_symmetry" not in inputs:
            raise prepare.RequestUnavailable("specify the rotor electronic_symmetry", "needs_input")
        job["rotation"] = {
            "electronic_symmetry": inputs.get("electronic_symmetry"),
            "J": [int(matched[1])],
        }
    return job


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


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    declared = yamlio.mapping(
        inputs,
        "levels inputs",
        {"endpoint_report", "mode_indices", "mode_resolution_cm", "electronic_symmetry"},
    )
    jobs, blocked = [], []
    for request in requests:
        try:
            scientific = _level_job(request, declared)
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


def supports(request: DataRequest) -> bool:
    state = parse_state_id(request.target)
    return (
        request.quantity == "excitation_energy_eV"
        and state is not None
        and state.state.manifold in {"vibrational", "rotational"}
    )
