"""Ideal-gas RRHO differences from archived ground-state endpoint calculations."""

from __future__ import annotations

import json
from dataclasses import asdict
from math import fsum
from pathlib import Path

from reactgen import yamlio
from reactgen.balance import conservation
from reactgen.calculation_inputs import state_input_mapping
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_equation
from reactgen.data_requests import DataAttempt, DataRequest
from reactgen.model import ELECTRON, Term, stoichiometric_difference
from reactgen.thermo import ThermalModelUnavailable, ThermalPoint, _count, _positive, rrho
from reactgen_compute.archive import (
    archived_endpoint_files,
    endpoint_report_checksum,
    read_endpoint_report,
)
from reactgen_compute.errors import CalculationFailed
from reactgen_compute.observables import write_result


def _reaction(equation: object) -> dict[str, float]:
    parsed = parse_equation(equation) if isinstance(equation, str) else None
    if parsed is None or parsed[0][0] is not None:
        raise ValueError("equation must describe a balanced gas reaction without M")
    key, states = parsed
    if any(state.phase != "gas" or state.id == ELECTRON for state in states):
        raise ValueError(
            "RRHO in this job applies to gas atoms and molecules, excluding free electrons"
        )
    left, right = tuple(Term(*term) for term in key[2]), tuple(Term(*term) for term in key[3])
    balance = conservation(left, right, {state.id: state for state in states})
    if not (balance.elements_conserved and balance.charge_conserved) or (
        balance.isotope_conflicts or balance.isotope_unresolved
    ):
        raise ValueError("equation must conserve elements, charge and identified nuclei")
    return stoichiometric_difference(left, right)


def _point(
    archive: dict, state: str, declared: object, temperature: float, pressure: float
) -> ThermalPoint:
    info = yamlio.mapping(declared, state, {"symmetry_number", "electronic_degeneracy"})
    value = archive["states"].get(state)
    if not isinstance(value, dict):
        raise ValueError(f"{state}: a completed endpoint in the archive is required")
    if value.get("status") != "computed":
        reason = value.get("reason") or "the selected endpoint stage did not complete"
        raise CalculationFailed(f"{state}: {reason}")
    try:
        return rrho(
            value,
            temperature,
            pressure,
            _count(info.get("symmetry_number"), "symmetry_number"),
            _count(info.get("electronic_degeneracy"), "electronic_degeneracy"),
        )
    except ThermalModelUnavailable as error:
        raise ThermalModelUnavailable(f"{state}: {error}") from error
    except ValueError as error:
        raise ValueError(f"{state}: {error}") from error


def reaction_target(job: dict) -> RequestedReaction | None:
    """Read optional channel context once for standalone and prepared jobs."""
    if "process" not in job:
        if job.get("stabilization") is not None:
            raise ValueError("thermal stabilization requires an explicit process")
        return None
    return RequestedReaction(job.get("equation", ""), job["process"], job.get("stabilization"))


def run_job(job: Path, out: Path) -> Path:
    """Evaluate a specified equation and stage standard reaction quantities for review."""
    raw = job.read_bytes()
    job_data = yamlio.mapping(
        yamlio.load(raw),
        "thermal job",
        {
            "endpoint_report",
            "endpoint_report_sha256",
            "endpoint_stage",
            "equation",
            "process",
            "stabilization",
            "temperature_K",
            "standard_pressure_Pa",
            "states",
        },
    )
    coefficient = _reaction(job_data.get("equation"))
    target = reaction_target(job_data)
    context = target.document() if target is not None else {}
    temperature = _positive(job_data.get("temperature_K"), "temperature_K")
    pressure = _positive(job_data.get("standard_pressure_Pa"), "standard_pressure_Pa")
    source = job_data.get("endpoint_report")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("endpoint_report must identify a completed endpoint report file")
    stage = job_data.get("endpoint_stage", "requested")
    if stage not in ("requested", "baseline"):
        raise ValueError("endpoint_stage must be requested or baseline")
    settings = yamlio.mapping(
        state_input_mapping(job_data.get("states")), "states", set(coefficient)
    )
    archive_path = (job.parent / source).resolve()
    archive, digest = read_endpoint_report(
        archive_path,
        required_states=coefficient.keys(),
        stage=stage,
        expected_sha256=endpoint_report_checksum(job_data),
    )
    refined = stage == "requested" and "electronic_model" in archive
    points = {
        state: _point(archive, state, settings.get(state), temperature, pressure)
        for state in coefficient
    }
    delta_e0 = fsum(coefficient[state] * point.e0_eV for state, point in points.items())
    delta_h = fsum(
        coefficient[state] * point.enthalpy_increment_eV for state, point in points.items()
    )
    delta_g = fsum(coefficient[state] * point.gibbs_increment_eV for state, point in points.items())
    references, copies = archived_endpoint_files(archive_path, digest, archive)
    report = {
        "model": "gas_ideal_rrho",
        "equation": job_data["equation"],
        **{key: context[key] for key in ("process", "stabilization") if key in context},
        "temperature_K": temperature,
        "standard_pressure_Pa": pressure,
        "endpoint_report": {
            "path": references[0]["path"],
            "sha256": digest,
            "engine": archive.get("engine"),
            "stationary_model": archive.get("model"),
            "electronic_model": archive.get("electronic_model" if refined else "model"),
            "calculation_stage": "refined" if refined else "baseline",
        },
        "states": {
            state: {**settings[state], **asdict(point), "coefficient": coefficient[state]}
            for state, point in points.items()
        },
        "delta_e0_eV": delta_e0,
        "delta_h_standard_eV": delta_e0 + delta_h,
        "delta_g_standard_eV": delta_e0 + delta_g,
    }
    conditions = {"temperature_K": temperature, "standard_pressure_Pa": pressure}
    quantities = {
        key: {"value": report[key], "definition": definition, "reaction_conditions": conditions}
        for key, definition in (
            ("delta_h_standard_eV", "standard_reaction_enthalpy"),
            ("delta_g_standard_eV", "standard_reaction_gibbs_energy"),
        )
    }
    return write_result(
        out / "thermal.json",
        report,
        collection="gas_phase_rrho",
        quantities=((job_data["equation"], quantities),),
        calculation={"model": report["model"], "endpoint_report": report["endpoint_report"]},
        input_copy=("thermal-input.yaml", raw),
        target=target,
        original_files=references,
        copies=copies,
    )


INPUT_FILE = "thermal-input.yaml"
REPORT_FILE = "thermal.json"
USES_ENGINE = False


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    reaction = reaction_target(job) or RequestedReaction(job.get("equation", ""), "unspecified")
    conditions = {
        field: job[name]
        for name, field in (
            ("temperature_K", "gas_temperature_K"),
            ("standard_pressure_Pa", "thermochemistry_standard_pressure_Pa"),
        )
        if name in job
    }
    names = ("delta_h_standard_eV", "delta_g_eV")
    return tuple(
        DataRequest(reaction.candidate.id, name, conditions=conditions) for name in names
    ), ("delta_h_standard_eV", "delta_g_standard_eV")


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    report = json.loads((out / REPORT_FILE).read_bytes())
    return tuple(
        DataAttempt(
            request,
            "produced" if output in report else "failed",
            "" if output in report else "quantity absent from thermal report",
            "compute.thermal",
            output=output,
            records=(0,) if output in report else (),
        )
        for request, output in zip(requests, outputs, strict=True)
    )


FILE_FIELDS = frozenset(["endpoint_report"])


DESCRIPTION = "reduce a completed endpoint archive to ideal-gas thermal quantities"


def supports(request: DataRequest) -> bool:
    return request.quantity in {"delta_h_standard_eV", "delta_g_eV"}
