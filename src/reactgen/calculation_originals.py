"""Parse preserved calculation originals and check shared scalar prerequisites."""

from __future__ import annotations

import json
from collections.abc import Mapping
from math import fsum, isclose, isfinite
from typing import TypeGuard, cast

import yaml

from reactgen import yamlio
from reactgen.balance import mass_inventory
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.model import StateCandidate
from reactgen.records import (
    ReactionRecord,
    StateRecord,
)
from reactgen.stationary_models import SPIN_SQUARED_TOLERANCE, zero_point_eV
from reactgen.thermo import molecular_motion
from reactgen.units import energy_eV


def archived_document(original: str | bytes) -> dict:
    """Parse a preserved JSON report or YAML input, rejecting duplicate keys."""
    try:
        try:
            value = json.loads(original, object_pairs_hook=_unique_json_pairs)
        except json.JSONDecodeError:
            value = yamlio.load(original)
    except (UnicodeDecodeError, yaml.YAMLError) as error:
        raise ValueError("calculation original is not valid JSON or YAML") from error
    if not isinstance(value, dict):
        raise ValueError("calculation original must be a mapping")
    return value


def _unique_json_pairs(pairs: list[tuple[str, object]]) -> dict:
    value: dict[str, object] = {}
    for key, item in pairs:
        if key in value:
            raise ValueError(f"duplicate key in calculation original: {key!r}")
        value[key] = item
    return value


def finite_number(value: object) -> TypeGuard[int | float]:
    return isinstance(value, int | float) and not isinstance(value, bool) and isfinite(value)


def check_endpoint_energy(key: str, state: dict) -> None:
    try:
        molecular_motion(
            state.get("geometry_bohr"), state.get("masses_amu"), state.get("frequencies_cm")
        )
    except ValueError as error:
        raise ValueError(f"{key}: {error}") from error
    electronic, zpe = endpoint_components(
        key, state.get("energy_hartree"), state.get("frequencies_cm")
    )
    written = state.get("e0_eV")
    if not finite_number(written) or not isclose(
        written, electronic + zpe, rel_tol=0.0, abs_tol=1e-9
    ):
        raise ValueError(f"{key}: archived E0 disagrees with electronic energy and harmonic ZPE")


def endpoint_components(key: str, native: object, modes: object) -> tuple[float, float]:
    if not (
        finite_number(native)
        and isinstance(modes, list)
        and all(finite_number(mode) and mode > 0 for mode in modes)
    ):
        raise ValueError(f"{key}: endpoint requires finite energy and real harmonic modes")
    electronic = energy_eV(native, "Hartree")
    if electronic is None:
        raise ValueError(f"{key}: endpoint energy is outside the numerical range")
    return electronic, zero_point_eV(modes)


def original_report(
    record: StateRecord | ReactionRecord, reports: Mapping[str, dict], assets: set[str]
) -> dict:
    declaration = cast(dict, record.source_declaration)
    reference = declaration.get("report")
    return reports.get(cast(dict, reference)["sha256"], {}) if has_asset(reference, assets) else {}


def calculation_target_states(record: StateRecord | ReactionRecord) -> tuple[StateCandidate, ...]:
    """Read named physical roles needed by a quantity, without graph inference.

    These targets let evidence matching retain any required correspondence.
    Model names and arbitrary strings are not species. Numerical acceptance
    still verifies the target declarations and original files against the job.
    """
    if record.provenance.provider != "psi4_calculation":
        return ()
    declaration = record.source_declaration
    if not isinstance(declaration, dict):
        return ()
    collection = record.provenance.collection
    if collection == "gas_phase_endpoints":
        names = _endpoint_target_names(declaration.get("quantity_components"))
    else:
        reference = declaration.get("report")
        digest = reference.get("sha256") if isinstance(reference, dict) else None
        text = record.calculation_reports.get(digest) if isinstance(digest, str) else None
        if text is None:
            return ()
        try:
            report = archived_document(text)
        except ValueError:
            return ()
        names = _reported_target_names(collection, report)
    found = {
        state.id: state
        for name in names
        if isinstance(name, str) and (state := parse_state_id(name)) is not None
    }
    return tuple(found[name] for name in sorted(found))


def _endpoint_target_names(entry: object) -> tuple:
    if not isinstance(entry, dict):
        return ()
    if entry.get("quantity") in {"delta_e_eV", "dissociation_energy_eV"}:
        return _reaction_quantity_target_names(entry.get("target"))
    if entry.get("quantity") not in {
        "ionization_energy_eV",
        "electron_affinity_eV",
        "enthalpy_formation_eV",
    }:
        return ()
    references = entry.get("atomic_references", ())
    if not isinstance(references, list | tuple):
        references = ()
    return (
        entry.get("target"),
        entry.get("related_state"),
        *(reference.get("state") for reference in references if isinstance(reference, dict)),
    )


def _reaction_quantity_target_names(value: object) -> tuple[str, ...]:
    parsed = parse_equation(value) if isinstance(value, str) else None
    if parsed is None:
        return ()
    coefficients: dict[str, list[float]] = {}
    for sign, side in ((-1, parsed[0][2]), (1, parsed[0][3])):
        for name, count in side:
            coefficients.setdefault(name, []).append(sign * count)
    return tuple(name for name, counts in coefficients.items() if fsum(counts))


def _reported_target_names(collection: str | None, report: dict) -> tuple:
    if collection == "gas_phase_rrho":
        return _reaction_quantity_target_names(report.get("equation"))
    if collection == "gas_state_levels":
        return (report.get("state"),)
    if collection == "gas_phase_electronic_terms":
        return tuple(
            endpoint.get("state")
            for role in ("ground", "lowest_triplet", "lowest_singlet_pi")
            if isinstance(endpoint := report.get(role), dict)
        )
    if collection == "gas_phase_mapped_barriers":
        points = report.get("stationary_points")
        endpoints = points.get("endpoints") if isinstance(points, dict) else None
        return tuple(endpoints) if isinstance(endpoints, dict) else ()
    return ()


def numerically_equal(actual: object, expected: object) -> bool:
    if expected is None or isinstance(expected, str | bool):
        return actual == expected and type(actual) is type(expected)
    if isinstance(expected, dict):
        return (
            isinstance(actual, dict)
            and actual.keys() == expected.keys()
            and all(numerically_equal(actual[key], value) for key, value in expected.items())
        )
    if isinstance(expected, list):
        return (
            isinstance(actual, list)
            and len(actual) == len(expected)
            and all(numerically_equal(a, b) for a, b in zip(actual, expected, strict=True))
        )
    return (
        finite_number(actual)
        and finite_number(expected)
        and isclose(actual, expected, rel_tol=0, abs_tol=1e-9)
    )


def has_asset(reference: object, assets: set[str]) -> bool:
    return (
        isinstance(reference, dict)
        and isinstance(reference.get("sha256"), str)
        and reference["sha256"] in assets
    )


def endpoint_inventory_matches(point: dict, state: StateCandidate) -> bool:
    atoms = point.get("atoms")
    coordinates = point.get("geometry_bohr")
    if not (
        isinstance(atoms, list)
        and bool(atoms)
        and all(isinstance(atom, str) for atom in atoms)
        and isinstance(coordinates, list)
        and len(atoms) == len(coordinates)
    ):
        return False
    masses = point.get("mass_numbers", [None] * len(atoms))
    if not (
        isinstance(masses, list)
        and len(masses) == len(atoms)
        and all(mass is None or (type(mass) is int and mass > 0) for mass in masses)
    ):
        return False
    observed: dict[str, int] = {}
    for atom, mass in zip(atoms, masses, strict=True):
        nucleus = f"{mass}{atom}" if mass is not None else atom
        observed[nucleus] = observed.get(nucleus, 0) + 1
    return mass_inventory(state) == observed


def reference_spin_matches(point: dict) -> bool:
    multiplicity, spin = point.get("multiplicity"), point.get("spin_squared")
    tolerance = point.get("spin_squared_tolerance")
    return (
        type(multiplicity) is int
        and multiplicity >= 1
        and finite_number(spin)
        and finite_number(tolerance)
        and 0 < tolerance <= SPIN_SQUARED_TOLERANCE
        and abs(spin - (multiplicity - 1) * (multiplicity + 1) / 4) <= tolerance
        and isinstance(point.get("electronic_state"), str)
        and point["electronic_state"].strip()
    )
