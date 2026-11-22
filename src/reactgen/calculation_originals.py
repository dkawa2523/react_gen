"""Parse preserved calculation originals and check shared scalar prerequisites."""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from math import fsum, isclose, isfinite
from typing import TypeGuard, cast

import yaml

from reactgen import yamlio
from reactgen.balance import mass_inventory
from reactgen.model import StateCandidate
from reactgen.records import (
    ReactionRecord,
    StateRecord,
)
from reactgen.thermo import molecular_motion
from reactgen.units import energy_eV

SPIN_SQUARED_TOLERANCE = 0.05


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


def zero_point_eV(frequencies_cm: Iterable[float]) -> float:
    """Harmonic zero-point sum over physical vibrational modes."""
    return fsum(frequencies_cm) * cast(float, energy_eV(1.0, "cm^-1")) / 2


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
