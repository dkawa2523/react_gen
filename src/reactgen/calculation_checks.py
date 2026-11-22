"""Checks for numerical use of preserved gas-calculation originals.

These checks qualify an explicitly selected calculated quantity. They do not
approve its scientific source, assert existence, or establish a reaction channel.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import asdict
from math import dist, fsum, isclose, isfinite, pi
from typing import cast

from reactgen import yamlio
from reactgen.balance import mass_inventory
from reactgen.barrier_checks import checked_barrier_quantities
from reactgen.calculation_originals import (
    check_endpoint_energy,
    endpoint_inventory_matches,
    finite_number,
    has_asset,
    reference_spin_matches,
    zero_point_eV,
)
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.electronic_checks import checked_electronic_quantity
from reactgen.model import StateCandidate
from reactgen.records import (
    ReactionObservable,
    ReactionRecord,
    StateRecord,
    normalized_property,
)
from reactgen.structure import physical_equation_key
from reactgen.thermo import rrho
from reactgen.units import ATOMIC_MASS_KG, BOHR_M, JOULE_PER_EV, PLANCK_J_S, energy_eV


def checked_quantities(
    record: StateRecord | ReactionRecord, reports: Mapping[str, dict]
) -> frozenset[str]:
    """Bind supported scalar records to verified originals and completed checks.

    The caller verifies every declared local asset first. Only the currently
    implemented endpoint, RRHO, harmonic-level, electronic-term and mapped-path formats qualify;
    an arbitrary engine-success report supplies no numerical qualification.
    """
    if record.provenance.provider != "psi4_calculation" or record.calculation_asset_error:
        return frozenset()
    declaration = record.source_declaration
    if not isinstance(declaration, dict):
        return frozenset()
    assets = {asset.sha256 for asset in record.calculation_assets}
    collection = record.provenance.collection
    if collection == "gas_phase_endpoints" and record.endpoint_series is not None:
        quantity, digest, stage = record.endpoint_series
        report = reports.get(digest, {})
        entry = declaration.get("quantity_components")
        if (
            isinstance(entry, dict)
            and _endpoint_record_matches(record, entry, report)
            and _checked_endpoint_quantity(report, entry, stage, assets)
        ):
            return frozenset({quantity})
    if collection in {"gas_phase_rrho", "gas_state_levels"}:
        return _checked_derived_quantities(record, reports, assets)
    if collection == "gas_phase_electronic_terms" and isinstance(record, StateRecord):
        return checked_electronic_quantity(record, reports, assets)
    if collection == "gas_phase_mapped_barriers" and isinstance(record, ReactionRecord):
        return checked_barrier_quantities(record, reports, assets)
    return frozenset()


def _checked_derived_quantities(
    record: StateRecord | ReactionRecord, reports: Mapping[str, dict], assets: set[str]
) -> frozenset[str]:
    collection = record.provenance.collection
    name = "thermal.json" if collection == "gas_phase_rrho" else "levels.json"
    originals = [
        (asset.sha256, reports[asset.sha256])
        for asset in record.calculation_assets
        if (
            asset.sha256 in reports
            and (asset.original_path or asset.path).replace("\\", "/").endswith("/" + name)
        )
        or (asset.sha256 in reports and (asset.original_path or asset.path) == name)
    ]
    if len(originals) == 1:
        digest, report = originals[0]
        if not _derived_report_matches(record, report, digest, assets):
            return frozenset()
        reference = report.get("endpoint_report")
        if has_asset(reference, assets):
            reference = cast(dict, reference)
            endpoints = reports.get(reference["sha256"], {})
            stage = reference.get("calculation_stage", "baseline")
            if collection == "gas_phase_rrho" and isinstance(record, ReactionRecord):
                return _checked_thermal_quantities(record, report, endpoints, stage, assets)
            if collection == "gas_state_levels" and isinstance(record, StateRecord):
                return _checked_level_quantities(record, report, endpoints, stage, assets)
    return frozenset()


def _derived_report_matches(
    record: StateRecord | ReactionRecord, report: dict, digest: str, assets: set[str]
) -> bool:
    declaration = cast(dict, record.source_declaration)
    if isinstance(record, ReactionRecord):
        reference, original = declaration.get("report"), declaration.get("input")
        return (
            isinstance(reference, dict)
            and reference.get("sha256") == digest
            and has_asset(original, assets)
            and declaration.get("calculation")
            == {"model": report.get("model"), "endpoint_report": report.get("endpoint_report")}
            and report.get("process", record.process) == record.process
            and report.get("stabilization", record.stabilization) == record.stabilization
        )
    return all(
        declaration.get(key) == value for key, value in report.items() if key != "levels"
    ) and any(
        (asset.original_path or asset.path).replace("\\", "/").rsplit("/", 1)[-1]
        == "levels-input.yaml"
        for asset in record.calculation_assets
    )


def _endpoint_stage(report: dict, target: str, stage: str) -> dict | None:
    if (
        report.get("version") != 1
        or not isinstance(stage, str)
        or stage not in {"baseline", "refined"}
    ):
        return None
    states = report.get("states")
    if not isinstance(states, dict) or not isinstance(point := states.get(target), dict):
        return None
    point = point.copy()
    if stage == "baseline" and "electronic_model" in report:
        baseline = point.get("baseline")
        if not isinstance(baseline, dict):
            return None
        point.update(baseline)
    return point


def _checked_endpoint(report: dict, target: str, stage: str, assets: set[str]) -> dict | None:
    point = _endpoint_stage(report, target, stage)
    if point is None:
        return None
    if point.get("status") != "computed":
        return None
    references = [report.get("input"), point.get("output")]
    if stage == "refined":
        refinement = point.get("electronic_refinement")
        if "electronic_model" not in report or not isinstance(refinement, dict):
            return None
        references.append(refinement.get("output"))
    if not all(has_asset(reference, assets) for reference in references):
        return None
    state = parse_state_id(target)
    if state is None or point.get("charge") != state.charge:
        return None
    if not reference_spin_matches(point):
        return None
    try:
        check_endpoint_energy(target, point)
    except ValueError:
        return None
    if not endpoint_inventory_matches(point, state):
        return None
    return point


def _endpoint_record_matches(
    record: StateRecord | ReactionRecord, entry: dict, report: dict
) -> bool:
    quantity = record.endpoint_series[0] if record.endpoint_series else ""
    declaration = cast(dict, record.source_declaration)
    if any(declaration.get(key) != report.get(key) for key in ("model", "engine", "input")):
        return False
    if isinstance(record, ReactionRecord):
        prop = record.energy_properties.get(quantity)
        return prop is not None and prop.definition == "products_minus_reactants"
    prop = record.properties.get(quantity)
    if prop is None:
        return False
    if quantity == "enthalpy_formation_eV":
        return prop.formation_reference is not None and asdict(
            prop.formation_reference
        ) == entry.get("formation_reference")
    states = report.get("states")
    if not isinstance(states, dict) or not isinstance(
        point := states.get(entry.get("target")), dict
    ):
        return False
    expected = "atomic" if len(point.get("atoms", ())) == 1 else "adiabatic"
    return prop.definition == expected


def _checked_endpoint_quantity(report: dict, entry: dict, stage: str, assets: set[str]) -> bool:
    """Check the native-energy sum after target/value/stage binding by the reader."""
    coefficients = _quantity_coefficients(entry)
    if coefficients is None:
        return False
    points = {target: _checked_endpoint(report, target, stage, assets) for target in coefficients}
    if any(point is None for point in points.values()):
        return False
    electronic = fsum(
        cast(dict, points[target])["energy_hartree"] * count
        for target, count in coefficients.items()
    )
    zpe = fsum(
        zero_point_eV(cast(dict, points[target])["frequencies_cm"]) * count
        for target, count in coefficients.items()
    )
    value = cast(float, energy_eV(electronic, "Hartree")) + zpe
    if entry.get("quantity") == "enthalpy_formation_eV":
        atomic = _checked_atomic_formation_sum(entry, coefficients)
        if atomic is None:
            return False
        value += atomic
    return finite_number(entry.get("value")) and isclose(
        value, entry["value"], rel_tol=0, abs_tol=1e-9
    )


def _checked_atomic_formation_sum(entry: dict, coefficients: dict[str, float]) -> float | None:
    references = entry.get("atomic_references")
    if not isinstance(references, list) or not references:
        return None
    terms = []
    for reference in references:
        if not isinstance(reference, dict) or not isinstance(target := reference.get("state"), str):
            return None
        state = parse_state_id(target)
        if state is None or state.id not in coefficients:
            return None
        try:
            prop = normalized_property(
                {key: item for key, item in reference.items() if key != "state"},
                quantity="enthalpy_formation_eV",
            )
        except ValueError:
            return None
        value = energy_eV(prop.value, prop.unit) if prop.value is not None else None
        if (
            not prop.reviewed_for("enthalpy_formation_eV")
            or value is None
            or prop.formation_reference is None
            or asdict(prop.formation_reference) != entry.get("formation_reference")
        ):
            return None
        terms.append(-coefficients[state.id] * value)
    total = fsum(terms)
    written = entry.get("atomic_formation_sum_eV")
    return (
        total
        if finite_number(written) and isclose(total, written, rel_tol=0, abs_tol=1e-9)
        else None
    )


def _quantity_coefficients(entry: dict) -> dict[str, float] | None:
    quantity, target, related = (
        entry.get("quantity"),
        entry.get("target"),
        entry.get("related_state"),
    )
    if quantity in {"delta_e_eV", "dissociation_energy_eV"}:
        parsed = parse_equation(target) if isinstance(target, str) else None
        if parsed is None:
            return None
        values: dict[str, float] = {}
        for sign, side in ((-1, parsed[0][2]), (1, parsed[0][3])):
            for state, count in side:
                if state != "e":
                    values[state] = values.get(state, 0) + sign * count
        return {state: count for state, count in values.items() if count}
    if (
        quantity in {"ionization_energy_eV", "electron_affinity_eV"}
        and isinstance(target, str)
        and isinstance(related, str)
    ):
        sign = 1 if quantity == "ionization_energy_eV" else -1
        return {target: -sign, related: sign}
    if quantity == "enthalpy_formation_eV" and isinstance(target, str):
        return _formation_coefficients(target, entry.get("atomic_references"))
    return None


def _formation_coefficients(target: str, references: object) -> dict[str, float] | None:
    state = parse_state_id(target)
    if state is None or not isinstance(references, list):
        return None
    remaining = mass_inventory(state)
    if remaining is None:
        return None
    coefficients = {target: 1.0}
    for reference in references:
        written = reference.get("state") if isinstance(reference, dict) else None
        atom = parse_state_id(written) if isinstance(written, str) else None
        if atom is None or sum(atom.composition.values()) != 1:
            return None
        inventory = mass_inventory(atom)
        if inventory is None or len(inventory) != 1:
            return None
        nucleus = next(iter(inventory))
        if nucleus not in remaining:
            return None
        coefficients[atom.id] = -remaining.pop(nucleus)
    return coefficients if not remaining else None


def _checked_thermal_quantities(
    record: ReactionRecord, report: dict, endpoints: dict, stage: str, assets: set[str]
) -> frozenset[str]:
    written = report.get("equation")
    equation = parse_equation(written) if isinstance(written, str) else None
    if (
        report.get("model") != "gas_ideal_rrho"
        or equation is None
        or physical_equation_key(equation[0]) != physical_equation_key(record.equation_key)
    ):
        return frozenset()
    coefficients = _quantity_coefficients({"quantity": "delta_e_eV", "target": report["equation"]})
    points = report.get("states")
    if coefficients is None or not isinstance(points, dict) or points.keys() != coefficients.keys():
        return frozenset()
    for target, count in coefficients.items():
        point = points[target]
        endpoint = _checked_endpoint(endpoints, target, stage, assets)
        if (
            not isinstance(point, dict)
            or endpoint is None
            or point.get("coefficient") != count
            or point.get("e0_eV") != endpoint["e0_eV"]
        ):
            return frozenset()
        if not _checked_rrho_point(point, endpoint, report):
            return frozenset()
    qualified = set()
    for quantity, increment in (
        ("delta_h_standard_eV", "enthalpy_increment_eV"),
        ("delta_g_standard_eV", "gibbs_increment_eV"),
    ):
        prop = record.energy_properties.get(quantity)
        if (
            not isinstance(prop, ReactionObservable)
            or prop.method != "calculated"
            or prop.unit != "eV"
            or prop.value != report.get(quantity)
        ):
            continue
        if asdict(prop.reaction_conditions) != {
            "temperature_K": report.get("temperature_K"),
            "standard_pressure_Pa": report.get("standard_pressure_Pa"),
        }:
            continue
        value = fsum(
            count * (points[target]["e0_eV"] + points[target][increment])
            for target, count in coefficients.items()
        )
        if finite_number(prop.value) and isclose(value, prop.value, rel_tol=0, abs_tol=1e-9):
            qualified.add(quantity)
    return frozenset(qualified)


def _checked_rrho_point(point: dict, endpoint: dict, report: dict) -> bool:
    temperature, pressure = report.get("temperature_K"), report.get("standard_pressure_Pa")
    if not finite_number(temperature) or not finite_number(pressure):
        return False
    try:
        expected = rrho(
            endpoint,
            temperature,
            pressure,
            cast(int, point.get("symmetry_number")),
            cast(int, point.get("electronic_degeneracy")),
        )
    except ValueError:
        return False
    return all(
        finite_number(point.get(key)) and isclose(point[key], value, rel_tol=0, abs_tol=1e-9)
        for key, value in asdict(expected).items()
    )


def _checked_level_quantities(
    record: StateRecord, report: dict, endpoints: dict, stage: str, assets: set[str]
) -> frozenset[str]:
    ground = report.get("state")
    endpoint = (
        _checked_endpoint(endpoints, ground, stage, assets) if isinstance(ground, str) else None
    )
    if endpoint is None:
        return frozenset()
    prop = record.properties.get("excitation_energy_eV")
    declaration = record.source_declaration
    level = declaration.get("level") if isinstance(declaration, dict) else None
    levels = report.get("levels")
    if (
        prop is None
        or not isinstance(level, dict)
        or not isinstance(levels, list)
        or level not in levels
    ):
        return frozenset()
    if (
        prop.method != "calculated"
        or prop.unit != "eV"
        or prop.value != level.get("energy_eV")
        or prop.definition != level.get("definition")
        or prop.related_state != ground
    ):
        return frozenset()
    reference = parse_state_id(cast(str, ground))
    state = record.candidate
    if (
        reference is None
        or state.state.label != level.get("label")
        or (state.composition, state.charge, state.phase, state.structure)
        != (reference.composition, reference.charge, reference.phase, reference.structure)
    ):
        return frozenset()
    if not _checked_level_model(level, reference, endpoint):
        return frozenset()
    return frozenset({"excitation_energy_eV"})


def _checked_level_model(level: dict, ground: StateCandidate, endpoint: dict) -> bool:
    try:
        if level.get("kind") == "vibrational":
            resolution = _number(level.get("mode_resolution_cm"), "mode_resolution_cm")
            if resolution < 0:
                return False
            expected = _vibrations(
                [{"mode": level["label"].removesuffix("=1"), "indices": level.get("mode_indices")}],
                endpoint["frequencies_cm"],
                resolution,
            )
        elif level.get("kind") == "rotational":
            expected = _rotation(
                {"electronic_symmetry": level.get("electronic_symmetry"), "J": [level.get("J")]},
                ground,
                endpoint,
            )
        else:
            return False
    except ValueError:
        return False
    return expected == [level]


def _number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float) or not isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _positive_integers(value: object, name: str) -> list[int]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"{name} must list distinct positive integers")
    if any(type(item) is not int or item < 1 for item in value) or len(set(value)) != len(value):
        raise ValueError(f"{name} must list distinct positive integers")
    return sorted(value)


def _vibrations(value: object, frequencies: list[float], resolution: float) -> list[dict]:
    if not isinstance(value, list) or not value:
        raise ValueError("vibrations must list the assigned mode and indices for each fundamental")
    levels = []
    assigned_modes: set[str] = set()
    assigned_indices: set[int] = set()
    for item in value:
        entry = yamlio.mapping(item, "vibration", {"mode", "indices"})
        mode = entry.get("mode")
        if not isinstance(mode, str) or re.fullmatch(r"v[1-9][0-9]*", mode) is None:
            raise ValueError("mode must identify a numbered fundamental, for example v1")
        indices = _positive_integers(entry.get("indices"), f"{mode} indices")
        if indices[-1] > len(frequencies):
            raise ValueError(f"{mode}: index outside the archived vibrational modes")
        if mode in assigned_modes or assigned_indices.intersection(indices):
            raise ValueError(f"{mode}: a level label and each mode index can be used only once")
        selected = [frequencies[index - 1] for index in indices]
        low, high = min(selected), max(selected)
        if high - low > resolution:
            raise ValueError(f"{mode}: selected components exceed mode_resolution_cm")
        if any(
            low - resolution <= frequency <= high + resolution and index not in indices
            for index, frequency in enumerate(frequencies, start=1)
        ):
            raise ValueError(f"{mode}: unassigned component within mode_resolution_cm")
        wavenumber = fsum(selected) / len(selected)
        levels.append(
            {
                "kind": "vibrational",
                "label": f"{mode}=1",
                "definition": "harmonic_fundamental",
                "energy_eV": energy_eV(wavenumber, "cm-1"),
                "mode_indices": indices,
                "components_cm": selected,
                "wavenumber_cm": wavenumber,
                "mode_resolution_cm": resolution,
            }
        )
        assigned_modes.add(mode)
        assigned_indices.update(indices)
    return levels


def _rotation(value: object, ground: StateCandidate, endpoint: dict) -> list[dict]:
    entry = yamlio.mapping(value, "rotation", {"electronic_symmetry", "J"})
    if (
        ground.charge != 0
        or len(ground.composition) != 2
        or sum(ground.composition.values()) != 2
        or endpoint.get("multiplicity") != 1
        or entry.get("electronic_symmetry") != "sigma"
    ):
        raise ValueError(
            "rotation requires a neutral heteronuclear diatomic in a declared singlet Sigma state"
        )
    js = _positive_integers(entry.get("J"), "rotation.J")
    geometry, masses = endpoint.get("geometry_bohr"), endpoint.get("masses_amu")
    if (
        not isinstance(geometry, list)
        or len(geometry) != 2
        or any(not isinstance(row, list) or len(row) != 3 for row in geometry)
        or not isinstance(masses, list)
        or len(masses) != 2
    ):
        raise ValueError("rotation requires the archived bond geometry and masses")
    r_bohr = dist(*([_number(x, "endpoint coordinate") for x in row] for row in geometry))
    m1, m2 = (_number(mass, "endpoint mass") for mass in masses)
    if min(r_bohr, m1, m2) <= 0:
        raise ValueError("rotation requires positive bond length and nuclear masses")
    m_reduced = m1 * m2 / (m1 + m2)
    inertia = m_reduced * ATOMIC_MASS_KG * (r_bohr * BOHR_M) ** 2
    if not isfinite(inertia) or inertia <= 0:
        raise ValueError("moment of inertia is outside the numerical range")
    b_e = (PLANCK_J_S / (2 * pi)) ** 2 / (2 * inertia * JOULE_PER_EV)
    return [
        {
            "kind": "rotational",
            "label": f"v=0, J={j}",
            "definition": "rigid_rotor_at_equilibrium_geometry",
            "energy_eV": b_e * j * (j + 1),
            "J": j,
            "v": 0,
            "electronic_symmetry": "sigma",
            "B_e_eV": b_e,
            "bond_length_bohr": r_bohr,
            "reduced_mass_amu": m_reduced,
        }
        for j in js
    ]
