"""Accept electronic-term quantities against their preserved originals."""

from __future__ import annotations

from collections.abc import Mapping
from math import dist, isclose
from typing import cast

from reactgen.calculation_inputs import model_matches
from reactgen.calculation_originals import (
    check_endpoint_energy,
    endpoint_inventory_matches,
    finite_number,
    has_asset,
    numerically_equal,
    original_report,
    reference_spin_matches,
)
from reactgen.chemistry import parse_state_id
from reactgen.model import StateCandidate
from reactgen.records import (
    StateRecord,
)
from reactgen.stationary_models import diatomic_minimum, electronic_term_problem, singlet_pi_scope
from reactgen.structure import (
    physical_state_key,
    same_nuclear_system,
)
from reactgen.units import BOHR_M, energy_eV


def checked_electronic_quantity(
    record: StateRecord,
    reports: Mapping[str, dict],
    assets: set[str],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> frozenset[str]:
    report = original_report(record, reports, assets)
    declaration = cast(dict, record.source_declaration)
    original = report.get("input")
    if not has_asset(original, assets):
        return frozenset()
    job = reports.get(cast(dict, original)["sha256"], {})
    if ("lowest_triplet" in job) == ("lowest_singlet_pi" in job):
        return frozenset()
    role = "lowest_triplet" if "lowest_triplet" in job else "lowest_singlet_pi"
    prop = record.properties.get("excitation_energy_eV")
    if (
        report.get("version") != 1
        or report.get("status") != "computed"
        or report.get("definition") != "adiabatic_0k_term_gap"
        or prop is None
        or prop.method != "calculated"
        or prop.unit != "eV"
        or prop.definition != report["definition"]
        or prop.value != report.get("excitation_energy_eV")
        or not model_matches(job.get("model"), report.get("model"))
        or any(
            declaration.get(key) != report.get(key)
            for key in (
                "model",
                "engine",
                "input",
                "scope",
                "electronic_gap_eV",
                "delta_harmonic_zpe_eV",
            )
        )
    ):
        return frozenset()
    points = _term_points(
        record,
        prop.related_state,
        job,
        report,
        declaration,
        role,
        assets,
        state_aliases=state_aliases,
    )
    if points is None:
        return frozenset()
    electronic = cast(
        float, energy_eV(points[1]["energy_hartree"] - points[0]["energy_hartree"], "Hartree")
    )
    zpe = points[1]["zpe_eV"] - points[0]["zpe_eV"]
    return (
        frozenset({"excitation_energy_eV"})
        if electronic + zpe > 0
        and all(
            finite_number(report.get(key))
            and isclose(report[key], expected, rel_tol=0, abs_tol=1e-9)
            for key, expected in (
                ("electronic_gap_eV", electronic),
                ("delta_harmonic_zpe_eV", zpe),
                ("excitation_energy_eV", electronic + zpe),
            )
        )
        else frozenset()
    )


def _term_points(
    record: StateRecord,
    related: str | None,
    job: dict,
    report: dict,
    declaration: dict,
    role: str,
    assets: set[str],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> list[dict] | None:
    points = []
    for name, target, multiplicity in (
        ("ground", related, 1),
        (role, record.candidate.id, 3 if role == "lowest_triplet" else 1),
    ):
        point = _term_point_matches(
            name,
            target,
            multiplicity,
            job,
            report,
            declaration,
            role,
            assets,
            state_aliases=state_aliases,
        )
        if point is None:
            return None
        points.append(point)
    first, last = job["ground"], job[role]
    if points[0]["masses_amu"] != points[1]["masses_amu"] or any(
        first.get(key) != last.get(key) for key in ("atoms", "mass_numbers")
    ):
        return None
    first_state, last_state = parse_state_id(first["state"]), parse_state_id(last["state"])
    if (
        first_state is None
        or last_state is None
        or not same_nuclear_system(first_state, last_state, state_aliases)
    ):
        return None
    if role == "lowest_singlet_pi" and job.get("bond_step_angstrom") != report.get(
        "bond_step_angstrom"
    ):
        return None
    return points


def _term_point_matches(
    name: str,
    target: str | None,
    multiplicity: int,
    job: dict,
    report: dict,
    declaration: dict,
    role: str,
    assets: set[str],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> dict | None:
    point, geometry = report.get(name), job.get(name)
    if not isinstance(point, dict) or not isinstance(geometry, dict):
        return None
    written = geometry.get("state")
    parsed = parse_state_id(written) if isinstance(written, str) else None
    bound = parse_state_id(target) if isinstance(target, str) else None
    if (
        parsed is None
        or bound is None
        or point.get("state") != parsed.id
        or (
            parsed.key != bound.key
            and physical_state_key(parsed, state_aliases)
            != physical_state_key(bound, state_aliases)
        )
    ):
        return None
    if (
        electronic_term_problem(parsed, ground=name == "ground") is not None
        or (role == "lowest_singlet_pi" and not singlet_pi_scope(parsed))
        or not _checked_term_point(point, geometry, parsed, multiplicity, assets)
    ):
        return None
    if role == "lowest_triplet" and not reference_spin_matches(
        point
        | {
            "multiplicity": multiplicity,
            "spin_squared_tolerance": report.get("spin_squared_tolerance"),
        }
    ):
        return None
    terms = declaration.get("terms")
    expected = {
        key: point[key]
        for key in ("state", "electronic_state", "spin_squared", "output")
        if point.get(key) is not None
    }
    if not isinstance(terms, dict) or terms.get(name) != expected:
        return None
    if role == "lowest_singlet_pi" and not _checked_radial_point(
        point, geometry, report, name, assets
    ):
        return None
    return point


def _checked_term_point(
    point: dict, geometry: dict, state: StateCandidate, multiplicity: int, assets: set[str]
) -> bool:
    if (
        point.get("status") != "computed"
        or type(geometry.get("multiplicity")) is not int
        or geometry.get("multiplicity") != multiplicity
        or point.get("electronic_state") != geometry.get("electronic_state")
    ):
        return False
    if geometry.get("charge", state.charge) != state.charge:
        return False
    if not endpoint_inventory_matches(
        geometry | {"geometry_bohr": point.get("geometry_bohr")}, state
    ):
        return False
    references = point.get("output")
    if not references or not all(
        has_asset(reference, assets)
        for reference in (references if isinstance(references, list) else [references])
    ):
        return False
    try:
        check_endpoint_energy(
            state.id,
            point
            | {
                "e0_eV": point.get("energy_hartree", 0) * cast(float, energy_eV(1, "Hartree"))
                + point.get("zpe_eV", 0)
            },
        )
    except (TypeError, ValueError):
        return False
    return True


def _checked_radial_point(
    point: dict, geometry: dict, report: dict, role: str, assets: set[str]
) -> bool:
    samples = point.get("radial_samples")
    if (
        not isinstance(samples, list)
        or len(samples) != 5
        or any(not isinstance(sample, dict) for sample in samples)
    ):
        return False
    radii, energies = [], []
    for sample in samples:
        outputs = sample.get("output")
        if (
            not isinstance(outputs, list)
            or len(outputs) != (1 if role == "ground" else 3)
            or not all(has_asset(output, assets) for output in outputs)
        ):
            return False
        radii.append(sample.get("bond_length_angstrom"))
        value = sample.get("ccsd_hartree") if role == "ground" else _singlet_energy(sample)
        if not finite_number(value):
            return False
        energies.append(value)
    try:
        center = dist(*geometry.get("geometry", [])) * (
            BOHR_M * 1e10 if geometry.get("units") == "bohr" else 1
        )
        if not finite_number(radii[2]) or not isclose(radii[2], center, rel_tol=0, abs_tol=1e-12):
            return False
        minimum = diatomic_minimum(
            radii_angstrom=radii,
            energies_hartree=energies,
            masses_amu=point["masses_amu"],
            step_angstrom=cast(float, report.get("bond_step_angstrom")),
        )
        expected = {
            "energy_hartree": minimum.inner.energy_hartree,
            "frequencies_cm": [minimum.inner.frequency_cm],
            "geometry_bohr": [
                [0, 0, 0],
                [0, 0, minimum.inner.bond_length_angstrom / (BOHR_M * 1e10)],
            ],
            "masses_amu": point["masses_amu"],
            "bond_length_angstrom": minimum.inner.bond_length_angstrom,
            "outer_fit": {
                "bond_length_angstrom": minimum.outer.bond_length_angstrom,
                "energy_hartree": minimum.outer.energy_hartree,
                "frequencies_cm": [minimum.outer.frequency_cm],
            },
        }
    except (TypeError, ValueError):
        return False
    return (
        report.get("model", {}).get("method") == "eom-ccsd"
        and report.get("root_resolution_hartree") == 1e-6
        and len(geometry["atoms"]) == len(set(geometry["atoms"])) == 2
        and all(numerically_equal(point.get(key), value) for key, value in expected.items())
    )


def _singlet_energy(sample: dict) -> float | None:
    values = [sample.get(key) for key in ("b1_hartree", "b2_hartree", "next_b1_hartree")]
    references = sample.get("reference_ccsd_hartree")
    if (
        not all(finite_number(value) for value in values)
        or not isinstance(references, list)
        or len(references) != 3
        or not all(finite_number(value) for value in references)
    ):
        return None
    b1, b2, next_b1 = (cast(float, value) for value in values)
    if abs(b1 - b2) > 1e-6 or next_b1 - max(b1, b2) <= 1e-6:
        return None
    if any(value <= reference for value, reference in zip(values, references, strict=True)):
        return None
    return (b1 + b2) / 2
