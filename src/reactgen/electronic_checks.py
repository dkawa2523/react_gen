"""Electronic-term model arithmetic and numerical use of its preserved originals."""

from __future__ import annotations

from collections.abc import Mapping
from math import dist, fsum, isclose, pi, sqrt
from typing import cast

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
from reactgen.structure import (
    endpoint_structure_matches,
    has_declared_stereo,
    nuclear_connectivity,
    physical_state_key,
)
from reactgen.units import ATOMIC_MASS_KG, BOHR_M, JOULE_PER_EV, PLANCK_J_S, energy_eV


def checked_electronic_quantity(
    record: StateRecord, reports: Mapping[str, dict], assets: set[str]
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
        or job.get("model") != report.get("model")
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
    points = _term_points(record, prop.related_state, job, report, declaration, role, assets)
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
) -> list[dict] | None:
    points = []
    for name, target, multiplicity in (
        ("ground", related, 1),
        (role, record.candidate.id, 3 if role == "lowest_triplet" else 1),
    ):
        point = _term_point_matches(
            name, target, multiplicity, job, report, declaration, role, assets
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
        or not same_nuclear_system(first_state, last_state)
    ):
        return None
    if role == "lowest_singlet_pi" and job.get("bond_step_angstrom") != report.get(
        "bond_step_angstrom"
    ):
        return None
    return points


def same_nuclear_system(first: StateCandidate, last: StateCandidate) -> bool:
    """Compare nuclear adjacency without promoting Lewis assignments to identity.

    Identical declared structures need no optional graph inference. Distinct
    representations require the existing verified connectivity operation;
    absent graph support leaves this numerical use unqualified.
    """
    if (first.composition, first.charge, first.phase) != (
        last.composition,
        last.charge,
        last.phase,
    ):
        return False
    if first.structure != last.structure:
        initial = nuclear_connectivity(first, keep_nuclides=True)
        final = nuclear_connectivity(last, keep_nuclides=True)
        if initial is None or final is None or initial != final:
            return False
    return not (
        has_declared_stereo(first) or has_declared_stereo(last)
    ) or endpoint_structure_matches(physical_state_key(first), physical_state_key(last))


def _term_point_matches(
    name: str,
    target: str | None,
    multiplicity: int,
    job: dict,
    report: dict,
    declaration: dict,
    role: str,
    assets: set[str],
) -> dict | None:
    point, geometry = report.get(name), job.get(name)
    if not isinstance(point, dict) or not isinstance(geometry, dict):
        return None
    written = geometry.get("state")
    parsed = parse_state_id(written) if isinstance(written, str) else None
    if parsed is None or parsed.id != target or point.get("state") != target:
        return None
    if not _term_scope(parsed, name) or not _checked_term_point(
        point, geometry, parsed, multiplicity, assets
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


def _term_scope(state: StateCandidate, role: str) -> bool:
    return (
        state.phase == "gas"
        and state.charge == 0
        and sum(state.composition.values()) >= 2
        and state.state.resolution == "resolved"
        and (
            state.state.kind == "ground"
            if role == "ground"
            else state.state.manifold == "electronic"
            and state.state.kind != "resonant"
            and bool(state.state.label)
        )
    )


def _checked_term_point(
    point: dict, geometry: dict, state: StateCandidate, multiplicity: int, assets: set[str]
) -> bool:
    if (
        point.get("status") != "computed"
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


def diatomic_minimum(
    radii: list[float], energies: list[float], masses: list[float], step: float
) -> tuple[dict, dict]:
    """Local parabolic 5-point model, shared by execution and original checking.

    Curvature in Hartree/angstrom² and reduced mass in kg give omega in s⁻¹;
    hbar*omega is converted to a harmonic wavenumber. This is a local model,
    without an error estimate or independent electronic-term assignment.
    """
    if (
        len(radii) != 5
        or len(energies) != 5
        or len(masses) != 2
        or not all(finite_number(value) for value in (*radii, *energies, *masses, step))
        or min(*radii, *masses, step) <= 0
    ):
        raise ValueError("radial minimum needs five finite samples, two positive masses and step")
    if not all(
        isclose(radius, radii[2] + step * index / 2, rel_tol=0, abs_tol=1e-12)
        for radius, index in zip(radii, range(-2, 3), strict=True)
    ):
        raise ValueError("radial samples disagree with the declared step")
    inner = _parabolic_minimum(energies[1], energies[2], energies[3], step / 2)
    outer = _parabolic_minimum(energies[0], energies[2], energies[4], step)
    reduced_mass = masses[0] * masses[1] / fsum(masses) * ATOMIC_MASS_KG

    def wavenumber(curvature: float) -> float:
        omega = sqrt(
            curvature * cast(float, energy_eV(1, "Hartree")) * JOULE_PER_EV * 1e20 / reduced_mass
        )
        return PLANCK_J_S * omega / (2 * pi * JOULE_PER_EV * cast(float, energy_eV(1, "cm^-1")))

    radius = radii[2] + inner[0]
    point = {
        "energy_hartree": inner[1],
        "frequencies_cm": [wavenumber(inner[2])],
        "geometry_bohr": [[0, 0, 0], [0, 0, radius / (BOHR_M * 1e10)]],
        "masses_amu": masses,
    }
    fit = {
        "bond_length_angstrom": radius,
        "outer_fit": {
            "bond_length_angstrom": radii[2] + outer[0],
            "energy_hartree": outer[1],
            "frequencies_cm": [wavenumber(outer[2])],
        },
    }
    return point, fit


def _parabolic_minimum(
    left: float, center: float, right: float, step: float
) -> tuple[float, float, float]:
    forward, backward = right - center, left - center
    change = forward + backward
    if change <= 1e-6:
        raise ValueError("the radial samples do not bracket a local minimum")
    curvature = change / step**2
    slope = (forward - backward) / (2 * step)
    offset = -slope / curvature
    if abs(offset) >= step:
        raise ValueError("the radial samples do not bracket a local minimum")
    return offset, center - 0.5 * slope**2 / curvature, curvature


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
        expected, fit = diatomic_minimum(
            radii, energies, point["masses_amu"], cast(float, report.get("bond_step_angstrom"))
        )
    except (TypeError, ValueError):
        return False
    return (
        report.get("model", {}).get("method") == "eom-ccsd"
        and report.get("root_resolution_hartree") == 1e-6
        and len(geometry["atoms"]) == len(set(geometry["atoms"])) == 2
        and all(numerically_equal(point.get(key), value) for key, value in (expected | fit).items())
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
