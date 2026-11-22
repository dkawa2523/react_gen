"""Mapped stationary-path arithmetic and checks against preserved IRC originals."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import asdict
from math import fsum, isclose
from typing import cast

from reactgen.calculation_originals import (
    SPIN_SQUARED_TOLERANCE,
    endpoint_inventory_matches,
    finite_number,
    numerically_equal,
    original_report,
    reference_spin_matches,
    zero_point_eV,
)
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.geometry import accepted_irc_branch, irc_departure, mapped_fragments_match
from reactgen.model import EquationKey, StateCandidate, Term
from reactgen.records import (
    ReactionObservable,
    ReactionRecord,
)
from reactgen.structure import physical_equation_key
from reactgen.thermo import molecular_motion
from reactgen.units import energy_eV

BARRIER_SETTINGS = {
    "minimum_imaginary_magnitude_cm-1": 20.0,
    "spin_squared_tolerance": SPIN_SQUARED_TOLERANCE,
    "maximum_irc_start_geometry_displacement_bohr": 1e-6,
    "maximum_irc_start_energy_difference_hartree": 1e-6,
    "minimum_irc_first_displacement_bohr_sqrt_amu": 1e-6,
    "maximum_fragment_rmsd_angstrom": 0.10,
    "maximum_aligned_atom_displacement_angstrom": 0.20,
    "minimum_interfragment_covalent_radii_sum_factor": 1.20,
}


def mapped_equation(sides: dict, *, reverse: bool = False) -> str:
    """Material equation of the mapped fragments, independent of channel labels."""
    order = ("products", "reactants") if reverse else ("reactants", "products")
    return " -> ".join(
        " + ".join(
            str(Term(state, count))
            for state, count in sorted(Counter(state for state, _ in sides[name]).items())
        )
        for name in order
    )


def mapped_target(job: dict, sides: dict) -> RequestedReaction | None:
    """Bind explicit channel context to the input direction; infer no reverse process."""
    process, stabilization = job.get("process"), job.get("stabilization")
    if process is None:
        if stabilization is not None:
            raise ValueError("mapped path stabilization requires an explicit process")
        return None
    if not isinstance(process, str) or (
        stabilization is not None and not isinstance(stabilization, str)
    ):
        raise ValueError("mapped path process and stabilization must be names")
    return RequestedReaction(mapped_equation(sides), process, stabilization)


def checked_barrier_quantities(
    record: ReactionRecord, reports: Mapping[str, dict], assets: set[str]
) -> frozenset[str]:
    report = original_report(record, reports, assets)
    declaration = cast(dict, record.source_declaration)
    manifest = report.get("raw_sha256")
    if (
        report.get("status") != "calculated"
        or not isinstance(manifest, dict)
        or not manifest
        or not all(digest in assets for digest in manifest.values())
    ):
        return frozenset()
    job = reports.get(manifest.get("raw/job.yaml", ""), {})
    expected = {
        key: report.get(key)
        for key in ("model", "reaction", "charge", "multiplicity", "raw_sha256", "scope", "engine")
    }
    if "target" in report:
        expected["target"] = report["target"]
    if (
        declaration.get("calculation") != expected
        or report.get("path_id") != f"psi4-path:{manifest.get('raw/job.yaml')}"
        or job.get("model") != report.get("model")
    ):
        return frozenset()
    try:
        sides, points, saddle = _barrier_inputs(job, report, manifest)
        if not _checked_barrier_paths(report, reports, manifest, sides, points, saddle):
            return frozenset()
    except ValueError:
        return frozenset()
    values = barrier_values(sides, points, saddle)
    if not numerically_equal(report.get("energies"), values):
        return frozenset()
    return frozenset(
        quantity
        for quantity, native in (
            ("electronic_barrier_eV", "electronic_eV"),
            ("zero_point_corrected_barrier_eV", "electronic_plus_harmonic_zpe_eV"),
        )
        if _barrier_property_matches(record, report, sides, values, quantity, native)
    )


def _barrier_property_matches(
    record: ReactionRecord, report: dict, sides: dict, values: dict, quantity: str, native: str
) -> bool:
    prop = record.energy_properties.get(quantity)
    if (
        not isinstance(prop, ReactionObservable)
        or prop.method != "calculated"
        or prop.unit != "eV"
        or prop.definition != "separated_reactants"
    ):
        return False
    conditions = asdict(prop.reaction_conditions)
    direction = conditions.get("direction")
    if direction not in {"forward", "reverse"} or conditions != {
        "path_id": report["path_id"],
        "direction": direction,
    }:
        return False
    target = report.get("target")
    if (
        direction == "forward"
        and isinstance(target, dict)
        and (
            record.process != target.get("process")
            or record.stabilization != target.get("stabilization")
        )
    ):
        return False
    order = ("reactants", "products") if direction == "forward" else ("products", "reactants")
    equation = cast(
        EquationKey,
        (
            None,
            None,
            *(tuple(sorted(Counter(state for state, _ in sides[side]).items())) for side in order),
        ),
    )
    return (
        physical_equation_key(equation) == physical_equation_key(record.equation_key)
        and finite_number(prop.value)
        and isclose(prop.value, values[f"{direction}_barrier"][native], rel_tol=0, abs_tol=1e-9)
    )


def _barrier_inputs(job: dict, report: dict, manifest: dict) -> tuple[dict, dict, dict]:
    inputs, saddle_input = job.get("states"), job.get("saddle")
    stored = report.get("stationary_points", {})
    points, saddle = stored.get("endpoints"), stored.get("saddle")
    if (
        not isinstance(inputs, dict)
        or not isinstance(saddle_input, dict)
        or not isinstance(points, dict)
        or not isinstance(saddle, dict)
    ):
        raise ValueError("mapped barrier needs input geometries and stationary points")
    states = _barrier_endpoints(inputs, points, manifest)
    if not _barrier_point(saddle, saddle_input, manifest):
        raise ValueError("mapped saddle fails its stationary-point checks")
    if (
        report.get("charge") != saddle_input.get("charge")
        or report.get("multiplicity") != saddle_input.get("multiplicity")
        or report.get("reaction") is None
    ):
        raise ValueError("mapped saddle declarations differ from their input")
    sides = _mapped_sides(job.get("reaction"), states, saddle_input)
    target = mapped_target(job, sides)
    if report.get("target") != (target.document() if target is not None else None):
        raise ValueError("mapped reaction channel differs from its original input")
    for side in sides.values():
        for state, indices in side:
            if not numerically_equal(
                points[state]["masses_amu"], [saddle["masses_amu"][index] for index in indices]
            ):
                raise ValueError("mapped saddle and endpoint masses disagree on their nuclei")
    expected = {
        name: [
            {"state": state, "atoms": [index + 1 for index in indices]} for state, indices in side
        ]
        for name, side in sides.items()
    }
    if report["reaction"] != expected:
        raise ValueError("mapped reaction differs from its original input")
    return sides, points, saddle


def _barrier_endpoints(inputs: dict, points: dict, manifest: dict) -> dict:
    states = {}
    for written, geometry in inputs.items():
        state = parse_state_id(written) if isinstance(written, str) else None
        if (
            state is None
            or state.state.kind != "ground"
            or state.phase != "gas"
            or not isinstance(geometry, dict)
        ):
            raise ValueError("mapped endpoint must declare a gas ground state and geometry")
        states[state.id] = geometry
    if points.keys() != states.keys():
        raise ValueError("mapped endpoint inventory differs from input states")
    for state_id, geometry in states.items():
        point = points[state_id]
        if not isinstance(point, dict) or not _barrier_point(
            point, geometry, manifest, state=state_id
        ):
            raise ValueError("mapped endpoint fails its stationary-point checks")
    return states


def _barrier_point(
    point: dict, geometry: dict, manifest: dict, *, state: str | None = None
) -> bool:
    multiplicity = geometry.get("multiplicity")
    if not reference_spin_matches(
        point
        | {
            "multiplicity": multiplicity,
            "spin_squared_tolerance": SPIN_SQUARED_TOLERANCE,
            "electronic_state": geometry.get("electronic_state", "specified saddle surface"),
        }
    ):
        return False
    atoms = geometry.get("atoms")
    if not isinstance(atoms, list) or not atoms or point.get("log") not in manifest:
        return False
    try:
        motion = molecular_motion(
            point.get("geometry_bohr"), point.get("masses_amu"), point.get("frequencies_cm")
        )
    except ValueError:
        return False
    if len(atoms) != len(motion.geometry_bohr):
        return False
    if not finite_number(point.get("energy_hartree")):
        return False
    if state is not None:
        parsed = parse_state_id(state)
        return (
            parsed is not None
            and geometry.get("charge", parsed.charge) == parsed.charge
            and endpoint_inventory_matches(
                geometry | {"geometry_bohr": point["geometry_bohr"]}, parsed
            )
            and all(mode > 0 for mode in motion.frequencies_cm)
            and all(
                point.get(key) == geometry.get(key, parsed.charge if key == "charge" else None)
                for key in ("charge", "multiplicity", "electronic_state")
            )
        )
    imaginary = [mode for mode in motion.frequencies_cm if mode < 0]
    return (
        len(imaginary) == 1
        and imaginary[0] <= -BARRIER_SETTINGS["minimum_imaginary_magnitude_cm-1"]
        and all(mode != 0 for mode in motion.frequencies_cm)
        and point.get("cartesian_hessian") in manifest
    )


def _mapped_sides(reaction: object, states: dict, saddle: dict) -> dict:
    if not isinstance(reaction, dict) or set(reaction) != {"reactants", "products"}:
        raise ValueError("mapped reaction needs both fragment sides")
    atoms = saddle["atoms"]
    isotopes = saddle.get("mass_numbers", [None] * len(atoms))
    if len(isotopes) != len(atoms):
        raise ValueError("mapped saddle isotope count disagrees")
    sides = {}
    for name, fragments in reaction.items():
        if not isinstance(fragments, list) or not fragments:
            raise ValueError("mapped side needs fragment mappings")
        side = [_mapped_fragment(fragment, states, atoms, isotopes) for fragment in fragments]
        indices = [index for _, mapped in side for index in mapped]
        if sorted(indices) != list(range(len(atoms))):
            raise ValueError("mapped side must cover each saddle nucleus exactly once")
        geometries = [states[state] for state, _ in side]
        charges = [cast(StateCandidate, parse_state_id(state)).charge for state, _ in side]
        if sum(charges) != saddle.get("charge") or not spin_coupling_supported(
            [geometry["multiplicity"] for geometry in geometries], saddle.get("multiplicity")
        ):
            raise ValueError("mapped fragments disagree with total charge or spin")
        sides[name] = side
    if {state for side in sides.values() for state, _ in side} != set(states) or sides[
        "reactants"
    ] == sides["products"]:
        raise ValueError("mapped path needs exactly its distinct sides' states")
    return sides


def _mapped_fragment(
    fragment: object, states: dict, atoms: list, isotopes: list
) -> tuple[str, tuple[int, ...]]:
    if not isinstance(fragment, dict) or set(fragment) != {"state", "atoms"}:
        raise ValueError("mapped fragment needs state and atom indices")
    parsed = parse_state_id(fragment["state"]) if isinstance(fragment["state"], str) else None
    mapped = fragment["atoms"]
    if (
        parsed is None
        or parsed.id not in states
        or not isinstance(mapped, list)
        or any(type(index) is not int or not 1 <= index <= len(atoms) for index in mapped)
    ):
        raise ValueError("mapped fragment refers to unknown state or nucleus")
    geometry = states[parsed.id]
    indices = tuple(index - 1 for index in mapped)
    expected = list(
        zip(
            geometry["atoms"],
            geometry.get("mass_numbers", [None] * len(geometry["atoms"])),
            strict=True,
        )
    )
    if [(atoms[index], isotopes[index]) for index in indices] != expected:
        raise ValueError("mapped fragment disagrees with elements or isotopes")
    return parsed.id, indices


def spin_coupling_supported(multiplicities: Iterable[int], total_multiplicity: object) -> bool:
    """Angular momentum triangle rule in integer units of 2S."""
    coupled = {0}
    for multiplicity in multiplicities:
        if type(multiplicity) is not int or multiplicity < 1:
            return False
        spin = multiplicity - 1
        coupled = {
            value for prior in coupled for value in range(abs(prior - spin), prior + spin + 1, 2)
        }
    return type(total_multiplicity) is int and total_multiplicity - 1 in coupled


def _checked_barrier_paths(
    report: dict,
    reports: Mapping[str, dict],
    manifest: dict,
    sides: dict,
    points: dict,
    saddle: dict,
) -> bool:
    settings, matching = report.get("settings"), report.get("endpoint_matching")
    if (
        not isinstance(settings, dict)
        or any(settings.get(key) != value for key, value in BARRIER_SETTINGS.items())
        or not isinstance(matching, dict)
    ):
        return False
    radii = matching.get("covalent_radii_bohr")
    if (
        not isinstance(radii, list)
        or len(radii) != len(saddle["geometry_bohr"])
        or not all(finite_number(radius) and radius > 0 for radius in radii)
        or matching.get("provider") != "qcelemental"
        or not isinstance(matching.get("version"), str)
        or not matching["version"].strip()
    ):
        return False
    assignments, departures = {}, []
    for direction in ("forward", "backward"):
        original = reports.get(manifest.get(f"raw/irc-{direction}/optking.json", ""), {})
        if original.get("success") is not True:
            return False
        branch = accepted_irc_branch(original, len(radii))
        departure, diagnostics = irc_departure(branch, saddle, BARRIER_SETTINGS)
        if not numerically_equal(report.get("irc_saddle_checks", {}).get(direction), diagnostics):
            return False
        departures.append(departure)
        checks = {
            name: mapped_fragments_match(
                side,
                branch.endpoint,
                {state: point["geometry_bohr"] for state, point in points.items()},
                radii,
                BARRIER_SETTINGS,
            )
            for name, side in sides.items()
        }
        if not numerically_equal(report.get("irc_endpoint_checks", {}).get(direction), checks):
            return False
        matched = [name for name, check in checks.items() if check["matches"]]
        if len(matched) != 1:
            return False
        assignments[direction] = matched[0]
    cosine = fsum(a * b for a, b in zip(*departures, strict=True))
    return (
        cosine < 0
        and numerically_equal(report.get("irc_first_displacement_cosine"), cosine)
        and set(assignments.values()) == {"reactants", "products"}
        and report.get("irc_assignment") == assignments
    )


def barrier_values(sides: dict, points: dict, saddle: dict) -> dict[str, dict[str, float]]:
    groups = [[points[state] for state, _ in sides[name]] for name in ("reactants", "products")]
    groups.append([saddle])
    reactants, products, transition = [
        fsum(point["energy_hartree"] for point in group) for group in groups
    ]
    rz, pz, tz = [
        zero_point_eV(mode for point in group for mode in point["frequencies_cm"] if mode > 0)
        for group in groups
    ]
    values = {}
    for name, native, zpe in (
        ("forward_barrier", transition - reactants, tz - rz),
        ("reverse_barrier", transition - products, tz - pz),
        ("reaction_energy", products - reactants, pz - rz),
    ):
        electronic = energy_eV(native, "Hartree")
        if electronic is None:
            raise ValueError("barrier difference is outside the numerical range")
        values[name] = {
            "electronic_eV": electronic,
            "electronic_plus_harmonic_zpe_eV": electronic + zpe,
        }
    return values
