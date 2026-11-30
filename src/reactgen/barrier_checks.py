"""Accept mapped stationary-path quantities against preserved IRC originals."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from dataclasses import asdict
from math import fsum, isclose
from typing import cast

from reactgen.calculation_inputs import model_matches
from reactgen.calculation_originals import (
    endpoint_inventory_matches,
    finite_number,
    has_asset,
    numerically_equal,
    original_report,
    reference_spin_matches,
)
from reactgen.chemistry import parse_state_id
from reactgen.geometry import accepted_irc_branch, irc_departure, mapped_fragments_match
from reactgen.mapped_path import (
    BARRIER_SETTINGS,
    barrier_energies,
    mapped_target,
    spin_coupling_supported,
)
from reactgen.model import EquationKey, StateCandidate
from reactgen.records import (
    ReactionObservable,
    ReactionRecord,
)
from reactgen.stationary_models import SPIN_SQUARED_TOLERANCE, StationaryEnergy
from reactgen.structure import physical_equation_key
from reactgen.thermo import molecular_motion


def checked_barrier_quantities(
    record: ReactionRecord,
    reports: Mapping[str, dict],
    assets: set[str],
    *,
    state_aliases: Mapping[str, str] | None = None,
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
    original = report.get("input")
    if not has_asset(original, assets) or declaration.get("input") != original:
        return frozenset()
    job = reports.get(cast(dict, original)["sha256"], {})
    expected = {
        key: report.get(key)
        for key in (
            "model",
            "input",
            "reaction",
            "charge",
            "multiplicity",
            "raw_sha256",
            "scope",
            "engine",
            "irc_originals",
        )
    }
    if "target" in report:
        expected["target"] = report["target"]
    if (
        declaration.get("calculation") != expected
        or report.get("path_id") != f"psi4-path:{cast(dict, original)['sha256']}"
        or not model_matches(job.get("model"), report.get("model"))
    ):
        return frozenset()
    try:
        sides, points, saddle = _barrier_inputs(job, report, manifest)
        if not _checked_barrier_paths(report, reports, manifest, sides, points, saddle):
            return frozenset()
    except ValueError:
        return frozenset()
    values = barrier_energies(
        (
            StationaryEnergy(
                points[state]["energy_hartree"], tuple(points[state]["frequencies_cm"])
            )
            for state, _ in sides["reactants"]
        ),
        (
            StationaryEnergy(
                points[state]["energy_hartree"], tuple(points[state]["frequencies_cm"])
            )
            for state, _ in sides["products"]
        ),
        StationaryEnergy(saddle["energy_hartree"], tuple(saddle["frequencies_cm"])),
    )
    if not numerically_equal(report.get("energies"), values):
        return frozenset()
    return frozenset(
        quantity
        for quantity, native in (
            ("electronic_barrier_eV", "electronic_eV"),
            ("zero_point_corrected_barrier_eV", "electronic_plus_harmonic_zpe_eV"),
        )
        if _barrier_property_matches(
            record, report, sides, values, quantity, native, state_aliases=state_aliases
        )
    )


def _barrier_property_matches(
    record: ReactionRecord,
    report: dict,
    sides: dict,
    values: dict,
    quantity: str,
    native: str,
    *,
    state_aliases: Mapping[str, str] | None = None,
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
        (
            equation == record.equation_key
            or physical_equation_key(equation, state_aliases)
            == physical_equation_key(record.equation_key, state_aliases)
        )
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
    originals = report.get("irc_originals")
    if not isinstance(originals, dict) or set(originals) != {"forward", "backward"}:
        return False
    for direction in ("forward", "backward"):
        reference = originals[direction]
        if not has_asset(reference, set(manifest.values())):
            return False
        original = reports.get(reference["sha256"], {})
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
