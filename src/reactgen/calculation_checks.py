"""Checks for numerical use of preserved gas-calculation originals.

These checks qualify an explicitly selected calculated quantity. They do not
approve its scientific source, assert existence, or establish a reaction channel.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import asdict, dataclass
from math import dist, fsum, isclose
from typing import cast

from reactgen.balance import mass_inventory
from reactgen.barrier_checks import checked_barrier_quantities
from reactgen.calculation_inputs import model_matches, state_input_mapping
from reactgen.calculation_originals import (
    check_endpoint_energy,
    endpoint_inventory_matches,
    finite_number,
    has_asset,
    original_report,
    reference_spin_matches,
)
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.data_requests import RRHO_STATE_POINTS
from reactgen.electronic_checks import checked_electronic_quantity
from reactgen.model import Requirement, StateCandidate
from reactgen.records import (
    ReactionObservable,
    ReactionRecord,
    StateRecord,
    ThermalStateProperty,
    calculation_record_reference,
    normalized_property,
)
from reactgen.stationary_models import (
    finite_scalar,
    harmonic_fundamental,
    level_component_model,
    rotational_levels,
    zero_point_eV,
)
from reactgen.structure import physical_equation_key, physical_state_key
from reactgen.thermo import rrho, rrho_endpoint, rrho_reaction_difference
from reactgen.units import energy_eV


@dataclass(frozen=True)
class CalculationCheck:
    """Numerical acceptance and quantity-specific work left by retained originals."""

    quantities: frozenset[str]
    issues: dict[str, Requirement]


def _unsupported_calculation_model(
    record: StateRecord | ReactionRecord, report: dict, quantity: str
) -> str | None:
    """Recognize only the models and report formats this reader can reproduce."""
    collection = record.provenance.collection
    quantities = {
        "gas_phase_endpoints": {
            "delta_e_eV",
            "dissociation_energy_eV",
            "ionization_energy_eV",
            "electron_affinity_eV",
            "enthalpy_formation_eV",
        },
        "gas_phase_rrho": {"delta_h_standard_eV", "delta_g_standard_eV", *RRHO_STATE_POINTS},
        "gas_state_levels": {"excitation_energy_eV"},
        "gas_phase_electronic_terms": {"excitation_energy_eV"},
        "gas_phase_mapped_barriers": {
            "electronic_barrier_eV",
            "zero_point_corrected_barrier_eV",
        },
    }
    if collection not in quantities or quantity not in quantities[collection]:
        return f"the calculation acceptance model does not support {quantity} in {collection!r}"
    if not report:
        return None  # Absent originals are not evidence of an unsupported format.
    versioned = collection in {"gas_phase_endpoints", "gas_phase_electronic_terms"}
    if (versioned and report.get("version") != 1) or (not versioned and "version" in report):
        return f"the calculation report version for {collection!r} is unsupported"
    if collection == "gas_phase_rrho" and report.get("model") != "gas_ideal_rrho":
        return "the thermal calculation acceptance model supports only gas_ideal_rrho"
    if (
        collection == "gas_phase_electronic_terms"
        and report.get("definition") != "adiabatic_0k_term_gap"
    ):
        return "the electronic-term acceptance model supports only adiabatic_0k_term_gap"
    if collection == "gas_state_levels" and isinstance(record.source_declaration, dict):
        level = record.source_declaration.get("level")
        if isinstance(level, dict) and level.get("kind") not in {"vibrational", "rotational"}:
            return (
                "the state-level acceptance model supports harmonic vibrations and rigid rotation"
            )
    return None


def check_calculation(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> CalculationCheck:
    """Preserve why each offered calculated quantity cannot qualify numerically.

    These are reconstructed observations, never source approval. Only quantities
    that rely on this producer's originals receive an issue; independent values
    in the same enclosing record retain their own qualification.
    """
    if record.provenance.provider != "psi4_calculation":
        return CalculationCheck(frozenset(), {})
    properties = record.properties if isinstance(record, StateRecord) else record.energy_properties
    assets = {asset.sha256 for asset in record.calculation_assets}
    report = (
        original_report(record, reports, assets)
        if isinstance(record.source_declaration, dict)
        else {}
    )
    unsupported = {
        quantity: problem
        for quantity in properties
        if (problem := _unsupported_calculation_model(record, report, quantity)) is not None
    }
    accepted = (
        _accepted_quantities(record, reports, state_aliases=state_aliases) - unsupported.keys()
    )
    return CalculationCheck(
        accepted,
        {
            quantity: _calculation_requirement(
                record, reports, quantity, unsupported.get(quantity), state_aliases=state_aliases
            )
            for quantity, prop in properties.items()
            if quantity not in accepted
            and prop.method == "calculated"
            and prop.provenance.provider in {None, "psi4_calculation"}
        },
    )


def _calculation_requirement(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    quantity: str,
    unsupported: str | None,
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> Requirement:
    assets = {asset.sha256 for asset in record.calculation_assets}
    report = (
        original_report(record, reports, assets)
        if isinstance(record.source_declaration, dict)
        else {}
    )
    if unsupported is not None:
        responsibility = "external_models"
    elif not report:
        responsibility = "source_information"
    else:
        responsibility = "source_review"
    return Requirement(
        responsibility,
        calculation_record_reference(record),
        quantity,
        unsupported or _calculation_issue(record, reports, quantity, state_aliases=state_aliases),
    )


def _calculation_issue(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    quantity: str,
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> str:
    if record.calculation_asset_error:
        return f"repair the calculation originals: {record.calculation_asset_error}"
    if not isinstance(record.source_declaration, dict):
        return "supply the calculation declaration that binds this quantity to its originals"
    assets = {asset.sha256 for asset in record.calculation_assets}
    collection = record.provenance.collection
    report = original_report(record, reports, assets)
    if not report:
        return "supply the original calculation report in its declared role and format"
    if collection == "gas_phase_endpoints":
        return _endpoint_quantity_issue(record, report, assets, reports)
    if collection in {"gas_phase_rrho", "gas_state_levels"}:
        return _derived_quantity_issue(
            record, report, reports, assets, quantity, state_aliases=state_aliases
        )
    if collection == "gas_phase_electronic_terms":
        return _electronic_quantity_issue(report, assets)
    if collection == "gas_phase_mapped_barriers":
        return (
            f"reconcile {quantity} with the mapped path target, endpoint and saddle checks, "
            "original paths and reconstructed barrier"
        )
    return f"the numerical acceptance model does not support calculation collection {collection!r}"


def _derived_quantity_issue(
    record: StateRecord | ReactionRecord,
    report: dict,
    reports: Mapping[str, dict],
    assets: set[str],
    quantity: str,
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> str:
    if not _derived_report_matches(record, report, assets):
        return "reconcile the derived calculation target, model and input with its report"
    reference = report.get("endpoint_report")
    if not has_asset(reference, assets):
        return "supply the parent endpoint report and its declared originals"
    reference = cast(dict, reference)
    endpoints = reports.get(reference["sha256"], {})
    stage = reference.get("calculation_stage", "baseline")
    original = report.get("input")
    job = reports.get(cast(dict, original)["sha256"], {}) if has_asset(original, assets) else {}
    if issue := _parent_input_issue(job, reference):
        return issue
    if record.provenance.collection == "gas_phase_rrho" and (
        issue := _thermal_input_issue(job, report, endpoints, stage, state_aliases=state_aliases)
    ):
        return issue
    targets = (
        report["states"]
        if record.provenance.collection == "gas_phase_rrho"
        and isinstance(report.get("states"), dict)
        else [report.get("state")]
    )
    for target in targets:
        if isinstance(target, str) and (
            issue := _endpoint_issue(endpoints, target, stage, assets, reports)
        ):
            return issue
    return (
        f"reconcile {quantity} with the declared derived model, target, reference conditions "
        "and reconstructed value"
    )


def _endpoint_quantity_issue(
    record: StateRecord | ReactionRecord,
    report: dict,
    assets: set[str],
    reports: Mapping[str, dict],
) -> str:
    declaration = cast(dict, record.source_declaration)
    entry = declaration.get("quantity_components")
    if record.endpoint_series is None or not isinstance(entry, dict):
        return (
            "reconcile this endpoint quantity, target and calculation stage "
            "with the original report"
        )
    _, _, stage = record.endpoint_series
    if not _endpoint_record_matches(record, entry, report):
        return (
            "reconcile this quantity's physical definition, model and input "
            "with its endpoint report"
        )
    if not _endpoint_requested(record, entry, report, reports, assets, stage):
        return "reconcile the endpoint quantity and electronic model with the original job"
    coefficients = _quantity_coefficients(entry)
    if coefficients is None:
        return "identify the endpoint targets and coefficients for the declared quantity"
    for target in coefficients:
        if issue := _endpoint_issue(report, target, stage, assets, reports):
            return issue
    return (
        "reconcile the declared quantity with the energy sum reconstructed "
        "from its endpoint originals"
    )


def _electronic_quantity_issue(report: dict, assets: set[str]) -> str:
    if report.get("version") != 1:
        return (
            "the electronic-term report format is unsupported; supply a supported original report"
        )
    if report.get("status") != "computed":
        reason = report.get("reason", "model checks did not pass")
        return f"complete the electronic-term calculation: {reason}"
    for role in ("ground", "lowest_triplet") if "lowest_triplet" in report else ():
        point = report.get(role)
        if not isinstance(point, dict):
            continue
        if point.get("status") != "computed":
            reason = point.get("reason", "endpoint checks did not pass")
            return f"complete the {role} endpoint: {reason}"
        checked = point | {
            "multiplicity": 1 if role == "ground" else 3,
            "spin_squared_tolerance": report.get("spin_squared_tolerance"),
        }
        if not reference_spin_matches(checked):
            return (
                f"{role}: the reference determinant fails the declared spin-purity criterion; "
                "review the electronic state and recalculate"
            )
    if not has_asset(report.get("input"), assets):
        return "supply the original electronic-term input referenced by the report"
    return (
        "reconcile the electronic-term target, declaration, model checks "
        "and reconstructed gap with its originals"
    )


def _accepted_quantities(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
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
            and _endpoint_requested(record, entry, report, reports, assets, stage)
            and _checked_endpoint_quantity(report, entry, stage, assets, reports)
        ):
            return frozenset({quantity})
    if collection in {"gas_phase_rrho", "gas_state_levels"}:
        return _checked_derived_quantities(record, reports, assets, state_aliases=state_aliases)
    if collection == "gas_phase_electronic_terms" and isinstance(record, StateRecord):
        return checked_electronic_quantity(record, reports, assets, state_aliases=state_aliases)
    if collection == "gas_phase_mapped_barriers" and isinstance(record, ReactionRecord):
        return checked_barrier_quantities(record, reports, assets, state_aliases=state_aliases)
    return frozenset()


def _checked_derived_quantities(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    assets: set[str],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> frozenset[str]:
    collection = record.provenance.collection
    report = original_report(record, reports, assets)
    if not _derived_report_matches(record, report, assets):
        return frozenset()
    reference = report.get("endpoint_report")
    if has_asset(reference, assets):
        reference = cast(dict, reference)
        endpoints = reports.get(reference["sha256"], {})
        stage = reference.get("calculation_stage", "baseline")
        original = report.get("input")
        job = reports.get(cast(dict, original)["sha256"], {}) if has_asset(original, assets) else {}
        if _parent_input_issue(job, reference):
            return frozenset()
        if collection == "gas_phase_rrho" and isinstance(record, StateRecord):
            if _thermal_input_issue(job, report, endpoints, stage, state_aliases=state_aliases):
                return frozenset()
            target = record.candidate.id
            point = report.get("states", {}).get(target)
            endpoint = _checked_endpoint(endpoints, target, stage, assets, reports)
            if (
                not isinstance(point, dict)
                or endpoint is None
                or not _checked_rrho_point(point, endpoint, report)
            ):
                return frozenset()
            conditions = {k: report[k] for k in ("temperature_K", "standard_pressure_Pa")}
            return frozenset(
                key
                for key, (field, unit) in RRHO_STATE_POINTS.items()
                if isinstance(prop := record.properties.get(key), ThermalStateProperty)
                and prop.method == "calculated"
                and prop.unit == unit
                and prop.definition == "gas_ideal_rrho"
                and prop.value == point[field]
                and asdict(prop.point_conditions) == conditions
            )
        if collection == "gas_phase_rrho" and isinstance(record, ReactionRecord):
            return _checked_thermal_quantities(
                record, report, endpoints, stage, assets, job, reports, state_aliases=state_aliases
            )
        if collection == "gas_state_levels" and isinstance(record, StateRecord):
            return _checked_level_quantities(
                record, report, endpoints, stage, assets, job, reports, state_aliases=state_aliases
            )
    return frozenset()


def _parent_input_issue(job: dict, reference: dict) -> str | None:
    if "endpoint_report_sha256" in job and job["endpoint_report_sha256"] != reference["sha256"]:
        return "reconcile the parent endpoint report with the SHA-256 declared by the original job"
    return None


def _derived_report_matches(
    record: StateRecord | ReactionRecord, report: dict, assets: set[str]
) -> bool:
    declaration = cast(dict, record.source_declaration)
    original = declaration.get("input")
    if not has_asset(original, assets):
        return False
    if record.provenance.collection == "gas_phase_rrho" and isinstance(record, StateRecord):
        return original == report.get("input") and declaration.get("calculation") == {
            "model": report.get("model"),
            "endpoint_report": report.get("endpoint_report"),
        }
    if isinstance(record, ReactionRecord):
        return (
            original == report.get("input")
            and declaration.get("calculation")
            == {"model": report.get("model"), "endpoint_report": report.get("endpoint_report")}
            and report.get("process", record.process) == record.process
            and report.get("stabilization", record.stabilization) == record.stabilization
        )
    return declaration.get("input") == report.get("input") and declaration.get("calculation") == {
        key: value for key, value in report.items() if key not in {"levels", "input"}
    }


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


def _checked_endpoint(
    report: dict, target: str, stage: str, assets: set[str], reports: Mapping[str, dict]
) -> dict | None:
    if _endpoint_issue(report, target, stage, assets, reports) is not None:
        return None
    return _endpoint_stage(report, target, stage)


def _endpoint_issue(
    report: dict, target: str, stage: str, assets: set[str], reports: Mapping[str, dict]
) -> str | None:
    point = _endpoint_stage(report, target, stage)
    if point is None:
        return f"{target}: supply a supported endpoint report for calculation stage {stage!r}"
    if point.get("status") != "computed":
        reason = point.get("reason", "endpoint checks did not pass")
        return f"{target}: complete the endpoint calculation: {reason}"
    references = [report.get("input"), point.get("output")]
    if stage == "refined":
        refinement = point.get("electronic_refinement")
        if "electronic_model" not in report or not isinstance(refinement, dict):
            return f"{target}: supply the declared electronic-refinement stage"
        references.append(refinement.get("output"))
    if not all(has_asset(reference, assets) for reference in references):
        return f"{target}: supply the endpoint input and output originals for stage {stage!r}"
    if issue := _endpoint_state_issue(target, point):
        return issue
    job = _endpoint_job(report, reports, assets)
    return (
        None
        if _endpoint_input_matches(job, report, target, point, stage)
        else f"{target}: reconcile the endpoint model, target and term with its original job"
    )


def _endpoint_state_issue(target: str, point: dict) -> str | None:
    state = parse_state_id(target)
    if state is None or point.get("charge") != state.charge:
        return f"{target}: reconcile the endpoint target and charge with the declared state"
    if not reference_spin_matches(point):
        return (
            f"{target}: the reference determinant fails the declared spin-purity criterion; "
            "review the electronic state and recalculate"
        )
    try:
        check_endpoint_energy(target, point)
    except ValueError as error:
        return f"{target}: repair the endpoint model or energy reconstruction: {error}"
    if not endpoint_inventory_matches(point, state):
        return (
            f"{target}: reconcile the endpoint atoms, isotope inventory "
            "and geometry with the declared state"
        )
    return None


def _endpoint_job(report: dict, reports: Mapping[str, dict], assets: set[str]) -> dict:
    original = report.get("input")
    return reports.get(cast(dict, original)["sha256"], {}) if has_asset(original, assets) else {}


def _endpoint_models_match(job: dict, report: dict, stage: str) -> bool:
    refinement = "electronic_model" in job
    return (
        model_matches(job.get("model"), report.get("model"))
        and refinement == ("electronic_model" in report)
        and (
            stage != "refined"
            or model_matches(job.get("electronic_model"), report.get("electronic_model"))
        )
        and job.get("optimization_coordinates") == report.get("optimization_coordinates")
    )


def _declared_endpoint_quantity(raw: object) -> dict:
    """Project the producer's requested target, without reconstructing its result."""
    if not isinstance(raw, dict):
        return {}
    name = raw.get("quantity")
    if not isinstance(name, str):
        return {}
    if name in {"delta_e_eV", "dissociation_energy_eV"}:
        return {"quantity": name, "target": raw.get("reaction")}
    state = parse_state_id(raw["state"]) if isinstance(raw.get("state"), str) else None
    if state is None:
        return {}
    result: dict = {"quantity": name, "target": state.id}
    if name in {"ionization_energy_eV", "electron_affinity_eV"}:
        related = (
            parse_state_id(raw["related_state"])
            if isinstance(raw.get("related_state"), str)
            else None
        )
        if related is None:
            return {}
        result["related_state"] = related.id
    if name == "enthalpy_formation_eV":
        result["atomic_references"] = raw.get("atomic_references")
    return result


def _endpoint_was_needed(job: dict, target: str) -> bool:
    archives, quantities = job.get("archive_states", []), job.get("quantities")
    if not isinstance(archives, list) or not isinstance(quantities, list):
        return False
    if any(
        isinstance(written, str)
        and (state := parse_state_id(written)) is not None
        and state.id == target
        for written in archives
    ):
        return True
    return any(
        target in (_quantity_coefficients(_declared_endpoint_quantity(raw)) or {})
        for raw in quantities
    )


def _endpoint_input_matches(job: dict, report: dict, target: str, point: dict, stage: str) -> bool:
    if not _endpoint_models_match(job, report, stage) or not _endpoint_was_needed(job, target):
        return False
    inputs = job.get("states")
    if not isinstance(inputs, dict):
        return False
    declarations = [
        value
        for written, value in inputs.items()
        if isinstance(written, str)
        and (state := parse_state_id(written)) is not None
        and state.id == target
    ]
    state = parse_state_id(target)
    return (
        len(declarations) == 1
        and isinstance(declarations[0], dict)
        and state is not None
        and _endpoint_input_point(declarations[0], point, state)
    )


def _endpoint_input_point(declared: dict, point: dict, state: StateCandidate) -> bool:
    if (
        declared.get("electronic_state") != point.get("electronic_state")
        or declared.get("electronic_state_records", []) != point.get("electronic_state_records", [])
        or type(declared.get("multiplicity")) is not int
        or declared["multiplicity"] != point.get("multiplicity")
        or type(declared.get("charge", state.charge)) is not int
        or declared.get("charge", state.charge) != point.get("charge")
    ):
        return False
    if "initial_geometry" in declared:
        seed, source = declared["initial_geometry"], point.get("geometry_source")
        return (
            isinstance(seed, dict)
            and isinstance(source, dict)
            and {key: source.get(key) for key in seed} == seed
        )
    atoms, geometry = declared.get("atoms"), declared.get("geometry")
    return (
        isinstance(atoms, list)
        and atoms == point.get("atoms")
        and isinstance(geometry, list)
        and len(geometry) == len(atoms)
        and all(
            isinstance(row, list) and len(row) == 3 and all(finite_number(x) for x in row)
            for row in geometry
        )
        and declared.get("units") in {"angstrom", "bohr"}
        and (
            [None] * len(atoms)
            if declared.get("mass_numbers") is None
            else declared["mass_numbers"]
        )
        == point.get("mass_numbers", [None] * len(atoms))
        and (
            "geometry_source" not in declared
            or declared["geometry_source"] == point.get("geometry_source")
        )
    )


def _atomic_input_references(raw: object) -> list | None:
    if not isinstance(raw, list):
        return None
    references = []
    for entry in raw:
        if not isinstance(entry, dict) or not isinstance(entry.get("state"), str):
            return None
        state = parse_state_id(entry["state"])
        if state is None:
            return None
        try:
            prop = normalized_property(
                {key: value for key, value in entry.items() if key != "state"},
                quantity="enthalpy_formation_eV",
            )
        except ValueError:
            return None
        references.append((state.id, prop))
    return sorted(references, key=lambda item: item[0])


def _endpoint_requested(
    record: StateRecord | ReactionRecord,
    entry: dict,
    report: dict,
    reports: Mapping[str, dict],
    assets: set[str],
    stage: str,
) -> bool:
    job = _endpoint_job(report, reports, assets)
    if not _endpoint_models_match(job, report, stage) or not isinstance(
        job.get("quantities"), list
    ):
        return False
    return any(
        _endpoint_request_matches(record, entry, raw)
        for raw in job["quantities"]
        if isinstance(raw, dict)
    )


def _endpoint_request_matches(record: StateRecord | ReactionRecord, entry: dict, raw: dict) -> bool:
    declared = _declared_endpoint_quantity(raw)
    if not declared or declared.get("quantity") != entry.get("quantity"):
        return False
    if isinstance(record, ReactionRecord):
        initial = (
            parse_equation(declared["target"]) if isinstance(declared.get("target"), str) else None
        )
        final = parse_equation(entry["target"]) if isinstance(entry.get("target"), str) else None
        return (
            initial is not None
            and final is not None
            and initial[0] == final[0]
            and raw.get("process") == record.process
            and raw.get("stabilization") == record.stabilization
        )
    if declared.get("target") != entry.get("target") or declared.get("related_state") != entry.get(
        "related_state"
    ):
        return False
    return entry.get("quantity") != "enthalpy_formation_eV" or (
        (references := _atomic_input_references(declared.get("atomic_references"))) is not None
        and references == _atomic_input_references(entry.get("atomic_references"))
    )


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


def _checked_endpoint_quantity(
    report: dict, entry: dict, stage: str, assets: set[str], reports: Mapping[str, dict]
) -> bool:
    """Check the native-energy sum after target/value/stage binding by the reader."""
    coefficients = _quantity_coefficients(entry)
    if coefficients is None:
        return False
    points = {
        target: _checked_endpoint(report, target, stage, assets, reports) for target in coefficients
    }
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
    record: ReactionRecord,
    report: dict,
    endpoints: dict,
    stage: str,
    assets: set[str],
    job: dict,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> frozenset[str]:
    written = report.get("equation")
    equation = parse_equation(written) if isinstance(written, str) else None
    if (
        report.get("model") != "gas_ideal_rrho"
        or equation is None
        or (
            equation[0] != record.equation_key
            and physical_equation_key(equation[0], state_aliases)
            != physical_equation_key(record.equation_key, state_aliases)
        )
        or _thermal_input_issue(job, report, endpoints, stage, state_aliases=state_aliases)
        is not None
    ):
        return frozenset()
    coefficients = _quantity_coefficients({"quantity": "delta_e_eV", "target": report["equation"]})
    points = report.get("states")
    if coefficients is None or not isinstance(points, dict) or points.keys() != coefficients.keys():
        return frozenset()
    for target, count in coefficients.items():
        point = points[target]
        endpoint = _checked_endpoint(endpoints, target, stage, assets, reports)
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
        value = rrho_reaction_difference(
            [
                (count, points[target]["e0_eV"], points[target][increment])
                for target, count in coefficients.items()
            ]
        )
        if finite_number(prop.value) and isclose(value, prop.value, rel_tol=0, abs_tol=1e-9):
            qualified.add(quantity)
    return frozenset(qualified)


def _thermal_input_issue(
    job: dict,
    report: dict,
    endpoints: dict,
    stage: str,
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> str | None:
    """Bind RRHO's physical point and declared populations to its retained input.

    Parent reports are identified by their role and checksum, not the path used
    before archival. The original path remains inspectable without being used
    as a physical identity or requiring its old filesystem location.
    """
    if issue := _thermal_target_issue(job, report, state_aliases):
        return issue
    for name in ("temperature_K", "standard_pressure_Pa"):
        value = job.get(name)
        if not finite_number(value) or value <= 0 or value != report.get(name):
            return f"the thermal report {name} differs from its positive original input"
    if issue := _thermal_channel_issue(job, report):
        return issue
    source = job.get("endpoint_report")
    if not isinstance(source, str) or not source.strip():
        return "the original thermal input does not declare its parent endpoint report"
    requested_stage = job.get("endpoint_stage", "requested")
    selected_stage = (
        "refined"
        if requested_stage == "requested" and "electronic_model" in endpoints
        else "baseline"
    )
    if (
        not isinstance(requested_stage, str)
        or requested_stage not in {"requested", "baseline"}
        or selected_stage != stage
    ):
        return "the thermal report uses a different endpoint stage from its original input"
    reference = report.get("endpoint_report")
    if not isinstance(reference, dict) or any(
        reference.get(key) != expected
        for key, expected in (
            ("engine", endpoints.get("engine")),
            ("stationary_model", endpoints.get("model")),
            (
                "electronic_model",
                endpoints.get("electronic_model" if stage == "refined" else "model"),
            ),
        )
    ):
        return "the thermal parent calculation model or engine differs from its endpoint original"
    return _thermal_state_input_issue(job, report)


def _thermal_target_issue(
    job: dict, report: dict, state_aliases: Mapping[str, str] | None
) -> str | None:
    written = job.get("equation")
    equation = parse_equation(written) if isinstance(written, str) else None
    represented = report.get("equation")
    target = parse_equation(represented) if isinstance(represented, str) else None
    if "state" in job or "state" in report:
        state = parse_state_id(job["state"]) if isinstance(job.get("state"), str) else None
        if (
            state is None
            or state.id != report.get("state")
            or "equation" in job
            or "equation" in report
            or set(report.get("states", {})) != {state.id}
            or not rrho_endpoint(state)
        ):
            return "the thermal report state differs from its material gas ground-state input"
    elif (
        equation is None
        or target is None
        or (
            equation[0] != target[0]
            and physical_equation_key(equation[0], state_aliases)
            != physical_equation_key(target[0], state_aliases)
        )
    ):
        return "the thermal report equation differs from its original input"
    elif (
        (counts := _quantity_coefficients({"quantity": "delta_e_eV", "target": represented}))
        is None
        or counts.keys() != report.get("states", {}).keys()
        or any(
            not isinstance(point, dict) or point.get("coefficient") != counts[state]
            for state, point in report["states"].items()
        )
    ):
        return "the thermal state contributions differ from the reaction stoichiometry"
    return None


def _thermal_channel_issue(job: dict, report: dict) -> str | None:
    if "process" not in job:
        return (
            "the thermal report adds channel context absent from its original input"
            if job.get("stabilization") is not None
            or report.get("process") is not None
            or report.get("stabilization") is not None
            else None
        )
    try:
        target = RequestedReaction(job["equation"], job["process"], job.get("stabilization"))
    except ValueError:
        return "the original thermal channel declaration is invalid"
    if any(
        target.document().get(name) != report.get(name) for name in ("process", "stabilization")
    ):
        return "the thermal report process or stabilization differs from its original input"
    return None


def _thermal_state_input_issue(job: dict, report: dict) -> str | None:
    try:
        settings = state_input_mapping(job.get("states"))
    except ValueError as error:
        return f"the original thermal state declarations are invalid: {error}"
    points = report.get("states")
    if not isinstance(points, dict) or settings.keys() != points.keys():
        return "the thermal report state inventory differs from its original input"
    for state, settings_for_state in settings.items():
        point = points[state]
        if not isinstance(settings_for_state, dict) or not isinstance(point, dict):
            return f"{state}: supply the original RRHO population settings"
        if settings_for_state.keys() != {"symmetry_number", "electronic_degeneracy"}:
            return f"{state}: the original RRHO symmetry and electronic degeneracy are incomplete"
        for name, value in settings_for_state.items():
            if type(value) is not int or value <= 0 or point.get(name) != value:
                return f"{state}: the thermal report {name} differs from its positive integer input"
    return None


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
    record: StateRecord,
    report: dict,
    endpoints: dict,
    stage: str,
    assets: set[str],
    job: dict,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> frozenset[str]:
    ground = report.get("state")
    endpoint = (
        _checked_endpoint(endpoints, ground, stage, assets, reports)
        if isinstance(ground, str)
        else None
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
    reference = parse_state_id(cast(str, ground))
    related = parse_state_id(prop.related_state) if isinstance(prop.related_state, str) else None
    if (
        prop.method != "calculated"
        or prop.unit != "eV"
        or prop.value != level.get("energy_eV")
        or prop.definition != level.get("definition")
        or reference is None
        or related is None
        or (
            related.key != reference.key
            and physical_state_key(related, state_aliases)
            != physical_state_key(reference, state_aliases)
        )
    ):
        return frozenset()
    state = record.candidate
    component_model = level_component_model(state, prop.definition)
    if (
        component_model is None
        or component_model != level.get("definition")
        or state.state.label != level.get("label")
        or (state.composition, state.charge, state.phase)
        != (reference.composition, reference.charge, reference.phase)
        or (
            state.structure != reference.structure
            and physical_state_key(state, state_aliases)[-1]
            != physical_state_key(reference, state_aliases)[-1]
        )
    ):
        return frozenset()
    declared = job.get("state")
    input_state = parse_state_id(declared) if isinstance(declared, str) else None
    if input_state is None or input_state.id != reference.id:
        return frozenset()
    if not _checked_level_model(level, reference, endpoint, job):
        return frozenset()
    return frozenset({"excitation_energy_eV"})


def _checked_level_model(level: dict, ground: StateCandidate, endpoint: dict, job: dict) -> bool:
    """Reconstruct the assigned input, not an assignment invented by the report."""
    try:
        if level.get("kind") == "vibrational":
            assignments = job.get("vibrations")
            if not isinstance(assignments, list):
                return False
            expected = [
                harmonic_fundamental(
                    assignment["mode"],
                    assignment["indices"],
                    endpoint["frequencies_cm"],
                    finite_scalar(job.get("mode_resolution_cm", 0), "mode_resolution_cm"),
                )
                for assignment in assignments
                if isinstance(assignment, dict)
                and set(assignment) == {"mode", "indices"}
                and isinstance(assignment["indices"], list)
                and level.get("label") == f"{assignment['mode']}=1"
            ]
        elif level.get("kind") == "rotational":
            quantum = level.get("J")
            rotation = job.get("rotation")
            if not isinstance(rotation, dict) or not isinstance(rotation.get("J"), list):
                return False
            symmetry = rotation.get("electronic_symmetry")
            if not isinstance(symmetry, str) or quantum not in rotation["J"]:
                return False
            expected = rotational_levels(
                rotation["J"],
                composition=ground.composition,
                charge=ground.charge,
                multiplicity=endpoint["multiplicity"],
                electronic_symmetry=symmetry,
                bond_length_bohr=dist(*endpoint["geometry_bohr"]),
                masses_amu=endpoint["masses_amu"],
            )
            expected = [item for item in expected if item["J"] == quantum]
        else:
            return False
    except ValueError:
        return False
    return expected == [level]
