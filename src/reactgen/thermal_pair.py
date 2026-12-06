"""Identify the shared thermochemical model of two accepted standard reaction quantities."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict
from math import isclose
from re import fullmatch
from typing import TYPE_CHECKING

from reactgen.calculation_originals import archived_document, finite_number
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.data_requests import DataRequest, normalize_request
from reactgen.evidence import ReactionEvidence, StateEvidence, calculation_state_aliases
from reactgen.model import ReactionCandidate, Requirement
from reactgen.qualification import thermo_physical_key
from reactgen.records import Thermo, calculation_record_reference
from reactgen.structure import bind_equation_key, state_reference_id
from reactgen.thermo import (
    nasa_covers_point,
    net_stoichiometry,
    rrho_reaction_difference,
    valid_thermo,
)

if TYPE_CHECKING:
    from reactgen.quantities import QuantityResult


PAIR_COMPONENT_OPERATIONS = {
    "NASA7": ("NASA7_standard_enthalpy_difference", "NASA7_standard_gibbs_difference"),
    "gas_ideal_rrho": ("direct_standard_reaction_quantity", "direct_standard_reaction_quantity"),
}


class _PairEvidenceError(ValueError):
    """A specific action needed to establish the shared thermochemical basis."""

    def __init__(self, message: str, responsibility: str = "source_selection") -> None:
        super().__init__(message)
        self.responsibility = responsibility


def pair_component_requests(pair: DataRequest) -> tuple[DataRequest, DataRequest]:
    """Bind both scalar requests to the same reaction and requested thermal point."""
    pair = normalize_request(pair)
    return (
        DataRequest(pair.target, "delta_h_standard_eV", conditions=pair.conditions),
        DataRequest(pair.target, "delta_g_eV", conditions=pair.conditions),
    )


def _rrho_report_basis(
    report: dict,
    report_sha256: str,
    reaction: ReactionCandidate,
    aliases: Mapping[str, str] | None = None,
) -> dict:
    """Describe the parent and state statistics of a qualified original RRHO report."""
    points, parent = report.get("states"), report.get("endpoint_report")
    coefficients = net_stoichiometry(reaction)
    bound = _rrho_state_binding(report, reaction, aliases)
    if (
        report.get("model") != "gas_ideal_rrho"
        or not fullmatch(r"[0-9a-f]{64}", report_sha256)
        or not isinstance(points, dict)
        or not all(target in bound for target in points)
        or {bound[target] for target in points} != coefficients.keys()
        or not isinstance(parent, dict)
        or not isinstance(parent.get("sha256"), str)
        or not fullmatch(r"[0-9a-f]{64}", parent["sha256"])
        or parent.get("calculation_stage", "baseline") not in {"baseline", "refined"}
        or not all(
            isinstance(parent.get(name), dict) for name in ("stationary_model", "electronic_model")
        )
    ):
        raise _PairEvidenceError(
            "RRHO report does not identify the reaction states and parent model", "source_review"
        )
    states = []
    for source, point in sorted(points.items(), key=lambda item: bound[item[0]]):
        target = bound[source]
        coefficient = coefficients[target]
        if (
            not isinstance(point, dict)
            or point.get("coefficient") != coefficient
            or not all(
                type(point.get(key)) is int and point[key] > 0
                for key in ("symmetry_number", "electronic_degeneracy")
            )
        ):
            raise _PairEvidenceError(
                "RRHO state does not match the reaction coefficient and statistics", "source_review"
            )
        states.append(
            {
                "target": target,
                "coefficient": coefficient,
                "symmetry_number": point["symmetry_number"],
                "electronic_degeneracy": point["electronic_degeneracy"],
            }
        )
    changes = {source: target for source, target in bound.items() if source != target}
    return {
        "model": "gas_ideal_rrho",
        "reference": "common_electronic_endpoints_with_zero_point_energy",
        "endpoint_report_sha256": parent["sha256"],
        "calculation_stage": parent.get("calculation_stage", "baseline"),
        "stationary_model": parent["stationary_model"],
        "electronic_model": parent["electronic_model"],
        "states": states,
    } | ({"state_aliases": changes} if changes else {})


def _rrho_state_binding(
    report: dict, reaction: ReactionCandidate, aliases: Mapping[str, str] | None
) -> dict[str, str]:
    """Bind every original participant, including a spectator with zero net contribution."""
    written = report.get("equation")
    parsed = parse_equation(written) if isinstance(written, str) else None
    if (
        parsed is None
        or report.get("process", "attested") != reaction.process
        or report.get("stabilization") != reaction.stabilization
    ):
        raise _PairEvidenceError("the thermal report does not identify the requested channel")
    names = {term.species for term in (*reaction.reactants, *reaction.products)}
    source_names = {state.id for state in parsed[1]}
    if source_names == names:
        bound = {name: name for name in names}
    else:
        retained = {state_reference_id(name, aliases): name for name in names}
        bound = {
            source: retained[ref]
            for source in source_names
            if (ref := state_reference_id(source, aliases)) in retained
        }
        if (
            len(retained) != len(names)
            or set(bound) != source_names
            or set(bound.values()) != names
        ):
            raise _PairEvidenceError("the RRHO state inventory lacks an unambiguous correspondence")
    if len(bound) != len(names) or bind_equation_key(parsed[0], bound) != reaction.equation_key:
        raise _PairEvidenceError(
            "the RRHO equation differs in participants, direction or coefficients"
        )
    return bound


def rrho_common_basis(
    originals: Mapping[str, tuple[str, dict]],
    reaction: ReactionCandidate,
    aliases: Mapping[str, str] | None = None,
) -> dict:
    """Compare the physical inputs of both selected reports independently of their location."""
    if originals.keys() != {"enthalpy", "gibbs"}:
        raise _PairEvidenceError("both selected RRHO originals are required", "source_information")
    bases = []
    bindings: dict[str, str] = {}
    physical_points = []
    for role, (digest, report) in originals.items():
        basis = _rrho_report_basis(report, digest, reaction, aliases)
        source_names = basis.pop("state_aliases", {})
        bindings.update(source_names)
        bases.append(basis)
        terms = {
            source_names.get(source, source): tuple(
                data.get(field)
                for field in (
                    "e0_eV",
                    "enthalpy_increment_eV",
                    "entropy_eV_per_K",
                    "gibbs_increment_eV",
                )
            )
            for source, data in report["states"].items()
        }
        if not all(finite_number(value) for values in terms.values() for value in values):
            raise _PairEvidenceError(
                "the RRHO originals lack finite state contributions", "source_review"
            )
        quantity, increment = (
            ("delta_h_standard_eV", "enthalpy_increment_eV")
            if role == "enthalpy"
            else ("delta_g_standard_eV", "gibbs_increment_eV")
        )
        total = rrho_reaction_difference(
            [
                (row["coefficient"], row["e0_eV"], row[increment])
                for row in report["states"].values()
            ]
        )
        declared = report.get(quantity)
        if not finite_number(declared) or not isclose(declared, total, rel_tol=0, abs_tol=1e-9):
            raise _PairEvidenceError(
                "the RRHO reaction total differs from its state contributions", "source_review"
            )
        physical_points.append(
            (report.get("temperature_K"), report.get("standard_pressure_Pa"), terms)
        )
    if bases[0] != bases[1] or physical_points[0] != physical_points[1]:
        raise _PairEvidenceError(
            "the RRHO originals differ in endpoints, state statistics or thermal contributions"
        )
    return (
        bases[0]
        | {"report_sha256_by_role": {role: digest for role, (digest, _) in originals.items()}}
        | ({"state_aliases": bindings} if bindings else {})
    )


def nasa_pair_energy_reference(models: Mapping[str, Sequence[Thermo]], point: dict) -> dict:
    """Verify each state's full fits and the common reference of its integration constants."""
    anchors: set[float] = set()
    conventions: set[str] = set()
    for target, fits in models.items():
        state = parse_state_id(target)
        if state is None or not fits:
            raise _PairEvidenceError(f"no identified NASA7 state model for {target}", "identity")
        if len({thermo_physical_key(fit) for fit in fits}) != 1:
            raise _PairEvidenceError(f"the selected NASA7 fits differ for {target}")
        if not all(
            valid_thermo(fit)
            and nasa_covers_point(fit, point["temperature_K"], point["standard_pressure_Pa"])
            for fit in fits
        ):
            raise _PairEvidenceError(f"the NASA7 fits do not cover the standard point for {target}")
        for fit in fits:
            anchor, convention = _nasa_reference(fit, target, state.charge)
            anchors.add(anchor)
            if convention is not None:
                conventions.add(convention)
    if len(anchors) != 1 or len(conventions) > 1:
        raise _PairEvidenceError(
            "the NASA7 reaction states use different formation anchors or electron conventions"
        )
    return {
        "element_basis": "elements_standard_states",
        "formation_temperature_K": next(iter(anchors)),
    } | ({"electron_convention": next(iter(conventions))} if conventions else {})


def _nasa_reference(fit: Thermo, target: str, charge: int) -> tuple[float, str | None]:
    declaration = fit.source_declaration
    ref = declaration.get("thermodynamic_reference") if isinstance(declaration, dict) else None
    if not isinstance(ref, dict) or ref.get("element_basis") != "elements_standard_states":
        raise _PairEvidenceError(
            f"declare the elemental energy reference of the NASA7 fit for {target}",
            "source_information",
        )
    anchor = ref.get("formation_temperature_K")
    if (
        not finite_number(anchor)
        or anchor < 0
        or ref.get("standard_pressure_Pa") != fit.standard_pressure_Pa
    ):
        raise _PairEvidenceError(
            f"verify the NASA7 formation anchor and standard pressure for {target}", "source_review"
        )
    if not charge or anchor == 0:
        return anchor, None
    convention = ref.get("electron_convention")
    if convention not in ("ion", "electron"):
        raise _PairEvidenceError(
            f"the charged NASA7 fit needs its electron convention for {target}",
            "source_information",
        )
    return anchor, convention


def _nasa_basis(
    components: tuple[dict, dict],
    coefficients: dict[str, float],
    evidence: Mapping[str, StateEvidence],
    point: dict,
) -> dict:
    by_state: dict[str, list[str]] = {state: [] for state in coefficients}
    for component in components:
        terms = component["inputs"]
        if (
            len(terms) != len(coefficients)
            or {term.get("target"): term.get("coefficient") for term in terms} != coefficients
        ):
            raise _PairEvidenceError(
                "the selected NASA7 models cover different reaction states or coefficients"
            )
        for term in terms:
            by_state[term["target"]].append(term["record_ref"])
    states = []
    fits = {}
    for target, refs in sorted(by_state.items()):
        selected = set(refs)
        models = {
            ref: record.thermo
            for record in evidence[target].records
            if record.thermo is not None
            and (ref := calculation_record_reference(record)) in selected
        }
        if models.keys() != selected:
            raise _PairEvidenceError(f"the selected state records lack a NASA7 fit for {target}")
        states.append(
            {"target": target, "coefficient": coefficients[target], "record_refs": sorted(selected)}
        )
        fits[target] = list(models.values())
    return {
        "model": "NASA7",
        "reference": "species_NASA7_integration_constants",
        "energy_reference": nasa_pair_energy_reference(fits, point),
        "states": states,
    }


def _rrho_basis(
    components: tuple[dict, dict],
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    point: dict,
) -> dict:
    sources = {
        calculation_record_reference(record): record for record in evidence.observable_records
    }
    originals = {}
    parsed = {}
    aliases = dict(evidence.observable_structure_aliases)
    for role, component, quantity in zip(
        ("enthalpy", "gibbs"),
        components,
        ("delta_h_standard_eV", "delta_g_standard_eV"),
        strict=True,
    ):
        terms = component["inputs"]
        record = sources.get(terms[0]["record_ref"]) if len(terms) == 1 else None
        if (
            record is None
            or record.provenance.provider != "psi4_calculation"
            or record.provenance.collection != "gas_phase_rrho"
            or quantity not in record.checked_quantities
            or not isinstance(record.source_declaration, dict)
        ):
            raise _PairEvidenceError(
                "the selected reaction records lack a checked common model and energy reference",
                "source_information",
            )
        digest = record.source_declaration["report"]["sha256"]
        aliases.update(calculation_state_aliases(record, evidence.source_bindings) or {})
        if digest not in parsed:
            parsed[digest] = archived_document(record.calculation_reports[digest])
        report = parsed[digest]
        originals[role] = (digest, report)
        if component["value"] != report.get(quantity) or any(
            report.get(k) != v for k, v in point.items()
        ):
            raise _PairEvidenceError(
                "the selected values or reference point differ from their RRHO original",
                "source_review",
            )
    return rrho_common_basis(
        originals,
        reaction,
        aliases if aliases or evidence.source_bindings is not None else None,
    )


def standard_thermochemistry_pair(
    request: DataRequest,
    reaction: ReactionCandidate,
    outcomes: tuple[QuantityResult, ...],
    states: Mapping[str, StateEvidence],
    evidence: ReactionEvidence,
) -> dict:
    """Qualify the selected H and G together without changing either scalar selection."""
    enthalpy, gibbs = outcomes
    h, g = enthalpy.document(), gibbs.document()
    result: dict = {
        "dependencies": (enthalpy.request, gibbs.request),
        "conditions": {},
        "inputs": [
            {"role": "enthalpy", "request_key": enthalpy.request.key},
            {"role": "gibbs", "request_key": gibbs.request.key},
        ],
    }
    unavailable = [item for item in (h, g) if item["status"] != "available"]
    if unavailable:
        blockers = [
            item for item in unavailable if item["status"] == "not_applicable"
        ] or unavailable
        statuses = {item["status"] for item in blockers}
        requirements = []
        for item in blockers:
            for req in item.get("requirements", ()):
                if req not in requirements:
                    requirements.append(req)
        return result | {
            "status": next(iter(statuses)) if len(statuses) == 1 else "unavailable",
            "reason": " / ".join(dict.fromkeys(item["reason"] for item in blockers)),
            "requirements": requirements,
        }
    enthalpy_point = h["conditions"]
    point = {
        "temperature_K": enthalpy_point.get("delta_h_standard_temperature_K"),
        "standard_pressure_Pa": enthalpy_point.get("delta_h_standard_reference_pressure_Pa"),
    }
    coefficients = net_stoichiometry(reaction)
    try:
        if not coefficients:
            return result | {
                "status": "not_applicable",
                "reason": "all state contributions cancel without selecting a thermal model",
            }
        if not all(finite_number(v) and v > 0 for v in point.values()) or point != g["conditions"]:
            raise _PairEvidenceError(
                "the selected quantities require a common temperature and standard pressure"
            )
        result["conditions"] = point
        methods = (h["operation"], g["operation"])
        if methods == PAIR_COMPONENT_OPERATIONS["NASA7"]:
            basis = _nasa_basis((h, g), coefficients, states, point)
        elif methods == PAIR_COMPONENT_OPERATIONS["gas_ideal_rrho"]:
            basis = _rrho_basis((h, g), reaction, evidence, point)
        else:
            raise _PairEvidenceError(
                "the selected enthalpy and Gibbs energy use different models or energy references"
            )
    except _PairEvidenceError as error:
        reason = str(error)
        return result | {
            "status": "unavailable",
            "reason": reason,
            "requirements": [
                asdict(Requirement(error.responsibility, request.target, request.quantity, reason))
            ],
        }
    return result | {
        "status": "available",
        "thermal_basis": basis,
        "reason": "enthalpy and Gibbs energy share the states, reference point and thermal model",
    }
