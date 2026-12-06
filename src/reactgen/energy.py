"""State-energy differences from qualified endpoints and a few closed cycles.

Inputs have already passed quantity/source selection. This module adds and
subtracts their physical relationships; it never approves a source or infers
reaction probability. NIST ion thermochemistry defines adiabatic IE/EA and
distinguishes thermochemical limits from appearance energies and barriers:
https://webbook.nist.gov/chemistry/ion/
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import asdict, dataclass, field, replace
from fractions import Fraction
from itertools import product
from math import fsum
from typing import cast

from reactgen.balance import nuclide_correspondence
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest, owned_value
from reactgen.model import (
    DIRECT_STATE_RELATION,
    ELECTRON,
    REVERSED_STATE_RELATION,
    Requirement,
    StateCandidate,
    StateKey,
    state_excitation,
    stoichiometric_sum,
)
from reactgen.records import (
    FormationReference,
    Property,
    StateRecord,
    calculation_record_reference,
    energy_properties_equivalent,
    normalized_property,
)
from reactgen.structure import (
    declared_ground_state,
    endpoint_structure_matches,
    named_adiabatic_structure_matches,
    physical_state_key,
    structure_key,
)
from reactgen.thermo import complete_formation_reference, formation_state_reference
from reactgen.units import energy_eV

EnergyVector = tuple[tuple[StateKey, float], ...]
ReviewSource = tuple[str, tuple[str, str | None, str | None]]
COMPLETE_RELATION_CONFLICT = "inconsistent_complete_energy_relation"


@dataclass(frozen=True)
class EnergyInput:
    record_id: str
    record_ref: str
    target: str
    quantity: str
    value: float
    source_value: float
    source_unit: str | None
    definition: str | None = None
    reference: FormationReference | None = None
    related_state: str | None = None
    method: str = "unknown"
    provider: str | None = None
    collection: str | None = None
    declared_range: tuple[float, float] | None = None
    series: tuple[str, str] | None = None
    property_record: Property | None = None
    numerical_use: str = "reviewed"

    def term(self, coefficient: float) -> dict:
        result: dict = {
            "record_id": self.record_id,
            "record_ref": self.record_ref,
            "target": self.target,
            "quantity": self.quantity,
            "coefficient": coefficient,
            "value_amu" if self.quantity == "mass_amu" else "value_eV": self.value,
            "source_value": self.source_value,
            "source_unit": self.source_unit,
            "definition": self.definition,
            "method": self.method,
            "provider": self.provider,
            "collection": self.collection,
        }
        if self.related_state is not None:
            result["related_state"] = self.related_state
        if self.quantity != "delta_e_eV":
            request: dict = {"target": self.target, "quantity": self.quantity}
            if self.related_state is not None:
                request["related_state"] = self.related_state
            if self.definition:
                request["definition"] = self.definition
            if self.reference is not None and self.quantity != "mass_amu":
                reference = {k: v for k, v in asdict(self.reference).items() if v is not None}
                if self.quantity in {"proton_affinity_eV", "gas_basicity_eV"}:
                    keys = (
                        {"temperature_K"}
                        if self.quantity == "proton_affinity_eV"
                        else {"temperature_K", "standard_pressure_Pa"}
                    )
                    reference = {k: v for k, v in reference.items() if k in keys}
                if reference:
                    request["reference"] = reference
            result["source_request"] = request
        if self.series is not None:
            result["calculation_report_sha256"], result["calculation_stage"] = self.series
        if self.numerical_use != "reviewed":
            result["numerical_use"] = self.numerical_use
        return result


@dataclass(frozen=True)
class EnergyRelation:
    """A declared products-minus-reactants quantity for specific states."""

    coefficients: EnergyVector
    energy: EnergyInput


@dataclass(frozen=True)
class EnergyDifference:
    value: float
    operation: str
    inputs: tuple[Mapping, ...] = ()
    conditions: dict[str, float] = field(default_factory=dict)
    declared_range: tuple[float, float] | None = None
    # Expanded original terms for comparison. Keep the actual offered record in inputs.
    source_inputs: tuple[Mapping, ...] | None = None
    dependencies: tuple[DataRequest, ...] = ()

    @property
    def original_inputs(self) -> tuple[Mapping, ...]:
        return self.inputs if self.source_inputs is None else self.source_inputs


_SourceExpression = frozenset[tuple[tuple[str, str, str], Fraction]]


def distinct_endpoint_estimates(estimates: list[EnergyDifference]) -> list[EnergyDifference]:
    """Compare a proven common signed source expression once, retaining audit offers elsewhere."""
    if not any(item.source_inputs is not None for item in estimates):
        return estimates
    expressions = [_source_expression(item.original_inputs) for item in estimates]
    expanded = {
        expression
        for item, expression in zip(estimates, expressions, strict=True)
        if item.source_inputs is not None and expression
    }
    representatives: dict[_SourceExpression, EnergyDifference] = {}
    for item, expression in sorted(
        zip(estimates, expressions, strict=True),
        key=lambda offer: (offer[0].declared_range is None, offer[0].source_inputs is not None),
    ):
        if expression is not None and expression in expanded:
            representatives.setdefault(expression, item)
    result = []
    for item, expression in zip(estimates, expressions, strict=True):
        if expression is None or expression not in expanded:
            result.append(item)
        elif expression in representatives:
            result.append(representatives.pop(expression))
    return result


def _source_expression(inputs: tuple[Mapping, ...]) -> _SourceExpression | None:
    coefficients: dict[tuple[str, str, str], Fraction] = defaultdict(Fraction)
    for term in inputs:
        if not {"record_ref", "target", "quantity", "coefficient"} <= term.keys():
            return None
        key = (term["record_ref"], term["target"], term["quantity"])
        coefficients[key] += Fraction(str(term["coefficient"]))
    return frozenset((key, value) for key, value in coefficients.items() if value)


@dataclass(frozen=True)
class LevelChange:
    initial: str
    final: str
    estimates: tuple[EnergyDifference, ...]
    conflicts: tuple[Requirement, ...] = ()


def complete_route_conflicts(requirements: Iterable[Requirement]) -> tuple[Requirement, ...]:
    """Source choices from complete endpoint arithmetic, before missing-data enrichment."""
    return tuple(
        dict.fromkeys(item for item in requirements if item.responsibility == "source_selection")
    )


def _comparable_combinations(
    groups: Sequence[Sequence[EnergyDifference]], requirements: list[Requirement] | None
) -> Iterator[tuple[EnergyDifference, ...]]:
    """Compare one varying term or complete cases linked by their original calculation."""
    if any(not group for group in groups):
        return
    offers = [
        [(item, _calculation_origins(item.original_inputs)) for item in group] for group in groups
    ]
    varying = {i for i, group in enumerate(groups) if len({item.value for item in group}) > 1}
    covered: list[set[float]] = [set() for _ in groups]
    tested = set()
    for anchor, stage in _energy_cases(offers, varying):
        combination = _fill_energy_terms(offers, varying, anchor, stage)
        if combination is None:
            continue
        key = tuple((term.value, repr(term.inputs)) for term in combination)
        if key in tested:
            continue
        tested.add(key)
        for values, term in zip(covered, combination, strict=True):
            values.add(term.value)
        yield combination
    if requirements is not None:
        unresolved_groups = varying if varying and any(covered) else set(range(len(groups)))
        targets = {
            (term["target"], term["quantity"], term.get("related_state"))
            for i in unresolved_groups
            for option, origins in offers[i]
            if option.value not in covered[i]
            if not tested or not _excluded_stage(offers, i, origins)
            for term in option.original_inputs
            if "record_ref" in term
        }
        requirements.extend(
            Requirement(
                "source_selection",
                target,
                quantity,
                "qualified terms of a complete energy relation lack a consistent set of records; "
                "review their source correspondence or provide a direct difference",
                related_state=related,
                data_request=DataRequest(
                    target,
                    "state_energy_difference_eV" if quantity == "delta_e_eV" else quantity,
                    related,
                ),
            )
            for target, quantity, related in sorted(targets, key=repr)
        )


_Origin = tuple[str, str]
_EnergyOffer = tuple[EnergyDifference, frozenset[_Origin]]


def _calculation_origins(inputs: Iterable[Mapping]) -> frozenset[_Origin]:
    return frozenset(
        (term["calculation_report_sha256"], term["calculation_stage"])
        for term in inputs
        if "calculation_report_sha256" in term
    )


def _consistent_stages(origins: frozenset[_Origin]) -> bool:
    return len(origins) == len(dict(origins))


def _excluded_stage(
    offers: list[list[_EnergyOffer]], index: int, origins: frozenset[_Origin]
) -> bool:
    """An alternative cannot use the opposite stage of a mandatory term."""
    return any(
        i != index and all(not _consistent_stages(origins | other) for _, other in group)
        for i, group in enumerate(offers)
    )


def _energy_cases(
    offers: list[list[_EnergyOffer]], varying: set[int]
) -> Iterator[tuple[tuple[int, _EnergyOffer] | None, _Origin | None]]:
    if len(varying) > 1:
        stages = set.intersection(
            *({origin for _, origins in offers[i] for origin in origins} for i in varying)
        )
        for stage in sorted(stages):
            yield None, stage
        return
    available_stages = sorted(
        {origin for group in offers for _, origins in group for origin in origins}
    )
    index = next(iter(varying), None)
    anchors: list[tuple[int, _EnergyOffer] | None] = (
        [(index, offer) for offer in offers[index]] if index is not None else [None]
    )
    for anchor in anchors:
        yield anchor, None
        for stage in available_stages:
            yield anchor, stage


def _fill_energy_terms(
    offers: list[list[_EnergyOffer]],
    varying: set[int],
    anchor: tuple[int, _EnergyOffer] | None,
    stage: _Origin | None,
) -> tuple[EnergyDifference, ...] | None:
    origins = frozenset((stage,)) if stage is not None else frozenset()
    if anchor is not None:
        origins |= anchor[1][1]
    if not _consistent_stages(origins):
        return None
    scoped = []
    for i, group in enumerate(offers):
        if anchor is not None and i == anchor[0]:
            group = [anchor[1]]
        elif i in varying:
            group = [offer for offer in group if stage in offer[1]]
        applicable = [offer for offer in group if _consistent_stages(origins | offer[1])]
        if len({item.value for item, _ in applicable}) != 1:
            return None
        scoped.append(applicable)
    # Fix mandatory stage choices first. An equal-valued independent record
    # need not impose another archive stage on the rest of the calculation.
    ordered = sorted(range(len(scoped)), key=lambda i: len({offer[1] for offer in scoped[i]}))
    terms = {}
    for i in ordered:
        applicable = [offer for offer in scoped[i] if _consistent_stages(origins | offer[1])]
        if not applicable:
            return None
        item, written = min(
            applicable,
            key=lambda offer: (-len(offer[1] & origins), len(offer[1] - origins), sorted(offer[1])),
        )
        terms[i] = item
        origins |= written
    return tuple(terms[i] for i in range(len(scoped)))


def _term_options(
    records: Iterable[tuple[EnergyInput, float]],
) -> tuple[EnergyDifference, ...]:
    return tuple(
        EnergyDifference(
            coefficient * record.value,
            "",
            (record.term(coefficient),),
            declared_range=_scaled_range(record.declared_range, coefficient),
        )
        for record, coefficient in records
    )


def physical_coefficients(
    contributors: dict[str, float], states: Mapping[str, StateCandidate]
) -> dict[StateKey, float]:
    """Cancel identical physical states before looking up energy relations."""
    terms: dict[StateKey, list[float]] = defaultdict(list)
    for state_id, coefficient in contributors.items():
        if state_id != ELECTRON:
            terms[physical_state_key(states[state_id])].append(coefficient)
    return {key: value for key, parts in terms.items() if (value := stoichiometric_sum(parts)) != 0}


def endpoint_order_issue(
    vector: dict[StateKey, float],
    value: float,
    *,
    ground_states: Iterable[StateCandidate] = (),
    definition: str | None = None,
) -> str | None:
    """Check a signed difference with a known ordering of two resolved gas states.

    Bound nonnegative ground charge stages increase in energy toward ionization
    (NIST ASD GSIE definition). This does not order resonances, negative ions,
    different isomers, or a sum that also changes other states.
    https://physics.nist.gov/PhysRefData/ASD/Html/iehelp.html
    """
    if len(vector) != 2:
        return None
    if definition == TOTAL_INTERNAL_STATE_DIFFERENCE and any(
        state.scope != "level" for state in vector
    ):
        return None
    declared = {
        physical_state_key(state) for state in ground_states if state.state.kind == "ground"
    }

    def ground(key: StateKey) -> bool:
        return key.kind == "ground" or key in declared

    lower, higher = sorted(vector, key=lambda key: (key.charge, not ground(key)))
    if (
        lower.composition != higher.composition
        or lower.phase != higher.phase
        or lower.phase != "gas"
        or lower.scope not in {"level", "term"}
        or higher.scope not in {"level", "term"}
        or vector[lower] != -vector[higher]
        or not endpoint_structure_matches(lower, higher)
    ):
        return None
    increase = value if vector[higher] > 0 else -value
    if ground(lower) and ground(higher) and 0 <= lower.charge < higher.charge and increase <= 0:
        return "a higher ground ionization stage must lie above the lower stage"
    if (
        lower.charge == higher.charge
        and ground(lower)
        and state_excitation(higher.kind, higher.label)
        in {"electronic", "vibrational", "rotational"}
        and increase < 0
    ):
        return "the signed difference places a resolved excited level below its own ground state"
    return None


def admissible_differences(
    vector: dict[StateKey, float],
    proposals: list[EnergyDifference],
    requirements: list[Requirement] | None = None,
    *,
    ground_states: Iterable[StateCandidate] = (),
    definition: str | None = None,
) -> list[EnergyDifference]:
    """Keep derived and direct differences subject to the same endpoint ordering."""
    accepted = []
    for proposal in proposals:
        issue = endpoint_order_issue(
            vector, proposal.value, ground_states=ground_states, definition=definition
        )
        if issue is None:
            accepted.append(proposal)
        elif requirements is not None:
            requirements.extend(
                Requirement(
                    "source_review",
                    term["target"],
                    term["quantity"],
                    issue,
                    related_state=term.get("related_state"),
                    data_request=DataRequest(
                        term["target"],
                        "state_energy_difference_eV"
                        if term["quantity"] == "delta_e_eV"
                        else term["quantity"],
                        term.get("related_state"),
                    ),
                )
                for term in proposal.inputs
                if "record_id" in term
            )
    return accepted


def signature(coefficients: dict[StateKey, float]) -> EnergyVector:
    return tuple(sorted(coefficients.items(), key=lambda item: repr(item[0])))


def _reverse(vector: EnergyVector) -> EnergyVector:
    return tuple((state, -n) for state, n in vector)


class EnergyRelations:
    """Index qualified signed endpoint differences for one analysis."""

    def __init__(
        self,
        relations: Iterable[EnergyRelation],
        *,
        rejected: Iterable[tuple[EnergyVector, Requirement]] = (),
        review_sources: Mapping[str, ReviewSource] | None = None,
        charge_pairs: Mapping[str, Mapping] | None = None,
    ) -> None:
        self.review_sources = dict(review_sources or {})
        self.charge_pairs = owned_value(charge_pairs) if charge_pairs is not None else None
        self._rejected: dict[EnergyVector, list[Requirement]] = defaultdict(list)
        for vector, requirement in rejected:
            self._rejected[vector].append(requirement)
            self._rejected[_reverse(vector)].append(requirement)
        self._signed: dict[EnergyVector, list[tuple[EnergyInput, float]]] = defaultdict(list)
        for relation in relations:
            self._signed[relation.coefficients].append((relation.energy, 1.0))
            self._signed[_reverse(relation.coefficients)].append((relation.energy, -1.0))
        self._fragments = {
            vector: {state for state, n in vector if n > 0}
            for vector in self._signed
            if _is_dissociation(vector)
        }

    def difference(
        self, coefficients: dict[StateKey, float], requirements: list[Requirement] | None = None
    ) -> list[EnergyDifference]:
        """Use one exact relation or two cuts with a shared fragment."""
        if not coefficients:
            return [EnergyDifference(0.0, "identical_state_cancellation")]
        vector = signature(coefficients)
        results = [
            EnergyDifference(
                sign * source.value,
                DIRECT_STATE_RELATION if sign == 1 else REVERSED_STATE_RELATION,
                (source.term(sign),),
                declared_range=_scaled_range(source.declared_range, sign),
            )
            for source, sign in self._signed.get(vector, ())
        ]
        # Orient each input toward dissociation, regardless of how the source
        # writes it. Look up the other cut from the exact signed remainder.
        for cut, fragments in self._fragments.items():
            remainder = coefficients.copy()
            for state, n in cut:
                remainder[state] = stoichiometric_sum((remainder.get(state, 0.0), -n))
            other = signature({state: -n for state, n in remainder.items() if n})
            if fragments.isdisjoint(self._fragments.get(other, ())):
                continue
            cuts = (
                _term_options(self._signed[cut]),
                _term_options((source, -sign) for source, sign in self._signed[other]),
            )
            results.extend(
                EnergyDifference(
                    fsum((left.value, right.value)),
                    "two_dissociation_transfer_cycle",
                    (*left.inputs, *right.inputs),
                )
                for left, right in _comparable_combinations(cuts, requirements)
            )
        if requirements is not None:
            requirements.extend(
                sorted(self._rejected.get(vector, ()), key=lambda item: item.target)
            )
        return results


def _scaled_range(bounds: tuple[float, float] | None, scale: float) -> tuple[float, float] | None:
    if bounds is None or scale == 1:
        return bounds
    lower, upper = bounds[0] * scale, bounds[1] * scale
    return (upper, lower) if scale < 0 else (lower, upper)


def _is_dissociation(coefficients: EnergyVector) -> bool:
    return [n for _, n in coefficients if n < 0] == [-1] and stoichiometric_sum(
        n for _, n in coefficients if n > 0
    ) >= 2


def formation_differences(
    contributors: dict[str, float],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    *,
    operation: str = "zero_K_formation_difference",
    requirements: list[Requirement] | None = None,
) -> list[EnergyDifference]:
    """Compare 0 K formation values within a shared elemental reference."""
    if not contributors:
        return [EnergyDifference(0.0, "identical_state_cancellation")]
    groups: dict[FormationReference, dict[str, list[EnergyInput]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for state in contributors:
        particle = states[state]
        if (
            particle.phase != "gas"
            or particle.state.scope not in {"level", "term"}
            or particle.identity_scope == "composition"
        ):
            return []
        for item in values.get((state, "enthalpy_formation_eV"), ()):
            reference = formation_state_reference(item.reference, particle.charge)
            if (
                reference is not None
                and reference.temperature_K == 0
                and complete_formation_reference(reference, particle.charge, all_gas=True)
            ):
                groups[reference][state].append(item)
    complete = {
        reference for reference, offers in groups.items() if offers.keys() == contributors.keys()
    }
    if (
        not complete
        and requirements is not None
        and {state for offers in groups.values() for state in offers} == contributors.keys()
    ):
        requirements.extend(
            Requirement(
                "source_review",
                state,
                "enthalpy_formation_eV.formation_reference",
                "reconcile 0 K formation values at one common standard-pressure reference",
                data_request=DataRequest(
                    state,
                    "enthalpy_formation_eV",
                    reference={"temperature_K": 0, "basis": "standard_elements"},
                ),
            )
            for state in contributors
        )
    results: list[EnergyDifference] = []
    for reference in sorted(complete, key=lambda ref: ref.standard_pressure_Pa or 0.0):
        offers = [
            tuple(
                _formation_offer(record, coefficient, states[state], states, values)
                for record in groups[reference][state]
            )
            for state, coefficient in contributors.items()
        ]
        results.extend(
            _formation_sum(combination, operation)
            for combination in _comparable_combinations(offers, requirements)
        )
    return results


def _formation_offer(
    record: EnergyInput,
    coefficient: float,
    state: StateCandidate,
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
) -> EnergyDifference:
    sources = _formation_offset_sources(record, state, states, values)
    if sources is None:
        return EnergyDifference(coefficient * record.value, "", (record.term(coefficient),))
    terms = tuple(source.term(coefficient) for source in sources)
    declaration = {
        "operation": "derived_formation_record",
        "record_id": record.record_id,
        "record_ref": record.record_ref,
        "target": record.target,
        "quantity": record.quantity,
    }
    return EnergyDifference(
        _signed_native_energy_sum(terms),
        "",
        (*terms, declaration),
        source_inputs=terms,
    )


def _formation_offset_sources(
    record: EnergyInput,
    state: StateCandidate,
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
) -> tuple[EnergyInput, EnergyInput] | None:
    """Confirm the original two records of an explicit offset against qualified inputs."""
    prop = record.property_record
    if (
        prop is None
        or prop.method != "calculated"
        or prop.unit != "eV"
        or prop.uncertainty is not None
    ):
        return None
    origin = prop.source_declaration
    if not isinstance(origin, dict) or origin.get("operation") != "resolved_level_formation_offset":
        return None
    name = origin.get("parent_state")
    declared = parse_state_id(name) if isinstance(name, str) else None
    grounds = [
        ground
        for ground in _level_reference_states(state, states, values)
        if declared is not None
        and _bound_reference_key(declared.id, states) == _bound_reference_key(ground.id, states)
    ]
    ground = grounds[0] if len(grounds) == 1 else None
    if (
        declared is None
        or ground is None
        or state.state.kind == "ground"
        or _bound_reference_key(declared.id, states) != _bound_reference_key(ground.id, states)
        or origin.get("reference_temperature_K") != 0
    ):
        return None
    parent = _matching_property(
        origin.get("parent_formation_enthalpy"),
        values.get((ground.id, "enthalpy_formation_eV"), ()),
    )
    level = _matching_property(
        origin.get("level_property"),
        _offsets(values, state.id, "excitation_energy_eV", ground.id, None, states=states),
    )
    if parent is None or level is None or parent.reference != record.reference:
        return None
    expected = parent.value + level.value
    if origin.get("level_energy_eV") != level.value or record.value not in (
        expected,
        round(expected, 6),
    ):
        return None
    return parent, level


def _matching_property(declaration: object, inputs: Sequence[EnergyInput]) -> EnergyInput | None:
    if not isinstance(declaration, dict):
        return None
    try:
        written = normalized_property(declaration)
    except ValueError:
        return None
    matching = [
        item
        for item in inputs
        if item.property_record is not None
        and item.source_value == written.value
        and item.source_unit == written.unit
        and energy_properties_equivalent(item.property_record, written)
    ]
    return matching[0] if len(matching) == 1 else None


def _formation_sum(combination: tuple[EnergyDifference, ...], operation: str) -> EnergyDifference:
    inputs = tuple(source for term in combination for source in term.inputs)
    originals = _combined_source_inputs(combination)
    return EnergyDifference(
        _signed_native_energy_sum(originals)
        if originals
        else fsum(term.value for term in combination),
        operation,
        inputs,
        {"reference_temperature_K": 0.0},
        source_inputs=originals,
    )


def _combined_source_inputs(terms: Sequence[EnergyDifference]) -> tuple[Mapping, ...] | None:
    if not any(term.source_inputs is not None for term in terms):
        return None
    return tuple(source for term in terms for source in term.original_inputs)


def level_differences(
    initial: str,
    final: str,
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    requirements: list[Requirement] | None = None,
) -> list[EnergyDifference]:
    """Signed gap for a validated pair of internal states of one species."""
    return _endpoint_differences(
        {initial: -1.0, final: 1.0}, states, values, relations, requirements
    )


def complete_level_differences(
    coefficients: dict[str, float],
    changes: list[LevelChange],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    requirements: list[Requirement],
) -> list[EnergyDifference]:
    """Add validated level gaps to one independently evaluated endpoint remainder.

    Subtracting the mapped changes fixes the remaining signed stoichiometry.
    A conflict matters only when every term, including the remainder, has coverage.
    """
    if (
        not coefficients
        or not changes
        or any(not (change.estimates or change.conflicts) for change in changes)
    ):
        return []
    remainder_terms = {state: [n] for state, n in coefficients.items()}
    for change in changes:
        remainder_terms.setdefault(change.initial, []).append(1)
        remainder_terms.setdefault(change.final, []).append(-1)
    remainder = {
        state: n for state, terms in remainder_terms.items() if (n := stoichiometric_sum(terms))
    }
    remainder_requirements: list[Requirement] = []
    residuals = _endpoint_differences(remainder, states, values, relations, remainder_requirements)
    conflicts = complete_route_conflicts(remainder_requirements)
    if not (residuals or conflicts):
        return []
    requirements.extend(conflicts)
    requirements.extend(requirement for change in changes for requirement in change.conflicts)
    return [
        EnergyDifference(
            fsum((*(gap.value for gap in gaps), residual.value)),
            "level_gaps_plus_remaining_endpoints",
            (*(term for gap in gaps for term in gap.inputs), *residual.inputs),
            residual.conditions,
            source_inputs=_combined_source_inputs((residual, *gaps)),
            dependencies=tuple(
                {
                    item.key: item for term in (residual, *gaps) for item in term.dependencies
                }.values()
            ),
        )
        for residual, *gaps in _comparable_combinations(
            [residuals, *(change.estimates for change in changes)], requirements
        )
    ]


def _endpoint_differences(
    contributors: dict[str, float],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    requirements: list[Requirement] | None = None,
) -> list[EnergyDifference]:
    if not contributors:
        return [EnergyDifference(0.0, "identical_state_cancellation")]
    if any(
        state.identity_scope == "composition"
        or state.state.scope not in {"level", "term"}
        or state.phase != "gas"
        for state in (states[state_id] for state_id in contributors)
    ):
        return []
    vector = physical_coefficients(contributors, states)
    direct = admissible_differences(
        vector, relations.difference(vector, requirements), requirements
    )
    return direct + derived_endpoint_differences(
        contributors, vector, states, values, relations, requirements=requirements
    )


def derived_endpoint_differences(
    contributors: dict[str, float],
    vector: dict[StateKey, float],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    *,
    requirements: list[Requirement] | None = None,
    level_changes: list[LevelChange] | None = None,
) -> list[EnergyDifference]:
    """Build comparable derived differences for both full events and residuals."""
    derived = formation_differences(contributors, states, values, requirements=requirements)
    derived.extend(reduced_differences(contributors, states, values, relations, requirements))
    if level_changes:
        derived.extend(
            complete_level_differences(
                contributors,
                level_changes,
                states,
                values,
                relations,
                requirements if requirements is not None else [],
            )
        )
    return admissible_differences(vector, derived, requirements)


def reduced_differences(
    contributors: dict[str, float],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    requirements: list[Requirement] | None = None,
) -> list[EnergyDifference]:
    """Combine resolved level offsets and charge-stage differences on a common basis."""
    levels = []
    for state_id, n in contributors.items():
        choices = _ground_levels(states[state_id], states, values, requirements)
        if not choices:
            return []
        levels.append((n, choices))

    results: list[EnergyDifference] = []
    for route in product(*(choices for _, choices in levels)):
        ground_terms: dict[str, list[float]] = defaultdict(list)
        offsets: list[tuple[EnergyDifference, ...]] = []
        for (n, _), (ground, options) in zip(levels, route, strict=True):
            ground_terms[ground.id].append(n)
            if options:
                offsets.append(_term_options((option, n) for option in options))
        for neutral, terms in _charge_routes(
            ground_terms, offsets, states, values, requirements, relations.charge_pairs
        ):
            if terms and all(terms):
                results.extend(
                    _complete_cycle(neutral, terms, states, values, relations, requirements)
                )
    return results


def _complete_cycle(
    neutral: dict[str, float],
    offsets: list[tuple[EnergyDifference, ...]],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    requirements: list[Requirement] | None,
) -> Iterator[EnergyDifference]:
    vector = physical_coefficients(neutral, states)
    bases = relations.difference(vector, requirements)
    if not vector and len(offsets) == 1:
        # The one input's declared range is meaningful even when nominal
        # values agree. Keep each alternative for the collision comparison.
        for term in offsets[0]:
            yield _adiabatic_cycle(bases[0], term)
        return
    if vector:
        bases.extend(
            formation_differences(
                neutral,
                states,
                values,
                operation="neutral_zero_K_formation_difference",
                requirements=requirements,
            )
        )
    for base, *terms in _comparable_combinations([bases, *offsets], requirements):
        yield _adiabatic_cycle(base, *terms)


def _charge_routes(
    ground_terms: dict[str, list[float]],
    offsets: list[tuple[EnergyDifference, ...]],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    requirements: list[Requirement] | None,
    correspondences: Mapping[str, Mapping] | None = None,
) -> Iterator[tuple[dict[str, float], list[tuple[EnergyDifference, ...]]]]:
    """Only branch on independently qualified adjacent charge steps."""
    neutral = {}
    while ground_terms:
        ground_id = max(ground_terms, key=lambda item: (abs(states[item].charge), item))
        counts = ground_terms.pop(ground_id)
        n = stoichiometric_sum(counts)
        if not n:
            continue
        ground = states[ground_id]
        if ground.charge == 0:
            neutral[ground_id] = n
            continue
        steps = _charge_steps(
            ground, n, ground_terms, states, values, requirements, correspondences
        )
        if not steps:
            offsets.append(())
            continue
        # Carry the original counts to the next stage so a later cancellation
        # can still expose a small contribution beside a large one.
        for reference, options in steps[1:]:
            branch = ground_terms | {reference: [*ground_terms.get(reference, ()), *counts]}
            yield from _charge_routes(
                branch, [*offsets, options], states, values, requirements, correspondences
            )
        reference, options = steps[0]
        ground_terms[reference] = [*ground_terms.get(reference, ()), *counts]
        offsets.append(options)
    yield neutral, offsets


def _adiabatic_cycle(base: EnergyDifference, *terms: EnergyDifference) -> EnergyDifference:
    inputs = [source for term in terms for source in term.inputs]
    originals = _combined_source_inputs((base, *terms))
    operands = originals if originals is not None else (*base.inputs, *inputs)
    return EnergyDifference(
        _signed_native_energy_sum(tuple(term for term in operands if "coefficient" in term)),
        "adiabatic_charge_level_cycle:" + base.operation,
        (*base.inputs, *inputs),
        base.conditions,
        # An exact cancellation leaves the same signed physical quantity as
        # the one remaining record. Combining uncertain records needs more data.
        declared_range=terms[0].declared_range if len(terms) == 1 and not base.inputs else None,
        source_inputs=originals,
    )


def _signed_native_energy_sum(inputs: Sequence[Mapping]) -> float:
    """Cancel same-unit energy contributions before conversion to eV."""
    if len(inputs) == 1:
        term = inputs[0]
        return term["coefficient"] * term["value_eV"]
    native_terms: dict[float, Fraction] = defaultdict(Fraction)
    for term in inputs:
        # These inputs have already passed the energy-unit qualification.
        factor = cast(float, energy_eV(1.0, term["source_unit"]))
        native_terms[factor] += Fraction(str(term["source_value"])) * Fraction(
            str(term["coefficient"])
        )
    return fsum(float(total * Fraction(factor)) for factor, total in native_terms.items())


def _ground_levels(
    state: StateCandidate,
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    requirements: list[Requirement] | None,
) -> tuple[tuple[StateCandidate, tuple[EnergyInput, ...]], ...]:
    if state.phase != "gas" or state.state.scope not in {"level", "term"}:
        return ()
    if (ground := declared_ground_state(state, states.values())) is not None:
        return ((ground, ()),)
    result = []
    for ground in _level_reference_states(state, states, values):
        options = _offsets(
            values, state.id, "excitation_energy_eV", ground.id, requirements, states=states
        )
        if options:
            result.append((ground, options))
    return tuple(result)


def _charge_steps(
    ground: StateCandidate,
    coefficient: float,
    residual: Mapping[str, list[float]],
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    requirements: list[Requirement] | None,
    correspondences: Mapping[str, Mapping] | None = None,
) -> list[tuple[str, tuple[EnergyDifference, ...]]]:
    """Use each supported edge. An unrelated unmeasured graph cannot preempt it."""
    refs = charge_references(ground, states, correspondences=correspondences)
    quantity = "ionization_energy_eV" if ground.charge > 0 else "electron_affinity_eV"
    factor = coefficient if ground.charge > 0 else -coefficient
    steps = []
    for reference, requires_named in refs:
        options = _offsets(
            values,
            reference.id,
            quantity,
            ground.id,
            None,
            require_related=requires_named,
            states=states,
        )
        coefficients = {reference.id: -coefficient, ground.id: coefficient}
        vector = physical_coefficients(coefficients, states)
        formations = admissible_differences(
            vector,
            formation_differences(coefficients, states, values, requirements=requirements),
            requirements,
        )
        comparable = (
            *_term_options((option, factor) for option in options),
            *(
                replace(offer, source_inputs=offer.original_inputs)
                for offer in formations
                if ground.charge > 0 or offer.value * coefficient < 0
            ),
        )
        if comparable:
            steps.append((reference.id, comparable))
    requested = [
        (reference, named)
        for reference, named in refs
        if (pending := stoichiometric_sum(residual.get(reference.id, ())))
        and (pending < 0) != (coefficient < 0)
    ]
    missing = requested if len(requested) == 1 else []
    if not requested and not steps:
        missing = [(reference, named) for reference, named in refs if not named]
    if missing:
        reference, named = missing[0]
        if all(target != reference.id for target, _ in steps):
            _offsets(
                values,
                reference.id,
                quantity,
                ground.id,
                requirements,
                require_related=named,
                states=states,
            )
            if not steps:
                # Track known cancellation targets while collecting other missing work.
                steps.append((reference.id, ()))
    return steps


def _bound_reference_key(identifier: str, states: Mapping[str, StateCandidate]) -> StateKey | str:
    """Compare the context's bound model graph, retaining the declared identifier."""
    state = states.get(identifier) or parse_state_id(identifier)
    return physical_state_key(state, {}) if state is not None else identifier


def _compatible_offsets(
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    state_id: str,
    quantity: str,
    related_id: str,
    require_related: bool,
    states: Mapping[str, StateCandidate],
) -> tuple[EnergyInput, ...]:
    related_key = _bound_reference_key(related_id, states)
    return tuple(
        item
        for item in values.get((state_id, quantity), ())
        if (
            not require_related
            if item.related_state is None
            else _bound_reference_key(item.related_state, states) == related_key
        )
    )


def _offsets(
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    state_id: str,
    quantity: str,
    related_id: str,
    requirements: list[Requirement] | None,
    *,
    require_related: bool = False,
    states: Mapping[str, StateCandidate],
) -> tuple[EnergyInput, ...]:
    compatible = _compatible_offsets(
        values, state_id, quantity, related_id, require_related, states
    )
    if not compatible and requirements is not None:
        definition = {
            "ionization_energy_eV": "an adiabatic ionization energy",
            "electron_affinity_eV": "an adiabatic electron affinity for a bound anion",
            "excitation_energy_eV": "a resolved level offset",
        }[quantity]
        requirements.append(
            Requirement(
                "source_information",
                state_id,
                quantity,
                f"the endpoint reduction needs {definition} for {state_id} "
                f"relative to {related_id}",
                related_state=related_id if quantity != "excitation_energy_eV" else None,
                data_request=DataRequest(state_id, quantity, related_id),
            )
        )
    # A nonpositive EA cannot supply a bound endpoint.
    return tuple(
        replace(item, related_state=related_id)
        if quantity in {"ionization_energy_eV", "electron_affinity_eV"}
        and item.related_state is None
        else item
        for item in compatible
        if quantity != "electron_affinity_eV" or item.value > 0
    )


def _level_reference_states(
    state: StateCandidate,
    states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
) -> tuple[StateCandidate, ...]:
    """Bind qualified explicit level references before considering unnamed grounds.

    An unrelated ground candidate cannot erase a declaration's named reference.
    Different declared references remain separate routes for the complete event;
    this function does not choose or equate their physical endpoints.
    """
    references = {
        _bound_reference_key(item.related_state, states)
        for item in values.get((state.id, "excitation_energy_eV"), ())
        if item.related_state is not None
    }
    if not references:
        ordinary = ground_reference_state(state, states, state.charge)
        return (ordinary,) if ordinary is not None else ()
    key = physical_state_key(state)
    candidates = {
        _bound_reference_key(other.id, states): other
        for other in sorted(states.values(), key=lambda item: item.id, reverse=True)
        if other.composition == state.composition
        and other.phase == state.phase
        and other.charge == state.charge
        and other.state.kind == "ground"
        and other.state.scope in {"level", "term"}
        and _bound_reference_key(other.id, states) in references
        and endpoint_structure_matches(key, physical_state_key(other))
        and nuclide_correspondence(state, other) is True
    }
    return tuple(sorted(candidates.values(), key=lambda reference: reference.id))


def ground_reference_state(
    state: StateCandidate, states: Mapping[str, StateCandidate], charge: int
) -> StateCandidate | None:
    """Find the unique resolved ground reference at the requested charge stage."""
    key = physical_state_key(state)
    options = [
        other
        for other in _ground_charge_states(state, states, charge)
        if endpoint_structure_matches(key, physical_state_key(other))
    ]
    return options[0] if len(options) == 1 else None


def _ground_charge_states(
    state: StateCandidate, states: Mapping[str, StateCandidate], charge: int
) -> Iterator[StateCandidate]:
    """Find ground-state names on the required inventory, phase and charge axes."""
    return (
        other
        for other in states.values()
        if other.composition == state.composition
        and other.phase == state.phase
        and other.charge == charge
        and other.state.kind == "ground"
        and other.state.scope in {"level", "term"}
    )


def charge_pair_requires_name(
    reference: StateCandidate, endpoint: StateCandidate, quantity: str
) -> bool | None:
    """Return the evidence required by a gas ground charge pair, or no correspondence."""
    step = {"ionization_energy_eV": 1, "electron_affinity_eV": -1}.get(quantity)
    if (
        step is None
        or reference.charge < 0
        or (step < 0 and reference.charge != 0)
        or endpoint.charge != reference.charge + step
        or reference.composition != endpoint.composition
        or any(
            state.phase != "gas"
            or state.state.kind != "ground"
            or state.state.scope not in {"level", "term"}
            for state in (reference, endpoint)
        )
        or nuclide_correspondence(reference, endpoint) is not True
    ):
        return None
    if endpoint_structure_matches(physical_state_key(reference), physical_state_key(endpoint)):
        return False
    if named_adiabatic_structure_matches(reference, endpoint):
        return True
    if (reference.structure is None) != (endpoint.structure is None):
        specified = endpoint if reference.structure is None else reference
        try:
            if structure_key(specified) is not None:
                return True
        except ValueError:
            return None
    return None


def charge_pair_correspondences(states: Mapping[str, StateCandidate]) -> dict[str, dict]:
    """Retain every physical name requirement used by adjacent ground charge steps."""
    results = {}
    for endpoint in states.values():
        if (
            endpoint.phase != "gas"
            or endpoint.state.kind != "ground"
            or endpoint.state.scope not in {"level", "term"}
            or not (endpoint.charge > 0 or endpoint.charge == -1)
        ):
            continue
        quantity = "ionization_energy_eV" if endpoint.charge > 0 else "electron_affinity_eV"
        for reference in _ground_charge_states(endpoint, states, max(0, endpoint.charge - 1)):
            request = DataRequest(reference.id, quantity, related_state=endpoint.id)
            named = charge_pair_requires_name(reference, endpoint, quantity)
            results[request.key] = {
                "request": request.document(),
                "correspondence": "unresolved"
                if named is None
                else "named"
                if named
                else "ordinary",
            }
    return results


def charge_pair_source_quantities(results: Iterable[Mapping]) -> dict[str, set[str]]:
    """Identify charge-step properties considered by the retained quantity results.

    A record may declare unrelated quantities. Citing its mass, for example,
    does not require identifying the endpoint of its ionization-energy claim.
    Calculation inputs retain their own source quantity, including alternatives;
    dependency results are supplied alongside their consuming result.
    """
    quantities: dict[str, set[str]] = defaultdict(set)
    charge_steps = {"ionization_energy_eV", "electron_affinity_eV"}

    def inputs(value: object) -> None:
        if isinstance(value, Mapping):
            if value.get("quantity") in charge_steps and isinstance(
                ref := value.get("record_ref"), str
            ):
                quantities[ref].add(value["quantity"])
            for child in value.values():
                inputs(child)
        elif isinstance(value, list | tuple):
            for child in value:
                inputs(child)

    for result in results:
        if (quantity := result.get("quantity")) in charge_steps:
            for ref in result.get("record_refs", ()):
                quantities[ref].add(quantity)
        inputs(result.get("inputs", ()))
        inputs(result.get("alternatives", ()))
    return dict(quantities)


def charge_pair_source_states(
    states: Mapping[str, StateCandidate],
    records: Iterable[StateRecord],
    source_quantities: Mapping[str, Iterable[str]],
) -> dict[str, StateCandidate]:
    """Add only source endpoints whose charge-step quantity was actually considered."""
    scope = dict(states)
    for record in records:
        quantities = source_quantities.get(calculation_record_reference(record), ())
        for name in quantities:
            if name not in {"ionization_energy_eV", "electron_affinity_eV"}:
                continue
            if (prop := record.properties.get(name)) is None:
                continue
            scope[record.candidate.id] = record.candidate
            if (
                prop.related_state is not None
                and (related := parse_state_id(prop.related_state)) is not None
            ):
                scope[related.id] = related
    return scope


def charge_pair_name_requirement(
    reference: StateCandidate,
    endpoint: StateCandidate,
    quantity: str,
    correspondences: Mapping[str, Mapping] | None,
) -> bool | None:
    if correspondences is None:
        return charge_pair_requires_name(reference, endpoint, quantity)
    request = DataRequest(reference.id, quantity, related_state=endpoint.id)
    saved = correspondences.get(request.key, {}).get("correspondence")
    return False if saved == "ordinary" else True if saved == "named" else None


def charge_references(
    endpoint: StateCandidate,
    states: Mapping[str, StateCandidate],
    *,
    correspondences: Mapping[str, Mapping] | None = None,
) -> tuple[tuple[StateCandidate, bool], ...]:
    """Allow unnamed evidence only for a unique ordinary reference."""
    quantity = "ionization_energy_eV" if endpoint.charge > 0 else "electron_affinity_eV"
    charge = max(0, endpoint.charge - 1)
    offers = [
        (reference, named)
        for reference in _ground_charge_states(endpoint, states, charge)
        if (named := charge_pair_name_requirement(reference, endpoint, quantity, correspondences))
        is not None
    ]
    offers.sort(key=lambda item: item[0].id)
    ordinary = [reference for reference, named in offers if not named]
    anonymous = (
        ordinary[0].id
        if len(ordinary) == 1
        and ordinary_charge_partner(ordinary[0], states, quantity, correspondences=correspondences)
        is not None
        else None
    )
    return tuple((reference, reference.id != anonymous) for reference, _ in offers)


def ordinary_charge_partner(
    reference: StateCandidate,
    states: Mapping[str, StateCandidate],
    quantity: str,
    *,
    correspondences: Mapping[str, Mapping] | None = None,
) -> StateCandidate | None:
    """Resolve an unnamed relation only when both charge-stage lookups are unique."""
    step = {"ionization_energy_eV": 1, "electron_affinity_eV": -1}.get(quantity)
    if step is None:
        return None
    if correspondences is not None:
        endpoints = [
            state
            for state in _ground_charge_states(reference, states, reference.charge + step)
            if charge_pair_name_requirement(reference, state, quantity, correspondences) is False
        ]
        if len(endpoints) != 1:
            return None
        parents = [
            state
            for state in _ground_charge_states(endpoints[0], states, reference.charge)
            if charge_pair_name_requirement(state, endpoints[0], quantity, correspondences) is False
        ]
        return endpoints[0] if len(parents) == 1 and parents[0].id == reference.id else None
    endpoint = ground_reference_state(reference, states, reference.charge + step)
    if endpoint is None or charge_pair_requires_name(reference, endpoint, quantity) is not False:
        return None
    inverse = ground_reference_state(endpoint, states, reference.charge)
    return endpoint if inverse is not None and inverse.id == reference.id else None
