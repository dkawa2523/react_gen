"""Endpoint screening over already qualified scientific inputs.

Source retrieval belongs to explicit acquisition; qualification and quantity
selection are supplied by the common scientific context.
This module owns endpoint arithmetic choices, collision-condition applicability
and the named energy-conservation proposition. The independent proton-transfer
calculation uses finite-temperature conjugate-pair inputs. These values do not
establish a rate, mechanism, lifetime or a multi-event pathway.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import partial
from math import fsum, isclose, isfinite, nextafter
from typing import Literal, cast

from reactgen.case import CollisionPair, Conditions
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.energy import (
    COMPLETE_RELATION_CONFLICT,
    EnergyDifference,
    EnergyInput,
    EnergyRelations,
    LevelChange,
    admissible_differences,
    complete_level_differences,
    complete_route_conflicts,
    derived_endpoint_differences,
    distinct_endpoint_estimates,
    endpoint_order_issue,
    level_differences,
    physical_coefficients,
)
from reactgen.model import (
    ELECTRON,
    EXACT_STATE_RELATION_OPERATIONS,
    GROUP_ENERGY_LOWER,
    GROUP_ENERGY_UPPER,
    Assessment,
    CandidateSet,
    EnergyConstraint,
    QuantityCalculation,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    StateKey,
    binary_collision_partners,
    side_key,
    stoichiometric_sum,
)
from reactgen.process import fixed_internal_point, isotope_inventory_requirements
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import physical_state_key
from reactgen.thermo import net_stoichiometry, proton_conjugate
from reactgen.units import ELECTRON_MASS_U

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict, not a credential
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"
VERDICT_NA = "not_applicable"

_ExitBalance = Literal["nonnegative", "positive", "zero"]
_EXIT_BALANCE_REASON: dict[_ExitBalance, str] = {
    "nonnegative": "the exit requires nonnegative energy",
    "positive": "an emitted photon and product recoil require positive energy",
    "zero": "an isolated fixed single-product exit requires zero",
}


@dataclass(frozen=True)
class CompleteLevelGroup:
    """Exhaustive member list with the qualified declaration that supplies it."""

    members: tuple[str, ...]
    source: dict
    issues: tuple[Requirement, ...] = ()


@dataclass(frozen=True)
class _GroupEndpoints:
    group: str
    calculations: dict[str, QuantityCalculation] = field(default_factory=dict)
    requirements: tuple[Requirement, ...] = ()
    member_ranges: dict[str, tuple[float, float]] = field(default_factory=dict)


@dataclass(frozen=True)
class _EndpointEstimate:
    point: QuantityCalculation
    competing: tuple[EnergyDifference, ...] = ()
    declared_intervals: tuple[EnergyDifference, ...] = ()
    unlinked: tuple[Requirement, ...] = ()

    def available(self) -> tuple[EnergyDifference, ...]:
        if self.competing:
            return self.competing
        if self.point.value is None:
            return ()
        return (EnergyDifference(self.point.value, self.point.operation, self.point.inputs),)


@dataclass(frozen=True)
class ReactionEndpoints:
    calculations: dict[str, QuantityCalculation]
    estimate: _EndpointEstimate
    internal_difference: QuantityCalculation
    intrinsic: Assessment
    group: _GroupEndpoints | None = None
    model_issue: Requirement | None = None
    outside: Assessment | None = None


@dataclass(frozen=True)
class CollisionCondition:
    """A nominal entrance point and its coordinates, or why no point applies."""

    relative_eV: float | None = None
    inputs: tuple[dict, ...] = ()
    requirements: tuple[Requirement, ...] = ()
    lab_eV: float | None = None
    lab_projectile: str | None = None
    fractions: dict[str, float] = field(default_factory=dict)
    mass_requirements: tuple[Requirement, ...] = ()
    point_exclusion: Requirement | None = None

    def energy_on_axis(
        self, frame: str, projectile: str | None
    ) -> tuple[float | None, tuple[Requirement, ...]]:
        if frame == "com":
            return self.relative_eV, self.requirements
        if projectile == self.lab_projectile and self.lab_eV is not None:
            return self.lab_eV, ()
        if self.relative_eV is None:
            return None, self.requirements
        if projectile is not None and (fraction := self.fractions.get(projectile)):
            value = self.relative_eV / fraction
            if isfinite(value):
                return value, ()
        return None, self.mass_requirements


def calculation_reason(requirements: tuple[Requirement, ...]) -> str:
    return "; ".join(dict.fromkeys(item.reason for item in requirements))


def endpoint_calculations(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    selection: DataSelection | None,
    alternative_values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    *,
    energy_states: Mapping[str, StateCandidate],
    conservation: Assessment,
    identity_requirements: dict[str, tuple[Requirement, ...]],
    property_issues: dict[tuple[str, str], tuple[Requirement, ...]],
    state_assessments: dict[str, dict[str, Assessment]],
    level_transitions: tuple[tuple[str, str], ...],
    complete_groups: Mapping[str, CompleteLevelGroup] | None = None,
    internal_relations: EnergyRelations | None = None,
    ground_states: tuple[StateCandidate, ...] = (),
    preserving_pairs: tuple[tuple[str, str], ...] = (),
) -> ReactionEndpoints:
    """Evaluate the states and exit model independently of any chosen incident energy."""
    outside = _screening_scope(reaction, candidates, conservation)
    if outside is not None:
        missing = QuantityCalculation("not_applicable", None, "eV", outside.message)
        return ReactionEndpoints({}, _EndpointEstimate(missing), missing, outside, outside=outside)
    net = net_stoichiometry(reaction)
    coefficients = {state: n for state, n in net.items() if state != ELECTRON}
    requirements = _isotope_requirements(reaction, conservation)
    internal_requirements = requirements or _internal_preservation_requirements(
        reaction, energy_states, preserving_pairs
    )
    shared_transition = None
    if len(level_transitions) == 1 and not internal_requirements:
        initial, final = level_transitions[0]
        shared_transition = (initial, final) if coefficients == {initial: -1, final: 1} else None
    calculations, level_changes = _level_calculations(
        level_transitions if shared_transition is None else (),
        candidates,
        energy_states,
        values,
        relations,
        identity_requirements,
        alternative_values,
        property_issues,
        reaction_id=reaction.id,
        internal_relations=internal_relations,
        ground_states=ground_states,
    )
    estimate = partial(
        _endpoint_difference,
        reaction,
        values=values,
        relations=relations,
        selection=selection,
        alternative_values=alternative_values,
        energy_states=energy_states,
        identity_requirements=identity_requirements,
        property_issues=property_issues,
        internal_relations=internal_relations,
        ground_states=ground_states,
    )
    if requirements:
        endpoint = _EndpointEstimate(
            QuantityCalculation(
                "unavailable", None, "eV", calculation_reason(requirements), requirements
            )
        )
    else:
        endpoint = estimate(
            candidates,
            coefficients,
            level_changes=level_changes,
        )
    difference = endpoint.point
    internal_endpoint = (
        _EndpointEstimate(
            QuantityCalculation(
                "unavailable",
                None,
                "eV",
                calculation_reason(internal_requirements),
                internal_requirements,
            )
        )
        if internal_requirements
        else estimate(candidates, coefficients, level_changes=level_changes, total_internal=True)
    )
    internal_difference = internal_endpoint.point
    if shared_transition is not None:
        calculations["level_gap_1_eV"] = _level_gap_result(
            *shared_transition, internal_difference, reaction_id=reaction.id
        )
    group = (
        _group_endpoints(
            reaction,
            coefficients,
            energy_states,
            complete_groups or {},
            lambda expanded, net: estimate(expanded, net, level_changes=[], total_internal=True),
        )
        if not internal_requirements and internal_difference.value is None
        else None
    )
    if group is not None:
        calculations.update(group.calculations)
        internal_difference = _group_endpoint_result(group, reaction.id)
        if difference.value is None:
            difference = internal_difference
    calculations["state_energy_difference_eV"] = difference
    balance = _exit_balance(reaction)
    model_issue = _collision_model_requirement(reaction, _single_product(reaction))
    energy = _intrinsic_energy(reaction, internal_endpoint, group, balance, model_issue)
    energy = _bound_endpoint_applicability(
        energy, reaction, coefficients, candidates, state_assessments
    )
    return ReactionEndpoints(
        calculations, internal_endpoint, internal_difference, energy, group, model_issue
    )


def collision_calculations(
    reaction: ReactionCandidate,
    endpoints: ReactionEndpoints,
    collision: CollisionCondition,
    candidates: CandidateSet,
    state_assessments: dict[str, dict[str, Assessment]],
) -> tuple[dict[str, QuantityCalculation], dict[str, Assessment]]:
    """Compare the incident energy with the previously evaluated physical endpoints."""
    if collision.point_exclusion is not None:
        reason = collision.point_exclusion.reason
        excluded = {"collision": _budget_result(VERDICT_NA, reason)}
        if endpoints.outside is not None:
            return {}, excluded
        return {
            "collision_energy_margin_eV": QuantityCalculation(
                "not_applicable", None, "eV", reason, operation="collision_condition_not_applicable"
            )
        }, excluded
    if endpoints.outside is not None:
        return {}, {
            "collision": replace(
                endpoints.outside, proposition="collision_energy_necessary_condition"
            )
        }
    internal_difference = endpoints.internal_difference
    internal_endpoint = endpoints.estimate
    group = endpoints.group
    model_issue = endpoints.model_issue
    balance = _exit_balance(reaction)
    coefficients = net_stoichiometry(reaction)
    coefficients.pop(ELECTRON, None)
    calculations: dict[str, QuantityCalculation] = {}
    relative = collision.relative_eV
    collision_context = {} if relative is None else {"relative_collision_energy_eV": relative}
    extra_claims: dict[str, Assessment] = {}
    energy, margin = _collision_budget(
        reaction,
        internal_difference,
        collision,
        balance,
        model_issue,
        group=group,
        competing=internal_endpoint.competing,
        unlinked=internal_endpoint.unlinked,
    )
    energy = _bound_endpoint_applicability(
        energy, reaction, coefficients, candidates, state_assessments
    )
    bounds, comparison = _collision_evidence(
        reaction.id,
        collision,
        internal_endpoint if group is None and model_issue is None else None,
        balance,
        energy,
    )
    calculations.update(bounds)
    if comparison is not None:
        extra_claims["collision_comparison"] = _bound_endpoint_applicability(
            comparison, reaction, coefficients, candidates, state_assessments
        )
    calculations.update(
        collision_energy_margin_eV=replace(
            margin,
            conditions=collision_context,
            inputs=(
                {
                    "request_key": DataRequest(
                        reaction.id,
                        "state_energy_difference_eV",
                        definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                    ).key,
                    "coefficient": -1.0,
                },
                *collision.inputs,
            ),
            dependencies=(
                DataRequest(
                    reaction.id,
                    "state_energy_difference_eV",
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                ),
            ),
        ),
    )
    return calculations, {"collision": energy, **extra_claims}


def _internal_preservation_requirements(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    preserving_pairs: tuple[tuple[str, str], ...],
) -> tuple[Requirement, ...]:
    """Cancel internal energies only for fixed points or a model's held particles.

    A term/group name can describe different microscopic states on the two
    sides. Its net stoichiometric coefficient alone cannot cancel those
    internal contributions. The existing endpoint-vector models do not bind
    that missing correlation, even when the same coarse name is retained.
    """
    sides = []
    representatives: dict[StateKey, StateCandidate] = {}
    for terms in (reaction.reactants, reaction.products):
        counts: dict[StateKey, list[float]] = defaultdict(list)
        for term in terms:
            if term.species != ELECTRON:
                state = states[term.species]
                key = physical_state_key(state, {})
                counts[key].append(term.n)
                representatives.setdefault(key, state)
        sides.append({key: stoichiometric_sum(parts) for key, parts in counts.items()})
    held = Counter(
        physical_state_key(states[initial], {})
        for initial, final in preserving_pairs
        if physical_state_key(states[initial], {}) == physical_state_key(states[final], {})
    )
    request = DataRequest(
        reaction.id, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
    )
    return tuple(
        Requirement(
            "external_models",
            state.id,
            "internal_state_preservation",
            "equal state-domain labels do not establish unchanged internal energy; "
            "identify the participating internal levels or specify a model that binds "
            "the internal change of the retained particles",
            data_request=request,
        )
        for key, state in sorted(representatives.items(), key=lambda item: item[1].id)
        if not fixed_internal_point(state)
        and stoichiometric_sum((min(sides[0].get(key, 0), sides[1].get(key, 0)), -held[key])) > 0
    )


def _group_endpoints(
    reaction: ReactionCandidate,
    coefficients: dict[str, float],
    energy_states: Mapping[str, StateCandidate],
    groups: Mapping[str, CompleteLevelGroup],
    estimate: Callable[[CandidateSet, dict[str, float]], _EndpointEstimate],
) -> _GroupEndpoints | None:
    """Vary one defined group on one side, preserving all other physical endpoints."""
    if not groups or _collision_model_requirement(reaction, capture=False) is not None:
        return None
    reactants = {term.species for term in reaction.reactants}
    products = {term.species for term in reaction.products}
    unresolved = {
        state_id for state_id in coefficients if energy_states[state_id].state.scope != "level"
    }
    if len(unresolved) != 1:
        return None
    group_id = next(iter(unresolved))
    if group_id not in reactants ^ products or (group := groups.get(group_id)) is None:
        return None
    if group.issues:
        return _GroupEndpoints(group_id, requirements=group.issues)
    expanded = CandidateSet(states=dict(energy_states))
    unchanged = {key: number for key, number in coefficients.items() if key != group_id}
    missing = []
    inputs: list[Mapping] = [group.source]
    ranges = {}
    for member in group.members:
        if member not in energy_states:
            missing.append(
                Requirement(
                    "source_information",
                    member,
                    "state_energy_identity",
                    "obtain the declared group's resolved member",
                )
            )
            continue
        net = unchanged | {
            member: stoichiometric_sum((unchanged.get(member, 0), coefficients[group_id]))
        }
        endpoint = estimate(expanded, {key: number for key, number in net.items() if number})
        point = endpoint.point
        estimates = endpoint.available()
        if not estimates or endpoint.unlinked:
            missing.extend(
                point.requirements
                or (
                    Requirement(
                        "source_information", member, "state_energy_difference_eV", point.reason
                    ),
                )
            )
            continue
        values = [result.value for result in estimates]
        ranges[member] = min(values), max(values)
        for result in estimates:
            inputs.append(
                {
                    "operation": "group_member_endpoint",
                    "member": member,
                    "member_delta_e_eV": result.value,
                }
            )
            inputs.extend(result.inputs)
    if missing:
        return _GroupEndpoints(group_id, requirements=tuple(dict.fromkeys(missing)))
    calculations = {
        quantity: QuantityCalculation(
            "computed",
            value,
            "eV",
            "Extremum across applicable endpoint estimates of all declared resolved members.",
            inputs=tuple(inputs),
            operation="complete_group_endpoint_extremum",
        )
        for quantity, value in (
            (GROUP_ENERGY_LOWER, min(lower for lower, _ in ranges.values())),
            (GROUP_ENERGY_UPPER, max(upper for _, upper in ranges.values())),
        )
    }
    return _GroupEndpoints(group_id, calculations, member_ranges=ranges)


def _group_endpoint_result(group: _GroupEndpoints, reaction_id: str) -> QuantityCalculation:
    if group.requirements:
        return QuantityCalculation(
            "unavailable", None, "eV", calculation_reason(group.requirements), group.requirements
        )
    return QuantityCalculation(
        "unavailable",
        None,
        "eV",
        "This endpoint is a complete group with a range of energies.",
        inputs=tuple(
            {"request_key": DataRequest(reaction_id, name).key}
            for name in (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER)
        ),
        operation="complete_group_endpoint_range",
        dependencies=(
            DataRequest(reaction_id, GROUP_ENERGY_LOWER),
            DataRequest(reaction_id, GROUP_ENERGY_UPPER),
        ),
    )


def _endpoint_difference(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    coefficients: dict[str, float],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    selection: DataSelection | None,
    alternative_values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    level_changes: list[LevelChange],
    *,
    energy_states: Mapping[str, StateCandidate],
    identity_requirements: dict[str, tuple[Requirement, ...]],
    property_issues: dict[tuple[str, str], tuple[Requirement, ...]],
    internal_relations: EnergyRelations | None = None,
    total_internal: bool = False,
    ground_states: tuple[StateCandidate, ...] = (),
) -> _EndpointEstimate:
    participants = tuple(coefficients)
    vector = physical_coefficients(coefficients, energy_states)
    unresolved = any(_unresolved_energy_state(state, candidates) for state in participants)
    fixed_levels = all(key.scope == "level" for key in vector)
    cycle_requirements: list[Requirement] = []
    direct = (
        []
        if unresolved or (total_internal and not fixed_levels)
        else relations.difference(vector, cycle_requirements)
    )
    if not unresolved and internal_relations is not None and (total_internal or fixed_levels):
        direct.extend(internal_relations.difference(vector, cycle_requirements))
    direct_requirements = tuple(cycle_requirements)
    policy = (
        selection.for_request(
            DataRequest(
                reaction.id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None,
            )
        )
        if selection
        else None
    )
    reference_changes = [
        change
        for change in level_changes
        if all(
            energy_states[state].state.scope == "level" for state in (change.initial, change.final)
        )
    ]
    derived = (
        []
        if unresolved or (total_internal and not fixed_levels)
        else derived_endpoint_differences(
            coefficients,
            vector,
            energy_states,
            values,
            relations,
            requirements=cycle_requirements,
            level_changes=level_changes if total_internal else reference_changes,
        )
    )
    if total_internal and not fixed_levels and internal_relations is not None:
        # Every mapped level change already has a complete internal model.
        # An uncancelled remainder also needs a full model, never term origins.
        derived = complete_level_differences(
            coefficients,
            level_changes,
            energy_states,
            {},
            internal_relations,
            cycle_requirements,
        )
    component_only = total_internal and any(
        not _complete_level_inputs(item) for item in (*direct, *derived)
    )
    if total_internal:
        direct = [item for item in direct if _complete_level_inputs(item)]
        derived = [item for item in derived if _complete_level_inputs(item)]
    definition = TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None
    direct = admissible_differences(
        vector, direct, cycle_requirements, ground_states=ground_states, definition=definition
    )
    derived = admissible_differences(
        vector, derived, cycle_requirements, ground_states=ground_states, definition=definition
    )
    proposals, constrained, check_cycles = _endpoint_proposals(direct, derived, policy)
    proposals = distinct_endpoint_estimates(proposals)
    cycle_requirements = _relation_requests(
        cycle_requirements,
        reaction.id,
        definition=TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None,
    )
    conflicts = complete_route_conflicts(cycle_requirements) if check_cycles else ()
    difference = _state_difference_calculation(
        reaction.id,
        participants,
        candidates,
        proposals,
        identity_requirements,
        values,
        _explain_property_issues(cycle_requirements, property_issues),
        conflicts=conflicts,
        definition=TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None,
    )
    if total_internal and not proposals and not cycle_requirements:
        unassigned = {
            name
            for name in participants
            if (key := physical_state_key(energy_states[name])) in vector and key.scope == "term"
        }
        if unassigned or component_only:
            reason = (
                "the retained 0 K reference or component energies do not determine the "
                "total internal energy change across the declared state domains; "
                "identify the participating internal levels or supply a qualified complete model"
            )
            needs = (
                tuple(
                    Requirement("identity", name, "collision_internal_state_domain", reason)
                    for name in sorted(unassigned)
                )
                if unassigned
                else (
                    Requirement(
                        "source_information",
                        reaction.id,
                        "total_internal_state_difference",
                        reason,
                        data_request=DataRequest(
                            reaction.id,
                            "state_energy_difference_eV",
                            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                        ),
                    ),
                )
            )
            difference = QuantityCalculation(
                "unavailable",
                None,
                "eV",
                reason,
                needs,
            )
    if constrained and not proposals:
        requirements = tuple(
            _relation_requests(
                list(_selected_relation_reviews(direct_requirements, policy, relations)),
                reaction.id,
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None,
            )
        ) or (
            Requirement(
                "source_selection",
                reaction.id,
                "delta_e_eV",
                "the requested direct-energy records do not supply an applicable state difference; "
                "inspect the selected record target, definition and review status",
                data_request=DataRequest(
                    reaction.id,
                    "state_energy_difference_eV",
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE if total_internal else None,
                ),
            ),
        )
        difference = QuantityCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    offered = [*direct, *derived]
    if (not total_internal or fixed_levels) and _more_endpoint_values(
        difference, values, alternative_values
    ):
        more = derived_endpoint_differences(
            coefficients,
            vector,
            energy_states,
            alternative_values,
            relations,
            level_changes=level_changes if total_internal else reference_changes,
        )
        offered.extend(
            item
            for item in more
            if not total_internal or (fixed_levels and _complete_level_inputs(item))
        )
    alternatives = _difference_alternatives(
        difference,
        offered,
        vector,
        ground_states=ground_states,
        definition=definition,
    )
    difference = replace(
        difference,
        dependencies=tuple(
            {
                item.key: item
                for item in (
                    *difference.dependencies,
                    *(item for proposal in offered for item in proposal.dependencies),
                )
            }.values()
        ),
    )
    if total_internal and difference.value is not None:
        difference = replace(
            difference,
            reason="Total products-minus-reactants internal energy for the specified state "
            "domains and qualified model; probability, barriers and occurrence are undetermined.",
        )
    competing = tuple(proposals) if conflicts or len({item.value for item in proposals}) > 1 else ()
    return _EndpointEstimate(
        replace(difference, alternatives=alternatives) if alternatives else difference,
        competing,
        tuple(item for item in proposals if item.declared_range is not None),
        conflicts,
    )


def _complete_level_inputs(estimate: EnergyDifference) -> bool:
    """A mode or term origin alone is not a complete rovibronic-level energy.

    IUPAC Q04979 distinguishes electronic, vibrational and rotational internal
    contributions: https://goldbook.iupac.org/terms/view/Q04979 .
    """
    return not any(
        term.get("definition")
        in {"adiabatic_0k_term_gap", "harmonic_fundamental", "rigid_rotor_at_equilibrium_geometry"}
        for term in estimate.original_inputs
    )


def _screening_scope(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    conservation: Assessment,
) -> Assessment | None:
    if reaction.surface is not None or reaction.family == "surface":
        return Assessment(
            VERDICT_NA,
            (),
            "gas-state endpoint screening does not include a surface reservoir",
            proposition="intrinsic_energy_balance",
            scope="Gas collisions only.",
        )
    if conservation.verdict == VERDICT_FAIL:
        return Assessment(
            VERDICT_NA,
            ("assessment:conservation",),
            "a collision energy budget requires a conserved reaction equation",
            proposition="intrinsic_energy_balance",
            scope="Conserved gas-phase collision equations.",
        )
    non_gas = candidates.nongas_participants(reaction)
    if any(phase != "unknown" for phase in non_gas.values()):
        return Assessment(
            VERDICT_NA,
            (),
            "the represented reaction includes a nongas reactant or product",
            proposition="intrinsic_energy_balance",
            scope="Gas collisions only.",
        )
    if non_gas:
        reason = "identify participant phases before screening the event"
        return Assessment(
            VERDICT_UNKNOWN,
            (),
            reason,
            proposition="intrinsic_energy_balance",
            scope="Gas collisions only.",
            requirements=tuple(
                Requirement("identity", state, "phase", reason) for state in sorted(non_gas)
            ),
        )
    return None


def _level_calculations(
    transitions: tuple[tuple[str, str], ...],
    candidates: CandidateSet,
    energy_states: Mapping[str, StateCandidate],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    relations: EnergyRelations,
    identities: dict[str, tuple[Requirement, ...]],
    alternative_values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    property_issues: dict[tuple[str, str], tuple[Requirement, ...]],
    *,
    reaction_id: str,
    internal_relations: EnergyRelations | None = None,
    ground_states: tuple[StateCandidate, ...] = (),
) -> tuple[dict[str, QuantityCalculation], list[LevelChange]]:
    calculations = {}
    changes = []
    for number, (initial, final) in enumerate(sorted(transitions), start=1):
        name = f"level_gap_{number}_eV"
        cycle_requirements: list[Requirement] = []
        vector = physical_coefficients({initial: -1.0, final: 1.0}, energy_states)
        fixed_levels = all(key.scope == "level" for key in vector)
        proposals = (
            level_differences(initial, final, energy_states, values, relations, cycle_requirements)
            if fixed_levels
            else []
        )
        proposals = [item for item in proposals if _complete_level_inputs(item)]
        if internal_relations is not None:
            proposals.extend(internal_relations.difference(vector, cycle_requirements))
        proposals = admissible_differences(
            vector,
            proposals,
            cycle_requirements,
            ground_states=ground_states,
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
        offered = proposals
        proposals = distinct_endpoint_estimates(proposals)
        cycle_requirements = _relation_requests(cycle_requirements, reaction_id, quantity=name)
        conflicts = complete_route_conflicts(cycle_requirements)
        gap = _state_difference_calculation(
            reaction_id,
            (initial, final),
            candidates,
            proposals,
            identities,
            values,
            _explain_property_issues(cycle_requirements, property_issues),
            quantity=name,
            conflicts=conflicts,
        )
        unassigned = tuple(
            state for state in (initial, final) if energy_states[state].state.scope == "term"
        )
        if unassigned and not proposals and not cycle_requirements:
            reason = (
                "identify the internal levels or supply their qualified total internal difference"
            )
            gap = QuantityCalculation(
                "unavailable",
                None,
                "eV",
                reason,
                tuple(
                    Requirement("identity", state, "collision_internal_state_domain", reason)
                    for state in unassigned
                ),
            )
        if _more_endpoint_values(gap, values, alternative_values):
            offered = (
                [
                    item
                    for item in level_differences(
                        initial, final, energy_states, alternative_values, relations
                    )
                    if _complete_level_inputs(item)
                ]
                if fixed_levels
                else []
            )
            if internal_relations is not None:
                offered.extend(internal_relations.difference(vector))
        calculations[name] = _level_gap_result(
            initial,
            final,
            replace(
                gap,
                alternatives=_difference_alternatives(
                    gap,
                    offered,
                    vector,
                    ground_states=ground_states,
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                ),
            ),
        )
        applicable: tuple[EnergyDifference, ...] = ()
        retain_sources = any(
            "calculation_report_sha256" in term
            for proposal in proposals
            for term in proposal.original_inputs
        )
        if conflicts or retain_sources or len({item.value for item in proposals}) > 1:
            applicable = tuple(proposals)
        elif gap.value is not None:
            applicable = (
                EnergyDifference(
                    gap.value,
                    gap.operation,
                    ({"request_key": DataRequest(reaction_id, name).key, "coefficient": 1.0},),
                    source_inputs=proposals[0].original_inputs,
                    dependencies=(DataRequest(reaction_id, name),),
                ),
            )
        changes.append(LevelChange(initial, final, applicable, conflicts))
    return calculations, changes


def _relation_requests(
    requirements: list[Requirement],
    reaction_id: str,
    *,
    quantity: str = "state_energy_difference_eV",
    definition: str | None = None,
) -> list[Requirement]:
    """Keep source work targets while requesting the represented physical endpoint."""
    return [
        replace(
            item,
            data_request=DataRequest(reaction_id, quantity, definition=definition),
        )
        if item.quantity == "delta_e_eV"
        else item
        for item in requirements
    ]


def _level_gap_result(
    initial: str,
    final: str,
    gap: QuantityCalculation,
    *,
    reaction_id: str | None = None,
) -> QuantityCalculation:
    if gap.value is None:
        reason = gap.reason
    else:
        direction = "upward" if gap.value > 0 else "downward" if gap.value < 0 else "equal energy"
        reason = f"nominal single-particle internal energy gap ({direction})"
    if reaction_id is not None:
        # This pair is the entire uncancelled event. Keep the selected result
        # and trace its sources and alternatives through the event calculation.
        request = DataRequest(
            reaction_id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
        gap = replace(
            gap,
            inputs=(
                {
                    "request_key": request.key,
                    "coefficient": 1.0,
                },
            ),
            operation="single_level_event_difference",
            dependencies=(request,),
            alternatives=(),
        )
    return replace(
        gap,
        reason=f"For {initial} → {final}, {reason}",
        inputs=({"operation": "level_state_pair", "initial": initial, "final": final}, *gap.inputs),
    )


def _unresolved_energy_state(state_id: str, candidates: CandidateSet) -> bool:
    state = candidates.states[state_id]
    return state.identity_scope == "composition" or state.state.scope not in {"level", "term"}


def _difference_alternatives(
    result: QuantityCalculation,
    proposals: list[EnergyDifference],
    vector: dict[StateKey, float] | None = None,
    *,
    ground_states: tuple[StateCandidate, ...] = (),
    definition: str | None = None,
) -> tuple[dict, ...]:
    output: list[dict] = [
        {
            "value": item.value,
            "unit": "eV",
            "operation": item.operation,
            "inputs": item.inputs,
            "conditions": item.conditions,
        }
        for item in proposals
        if item.inputs != result.inputs or item.value != result.value
    ]
    if vector:
        output = [
            item
            for item in output
            if endpoint_order_issue(
                vector, item["value"], ground_states=ground_states, definition=definition
            )
            is None
        ]
    unique = {repr(item): item for item in output}
    return tuple(unique.values())


def _more_endpoint_values(
    result: QuantityCalculation,
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    alternatives: dict[tuple[str, str], tuple[EnergyInput, ...]],
) -> bool:
    """Reclose an offered cycle when a selected input hides another qualified value."""
    if result.value is None:
        return False
    for term in result.inputs:
        target, quantity = term.get("target"), term.get("quantity")
        if not isinstance(target, str) or not isinstance(quantity, str):
            continue
        key = target, quantity
        selected = {(item.value, item.series) for item in values.get(key, ())}
        if selected and any(
            (item.value, item.series) not in selected for item in alternatives.get(key, ())
        ):
            return True
    return False


def _unresolved_nuclides(transformation: dict) -> bool:
    if transformation.get("unresolved_nuclides") is True:
        return True
    if transformation.get("kind") == "alternatives":
        alternatives = transformation.get("alternatives", [])
        return bool(alternatives) and all(_unresolved_nuclides(item) for item in alternatives)
    return False


def _isotope_requirements(
    reaction: ReactionCandidate, conservation: Assessment
) -> tuple[Requirement, ...]:
    if requirements := isotope_inventory_requirements(conservation):
        return requirements
    if _unresolved_nuclides(reaction.transformation):
        return (
            Requirement(
                "external_models",
                reaction.id,
                "nuclide_resolved_transformation",
                "this inventory projection does not retain the explicit isotope labels; "
                "use a mapped nuclide-preserving transformation before applying state energies",
            ),
        )
    return ()


def _endpoint_proposals(
    direct: list[EnergyDifference],
    derived: list[EnergyDifference],
    policy: QuantitySelection | None,
) -> tuple[list[EnergyDifference], bool, bool]:
    """Choose endpoint offers, recording source restrictions and applicable cycle checks."""
    if policy is None or not policy.judge_by:
        offers, constrained = _selected_direct_differences(direct, policy)
        return (offers if constrained else [*offers, *derived]), constrained, not constrained
    calculated = [
        item
        for item in direct
        if item.operation in EXACT_STATE_RELATION_OPERATIONS
        and item.inputs
        and item.inputs[0].get("provider") == "psi4_calculation"
        and (
            policy.calculation_records is None
            or item.inputs[0].get("record_ref") in policy.calculation_records
        )
    ]
    reference = [
        item
        for item in (*direct, *derived)
        if item.inputs
        and all(
            term.get("provider") != "psi4_calculation"
            and policy.accepts_reference_source(term.get("provider"), term.get("collection"))
            for term in item.original_inputs
        )
        and not any(term.get("provider") == "psi4_calculation" for term in item.inputs)
    ]
    constrained = False
    if policy.reference_selection:
        selected, constrained = _selected_direct_differences(reference, policy.reference_selection)
        if constrained:
            reference = selected
    if policy.judge_by == "reference":
        return reference, True, policy.reference_providers is None and not constrained
    if policy.judge_by == "calculation":
        return calculated, True, False
    return reference or calculated, True, False


def _selected_direct_differences(
    differences: list[EnergyDifference], policy: QuantitySelection | None
) -> tuple[list[EnergyDifference], bool]:
    # Exact endpoint cancellation has no source to select.
    if policy is None or any(
        item.operation == "identical_state_cancellation" for item in differences
    ):
        return differences, False
    direct = [item for item in differences if item.operation in EXACT_STATE_RELATION_OPERATIONS]

    def axes(item: EnergyDifference) -> tuple[str, str | None, str | None]:
        source = item.inputs[0]
        return source.get("method", "unknown"), source.get("provider"), source.get("collection")

    if policy.record is not None:
        selected = [
            item
            for item in direct
            if policy.record in {item.inputs[0]["record_id"], item.inputs[0]["record_ref"]}
        ]
        if any(not policy.allows(*axes(item)) for item in selected):
            raise ValueError(
                f"data_selection state_energy_difference_eV: record {policy.record!r} "
                "contradicts only restrictions"
            )
        return selected, True

    allowed = [item for item in direct if policy.allows(*axes(item))]
    if policy.mode == "only":
        return allowed, True
    if not allowed:
        return differences, False
    rank = min(policy.rank(*axes(item)) for item in allowed)
    # An empty preference or a fallback on every requested axis supplies no
    # reason to discard independently derived differences.
    if rank == policy.rank("", None, None):
        return differences, False
    selected = [item for item in allowed if policy.rank(*axes(item)) == rank]
    return selected, True


def _selected_relation_reviews(
    requirements: tuple[Requirement, ...],
    policy: QuantitySelection | None,
    relations: EnergyRelations,
) -> tuple[Requirement, ...]:
    if policy is None:
        return ()
    selected = []
    rules = (policy.source_policy or policy) if policy.judge_by == "reference" else policy
    for item in requirements:
        if item.responsibility != "source_review":
            continue
        source = relations.review_sources.get(item.target)
        if source is None:
            if item.target == rules.record:
                selected.append(item)
            continue
        record_id, axes = source
        if policy.judge_by == "reference" and not policy.accepts_reference_source(*axes[1:]):
            continue
        if rules.record is not None and rules.record not in {item.target, record_id}:
            continue
        if not rules.allows(*axes):
            if rules.record is not None:
                raise ValueError(
                    f"data_selection state_energy_difference_eV: record {rules.record!r} "
                    "contradicts only restrictions"
                )
            continue
        selected.append(item)
    return tuple(selected)


def _state_difference_calculation(
    target: str,
    participants: tuple[str, ...],
    candidates: CandidateSet,
    proposals: list[EnergyDifference],
    identities: dict[str, tuple[Requirement, ...]],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    cycle_requirements: list[Requirement],
    *,
    quantity: str = "delta_e_eV",
    conflicts: tuple[Requirement, ...] = (),
    definition: str | None = None,
) -> QuantityCalculation:
    if conflicts:
        return QuantityCalculation(
            "unavailable",
            None,
            "eV",
            calculation_reason(conflicts),
            conflicts,
            operation=COMPLETE_RELATION_CONFLICT,
        )
    if not proposals:
        requirements = _state_difference_requirements(
            target, participants, candidates, identities, values, cycle_requirements, quantity
        )
        return QuantityCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    first = proposals[0].value
    if not all(
        (item.value > 0) == (first > 0)
        and (item.value < 0) == (first < 0)
        and isclose(item.value, first, rel_tol=1e-9, abs_tol=1e-10)
        for item in proposals
    ):
        source_target, source_quantity, related = _endpoint_selection_target(
            proposals, target, quantity
        )
        conflict = (
            Requirement(
                "source_selection",
                source_target,
                source_quantity,
                "complete applicable endpoint estimates differ; a point value requires "
                "selection among the retained source records",
                related_state=related,
                data_request=DataRequest(
                    source_target,
                    "state_energy_difference_eV"
                    if source_quantity == "delta_e_eV"
                    else source_quantity,
                    related,
                    definition=definition if source_quantity == "delta_e_eV" else None,
                ),
            ),
        )
        return QuantityCalculation(
            "unavailable",
            None,
            "eV",
            "conflicting compatible alternatives: " + ", ".join(f"{x.value:g}" for x in proposals),
            conflict,
            inputs=tuple(term for item in proposals for term in item.inputs),
            operation="alternative_comparison",
            dependencies=tuple(
                {
                    item.key: item for proposal in proposals for item in proposal.dependencies
                }.values()
            ),
        )
    selected = proposals[0]
    return QuantityCalculation(
        "computed",
        selected.value,
        "eV",
        "nominal 0 K products-minus-reactants reference energy for the represented states; "
        "unassigned term contributions are not a complete internal-state difference. "
        "This is not a barrier, resonance position, appearance energy or occurrence proof",
        conditions=selected.conditions,
        inputs=selected.inputs,
        operation=selected.operation,
        dependencies=selected.dependencies,
    )


def _endpoint_selection_target(
    estimates: Sequence[EnergyDifference], target: str, quantity: str
) -> tuple[str, str, str | None]:
    """Point the comparison at the state property when it is the sole source of variation."""
    if all(len(estimate.inputs) == 1 for estimate in estimates):
        inputs = {
            (
                estimate.inputs[0].get("target"),
                estimate.inputs[0].get("quantity"),
                estimate.inputs[0].get("related_state"),
            )
            for estimate in estimates
        }
        if len(inputs) == 1:
            ((source, kind, related),) = inputs
            if isinstance(source, str) and isinstance(kind, str) and kind != "delta_e_eV":
                return source, kind, related
    return target, quantity, None


def _explain_property_issues(
    requirements: list[Requirement], issues: dict[tuple[str, str], tuple[Requirement, ...]]
) -> list[Requirement]:
    explained: list[Requirement] = []
    for item in requirements:
        known = (
            issues.get((item.target, item.quantity))
            if item.responsibility == "source_information"
            else None
        )
        for requirement in known or (item,):
            if (
                item.related_state is not None
                and requirement.related_state is None
                and requirement.target == item.target
                and requirement.quantity.partition(".")[0] == item.quantity
            ):
                requirement = replace(
                    requirement,
                    related_state=item.related_state,
                    data_request=replace(requirement.data_request, related_state=item.related_state)
                    if requirement.data_request is not None
                    else None,
                )
            explained.append(requirement)
    return list(dict.fromkeys(explained))


def _state_difference_requirements(
    target: str,
    participants: tuple[str, ...],
    candidates: CandidateSet,
    identities: dict[str, tuple[Requirement, ...]],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    cycle_requirements: list[Requirement],
    quantity: str,
) -> tuple[Requirement, ...]:
    requirements: list[Requirement] = []
    for state in participants:
        if state in identities:
            requirements.extend(identities[state])
        elif _unresolved_energy_state(state, candidates):
            requirements.append(
                Requirement(
                    "identity",
                    state,
                    "state_energy_identity",
                    "resolve the actual internal state before using a collective or inventory "
                    "reference quantity as one collision's endpoint energy",
                )
            )
    if requirements:
        return tuple(requirements)

    direct = "a qualified 0 K products-minus-reactants relation for the specified endpoints"
    formations = "0 K formation energies for the net endpoints on one common reference basis"
    if cycle_requirements:
        selection = [
            item for item in cycle_requirements if item.responsibility == "source_selection"
        ]
        reference_reviews = [
            item
            for item in cycle_requirements
            if item.quantity == "enthalpy_formation_eV.formation_reference"
        ]
        return tuple(
            replace(item, reason=f"{item.reason}. Alternatively use {direct} or {formations}")
            for item in selection or reference_reviews or cycle_requirements
        )

    have_formations = participants and all(
        any(
            item.reference and item.reference.temperature_K == 0
            for item in values.get((state, "enthalpy_formation_eV"), ())
        )
        for state in participants
    )
    if have_formations:
        return (
            Requirement(
                "source_information",
                target,
                "enthalpy_formation_eV",
                "the offered formation energies lack a common 0 K reference basis. "
                f"Reconcile those references or obtain {direct}",
            ),
        )
    return (
        Requirement(
            "source_information",
            target,
            quantity,
            f"obtain {direct} or {formations}",
            data_request=DataRequest(
                target, "state_energy_difference_eV" if quantity == "delta_e_eV" else quantity
            )
            if target in candidates.reactions
            else None,
        ),
        *(
            Requirement(
                "source_information",
                state,
                "enthalpy_formation_eV",
                "an alternative endpoint route needs a 0 K standard-elements formation value",
                data_request=DataRequest(
                    state,
                    "enthalpy_formation_eV",
                    reference={"temperature_K": 0, "basis": "standard_elements"},
                ),
            )
            for state in participants
            if state != ELECTRON
        ),
    )


def _intrinsic_energy(
    reaction: ReactionCandidate,
    endpoint: _EndpointEstimate,
    group: _GroupEndpoints | None,
    balance: _ExitBalance,
    model_issue: Requirement | None,
) -> Assessment:
    """Test existence of a nonnegative COM energy for the exit model at these endpoints."""
    scope = "Nonempty kinematic domain of a nonnegative COM energy for the specified exit."
    claim = Assessment(VERDICT_UNKNOWN, (), "", "intrinsic_energy_balance", scope)
    requirements = (model_issue,) if model_issue else endpoint.unlinked
    if requirements:
        return replace(claim, message=calculation_reason(requirements), requirements=requirements)
    if group and group.calculations:
        lower = group.calculations[GROUP_ENERGY_LOWER].value
        upper = group.calculations[GROUP_ENERGY_UPPER].value
    else:
        intervals = [
            item.declared_range or (item.value, item.value)
            for item in (*endpoint.available(), *endpoint.declared_intervals)
        ]
        lower = min((low for low, _ in intervals), default=None)
        upper = max((high for _, high in intervals), default=None)
    if lower is None or upper is None:
        missing = group.requirements if group else endpoint.point.requirements
        return replace(
            claim,
            message=calculation_reason(missing) or endpoint.point.reason,
            requirements=missing,
        )
    operator = {"positive": ">", "nonnegative": ">=", "zero": "="}[balance]
    constraint = EnergyConstraint(operator, lower, upper)
    if balance == "zero" and lower < 0 <= upper:
        reason = "some endpoint energies have no allowed isolated one-product entrance"
        request = DataRequest(
            reaction.id, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        )
        responsibility = (
            "identity"
            if group is not None
            else "source_review"
            if endpoint.declared_intervals
            else "source_selection"
        )
        return replace(
            claim,
            message=reason,
            energy_constraint=constraint,
            requirements=(
                Requirement(
                    responsibility, reaction.id, request.quantity, reason, data_request=request
                ),
            ),
        )
    return replace(
        claim,
        verdict=VERDICT_FAIL if balance == "zero" and upper < 0 else VERDICT_PASS,
        energy_constraint=constraint,
        message=f"E_COM >= 0 and E_COM {operator} delta; endpoint range "
        f"[{lower:g}, {upper:g}] eV. {_EXIT_BALANCE_REASON[balance]}.",
    )


def _collision_budget(
    reaction: ReactionCandidate,
    difference: QuantityCalculation,
    collision: CollisionCondition,
    balance: _ExitBalance,
    model_issue: Requirement | None,
    *,
    group: _GroupEndpoints | None = None,
    competing: tuple[EnergyDifference, ...] = (),
    unlinked: tuple[Requirement, ...] = (),
) -> tuple[Assessment, QuantityCalculation]:
    if model_issue is not None:
        return _unresolved_budget(model_issue)
    relative, requirements = collision.relative_eV, collision.requirements
    if group is not None and group.calculations and balance != "zero":
        return _group_collision_budget(group, reaction, relative, requirements, balance)
    if _comparison_needed(difference, competing, relative, balance):
        return _competing_collision_budget(
            reaction, competing, relative, requirements, balance, unlinked=unlinked
        )
    if difference.value is None:
        return _unresolved_budget(*difference.requirements, reason=difference.reason)
    if balance == "zero" and difference.value < 0 and (relative is None or requirements):
        return _budget_result(
            VERDICT_FAIL,
            "an isolated fixed single product cannot receive positive residual COM energy",
        ), QuantityCalculation(
            "unavailable", None, "eV", "the isolated single-product exit has no energy sink"
        )
    if relative is None and not requirements:
        requirements = (
            Requirement(
                "user_inputs",
                reaction.id,
                "collision_energy_eV",
                "supply collision_energy_eV and its frame to calculate the energy margin",
            ),
        )
        if _satisfied_at_any_incoming_energy(difference.value, balance):
            return _budget_result(
                VERDICT_PASS,
                "even zero incoming relative energy satisfies the necessary condition; "
                + _EXIT_BALANCE_REASON[balance],
            ), QuantityCalculation(
                "needs_input", None, "eV", "incoming relative energy is unspecified", requirements
            )
    if relative is None or requirements:
        return _unresolved_budget(*requirements)
    # An upstream sum or unit conversion can leave equal nominal energies in
    # adjacent float slots. A single representable step is numerical equality.
    residual = _collision_residual(relative, difference.value)
    valid = _satisfies_collision_balance(difference.value, residual, balance)
    margin = QuantityCalculation(
        "computed",
        residual,
        "eV",
        "nominal COM input minus the qualified total internal-state difference. "
        "Equal or adjacent floating-point energies give zero residual. "
        "No probability, barrier, uncertainty or energy partition is calculated",
        operation="relative_energy_minus_state_difference",
    )
    return _budget_result(
        VERDICT_PASS if valid else VERDICT_FAIL,
        f"nominal residual COM energy {residual:g} eV; {_EXIT_BALANCE_REASON[balance]}",
    ), margin


def _collision_residual(relative: float, endpoint: float) -> float:
    return 0.0 if nextafter(endpoint, relative) == relative else relative - endpoint


def _single_product(reaction: ReactionCandidate) -> bool:
    return len(reaction.products) == 1 and reaction.products[0].n == 1


def _exit_balance(reaction: ReactionCandidate) -> _ExitBalance:
    if _single_product(reaction):
        if reaction.stabilization == "radiative":
            return "positive"
        if reaction.stabilization == "isolated":
            return "zero"
    return "nonnegative"


def _satisfies_collision_balance(endpoint: float, residual: float, balance: _ExitBalance) -> bool:
    if balance == "positive":
        return residual > 0
    if balance == "zero":
        return endpoint >= 0 and residual == 0
    return residual >= 0


def _satisfied_at_any_incoming_energy(endpoint: float, balance: _ExitBalance) -> bool:
    return balance != "zero" and _satisfies_collision_balance(
        endpoint, _collision_residual(0.0, endpoint), balance
    )


def _collision_evidence(
    target: str,
    collision: CollisionCondition,
    endpoint: _EndpointEstimate | None,
    balance: _ExitBalance,
    energy: Assessment,
) -> tuple[dict[str, QuantityCalculation], Assessment | None]:
    relative = collision.relative_eV
    if (
        endpoint is None
        or not (endpoint.competing or endpoint.declared_intervals)
        or relative is None
        or collision.requirements
    ):
        return {}, None
    bounds, intervals = _declared_collision_margins(collision, endpoint, relative, balance)
    return bounds, _collision_comparison(target, endpoint, relative, balance, intervals, energy)


def _declared_collision_margins(
    collision: CollisionCondition,
    endpoint: _EndpointEstimate,
    relative: float,
    balance: _ExitBalance,
) -> tuple[dict[str, QuantityCalculation], set[str]]:
    """Compare single-record declared intervals separately from nominal estimates."""
    intervals = []
    outcomes = set()
    for estimate in endpoint.declared_intervals:
        lower, upper = cast(tuple[float, float], estimate.declared_range)
        minimum, maximum = (
            _collision_residual(relative, upper),
            _collision_residual(relative, lower),
        )
        if not (isfinite(minimum) and isfinite(maximum)):
            continue
        intervals.append((minimum, maximum, estimate))
        outcomes.add(_declared_margin_outcome(minimum, maximum, lower, balance))
    if not intervals:
        return {}, outcomes
    reason = _declared_margin_reason(outcomes)
    conditions = {"relative_collision_energy_eV": relative}
    results = {}
    limits = (
        ("lower", [(minimum, estimate) for minimum, _, estimate in intervals], min),
        ("upper", [(maximum, estimate) for _, maximum, estimate in intervals], max),
    )
    for name, offers, choose in limits:
        selected = choose(offers, key=lambda offer: offer[0])
        operation = f"relative_energy_minus_declared_endpoint_{name}_margin"
        results[f"collision_energy_margin_declared_{name}_eV"] = QuantityCalculation(
            "computed",
            selected[0],
            "eV",
            f"{reason}; covers declared single-record intervals only",
            inputs=(*selected[1].inputs, *collision.inputs),
            conditions=conditions,
            operation=operation,
            alternatives=tuple(
                {
                    "value": offer[0],
                    "unit": "eV",
                    "operation": operation,
                    "inputs": offer[1].inputs,
                    "conditions": conditions,
                }
                for offer in offers
                if offer is not selected
            ),
        )
    return results, outcomes


def _collision_comparison(
    target: str,
    endpoint: _EndpointEstimate,
    relative: float,
    balance: _ExitBalance,
    intervals: set[str],
    energy: Assessment,
) -> Assessment | None:
    """State the outcome across actually compared evidence at the specified COM energy."""
    estimates = endpoint.available()
    if not estimates or not (endpoint.competing or intervals):
        return None
    if any(not isfinite(_collision_residual(relative, estimate.value)) for estimate in estimates):
        return None
    nominal = _point_outcomes(estimates, relative, balance)
    outcomes = intervals | {VERDICT_PASS if outcome else VERDICT_FAIL for outcome in nominal}
    verdict = next(iter(outcomes)) if len(outcomes) == 1 else VERDICT_UNKNOWN
    messages = []
    if endpoint.competing:
        if len(estimates) == 1:
            messages.append("one complete point estimate could be compared")
        else:
            messages.append(
                "applicable point estimates give different energy outcomes"
                if len(nominal) > 1
                else "compared point estimates give the same energy outcome"
            )
    if intervals:
        messages.append(_declared_margin_reason(intervals))
    if endpoint.unlinked:
        messages.append("unlinked alternatives remain outside this comparison")
    requirements: tuple[Requirement, ...] = ()
    if verdict == VERDICT_UNKNOWN:
        requirements = (
            energy.requirements
            if len(nominal) > 1
            else (
                Requirement(
                    "source_review",
                    target,
                    "collision_comparison",
                    "review which applicable endpoint evidence constrains this COM boundary "
                    "and whether a better constrained estimate is available",
                ),
            )
        )
    return Assessment(
        verdict,
        ("nominal COM energy balance", "comparison of applicable endpoint evidence"),
        "; ".join(messages),
        proposition="collision_energy_condition_across_compared_evidence",
        scope="Applicable complete point estimates and single-record ranges at the specified "
        "COM energy. A comparison of point estimates supplies no uncertainty interval.",
        requirements=requirements,
    )


def _declared_margin_outcome(
    minimum: float, maximum: float, lower: float, balance: _ExitBalance
) -> str:
    if balance == "zero":
        enough = minimum <= 0 <= maximum
        excessive = minimum != 0 or maximum != 0 or lower < 0
    else:
        enough = _satisfies_collision_balance(lower, maximum, balance)
        excessive = not _satisfies_collision_balance(lower, minimum, balance)
    if enough and excessive:
        return VERDICT_UNKNOWN
    return VERDICT_PASS if enough else VERDICT_FAIL


def _declared_margin_reason(outcomes: set[str]) -> str:
    if VERDICT_UNKNOWN in outcomes:
        return "a source's declared interval permits opposite energy outcomes"
    if outcomes == {VERDICT_PASS}:
        return "all applicable declared intervals satisfy the energy condition"
    if outcomes == {VERDICT_FAIL}:
        return "no applicable declared interval satisfies the energy condition"
    return "applicable declared intervals give different energy outcomes"


def _comparison_needed(
    difference: QuantityCalculation,
    estimates: tuple[EnergyDifference, ...],
    relative: float | None,
    balance: _ExitBalance,
) -> bool:
    if not estimates:
        return False
    if difference.value is None:
        return True
    # Estimates equivalent for selecting a scalar can still straddle a physical boundary.
    if relative is None:
        outcomes = {
            estimate.value < 0
            if balance == "zero"
            else _satisfied_at_any_incoming_energy(estimate.value, balance)
            for estimate in estimates
        }
        return len(outcomes) > 1
    return len(_point_outcomes(estimates, relative, balance)) > 1


def _point_outcomes(
    estimates: tuple[EnergyDifference, ...], relative: float, balance: _ExitBalance
) -> set[bool]:
    return {
        _satisfies_collision_balance(
            estimate.value, _collision_residual(relative, estimate.value), balance
        )
        for estimate in estimates
    }


def _competing_collision_budget(
    reaction: ReactionCandidate,
    estimates: tuple[EnergyDifference, ...],
    relative: float | None,
    requirements: tuple[Requirement, ...],
    balance: _ExitBalance,
    *,
    unlinked: tuple[Requirement, ...] = (),
) -> tuple[Assessment, QuantityCalculation]:
    """Compare each complete eligible estimate without choosing a nominal value."""
    if requirements:
        return _unresolved_budget(*requirements, *unlinked)
    if relative is None:
        if unlinked:
            return _unresolved_budget(*unlinked)
        if balance == "zero" and all(estimate.value < 0 for estimate in estimates):
            return _budget_result(
                VERDICT_FAIL,
                "all complete applicable endpoint estimates leave excess energy "
                "for an isolated fixed single product at any nonnegative collision energy",
            ), QuantityCalculation(
                "unavailable",
                None,
                "eV",
                "the isolated single-product exit has no energy sink",
            )
        required = Requirement(
            "user_inputs",
            reaction.id,
            "collision_energy_eV",
            "supply collision_energy_eV and its frame to compare the complete endpoint estimates",
        )
        if all(_satisfied_at_any_incoming_energy(item.value, balance) for item in estimates):
            return _budget_result(
                VERDICT_PASS,
                "all complete applicable endpoint estimates satisfy the necessary condition "
                "even at zero incoming relative energy; " + _EXIT_BALANCE_REASON[balance],
            ), QuantityCalculation(
                "needs_input",
                None,
                "eV",
                "incoming relative energy is unspecified",
                (required,),
            )
        return _unresolved_budget(required)

    residuals = [_collision_residual(relative, estimate.value) for estimate in estimates]
    if not all(map(isfinite, residuals)):
        return _unresolved_budget(
            Requirement(
                "external_models", reaction.id, "delta_e_eV", "resolve the finite energy margin"
            )
        )
    range_message = f"tested COM margins [{min(residuals):g}, {max(residuals):g}] eV"
    allowed = _point_outcomes(estimates, relative, balance)
    blocking: tuple[Requirement, ...] = ()
    if unlinked:
        verdict = VERDICT_UNKNOWN
        message = f"some qualified endpoint terms still need source correspondence, {range_message}"
        blocking = unlinked
    elif len(allowed) == 2:
        verdict = VERDICT_UNKNOWN
        message = f"complete applicable endpoint estimates give different outcomes, {range_message}"
        target, quantity, related = _endpoint_selection_target(estimates, reaction.id, "delta_e_eV")
        blocking = (
            Requirement(
                "source_selection",
                target,
                quantity,
                "resolve the opposite collision outcomes using applicable endpoint evidence "
                "or a quantum-chemical calculation checked at the decision boundary",
                related_state=related,
                data_request=DataRequest(
                    target,
                    "state_energy_difference_eV" if quantity == "delta_e_eV" else quantity,
                    related,
                ),
            ),
        )
    else:
        verdict = VERDICT_PASS if True in allowed else VERDICT_FAIL
        count = "all" if verdict == VERDICT_PASS else "none"
        message = (
            f"{count} of the complete applicable endpoint estimates satisfy the energy condition, "
            f"{range_message}; {_EXIT_BALANCE_REASON[balance]}"
        )
    return _budget_result(verdict, message, blocking), QuantityCalculation(
        "unavailable",
        None,
        "eV",
        message,
        blocking,
        operation="competing_endpoint_collision_budget",
        alternatives=tuple(
            {
                "value": residual,
                "unit": "eV",
                "operation": "relative_energy_minus_endpoint_estimate",
                "inputs": estimate.inputs,
                "conditions": {"relative_collision_energy_eV": relative},
            }
            for estimate, residual in zip(estimates, residuals, strict=True)
        ),
    )


def _group_collision_budget(
    group: _GroupEndpoints,
    reaction: ReactionCandidate,
    relative: float | None,
    requirements: tuple[Requirement, ...],
    balance: _ExitBalance,
) -> tuple[Assessment, QuantityCalculation]:
    lower = cast(float, group.calculations[GROUP_ENERGY_LOWER].value)
    upper = cast(float, group.calculations[GROUP_ENERGY_UPPER].value)
    if requirements:
        return _unresolved_budget(*requirements)
    if relative is None and not _satisfied_at_any_incoming_energy(upper, balance):
        return _unresolved_budget(
            Requirement(
                "user_inputs",
                reaction.id,
                "collision_energy_eV",
                "supply the relative collision energy to compare the complete group endpoint range",
            )
        )
    energy = relative if relative is not None else 0.0
    if _satisfies_collision_balance(upper, _collision_residual(energy, upper), balance):
        verdict = VERDICT_PASS
        message = "every declared member satisfies the necessary energy condition"
    elif not _satisfies_collision_balance(lower, _collision_residual(energy, lower), balance):
        verdict = VERDICT_FAIL
        message = "no declared member satisfies the necessary energy condition"
    else:
        if any(
            _satisfies_collision_balance(min_e, _collision_residual(energy, min_e), balance)
            and not _satisfies_collision_balance(max_e, _collision_residual(energy, max_e), balance)
            for min_e, max_e in group.member_ranges.values()
        ):
            return _unresolved_budget(
                Requirement(
                    "source_selection",
                    group.group,
                    "state_energy_group_component",
                    "applicable estimates for one group member give opposite collision outcomes",
                )
            )
        return _unresolved_budget(
            Requirement(
                "identity",
                group.group,
                "state_energy_group_component",
                "the collision energy separates group members; "
                "identify the actual participating state",
            )
        )
    message = (
        f"{message} for the endpoint range [{lower:g}, {upper:g}] eV; "
        f"{_EXIT_BALANCE_REASON[balance]}"
    )
    return _budget_result(verdict, message), QuantityCalculation(
        "unavailable",
        None,
        "eV",
        "There is no single collision margin for a state group.",
        operation="complete_group_collision_budget",
    )


def _collision_model_requirement(reaction: ReactionCandidate, capture: bool) -> Requirement | None:
    if reaction.third_body is not None:
        return Requirement(
            "external_models",
            reaction.id,
            "third_body_collision_energy",
            "the third body's incoming energy and exchange are not specified by a "
            "binary relative collision energy",
        )
    if fsum(term.n for term in reaction.reactants) != 2 or any(
        term.n != int(term.n) for term in (*reaction.reactants, *reaction.products)
    ):
        return Requirement(
            "external_models",
            reaction.id,
            "binary_collision_event",
            "a single relative collision energy applies to an explicit two-particle "
            "integer event, not a scaled or generic net stoichiometric equation",
        )
    stabilization = reaction.stabilization
    if stabilization == "radiative" and _single_product(reaction):
        # A photon plus the product recoil can carry any positive residual COM energy.
        # Transition probabilities and selection rules are independent of this bound.
        # https://academic.oup.com/mnras/article/477/1/548/4973622
        return None
    if stabilization not in {None, "unspecified", "isolated"}:
        return Requirement(
            "external_models",
            reaction.id,
            "collision_stabilization_model",
            f"the declared {stabilization} stabilization requires an energy exchange model "
            "beyond the isolated two-body balance",
        )
    if capture and stabilization != "isolated":
        return Requirement(
            "source_information",
            reaction.id,
            "capture_energy_exchange",
            "identify the product internal state and the energy exchange of this capture",
        )
    return None


def _unresolved_budget(
    *requirements: Requirement, reason: str | None = None
) -> tuple[Assessment, QuantityCalculation]:
    message = reason or calculation_reason(requirements)
    status = (
        "needs_input"
        if requirements and all(item.responsibility == "user_inputs" for item in requirements)
        else "unavailable"
    )
    return _budget_result(VERDICT_UNKNOWN, message, requirements), QuantityCalculation(
        status, None, "eV", message, requirements
    )


def _bound_endpoint_applicability(
    result: Assessment,
    reaction: ReactionCandidate,
    coefficients: dict[str, float],
    candidates: CandidateSet,
    state_assessments: dict[str, dict[str, Assessment]],
) -> Assessment:
    if result.verdict != VERDICT_PASS:
        return result
    capture = _single_product(reaction) and reaction.third_body is None
    requirements, dependencies = _bound_endpoint_assumptions(
        coefficients, candidates, state_assessments, capture
    )
    if not requirements:
        return result
    return replace(
        result,
        verdict=VERDICT_UNKNOWN,
        message=calculation_reason(requirements),
        requirements=requirements,
        dependencies=dependencies,
        energy_constraint=None,
    )


def _bound_endpoint_assumptions(
    coefficients: dict[str, float],
    candidates: CandidateSet,
    state_assessments: dict[str, dict[str, Assessment]],
    capture: bool,
) -> tuple[tuple[Requirement, ...], tuple[tuple[str, str], ...]]:
    """Limit the fixed-bound endpoint model without asserting state existence.

    An independent formation or reaction energy is still a usable formal
    difference when a ground endpoint is electron-unbound. It cannot turn that
    endpoint into a bound asymptotic particle. Missing binding is required only
    for a fixed single-product anion capture, not for every collision involving
    an unobserved state or a canceled spectator. Transient/resonant states are
    not reinterpreted here as unbound ground states.

    NIST's ion-thermochemistry definition places a bound ground negative ion
    below its neutral-plus-zero-energy-electron limit:
    https://webbook.nist.gov/chemistry/ion/ .
    """
    requirements = []
    dependencies = []
    for state_id, coefficient in coefficients.items():
        state = candidates.states[state_id]
        claims = state_assessments.get(state_id, {})
        if state.charge != -1:
            continue
        binding_key = "electron_binding"
        binding = claims.get(binding_key)
        if binding is None:
            continue
        fixed_capture_product = capture and coefficient > 0
        if binding is not None and binding.verdict == VERDICT_FAIL:
            requirements.append(
                Requirement(
                    "external_models",
                    state_id,
                    "bound_ground_anion_endpoint",
                    "reviewed electron-binding evidence excludes a bound ground anion; "
                    "retain the formal energy difference but identify the actual "
                    "resonance/continuum endpoint before applying this collision model",
                )
            )
            dependencies.append((state_id, binding_key))
        elif fixed_capture_product and (binding is None or binding.verdict != VERDICT_PASS):
            requirements.extend(
                binding.requirements
                if binding is not None and binding.requirements
                else (
                    Requirement(
                        "source_information",
                        state_id,
                        "ground_anion_electron_binding",
                        "establish electron binding of the fixed ground-anion capture product; "
                        "a formal energy value or an existence assertion alone does not decide it",
                    ),
                )
            )
            if binding is not None:
                dependencies.append((state_id, binding_key))
    return tuple(dict.fromkeys(requirements)), tuple(sorted(set(dependencies)))


def _budget_result(
    verdict: str, message: str, requirements: tuple[Requirement, ...] = ()
) -> Assessment:
    return Assessment(
        verdict,
        ("nominal COM energy balance",),
        message,
        proposition="collision_energy_necessary_condition",
        scope="Nominal total internal-state energy conservation for these states and collision "
        "conditions only; not a guaranteed uncertainty bound or reaction occurrence.",
        requirements=requirements,
    )


def _collision_condition(
    reaction: ReactionCandidate, conditions: Conditions
) -> tuple[CollisionPair | Conditions, str] | Requirement:
    """Identify the point binding or explain why this channel has no such coordinate."""
    if conditions.collision_pairs:
        key = binary_collision_partners(reaction.reactants)
        if key is not None and (binding := conditions.collision_pair_index.get(key)) is not None:
            index, pair = binding
            return pair, f"conditions.collision_pairs[{index}]"
    elif _matches_global_collision_roles(reaction, conditions):
        if conditions.distribution_model is None:
            return conditions, "conditions"
        return Requirement(
            "external_models",
            reaction.id,
            "population_energy_distribution",
            f"{conditions.distribution_model} describes a distribution of relative energies; "
            "a single incident-energy point does not apply to these populations",
        )
    return Requirement(
        "user_inputs",
        reaction.id,
        "conditions.collision_pairs",
        "no specified projectile/target pair applies to this channel",
    )


MassInputs = tuple[
    dict[tuple[str, str], tuple[EnergyInput, ...]],
    dict[tuple[str, str], tuple[Requirement, ...]],
]


def resolve_collision(
    reaction: ReactionCandidate,
    conditions: Conditions,
    *,
    mass_inputs: Callable[[], MassInputs] | None = None,
) -> CollisionCondition:
    """Resolve a supplied condition once for every use of this entrance energy."""
    selected = _collision_condition(reaction, conditions)
    if isinstance(selected, Requirement):
        return CollisionCondition(point_exclusion=selected)
    partners = binary_collision_partners(reaction.reactants)
    if partners is None:
        return CollisionCondition()
    binding, input_prefix = selected
    projectile, target = binding.projectile_state, binding.target_state
    source, energy, frame = _collision_energy_input(reaction, binding)
    energy_input: dict = {
        "projectile_state": projectile,
        "target_state": target,
        "target_at_rest": binding.target_at_rest,
    }
    if energy is None:
        if projectile is None and target is None:
            return CollisionCondition()
        energy_input["input"] = input_prefix
        return CollisionCondition(inputs=(energy_input,))
    energy_input.update(
        input=f"{input_prefix}.{source}",
        energy_eV=energy,
        frame=frame,
        requested_projectile_state=projectile,
        requested_target_state=target,
    )
    if frame == "com":
        energy_input["coefficient"] = 1.0
        fractions, _, missing = _laboratory_mass_fractions(partners, mass_inputs)
        return CollisionCondition(
            energy, (energy_input,), fractions=fractions, mass_requirements=missing
        )
    if frame != "lab":
        return CollisionCondition(
            inputs=(energy_input,),
            requirements=(
                Requirement(
                    "user_inputs",
                    reaction.id,
                    "collision_energy_frame",
                    "declare com or lab for collision_energy_eV before comparing energies",
                ),
            ),
        )

    roles, requirements = _laboratory_roles(reaction, binding, source, input_prefix)
    if roles is None:
        return CollisionCondition(inputs=(energy_input,), requirements=requirements)
    projectile, target = roles
    energy_input.update(projectile_state=projectile, target_state=target)
    if projectile == target:
        energy_input.update(coefficient=0.5, operation="equal_represented_mass_cancellation")
        return CollisionCondition(
            energy / 2,
            (energy_input,),
            lab_eV=energy,
            lab_projectile=projectile,
            fractions={projectile: 0.5},
        )

    fractions, mass_sources, missing = _laboratory_mass_fractions(roles, mass_inputs)
    if missing:
        return CollisionCondition(
            inputs=(energy_input,),
            requirements=missing,
            lab_eV=energy,
            lab_projectile=projectile,
            mass_requirements=missing,
        )
    fraction = fractions[projectile]
    energy_input["coefficient"] = fraction
    return CollisionCondition(
        fraction * energy,
        (*mass_sources, energy_input),
        lab_eV=energy,
        lab_projectile=projectile,
        fractions=fractions,
    )


def _laboratory_mass_fractions(
    partners: tuple[str, str],
    mass_inputs: Callable[[], MassInputs] | None,
) -> tuple[dict[str, float], tuple[dict, ...], tuple[Requirement, ...]]:
    left, right = partners
    if left == right:
        return {left: 0.5}, (), ()
    values, property_issues = mass_inputs() if mass_inputs is not None else ({}, {})
    first, second = (_mass_input(state, values) for state in partners)
    if first is None or second is None:
        return (
            {},
            (),
            tuple(
                requirement
                for state, mass in zip(partners, (first, second), strict=True)
                if mass is None
                for requirement in _mass_requirements(state, values, property_issues)
            ),
        )
    total = first[0] + second[0]
    return (
        {left: second[0] / total, right: first[0] / total},
        (first[1], second[1]),
        (),
    )


def _collision_energy_input(
    reaction: ReactionCandidate, conditions: CollisionPair | Conditions
) -> tuple[str, float | None, str | None]:
    if conditions.collision_energy_eV is not None:
        return (
            "collision_energy_eV",
            conditions.collision_energy_eV,
            conditions.collision_energy_frame,
        )
    if isinstance(conditions, Conditions):
        if reaction.family == "electron" and conditions.electron_energy_eV is not None:
            return "electron_energy_eV", conditions.electron_energy_eV, "lab"
        if reaction.family == "ion" and conditions.ion_energy_eV is not None:
            return "ion_energy_eV", conditions.ion_energy_eV, "lab"
    return "collision_energy_eV", None, None


def _laboratory_roles(
    reaction: ReactionCandidate,
    conditions: CollisionPair | Conditions,
    source: str,
    input_prefix: str,
) -> tuple[tuple[str, str] | None, tuple[Requirement, ...]]:
    projectile, target = conditions.projectile_state, conditions.target_state
    if source == "electron_energy_eV":
        reactants = dict(side_key(reaction.reactants))
        if ELECTRON not in reactants:
            return (
                None,
                (
                    Requirement(
                        "user_inputs",
                        reaction.id,
                        "projectile_state",
                        "electron_energy_eV requires an incident electron; use collision_energy_eV "
                        "for a different projectile",
                    ),
                ),
            )
        projectile = ELECTRON
        if reactants[ELECTRON] == 1:
            other = tuple(state for state in reactants if state != ELECTRON)
            if target == ELECTRON:
                return (
                    None,
                    (
                        Requirement(
                            "user_inputs",
                            reaction.id,
                            "target_state",
                            "the single incoming electron cannot be both projectile and target",
                        ),
                    ),
                )
            if target is None and len(other) == 1:
                (target,) = other

    if projectile is None or target is None or conditions.target_at_rest is not True:
        needed = (
            ("projectile_state", projectile is None, "identify the actual projectile"),
            ("target_state", target is None, "identify the actual target"),
            (
                "target_at_rest",
                conditions.target_at_rest is not True,
                "confirm a stationary target, or specify the relative COM energy directly",
            ),
        )
        return (
            None,
            tuple(
                Requirement(
                    "user_inputs", reaction.id, quantity, f"for {input_prefix}.{source}, {reason}"
                )
                for quantity, missing, reason in needed
                if missing
            ),
        )
    return (projectile, target), ()


def _matches_global_collision_roles(reaction: ReactionCandidate, conditions: Conditions) -> bool:
    projectile, target = conditions.projectile_state, conditions.target_state
    roles = {state for state in (projectile, target) if state is not None}
    participants = {term.species for term in reaction.reactants}
    return roles.issubset(participants) and not (
        projectile is not None
        and projectile == target
        and sum(term.n for term in reaction.reactants if term.species == projectile) < 2
    )


def _mass_input(
    state_id: str, values: dict[tuple[str, str], tuple[EnergyInput, ...]]
) -> tuple[float, dict] | None:
    if state_id == ELECTRON:
        return ELECTRON_MASS_U, {"constant": "electron_mass_u_CODATA2022"}
    available = values.get((state_id, "mass_amu"), ())
    if available and all(isclose(x.value, available[0].value) for x in available):
        return available[0].value, available[0].term(1.0)
    return None


def _mass_requirements(
    state: str,
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    property_issues: dict[tuple[str, str], tuple[Requirement, ...]],
) -> tuple[Requirement, ...]:
    key = (state, "mass_amu")
    if issues := property_issues.get(key):
        return issues
    if key in values:
        return (
            Requirement(
                "source_selection",
                *key,
                "select a compatible nominal mass",
                data_request=DataRequest(*key),
            ),
        )
    return (
        Requirement(
            "source_information",
            *key,
            "obtain a reviewed nominal mass",
            data_request=DataRequest(*key),
        ),
    )


def proton_transfer_calculations(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    alternatives: dict[tuple[str, str], tuple[EnergyInput, ...]],
    *,
    conservation: Assessment,
) -> dict[str, QuantityCalculation]:
    """Evaluate finite-temperature PA/GB differences for gas conjugate pairs."""
    if (
        reaction.family not in {"ion", "neutral"}
        or reaction.surface is not None
        or conservation.verdict == VERDICT_FAIL
    ):
        return {}
    endpoints = _proton_transfer_endpoints(net_stoichiometry(reaction), candidates)
    if (
        not endpoints
        or candidates.nongas_participants(reaction)
        or _isotope_requirements(reaction, conservation)
    ):
        return {}
    results = {}
    for quantity, output in (
        ("proton_affinity_eV", "proton_transfer_delta_h_eV"),
        ("gas_basicity_eV", "proton_transfer_delta_g_eV"),
    ):
        offered, missing = _proton_affinity_differences(
            reaction.id, endpoints, alternatives, quantity
        )
        selected, selected_missing = _proton_affinity_differences(
            reaction.id, endpoints, values, quantity
        )
        result = _proton_affinity_calculation(
            reaction.id, quantity, selected, offered, selected_missing or missing
        )
        results[output] = replace(result, alternatives=_difference_alternatives(result, offered))
    return results


def _proton_affinity_calculation(
    target: str,
    quantity: str,
    selected: list[EnergyDifference],
    offered: list[EnergyDifference],
    missing: tuple[Requirement, ...],
) -> QuantityCalculation:
    first = selected[0] if selected else None
    if first is not None and all(
        item.conditions == first.conditions
        and isclose(item.value, first.value, rel_tol=1e-9, abs_tol=1e-10)
        for item in selected
    ):
        return QuantityCalculation(
            "computed",
            first.value,
            "eV",
            "same-temperature conjugate-pair affinity difference; this finite-T quantity "
            "is not used in a single-collision energy budget",
            conditions=first.conditions,
            inputs=first.inputs,
            operation=first.operation,
        )
    if first is not None or offered:
        reason = (
            "complete affinity differences disagree or describe distinct reference conditions; "
            "select the applicable conjugate-pair records"
            if first is not None
            else "the requested selection supplies no complete conjugate-pair difference; "
            "inspect the retained alternative records and conditions"
        )
        missing = (Requirement("source_selection", target, quantity, reason),)
    return QuantityCalculation("unavailable", None, "eV", calculation_reason(missing), missing)


def _proton_transfer_endpoints(
    net: dict[str, float],
    candidates: CandidateSet,
) -> list[tuple[str, str, str, str]]:
    incoming = tuple(state for state, n in net.items() if n == -1)
    outgoing = tuple(state for state, n in net.items() if n == 1)
    if ELECTRON in net or len(net) != 4 or len(incoming) != 2 or len(outgoing) != 2:
        return []
    # Ordered (donor base, donor adduct, acceptor base, acceptor adduct).
    return [
        (base, donor, acceptor, adduct)
        for donor, acceptor in (incoming, incoming[::-1])
        for base, adduct in (outgoing, outgoing[::-1])
        if proton_conjugate(candidates.states[base], candidates.states[donor]) is True
        and proton_conjugate(candidates.states[acceptor], candidates.states[adduct]) is True
    ]


def _proton_affinity_differences(
    target: str,
    endpoints: list[tuple[str, str, str, str]],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    quantity: str,
) -> tuple[list[EnergyDifference], tuple[Requirement, ...]]:
    results = []
    missing = []
    for base, donor, acceptor, adduct in endpoints:
        donors = [item for item in values.get((base, quantity), ()) if item.related_state == donor]
        acceptors = [
            item for item in values.get((acceptor, quantity), ()) if item.related_state == adduct
        ]
        if donors and acceptors:
            for a in donors:
                for b in acceptors:
                    difference = _proton_affinity_difference(target, quantity, a, b)
                    if isinstance(difference, EnergyDifference):
                        results.append(difference)
                    else:
                        missing.append(difference)
        else:
            for state, conjugate, available, counterpart in (
                (base, donor, donors, acceptors),
                (acceptor, adduct, acceptors, donors),
            ):
                if not available:
                    missing.append(
                        Requirement(
                            "source_information",
                            state,
                            quantity,
                            f"obtain a qualified {quantity} for the conjugate pair "
                            f"{state} / {conjugate}",
                            related_state=conjugate,
                            data_request=DataRequest(
                                state,
                                quantity,
                                related_state=conjugate,
                                reference=_missing_affinity_reference(counterpart, quantity),
                            ),
                        )
                    )
    return results, tuple(dict.fromkeys(missing))


def _missing_affinity_reference(inputs: list[EnergyInput], quantity: str) -> dict[str, float]:
    """Bind a missing input to a uniquely established counterpart reference."""
    points = {
        (
            item.reference.temperature_K,
            item.reference.standard_pressure_Pa if quantity == "gas_basicity_eV" else None,
        )
        for item in inputs
        if item.reference is not None
        and item.reference.temperature_K is not None
        and (quantity != "gas_basicity_eV" or item.reference.standard_pressure_Pa is not None)
    }
    if len(points) != 1:
        return {}
    temperature, pressure = next(iter(points))
    return {"temperature_K": temperature} | (
        {"standard_pressure_Pa": pressure} if pressure is not None else {}
    )


def _proton_affinity_difference(
    target: str, quantity: str, donor: EnergyInput, acceptor: EnergyInput
) -> EnergyDifference | Requirement:
    a, b = donor.reference, acceptor.reference
    if a is None or b is None or a.temperature_K is None or a.temperature_K != b.temperature_K:
        return Requirement(
            "source_information",
            target,
            f"{quantity}.reference_temperature_K",
            "obtain both conjugate-pair affinities at a common reference temperature",
        )
    conditions = {"proton_transfer_delta_h_reference_temperature_K": a.temperature_K}
    operation = "proton_affinity_difference"
    if quantity == "gas_basicity_eV":
        if a.standard_pressure_Pa is None or a.standard_pressure_Pa != b.standard_pressure_Pa:
            return Requirement(
                "source_information",
                target,
                "gas_basicity_eV.standard_pressure_Pa",
                "gas basicities require a common declared standard pressure or an explicit "
                "standard-state conversion; PA and zero-K differences are independent",
            )
        conditions = {
            "proton_transfer_delta_g_reference_temperature_K": a.temperature_K,
            "proton_transfer_delta_g_standard_pressure_Pa": a.standard_pressure_Pa,
        }
        operation = "gas_basicity_difference"
    value = donor.value - acceptor.value
    if not isfinite(value):
        return Requirement(
            "source_information", target, quantity, "verify affinity values and their units"
        )
    return EnergyDifference(value, operation, (donor.term(1.0), acceptor.term(-1.0)), conditions)
