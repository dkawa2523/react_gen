"""Lightweight reaction quantities from saved scientific records.

This module never acquires records or runs an external calculation engine.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field, replace
from functools import cached_property
from math import fsum, isclose
from typing import cast

from reactgen.balance import conservation
from reactgen.case import Conditions
from reactgen.chemistry import (
    electron_state,
)
from reactgen.data_requests import DataRequest
from reactgen.energy import (
    EnergyInput,
    EnergyRelation,
    EnergyRelations,
    ReviewSource,
    endpoint_order_issue,
    signature,
)
from reactgen.evidence import (
    EvidenceCatalog,
    ReactionEvidence,
    StateEvidence,
    bound_molecular_participants,
    reaction_record_candidate,
)
from reactgen.model import (
    ELECTRON,
    Assessment,
    CandidateSet,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    StateKey,
    Term,
    ThermochemicalCalculation,
    stoichiometric_sum,
)
from reactgen.process import (
    ProcessMatch,
    checked_balance,
    conservation_assessment,
    equation_assessment,
    isotope_inventory_requirements,
)
from reactgen.qualification import (
    FORMATION_ENTHALPY,
    SCREENING_QUANTITIES,
    checked_use,
    declared_energy_range,
    energy_requirements,
    group_formation_offers,
    nasa_point_inputs,
    preferred_property_key,
    property_declarations_conflict,
    property_offers,
    qualified_thermal_representation,
    quantity_series,
    screening_inputs,
    state_energy_incompatibility,
    state_selection_requirement,
    thermo_declarations,
)
from reactgen.records import (
    FormationReference,
    Property,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    Thermo,
    calculation_record_reference,
    channel_energy_status,
    energy_declarations_agree,
    qualified_channel_energy,
    qualified_reaction_observable,
    reaction_energy_definition_compatible,
    records_for_selection,
    selectable_state_record_id,
)
from reactgen.screening import (
    CompleteLevelGroup,
    calculation_reason,
    proton_transfer_calculations,
    resolve_collision,
    screening_calculations,
)
from reactgen.selection import (
    DataSelection,
    QuantitySelection,
)
from reactgen.state_support import (
    _state_identity_requirements,
    _state_support_claims,
    assess_state_consistency,
)
from reactgen.structure import (
    bind_physical_state,
    endpoint_structure_matches,
    named_adiabatic_structure_matches,
    physical_state_id,
    physical_state_key,
)
from reactgen.thermo import (
    complete_formation_reference,
    formation_delta,
    formation_reference,
    formation_requires_pressure,
    formation_state_reference,
    net_electron_coefficient,
    net_stoichiometry,
    number_density_equilibrium,
    reference_pressure,
    standard_reaction_point,
)
from reactgen.units import energy_eV

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict
_STANDARD_ENTHALPY = "delta_h_standard_eV"
_STANDARD_GIBBS = "delta_g_standard_eV"


@dataclass(frozen=True)
class ReactionFacts:
    """Point-independent accounting and represented particle-role correspondence."""

    conservation: Assessment
    consistency: Assessment
    process: ProcessMatch


@dataclass(frozen=True)
class EnergyResults:
    calculations: dict[str, ThermochemicalCalculation]
    claims: dict[str, Assessment]


@dataclass
class ReactionContext:
    """Owned scientific context shared by judgments and quantity requests.

    One instance belongs to one candidate set, immutable catalog and source
    policy. Conditions belong to the calculation that consumes these inputs.
    Point-independent qualification, roles and state support are prepared lazily.
    A point-keyed energy bundle reuses the same typed payloads for its consumers;
    only the quantity owner publishes requested results, and optional proposition
    consumers decide which claims to retain.
    """

    candidates: CandidateSet
    catalog: EvidenceCatalog
    selection: DataSelection | None
    states: Mapping[str, StateCandidate]
    evidence: dict[str, StateEvidence]
    state_assessments: dict[str, dict[str, Assessment]]
    groups: dict[str, CompleteLevelGroup]
    quantities: tuple[str, ...] = SCREENING_QUANTITIES
    energy_results: dict[tuple[str, str], EnergyResults] = field(default_factory=dict, repr=False)

    @cached_property
    def facts(self) -> dict[str, ReactionFacts]:
        result = {}
        for reaction in self.candidates.reactions.values():
            balance = checked_balance(reaction, self.candidates.states)
            consistency, process = equation_assessment(reaction, self.candidates.states, balance)
            result[reaction.id] = ReactionFacts(
                conservation_assessment(reaction, balance), consistency, process
            )
        return result

    def energy(self, reaction: ReactionCandidate, conditions: Conditions) -> EnergyResults:
        """Own the shared endpoint computation at one physical point."""
        from reactgen import yamlio

        key = (reaction.id, yamlio.dump(conditions.document(), sort_keys=True))
        if key not in self.energy_results:
            prepared = self.full
            facts = self.facts[reaction.id]
            calculations, claims = screening_calculations(
                reaction,
                self.candidates,
                prepared.values,
                prepared.relations,
                conditions,
                self.selection,
                prepared.alternatives,
                energy_states=prepared.states,
                identity_requirements=_state_identity_requirements(prepared.support),
                property_issues=prepared.issues,
                state_assessments=prepared.support,
                level_transitions=facts.process.level_transitions,
                conservation=facts.conservation,
                complete_groups=prepared.supported_groups,
            )
            self.energy_results[key] = EnergyResults(calculations, claims)
        return self.energy_results[key]

    @cached_property
    def related_aliases(self) -> dict[str, str]:
        return {
            name: state.id
            for name, state in self.catalog.verified_state_aliases().items()
            if state.id in self.states and name not in self.states
        }

    @cached_property
    def values(self) -> dict[tuple[str, str], tuple[EnergyInput, ...]]:
        return screening_inputs(
            self.evidence,
            self.states,
            quantities=self.quantities,
            related_aliases=self.related_aliases,
        )

    @cached_property
    def alternatives(self) -> dict[tuple[str, str], tuple[EnergyInput, ...]]:
        return screening_inputs(
            self.evidence,
            self.states,
            apply_selection=False,
            quantities=self.quantities,
            related_aliases=self.related_aliases,
        )

    @cached_property
    def issues(self) -> dict[tuple[str, str], tuple[Requirement, ...]]:
        return _screening_property_issues(
            self.evidence, self.values, self.alternatives, quantities=self.quantities
        )

    @cached_property
    def relations(self) -> EnergyRelations:
        return _screening_relations(self.catalog, self.states, self.selection)

    @cached_property
    def candidate_evidence(self) -> dict[str, StateEvidence]:
        return {name: self.evidence[name] for name in self.candidates.states}

    @cached_property
    def support(self) -> dict[str, dict[str, Assessment]]:
        return {
            name: {"consistency": assess_state_consistency(state)}
            | _state_support_claims(state, self.states, self.evidence, self.related_aliases)
            | self.state_assessments.get(name, {})
            for name, state in self.states.items()
        }

    @cached_property
    def supported_groups(self) -> dict[str, CompleteLevelGroup]:
        return {
            name: replace(group, issues=group_member_issues(group, self.support))
            for name, group in self.groups.items()
        }

    @cached_property
    def full(self) -> ReactionContext:
        members = {member for group in self.groups.values() for member in group.members}
        if self.quantities == SCREENING_QUANTITIES and members <= self.states.keys():
            return self
        references = _screening_reference_states(
            self.candidates.states, self.catalog, member_ids=members
        )
        evidence = dict(self.evidence)
        for name, state in references.items():
            if name not in evidence:
                evidence[name] = replace(
                    self.catalog.state(state), selection=self.selection, target=name
                )
        return replace(
            self,
            states=dict(self.states) | references,
            evidence=evidence,
            quantities=SCREENING_QUANTITIES,
        )

    @cached_property
    def mass(self) -> ReactionContext:
        return replace(
            self,
            states=self.candidates.states,
            evidence=self.candidate_evidence,
            quantities=("mass_amu",),
        )

    def for_selection(self, selection: DataSelection | None) -> ReactionContext:
        if selection == self.selection:
            return self
        return replace(
            self,
            selection=selection,
            evidence={
                name: replace(value, selection=selection) for name, value in self.evidence.items()
            },
            state_assessments={},
            energy_results={},
        )


def thermal_calculation(
    quantity: str,
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    conditions: Conditions,
    selection: DataSelection | None,
    conservation: Assessment,
) -> ThermochemicalCalculation:
    """Evaluate the requested thermal quantity, including its physical prerequisites."""
    if conservation.verdict == "fail":
        return ThermochemicalCalculation(
            "not_applicable", None, "eV", "reaction thermochemistry requires a conserved equation"
        )
    if requirements := isotope_inventory_requirements(conservation):
        return ThermochemicalCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    if quantity == "delta_h_eV":
        return _formation_calculation(reaction, candidates, evidence)
    source_quantity = _STANDARD_GIBBS if quantity == "delta_g_eV" else quantity
    model = _nasa_standard_calculation(reaction, candidates, evidence, conditions, source_quantity)
    return _select_standard_reaction_quantity(
        reaction,
        reaction_evidence,
        conditions,
        source_quantity,
        model,
        selection,
        model_sources=_standard_model_sources(model, evidence),
    )


def calculated_quantity(
    request: DataRequest,
    reaction: ReactionCandidate,
    inputs: ReactionContext,
    conditions: Conditions,
    reaction_evidence: ReactionEvidence,
) -> ThermochemicalCalculation | None:
    """Resolve one lightweight reaction quantity without executing judgment stages.

    State support and equation checks are physical prerequisites shared with the
    optional propositions. They do not add those propositions to the result.
    """
    quantity = request.quantity
    candidates = inputs.candidates
    conservation_claim = inputs.facts[reaction.id].conservation
    if quantity in {
        "delta_h_eV",
        _STANDARD_ENTHALPY,
        "delta_g_eV",
    }:
        return thermal_calculation(
            quantity,
            reaction,
            candidates,
            inputs.candidate_evidence,
            reaction_evidence,
            conditions,
            inputs.selection,
            conservation_claim,
        )
    inputs = inputs.full
    if quantity.startswith("proton_transfer_"):
        return proton_transfer_calculations(
            reaction,
            candidates,
            inputs.values,
            inputs.alternatives,
            conservation=conservation_claim,
        ).get(quantity)
    return inputs.energy(reaction, conditions).calculations.get(quantity)


def quantity_collision(
    reaction: ReactionCandidate,
    inputs: ReactionContext,
    conditions: Conditions,
):
    """Bind the same entrance and qualified masses for native and coefficient use."""
    mass = inputs.mass
    return resolve_collision(
        reaction,
        inputs.candidates.states,
        mass.values,
        conditions,
        property_issues=mass.issues,
    )


def group_member_issues(
    group: CompleteLevelGroup, support: dict[str, dict[str, Assessment]]
) -> tuple[Requirement, ...]:
    """A complete group cannot silently include a physically refuted member."""
    return tuple(
        Requirement(
            "source_review",
            member,
            "state_membership_complete",
            "reconcile the complete group declaration with this refuted member",
        )
        for member in group.members
        if any(
            name in {"consistency", "state", "electron_binding"} and claim.verdict == "fail"
            for name, claim in support.get(member, {}).items()
        )
    )


def _thermal_input_trace(
    reaction: ReactionCandidate,
    sources: dict[tuple[str, str], StateRecord],
    quantity: str,
) -> tuple[dict, ...]:
    inputs = []
    for state, coefficient in net_stoichiometry(reaction).items():
        if state == ELECTRON:
            inputs.append(
                {"constant": "retained_electron_enthalpy_convention", "coefficient": coefficient}
            )
        elif (record := sources.get((state, quantity))) is not None:
            inputs.append(
                {
                    "record_id": selectable_state_record_id(record),
                    "record_ref": calculation_record_reference(record),
                    "target": state,
                    "quantity": quantity,
                    "coefficient": coefficient,
                    "numerical_use": (
                        "reviewed"
                        if record.properties[quantity].reviewed_for(quantity)
                        else "checked_calculation"
                    )
                    if quantity in record.properties
                    else "reviewed",
                }
            )
    return tuple(inputs)


def _surface_thermal_requirement(reaction: ReactionCandidate) -> tuple[Requirement, ...]:
    return (
        Requirement(
            "external_models",
            reaction.id,
            "surface_thermochemical_balance",
            "an energy balance including the surface reservoir is not implemented; "
            "gas participant values alone do not give the surface reaction thermochemistry",
        ),
    )


def _formation_calculation(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    evidence: dict[str, StateEvidence],
) -> ThermochemicalCalculation:
    if reaction.surface is not None:
        requirements = _surface_thermal_requirement(reaction)
        return ThermochemicalCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    coefficients = net_stoichiometry(reaction)
    if not coefficients:
        return _formation_difference(reaction, {}, None)
    contributors = [state_id for state_id in coefficients if state_id != ELECTRON]
    electron_required = ELECTRON in coefficients
    all_gas = all(candidates.states[state_id].phase == "gas" for state_id in contributors)
    groups = {
        state_id: _formation_property_groups(
            evidence.get(state_id), electron_required=electron_required, all_gas=all_gas
        )
        for state_id in contributors
    }
    missing = tuple(
        requirement
        for state_id in contributors
        if not groups[state_id]
        for requirement in energy_requirements(state_id, evidence.get(state_id), FORMATION_ENTHALPY)
    )
    if missing:
        conflicts = _formation_conflicts_with_missing_participants(
            candidates.states, groups, electron_required=electron_required
        )
        requirements = (*missing, *conflicts)
        return ThermochemicalCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    attempts = [
        _formation_at_reference(reaction, candidates, matched)
        for matched in _common_formation_groups(candidates.states, groups, all_gas=all_gas)
    ]
    results = [result for result in attempts if result.status == "computed"]
    if len(results) == 1:
        return results[0]
    if results:
        requirement = Requirement(
            "source_selection",
            reaction.id,
            FORMATION_ENTHALPY,
            "multiple complete formation reference conditions are available; "
            "use data_selection.targets to select participant records at a common reference",
        )
        return ThermochemicalCalculation(
            "unavailable",
            None,
            "eV",
            requirement.reason,
            (requirement,),
            alternatives=tuple(_thermal_alternative(result) for result in results),
        )
    blocked = tuple(requirement for result in attempts for requirement in result.requirements)
    requirements = blocked or _formation_reference_requirements(
        reaction,
        candidates,
        {
            state_id: [
                prop.formation_reference for offers in by_reference.values() for _, prop in offers
            ]
            for state_id, by_reference in groups.items()
        },
    )
    return ThermochemicalCalculation(
        "unavailable", None, "eV", calculation_reason(requirements), requirements
    )


def _formation_conflicts_with_missing_participants(
    states: Mapping[str, StateCandidate],
    groups: dict[str, dict[FormationReference | None, list[tuple[StateRecord, Property]]]],
    *,
    electron_required: bool,
) -> tuple[Requirement, ...]:
    """Report existing blockers when a missing input prevents choosing a reference."""
    requirements: list[Requirement] = []
    for state_id, options in groups.items():
        issues = [
            _formation_group_record(states[state_id], offers, electron_required=electron_required)[
                1
            ]
            for offers in options.values()
        ]
        # Without a common reference, a contested alternate alone doesn't
        # prevent use of the state's remaining non-conflicting declarations.
        if all(issues):
            requirements.extend(issue for group in issues for issue in group)
    return tuple(requirements)


def _common_formation_groups(
    states: Mapping[str, StateCandidate],
    grouped: dict[str, dict[FormationReference | None, list[tuple[StateRecord, Property]]]],
    *,
    all_gas: bool,
) -> Iterator[dict[str, list[tuple[StateRecord, Property]]]]:
    """Yield complete reference intersections without a cartesian product of sources."""
    if not grouped:
        return
    # A neutral's reference places no constraint on the charged convention.
    anchor = next(
        (state_id for state_id in grouped if states[state_id].charge), next(iter(grouped))
    )
    for reference in sorted(grouped[anchor], key=repr):
        if reference is None or not complete_formation_reference(
            reference, states[anchor].charge, all_gas
        ):
            continue
        neutral_reference = formation_state_reference(reference, 0)
        matched = {
            state_id: offers.get(reference if states[state_id].charge else neutral_reference, [])
            for state_id, offers in grouped.items()
        }
        if all(matched.values()):
            yield matched


def _formation_at_reference(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    matched: dict[str, list[tuple[StateRecord, Property]]],
) -> ThermochemicalCalculation:
    electron_required = net_electron_coefficient(reaction) != 0.0
    records = {}
    requirements: tuple[Requirement, ...] = ()
    for state_id, offers in matched.items():
        record, issues = _formation_group_record(
            candidates.states[state_id], offers, electron_required=electron_required
        )
        requirements += issues
        if record is not None:
            records[state_id] = record
    if not requirements:
        common = formation_reference(reaction, records)
        if common is not None:
            return _formation_difference(reaction, records, common)
        requirements = _formation_reference_requirements(
            reaction,
            candidates,
            {
                state_id: [record.properties[FORMATION_ENTHALPY].formation_reference]
                for state_id, record in records.items()
            },
        )
    return ThermochemicalCalculation(
        "unavailable", None, "eV", calculation_reason(requirements), requirements
    )


def _formation_difference(
    reaction: ReactionCandidate,
    species: dict[str, StateRecord],
    reference: FormationReference | None,
) -> ThermochemicalCalculation:
    value = formation_delta(reaction, species)
    if value is None:
        requirements = (
            Requirement(
                "external_models",
                reaction.id,
                "formation_enthalpy_numerical_range",
                "the formation enthalpy arithmetic cannot represent a finite difference "
                "for these declarations",
            ),
        )
        return ThermochemicalCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    reference_conditions: dict[str, float] = {}
    if reference is not None:
        if reference.temperature_K is not None:
            reference_conditions["delta_h_reference_temperature_K"] = reference.temperature_K
        if reference.standard_pressure_Pa is not None:
            reference_conditions["delta_h_standard_pressure_Pa"] = reference.standard_pressure_Pa
    return ThermochemicalCalculation(
        "computed",
        value,
        "eV",
        (
            "products-minus-reactants formation enthalpy at the retained common reference; "
            if reference is not None
            else "identical represented states cancel at any common formation reference; "
        )
        + "this nominal difference does not establish an appearance threshold, "
        "uncertainty propagation, or channel occurrence",
        conditions=reference_conditions,
        inputs=_thermal_input_trace(
            reaction,
            {(state_id, FORMATION_ENTHALPY): record for state_id, record in species.items()},
            FORMATION_ENTHALPY,
        ),
        operation="formation_enthalpy_difference",
    )


def _formation_reference_requirements(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    options: dict[str, list[FormationReference | None]],
) -> tuple[Requirement, ...]:
    requirements: list[Requirement] = []
    electron_required = net_electron_coefficient(reaction) != 0.0
    all_gas = all(candidates.states[state_id].phase == "gas" for state_id in options)
    references = {}
    charged = {}
    for state_id, offered in options.items():
        state = candidates.states[state_id]
        fields = [
            _formation_reference_fields(
                state, reference, electron_required=electron_required, all_gas=all_gas
            )
            for reference in offered
        ]
        if fields and all(fields):
            requirements.extend(item for field in fields for item in field)
        references[state_id] = [reference for reference in offered if reference is not None]
        if state.charge:
            charged[state_id] = references[state_id]
    if not requirements:
        for name in ("temperature_K", "basis", "standard_pressure_Pa", "electron_convention"):
            compared = charged if name == "electron_convention" else references
            axes = [
                {
                    getattr(ref, name)
                    for ref in offered
                    if name != "electron_convention" or ref.temperature_K != 0
                }
                for offered in compared.values()
            ]
            if axes and all(axes) and not set.intersection(*axes):
                requirements.extend(
                    Requirement(
                        "source_review",
                        state_id,
                        f"enthalpy_formation_eV.formation_reference.{name}",
                        f"formation values do not share {name}; use a stated common reference "
                        "or a supported conversion instead of subtracting unlike references",
                    )
                    for state_id in compared
                )
    charged_groups = {
        formation_state_reference(reference, 1)
        for offered in charged.values()
        for reference in offered
    }
    if electron_required and not requirements and len(charged_groups) == 1:
        terms = {
            state_id: {
                ref.electron_enthalpy_eV
                for ref in offered
                if ref.temperature_K != 0 and ref.electron_convention == "ion"
            }
            for state_id, offered in charged.items()
        }
        if terms and all(terms.values()) and not set.intersection(*terms.values()):
            requirements.extend(
                Requirement(
                    "source_review",
                    state_id,
                    "formation_reference.electron_enthalpy_eV",
                    "formation_reference.electron_enthalpy_eV declarations conflict for "
                    "the consumed free-electron term",
                )
                for state_id in terms
            )
    return tuple(dict.fromkeys(requirements)) or (
        Requirement(
            "source_information",
            reaction.id,
            "formation_reference",
            "a compatible common formation reference and applicable electron term are required",
        ),
    )


def _formation_reference_fields(
    state: StateCandidate,
    reference: FormationReference | None,
    *,
    electron_required: bool,
    all_gas: bool,
) -> tuple[Requirement, ...]:
    requirements = []
    if state.phase == "unknown":
        requirements.append(
            Requirement(
                "identity", state.id, "phase", "identify the phase of this formation quantity"
            )
        )
    if reference is None:
        return (
            *requirements,
            Requirement(
                "source_information",
                state.id,
                "enthalpy_formation_eV.formation_reference",
                "state the formation reference temperature, elemental basis, pressure "
                "and applicable electron convention for this quantity",
            ),
        )
    fields = ["temperature_K", "basis"]
    if formation_requires_pressure(reference, all_gas):
        fields.append("standard_pressure_Pa")
    if state.charge and reference.temperature_K != 0:
        fields.append("electron_convention")
        if electron_required and reference.electron_convention == "ion":
            fields.append("electron_enthalpy_eV")
    requirements.extend(
        Requirement(
            "source_information",
            state.id,
            f"enthalpy_formation_eV.formation_reference.{name}",
            f"state {name} in this formation reference before subtracting values",
        )
        for name in fields
        if getattr(reference, name) is None
    )
    return tuple(requirements)


def _standard_result_conditions(
    quantity: str, temperature: float | None, pressure: float | None
) -> dict[str, float]:
    names = (
        ("delta_h_standard_temperature_K", "delta_h_standard_reference_pressure_Pa")
        if quantity == _STANDARD_ENTHALPY
        else ("temperature_K", "standard_pressure_Pa")
    )
    return {
        name: value
        for name, value in zip(names, (temperature, pressure), strict=True)
        if value is not None
    }


def _nasa_standard_calculation(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    evidence: dict[str, StateEvidence],
    conditions: Conditions,
    quantity: str,
) -> ThermochemicalCalculation:
    coefficients = net_stoichiometry(reaction)
    gibbs = quantity == _STANDARD_GIBBS
    name = "Gibbs energy" if gibbs else "enthalpy"
    operation = "NASA7_standard_gibbs_difference" if gibbs else "NASA7_standard_enthalpy_difference"
    if reaction.surface is None and any(
        term.species == ELECTRON for term in (*reaction.reactants, *reaction.products)
    ):
        reason = "standard NASA7 thermal gas ground-state calculations exclude electron channels"
        return ThermochemicalCalculation("unavailable", None, "eV", reason)
    temperature = conditions.gas_temperature_K
    requested_pressure = conditions.thermochemistry_standard_pressure_Pa
    species, status, requirements = _nasa_inputs(
        reaction, candidates, evidence, temperature, requested_pressure, gibbs=gibbs
    )
    if not coefficients and not requirements:
        return ThermochemicalCalculation(
            "computed",
            0.0,
            "eV",
            "identical thermal gas ground states cancel at every temperature and reference "
            "pressure; state existence and channel occurrence are undetermined",
            operation=operation,
        )
    pressure = reference_pressure(reaction, species) or requested_pressure
    queries = _standard_result_conditions(quantity, temperature, pressure)
    if requirements:
        return ThermochemicalCalculation(
            status, None, "eV", calculation_reason(requirements), requirements, queries
        )
    sources = {(state_id, "thermochemical_model"): record for state_id, record in species.items()}
    value = standard_reaction_point(
        coefficients,
        {state_id: cast(Thermo, record.thermo) for state_id, record in species.items()},
        cast(float, temperature),
        gibbs=gibbs,
    )
    if value is not None:
        return ThermochemicalCalculation(
            "computed",
            value,
            "eV",
            f"NASA7 standard reaction {name} at the retained temperature and reference pressure; "
            "channel occurrence and kinetics are undetermined",
            conditions=queries,
            inputs=_thermal_input_trace(reaction, sources, "thermochemical_model"),
            operation=operation,
        )
    requirements = (
        Requirement(
            "external_models",
            reaction.id,
            f"{quantity}.numerical_range",
            f"the thermal arithmetic cannot represent a finite standard reaction {name}",
        ),
    )
    return ThermochemicalCalculation(
        "unavailable", None, "eV", calculation_reason(requirements), requirements, queries
    )


def equilibrium_from_gibbs(
    reaction: ReactionCandidate, gibbs: ThermochemicalCalculation
) -> ThermochemicalCalculation:
    density_power = fsum(net_stoichiometry(reaction).values())
    unit = "dimensionless" if density_power == 0 else f"m{-3 * density_power:g}"
    conditions = gibbs.conditions | {"equilibrium_constant_density_power": density_power}
    inputs = ({"calculation": "delta_g_eV", "coefficient": 1.0},)
    operation = "number_density_equilibrium_from_standard_gibbs"
    if gibbs.value is None:
        return ThermochemicalCalculation(
            gibbs.status,
            None,
            unit,
            gibbs.reason,
            gibbs.requirements,
            conditions,
            inputs=inputs,
            operation=operation,
        )
    value = (
        number_density_equilibrium(
            gibbs.value,
            conditions["temperature_K"],
            conditions["standard_pressure_Pa"],
            density_power,
        )
        if gibbs.conditions
        else 1.0
    )
    if value is not None:
        return ThermochemicalCalculation(
            "computed",
            value,
            unit,
            "ideal-gas number-density equilibrium ratio from the standard Gibbs energy; "
            "a reversible channel and reverse rate coefficient are undetermined",
            conditions=conditions,
            inputs=inputs,
            operation=operation,
        )
    requirements = (
        Requirement(
            "external_models",
            reaction.id,
            "equilibrium_constant_number_density.numerical_range",
            "the thermal arithmetic cannot represent a finite equilibrium ratio for this reference",
        ),
    )
    return ThermochemicalCalculation(
        "unavailable",
        None,
        unit,
        calculation_reason(requirements),
        requirements,
        conditions,
        inputs=inputs,
        operation=operation,
    )


def _select_standard_reaction_quantity(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    conditions: Conditions,
    quantity: str,
    model: ThermochemicalCalculation,
    selection: DataSelection | None,
    *,
    model_sources: tuple[tuple[str, str | None, str | None], ...],
) -> ThermochemicalCalculation:
    if model.value is not None and not model.conditions:
        return model  # A cancelling equation has no reference dependence to select.
    policy = selection.for_quantity(quantity, reaction.id) if selection is not None else None
    fixed_record = policy is not None and policy.record is not None
    hard_selection = fixed_record or (policy is not None and policy.mode == "only")
    temperature = conditions.gas_temperature_K
    pressure = conditions.thermochemistry_standard_pressure_Pa
    if pressure is None and not fixed_record:
        pressure = model.conditions.get("standard_pressure_Pa") or model.conditions.get(
            "delta_h_standard_reference_pressure_Pa"
        )
    offers = _standard_reaction_offers(reaction, evidence, quantity, policy)
    if not offers and not hard_selection:
        return model
    at_pressure = [offer for offer in offers if pressure in {None, offer[2].standard_pressure_Pa}]
    if temperature is None and at_pressure:
        return _standard_quantity_unavailable(
            reaction.id,
            quantity,
            "specify the temperature for the standard reaction quantity",
            responsibility="user_inputs",
            target_quantity="gas_temperature_K",
            status="needs_input",
        )
    at_point = [offer for offer in at_pressure if offer[2].temperature_K == temperature]
    chosen, prefer_direct = _select_standard_offers(
        at_point, policy, model_sources=model_sources if model.value is not None else ()
    )
    if hard_selection and not chosen and (prefer_direct or model.value is None):
        return _standard_quantity_unavailable(
            reaction.id,
            quantity,
            "no qualified direct or derived value satisfies the source request for this "
            "channel and reference",
            alternatives=(_thermal_alternative(model),) if model.value is not None else (),
        )
    if not chosen:
        if model.value is not None and at_point:
            return replace(
                model,
                alternatives=tuple(
                    _thermal_alternative(_direct_standard_calculation(quantity, *offer))
                    for offer in at_point
                ),
            )
        return (
            _standard_quantity_unavailable(
                reaction.id,
                quantity,
                "reviewed declarations for this reaction do not cover the queried temperature "
                "and standard pressure; inspect the declared conditions before selecting a value",
                responsibility="source_information",
                status="out_of_range",
            )
            if model.value is None and temperature is not None
            else model
        )
    result = _compare_standard_reaction_offers(reaction.id, quantity, model, chosen, prefer_direct)
    if chosen == at_point:
        return result
    chosen_pressures = {ref.standard_pressure_Pa for _, _, ref in chosen}
    unchosen = tuple(
        _thermal_alternative(_direct_standard_calculation(quantity, *offer))
        for offer in at_point
        if offer not in chosen and offer[2].standard_pressure_Pa in chosen_pressures
    )
    return replace(result, alternatives=(*result.alternatives, *unchosen))


def _standard_reaction_offers(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    quantity: str,
    policy: QuantitySelection | None,
) -> list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]]:
    return [
        (record, prop, reference)
        for record in evidence.observable_records
        if record.process == reaction.process
        and record.stabilization == reaction.stabilization
        and (
            prop := qualified_reaction_observable(
                record, quantity, allow_checked_calculation=checked_use(policy)
            )
        )
        is not None
        and isinstance(reference := prop.reaction_conditions, StandardReactionConditions)
    ]


def _standard_model_sources(
    model: ThermochemicalCalculation, evidence: dict[str, StateEvidence]
) -> tuple[tuple[str, str | None, str | None], ...]:
    """Retain the actual NASA provenance behind a calculated reaction quantity."""
    sources = []
    for term in model.inputs:
        if term.get("quantity") != "thermochemical_model":
            continue
        record = next(
            (
                record
                for record in evidence[term["target"]].records
                if calculation_record_reference(record) == term["record_ref"]
            ),
            None,
        )
        if record is None or record.thermo is None:
            raise RuntimeError("standard thermal calculation lost its source record")
        source = record.thermo.provenance
        sources.append(("calculated", source.provider, source.collection))
    return tuple(sources)


def _select_standard_offers(
    offers: list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]],
    policy: QuantitySelection | None,
    *,
    model_sources: tuple[tuple[str, str | None, str | None], ...],
) -> tuple[list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]], bool]:
    if policy is None:
        return offers, False

    def axes(prop: ReactionObservable) -> tuple[str, str | None, str | None]:
        return prop.method, prop.provenance.provider, prop.provenance.collection

    if policy.record is not None:
        records = records_for_selection((record for record, _, _ in offers), policy.record)
        return [
            offer for offer in offers if offer[0] in records and policy.allows(*axes(offer[1]))
        ], True
    if policy.mode == "only":
        return (
            [offer for offer in offers if policy.allows(*axes(offer[1]))],
            policy.route_rank(model_sources) is None,
        )
    if len({reference.standard_pressure_Pa for _, _, reference in offers}) != 1:
        return offers, False
    best = min(policy.rank(*axes(prop)) for _, prop, _ in offers)
    model_rank = policy.route_rank(model_sources)
    if model_rank is not None and model_rank < best:
        return [], False
    if best == policy.rank("", None, None):
        return offers, False
    return (
        [offer for offer in offers if policy.rank(*axes(offer[1])) == best],
        model_rank is None or best < model_rank,
    )


def _compare_standard_reaction_offers(
    reaction_id: str,
    quantity: str,
    model: ThermochemicalCalculation,
    offers: list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]],
    preferred: bool,
) -> ThermochemicalCalculation:
    direct = [
        _direct_standard_calculation(quantity, record, prop, ref) for record, prop, ref in offers
    ]
    model_available = model.value is not None and any(
        model.conditions == result.conditions for result in direct
    )
    compared = ([model] if model_available and not preferred else []) + direct
    alternatives = tuple(
        _thermal_alternative(item) for item in ([model] if model_available else []) + direct
    )
    if len({reference.standard_pressure_Pa for _, _, reference in offers}) != 1:
        return _standard_quantity_unavailable(
            reaction_id,
            quantity,
            "select a common standard reference pressure",
            alternatives=alternatives,
        )
    if (
        any(
            item.quantity in {"NASA7", "thermochemical_model.standard_pressure_Pa"}
            and item.responsibility in {"source_selection", "source_review"}
            and (item.quantity == "NASA7" or item.target == reaction_id)
            for item in model.requirements
        )
        and not preferred
    ):
        return replace(model, alternatives=alternatives)
    if not energy_declarations_agree([prop for _, prop, _ in offers]) or any(
        not isclose(
            cast(float, compared[0].value), cast(float, item.value), rel_tol=1e-12, abs_tol=1e-12
        )
        for item in compared[1:]
    ):
        return _standard_quantity_unavailable(
            reaction_id,
            quantity,
            "applicable sources disagree at the same standard reference; select a reviewed source",
            alternatives=alternatives,
        )
    chosen = compared[0]
    return replace(
        chosen,
        alternatives=tuple(item for item in alternatives if item != _thermal_alternative(chosen)),
    )


def _direct_standard_calculation(
    quantity: str, record: ReactionRecord, prop: ReactionObservable, ref: StandardReactionConditions
) -> ThermochemicalCalculation:
    return ThermochemicalCalculation(
        "computed",
        energy_eV(cast(float, prop.value), prop.unit),
        "eV",
        "qualified standard thermal quantity for this direction and reference",
        conditions=_standard_result_conditions(
            quantity, ref.temperature_K, ref.standard_pressure_Pa
        ),
        inputs=(
            {
                "record_id": record.id,
                "record_ref": calculation_record_reference(record),
                "target": record.id,
                "quantity": quantity,
                "coefficient": 1.0,
                "source_value": prop.value,
                "source_unit": prop.unit,
                "numerical_use": "reviewed"
                if prop.reviewed_for(quantity)
                else "checked_calculation",
            },
        ),
        operation="direct_standard_reaction_quantity",
    )


def _thermal_alternative(result: ThermochemicalCalculation) -> dict:
    return {
        "value": result.value,
        "unit": result.unit,
        "operation": result.operation,
        "inputs": result.inputs,
        "conditions": result.conditions,
    }


def _standard_quantity_unavailable(
    reaction_id: str,
    quantity: str,
    reason: str,
    *,
    responsibility: str = "source_selection",
    target_quantity: str | None = None,
    status: str = "unavailable",
    alternatives: tuple[dict, ...] = (),
) -> ThermochemicalCalculation:
    return ThermochemicalCalculation(
        status,
        None,
        "eV",
        reason,
        (Requirement(responsibility, reaction_id, target_quantity or quantity, reason),),
        alternatives=alternatives,
    )


def _nasa_inputs(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    evidence: dict[str, StateEvidence],
    temperature_K: float | None,
    requested_pressure: float | None,
    *,
    gibbs: bool,
) -> tuple[dict[str, StateRecord], str, tuple[Requirement, ...]]:
    """Select complete reference sets before comparing point contributions."""
    if reaction.surface is not None:
        return {}, "unavailable", _surface_thermal_requirement(reaction)
    requirements: list[Requirement] = []
    offers: dict[str, list[tuple[StateRecord, Thermo]]] = {}
    contributors = net_stoichiometry(reaction)
    targets = tuple(contributors) or tuple(
        sorted({term.species for term in (*reaction.reactants, *reaction.products)})
    )
    for state_id in targets:
        state = candidates.states[state_id]
        if state.phase != "gas" or state.state.kind != "ground":
            requirements.append(
                Requirement(
                    "identity" if state.phase == "unknown" else "external_models",
                    state_id,
                    "phase" if state.phase == "unknown" else "thermal_state_model",
                    "the implemented NASA7 calculation requires an identified thermal "
                    "gas ground state; a different phase or excited population needs its own model",
                )
            )
            continue
        if not contributors:
            continue
        matched = evidence.get(state_id)
        if matched is None or matched.match != "exact":
            requirements.append(
                Requirement(
                    "source_information"
                    if matched is None or matched.match == "none"
                    else "identity",
                    state_id,
                    "thermochemical_model",
                    "obtain a thermal model for the exact phase, structure and state",
                    data_request=DataRequest(
                        state_id,
                        "thermochemical_model",
                        conditions={"gas_temperature_K": temperature_K}
                        if temperature_K is not None
                        else {},
                        reference={"standard_pressure_Pa": requested_pressure}
                        if requested_pressure is not None
                        else {},
                    ),
                )
            )
            continue
        declarations = thermo_declarations(matched)
        qualified = [
            (record, thermo)
            for record, thermo in declarations
            if qualified_thermal_representation(record) is not None
        ]
        if qualified:
            offers[state_id] = qualified
            continue
        requirements.extend(_missing_thermal_model_requirements(matched, state_id, declarations))
    if requirements or not contributors:
        return {}, "unavailable", tuple(dict.fromkeys(requirements))

    shared_references = set.intersection(
        *(
            {cast(float, thermo.standard_pressure_Pa) for _, thermo in choices}
            for choices in offers.values()
        )
    )
    common_pressures = {
        pressure for pressure in shared_references if requested_pressure in {None, pressure}
    }
    if not common_pressures:
        return (
            {},
            "unavailable",
            tuple(
                Requirement(
                    "source_review",
                    state_id,
                    "thermochemical_model.standard_pressure_Pa",
                    "NASA7 participants lack a common standard pressure for this query",
                )
                for state_id in contributors
            ),
        )
    if temperature_K is None:
        return (
            {},
            "needs_input",
            (
                Requirement(
                    "user_inputs",
                    reaction.id,
                    "gas_temperature_K",
                    "specify gas_temperature_K to evaluate the retained thermal NASA7 models",
                ),
            ),
        )
    return nasa_point_inputs(
        reaction.id, evidence, offers, common_pressures, temperature_K, gibbs=gibbs
    )


def _missing_thermal_model_requirements(
    evidence: StateEvidence,
    state_id: str,
    declarations: list[tuple[StateRecord, Thermo]],
) -> tuple[Requirement, ...]:
    selection_requirements = state_selection_requirement(evidence, "thermochemical_model")
    if selection_requirements:
        return selection_requirements
    missing = {
        name
        for _, thermo in declarations
        for name in ("phase", "standard_pressure_Pa")
        if getattr(thermo, name) is None
    }
    if missing and all(
        any(getattr(thermo, name) is None for name in missing) for _, thermo in declarations
    ):
        return tuple(
            Requirement(
                "source_information",
                state_id,
                f"thermochemical_model.{name}",
                f"state {name} for the NASA7 model",
                data_request=DataRequest(state_id, "thermochemical_model"),
            )
            for name in sorted(missing)
        )
    offered = [item.thermo for item in evidence.records if item.thermo is not None]
    return (
        Requirement(
            "source_review" if offered else "source_information",
            state_id,
            "thermochemical_model",
            "review or correct this thermal model independently of state existence"
            if offered
            else "obtain a qualified NASA7 model for this thermal gas ground state",
            data_request=DataRequest(state_id, "thermochemical_model"),
        ),
    )


def _selected_eV_value(record: StateRecord, name: str) -> float | None:
    """Read a property already qualified and selected by the owning evidence query."""
    value = record.properties.get(name)
    if (
        value is None
        or value.value is None
        or state_energy_incompatibility(value, name, record.candidate) is not None
    ):
        return None
    return energy_eV(value.value, value.unit)


def _formation_property_groups(
    evidence: StateEvidence | None, *, electron_required: bool = False, all_gas: bool = False
) -> dict[FormationReference | None, list[tuple[StateRecord, Property]]]:
    if evidence is None or evidence.match != "exact":
        return {}
    points = [
        (record, prop)
        for record, prop in property_offers(
            evidence, FORMATION_ENTHALPY, electron_required=electron_required
        )
        if _selected_eV_value(record, FORMATION_ENTHALPY) is not None
    ]
    groups = group_formation_offers(points)
    complete: dict[FormationReference | None, list[tuple[StateRecord, Property]]] = {
        reference: offers
        for reference, offers in groups.items()
        if reference is not None
        and complete_formation_reference(reference, offers[0][0].candidate.charge, all_gas)
    }
    return complete or groups


def _formation_group_record(
    state: StateCandidate,
    points: list[tuple[StateRecord, Property]],
    *,
    electron_required: bool = False,
) -> tuple[StateRecord | None, tuple[Requirement, ...]]:
    quantity = FORMATION_ENTHALPY
    conflict = property_declarations_conflict(quantity, [prop for _, prop in points])
    if electron_required:
        values = {
            ref.electron_enthalpy_eV
            for _, prop in points
            if (
                ref := formation_state_reference(
                    prop.formation_reference, state.charge, electron_required=True
                )
            )
            is not None
            and ref.electron_enthalpy_eV is not None
        }
        if not conflict and len(values) > 1:
            quantity = "formation_reference.electron_enthalpy_eV"
            conflict = True
    if conflict:
        return None, (
            Requirement(
                "source_review",
                state.id,
                quantity,
                f"resolve conflicting declarations of {quantity}",
            ),
        )
    # Compare every usable Hf point before dropping records with missing electron
    # metadata. An incomplete auxiliary term must not suppress a contradictory Hf.
    if electron_required:
        completed = [
            (record, prop)
            for record, prop in points
            if (ref := prop.formation_reference) is not None
            and ref.complete_for_charge(state.charge, electron_term_required=True)
        ]
        points = completed or points
    return min(points, key=preferred_property_key)[0], ()


def _complete_level_groups(
    states: Mapping[str, StateCandidate], catalog: EvidenceCatalog
) -> dict[str, CompleteLevelGroup]:
    groups = {}
    for state in states.values():
        if (
            state.state.resolution != "lumped"
            or (qualified := catalog.complete_group(state)) is None
        ):
            continue
        members, record = qualified
        groups[state.id] = CompleteLevelGroup(
            members,
            {
                "target": state.id,
                "record_id": selectable_state_record_id(record),
                "record_ref": calculation_record_reference(record),
                "quantity": "state_membership_complete",
            },
        )
    return groups


def _screening_reference_states(
    states: Mapping[str, StateCandidate],
    catalog: EvidenceCatalog,
    *,
    member_ids: set[str] | None = None,
) -> dict[str, StateCandidate]:
    """Resolve catalog ground references for the charge/level cycles independently of search."""
    participants: dict[tuple[tuple[str, int], ...], list[tuple[StateKey, StateCandidate]]] = {}
    for state in states.values():
        if state.phase == "gas" and state.state.resolution == "resolved":
            key = physical_state_key(state)
            participants.setdefault(key[0], []).append((key, state))
    represented = {key for group in participants.values() for key, _ in group}
    references: dict[str, StateCandidate] = {}
    aliases = {
        name: state
        for name, state in catalog.verified_state_aliases().items()
        if name not in states
    }
    for offered in catalog.declared_states(structural_context=states.values()):
        state = bind_physical_state(offered, aliases)
        canonical = physical_state_id(state.id)
        if (
            member_ids
            and canonical in member_ids
            and canonical not in states
            and assess_state_consistency(state).verdict == VERDICT_PASS
        ):
            references.setdefault(canonical, replace(state, id=canonical))
        if (
            state.id in states
            or state.phase != "gas"
            or state.state.kind != "ground"
            or state.state.resolution != "resolved"
        ):
            continue
        key = physical_state_key(state)
        comparison = (key, offered.key) if offered.id in aliases else (key,)
        if key in represented or not any(
            min(0, participant[1]) <= state.charge <= max(0, participant[1])
            and (
                any(endpoint_structure_matches(participant, related) for related in comparison)
                or named_adiabatic_structure_matches(particle, state)
            )
            for participant, particle in participants.get(key[0], ())
        ):
            continue
        if assess_state_consistency(state).verdict == VERDICT_PASS:
            references[state.id] = state
            represented.add(key)
    return references


def _screening_property_issues(
    evidence: dict[str, StateEvidence],
    values: dict[tuple[str, str], tuple[EnergyInput, ...]],
    unrestricted: dict[tuple[str, str], tuple[EnergyInput, ...]],
    *,
    quantities: tuple[str, ...] = SCREENING_QUANTITIES,
) -> dict[tuple[str, str], tuple[Requirement, ...]]:
    """Keep qualification failures for offered quantities alongside usable inputs."""
    issues = {}
    for state_id, matched in evidence.items():
        offered = {
            name
            for record in (*matched.records, *matched.unbound_molecular_records(state_id))
            for name in record.properties
        }
        for quantity in quantities:
            key = (state_id, quantity)
            if quantity not in offered or key in values:
                continue
            if quantity == "mass_amu":
                issues[key] = _mass_property_issues(matched, key, unrestricted)
            else:
                issues[key] = energy_requirements(
                    state_id,
                    matched,
                    quantity,
                    reference={"temperature_K": 0, "basis": "standard_elements"}
                    if quantity == FORMATION_ENTHALPY
                    else None,
                )
    return issues


def _mass_property_issues(
    evidence: StateEvidence,
    key: tuple[str, str],
    unrestricted: dict[tuple[str, str], tuple[EnergyInput, ...]],
) -> tuple[Requirement, ...]:
    if key in unrestricted:
        return (
            Requirement(
                "source_selection",
                *key,
                "choose a qualified nominal mass or relax data_selection",
                data_request=DataRequest(*key),
            ),
        )
    if evidence.match != "exact":
        return (Requirement("identity", *key, "identify the exact state of the mass declaration"),)
    if any(
        (prop := record.properties.get("mass_amu")) is not None and prop.value is not None
        for record in evidence.records
    ):
        return (
            Requirement(
                "source_review",
                *key,
                "review the qualification and unit of the nominal mass",
                data_request=DataRequest(*key),
            ),
        )
    if any(
        "mass_amu" in record.properties for record in evidence.unbound_molecular_records(key[0])
    ):
        return (Requirement("identity", *key, "identify the graph of the offered nominal mass"),)
    return ()


def _screening_relations(
    catalog: EvidenceCatalog,
    states: Mapping[str, StateCandidate],
    selection: DataSelection | None = None,
) -> EnergyRelations:
    relations = []
    rejected = []
    review_sources: dict[str, ReviewSource] = {}
    representatives = {
        physical_state_id(state.id): state
        for state in states.values()
        if (state.structure or "").startswith("smiles:")
    }
    for record in catalog.reaction_records:
        prop = record.energy_properties.get("delta_e_eV")
        if not _usable_state_relation(record, prop):
            continue
        prop = cast(Property, prop)
        if channel_energy_status(record, "delta_e_eV") in {"rejected", "conflicting"}:
            continue
        original = {state.id: state for state in record.states}
        bound = bound_molecular_participants(record, representatives)
        scoped = catalog.molecularly_scoped_participants(record)
        if scoped - bound.keys():
            continue
        views = (
            (original | bound,)
            if scoped
            else ((original, original | bound) if bound else (original,))
        )
        value = cast(float, energy_eV(cast(float, prop.value), prop.unit))
        policy = (
            selection.for_quantity("delta_e_eV", reaction_record_candidate(record).id)
            if selection
            else None
        )
        source = _qualified_relation_input(record, prop, value, policy)
        for view in views:
            if (vector := _screening_relation_vector(record, view)) is None:
                continue
            issue = endpoint_order_issue(vector, value)
            if source is None:
                ref = calculation_record_reference(record)
                axes = prop.method, prop.provenance.provider, prop.provenance.collection
                review_sources[ref] = (record.id, axes)
                reason = issue or "review the supplied 0 K products-minus-reactants energy"
                rejected.append(
                    (signature(vector), Requirement("source_review", ref, "delta_e_eV", reason))
                )
            elif issue:
                rejected.append(
                    (
                        signature(vector),
                        Requirement("source_review", record.id, "delta_e_eV", issue),
                    )
                )
            else:
                relations.append(EnergyRelation(signature(vector), source))
    return EnergyRelations(
        sorted(
            relations, key=lambda relation: (relation.energy.record_id, relation.energy.record_ref)
        ),
        rejected=rejected,
        review_sources=review_sources,
    )


def _qualified_relation_input(
    record: ReactionRecord, prop: Property, value: float, policy: QuantitySelection | None = None
) -> EnergyInput | None:
    if (
        qualified_channel_energy(
            record, "delta_e_eV", allow_checked_calculation=checked_use(policy)
        )
        is None
    ):
        return None
    return EnergyInput(
        record.id,
        calculation_record_reference(record),
        record.id,
        "delta_e_eV",
        value,
        cast(float, prop.value),
        prop.unit,
        prop.definition,
        prop.formation_reference,
        method=prop.method,
        provider=prop.provenance.provider,
        collection=prop.provenance.collection,
        declared_range=declared_energy_range(prop),
        series=quantity_series(record.endpoint_series, "delta_e_eV"),
        numerical_use="reviewed" if prop.reviewed_for("delta_e_eV") else "checked_calculation",
    )


def _screening_relation_vector(
    record: ReactionRecord, states: dict[str, StateCandidate]
) -> dict[StateKey, float] | None:
    left, right = record.equation_key[2:]
    explicit_electrons = any(state_id == ELECTRON for state_id, _ in (*left, *right))
    if explicit_electrons:
        states = states | {ELECTRON: electron_state()}
    balance = conservation(
        tuple(Term(*term) for term in left),
        tuple(Term(*term) for term in right),
        states,
    )
    # A pure state-energy relation can omit zero-reference free electrons.
    # A declared event, or an explicit electron equation, must balance them.
    require_charge = explicit_electrons or record.channel_scope != "energy_relation"
    if (
        not balance.elements_conserved
        or balance.isotope_conflicts
        or balance.isotope_unresolved
        or (require_charge and not balance.charge_conserved)
    ):
        return None
    coefficients: dict[StateKey, list[float]] = {}
    for side, sign in ((left, -1.0), (right, 1.0)):
        for state_id, n in side:
            if state_id != ELECTRON:
                key = physical_state_key(states[state_id])
                coefficients.setdefault(key, []).append(sign * n)
    return {key: v for key, xs in coefficients.items() if (v := stoichiometric_sum(xs))}


def _usable_state_relation(record: ReactionRecord, prop: Property | None) -> bool:
    if prop is None or prop.value is None or prop.definition != "products_minus_reactants":
        return False
    if not reaction_energy_definition_compatible(prop, "delta_e_eV"):
        return False
    state_ids = {state.id for state in record.states} | {ELECTRON}
    if any(key not in state_ids for side in record.equation_key[2:] for key, _ in side):
        return False
    return (
        record.equation_key[1] is None
        and energy_eV(prop.value, prop.unit) is not None
        and all(
            state.id == ELECTRON
            or (
                state.phase == "gas"
                and state.state.resolution == "resolved"
                and state.state.kind != "composition"
            )
            for state in record.states
        )
    )
