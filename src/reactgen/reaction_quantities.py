"""Lightweight reaction quantities from saved scientific records.

This module never acquires records or runs an external calculation engine.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from dataclasses import asdict, dataclass, field, replace
from functools import cached_property
from math import fsum, isclose, isfinite
from typing import cast

from reactgen.balance import conservation, mass_inventory
from reactgen.case import Conditions
from reactgen.chemistry import electron_state, parse_state_id
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest, owned_value
from reactgen.energy import (
    EnergyInput,
    EnergyRelation,
    EnergyRelations,
    ReviewSource,
    charge_pair_correspondences,
    charge_pair_source_states,
    endpoint_order_issue,
    signature,
)
from reactgen.evidence import (
    EvidenceCatalog,
    ReactionEvidence,
    StateEvidence,
    _state_matches,
    bound_molecular_participants,
    declared_molecular_states,
    reaction_record_candidate,
)
from reactgen.model import (
    DECLARED_COLLISION_MARGINS,
    ELECTRON,
    Assessment,
    CandidateSet,
    QuantityCalculation,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    StateKey,
    Term,
    binary_collision_partners,
    stoichiometric_sum,
)
from reactgen.numeric import DataUse
from reactgen.process import (
    ProcessMatch,
    checked_balance,
    conservation_assessment,
    directional_level_consistency,
    directional_level_orientation,
    equation_assessment,
    heavy_level_correspondence,
    internal_state_preserving_pairs,
    isotope_inventory_requirements,
)
from reactgen.qualification import (
    FORMATION_ENTHALPY,
    SCREENING_QUANTITIES,
    calculation_requirements,
    checked_use,
    declared_energy_range,
    energy_requirements,
    group_formation_offers,
    nasa_point_inputs,
    preferred_property_key,
    property_declarations_conflict,
    property_offers,
    quantity_series,
    screening_inputs,
    state_selection_requirement,
    thermal_representation_offer,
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
    channel_energy_offer,
    channel_energy_status,
    energy_declarations_agree,
    reaction_energy_definition_compatible,
    reaction_observable_offer,
    records_for_selection,
    selectable_state_record_id,
)
from reactgen.screening import (
    CollisionCondition,
    CompleteLevelGroup,
    ReactionEndpoints,
    calculation_reason,
    collision_calculations,
    endpoint_calculations,
    proton_transfer_calculations,
    resolve_collision,
)
from reactgen.selection import (
    DataSelection,
    QuantitySelection,
    ranked_candidates,
)
from reactgen.state_support import (
    VERDICT_FAIL,
    _state_identity_requirements,
    assess_state_consistency,
    assess_state_support,
)
from reactgen.structure import (
    StructureUnavailable,
    _chem,
    bind_physical_state,
    declared_ground_state,
    endpoint_structure_matches,
    named_adiabatic_structure_matches,
    physical_state_id,
    physical_state_key,
    same_fully_assigned_level,
    state_reference_id,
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
    calculations: dict[str, QuantityCalculation]
    claims: dict[str, Assessment]
    condition: CollisionCondition


def _source_state_declarations(
    records: Iterable[StateRecord | ReactionRecord],
) -> Iterator[StateCandidate]:
    """Read active original targets and named energy endpoints, without values."""
    for record in records:
        if record.status in {"rejected", "conflicting"}:
            continue
        yield from (record.candidate,) if isinstance(record, StateRecord) else record.states
        if isinstance(record, StateRecord):
            for name in ("ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"):
                prop = record.properties.get(name)
                if prop is not None and prop.related_state is not None:
                    related = parse_state_id(prop.related_state)
                    if related is not None:
                        yield related


def ground_role_context(
    states: Mapping[str, StateCandidate],
    declarations: Iterable[StateCandidate],
    records: Iterable[StateRecord | ReactionRecord],
    *,
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]],
    state_aliases: Mapping[str, str] | None = None,
) -> tuple[dict[str, StateCandidate], dict[str, StateCandidate]]:
    """Project model states and ground roles using existing source graph proofs.

    Live evaluation and archive validation share this recipe. It changes no
    declared ID, original record or candidate population. A value or ordinary
    charge pair cannot invent a ground role.
    """

    def explicit_point(identifier: str) -> bool:
        declared = parse_state_id(identifier)
        return (
            declared is not None
            and (declared.structure or "").startswith("smiles:")
            and same_fully_assigned_level(declared, declared)
        )

    # Global proposal names and record-local nominal names have different
    # scopes. Only an explicit complete point can share this graph binding.
    aliases = {
        source: target for source, target in (state_aliases or {}).items() if explicit_point(source)
    }
    for decisions in source_bindings.values():
        for source, decision in decisions.items():
            if decision["status"] == "bound" and explicit_point(source):
                aliases.setdefault(source, decision["target"])

    def bound(state: StateCandidate) -> StateCandidate:
        key = physical_state_key(state, aliases)
        return (
            replace(state, structure=key.structure) if state.structure != key.structure else state
        )

    declared = {state.id: state for state in declarations}
    declared.update((state.id, state) for state in _source_state_declarations(records))
    grounds = {
        name: bound(state)
        for name, state in declared.items()
        if state.state.kind == "ground"
        and any(
            target.composition == state.composition
            and target.phase == state.phase
            and abs(target.charge - state.charge) <= 1
            for target in states.values()
        )
    }
    model = {}
    for name, state in states.items():
        viewed = bound(state)
        model[name] = (
            replace(viewed, state=replace(viewed.state, kind="ground"))
            if declared_ground_state(viewed, grounds.values()) is not None
            else viewed
        )
    return model, grounds


@dataclass
class ReactionContext:
    """Owned scientific context shared by judgments and quantity requests.

    One instance belongs to one candidate set, immutable catalog and source
    policy. Conditions belong to the calculation that consumes these inputs.
    Point-independent qualification, roles and state support are prepared lazily.
    Endpoint energies are cached per reaction and source selection. Incident-point
    comparisons reuse those endpoints. The quantity owner publishes results and proposition
    consumers decide which claims to retain.
    """

    candidates: CandidateSet
    catalog: EvidenceCatalog
    selection: DataSelection | None
    states: Mapping[str, StateCandidate]
    evidence: dict[str, StateEvidence]
    groups: dict[str, CompleteLevelGroup]
    quantities: tuple[str, ...] = SCREENING_QUANTITIES
    endpoint_results: dict[str, ReactionEndpoints] = field(default_factory=dict, repr=False)
    collision_results: dict[tuple[str, str], EnergyResults] = field(
        default_factory=dict, repr=False
    )
    state_aliases: Mapping[str, str] | None = field(default=None, repr=False)
    retained_source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = field(
        default=None, repr=False
    )
    retained_charge_pairs: Mapping[str, Mapping] | None = field(default=None, repr=False)
    representation_checks: dict[str, Assessment] = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        for name in ("state_aliases", "retained_source_bindings", "retained_charge_pairs"):
            if (value := getattr(self, name)) is not None:
                setattr(self, name, owned_value(value))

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

    def endpoints(self, reaction: ReactionCandidate) -> ReactionEndpoints:
        """Calculate the state differences and exit constraint once for this source policy."""
        if reaction.id not in self.endpoint_results:
            prepared = self.full
            facts = self.facts[reaction.id]
            self.endpoint_results[reaction.id] = endpoint_calculations(
                reaction,
                self.candidates,
                prepared.values,
                prepared.relations,
                self.selection,
                prepared.alternatives,
                energy_states=prepared.ground_role_inputs[0],
                identity_requirements=_state_identity_requirements(prepared.support),
                property_issues=prepared.issues,
                state_assessments=prepared.support,
                level_transitions=facts.process.level_transitions,
                conservation=facts.conservation,
                complete_groups=prepared.supported_groups,
                internal_relations=prepared.internal_relations,
                ground_states=tuple(prepared.ground_declarations.values()),
                preserving_pairs=internal_state_preserving_pairs(
                    reaction, self.candidates.states, facts.process
                ),
            )
        return self.endpoint_results[reaction.id]

    def collision(self, reaction: ReactionCandidate, conditions: Conditions) -> EnergyResults:
        """Compare the selected incident energy with condition-independent endpoints."""
        from reactgen import yamlio

        key = (reaction.id, yamlio.dump(conditions.document(), sort_keys=True))
        if key not in self.collision_results:
            condition = self.incident_condition(reaction, conditions)
            calculations, claims = collision_calculations(
                reaction, self.endpoints(reaction), condition, self.candidates, self.full.support
            )
            self.collision_results[key] = EnergyResults(calculations, claims, condition)
        return self.collision_results[key]

    def incident_condition(
        self, reaction: ReactionCandidate, conditions: Conditions
    ) -> CollisionCondition:
        return resolve_collision(
            reaction,
            conditions,
            mass_inputs=lambda: (self.mass.values, self.mass.issues),
        )

    def event_consistency(self, reaction: ReactionCandidate) -> Assessment:
        """Bind a declared direction to this policy's qualified signed level gap.

        Static equation facts remain independent of data and evaluation order.
        A direction-dependent event use consumes the same gap as the consistency
        proposition; other quantities retain their own physical prerequisites.
        """
        facts = self.facts[reaction.id]
        if (
            facts.consistency.verdict != VERDICT_PASS
            or directional_level_orientation(reaction) is None
        ):
            return facts.consistency
        gap = (
            self.endpoints(reaction).calculations.get("level_gap_1_eV")
            if facts.process.level_transitions
            else None
        )
        return directional_level_consistency(
            reaction,
            self.candidates.states,
            facts.consistency,
            facts.process.level_transitions,
            gap,
        )

    @cached_property
    def verified_aliases(self) -> dict[str, str]:
        return dict(
            self.state_aliases
            if self.state_aliases is not None
            else {
                name: state.id
                for name, state in self.catalog.verified_state_aliases(self.states).items()
            }
        )

    @cached_property
    def related_aliases(self) -> dict[str, str]:
        aliases = self.verified_aliases
        point_targets = (
            self.point_targets if self.quantities and self.quantities != ("mass_amu",) else {}
        )
        return {
            name: identifier
            for name, identifier in aliases.items()
            if identifier in self.states and name not in self.states
        } | {
            name: identifier
            for name, identifier in point_targets.items()
            if identifier in self.states and name != identifier
        }

    @cached_property
    def values(self) -> dict[tuple[str, str], tuple[EnergyInput, ...]]:
        states, evidence = (
            (self.states, self.bound_evidence)
            if not self.quantities or self.quantities == ("mass_amu",)
            else self.ground_role_inputs
        )
        return screening_inputs(
            evidence,
            states,
            quantities=self.quantities,
            related_aliases=self.related_aliases,
        )

    @cached_property
    def alternatives(self) -> dict[tuple[str, str], tuple[EnergyInput, ...]]:
        states, evidence = (
            (self.states, self.bound_evidence)
            if not self.quantities or self.quantities == ("mass_amu",)
            else self.ground_role_inputs
        )
        return screening_inputs(
            evidence,
            states,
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
        return _screening_relations(
            self.catalog,
            self.ground_role_inputs[0],
            self.selection,
            source_bindings=self.source_bindings,
            charge_pairs=self.charge_pairs,
            ground_states=tuple(self.ground_declarations.values()),
        )

    @cached_property
    def internal_relations(self) -> EnergyRelations:
        return _screening_relations(
            self.catalog,
            self.ground_role_inputs[0],
            self.selection,
            source_bindings=self.source_bindings,
            charge_pairs=self.charge_pairs,
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            ground_states=tuple(self.ground_declarations.values()),
        )

    @cached_property
    def charge_pairs(self) -> Mapping[str, Mapping]:
        quantities = {
            calculation_record_reference(record): self.quantities
            for evidence in self.evidence.values()
            for record in (*evidence.records, *evidence.related_records)
        }
        return self.pairs_for_targets({}, source_quantities=quantities)

    @cached_property
    def bound_evidence(self) -> dict[str, StateEvidence]:
        return {
            name: replace(
                evidence, source_bindings=self.source_bindings, charge_pairs=self.charge_pairs
            )
            for name, evidence in self.evidence.items()
        }

    def pairs_for_targets(
        self,
        targets: Mapping[str, StateCandidate],
        *,
        source_quantities: Mapping[str, tuple[str, ...] | set[str]] | None = None,
    ) -> Mapping[str, Mapping]:
        if self.retained_charge_pairs is not None:
            return self.retained_charge_pairs
        states = charge_pair_source_states(
            dict(self.full.states) | dict(targets),
            self.catalog.state_records,
            source_quantities or {},
        )
        states, _ = self.role_context(states)
        return owned_value(charge_pair_correspondences(states))

    @cached_property
    def source_bindings(self) -> Mapping[str, Mapping[str, Mapping[str, str]]]:
        """Own every evaluated local molecular-source correspondence before selection."""
        return self._bindings_for_states(self.full.states)

    def bindings_for_targets(
        self, targets: Mapping[str, StateCandidate]
    ) -> Mapping[str, Mapping[str, Mapping[str, str]]]:
        """Include independent requests without adding their targets to exploration."""
        if targets.keys() <= self.full.states.keys():
            return self.source_bindings
        return self._bindings_for_states(dict(self.full.states) | dict(targets))

    def _bindings_for_states(
        self, states: Mapping[str, StateCandidate]
    ) -> Mapping[str, Mapping[str, Mapping[str, str]]]:
        if self.retained_source_bindings is not None:
            return self.retained_source_bindings
        representatives = {
            physical_state_id(state.id): state
            for state in states.values()
            if (state.structure or "").startswith("smiles:")
        }
        axes = {physical_state_key(state, {})[:-1] for state in states.values()}

        def target_scope(state: StateCandidate) -> bool:
            return physical_state_key(state, {})[:-1] in axes

        bindings = {}
        records: tuple[StateRecord | ReactionRecord, ...] = (
            *self.catalog.state_records,
            *self.catalog.reaction_records,
        )
        for record in records:
            declared = {
                name: state
                for name, state in declared_molecular_states(record).items()
                if target_scope(state)
            }
            if not declared:
                continue
            bindings[calculation_record_reference(record)] = {
                explicit.id: _molecular_binding_decision(
                    explicit,
                    _molecular_binding_target(record, name, explicit, representatives),
                    representatives,
                )
                for name, explicit in declared.items()
            }
        return owned_value(bindings)

    @cached_property
    def candidate_evidence(self) -> dict[str, StateEvidence]:
        return {name: self.evidence[name] for name in self.candidates.states}

    def role_context(
        self, states: Mapping[str, StateCandidate]
    ) -> tuple[dict[str, StateCandidate], dict[str, StateCandidate]]:
        return ground_role_context(
            states,
            (*self.catalog.state_definitions, *self.candidates.states.values()),
            (*self.catalog.state_records, *self.catalog.reaction_records),
            source_bindings=self.source_bindings,
            state_aliases=self.verified_aliases,
        )

    @cached_property
    def role_state_context(self) -> tuple[dict[str, StateCandidate], dict[str, StateCandidate]]:
        return self.role_context(self.states)

    @cached_property
    def relation_states(self) -> dict[str, StateCandidate]:
        """Use proved roles without adding reference states as reaction participants."""
        modeled = self.role_state_context[0]
        return {name: modeled[name] for name in self.candidates.states}

    @cached_property
    def ground_declarations(self) -> dict[str, StateCandidate]:
        """Preserve declared ground roles without adding candidate populations.

        Original source targets and named charge endpoints are declarations,
        independently of whether their numerical values can be used. Only a
        complete, proved point correspondence can transfer a ground role to a
        differently written candidate.
        """
        return self.role_state_context[1]

    @cached_property
    def point_targets(self) -> dict[str, str]:
        """Bind ground-role views to existing active complete-point targets.

        Source and model lookup IDs remain unchanged. Selection coordinates
        use the existing candidate representative of that proved point, never
        a new ground population or a generated comparison spelling.
        """
        targets = {}
        active = tuple(self.candidates.states.values())
        for name, state in self.ground_declarations.items():
            matching = (
                target
                for target in active
                if target.id == name
                or (
                    target.composition == state.composition
                    and target.charge == state.charge
                    and target.phase == state.phase
                    and same_fully_assigned_level(state, self.role_state_context[0][target.id])
                )
            )
            if (
                target := min(
                    matching,
                    key=lambda candidate: (candidate.state.kind != "ground", candidate.id),
                    default=None,
                )
            ) is not None:
                targets[name] = target.id
                targets[target.id] = target.id
                targets[state_reference_id(name)] = target.id
                targets[state_reference_id(target.id)] = target.id
        return targets

    @cached_property
    def ground_role_inputs(
        self,
    ) -> tuple[dict[str, StateCandidate], dict[str, StateEvidence]]:
        """Bind ground declarations for quantities, without candidate populations."""
        ground_states = self.ground_declarations
        evidence = dict(self.bound_evidence)
        for name, state in sorted(ground_states.items()):
            actual = self.point_targets.get(name) or self.verified_aliases.get(name)
            if actual is not None and actual in evidence:
                evidence[name] = evidence[actual]
                continue
            if name in evidence:
                continue
            evidence[name] = replace(
                self.catalog.state(state),
                selection=self.selection,
                target=name,
                source_bindings=self.source_bindings,
                charge_pairs=self.charge_pairs,
            )
        role_states = {
            name: state
            for name, state in self.states.items()
            if state.state.kind != "ground" or name in ground_states
        }
        return role_states | ground_states, evidence

    @cached_property
    def ground_roles(self) -> dict[str, StateCandidate]:
        states, _ = self.ground_role_inputs
        return {
            name: role
            for name, state in self.states.items()
            if (role := declared_ground_state(state, states.values())) is not None
        }

    @cached_property
    def support(self) -> dict[str, dict[str, Assessment]]:
        states, evidence = self.ground_role_inputs
        result = {}
        for name, state in self.states.items():
            representation = self.representation(state)
            result[name] = {"consistency": representation} | assess_state_support(
                state,
                states,
                evidence,
                self.related_aliases,
                ground_role=self.ground_roles.get(name),
                representation=representation,
            )
        return result

    def representation(self, state: StateCandidate) -> Assessment:
        """Reuse a state's structural check across evaluations of the same candidate set."""
        if state.id not in self.representation_checks:
            self.representation_checks[state.id] = assess_state_consistency(state)
        return self.representation_checks[state.id]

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
            self.candidates.states,
            self.catalog,
            member_ids=members,
            state_aliases=self.state_aliases,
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
            endpoint_results={},
            collision_results={},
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
) -> QuantityCalculation:
    """Evaluate the requested thermal quantity, including its physical prerequisites."""
    if conservation.verdict == "fail":
        return QuantityCalculation(
            "not_applicable", None, "eV", "reaction thermochemistry requires a conserved equation"
        )
    if requirements := isotope_inventory_requirements(conservation):
        return QuantityCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    if quantity == "delta_h_eV":
        return _formation_calculation(reaction, candidates, evidence)
    source_quantity = _STANDARD_GIBBS if quantity == "delta_g_eV" else quantity
    policy = selection.for_record_quantity(source_quantity, reaction.id) if selection else None
    model = (
        QuantityCalculation("unavailable", None, "eV", "NASA7 is outside the calculation method")
        if policy and policy.judge_by == "calculation"
        else _nasa_standard_calculation(
            reaction, candidates, evidence, conditions, source_quantity, policy
        )
    )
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
) -> QuantityCalculation | None:
    """Resolve one lightweight reaction quantity without executing judgment stages.

    State support and equation checks are physical prerequisites shared with the
    optional propositions. They do not add those propositions to the result.
    """
    quantity = request.quantity
    if (
        quantity == "state_energy_difference_eV"
        and request.definition == "products_minus_reactants"
        and inputs.selection is not None
    ):
        # This explicit definition uses the reference calculation, but its
        # source policy still belongs to its own complete query. Rebind only
        # that query's local context; the baseline's policy and cache stay owned.
        canonical = replace(request, definition=None)
        policy = inputs.selection.for_request(request)
        requests = tuple(
            (declared, selected)
            for declared, selected in inputs.selection.requests
            if declared.key != canonical.key
        )
        if policy is not None:
            requests += ((canonical, policy),)
        inputs = inputs.for_selection(replace(inputs.selection, requests=requests))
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
            inputs.selection.for_leaf(request) if inputs.selection else None,
            conservation_claim,
        )
    inputs = inputs.full
    if (
        quantity == "state_energy_difference_eV"
        and request.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
    ):
        return inputs.endpoints(reaction).internal_difference
    if quantity.startswith("proton_transfer_"):
        return proton_transfer_calculations(
            reaction,
            candidates,
            inputs.values,
            inputs.alternatives,
            conservation=conservation_claim,
        ).get(quantity)
    if quantity == "collision_energy_margin_eV" or quantity in DECLARED_COLLISION_MARGINS:
        return inputs.collision(reaction, conditions).calculations.get(quantity)
    return inputs.endpoints(reaction).calculations.get(quantity)


def resolved_internal_transfer_event(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> bool:
    """The resolved, isolated binary event accepted by the internal-transfer model."""
    return (
        reaction.family == "neutral"
        and reaction.surface is None
        and reaction.third_body is None
        and reaction.stabilization is None
        and binary_collision_partners(reaction.reactants) is not None
        and binary_collision_partners(reaction.products) is not None
        and all(
            (state := states.get(term.species)) is not None
            and state.phase == "gas"
            and state.state.scope in {"level", "term"}
            for term in reaction.reactants + reaction.products
        )
        and bool(heavy_level_correspondence(reaction, states))
    )


def internal_transfer_value(delta_e_eV: float, rate_m3_s: float) -> float | None:
    """L=-DeltaE*k for a non-upward event, excluding nonfinite/underflowed results.

    Source qualification, complete endpoint identity and coefficient units are
    checked by the caller; this arithmetic is shared with archive validation.
    """
    if delta_e_eV > 0 or rate_m3_s < 0:
        return None
    value = -delta_e_eV * rate_m3_s
    if not isfinite(value) or (value == 0 and delta_e_eV != 0 and rate_m3_s != 0):
        return None
    return value


def relaxation_energy_transfer(
    reaction: ReactionCandidate,
    context: ReactionContext,
    endpoint: QuantityCalculation,
    rate: DataUse,
    *,
    input_requests: tuple[DataRequest, ...],
) -> QuantityCalculation:
    """L=-DeltaE*k for an explicitly requested isolated nonradiative binary event.

    L is energy entering the total relative translational motion per event-rate
    density, not one species' heating. The endpoint's complete request owns the
    full internal-state definition. Mode and band-origin offsets alone cannot
    satisfy that request.
    """
    unit = "eV*m3/s"
    operation = "isolated_binary_nonradiative_internal_transfer"
    inputs = tuple({"request_key": request.key} for request in input_requests)

    def failure(reason: str, requirements: tuple[Requirement, ...]) -> QuantityCalculation:
        return QuantityCalculation(
            "unavailable",
            None,
            unit,
            reason,
            requirements,
            inputs=inputs,
            operation=operation,
            dependencies=input_requests,
        )

    if not resolved_internal_transfer_event(reaction, context.candidates.states):
        reason = "the isolated nonradiative model requires a resolved binary internal-state event"
        return failure(
            reason,
            (Requirement("external_models", reaction.id, "resolved_relaxation_event", reason),),
        )
    requirements = tuple(dict.fromkeys((*endpoint.requirements, *rate.requirements)))
    if endpoint.status != "computed" or rate.status != "coefficient":
        reason = (
            "a complete endpoint difference and a directly usable binary reaction "
            "coefficient are required"
        )
        return failure(reason, requirements)
    if not any(
        request.quantity == "state_energy_difference_eV"
        and request.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
        for request in input_requests
    ):
        reason = (
            "obtain the total internal-state difference for this event; "
            "a reference-point or component offset is a different request"
        )
        return failure(
            reason,
            (
                Requirement(
                    "source_information",
                    reaction.id,
                    "complete_internal_endpoint_difference",
                    reason,
                    data_request=DataRequest(
                        reaction.id,
                        "state_energy_difference_eV",
                        definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                    ),
                ),
            ),
        )
    if rate.kind != "rate_coefficient" or rate.unit != "m3/s" or rate.value is None:
        reason = "the energy-transfer model requires a binary event coefficient in m3/s"
        return failure(
            reason,
            (Requirement("external_models", reaction.id, "binary_event_coefficient", reason),),
        )
    if endpoint.value is None or endpoint.value > 0:
        reason = "a relaxation event must have a non-positive complete internal energy change"
        return failure(
            reason,
            (Requirement("source_review", reaction.id, "relaxation_energy_direction", reason),),
        )
    value = internal_transfer_value(endpoint.value, rate.value)
    if value is None:
        reason = "the energy-transfer arithmetic is outside its finite numerical range"
        return failure(
            reason,
            (Requirement("external_models", reaction.id, "numerical_evaluation_range", reason),),
        )
    return QuantityCalculation(
        "computed",
        value,
        unit,
        "L=-DeltaE_internal*k for the specified isolated, binary, nonradiative event; "
        "positive L enters total relative translational motion; no species temperature evolution",
        inputs=inputs,
        operation=operation,
        dependencies=input_requests,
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
    *,
    temperature: float | None = None,
    pressure: float | None = None,
) -> tuple[dict, ...]:
    inputs = []
    for state, coefficient in net_stoichiometry(reaction).items():
        if state == ELECTRON:
            inputs.append(
                {"constant": "retained_electron_enthalpy_convention", "coefficient": coefficient}
            )
        elif (record := sources.get((state, quantity))) is not None:
            if quantity == FORMATION_ENTHALPY:
                formation = record.properties[quantity].formation_reference
                reference = asdict(formation) if formation is not None else {}
            else:
                reference = {"temperature_K": temperature, "standard_pressure_Pa": pressure}
            inputs.append(
                {
                    "source_request": DataRequest(
                        state,
                        quantity,
                        reference={k: v for k, v in reference.items() if v is not None},
                    ).document(),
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
) -> QuantityCalculation:
    if reaction.surface is not None:
        requirements = _surface_thermal_requirement(reaction)
        return QuantityCalculation(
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
        return QuantityCalculation(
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
            "use data.selection.targets to select participant records at a common reference",
        )
        return QuantityCalculation(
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
    return QuantityCalculation(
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
) -> QuantityCalculation:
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
    return QuantityCalculation(
        "unavailable", None, "eV", calculation_reason(requirements), requirements
    )


def _formation_difference(
    reaction: ReactionCandidate,
    species: dict[str, StateRecord],
    reference: FormationReference | None,
) -> QuantityCalculation:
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
        return QuantityCalculation(
            "unavailable", None, "eV", calculation_reason(requirements), requirements
        )
    reference_conditions: dict[str, float] = {}
    if reference is not None:
        if reference.temperature_K is not None:
            reference_conditions["delta_h_reference_temperature_K"] = reference.temperature_K
        if reference.standard_pressure_Pa is not None:
            reference_conditions["delta_h_standard_pressure_Pa"] = reference.standard_pressure_Pa
    return QuantityCalculation(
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
    policy: QuantitySelection | None,
) -> QuantityCalculation:
    coefficients = net_stoichiometry(reaction)
    gibbs = quantity == _STANDARD_GIBBS
    name = "Gibbs energy" if gibbs else "enthalpy"
    operation = "NASA7_standard_gibbs_difference" if gibbs else "NASA7_standard_enthalpy_difference"
    if reaction.surface is None and any(
        term.species == ELECTRON for term in (*reaction.reactants, *reaction.products)
    ):
        reason = "standard NASA7 thermal gas ground-state calculations exclude electron channels"
        return QuantityCalculation("unavailable", None, "eV", reason)
    temperature = conditions.gas_temperature_K
    requested_pressure = conditions.thermochemistry_standard_pressure_Pa
    species, status, requirements = _nasa_inputs(
        reaction, candidates, evidence, temperature, requested_pressure, gibbs=gibbs, policy=policy
    )
    if not coefficients and not requirements:
        return QuantityCalculation(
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
        return QuantityCalculation(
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
        return QuantityCalculation(
            "computed",
            value,
            "eV",
            f"NASA7 standard reaction {name} at the retained temperature and reference pressure; "
            "channel occurrence and kinetics are undetermined",
            conditions=queries,
            inputs=_thermal_input_trace(
                reaction,
                sources,
                "thermochemical_model",
                temperature=temperature,
                pressure=pressure,
            ),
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
    return QuantityCalculation(
        "unavailable", None, "eV", calculation_reason(requirements), requirements, queries
    )


def equilibrium_from_gibbs(
    reaction: ReactionCandidate, gibbs: QuantityCalculation, gibbs_request: DataRequest
) -> QuantityCalculation:
    density_power = fsum(net_stoichiometry(reaction).values())
    unit = "dimensionless" if density_power == 0 else f"m{-3 * density_power:g}"
    conditions = dict(gibbs.conditions) | {"equilibrium_constant_density_power": density_power}
    inputs = ({"request_key": gibbs_request.key, "coefficient": 1.0},)
    operation = "number_density_equilibrium_from_standard_gibbs"
    if gibbs.value is None:
        return QuantityCalculation(
            gibbs.status,
            None,
            unit,
            gibbs.reason,
            gibbs.requirements,
            conditions,
            inputs=inputs,
            operation=operation,
            dependencies=(gibbs_request,),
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
        return QuantityCalculation(
            "computed",
            value,
            unit,
            "ideal-gas number-density equilibrium ratio from the standard Gibbs energy; "
            "a reversible channel and reverse rate coefficient are undetermined",
            conditions=conditions,
            inputs=inputs,
            operation=operation,
            dependencies=(gibbs_request,),
        )
    requirements = (
        Requirement(
            "external_models",
            reaction.id,
            "equilibrium_constant_number_density.numerical_range",
            "the thermal arithmetic cannot represent a finite equilibrium ratio for this reference",
        ),
    )
    return QuantityCalculation(
        "unavailable",
        None,
        unit,
        calculation_reason(requirements),
        requirements,
        conditions,
        inputs=inputs,
        operation=operation,
        dependencies=(gibbs_request,),
    )


def _select_standard_reaction_quantity(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    conditions: Conditions,
    quantity: str,
    model: QuantityCalculation,
    selection: DataSelection | None,
    *,
    model_sources: tuple[tuple[str, str | None, str | None], ...],
) -> QuantityCalculation:
    policy = selection.for_record_quantity(quantity, reaction.id) if selection is not None else None
    if model.value is not None and not model.conditions and not (policy and policy.judge_by):
        return model  # A cancelling equation has no reference dependence to select.
    rules = policy.source_policy if policy and policy.judge_by != "calculation" else None
    fixed_record = rules is not None and rules.record is not None
    hard_selection = fixed_record or (policy is not None and policy.mode == "only")
    temperature = conditions.gas_temperature_K
    pressure = conditions.thermochemistry_standard_pressure_Pa
    if pressure is None and not fixed_record:
        pressure = model.conditions.get("standard_pressure_Pa") or model.conditions.get(
            "delta_h_standard_reference_pressure_Pa"
        )
    offers = _standard_reaction_offers(reaction, evidence, quantity, policy)
    if not offers and not hard_selection and not (policy and policy.judge_by):
        return _standard_model_result(reaction, evidence, quantity, policy, model)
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
    if policy and policy.judge_by:
        return _standard_method_value(reaction.id, quantity, model, at_point, policy, model_sources)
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


def _standard_model_result(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    quantity: str,
    policy: QuantitySelection | None,
    model: QuantityCalculation,
) -> QuantityCalculation:
    issues = calculation_requirements(
        (
            record
            for record in evidence.observable_records
            if record.process == reaction.process and record.stabilization == reaction.stabilization
        ),
        quantity,
        policy,
    )
    if model.value is None and issues:
        requirements = tuple(dict.fromkeys((*model.requirements, *issues)))
        return replace(model, reason=calculation_reason(requirements), requirements=requirements)
    return model


def _standard_method_value(
    reaction_id: str,
    quantity: str,
    model: QuantityCalculation,
    at_point: list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]],
    policy: QuantitySelection,
    model_sources: tuple[tuple[str, str | None, str | None], ...],
) -> QuantityCalculation:
    # NASA7 and scientific databases belong to the reference route, even
    # when their tabulations were derived theoretically. A requested engine
    # result must be an eligible archive for this particular observable.
    references = [
        item for item in at_point if policy.record_method(item[0], quantity) == "reference"
    ]
    if policy.judge_by != "calculation":
        source = policy.reference_selection
        references, prefer_direct = _select_standard_offers(
            references, source, model_sources=model_sources
        )
        if source and (source.record or source.mode == "only") and prefer_direct:
            model = _standard_quantity_unavailable(
                reaction_id,
                quantity,
                "the thermal model does not satisfy the selected reference source",
                responsibility="source_selection",
            )
        if model.value is not None and not model.inputs:
            if any(item.value != 0 for _, item, _ in references):
                return _standard_quantity_unavailable(
                    reaction_id,
                    quantity,
                    "the declaration contradicts exact state cancellation",
                    responsibility="source_review",
                )
            model = _standard_quantity_unavailable(
                reaction_id,
                quantity,
                "exact state cancellation provides no source record",
                responsibility="source_information",
            )
        reference = (
            _compare_standard_reaction_offers(
                reaction_id, quantity, model, references, prefer_direct
            )
            if references
            else model
        )
        if reference.value is not None or policy.judge_by == "reference":
            return reference
    computed = [
        item for item in at_point if policy.record_method(item[0], quantity) == "calculation"
    ]
    if computed:
        return _compare_standard_reaction_offers(reaction_id, quantity, model, computed, True)
    return _standard_quantity_unavailable(
        reaction_id,
        quantity,
        "no qualified calculation for this reaction and reference",
        responsibility="source_information",
    )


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
            prop := reaction_observable_offer(
                record, quantity, allow_checked_calculation=checked_use(policy)
            )
        )
        is not None
        and (policy is None or policy.accepts_record(record, quantity))
        and isinstance(reference := prop.reaction_conditions, StandardReactionConditions)
    ]


def _standard_model_sources(
    model: QuantityCalculation, evidence: dict[str, StateEvidence]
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
            ranked_candidates(
                (
                    (offer, policy.rank(*axes(offer[1])))
                    for offer in offers
                    if policy.allows(*axes(offer[1]))
                ),
                prefer=False,
            ),
            policy.route_rank(model_sources) is None,
        )
    if len({reference.standard_pressure_Pa for _, _, reference in offers}) != 1:
        return offers, False
    chosen = ranked_candidates(
        ((offer, policy.rank(*axes(offer[1]))) for offer in offers), prefer=True
    )
    best = policy.rank(*axes(chosen[0][1]))
    model_rank = policy.route_rank(model_sources)
    if model_rank is not None and model_rank < best:
        return [], False
    if best == policy.rank("", None, None):
        return offers, False
    return (
        chosen,
        model_rank is None or best < model_rank,
    )


def _compare_standard_reaction_offers(
    reaction_id: str,
    quantity: str,
    model: QuantityCalculation,
    offers: list[tuple[ReactionRecord, ReactionObservable, StandardReactionConditions]],
    preferred: bool,
) -> QuantityCalculation:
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
) -> QuantityCalculation:
    return QuantityCalculation(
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


def _thermal_alternative(result: QuantityCalculation) -> dict:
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
) -> QuantityCalculation:
    return QuantityCalculation(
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
    policy: QuantitySelection | None,
) -> tuple[dict[str, StateRecord], str, tuple[Requirement, ...]]:
    """Select complete reference sets before comparing point contributions."""
    if reaction.surface is not None:
        return {}, "unavailable", _surface_thermal_requirement(reaction)
    requirements: list[Requirement] = []
    offers: dict[str, list[tuple[StateRecord, Thermo]]] = {}
    rules = policy.source_policy if policy else None
    contributors = net_stoichiometry(reaction)
    targets = tuple(contributors) or tuple(
        sorted({term.species for term in (*reaction.reactants, *reaction.products)})
    )
    for state_id in targets:
        state = candidates.states[state_id]
        if (
            state.phase != "gas"
            or state.state.kind != "ground"
            or state.state.scope not in {"level", "term"}
            or state.identity_scope != "state"
        ):
            unresolved = state.phase == "unknown" or state.state.scope == "hypothesis"
            requirements.append(
                Requirement(
                    "identity" if unresolved else "external_models",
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
        offers[state_id], missing = _nasa_contribution_offers(matched, state_id, policy)
        requirements.extend(missing)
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
        reaction.id,
        evidence,
        offers,
        common_pressures,
        temperature_K,
        gibbs=gibbs,
        reaction_sources=rules,
    )


def _nasa_contribution_offers(
    evidence: StateEvidence, state_id: str, policy: QuantitySelection | None
) -> tuple[list[tuple[StateRecord, Thermo]], tuple[Requirement, ...]]:
    declarations = thermo_declarations(evidence)
    qualified = [
        (record, thermo)
        for record, thermo in declarations
        if thermal_representation_offer(record) is not None
    ]
    if not qualified:
        return [], _missing_thermal_model_requirements(evidence, state_id, declarations)
    if not policy:
        return qualified, ()
    allowed = [
        (record, thermo)
        for record, thermo in qualified
        if policy.accepts_reference_source(thermo.provenance.provider, thermo.provenance.collection)
    ]
    if not allowed:
        return [], (
            Requirement(
                "source_selection",
                state_id,
                "thermochemical_model",
                "no qualified NASA7 contribution satisfies the reaction source selection",
            ),
        )
    rules = policy.source_policy
    # An excluded model can explain an alternative. The reaction checks the
    # complete route's provenance before accepting any computed point.
    return [
        (record, thermo)
        for record, thermo in allowed
        if not rules
        or rules.allows("calculated", thermo.provenance.provider, thermo.provenance.collection)
    ] or allowed, ()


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
    if value is None or value.value is None:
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
            state.state.scope not in {"term", "group"}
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
    state_aliases: Mapping[str, str] | None = None,
) -> dict[str, StateCandidate]:
    """Resolve catalog ground references for the charge/level cycles independently of search."""
    participants: dict[tuple[tuple[str, int], ...], list[tuple[StateKey, StateCandidate]]] = {}
    for state in states.values():
        if state.phase == "gas" and state.state.scope in {"level", "term"}:
            key = physical_state_key(state)
            participants.setdefault(key.composition, []).append((key, state))
    represented = {key for group in participants.values() for key, _ in group}
    references: dict[str, StateCandidate] = {}

    def relevant_reference(state: StateCandidate) -> bool:
        return (member_ids is not None and state.id in member_ids) or any(
            min(0, particle.charge) <= state.charge <= max(0, particle.charge)
            for _, particle in participants.get(tuple(sorted(state.composition.items())), ())
        )

    declared = catalog.declared_states(
        structural_context=states.values(), state_filter=relevant_reference
    )
    aliases = (
        {
            name: states[target]
            for name, target in state_aliases.items()
            if target in states and name not in states
        }
        if state_aliases is not None
        else {
            name: state
            for name, state in catalog.verified_state_aliases(
                state.id for state in (*states.values(), *declared)
            ).items()
            if name not in states
        }
    )
    for offered in declared:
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
            or state.state.scope not in {"level", "term"}
        ):
            continue
        key = physical_state_key(state)
        comparison = (key, offered.key) if offered.id in aliases else (key,)
        if key in represented or not any(
            min(0, participant.charge) <= state.charge <= max(0, participant.charge)
            and (
                any(endpoint_structure_matches(participant, related) for related in comparison)
                or named_adiabatic_structure_matches(particle, state)
            )
            for participant, particle in participants.get(key.composition, ())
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
                "choose a qualified nominal mass or relax data.selection",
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


def _molecular_binding_target(
    record: StateRecord | ReactionRecord,
    name: str,
    explicit: StateCandidate,
    representatives: Mapping[str, StateCandidate],
) -> StateCandidate | None:
    """Bind source and original-calculation targets through the same identity owner."""
    possible = tuple(
        target
        for target in representatives.values()
        if physical_state_key(target, {})[:-1] == physical_state_key(explicit, {})[:-1]
    )
    if not possible or assess_state_consistency(explicit).verdict == VERDICT_FAIL:
        return None
    for target in sorted(possible, key=lambda state: state.id):
        if assess_state_consistency(target).verdict == VERDICT_FAIL:
            continue
        matches = (
            _state_matches(target, record, exact=True)
            if isinstance(record, StateRecord) and name == record.candidate.id
            else physical_state_key(target) == physical_state_key(explicit)
        )
        if matches:
            return target
    return None


def _molecular_binding_decision(
    source: StateCandidate,
    target: StateCandidate | None,
    representatives: Mapping[str, StateCandidate],
) -> dict[str, str]:
    if target is not None:
        return {"status": "bound", "target": target.id}
    potential = any(
        physical_state_key(state, {})[:-1] == physical_state_key(source, {})[:-1]
        and mass_inventory(state) == mass_inventory(source)
        for state in representatives.values()
    )
    if potential:
        try:
            _chem()
        except StructureUnavailable:
            return {"status": "unresolved", "reason": "graph_unavailable"}
    return {"status": "unbound"}


def _screening_relations(
    catalog: EvidenceCatalog,
    states: Mapping[str, StateCandidate],
    selection: DataSelection | None = None,
    *,
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = None,
    charge_pairs: Mapping[str, Mapping] | None = None,
    definition: str = "products_minus_reactants",
    ground_states: tuple[StateCandidate, ...] = (),
) -> EnergyRelations:
    relations = []
    rejected = []
    review_sources: dict[str, ReviewSource] = {}
    representatives = {
        physical_state_id(state.id): state
        for state in states.values()
        if (state.structure or "").startswith("smiles:")
    }
    offered = tuple(
        record
        for record in catalog.reaction_records
        if _usable_state_relation(record, record.energy_properties.get("delta_e_eV"), definition)
        and channel_energy_status(record, "delta_e_eV") not in {"rejected", "conflicting"}
    )
    for record in _connected_energy_records(offered, states):
        record = ReactionEvidence(records=(record,), source_bindings=source_bindings).records[0]
        prop = record.energy_properties["delta_e_eV"]
        original = {state.id: state for state in record.states}
        bound = bound_molecular_participants(
            record,
            representatives,
            saved_bindings=source_bindings.get(calculation_record_reference(record), {})
            if source_bindings is not None
            else None,
        )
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
            selection.for_request(
                DataRequest(
                    reaction_record_candidate(record).id,
                    "state_energy_difference_eV",
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE
                    if definition == TOTAL_INTERNAL_STATE_DIFFERENCE
                    else None,
                )
            )
            if selection
            else None
        )
        if policy and not policy.accepts_record(record, "delta_e_eV"):
            continue
        source = _qualified_relation_input(record, prop, value, policy)
        for view in views:
            if (vector := _screening_relation_vector(record, view)) is None:
                continue
            issue = endpoint_order_issue(
                vector,
                value,
                ground_states=(*ground_states, *record.states),
                definition=definition,
            )
            if source is None:
                ref = calculation_record_reference(record)
                axes = prop.method, prop.provenance.provider, prop.provenance.collection
                review_sources[ref] = (record.id, axes)
                reason = issue or "review the supplied 0 K products-minus-reactants energy"
                calculation = calculation_requirements((record,), "delta_e_eV", policy)
                rejected.append(
                    (
                        signature(vector),
                        calculation[0]
                        if calculation and not issue
                        else Requirement("source_review", ref, "delta_e_eV", reason),
                    )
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
        charge_pairs=charge_pairs,
    )


def _connected_energy_records(
    records: tuple[ReactionRecord, ...], states: Mapping[str, StateCandidate]
) -> tuple[ReactionRecord, ...]:
    """Select the potentially connected energy system before graph interpretation.

    Graph spellings are deliberately ignored at this coarse boundary so aliases
    cannot disconnect a useful cycle. Free electrons and exact spectators have
    zero state-energy coefficients and do not connect independent systems.
    """
    axes: list[set[tuple]] = []
    waiting: dict[tuple, list[int]] = {}
    for index, record in enumerate(records):
        coefficients: dict[str, list[float]] = {}
        for side, sign in ((record.equation_key[2], -1.0), (record.equation_key[3], 1.0)):
            for name, count in side:
                if name != ELECTRON:
                    coefficients.setdefault(name, []).append(sign * count)
        active = {name for name, values in coefficients.items() if stoichiometric_sum(values)}
        record_axes = {
            physical_state_key(state, {})[:-1] for state in record.states if state.id in active
        }
        axes.append(record_axes)
        for key in record_axes:
            waiting.setdefault(key, []).append(index)
    pending = [
        physical_state_key(state, {})[:-1] for state in states.values() if state.id != ELECTRON
    ]
    selected = set()
    while pending:
        for index in waiting.pop(pending.pop(), ()):
            if index not in selected:
                selected.add(index)
                pending.extend(axes[index])
    return tuple(record for index, record in enumerate(records) if index in selected)


def _qualified_relation_input(
    record: ReactionRecord, prop: Property, value: float, policy: QuantitySelection | None = None
) -> EnergyInput | None:
    if (
        channel_energy_offer(record, "delta_e_eV", allow_checked_calculation=checked_use(policy))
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


def _usable_state_relation(record: ReactionRecord, prop: Property | None, definition: str) -> bool:
    if prop is None or prop.value is None or prop.definition != definition:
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
                and state.state.scope in {"level", "term"}
                and state.identity_scope != "composition"
            )
            for state in record.states
        )
    )
