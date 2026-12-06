"""Explicit propositions about candidate equations, evidence, and energy.

Numerical-data use is a separate result: unusable data never deny a reaction.
An energy value alone is not a positive feasibility judgement.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from itertools import product
from math import isclose, isfinite
from types import MappingProxyType
from typing import TYPE_CHECKING

from reactgen.case import DEFAULT_SCREENING_LAYERS, Conditions, Screening
from reactgen.chemistry import (
    candidate_state,
    parse_equation,
)
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.energy import (
    COMPLETE_RELATION_CONFLICT,
    charge_pair_requires_name,
    endpoint_order_issue,
    ordinary_charge_partner,
    physical_coefficients,
)
from reactgen.evidence import (
    EvidenceCatalog,
    ReactionEvidence,
    StateEvidence,
)
from reactgen.model import (
    ELECTRON,
    Assessment,
    CandidateSet,
    QuantityCalculation,
    ReactionCandidate,
    Requirement,
    ScientificRecordReference,
    StateCandidate,
    participant_support_verdict,
    quantity_availability_verdict,
)
from reactgen.numeric import DataUse
from reactgen.process import (
    ProcessMatch,
    directional_level_orientation,
)
from reactgen.propositions import (
    CHARGE_DEFECT_PROCESSES,
    energy_relation,
    reaction_proposition,
    standard_thermal_quantities,
)
from reactgen.qualification import (
    FORMATION_ENTHALPY,
    SCREENING_QUANTITIES,
    checked_use,
    competing_reaction_records,
    energy_numeric_requirement,
    energy_requirements,
    paired_property_evidence,
    preferred_property_key,
    preferred_thermo_key,
    property_choices,
    property_declarations_conflict,
    property_offers,
    reaction_quantity_offers,
    state_selection_requirement,
    thermal_representation_offer,
    thermo_offers,
    thermo_physical_key,
    usable_property_records,
    validate_fixed_state_records,
)
from reactgen.reaction_quantities import (
    ReactionContext,
    _complete_level_groups,
    _formation_group_record,
    _formation_property_groups,
    _screening_reference_states,
    _selected_eV_value,
)
from reactgen.records import (
    Property,
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    channel_energy_offer,
    channel_energy_status,
    energy_declarations_agree,
    energy_properties_equivalent,
    property_energy_bounds,
    property_use_policy_allows,
    reaction_energy_definition_compatible,
    review_scope_covers,
    scientific_reaction_content,
    selectable_state_record_id,
    zero_kelvin_reference_compatible,
)
from reactgen.screening import (
    CollisionCondition,
    CompleteLevelGroup,
    calculation_reason,
)
from reactgen.selection import (
    DataSelection,
    QuantitySelection,
)
from reactgen.state_support import (
    _bounds_from_offers,
    _electron_binding_support,
)
from reactgen.structure import (
    endpoint_structure_matches,
    physical_equation_key,
    physical_state_id,
    physical_state_key,
)
from reactgen.thermo import (
    net_stoichiometry,
)
from reactgen.transformations import bind_transformation_states
from reactgen.units import energy_eV

if TYPE_CHECKING:
    from reactgen.quantities import QuantityResult

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict, not a credential
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"
VERDICT_NA = "not_applicable"


@dataclass
class Evaluation:
    state_assessments: dict[str, dict[str, Assessment]]
    reaction_assessments: dict[str, dict[str, Assessment]]
    state_evidence: dict[str, StateEvidence]
    reaction_evidence: dict[str, ReactionEvidence]
    conditions: Conditions
    reaction_context: ReactionContext = field(repr=False)
    calculation_sources: dict[str, ReactionRecord] = field(default_factory=dict)
    referenced_state_records: dict[str, tuple[StateRecord, ...]] = field(default_factory=dict)
    calculation_reference_state_ids: tuple[str, ...] = ()
    complete_level_groups: dict[str, CompleteLevelGroup] = field(default_factory=dict)
    _quantity_results: dict[str, QuantityResult] = field(
        default_factory=dict, init=False, repr=False
    )
    stage_quantity_keys: dict[str, set[str]] = field(default_factory=dict, init=False, repr=False)
    _active_stage: str | None = field(default=None, init=False, repr=False)
    quantity_source_index: dict[str, StateRecord | ReactionRecord] | None = field(
        default=None, repr=False
    )
    data_selection: DataSelection | None = None

    def record_stage_request(self, request: DataRequest) -> None:
        """Retain requests issued by the currently evaluated physical stage."""
        if self._active_stage is not None:
            self.stage_quantity_keys.setdefault(self._active_stage, set()).add(request.key)

    def energy_relation(
        self, reaction: ReactionCandidate, *, collision: CollisionCondition | None = None
    ) -> Assessment:
        """Use the same proved state and charge-pair bindings as the endpoint calculation."""
        context = self.reaction_context.full
        facts = context.facts[reaction.id]
        claim, _ = assess_energy_relation(
            reaction,
            context.relation_states,
            context.ground_role_inputs[1],
            self.reaction_evidence[reaction.id],
            conservation=facts.conservation,
            process=facts.process,
            related_aliases=context.related_aliases,
            collision=collision,
        )
        return claim

    @property
    def quantity_results(self) -> Mapping[str, QuantityResult]:
        """Read-only view of results published by the quantity resolver."""
        return MappingProxyType(self._quantity_results)


def evaluate(
    candidates: CandidateSet,
    catalog: EvidenceCatalog,
    conditions: Conditions,
    selection: DataSelection | None = None,
    *,
    layers: tuple[str, ...] = DEFAULT_SCREENING_LAYERS,
    pending_selection_targets: bool = False,
) -> Evaluation:
    """Run mandatory representation/equation checks and the selected assessment stages."""
    if selection is not None and not isinstance(selection, DataSelection):
        raise ValueError("selection must be a validated DataSelection")
    layers = Screening(layers=layers).layers
    groups = _complete_level_groups(candidates.states, catalog)
    references = _screening_reference_states(
        candidates.states,
        catalog,
        member_ids={member for group in groups.values() for member in group.members}
        if {"energy", "collision"}.intersection(layers)
        else set(),
    )
    if selection is not None:
        selection.validate_targets(
            candidates.states,
            candidates.reactions,
            reference_states=references,
            allow_unresolved=pending_selection_targets,
        )
    catalog.validate_targets(candidates)
    state_evidence = {
        state_id: replace(catalog.state(state), selection=selection, target=state_id)
        for state_id, state in candidates.states.items()
    }
    reference_evidence = {
        state_id: replace(catalog.state(state), selection=selection, target=state_id)
        for state_id, state in references.items()
    }
    energy_states = candidates.states | references
    energy_evidence = state_evidence | reference_evidence
    if selection is not None:
        validate_fixed_state_records(selection, energy_evidence)
    inputs = ReactionContext(
        candidates,
        catalog,
        selection,
        energy_states,
        energy_evidence,
        groups,
    )
    state_assessments = {
        state_id: {"consistency": inputs.representation(state)}
        for state_id, state in candidates.states.items()
    }
    reactions = [
        _prepare_reaction(reaction, catalog, selection, inputs)
        for reaction in candidates.reactions.values()
    ]
    directions = [
        item
        for item in reactions
        if item.assessments["consistency"].verdict == VERDICT_PASS
        and directional_level_orientation(item.reaction) is not None
    ]
    inputs.quantities = (
        SCREENING_QUANTITIES
        if directions or {"energy", "collision"}.intersection(layers)
        else ("mass_amu",)
    )
    result = Evaluation(
        state_assessments,
        {item.reaction.id: item.assessments for item in reactions},
        state_evidence,
        {item.reaction.id: item.evidence for item in reactions},
        complete_level_groups=groups,
        conditions=conditions,
        data_selection=selection,
        reaction_context=inputs,
    )
    context = _AssessmentContext(
        candidates,
        catalog,
        conditions,
        state_evidence,
        state_assessments,
        inputs,
        result,
    )
    stages = {
        "state": context.evaluate_state_support,
        "thermochemistry": context.evaluate_thermochemistry,
        "rate_coefficient": context.evaluate_rate_coefficient,
        "cross_section": context.evaluate_cross_section,
        "energy": context.evaluate_energy,
        "collision": context.evaluate_collision_energy,
        "reaction_evidence": context.evaluate_reaction_evidence,
    }
    for layer in layers:
        result._active_stage = layer
        stages[layer](reactions)
    result._active_stage = None
    context.check_level_directions(directions, energy_evaluated="energy" in layers)
    from reactgen.quantities import available_state_properties

    available_state_properties(result)
    requested_references = (
        reference_evidence.keys() & (selection.target_quantities() if selection else {}).keys()
    )
    reaction_sources, state_sources = _calculation_declarations(
        tuple(
            outcome.payload
            for outcome in result.quantity_results.values()
            if isinstance(outcome.payload, QuantityCalculation)
        ),
        catalog.reaction_records,
        reference_evidence,
        state_assessments,
        requested_references,
    )
    result.calculation_sources.update(reaction_sources)
    result.referenced_state_records.update(state_sources)
    result.calculation_reference_state_ids = tuple(
        sorted(result.referenced_state_records.keys() | requested_references)
    )
    return result


@dataclass
class _ReactionEvaluation:
    reaction: ReactionCandidate
    evidence: ReactionEvidence
    process: ProcessMatch
    assessments: dict[str, Assessment]


def _prepare_reaction(
    reaction: ReactionCandidate,
    catalog: EvidenceCatalog,
    selection: DataSelection | None,
    inputs: ReactionContext,
) -> _ReactionEvaluation:
    facts = inputs.facts[reaction.id]
    return _ReactionEvaluation(
        reaction,
        replace(
            catalog.reaction(reaction, candidates=inputs.candidates),
            selection=selection,
            target=reaction.id,
        ),
        facts.process,
        {"consistency": facts.consistency, "conservation": facts.conservation},
    )


@dataclass
class _AssessmentContext:
    candidates: CandidateSet
    catalog: EvidenceCatalog
    conditions: Conditions
    state_evidence: dict[str, StateEvidence]
    state_assessments: dict[str, dict[str, Assessment]]
    inputs: ReactionContext
    evaluation: Evaluation

    def evaluate_state_support(self, reactions: list[_ReactionEvaluation]) -> None:
        support = self.inputs.full.support
        for state_id in self.candidates.states:
            self.state_assessments[state_id].update(support[state_id])
        for item in reactions:
            item.assessments["state"] = assess_reaction_states(
                item.reaction, self.state_assessments
            )
            item.assessments["identity"] = _participant_state_claim(
                item.reaction,
                self.state_assessments,
                "identity",
                "participant_state_identity",
                "Identification of each participant's declared state domain; "
                "existence and binding are separate.",
            )
            item.assessments["electron_binding"] = _participant_state_claim(
                item.reaction,
                self.state_assessments,
                "electron_binding",
                "participant_ground_anion_electron_binding",
                "Electron-detachment binding of participating ground anions only; "
                "existence, lifetime and channel occurrence are separate.",
            )

    def evaluate_thermochemistry(self, reactions: list[_ReactionEvaluation]) -> None:
        for state_id, state in self.candidates.states.items():
            self.state_assessments[state_id]["thermochemistry"] = assess_state_thermochemistry(
                state, self.state_evidence[state_id]
            )
        for item in reactions:
            self.thermal_claim(item, "thermochemistry", "delta_h_eV")
            for claim, quantity in standard_thermal_quantities(
                self.conditions, self.evaluation.data_selection, item.reaction.id
            ).items():
                self.thermal_claim(item, claim, quantity)

    def quantity(self, item: _ReactionEvaluation, name: str) -> QuantityResult:
        from reactgen.quantities import resolve

        return resolve(
            DataRequest(item.reaction.id, name),
            evaluation=self.evaluation,
            conditions=self.conditions,
        )

    def thermal_claim(self, item: _ReactionEvaluation, group: str, name: str) -> None:
        outcome = self.quantity(item, name)
        result = outcome.payload
        if not isinstance(result, QuantityCalculation):
            raise TypeError("thermal evaluation requires a thermal calculation")
        verdict = quantity_availability_verdict(result.status, ())
        item.assessments[group] = Assessment(
            verdict,
            outcome.selected_record_refs,
            result.reason,
            reaction_proposition(group, item.reaction.process),
            "Availability of " + name + " at its requested definition and applicable reference.",
        )

    def evaluate_rate_coefficient(self, reactions: list[_ReactionEvaluation]) -> None:
        for item in reactions:
            outcome = self.quantity(item, "rate_coefficient")
            if not isinstance(outcome.payload, DataUse):
                raise TypeError("coefficient evaluation must return a DataUse")
            item.assessments["rate_coefficient"] = coefficient_assessment(outcome.payload)

    def evaluate_cross_section(self, reactions: list[_ReactionEvaluation]) -> None:
        for item in reactions:
            outcome = self.quantity(item, "cross_section")
            result = outcome.payload
            if not isinstance(result, Mapping):
                raise TypeError("native cross-section evaluation must return a numerical record")
            verdict = quantity_availability_verdict(
                outcome.status,
                (row["status"] for row in result.get("datasets", ())),
            )
            item.assessments["cross_section"] = Assessment(
                verdict,
                outcome.selected_record_refs,
                result.get("reason", ""),
                "cross_section_availability",
                "Availability of a cross section for the requested channel and conditions.",
            )

    def evaluate_energy(self, reactions: list[_ReactionEvaluation]) -> None:
        from reactgen.quantities import energy_quantities

        for item in reactions:
            item.assessments.update(energy_quantities(item.reaction, self.evaluation))
            item.assessments["energy_relation"] = self.evaluation.energy_relation(item.reaction)

    def evaluate_reaction_evidence(self, reactions: list[_ReactionEvaluation]) -> None:
        for item in reactions:
            item.assessments["reaction_evidence"] = assess_reaction_evidence(
                item.reaction, item.evidence, self.catalog.materials
            )

    def evaluate_collision_energy(self, reactions: list[_ReactionEvaluation]) -> None:
        from reactgen.quantities import energy_quantities

        for item in reactions:
            item.assessments.update(
                energy_quantities(item.reaction, self.evaluation, collision=True)
            )
            if item.reaction.process == "penning_ionization":
                item.assessments["penning_collision"] = self.evaluation.energy_relation(
                    item.reaction,
                    collision=self.inputs.collision(item.reaction, self.conditions).condition,
                )

    def check_level_directions(
        self, reactions: list[_ReactionEvaluation], *, energy_evaluated: bool
    ) -> None:
        from reactgen.quantities import energy_quantities

        for item in reactions:
            if not energy_evaluated and item.process.level_transitions:
                energy_quantities(item.reaction, self.evaluation, direction_only=True)
            item.assessments["consistency"] = self.inputs.event_consistency(item.reaction)


def _calculation_declarations(
    calculations: tuple[QuantityCalculation, ...],
    reaction_records: tuple[ReactionRecord, ...],
    reference_evidence: dict[str, StateEvidence],
    state_assessments: dict[str, dict[str, Assessment]],
    requested_references: set[str],
) -> tuple[dict[str, ReactionRecord], dict[str, tuple[StateRecord, ...]]]:
    """Retain declarations needed to explain selected and alternative results."""
    used_records: dict[tuple[str, str], set[str]] = {}
    for claims in state_assessments.values():
        for assessment in claims.values():
            for source in assessment.record_inputs:
                used_records.setdefault((source.target, source.record_id), set()).add(
                    source.record_ref
                )
    for term in (
        term
        for calculation in calculations
        for term in (
            *calculation.inputs,
            *(
                entry
                for alternative in calculation.alternatives
                for entry in alternative.get("inputs", ())
            ),
        )
    ):
        if "record_ref" in term:
            source_key = term["target"], term["record_id"]
            used_records.setdefault(source_key, set()).add(term["record_ref"])
    reaction_sources = _calculation_reaction_records(calculations, reaction_records, used_records)
    requested_references = requested_references | {
        item.target
        for calculation in calculations
        if calculation.operation == COMPLETE_RELATION_CONFLICT
        for item in calculation.requirements
        if item.responsibility == "source_selection"
    }
    state_sources = {
        state_id: records
        for state_id, evidence in reference_evidence.items()
        if evidence.match == "exact"
        and (
            records := tuple(
                record
                for record in evidence.records
                if state_id in requested_references
                or (
                    (refs := used_records.get((state_id, selectable_state_record_id(record))))
                    and calculation_record_reference(record) in refs
                )
            )
        )
    }
    return reaction_sources, state_sources


def _calculation_reaction_records(
    calculations: tuple[QuantityCalculation, ...],
    reaction_records: tuple[ReactionRecord, ...],
    used_records: dict[tuple[str, str], set[str]],
) -> dict[str, ReactionRecord]:
    requested_relations = {
        requirement.target
        for calculation in calculations
        for requirement in calculation.requirements
        if requirement.quantity == "delta_e_eV"
        and (
            requirement.responsibility == "source_review"
            or (
                requirement.responsibility == "source_selection"
                and calculation.operation == COMPLETE_RELATION_CONFLICT
            )
        )
    }
    reaction_sources: dict[str, ReactionRecord] = {}
    reserved_ids = {record.id for record in reaction_records}
    for reaction_record in reaction_records:
        cited_refs = used_records.get((reaction_record.id, reaction_record.id))
        if not cited_refs and not (
            requested_relations and "delta_e_eV" in reaction_record.energy_properties
        ):
            continue
        ref = calculation_record_reference(reaction_record)
        if {reaction_record.id, ref} & requested_relations or ref in (cited_refs or ()):
            storage_key = reaction_record.id
            if storage_key in reaction_sources:
                storage_key = calculation_record_reference(reaction_record)
                while storage_key in reserved_ids:
                    storage_key = f"~{storage_key}"
            reaction_sources.setdefault(storage_key, reaction_record)
    return reaction_sources


def assess_state_thermochemistry(
    state: StateCandidate,
    evidence: StateEvidence,
) -> Assessment:
    result = _state_thermochemistry(state, evidence)
    return replace(
        result,
        scope=(
            "Availability of a reviewed thermochemical representation; use at a "
            "particular temperature and physical existence are undetermined."
        ),
    )


def _state_thermochemistry(
    state: StateCandidate,
    evidence: StateEvidence,
) -> Assessment:
    """Report a non-conflicting reviewed representation, not its use at a given T."""
    proposition = "thermochemical_representation_availability"
    if state.id == ELECTRON:
        return Assessment(VERDICT_NA, ("zero reference convention",), "", proposition)
    if evidence.match != "exact":
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            f"thermochemical quantity identity is not exact ({evidence.match})",
            proposition,
            requirements=(
                Requirement(
                    "source_information" if evidence.match == "none" else "identity",
                    state.id,
                    "thermochemical_representation"
                    if evidence.match == "none"
                    else "thermochemical_target",
                    (
                        "obtain a thermochemical representation for the exact phase, structure "
                        "and state"
                    ),
                ),
            ),
        )
    sources, conflicts, model_phase = _thermal_representation_sources(state, evidence)
    if sources:
        note = "a non-conflicting reviewed thermochemical representation is available"
        if conflicts:
            note += "; other thermochemical declarations conflict: " + ", ".join(sorted(conflicts))
        note += "; applicability at a specified temperature is undetermined"
        return Assessment(VERDICT_PASS, tuple(sorted(sources)), note, proposition)
    if conflicts:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "reviewed thermochemical declarations conflict: " + ", ".join(sorted(conflicts)),
            proposition,
            requirements=tuple(
                Requirement(
                    "source_review",
                    state.id,
                    quantity,
                    "resolve the conflicting scientific declarations for this quantity",
                )
                for quantity in sorted(conflicts)
            ),
        )
    selection_requirements = tuple(
        requirement
        for quantity in ("enthalpy_formation_eV", "thermochemical_model")
        for requirement in state_selection_requirement(evidence, quantity)
    )
    if selection_requirements:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "the requested data selection excludes available thermochemical representations",
            proposition,
            requirements=selection_requirements,
        )
    useful = [
        record
        for record in evidence.records
        if evidence.match == "exact"
        and (record.thermo is not None or record.value("enthalpy_formation_eV") is not None)
    ]
    if not useful:
        return Assessment(
            VERDICT_UNKNOWN,
            (),
            "formation enthalpy or NASA coefficients are missing",
            proposition,
            requirements=(
                Requirement(
                    "source_information",
                    state.id,
                    "thermochemical_representation",
                    (
                        "supply a finite formation enthalpy or NASA7 representation for this "
                        "exact state"
                    ),
                ),
            ),
        )
    if model_phase is not None and model_phase != state.phase:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "the stated thermochemical model phase does not identify this state phase",
            proposition,
            requirements=(
                Requirement(
                    "identity" if state.phase == "unknown" else "source_review",
                    state.id,
                    "phase" if state.phase == "unknown" else "thermochemical_model.phase",
                    "identify the state phase or correct the model target; matching composition "
                    "does not make a gas model a representation of another phase",
                ),
            ),
        )
    return Assessment(
        VERDICT_UNKNOWN,
        tuple(record.label for record in useful),
        "thermochemical declarations are unreviewed, invalid, or not identified exactly",
        proposition,
        requirements=(
            Requirement(
                "source_review",
                state.id,
                "thermochemical_representation",
                (
                    "review or correct the supplied thermochemical declaration; its "
                    "numerical existence alone is insufficient"
                ),
            ),
        ),
    )


def _thermal_representation_sources(
    state: StateCandidate, evidence: StateEvidence
) -> tuple[set[str], set[str], str | None]:
    """Reference the records that supply each independent representation."""
    sources = set()
    conflicts = set()
    for offers in _formation_property_groups(evidence, all_gas=state.phase == "gas").values():
        record, issues = _formation_group_record(state, offers)
        if issues:
            conflicts.add(FORMATION_ENTHALPY)
        if record is not None:
            sources.add(record.properties[FORMATION_ENTHALPY].source or record.label)
    thermos = thermo_offers(evidence)
    model_phase = None
    if len({thermo_physical_key(model) for _, model in thermos}) > 1:
        conflicts.add("NASA7")
    elif thermos:
        selected, thermo = min(thermos, key=preferred_thermo_key)
        model_phase = thermo.phase
        if (model := thermal_representation_offer(selected)) is not None:
            sources.add(model.source or selected.label)
    return sources, conflicts, model_phase


def assess_reaction_states(
    reaction: ReactionCandidate,
    state_assessments: dict[str, dict[str, Assessment]],
) -> Assessment:
    """Aggregate existence evidence without substituting identity or electron binding."""
    return _participant_state_claim(
        reaction,
        state_assessments,
        "state",
        "participant_state_support",
        "Existence evidence for each identified participant; electron binding, "
        "population, lifetime and channel occurrence are separate.",
    )


def _participant_state_claim(
    reaction: ReactionCandidate,
    state_assessments: dict[str, dict[str, Assessment]],
    claim_name: str,
    proposition: str,
    scope: str,
) -> Assessment:
    """Project the same named claim from its applicable participant assessments."""
    participants = tuple(
        sorted(
            {
                term.species
                for term in (*reaction.reactants, *reaction.products)
                if term.species != ELECTRON and claim_name in state_assessments[term.species]
            }
        )
    )
    verdicts = [state_assessments[state_id][claim_name] for state_id in participants]
    dependencies = tuple((state_id, claim_name) for state_id in participants)
    if not participants:
        return Assessment(
            VERDICT_NA,
            (),
            "no participant is in this proposition's domain",
            proposition=proposition,
            scope=scope,
        )
    aggregate = participant_support_verdict(item.verdict for item in verdicts)
    failed = [item for item in verdicts if item.verdict == VERDICT_FAIL]
    if aggregate == VERDICT_FAIL:
        return Assessment(
            VERDICT_FAIL,
            tuple(item for value in failed for item in value.basis),
            (
                "at least one participant fails its named state claim; see the "
                "referenced state assessments"
            ),
            proposition=proposition,
            scope=scope,
            dependencies=dependencies,
        )
    unknown = [item for item in verdicts if item.verdict == VERDICT_UNKNOWN]
    if aggregate == VERDICT_UNKNOWN:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(sorted({item for value in unknown for item in value.basis})),
            (
                "at least one participant has an unresolved named state claim; see the "
                "referenced state assessments"
            ),
            proposition=proposition,
            scope=scope,
            dependencies=dependencies,
        )
    return Assessment(
        VERDICT_PASS,
        ("reactant and product assessments",),
        "the named participant claims pass within their individual scopes",
        proposition=proposition,
        scope=scope,
        dependencies=dependencies,
    )


@dataclass(frozen=True)
class _RelationParticipants:
    """Participant identities used by the declaration comparisons."""

    pattern: bool | None
    ionization_parent: StateCandidate | None = None
    charge_pair: tuple[StateCandidate, StateCandidate, StateCandidate] | None = None
    charge_requirements: tuple[Requirement, ...] = ()
    penning_pair: tuple[str, str] | None = None
    scoped_evidence: dict[str, StateEvidence] = field(default_factory=dict)
    related_states: dict[str, str] = field(default_factory=dict)


def _relation_participants(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    process: ProcessMatch,
    evidence: dict[str, StateEvidence],
    aliases: Mapping[str, str] | None,
) -> _RelationParticipants:
    pattern = process.pattern
    if reaction.process in {"ionization", "attachment"}:
        return _electron_charge_participants(
            reaction, participant_states, pattern, evidence, aliases
        )
    if reaction.process in CHARGE_DEFECT_PROCESSES:
        return _charge_transfer_participants(
            reaction, participant_states, pattern, evidence, aliases
        )
    if reaction.process == "penning_ionization":
        offers = [
            (donor, target, ion, ground, matched)
            for roles in process.collision_roles
            for target, ion, donor, ground in (
                (roles.target, roles.product, roles.partner, roles.partner_product),
            )
            if participant_states[target].charge == participant_states[donor].charge == 0
            and all(
                participant_states[name].state.kind == "ground" for name in (target, ion, ground)
            )
            and all(
                participant_states[name].phase == "gas"
                and participant_states[name].state.scope in {"level", "term"}
                for name in (target, ion, donor, ground)
            )
            and endpoint_structure_matches(
                physical_state_key(participant_states[donor]),
                physical_state_key(participant_states[ground]),
            )
            if (
                matched := _charge_endpoint_evidence(
                    participant_states[target],
                    participant_states[ion],
                    evidence.get(target),
                    "ionization_energy_eV",
                    aliases,
                    participant_states,
                )
            )
            is not None
        ]
        if len(offers) == 1:
            donor, target, ion, ground, matched = offers[0]
            donor_evidence = paired_property_evidence(
                evidence.get(donor, StateEvidence("none", ())),
                "excitation_energy_eV",
                donor,
                ground,
                aliases,
            )
            return _RelationParticipants(
                pattern,
                penning_pair=(donor, target),
                scoped_evidence={target: matched, donor: donor_evidence},
                related_states={target: ion, donor: ground},
            )
    return _RelationParticipants(pattern)


def assess_energy_relation(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    *,
    conservation: Assessment,
    process: ProcessMatch,
    collision: CollisionCondition | None = None,
    related_aliases: Mapping[str, str] | None = None,
) -> tuple[Assessment, dict[str, float]]:
    """Assess declared energy relations from explicit equation and process facts."""
    proposition, scope = energy_relation(reaction.process)
    if reaction.process == "penning_ionization" and collision is not None:
        proposition = "penning_energy_requirement"
        scope = "Internal and specified collision energy cover the Penning ionization requirement."
    if conservation.verdict == VERDICT_FAIL:
        reason = "reaction energy relation requires a conserved equation"
        return (
            Assessment(
                VERDICT_NA,
                ("assessment:conservation",),
                reason,
                proposition=proposition,
                scope="Energy declarations for conserved reaction equations.",
            ),
            {},
        )
    participants = _relation_participants(
        reaction, participant_states, process, state_evidence, related_aliases
    )
    state_evidence = state_evidence | participants.scoped_evidence
    selection = reaction_evidence.selection
    requests = [
        DataRequest(state, quantity, related_state=participants.related_states.get(state))
        for state, quantity in _relation_energy_quantities(reaction, participants).items()
    ]
    if reaction.process in CHARGE_DEFECT_PROCESSES:
        requests.append(DataRequest(reaction.id, "state_energy_difference_eV"))
    rules: list[tuple[DataRequest, QuantitySelection]] = [
        (req, rule)
        for req in requests
        if selection and (rule := selection.for_request(req)) and rule.judge_by
    ]

    def compare(
        states: dict[str, StateEvidence], channel: ReactionEvidence
    ) -> tuple[Assessment, dict[str, float]]:
        return _compare_energy_declarations(
            reaction,
            participant_states,
            participants,
            states,
            channel,
            collision,
            proposition,
            scope,
        )

    if not rules or selection is None:
        return compare(state_evidence, reaction_evidence)
    return _assess_method_comparisons(
        reaction, rules, selection, state_evidence, reaction_evidence, compare
    )


def _assess_method_comparisons(
    reaction: ReactionCandidate,
    rules: list[tuple[DataRequest, QuantitySelection]],
    selection: DataSelection,
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    compare: Callable[
        [dict[str, StateEvidence], ReactionEvidence], tuple[Assessment, dict[str, float]]
    ],
) -> tuple[Assessment, dict[str, float]]:
    # Each constituent quantity carries its own policy. The charge-exchange comparison,
    # the largest existing one, has at most three independently routed quantities.
    comparisons = {}
    for assignment in product(*(rule.enabled_methods for _, rule in rules)):
        states, channel = state_evidence.copy(), reaction_evidence
        for (req, rule), method in zip(rules, assignment, strict=True):
            probe = selection.with_request(req, replace(rule, judge_by=method)).for_leaf(req)
            if req.target == reaction.id:
                channel = replace(channel, selection=probe)
            elif req.target in states:
                states[req.target] = replace(states[req.target], selection=probe)
        comparisons[assignment] = compare(states, channel)
    eligible = [
        assignment
        for assignment in comparisons
        if all(
            rule.judge_by in (method, "either")
            for (_, rule), method in zip(rules, assignment, strict=True)
        )
    ]
    # An unresolved alternative prevents rejection of the existential proposition.
    order = (VERDICT_PASS, VERDICT_UNKNOWN, VERDICT_NA, VERDICT_FAIL)
    chosen = min(
        eligible,
        key=lambda a: (order.index(comparisons[a][0].verdict), tuple(m != "reference" for m in a)),
    )
    claim, values = comparisons[chosen]
    decisive = claim.verdict in (VERDICT_PASS, VERDICT_FAIL)
    if all(len(set(a)) == 1 for a in comparisons):
        verdicts = {a[0]: item.verdict for a, (item, _) in comparisons.items()}
        return replace(
            claim, method_verdicts=verdicts, selected_method=chosen[0] if decisive else None
        ), values
    comparison_rows = tuple(
        {
            "inputs": [
                {"request": req.document(), "method": method}
                for (req, _), method in zip(rules, a, strict=True)
            ],
            "verdict": item.verdict,
            "selected": decisive and a == chosen,
        }
        for a, (item, _) in comparisons.items()
    )
    return replace(claim, method_comparisons=comparison_rows), values


def _compare_energy_declarations(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    participants: _RelationParticipants,
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    collision: CollisionCondition | None,
    proposition: str,
    scope: str,
) -> tuple[Assessment, dict[str, float]]:
    source_values, source_conflicts, source_labels = _source_energy_values(
        reaction, participant_states, reaction_evidence
    )
    result, values = _assess_energy_relation(
        reaction,
        participants,
        state_evidence,
        reaction_evidence,
        source_values,
        source_conflicts,
        source_labels,
        collision,
    )
    conflicts = tuple(
        sorted(
            set(
                _reaction_energy_conflicts(reaction, participants, state_evidence)
                + source_conflicts
            )
        )
    )
    if conflicts:
        result = replace(
            result,
            message=result.message
            + "; conflicting declarations or invalid values excluded from quantities: "
            + ", ".join(sorted(conflicts)),
        )
    requirements = result.requirements
    if result.verdict == VERDICT_UNKNOWN and not requirements:
        requirements = _relation_requirements(
            reaction, participants, state_evidence, reaction_evidence
        )
    return (
        replace(
            result,
            proposition=proposition,
            scope=result.scope or scope,
            requirements=requirements,
            record_inputs=tuple(
                sorted(
                    set(result.record_inputs)
                    | {
                        ScientificRecordReference(
                            reaction.id,
                            quantity,
                            record.id,
                            calculation_record_reference(record),
                        )
                        for quantity, name in (
                            ("threshold_eV", "threshold_eV"),
                            ("delta_e_eV", "source_delta_e_eV"),
                        )
                        if name in source_values
                        for record, _ in reaction_quantity_offers(reaction_evidence, quantity)
                    }
                )
            ),
        ),
        values,
    )


def _ionization_requirements(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    states: dict[str, StateEvidence],
    evidence: ReactionEvidence,
) -> tuple[Requirement, ...]:
    target = participants.ionization_parent
    if target is None:
        return (
            Requirement(
                "external_models",
                reaction.id,
                "ionization_energy_relation",
                (
                    "the current ground-parent gas-phase lower-bound relation does not cover "
                    "these actual reactants, product phase, structure or charge change"
                ),
            ),
        )
    requirements: list[Requirement] = []
    parent_id = target.id
    parent = _energy_record(states.get(parent_id), "ionization_energy_eV")
    if parent is None or _selected_eV_value(parent, "ionization_energy_eV") is None:
        requirements.extend(
            energy_requirements(
                parent_id,
                states.get(parent_id),
                "ionization_energy_eV",
                related_state=participants.related_states.get(parent_id),
            )
        )
    if not reaction_quantity_offers(evidence, "threshold_eV"):
        requirements.extend(_channel_energy_requirements(reaction.id, evidence, "threshold_eV"))
    if not requirements:
        requirements.append(
            Requirement(
                "source_review",
                reaction.id,
                "threshold_eV",
                (
                    "resolve conflicting, invalid or uncertainty-overlapping threshold and "
                    "ionization declarations"
                ),
            )
        )
    return tuple(requirements)


def _channel_energy_requirements(
    reaction_id: str,
    evidence: ReactionEvidence,
    quantity: str,
) -> tuple[Requirement, ...]:
    request = DataRequest(
        reaction_id, "state_energy_difference_eV" if quantity == "delta_e_eV" else quantity
    )
    if not reaction_quantity_offers(evidence, quantity) and reaction_quantity_offers(
        evidence, quantity, apply_selection=False
    ):
        return (
            Requirement(
                "source_selection",
                reaction_id,
                quantity,
                "choose an eligible record or relax data.selection; qualified declarations "
                "are excluded by the requested record or only restrictions",
                data_request=request,
            ),
        )
    supplied = [
        (record, record.energy_properties[quantity])
        for record in evidence.exact_records
        if quantity in record.energy_properties
    ]
    if not supplied:
        return (
            Requirement(
                "source_information",
                reaction_id,
                quantity,
                "obtain an independently qualified energy declaration for this exact channel",
                data_request=request,
            ),
        )
    if quantity == "delta_e_eV":
        supplied = [
            (record, prop) for record, prop in supplied if zero_kelvin_reference_compatible(prop)
        ]
        if not supplied:
            return (
                Requirement(
                    "source_information",
                    reaction_id,
                    "delta_e_eV.formation_reference.temperature_K",
                    "obtain the channel's 0 K endpoint difference; the supplied references "
                    "do not support this comparison",
                    data_request=request,
                ),
            )
    active = [
        (record, prop)
        for record, prop in supplied
        if record.status not in {"rejected", "conflicting"}
    ]
    if not active:
        return (
            Requirement(
                "source_review",
                reaction_id,
                f"{quantity}.record_status",
                (
                    "resolve the rejected or conflicting source record before consuming its"
                    " channel energy"
                ),
                data_request=request,
            ),
        )
    policy = (
        evidence.selection.for_record_quantity(quantity, reaction_id, request=request)
        if evidence.selection
        else None
    )
    reviewed = [
        prop
        for record, prop in active
        if property_use_policy_allows(
            record, quantity, allow_checked_calculation=checked_use(policy)
        )
    ]
    if not reviewed:
        return (
            Requirement(
                "source_review",
                reaction_id,
                quantity,
                (
                    "review the channel energy independently of the channel assertion or "
                    "rate coefficient"
                ),
                data_request=request,
            ),
        )
    eligible = [prop for prop in reviewed if reaction_energy_definition_compatible(prop, quantity)]
    if not eligible:
        field = (
            "qualifier"
            if any(prop.qualifier and prop.qualifier.strip() for prop in reviewed)
            else "definition"
        )
        return (
            Requirement(
                "source_information",
                reaction_id,
                f"{quantity}.{field}",
                (
                    "supply a channel energy with a definition and numerical bounds "
                    "compatible with this implemented relation"
                ),
                data_request=request,
            ),
        )
    return energy_numeric_requirement(reaction_id, eligible, quantity)


def _relation_requirements(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    states: dict[str, StateEvidence],
    evidence: ReactionEvidence,
) -> tuple[Requirement, ...]:
    if reaction.process == "ionization":
        return _ionization_requirements(reaction, participants, states, evidence)
    if reaction.process == "attachment":
        parents = [term.species for term in reaction.reactants if term.species != ELECTRON]
        if len(parents) == 1 and participants.pattern is True:
            return energy_requirements(
                parents[0],
                states.get(parents[0]),
                "electron_affinity_eV",
                related_state=participants.related_states.get(parents[0]),
            )
        if len(parents) == 1:
            # A phase-specific model can be required even when the gas pattern fails.
            missing = energy_requirements(
                parents[0], states.get(parents[0]), "electron_affinity_eV"
            )
            if any(item.quantity == "electron_affinity_eV.model" for item in missing):
                return missing
        return (
            Requirement(
                "external_models",
                reaction.id,
                "attachment_energy_relation",
                (
                    "the ground-parent electron-binding relation does not cover the actual "
                    "participants"
                ),
            ),
        )
    if reaction.process in CHARGE_DEFECT_PROCESSES:
        return _charge_transfer_requirements(reaction, participants, states, evidence)
    if reaction.process == "elastic":
        return (
            Requirement(
                "source_review",
                reaction.id,
                "elastic_internal_energy",
                (
                    "resolve inconsistent or invalid internal-energy declarations for the "
                    "unchanged states"
                ),
            ),
        )
    return ()


def _charge_transfer_requirements(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    states: dict[str, StateEvidence],
    evidence: ReactionEvidence,
) -> tuple[Requirement, ...]:
    if participants.charge_requirements:
        return participants.charge_requirements
    requirements: list[Requirement] = []
    for state_id, name in _relation_energy_quantities(reaction, participants).items():
        record = _energy_record(states.get(state_id), name)
        if record is None or _selected_eV_value(record, name) is None:
            requirements.extend(
                energy_requirements(
                    state_id,
                    states.get(state_id),
                    name,
                    related_state=participants.related_states.get(state_id),
                )
            )
    if not reaction_quantity_offers(evidence, "delta_e_eV"):
        requirements.extend(_channel_energy_requirements(reaction.id, evidence, "delta_e_eV"))
    return tuple(requirements) or (
        Requirement(
            "source_review",
            reaction.id,
            "delta_e_eV",
            "resolve inconsistent or uncertainty-overlapping energy-defect declarations",
        ),
    )


def _assess_energy_relation(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    source_values: dict[str, float],
    source_conflicts: tuple[str, ...],
    source_labels: tuple[str, ...],
    collision: CollisionCondition | None,
) -> tuple[Assessment, dict[str, float]]:
    """Check comparable energy relations; values alone do not prove occurrence."""
    values = dict(source_values)
    parent = participants.ionization_parent
    if parent is not None:
        record = _energy_record(state_evidence.get(parent.id), "ionization_energy_eV")
        if (
            record is not None
            and (ie := _selected_eV_value(record, "ionization_energy_eV")) is not None
        ):
            values["ionization_energy_eV"] = ie
            source_labels = tuple(
                sorted(
                    {
                        *source_labels,
                        record.properties["ionization_energy_eV"].source or record.label,
                    }
                )
            )
    if reaction.process == "penning_ionization":
        penning, available = _penning_energy_relation(
            reaction, participants, state_evidence, collision
        )
        values.update(available)
        return penning, values
    feasibility = _energy_feasibility(reaction, participants, state_evidence)
    if feasibility is not None:
        name, value, conclusion = feasibility
        if value is not None:
            values[name] = value
        if conclusion is not None:
            return conclusion, values
    relation = _checked_energy_relation(
        reaction,
        participants,
        values,
        reaction_evidence,
        state_evidence,
        source_conflicts,
        source_labels,
    )
    if relation is not None:
        return relation, values
    requirements = _relation_requirements(reaction, participants, state_evidence, reaction_evidence)
    note = (
        "energy relation is undetermined"
        if requirements
        else f"no applicable declaration comparison for process {reaction.process!r}"
    )
    if requirements:
        note += "; " + "; ".join(dict.fromkeys(item.reason for item in requirements if item.reason))
    if values:
        note += "; available calculated or declared values are retained independently"
    return Assessment(
        VERDICT_UNKNOWN if requirements else VERDICT_NA,
        source_labels,
        note,
        requirements=requirements,
    ), values


def _source_energy_values(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    evidence: ReactionEvidence,
) -> tuple[dict[str, float], tuple[str, ...], tuple[str, ...]]:
    """Return usable declarations and the quantities excluded by disagreement.

    A relation decides which quantities it needs. A threshold disagreement
    must not invalidate a delta-E comparison, or the reverse.
    """
    values = {}
    conflicts = []
    sources: set[str] = set()
    declarations = []
    if reaction.process in {"elastic", "ionization"}:
        declarations.append(("threshold_eV", "threshold_eV"))
    if reaction.process == "elastic" or reaction.process in CHARGE_DEFECT_PROCESSES:
        declarations.append(("delta_e_eV", "source_delta_e_eV"))
    for attribute, name in declarations:
        offers = reaction_quantity_offers(evidence, attribute)
        if matching := _reaction_conflict_sources(evidence, attribute, offers):
            conflicts.append(name)
            sources.update(matching)
            continue
        sources.update(prop.source or record.label for record, prop in offers)
        if not offers:
            # The missing-quantity explanation inspects exact channel declarations
            # to distinguish absent, excluded and inapplicable inputs.
            sources.update(
                prop.source or record.label
                for record in evidence.exact_records
                if (prop := record.energy_properties.get(attribute)) is not None
                and not (
                    attribute == "delta_e_eV" and prop.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
                )
            )
        properties = [prop for _, prop in offers if prop.value is not None]
        declared = {
            energy_eV(prop.value, prop.unit) for prop in properties if prop.value is not None
        }
        if None in declared:
            conflicts.append(name)
            continue
        finite = {value for value in declared if value is not None}
        choices = {value for value in finite if isfinite(value)}
        if len(choices) != len(finite) or not energy_declarations_agree(properties):
            conflicts.append(name)
        elif choices:
            value = min(choices)
            if attribute == "delta_e_eV" and endpoint_order_issue(
                physical_coefficients(net_stoichiometry(reaction), participant_states),
                value,
            ):
                conflicts.append(name)
                continue
            values[name] = value
    return values, tuple(conflicts), tuple(sorted(sources))


def _reaction_conflict_sources(
    evidence: ReactionEvidence,
    claim: str,
    selected: list[tuple[ReactionRecord, Property]] | None = None,
) -> tuple[str, ...]:
    """A record-ID collision or stated conflict affects only its reviewed claims.

    Acquisition-only changes compare equal through the common scientific
    declaration view. Other source records remain separate; review of a
    coefficient or threshold never becomes a channel assertion.
    """
    policy = (
        evidence.selection.for_record_quantity(claim, evidence.target)
        if evidence.selection
        else None
    )
    if selected is not None and policy is not None:
        # Numerical choice neither selects nor reviews the independent channel
        # assertion. Record-ID collisions are checked within this quantity's
        # qualified, explicitly selected alternatives.
        records = competing_reaction_records(
            (*evidence.records, *evidence.related_channel_records), claim, policy, selected
        )
        identifiers = {record.id for record, _ in selected} | {
            record.id
            for record in records
            if record in evidence.exact_records and _reaction_claim_explicit_conflict(record, claim)
        }
        qualified = [
            record
            for record in records
            if record.id in identifiers and _reaction_claim_relevant(record, claim)
        ]
    else:
        identifiers = {
            record.id
            for record in evidence.exact_records
            if _reaction_claim_reviewed(record, claim)
            or (
                _reaction_claim_explicit_conflict(record, claim)
                and _reaction_claim_relevant(record, claim)
            )
        }
        qualified = [
            record
            for record in (*evidence.records, *evidence.related_channel_records)
            if record.id in identifiers and _reaction_claim_relevant(record, claim)
        ]
    declared: dict[str, ReactionRecord] = {}
    conflicts = set()
    for record in qualified:
        first = declared.setdefault(record.id, record)
        if _reaction_claim_explicit_conflict(record, claim) or (
            first is not record and not _reaction_claims_equal(first, record, claim)
        ):
            conflicts.add(record.id)
    return tuple(
        sorted(
            {
                (prop.source if (prop := record.energy_properties.get(claim)) is not None else None)
                or record.label
                for record in qualified
                if record.id in conflicts
            }
        )
    )


def _reaction_claims_equal(first: ReactionRecord, second: ReactionRecord, claim: str) -> bool:
    left, right = _reaction_claim_content(first, claim), _reaction_claim_content(second, claim)
    if claim in {"threshold_eV", "delta_e_eV"}:
        first_quantity, second_quantity = (
            first.energy_properties.get(claim),
            second.energy_properties.get(claim),
        )
        if (
            first_quantity is None
            or second_quantity is None
            or not energy_properties_equivalent(first_quantity, second_quantity)
        ):
            return False
        # Compare the consumed quantity in common units, retaining every raw
        # declaration in evidence. Other channel and lifecycle content still
        # fixes the target and eligibility of that same source-record ID.
        left.pop("energy_property", None)
        right.pop("energy_property", None)
    return left == right


def _reaction_claim_reviewed(record: ReactionRecord, claim: str) -> bool:
    if claim in {"threshold_eV", "delta_e_eV"}:
        if (
            claim == "delta_e_eV"
            and (prop := record.energy_properties.get(claim)) is not None
            and prop.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
        ):
            return False
        return channel_energy_offer(record, claim) is not None
    return record.reviewed_for(claim)


def _reaction_claim_relevant(record: ReactionRecord, claim: str) -> bool:
    if claim in {"threshold_eV", "delta_e_eV"}:
        prop = record.energy_properties.get(claim)
        return (
            prop is not None
            and not (claim == "delta_e_eV" and prop.definition == TOTAL_INTERNAL_STATE_DIFFERENCE)
            and channel_energy_status(record, claim) != "rejected"
            and review_scope_covers(prop.review_scope, claim)
            and reaction_energy_definition_compatible(prop, claim)
        )
    return review_scope_covers(record.review_scope, claim)


def _reaction_claim_explicit_conflict(record: ReactionRecord, claim: str) -> bool:
    if claim in {"threshold_eV", "delta_e_eV"}:
        prop = record.energy_properties.get(claim)
        return (
            prop is not None
            and channel_energy_status(record, claim) == "conflicting"
            and review_scope_covers(prop.review_scope, claim)
        )
    return record.status == "conflicting"


def _reaction_claim_content(record: ReactionRecord, claim: str) -> dict:
    """Compare one reviewed claim, independently of other declared quantities.

    The common scientific view already separates independent numerical
    datasets. This projection compares the physical equation, qualifications,
    and retained conditions for one claim, independently of other energies.
    Unknown conditions and annotations still matter.
    """
    content = scientific_reaction_content(record)
    if any((state.structure or "").startswith("smiles:") for state in record.states):
        _compare_reaction_claim_graphs(record, content)
    if claim in {"threshold_eV", "delta_e_eV"}:
        # A channel assertion's quality or an independent energy is not part
        # of this quantity's qualification. Its own source declaration is
        # retained in the Property, while the physical channel fixes target.
        return {
            name: content.get(name)
            for name in (
                "id",
                "reaction",
                "family",
                "type",
                "channel_scope",
                "third_body",
                "surface",
                "stabilization",
            )
        } | {
            "energy_property": content.get("energy_properties", {}).get(claim),
            "record_stop": record.status if record.status in {"rejected", "conflicting"} else None,
        }
    for declaration in (content, content.get("source_declaration")):
        if not isinstance(declaration, dict):
            continue
        declaration.pop("energy_properties", None)
        if "review_scope" in declaration:
            declaration["review_scope"] = [claim]
    return content


def _compare_reaction_claim_graphs(record: ReactionRecord, content: dict) -> None:
    physical = physical_equation_key(record.equation_key)
    for declaration in (content, content.get("source_declaration")):
        if not isinstance(declaration, dict) or not isinstance(
            text := declaration.get("reaction"), str
        ):
            continue
        parsed = parse_equation(text)
        if parsed is None:
            continue
        (third_body, _, reactants, products), states = parsed
        if physical_equation_key((third_body, physical[1], reactants, products)) != physical:
            continue
        declaration["reaction"] = physical
        if isinstance(transformation := declaration.get("transformation"), dict):
            aliases = {state.id: physical_state_id(state.id) for state in states}
            declaration["transformation"] = bind_transformation_states(transformation, aliases)


def _checked_energy_relation(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    values: dict[str, float],
    reaction_evidence: ReactionEvidence,
    state_evidence: dict[str, StateEvidence],
    source_conflicts: tuple[str, ...],
    sources: tuple[str, ...],
) -> Assessment | None:
    if reaction.process == "ionization":
        parent = participants.ionization_parent
        if "threshold_eV" in source_conflicts:
            requirements = _ionization_requirements(
                reaction, participants, state_evidence, reaction_evidence
            )
            return Assessment(
                VERDICT_UNKNOWN,
                sources,
                "declared ionization-energy relation is undetermined; "
                + "; ".join(dict.fromkeys(item.reason for item in requirements if item.reason)),
                requirements=requirements,
            )
        return _ionization_energy_relation(
            reaction, parent, values, reaction_evidence, state_evidence
        )
    if reaction.process == "elastic":
        if participants.pattern is not True:
            return Assessment(
                VERDICT_FAIL,
                ("elastic equation identity",),
                "elastic internal-energy identity requires unchanged participant states",
            )
        if source_conflicts:
            return Assessment(
                VERDICT_UNKNOWN,
                sources,
                "reviewed elastic internal-energy declarations are invalid or conflict",
            )
        changed = any(
            abs(values.get(name, 0.0)) > 1e-9 for name in ("threshold_eV", "source_delta_e_eV")
        )
        if changed:
            return Assessment(
                VERDICT_FAIL, sources, "elastic identity has a nonzero internal-energy change"
            )
        return Assessment(
            VERDICT_PASS,
            ("identical internal states",),
            "internal energy change is zero; translational energy transfer is undetermined",
        )
    if reaction.process in CHARGE_DEFECT_PROCESSES and "source_delta_e_eV" in source_conflicts:
        requirements = _relation_requirements(
            reaction, participants, state_evidence, reaction_evidence
        )
        return Assessment(
            VERDICT_UNKNOWN,
            sources,
            "declared energy-defect relation is undetermined; "
            + "; ".join(dict.fromkeys(item.reason for item in requirements if item.reason)),
            requirements=requirements,
        )
    if "source_delta_e_eV" in values and "charge_transfer_energy_defect_eV" in values:
        return _charge_defect_consistency(reaction, participants, state_evidence, reaction_evidence)
    return None


def _charge_defect_consistency(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
) -> Assessment:
    declared = reaction_quantity_offers(reaction_evidence, "delta_e_eV")
    declared_ranges = [property_energy_bounds(prop) for _, prop in declared]
    derived, energy_sources, uncertainty_known = _charge_transfer_bounds(
        participants.charge_pair, evidence
    )
    basis = tuple(
        sorted(
            set(energy_sources + tuple(prop.source or record.label for record, prop in declared))
        )
    )
    if derived is None or not declared_ranges or any(item is None for item in declared_ranges):
        missing: list[Requirement] = []
        if not declared_ranges or any(item is None for item in declared_ranges):
            missing.extend(
                _channel_energy_requirements(reaction.id, reaction_evidence, "delta_e_eV")
            )
        if derived is None:
            missing.extend(_charge_defect_input_requirements(reaction, participants, evidence))
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            "energy-defect consistency cannot use invalid or qualitative declaration ranges",
            requirements=tuple(missing),
        )
    ranges = [item for item in declared_ranges if item is not None]
    source = min(item[0] for item in ranges), max(item[1] for item in ranges)
    overlap = max(source[0], derived[0]) <= min(source[1], derived[1]) or isclose(
        max(source[0], derived[0]), min(source[1], derived[1]), rel_tol=1e-12, abs_tol=0.0
    )
    scope = (
        "Compatibility of declared internal-energy-defect ranges; overlap does not "
        "establish equal true values, statistical confidence, rate or occurrence."
    )
    if not uncertainty_known or any(prop.uncertainty is None for _, prop in declared):
        scope += (
            " Undeclared uncertainties permit a nominal consistency comparison only "
            "and are not zero errors."
        )
    return Assessment(
        VERDICT_PASS if overlap else VERDICT_FAIL,
        basis,
        f"declared defect [{source[0]:.15g}, {source[1]:.15g}] eV and "
        f"identity-derived defect [{derived[0]:.15g}, {derived[1]:.15g}] eV "
        + ("are compatible" if overlap else "are disjoint"),
        scope=scope,
    )


def _charge_defect_input_requirements(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
) -> tuple[Requirement, ...]:
    if participants.charge_requirements:
        return participants.charge_requirements
    missing = tuple(
        requirement
        for state_id, name in _relation_energy_quantities(reaction, participants).items()
        if (matched := evidence.get(state_id)) is None
        or _energy_property_bounds(matched, name)[0] is None
        for requirement in energy_requirements(
            state_id,
            evidence.get(state_id),
            name,
            related_state=participants.related_states.get(state_id),
        )
    )
    return missing or (
        Requirement(
            "external_models",
            reaction.id,
            "charge_transfer_energy_budget",
            "evaluate the declared energy-defect bounds with a numerical representation "
            "supporting these declarations",
        ),
    )


def _charge_transfer_bounds(
    pair: tuple[StateCandidate, StateCandidate, StateCandidate] | None,
    evidence: dict[str, StateEvidence],
) -> tuple[tuple[float, float] | None, tuple[str, ...], bool]:
    if pair is None:
        return None, (), False
    ion, donor, target = pair
    if donor.key == target.key:
        return (0.0, 0.0), ("identical physical states",), True
    name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
    first, first_sources = _energy_property_bounds(
        evidence.get(donor.id, StateEvidence("none", ())), name
    )
    second, second_sources = _energy_property_bounds(
        evidence.get(target.id, StateEvidence("none", ())), name
    )
    sources = tuple(sorted(set(first_sources + second_sources)))
    uncertainty_known = all(
        prop.uncertainty is not None
        for state in (donor, target)
        for prop in property_choices(evidence.get(state.id, StateEvidence("none", ())), name)
    )
    if first is None or second is None:
        return None, sources, uncertainty_known
    positive, negative = (second, first) if ion.charge > 0 else (first, second)
    bounds = positive[0] - negative[1], positive[1] - negative[0]
    return (
        (bounds if all(isfinite(value) for value in bounds) else None),
        sources,
        uncertainty_known,
    )


def _ionization_energy_relation(
    reaction: ReactionCandidate,
    parent: StateCandidate | None,
    values: dict[str, float],
    reaction_evidence: ReactionEvidence,
    state_evidence: dict[str, StateEvidence],
) -> Assessment | None:
    """Compare declarations, without treating uncertainty as an absolute physical bound.

    Declared intervals are compared on both sides when available. Missing
    uncertainty leaves only a nominal consistency check, never an invented
    zero measurement error or an absolute experimental bound.
    """
    # Ground-parent IE is a lower bound for appearance into the same ionic
    # composition, not an equality to an excited-product threshold.
    if parent is None or "threshold_eV" not in values or "ionization_energy_eV" not in values:
        return None
    parent_id = parent.id
    bounds, ionization_sources = _ionization_bounds(state_evidence[parent_id])
    threshold_properties = reaction_quantity_offers(reaction_evidence, "threshold_eV")
    threshold_ranges = [property_energy_bounds(prop) for _, prop in threshold_properties]
    threshold_sources = tuple(prop.source or record.label for record, prop in threshold_properties)
    basis = tuple(sorted(set(threshold_sources + ionization_sources)))
    if bounds is None or not threshold_ranges or any(item is None for item in threshold_ranges):
        quantities = []
        if bounds is None:
            quantities.append(
                Requirement(
                    "source_review",
                    parent_id,
                    "ionization_energy_eV.uncertainty",
                    "provide valid, consistent ionization declaration ranges",
                )
            )
        if not threshold_ranges or any(item is None for item in threshold_ranges):
            quantities.append(
                Requirement(
                    "source_review",
                    reaction.id,
                    "threshold_eV.uncertainty",
                    "provide valid, consistent threshold declaration ranges",
                )
            )
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            (
                "threshold and IE cannot be compared because a declaration range is "
                "invalid or only qualitative; threshold measurement uncertainty is not "
                "evaluated"
            ),
            requirements=tuple(quantities),
        )
    lower, upper = bounds
    valid_threshold_ranges = [item for item in threshold_ranges if item is not None]
    threshold_lower = min(item[0] for item in valid_threshold_ranges)
    threshold_upper = max(item[1] for item in valid_threshold_ranges)
    threshold_uncertainty = all(prop.uncertainty is not None for _, prop in threshold_properties)
    ionization_uncertainty = all(
        prop.uncertainty is not None
        for prop in property_choices(state_evidence[parent_id], "ionization_energy_eV")
    )
    threshold = (
        f"threshold declaration range [{threshold_lower:.15g}, {threshold_upper:.15g}] eV"
        if threshold_uncertainty
        else f"declared threshold point {values['threshold_eV']:.15g} eV"
    )
    relationship = f"{threshold} and IE declaration range [{lower:.15g}, {upper:.15g}] eV"
    scope = (
        (
            "Consistency over both declared uncertainty ranges; confidence, "
            "correlations, rate and occurrence are undetermined."
        )
        if threshold_uncertainty and ionization_uncertainty
        else (
            "Nominal declared-data consistency using the available ranges; "
            "undeclared measurement uncertainties are not zero errors, and rate and"
            " occurrence are undetermined."
        )
    )
    if any(prop.definition is None for _, prop in threshold_properties):
        scope += " Threshold definition beyond the exact-channel declaration is unspecified."
    notes = "; " + scope
    if not threshold_uncertainty:
        notes += "; threshold measurement uncertainty is not evaluated"
    if threshold_upper < lower and not isclose(threshold_upper, lower, rel_tol=1e-12, abs_tol=0.0):
        return Assessment(
            VERDICT_FAIL,
            basis,
            f"{relationship}: threshold is below the IE lower bound{notes}",
            scope=scope,
        )
    if threshold_lower >= upper:
        return Assessment(
            VERDICT_PASS,
            basis,
            f"{relationship}: threshold meets the IE lower bound throughout "
            f"the stated ranges{notes}",
            scope=scope,
        )
    return Assessment(
        VERDICT_UNKNOWN,
        basis,
        f"{relationship}: the lower-bound relation is unresolved within the "
        f"declared uncertainties or unit-conversion precision{notes}",
        scope=scope,
        requirements=tuple(
            Requirement(
                "source_information",
                target,
                f"{quantity}.uncertainty",
                (
                    "review or refine these declaration ranges to resolve the overlapping "
                    "threshold-versus-IE relation"
                ),
            )
            for target, quantity in (
                (reaction.id, "threshold_eV"),
                (parent_id, "ionization_energy_eV"),
            )
        ),
    )


def _ionization_bounds(
    evidence: StateEvidence,
) -> tuple[tuple[float, float] | None, tuple[str, ...]]:
    return _energy_property_bounds(evidence, "ionization_energy_eV")


def _energy_property_bounds(
    evidence: StateEvidence,
    name: str,
) -> tuple[tuple[float, float] | None, tuple[str, ...]]:
    """Convert declared ranges; their envelope is not a combined statistical error.

    All trusted declarations remain relevant when their uncertainties differ.
    Different central values, invalid ranges, and note-only uncertainty do not
    support an energy inequality. No uncertainty declares a point, not an
    invented error bar. Sources remain separate rather than being averaged.
    """
    properties = property_offers(evidence, name) if evidence.match == "exact" else []
    return _bounds_from_offers(properties)


def assess_reaction_evidence(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    materials: frozenset[str] = frozenset(),
) -> Assessment:
    result = _reaction_evidence_support(reaction, evidence, materials)
    return replace(
        result,
        proposition="channel_evidence_support",
        scope=(
            "Reviewed support for the exact state-resolved equation and process; "
            "occurrence under the supplied conditions and rate are undetermined."
        ),
    )


def _reaction_evidence_support(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    materials: frozenset[str],
) -> Assessment:
    if reaction.surface is not None and reaction.surface not in materials:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            f"surface material {reaction.surface} has no material record",
            requirements=(
                Requirement(
                    "identity",
                    reaction.surface,
                    "surface_material",
                    "identify the material reservoir participating in this channel",
                ),
            ),
        )
    if conflicts := _reaction_conflict_sources(evidence, "channel_assertion"):
        return Assessment(
            VERDICT_UNKNOWN,
            conflicts,
            "matching channel assertions have conflicting scientific declarations",
            requirements=(
                Requirement(
                    "source_review",
                    reaction.id,
                    "channel_assertion",
                    "resolve the contradictory exact channel assertions",
                ),
            ),
        )
    if evidence.reviewed:
        return Assessment(
            VERDICT_PASS,
            tuple(
                record.label
                for record in evidence.exact_records
                if record.reviewed_for("channel_assertion")
            ),
            "an exact state-resolved equation is listed",
        )
    if evidence.exact_records:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(record.label for record in evidence.exact_records),
            "matching equation records do not carry a reviewed channel assertion",
            requirements=(
                Requirement(
                    "source_review",
                    reaction.id,
                    "channel_assertion",
                    (
                        "review this exact state-resolved equation and process independently of"
                        " its coefficient or energies"
                    ),
                ),
            ),
        )
    if evidence.overlay_datasets:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(dataset.id for dataset in evidence.overlay_datasets),
            "channel-bound numerical datasets do not establish a reviewed channel assertion",
            requirements=(
                Requirement(
                    "source_information",
                    reaction.id,
                    "channel_assertion",
                    (
                        "obtain evidence for the exact equation and process; a channel-bound "
                        "numerical dataset is insufficient"
                    ),
                ),
            ),
        )
    if evidence.total_records:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(record.label for record in evidence.total_records),
            "only a related total-process record is available",
            requirements=(
                Requirement(
                    "source_information",
                    reaction.id,
                    "channel_assertion",
                    (
                        "obtain evidence for the actual products and state-resolved channel, "
                        "rather than a total process"
                    ),
                ),
            ),
        )
    if related := evidence.related_channel_records:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(record.label for record in related),
            "the equation is listed only for a different process or stabilization",
            requirements=(
                Requirement(
                    "source_information",
                    reaction.id,
                    "channel_assertion",
                    "obtain evidence for this actual physical process and exact equation",
                ),
            ),
        )
    if reaction.origin == "attested_only":
        return Assessment(
            VERDICT_UNKNOWN,
            (),
            "attested origin has no recoverable source for the channel assertion",
            requirements=(
                Requirement(
                    "source_information",
                    reaction.id,
                    "channel_assertion",
                    "recover evidence for this exact channel; missing provenance does not deny it",
                ),
            ),
        )
    return Assessment(
        VERDICT_UNKNOWN,
        (),
        "no source lists this exact equation",
        requirements=(
            Requirement(
                "source_information",
                reaction.id,
                "channel_assertion",
                "obtain evidence listing this exact state-resolved equation and process",
            ),
        ),
    )


def coefficient_assessment(use: DataUse) -> Assessment:
    verdict = quantity_availability_verdict(use.status, (item.status for item in use.datasets))
    basis = (
        (use.dataset_id,)
        if use.dataset_id is not None
        else tuple(item.dataset_id for item in use.datasets)
    )
    return Assessment(
        verdict,
        basis,
        use.reason,
        "rate_coefficient_availability",
        (
            "A usable rate coefficient in the supplied evidence under supplied "
            "conditions; probability or "
            "curve availability is reported separately in data_use and does not "
            "establish channel occurrence."
        ),
    )


def _electron_charge_participants(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    pattern: bool | None,
    evidence: dict[str, StateEvidence],
    aliases: Mapping[str, str] | None,
) -> _RelationParticipants:
    """Resolve the actual gas-phase whole-species electron charge step.

    A corresponding ionic excitation can only raise the ground ionic energy;
    a different structure or phase has no such bound from this parent IE.
    The electron pattern checks the formula and charge change. The IE model
    also needs the corresponding ground ionic endpoint.
    """
    if reaction.family != "electron" or pattern is not True:
        return _RelationParticipants(pattern)
    parent = next(
        participant_states[term.species] for term in reaction.reactants if term.species != ELECTRON
    )
    product = next(
        participant_states[term.species] for term in reaction.products if term.species != ELECTRON
    )
    if parent.state.kind != "ground" or product.state.scope not in {"level", "term"}:
        return _RelationParticipants(pattern)
    ionization = reaction.process == "ionization"
    if not ionization and (parent.charge != 0 or product.state.kind != "ground"):
        return _RelationParticipants(pattern)
    ground = (
        product
        if product.state.kind == "ground"
        else candidate_state(
            product.composition, product.charge, phase=product.phase, structure=product.structure
        )
    )
    quantity = "ionization_energy_eV" if ionization else "electron_affinity_eV"
    matched = _charge_endpoint_evidence(
        parent, ground, evidence.get(parent.id), quantity, aliases, participant_states
    )
    return (
        _RelationParticipants(
            pattern,
            ionization_parent=parent if ionization else None,
            scoped_evidence={parent.id: matched},
            related_states={parent.id: ground.id} if ground.id in participant_states else {},
        )
        if matched is not None
        else _RelationParticipants(pattern)
    )


def _charge_endpoint_evidence(
    reference: StateCandidate,
    charged: StateCandidate,
    matched: StateEvidence | None,
    quantity: str,
    aliases: Mapping[str, str] | None,
    states: Mapping[str, StateCandidate],
) -> StateEvidence | None:
    """Scope a charge-step declaration to these gas ground endpoints."""
    named = charge_pair_requires_name(reference, charged, quantity)
    if named is None:
        return None
    if not named:
        references = states if charged.id in states else {**states, charged.id: charged}
        ordinary = ordinary_charge_partner(reference, references, quantity)
        named = ordinary is None or ordinary.id != charged.id
    scoped = paired_property_evidence(
        matched or StateEvidence("none", ()),
        quantity,
        reference.id,
        charged.id,
        aliases,
        require_named=named,
    )
    if not named or (scoped.match == "exact" and usable_property_records(scoped, quantity)):
        return scoped
    return None


def _energy_feasibility(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
) -> tuple[str, float | None, Assessment | None] | None:
    """Check electron binding or a comparable defect, never channel occurrence."""

    if reaction.process == "attachment":
        return _attachment_feasibility(reaction, evidence) if participants.scoped_evidence else None
    if reaction.process in CHARGE_DEFECT_PROCESSES:
        return _charge_transfer_feasibility(reaction, participants.charge_pair, evidence)
    return None


def _attachment_feasibility(
    reaction: ReactionCandidate,
    evidence: dict[str, StateEvidence],
) -> tuple[str, float | None, Assessment | None] | None:
    parent = next(
        (term.species for term in reaction.reactants if term.species != ELECTRON),
        None,
    )
    if parent is None:
        return None
    record = _energy_record(evidence.get(parent), "electron_affinity_eV")
    matched = evidence.get(parent)
    if matched is None:
        return None
    binding = _electron_binding_support(matched)
    value = None if record is None else _selected_eV_value(record, "electron_affinity_eV")
    if binding.verdict == VERDICT_FAIL:
        binding = replace(
            binding,
            message="direct attachment into the ground parent anion requires electron binding; "
            + binding.message,
        )
    if binding.verdict == VERDICT_PASS:
        binding = replace(
            binding,
            message=binding.message + "; stabilization, rate and occurrence are undetermined",
        )
    if binding.verdict == VERDICT_UNKNOWN and not binding.requirements:
        binding = replace(
            binding,
            requirements=energy_requirements(
                parent,
                matched,
                "electron_affinity_eV",
                related_state=reaction.products[0].species,
            ),
        )
    return (
        "electron_affinity_eV",
        value,
        binding,
    )


def _charge_transfer_feasibility(
    reaction: ReactionCandidate,
    pair: tuple[StateCandidate, StateCandidate, StateCandidate] | None,
    evidence: dict[str, StateEvidence],
) -> tuple[str, float | None, Assessment | None] | None:
    if pair is None:
        return None
    ion, donor_state, acceptor_state = pair
    if donor_state.key == acceptor_state.key:
        return ("charge_transfer_energy_defect_eV", 0.0, None)
    property_name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
    donor = _energy_record(evidence.get(donor_state.id), property_name)
    acceptor = _energy_record(evidence.get(acceptor_state.id), property_name)
    if donor is None or acceptor is None:
        return None
    return _charge_transfer_declared_defect(reaction, donor, acceptor, property_name)


def _charge_transfer_participants(
    reaction: ReactionCandidate,
    participant_states: Mapping[str, StateCandidate],
    pattern: bool | None,
    evidence: dict[str, StateEvidence],
    aliases: Mapping[str, str] | None,
) -> _RelationParticipants:
    """Resolve the gas-ground IE/EA defect model for the actual channel.

    Pattern agreement concerns the represented charge transfer, while this
    narrower correspondence fixes the states whose IE/EA may be subtracted.
    Scalar calculation, declaration ranges and prerequisite reporting consume
    this same result; no extra data can repair a different physical relation.
    """
    unsupported = (
        Requirement(
            "external_models",
            reaction.id,
            "charge_transfer_energy_relation",
            "the implemented IE/EA defect relation requires a singly charged gas "
            "ground ion, a gas ground neutral and their corresponding unchanged-structure "
            "ground products; these actual participants need another energy model",
        ),
    )
    participants = [
        participant_states[term.species]
        for term in (*reaction.reactants, *reaction.products)
        if term.species != ELECTRON
    ]
    if (
        pattern is not True
        or reaction.surface is not None
        or any(
            state.state.kind != "ground"
            or state.phase != "gas"
            or state.state.scope not in {"level", "term"}
            for state in participants
        )
        or any(term.n != 1 for term in (*reaction.reactants, *reaction.products))
    ):
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    reactants = [participant_states[term.species] for term in reaction.reactants]
    ion = next((state for state in reactants if state.charge), None)
    target = next((state for state in reactants if state.charge == 0), None)
    if ion is None or target is None or abs(ion.charge) != 1:
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    products = [participant_states[term.species] for term in reaction.products]
    donor = next((state for state in products if state.charge == 0), None)
    product = next((state for state in products if state.charge == ion.charge), None)
    if donor is None or product is None:
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
    scoped = {}
    related_states = {}
    for neutral, charged, start in ((donor, ion, ion), (target, product, target)):
        requires_name = charge_pair_requires_name(neutral, charged, name)
        if requires_name is None:
            return _RelationParticipants(pattern, charge_requirements=unsupported)
        matched = _charge_endpoint_evidence(
            neutral, charged, evidence.get(neutral.id), name, aliases, participant_states
        )
        if matched is None:
            return _RelationParticipants(
                pattern,
                charge_requirements=(
                    Requirement(
                        "identity",
                        start.id,
                        "charge_transfer_ground_correspondence",
                        f"identify the corresponding ground pair {neutral.id} and {charged.id} "
                        f"by structure or a qualified, endpoint-specific {name} declaration",
                    ),
                ),
            )
        scoped[neutral.id] = matched
        related_states[neutral.id] = charged.id
    return _RelationParticipants(
        pattern,
        charge_pair=(ion, donor, target),
        scoped_evidence=scoped,
        related_states=related_states,
    )


def _charge_transfer_declared_defect(
    reaction: ReactionCandidate,
    donor: StateRecord,
    acceptor: StateRecord,
    property_name: str,
) -> tuple[str, float | None, Assessment | None] | None:
    donor_energy = _selected_eV_value(donor, property_name)
    acceptor_energy = _selected_eV_value(acceptor, property_name)
    if donor_energy is None or acceptor_energy is None:
        return None
    defect = (
        acceptor_energy - donor_energy
        if property_name == "ionization_energy_eV"
        else donor_energy - acceptor_energy
    )
    if not isfinite(defect):
        return (
            "charge_transfer_energy_defect_eV",
            None,
            Assessment(
                VERDICT_UNKNOWN,
                (donor.label, acceptor.label),
                "charge-transfer energy difference is not finite",
                requirements=(
                    Requirement(
                        "external_models",
                        reaction.id,
                        "charge_transfer_energy_budget",
                        "evaluate this energy difference with a numerical representation "
                        "supporting these declarations",
                    ),
                ),
            ),
        )
    return (
        "charge_transfer_energy_defect_eV",
        defect,
        None,
    )


def _penning_energy_relation(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
    collision: CollisionCondition | None,
) -> tuple[Assessment, dict[str, float]]:
    """Check N* + M -> N(ground) + M+(ground) + e energy declarations.

    The excitation-minus-IE relation applies only to those actual identities.
    Excited products, chemical rearrangement, and lumped populations require
    another energy model. IUPAC defines the unchanged-species transfer in
    https://goldbook.iupac.org/terms/view/12520 . Range differences use the
    envelope of independent declarations, without assuming error correlations.
    """
    outside = (
        Assessment(VERDICT_NA, (), collision.point_exclusion.reason)
        if collision is not None and collision.point_exclusion is not None
        else None
    )
    pair = participants.penning_pair
    if pair is None:
        if outside is not None:
            return outside, {}
        return Assessment(
            VERDICT_UNKNOWN,
            (),
            "Penning excitation-minus-IE relation requires a resolved neutral donor, "
            "a neutral ground-state target, and their corresponding ground-state products",
            requirements=(
                Requirement(
                    "external_models",
                    reaction.id,
                    "penning_energy_relation",
                    (
                        "the current excitation-minus-IE model does not cover these actual "
                        "identities or state resolutions"
                    ),
                ),
            ),
        ), {}
    excited_id, target_id = pair
    excited_record = _energy_record(evidence.get(excited_id), "excitation_energy_eV")
    target_record = _energy_record(evidence.get(target_id), "ionization_energy_eV")
    excitation = (
        None
        if excited_record is None
        else _selected_eV_value(excited_record, "excitation_energy_eV")
    )
    ionization = (
        None if target_record is None else _selected_eV_value(target_record, "ionization_energy_eV")
    )
    excitation_bounds, excitation_sources = _energy_property_bounds(
        evidence.get(excited_id, StateEvidence("none", ())), "excitation_energy_eV"
    )
    ionization_bounds, ionization_sources = _energy_property_bounds(
        evidence.get(target_id, StateEvidence("none", ())), "ionization_energy_eV"
    )
    basis = tuple(sorted(set(excitation_sources + ionization_sources)))
    available = None if excitation is None or ionization is None else excitation - ionization
    values = (
        {"penning_available_energy_eV": available}
        if available is not None and isfinite(available)
        else {}
    )
    if outside is not None:
        return replace(outside, basis=basis) if values else outside, values
    if available is None:
        missing = tuple(
            requirement
            for state_id, name, value in (
                (excited_id, "excitation_energy_eV", excitation),
                (target_id, "ionization_energy_eV", ionization),
            )
            if value is None
            for requirement in energy_requirements(
                state_id,
                evidence.get(state_id),
                name,
                related_state=participants.related_states.get(state_id),
            )
        )
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            "reviewed Penning energy evidence is missing",
            requirements=missing,
        ), {}
    if not values:
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            "Penning energy difference is not finite",
            requirements=(
                Requirement(
                    "external_models",
                    reaction.id,
                    "penning_energy_budget",
                    (
                        "evaluate the energy difference with a numerical representation "
                        "supporting these declarations"
                    ),
                ),
            ),
        ), {}
    if excitation_bounds is None or ionization_bounds is None:
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            "Penning energy declarations have conflicting values or invalid or unspecified "
            "uncertainty ranges",
            requirements=tuple(
                Requirement(
                    "source_review",
                    state_id,
                    f"{name}.uncertainty",
                    "provide valid, consistent declaration ranges for this energy quantity",
                )
                for state_id, name, bounds in (
                    (excited_id, "excitation_energy_eV", excitation_bounds),
                    (target_id, "ionization_energy_eV", ionization_bounds),
                )
                if bounds is None
            ),
        ), values
    has_uncertainty = all(
        prop.uncertainty is not None
        for state_id, name in (
            (excited_id, "excitation_energy_eV"),
            (target_id, "ionization_energy_eV"),
        )
        for prop in property_choices(evidence[state_id], name)
    )
    return _penning_budget(
        reaction,
        collision,
        excitation_bounds,
        ionization_bounds,
        basis,
        has_uncertainty,
    ), values


def _penning_budget(
    reaction: ReactionCandidate,
    collision: CollisionCondition | None,
    excitation_bounds: tuple[float, float],
    ionization_bounds: tuple[float, float],
    basis: tuple[str, ...],
    has_uncertainty: bool,
) -> Assessment:
    # Nonnegative kinetic energy can only help the lower bound. A failed
    # conversion of a supplied condition cannot be treated as zero energy.
    if collision is not None and collision.relative_eV is None and collision.requirements:
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            calculation_reason(collision.requirements),
            requirements=collision.requirements,
        )
    kinetic = (collision.relative_eV if collision else None) or 0.0
    lower = excitation_bounds[0] + kinetic - ionization_bounds[1]
    upper = excitation_bounds[1] + kinetic - ionization_bounds[0]
    if not isfinite(lower) or not isfinite(upper):
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            "Penning energy budget is not finite",
            requirements=(
                Requirement(
                    "external_models",
                    reaction.id,
                    "penning_energy_budget",
                    (
                        "evaluate the energy budget with a numerical representation supporting "
                        "these declarations"
                    ),
                ),
            ),
        )
    relationship = f"Penning declared available-energy range [{lower:.15g}, {upper:.15g}] eV"
    scope = (
        "Declared energy consistency; confidence, correlations, collision-"
        "energy uncertainty, probability and occurrence are undetermined."
    )
    if collision is None:
        scope = "Internal excitation and ionization energies only; kinetic energy is not included."
    if not has_uncertainty:
        scope += (
            " Undeclared measurement uncertainties permit a nominal comparison only"
            " and are not zero errors."
        )
    note = "; " + scope
    if lower >= 0.0:
        return Assessment(
            VERDICT_PASS,
            basis,
            relationship + ": the energy requirement is met throughout that range" + note,
            scope=scope,
        )
    if (
        (collision is None or collision.relative_eV is not None)
        and upper < 0.0
        and not isclose(
            excitation_bounds[1] + kinetic, ionization_bounds[0], rel_tol=1e-12, abs_tol=0.0
        )
    ):
        return Assessment(
            VERDICT_FAIL,
            basis,
            relationship
            + (
                ": internal excitation alone cannot supply the ionization energy"
                if collision is None
                else ": the specified collision energy is insufficient throughout that range"
            )
            + note,
            scope=scope,
        )
    return Assessment(
        VERDICT_UNKNOWN,
        basis,
        relationship
        + (
            ": collision energy is needed to test this internal-energy deficit"
            if upper < 0.0 and collision is not None and collision.relative_eV is None
            else ": the energy requirement is unresolved within uncertainty or unit-conversion "
            "precision"
        )
        + note,
        scope=scope,
        requirements=(
            Requirement(
                "user_inputs",
                reaction.id,
                "collision_energy_eV",
                "provide a specified collision energy to test this internal-energy deficit",
            )
            if upper < 0.0 and collision is not None and collision.relative_eV is None
            else Requirement(
                "source_information",
                reaction.id,
                "penning_energy_uncertainty",
                (
                    "obtain excitation and ionization ranges that resolve their overlapping"
                    " energy budget"
                ),
            ),
        ),
    )


def _energy_record(evidence: StateEvidence | None, quantity: str) -> StateRecord | None:
    """Keep the actual record selected for this energy and its own provenance."""
    if evidence is None or evidence.match != "exact":
        return None
    offers = property_offers(evidence, quantity)
    if not offers or property_declarations_conflict(quantity, [prop for _, prop in offers]):
        return None
    record, _ = min(offers, key=preferred_property_key)
    return record


def _relation_energy_quantities(
    reaction: ReactionCandidate,
    matched: _RelationParticipants,
) -> dict[str, str]:
    if matched.charge_pair is not None:
        ion, donor, target = matched.charge_pair
        if donor.key == target.key:
            return {}
        name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
        return {donor.id: name, target.id: name}
    if matched.penning_pair is not None:
        donor_id, target_id = matched.penning_pair
        return {donor_id: "excitation_energy_eV", target_id: "ionization_energy_eV"}
    if reaction.process in {"ionization", "attachment"}:
        heavy_parents = [term.species for term in reaction.reactants if term.species != ELECTRON]
        if len(heavy_parents) == 1:
            name = (
                "ionization_energy_eV"
                if reaction.process == "ionization"
                else "electron_affinity_eV"
            )
            return {heavy_parents[0]: name}
    return {}


def _reaction_energy_conflicts(
    reaction: ReactionCandidate,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
) -> tuple[str, ...]:
    """Explain conflicting input quantities without denying independent relations."""
    conflicts = []
    for state_id, name in _relation_energy_quantities(reaction, participants).items():
        matched = evidence.get(state_id)
        if matched is None or matched.match != "exact":
            continue
        compared = property_choices(matched, name)
        if property_declarations_conflict(name, compared):
            conflicts.append(f"{state_id}:{name}")
    return tuple(sorted(conflicts))
