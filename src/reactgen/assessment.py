"""Explicit propositions about candidate equations, evidence, and energy.

Numerical-data use is a separate result: unusable data never deny a reaction.
An energy value alone is not a positive feasibility judgement.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from math import isclose, isfinite
from typing import TYPE_CHECKING

from reactgen.case import DEFAULT_SCREENING_LAYERS, Conditions, Screening
from reactgen.chemistry import (
    candidate_state,
    parse_equation,
)
from reactgen.data_requests import DataRequest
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
    ReactionCandidate,
    Requirement,
    ScientificRecordReference,
    StateCandidate,
    ThermochemicalCalculation,
    coefficient_availability_verdict,
    participant_support_verdict,
)
from reactgen.numeric import DataUse
from reactgen.process import (
    ProcessMatch,
    directional_level_consistency,
    directional_level_orientation,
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
    qualified_thermal_representation,
    reaction_quantity_offers,
    screening_inputs,
    state_selection_requirement,
    thermo_choices,
    thermo_offers,
    thermo_physical_key,
    usable_property_records,
)
from reactgen.reaction_quantities import (
    ReactionContext,
    _complete_level_groups,
    _formation_group_record,
    _formation_property_groups,
    _screening_property_issues,
    _screening_reference_states,
    _selected_eV_value,
)
from reactgen.records import (
    Property,
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    channel_energy_status,
    energy_declarations_agree,
    energy_properties_equivalent,
    property_energy_bounds,
    property_usable_for,
    qualified_channel_energy,
    reaction_energy_definition_compatible,
    review_scope_covers,
    scientific_reaction_content,
    selectable_state_record_id,
    zero_kelvin_reference_compatible,
)
from reactgen.screening import (
    COLLISION_CONDITION_NOT_APPLICABLE,
    CollisionCondition,
    CompleteLevelGroup,
    calculation_reason,
    resolve_collision,
)
from reactgen.selection import (
    DataSelection,
)
from reactgen.state_support import (
    _bounds_from_offers as _bounds_from_offers,
)
from reactgen.state_support import (
    _electron_binding_support as _electron_binding_support,
)
from reactgen.state_support import (
    _state_identity_requirements as _state_identity_requirements,
)
from reactgen.state_support import (
    _state_support_claims as _state_support_claims,
)
from reactgen.state_support import (
    assess_state as assess_state,
)
from reactgen.state_support import (
    assess_state_consistency as assess_state_consistency,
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
    calculation_sources: dict[str, ReactionRecord] = field(default_factory=dict)
    referenced_state_records: dict[str, tuple[StateRecord, ...]] = field(default_factory=dict)
    calculation_reference_state_ids: tuple[str, ...] = ()
    complete_level_groups: dict[str, CompleteLevelGroup] = field(default_factory=dict)
    quantity_results: dict[str, QuantityResult] = field(default_factory=dict)
    quantity_source_index: dict[str, StateRecord | ReactionRecord] | None = field(
        default=None, repr=False
    )
    conditions: Conditions | None = None
    data_selection: DataSelection | None = None
    evidence_fingerprint: str | None = None
    reaction_context: ReactionContext | None = field(default=None, repr=False)

    def _baseline_results(self, target: str | None = None) -> tuple[QuantityResult, ...]:
        from reactgen.quantities import is_baseline

        if self.conditions is None:
            return ()
        point = self.conditions.document()
        return tuple(
            result
            for result in self.quantity_results.values()
            if (target is None or result.request.target == target)
            and is_baseline(result.request, point)
        )

    @property
    def thermochemical_calculations(self) -> dict[str, dict[str, ThermochemicalCalculation]]:
        result: dict[str, dict[str, ThermochemicalCalculation]] = {
            target: {} for target in self.reaction_assessments
        }
        for outcome in self._baseline_results():
            if isinstance(outcome.payload, ThermochemicalCalculation):
                result[outcome.request.target][outcome.request.quantity] = outcome.payload
        return result

    @property
    def data_use(self) -> dict[str, DataUse]:
        return {
            outcome.request.target: outcome.payload
            for outcome in self._baseline_results()
            if isinstance(outcome.payload, DataUse)
        }

    @property
    def collision_properties(self) -> dict[str, dict[str, dict]]:
        from reactgen.records import COLLISION_PROPERTY_UNITS

        result: dict[str, dict[str, dict]] = {}
        for outcome in self._baseline_results():
            request, payload = outcome.request, outcome.payload
            if request.quantity not in COLLISION_PROPERTY_UNITS or not isinstance(payload, dict):
                continue
            if "records" in payload:
                result.setdefault(request.target, {})[request.quantity] = {
                    name: payload[name] for name in ("unit", "value", "records")
                } | {"status": "qualified" if outcome.status == "available" else outcome.status}
        return result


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
        if "energy" in layers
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
    state_assessments = {
        state_id: {"consistency": assess_state_consistency(state)}
        for state_id, state in candidates.states.items()
    }
    inputs = ReactionContext(
        candidates,
        catalog,
        selection,
        energy_states,
        energy_evidence,
        state_assessments,
        groups,
    )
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
        if directions or {"energy", "thermochemistry"}.intersection(layers)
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
        evidence_fingerprint=catalog.fingerprint,
        reaction_context=inputs,
    )
    context = _AssessmentContext(
        candidates,
        catalog,
        conditions,
        selection,
        state_evidence,
        state_assessments,
        groups,
        inputs,
        result,
    )
    stages = {
        "state": context.evaluate_state_support,
        "thermochemistry": context.evaluate_thermochemistry,
        "kinetics": context.evaluate_kinetics,
        "energy": context.evaluate_collision_energy,
        "reaction_evidence": context.evaluate_reaction_evidence,
    }
    for layer in layers:
        stages[layer](reactions)
    context.check_level_directions(directions, energy_evaluated="energy" in layers)
    from reactgen.quantities import available_state_properties

    available_state_properties(result)
    requested_references = (
        reference_evidence.keys() & (selection.targets if selection else {}).keys()
    )
    reaction_sources, state_sources = _calculation_declarations(
        result.thermochemical_calculations,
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
    collision: CollisionCondition | None = None

    @property
    def conservation(self) -> Assessment:
        return self.assessments["conservation"]


def _prepare_reaction(
    reaction: ReactionCandidate,
    catalog: EvidenceCatalog,
    selection: DataSelection | None,
    inputs: ReactionContext,
) -> _ReactionEvaluation:
    facts = inputs.facts[reaction.id]
    return _ReactionEvaluation(
        reaction,
        replace(catalog.reaction(reaction), selection=selection, target=reaction.id),
        facts.process,
        {"consistency": facts.consistency, "conservation": facts.conservation},
    )


@dataclass
class _AssessmentContext:
    candidates: CandidateSet
    catalog: EvidenceCatalog
    conditions: Conditions
    selection: DataSelection | None
    state_evidence: dict[str, StateEvidence]
    state_assessments: dict[str, dict[str, Assessment]]
    groups: dict[str, CompleteLevelGroup]
    inputs: ReactionContext
    evaluation: Evaluation

    def collision_for(self, item: _ReactionEvaluation) -> CollisionCondition:
        if item.collision is None:
            item.collision = resolve_collision(
                item.reaction,
                self.candidates.states,
                self.inputs.values,
                self.conditions,
                property_issues=self.inputs.issues,
            )
        return item.collision

    def evaluate_state_support(self, reactions: list[_ReactionEvaluation]) -> None:
        for state_id, state in self.candidates.states.items():
            self.state_assessments[state_id].update(
                _state_support_claims(
                    state, self.inputs.states, self.inputs.evidence, self.inputs.related_aliases
                )
            )
        for item in reactions:
            item.assessments["state"] = assess_reaction_states(
                item.reaction, self.state_assessments
            )

    def evaluate_thermochemistry(self, reactions: list[_ReactionEvaluation]) -> None:
        for state_id, state in self.candidates.states.items():
            self.state_assessments[state_id]["thermochemistry"] = assess_state_thermochemistry(
                state, self.state_evidence[state_id]
            )
        for item in reactions:
            claim, _ = assess_thermochemistry(
                item.reaction,
                self.candidates,
                self.state_evidence,
                item.evidence,
                self.conditions,
                conservation=item.conservation,
                process=item.process,
                collision=self.collision_for(item),
                related_aliases=self.inputs.related_aliases,
            )
            item.assessments["thermochemistry"] = claim

    def evaluate_kinetics(self, reactions: list[_ReactionEvaluation]) -> None:
        from reactgen.quantities import resolve

        for item in reactions:
            outcome = resolve(
                DataRequest(item.reaction.id, "rate_coefficient"),
                candidates=self.candidates,
                evaluation=self.evaluation,
                catalog=self.catalog,
                conditions=self.conditions,
            )
            if not isinstance(outcome.payload, DataUse):
                raise TypeError("coefficient evaluation must return a DataUse")
            item.assessments["kinetics"] = kinetics_assessment(outcome.payload)

    def evaluate_reaction_evidence(self, reactions: list[_ReactionEvaluation]) -> None:
        for item in reactions:
            item.assessments["reaction_evidence"] = assess_reaction_evidence(
                item.reaction, item.evidence, self.catalog.materials
            )

    def evaluate_collision_energy(self, reactions: list[_ReactionEvaluation]) -> None:
        from reactgen.quantities import energy_quantities

        for item in reactions:
            claims = energy_quantities(item.reaction, self.evaluation)
            if "energy" not in claims:
                raise RuntimeError("collision screening returned no energy assessment")
            item.assessments.update(claims)

    def check_level_directions(
        self, reactions: list[_ReactionEvaluation], *, energy_evaluated: bool
    ) -> None:
        from reactgen.quantities import bound_request, energy_quantities

        for item in reactions:
            if not energy_evaluated and item.process.level_transitions:
                energy_quantities(item.reaction, self.evaluation, direction_only=True)
            request = bound_request(
                DataRequest(item.reaction.id, "level_gap_1_eV"), self.conditions
            )
            outcome = self.evaluation.quantity_results.get(request.key)
            gap = outcome.payload if outcome is not None else None
            item.assessments["consistency"] = directional_level_consistency(
                item.reaction,
                self.candidates.states,
                item.assessments["consistency"],
                item.process.level_transitions,
                gap if isinstance(gap, ThermochemicalCalculation) else None,
            )


def _calculation_declarations(
    calculations: dict[str, dict[str, ThermochemicalCalculation]],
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
        for collection in calculations.values()
        for calculation in collection.values()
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
        for collection in calculations.values()
        for calculation in collection.values()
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
    calculations: dict[str, dict[str, ThermochemicalCalculation]],
    reaction_records: tuple[ReactionRecord, ...],
    used_records: dict[tuple[str, str], set[str]],
) -> dict[str, ReactionRecord]:
    requested_relations = {
        requirement.target
        for collection in calculations.values()
        for calculation in collection.values()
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
    selected = _preferred_state(state.id, {state.id: evidence})
    sources, conflicts = _thermochemical_representation_sources(state, evidence, selected)
    if sources:
        note = "a non-conflicting reviewed thermochemical representation is available"
        if conflicts:
            note += "; other thermochemical declarations conflict: " + ", ".join(conflicts)
        note += "; applicability at a specified temperature is undetermined"
        return Assessment(VERDICT_PASS, sources, note, proposition)
    if conflicts:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "reviewed thermochemical declarations conflict: " + ", ".join(conflicts),
            proposition,
            requirements=tuple(
                Requirement(
                    "source_review",
                    state.id,
                    quantity,
                    "resolve the conflicting scientific declarations for this quantity",
                )
                for quantity in conflicts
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
    if (
        selected is not None
        and selected.thermo is not None
        and (selected.thermo.phase != state.phase)
    ):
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


def _thermochemical_representation_sources(
    state: StateCandidate, evidence: StateEvidence, selected: StateRecord | None
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    sources = set()
    conflicts = set()
    for offers in _formation_property_groups(evidence, all_gas=state.phase == "gas").values():
        record, issues = _formation_group_record(state, offers)
        if issues:
            conflicts.add(FORMATION_ENTHALPY)
        if record is not None:
            prop = record.properties[FORMATION_ENTHALPY]
            sources.add(prop.source or record.label)
    if len({thermo_physical_key(item) for item in thermo_choices(evidence)}) > 1:
        conflicts.add("NASA7")
    if selected is not None and (model := qualified_thermal_representation(selected)) is not None:
        sources.add(model.source or selected.label)
    return tuple(sorted(sources)), tuple(sorted(conflicts))


def assess_reaction_states(
    reaction: ReactionCandidate,
    state_assessments: dict[str, dict[str, Assessment]],
) -> Assessment:
    """Aggregate the named participant claims, retaining their distinct propositions.

    A bound anion supported by EA and an observed state supported by an
    existence assertion are different claims. Their aggregate says only that
    the participant claims pass; it does not promote EA to an observation.
    """
    participants = tuple(
        sorted(
            {
                term.species
                for term in (*reaction.reactants, *reaction.products)
                if term.species != ELECTRON
            }
        )
    )
    verdicts = [state_assessments[state_id]["state"] for state_id in participants]
    proposition = "participant_state_support"
    scope = (
        "Aggregate of the named participant state claims; electron binding is "
        "not observational existence, population or channel occurrence."
    )
    dependencies = tuple((state_id, "state") for state_id in participants)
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
        ("reactant and product State assessments",),
        "all named participant state claims are supported within their individual scopes",
        proposition=proposition,
        scope=scope,
        dependencies=dependencies,
    )


_CHARGE_DEFECT_PROCESSES = {"charge_exchange", "resonant_charge_exchange"}
_CHARGE_DEFECT_PROPOSITION = (
    "charge_transfer_energy_defect_consistency",
    "Consistency of comparable products-minus-reactants internal-energy defects; "
    "rates and occurrence are undetermined.",
)
_REACTION_ENERGY_PROPOSITIONS = {
    "elastic": (
        "elastic_internal_energy_identity",
        "Identity of participant internal energies; translational energy transfer, "
        "probability and occurrence are undetermined.",
    ),
    "ionization": (
        "ionization_threshold_lower_bound",
        "Consistency of a declared threshold with the ground-parent ionization "
        "lower bound; rates and occurrence are undetermined.",
    ),
    "penning_ionization": (
        "penning_energy_requirement",
        "Declared excitation, ionization and specified collision-energy budget; "
        "probabilities and occurrence are undetermined.",
    ),
    "attachment": (
        "ground_anion_electron_binding",
        "Electron binding of the corresponding ground anion; stabilization, "
        "rate and occurrence are undetermined.",
    ),
    **dict.fromkeys(_CHARGE_DEFECT_PROCESSES, _CHARGE_DEFECT_PROPOSITION),
}


@dataclass(frozen=True)
class _RelationParticipants:
    """Participant identities used by the declaration comparisons."""

    pattern: bool | None
    ionization_parent: StateCandidate | None = None
    charge_pair: tuple[StateCandidate, StateCandidate, StateCandidate] | None = None
    charge_requirements: tuple[Requirement, ...] = ()
    penning_pair: tuple[str, str] | None = None
    scoped_evidence: dict[str, StateEvidence] = field(default_factory=dict)
    charge_partners: dict[str, str] = field(default_factory=dict)


def _relation_participants(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    process: ProcessMatch,
    evidence: dict[str, StateEvidence],
    aliases: Mapping[str, str] | None,
) -> _RelationParticipants:
    pattern = process.pattern
    if reaction.process in {"ionization", "attachment"}:
        return _electron_charge_participants(reaction, candidates, pattern, evidence, aliases)
    if reaction.process in _CHARGE_DEFECT_PROCESSES:
        return _charge_transfer_participants(reaction, candidates, pattern, evidence, aliases)
    if reaction.process == "penning_ionization":
        offers = [
            (donor, target, ion, matched)
            for roles in process.collision_roles
            for target, ion, donor, ground in (
                (roles.target, roles.product, roles.partner, roles.partner_product),
            )
            if candidates.states[target].charge == candidates.states[donor].charge == 0
            and all(
                candidates.states[name].state.kind == "ground" for name in (target, ion, ground)
            )
            and all(
                candidates.states[name].phase == "gas"
                and candidates.states[name].state.resolution == "resolved"
                for name in (target, ion, donor, ground)
            )
            and endpoint_structure_matches(
                physical_state_key(candidates.states[donor]),
                physical_state_key(candidates.states[ground]),
            )
            if (
                matched := _charge_endpoint_evidence(
                    candidates.states[target],
                    candidates.states[ion],
                    evidence.get(target),
                    "ionization_energy_eV",
                    aliases,
                    candidates.states,
                )
            )
            is not None
        ]
        if len(offers) == 1:
            donor, target, ion, matched = offers[0]
            return _RelationParticipants(
                pattern,
                penning_pair=(donor, target),
                scoped_evidence={target: matched},
                charge_partners={target: ion},
            )
    return _RelationParticipants(pattern)


def assess_thermochemistry(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    conditions: Conditions,
    *,
    conservation: Assessment,
    process: ProcessMatch,
    collision: CollisionCondition | None = None,
    related_aliases: Mapping[str, str] | None = None,
) -> tuple[Assessment, dict[str, float]]:
    """Assess declared energy relations from explicit equation and process facts."""
    proposition, scope = _REACTION_ENERGY_PROPOSITIONS.get(
        reaction.process,
        (
            "reaction_energy_relation",
            "No implemented energy relation for this process; calculated enthalpy, "
            "Gibbs energy or equilibrium constants alone do not establish occurrence.",
        ),
    )
    if conservation.verdict == VERDICT_FAIL:
        reason = "reaction thermochemistry requires a conserved equation"
        return (
            Assessment(
                VERDICT_NA,
                ("assessment:conservation",),
                reason,
                proposition=proposition,
                scope="Thermochemistry of conserved reaction equations.",
            ),
            {},
        )
    participants = _relation_participants(
        reaction, candidates, process, state_evidence, related_aliases
    )
    state_evidence = state_evidence | participants.scoped_evidence
    source_values, source_conflicts = _source_energy_values(reaction, candidates, reaction_evidence)
    result, values = _assess_energy_relation(
        reaction,
        candidates,
        participants,
        state_evidence,
        reaction_evidence,
        conditions,
        source_values,
        source_conflicts,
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
            + ", ".join(conflicts),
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
    parent = _preferred_state(parent_id, states)
    if parent is None or _selected_eV_value(parent, "ionization_energy_eV") is None:
        requirements.extend(
            energy_requirements(
                parent_id,
                states.get(parent_id),
                "ionization_energy_eV",
                related_state=participants.charge_partners.get(parent_id),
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
    request = DataRequest(reaction_id, quantity)
    if not reaction_quantity_offers(evidence, quantity) and reaction_quantity_offers(
        evidence, quantity, apply_selection=False
    ):
        return (
            Requirement(
                "source_selection",
                reaction_id,
                quantity,
                "choose an eligible record or relax data_selection; qualified declarations "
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
    policy = evidence.selection.for_quantity(quantity, reaction_id) if evidence.selection else None
    reviewed = [
        prop
        for record, prop in active
        if property_usable_for(record, quantity, allow_checked_calculation=checked_use(policy))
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
                related_state=participants.charge_partners.get(parents[0]),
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
    if reaction.process in _CHARGE_DEFECT_PROCESSES:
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
        record = _preferred_state(state_id, states)
        if record is None or _selected_eV_value(record, name) is None:
            requirements.extend(
                energy_requirements(
                    state_id,
                    states.get(state_id),
                    name,
                    related_state=participants.charge_partners.get(state_id),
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
    candidates: CandidateSet,
    participants: _RelationParticipants,
    state_evidence: dict[str, StateEvidence],
    reaction_evidence: ReactionEvidence,
    conditions: Conditions,
    source_values: dict[str, float],
    source_conflicts: tuple[str, ...],
    collision: CollisionCondition | None,
) -> tuple[Assessment, dict[str, float]]:
    """Check comparable energy relations; values alone do not prove occurrence."""
    values = dict(source_values)
    identity = _identity_energy(reaction, candidates, participants, state_evidence)
    if identity is not None:
        values[identity[0]] = identity[1]
    if reaction.process == "penning_ionization":
        if collision is None:
            screening_values = screening_inputs(state_evidence, candidates.states)
            collision = resolve_collision(
                reaction,
                candidates.states,
                screening_values,
                conditions,
                property_issues=_screening_property_issues(
                    state_evidence,
                    screening_values,
                    screening_inputs(state_evidence, candidates.states, apply_selection=False),
                ),
            )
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
        reaction, participants, values, reaction_evidence, state_evidence, source_conflicts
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
        reaction_evidence.sources,
        note,
        requirements=requirements,
    ), values


def _source_energy_values(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    evidence: ReactionEvidence,
) -> tuple[dict[str, float], tuple[str, ...]]:
    """Return usable declarations and the quantities excluded by disagreement.

    A relation decides which quantities it needs. A threshold disagreement
    must not invalidate a delta-E comparison, or the reverse.
    """
    values = {}
    conflicts = []
    for attribute, name in (("threshold_eV", "threshold_eV"), ("delta_e_eV", "source_delta_e_eV")):
        if _reaction_claim_conflicts(evidence, attribute):
            conflicts.append(name)
            continue
        properties = [
            prop
            for _, prop in reaction_quantity_offers(evidence, attribute)
            if prop.value is not None
        ]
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
                physical_coefficients(net_stoichiometry(reaction), candidates.states),
                value,
            ):
                conflicts.append(name)
                continue
            values[name] = value
    return values, tuple(conflicts)


def _reaction_claim_conflicts(evidence: ReactionEvidence, claim: str) -> bool:
    """A record-ID collision or stated conflict affects only its reviewed claims.

    Acquisition-only changes compare equal through the common scientific
    declaration view. Other source records remain separate; review of a
    coefficient or threshold never becomes a channel assertion.
    """
    policy = evidence.selection.for_quantity(claim, evidence.target) if evidence.selection else None
    if claim in {"threshold_eV", "delta_e_eV"} and policy is not None:
        # Numerical choice neither selects nor reviews the independent channel
        # assertion. Record-ID collisions are checked within this quantity's
        # qualified, explicitly selected alternatives.
        selected = reaction_quantity_offers(evidence, claim)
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
    if any(_reaction_claim_explicit_conflict(record, claim) for record in qualified):
        return True
    declared: dict[str, ReactionRecord] = {}
    for record in qualified:
        if record.id in declared and not _reaction_claims_equal(declared[record.id], record, claim):
            return True
        declared[record.id] = record
    return False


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
        return qualified_channel_energy(record, claim) is not None
    return record.reviewed_for(claim)


def _reaction_claim_relevant(record: ReactionRecord, claim: str) -> bool:
    if claim in {"threshold_eV", "delta_e_eV"}:
        prop = record.energy_properties.get(claim)
        return (
            prop is not None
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
) -> Assessment | None:
    sources = reaction_evidence.sources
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
    if reaction.process in _CHARGE_DEFECT_PROCESSES and "source_delta_e_eV" in source_conflicts:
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
            related_state=participants.charge_partners.get(state_id),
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
    if _reaction_claim_conflicts(evidence, "channel_assertion"):
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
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


def kinetics_assessment(use: DataUse) -> Assessment:
    verdict = coefficient_availability_verdict(use.status, (item.status for item in use.datasets))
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


def _identity_energy(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
    participants: _RelationParticipants,
    evidence: dict[str, StateEvidence],
) -> tuple[str, float] | None:
    if reaction.process == "ionization":
        parent = participants.ionization_parent
        record = _preferred_state(parent.id, evidence) if parent is not None else None
        value = _selected_eV_value(record, "ionization_energy_eV") if record is not None else None
        return None if value is None else ("ionization_energy_eV", value)
    heavy_reactants = [term.species for term in reaction.reactants if term.species != ELECTRON]
    if len(heavy_reactants) != 1:
        return None
    reactant_id = heavy_reactants[0]
    reactant = candidates.states[reactant_id]
    products = [
        candidates.states[term.species]
        for term in reaction.products
        if term.species != ELECTRON
        and candidates.states[term.species].composition == reactant.composition
        and candidates.states[term.species].phase == reactant.phase
        and candidates.states[term.species].structure == reactant.structure
    ]
    record = _preferred_state(reactant_id, evidence)
    if record is None or reactant.state.kind != "ground":
        return None
    if any(product.charge == reactant.charge + 1 for product in products):
        value = _selected_eV_value(record, "ionization_energy_eV")
        return None if value is None else ("ionization_energy_eV", value)
    if any(product.charge == reactant.charge - 1 for product in products):
        value = _selected_eV_value(record, "electron_affinity_eV")
        return None if value is None else ("electron_affinity_eV", value)
    return None


def _electron_charge_participants(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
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
        candidates.states[term.species] for term in reaction.reactants if term.species != ELECTRON
    )
    product = next(
        candidates.states[term.species] for term in reaction.products if term.species != ELECTRON
    )
    if parent.state.kind != "ground" or product.state.resolution != "resolved":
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
        parent, ground, evidence.get(parent.id), quantity, aliases, candidates.states
    )
    return (
        _RelationParticipants(
            pattern,
            ionization_parent=parent if ionization else None,
            scoped_evidence={parent.id: matched},
            charge_partners={parent.id: ground.id} if ground.id in candidates.states else {},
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
    if reaction.process in _CHARGE_DEFECT_PROCESSES:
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
    record = _preferred_state(parent, evidence)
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
    if binding.verdict == VERDICT_UNKNOWN:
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
    donor = _preferred_state(donor_state.id, evidence)
    acceptor = _preferred_state(acceptor_state.id, evidence)
    if donor is None or acceptor is None:
        return None
    property_name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
    return _charge_transfer_declared_defect(reaction, donor, acceptor, property_name)


def _charge_transfer_participants(
    reaction: ReactionCandidate,
    candidates: CandidateSet,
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
        candidates.states[term.species]
        for term in (*reaction.reactants, *reaction.products)
        if term.species != ELECTRON
    ]
    if (
        pattern is not True
        or reaction.surface is not None
        or any(
            state.state.kind != "ground"
            or state.phase != "gas"
            or state.state.resolution != "resolved"
            for state in participants
        )
        or any(term.n != 1 for term in (*reaction.reactants, *reaction.products))
    ):
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    reactants = [candidates.states[term.species] for term in reaction.reactants]
    ion = next((state for state in reactants if state.charge), None)
    target = next((state for state in reactants if state.charge == 0), None)
    if ion is None or target is None or abs(ion.charge) != 1:
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    products = [candidates.states[term.species] for term in reaction.products]
    donor = next((state for state in products if state.charge == 0), None)
    product = next((state for state in products if state.charge == ion.charge), None)
    if donor is None or product is None:
        return _RelationParticipants(pattern, charge_requirements=unsupported)
    name = "ionization_energy_eV" if ion.charge > 0 else "electron_affinity_eV"
    scoped = {}
    charge_partners = {}
    for neutral, charged, start in ((donor, ion, ion), (target, product, target)):
        requires_name = charge_pair_requires_name(neutral, charged, name)
        if requires_name is None:
            return _RelationParticipants(pattern, charge_requirements=unsupported)
        matched = _charge_endpoint_evidence(
            neutral, charged, evidence.get(neutral.id), name, aliases, candidates.states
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
        charge_partners[neutral.id] = charged.id
    return _RelationParticipants(
        pattern,
        charge_pair=(ion, donor, target),
        scoped_evidence=scoped,
        charge_partners=charge_partners,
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
    collision: CollisionCondition,
) -> tuple[Assessment, dict[str, float]]:
    """Check N* + M -> N(ground) + M+(ground) + e energy declarations.

    The excitation-minus-IE relation applies only to those actual identities.
    Excited products, chemical rearrangement, and lumped populations require
    another energy model. IUPAC defines the unchanged-species transfer in
    https://goldbook.iupac.org/terms/view/12520 . Range differences use the
    envelope of independent declarations, without assuming error correlations.
    """
    outside = (
        None
        if collision.matched
        else Assessment(VERDICT_NA, (), COLLISION_CONDITION_NOT_APPLICABLE)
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
    excited_record = _preferred_state(excited_id, evidence)
    target_record = _preferred_state(target_id, evidence)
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
                related_state=participants.charge_partners.get(state_id),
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
    collision: CollisionCondition,
    excitation_bounds: tuple[float, float],
    ionization_bounds: tuple[float, float],
    basis: tuple[str, ...],
    has_uncertainty: bool,
) -> Assessment:
    # Nonnegative kinetic energy can only help the lower bound. A failed
    # conversion of a supplied condition cannot be treated as zero energy.
    if collision.relative_eV is None and collision.requirements:
        return Assessment(
            VERDICT_UNKNOWN,
            basis,
            calculation_reason(collision.requirements),
            requirements=collision.requirements,
        )
    kinetic = collision.relative_eV or 0.0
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
        collision.relative_eV is not None
        and upper < 0.0
        and not isclose(
            excitation_bounds[1] + kinetic, ionization_bounds[0], rel_tol=1e-12, abs_tol=0.0
        )
    ):
        return Assessment(
            VERDICT_FAIL,
            basis,
            relationship + ": specified collision energy is below the Penning energy "
            "requirement throughout that range" + note,
            scope=scope,
        )
    return Assessment(
        VERDICT_UNKNOWN,
        basis,
        relationship
        + (
            ": collision energy is needed to test this internal-energy deficit"
            if upper < 0.0 and collision.relative_eV is None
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
            if upper < 0.0 and collision.relative_eV is None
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


def _preferred_state(
    state_id: str | None,
    evidence: dict[str, StateEvidence],
) -> StateRecord | None:
    if state_id is None:
        return None
    matched = evidence.get(state_id)
    if matched is None or matched.match != "exact" or matched.preferred is None:
        return None
    properties: dict[str, Property] = {}
    names = {name for record in matched.records for name in record.properties}
    if matched.selection is not None:
        names.update(
            name
            for name in set(matched.selection.quantities)
            | set(matched.selection.targets.get(state_id, {}))
            if name.endswith("_eV")
        )
    for name in names:
        if name == FORMATION_ENTHALPY:
            continue
        offered = property_offers(matched, name)
        compared = [prop for _, prop in offered]
        if not compared or property_declarations_conflict(name, compared):
            continue
        _, properties[name] = min(offered, key=preferred_property_key)
    thermos = thermo_offers(matched)
    thermo = None
    if thermos and len({thermo_physical_key(item) for _, item in thermos}) == 1:
        _, thermo = min(thermos, key=preferred_thermo_key)
    # This is an aggregate, not one raw declaration. Its selected energy
    # A selected quantity keeps its own declaration and qualification.
    return replace(matched.preferred, properties=properties, thermo=thermo)


def _relation_energy_quantities(
    reaction: ReactionCandidate,
    matched: _RelationParticipants,
) -> dict[str, str]:
    if matched.charge_pair is not None:
        ion, donor, target = matched.charge_pair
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
