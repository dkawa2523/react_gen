"""One candidate and evidence analysis; every view derives from this result."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from copy import deepcopy
from dataclasses import asdict, dataclass, field, replace
from types import MappingProxyType

from reactgen import RESULT_SCHEMA_VERSION, __version__
from reactgen.assessment import Evaluation, evaluate
from reactgen.case import Case, Conditions, RequestedReaction
from reactgen.chemistry import formula_scope, parse_state_id
from reactgen.data_requests import DataRequest, bound_request
from reactgen.evidence import EvidenceCatalog
from reactgen.generate import expand
from reactgen.model import CandidateSet, ReactionDeclaration, StateCandidate
from reactgen.naming import parse
from reactgen.quantities import QuantityResult, resolve
from reactgen.rdkit_support import rdkit_usage
from reactgen.records import calculation_record_reference
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import (
    StructureReference,
    bind_physical_state,
    input_structure,
    physical_state_id,
)
from reactgen.structure_inputs import resolve_structures


@dataclass
class AnalysisResult:
    candidates: CandidateSet
    evaluation: Evaluation
    input: dict
    metadata: dict
    _target_aliases: Mapping[str, str] = field(default_factory=dict, repr=False)
    structure_resolutions: dict[str, dict] = field(default_factory=dict)
    delivery: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._target_aliases = MappingProxyType(dict(self._target_aliases))

    @property
    def target_aliases(self) -> Mapping[str, str]:
        return self._target_aliases

    @property
    def quantity_results(self) -> Mapping[str, QuantityResult]:
        return self.evaluation.quantity_results

    def bind_request(self, request: DataRequest) -> DataRequest:
        """Bind a complete request to retained identities and its explicit physical point."""
        if self.evaluation.conditions is None:
            raise ValueError("quantity queries require bound scientific conditions")
        return _bound_quantity_request(request, self.evaluation.conditions, self.target_aliases)

    def query(self, request: DataRequest, selection: DataSelection | None = None) -> QuantityResult:
        """Evaluate a quantity against this analysis's bound scientific context.

        Explicit request coordinates override the retained base conditions. An
        alternative policy is transient and never replaces primary saved results.
        No acquisition, engine execution or candidate generation occurs here.
        """
        context = self.evaluation.reaction_context
        conditions = self.evaluation.conditions
        if context is None or conditions is None:
            raise ValueError("quantity queries require a bound scientific context")
        if selection is not None:
            if not isinstance(selection, DataSelection):
                raise ValueError("selection must be a validated DataSelection")
            selection = _bound_selection(selection.bound(conditions), self.target_aliases)
        with rdkit_usage() as backends:
            result = resolve(
                self.bind_request(request),
                candidates=context.candidates,
                evaluation=self.evaluation,
                catalog=context.catalog,
                conditions=conditions,
                selection=selection,
            )
        if backends and (selection is None or selection == self.evaluation.data_selection):
            self.metadata.setdefault("backends", {}).update(backends)
        return result


def analyze(
    case: Case, catalog: EvidenceCatalog, *, pending_selection_targets: bool = False
) -> AnalysisResult:
    """Investigate bounded candidates; this does not construct a predictive solver."""
    with rdkit_usage() as backends:
        result = _analyze(case, catalog, pending_selection_targets=pending_selection_targets)
    if backends:
        result.metadata["backends"] = backends
    return result


def _analyze(
    case: Case, catalog: EvidenceCatalog, *, pending_selection_targets: bool
) -> AnalysisResult:
    case = replace(case, data_selection=_bound_selection(case.data_selection, {}))
    original_reactions = case.reactions
    case, resolutions = resolve_structures(case, catalog)
    supplied, gaps, structure_bindings = case.input_particles()
    source_bindings = {
        target: {"record_refs": outcome["record_refs"]}
        for target, outcome in resolutions.items()
        if outcome["status"] == "available"
    }
    structure_bindings = {
        target: binding | source_bindings.get(target, {})
        for target, binding in structure_bindings.items()
    }
    gaps = [
        gap | {"reason": resolutions[gap["target"]]["reason"]}
        if gap["operation"] == "structure_source" and gap["target"] in resolutions
        else gap
        for gap in gaps
    ]
    unresolved = {target for target, value in resolutions.items() if value["status"] != "available"}
    structural_context = (*supplied, *(state for item in case.reactions for state in item.states))
    generation_state = _generation_scope(case, catalog, structural_context)
    nomination_states = catalog.declared_states(nomination_only=True, state_filter=generation_state)
    verified = {
        name: state
        for name, state in catalog.verified_state_aliases(
            state.id for state in (*structural_context, *nomination_states)
        ).items()
        if name not in unresolved
    }
    supplied = _known_states(supplied, verified)
    supplied = tuple(catalog.with_members(state) for state in supplied)
    aliases = {nominal: state.id for nominal, state in verified.items()}
    aliases.update((state.id, state.id) for state in supplied)
    aliases.update(
        (identifier, binding["state"]) for identifier, binding in structure_bindings.items()
    )
    declared_graphs = {
        nominal: state
        for nominal, binding in structure_bindings.items()
        if (state := parse_state_id(binding["state"])) is not None
    }
    molecular_states = {
        name: states
        for name, states in catalog.scoped_molecular_states(
            structural_context, nomination_only=True
        ).items()
        if name not in unresolved
    }
    reactions = case.bound_reactions(aliases, molecular_states)
    selection_aliases = aliases | {
        previous.candidate.id: current.candidate.id
        for previous, current in zip(case.reactions, reactions, strict=True)
    }
    structures, structure_bindings = _bound_structure_inputs(case, aliases, structure_bindings)
    case = replace(
        case,
        conditions=case.conditions.bound(aliases, molecular_states),
        reactions=reactions,
        structures=structures,
        data_selection=_bound_selection(case.data_selection, selection_aliases),
    )
    for state in {state.id: state for item in case.reactions for state in item.states}.values():
        _, unavailable = input_structure(state, None)
        if unavailable:
            gap = {"target": state.id, "operation": "graph_input", "reason": unavailable}
            if gap not in gaps:
                gaps.append(gap)
    representatives = dict(verified)
    for state in (*supplied, *(state for item in case.reactions for state in item.states)):
        representatives.setdefault(physical_state_id(state.id), state)
    projected = tuple(state for states in molecular_states.values() for state in states)
    for state in projected:
        representatives.setdefault(physical_state_id(state.id), state)
    combined = expand(
        supplied,
        case.limits,
        gaps,
        known_states=_known_states((*nomination_states, *projected), representatives),
        source_channels=tuple(
            catalog.attested_candidates(
                case.surfaces, representatives=representatives, reactant_filter=generation_state
            )
        ),
        requested=case.reactions,
        families=case.screening.families,
        processes=case.screening.processes,
        identify_graph_state=catalog.identified_graph_state,
        state_aliases=verified | declared_graphs,
        priority_pairs=_priority_pairs(case.conditions),
    )
    _bind_source_reaction_declarations(catalog, combined)
    selection_aliases.update(combined.reaction_aliases)
    selection_aliases = _flatten_aliases(selection_aliases)
    _retain_reaction_declarations(
        combined, original_reactions, case.reactions, selection_aliases, aliases, molecular_states
    )
    aliases.update(combined.reaction_aliases)
    case = replace(case, data_selection=_bound_selection(case.data_selection, selection_aliases))
    evaluation = evaluate(
        combined,
        catalog,
        case.conditions,
        case.data_selection,
        layers=case.screening.layers,
        pending_selection_targets=pending_selection_targets,
    )
    scope = (
        "Bounded gas-state, charge, fragment and group/bond transformations; "
        "mechanical, source-added and reachable requested products share the worklist. "
        "State assignments distinguish levels, electronic terms, defined groups and "
        "undefined internal-state hypotheses; formula identity remains separate. "
        "Conditioned collision pairs are prioritized within a depth without excluding "
        "other pairs or prerequisite transformations. "
        "Completion describes this finite grammar, not all chemistry."
    )
    if not case.limits.expand_unresolved_states:
        scope += (
            " Non-feed composition/internal-state hypotheses remain inspectable and can "
            "enable declared channels; mechanical expansion uses level/term assignments "
            "and explicit gas supplies."
        )
    if case.screening.families is not None or case.screening.processes is not None:
        scope += " Only reaction families and processes selected in input.screening were explored."
    metadata = {
        "schema_version": RESULT_SCHEMA_VERSION,
        "generator_version": __version__,
        "evidence_snapshot_hash": catalog.fingerprint,
        "supply_state_ids": sorted(
            state.id for state in combined.states.values() if "feed" in state.classes
        ),
        "generation": {
            "complete": combined.complete,
            "completion": combined.completion,
            "stop_reason": combined.stop_reason,
            "trials": combined.trials,
            "gaps": combined.generation_gaps,
            "unexpanded": combined.unexpanded,
            "input_scope": {gas: formula_scope(parse(gas).composition) for gas in case.gases},
            "scope": scope,
        },
    }
    if structure_bindings:
        metadata["input_structure_bindings"] = structure_bindings
    metadata["reaction_aliases"] = dict(combined.reaction_aliases)
    metadata["reaction_declarations"] = {
        name: {
            "reaction": asdict(declaration.reaction)
            | {
                side: [
                    {"species": term.species, "n": term.n}
                    for term in getattr(declaration.reaction, side)
                ]
                for side in ("reactants", "products")
            },
            "state_aliases": dict(declaration.state_aliases),
        }
        for name, declaration in combined.reaction_declarations.items()
    }
    metadata["event_overlap_unresolved"] = deepcopy(combined.event_overlap_unresolved)
    if saved_aliases := {
        nominal: state.id for nominal, state in verified.items() if state.id in combined.states
    }:
        metadata["verified_state_aliases"] = saved_aliases
    result = AnalysisResult(
        combined,
        evaluation,
        case.document(),
        metadata,
        selection_aliases,
        resolutions,
    )
    _retain_structure_sources(result, catalog)
    return result


def _bind_source_reaction_declarations(catalog: EvidenceCatalog, candidates: CandidateSet) -> None:
    for original, (retained, declaration) in catalog.used_reaction_declarations(candidates).items():
        candidates.reaction_aliases.setdefault(original, retained)
        candidates.reaction_declarations.setdefault(original, declaration)


def _retain_reaction_declarations(
    candidates: CandidateSet,
    originals: tuple[RequestedReaction, ...],
    bound_reactions: tuple[RequestedReaction, ...],
    reaction_aliases: Mapping[str, str],
    state_aliases: Mapping[str, str],
    molecular_states: Mapping[str, tuple[StateCandidate, ...]],
) -> None:
    for original, bound in zip(originals, bound_reactions, strict=True):
        retained = reaction_aliases.get(original.candidate.id, original.candidate.id)
        if retained == original.candidate.id or retained not in candidates.reactions:
            continue
        available = {state.id for state in bound.states}
        bindings = {}
        for state in original.states:
            target = state_aliases.get(state.id, physical_state_id(state.id))
            if target not in available:
                offered = molecular_states.get(state.id, ())
                if len(offered) == 1 and offered[0].id in available:
                    target = offered[0].id
            if target != state.id and target in available:
                bindings[state.id] = target
        candidates.reaction_aliases[original.candidate.id] = retained
        candidates.reaction_declarations[original.candidate.id] = ReactionDeclaration(
            original.candidate, bindings
        )


def _priority_pairs(conditions: Conditions) -> tuple[tuple[str, str], ...]:
    """Prioritize declared physical pairs without changing the exploration scope."""
    pairs = tuple((pair.projectile_state, pair.target_state) for pair in conditions.collision_pairs)
    if conditions.projectile_state is not None and conditions.target_state is not None:
        pairs += ((conditions.projectile_state, conditions.target_state),)
    return pairs


def _flatten_aliases(aliases: Mapping[str, str]) -> dict[str, str]:
    """Resolve original→bound→event identities without accepting a correspondence cycle."""
    flattened = {}
    for source, target in aliases.items():
        visited = {source}
        while target in aliases and aliases[target] != target:
            if target in visited:
                raise ValueError("cyclic target identity correspondence")
            visited.add(target)
            target = aliases[target]
        flattened[source] = target
    return flattened


def _generation_scope(
    case: Case, catalog: EvidenceCatalog, context: tuple[StateCandidate, ...]
) -> Callable[[StateCandidate], bool]:
    """Bound nominations by supplied elements and explicitly requested interfaces.

    Atom-count limits are not applied here: source channels may name larger
    products than the mechanical grammar, and refuted source products remain
    inspectable. Scope filtering must precede optional graph interpretation.
    An empty reaction scope needs no discovery nominations; supplied and
    explicitly requested identities are handled independently.
    """
    elements = {element for state in context for element in state.composition}
    if case.surfaces:
        elements.update(
            element
            for record in catalog.reaction_records
            if record.equation_key[1] in case.surfaces
            for state in record.states
            for element in state.composition
        )

    def includes(state: StateCandidate) -> bool:
        return (
            case.screening.families != ()
            and case.screening.processes != ()
            and state.composition.keys() <= elements
        )

    return includes


def _bound_structure_inputs(
    case: Case, aliases: Mapping[str, str], bindings: dict[str, dict]
) -> tuple[dict[str, str | StructureReference], dict[str, dict]]:
    """Keep feed names while canonicalising explicitly declared reaction participants."""
    feeds = {f"{gas}@ground" for gas in case.gases} | set(case.supplies)
    structures = {}
    saved_bindings = {}
    for name, value in case.structures.items():
        target = name if name in feeds else aliases.get(name, name)
        if target in structures:
            raise ValueError(f"duplicate structure assignment after state binding: {target}")
        structures[target] = value
        if name in bindings:
            saved_bindings[target] = bindings[name]
    saved_bindings.update(
        {name: value for name, value in bindings.items() if name not in case.structures}
    )
    return structures, saved_bindings


def _retain_structure_sources(analysis: AnalysisResult, catalog: EvidenceCatalog) -> None:
    """Keep source inputs and their unresolved requests outside the exploration scope too."""
    evaluation = analysis.evaluation
    held = {
        calculation_record_reference(record)
        for evidence in evaluation.state_evidence.values()
        for record in (*evidence.records, *evidence.related_records)
    }
    held.update(
        calculation_record_reference(record)
        for records in evaluation.referenced_state_records.values()
        for record in records
    )
    sources = {calculation_record_reference(record): record for record in catalog.state_records}
    for target, outcome in analysis.structure_resolutions.items():
        if outcome["status"] != "available":
            analysis.query(DataRequest(target, "structure_identity"))
            continue
        target = outcome["identified_target"]
        records = tuple(sources[ref] for ref in outcome["record_refs"] if ref not in held)
        if records:
            evaluation.referenced_state_records[target] = (
                *evaluation.referenced_state_records.get(target, ()),
                *records,
            )


def _known_states(
    declared: tuple[StateCandidate, ...], representatives: Mapping[str, StateCandidate]
) -> tuple[StateCandidate, ...]:
    """Use declared state identities without promoting their data or supplying them."""
    normalized: dict[str, StateCandidate] = {}
    for candidate in declared:
        state = bind_physical_state(candidate, representatives)
        normalized.setdefault(state.id, state)
    return tuple(normalized[key] for key in sorted(normalized))


def _bound_selection(selection: DataSelection, aliases: Mapping[str, str]) -> DataSelection:
    targets: dict[str, dict[str, QuantitySelection]] = {}
    for identifier, policies in selection.targets.items():
        written = aliases.get(identifier, identifier)
        state = parse_state_id(written)
        canonical = state.id if state is not None else written
        target = aliases.get(canonical, physical_state_id(canonical))
        offered = targets.setdefault(target, {})
        for quantity, policy in policies.items():
            if quantity in offered and offered[quantity] != policy:
                raise ValueError(f"conflicting {quantity} selections for {target}")
            offered[quantity] = policy
    return replace(
        selection,
        targets=targets,
        requests=tuple(
            (_bound_quantity_request(request, Conditions(), aliases), policy)
            for request, policy in selection.requests
        ),
    )


def _bound_quantity_request(
    request: DataRequest, conditions: Conditions, aliases: Mapping[str, str]
) -> DataRequest:
    """Use identical identity and point binding for queries and exact policies."""
    request = bound_request(request, conditions)
    point = Conditions.from_document(request.document().get("conditions", {}))

    def target(written: str) -> str:
        written = aliases.get(written, written)
        state = parse_state_id(written)
        identifier = state.id if state is not None else written
        return aliases.get(identifier, physical_state_id(identifier))

    return replace(
        request,
        target=target(request.target),
        related_state=target(request.related_state) if request.related_state is not None else None,
        conditions=point.bound(aliases).document(),
    )
