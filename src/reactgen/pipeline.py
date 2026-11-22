"""One candidate and evidence analysis; every view derives from this result."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace

from reactgen import __version__
from reactgen.assessment import Evaluation, evaluate
from reactgen.case import Case
from reactgen.chemistry import formula_scope, parse_state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.generate import expand
from reactgen.model import CandidateSet, StateCandidate
from reactgen.naming import parse
from reactgen.quantities import QuantityResult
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
    target_aliases: dict[str, str] = field(default_factory=dict)
    structure_resolutions: dict[str, dict] = field(default_factory=dict)
    quantity_results: dict[str, QuantityResult] = field(default_factory=dict)
    delivery: dict = field(default_factory=dict)


def analyze(
    case: Case, catalog: EvidenceCatalog, *, pending_selection_targets: bool = False
) -> AnalysisResult:
    """Investigate bounded candidates; this does not construct a predictive solver."""
    case = replace(case, data_selection=_bound_selection(case.data_selection, {}))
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
    verified = {
        name: state
        for name, state in catalog.verified_state_aliases().items()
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
    structural_context = (*supplied, *(state for item in case.reactions for state in item.states))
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
        conditions=case.bound_conditions(aliases, molecular_states),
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
    nomination_states = catalog.declared_states(nomination_only=True)
    combined = expand(
        supplied,
        case.limits,
        gaps,
        known_states=_known_states((*nomination_states, *projected), representatives),
        source_channels=tuple(
            catalog.attested_candidates(case.surfaces, representatives=representatives)
        ),
        requested=case.reactions,
        families=case.screening.families,
        processes=case.screening.processes,
        identify_graph_state=catalog.identified_graph_state,
        state_aliases=verified | declared_graphs,
    )
    evaluation = evaluate(
        combined,
        catalog,
        case.conditions,
        case.data_selection,
        layers=case.screening.layers,
        pending_selection_targets=pending_selection_targets,
    )
    _retain_structure_sources(evaluation, resolutions, catalog)
    scope = (
        "Bounded gas-state, charge, fragment and group/bond transformations; "
        "mechanical, source-added and reachable requested products share the worklist. "
        "Formula hypotheses remain distinct from identified structures and levels. "
        "Completion describes this finite grammar, not all chemistry."
    )
    if not case.limits.expand_unresolved_states:
        scope += (
            " Unresolved non-feed states remain inspectable and can enable declared channels; "
            "mechanical expansion uses resolved states and explicit gas supplies."
        )
    if case.screening.families is not None or case.screening.processes is not None:
        scope += " Only reaction families and processes selected in input.screening were explored."
    metadata = {
        "schema_version": 5,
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
            "limits": combined.limits,
            "input_scope": {gas: formula_scope(parse(gas).composition) for gas in case.gases},
            "scope": scope,
        },
        "judgment_scope": {
            "conservation": "Element and charge accounting for the represented equation.",
            "consistency": "Equation, conservation and declared process pattern are consistent.",
            "energy": "The represented endpoints fit the specified collision energy budget.",
            "state": "The named existence or electron-binding proposition is evaluated. "
            "Binding support does not establish observed existence, lifetime or stability "
            "against other decay paths.",
            "reaction.state": "The named state propositions of the participants are combined; "
            "this does not establish an observed or complete reaction mechanism.",
            "thermochemistry": "Available qualified energy relations are mutually consistent.",
            "state.thermochemistry": "At least one nonconflicting qualified thermochemical "
            "representation is available; condition-specific use is not established.",
            "reaction.thermochemistry": "The named energy proposition is evaluated; "
            "calculated values alone do not establish occurrence.",
            "reaction_evidence": "Reviewed evidence supports this product-resolved channel.",
            "kinetics": "A usable reaction rate coefficient in the supplied evidence "
            "under supplied conditions; "
            "native quantity availability and conversion requirements are separate results.",
        },
    }
    if structure_bindings:
        metadata["input_structure_bindings"] = structure_bindings
    if saved_aliases := {
        nominal: state.id for nominal, state in verified.items() if state.id in combined.states
    }:
        metadata["verified_state_aliases"] = saved_aliases
    return AnalysisResult(
        combined,
        evaluation,
        case.document(),
        metadata,
        selection_aliases,
        resolutions,
        evaluation.quantity_results,
    )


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


def _retain_structure_sources(
    evaluation: Evaluation, resolutions: dict[str, dict], catalog: EvidenceCatalog
) -> None:
    """Keep source inputs even if exploration limits exclude their declared state."""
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
    for outcome in resolutions.values():
        if outcome["status"] != "available":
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
    return replace(selection, targets=targets)
