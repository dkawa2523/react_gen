"""Shared setup for testing generation, scientific judgments and quantity use."""

from reactgen import export
from reactgen.assessment import evaluate
from reactgen.case import Case, Conditions
from reactgen.data_requests import DataRequest, baseline_quantity_index, bound_request, is_baseline
from reactgen.evidence import EvidenceCatalog, reaction_record_candidate
from reactgen.generate import expand
from reactgen.model import CandidateSet, QuantityCalculation, StateCandidate
from reactgen.quantities import resolve
from reactgen.records import StateRecord, calculation_record_reference

_MISSING = object()


def expand_case(case: Case, *, known_states: tuple[StateCandidate, ...] = ()) -> CandidateSet:
    """Exercise the generator directly for tests of its candidate inventory."""
    supplied, gaps, _ = case.input_particles()
    return expand(
        supplied,
        case.limits,
        gaps,
        known_states=known_states,
        requested=case.reactions,
        families=case.screening.families,
        processes=case.screening.processes,
    )


def required_run_quantities(result):
    """Read required values from the canonical result referenced by a completed run."""
    document = export.read(result.directory)
    return {key: document["quantity_results"][key] for key in document["delivery"]["required_keys"]}


def consistency_claim(reaction, candidates):
    """Exercise the current mandatory pipeline judgment for one represented equation."""
    evaluation = evaluate(
        CandidateSet(states=candidates.states, reactions={reaction.id: reaction}),
        EvidenceCatalog(),
        Conditions(),
        layers=(),
    )
    return evaluation.reaction_assessments[reaction.id]["consistency"]


def record_for_use(catalog, declaration):
    """Resolve one declaration through its public physical-target use boundary."""
    if isinstance(declaration, StateRecord):
        evidence = catalog.state(declaration.candidate)
        records = (*evidence.records, *evidence.related_records)
    else:
        evidence = catalog.reaction(reaction_record_candidate(declaration))
        records = (*evidence.records, *evidence.related_records, *evidence.observable_records)
    reference = calculation_record_reference(declaration)
    return next(record for record in records if calculation_record_reference(record) == reference)


def quantity_payload(evaluation, target, quantity, *, default=_MISSING):
    request = bound_request(DataRequest(target, quantity), evaluation.conditions)
    if request.key not in evaluation.quantity_results and default is not _MISSING:
        return default
    if request.key not in evaluation.quantity_results:
        context = evaluation.reaction_context
        assert context is not None
        resolve(
            request,
            candidates=context.candidates,
            evaluation=evaluation,
            catalog=context.catalog,
            conditions=evaluation.conditions,
        )
    return evaluation.quantity_results[request.key].payload


def calculation_payloads(evaluation, target=None):
    values = {}
    for outcome in evaluation.quantity_results.values():
        if not isinstance(outcome.payload, QuantityCalculation):
            continue
        if not is_baseline(outcome.request, evaluation.conditions):
            continue
        if target is None or outcome.request.target == target:
            values.setdefault(outcome.request.target, {})[outcome.request.quantity] = (
                outcome.payload
            )
    if target is not None:
        return values.get(target, {})
    return values


def saved_quantities(document, target):
    return baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    ).get(target, {})
