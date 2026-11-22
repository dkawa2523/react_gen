"""Derive required quantities from the candidate set and saved scientific dependencies."""

from __future__ import annotations

from dataclasses import dataclass, replace

from reactgen import quantities
from reactgen.case import Case, Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest, normalize_request
from reactgen.evidence import EvidenceCatalog
from reactgen.pathway import analyze_pathways
from reactgen.pipeline import AnalysisResult, analyze
from reactgen.reaction_selection import model_representation, selected_reactions
from reactgen.result_data import delivery_completion, selection_view
from reactgen.selection import DataSelection
from reactgen.structure import StructureReference
from reactgen_workflow.config import Config


@dataclass
class Delivery:
    reactions: list[dict]
    excluded: list[dict]
    coverage: list[dict]
    representation: dict
    required_keys: tuple[str, ...]
    selection_pending: list[dict]
    completion: dict[str, bool]

    def document(self) -> dict:
        return {
            "reaction_ids": [row["id"] for row in self.reactions],
            "excluded": self.excluded,
            "coverage": self.coverage,
            "representation": self.representation,
            "required_keys": list(self.required_keys),
            "selection_pending": self.selection_pending,
            "completion": self.completion,
        }


@dataclass
class Work:
    catalog: EvidenceCatalog
    analysis: AnalysisResult
    document: dict
    scope: list[dict]
    goals: dict[str, DataRequest]
    requests: dict[str, DataRequest]
    forced_requests: dict[str, DataRequest]
    pending_targets: list[str]
    data_selection: DataSelection
    delivery: Delivery

    @property
    def outcomes(self) -> dict[str, dict]:
        return {key: value.document() for key, value in self.analysis.quantity_results.items()}

    @property
    def selection_pending(self) -> list[dict]:
        return self.delivery.selection_pending


def evaluate(config: Config, catalog: EvidenceCatalog) -> Work:
    analysis = analyze(config.case, catalog, pending_selection_targets=True)
    bound = DataSelection.from_document(analysis.input.get("data_selection", {}))
    known = (
        analysis.candidates.states.keys()
        | analysis.candidates.reactions.keys()
        | set(analysis.evaluation.calculation_reference_state_ids)
    )
    unbound = bound.targets.keys() - known
    quantity_targets = {
        bind_request(request, analysis).target
        for request in config.requirements.targets.values()
        if parse_state_id(request.target) is not None
    }
    pending = sorted(unbound - quantity_targets)
    document = selection_view(analysis)
    structural, scope, decisions = _scope(document, config.selection)
    # Alternative population representations are assessed, not made AND goals.
    assessed = _goals(config, analysis, [row for row in structural if _equation_allowed(row)])
    outcomes = {key: value.document() for key, value in analysis.quantity_results.items()}
    for name, request in assessed.items():
        outcomes[name] = _assess(request, analysis, catalog, bound)
    document = selection_view(analysis)
    by_id = {row["id"]: row for row in document["reactions"]}
    structural = [by_id[row["id"]] for row in structural]
    scope = [by_id[row["id"]] for row in scope]
    supplied_keys = _requests_by_target(assessed)
    unresolved = {row["target"] for row in decisions}
    usable_ids = {
        row["id"]
        for row in scope
        if row["id"] not in unresolved
        and all(outcomes[key]["status"] == "available" for key in _row_keys(row, supplied_keys))
    }
    representation = model_representation(
        document,
        scope,
        config.selection.get("level_resolution"),
        usable_ids=usable_ids,
        require_population_choice=bool(config.requirements.states or config.requirements.reactions),
    )
    model_rows = [row for row in scope if row["id"] not in representation["excluded"]]
    goals = _goals(config, analysis, model_rows)
    requests = dict(goals)
    forced = (
        dict(assessed)
        if any(provider.enabled and provider.when == "always" for provider in config.providers)
        else {}
    )
    active_decisions = [
        row for row in decisions if row["target"] in {item["id"] for item in model_rows}
    ]
    for request in _selection_requests(analysis, active_decisions):
        requests.setdefault(request.key, request)
    for name, request in requests.items():
        if name not in outcomes:
            outcomes[name] = _assess(request, analysis, catalog, bound)
    _expand_requests(requests, outcomes, analysis, catalog, bound)
    forced.update(requests)
    _expand_requests(forced, outcomes, analysis, catalog, bound)
    delivery = _delivery(
        config, document, structural, scope, goals, outcomes, decisions, pending, representation
    )
    analysis.delivery = delivery.document()
    return Work(
        catalog,
        analysis,
        document,
        scope,
        goals,
        requests,
        forced,
        pending,
        bound,
        delivery,
    )


def _expand_requests(
    requests: dict[str, DataRequest],
    outcomes: dict[str, dict],
    analysis: AnalysisResult,
    catalog: EvidenceCatalog,
    selection: DataSelection,
) -> None:
    """Follow quantity-owned data dependencies without making them delivery goals."""
    pending_requests = list(requests)
    for name in pending_requests:
        for dependency in quantities.data_prerequisites(outcomes[name]):
            request = bind_request(dependency, analysis)
            identifier = request.key
            if identifier not in requests:
                requests[identifier] = request
                if identifier not in outcomes:
                    outcomes[identifier] = _assess(request, analysis, catalog, selection)
                pending_requests.append(identifier)


def _scope(document: dict, selection: dict) -> tuple[list[dict], list[dict], list[dict]]:
    filters = {name: value for name, value in selection.items() if name in {"family", "process"}}
    structural = selected_reactions(document, **filters)
    potential, pending = [], []
    for row in structural:
        if not _equation_allowed(row):
            continue
        accepted, decisions = _decision(row, selection.get("verdicts", {}))
        if accepted:
            potential.append(row)
            pending.extend(decisions)
    reachable = _reachable(document, potential)
    potential = [row for row in potential if row["id"] in reachable]
    return structural, potential, [row for row in pending if row["target"] in reachable]


def _equation_allowed(row: dict) -> bool:
    return not any(
        row["assessments"].get(name, {}).get("verdict") == "fail"
        for name in ("conservation", "consistency")
    )


def _decision(row: dict, verdicts: dict) -> tuple[bool, list[dict]]:
    pending = []
    for name, expected in verdicts.items():
        actual = row["assessments"].get(name, {}).get("verdict")
        if actual == expected:
            continue
        if actual not in (None, "unknown"):
            return False, []
        pending.append(
            {
                "target": row["id"],
                "judgment": name,
                "expected": expected,
                "actual": actual or "not_run",
                "requirements": row["assessments"].get(name, {}).get("requirements", []),
            }
        )
    return True, pending


def _reachable(document: dict, rows: list[dict]) -> set[str]:
    paths = analyze_pathways(
        document["states"],
        rows,
        conditions=document["input"]["conditions"],
    )
    return set(paths["conditioned"]["reaction_layers"])


def _goals(config: Config, analysis: AnalysisResult, rows: list[dict]) -> dict[str, DataRequest]:
    goals = {}
    state_ids = {
        term["species"] for row in rows for side in ("reactants", "products") for term in row[side]
    }
    state_ids.update(analysis.metadata["supply_state_ids"])
    for target in sorted(state_ids - {"e"}):
        for quantity in config.requirements.states:
            request = bind_request(DataRequest(target, quantity), analysis)
            goals[request.key] = request
    for row in rows:
        for quantity in config.requirements.reactions:
            request = bind_request(DataRequest(row["id"], quantity), analysis)
            goals[request.key] = request
    for request in config.requirements.targets.values():
        request = bind_request(request, analysis)
        goals[request.key] = request
    for target, reference in config.case.structures.items():
        if isinstance(reference, StructureReference):
            request = bind_request(DataRequest(target, "structure_identity"), analysis)
            goals[request.key] = request
    return goals


def bind_request(request: DataRequest, analysis: AnalysisResult) -> DataRequest:
    """Use final physical identities while retaining an explicitly requested point."""
    request = normalize_request(request)
    aliases = analysis.target_aliases
    fields = quantities.condition_fields(request.quantity) | request.conditions.keys()
    fields -= {
        field
        for field, reference in (
            ("gas_temperature_K", "temperature_K"),
            ("thermochemistry_standard_pressure_Pa", "standard_pressure_Pa"),
        )
        if reference in request.reference
    }
    effective = analysis.input["conditions"]
    if request.conditions:
        case = replace(
            Case.from_document(analysis.input),
            conditions=Conditions.from_document(effective | request.conditions),
        )
        effective = case.bound_conditions(aliases).document()
    conditions = {name: value for name, value in effective.items() if name in fields}
    return replace(
        request,
        target=_bound_target(request.target, aliases),
        related_state=_bound_target(request.related_state, aliases)
        if request.related_state is not None
        else None,
        conditions=conditions,
    )


def _bound_target(written: str, aliases: dict[str, str]) -> str:
    state = parse_state_id(written)
    identifier = state.id if state is not None else written
    return aliases.get(identifier, identifier)


def _assess(
    request: DataRequest,
    analysis: AnalysisResult,
    catalog: EvidenceCatalog,
    selection: DataSelection,
) -> dict:
    return quantities.assess(
        request,
        candidates=analysis.candidates,
        evaluation=analysis.evaluation,
        catalog=catalog,
        conditions=Conditions.from_document(analysis.input["conditions"]),
        selection=selection,
    )


def _selection_requests(analysis: AnalysisResult, decisions: list[dict]) -> tuple[DataRequest, ...]:
    """Follow explicit scientific data dependencies, never explanatory labels."""
    claims = analysis.evaluation.state_assessments | analysis.evaluation.reaction_assessments
    pending = [(row["target"], row["judgment"]) for row in decisions]
    visited = set()
    requests: dict[str, DataRequest] = {}
    for target, judgment in pending:
        if (target, judgment) in visited:
            continue
        visited.add((target, judgment))
        claim = claims.get(target, {}).get(judgment)
        if claim is None or claim.verdict != "unknown":
            continue
        for requirement in claim.requirements:
            if requirement.data_request is not None:
                request = bind_request(requirement.data_request, analysis)
                requests.setdefault(request.key, request)
        pending.extend(claim.dependencies)
    return tuple(requests.values())


def needed(work: Work, *, always: bool) -> tuple[DataRequest, ...]:
    requests = work.forced_requests if always else work.requests
    if always:
        return tuple(requests.values())
    return tuple(
        request
        for name, request in requests.items()
        if work.analysis.quantity_results[name].status
        not in {"available", "not_run", "not_supported", "not_generated"}
    )


def _requests_by_target(requests: dict[str, DataRequest]) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {}
    for key, request in requests.items():
        result.setdefault(request.target, []).append(key)
    return result


def _row_keys(row: dict, requests_by_target: dict[str, list[str]]) -> set[str]:
    participants = {term["species"] for side in ("reactants", "products") for term in row[side]}
    return {
        key for target in (row["id"], *participants) for key in requests_by_target.get(target, ())
    }


def _delivery(
    config: Config,
    document: dict,
    structural: list[dict],
    scope: list[dict],
    goals: dict[str, DataRequest],
    outcomes: dict[str, dict],
    decisions: list[dict],
    pending_targets: list[str],
    representation: dict,
) -> Delivery:
    """Own the requested scope, its dispositions and the final exact-state graph."""
    saved = {name for row in document["reactions"] for name in row["assessments"]}
    unrun = sorted(set(config.selection.get("verdicts", {})) - saved)
    excluded = [{"reason": "judgments_not_run", "judgments": unrun}] if unrun else []
    goals_by_target = _requests_by_target(goals)
    decisions_by_target: dict[str, list[dict]] = {}
    for item in decisions:
        decisions_by_target.setdefault(item["target"], []).append(item)
    selected, coverage, pending = [], [], []
    scoped = {row["id"] for row in scope}
    for row in structural:
        identifier = row["id"]
        if identifier not in scoped:
            detail = _scope_exclusion(row, config.selection)
            coverage.append({"target": identifier, "disposition": "excluded", **detail})
            excluded.append({"target": identifier, **detail})
            continue
        if detail := representation["excluded"].get(identifier):
            coverage.append({"target": identifier, **detail})
            excluded.append({"target": identifier, **detail})
            continue
        required = _row_keys(row, goals_by_target)
        missing = sorted(name for name in required if outcomes[name]["status"] != "available")
        if decisions_by_target.get(identifier):
            pending.extend(decisions_by_target[identifier])
            detail = {
                "target": identifier,
                "reason": "selection_unresolved",
                "decisions": decisions_by_target[identifier],
            }
            coverage.append(detail | {"disposition": "pending"})
            excluded.append(detail)
            continue
        if missing:
            detail = {
                "target": identifier,
                "reason": "required_quantities_unavailable",
                "requirements": missing,
            }
            excluded.append(detail)
            coverage.append(detail | {"disposition": "pending"})
        else:
            selected.append(row)
    delivered = _delivered_graph(document, selected, excluded, coverage)
    if config.requirements.reactions and not scope:
        excluded.append({"reason": "no_reactions_in_requested_scope"})
    public_representation = {
        key: value for key, value in representation.items() if key != "excluded"
    }
    public_representation["alternative_reaction_ids"] = sorted(representation["excluded"])
    pending.extend(
        {"target": target, "reason": "selection_target_not_generated"} for target in pending_targets
    )
    completion = delivery_completion(
        tuple(goals), outcomes, coverage, pending, public_representation, excluded
    )
    return Delivery(
        delivered,
        excluded,
        coverage,
        public_representation,
        tuple(sorted(goals)),
        pending,
        completion,
    )


def _delivered_graph(
    document: dict, selected: list[dict], excluded: list[dict], coverage: list[dict]
) -> list[dict]:
    reachable = _reachable(document, selected)
    for row in selected:
        identifier = row["id"]
        if identifier in reachable:
            coverage.append({"target": identifier, "disposition": "delivered"})
        else:
            detail = {"target": identifier, "reason": "reactants_unreachable_in_delivered_set"}
            excluded.append(detail)
            coverage.append(detail | {"disposition": "pending"})
    return [row for row in selected if row["id"] in reachable]


def _scope_exclusion(row: dict, selection: dict) -> dict:
    failed = [name for name, claim in row["assessments"].items() if claim["verdict"] == "fail"]
    if not _equation_allowed(row):
        return {"reason": "equation_refuted", "assessments": failed}
    accepted, _ = _decision(row, selection.get("verdicts", {}))
    if not accepted:
        return {"reason": "selection_mismatch", "verdicts": selection.get("verdicts", {})}
    return {"reason": "outside_conditioned_request_scope", "refuted_assessments": failed}
