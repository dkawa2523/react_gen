"""Derive required quantities from the candidate set and saved scientific dependencies."""

from __future__ import annotations

from dataclasses import dataclass

from reactgen import quantities
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.outcomes import assessment_by_proposition
from reactgen.pathway import analyze_pathways
from reactgen.pipeline import AnalysisResult, analyze
from reactgen.reaction_selection import (
    model_representation,
    selected_reactions,
    validate_verdict_selection,
)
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
    independent_keys: tuple[str, ...]
    selection_pending: list[dict]
    completion: dict[str, bool]

    def document(self) -> dict:
        return {
            "reaction_ids": [row["id"] for row in self.reactions],
            "excluded": self.excluded,
            "coverage": self.coverage,
            "representation": self.representation,
            "required_keys": list(self.required_keys),
            "independent_keys": list(self.independent_keys),
            "selection_pending": self.selection_pending,
            "completion": self.completion,
        }


@dataclass
class Work:
    catalog: EvidenceCatalog
    analysis: AnalysisResult
    goals: dict[str, DataRequest]
    requests: dict[str, DataRequest]
    forced_requests: dict[str, DataRequest]
    delivery: Delivery


def evaluate(config: Config, catalog: EvidenceCatalog) -> Work:
    analysis = analyze(config.case, catalog, pending_selection_targets=True)
    bound = DataSelection.from_document(analysis.input.get("data_selection", {}))
    known = (
        analysis.candidates.states.keys()
        | analysis.candidates.reactions.keys()
        | set(analysis.evaluation.calculation_reference_state_ids)
    )
    unbound = bound.target_quantities().keys() - known
    quantity_targets = {
        analysis.bind_request(request).target
        for request in config.requirements.targets.values()
        if parse_state_id(request.target) is not None
    }
    pending = sorted(unbound - quantity_targets)
    document = selection_view(analysis)
    structural, scope, decisions = _scope(document, config.selection)
    # Alternative population representations are assessed, not made AND goals.
    independent = _independent_goals(config, analysis)
    assessed = independent | _branch_goals(
        config, analysis, [row for row in structural if _equation_allowed(row)]
    )
    outcomes = {key: value.document() for key, value in analysis.quantity_results.items()}
    for name, request in assessed.items():
        outcomes[name] = analysis.query(request, bound).document()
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
    goals = independent | _branch_goals(config, analysis, model_rows)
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
            outcomes[name] = analysis.query(request, bound).document()
    _expand_requests(requests, outcomes, analysis, bound)
    forced.update(requests)
    _expand_requests(forced, outcomes, analysis, bound)
    delivery = _delivery(
        config,
        document,
        structural,
        scope,
        goals,
        independent,
        outcomes,
        decisions,
        pending,
        representation,
    )
    analysis.delivery = delivery.document()
    return Work(
        catalog,
        analysis,
        goals,
        requests,
        forced,
        delivery,
    )


def _expand_requests(
    requests: dict[str, DataRequest],
    outcomes: dict[str, dict],
    analysis: AnalysisResult,
    selection: DataSelection,
) -> None:
    """Follow quantity-owned data dependencies without making them delivery goals."""
    pending_requests = list(requests)
    for name in pending_requests:
        for dependency in quantities.data_prerequisites(outcomes[name]):
            request = analysis.bind_request(dependency)
            identifier = request.key
            if identifier not in requests:
                requests[identifier] = request
                if identifier not in outcomes:
                    outcomes[identifier] = analysis.query(request, selection).document()
                pending_requests.append(identifier)


def _scope(document: dict, selection: dict) -> tuple[list[dict], list[dict], list[dict]]:
    validate_verdict_selection(document, selection.get("verdicts", {}))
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
        match = assessment_by_proposition(row["assessments"], name)
        if match is None:
            return False, []
        record = match[1]
        actual = record.get("verdict")
        if actual == expected:
            continue
        if actual != "unknown":
            return False, []
        pending.append(
            {
                "target": row["id"],
                "judgment": name,
                "expected": expected,
                "actual": actual,
                "requirements": record.get("requirements", []),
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


def _independent_goals(config: Config, analysis: AnalysisResult) -> dict[str, DataRequest]:
    """Requests that survive even when the delivered graph contains no branches."""
    goals = _state_goals(config, analysis, set(analysis.metadata["supply_state_ids"]))
    for request in config.requirements.targets.values():
        request = analysis.bind_request(request)
        goals[request.key] = request
    for target, reference in config.case.structures.items():
        if isinstance(reference, StructureReference):
            request = analysis.bind_request(DataRequest(target, "structure_identity"))
            goals[request.key] = request
    return goals


def _state_goals(
    config: Config, analysis: AnalysisResult, state_ids: set[str]
) -> dict[str, DataRequest]:
    goals = {}
    for target in sorted(state_ids - {"e"}):
        for quantity in config.requirements.states:
            request = analysis.bind_request(DataRequest(target, quantity))
            goals[request.key] = request
    return goals


def _branch_goals(
    config: Config, analysis: AnalysisResult, rows: list[dict]
) -> dict[str, DataRequest]:
    state_ids = {
        term["species"] for row in rows for side in ("reactants", "products") for term in row[side]
    }
    goals = _state_goals(config, analysis, state_ids)
    for row in rows:
        for quantity in config.requirements.reactions:
            request = analysis.bind_request(DataRequest(row["id"], quantity))
            goals[request.key] = request
    return goals


def _selection_requests(analysis: AnalysisResult, decisions: list[dict]) -> tuple[DataRequest, ...]:
    """Follow explicit scientific data dependencies, never explanatory labels."""
    claims = analysis.evaluation.state_assessments | analysis.evaluation.reaction_assessments
    pending = []
    for row in decisions:
        target = row["target"]
        match = assessment_by_proposition(claims.get(target, {}), row["judgment"])
        if match is not None:
            pending.append((target, match[0]))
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
                request = analysis.bind_request(requirement.data_request)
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
    independent: dict[str, DataRequest],
    outcomes: dict[str, dict],
    decisions: list[dict],
    pending_targets: list[str],
    representation: dict,
) -> Delivery:
    """Own the requested scope, its dispositions and the final exact-state graph."""
    excluded: list[dict] = []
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
        tuple(sorted(independent)),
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
