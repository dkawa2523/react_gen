"""Derive required quantities from the candidate set and saved scientific dependencies."""

from __future__ import annotations

from dataclasses import dataclass, replace

from acquire import targets
from acquire.results import canonical
from acquire.sources import supports as acquisition_supports
from reactgen import quantities
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import STANDARD_THERMOCHEMISTRY_PAIR, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.outcomes import assessment_by_proposition
from reactgen.pathway import candidate_exclusions, feed_state_ids, reaction_reachability
from reactgen.pipeline import AnalysisResult, analyze
from reactgen.propositions import JUDGMENT_QUANTITIES, reaction_judgments
from reactgen.reaction_selection import (
    delivery_selection,
    index_equations,
    matches_reaction_scope,
    model_representation,
    selected_reactions,
    unresolved_model_premises,
    validate_verdict_selection,
)
from reactgen.result_data import delivery_completion, selection_view
from reactgen.selection import NUMERICAL_QUANTITIES, DataSelection
from reactgen.structure import StructureReference
from reactgen_compute.resolver import applicable_request as calculation_applies
from reactgen_workflow.assessment_methods import AssessmentMethod, winning_method
from reactgen_workflow.config import Config, Provider, ReactionQuantity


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
    selection: dict

    def document(self) -> dict:
        return {
            "selection": self.selection,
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
    delivery: Delivery
    operation_requests: dict[str, dict[str, DataRequest]]
    method_requests: dict[AssessmentMethod, dict[str, DataRequest]]

    def required_requests(self, provider: Provider) -> dict[str, AssessmentMethod | None]:
        """Requests whose acquisition or calculation was explicitly requested this run."""
        required: dict[str, AssessmentMethod | None] = (
            dict.fromkeys(self.operation_requests[provider.id], provider.method)
            if provider.when == "always"
            else {}
        )
        if provider.operation == "acquire":
            for method, requests in self.method_requests.items():
                if method.reference_provider == provider.id:
                    required.update(dict.fromkeys(requests, method))
        return required

    def method_scope_reason(self, rule: AssessmentMethod) -> str | None:
        if self.method_requests[rule]:
            return None
        if any(
            rule.matches(request, self.analysis.target_aliases)
            for owner, requests in self.method_requests.items()
            if owner.layer == rule.layer and owner.quantity == rule.quantity
            for request in requests.values()
        ):
            return "overridden_by_target"
        return "no_matching_stage_quantity"


def evaluate(config: Config, catalog: EvidenceCatalog) -> Work:
    analysis = analyze(config.case, catalog, pending_selection_targets=True)
    bound = analysis.evaluation.data_selection or DataSelection()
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
    selection = delivery_selection(config.selection, independent_only=config.case.independent_only)
    structural, scope, decisions, exclusions = _scope(document, selection)
    # Alternative population representations are assessed, not made AND goals.
    rule_targets = {
        rule: {row["id"] for row in scope if matches_reaction_scope(row, rule.family, rule.process)}
        for rule in config.requirements.reactions
    }
    independent, target_issues = _independent_goals(config, analysis, document["reactions"])
    assessed = independent | _branch_goals(config, analysis, scope, rule_targets)
    outcomes = {key: analysis.query(request).document() for key, request in assessed.items()}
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
        require_population_choice=not config.case.independent_only,
    )
    goals = assessed
    model_rows = scope
    if representation["excluded"]:
        model_rows = [row for row in scope if row["id"] not in representation["excluded"]]
        goals = independent | _branch_goals(config, analysis, model_rows, rule_targets)
    model_ids = {item["id"] for item in model_rows}
    unmatched = [
        rule
        for rule, targets in rule_targets.items()
        if not targets or ((rule.family or rule.process) and targets.isdisjoint(model_ids))
    ]
    requests = dict(goals)
    active_decisions = [row for row in decisions if row["target"] in model_ids]
    for request in _selection_requests(analysis, active_decisions):
        requests.setdefault(request.key, request)
    _expand_requests(requests, outcomes, analysis)
    delivery = _delivery(
        unmatched,
        document,
        selection,
        exclusions,
        target_issues,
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
    operation_requests, method_requests = _operation_requests(
        config, analysis, requests, assessed, outcomes, bound
    )
    for method, selected_requests in method_requests.items():
        if acquisition := method.reference_provider:
            operation_requests[acquisition].update(selected_requests)
    return Work(
        catalog,
        analysis,
        delivery,
        operation_requests,
        method_requests,
    )


def _operation_requests(
    config: Config,
    analysis: AnalysisResult,
    delivery: dict[str, DataRequest],
    assessed: dict[str, DataRequest],
    outcomes: dict[str, dict],
    selection: DataSelection,
) -> tuple[dict[str, dict[str, DataRequest]], dict[AssessmentMethod, dict[str, DataRequest]]]:
    """Bind each operation only to its authorized scientific uses and their dependencies."""
    providers = [op for op in config.providers if op.enabled]
    by_operation: dict[str, dict[str, DataRequest]] = {op.id: {} for op in providers}
    by_method: dict[AssessmentMethod, dict[str, DataRequest]] = {}
    scopes = {scope for op in providers for scope in op.scopes} | {m.layer for m in config.methods}
    for scope in sorted(scopes):
        operations = [op for op in providers if scope in op.scopes]
        if scope == "delivery":
            requests = delivery
        else:
            requests = _assessment_requests(scope, analysis, delivery)
            _expand_requests(requests, outcomes, analysis)
        methods = [method for method in config.methods if method.layer == scope]
        stage_methods = _stage_methods(methods, requests, outcomes, analysis, selection)
        by_method.update(stage_methods)
        prerequisite_requests: dict[str, DataRequest] = {}
        for op in operations:
            if op.method is not None:
                candidates = by_method[op.method]
            else:
                candidates = (
                    requests | assessed if scope == "delivery" and op.when == "always" else requests
                )
                if op.when == "always":
                    candidates = dict(candidates)
                    _expand_requests(candidates, outcomes, analysis, include_sources=True)
            by_operation[op.id].update(candidates)
            if scope == "state" and op.operation == "acquire":
                from reactgen_workflow.state_inputs import source_assignments

                for term in source_assignments(op, analysis):
                    outcomes[term.key] = analysis.query(term).document()
                    by_operation[op.id][term.key] = term
            if op.operation.startswith("compute."):
                prerequisite_requests.update(
                    _calculation_dependencies(op, candidates, outcomes, analysis)
                )
        _expand_requests(prerequisite_requests, outcomes, analysis)
        for op in (op for op in operations if op.operation == "acquire"):
            by_operation[op.id].update(prerequisite_requests)
    assigned = {op.id: _applicable_requests(op, by_operation[op.id], analysis) for op in providers}
    return assigned, by_method


def _applicable_requests(
    op: Provider, requests: dict[str, DataRequest], analysis: AnalysisResult
) -> dict[str, DataRequest]:
    # An explicitly requested method must report any unsupported choice.
    if not requests or op.method is not None:
        return requests
    # Collision tables are matched to a saved result independently of physical
    # evidence enrichment, even if a future adapter can supply one.
    physical = (r for r in requests.values() if r.quantity not in NUMERICAL_QUANTITIES)
    if op.source:
        inputs = targets.bind_aliases(op.inputs, analysis.target_aliases)
        allowed = targets.target_scope(inputs)
        return {
            r.key: r
            for r in physical
            if (allowed is None or canonical(r.target) in allowed)
            and acquisition_supports(op.source, r, inputs)
        }
    operation = op.operation.removeprefix("compute.")
    return {
        r.key: r
        for r in physical
        if calculation_applies(operation, r, op.inputs, analysis.candidates.reactions)
    }


def _stage_methods(
    methods: list[AssessmentMethod],
    stage_requests: dict[str, DataRequest],
    outcomes: dict[str, dict],
    analysis: AnalysisResult,
    selection: DataSelection,
) -> dict[AssessmentMethod, dict[str, DataRequest]]:
    if not methods:
        return {}
    complete = dict(stage_requests)
    _expand_requests(complete, outcomes, analysis, include_sources=True)
    by_method: dict[AssessmentMethod, dict[str, DataRequest]] = {method: {} for method in methods}
    for source in complete.values():
        method = winning_method(methods, source, analysis.target_aliases)
        if method is None:
            continue
        # Operations use the requested charge pair even when the stage also cites
        # that pair under the precise definition of the selected source (e.g. atomic IE).
        request = (
            analysis.bind_request(DataRequest(method.target, method.quantity, method.related_state))
            if method.target and method.related_state
            else source
        )
        policy = selection.for_request(request)
        if policy is None or policy.judge_by != method.judge_by:
            raise ValueError(
                f"assessment method has no matching judgment policy: {request.document()}"
            )
        by_method[method][request.key] = request
        if request.key not in outcomes:
            outcomes[request.key] = analysis.query(request).document()
    return by_method


def _assessment_requests(
    scope: str, analysis: AnalysisResult, delivery: dict[str, DataRequest]
) -> dict[str, DataRequest]:
    evaluation = analysis.evaluation
    groups = reaction_judgments((scope,)) - {"conservation", "consistency"}
    decisions = [
        {"target": target, "judgment": claim.proposition}
        for target, judgments in (
            evaluation.state_assessments | evaluation.reaction_assessments
        ).items()
        for name, claim in judgments.items()
        if name in groups and claim.verdict == "unknown"
    ]
    requests = {r.key: r for r in _selection_requests(analysis, decisions)}
    for key in evaluation.stage_quantity_keys.get(scope, ()):
        requests[key] = analysis.quantity_results[key].request
    if scope == "state":
        requests.update(
            (key, req) for key, req in delivery.items() if req.quantity == "structure_identity"
        )
    if scope == "thermochemistry":
        # An explicitly requested pair can have its own T and standard pressure.
        # Its constituent goals belong to the same methods as the stage's default point.
        requests.update(
            (key, req)
            for key, req in delivery.items()
            if req.quantity == STANDARD_THERMOCHEMISTRY_PAIR
        )
    return requests


def _calculation_dependencies(
    op: Provider,
    candidates: dict[str, DataRequest],
    outcomes: dict[str, dict],
    analysis: AnalysisResult,
) -> dict[str, DataRequest]:
    from reactgen_workflow.state_inputs import dependencies

    requests = {}
    for key, req in candidates.items():
        if op.when != "always" and outcomes[key]["status"] == "available":
            continue
        for dependency in dependencies(op, req, analysis):
            bound = analysis.bind_request(dependency)
            requests[bound.key] = bound
    return requests


def _expand_requests(
    requests: dict[str, DataRequest],
    outcomes: dict[str, dict],
    analysis: AnalysisResult,
    *,
    include_sources: bool = False,
) -> None:
    """Follow quantity-owned data dependencies without making them delivery goals."""
    pending_requests = list(requests)
    for name in pending_requests:
        if name not in outcomes:
            outcomes[name] = analysis.query(requests[name]).document()
        for dependency in quantities.data_prerequisites(
            outcomes[name], include_sources=include_sources
        ):
            request = analysis.bind_request(dependency)
            identifier = request.key
            if identifier not in requests:
                requests[identifier] = request
                pending_requests.append(identifier)


def _scope(
    document: dict, selection: dict
) -> tuple[list[dict], list[dict], list[dict], dict[str, dict]]:
    verdicts = selection.get("verdicts", {})
    validate_verdict_selection(document["input"], verdicts)
    filters = {name: value for name, value in selection.items() if name in {"family", "process"}}
    structural = selected_reactions(document, **filters)
    states = document["states"]
    states_by_id = {row["id"]: row for row in states}
    refuted, _ = candidate_exclusions(states, structural, feed_state_ids(states))
    exclusions = {
        rid: {"reason": "intrinsic_constraint_refuted", "assessments": notes}
        for rid, notes in refuted.items()
    }
    potential, pending = [], []
    for row in structural:
        rid = row["id"]
        if rid in exclusions:
            continue
        if row["depth"] == 0:
            exclusions[rid] = {"reason": "inspection_only"}
            continue
        accepted, decisions = _decision(row, verdicts)
        if not accepted:
            exclusions[rid] = {"reason": "selection_mismatch", "decisions": decisions}
            continue
        potential.append(row)
        pending.extend(decisions)
        pending.extend(
            premise
            for premise in unresolved_model_premises(row, states_by_id)
            if premise not in decisions
        )
    reachable = _reachable(document, potential)
    for row in potential:
        if row["id"] not in reachable:
            exclusions[row["id"]] = {"reason": "reactants_unreachable_in_requested_set"}
    return (
        structural,
        [row for row in potential if row["id"] in reachable],
        [item for item in pending if item["target"] in reachable],
        exclusions,
    )


def _decision(row: dict, verdicts: dict) -> tuple[bool, list[dict]]:
    pending: list[dict] = []
    mismatches: list[dict] = []
    for name, expected in verdicts.items():
        match = assessment_by_proposition(row["assessments"], name)
        record = match[1] if match else {}
        actual = record.get("verdict", "not_recorded")
        if actual != expected:
            decisions = pending if actual == "unknown" else mismatches
            decisions.append(
                {
                    "target": row["id"],
                    "judgment": name,
                    "expected": expected,
                    "actual": actual,
                    "requirements": record.get("requirements", []),
                }
            )
    return (False, mismatches) if mismatches else (True, pending)


def _reachable(document: dict, rows: list[dict]) -> set[str]:
    return set(reaction_reachability(document["states"], rows).reaction_layers)


def _independent_goals(
    config: Config, analysis: AnalysisResult, reactions: list[dict]
) -> tuple[dict[str, DataRequest], list[dict]]:
    """Requests that survive even when the delivered graph contains no branches."""
    goals = _state_goals(config, analysis, set(analysis.metadata["supply_state_ids"]))
    equations = (
        index_equations(reactions, analysis.target_aliases) if config.requirements.equations else {}
    )
    issues = []
    for name, request in config.requirements.targets.items():
        if selector := config.requirements.equations.get(name):
            matches = selector.matching_ids(equations, analysis.target_aliases)
            if len(matches) != 1:
                issues.append(
                    {
                        "reason": "unresolved_quantity_target",
                        "name": name,
                        "request": request.document(),
                        **selector.options(),
                        "matching_reaction_ids": matches,
                    }
                )
                continue
            request = replace(request, target=matches[0])
        request = analysis.bind_request(request)
        goals[request.key] = request
    for target, reference in config.case.structures.items():
        if isinstance(reference, StructureReference):
            request = analysis.bind_request(DataRequest(target, "structure_identity"))
            goals[request.key] = request
    return goals, issues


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
    config: Config,
    analysis: AnalysisResult,
    rows: list[dict],
    rule_targets: dict[ReactionQuantity, set[str]],
) -> dict[str, DataRequest]:
    state_ids = {
        term["species"] for row in rows for side in ("reactants", "products") for term in row[side]
    }
    goals = _state_goals(config, analysis, state_ids)
    reaction_ids = {row["id"] for row in rows}
    required = {
        (target, rule.quantity)
        for rule, targets in rule_targets.items()
        for target in reaction_ids.intersection(targets)
    }
    for target, quantity in sorted(required):
        request = analysis.bind_request(DataRequest(target, quantity))
        goals[request.key] = request
    return goals


def _selection_requests(analysis: AnalysisResult, decisions: list[dict]) -> tuple[DataRequest, ...]:
    """Follow explicit scientific data dependencies, never explanatory labels."""
    claims = analysis.evaluation.state_assessments | analysis.evaluation.reaction_assessments
    pending = []
    for row in decisions:
        target = row.get("state", row["target"])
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
        if target in analysis.candidates.reactions and (
            quantity := JUDGMENT_QUANTITIES.get(judgment)
        ):
            # Availability is projected from this exact baseline result. Its missing
            # inputs live with the quantity, not in a second copy on the verdict.
            key = analysis.bind_request(DataRequest(target, quantity)).key
            requests[key] = analysis.quantity_results[key].request
        for requirement in claim.requirements:
            if requirement.data_request is not None:
                request = analysis.bind_request(requirement.data_request)
                requests.setdefault(request.key, request)
        pending.extend(claim.dependencies)
    return tuple(requests.values())


def needed(work: Work, provider: Provider) -> tuple[DataRequest, ...]:
    requests = work.operation_requests[provider.id]
    if provider.when == "always":
        return tuple(requests.values())
    forced = work.required_requests(provider)
    return tuple(
        request
        for name, request in requests.items()
        if name in forced
        or work.analysis.quantity_results[name].status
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
    unmatched: list[ReactionQuantity],
    document: dict,
    selection: dict,
    exclusions: dict[str, dict],
    target_issues: list[dict],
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
            detail = exclusions[identifier]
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
    # scope contains only reachable branches. Remove any branch and its
    # downstream consumers may lose a co-reactant, even if their own data pass.
    reachable = scoped if len(selected) == len(scoped) else _reachable(document, selected)
    delivered = _delivered_graph(selected, reachable, excluded, coverage)
    if any(not (rule.family or rule.process) for rule in unmatched):
        excluded.append({"reason": "no_reactions_in_requested_scope"})
    excluded.extend(target_issues)
    excluded.extend(
        {"reason": "no_reactions_matching_quantity_scope", **rule.document()}
        for rule in unmatched
        if rule.family or rule.process
    )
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
        selection,
    )


def _delivered_graph(
    selected: list[dict], reachable: set[str], excluded: list[dict], coverage: list[dict]
) -> list[dict]:
    for row in selected:
        identifier = row["id"]
        if identifier in reachable:
            coverage.append({"target": identifier, "disposition": "delivered"})
        else:
            detail = {"target": identifier, "reason": "reactants_unreachable_in_delivered_set"}
            excluded.append(detail)
            coverage.append(detail | {"disposition": "pending"})
    return [row for row in selected if row["id"] in reachable]
