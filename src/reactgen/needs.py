"""Compact next-work summaries derived from saved conclusions and run preparation.

Groups share a subject, named proposition, saved outcome and work responsibility;
they do not declare their targets scientifically equivalent. Detailed saved
reasons and target identities remain available with ``detail=True``.
"""

from __future__ import annotations

from collections import Counter
from copy import deepcopy
from typing import Literal

from reactgen.data_requests import (
    DataRequest,
    baseline_quantity_index,
    normalize_request,
    required_operation_satisfied,
    source_quantity,
)
from reactgen.outcomes import coverage
from reactgen.presentation import reaction_equation, state_name
from reactgen.propositions import JUDGMENT_QUANTITIES
from reactgen.reaction_selection import requested_reaction_scope, scoped_reactions

RESPONSIBILITIES = {
    "user_inputs": "Supply the listed accepted physical input fields.",
    "source_information": (
        "Obtain or calculate the applicable scientific quantity or declaration. "
        "For a state quantity, inspect lookup adapters with acquire sources --for STATE QUANTITY."
    ),
    "source_review": "Review or repair the source record; selection does not approve it.",
    "identity": "Identify the stated physical target; a formula alone does not supply it.",
    "source_selection": "Choose among the applicable sources using data.selection.",
    "external_models": (
        "The named physical relation or model is unsupported; scalar input is insufficient."
    ),
    "transforms": "This conversion is not performed by the current coefficient workflow.",
    "unsupported_inputs": "The required quantity is not accepted by the current input interface.",
    "investigation": "Investigate evidence for this proposition; missing support is not a denial.",
    "failed_proposition": "Inspect the failed proposition; it does not reject every candidate use.",
    "excluded_data": (
        "This record is excluded under the saved conditions; it does not deny the reaction."
    ),
}


def diagnostic_scope(document: dict, scope: str | None) -> str:
    return scope if scope is not None else ("requested" if "delivery" in document else "candidates")


def build(
    document: dict,
    *,
    detail: bool = False,
    data_missing_only: bool = False,
    reactions: list[dict] | None = None,
    scope: str | None = None,
    run: dict | None = None,
) -> dict:
    """Summarize existing findings without reassessing evidence or opening assets."""

    if scope is None:
        scope = diagnostic_scope(document, None) if reactions is None else "candidates"
    quantity_scope = _quantity_scope(scope, reactions)
    if scope != "candidates":
        reactions = scoped_reactions(document, scope, reactions)
    selected = document["reactions"] if reactions is None else reactions
    states = document["states"] if reactions is None else _participant_states(document, selected)
    names = {state["id"]: state_name(state) for state in document["states"]}
    baseline = baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    )
    items, labels = _findings(states, selected, names, baseline)
    keys = _quantity_keys(document, quantity_scope, states, selected)
    quantities = {key: document["quantity_results"][key] for key in keys}
    items.extend(_quantity_findings(document, labels, keys))
    if data_missing_only:
        items = _data_missing(items)
    groups, details = _groups(items, detail=detail)
    tasks = _tasks(items)
    work = _work_groups(tasks, labels)
    output = {
        "summary": {
            "groups": len(groups),
            "findings": len(items),
            "known_prerequisites": len(tasks),
            "derived_findings": sum(bool(item.get("derived_from")) for item in items),
            "findings_without_prerequisites": sum(
                not item.get("prerequisites") and not item.get("derived_from") for item in items
            ),
            "by_responsibility": dict(
                sorted(Counter(row["responsibility"] for row in items).items())
            ),
            "interpretation": (
                "Findings include individual saved propositions and dataset exclusions. "
                "Known prerequisites count distinct target/quantity/work combinations; "
                "derived findings are not counted again as work. Groups do not imply "
                "a common cause or that one task resolves every affected conclusion. "
                "They do not establish mechanism completeness or predictive ability. "
                "Use --detail for every target and its saved reason."
            ),
        },
        "input": document["input"],
        "work": work,
        "responsibilities": {
            name: explanation
            for name, explanation in RESPONSIBILITIES.items()
            if any(group["responsibility"] == name for group in groups)
        },
        "needs": groups,
        "generation": document["metadata"]["generation"],
    }
    if detail:
        output["details"] = details
        output["work_details"] = list(tasks.values())
    output["selection_scope"] = {
        "scope": scope,
        "reactions": len(selected),
        "states": len(states),
        "participant_states": len(_participant_states(document, selected))
        if reactions is None
        else len(states),
        "quantities": {
            "all": "all",
            "selected": "selected_and_dependencies",
            "requested": "requested_and_dependencies",
        }[quantity_scope],
    }
    if delivery := document.get("delivery"):
        output["delivery"] = _delivery_summary(document, selected, detail)
        if detail:
            output["required_quantities"] = [
                deepcopy(quantities[key])
                for key in delivery["required_keys"]
                if key in quantities and quantities[key]["status"] != "available"
            ]
    completion_tasks = tasks if data_missing_only else _tasks(_data_missing(items))
    output["coverage"] = (
        document["summary"]["coverage"]
        if reactions is None
        else coverage(states, selected, quantities)
    )
    output["data_completion"] = [
        task
        for task in completion_tasks.values()
        if task["responsibility"] in {"source_information", "investigation"}
    ]
    operation_keys = set(document["quantity_results"]) if quantity_scope == "requested" else keys
    if run is not None:
        output["run"] = _run_diagnostics(run, operation_keys, labels, quantity_scope != "selected")
    return output


def _delivery_summary(document: dict, reactions: list[dict], detail: bool) -> dict:
    delivery = document["delivery"]
    identifiers = {row["id"] for row in reactions}
    rows = [row for row in delivery["coverage"] if row["target"] in identifiers]
    summary = {
        "completion": delivery["completion"],
        "representation": delivery["representation"],
        "delivered_reactions": len(delivery["reaction_ids"]),
        "selection_pending": delivery["selection_pending"],
        "scope_issues": [issue for issue in delivery["excluded"] if "target" not in issue],
        "scoped_dispositions": dict(sorted(Counter(row["disposition"] for row in rows).items())),
    }
    if requested := requested_reaction_scope(document):
        summary["reaction_scope"] = requested
    if detail:
        summary["pending"] = [row for row in rows if row["disposition"] == "pending"]
        summary["excluded"] = [
            row for row in rows if row["disposition"] not in {"pending", "delivered"}
        ]
    return summary


def _preparation(preparation: list[dict], keys: set[str]) -> list[dict]:
    """Project saved pending operations onto the selected complete requests."""
    if not isinstance(preparation, list):
        raise ValueError("run preparation must be a list")
    pending = []
    for row in preparation:
        if not isinstance(row, dict) or not isinstance(row.get("attempts"), list):
            raise ValueError("run preparation must contain provider attempts")
        attempts = []
        for attempt in row["attempts"]:
            if not isinstance(attempt, dict) or not isinstance(attempt.get("request"), dict):
                raise ValueError("run preparation attempt must retain its complete request")
            request = DataRequest(**attempt["request"])
            if request.key not in keys:
                continue
            attempts.append(deepcopy(attempt))
        if attempts:
            pending.append(deepcopy(row) | {"attempts": attempts})
    return pending


def _run_diagnostics(run: dict, keys: set[str], labels: dict, include_unmatched: bool) -> dict:
    """Report current execution receipts independently from the delivered reaction set."""
    pending = _preparation(run.get("preparation", []), keys)
    blocked = {
        (row["id"], DataRequest(**attempt["request"]).key)
        for row in pending
        for attempt in row["attempts"]
    }
    methods = run.get("assessment_methods", ())
    rules = {
        (rule[name], key): rule
        for rule in methods
        for name in ("calculation_provider", "reference_provider")
        if rule.get(name)
        for key in rule["request_keys"]
    }
    issues = [
        {k: rule[k] for k in ("layer", "quantity", "target", "related_state") if k in rule}
        | {"status": "unmatched", "reason": rule["reason"]}
        for rule in methods
        if include_unmatched and rule.get("reason") == "no_matching_stage_quantity"
    ]
    latest = {}
    for row in run.get("providers", ()):
        attempts = {DataRequest(**entry["request"]).key: entry for entry in row["attempts"]}
        for provider, owned in row["provider_requests"].items():
            for key in owned:
                attempt = attempts[key]
                binding = run["coverage"].get(provider, {}).get(key, {})
                if (
                    key in keys
                    and binding.get("required")
                    and (provider, key) not in blocked
                    and binding["job"] == row["job"]["id"]
                    and binding["output"] == attempt["output"]
                ):
                    latest[provider, key] = (row, attempt, DataRequest(**attempt["request"]))
    for (provider, key), (row, attempt, request) in latest.items():
        rule = rules.get((provider, key), {})
        route = None
        if rule:
            route = "reference" if provider == rule.get("reference_provider") else "calculation"
        if not required_operation_satisfied(attempt["status"], route, rule.get("judge_by")):
            issues.append(
                {
                    "provider": provider,
                    "operation": row["operation"],
                    **({"layer": rule["layer"], "route": route} if rule else {}),
                    "request": request.document(),
                    "target_label": labels.get(request.target, request.target),
                    "status": attempt["status"],
                    "reason": attempt["reason"],
                }
            )
    return {
        "status": run["status"],
        **({"error": run["error"]} if run.get("error") else {}),
        "preparation": pending,
        "operation_issues": issues,
        **(
            {"operation_activity": deepcopy(run.get("operation_activity", []))}
            if include_unmatched
            else {}
        ),
    }


def _quantity_scope(
    scope: str, reactions: list[dict] | None
) -> Literal["all", "selected", "requested"]:
    if reactions is not None or scope == "delivered":
        return "selected"
    if scope == "requested":
        return "requested"
    return "all"


def _quantity_keys(
    document: dict, scope: str, states: list[dict], reactions: list[dict]
) -> set[str]:
    """Keep explicit goals, or selected subjects and their saved quantity dependencies."""
    results = document["quantity_results"]
    if scope == "all":
        return set(results)
    if scope not in {"selected", "requested"}:
        raise ValueError("needs quantity scope must be all, requested or selected")
    targets = {row["id"] for row in (*states, *reactions)}
    selected = {key for key, result in results.items() if result["request"]["target"] in targets}
    if scope == "requested":
        if "delivery" not in document:
            raise ValueError("requested quantities require a saved delivery decision")
        selected.update(document["delivery"]["required_keys"])
    pending = list(selected)
    for key in pending:
        for declaration in results[key].get("dependency_requests", ()):
            dependency = DataRequest(**declaration).key
            if dependency in results and dependency not in selected:
                selected.add(dependency)
                pending.append(dependency)
    return selected


def _quantity_findings(document: dict, names: dict[str, str], keys: set[str]) -> list[dict]:
    """Project unresolved requested uses, including subjects outside the candidate graph."""
    results = document["quantity_results"]
    fallback = {
        "not_generated": "identity",
        "identity_unresolved": "identity",
        "conflict": "source_selection",
        "review_required": "source_review",
        "out_of_range": "excluded_data",
        "invalid": "excluded_data",
    }
    items = []
    for key, result in sorted(results.items()):
        if key not in keys:
            continue
        request = result["request"]
        target, quantity = request["target"], request["quantity"]
        base = {
            "subject": "quantity",
            "id": key,
            "target": names.get(target, target),
            "judgment": quantity,
            "proposition": f"quantity_use:{quantity}",
            "status": result["status"],
            "reason": result.get("reason", ""),
            "request": request,
        }
        if result["status"] not in {"available", "not_applicable"}:
            items.extend(
                _saved_work_items(base, result, fallback.get(result["status"], "investigation"))
            )
        for dataset in result.get("datasets", ()):
            if dataset["status"] == "valid":
                continue
            finding = {
                "subject": "dataset",
                "id": f"{key}/{dataset['dataset_id']}",
                "dataset_id": dataset["dataset_id"],
                "reaction_id": target,
                "target": names.get(target, target),
                "request": request,
                "judgment": "dataset",
                "proposition": "native_numerical_quantity_availability",
                "scope": dataset["scope"],
                "status": dataset["status"],
                "reason": dataset["reason"],
            }
            items.extend(
                _saved_work_items(
                    finding,
                    dataset,
                    "excluded_data" if dataset["status"] == "out_of_range" else "investigation",
                )
            )
    return items


def _participant_states(document: dict, reactions: list[dict]) -> list[dict]:
    participants = {
        term["species"]
        for reaction in reactions
        for term in (*reaction["reactants"], *reaction["products"])
    }
    return [state for state in document["states"] if state["id"] in participants]


def _findings(
    states: list[dict], reactions: list[dict], names: dict, quantities: dict[str, dict[str, dict]]
) -> tuple[list[dict], dict]:
    labels = dict(names)
    for reaction in reactions:
        label = reaction_equation(reaction, names)
        labels[reaction["id"]] = label
    items = []
    for subject, candidates in (("state", states), ("reaction", reactions)):
        for candidate in sorted(candidates, key=lambda item: item["id"]):
            identifier = candidate["id"]
            target = {"subject": subject, "id": identifier, "target": labels[identifier]}
            items.extend(_assessment_items(candidate, target, quantities.get(identifier, {})))
    return items, labels


def _data_missing(items: list[dict]) -> list[dict]:
    return [item for item in items if "data_missing" in item["blocking_causes"]]


def _assessment_items(candidate: dict, target: dict, quantities: dict[str, dict]) -> list[dict]:
    items = []
    for name, judgment in sorted(candidate["assessments"].items()):
        if judgment["verdict"] not in {"unknown", "fail"}:
            continue
        base = target | {
            "judgment": name,
            "proposition": judgment.get("proposition", ""),
            "status": judgment["verdict"],
            "reason": judgment["message"],
        }
        dependencies = judgment.get("dependencies", [])
        if dependencies:
            base["derived_from"] = [
                {"subject": "state", "id": state, "judgment": layer}
                for state, layer in dependencies
            ]
        source_quantity = JUDGMENT_QUANTITIES.get(name)
        if target["subject"] == "reaction" and source_quantity in quantities:
            request = quantities[source_quantity]["request"]
            base["derived_from"] = [
                {
                    "subject": "quantity",
                    "id": DataRequest(**request).key,
                    "judgment": source_quantity,
                }
            ]
        fallback = "failed_proposition" if judgment["verdict"] == "fail" else "investigation"
        items.extend(_saved_work_items(base, judgment, fallback))
    return items


def _saved_work_items(base: dict, result: dict, fallback: str) -> list[dict]:
    """Keep assigned work and reasons exactly as stored by its owning operation."""
    base = base | {
        "label": result.get("label", "unresolved"),
        "blocking_causes": result.get("blocking_causes", []),
    }
    if base["label"] in {"excluded", "out_of_range"}:
        fallback = "excluded_data"
    requirements = result.get("requirements", []) if result.get("verdict") != "fail" else []
    if not requirements:
        return [base | {"responsibility": fallback, "requirements": ()}]
    by_role: dict[str, list[dict]] = {}
    for requirement in requirements:
        by_role.setdefault(requirement["responsibility"], []).append(requirement)
    return [
        base
        | {
            "responsibility": role,
            "requirements": tuple(sorted({item["quantity"] for item in selected})),
            "prerequisites": selected,
        }
        for role, selected in sorted(by_role.items())
    ]


def _tasks(items: list[dict]) -> dict[tuple[str, ...], dict]:
    """Deduplicate explicit prerequisites, never inferred causes of a message."""
    tasks: dict[tuple[str, ...], dict] = {}
    references: dict[tuple[str, str, str], set[tuple[str, ...]]] = {}
    for item in items:
        identifier = (item["subject"], item["id"], item["judgment"])
        for requirement in item.get("prerequisites", []):
            request = requirement.get("data_request")
            context = request or _work_request_context(requirement, item.get("request"))
            key = (
                requirement["responsibility"],
                requirement["target"],
                requirement["quantity"],
                requirement.get("related_state") or "",
                normalize_request(DataRequest(**context)).key if context else "",
            )
            references.setdefault(identifier, set()).add(key)
            task = tasks.setdefault(
                key,
                {
                    "responsibility": key[0],
                    "target": key[1],
                    "quantity": key[2],
                    "reasons": [],
                    "affected": [],
                }
                | ({"related_state": key[3]} if key[3] else {})
                | ({"data_request": request} if request else {})
                | ({"request": context} if context and not request else {}),
            )
            reason = requirement.get("reason", "")
            if reason and reason not in task["reasons"]:
                task["reasons"].append(reason)
            affected = {name: item[name] for name in ("subject", "id", "judgment", "proposition")}
            if affected not in task["affected"]:
                task["affected"].append(affected)
    _include_dependents(tasks, references, items)
    return dict(sorted(tasks.items()))


def _work_request_context(requirement: dict, request: dict | None) -> dict | None:
    """Retain a failed use's reference without turning human work into an operation."""
    if (
        request
        and requirement["target"] == request["target"]
        and requirement["quantity"] in {request["quantity"], source_quantity(request["quantity"])}
    ):
        return request
    return None


def _include_dependents(tasks: dict, references: dict, items: list[dict]) -> None:
    dependents: dict[tuple[str, str, str], list[tuple[tuple[str, str, str], dict]]] = {}
    for item in items:
        if item["status"] in {"fail", "not_applicable"}:
            continue
        identifier = (item["subject"], item["id"], item["judgment"])
        affected = {name: item[name] for name in ("subject", "id", "judgment", "proposition")}
        for reference in item.get("derived_from", []):
            key = (reference["subject"], reference["id"], reference["judgment"])
            dependents.setdefault(key, []).append((identifier, affected))
    pending = list(references)
    while pending:
        key = pending.pop()
        for identifier, affected in dependents.get(key, ()):
            additions = references[key] - references.get(identifier, set())
            if not additions:
                continue
            references.setdefault(identifier, set()).update(additions)
            for task_key in sorted(additions):
                if affected not in tasks[task_key]["affected"]:
                    tasks[task_key]["affected"].append(affected)
            pending.append(identifier)


def _work_groups(tasks: dict, names: dict[str, str]) -> list[dict]:
    groups: dict[tuple[str, str], list[dict]] = {}
    for task in tasks.values():
        groups.setdefault((task["responsibility"], task["quantity"]), []).append(task)
    return [
        {
            "responsibility": key[0],
            "quantity": key[1],
            "target_tasks": len(members),
            "target_examples": [_work_target_name(item, names) for item in members[:3]],
            "affected_findings": sum(len(item["affected"]) for item in members),
        }
        for key, members in sorted(groups.items())
    ]


def _work_target_name(task: dict, names: dict[str, str]) -> str:
    target = names.get(task["target"], task["target"])
    related = task.get("related_state")
    return f"{target} → {names.get(related, related)}" if related is not None else target


def _groups(items: list[dict], *, detail: bool) -> tuple[list[dict], list[dict]]:
    fields: tuple[str, ...] = (
        "responsibility",
        "subject",
        "judgment",
        "proposition",
        "status",
        "requirements",
    )
    if items and "label" in items[0]:
        fields = (*fields, "label")
    grouped: dict[tuple, list[dict]] = {}
    for item in items:
        grouped.setdefault(tuple(item[field] for field in fields), []).append(item)
    groups: list[dict] = []
    details: list[dict] = []
    for index, (key, members) in enumerate(sorted(grouped.items()), start=1):
        reasons = Counter(item["reason"] for item in members)
        examples = sorted(
            members, key=lambda item: (item["target"], item["id"], item.get("reaction_id", ""))
        )
        group = dict(zip(fields, key, strict=True))
        group["requirements"] = list(group["requirements"])
        group.update(
            group=index,
            count=len(members),
            reason_variants=len(reasons),
            reason_examples=[
                {"reason": reason, "count": count}
                for reason, count in sorted(reasons.items(), key=lambda item: (-item[1], item[0]))[
                    :3
                ]
            ],
            target_examples=list(dict.fromkeys(item["target"] for item in examples))[:3],
        )
        groups.append(group)
        if detail:
            details.extend(
                item | {"group": index, "requirements": list(item["requirements"])}
                for item in examples
            )
    return groups, details
