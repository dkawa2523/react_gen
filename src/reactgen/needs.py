"""Compact next-work summaries derived only from saved conclusions.

Groups share a subject, named proposition, saved outcome and work responsibility;
they do not declare their targets scientifically equivalent. Detailed saved
reasons and target identities remain available with ``detail=True``.
"""

from __future__ import annotations

from collections import Counter

from reactgen.data_requests import DataRequest, normalize_quantity, normalize_request
from reactgen.outcomes import coverage, numerical_outcome
from reactgen.presentation import reaction_equation, state_name

RESPONSIBILITIES = {
    "user_inputs": "Supply the listed accepted physical input fields.",
    "source_information": (
        "Obtain or calculate the applicable scientific quantity or declaration; "
        "physical input does not fill it."
    ),
    "source_review": "Review or repair the source record; selection does not approve it.",
    "identity": "Identify the stated physical target; a formula alone does not supply it.",
    "source_selection": "Choose among the applicable sources using data_selection.",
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


def build(
    document: dict,
    *,
    detail: bool = False,
    data_missing_only: bool = False,
    reactions: list[dict] | None = None,
) -> dict:
    """Summarize existing findings without reassessing evidence or opening assets."""

    selected = document["reactions"] if reactions is None else reactions
    states = document["states"] if reactions is None else _participant_states(document, selected)
    names = {state["id"]: state_name(state) for state in document["states"]}
    items, labels = _findings(states, selected, names)
    quantity_targets = None if reactions is None else {row["id"] for row in (*states, *selected)}
    items.extend(_quantity_findings(document, names, quantity_targets))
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
    if reactions is not None:
        output["selection_scope"] = {"reactions": len(selected), "participant_states": len(states)}
    if delivery := document.get("delivery"):
        output["delivery"] = {
            "completion": delivery["completion"],
            "representation": delivery["representation"],
            "delivered_reactions": len(delivery["reaction_ids"]),
            "selection_pending": delivery["selection_pending"],
        }
        if detail:
            output["delivery"]["pending"] = [
                row for row in delivery["coverage"] if row["disposition"] == "pending"
            ]
    completion_tasks = tasks if data_missing_only else _tasks(_data_missing(items))
    output["coverage"] = (
        document["summary"]["coverage"] if reactions is None else coverage(states, selected)
    )
    output["data_completion"] = [
        task
        for task in completion_tasks.values()
        if task["responsibility"] in {"source_information", "investigation"}
    ]
    return output


def _quantity_findings(
    document: dict, names: dict[str, str], targets: set[str] | None
) -> list[dict]:
    """Project unresolved requested uses, including subjects outside the candidate graph."""
    results = document.get("quantity_results", {})
    required = set(document.get("delivery", {}).get("required_keys", results))
    fallback = {
        "not_supported": "external_models",
        "not_generated": "identity",
        "identity_unresolved": "identity",
        "conflict": "source_selection",
        "review_required": "source_review",
        "out_of_range": "excluded_data",
        "invalid": "excluded_data",
    }
    items = []
    by_target = {row["id"]: row for row in document["reactions"]}
    for key, result in sorted(results.items()):
        if key not in required or result["status"] in {"available", "not_applicable"}:
            continue
        request = result["request"]
        target, quantity = request["target"], request["quantity"]
        if targets is not None and "delivery" not in document and target not in targets:
            continue
        if _represented_quantity(result, by_target.get(target), document["input"]["conditions"]):
            continue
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
        projected = result | numerical_outcome(result)
        items.extend(
            _saved_work_items(base, projected, fallback.get(result["status"], "investigation"))
        )
    return items


def _represented_quantity(result: dict, row: dict | None, conditions: dict) -> bool:
    """Avoid reporting the same baseline quantity again through its row projection."""
    request = result["request"]
    if any(request.get(name) for name in ("reference", "definition", "related_state")):
        return False
    if any(conditions.get(name) != value for name, value in request.get("conditions", {}).items()):
        return False
    if row is None:
        return False
    saved = (
        row.get("data_use")
        if request["quantity"] == "rate_coefficient"
        else row.get("thermochemical_calculations", {}).get(request["quantity"])
    )
    if saved is None:
        return False
    status = "available" if saved["status"] in {"coefficient", "computed"} else saved["status"]
    return status == result["status"] and all(
        saved.get(name) == result.get(name) for name in ("value", "unit")
    )


def _participant_states(document: dict, reactions: list[dict]) -> list[dict]:
    participants = {
        term["species"]
        for reaction in reactions
        for term in (*reaction["reactants"], *reaction["products"])
    }
    return [state for state in document["states"] if state["id"] in participants]


def _findings(states: list[dict], reactions: list[dict], names: dict) -> tuple[list[dict], dict]:
    labels = dict(names)
    for reaction in reactions:
        label = reaction_equation(reaction, names)
        labels[reaction["id"]] = label
        for dataset in reaction.get("data_use", {}).get("datasets", ()):
            labels.setdefault(dataset["dataset_id"], label)
    items = []
    for subject, candidates in (("state", states), ("reaction", reactions)):
        for candidate in sorted(candidates, key=lambda item: item["id"]):
            identifier = candidate["id"]
            target = {"subject": subject, "id": identifier, "target": labels[identifier]}
            items.extend(_assessment_items(candidate, target))
            if subject == "reaction":
                items.extend(_numerical_items(candidate, target))
                items.extend(_calculation_items(candidate, target))
    return items, labels


def _data_missing(items: list[dict]) -> list[dict]:
    return [item for item in items if "data_missing" in item["blocking_causes"]]


def _assessment_items(candidate: dict, target: dict) -> list[dict]:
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
        if (
            target["subject"] == "reaction"
            and name == "kinetics"
            and judgment.get("proposition") == "rate_coefficient_availability"
        ):
            base["derived_from"] = [
                {"subject": "reaction", "id": target["id"], "judgment": "data_use"}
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


def _numerical_items(candidate: dict, target: dict) -> list[dict]:
    if (use := candidate.get("data_use")) is None:
        return []
    items = []
    if use["status"] not in {"coefficient", "not_applicable"}:
        base = target | {
            "judgment": "data_use",
            "proposition": "coefficient_use_under_supplied_conditions",
            "scope": use["scope"],
            "status": use["status"],
            "reason": use["reason"],
        }
        items.extend(_saved_work_items(base, use, "investigation"))
    for dataset in use["datasets"]:
        if dataset["status"] == "valid":
            continue
        base = {
            "subject": "dataset",
            "reaction_id": target["id"],
            "id": dataset["dataset_id"],
            "target": target["target"],
            "judgment": "dataset",
            "proposition": "native_numerical_quantity_availability",
            "scope": dataset["scope"],
            "status": dataset["status"],
            "reason": dataset["reason"],
        }
        fallback = "excluded_data" if dataset["status"] == "out_of_range" else "investigation"
        items.extend(_saved_work_items(base, dataset, fallback))
    return items


def _calculation_items(candidate: dict, target: dict) -> list[dict]:
    items = []
    for quantity, result in sorted(candidate.get("thermochemical_calculations", {}).items()):
        status, requirements = result["status"], result["requirements"]
        if status in {"computed", "not_applicable"} or (
            status == "unavailable" and not requirements
        ):
            continue
        base = target | {
            "judgment": f"calculation:{quantity}",
            "proposition": f"calculation_availability:{quantity}",
            "status": status,
            "reason": result["reason"],
        }
        fallback = "excluded_data" if status == "out_of_range" else "investigation"
        items.extend(_saved_work_items(base, result, fallback))
    return items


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
        and normalize_quantity(requirement["quantity"]) == normalize_quantity(request["quantity"])
    ):
        return request
    return None


def _include_dependents(tasks: dict, references: dict, items: list[dict]) -> None:
    for item in items:
        if item["status"] == "fail":
            continue
        affected = {name: item[name] for name in ("subject", "id", "judgment", "proposition")}
        for reference in item.get("derived_from", []):
            key = (reference["subject"], reference["id"], reference["judgment"])
            for task_key in references.get(key, []):
                if affected not in tasks[task_key]["affected"]:
                    tasks[task_key]["affected"].append(affected)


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
