"""Labels and coverage projected from saved verdicts and assigned prerequisites.

No evidence is evaluated here. A failed proposition takes precedence over its
unresolved dependencies; excluding a numerical record does not reject a reaction.
Counts describe candidates within the saved generation scope, not a mechanism.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Mapping
from typing import TypeVar

from reactgen.data_requests import baseline_quantity_index
from reactgen.model import Assessment, quantity_availability_verdict
from reactgen.propositions import JUDGMENT_QUANTITIES

_Claim = TypeVar("_Claim", Mapping, Assessment)

CAUSES = {
    "source_information": "data_missing",
    "investigation": "data_missing",
    "user_inputs": "input_missing",
    "source_review": "review_required",
    "source_selection": "selection_required",
    "identity": "identity_unresolved",
    "external_models": "model_unsupported",
    "transforms": "model_unsupported",
    "unsupported_inputs": "interface_unsupported",
}


def judgment_counts(items: list[dict]) -> dict:
    counts: dict[str, Counter] = {}
    for item in items:
        for layer, claim in item["assessments"].items():
            counts.setdefault(layer, Counter())[claim["verdict"]] += 1
    return {layer: dict(sorted(counts[layer].items())) for layer in sorted(counts)}


def assessment_by_proposition(
    assessments: Mapping[str, _Claim], proposition: str
) -> tuple[str, _Claim] | None:
    """Find one saved proposition, retaining its storage key for dependency references."""
    matches = [
        (name, record)
        for name, record in assessments.items()
        if (record.proposition if isinstance(record, Assessment) else record.get("proposition"))
        == proposition
    ]
    if len(matches) > 1:
        raise ValueError(f"ambiguous saved assessment proposition: {proposition}")
    return matches[0] if matches else None


def state_claim_references(states: list[dict], verdict: str) -> dict[str, list[dict]]:
    """Reference original state claims without repeating derived identity failures."""
    result = {}
    for state in states:
        assessments = state.get("assessments", {})
        propositions = {"state_existence_support", "ground_anion_electron_binding"}
        if verdict in {"fail", "unknown"}:
            propositions.add("state_representation_consistency")
        if verdict == "unknown":
            propositions.add("state_identity_resolution")
        references = [
            {"state": state["id"], "assessment": name, "proposition": claim["proposition"]}
            for name, claim in sorted(assessments.items())
            if claim.get("verdict") == verdict and claim.get("proposition") in propositions
        ]
        if references:
            result[state["id"]] = references
    return result


def _causes(record: dict) -> set[str]:
    return {
        CAUSES[item["responsibility"]]
        for item in record.get("requirements", [])
        if item["responsibility"] in CAUSES
    }


def _unresolved(causes: set[str]) -> dict:
    return {
        "label": next(iter(causes)) if len(causes) == 1 else "unresolved",
        "blocking_causes": sorted(causes),
    }


def numerical_outcome(record: dict) -> dict:
    """Native availability, coefficient use, or calculation; never occurrence."""
    status = record["status"]
    native_statuses = tuple(item["status"] for item in record.get("datasets", []))
    if status == "unavailable" and quantity_availability_verdict(status, native_statuses) == "fail":
        return {
            "label": "out_of_range"
            if all(item == "out_of_range" for item in native_statuses)
            else "excluded",
            "blocking_causes": [],
        }
    labels = {
        "available": "available",
        "valid": "available",
        "coefficient": "available",
        "computed": "computed",
        "invalid": "excluded",
        "out_of_range": "out_of_range",
        "conflict": "conflicting_data",
        "not_applicable": "not_applicable",
    }
    if status in labels:
        return {"label": labels[status], "blocking_causes": []}
    return _unresolved(_causes(record))


def assessment_outcome(
    assessment: dict,
    states: dict,
    numerical: dict | None = None,
) -> dict:
    """Follow declared dependencies only for an unresolved named proposition."""
    verdict = assessment["verdict"]
    if verdict != "unknown":
        label = {"pass": "satisfied", "fail": "not_satisfied", "not_applicable": "not_applicable"}
        return {"label": label[verdict], "blocking_causes": []}
    causes = _causes(assessment)
    pending = list(assessment.get("dependencies", []))
    visited: set[tuple[str, str]] = set()
    while pending:
        state_id, name = pending.pop()
        if (state_id, name) in visited:
            continue
        visited.add((state_id, name))
        dependency = states[state_id]["assessments"][name]
        if dependency["verdict"] == "unknown":
            causes.update(_causes(dependency))
            pending.extend(dependency.get("dependencies", []))
    if numerical is not None:
        projected = numerical_outcome(numerical)
        causes.update(projected["blocking_causes"])
        if projected["label"] == "conflicting_data":
            causes.add("review_required")
    return _unresolved(causes)


def add_labels(payload: dict) -> None:
    """Attach reproducible labels when creating a new canonical result."""
    for record, outcome, _ in _assessment_label_projections(payload):
        record.update(outcome)


def validate_labels(payload: dict) -> None:
    """Check current projections without reinterpreting evidence."""
    for projection in (_assessment_label_projections, _quantity_label_projections):
        for record, expected, target in projection(payload):
            if any(record.get(name) != value for name, value in expected.items()):
                raise ValueError(
                    f"outcome label contradicts saved verdict or prerequisites: {target}"
                )


def _assessment_label_projections(payload: dict) -> Iterator[tuple[dict, dict, str]]:
    states, reactions = payload["states"], payload["reactions"]
    index = {state["id"]: state for state in states}
    quantities = baseline_quantity_index(
        payload["quantity_results"], payload["input"]["conditions"]
    )
    for item in (*states, *reactions):
        for name, record in item["assessments"].items():
            yield (
                record,
                assessment_outcome(
                    record,
                    index,
                    quantities.get(item["id"], {}).get(JUDGMENT_QUANTITIES.get(name, ""))
                    if item["id"] not in index
                    else None,
                ),
                f"{item['id']}.{name}",
            )


def _quantity_label_projections(payload: dict) -> Iterator[tuple[dict, dict, str]]:
    for key, result in payload["quantity_results"].items():
        for record in (result, *result.get("datasets", ())):
            yield (
                record,
                numerical_outcome(record),
                key,
            )


def _coverage(records: list[dict]) -> dict:
    labels = Counter(record["label"] for record in records)
    total = len(records)
    applicable = total - labels["not_applicable"]
    missing = sum("data_missing" in record["blocking_causes"] for record in records)
    return {
        "total": total,
        "applicable": applicable,
        "by_label": dict(sorted(labels.items())),
        "data_missing": missing,
        "data_missing_fraction": missing / applicable if applicable else None,
        "unresolved_by_cause": dict(
            sorted(
                Counter(cause for record in records for cause in record["blocking_causes"]).items()
            )
        ),
    }


def coverage(states: list[dict], reactions: list[dict], quantity_results: dict[str, dict]) -> dict:
    """Separate candidate propositions and complete quantity-request denominators.

    Causes may overlap within one unresolved result. Each data-missing result
    counts once, and a rejected proposition never contributes to that count.
    """
    judgments: dict[str, dict[str, dict]] = {}
    targets = {}
    for subject, items in (("states", states), ("reactions", reactions)):
        judgments[subject] = {}
        targets[subject] = {
            "total": len(items),
            "with_data_missing_judgment": sum(
                any(
                    "data_missing" in result["blocking_causes"]
                    for result in item["assessments"].values()
                )
                for item in items
            ),
        }
        for domain in sorted({name for item in items for name in item["assessments"]}):
            records = [
                item["assessments"][domain] for item in items if domain in item["assessments"]
            ]
            judgments[subject][domain] = _coverage(records) | {
                "by_proposition": {
                    name: _coverage([record for record in records if record["proposition"] == name])
                    for name in sorted({record["proposition"] for record in records})
                }
            }
    quantities: dict[str, list[dict]] = {}
    native: dict[str, list[dict]] = {}
    for result in quantity_results.values():
        quantities.setdefault(result["quantity"], []).append(result)
        for record in result.get("datasets", ()):
            kind = record.get("kind") or "unknown_quantity"
            observable = record.get("observable") or "unspecified"
            key = f"{kind}/{observable}"
            native.setdefault(key, []).append(record)
    return {
        "judgments": judgments,
        "targets": targets,
        "native_quantities": {name: _coverage(records) for name, records in sorted(native.items())},
        "quantities": {name: _coverage(records) for name, records in sorted(quantities.items())},
        "interpretation": (
            "Proposition denominators count saved candidates; quantity denominators count "
            "complete requests in the selected scope, including their distinct points, "
            "references and dependencies. Native denominators count dataset evaluations "
            "within those requests, not independent observations. "
            "not_applicable is excluded from applicable. Data-missing fractions count unresolved "
            "results requiring source information, not rejected propositions, input, review, "
            "identity, selection or model work alone. Multiple causes can overlap. Domain counts "
            "are not added as independent work or mechanism completeness."
        ),
    }
