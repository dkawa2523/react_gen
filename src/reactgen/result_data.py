"""Pure scientific projections shared by live selection and canonical persistence.

These functions do not create tables, calculate pathways, read storage, or
validate a public file format. Scientific requests, results and source
declarations are preserved; concrete execution resources stay in the run log.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import asdict, fields, is_dataclass
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from typing import TYPE_CHECKING, Any

from reactgen import outcomes
from reactgen.case import Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest, source_quantity
from reactgen.evidence import ReactionEvidence
from reactgen.model import (
    Requirement,
    StateCandidate,
    ThermochemicalCalculation,
    canonical_state_label,
    coefficient_availability_verdict,
    participant_support_verdict,
    state_excitation,
    state_lifetime_class,
)
from reactgen.records import (
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    selectable_state_record_id,
)

if TYPE_CHECKING:
    from reactgen.pipeline import AnalysisResult
    from reactgen.selection import DataSelection


QUANTITY_RESULT_FORMAT = 12


def selection_view(result: AnalysisResult) -> dict:
    """Expose only identities and saved propositions needed for live delivery.

    Original records, numerical payloads and public archive validation belong
    to persistence. Selection reads the same candidates and judgments without
    serializing their scientific originals during every supplementation pass.
    """
    _validate_live_links(result)
    return {
        "input": result.input,
        "metadata": result.metadata,
        "states": [
            _state_identity_document(result, state)
            for state in sorted(result.candidates.states.values(), key=lambda item: item.id)
        ],
        "reactions": [
            _reaction_identity_document(result, reaction)
            for reaction in sorted(result.candidates.reactions.values(), key=lambda item: item.id)
        ],
    }


def _reaction_identity_document(result: AnalysisResult, reaction) -> dict:
    item = _plain(asdict(reaction))
    item["reactants"] = [_plain(term._asdict()) for term in reaction.reactants]
    item["products"] = [_plain(term._asdict()) for term in reaction.products]
    item["equation"] = reaction.equation
    item["reaction_type"] = reaction.process.replace("_", " ")
    item["assessments"] = _assessment_payload(result.evaluation.reaction_assessments[reaction.id])
    return item


def _state_identity_document(result: AnalysisResult, state: StateCandidate) -> dict:
    item = _plain(asdict(state))
    item["assessments"] = _assessment_payload(result.evaluation.state_assessments[state.id])
    item["evidence"] = {"match": result.evaluation.state_evidence[state.id].match}
    if group := result.evaluation.complete_level_groups.get(state.id):
        item["members"] = list(group.members)
        item["complete_membership_record"] = group.source["record_ref"]
    return item


def analysis_view(result: AnalysisResult) -> dict:
    """Project the complete current scientific result for canonical persistence.

    This is the same state/reaction projection persistence uses. Source and
    calculation qualification belongs to their input/calculation boundaries;
    identity, reference and finite-value checks here protect live consumers.
    """
    _validate_live_links(result)
    collision_properties = result.evaluation.collision_properties
    calculations = result.evaluation.thermochemical_calculations
    coefficient_uses = result.evaluation.data_use
    states = [
        _state_document(result, state, collision_properties.get(state.id))
        for state in sorted(result.candidates.states.values(), key=lambda item: item.id)
    ]
    reactions = []
    for reaction in sorted(result.candidates.reactions.values(), key=lambda item: item.id):
        item = _reaction_identity_document(result, reaction)
        item["evidence"] = _reaction_evidence_payload(
            result.evaluation.reaction_evidence[reaction.id]
        )
        prepared = calculations.get(reaction.id, {})
        if (use := coefficient_uses.get(reaction.id)) is not None:
            item["data_use"] = _plain(use)
        item["thermochemical_calculations"] = _plain(prepared)
        reactions.append(item)
    outcomes.add_labels(states, reactions)
    output: dict[str, Any] = {
        "input": result.input,
        "metadata": result.metadata | {"helper_view_format": QUANTITY_RESULT_FORMAT},
        "states": states,
        "reactions": reactions,
        "quantity_results": {
            key: value.document() for key, value in result.quantity_results.items()
        },
    }
    if result.delivery:
        output["delivery"] = _plain(result.delivery)
    if reference_ids := result.evaluation.calculation_reference_state_ids:
        output["metadata"]["calculation_reference_state_ids"] = list(reference_ids)
    finite_values(output)
    validate_assessments(output)
    validate_quantity_results(output)
    return output


def _validate_live_links(result: AnalysisResult) -> None:
    states, reactions = result.candidates.states, result.candidates.reactions
    evaluation = result.evaluation
    for name, candidates, assessments, evidence in (
        ("state", states, evaluation.state_assessments, evaluation.state_evidence),
        ("reaction", reactions, evaluation.reaction_assessments, evaluation.reaction_evidence),
    ):
        if any(key != candidate.id for key, candidate in candidates.items()):
            raise ValueError(f"{name} result key contradicts its physical identity")
        if candidates.keys() != assessments.keys() or candidates.keys() != evidence.keys():
            raise ValueError(f"{name} result does not cover the same candidates and evidence")
    for reaction in reactions.values():
        if any(term.species not in states for term in (*reaction.reactants, *reaction.products)):
            raise ValueError(f"reaction result refers to an absent state: {reaction.id}")


def finite_values(value: Any) -> None:
    """Reject nonfinite result values while retaining raw declarations as text."""
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError("nonfinite numerical value in result")
    if isinstance(value, dict):
        for item in value.values():
            finite_values(item)
    elif isinstance(value, list):
        for item in value:
            finite_values(item)


def _assessment_payload(assessments: dict) -> dict:
    payload = _plain(assessments)
    for assessment in payload.values():
        if not assessment["record_inputs"]:
            del assessment["record_inputs"]
    return payload


def _state_document(
    result: AnalysisResult, state: StateCandidate, properties: dict[str, dict] | None
) -> dict:
    item = _state_identity_document(result, state)
    if properties:
        item["collision_properties"] = properties
    item["state_axes"] = {
        "excitation": state_excitation(state.state.kind, state.state.label),
        "lifetime_class": state_lifetime_class(state.state.kind, state.classes),
        "canonical_label": canonical_state_label(state.state.kind, state.state.label),
        "structure_scope": state.structure or "composition_only",
    }
    evidence = result.evaluation.state_evidence[state.id]
    item["evidence"] = _plain(evidence, declaration=True)
    item["evidence"].pop("selection", None)
    item["evidence"].pop("target", None)
    record_refs = {
        entry["record_ref"]
        for value in item.get("collision_properties", {}).values()
        for entry in value["records"]
    }
    if group := result.evaluation.complete_level_groups.get(state.id):
        item["members"] = list(group.members)
        item["complete_membership_record"] = group.source["record_ref"]
        record_refs.add(group.source["record_ref"])
    for name in ("records", "related_records"):
        for saved, record in zip(item["evidence"][name], getattr(evidence, name), strict=True):
            saved["record_id"] = selectable_state_record_id(record)
            if record_refs and (ref := calculation_record_reference(record)) in record_refs:
                saved["record_ref"] = ref
            if record.molecular_identity is None:
                saved.pop("molecular_identity", None)
            _omit_default_record_fields(saved)
    return item


def scientific_records(result: AnalysisResult) -> dict:
    records = [
        (record.id, record.id, scientific_record_payload(record))
        for record in result.evaluation.calculation_sources.values()
    ]
    records.extend(
        (
            record_id,
            target,
            scientific_record_payload(record) | {"calculation_target": target},
        )
        for target, references in result.evaluation.referenced_state_records.items()
        for record in references
        for record_id in (selectable_state_record_id(record),)
    )
    # Keep existing keys for unique portable IDs. Distinct sources/targets with
    # that ID are independent declarations and must survive the same archive.
    reserved = {record_id for record_id, _, _ in records}
    distinct: dict[tuple[str, str, str], dict] = {}
    for record_id, target, record in records:
        identity = record_id, target, calculation_record_reference(record)
        previous = distinct.get(identity)
        # A declaration supplied in both roles can nominate. Storage order
        # must not present that same declaration as reference-only.
        if (
            record.get("candidate_scope") == "reference_only"
            and previous is not None
            and previous.get("candidate_scope") != "reference_only"
        ):
            continue
        distinct[identity] = _omit_default_record_fields(record)
    saved = {}
    for (record_id, target, ref), record in sorted(distinct.items()):
        key = record_id
        if key in saved:
            key = f"{target}/{ref}"
            while key in reserved or key in saved:
                key = f"~{key}"
        saved[key] = record
    return saved


def _reaction_evidence_payload(evidence: ReactionEvidence) -> dict:
    payload = _plain(evidence, declaration=True)
    payload.pop("selection", None)
    payload.pop("target", None)
    if not evidence.structure_aliases:
        payload.pop("structure_aliases", None)
    if not evidence.observable_records:
        payload.pop("observable_records", None)
    if not evidence.observable_structure_aliases:
        payload.pop("observable_structure_aliases", None)
    for group in ("records", "related_records", "observable_records"):
        for record in payload.get(group, ()):
            if not record["molecular_identities"]:
                record.pop("molecular_identities")
            _omit_default_record_fields(record)
    return payload


def _omit_default_record_fields(record: dict) -> dict:
    record.pop("checked_quantities", None)
    record.pop("calculation_reports", None)
    if record.get("candidate_scope") == "nominate":
        record.pop("candidate_scope")
    if not record.get("calculation_assets"):
        record.pop("calculation_assets", None)
    if not record.get("calculation_asset_error"):
        record.pop("calculation_asset_error", None)
    return record


def scientific_record_payload(record: StateRecord | ReactionRecord) -> dict:
    """Preserve one canonical source declaration, independently of its use scope."""
    saved = _omit_default_record_fields(_plain(record, declaration=True))
    if isinstance(record, StateRecord):
        saved["record_id"] = selectable_state_record_id(record)
    return saved


def calculation_reports(result: AnalysisResult) -> dict[str, str]:
    """Retain originals for considered quantities, including unresolved requests."""
    records: list[StateRecord | ReactionRecord] = [
        *result.evaluation.calculation_sources.values(),
        *(
            record
            for group in result.evaluation.referenced_state_records.values()
            for record in group
        ),
        *(
            record
            for matched in result.evaluation.state_evidence.values()
            for record in (*matched.records, *matched.related_records)
        ),
        *(
            record
            for matched in result.evaluation.reaction_evidence.values()
            for record in (*matched.records, *matched.related_records, *matched.observable_records)
        ),
    ]
    return {
        digest: original
        for record in records
        for digest, original in record.calculation_reports.items()
    }


def _plain(value: Any, *, declaration: bool = False) -> Any:
    # An invalid source declaration remains inspectable as text. Calculated
    # values still pass the strict finite-number check in validate().
    if declaration and isinstance(value, float) and not math.isfinite(value):
        return repr(value)
    if isinstance(value, Requirement):
        payload: dict[str, Any] = {
            "responsibility": value.responsibility,
            "target": value.target,
            "quantity": value.quantity,
            "reason": value.reason,
        }
        if value.related_state is not None:
            payload["related_state"] = value.related_state
        if value.data_request is not None:
            payload["data_request"] = value.data_request.document()
        return payload
    if is_dataclass(value) and not isinstance(value, type):
        return {
            item.name: _plain(getattr(value, item.name), declaration=declaration)
            for item in fields(value)
            if not (isinstance(value, ThermochemicalCalculation) and item.name == "dependencies")
        }
    if isinstance(value, dict):
        return {str(key): _plain(item, declaration=declaration) for key, item in value.items()}
    if isinstance(value, set | frozenset):
        return [_plain(item, declaration=declaration) for item in sorted(value)]
    if isinstance(value, list | tuple):
        return [_plain(item, declaration=declaration) for item in value]
    if isinstance(value, Path):
        return str(value)
    return value


def validate_assessments(payload: dict) -> None:
    """Validate stored meaning and references without recalculating judgments."""

    states = {item["id"]: item for item in payload["states"]}
    for item in (*payload["states"], *payload["reactions"]):
        for name, assessment in item["assessments"].items():
            if any(not assessment.get(field, "").strip() for field in ("proposition", "scope")):
                raise ValueError(f"assessment meaning is missing: {item['id']}.{name}")
            for state_id, key in assessment.get("dependencies", []):
                if state_id not in states or key not in states[state_id]["assessments"]:
                    raise ValueError(f"assessment dependency is absent: {item['id']}.{name}")
            for requirement in assessment.get("requirements", []):
                validate_requirement(requirement)

    for reaction in payload["reactions"]:
        _validate_coefficient_projection(reaction)
        _validate_participant_projection(reaction, states)


def _validate_coefficient_projection(reaction: dict) -> None:
    if (use := reaction.get("data_use")) is None:
        return
    kinetics = reaction["assessments"].get("kinetics")
    if kinetics is None:
        return
    if kinetics["proposition"] != "rate_coefficient_availability":
        return
    expected = coefficient_availability_verdict(
        use["status"], (item["status"] for item in use["datasets"])
    )
    if kinetics["verdict"] != expected or kinetics["message"] != use["reason"]:
        raise ValueError(f"coefficient projection contradicts saved data_use: {reaction['id']}")
    if kinetics.get("requirements"):
        raise ValueError(f"coefficient projection duplicates numerical work: {reaction['id']}")


def _validate_participant_projection(reaction: dict, states: dict) -> None:
    claim = reaction["assessments"].get("state", {})
    if claim.get("proposition") != "participant_state_support":
        return
    participants = {
        term["species"]
        for term in (*reaction["reactants"], *reaction["products"])
        if term["species"] != "e"
    }
    expected_refs = sorted([[name, "state"] for name in participants])
    if claim.get("dependencies", []) != expected_refs:
        raise ValueError(f"participant projection has different targets: {reaction['id']}")
    expected = participant_support_verdict(
        states[name]["assessments"]["state"]["verdict"] for name in participants
    )
    if claim["verdict"] != expected or claim.get("requirements"):
        raise ValueError(f"participant projection contradicts saved state claims: {reaction['id']}")


def validate_requirement(requirement: dict) -> None:
    if request := requirement.get("data_request"):
        DataRequest(**request)
    if requirement["responsibility"] == "user_inputs":
        name = requirement["quantity"].removeprefix("conditions.")
        if name not in Conditions.__dataclass_fields__:
            raise ValueError(f"requirement is not an accepted input field: {name}")
    if (related := requirement.get("related_state")) and parse_state_id(related) is None:
        raise ValueError("requirement.related_state must identify a state")


def validate_quantity_results(payload: dict) -> None:
    """Check request/result identity and one saved delivery decision, without reevaluation."""
    results = payload.get("quantity_results", {})
    for key, result in results.items():
        request = DataRequest(**result["request"])
        if key != request.key or (result["target"], result["quantity"]) != (
            request.target,
            request.quantity,
        ):
            raise ValueError("quantity result contradicts its complete request")
        selected = set(result.get("selected_record_refs", ()))
        if selected - set(result["record_refs"]):
            raise ValueError("selected quantity source is absent from considered records")
        if result["status"] != "available" and selected:
            raise ValueError("unavailable quantity cannot have a selected numerical source")
        for requirement in result.get("requirements", ()):
            validate_requirement(requirement)
    _validate_quantity_dependencies(results)
    _validate_selected_calculation_sources(results)
    _validate_quantity_projections(payload)
    if delivery := payload.get("delivery"):
        coverage = _validate_delivery_references(payload, delivery)
        _validate_delivery(payload, delivery, coverage)


def _validate_delivery_references(payload: dict, delivery: dict) -> dict[str, dict]:
    known = {row["id"] for row in payload["reactions"]}
    if set(delivery["reaction_ids"]) - known:
        raise ValueError("delivery refers to an absent reaction")
    if set(delivery["required_keys"]) - payload.get("quantity_results", {}).keys():
        raise ValueError("delivery refers to an absent quantity request")
    coverage = {row["target"]: row for row in delivery["coverage"]}
    if len(coverage) != len(delivery["coverage"]) or coverage.keys() - known:
        raise ValueError("delivery coverage has duplicate or absent reactions")
    return coverage


def _projection_content(value: Any) -> Any:
    """Compare typed and serialized requirements with the same optional fields."""
    if isinstance(value, dict):
        return {
            key: DataRequest(**item).document()
            if key == "data_request" and isinstance(item, dict)
            else _projection_content(item)
            for key, item in value.items()
            if key not in {"label", "blocking_causes"}
            and (item is not None or key not in {"data_request", "related_state"})
        }
    if isinstance(value, list):
        return [_projection_content(item) for item in value]
    return value


def _validate_quantity_projection(
    payload: dict,
    target: str,
    quantity: str,
    projection: dict,
    available: str,
    selection: DataSelection,
) -> None:
    from reactgen.quantities import condition_fields

    request = DataRequest(
        target,
        quantity,
        conditions={
            name: value
            for name, value in payload["input"]["conditions"].items()
            if name in condition_fields(quantity)
        },
    )
    result = payload["quantity_results"].get(request.key)
    if result is None:
        return
    expected = projection | {
        "status": "available" if projection["status"] == available else projection["status"]
    }
    if any(
        _projection_content(result.get(name)) != _projection_content(value)
        for name, value in expected.items()
        if name not in {"label", "blocking_causes"}
    ):
        raise ValueError(f"quantity result contradicts its saved projection: {target}.{quantity}")
    policy = selection.for_quantity(source_quantity(quantity), target)
    if result.get("selection_policy", {}) != (policy.document() if policy is not None else {}):
        raise ValueError("quantity projection contradicts the saved source selection")


def _validate_quantity_projections(payload: dict) -> None:
    from reactgen.selection import DataSelection

    selection = DataSelection.from_document(payload["input"].get("data_selection", {}))
    for state in payload["states"]:
        for quantity, projection in state.get("collision_properties", {}).items():
            _validate_quantity_projection(
                payload, state["id"], quantity, projection, "qualified", selection
            )
    for reaction in payload["reactions"]:
        if (use := reaction.get("data_use")) is not None:
            _validate_quantity_projection(
                payload, reaction["id"], "rate_coefficient", use, "coefficient", selection
            )
        for quantity, projection in reaction.get("thermochemical_calculations", {}).items():
            _validate_quantity_projection(
                payload, reaction["id"], quantity, projection, "computed", selection
            )


def delivery_completion(
    required_keys: list[str] | tuple[str, ...],
    outcomes: dict,
    coverage: list[dict],
    selection_pending: list[dict],
    representation: dict,
    excluded: list[dict],
) -> dict[str, bool]:
    """Derive completion from the saved quantity and delivery dispositions."""
    unresolved = representation["status"] == "unresolved"
    reasons = {row.get("reason") for row in excluded}
    return {
        "requirements": all(outcomes[key]["status"] == "available" for key in required_keys),
        "selection": not selection_pending
        and not unresolved
        and "judgments_not_run" not in reasons,
        "delivery": not any(row["disposition"] == "pending" for row in coverage)
        and not unresolved
        and "no_reactions_in_requested_scope" not in reasons,
    }


def _validate_delivery(payload: dict, delivery: dict, coverage: dict[str, dict]) -> None:
    delivered = {target for target, row in coverage.items() if row["disposition"] == "delivered"}
    if set(delivery["reaction_ids"]) != delivered:
        raise ValueError("delivery reaction IDs contradict its coverage")
    allowed = {"delivered", "excluded", "pending", "superseded", "alternative"}
    if any(row.get("disposition") not in allowed for row in coverage.values()):
        raise ValueError("delivery coverage has an unknown disposition")
    excluded = {row["target"]: row for row in delivery["excluded"] if "target" in row}
    if len(excluded) != sum("target" in row for row in delivery["excluded"]):
        raise ValueError("delivery has duplicate excluded reactions")
    if excluded.keys() != coverage.keys() - delivered:
        raise ValueError("delivery exclusions contradict its coverage")
    for target, row in excluded.items():
        expected = {key: value for key, value in coverage[target].items() if key != "disposition"}
        if {key: value for key, value in row.items() if key != "disposition"} != expected:
            raise ValueError("delivery exclusion reason contradicts its coverage")
    expected_completion = delivery_completion(
        delivery["required_keys"],
        payload["quantity_results"],
        delivery["coverage"],
        delivery["selection_pending"],
        delivery["representation"],
        delivery["excluded"],
    )
    if delivery["completion"] != expected_completion:
        raise ValueError("delivery completion contradicts its saved requirements and dispositions")
    _validate_delivery_selection(delivery, coverage)
    _validate_delivered_requirements(payload, delivery, delivered)


def _validate_delivery_selection(delivery: dict, coverage: dict[str, dict]) -> None:
    expected = [
        decision
        for row in coverage.values()
        if row.get("reason") == "selection_unresolved"
        for decision in row.get("decisions", ())
    ]
    pending = [
        row
        for row in delivery["selection_pending"]
        if row.get("reason") != "selection_target_not_generated"
    ]
    if pending != expected:
        raise ValueError("delivery pending selection contradicts its saved coverage")
    alternatives = sorted(
        target
        for target, row in coverage.items()
        if row["disposition"] in {"superseded", "alternative"}
    )
    if delivery["representation"].get("alternative_reaction_ids", []) != alternatives:
        raise ValueError("delivery population alternatives contradict its saved coverage")


def _validate_delivered_requirements(payload: dict, delivery: dict, delivered: set[str]) -> None:
    results = payload["quantity_results"]
    unavailable = {
        results[key]["target"]
        for key in delivery["required_keys"]
        if results[key]["status"] != "available"
    }
    for row in payload["reactions"]:
        if row["id"] not in delivered:
            continue
        targets = {row["id"]} | {
            term["species"] for side in ("reactants", "products") for term in row[side]
        }
        if targets & unavailable:
            raise ValueError("delivered reaction has an unavailable required quantity")
        if any(
            row["assessments"].get(name, {}).get("verdict") == "fail"
            for name in ("conservation", "consistency")
        ):
            raise ValueError("delivered reaction has a refuted equation")


def _validate_quantity_dependencies(results: dict[str, dict]) -> None:
    dependencies: dict[str, set[str]] = {}
    for key, result in results.items():
        inputs = {
            term["calculation"]
            for offer in (result, *result.get("alternatives", ()))
            for term in offer.get("inputs", ())
            if "calculation" in term
        }
        declared = [DataRequest(**item) for item in result.get("dependency_requests", ())]
        dependencies[key] = {item.key for item in declared}
        if (
            len(dependencies[key]) != len(declared)
            or {item.quantity for item in declared} != inputs
        ):
            raise ValueError("quantity calculation dependencies contradict its inputs")
        for dependency in declared:
            saved = results.get(dependency.key)
            if saved is None or saved["request"] != dependency.document():
                raise ValueError("quantity calculation refers to an absent or different request")
    try:
        tuple(TopologicalSorter(dependencies).static_order())
    except CycleError as error:
        raise ValueError("quantity calculations have cyclic dependencies") from error


def _validate_selected_calculation_sources(results: dict[str, dict]) -> None:
    for result in results.values():
        if result["status"] != "available" or "inputs" not in result:
            continue
        selected = {term["record_ref"] for term in result["inputs"] if "record_ref" in term}
        selected.update(
            reference
            for request in result.get("dependency_requests", ())
            for reference in results[DataRequest(**request).key].get("selected_record_refs", ())
        )
        if set(result.get("selected_record_refs", ())) != selected:
            raise ValueError("quantity selected sources contradict its saved calculation inputs")


def summary(states: list[dict], reactions: list[dict]) -> dict:
    result = {
        "state_count": len(states),
        "reaction_count": len(reactions),
        "judgments": {
            subject: {
                layer: dict(
                    sorted(
                        Counter(
                            item["assessments"][layer]["verdict"]
                            for item in items
                            if layer in item["assessments"]
                        ).items()
                    )
                )
                for layer in sorted({name for item in items for name in item["assessments"]})
            }
            for subject, items in (("states", states), ("reactions", reactions))
        },
        "data_use": dict(
            sorted(
                Counter(
                    item["data_use"]["status"] for item in reactions if "data_use" in item
                ).items()
            )
        ),
        "interpretation": (
            "Conclusions apply to individual candidates and datasets within the declared "
            "generation scope. Missing support is unknown. These counts do not establish "
            "a complete mechanism, energy closure, or predictive simulation."
        ),
    }
    if (states or reactions) and all(
        "label" in result
        for item in (*states, *reactions)
        for result in (
            *item["assessments"].values(),
            *([item["data_use"]] if "data_use" in item else []),
        )
    ):
        result["coverage"] = outcomes.coverage(states, reactions)
    return result
