"""Pure scientific projections shared by live selection and canonical persistence.

These functions do not create tables, calculate pathways, read storage, or
validate a public file format. Scientific requests, results and source
declarations are preserved; concrete execution resources stay in the run log.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import asdict, fields, is_dataclass
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from typing import TYPE_CHECKING, Any

from reactgen import outcomes
from reactgen.case import Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest, baseline_quantity_index
from reactgen.energy import charge_pair_source_quantities
from reactgen.evidence import ReactionEvidence
from reactgen.model import (
    Assessment,
    QuantityCalculation,
    Requirement,
    StateCandidate,
    canonical_process,
    canonical_state_label,
    participant_support_verdict,
    quantity_availability_verdict,
    state_excitation,
    state_lifetime_class,
)
from reactgen.propositions import JUDGMENT_QUANTITIES
from reactgen.record_codec import scientific_record_payload
from reactgen.records import (
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    selectable_state_record_id,
)
from reactgen.selection import REACTION_QUANTITIES

if TYPE_CHECKING:
    from reactgen.pipeline import AnalysisResult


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
    referenced = {
        reference
        for quantity in result.quantity_results.values()
        for reference in quantity.record_refs
    }
    states = [
        _state_document(result, state, referenced)
        for state in sorted(result.candidates.states.values(), key=lambda item: item.id)
    ]
    reactions = []
    for reaction in sorted(result.candidates.reactions.values(), key=lambda item: item.id):
        item = _reaction_identity_document(result, reaction)
        item["evidence"] = _reaction_evidence_payload(
            result.evaluation.reaction_evidence[reaction.id]
        )
        reactions.append(item)
    output: dict[str, Any] = {
        "input": result.input,
        "metadata": dict(result.metadata),
        "states": states,
        "reactions": reactions,
        "quantity_results": {
            key: value.document() for key, value in result.quantity_results.items()
        },
    }
    if result.delivery:
        output["delivery"] = _plain(result.delivery)
    context = result.evaluation.reaction_context
    if definitions := context.catalog.state_definitions:
        output["metadata"]["model_state_definitions"] = _plain(definitions)
    source_refs = (
        {
            calculation_record_reference(record)
            for evidence in result.evaluation.reaction_evidence.values()
            for record in (
                *evidence.records,
                *evidence.related_records,
                *evidence.observable_records,
            )
        }
        | {
            calculation_record_reference(record)
            for record in result.evaluation.calculation_sources.values()
        }
        | {
            calculation_record_reference(record)
            for evidence in result.evaluation.state_evidence.values()
            for record in (*evidence.records, *evidence.related_records)
        }
        | {
            calculation_record_reference(record)
            for records in result.evaluation.referenced_state_records.values()
            for record in records
        }
    )
    requested_states = {
        state.id: state
        for quantity in result.quantity_results.values()
        for target in (quantity.request.target, quantity.request.related_state)
        if target is not None and (state := parse_state_id(target)) is not None
    }
    output["metadata"]["molecular_source_bindings"] = {
        ref: _plain(bindings)
        for ref, bindings in context.bindings_for_targets(requested_states).items()
        if ref in source_refs
    }
    output["metadata"]["charge_pair_correspondences"] = _plain(
        context.pairs_for_targets(
            requested_states,
            source_quantities=charge_pair_source_quantities(output["quantity_results"].values()),
        )
    )
    reference_ids = context.full.states.keys() - result.candidates.states.keys()
    if reference_ids:
        output["metadata"]["calculation_reference_state_ids"] = sorted(reference_ids)
    outcomes.add_labels(output)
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
    return {key: assessment_document(claim) for key, claim in assessments.items()}


def assessment_document(claim: Assessment) -> dict:
    """Serialize the scientific assessment before attaching display labels."""
    payload = _plain(claim)
    if payload["energy_constraint"] is None:
        del payload["energy_constraint"]
    if not payload["record_inputs"]:
        del payload["record_inputs"]
    if not payload["method_comparisons"]:
        del payload["method_comparisons"]
    if not payload["method_verdicts"]:
        del payload["method_verdicts"]
        del payload["selected_method"]
    return payload


def _state_document(result: AnalysisResult, state: StateCandidate, record_refs: set[str]) -> dict:
    item = _state_identity_document(result, state)
    item["state_axes"] = {
        "excitation": state_excitation(state.state.kind, state.state.label),
        "lifetime_class": state_lifetime_class(
            state.state.kind, state.classes, state.state.lifetime_class
        ),
        "canonical_label": canonical_state_label(state.state.kind, state.state.label),
        "structure_scope": state.structure or "composition_only",
    }
    evidence = result.evaluation.state_evidence[state.id]
    item["evidence"] = _plain(evidence, declaration=True)
    item["evidence"].pop("selection", None)
    item["evidence"].pop("target", None)
    item["evidence"].pop("source_bindings", None)
    item["evidence"].pop("charge_pairs", None)
    record_refs = set(record_refs)
    if group := result.evaluation.complete_level_groups.get(state.id):
        item["members"] = list(group.members)
        item["complete_membership_record"] = group.source["record_ref"]
        record_refs.add(group.source["record_ref"])
    for name in ("records", "related_records"):
        for saved, record in zip(item["evidence"][name], getattr(evidence, name), strict=True):
            if record_refs and (ref := calculation_record_reference(record)) in record_refs:
                saved["record_ref"] = ref
            if record.molecular_identity is None:
                saved.pop("molecular_identity", None)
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
        distinct[identity] = record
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
    return payload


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
    if isinstance(value, StateRecord | ReactionRecord):
        return scientific_record_payload(value)
    if isinstance(value, Requirement):
        return _requirement_payload(value)
    if is_dataclass(value) and not isinstance(value, type):
        return {
            item.name: _plain(getattr(value, item.name), declaration=declaration)
            for item in fields(value)
            if not (isinstance(value, QuantityCalculation) and item.name == "dependencies")
        }
    if isinstance(value, Mapping):
        return {str(key): _plain(item, declaration=declaration) for key, item in value.items()}
    if isinstance(value, set | frozenset):
        return [_plain(item, declaration=declaration) for item in sorted(value)]
    if isinstance(value, Sequence) and not isinstance(value, str | bytes | bytearray):
        return [_plain(item, declaration=declaration) for item in value]
    if isinstance(value, Path):
        return str(value)
    return value


def _requirement_payload(value: Requirement) -> dict:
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


def validate_assessments(payload: dict) -> None:
    """Validate stored meaning and references without recalculating judgments."""

    states = {item["id"]: item for item in payload["states"]}
    for item in (*payload["states"], *payload["reactions"]):
        for name, assessment in item["assessments"].items():
            if (
                name not in {"energy_relation", "penning_collision"}
                and {"method_verdicts", "method_comparisons", "selected_method"} & assessment.keys()
            ):
                raise ValueError(f"assessment has no method comparison: {item['id']}.{name}")
            if "energy_constraint" in assessment and name != "energy":
                raise ValueError(
                    f"energy constraint outside intrinsic energy judgment: {item['id']}.{name}"
                )
            if any(not assessment.get(field, "").strip() for field in ("proposition", "scope")):
                raise ValueError(f"assessment meaning is missing: {item['id']}.{name}")
            for state_id, key in assessment.get("dependencies", []):
                if state_id not in states or key not in states[state_id]["assessments"]:
                    raise ValueError(f"assessment dependency is absent: {item['id']}.{name}")
            for requirement in assessment.get("requirements", []):
                validate_requirement(requirement)

    quantities = baseline_quantity_index(
        payload["quantity_results"], payload["input"]["conditions"]
    )
    for reaction in payload["reactions"]:
        _validate_quantity_projections(reaction, quantities.get(reaction["id"], {}))
        _validate_participant_projection(reaction, states)


def _validate_quantity_projections(reaction: dict, quantities: dict) -> None:
    for group, quantity in JUDGMENT_QUANTITIES.items():
        claim = reaction["assessments"].get(group)
        if claim is None:
            continue
        result = quantities.get(quantity)
        if result is None:
            raise ValueError(f"{group} proposition lacks its saved quantity: {reaction['id']}")
        expected = quantity_availability_verdict(
            result["status"], (item["status"] for item in result.get("datasets", ()))
        )
        if claim["verdict"] != expected or claim["message"] != result.get("reason", ""):
            raise ValueError(f"{group} proposition contradicts saved quantity: {reaction['id']}")
        if claim.get("requirements"):
            raise ValueError(f"{group} projection duplicates numerical work: {reaction['id']}")


def _validate_participant_projection(reaction: dict, states: dict) -> None:
    participants = {
        term["species"]
        for term in (*reaction["reactants"], *reaction["products"])
        if term["species"] != "e"
    }
    for proposition, source_proposition in (
        ("participant_state_support", "state_existence_support"),
        ("participant_state_identity", "state_identity_resolution"),
        ("participant_ground_anion_electron_binding", "ground_anion_electron_binding"),
    ):
        found = outcomes.assessment_by_proposition(reaction["assessments"], proposition)
        if found is None:
            continue
        _, claim = found
        applicable = {
            name
            for name in participants
            if proposition != "participant_ground_anion_electron_binding"
            or outcomes.assessment_by_proposition(states[name]["assessments"], source_proposition)
            is not None
        }
        sources = {
            name: outcomes.assessment_by_proposition(
                states[name]["assessments"], source_proposition
            )
            for name in applicable
        }
        if any(source is None for source in sources.values()):
            raise ValueError(f"participant projection source claim is absent: {reaction['id']}")
        expected_refs = sorted(
            [name, source[0]] for name, source in sources.items() if source is not None
        )
        if claim.get("dependencies", []) != expected_refs:
            raise ValueError(f"participant projection has different targets: {reaction['id']}")
        expected = (
            participant_support_verdict(
                source[1]["verdict"] for source in sources.values() if source is not None
            )
            if applicable
            else "not_applicable"
        )
        if claim["verdict"] != expected or claim.get("requirements"):
            raise ValueError(
                f"participant projection contradicts saved state claims: {reaction['id']}"
            )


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
    results = payload["quantity_results"]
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
    if delivery := payload.get("delivery"):
        coverage = _validate_delivery_references(payload, delivery)
        _validate_delivery(payload, delivery, coverage)


def _validate_delivery_references(payload: dict, delivery: dict) -> dict[str, dict]:
    known = {row["id"] for row in payload["reactions"]}
    if set(delivery["reaction_ids"]) - known:
        raise ValueError("delivery refers to an absent reaction")
    if set(delivery["required_keys"]) - payload["quantity_results"].keys():
        raise ValueError("delivery refers to an absent quantity request")
    if set(delivery["independent_keys"]) - set(delivery["required_keys"]):
        raise ValueError("independent delivery requests must belong to the required quantities")
    coverage = {row["target"]: row for row in delivery["coverage"]}
    if len(coverage) != len(delivery["coverage"]) or coverage.keys() - known:
        raise ValueError("delivery coverage has duplicate or absent reactions")
    participants = set(coverage) | {
        term["species"]
        for row in payload["reactions"]
        if row["id"] in coverage
        for side in ("reactants", "products")
        for term in row[side]
    }
    supplies = set(payload["metadata"]["supply_state_ids"])
    for key in set(delivery["required_keys"]) - set(delivery["independent_keys"]):
        target = payload["quantity_results"][key]["target"]
        if target in supplies or target not in participants:
            raise ValueError("an independent quantity was attributed to a reaction branch")
    return coverage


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
        "requirements": "unresolved_quantity_target" not in reasons
        and all(outcomes[key]["status"] == "available" for key in required_keys),
        "selection": not selection_pending and not unresolved,
        "delivery": not any(row["disposition"] == "pending" for row in coverage)
        and not unresolved
        and reasons.isdisjoint(
            {
                "no_reactions_in_requested_scope",
                "no_reactions_matching_quantity_scope",
                "unresolved_quantity_target",
            }
        ),
    }


def validate_unmatched_quantity_scopes(issues: list[dict], eligible: list[dict]) -> None:
    """Check an empty quantity scope against the eligible branches available to this reader."""
    if not issues:
        return
    from reactgen.reaction_selection import matches_reaction_scope

    selectors = {(row["quantity"], row.get("family"), row.get("process")) for row in issues}
    if len(selectors) != len(issues):
        raise ValueError("duplicate unmatched quantity scope")
    for quantity, family, process in selectors:
        if quantity not in REACTION_QUANTITIES:
            raise ValueError("unknown reaction quantity in unmatched quantity scope")
        if process is not None and (not process.strip() or canonical_process(process) != process):
            raise ValueError("unmatched quantity scope must use the canonical process name")
        if any(matches_reaction_scope(row, family, process) for row in eligible):
            raise ValueError("unmatched quantity scope overlaps eligible reactions")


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
    _validate_delivery_scopes(payload, delivery, coverage)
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


def _validate_delivery_scopes(payload: dict, delivery: dict, coverage: dict[str, dict]) -> None:
    scope_issues = [
        issue
        for issue in delivery["excluded"]
        if issue["reason"] == "no_reactions_matching_quantity_scope"
    ]
    if scope_issues:
        eligible = {
            rid for rid, row in coverage.items() if row["disposition"] in {"delivered", "pending"}
        }
        validate_unmatched_quantity_scopes(
            scope_issues, [row for row in payload["reactions"] if row["id"] in eligible]
        )
    target_issues = [
        row for row in delivery["excluded"] if row["reason"] == "unresolved_quantity_target"
    ]
    if target_issues:
        from reactgen.reaction_selection import EquationSelector, index_equations

        aliases = payload["metadata"].get("verified_state_aliases", {}) | {
            name: binding["state"]
            for name, binding in payload["metadata"].get("input_structure_bindings", {}).items()
        }
        equations = index_equations(payload["reactions"], aliases)
        for issue in target_issues:
            selector = EquationSelector.from_scope(issue["request"]["target"], issue, issue["name"])
            matches = selector.matching_ids(equations, aliases)
            if len(matches) == 1 or matches != issue["matching_reaction_ids"]:
                raise ValueError("unresolved target contradicts its matching reaction candidates")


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
            term["request_key"]
            for offer in (result, *result.get("alternatives", ()))
            for term in offer.get("inputs", ())
            if "request_key" in term
        }
        declared = [DataRequest(**item) for item in result.get("dependency_requests", ())]
        dependencies[key] = {item.key for item in declared}
        if len(dependencies[key]) != len(declared) or dependencies[key] != inputs:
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
        selected = {
            term[field]
            for term in result["inputs"]
            for field in ("record_ref", "dataset_id")
            if field in term
        }
        selected_requests = {
            term["request_key"] for term in result["inputs"] if "request_key" in term
        }
        selected.update(
            reference
            for request in result.get("dependency_requests", ())
            if DataRequest(**request).key in selected_requests
            for reference in results[DataRequest(**request).key].get("selected_record_refs", ())
        )
        if set(result.get("selected_record_refs", ())) != selected:
            raise ValueError("quantity selected sources contradict its saved calculation inputs")


def summary(payload: dict) -> dict:
    """Count named propositions and complete quantity requests in the saved scope."""
    states, reactions = payload["states"], payload["reactions"]
    quantities = payload["quantity_results"]
    counts: dict[str, Counter] = {}
    for quantity in quantities.values():
        counts.setdefault(quantity["quantity"], Counter())[quantity["status"]] += 1
    return {
        "state_count": len(states),
        "reaction_count": len(reactions),
        "judgments": {
            subject: outcomes.judgment_counts(items)
            for subject, items in (("states", states), ("reactions", reactions))
        },
        "quantities": {
            name: dict(sorted(values.items())) for name, values in sorted(counts.items())
        },
        "coverage": outcomes.coverage(states, reactions, quantities),
        "interpretation": (
            "Conclusions apply to the saved candidates and complete quantity requests. "
            "Different points, references and dependencies are distinct requests. "
            "Missing support is unknown. These counts do not establish a complete "
            "mechanism, energy closure, or predictive simulation."
        ),
    }
