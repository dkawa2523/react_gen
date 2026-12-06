"""Validate current saved identities, scientific references and numerical meaning.

This boundary checks archived records and existing calculations. It neither
renders views nor runs acquisition, analysis or a scientific engine.
"""

from __future__ import annotations

import hashlib
from dataclasses import asdict, replace
from functools import lru_cache
from pathlib import Path
from typing import Any, cast

from jsonschema import Draft202012Validator

from reactgen import outcomes, yamlio
from reactgen.assessment import Evaluation
from reactgen.balance import declares_nuclides, mass_inventory
from reactgen.calculation_originals import archived_document, calculation_target_states
from reactgen.case import Case, Conditions
from reactgen.chemistry import parse_state_id, reaction_family
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataRequest,
    bind_request_conditions,
    bound_request,
    condition_fields,
    source_quantity,
)
from reactgen.evidence import (
    EvidenceCatalog,
    ReactionEvidence,
    StateEvidence,
    _state_matches,
    bound_reaction_dataset_records,
    molecular_equation,
    reaction_declaration_projects_to,
    state_aliases_from_bindings,
)
from reactgen.model import (
    VERIFIED_STRUCTURE_BASIS,
    CandidateSet,
    EquationKey,
    ReactionCandidate,
    ReactionDeclaration,
    Requirement,
    StateCandidate,
    Term,
    event_description_processes,
    reaction_id,
    validate_stoichiometric_terms,
)
from reactgen.numeric import (
    INTERNAL_ENERGY_TRANSFER,
    DatasetAssessment,
    _choose_data,
    _selection_candidates,
    dataset_applicability,
    dataset_declaration_assessment,
    dataset_disagreements,
    energy_transfer_direct_rank,
    energy_transfer_nominal_disagreement,
    energy_transfer_source_choice,
    energy_transfer_value_in_range,
    inline_scalar_value,
    known_applicability_value,
    parent_qualification,
)
from reactgen.pathway import (
    analyze_pathways,
    reaction_reachability,
    validate_saved_pathway_graph,
)
from reactgen.process import (
    canonical_event_reaction,
    heavy_level_classification,
    reaction_declaration_matches,
    retained_event_equivalence,
    unresolved_event_groups,
)
from reactgen.propositions import (
    STANDARD_THERMAL_QUANTITIES,
    reaction_proposition,
    saved_reaction_judgments,
    standard_thermal_quantities,
)
from reactgen.qualification import calculation_source_axes, calculation_source_inputs
from reactgen.quantities import (
    reaction_record_request,
    resolve,
    state_data_request,
)
from reactgen.reaction_quantities import (
    ReactionContext,
    _complete_level_groups,
    ground_role_context,
    internal_transfer_value,
    resolved_internal_transfer_event,
)
from reactgen.reaction_selection import (
    BASIC_REACTION_VERDICTS,
    saved_scope_processes,
    selected_reactions,
    unresolved_model_premises,
)
from reactgen.record_codec import saved_scientific_record
from reactgen.record_index import (
    ScientificRecordIndex,
    reaction_dataset_records,
    saved_source_records,
    scientific_record_index,
    source_record,
)
from reactgen.records import (
    REVIEWED_TIERS,
    ReactionRecord,
    StateRecord,
    _is_sha256,
    calculation_record_reference,
    normalized_dataset,
    normalized_dataset_target,
    normalized_reaction_energy_properties,
    normalized_source,
    property_use_policy_allows,
    review_scope_covers,
    scientific_datasets_equivalent,
    scientific_method,
    scientific_record_key,
    validate_numerical_targets,
)
from reactgen.registry import molecular_identity_state, read_molecular_identity
from reactgen.result_data import (
    assessment_document,
    finite_values,
    summary,
    validate_assessments,
    validate_quantity_results,
    validate_requirement,
)
from reactgen.selection import (
    CALCULATED_QUANTITIES,
    REACTION_RECORD_QUANTITIES,
    STATE_QUANTITIES,
    DataSelection,
    validate_request,
)
from reactgen.state_support import assess_state_consistency
from reactgen.structure import (
    StructureReference,
    bind_equation_key,
    physical_equation_key,
    physical_state_key,
    same_fully_assigned_level,
    saved_structure_alias_matches,
    saved_supply_structure_matches,
    state_reference_id,
)
from reactgen.transformations import bind_transformation_states, transformation_witnesses
from reactgen.units import numerical_unit


def validate_result(payload: Any) -> None:
    _validate_shape(payload)
    _validate_saved_meaning(payload)


def _validate_shape(payload: Any) -> None:
    error = next(_result_validator().iter_errors(payload), None)
    if error is not None:
        location = ".".join(map(str, error.absolute_path)) or "result"
        raise ValueError(f"{location}: {error.message}")


@lru_cache(maxsize=1)
def _result_validator() -> Draft202012Validator:
    schema = yamlio.load(Path(__file__).with_name("result.schema.yaml").read_text(encoding="utf-8"))
    return Draft202012Validator(schema)


def _validate_saved_meaning(payload: dict) -> None:
    finite_values(payload)
    _validate_identities(payload)
    case = _validate_input_links(payload)
    _validate_screening_results(payload, case)
    _validate_discovery(payload, case)
    validate_assessments(payload)
    validate_quantity_results(payload)
    _validate_calculations(payload)
    _validate_calculation_references(payload, case.data_selection)
    _validate_quantity_sources(payload)
    _validate_pathways(payload)
    _validate_delivery_graph(payload)
    outcomes.validate_labels(payload)
    if payload["summary"] != summary(payload):
        raise ValueError("summary contradicts canonical candidates")
    if payload["metadata"]["generation"]["complete"] != all(
        payload["metadata"]["generation"]["completion"].values()
    ):
        raise ValueError("generation completion contradicts its scopes")


def _validate_screening_results(payload: dict, case: Case) -> None:
    """Check mandatory and requested propositions against the normalized input scope."""
    layers = set(case.screening.layers)
    expected_states = {"consistency"} | (layers & {"state", "thermochemistry"})
    if "state" in layers:
        expected_states.add("identity")
    for state in payload["states"]:
        claims = set(state["assessments"])
        if "state" in layers:
            claims.discard("electron_binding")
        if claims != expected_states:
            raise ValueError(f"state assessments contradict input.screening: {state['id']}")
    _validate_reaction_assessment_scope(payload, case)


def _validate_reaction_assessment_scope(payload: dict, case: Case) -> None:
    enabled = saved_reaction_judgments(payload)
    for reaction in payload["reactions"]:
        scoped = enabled - STANDARD_THERMAL_QUANTITIES.keys()
        if "thermochemistry" in enabled:
            scoped.update(
                standard_thermal_quantities(case.conditions, case.data_selection, reaction["id"])
            )
        mandatory = scoped - {"collision_comparison", "penning_collision"}
        claims = set(reaction["assessments"])
        penning = "collision" in enabled and reaction["process"] == "penning_ionization"
        if not mandatory <= claims <= scoped or ("penning_collision" in claims) != penning:
            raise ValueError(f"reaction assessments contradict input.screening: {reaction['id']}")
        for group, claim in reaction["assessments"].items():
            if claim["proposition"] != reaction_proposition(group, reaction["process"]):
                raise ValueError(f"reaction proposition contradicts its judgment: {group}")
        processes = saved_scope_processes(reaction)
        if not any(case.screening.includes(reaction["family"], process) for process in processes):
            raise ValueError(f"saved reaction is outside input.screening: {reaction['id']}")


def _validate_numerical_requirements(record: dict, label: str) -> None:
    if not record.get("scope", "").strip() or "requirements" not in record:
        raise ValueError(f"numerical responsibility is missing: {label}")
    for requirement in record["requirements"]:
        validate_requirement(requirement)


def _validate_calculations(payload: dict) -> None:
    """Check the one canonical scalar result and its retained point conditions."""
    for result in payload["quantity_results"].values():
        validate_request(DataRequest(**result["request"]))
        if "operation" not in result:
            continue
        if (
            result["operation"] == "collision_condition_not_applicable"
            and result["status"] != "not_applicable"
        ):
            raise ValueError("collision quantity applicability contradicts its operation")
        for requirement in result["requirements"]:
            validate_requirement(requirement)
        if result["status"] == "available":
            if (
                not isinstance(result.get("value"), int | float)
                or isinstance(result["value"], bool)
                or result["requirements"]
            ):
                raise ValueError("available calculation contradicts value or prerequisites")
        elif result.get("value") is not None:
            raise ValueError("unavailable calculation cannot supply a scalar value")


def _validate_discovery(payload: dict, case: Case) -> None:
    """Check admission layers using only explored branches and explicit supplies."""
    discovered = [row for row in payload["reactions"] if row["depth"] > 0]
    if any(row["depth"] == 0 and row["origin"] == "mechanical" for row in payload["reactions"]):
        raise ValueError("mechanical reaction must have a positive discovery depth")
    reached = reaction_reachability(
        payload["states"], discovered, seeds=payload["metadata"]["supply_state_ids"]
    )
    if reached.reaction_layers != {row["id"]: row["depth"] for row in discovered}:
        raise ValueError("reaction discovery depths disagree with the explored graph and supplies")
    if any(reached.state_layers.get(row["id"], 0) != row["depth"] for row in payload["states"]):
        raise ValueError("state discovery depths disagree with the explored graph and supplies")
    limits = case.limits
    if (
        len(discovered) > limits.max_reactions
        or len(reached.state_layers) > limits.max_species
        or max(reached.reaction_layers.values(), default=0) > limits.max_depth
        or payload["metadata"]["generation"].get("trials", 0) > limits.max_candidate_trials
    ):
        raise ValueError("saved discovery exceeds the input exploration limits")


def _validate_pathways(payload: dict) -> None:
    """Check the derived graph against its saved inputs and judgments."""

    saved = payload["pathways"]
    if saved["seeds"] != payload["metadata"]["supply_state_ids"]:
        raise ValueError("pathway supply contradicts the saved analysis input")
    validate_saved_pathway_graph(payload["states"], payload["reactions"], saved)


def _validate_delivery_graph(payload: dict) -> None:
    delivery = payload.get("delivery")
    if delivery is None:
        return
    identifiers = set(delivery["reaction_ids"])
    selection = delivery["selection"]
    if selection.get("level_resolution") != delivery["representation"]["requested"]:
        raise ValueError("saved delivery selection contradicts its population representation")
    scope = {key: selection[key] for key in ("family", "process") if key in selection}
    structural = {row["id"] for row in selected_reactions(payload, **scope)}
    if structural != {row["target"] for row in delivery["coverage"]}:
        raise ValueError("saved delivery selection contradicts its reaction scope")
    if structural and not BASIC_REACTION_VERDICTS.items() <= selection.get("verdicts", {}).items():
        raise ValueError("saved reaction delivery omits its basic physical selection")
    matching = selected_reactions(
        payload, candidate_ids=structural, verdicts=selection.get("verdicts")
    )
    if not identifiers.issubset(row["id"] for row in matching):
        raise ValueError("delivered reaction contradicts the saved verdict selection")
    states = {row["id"]: row for row in payload["states"]}
    if any(unresolved_model_premises(row, states) for row in matching if row["id"] in identifiers):
        raise ValueError("delivered reaction has unresolved physical model premises")
    graph = analyze_pathways(
        payload["states"],
        [row for row in payload["reactions"] if row["id"] in identifiers],
    )
    if set(graph["candidate"]["reaction_layers"]) != identifiers:
        raise ValueError("delivery contains reactions unreachable within its saved reaction set")


def _validate_calculation_references(payload: dict, selection: DataSelection) -> None:
    for record_id, record in payload["scientific_records"].items():
        if "calculation_target" in record:
            _validate_calculation_state_record(
                record_id, record, payload["metadata"]["molecular_source_bindings"]
            )
        elif not isinstance(record.get("id"), str):
            raise ValueError(f"invalid calculation reaction record: {record_id}")
    records = scientific_record_index(payload)
    reports = _saved_calculation_reports(payload)
    for subject in (*payload["states"], *payload["reactions"]):
        for assessment in subject["assessments"].values():
            for term in assessment.get("record_inputs", ()):
                _validate_assessment_record_input(
                    records,
                    term,
                    selection,
                    reports,
                    payload["metadata"]["molecular_source_bindings"],
                    request=DataRequest(
                        term["target"], term["quantity"], related_state=subject["id"]
                    )
                    if assessment["proposition"] == "ground_anion_electron_binding"
                    and term["quantity"] == "electron_affinity_eV"
                    else None,
                )


def _saved_calculation_reports(payload: dict) -> dict[str, str]:
    reports = {}
    for digest, original in payload.get("calculation_reports", {}).items():
        if hashlib.sha256(original.encode("utf-8")).hexdigest() != digest:
            raise ValueError("saved calculation report checksum mismatch")
        archived_document(original)
        reports[digest] = original
    return reports


def _quantity_source_index(payload: dict) -> tuple[dict[str, dict], set[str]]:
    records = saved_source_records(payload)
    datasets: set[str] = set()
    for row in (*payload["states"], *payload["reactions"]):
        evidence = row.get("evidence", {})
        datasets.update(item["id"] for item in evidence.get("overlay_datasets", ()))
    for record in records:
        datasets.update(item["id"] for item in record.get("datasets", ()))
    return {calculation_record_reference(record): record for record in records}, datasets


def _validate_quantity_sources(payload: dict) -> None:
    """Keep unresolved provenance and selected scalar uses valid after originals move."""
    originals, datasets = _quantity_source_index(payload)
    reports = _saved_calculation_reports(payload)
    source_bindings = _saved_molecular_source_bindings(payload, originals, reports)
    related_aliases = dict(payload["metadata"].get("verified_state_aliases", {}))
    related_aliases.update(
        state_aliases_from_bindings(
            (
                record
                for raw in originals.values()
                if raw.get("molecular_identity")
                and isinstance(record := saved_scientific_record(raw), StateRecord)
            ),
            source_bindings,
            _saved_model_state_definitions(payload),
        )
    )
    _validate_used_state_source_targets(payload, originals, source_bindings)
    charge_pairs = _saved_charge_pair_correspondences(payload, originals)
    known = originals.keys() | datasets
    normalized: dict[str, StateRecord | ReactionRecord] = {}
    state_sources: dict[tuple, dict[str, dict]] = {}
    for ref, raw in originals.items():
        if "candidate" in raw and (state := parse_state_id(raw["candidate"]["id"])) is not None:
            state_sources.setdefault(physical_state_key(state, {})[:-1], {})[ref] = raw
    states = {
        state.id: state
        for row in payload["states"]
        if (state := parse_state_id(row["id"])) is not None
    }

    calculation_records = scientific_record_index(payload)
    reactions = {row["id"]: row for row in payload["reactions"]}
    selection = DataSelection.from_document(payload["input"].get("data_selection", {}))
    conditions = Conditions.from_document(payload["input"]["conditions"])
    for result in payload["quantity_results"].values():
        if set(result["record_refs"]) - known:
            raise ValueError("quantity result refers to an absent scientific record")
        _validate_quantity_policy(result, selection)
        if (
            result["quantity"] in STATE_QUANTITIES - {"structure_identity"}
            and "judge_by" not in result["selection_policy"]
            and result["status"] in {"available", "conflict"}
        ):
            _validate_state_quantity_result(
                result,
                state_sources,
                reports,
                normalized,
                conditions,
                states,
                related_aliases,
                source_bindings,
                charge_pairs,
            )
        reaction = reactions.get(result["target"])
        if result["quantity"] in REACTION_RECORD_QUANTITIES and result["status"] in {
            "available",
            "conflict",
        }:
            _validate_reaction_record_result(
                result, reaction, originals, reports, normalized, source_bindings
            )
        _validate_quantity_datasets(
            result,
            reaction,
            selection,
            bind_request_conditions(DataRequest(**result["request"]), conditions),
            reports,
            source_bindings,
        )
        if "operation" in result and result["quantity"] not in CALCULATED_QUANTITIES:
            if reaction is None:
                raise ValueError("quantity calculation has no saved reaction target")
            effective = bind_request_conditions(DataRequest(**result["request"]), conditions)
            _validate_reaction_calculation_inputs(
                result,
                reaction,
                calculation_records,
                effective.document(),
                selection,
                reports,
                source_bindings,
            )
        _validate_energy_transfer_calculation(
            result, reaction, payload, originals, reports, selection
        )
    _validate_calculated_quantity_results(
        payload, originals, reports, normalized, selection, source_bindings
    )


def _validate_used_state_source_targets(
    payload: dict, originals: dict[str, dict], source_bindings: dict[str, dict[str, dict]]
) -> None:
    """Keep a used scientific state ID tied to one established physical target.

    Use validated, record-local correspondences rather than resolving graphs
    during archive IO. Unused declarations do not impose a native dependency.
    """
    used = {
        ref
        for result in payload["quantity_results"].values()
        for ref in result["selected_record_refs"]
    } | {
        term["record_ref"]
        for row in (*payload["states"], *payload["reactions"])
        for assessment in row["assessments"].values()
        for term in assessment.get("record_inputs", ())
    }
    used.update(
        ref
        for binding in payload["metadata"].get("input_structure_bindings", {}).values()
        for ref in binding.get("record_refs", ())
    )
    used.update(
        row["complete_membership_record"]
        for row in payload["states"]
        if "complete_membership_record" in row
    )
    groups: dict[tuple, dict[str, dict]] = {}
    for ref, raw in originals.items():
        if "candidate" in raw:
            groups.setdefault(scientific_record_key(raw), {})[ref] = raw
    equivalences = dict(payload["metadata"].get("verified_state_aliases", {}))
    for decisions in source_bindings.values():
        for source, decision in decisions.items():
            if decision["status"] == "bound":
                _join_saved_state_targets(equivalences, source, decision["target"])
    for records in groups.values():
        if not used.intersection(records):
            continue
        targets = {
            _saved_state_target_root(equivalences, _declared_state_source_target(raw))
            for raw in records.values()
        }
        if len(targets) != 1:
            raise ValueError("scientific state record ID is assigned to different physical targets")


def _declared_state_source_target(raw: dict) -> str:
    nominal = cast(StateCandidate, parse_state_id(raw["candidate"]["id"]))
    identity = read_molecular_identity(raw.get("molecular_identity"))
    explicit = (
        molecular_identity_state(nominal, identity, verify_graph=False)
        if identity is not None
        else None
    )
    return explicit.id if explicit is not None else nominal.id


def _saved_state_target_root(equivalences: dict[str, str], target: str) -> str:
    while target in equivalences and equivalences[target] != target:
        target = equivalences[target]
    return target


def _join_saved_state_targets(equivalences: dict[str, str], source: str, target: str) -> None:
    source = _saved_state_target_root(equivalences, source)
    target = _saved_state_target_root(equivalences, target)
    if source != target:
        equivalences[source] = target


def _validate_calculated_quantity_results(
    payload: dict,
    originals: dict[str, dict],
    reports: dict[str, str],
    normalized: dict[str, StateRecord | ReactionRecord],
    selection: DataSelection,
    source_bindings: dict[str, dict[str, dict]],
) -> None:
    """Replay lightweight quantity owners against the full archived source universe.

    References alone do not establish arithmetic or source choice. The ordinary
    complete-request evaluator checks both, using only preserved declarations
    and calculation reports here; no acquisition or original-file IO occurs.
    """
    requested = [
        result
        for result in payload["quantity_results"].values()
        if result["quantity"] in CALCULATED_QUANTITIES or "judge_by" in result["selection_policy"]
    ]
    energy_rows = [row for row in payload["reactions"] if "energy" in row["assessments"]]
    routed = any(
        policy.judge_by
        for policy in (
            *selection.quantities.values(),
            *(policy for values in selection.targets.values() for policy in values.values()),
            *(policy for _, policy in selection.requests),
        )
    )
    relations = [
        (row, name)
        for row in payload["reactions"]
        for name in ("energy_relation", "penning_collision")
        if name in row["assessments"]
        and (
            routed
            or {"method_verdicts", "method_comparisons", "selected_method"}
            & row["assessments"][name].keys()
        )
    ]
    if not (requested or energy_rows or relations):
        return
    conditions = Conditions.from_document(payload["input"]["conditions"])
    evaluation, context = _saved_calculation_evaluation(
        payload, originals, reports, normalized, selection, conditions, source_bindings
    )
    for result in requested:
        expected = resolve(
            DataRequest(**result["request"]),
            evaluation=evaluation,
            conditions=conditions,
        ).document()
        for name in (
            "status",
            "value",
            "unit",
            "operation",
            "conditions",
            "inputs",
            "alternatives",
            "dependency_requests",
            "selected_record_refs",
            "selected_method",
            "method_results",
            "thermal_basis",
        ):
            if result.get(name) != expected.get(name):
                raise ValueError(
                    f"calculated quantity {name} contradicts its archived scientific inputs"
                )
        if _calculated_quantity_work(result) != _calculated_quantity_work(expected):
            raise ValueError("calculated quantity work contradicts its archived scientific inputs")
    for row, name in relations:
        _validate_relation_method_verdict(row, name, evaluation, context, conditions)
    # The complete-request replay above already evaluates and caches these endpoints,
    # including eligible alternatives, group membership and exit-model prerequisites.
    for row in energy_rows:
        target = row["id"]
        request = DataRequest(
            target, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        )
        if request.key not in payload["quantity_results"]:
            raise ValueError(
                f"intrinsic energy constraint lacks its saved endpoint request: {target}"
            )
        intrinsic = context.endpoints(context.candidates.reactions[target]).intrinsic
        claim = {
            key: value
            for key, value in row["assessments"]["energy"].items()
            if key not in {"label", "blocking_causes"}
        }
        if claim != assessment_document(intrinsic):
            raise ValueError(
                f"intrinsic energy constraint or assessment disagrees with its sources: {target}"
            )


def _validate_relation_method_verdict(
    row: dict, name: str, evaluation: Evaluation, context: ReactionContext, conditions: Conditions
) -> None:
    reaction = context.candidates.reactions[row["id"]]
    collision = name == "penning_collision"
    expected_claim = evaluation.energy_relation(
        reaction,
        collision=context.incident_condition(reaction, conditions) if collision else None,
    )
    saved = row["assessments"][name]
    expected_receipt = assessment_document(expected_claim)
    method_fields = {"method_verdicts", "method_comparisons", "selected_method"}
    if not method_fields & (saved.keys() | expected_receipt.keys()):
        return
    for field in (*method_fields, "verdict"):
        if (field in saved) != (field in expected_receipt) or saved.get(
            field
        ) != expected_receipt.get(field):
            raise ValueError(f"{name} method verdict contradicts its archived sources: {row['id']}")


def _saved_calculation_evaluation(
    payload: dict,
    originals: dict[str, dict],
    reports: dict[str, str],
    normalized: dict[str, StateRecord | ReactionRecord],
    selection: DataSelection,
    conditions: Conditions,
    source_bindings: dict[str, dict[str, dict]],
) -> tuple[Evaluation, ReactionContext]:
    """Reconstruct saved physical bindings and source closure without rediscovery.

    Archived graph aliases were checked at the saved identity boundary. Their
    use here does not require the graph engine that established them originally.
    Source qualification is rebuilt from the declarations and retained reports.
    """
    for ref, record in originals.items():
        if ref not in normalized:
            normalized[ref] = _saved_quantity_record(record, reports)
    records = tuple(
        replace(
            record,
            calculation_reports={
                asset.sha256: payload["calculation_reports"][asset.sha256]
                for asset in record.calculation_assets
                if asset.sha256 in payload.get("calculation_reports", {})
            },
        )
        for record in normalized.values()
    )
    catalog = EvidenceCatalog(
        state_records=tuple(record for record in records if isinstance(record, StateRecord)),
        reaction_records=tuple(record for record in records if isinstance(record, ReactionRecord)),
        state_definitions=_saved_model_state_definitions(payload),
    )
    states = {}
    for row in payload["states"]:
        state = cast(StateCandidate, parse_state_id(row["id"]))
        states[state.id] = replace(
            state, classes=frozenset(row["classes"]), members=tuple(row.get("members", ()))
        )
    candidates = CandidateSet(
        states, {row["id"]: _saved_candidate(row) for row in payload["reactions"]}
    )
    groups = _complete_level_groups(states, catalog)
    references = {
        name: cast(StateCandidate, parse_state_id(name))
        for name in payload["metadata"].get("calculation_reference_state_ids", ())
    }
    energy_states = states | references
    state_sources: dict[tuple, dict[str, dict]] = {}
    for ref, raw in originals.items():
        if "candidate" in raw:
            state = cast(StateCandidate, parse_state_id(raw["candidate"]["id"]))
            state_sources.setdefault(physical_state_key(state, {})[:-1], {})[ref] = raw
    evidence = {}
    for row in payload["states"]:
        saved = row["evidence"]
        matching = _saved_state_quantity_records(
            states[row["id"]], state_sources, reports, normalized, source_bindings
        )
        evidence[row["id"]] = StateEvidence(
            saved["match"],
            matching
            if saved["match"] == "exact"
            else tuple(
                cast(StateRecord, normalized[calculation_record_reference(record)])
                for record in saved["records"]
            ),
            selection=selection,
            target=row["id"],
            related_records=tuple(
                cast(StateRecord, normalized[calculation_record_reference(record)])
                for record in saved["related_records"]
            ),
            source_bindings=source_bindings,
            charge_pairs=payload["metadata"]["charge_pair_correspondences"],
        )
    for name, state in references.items():
        records = _saved_state_quantity_records(
            state, state_sources, reports, normalized, source_bindings
        )
        evidence[name] = StateEvidence(
            "exact" if records else "none",
            records,
            selection=selection,
            target=name,
            source_bindings=source_bindings,
            charge_pairs=payload["metadata"]["charge_pair_correspondences"],
        )
    reaction_evidence = {}
    for row in payload["reactions"]:
        saved = row["evidence"]
        aliases = {
            **saved.get("structure_aliases", {}),
            **saved.get("observable_structure_aliases", {}),
        }
        matched, observables = _saved_reaction_quantity_records(
            candidates.reactions[row["id"]],
            None,
            originals,
            reports,
            normalized,
            aliases,
            source_bindings=source_bindings,
        )
        reaction_evidence[row["id"]] = ReactionEvidence(
            records=matched,
            observable_records=observables,
            structure_aliases=saved.get("structure_aliases", {}),
            observable_structure_aliases=saved.get("observable_structure_aliases", {}),
            selection=selection,
            target=row["id"],
            source_bindings=source_bindings,
        )
    context = ReactionContext(
        candidates,
        catalog,
        selection,
        energy_states,
        evidence,
        groups,
        state_aliases=payload["metadata"].get("verified_state_aliases", {}),
        retained_source_bindings=source_bindings,
        retained_charge_pairs=payload["metadata"]["charge_pair_correspondences"],
    )
    evaluation = Evaluation(
        state_assessments={},
        reaction_assessments={},
        state_evidence={name: evidence[name] for name in states},
        reaction_evidence=reaction_evidence,
        conditions=conditions,
        data_selection=selection,
        reaction_context=context,
    )
    return evaluation, context


def _calculated_quantity_work(result: dict) -> list[dict]:
    return [
        {key: value for key, value in requirement.items() if key != "reason"}
        for requirement in result.get("requirements", ())
    ]


def _validate_energy_transfer_calculation(
    result: dict,
    reaction: dict | None,
    payload: dict,
    originals: dict,
    reports: dict,
    selection: DataSelection,
) -> None:
    selection = selection.for_leaf(DataRequest(**result["request"]))
    if result["quantity"] != "energy_transfer_coefficient":
        return
    if reaction is None:
        raise ValueError("energy-transfer quantity has no saved reaction target")
    if result["status"] == "available" and any(
        reaction["assessments"].get(name, {}).get("verdict") == "fail"
        for name in ("conservation", "consistency")
    ):
        raise ValueError("energy-transfer quantity uses a refuted event")
    if result.get("operation") == "energy_transfer_source_selection":
        _validate_transfer_source_selection(
            result, reaction, payload, originals, reports, selection
        )
        return
    if result.get("operation") != "isolated_binary_nonradiative_internal_transfer":
        if result["status"] == "available" and result.get("dataset_id") is None:
            raise ValueError("available energy transfer needs a source or a supported calculation")
        return
    if (
        result["request"].get("definition") != INTERNAL_ENERGY_TRANSFER
        or result.get("unit") != "eV*m3/s"
    ):
        raise ValueError("energy-transfer calculation has a different target or definition")
    if result["status"] != "available":
        if result.get("value") is not None:
            raise ValueError("unavailable energy-transfer calculation has a numerical value")
        return
    endpoint, rate, candidate = _validate_internal_transfer_inputs(result, reaction, payload)
    _validate_internal_transfer_source(
        endpoint,
        rate,
        candidate,
        reaction,
        originals,
        reports,
        selection,
        payload["metadata"]["molecular_source_bindings"],
        payload["quantity_results"],
    )


def _validate_internal_transfer_inputs(
    result: dict,
    reaction: dict,
    payload: dict,
) -> tuple[dict, dict, ReactionCandidate]:
    request = DataRequest(**result["request"])
    effective = bind_request_conditions(
        request, Conditions.from_document(payload["input"]["conditions"])
    )
    expected = [
        bound_request(
            DataRequest(
                result["target"],
                name,
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE
                if name == "state_energy_difference_eV"
                else None,
                conditions={
                    key: value
                    for key, value in request.conditions.items()
                    if key in condition_fields(name)
                },
            ),
            effective,
        )
        for name in ("state_energy_difference_eV", "rate_coefficient")
    ]
    declared = [DataRequest(**item) for item in result.get("dependency_requests", ())]
    if {item.key for item in declared} != {item.key for item in expected}:
        raise ValueError("energy-transfer calculation has different input requests")
    dependencies = {item.quantity: payload["quantity_results"][item.key] for item in declared}
    endpoint, rate = (
        dependencies[name] for name in ("state_energy_difference_eV", "rate_coefficient")
    )
    candidate = _saved_candidate(reaction)
    states = {
        term.species: state
        for term in candidate.reactants + candidate.products
        if (state := parse_state_id(term.species)) is not None
    }
    if (
        not resolved_internal_transfer_event(candidate, states)
        or any(
            claim.get("verdict") == "fail"
            for name, claim in reaction["assessments"].items()
            if name in {"conservation", "consistency"}
        )
        or any(item["status"] != "available" for item in dependencies.values())
        or endpoint["request"].get("definition") != TOTAL_INTERNAL_STATE_DIFFERENCE
        or endpoint.get("unit") != "eV"
        or endpoint.get("value") is None
        or endpoint["value"] > 0
        or rate.get("kind") != "rate_coefficient"
        or rate.get("unit") != "m3/s"
        or rate.get("value") is None
        or result.get("requirements")
        or result.get("conditions", {}) != {}
        or result.get("inputs") != [{"request_key": request.key} for request in expected]
        or result.get("value") != internal_transfer_value(endpoint["value"], rate["value"])
    ):
        raise ValueError(
            "energy-transfer calculation contradicts its physical model or saved inputs"
        )
    return endpoint, rate, candidate


def _validate_internal_transfer_source(
    endpoint: dict,
    rate: dict,
    candidate: ReactionCandidate,
    reaction: dict,
    originals: dict,
    reports: dict,
    selection: DataSelection,
    source_bindings: dict,
    quantity_results: dict,
) -> list[tuple[str, str | None, str | None]]:
    terms = calculation_source_inputs(
        endpoint.get("inputs", ()),
        {key: value.get("inputs", ()) for key, value in quantity_results.items()},
    )
    records = {}
    for term in terms:
        raw = originals.get(term["record_ref"])
        record = _saved_quantity_record(raw, reports) if raw is not None else None
        if not isinstance(record, StateRecord | ReactionRecord):
            raise ValueError("energy-transfer endpoint has no scientific source record")
        records[term["record_ref"]] = record
        _validate_quantity_use(
            record,
            term["quantity"],
            dict(term),
            selection,
            candidate.id if isinstance(record, ReactionRecord) else term["target"],
            selected=True,
            source_bindings=source_bindings,
            request=DataRequest(**endpoint["request"])
            if isinstance(record, ReactionRecord)
            and term["quantity"] == source_quantity(endpoint["request"]["quantity"])
            else None,
        )
    policy = selection.for_quantity("energy_transfer_coefficient", candidate.id)
    axes = list(calculation_source_axes(terms, records))
    axes.extend(
        _source_axes(raw)
        for name, group in reaction_dataset_records(reaction).items()
        if name in rate.get("selected_record_refs", ())
        for raw in group[:1]
    )
    if policy is not None and (policy.record is not None or policy.route_rank(axes) is None):
        raise ValueError("energy-transfer inputs contradict the saved source selection")
    return axes


def _validate_transfer_source_selection(
    result: dict,
    reaction: dict,
    payload: dict,
    originals: dict,
    reports: dict,
    selection: DataSelection,
) -> None:
    alternatives = result.get("alternatives", [])
    if (
        result["request"].get("definition") != INTERNAL_ENERGY_TRANSFER
        or result.get("unit") != "eV*m3/s"
    ):
        raise ValueError("energy-transfer source comparison has a different quantity definition")
    if result["status"] == "conflict":
        if (
            len(alternatives) != 2
            or result.get("value") is not None
            or result.get("inputs") != []
            or not any(
                item["responsibility"] == "source_selection" for item in result["requirements"]
            )
        ):
            raise ValueError("energy-transfer conflict has inconsistent alternatives or work")
        direct, derived = alternatives
        actual = "conflict"
    elif result["status"] == "available" and len(alternatives) == 1:
        actual = "direct" if result.get("dataset_id") is not None else "derived"
        direct, derived = (
            (result, alternatives[0]) if actual == "direct" else (alternatives[0], result)
        )
    else:
        raise ValueError("energy-transfer source selection has no complete alternatives")
    direct, derived = _transfer_comparison_candidates(result, direct, derived)
    conditions = bind_request_conditions(
        DataRequest(**result["request"]), Conditions.from_document(payload["input"]["conditions"])
    )
    _validate_quantity_datasets(
        direct,
        reaction,
        selection,
        conditions,
        reports,
        payload["metadata"]["molecular_source_bindings"],
    )
    endpoint, rate, candidate = _validate_internal_transfer_inputs(derived, reaction, payload)
    axes = _validate_internal_transfer_source(
        endpoint,
        rate,
        candidate,
        reaction,
        originals,
        reports,
        selection,
        payload["metadata"]["molecular_source_bindings"],
        payload["quantity_results"],
    )
    policy = selection.for_quantity("energy_transfer_coefficient", result["target"])
    if policy is not None and policy.record is not None:
        raise ValueError("fixed energy-transfer record cannot select a closed-event comparison")
    derived_rank = policy.route_rank(axes) if policy is not None and policy.mode == "prefer" else ()
    if derived_rank is None:
        raise ValueError("energy-transfer comparison uses excluded sources")
    datasets = [
        normalized_dataset(raw | {"asset": None})
        for group in reaction_dataset_records(reaction).values()
        for raw in group
    ]
    direct_rank = energy_transfer_direct_rank(direct, datasets, policy)
    disagrees = direct["status"] == "conflict"
    if direct["status"] == "available":
        source = next(item for item in datasets if item.id == direct["dataset_id"])
        disagrees = energy_transfer_nominal_disagreement(
            source, direct["value"], derived["value"], candidate
        )
    expected = energy_transfer_source_choice(direct["status"], direct_rank, derived_rank, disagrees)
    if actual != expected:
        raise ValueError("energy-transfer source selection contradicts its values or source policy")


def _transfer_comparison_candidates(result: dict, direct: dict, derived: dict) -> tuple[dict, dict]:
    if direct is not result and direct.get("operation") != "direct_energy_transfer":
        raise ValueError("energy-transfer comparison has an unrecognized direct alternative")
    if (
        derived is not result
        and derived.get("operation") != "isolated_binary_nonradiative_internal_transfer"
    ):
        raise ValueError("energy-transfer comparison has an unrecognized calculated alternative")
    if direct.get("status") not in {"available", "conflict"} or derived.get("status") not in {
        "computed",
        "available",
    }:
        raise ValueError("energy-transfer comparison contains an incomplete alternative")
    if direct.get("conditions", {}) != result["request"].get("conditions", {}):
        raise ValueError("energy-transfer direct alternative has different evaluation conditions")
    direct = direct | {
        "request": result["request"],
        "target": result["target"],
        "quantity": result["quantity"],
        "selected_record_refs": [direct["dataset_id"]] if direct["status"] == "available" else [],
    }
    expected_inputs = (
        [{"dataset_id": direct["dataset_id"]}] if direct["status"] == "available" else []
    )
    if direct.get("inputs") != expected_inputs:
        raise ValueError("energy-transfer direct alternative has inconsistent source inputs")
    derived = derived | {
        "request": result["request"],
        "target": result["target"],
        "quantity": result["quantity"],
        "dependency_requests": result.get("dependency_requests", []),
        "status": "available",
    }
    return direct, derived


def _validate_quantity_policy(result: dict, selection: DataSelection) -> None:
    policy = selection.for_request(DataRequest(**result["request"]))
    if result.get("selection_policy", {}) != (policy.document() if policy else {}):
        raise ValueError("quantity contradicts its saved source policy")
    if any(
        (key in result) != bool(policy and policy.judge_by)
        for key in ("method_results", "selected_method")
    ):
        raise ValueError("quantity method result contradicts its saved source policy")


def _validate_reaction_record_result(
    result: dict,
    reaction: dict | None,
    originals: dict,
    reports: dict,
    normalized: dict,
    source_bindings: dict[str, dict[str, dict]],
) -> None:
    """Reapply the scalar owner to the full archived channel/path comparison scope."""
    if reaction is None or "operation" in result or "dataset_id" in result:
        raise ValueError("reaction quantity has no saved physical target")
    request = DataRequest(**result["request"])
    candidate = _saved_candidate(reaction)
    aliases = {
        **reaction["evidence"].get("structure_aliases", {}),
        **reaction["evidence"].get("observable_structure_aliases", {}),
    }
    records, observables = _saved_reaction_quantity_records(
        candidate,
        request.quantity,
        originals,
        reports,
        normalized,
        aliases,
        source_bindings=source_bindings,
    )
    selection = DataSelection.from_document(
        {"targets": {request.target: {request.quantity: result["selection_policy"]}}}
    )
    expected = reaction_record_request(
        request,
        ReactionEvidence(
            records,
            (),
            observable_records=observables,
            selection=selection,
            target=request.target,
            source_bindings=source_bindings,
        ),
    )
    if expected["status"] != result["status"]:
        raise ValueError(
            "reaction quantity is not qualified with its saved status and source offers"
        )
    for name in ("value", "unit", "conditions", "numerical_use"):
        if result.get(name) != expected.get(name):
            raise ValueError(f"reaction quantity {name} contradicts its qualified source offers")
    if result.get("requirements", []) != expected.get("requirements", []):
        raise ValueError(
            "reaction quantity work contradicts its qualified scientific source offers"
        )
    expected_refs = set(expected.get("record_refs", ()))
    selected = expected_refs if expected["status"] == "available" else set()
    if set(result["selected_record_refs"]) != selected or expected_refs - set(
        result["record_refs"]
    ):
        raise ValueError("reaction quantity sources omit or change qualified comparison sources")


def _saved_reaction_quantity_records(
    candidate: ReactionCandidate,
    quantity: str | None,
    originals: dict,
    reports: dict,
    normalized: dict,
    aliases: dict[str, str],
    *,
    source_bindings: dict[str, dict[str, dict]] | None = None,
) -> tuple[tuple[ReactionRecord, ...], tuple[ReactionRecord, ...]]:
    records: list[ReactionRecord] = []
    observables: list[ReactionRecord] = []
    for ref, raw in originals.items():
        if (
            "candidate" in raw
            or (quantity is not None and quantity not in raw.get("energy_properties", {}))
            or raw.get("family") not in {None, candidate.family}
            or raw.get("process") != candidate.process
            or raw.get("stabilization") != candidate.stabilization
        ):
            continue
        if ref not in normalized:
            normalized[ref] = _saved_quantity_record(raw | {"datasets": []}, reports)
        record = normalized[ref]
        if not isinstance(record, ReactionRecord):
            raise ValueError("reaction quantity source is not a reaction declaration")
        local_aliases = aliases | {
            source: decision["target"]
            for source, decision in (source_bindings or {}).get(ref, {}).items()
            if decision["status"] == "bound"
        }
        equation = molecular_equation(
            record.equation_key,
            record.molecular_identities,
            candidate.equation_key,
            saved_aliases=local_aliases,
        )
        if physical_equation_key(equation, aliases) != physical_equation_key(
            candidate.equation_key, aliases
        ):
            continue
        (observables if record.is_observable else records).append(record)
    return tuple(records), tuple(observables)


def _validate_quantity_datasets(
    result: dict,
    reaction: dict | None,
    selection: DataSelection,
    conditions: Conditions,
    reports: dict[str, str],
    source_bindings: dict,
) -> None:
    if "dataset_id" not in result:
        return
    if reaction is None:
        raise ValueError("numerical quantity has no saved reaction target")
    selection = selection.for_leaf(DataRequest(**result["request"]))
    use = result
    if "datasets" not in use:
        _validate_native_quantity_result(result, reaction, conditions, reports, source_bindings)
        return
    offered = _quantity_dataset_offers(result, reaction, source_bindings)
    _validate_numerical_evaluations(use, offered, reaction, conditions, reports, source_bindings)
    assessed = {item["dataset_id"]: item for item in use["datasets"]}
    if len(assessed) != len(use["datasets"]):
        raise ValueError("quantity has duplicate dataset evaluations")
    if any(
        identifier not in assessed
        or identifier == use["dataset_id"]
        or (
            assessed[identifier]["status"] not in {"valid", "needs_input", "conflict"}
            and not known_applicability_value(
                assessed[identifier]["status"],
                assessed[identifier]["value"],
                (Requirement(**item) for item in assessed[identifier]["requirements"]),
            )
        )
        for identifier in use["disagreements"]
    ):
        raise ValueError("quantity disagreement has no distinct dataset")
    if not _coefficient_result_status_valid(use, reaction):
        raise ValueError("quantity status contradicts its value or prerequisites")
    _validate_data_selection(
        use,
        assessed,
        reaction["id"],
    )
    _validate_selected_evidence(reaction["id"], use, assessed, offered, selection)
    if result["quantity"] == "rate_coefficient" and result["status"] == "available":
        _validate_evaluated_coefficient_choice(
            use, offered, assessed, reaction, selection, conditions
        )
    expected_refs = [use["dataset_id"]] if use["status"] == "available" else []
    if result.get("selected_record_refs", []) != expected_refs:
        raise ValueError("quantity selected records contradict its dataset selection")
    _validate_saved_inline_scalar(use, offered, reaction, result["request"].get("conditions", {}))


def _quantity_dataset_offers(
    result: dict, reaction: dict, source_bindings: dict
) -> dict[str, list[dict]]:
    """Keep the same quantity and definition scope as the complete native request."""
    definition = result["request"].get("definition")
    return {
        identifier: scoped
        for identifier, records in bound_reaction_dataset_records(reaction, source_bindings).items()
        if (
            scoped := [
                record
                for record in records
                if result["quantity"] == "rate_coefficient" or record["kind"] == result["quantity"]
                if definition is None or record.get("observable") == definition
            ]
        )
    }


def _validate_native_quantity_result(
    result: dict,
    reaction: dict,
    conditions: Conditions,
    reports: dict[str, str],
    source_bindings: dict,
) -> None:
    native = result | {"status": "valid" if result["status"] == "available" else result["status"]}
    _validate_native_quantity(native)
    if result["status"] != "available":
        return
    offered = _quantity_dataset_offers(result, reaction, source_bindings)
    records = offered.get(result["dataset_id"], [])
    if not records or any(
        not scientific_datasets_equivalent(record, records[0]) for record in records
    ):
        raise ValueError("native quantity has missing or conflicting selected evidence")
    raw = records[0]
    _validate_saved_dataset_assessment(native, raw, reaction, conditions, reports, source_bindings)
    if (
        result.get("selected_record_refs") != [result["dataset_id"]]
        or result["quantity"] != raw["kind"]
        or result["kind"] != raw["kind"]
        or result["observable"] != raw.get("observable")
        or result["request"].get("definition") not in {None, raw.get("observable")}
    ):
        raise ValueError("native quantity contradicts its selected source or definition")
    order = raw.get("reaction_order")
    if order is None and reaction["surface"] is None:
        order = sum(term["n"] for term in reaction["reactants"]) + bool(reaction["third_body"])
    unit = numerical_unit(raw.get("unit"), raw["kind"], order)
    if unit is None or result["unit"] != unit[0]:
        raise ValueError("native quantity unit contradicts its selected source")
    policy = DataSelection.from_document(
        {"quantities": {result["quantity"]: result.get("selection_policy", {})}}
    ).for_quantity(result["quantity"])
    if policy is not None:
        _validate_source_request(
            reaction["id"], raw, offered, {result["dataset_id"]: native}, policy
        )
    if raw["kind"] != "cross_section":
        _validate_saved_inline_scalar(
            result,
            offered,
            reaction,
            result["request"].get("conditions", {}),
        )


def _validate_saved_inline_scalar(
    use: dict, offered: dict[str, list[dict]], reaction: dict, conditions: dict
) -> None:
    if use["status"] != "available":
        return
    raw = offered[use["dataset_id"]][0]
    if raw.get("form") not in {"constant", "arrhenius"}:
        return  # Table-point values remain the saved observation of their hashed asset.
    dataset = normalized_dataset(raw | {"asset": None})
    order = dataset.reaction_order
    if order is None and reaction["surface"] is None:
        order = sum(term["n"] for term in reaction["reactants"]) + bool(reaction["third_body"])
    unit = numerical_unit(dataset.unit, dataset.kind, order)
    value = inline_scalar_value(dataset, Conditions.from_document(conditions))
    if unit is None or value is None or (use["value"], use["unit"]) != (value * unit[1], unit[0]):
        raise ValueError("quantity value or unit contradicts its saved inline dataset")


def _validate_state_quantity_result(
    result: dict,
    sources: dict[tuple, dict[str, dict]],
    reports: dict,
    normalized: dict,
    conditions: Conditions,
    states: dict[str, StateCandidate],
    aliases: dict[str, str],
    source_bindings: dict[str, dict[str, dict]],
    charge_pairs: dict[str, dict],
) -> None:
    """Use the quantity owner on all matching archived declarations, not saved winners.

    Saved identity proofs permit existing graph bindings without a native engine.
    Qualification still comes from the originals and their archived reports. An
    omitted comparison source cannot turn a conflict into an available value.
    """
    request = DataRequest(**result["request"])
    state = parse_state_id(request.target)
    if state is None:
        raise ValueError("state quantity has no identified physical target")
    records = _saved_state_quantity_records(state, sources, reports, normalized, source_bindings)
    selection = DataSelection.from_document(
        {"targets": {request.target: {request.quantity: result["selection_policy"]}}}
    )
    expected = state_data_request(
        request,
        state,
        StateEvidence(
            "exact",
            records,
            selection=selection,
            target=state.id,
            source_bindings=source_bindings,
            charge_pairs=charge_pairs,
        ),
        bind_request_conditions(request, conditions),
        states=states,
        related_aliases=aliases,
    )
    if expected["status"] != result["status"]:
        raise ValueError("state quantity is not qualified with its saved status and source offers")
    for name in (
        "value",
        "unit",
        "conditions",
        "model",
        "numerical_use",
        "electronic_state",
        "multiplicity",
        "j",
    ):
        if result.get(name) != expected.get(name):
            raise ValueError(f"quantity {name} contradicts its qualified scientific source offers")
    if result.get("requirements", []) != expected.get("requirements", []):
        raise ValueError("state quantity work contradicts its qualified scientific source offers")
    selected = (
        set(expected.get("selected_record_refs", expected.get("record_refs", ())))
        if expected["status"] == "available"
        else set()
    )
    if set(result["selected_record_refs"]) != selected:
        raise ValueError("state quantity selected sources contradict its qualified source offers")
    if "records" in expected:
        actual_records = result.get("records", ())
        actual = {(item["record_id"], item["record_ref"]) for item in actual_records}
        qualified = {(item["record_id"], item["record_ref"]) for item in expected["records"]}
        if actual != qualified or len(actual) != len(actual_records):
            raise ValueError("point quantity records omit or change qualified comparison sources")
        if {ref for _, ref in qualified} - set(result["record_refs"]):
            raise ValueError("point quantity comparison sources are absent from considered records")


def _saved_state_quantity_records(
    state: StateCandidate,
    sources: dict[tuple, dict[str, dict]],
    reports: dict,
    normalized: dict,
    source_bindings: dict[str, dict[str, dict]],
) -> tuple[StateRecord, ...]:
    records = []
    for ref, raw in sources.get(physical_state_key(state, {})[:-1], {}).items():
        if ref not in normalized:
            normalized[ref] = _saved_quantity_record(raw, reports)
        record = normalized[ref]
        if not isinstance(record, StateRecord):
            raise ValueError("state quantity source is not a state declaration")
        if state.structure is not None and ref in source_bindings:
            if not any(
                decision.get("target") == state.id and decision["status"] == "bound"
                for decision in source_bindings[ref].values()
            ):
                continue
        elif not _state_matches(state, record, exact=True):
            continue
        records.append(record)
    return tuple(records)


def _saved_quantity_record(record: dict, reports: dict[str, str]) -> StateRecord | ReactionRecord:
    # Numerical table observations have a separate archived validation path.
    # Recover only channel/scalar evidence into the calculation context.
    source = record if "candidate" in record else record | {"datasets": []}
    normalized = saved_scientific_record(source)
    return replace(
        normalized,
        calculation_reports={
            asset.sha256: reports[asset.sha256]
            for asset in normalized.calculation_assets
            if asset.sha256 in reports
        },
    )


def _validate_quantity_use(
    record: StateRecord | ReactionRecord,
    quantity: str,
    term: dict,
    selection: DataSelection,
    target: str,
    *,
    selected: bool,
    source_bindings: dict,
    request: DataRequest | None = None,
) -> None:
    if isinstance(record, StateRecord):
        record = StateEvidence("exact", (record,), source_bindings=source_bindings).records[0]
        if request is None and term.get("related_state") is not None:
            request = DataRequest(target, quantity, related_state=term["related_state"])
    else:
        record = ReactionEvidence((record,), source_bindings=source_bindings).records[0]
    policy = selection.for_record_quantity(quantity, target, request=request)
    checked = (
        policy is not None and policy.use == "checked_calculation"
        if selected
        else term.get("numerical_use") == "checked_calculation"
    )
    if not property_use_policy_allows(record, quantity, allow_checked_calculation=checked):
        raise ValueError("calculation source is not qualified under the saved quantity use policy")
    prop = (
        record.properties[quantity]
        if isinstance(record, StateRecord)
        else record.energy_properties[quantity]
    )
    expected = "reviewed" if prop.reviewed_for(quantity) else "checked_calculation"
    if term.get("numerical_use", "reviewed") != expected:
        raise ValueError("calculation numerical_use contradicts its source qualification")
    if (
        selected
        and policy is not None
        and (
            (
                policy.record is not None
                and policy.record not in {term.get("record_id"), term.get("record_ref")}
            )
            or not policy.allows(prop.method, prop.provenance.provider, prop.provenance.collection)
        )
    ):
        raise ValueError("calculation source contradicts the saved quantity selection")


def _validate_calculation_source_qualification(
    result: dict,
    records: ScientificRecordIndex,
    selection: DataSelection,
    reports: dict[str, str],
    reaction_target: str,
    *,
    selected: bool,
    source_bindings: dict,
    request: DataRequest,
) -> None:
    for term in result.get("inputs", ()):
        if query := term.get("source_request"):
            request_fields = ("target", "quantity", "related_state", "definition")
            if "record_ref" not in term or any(
                query.get(name) != term.get(name) for name in request_fields
            ):
                raise ValueError("source request contradicts its consumed scientific input")
        if "record_ref" not in term:
            continue
        saved = source_record(records, term)
        if saved is None:
            raise ValueError("calculation refers to an absent scientific record")
        record = _saved_quantity_record(saved, reports)
        properties = (
            record.properties if isinstance(record, StateRecord) else record.energy_properties
        )
        if term["quantity"] not in properties:
            continue  # Membership declarations are not scalar property qualifications.
        target = term["target"] if isinstance(record, StateRecord) else reaction_target
        _validate_quantity_use(
            record,
            term["quantity"],
            term,
            selection,
            target,
            selected=selected,
            source_bindings=source_bindings,
            request=request
            if target == request.target and term["quantity"] == source_quantity(request.quantity)
            else None,
        )


def _validate_assessment_record_input(
    records: ScientificRecordIndex,
    term: dict,
    selection: DataSelection,
    reports: dict[str, str],
    source_bindings: dict,
    *,
    request: DataRequest | None = None,
) -> None:
    record = source_record(records, term)
    if record is None:
        raise ValueError("assessment refers to an absent scientific record, target or quantity")
    policy = selection.for_record_quantity(term["quantity"], term["target"], request=request)
    if policy is not None:
        properties = record.get("properties", record.get("energy_properties", {}))
        quantity = properties.get(term["quantity"], {})
        if (
            policy.record is not None
            and policy.record not in {term["record_id"], term["record_ref"]}
        ) or (not policy.allows(*_source_axes(quantity))):
            raise ValueError("assessment scientific record contradicts the saved selection")
    if "energy_properties" in record:
        normalized = _saved_quantity_record(record, reports)
        prop = (
            normalized.energy_properties[term["quantity"]]
            if isinstance(normalized, ReactionRecord)
            else None
        )
        numerical_use = (
            "reviewed"
            if prop is not None and prop.reviewed_for(term["quantity"])
            else "checked_calculation"
        )
        _validate_quantity_use(
            normalized,
            term["quantity"],
            term | {"numerical_use": numerical_use},
            selection,
            term["target"],
            selected=True,
            source_bindings=source_bindings,
        )


def _validate_calculation_state_record(
    record_id: str, record: dict, source_bindings: dict[str, dict[str, dict]]
) -> None:
    target, candidate = record["calculation_target"], record.get("candidate")
    if (
        not isinstance(record.get("record_id"), str)
        or not isinstance(target, str)
        or (not isinstance(candidate, dict))
    ):
        raise ValueError(f"invalid calculation state record: {record_id}")
    if target != candidate["id"]:
        try:
            _validate_molecular_state_identity(record, target, source_bindings)
        except ValueError as error:
            raise ValueError(
                f"calculation state record contradicts its target: {record_id}"
            ) from error


def _validate_reaction_calculation_inputs(
    result: dict,
    reaction: dict,
    records: ScientificRecordIndex,
    conditions: dict,
    selection: DataSelection,
    reports: dict[str, str],
    source_bindings: dict,
) -> None:
    reactants = {item["species"] for item in reaction["reactants"]}
    products = {item["species"] for item in reaction["products"]}
    collision_inputs = {
        f"conditions.collision_pairs[{index}].collision_energy_eV": pair
        for index, pair in enumerate(conditions.get("collision_pairs", ()))
    }
    for index, calculation in enumerate((result, *result.get("alternatives", ()))):
        _validate_calculation_source_qualification(
            calculation,
            records,
            selection,
            reports,
            reaction["id"],
            selected=index == 0 and result["status"] == "available",
            source_bindings=source_bindings,
            request=DataRequest(**result["request"]),
        )
        _validate_calculation_input_roles(
            calculation,
            records,
            reactants,
            products,
            collision_inputs,
            set(reaction_dataset_records(reaction)),
        )


def _validate_calculation_input_roles(
    calculation: dict,
    records: ScientificRecordIndex,
    reactants: set[str],
    products: set[str],
    collision_inputs: dict[str, dict],
    datasets: set[str],
) -> None:
    for term in calculation.get("inputs", []):
        if "dataset_id" in term and (
            set(term) != {"dataset_id"} or term["dataset_id"] not in datasets
        ):
            raise ValueError("calculation refers to an absent native dataset")
        if "record_id" in term or "record_ref" in term:
            fields = ("target", "record_id", "quantity")
            if not all(isinstance(term.get(field), str) for field in fields):
                raise ValueError("calculation scientific record reference is invalid")
            resolved = (
                isinstance(term.get("record_ref"), str) and source_record(records, term) is not None
            )
            if not resolved:
                raise ValueError(
                    "calculation refers to an absent scientific record, target or quantity"
                )
        source = term.get("input", "")
        if isinstance(source, str) and source.startswith("conditions.collision_pairs["):
            pair = collision_inputs.get(source)
            if pair is None or (
                term.get("frame"),
                term.get("projectile_state"),
                term.get("target_state"),
            ) != (pair["collision_energy_frame"], pair["projectile_state"], pair["target_state"]):
                raise ValueError("calculation refers to a different or absent collision condition")
        if term.get("operation") == "level_state_pair" and (
            term.get("initial") not in reactants or term.get("final") not in products
        ):
            raise ValueError("level gap refers to a state outside its reaction side")


def _coefficient_result_status_valid(use: dict, reaction: dict) -> bool:
    roles = {item["responsibility"] for item in use["requirements"]}
    needs_input, needs_transform = "user_inputs" in roles, "transforms" in roles
    unavailable, complete = not needs_input, not use["requirements"]
    return {
        "available": complete and use["value"] is not None,
        "needs_input": needs_input,
        "needs_transform": not needs_input and needs_transform,
        "unavailable": unavailable and not needs_transform,
        "conflict": True,
        "out_of_range": use["value"] is None
        and bool(use["datasets"])
        and all(item["status"] == "out_of_range" for item in use["datasets"]),
        "not_applicable": not use.get("requirements")
        and use["dataset_id"] is None
        and reaction["assessments"].get("conservation", {}).get("verdict") == "fail",
    }.get(use["status"], False)


def _validate_numerical_evaluations(
    use: dict,
    offered: dict[str, list[dict]],
    reaction: dict,
    conditions: Conditions,
    reports: dict[str, str],
    source_bindings: dict,
) -> None:
    """Validate native and coefficient-purpose results against their own declarations."""
    reaction_id = reaction["id"]
    if {item["dataset_id"] for item in use["datasets"]} != offered.keys():
        raise ValueError("quantity dataset evaluations omit or add an offered record")
    _validate_numerical_requirements(use, reaction_id)
    if use["status"] == "available" and use["requirements"]:
        raise ValueError(f"coefficient has unresolved saved prerequisites: {reaction_id}")
    for assessment in use["datasets"]:
        records = offered.get(assessment["dataset_id"], [])
        if not records:
            raise ValueError(f"native quantity has no offered record: {assessment['dataset_id']}")
        if any(not scientific_datasets_equivalent(record, records[0]) for record in records) and (
            assessment["status"] != "conflict"
            or assessment["kind"] is not None
            or assessment["observable"] is not None
        ):
            raise ValueError("native quantity hides conflicting scientific record identity")
        if not (assessment["status"] == "conflict" and assessment["kind"] is None):
            labels = {(item.get("kind"), item.get("observable")) for item in records}
            if (assessment["kind"], assessment["observable"]) not in labels:
                raise ValueError(
                    f"native quantity labels contradict evidence: {assessment['dataset_id']}"
                )
        _validate_numerical_requirements(assessment, assessment["dataset_id"])
        _validate_native_quantity(assessment)
        for record in records:
            _validate_saved_dataset_assessment(
                assessment, record, reaction, conditions, reports, source_bindings
            )


def _validate_evaluated_coefficient_choice(
    result: dict,
    offered: dict[str, list[dict]],
    assessed: dict[str, dict],
    reaction: dict,
    selection: DataSelection,
    conditions: Conditions,
) -> None:
    """Check scalar source selection using the owner's retained point evaluations.

    A successful rate must have a valid scalar native point. With such points
    the shared chooser compares saved values and uncertainties without reading
    tables or executing a numerical model again.
    """
    candidate = _saved_candidate(reaction)
    datasets = tuple(normalized_dataset(group[0] | {"asset": None}) for group in offered.values())
    accepted = []
    for dataset in datasets:
        item = assessed[dataset.id]
        if dataset.kind != "rate_coefficient" or item["status"] not in {"valid", "needs_input"}:
            continue
        native = DatasetAssessment(
            **{
                name: item[name]
                for name in DatasetAssessment.__dataclass_fields__
                if name != "requirements"
            },
            requirements=tuple(Requirement(**requirement) for requirement in item["requirements"]),
        )
        accepted.append((dataset, native))
    selected, _ = _selection_candidates(accepted, datasets, selection, candidate, conditions)
    valid = [
        (dataset, item)
        for dataset, item in selected
        if item.status == "valid" and item.value is not None
    ]
    if not valid:
        raise ValueError("available coefficient has no eligible scalar source point")
    expected = _choose_data(selected, (), candidate, dataset_disagreements(valid, candidate, {}))
    if expected.status != "coefficient" or (
        result["dataset_id"],
        result["value"],
        result["unit"],
    ) != (expected.dataset_id, expected.value, expected.unit):
        raise ValueError("coefficient selection contradicts its complete native evaluations")


def _validate_saved_dataset_assessment(
    assessment: dict,
    raw: dict,
    reaction: dict,
    conditions: Conditions,
    reports: dict[str, str],
    source_bindings: dict,
) -> None:
    """Compare usable archived observations with their scientific declarations.

    Table bytes and point observations stay archived. Declaration qualification
    and bindable applicability use the same rules as analysis, without file IO.
    """
    if assessment["status"] not in {"valid", "needs_input"} and not known_applicability_value(
        assessment["status"],
        assessment["value"],
        (Requirement(**item) for item in assessment["requirements"]),
    ):
        return
    dataset = normalized_dataset(raw | {"asset": None})
    candidate = _saved_candidate(reaction)
    if (
        dataset.kind == "energy_transfer_coefficient"
        and assessment.get("value") is not None
        and not energy_transfer_value_in_range(assessment["value"], dataset, candidate, conditions)
    ):
        raise ValueError(
            "saved energy-transfer quantity contradicts its population energy direction"
        )
    declarations = tuple(
        cast(ReactionRecord, _saved_quantity_record(record, reports))
        for record in reaction["evidence"].get("records", ())
        if any(item["id"] == dataset.id for item in record.get("datasets", ()))
    )
    parents: list[ReactionRecord | None] = list(
        ReactionEvidence(declarations, source_bindings=source_bindings).records
    )
    if any(item["id"] == dataset.id for item in reaction["evidence"].get("overlay_datasets", ())):
        parents.append(None)
    problem = parent_qualification(dataset, parents) or dataset_declaration_assessment(
        dataset, candidate
    )
    if problem is not None:
        raise ValueError(f"saved numerical quantity contradicts its declaration: {problem.reason}")
    if (
        assessment["status"] == "valid"
        and dataset.kind != "cross_section"
        and dataset.form in {"constant", "arrhenius"}
    ):
        unit = numerical_unit(
            dataset.unit,
            dataset.kind,
            dataset.reaction_order
            if dataset.reaction_order is not None
            else sum(term["n"] for term in reaction["reactants"]) + bool(reaction["third_body"]),
        )
        value = inline_scalar_value(dataset, conditions)
        if (
            unit is None
            or value is None
            or (assessment["value"], assessment["unit"]) != (value * unit[1], unit[0])
        ):
            raise ValueError("native scalar quantity evaluation contradicts its declared model")
    asset = raw.get("asset")
    if (dataset.form == "table" and not asset) or (
        asset
        and (
            not _is_sha256(asset.get("sha256"))
            or asset.get("declared_sha256") not in {None, asset["sha256"]}
        )
    ):
        raise ValueError("saved numerical quantity has no consistent asset observation")
    _, requirements, out_of_range = dataset_applicability(dataset, candidate, conditions)
    saved_work = {
        (item["responsibility"], item["target"], item["quantity"])
        for item in assessment["requirements"]
    }
    if out_of_range or any(
        (item.responsibility, item.target, item.quantity) not in saved_work for item in requirements
    ):
        raise ValueError("saved numerical quantity contradicts its declared applicability")


def _validate_native_quantity(result: dict) -> None:
    """Check evaluated quantity shape; raw scientific declarations stay in evidence."""
    value, kind = result["value"], result["kind"]
    if kind == "cross_section" and value is not None:
        raise ValueError(f"native curve is not a scalar point query: {result['dataset_id']}")
    if value is not None and (
        (value < 0 and kind != "energy_transfer_coefficient")
        or (kind == "sticking_coefficient" and value > 1)
    ):
        raise ValueError(f"native quantity value is outside its domain: {result['dataset_id']}")
    if result["status"] == "valid" and (
        result["requirements"] or (kind != "cross_section" and value is None)
    ):
        raise ValueError(
            f"valid native quantity has unresolved work or no value: {result['dataset_id']}"
        )
    coefficient_work = {
        "electron_energy_distribution",
        "collision_energy_distribution",
        "surface_incident_flux_model",
        "eedf_integration",
        "energy_distribution_integration",
        "surface_flux_conversion",
    }
    if any(item["quantity"] in coefficient_work for item in result["requirements"]):
        raise ValueError(
            f"native quantity contains coefficient conversion work: {result['dataset_id']}"
        )


def _validate_selected_evidence(
    reaction_id: str,
    use: dict,
    assessed: dict[str, dict],
    offered: dict[str, list[dict]],
    selection: DataSelection,
) -> None:
    selected_id = use["dataset_id"]
    if selected_id is None:
        return
    selected = offered.get(selected_id, [])
    if not selected or any(
        not scientific_datasets_equivalent(item, selected[0]) for item in selected
    ):
        raise ValueError(f"quantity selection has missing or conflicting evidence: {reaction_id}")
    if selected[0].get("kind") != use["kind"]:
        raise ValueError(f"quantity quantity contradicts selected evidence: {reaction_id}")
    if use["estimated"] != (selected[0].get("tier") == "estimated"):
        raise ValueError(
            f"quantity estimate annotation contradicts selected evidence: {reaction_id}"
        )
    policy = selection.for_quantity(use["kind"], reaction_id)
    if policy is not None:
        _validate_source_request(reaction_id, selected[0], offered, assessed, policy)


def _validate_source_request(reaction_id, selected, offered, assessed, policy) -> None:
    if policy.record is not None and policy.record != selected["id"]:
        raise ValueError(f"quantity selection contradicts requested record: {reaction_id}")
    axes = _source_axes(selected)
    if not policy.allows(*axes):
        raise ValueError(f"quantity selection contradicts only restrictions: {reaction_id}")
    if policy.mode == "prefer" and policy.record is None:
        eligible = [
            item
            for group in offered.values()
            for item in group
            if item.get("kind") == selected["kind"]
            and assessed.get(item.get("id"), {}).get("status") in {"valid", "needs_input"}
            and (
                all(
                    assessed[item["id"]].get(field) == assessed[selected["id"]].get(field)
                    for field in ("observable", "unit")
                )
            )
        ]
        best_rank = min(policy.rank(*_source_axes(item)) for item in eligible)
        if policy.rank(*axes) != best_rank:
            raise ValueError(f"quantity selection contradicts source priority: {reaction_id}")


def _source_axes(record: dict) -> tuple[str, str | None, str | None]:
    source = normalized_source(record.get("provenance"), record.get("source"))
    return scientific_method(record), source.provider, source.collection


def _validate_data_selection(use: dict, assessed: dict[str, dict], reaction_id: str) -> None:
    selected_id = use["dataset_id"]
    if selected_id is None:
        _validate_unselected_payload(use, reaction_id)
        return
    selected = assessed.get(selected_id)
    if selected is None or selected["status"] not in {"valid", "needs_input"}:
        raise ValueError(f"quantity selection has no applicable dataset assessment: {reaction_id}")
    if use["kind"] is None or not use["unit"]:
        raise ValueError(f"quantity selection is missing its quantity or unit: {reaction_id}")
    for name in ("value", "unit"):
        if use[name] != selected[name]:
            raise ValueError(f"quantity selection contradicts dataset {name}: {reaction_id}")
    if any(item not in use["requirements"] for item in selected["requirements"]):
        raise ValueError(f"coefficient use drops native quantity prerequisites: {reaction_id}")

    if use["status"] == "available" and use["kind"] != "rate_coefficient":
        raise ValueError(f"quantity coefficient does not describe a reaction rate: {reaction_id}")
    if use["kind"] == "sticking_coefficient" and use["value"] is not None and use["value"] > 1:
        raise ValueError(f"quantity sticking probability exceeds one: {reaction_id}")


def _validate_unselected_payload(use: dict, reaction_id: str) -> None:
    if (
        any(use[name] is not None for name in ("kind", "value", "unit"))
        or use["estimated"]
        or use["status"] in {"available", "needs_transform"}
    ):
        raise ValueError(f"quantity has a value or usable status without selection: {reaction_id}")


def _validate_input_links(payload: dict) -> Case:
    case = Case.from_document(payload["input"])
    reaction_ids = {reaction["id"] for reaction in payload["reactions"]}
    state_ids = {state["id"] for state in payload["states"]}
    quantity_states = {
        result["target"]
        for result in payload["quantity_results"].values()
        if parse_state_id(result["target"]) is not None
    }
    reference_states = _validate_reference_state_ids(payload, state_ids)
    pending_targets = {
        item["target"]
        for item in payload.get("delivery", {}).get("selection_pending", ())
        if item.get("reason") == "selection_target_not_generated"
    }
    unbound = (
        case.data_selection.target_quantities().keys()
        - state_ids
        - reaction_ids
        - quantity_states
        - reference_states
    )
    if unbound != pending_targets:
        raise ValueError("saved source policies have inconsistent unresolved targets")
    case.data_selection.validate_targets(
        state_ids | quantity_states,
        reaction_ids,
        reference_states=reference_states,
        allow_unresolved=bool(pending_targets),
    )
    reaction_aliases = payload["metadata"].get("reaction_aliases", {})
    if any(
        reaction_aliases.get(item.candidate.id, item.candidate.id) not in reaction_ids
        for item in case.reactions
    ):
        raise ValueError("saved result is missing a requested reaction")
    normalized = case.document()

    if normalized != payload["input"]:
        raise ValueError("saved input is not normalized")
    _validate_supply_links(payload, case)
    return case


def _validate_reference_state_ids(payload: dict, state_ids: set[str]) -> set[str]:
    references = set(payload["metadata"].get("calculation_reference_state_ids", ()))
    group_members = {
        member
        for row in payload["states"]
        for member in row.get("members", ())
        if any(
            "state_membership_complete" in record.get("review_scope", ())
            for record in row.get("evidence", {}).get("records", ())
        )
    }
    if references & state_ids:
        raise ValueError("calculation reference state duplicates a candidate state")
    for target in references:
        state = parse_state_id(target)
        if (
            state is None
            or state.id != target
            or state.phase != "gas"
            or state.state.scope not in {"level", "term"}
            or state.identity_scope != "state"
            or (
                target not in group_members
                and not (
                    state.state.kind == "ground"
                    and any(
                        candidate["phase"] == "gas"
                        and candidate["state"]["scope"] in {"level", "term"}
                        and candidate["identity_scope"] == "state"
                        and candidate["composition"] == state.composition
                        and min(0, candidate["charge"])
                        <= state.charge
                        <= max(0, candidate["charge"])
                        for candidate in payload["states"]
                    )
                )
            )
        ):
            raise ValueError(f"invalid calculation reference state: {target}")
    return references


def _validate_supply_links(payload: dict, case: Case) -> None:
    supplied = {item["id"]: item for item in payload["states"] if "feed" in item["classes"]}
    metadata = payload["metadata"]
    if sorted(supplied) != metadata["supply_state_ids"]:
        raise ValueError("saved supply metadata contradicts the feed states")
    expected = {f"{gas}@ground" for gas in case.gases} | set(case.supplies)
    unmatched = set(supplied)
    bindings = metadata.get("input_structure_bindings", {})
    aliases = metadata.get("verified_state_aliases", {})

    allowed_inline = expected
    resolved_structures = {
        target for target, value in case.structures.items() if isinstance(value, str)
    }
    if not resolved_structures <= bindings.keys() <= resolved_structures | allowed_inline:
        raise ValueError("saved structure bindings do not correspond to the input structures")
    _validate_structure_sources(payload, case, bindings, expected)
    for state_id in expected:
        state = parse_state_id(state_id)
        if state is None:
            raise ValueError("invalid saved supply state")
        mapped = _saved_input_smiles(case, state, bindings)
        if mapped is None:
            matches = {state_id} & supplied.keys() or {aliases.get(state_id)} & supplied.keys()
        else:
            binding = bindings[state_id]
            key = binding["state"]
            item = supplied.get(key)
            saved = parse_state_id(key) if item is not None else None
            recorded = item is not None and _recorded_feed_graph_verification(item)
            declarations = {mapped, binding["smiles"]}
            matches = (
                {key}
                if saved is not None
                and all(
                    saved_supply_structure_matches(
                        state,
                        declaration,
                        saved,
                        recorded_verification=recorded and declaration == binding["smiles"],
                    )
                    for declaration in declarations
                )
                else set()
            )
        if not matches:
            raise ValueError("saved supply does not correspond to the input particles")
        unmatched -= matches
    if unmatched:
        raise ValueError("saved supply contains particles absent from the input")


def _validate_structure_sources(payload: dict, case: Case, bindings: dict, feeds: set[str]) -> None:
    states = {row["id"]: row for row in payload["states"]}
    extra_records = payload["scientific_records"].values()
    unresolved = {
        target for target, value in case.structures.items() if isinstance(value, StructureReference)
    }
    recorded = {
        result["target"]
        for result in payload["quantity_results"].values()
        if result["quantity"] == "structure_identity" and result["status"] != "available"
    }
    if unresolved - recorded or unresolved & bindings.keys():
        raise ValueError("unresolved source structure must remain an explicit input gap")
    for nominal, binding in bindings.items():
        original, bound = parse_state_id(nominal), parse_state_id(binding["state"])
        if original is None or bound is None:
            raise ValueError("invalid input structure binding")
        item = states.get(bound.id, {})
        if nominal not in feeds and not saved_supply_structure_matches(
            original,
            binding["smiles"],
            bound,
            recorded_verification=bool(item) and _recorded_feed_graph_verification(item),
        ):
            raise ValueError("declared reaction structure contradicts its saved target")
        records = [
            *item.get("evidence", {}).get("records", ()),
            *item.get("evidence", {}).get("related_records", ()),
            *(record for record in extra_records if record.get("calculation_target") == bound.id),
        ]
        known = {calculation_record_reference(record): record for record in records}
        refs = set(binding.get("record_refs", ()))
        if refs - known.keys():
            raise ValueError("input structure refers to an absent or different source record")
        _validate_structure_policy(bound.id, refs, known, case.data_selection)


def _validate_structure_policy(
    target: str, refs: set[str], records: dict[str, dict], selection: DataSelection
) -> None:
    policy = selection.for_quantity("structure_identity", target)
    if policy is None or not refs:
        return
    for ref in refs:
        record = records[ref]
        if (
            policy.record is not None and policy.record not in {ref, record.get("record_id")}
        ) or not policy.allows(*_source_axes(record)):
            raise ValueError("input structure source contradicts the saved selection policy")


def _saved_input_smiles(case: Case, state: StateCandidate, inline_bindings: dict) -> str | None:
    mapped = case.structures.get(state.id)
    if isinstance(mapped, StructureReference):
        return None
    if mapped is not None or state.id not in inline_bindings:
        return mapped
    structure = state.structure or ""
    if not structure.startswith("smiles:"):
        raise ValueError("saved inline structure binding has no input SMILES")
    return structure.removeprefix("smiles:")


def _recorded_feed_graph_verification(state: dict) -> bool:
    claim = state["assessments"].get("consistency", {})
    return (
        claim.get("proposition") == "state_representation_consistency"
        and claim.get("verdict") == "pass"
        and VERIFIED_STRUCTURE_BASIS in claim.get("basis", ())
    )


def _validate_state_identity(state: dict) -> None:
    state_id = state.get("id")
    parsed = parse_state_id(state_id) if isinstance(state_id, str) else None
    if (
        parsed is None
        or parsed.composition != state.get("composition")
        or parsed.charge != state.get("charge")
        or asdict(parsed.state) != state.get("state")
        or parsed.phase != state.get("phase")
        or parsed.structure != state.get("structure")
        or parsed.identity_scope != state.get("identity_scope")
    ):
        raise ValueError(f"state identity contradicts ID: {state_id}")


def _validate_source_state_identities(payload: dict) -> None:
    for record in saved_source_records(payload):
        endpoints = (record["candidate"],) if "candidate" in record else record["states"]
        for endpoint in endpoints:
            _validate_state_identity(endpoint)


def _validate_identities(payload: dict) -> None:
    states = {item["id"]: item for item in payload["states"]}
    if len(states) != len(payload["states"]):
        raise ValueError("duplicate state IDs")
    _validate_source_state_identities(payload)
    for state in states.values():
        _validate_state_identity(state)
        _validate_complete_membership(state)
        if state["structure"] and state["evidence"]["match"] == "exact":
            for record in state["evidence"].get("records", []):
                if record["candidate"]["id"] != state["id"]:
                    _validate_molecular_state_identity(
                        record, state["id"], payload["metadata"]["molecular_source_bindings"]
                    )
    definitions = _saved_model_state_definitions(payload)
    _validate_verified_state_aliases(
        payload["metadata"].get("verified_state_aliases", {}), states, definitions
    )
    identifiers = set()
    numerical_targets: list[tuple[str, str]] = []

    for item in payload["reactions"]:
        if item["id"] in identifiers:
            raise ValueError(f"duplicate reaction ID: {item['id']}")
        identifiers.add(item["id"])
        reaction = _saved_candidate(item)
        if reaction.equation != item["equation"] or reaction_id(reaction.key) != item["id"]:
            raise ValueError(f"reaction identity contradicts equation or ID: {item['id']}")
        if any(term.species not in states for term in (*reaction.reactants, *reaction.products)):
            raise ValueError(f"reaction refers to an absent state: {item['id']}")
        _validate_level_classification(reaction)
        numerical_targets.extend(_saved_numerical_targets(reaction, item["evidence"]))
    validate_numerical_targets(numerical_targets)
    _validate_reaction_aliases(payload, states)
    _validate_event_overlaps(payload)


def _validate_event_overlaps(payload: dict) -> None:
    expected_overlaps = unresolved_event_groups(
        _saved_candidate(row) for row in payload["reactions"]
    )

    def comparable(rows: list[dict]) -> list[dict]:
        return [
            {key: value for key, value in group.items() if key != "next_action"} for group in rows
        ]

    if comparable(payload["metadata"].get("event_overlap_unresolved", [])) != comparable(
        expected_overlaps
    ):
        raise ValueError("unresolved event alternatives contradict the retained reactions")


def _validate_reaction_aliases(payload: dict, states: dict[str, dict]) -> None:
    """Retain original declaration IDs only through established participant/event proofs."""
    aliases = payload["metadata"].get("reaction_aliases", {})
    declarations = payload["metadata"].get("reaction_declarations", {})
    if declarations.keys() - aliases.keys():
        raise ValueError("reaction declaration lacks its retained event alias")
    if not aliases:
        return
    reactions = {row["id"]: _saved_candidate(row) for row in payload["reactions"]}
    particles = {}
    for identifier, row in states.items():
        particle = cast(StateCandidate, parse_state_id(identifier))
        particles[identifier] = replace(
            particle, classes=frozenset(row["classes"]), members=tuple(row.get("members", ()))
        )
    for nominal, target in aliases.items():
        if nominal in reactions or target not in reactions or target in aliases:
            raise ValueError("reaction alias must refer directly to one retained canonical event")
        reaction = reactions[target]
        saved = next(row for row in payload["reactions"] if row["id"] == target)
        verified = all(
            (claim := outcomes.assessment_by_proposition(saved["assessments"], proposition))
            is not None
            and claim[1]["verdict"] == "pass"
            for proposition in ("element_charge_conservation", "equation_consistency")
        )
        if nominal in declarations:
            _validate_reaction_declaration(
                declarations[nominal], nominal, reaction, payload, states, verified
            )
            continue
        for process in event_description_processes(reaction.process):
            original = replace(reaction, process=process)
            if reaction_id(original.key) == nominal and (
                (verified and retained_event_equivalence(original, reaction, particles))
                or canonical_event_reaction(original, particles).key == reaction.key
            ):
                break
        else:
            raise ValueError(f"reaction alias lacks a matching physical event: {nominal}")


def _validate_reaction_declaration(
    raw: dict,
    nominal: str,
    reaction: ReactionCandidate,
    payload: dict,
    states: dict[str, dict],
    verified: bool,
) -> None:
    declaration = ReactionDeclaration(_saved_candidate(raw["reaction"]), raw["state_aliases"])
    if declaration.reaction.id != nominal:
        raise ValueError("reaction declaration contradicts its original ID")
    for source, retained in declaration.state_aliases.items():
        if retained not in states or not _saved_participant_binding(
            payload, states, source, retained
        ):
            raise ValueError("reaction declaration lacks a proved participant binding")
    if not reaction_declaration_projects_to(declaration, reaction):
        raise ValueError(f"reaction alias lacks a matching physical event: {nominal}")
    # A cold-read graph witness retains the original check, rather than
    # establishing new graph identity from an arbitrary saved declaration.
    if not verified and any(
        item.get("kind") == "graph_edit"
        for item in transformation_witnesses(declaration.reaction.transformation)
    ):
        raise ValueError("reaction declaration lacks a verified graph event")


def _saved_participant_binding(
    payload: dict, states: dict[str, dict], source: str, target: str
) -> bool:
    """Use the existing input, state or record-local correspondence, never a formula guess."""
    metadata = payload["metadata"]
    if _same_saved_level(source, target):
        return True
    if metadata.get("verified_state_aliases", {}).get(source) == target:
        return True
    if _saved_input_participant_binding(payload, source, target):
        return True
    if saved_structure_alias_matches(
        source, target, allow_unverified=_recorded_feed_graph_verification(states[target])
    ):
        return True
    originals, _ = _quantity_source_index(payload)
    reports = _saved_calculation_reports(payload)
    for ref, record in originals.items():
        decisions = metadata["molecular_source_bindings"].get(ref, {})
        declared = _molecular_binding_sources(record, reports)
        possible = _saved_participant_identity_ids(record, source)
        if any(
            name in declared
            and decisions.get(name, {}).get("status") == "bound"
            and decisions[name].get("target") == target
            for name in possible
        ):
            return True
    return False


def _saved_participant_identity_ids(record: dict, source: str) -> set[str]:
    """Read this record's participant identity without exporting it to other records."""
    raw = (
        record.get("molecular_identity")
        if record.get("candidate", {}).get("id") == source
        else record.get("molecular_identities", {}).get(source)
    )
    nominal = parse_state_id(source)
    identity = read_molecular_identity(raw)
    explicit = (
        molecular_identity_state(nominal, identity, verify_graph=False)
        if nominal is not None and identity is not None
        else None
    )
    return {source, explicit.id} if explicit is not None else {source}


def _saved_input_participant_binding(payload: dict, source: str, target: str) -> bool:
    bindings = payload["metadata"].get("input_structure_bindings", {})
    if bindings.get(source, {}).get("state") == target:
        return True
    nominal = parse_state_id(source)
    if nominal is None or nominal.structure is not None:
        return False
    # Normalized input can already name the selected graph. Its unique,
    # explicit choice still owns a formula-only original's correspondence.
    choices = {
        binding["state"]
        for name, binding in bindings.items()
        if name in payload["input"]["structures"]
        and (bound := parse_state_id(binding["state"])) is not None
        and physical_state_key(nominal, {})[:-1] == physical_state_key(bound, {})[:-1]
    }
    return choices == {target}


def _saved_candidate(item: dict) -> ReactionCandidate:
    return ReactionCandidate(
        item["id"],
        tuple(Term(**term) for term in item["reactants"]),
        tuple(Term(**term) for term in item["products"]),
        item["family"],
        item["process"],
        item["origin"],
        item["generation_rule"],
        item["depth"],
        item["third_body"],
        item["surface"],
        stabilization=item["stabilization"],
        transformation=item.get("transformation", {}),
    )


def _validate_complete_membership(state: dict) -> None:
    if not (record_ref := state.get("complete_membership_record")):
        return
    if (
        state["state"]["scope"] not in {"group", "term"}
        or not state.get("members")
        or state["evidence"]["match"] != "exact"
        or not any(
            record.get("record_ref") == record_ref
            and calculation_record_reference(record) == record_ref
            and "state_membership_complete" in record.get("review_scope", ())
            and len(record.get("members", ())) == len(state["members"])
            for record in state["evidence"].get("records", ())
        )
    ):
        raise ValueError(f"complete membership declaration is absent: {state['id']}")


def _saved_model_state_definitions(payload: dict) -> tuple[StateCandidate, ...]:
    """Restore explicit model definitions, independently of scientific support."""
    definitions = {}
    for row in payload["metadata"].get("model_state_definitions", ()):
        _validate_state_identity(row)
        state = cast(StateCandidate, parse_state_id(row["id"]))
        if state.id != row["id"] or state.id in definitions:
            raise ValueError("invalid or duplicate model state definition")
        definitions[state.id] = replace(
            state,
            classes=frozenset(row["classes"]),
            origin=row["origin"],
            depth=row["depth"],
            introduced_by=tuple(row["introduced_by"]),
            members=tuple(row["members"]),
        )
    return tuple(definitions[key] for key in sorted(definitions))


def _validate_verified_state_aliases(
    aliases: dict[str, str], states: dict[str, dict], definitions: tuple[StateCandidate, ...]
) -> None:
    defined_keys = {physical_state_key(state, {}) for state in definitions}
    for nominal_id, target_id in aliases.items():
        nominal = parse_state_id(nominal_id)
        target = parse_state_id(target_id)
        if (
            nominal is None
            or nominal.id != nominal_id
            or nominal_id in states
            or target is None
            or target.id != target_id
            or target_id not in states
            or target_id in aliases
        ):
            raise ValueError(f"invalid saved state alias: {nominal_id}")
        if nominal.structure == target.structure and same_fully_assigned_level(nominal, target):
            # The complete assignment is its own comparison proof. This does
            # not assert a new graph equivalence or observational existence.
            continue
        if (
            nominal.structure is not None
            or nominal.identity_scope != "state"
            or nominal.state.scope not in {"level", "term"}
            or physical_state_key(nominal, {})[:-1] != physical_state_key(target, {})[:-1]
            or not (target.structure or "").startswith("smiles:")
            or declares_nuclides(target)
        ):
            raise ValueError(f"invalid saved state alias: {nominal_id}")
        evidence = states[target_id]["evidence"]
        if evidence["match"] != "exact" or not any(
            (
                record.get("candidate", {}).get("id") == nominal_id
                or _same_saved_level(record.get("candidate", {}).get("id", ""), nominal_id)
            )
            and record.get("origin") == "registry"
            and record.get("molecular_identity")
            and record.get("tier") in REVIEWED_TIERS
            and record.get("status") not in {"rejected", "conflicting"}
            and review_scope_covers(record.get("review_scope", ()), "state_existence")
            and (
                record["candidate_scope"] == "nominate"
                or physical_state_key(nominal, {}) in defined_keys
            )
            and record.get("existence") == "confirmed"
            and record.get("existence_source")
            for record in evidence.get("records", ())
        ):
            raise ValueError(f"saved state alias lacks reviewed identity evidence: {nominal_id}")


def _validate_level_classification(reaction: ReactionCandidate) -> None:
    declaration = reaction.transformation.get("process_classification")
    if declaration is None:
        return
    participants = {
        term.species: state
        for term in (*reaction.reactants, *reaction.products)
        if (state := parse_state_id(term.species)) is not None
    }
    if heavy_level_classification(reaction, participants) != declaration:
        raise ValueError(f"saved level classification contradicts reaction: {reaction.id}")


def _saved_numerical_targets(reaction: ReactionCandidate, evidence: dict) -> list[tuple[str, str]]:
    offered = [
        (dataset, reaction, reaction.equation_key, reaction)
        for dataset in evidence.get("overlay_datasets", [])
    ]
    aliases = _saved_structure_aliases(evidence, "structure_aliases", reaction.id)
    observable_aliases = _saved_structure_aliases(
        evidence, "observable_structure_aliases", reaction.id
    )
    for record in evidence.get("observable_records", ()):
        _, _, event = _saved_reaction_target(record, reaction, observable_aliases)
        if event.key[:5] != reaction.key[:5]:
            raise ValueError(
                f"saved observable record contradicts its physical target: {record['id']}"
            )
        normalized_reaction_energy_properties(record)
    for name in ("records", "related_records"):
        for record in evidence.get(name, []):
            target, equation, event = _saved_reaction_target(record, reaction, aliases)
            if name == "records" and event.key[:5] != reaction.key[:5]:
                raise ValueError(
                    f"saved reaction record contradicts its physical target: {record['id']}"
                )
            offered.extend(
                (dataset, target, equation, event) for dataset in record.get("datasets", [])
            )
    return [
        _saved_dataset_target(dataset, target, equation, aliases, event)
        for dataset, target, equation, event in offered
    ]


def _saved_structure_aliases(evidence: dict, key: str, reaction_id: str) -> dict[str, str]:
    aliases = evidence.get(key, {})
    if not isinstance(aliases, dict) or any(
        not isinstance(source, str)
        or not isinstance(target, str)
        or source == target
        or target in aliases
        or not saved_structure_alias_matches(source, target)
        for source, target in aliases.items()
    ):
        raise ValueError(f"invalid saved structure alias for reaction: {reaction_id}")
    return aliases


def _saved_dataset_target(
    dataset: dict,
    target: ReactionCandidate,
    equation: EquationKey,
    aliases: dict[str, str],
    event: ReactionCandidate,
) -> tuple[str, str]:
    if not isinstance(dataset, dict) or not isinstance(dataset.get("id"), str):
        raise ValueError("saved numerical evidence requires a dataset ID")
    canonical = reaction_id(target.key)
    declared = dataset.get("reaction_target")
    if (declared is not None and declared != canonical) or not reaction_declaration_matches(
        normalized_dataset_target(dataset.get("declared_target", {})), target
    ):
        raise ValueError(f"saved numerical dataset contradicts physical target: {dataset['id']}")
    key = (*event.key[:5], *physical_equation_key(equation, aliases)[2:])
    return dataset["id"], reaction_id(key)


def _saved_reaction_target(
    record: dict, enclosing: ReactionCandidate, aliases: dict[str, str]
) -> tuple[ReactionCandidate, EquationKey, ReactionCandidate]:
    third_body, surface, reactants, products = record["equation_key"]
    validate_stoichiometric_terms(reactants)
    validate_stoichiometric_terms(products)
    target = ReactionCandidate(
        "",
        tuple(Term(*term) for term in reactants),
        tuple(Term(*term) for term in products),
        record.get("family") or reaction_family((third_body, surface, reactants, products)),
        record["process"],
        "attested_only",
        "saved evidence target",
        0,
        third_body,
        surface,
        stabilization=record.get("stabilization"),
        transformation=record.get("transformation", {}),
    )
    declarations = record.get("molecular_identities", {})
    participants = {term.species for term in (*target.reactants, *target.products)}
    if not isinstance(declarations, dict) or (
        declarations and (record.get("origin") != "registry" or declarations.keys() - participants)
    ):
        raise ValueError(f"invalid saved molecular identity targets: {record['id']}")
    identities = {
        name: identity
        for name, declaration in declarations.items()
        if (identity := read_molecular_identity(declaration)) is not None
    }
    equation = molecular_equation(
        target.equation_key, identities, enclosing.equation_key, saved_aliases=aliases
    )
    if target.family != enclosing.family or physical_equation_key(
        equation, aliases
    ) != physical_equation_key(enclosing.equation_key, aliases):
        raise ValueError(f"saved reaction record contradicts its physical target: {record['id']}")
    # Raw source and dataset targets remain declarative. Only the used event
    # is projected through the already validated saved state correspondence.
    retained = {
        state_reference_id(term.species, aliases): term.species
        for term in (*enclosing.reactants, *enclosing.products)
    }
    equation = bind_equation_key(physical_equation_key(equation, aliases), retained)
    bound = dict(aliases)
    for side, projected in zip(target.equation_key[2:], equation[2:], strict=True):
        available = {name for name, _ in projected}
        for name, _ in side:
            if name in available:
                continue
            source = cast(StateCandidate, parse_state_id(name))
            explicit = (
                molecular_identity_state(source, identities[name], verify_graph=False)
                if name in identities
                else source
            )
            if explicit is not None:
                representative = retained.get(state_reference_id(explicit.id, aliases))
                if representative is not None and representative in available:
                    bound[name] = representative
    event = replace(
        target,
        reactants=tuple(Term(*term) for term in equation[2]),
        products=tuple(Term(*term) for term in equation[3]),
        transformation=bind_transformation_states(target.transformation, bound),
    )
    particles = {
        term.species: cast(StateCandidate, parse_state_id(term.species))
        for term in (*event.reactants, *event.products)
    }
    if retained_event_equivalence(event, enclosing, particles):
        event = replace(event, process=enclosing.process)
    else:
        event = canonical_event_reaction(event, particles)
    return target, equation, event


def _validate_molecular_state_identity(
    record: dict, target: str, source_bindings: dict[str, dict[str, dict]]
) -> None:
    if (ref := calculation_record_reference(record)) in source_bindings:
        if not any(
            (
                decision.get("target") == target
                or _same_saved_level(decision.get("target", ""), target)
            )
            and decision["status"] == "bound"
            for decision in source_bindings[ref].values()
        ):
            raise ValueError(f"invalid saved molecular state identity: {target}")
        return
    source = record["candidate"]["id"]
    if _same_saved_level(source, target):
        return
    identity = read_molecular_identity(record.get("molecular_identity"))
    if identity is None and saved_structure_alias_matches(source, target, allow_unverified=False):
        return
    nominal = parse_state_id(source)
    explicit = (
        molecular_identity_state(nominal, identity, verify_graph=False)
        if nominal is not None and identity is not None
        else None
    )
    if (
        record.get("origin") != "registry"
        or explicit is None
        or not saved_structure_alias_matches(explicit.id, target, allow_unverified=False)
    ):
        raise ValueError(f"invalid saved molecular state identity: {target}")


def _same_saved_level(first_id: str, second_id: str) -> bool:
    first, second = parse_state_id(first_id), parse_state_id(second_id)
    return (
        first is not None
        and second is not None
        and first.structure == second.structure
        and same_fully_assigned_level(first, second)
    )


def _saved_molecular_source_bindings(
    payload: dict, originals: dict[str, dict], reports: dict[str, str]
) -> dict[str, dict[str, dict]]:
    """Check complete, record-local graph decisions before replaying source choice.

    Without the graph engine, the saved decision is retained only for its exact
    scientific record and declared explicit identity. Missing decisions are not
    negative matches. This does not newly establish graph equivalence offline.
    """
    decisions = payload["metadata"]["molecular_source_bindings"]
    targets = _saved_query_states(payload)
    axes = {physical_state_key(state, {})[:-1] for state in targets.values()}
    sources = {
        ref: declared
        for ref, record in originals.items()
        if (
            declared := {
                source: state
                for source, state in _molecular_binding_sources(record, reports).items()
                if physical_state_key(state, {})[:-1] in axes
            }
        )
    }
    if decisions.keys() != sources.keys():
        raise ValueError("molecular source bindings do not cover the archived molecular records")
    result = {}
    for ref, declared in sources.items():
        saved = decisions[ref]
        if saved.keys() != declared.keys():
            raise ValueError(
                "molecular source bindings omit or change a declared explicit identity"
            )
        for source_id, decision in saved.items():
            _validate_molecular_source_binding(declared[source_id], decision, targets)
        result[ref] = {source: dict(decision) for source, decision in saved.items()}
    return result


def _saved_query_states(payload: dict) -> dict[str, StateCandidate]:
    target_ids = {row["id"] for row in payload["states"]} | set(
        payload["metadata"].get("calculation_reference_state_ids", ())
    )
    target_ids.update(
        state.id
        for result in payload["quantity_results"].values()
        for name in (result["request"]["target"], result["request"].get("related_state"))
        if isinstance(name, str) and (state := parse_state_id(name)) is not None
    )
    return {name: cast(StateCandidate, parse_state_id(name)) for name in target_ids}


def _saved_charge_pair_correspondences(
    payload: dict, originals: dict[str, dict]
) -> dict[str, dict]:
    """Preserve the producer's physical charge-pair scope without source approval."""
    from reactgen.energy import charge_pair_correspondences
    from reactgen.structure import StructureUnavailable, _chem

    expected = charge_pair_correspondences(_saved_charge_pair_states(payload, originals))
    saved = payload["metadata"]["charge_pair_correspondences"]
    if saved.keys() != expected.keys():
        raise ValueError("charge pair correspondences do not cover the saved physical scope")
    result = {}
    for key, correspondence in saved.items():
        wanted = expected[key]
        if correspondence["request"] != wanted["request"]:
            raise ValueError("charge pair correspondence changes its physical request")
        declared, actual = correspondence["correspondence"], wanted["correspondence"]
        if declared != "unresolved" and declared != actual:
            if actual != "unresolved":
                raise ValueError("charge pair correspondence contradicts its physical endpoints")
            try:
                _chem()
            except StructureUnavailable:
                pass  # Retain a previously checked graph when that optional engine is absent.
            else:
                raise ValueError("charge pair correspondence contradicts its physical endpoints")
        result[key] = {"request": dict(correspondence["request"]), "correspondence": declared}
    return result


def _saved_charge_pair_states(
    payload: dict, originals: dict[str, dict]
) -> dict[str, StateCandidate]:
    from reactgen.energy import charge_pair_source_quantities, charge_pair_source_states

    records = tuple(saved_scientific_record(record) for record in originals.values())
    states = charge_pair_source_states(
        _saved_query_states(payload),
        (record for record in records if isinstance(record, StateRecord)),
        charge_pair_source_quantities(payload["quantity_results"].values()),
    )
    declarations = (
        *(cast(StateCandidate, parse_state_id(row["id"])) for row in payload["states"]),
        *_saved_model_state_definitions(payload),
    )
    model, _ = ground_role_context(
        states,
        declarations,
        records,
        source_bindings=payload["metadata"]["molecular_source_bindings"],
        state_aliases=payload["metadata"].get("verified_state_aliases", {}),
    )
    return model


def _molecular_binding_sources(record: dict, reports: dict[str, str]) -> dict[str, StateCandidate]:
    result = {
        state.id: state
        for state in calculation_target_states(_saved_quantity_record(record, reports))
        if (state.structure or "").startswith("smiles:")
    }
    if "candidate" in record:
        candidate = cast(StateCandidate, parse_state_id(record["candidate"]["id"]))
        result.update(
            {
                state.id: state
                for prop in record.get("properties", {}).values()
                if isinstance(prop.get("related_state"), str)
                and (state := parse_state_id(prop["related_state"])) is not None
                and (state.structure or "").startswith("smiles:")
            }
        )
        raw = record.get("molecular_identity")
        if raw is None:
            if (candidate.structure or "").startswith("smiles:"):
                result[candidate.id] = candidate
            return result
        if record.get("origin") != "registry":
            raise ValueError("molecular source bindings require a Registry molecular identity")
        identity = read_molecular_identity(raw)
        explicit = (
            molecular_identity_state(candidate, identity, verify_graph=False)
            if identity is not None
            else None
        )
        if explicit is None:
            raise ValueError("molecular source binding has no declared state identity")
        result[explicit.id] = explicit
        return result
    if record.get("molecular_identities") and record.get("origin") != "registry":
        raise ValueError("molecular source bindings require a Registry molecular identity")
    states = {row["id"]: parse_state_id(row["id"]) for row in record["states"]}
    result.update(
        {
            state.id: state
            for state in states.values()
            if state is not None and (state.structure or "").startswith("smiles:")
        }
    )
    for name, raw in record.get("molecular_identities", {}).items():
        identity = read_molecular_identity(raw)
        nominal = states.get(name)
        explicit = (
            molecular_identity_state(nominal, identity, verify_graph=False)
            if nominal is not None and identity is not None
            else None
        )
        if explicit is None:
            raise ValueError("molecular source binding has no declared participant identity")
        result[explicit.id] = explicit
    return result


def _validate_molecular_source_binding(
    source: StateCandidate, decision: dict, targets: dict[str, StateCandidate]
) -> None:
    if decision["status"] == "unresolved":
        # More capable readers preserve the producer's unavailable graph result.
        # A new physical comparison belongs to a new analysis, not archive IO.
        return
    if decision["status"] == "unbound":
        if any(
            _molecular_binding_matches(source, state, allow_unverified=False)
            for state in targets.values()
        ):
            raise ValueError("molecular source binding omits an applicable molecular source")
        return
    target = decision["target"]
    if target not in targets or not _molecular_binding_matches(
        source, targets[target], allow_unverified=True
    ):
        raise ValueError("molecular source binding contradicts its physical molecular identity")


def _molecular_binding_matches(
    source: StateCandidate, target: StateCandidate, *, allow_unverified: bool
) -> bool:
    if not (
        physical_state_key(source, {})[:-1] == physical_state_key(target, {})[:-1]
        and (source.structure or "").startswith("smiles:")
        and (target.structure or "").startswith("smiles:")
        and mass_inventory(source) is not None
        and mass_inventory(source) == mass_inventory(target)
    ):
        return False
    for state in (source, target):
        consistency = assess_state_consistency(state)
        if consistency.verdict == "fail" or (
            consistency.verdict != "pass" and not allow_unverified
        ):
            return False
    return source.id == target.id or saved_structure_alias_matches(
        source.id, target.id, allow_unverified=allow_unverified
    )
