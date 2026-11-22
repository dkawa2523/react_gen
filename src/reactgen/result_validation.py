"""Validate current saved identities, scientific references and numerical meaning.

This boundary checks archived records and existing calculations. It neither
renders views nor runs acquisition, analysis or a scientific engine.
"""

from __future__ import annotations

import hashlib
from dataclasses import asdict, replace
from functools import lru_cache
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from reactgen import outcomes, yamlio
from reactgen.balance import declares_nuclides
from reactgen.calculation_checks import checked_quantities
from reactgen.calculation_originals import archived_document
from reactgen.case import Case, Conditions
from reactgen.chemistry import parse_state_id, reaction_declaration_matches, reaction_family
from reactgen.data_requests import DataRequest, bind_request_conditions, source_quantity
from reactgen.evidence import (
    _checked_endpoint_record,
    _state_matches,
    molecular_equation,
    reaction_record_candidate,
)
from reactgen.model import (
    GROUP_ENERGY_LOWER,
    GROUP_ENERGY_UPPER,
    VERIFIED_STRUCTURE_BASIS,
    EquationKey,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    Term,
    reaction_id,
    reaction_scope_processes,
    validate_stoichiometric_terms,
)
from reactgen.numeric import (
    dataset_applicability,
    dataset_declaration_assessment,
    inline_scalar_value,
    known_applicability_value,
    parent_qualification,
)
from reactgen.pathway import (
    analyze_pathways,
    validate_saved_pathway_graph,
)
from reactgen.presentation import (
    CalculationRecordIndex,
    calculation_record_index,
    calculation_source,
)
from reactgen.process import heavy_level_classification
from reactgen.qualification import request_reference_matches
from reactgen.records import (
    COLLISION_PROPERTY_UNITS,
    REVIEWED_TIERS,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    _is_sha256,
    calculation_record_reference,
    collision_point_value,
    normalized_dataset,
    normalized_dataset_target,
    normalized_property,
    normalized_reaction_energy_properties,
    normalized_reaction_record,
    normalized_source,
    normalized_state_record,
    property_has_point_qualifier,
    property_usable_for,
    review_scope_covers,
    scientific_datasets_equivalent,
    scientific_method,
    validate_numerical_targets,
)
from reactgen.registry import molecular_identity_state, read_molecular_identity
from reactgen.result_data import (
    finite_values,
    summary,
    validate_assessments,
    validate_quantity_results,
    validate_requirement,
)
from reactgen.selection import REACTION_RECORD_QUANTITIES, DataSelection
from reactgen.structure import (
    StructureReference,
    physical_equation_key,
    saved_structure_alias_matches,
    saved_supply_structure_matches,
)
from reactgen.units import energy_eV, numerical_unit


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
    _validate_data_uses(payload, case.data_selection)
    validate_assessments(payload)
    validate_quantity_results(payload)
    _validate_calculations(payload)
    _validate_calculation_references(payload, case.data_selection)
    _validate_quantity_sources(payload)
    _validate_collision_property_references(payload["states"])
    _validate_pathways(payload)
    _validate_delivery_graph(payload)
    outcomes.validate_labels(payload["states"], payload["reactions"])
    if "coverage" not in payload["summary"]:
        raise ValueError("current result requires coverage counts")
    if payload["summary"] != summary(payload["states"], payload["reactions"]):
        raise ValueError("summary contradicts canonical candidates")
    if payload["metadata"]["generation"]["complete"] != all(
        payload["metadata"]["generation"]["completion"].values()
    ):
        raise ValueError("generation completion contradicts its scopes")


def _validate_screening_results(payload: dict, case: Case) -> None:
    """Check mandatory and requested propositions against the normalized input scope."""
    layers = set(case.screening.layers)
    expected_states = {"consistency"} | (layers & {"state", "thermochemistry"})
    for state in payload["states"]:
        claims = set(state["assessments"])
        if "state" in layers:
            claims.discard("electron_binding")
        if claims != expected_states:
            raise ValueError(f"state assessments contradict input.screening: {state['id']}")
    expected_reactions = {"conservation", "consistency"} | layers
    for reaction in payload["reactions"]:
        claims = set(reaction["assessments"])
        if "energy" in layers:
            claims.discard("energy_comparison")

        if claims != expected_reactions:
            raise ValueError(f"reaction assessments contradict input.screening: {reaction['id']}")
        classification = reaction.get("transformation", {}).get("process_classification")
        processes = reaction_scope_processes(
            reaction["process"], classification, reaction.get("transformation")
        )
        if not any(case.screening.includes(reaction["family"], process) for process in processes):
            raise ValueError(f"saved reaction is outside input.screening: {reaction['id']}")


def _validate_collision_property_references(states: list[dict]) -> None:
    for state in states:
        if not (quantities := state.get("collision_properties")):
            continue
        candidate = parse_state_id(state["id"])
        if candidate is None:
            raise ValueError("collision property has no recognized state")
        evidence = state["evidence"]
        records = {
            (item["record_id"], item["record_ref"]): item["properties"]
            for item in evidence["records"]
            if "record_ref" in item
            and evidence["match"] == "exact"
            and item["status"] not in {"rejected", "conflicting"}
        }
        for quantity, result in quantities.items():
            points = [
                records.get((link["record_id"], link["record_ref"]), {}).get(quantity, {})
                for link in result["records"]
            ]
            values = {
                collision_point_value(
                    normalized_property(point, quantity=quantity), quantity, candidate
                )
                for point in points
            }
            if result["unit"] != COLLISION_PROPERTY_UNITS[quantity] or None in values:
                raise ValueError(f"collision property has no qualified source value: {quantity}")
            expected = next(iter(values)) if len(values) == 1 else None
            status = "qualified" if expected is not None else "conflict"
            if (result["value"], result["status"]) != (expected, status):
                raise ValueError(f"collision property contradicts its declared records: {quantity}")


def _validate_numerical_requirements(record: dict, label: str) -> None:
    if not record.get("scope", "").strip() or "requirements" not in record:
        raise ValueError(f"numerical responsibility is missing: {label}")
    for requirement in record["requirements"]:
        validate_requirement(requirement)


def _validate_calculations(payload: dict) -> None:
    """Check calculated result invariants without reopening sources."""

    for reaction in payload["reactions"]:
        calculations = reaction.get("thermochemical_calculations", {})

        _validate_group_bounds(calculations)
        for quantity, result in calculations.items():
            for requirement in result["requirements"]:
                validate_requirement(requirement)
            computed = result["status"] == "computed"
            if computed:
                if result["value"] is None or result["requirements"]:
                    raise ValueError(f"computed quantity contradicts its prerequisites: {quantity}")
            elif result["value"] is not None:
                raise ValueError(f"uncomputed quantity has a saved numerical value: {quantity}")


def _validate_group_bounds(calculations: dict) -> None:
    if not {GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER} & calculations.keys():
        return
    lower, upper = (calculations.get(key, {}) for key in (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER))
    if (
        any(row.get("status") != "computed" or row.get("unit") != "eV" for row in (lower, upper))
        or any(row.get("value") is None for row in (lower, upper))
        or lower["value"] > upper["value"]
        or calculations.get("state_energy_difference_eV", {}).get("status") == "computed"
    ):
        raise ValueError("invalid saved group endpoint energy interval")


def _validate_pathways(payload: dict) -> None:
    """Check the derived graph against its saved inputs and judgments."""

    saved = payload.get("pathways")
    if saved is None:
        raise ValueError("current result requires the saved pathway analysis")
    if saved["conditions"] != payload["input"]["conditions"]:
        raise ValueError("pathway conditions contradict the saved analysis input")
    if saved["seeds"] != payload["metadata"]["supply_state_ids"]:
        raise ValueError("pathway supply contradicts the saved analysis input")
    validate_saved_pathway_graph(payload["states"], payload["reactions"], saved)


def _validate_delivery_graph(payload: dict) -> None:
    delivery = payload.get("delivery")
    if delivery is None:
        return
    identifiers = set(delivery["reaction_ids"])
    graph = analyze_pathways(
        payload["states"],
        [row for row in payload["reactions"] if row["id"] in identifiers],
        conditions=payload["input"]["conditions"],
    )
    if set(graph["conditioned"]["reaction_layers"]) != identifiers:
        raise ValueError("delivery contains reactions unreachable within its saved reaction set")


def _validate_calculation_references(payload: dict, selection: DataSelection) -> None:
    for record_id, record in payload.get("scientific_records", {}).items():
        if "calculation_target" in record:
            _validate_calculation_state_record(record_id, record)
        elif not isinstance(record.get("id"), str):
            raise ValueError(f"invalid calculation reaction record: {record_id}")
    records = calculation_record_index(payload)
    reports = _saved_calculation_reports(payload)
    for subject in (*payload["states"], *payload["reactions"]):
        for assessment in subject["assessments"].values():
            for term in assessment.get("record_inputs", ()):
                _validate_assessment_record_input(records, term, selection, reports)
    collision_inputs = {
        f"conditions.collision_pairs[{index}].collision_energy_eV": pair
        for index, pair in enumerate(payload["input"]["conditions"].get("collision_pairs", ()))
    }
    for reaction in payload["reactions"]:
        _validate_reaction_calculation_inputs(
            reaction,
            records,
            collision_inputs,
            payload["input"]["conditions"],
            selection,
            reports,
        )


def _saved_calculation_reports(payload: dict) -> dict[str, dict]:
    reports = {}
    for digest, original in payload.get("calculation_reports", {}).items():
        if hashlib.sha256(original.encode("utf-8")).hexdigest() != digest:
            raise ValueError("saved calculation report checksum mismatch")
        reports[digest] = archived_document(original)
    return reports


def _quantity_source_index(payload: dict) -> tuple[dict[str, dict], set[str]]:
    records = list(payload.get("scientific_records", {}).values())
    datasets: set[str] = set()
    for row in (*payload["states"], *payload["reactions"]):
        evidence = row.get("evidence", {})
        for group in ("records", "related_records", "observable_records"):
            records.extend(evidence.get(group, ()))
        datasets.update(item["id"] for item in evidence.get("overlay_datasets", ()))
    for record in records:
        datasets.update(item["id"] for item in record.get("datasets", ()))
    return {calculation_record_reference(record): record for record in records}, datasets


def _validate_quantity_sources(payload: dict) -> None:
    """Keep unresolved provenance and selected scalar uses valid after originals move."""
    originals, datasets = _quantity_source_index(payload)
    known = originals.keys() | datasets
    reports = _saved_calculation_reports(payload)
    normalized = {}

    calculation_records = calculation_record_index(payload)
    reactions = {row["id"]: row for row in payload["reactions"]}
    selection = DataSelection.from_document(payload["input"].get("data_selection", {}))
    conditions = Conditions.from_document(payload["input"]["conditions"])
    for result in payload.get("quantity_results", {}).values():
        if set(result["record_refs"]) - known:
            raise ValueError("quantity result refers to an absent scientific record")
        _validate_quantity_policy(result, selection)
        for reference in result.get("selected_record_refs", ()):
            raw = originals.get(reference)
            if raw is None:
                continue
            if "candidate" not in raw:
                _validate_selected_reaction_quantity(result, raw, reports, calculation_records)
                continue
            if reference not in normalized:
                normalized[reference] = _saved_quantity_record(raw, reports)
            record = normalized[reference]
            _validate_selected_state_quantity(result, record, raw)
        reaction = reactions.get(result["target"])
        _validate_quantity_datasets(
            result,
            reaction,
            selection,
            bind_request_conditions(DataRequest(**result["request"]), conditions),
        )
        _validate_requested_standard_calculation(
            result, reaction, conditions, selection, calculation_records, reports
        )


def _validate_quantity_policy(result: dict, selection: DataSelection) -> None:
    policy = selection.for_quantity(source_quantity(result["quantity"]), result["target"])
    if result.get("selection_policy", {}) != (policy.document() if policy else {}):
        raise ValueError("quantity contradicts its saved source policy")


def _validate_requested_standard_calculation(
    result: dict,
    reaction: dict | None,
    conditions: Conditions,
    selection: DataSelection,
    records: CalculationRecordIndex,
    reports: dict,
) -> None:
    if result.get("operation") != "direct_standard_reaction_quantity":
        return
    if reaction is None:
        raise ValueError("quantity calculation has no saved reaction target")
    conditions = bind_request_conditions(DataRequest(**result["request"]), conditions)
    _validate_standard_reaction_input(
        reaction,
        conditions.document(),
        result["quantity"],
        result,
        records,
        selection,
        reports,
        selected=True,
    )


def _validate_selected_reaction_quantity(
    result: dict, raw: dict, reports: dict, records: CalculationRecordIndex
) -> None:
    quantity = result["quantity"]
    if quantity not in REACTION_RECORD_QUANTITIES or quantity not in raw.get(
        "energy_properties", {}
    ):
        return  # A derived quantity's inputs are validated with its calculation.
    record = _saved_quantity_record(raw | {"datasets": []}, reports)
    if not isinstance(record, ReactionRecord):
        raise ValueError("quantity source does not identify a reaction")
    prop = record.energy_properties[quantity]
    target = result["target"]
    term = {
        "target": target,
        "quantity": quantity,
        "record_id": record.id,
        "record_ref": calculation_record_reference(raw),
        "numerical_use": result.get("numerical_use", "reviewed"),
    }
    if reaction_record_candidate(record).id != target and calculation_source(records, term) is None:
        raise ValueError("quantity source describes a different reaction")
    selected = DataSelection.from_document(
        {"targets": {target: {quantity: result.get("selection_policy", {})}}}
    )
    _validate_quantity_use(
        record,
        quantity,
        term,
        selected,
        target,
        selected=True,
    )
    if (
        prop.value is None
        or result.get("value") != energy_eV(prop.value, prop.unit)
        or result.get("unit") != "eV"
        or result.get("conditions", {})
        != (asdict(prop.reaction_conditions) if isinstance(prop, ReactionObservable) else {})
        or result["request"].get("definition") not in {None, prop.definition}
    ):
        raise ValueError(
            "quantity contradicts its selected reaction value, definition or reference"
        )


def _validate_quantity_datasets(
    result: dict, reaction: dict | None, selection: DataSelection, conditions: Conditions
) -> None:
    if "dataset_id" not in result:
        return
    if reaction is None:
        raise ValueError("numerical quantity has no saved reaction target")
    use = result | {
        "status": "coefficient" if result["status"] == "available" else result["status"]
    }
    if "datasets" not in use:
        _validate_native_quantity_result(result, reaction, conditions)
        return
    offered = _evidence_datasets(reaction)
    definition = result["request"].get("definition")
    if definition is not None:
        offered = {
            name: [record for record in group if record.get("observable") == definition]
            for name, group in offered.items()
        }
        offered = {name: group for name, group in offered.items() if group}
    _validate_numerical_evaluations(use, offered, reaction, conditions)
    assessed = {item["dataset_id"]: item for item in use["datasets"]}
    if len(assessed) != len(use["datasets"]):
        raise ValueError("quantity has duplicate dataset evaluations")
    _validate_data_selection(
        use,
        assessed,
        reaction["id"],
    )
    _validate_selected_evidence(reaction["id"], use, assessed, offered, selection)
    expected_refs = [use["dataset_id"]] if use["status"] == "coefficient" else []
    if result.get("selected_record_refs", []) != expected_refs:
        raise ValueError("quantity selected records contradict its dataset selection")
    _validate_saved_inline_scalar(use, offered, reaction, result["request"].get("conditions", {}))


def _validate_native_quantity_result(result: dict, reaction: dict, conditions: Conditions) -> None:
    native = result | {"status": "valid" if result["status"] == "available" else result["status"]}
    _validate_native_quantity(native)
    if result["status"] != "available":
        return
    offered = _evidence_datasets(reaction)
    records = offered.get(result["dataset_id"], [])
    if not records or any(
        not scientific_datasets_equivalent(record, records[0]) for record in records
    ):
        raise ValueError("native quantity has missing or conflicting selected evidence")
    raw = records[0]
    _validate_saved_dataset_assessment(native, raw, reaction, conditions)
    if (
        result.get("selected_record_refs") != [result["dataset_id"]]
        or result["quantity"] != raw["kind"]
        or result["kind"] != raw["kind"]
        or result["observable"] != raw.get("observable")
        or result["request"].get("definition") not in {None, raw.get("observable")}
    ):
        raise ValueError("native quantity contradicts its selected source or definition")
    unit = numerical_unit(raw.get("unit"), raw["kind"], raw.get("reaction_order"))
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
            result | {"status": "coefficient"},
            offered,
            reaction,
            result["request"].get("conditions", {}),
        )


def _validate_saved_inline_scalar(
    use: dict, offered: dict[str, list[dict]], reaction: dict, conditions: dict
) -> None:
    if use["status"] != "coefficient":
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


def _validate_selected_state_quantity(
    result: dict, record: StateRecord | ReactionRecord, raw: dict
) -> None:
    request = result["request"]
    quantity, target = request["quantity"], request["target"]
    if not isinstance(record, StateRecord) or quantity not in record.properties:
        return
    state = parse_state_id(target)
    if state is None:
        raise ValueError("quantity source does not describe the requested state")
    if not _state_matches(state, record, exact=True):
        # Saved graph bindings remain inspectable without a native structure
        # engine. This validates the original local identity, not a new alias.
        _validate_molecular_state_identity(raw, target)
    policy = result.get("selection_policy", {})
    selected = DataSelection.from_document({"targets": {target: {quantity: policy}}})
    term = {
        "record_id": record.record_id or record.id,
        "record_ref": calculation_record_reference(record),
        "numerical_use": result.get("numerical_use", "reviewed"),
    }
    _validate_quantity_use(record, quantity, term, selected, target, selected=True)
    prop = record.properties[quantity]
    expected = (
        collision_point_value(prop, quantity, state)
        if quantity in COLLISION_PROPERTY_UNITS
        else energy_eV(prop.value, prop.unit)
        if prop.value is not None
        else None
    )
    if expected != result.get("value"):
        raise ValueError("quantity value contradicts its selected scientific record")
    unit = COLLISION_PROPERTY_UNITS.get(quantity, "eV")
    if result.get("unit") != unit:
        raise ValueError("quantity unit contradicts its physical definition")
    if request.get("definition") is not None and prop.definition != request["definition"]:
        raise ValueError("quantity source has a different physical definition")
    if quantity not in COLLISION_PROPERTY_UNITS:
        _validate_state_quantity_reference(result, prop)


def _validate_state_quantity_reference(result: dict, prop) -> None:
    request = DataRequest(**result["request"])
    conditions = asdict(prop.formation_reference) if prop.formation_reference is not None else {}
    if result.get("conditions", {}) != conditions or not request_reference_matches(request, prop):
        raise ValueError("quantity reference contradicts its selected source or requested point")


def _saved_quantity_record(record: dict, reports: dict[str, dict]) -> StateRecord | ReactionRecord:
    if "candidate" in record:
        candidate = parse_state_id(record["candidate"]["id"])
        if candidate is None:
            raise ValueError("saved calculation property has an invalid state")
        state_record = normalized_state_record(
            record, candidate, preserved_record_id=True, origin=record.get("origin", "snapshot")
        )
        normalized: StateRecord | ReactionRecord = replace(
            state_record,
            molecular_identity=read_molecular_identity(record.get("molecular_identity")),
        )
    else:
        states = tuple(parse_state_id(item["id"]) for item in record["states"])
        if any(state is None for state in states):
            raise ValueError("saved calculation property has an invalid reaction state")
        third, surface, reactants, products = record["equation_key"]
        equation: EquationKey = (
            third,
            surface,
            tuple(map(tuple, reactants)),
            tuple(map(tuple, products)),
        )
        normalized = normalized_reaction_record(
            record | {"type": record["process"]},
            equation,
            tuple(state for state in states if state is not None),
            preserved_record_id=True,
            origin=record.get("origin", "snapshot"),
        )
    normalized = replace(normalized, calculation_asset_error=record.get("calculation_asset_error"))
    normalized = _checked_endpoint_record(normalized, reports)
    return replace(normalized, checked_quantities=checked_quantities(normalized, reports))


def _validate_quantity_use(
    record: StateRecord | ReactionRecord,
    quantity: str,
    term: dict,
    selection: DataSelection,
    target: str,
    *,
    selected: bool,
) -> None:
    policy = selection.for_quantity(quantity, target)
    checked = (
        policy is not None and policy.use == "checked_calculation"
        if selected
        else term.get("numerical_use") == "checked_calculation"
    )
    if not property_usable_for(record, quantity, allow_checked_calculation=checked):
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


def _validate_checked_calculation_inputs(
    result: dict,
    records: CalculationRecordIndex,
    selection: DataSelection,
    reports: dict[str, dict],
    *,
    selected: bool,
) -> None:
    if result.get("operation") == "direct_standard_reaction_quantity":
        return  # Its branch-specific validator also validates quantity use.
    for term in result.get("inputs", ()):
        if term.get("numerical_use") != "checked_calculation":
            continue
        saved = calculation_source(records, term)
        if saved is None:
            raise ValueError("checked calculation refers to an absent scientific record")
        record = _saved_quantity_record(saved, reports)
        target = (
            term["target"]
            if isinstance(record, StateRecord)
            else reaction_record_candidate(record).id
        )
        _validate_quantity_use(record, term["quantity"], term, selection, target, selected=selected)


def _validate_assessment_record_input(
    records: CalculationRecordIndex, term: dict, selection: DataSelection, reports: dict[str, dict]
) -> None:
    record = calculation_source(records, term)
    if record is None:
        raise ValueError("assessment refers to an absent scientific record, target or quantity")
    policy = selection.for_quantity(term["quantity"], term["target"])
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
        )


def _validate_calculation_state_record(record_id: str, record: dict) -> None:
    target, candidate = record["calculation_target"], record.get("candidate")
    if (
        not isinstance(record.get("record_id"), str)
        or not isinstance(target, str)
        or (not isinstance(candidate, dict))
    ):
        raise ValueError(f"invalid calculation state record: {record_id}")
    _validate_state_identity(candidate)
    if target != candidate["id"]:
        try:
            _validate_molecular_state_identity(record, target)
        except ValueError as error:
            raise ValueError(
                f"calculation state record contradicts its target: {record_id}"
            ) from error


def _validate_reaction_calculation_inputs(
    reaction: dict,
    records: CalculationRecordIndex,
    collision_inputs: dict[str, dict],
    conditions: dict,
    selection: DataSelection,
    reports: dict[str, dict],
) -> None:
    calculations = reaction["thermochemical_calculations"]
    reactants = {item["species"] for item in reaction["reactants"]}
    products = {item["species"] for item in reaction["products"]}
    dependencies: dict[str, set[str]] = {}
    alternative_dependencies: list[tuple[str, str]] = []
    for name, calculation in calculations.items():
        _validate_standard_reaction_input(
            reaction, conditions, name, calculation, records, selection, reports, selected=True
        )
        _validate_checked_calculation_inputs(
            calculation, records, selection, reports, selected=True
        )
        dependencies[name] = _calculation_dependencies(
            calculation, records, reactants, products, collision_inputs
        )
        for offer in calculation.get("alternatives", []):
            _validate_standard_reaction_input(
                reaction, conditions, name, offer, records, selection, reports, selected=False
            )
            _validate_checked_calculation_inputs(offer, records, selection, reports, selected=False)
            alternative_dependencies.extend(
                (name, dependency)
                for dependency in _calculation_dependencies(
                    offer, records, reactants, products, collision_inputs
                )
            )
    if any(references - calculations.keys() for references in dependencies.values()) or any(
        dependency not in calculations for _, dependency in alternative_dependencies
    ):
        raise ValueError("calculation refers to an absent upstream calculation")
    if any(dependencies.values()):
        try:
            TopologicalSorter(dependencies).prepare()
        except CycleError as error:
            raise ValueError("cyclic calculation references") from error
    # Each alternative consumes saved calculations. Separate alternatives
    # are not chosen together when following the inputs of one offer.
    for name, dependency in alternative_dependencies:
        if _depends_on(dependencies, dependency, name):
            raise ValueError("cyclic calculation references in an alternative")


def _validate_standard_reaction_input(
    reaction: dict,
    input_conditions: dict,
    name: str,
    result: dict,
    records: CalculationRecordIndex,
    selection: DataSelection,
    reports: dict[str, dict],
    *,
    selected: bool,
) -> None:
    if result.get("operation") != "direct_standard_reaction_quantity":
        return
    quantity = "delta_g_standard_eV" if name == "delta_g_eV" else name
    if quantity not in {"delta_h_standard_eV", "delta_g_standard_eV"}:
        raise ValueError("direct standard calculation has a different observable")
    inputs = result.get("inputs", ())
    if len(inputs) != 1 or inputs[0].get("quantity") != quantity:
        raise ValueError("direct standard calculation needs its one quantity record")
    term = inputs[0]
    record = calculation_source(records, term)
    if (
        record is None
        or term.get("coefficient") != 1.0
        or not any(
            calculation_record_reference(item) == term.get("record_ref")
            for item in reaction["evidence"].get("observable_records", ())
        )
        or record.get("process") != reaction.get("process")
        or record.get("stabilization") != reaction.get("stabilization")
    ):
        raise ValueError("direct standard calculation source contradicts its reaction branch")
    prop = normalized_reaction_energy_properties(record)[quantity]
    qualified_record = _saved_quantity_record(record, reports)
    _validate_quantity_use(
        qualified_record, quantity, term, selection, reaction["id"], selected=selected
    )
    if (
        record.get("status") in {"rejected", "conflicting"}
        or not isinstance(prop, ReactionObservable)
        or not isinstance(ref := prop.reaction_conditions, StandardReactionConditions)
        or quantity not in prop.review_scope
        or not property_has_point_qualifier(prop)
    ):
        raise ValueError("direct standard calculation source is not a qualified point")
    temperature_key, pressure_key = (
        ("delta_h_standard_temperature_K", "delta_h_standard_reference_pressure_Pa")
        if quantity == "delta_h_standard_eV"
        else ("temperature_K", "standard_pressure_Pa")
    )
    if (
        result.get("conditions")
        != {temperature_key: ref.temperature_K, pressure_key: ref.standard_pressure_Pa}
        or ref.temperature_K != input_conditions.get("gas_temperature_K")
        or input_conditions.get("thermochemistry_standard_pressure_Pa")
        not in {None, ref.standard_pressure_Pa}
        or prop.value is None
        or result.get("unit") != "eV"
        or result.get("value") != energy_eV(prop.value, prop.unit)
    ):
        raise ValueError("direct standard calculation contradicts source value or conditions")


def _calculation_dependencies(
    calculation: dict,
    records: CalculationRecordIndex,
    reactants: set[str],
    products: set[str],
    collision_inputs: dict[str, dict],
) -> set[str]:
    dependencies = set()
    for term in calculation.get("inputs", []):
        if "record_id" in term or "record_ref" in term:
            fields = ("target", "record_id", "quantity")
            if not all(isinstance(term.get(field), str) for field in fields):
                raise ValueError("calculation scientific record reference is invalid")
            resolved = (
                isinstance(term.get("record_ref"), str)
                and calculation_source(records, term) is not None
            )
            if not resolved:
                raise ValueError(
                    "calculation refers to an absent scientific record, target or quantity"
                )
        if "calculation" in term:
            dependencies.add(term["calculation"])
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
    return dependencies


def _depends_on(dependencies: dict[str, set[str]], start: str, target: str) -> bool:
    pending = [start]
    seen = set()
    while pending:
        name = pending.pop()
        if name == target:
            return True
        if name not in seen:
            seen.add(name)
            pending.extend(dependencies[name])
    return False


def _validate_data_uses(payload: dict, selection: DataSelection) -> None:
    conditions = Conditions.from_document(payload["input"]["conditions"])
    for reaction in payload["reactions"]:
        if (use := reaction.get("data_use")) is None:
            continue

        assessed = {item["dataset_id"]: item for item in use["datasets"]}
        if len(assessed) != len(use["datasets"]):
            raise ValueError(f"duplicate data_use dataset IDs: {reaction['id']}")
        offered = _evidence_datasets(reaction)
        _validate_numerical_evaluations(use, offered, reaction, conditions)
        disagreements = use.get("disagreements", [])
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
            for identifier in disagreements
        ):
            raise ValueError(f"data_use disagreement has no distinct dataset: {reaction['id']}")
        if not _data_use_status_valid(use, reaction):
            raise ValueError(f"data_use status contradicts value or requirements: {reaction['id']}")
        _validate_data_selection(
            use,
            assessed,
            reaction["id"],
        )
        _validate_selected_evidence(reaction["id"], use, assessed, offered, selection)


def _data_use_status_valid(use: dict, reaction: dict) -> bool:
    roles = {item["responsibility"] for item in use["requirements"]}
    needs_input, needs_transform = "user_inputs" in roles, "transforms" in roles
    unavailable, complete = not needs_input, not use["requirements"]
    return {
        "coefficient": complete and use["value"] is not None,
        "needs_input": needs_input,
        "needs_transform": not needs_input and needs_transform,
        "unavailable": unavailable and not needs_transform,
        "conflict": True,
        "not_applicable": not use.get("requirements")
        and use["dataset_id"] is None
        and reaction["assessments"].get("conservation", {}).get("verdict") == "fail",
    }[use["status"]]


def _evidence_datasets(reaction: dict) -> dict[str, list[dict]]:
    evidence = reaction["evidence"]
    offered = list(evidence.get("overlay_datasets", []))
    for record in evidence.get("records", []):
        offered.extend(record.get("datasets", []))
    by_id: dict[str, list[dict]] = {}
    for item in offered:
        if not isinstance(item, dict):
            raise ValueError(f"invalid numerical evidence records: {reaction['id']}")
        if isinstance(identifier := item.get("id"), str):
            if item.get("reaction_target") not in {
                None,
                reaction["id"],
            }:
                declaration = item.get("declared_target", {}).copy()
                if "reaction" in declaration:
                    declaration["reaction"] = reaction["equation"]
                if "reaction_id" in declaration:
                    declaration["reaction_id"] = reaction["id"]
                item = item | {"reaction_target": reaction["id"], "declared_target": declaration}
            by_id.setdefault(identifier, []).append(item)
    return by_id


def _validate_numerical_evaluations(
    use: dict, offered: dict[str, list[dict]], reaction: dict, conditions: Conditions
) -> None:
    """Validate native and coefficient-purpose results against their own declarations."""
    reaction_id = reaction["id"]
    _validate_numerical_requirements(use, reaction_id)
    if use["status"] == "coefficient" and use["requirements"]:
        raise ValueError(f"coefficient has unresolved saved prerequisites: {reaction_id}")
    for assessment in use["datasets"]:
        records = offered.get(assessment["dataset_id"], [])
        if not records:
            raise ValueError(f"native quantity has no offered record: {assessment['dataset_id']}")
        if not (assessment["status"] == "conflict" and assessment["kind"] is None):
            labels = {(item.get("kind"), item.get("observable")) for item in records}
            if (assessment["kind"], assessment["observable"]) not in labels:
                raise ValueError(
                    f"native quantity labels contradict evidence: {assessment['dataset_id']}"
                )
        _validate_numerical_requirements(assessment, assessment["dataset_id"])
        _validate_native_quantity(assessment)
        for record in records:
            _validate_saved_dataset_assessment(assessment, record, reaction, conditions)


def _validate_saved_dataset_assessment(
    assessment: dict, raw: dict, reaction: dict, conditions: Conditions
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
    parents: list[tuple[str, str] | None] = [
        (record["id"], record["status"])
        for record in reaction["evidence"].get("records", ())
        if any(item["id"] == dataset.id for item in record.get("datasets", ()))
    ]
    if any(item["id"] == dataset.id for item in reaction["evidence"].get("overlay_datasets", ())):
        parents.append(None)
    problem = parent_qualification(dataset, parents) or dataset_declaration_assessment(
        dataset, candidate
    )
    if problem is not None:
        raise ValueError(f"saved numerical quantity contradicts its declaration: {problem.reason}")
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
    if value is not None and (value < 0 or (kind == "sticking_coefficient" and value > 1)):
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
        raise ValueError(f"data_use selection has missing or conflicting evidence: {reaction_id}")
    if selected[0].get("kind") != use["kind"]:
        raise ValueError(f"data_use quantity contradicts selected evidence: {reaction_id}")
    if use["estimated"] != (selected[0].get("tier") == "estimated"):
        raise ValueError(
            f"data_use estimate annotation contradicts selected evidence: {reaction_id}"
        )
    policy = selection.for_quantity(use["kind"], reaction_id)
    if policy is not None:
        _validate_source_request(reaction_id, selected[0], offered, assessed, policy)


def _validate_source_request(reaction_id, selected, offered, assessed, policy) -> None:
    if policy.record is not None and policy.record != selected["id"]:
        raise ValueError(f"data_use selection contradicts requested record: {reaction_id}")
    axes = _source_axes(selected)
    if not policy.allows(*axes):
        raise ValueError(f"data_use selection contradicts only restrictions: {reaction_id}")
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
            raise ValueError(f"data_use selection contradicts source priority: {reaction_id}")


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
        raise ValueError(f"data_use selection has no applicable dataset assessment: {reaction_id}")
    if use["kind"] is None or not use["unit"]:
        raise ValueError(f"data_use selection is missing its quantity or unit: {reaction_id}")
    for name in ("value", "unit"):
        if use[name] != selected[name]:
            raise ValueError(f"data_use selection contradicts dataset {name}: {reaction_id}")
    if any(item not in use["requirements"] for item in selected["requirements"]):
        raise ValueError(f"coefficient use drops native quantity prerequisites: {reaction_id}")

    if use["status"] == "coefficient" and use["kind"] != "rate_coefficient":
        raise ValueError(f"data_use coefficient does not describe a reaction rate: {reaction_id}")
    if use["kind"] == "sticking_coefficient" and use["value"] is not None and use["value"] > 1:
        raise ValueError(f"data_use sticking probability exceeds one: {reaction_id}")


def _validate_unselected_payload(use: dict, reaction_id: str) -> None:
    if (
        any(use[name] is not None for name in ("kind", "value", "unit"))
        or use["estimated"]
        or use["status"] in {"coefficient", "needs_transform"}
    ):
        raise ValueError(f"data_use has a value or usable status without selection: {reaction_id}")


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
        case.data_selection.targets.keys()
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
    if any(item.candidate.id not in reaction_ids for item in case.reactions):
        raise ValueError("saved result is missing a requested reaction")
    normalized = case.document()

    if normalized != payload["input"]:
        raise ValueError("saved input is not normalized")
    _validate_supply_links(payload, case)
    if payload["input"]["limits"] != payload["metadata"]["generation"]["limits"]:
        raise ValueError("saved input limits contradict generation limits")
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
            or state.state.resolution != "resolved"
            or (
                target not in group_members
                and not (
                    state.state.kind == "ground"
                    and any(
                        candidate["phase"] == "gas"
                        and candidate["state"]["resolution"] == "resolved"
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
    extra_records = payload.get("scientific_records", {}).values()
    unresolved = {
        target for target, value in case.structures.items() if isinstance(value, StructureReference)
    }
    recorded = {
        gap["target"]
        for gap in payload["metadata"]["generation"].get("gaps", ())
        if gap["operation"] == "structure_source"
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
    ):
        raise ValueError(f"state identity contradicts ID: {state_id}")


def _validate_identities(payload: dict) -> None:
    states = {item["id"]: item for item in payload["states"]}
    if len(states) != len(payload["states"]):
        raise ValueError("duplicate state IDs")
    for state in states.values():
        _validate_state_identity(state)
        _validate_complete_membership(state)
        if state["structure"] and state["evidence"]["match"] == "exact":
            for record in state["evidence"].get("records", []):
                if record["candidate"]["id"] != state["id"]:
                    _validate_molecular_state_identity(record, state["id"])
    _validate_verified_state_aliases(payload["metadata"].get("verified_state_aliases", {}), states)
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
        state["state"]["resolution"] != "lumped"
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


def _validate_verified_state_aliases(aliases: dict[str, str], states: dict[str, dict]) -> None:
    for nominal_id, target_id in aliases.items():
        nominal = parse_state_id(nominal_id)
        target = parse_state_id(target_id)
        if (
            nominal is None
            or nominal.id != nominal_id
            or nominal_id in states
            or nominal.structure is not None
            or nominal.state.kind == "composition"
            or nominal.state.resolution != "resolved"
            or target is None
            or nominal.key[:-1] != target.key[:-1]
            or not (target.structure or "").startswith("smiles:")
            or declares_nuclides(target)
            or target_id not in states
        ):
            raise ValueError(f"invalid saved state alias: {nominal_id}")
        evidence = states[target_id]["evidence"]
        if evidence["match"] != "exact" or not any(
            record.get("candidate", {}).get("id") == nominal_id
            and record.get("origin") == "registry"
            and record.get("molecular_identity")
            and record.get("tier") in REVIEWED_TIERS
            and record.get("status") not in {"rejected", "conflicting"}
            and review_scope_covers(record.get("review_scope", ()), "state_existence")
            and record.get("candidate_scope", "nominate") == "nominate"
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
        (dataset, reaction, reaction.equation_key)
        for dataset in evidence.get("overlay_datasets", [])
    ]
    aliases = _saved_structure_aliases(evidence, "structure_aliases", reaction.id)
    observable_aliases = _saved_structure_aliases(
        evidence, "observable_structure_aliases", reaction.id
    )
    for record in evidence.get("observable_records", ()):
        _saved_reaction_target(record, reaction, observable_aliases)
        normalized_reaction_energy_properties(record)
    for name in ("records", "related_records"):
        for record in evidence.get(name, []):
            target, equation = _saved_reaction_target(record, reaction, aliases)
            if name == "records" and target.key[:5] != reaction.key[:5]:
                raise ValueError(
                    f"saved reaction record contradicts its physical target: {record['id']}"
                )
            offered.extend((dataset, target, equation) for dataset in record.get("datasets", []))
    return [
        _saved_dataset_target(dataset, target, equation, aliases)
        for dataset, target, equation in offered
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
    dataset: dict, target: ReactionCandidate, equation: EquationKey, aliases: dict[str, str]
) -> tuple[str, str]:
    if not isinstance(dataset, dict) or not isinstance(dataset.get("id"), str):
        raise ValueError("saved numerical evidence requires a dataset ID")
    canonical = reaction_id(target.key)
    declared = dataset.get("reaction_target")
    if (declared is not None and declared != canonical) or not reaction_declaration_matches(
        normalized_dataset_target(dataset.get("declared_target", {})), target
    ):
        raise ValueError(f"saved numerical dataset contradicts physical target: {dataset['id']}")
    key = (*target.key[:5], *physical_equation_key(equation, aliases)[2:])
    return dataset["id"], reaction_id(key)


def _saved_reaction_target(
    record: dict, enclosing: ReactionCandidate, aliases: dict[str, str]
) -> tuple[ReactionCandidate, EquationKey]:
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
    # One raw Registry dataset can be used under both its nominal and its
    # cited explicit representation. Its stored target remains the raw one.
    return target, target.equation_key if identities else equation


def _validate_molecular_state_identity(record: dict, target: str) -> None:
    source = record["candidate"]["id"]
    identity = read_molecular_identity(record.get("molecular_identity"))
    if identity is None and saved_structure_alias_matches(source, target):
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
        or not saved_structure_alias_matches(explicit.id, target)
    ):
        raise ValueError(f"invalid saved molecular state identity: {target}")
