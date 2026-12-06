"""Readable names for tables and figures derived from canonical result records."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from typing import Any

from reactgen.case import DEFAULT_SCREENING_LAYERS
from reactgen.chemistry import charged_formula, parse_state_id
from reactgen.data_requests import STANDARD_THERMOCHEMISTRY_PAIR, source_quantity
from reactgen.model import (
    EXACT_STATE_RELATION_OPERATIONS,
    THIRD_BODY,
    Term,
)
from reactgen.record_index import (
    ScientificRecordIndex,
    offered_datasets,
    scientific_record_index,
    source_record,
)
from reactgen.records import REACTION_OBSERVABLE_DEFINITIONS, calculation_record_reference


def state_name(state: dict) -> str:
    """Label a state for display; its canonical ID remains the exact identity."""
    if state["id"] == "e":
        return "e"
    name = charged_formula(state["composition"], state["charge"])
    kind, label = state["state"]["kind"], state["state"]["label"]
    if label:
        name += f"({label})"
    elif state["identity_scope"] == "composition":
        name += "(composition)"
    elif kind != "ground":
        lifetime = state["state"]["lifetime_class"]
        suffix = {"metastable": "m", "resonant_radiative": "r"}.get(
            lifetime, {"vibrational": "v", "electronic": "*"}.get(kind, kind)
        )
        name += f"({suffix})"
    if state["phase"] != "gas":
        name += f" [{state['phase']}]"
    if state["structure"] is not None:
        name += f" [{state['structure']}]"
    return name


def reaction_equation(reaction: dict, names: Mapping[str, str]) -> str:
    """Show stoichiometry with readable state names and explicit environment terms."""
    left = _reaction_side(reaction, "reactants", names)
    right = _reaction_side(reaction, "products", names)
    return f"{left} → {right}"


def _reaction_side(reaction: dict, side: str, names: Mapping[str, str]) -> str:
    terms = [
        str(Term(names.get(term["species"], term["species"]), term["n"])) for term in reaction[side]
    ]
    if reaction.get("third_body"):
        terms.append(THIRD_BODY)
    if side == "reactants" and reaction.get("surface"):
        terms.append(f"[{reaction['surface']}]")
    return " + ".join(terms) if terms else "∅"


def conditions_text(conditions: Mapping[str, object]) -> str:
    """Show declared conditions; missing conditions are never silently supplied."""
    labels = {
        "gas_temperature_K": ("gas temperature", "K"),
        "electron_temperature_eV": ("electron temperature", "eV"),
        "reduced_field_Td": ("reduced field", "Td"),
        "ion_energy_eV": ("ion energy", "eV"),
        "ion_temperature_K": ("ion temperature", "K"),
        "surface_temperature_K": ("surface temperature", "K"),
        "projectile_temperature_K": ("projectile population temperature", "K"),
        "target_temperature_K": ("target population temperature", "K"),
        "electron_energy_eV": ("electron energy", "eV"),
        "collision_energy_eV": ("collision energy", "eV"),
    }
    roles = {
        "collision_energy_frame": "collision frame",
        "projectile_state": "projectile",
        "target_state": "target",
        "target_at_rest": "stationary target",
        "distribution_model": "population distribution model",
    }
    descriptions = [
        f"{labels[key][0]} = {value:g} {labels[key][1]}"
        if key in labels and isinstance(value, int | float)
        else f"{roles.get(key, key)} = {value}"
        for key, value in sorted(conditions.items())
        if key != "collision_pairs" and value is not None
    ]
    pairs = conditions.get("collision_pairs")
    if isinstance(pairs, list) and pairs:
        descriptions.extend(
            f"{pair['projectile_state']} on {pair['target_state']} at "
            f"{pair['collision_energy_eV']:g} eV ({pair['collision_energy_frame']})"
            for pair in pairs[:3]
        )
        if len(pairs) > 3:
            descriptions.append(f"{len(pairs) - 3} more pairs in saved conditions")
    return "; ".join(descriptions) or "none supplied"


def exploration_status_text(generation: Mapping[str, object], limits: Mapping[str, object]) -> str:
    """Describe saved generation scope separately from pathway eligibility."""
    focused = limits.get("expand_unresolved_states") is False
    scope = (
        " Mechanical expansion uses resolved states and explicit gas supplies." if focused else ""
    )
    if not generation["complete"]:
        reasons: dict[str, None] = {}
        reason = generation.get("stop_reason")
        if isinstance(reason, str) and reason and reason != "closure":
            reasons[reason] = None
        tasks = generation.get("unexpanded")
        if isinstance(tasks, list | tuple):
            for task in tasks:
                if reason := task.get("reason"):
                    reasons[reason] = None
        if generation.get("gaps") and not any("generation gaps" in reason for reason in reasons):
            reasons["mechanical operations unavailable; see generation gaps"] = None
        if len(reasons) > 1:
            reason_text = ", ".join(reasons)
            return f"Partial candidate exploration. Recorded limits and gaps: {reason_text}.{scope}"
        reason = next(iter(reasons), "reason not recorded")
        return f"Partial candidate exploration. Recorded stop reason: {reason}.{scope}"
    return f"Candidate exploration completed within the configured scope.{scope}"


def missing_collision_state_notes(document: dict) -> list[str]:
    """Identify declared pairs that cannot be represented by the saved state inventory."""
    conditions = document["input"].get("conditions", {})
    pairs = conditions.get("collision_pairs") or [conditions]
    state_ids = {state["id"] for state in document["states"]}
    notes = []
    for pair in pairs:
        projectile, target = pair.get("projectile_state"), pair.get("target_state")
        if projectile is None or target is None:
            continue
        if missing := sorted({projectile, target} - state_ids):
            notes.append(
                f"Collision pair {projectile} on {target} has no saved state for "
                f"{', '.join(missing)}."
            )
    return notes


def analysis_overview(document: dict) -> list[str]:
    """Show the analysis scope and a few saved outcomes before inspection commands."""
    summary = document["summary"]
    generation = document["metadata"]["generation"]
    lines = [
        f"Targets: {', '.join(document['input']['gases'])}",
        f"Conditions: {conditions_text(document['input'].get('conditions', {}))}",
        f"Candidates: {summary['state_count']} states; {summary['reaction_count']} reactions",
    ]
    lines.extend(screening_scope_lines(document["input"]))
    rates = summary["quantities"].get("rate_coefficient", {})
    if rates:
        lines.append(
            f"Rate coefficient requests available: {rates.get('available', 0)} "
            f"of {sum(rates.values())} complete requests"
        )
    judgments = summary["judgments"]["reactions"]
    for group, heading in (
        ("energy", "Intrinsic energy balance"),
        ("collision", "Collision-energy check"),
    ):
        if group in judgments:
            counts = (
                f"{judgments[group].get(verdict, 0)} {label}"
                for verdict, label in (
                    ("pass", "pass"),
                    ("fail", "fail"),
                    ("unknown", "unknown"),
                    ("not_applicable", "outside scope"),
                )
            )
            lines.append(heading + ": " + ", ".join(counts))
    collision = judgments.get("collision")
    conditions = document["input"].get("conditions", {})
    if (
        (
            conditions.get("collision_pairs")
            or (conditions.get("projectile_state") and conditions.get("target_state"))
        )
        and collision is not None
        and collision.get("not_applicable", 0) == summary["reaction_count"]
    ):
        lines.append("No saved reaction received a collision-energy check for these conditions.")
    if missing_states := missing_collision_state_notes(document):
        lines.extend(missing_states[:3])
        if len(missing_states) > 3:
            lines.append(f"{len(missing_states) - 3} more pairs lack saved states.")
    lines.extend(_pathway_overview(document))
    limits = document["input"]["limits"]
    if not generation["complete"] or limits.get("expand_unresolved_states") is False:
        lines.append(exploration_status_text(generation, limits))
    if gaps := generation.get("gaps", []):
        gap = gaps[0]
        lines.extend(
            (
                f"Generation operations with recorded limitations: {len(gaps)}",
                f"  {gap['operation']}: {gap['target']}; {gap['reason']}",
            )
        )
    return lines


def screening_scope_lines(saved_input: dict) -> list[str]:
    """Describe explicitly stored assessment order and candidate restrictions."""
    screening = saved_input.get("screening", {})
    layers = screening.get("layers", DEFAULT_SCREENING_LAYERS)
    lines = [
        "Automatic checks: element and charge conservation, equation consistency",
        f"Optional assessments in execution order: {', '.join(layers) or 'none'}",
    ]
    if omitted := [name for name in DEFAULT_SCREENING_LAYERS if name not in layers]:
        lines.append(f"Not run: {', '.join(omitted)}")
    for field, title in (("families", "Reaction families"), ("processes", "Reaction processes")):
        if field in screening:
            lines.append(f"{title}: {', '.join(screening[field]) or 'none'}")
    return lines


def _pathway_overview(document: dict) -> list[str]:
    pathways = document["pathways"]
    names = {state["id"]: state_name(state) for state in document["states"]}
    seeds = set(pathways["seeds"])
    candidate = pathways["candidate"]
    reached = set(candidate["state_layers"]) - seeds
    lines = [
        "Supplied particles: " + ", ".join(names[state_id] for state_id in sorted(seeds)),
        f"Candidate pathways: {len(reached)} additional states reachable. "
        f"Excluded reactions: {len(candidate['excluded'])}.",
    ]
    if (
        not reached
        and "e" not in seeds
        and any(item["family"] == "electron" for item in document["reactions"])
    ):
        lines.append(
            "For an electron feed, use --supply e or supplies: [e]. "
            "Otherwise electron paths need a preceding electron-producing reaction."
        )
    return lines


def saved_target_id(document: dict, written: str) -> str:
    """Normalize query syntax and use only identities established in the result.

    This does not discover graph equivalences or infer quantum assignments.
    Human-readable and percent-encoded forms of the same complete ID share
    the state parser used at input; recorded aliases own any further binding.
    """
    metadata = document.get("metadata", {})
    bindings = metadata.get("input_structure_bindings", {})
    aliases = metadata.get("verified_state_aliases", {})
    target = bindings.get(written, {}).get("state", written)
    target = aliases.get(target, target)
    state = parse_state_id(target)
    target = state.id if state is not None else target
    target = bindings.get(target, {}).get("state", target)
    return aliases.get(target, target)


def _quantities_for_inspection(quantities: dict, quantity: str | None) -> dict:
    """Include the two adopted component values when inspecting a thermochemical pair."""
    shown = {key: row for key, row in quantities.items() if quantity in (None, row["quantity"])}
    if quantity == STANDARD_THERMOCHEMISTRY_PAIR:
        components = [
            term["request_key"] for result in shown.values() for term in result.get("inputs", ())
        ]
        shown.update((key, quantities[key]) for key in components)
    return shown


def registered_records(
    document: dict, target: str, quantity: str | None = None, *, detail: bool = False
) -> dict:
    """Show source records and any saved evaluations for source selection."""
    record_quantity = source_quantity(quantity) if quantity is not None else None
    target = saved_target_id(document, target)
    candidates = (*document["states"], *document["reactions"])
    found = next((item for item in candidates if item["id"] == target), None)
    context: dict[str, Any] = {}
    quantities = {
        key: result
        for key, result in document.get("quantity_results", {}).items()
        if result["target"] == target
    }
    shown = _quantities_for_inspection(quantities, quantity)
    if found is None:
        archived = {
            calculation_record_reference(record): record
            for record in document.get("scientific_records", {}).values()
            if record.get("calculation_target") == target
        }
        refs = {ref for value in quantities.values() for ref in value["record_refs"]}
        for (subject, _), records_by_ref in scientific_record_index(document).items():
            if subject == target:
                archived.update((ref, row) for ref, row in records_by_ref.items() if ref in refs)
        if (
            not archived
            and not quantities
            and target
            not in document.get("metadata", {}).get("calculation_reference_state_ids", ())
        ):
            raise ValueError(f"target is absent from the saved result: {target}")
        context["target_scope"] = "quantity_reference" if quantities else "calculation_reference"
        records = _state_quantity_records(
            [record | {"record_ref": ref} for ref, record in sorted(archived.items())],
            record_quantity,
        )
    elif "reactants" in found:
        records = _reaction_quantity_listing(
            scientific_record_index(document), found, quantities, shown, record_quantity
        )
        if quantity is None:
            context["assessment_method_results"] = [
                claim
                for claim in found["assessments"].values()
                if claim.get("method_verdicts") or claim.get("method_comparisons")
            ]
    else:
        evidence = found["evidence"]
        records = [
            record | {"target_match": evidence.get("match", "unknown")}
            for record in evidence.get("records", [])
        ] + [record | {"target_match": "related"} for record in evidence.get("related_records", [])]
        records = _state_quantity_records(
            [record | {"record_ref": calculation_record_reference(record)} for record in records],
            record_quantity,
        )
    if found is not None:
        _append_assessment_record_sources(document, found, record_quantity, records)
    if shown:
        context["quantity_results"] = list(shown.values())
    if not detail:
        records = [_compact_record(record) for record in records]
    return {
        "target": target,
        "quantity": quantity,
        **context,
        "records": records,
        "interpretation": (
            "These are saved source declarations. Use record_ref for an exact state or direct "
            "energy declaration, or a dataset id, with data.selection.targets. Direct endpoint "
            "relations can use the source direction or its reversal. An energy_role of "
            "derived traces a calculation input; declaration identifies a source record "
            "without a saved calculation use. Listing does not qualify a record. "
            "State target_match distinguishes exact, compatible and related identities; "
            "a related reaction quantity lacks an exact assignment to the requested branch."
        ),
    }


def _append_assessment_record_sources(
    document: dict, subject: dict, quantity: str | None, records: list[dict]
) -> None:
    uses = [
        (layer, assessment["proposition"], term)
        for layer, assessment in subject.get("assessments", {}).items()
        for term in assessment.get("record_inputs", ())
        if quantity is None or term["quantity"] == quantity
    ]
    if not uses:
        return
    index = scientific_record_index(document)
    by_ref = {record["record_ref"]: record for record in records if "record_ref" in record}
    for layer, proposition, term in uses:
        ref = term["record_ref"]
        if ref not in by_ref:
            source = source_record(index, term)
            if source is None:
                continue
            record = source | {"record_ref": ref}
            if quantity is not None:
                for collection in ("properties", "energy_properties"):
                    if quantity in record.get(collection, {}):
                        record[collection] = {quantity: record[collection][quantity]}
            records.append(record)
            by_ref[ref] = record
        by_ref[ref].setdefault("assessment_uses", []).append(
            {
                "layer": layer,
                "proposition": proposition,
                "target": term["target"],
                "quantity": term["quantity"],
            }
        )


def _reaction_quantity_listing(
    index: ScientificRecordIndex,
    reaction: dict,
    quantities: dict,
    shown: dict,
    quantity: str | None,
) -> list[dict]:
    if quantity == STANDARD_THERMOCHEMISTRY_PAIR:
        refs = {ref for row in shown.values() for ref in row["selected_record_refs"]}
        return [
            record
            for record in reaction_calculation_records(index, reaction, shown)
            if record["record_ref"] in refs
        ]
    datasets = [
        record
        for record in offered_datasets(reaction)
        if quantity is None or record.get("kind") == quantity
    ]
    return datasets + reaction_calculation_records(index, reaction, quantities, quantity)


def reaction_calculation_records(
    index: ScientificRecordIndex,
    reaction: dict,
    quantities: Mapping[str, dict],
    quantity: str | None = None,
) -> list[dict]:
    """Project calculation inputs, review targets and direct channel declarations."""
    declarations = {
        (record["id"], calculation_record_reference(record)): record
        for record in reaction.get("evidence", {}).get("records", ())
        if (
            (quantity is None and record.get("energy_properties"))
            or quantity in record.get("energy_properties", {})
        )
    }
    for record, ref, name in _reaction_observable_offers(reaction, include_related=True):
        if quantity is None or quantity == name:
            declarations[(record["id"], ref)] = record
    review_records = _relation_records_to_review(index, quantities, quantity)
    records = declarations | review_records
    uses: dict[tuple[str, str], list[dict]] = {}
    for term, use in calculation_uses(quantities):
        if (
            quantity is not None
            and quantity not in {use["quantity"], use["calculation"]}
            and not (
                quantity == "delta_e_eV"
                and (
                    use["calculation"] == "state_energy_difference_eV"
                    or use["calculation"].startswith("level_gap_")
                )
            )
        ):
            continue
        source = source_record(index, term)
        if source is None:
            continue
        key = (term["target"], term["record_ref"])
        records.setdefault(key, source)
        recorded = uses.setdefault(key, [])
        if use not in recorded:
            recorded.append(use)

    output = []
    for key, record in records.items():
        recorded = uses.get(key, [])
        fields = {use["quantity"] for use in recorded}
        if key in declarations:
            offered = record["energy_properties"].keys()
            fields.update(offered if quantity is None else offered & {quantity})
        if key in review_records:
            fields.add("delta_e_eV")
        output.append(_project_calculation_record(record, key[1], fields, recorded))
    return output


def _reaction_observable_offers(
    reaction: dict, *, include_related: bool = False
) -> Iterator[tuple[dict, str, str]]:
    """Read scoped offers and, for inspection, their related source declarations."""
    evidence = reaction.get("evidence", {})
    groups = (
        ("observable_records", "related_records") if include_related else ("observable_records",)
    )
    for group in groups:
        for record in evidence.get(group, ()):
            names = REACTION_OBSERVABLE_DEFINITIONS.keys() & record.get("energy_properties", {})
            if not names:
                continue
            ref = calculation_record_reference(record)
            if include_related:
                record = record | {
                    "target_match": "exact" if group == "observable_records" else "related"
                }
            for name in sorted(names):
                yield record, ref, name


def reaction_observable_rows(reaction: dict) -> Iterator[dict]:
    """Show each saved value and its conditions without selecting a model or path."""
    for record, ref, name in _reaction_observable_offers(reaction):
        prop = record["energy_properties"][name]
        conditions = prop["reaction_conditions"]
        yield {
            "quantity": name,
            "value": prop["value"],
            "unit": prop["unit"],
            "definition": prop["definition"],
            "qualifier": prop.get("qualifier"),
            "temperature_K": conditions.get("temperature_K"),
            "standard_pressure_Pa": conditions.get("standard_pressure_Pa"),
            "path_id": conditions.get("path_id"),
            "direction": conditions.get("direction"),
            "tier": prop["tier"],
            "status": prop["status"],
            "record_status": record["status"],
            "source": prop.get("source"),
            "record_id": record["id"],
            "record_ref": ref,
        }


def _project_calculation_record(
    record: dict, ref: str, quantities: set[str], uses: list[dict]
) -> dict:
    roles = {use["role"] for use in uses}
    role = next((name for name in ("direct", "derived") if name in roles), "declaration")
    projected = record | {"record_ref": ref, "energy_role": role, "energy_uses": uses}
    for collection in ("properties", "energy_properties"):
        if collection in projected:
            projected[collection] = {
                name: value for name, value in projected[collection].items() if name in quantities
            }
    if "thermochemical_model" not in quantities:
        projected.pop("thermo", None)
    return projected


def _relation_records_to_review(
    index: ScientificRecordIndex, quantities: Mapping[str, dict], quantity: str | None
) -> dict[tuple[str, str], dict]:
    targets = {
        item["target"]
        for result in quantities.values()
        if quantity in {None, "delta_e_eV", result["quantity"]}
        for item in result.get("requirements", ())
        if item["responsibility"] == "source_review" and item["quantity"] == "delta_e_eV"
    }
    if not targets:
        return {}
    return {
        (target, ref): record
        for (target, _), offers in index.items()
        for ref, record in offers.items()
        if (target in targets or ref in targets)
        and "delta_e_eV" in record.get("energy_properties", {})
    }


def calculation_uses(quantities: Mapping[str, dict]) -> Iterator[tuple[dict, dict]]:
    """Yield saved selected and alternative uses, without resolving new sources."""
    for result in quantities.values():
        name = result["quantity"]
        selected = (("selected", result),) if result["status"] == "available" else ()
        alternatives = (("alternative", item) for item in result.get("alternatives", ()))
        for status, offer in (*selected, *alternatives):
            operation = offer.get("operation")
            for term in offer.get("inputs", ()):
                if "record_id" not in term:
                    continue
                role = (
                    "direct"
                    if name == "state_energy_difference_eV"
                    and operation in EXACT_STATE_RELATION_OPERATIONS
                    else "derived"
                )
                yield (
                    term,
                    {
                        "calculation": name,
                        "operation": term.get("operation", operation),
                        "status": status,
                        "role": role,
                        "target": term.get("target"),
                        "quantity": term["quantity"],
                        "coefficient": term.get("coefficient"),
                        "request": result["request"],
                    },
                )


def _compact_record(record: dict) -> dict:
    """Show selectable identity, content and qualification before raw history."""
    names = (
        "record_id",
        "record_ref",
        "calculation_target",
        "target_match",
        "id",
        "kind",
        "observable",
        "channel_scope",
        "form",
        "unit",
        "parameters",
        "reaction_order",
        "validity",
        "provenance",
        "method",
        "status",
        "tier",
        "review_scope",
        "equation_key",
        "process",
        "stabilization",
        "energy_role",
        "energy_uses",
        "assessment_uses",
        "calculation_asset_error",
    )
    output = {name: record[name] for name in names if name in record and record[name] is not None}
    if candidate := record.get("candidate"):
        output.update(
            record_target=candidate["id"],
            phase=candidate["phase"],
            structure=candidate.get("structure"),
            state=candidate["state"],
        )
    if identity := record.get("molecular_identity"):
        output["molecular_identity"] = identity
    for collection in ("properties", "energy_properties"):
        if collection not in record:
            continue
        output[collection] = {
            name: {
                key: value
                for key, value in prop.items()
                if key != "source_declaration" and value is not None
            }
            for name, prop in record[collection].items()
        }
    if model := record.get("thermo"):
        output["thermochemical_model"] = {
            name: model[name]
            for name in (
                "t_min",
                "t_mid",
                "t_max",
                "phase",
                "standard_pressure_Pa",
                "method",
                "tier",
                "status",
                "review_scope",
                "provenance",
            )
            if name in model
        }
    return output


def _state_quantity_records(records: list[dict], quantity: str | None) -> list[dict]:
    if quantity is None:
        return records
    if quantity == "thermochemical_model":
        return [record for record in records if record.get("thermo") is not None]
    if quantity == "electronic_state_assignment":
        return [record for record in records if record.get("term")]
    if quantity == "structure_identity":
        return [
            record
            for record in records
            if (record.get("candidate", {}).get("structure") or "").startswith("smiles:")
            or (record.get("molecular_identity") or {}).get("smiles")
        ]
    return [
        record | {"properties": {quantity: record["properties"][quantity]}}
        for record in records
        if quantity in record.get("properties", {})
    ]
