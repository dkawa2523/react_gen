"""Project saved ion-neutral candidates and their declarations for DNT preprocessing."""

from collections import defaultdict
from collections.abc import Collection

from reactgen.model import DECLARED_COLLISION_MARGINS, GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER
from reactgen.outcomes import state_claim_references
from reactgen.presentation import (
    calculation_uses,
    reaction_equation,
)
from reactgen.reaction_selection import reaction_level_relations, scoped_reactions, view_scope
from reactgen.reaction_tables import (
    LEVEL_RESOLUTION_COLUMNS,
    csv_text,
    energy_quantity_index,
    energy_values,
    level_resolution_fields,
    saved_collision_margins,
    state_labels,
)
from reactgen.record_index import (
    scientific_record_index,
    source_record,
)
from reactgen.records import calculation_record_reference

_TARGET_PROPERTIES = {"polarizability_A3": "A3", "dipole_moment_D": "D", "collision_radius_A": "A"}
_JUDGMENTS = (
    "conservation",
    "consistency",
    "state",
    "identity",
    "electron_binding",
    "energy",
    "energy_relation",
    "collision",
    "collision_comparison",
    "reaction_evidence",
)
_REASON_JUDGMENTS = (
    "state",
    "identity",
    "electron_binding",
    "energy",
    "energy_relation",
    "collision",
    "collision_comparison",
    "reaction_evidence",
)
_ENDPOINT_BOUNDS = (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER)
_PAIR_COLUMNS = ("ion", "neutral", "projectile_state", "target_state")
_PAIR_PROPERTIES = (
    ("projectile", "mass_amu", "ion_mass_amu"),
    ("target", "mass_amu", "neutral_mass_amu"),
    ("target", "polarizability_A3", "neutral_polarizability_A3"),
    ("target", "dipole_moment_D", "neutral_dipole_moment_D"),
    ("target", "collision_radius_A", "neutral_collision_radius_A"),
)
_CHANNEL_COLUMNS = (
    "equation",
    "process",
    *_PAIR_COLUMNS,
    "state_verdict",
    "identity_verdict",
    "electron_binding_verdict",
    "energy_verdict",
    "energy_label",
    "energy_relation_verdict",
    "collision_verdict",
    "collision_comparison_verdict",
    "reaction_evidence_verdict",
    "reaction_evidence_label",
    "state_energy_difference_eV",
    "total_internal_state_difference_eV",
    "endpoint_difference_status",
    "collision_energy_com_eV",
    "collision_energy_margin_eV",
    "compared_collision_margins_eV",
    *DECLARED_COLLISION_MARGINS,
    "collision_input",
    "stabilization",
    "overlapping_reaction_ids",
    "reaction_id",
    *(f"{name}_reason" for name in _REASON_JUDGMENTS),
    *_ENDPOINT_BOUNDS,
)


def dnt_inputs(
    document: dict,
    *,
    reactions: list[dict] | None = None,
    selection: str = "",
    scope: str | None = None,
) -> dict:
    """Retain binary candidates and saved evidence without choosing a solver model."""
    states = {row["id"]: row for row in document["states"]}
    quantities = energy_quantity_index(document)
    refuted = state_claim_references(document["states"], "fail")
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    used_states: set[str] = set()
    offered = []
    scope = view_scope(scope, has_delivery="delivery" in document)
    for reaction in scoped_reactions(document, scope, reactions):
        pair = _ion_neutral_pair(reaction, states, refuted)
        if pair is None:
            continue
        offered.append((pair, reaction))
        used_states.update(pair)
        used_states.update(term["species"] for term in reaction["products"])

    reactions = [reaction for _, reaction in offered]
    overlaps = _channel_overlaps(document, reactions)
    for pair, reaction in offered:
        channel = _channel(reaction, quantities.get(reaction["id"], {}))
        channel.update(overlaps.get(reaction["id"], {}))
        if level_resolution := reaction.get("level_resolution"):
            channel["level_resolution"] = level_resolution
        groups[pair].append(channel)
    pairs = [
        _pair(states[ion], states[target], channels, quantities)
        for (ion, target), channels in sorted(groups.items())
    ]
    metadata = document["metadata"]
    analysis = {
        "name": document["input"].get("name"),
        "result_schema_version": metadata["schema_version"],
        "evidence_snapshot_hash": metadata.get("evidence_snapshot_hash"),
        "generation_complete": metadata["generation"]["complete"],
        "conditions": document["input"].get("conditions", {}),
        "reaction_scope": scope,
    }
    if screening := document["input"].get("screening"):
        analysis["screening"] = screening
    if selection:
        analysis["reaction_selection"] = selection
    return {
        "format": "reactgen_dnt_preprocessing",
        "schema_version": 3,
        "analysis": analysis,
        "pairs": pairs,
        "energy_records": _energy_records(document, reactions, quantities),
        "states": [
            {
                key: states[state][key]
                for key in ("id", "composition", "charge", "state", "phase", "structure", "members")
                if key in states[state]
            }
            for state in sorted(used_states)
        ],
    }


def _channel_overlaps(document: dict, reactions: list[dict]) -> dict[str, dict[str, list[str]]]:
    related: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for group, matches in reaction_level_relations(document, reactions).items():
        for member, confirmed in matches.items():
            key = "overlapping_reaction_ids" if confirmed else "unverified_overlap_reaction_ids"
            related[group][key].add(member)
            related[member][key].add(group)
    return {
        reaction: {key: sorted(reactions) for key, reactions in overlaps.items()}
        for reaction, overlaps in related.items()
    }


def dnt_tables(document: dict, inputs: dict) -> dict[str, str]:
    """Render one row per entrance and per channel from the same DNT projection."""
    names = state_labels(document)
    reactions = {reaction["id"]: reaction for reaction in document["reactions"]}
    pair_columns = (
        *_PAIR_COLUMNS,
        "candidate_channels",
        "neutral_dipole_model_hint",
        "reduced_mass_amu",
        *(field for _, _, name in _PAIR_PROPERTIES for field in (name, f"{name}_status")),
        "neutral_collision_radius_record_tiers",
    )
    pairs = []
    channels = []
    has_level_resolution = False
    has_unverified_overlap = False
    for pair in inputs["pairs"]:
        ion, neutral = pair["projectile"]["state"], pair["target"]["state"]
        identity = {
            "ion": names[ion],
            "neutral": names[neutral],
            "projectile_state": ion,
            "target_state": neutral,
        }
        pair_row = identity | {
            "candidate_channels": len(pair["channels"]),
            "neutral_dipole_model_hint": pair["neutral_dipole_model_hint"],
            "reduced_mass_amu": pair["reduced_mass_amu"],
        }
        for role, quantity, name in _PAIR_PROPERTIES:
            prop = pair[role][quantity]
            pair_row[name] = prop["value"]
            pair_row[f"{name}_status"] = prop["status"]
        radius_records = pair["target"]["collision_radius_A"]["declarations"]
        pair_row["neutral_collision_radius_record_tiers"] = ", ".join(
            sorted({record["tier"] for record in radius_records if record["tier"]})
        )
        pairs.append(pair_row)

        for channel in pair["channels"]:
            reaction = reactions[channel["reaction_id"]]
            has_level_resolution |= bool(channel.get("level_resolution"))
            has_unverified_overlap |= bool(channel.get("unverified_overlap_reaction_ids"))
            channels.append(identity | _channel_table_row(channel, reaction, names))

    channel_columns = _CHANNEL_COLUMNS
    if has_unverified_overlap:
        channel_columns = (*channel_columns, "unverified_overlap_reaction_ids")
    if has_level_resolution:
        channel_columns = (*channel_columns, *LEVEL_RESOLUTION_COLUMNS)
    # A UTF-8 BOM lets spreadsheet applications recognize the equation arrow on open.
    return {
        "dnt_pairs.csv": "\ufeff" + csv_text(pairs, pair_columns),
        "dnt_channels.csv": "\ufeff" + csv_text(channels, channel_columns),
    }


def _channel_table_row(channel: dict, reaction: dict, names: dict[str, str]) -> dict:
    assessments = reaction["assessments"]
    difference = channel["endpoint_difference"]
    margin = channel.get("collision_energy_margin", {})
    declared = channel.get("declared_collision_margins", {})
    return {
        "equation": reaction_equation(reaction, names),
        **{
            key: channel[key]
            for key in (
                "process",
                "stabilization",
                "reaction_id",
                "collision_energy_com_eV",
                "collision_input",
            )
        },
        **{f"{name}_verdict": channel["judgments"].get(name) for name in _REASON_JUDGMENTS},
        "energy_label": assessments.get("energy", {}).get("label"),
        "reaction_evidence_label": assessments.get("reaction_evidence", {}).get("label"),
        "state_energy_difference_eV": difference["value"],
        "total_internal_state_difference_eV": channel.get("internal_endpoint_difference", {}).get(
            "value"
        ),
        "endpoint_difference_status": difference["status"],
        "collision_energy_margin_eV": margin.get("value"),
        "compared_collision_margins_eV": (
            " | ".join(map(str, saved_collision_margins({"collision_energy_margin_eV": margin})))
            if margin.get("alternatives")
            else None
        ),
        **{
            key: " | ".join(channel[key])
            for key in ("overlapping_reaction_ids", "unverified_overlap_reaction_ids")
            if channel.get(key)
        },
        **level_resolution_fields(channel),
        **{
            f"{name}_reason": reason for name, reason in channel.get("judgment_reasons", {}).items()
        },
        **{key: difference.get(key, {}).get("value") for key in _ENDPOINT_BOUNDS},
        **{key: declared.get(key, {}).get("value") for key in DECLARED_COLLISION_MARGINS},
    }


def _ion_neutral_pair(
    reaction: dict, states: dict[str, dict], refuted: Collection[str]
) -> tuple[str, str] | None:
    terms = reaction["reactants"]
    if (
        reaction["family"] != "ion"
        or reaction.get("surface") is not None
        or reaction.get("third_body") is not None
        or reaction.get("stabilization") not in {None, "unspecified", "isolated"}
        or reaction["assessments"].get("state", {}).get("verdict") == "fail"
        or len(terms) != 2
        or any(term["n"] != 1 for term in terms)
        or any(
            reaction["assessments"].get(name, {}).get("verdict") != "pass"
            for name in ("conservation", "consistency")
        )
    ):
        return None
    left, right = (states[term["species"]] for term in terms)
    products = (states[term["species"]] for term in reaction["products"])
    if any(state["phase"] != "gas" or state["id"] in refuted for state in (left, right, *products)):
        return None
    ion, target = (left, right) if left["charge"] else (right, left)
    return (ion["id"], target["id"]) if ion["charge"] and not target["charge"] else None


def _pair(
    ion: dict, target: dict, channels: list[dict], quantities: dict[str, dict[str, dict]]
) -> dict:
    ion_mass = _property(ion, "mass_amu", "amu", quantities.get(ion["id"], {}))
    target_mass = _property(target, "mass_amu", "amu", quantities.get(target["id"], {}))
    properties = {
        quantity: _property(target, quantity, unit, quantities.get(target["id"], {}))
        for quantity, unit in _TARGET_PROPERTIES.items()
    }
    m_ion, m_target = ion_mass["value"], target_mass["value"]
    dipole = properties["dipole_moment_D"]["value"]
    return {
        "projectile": {"state": ion["id"], "mass_amu": ion_mass},
        "target": {"state": target["id"], "mass_amu": target_mass, **properties},
        "reduced_mass_amu": (
            m_ion * m_target / (m_ion + m_target)
            if m_ion is not None and m_target is not None
            else None
        ),
        "neutral_dipole_model_hint": (
            None if dipole is None else ("dnt_plus" if dipole == 0 else "dnt_plus_dm")
        ),
        "channels": sorted(channels, key=lambda row: (row["process"], row["reaction_id"])),
    }


def _property(state: dict, quantity: str, unit: str, quantities: dict[str, dict]) -> dict:
    evidence = state["evidence"]
    declarations = [
        {
            "record_id": record.get("record_id", record["id"]),
            "record_status": record.get("status"),
            "molecular_identity": record.get("molecular_identity"),
        }
        | {
            key: prop.get(key)
            for key in (
                "value",
                "unit",
                "source",
                "status",
                "tier",
                "qualifier",
                "uncertainty",
                "review_scope",
            )
        }
        for group in ("records", "related_records")
        for record in evidence.get(group, ())
        if (prop := record.get("properties", {}).get(quantity)) is not None
    ]
    use = quantities.get(quantity, {"value": None, "unit": unit, "status": "not_evaluated"})
    return use | {"declarations": sorted(declarations, key=lambda row: row["record_id"])}


def _channel(reaction: dict, calculations: dict[str, dict]) -> dict:
    difference = calculations.get("state_energy_difference_eV", {})
    collision = energy_values(reaction, calculations)
    channel = {
        "reaction_id": reaction["id"],
        "process": reaction["process"],
        "stabilization": reaction.get("stabilization"),
        "products": reaction["products"],
        "transformation": reaction.get("transformation"),
        "judgments": {
            name: reaction["assessments"][name]["verdict"]
            for name in _JUDGMENTS
            if name in reaction["assessments"]
        },
        "judgment_reasons": {
            name: assessment["message"]
            for name in _REASON_JUDGMENTS
            if (assessment := reaction["assessments"].get(name, {})).get("verdict")
            in {"unknown", "fail"}
        },
        "endpoint_difference": {
            **dict.fromkeys(("value", "unit", "status", "inputs")),
            **difference,
            **{key: calculations[key] for key in _ENDPOINT_BOUNDS if key in calculations},
        },
        "threshold_records": [
            {
                "record_id": record["id"],
                "channel_scope": record.get("channel_scope"),
                "review_scope": record.get("review_scope", []),
                "source": record.get("source"),
                "quantity": {
                    key: threshold.get(key)
                    for key in ("value", "unit", "qualifier", "uncertainty", "definition", "source")
                },
            }
            for record in reaction.get("evidence", {}).get("records", ())
            if (threshold := record.get("energy_properties", {}).get("threshold_eV")) is not None
        ],
        "collision_energy_com_eV": collision["relative_collision_energy_eV"],
        "collision_input": collision["collision_input"],
    }
    if margin := calculations.get("collision_energy_margin_eV"):
        channel["collision_energy_margin"] = margin
    if internal := calculations.get("total_internal_state_difference_eV"):
        channel["internal_endpoint_difference"] = internal
    if declared := {
        key: calculations[key] for key in DECLARED_COLLISION_MARGINS if key in calculations
    }:
        channel["declared_collision_margins"] = declared
    return channel


def _energy_records(
    document: dict, reactions: list[dict], quantities: dict[str, dict[str, dict]]
) -> dict[str, dict]:
    """Resolve energy inputs to the saved source records for portable DNT output."""
    relevant = {
        "state_energy_difference_eV",
        "total_internal_state_difference_eV",
        "collision_energy_margin_eV",
        *_ENDPOINT_BOUNDS,
        *DECLARED_COLLISION_MARGINS,
    }
    index = scientific_record_index(document)
    records: dict[str, dict] = {}
    for reaction in reactions:
        for term, use in calculation_uses(quantities.get(reaction["id"], {})):
            if use["calculation"] in relevant and (record := source_record(index, term)):
                ref = term.get("record_ref") or calculation_record_reference(record)
                records.setdefault(ref, record)
    return dict(sorted(records.items()))
