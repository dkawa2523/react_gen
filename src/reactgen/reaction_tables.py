"""Focused tables from a saved result. No reaction or evidence is evaluated here."""

from __future__ import annotations

import csv
import io
from collections import Counter
from collections.abc import Iterable, Mapping

from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, baseline_quantity_index
from reactgen.model import (
    DECLARED_COLLISION_MARGINS,
    GROUP_ENERGY_LOWER,
    GROUP_ENERGY_UPPER,
)
from reactgen.presentation import reaction_equation, reaction_observable_rows, state_name
from reactgen.propositions import saved_reaction_judgments
from reactgen.reaction_selection import VERDICTS

_IDENTITY = ("equation", "family", "process", "stabilization")
_INDEX_JUDGMENTS = (
    "conservation",
    "consistency",
    "state",
    "identity",
    "electron_binding",
    "thermochemistry",
    "energy",
    "reaction_evidence",
    "kinetics",
)
LEVEL_RESOLUTION_COLUMNS = (
    "level_resolution_reason",
    "level_resolution_coverage",
    "level_resolution_unverified_roles",
)
_CLAIM = (
    "verdict",
    "label",
    "proposition",
    "reason",
    "scope",
    "blocking_causes",
    "basis",
    "depends_on",
    "next_steps",
)
_ENERGY_COLUMNS = (
    "collision_entrance",
    "projectile_state",
    "target_state",
    "incident_energy_eV",
    "incident_energy_frame",
    "target_at_rest",
    "relative_collision_energy_eV",
    "state_energy_difference_eV",
    "total_internal_state_difference_eV",
    "collision_energy_margin_eV",
    "collision_input",
)
_GROUP_ENERGY_COLUMNS = (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER)
_THERMOCHEMISTRY_COLUMNS = (
    "delta_h_eV",
    "delta_h_reference_temperature_K",
    "delta_h_standard_pressure_Pa",
    "delta_g_eV",
)
_STANDARD_ENTHALPY_COLUMNS = (
    "delta_h_standard_eV",
    "delta_h_standard_temperature_K",
    "delta_h_standard_reference_pressure_Pa",
)
_KINETICS_COLUMNS = ("numerical_use", "quantity", "value", "unit", "dataset_id")
_JUDGMENT_COLUMNS = {
    "energy": _ENERGY_COLUMNS,
    "energy_comparison": (*_ENERGY_COLUMNS, *DECLARED_COLLISION_MARGINS),
    "thermochemistry": _THERMOCHEMISTRY_COLUMNS,
    "kinetics": _KINETICS_COLUMNS,
}
_OBSERVABLE_COLUMNS = (
    "quantity",
    "value",
    "unit",
    "definition",
    "qualifier",
    "temperature_K",
    "standard_pressure_Pa",
    "path_id",
    "direction",
    "tier",
    "status",
    "record_status",
    "source",
    "record_id",
    "record_ref",
)


def level_resolution_fields(reaction: dict) -> dict[str, str]:
    """The selection explanation used by the reaction and DNT tables."""
    if not (details := reaction.get("level_resolution")):
        return {}
    return {
        "level_resolution_reason": " | ".join(item["reason"] for item in details),
        "level_resolution_coverage": " | ".join(
            f"{item['represented_combinations']} / {item['required_combinations'] or 'unverified'}"
            for item in details
            if item["represented_combinations"] is not None
        ),
        "level_resolution_unverified_roles": " | ".join(
            str(len(item["unverified_role_reaction_ids"]))
            for item in details
            if item["unverified_role_reaction_ids"]
        ),
    }


def level_resolution_summary(reactions: Iterable[dict]) -> str:
    """Summarize incomplete group representation for a selected graph."""
    retained: set[str] = set()
    excluded: set[str] = set()
    uncertain: set[str] = set()
    for reaction in reactions:
        for detail in reaction.get("level_resolution", ()):
            identifier = detail["group_reaction_id"]
            if detail.get("unverified_role_reaction_ids"):
                uncertain.add(identifier)
            if detail["reason"] == "group_excluded":
                excluded.add(identifier)
            elif detail["reason"] != "reaction_roles_unverified":
                retained.add(identifier)
    return "; ".join(
        label
        for label in (
            f"Group channels retained for incomplete level resolution: {len(retained)}"
            if retained
            else "",
            f"Group channels excluded by saved judgments: {len(excluded)}" if excluded else "",
            f"Group channels with unverified role overlap: {len(uncertain)}" if uncertain else "",
        )
        if label
    )


def state_labels(payload: dict) -> dict[str, str]:
    """Disambiguate display names without changing a state's exact identity."""
    names = {state["id"]: state_name(state) for state in payload["states"]}
    counts = Counter(names.values())
    return {
        identifier: f"{name} [{identifier}]" if counts[name] > 1 else name
        for identifier, name in names.items()
    }


def energy_quantity_index(payload: dict) -> dict[str, dict[str, dict]]:
    """Read the reference and full-internal definitions at the saved Case point.

    The qualified display key refers to the same canonical definition-bound
    request; it is neither a new scientific quantity nor a second stored value.
    """
    results, conditions = payload["quantity_results"], payload["input"]["conditions"]
    indexed = baseline_quantity_index(results, conditions)
    internal = baseline_quantity_index(
        results, conditions, definition=TOTAL_INTERNAL_STATE_DIFFERENCE
    )
    for target, quantities in internal.items():
        if result := quantities.get("state_energy_difference_eV"):
            indexed.setdefault(target, {})["total_internal_state_difference_eV"] = result
    return indexed


def energy_values(reaction: dict, quantities: Mapping[str, dict]) -> dict:
    """Read the collision binding and values retained by the energy calculation."""
    calculations = quantities
    margin = calculations.get("collision_energy_margin_eV", {})
    incident: dict = next((term for term in margin.get("inputs", ()) if "input" in term), {})
    incident_energy = incident.get("energy_eV")
    entrance = None
    if "input" in incident and not all(
        incident.get(role) for role in ("projectile_state", "target_state")
    ):
        entrance = " + ".join(
            term["species"] if term["n"] == 1 else f"{term['n']:g} {term['species']}"
            for term in reaction["reactants"]
        )
    return {
        "collision_entrance": entrance,
        "projectile_state": incident.get("projectile_state"),
        "target_state": incident.get("target_state"),
        "incident_energy_eV": incident_energy,
        "incident_energy_frame": incident.get("frame"),
        "target_at_rest": incident.get("target_at_rest"),
        "relative_collision_energy_eV": margin.get("conditions", {}).get(
            "relative_collision_energy_eV"
        ),
        "state_energy_difference_eV": calculations.get("state_energy_difference_eV", {}).get(
            "value"
        ),
        "total_internal_state_difference_eV": calculations.get(
            "total_internal_state_difference_eV", {}
        ).get("value"),
        "collision_energy_margin_eV": margin.get("value"),
        "collision_input": incident.get("input"),
        **{key: calculations[key]["value"] for key in _GROUP_ENERGY_COLUMNS if key in calculations},
        **{
            key: calculations[key]["value"]
            for key in DECLARED_COLLISION_MARGINS
            if key in calculations
        },
    }


def saved_collision_margins(quantities: Mapping[str, dict]) -> tuple[float, ...]:
    """Return the distinct numerical residuals already compared for this branch."""
    margin = quantities.get("collision_energy_margin_eV", {})
    return tuple(
        sorted(
            {
                value
                for item in (margin, *margin.get("alternatives", ()))
                if (value := item.get("value")) is not None
            }
        )
    )


def saved_declared_collision_intervals(
    quantities: Mapping[str, dict],
) -> tuple[tuple[float, float], ...]:
    """Pair the two retained bounds by their scientific record."""
    calculations = quantities
    limits = []
    for quantity in DECLARED_COLLISION_MARGINS:
        result = calculations.get(quantity, {})
        limits.append(
            {
                refs: item["value"]
                for item in (result, *result.get("alternatives", ()))
                if item.get("value") is not None
                and (
                    refs := tuple(
                        term["record_ref"] for term in item["inputs"] if "record_ref" in term
                    )
                )
            }
        )
    lower, upper = limits
    return tuple(sorted({(lower[ref], upper[ref]) for ref in lower.keys() & upper.keys()}))


def reaction_table(
    payload: dict,
    *,
    reactions: list[dict] | None = None,
) -> str:
    """Provide the compact index used to find and cross-reference candidates."""
    reactions = payload["reactions"] if reactions is None else reactions
    enabled = saved_reaction_judgments(payload)
    names = tuple(name for name in _INDEX_JUDGMENTS if name in enabled)
    if any("energy_comparison" in row["assessments"] for row in payload["reactions"]):
        names = (*names, "energy_comparison")
    columns = tuple(f"{name}_verdict" for name in names)
    level_columns = (
        LEVEL_RESOLUTION_COLUMNS if any(row.get("level_resolution") for row in reactions) else ()
    )
    rows = (
        identity
        | {
            column: reaction["assessments"].get(name, {}).get("verdict")
            for name, column in zip(names, columns, strict=True)
        }
        | level_resolution_fields(reaction)
        for identity, reaction in _reaction_rows(payload, reactions)
    )
    return csv_text(rows, (*_IDENTITY, *columns, *level_columns, "id"))


def reaction_observable_table(payload: dict) -> str | None:
    """List condition-specific reaction quantities with one row per declaration."""
    matched = []
    quantities = {}
    for reaction in payload["reactions"]:
        if rows := list(reaction_observable_rows(reaction)):
            matched.append(reaction)
            quantities[reaction["id"]] = rows
    if not matched:
        return None
    return csv_text(
        (
            identity | row
            for identity, reaction in _reaction_rows(payload, matched)
            for row in quantities[reaction["id"]]
        ),
        (*_IDENTITY, *_OBSERVABLE_COLUMNS, "id"),
    )


def judgment_tables(
    payload: dict,
    *,
    reactions: list[dict] | None = None,
    judgment: str | None = None,
) -> dict[str, str]:
    """One reaction table per recorded judgment, with its own values and work."""
    reactions = payload["reactions"] if reactions is None else reactions
    rows = _reaction_rows(payload, reactions)
    quantities = energy_quantity_index(payload)
    names = (
        [judgment]
        if judgment is not None and judgment in saved_reaction_judgments(payload)
        else _judgment_names(payload["reactions"], judgment)
    )
    columns = dict(_JUDGMENT_COLUMNS)
    level_columns = (
        LEVEL_RESOLUTION_COLUMNS if any(row.get("level_resolution") for row in reactions) else ()
    )
    if any(GROUP_ENERGY_LOWER in quantities.get(item["id"], {}) for item in payload["reactions"]):
        columns["energy"] = (*columns["energy"], *_GROUP_ENERGY_COLUMNS)
    if any(
        "delta_h_standard_eV" in quantities.get(item["id"], {}) for item in payload["reactions"]
    ):
        columns["thermochemistry"] = (*columns["thermochemistry"], *_STANDARD_ENTHALPY_COLUMNS)
    return {
        name: csv_text(
            (
                identity
                | _claim_fields(claim)
                | _judgment_values(reaction, name, quantities.get(reaction["id"], {}))
                | level_resolution_fields(reaction)
                for identity, reaction in rows
                if (claim := reaction["assessments"].get(name)) is not None
            ),
            (*_IDENTITY, *_CLAIM[:3], *columns.get(name, ()), *_CLAIM[3:], *level_columns, "id"),
        )
        for name in names
    }


def state_table(payload: dict) -> str:
    """List the exact represented species and levels available in the result."""
    labels, states = _state_rows(payload)
    rows = (
        {
            "state": labels[state["id"]],
            "phase": state["phase"],
            "kind": state["state"]["kind"],
            "scope": state["state"]["scope"],
            "lifetime_class": state["state_axes"]["lifetime_class"],
            "identity_scope": state["identity_scope"],
            "structure": state["structure"],
            "id": state["id"],
        }
        for state in states
    )
    return csv_text(
        rows,
        ("state", "phase", "kind", "scope", "lifetime_class", "identity_scope", "structure", "id"),
    )


def state_judgment_tables(
    payload: dict, *, judgment: str | None = None, verdict: str | None = None
) -> dict[str, str]:
    """Keep individual state claims separate from claims about reactions."""
    if verdict is not None and verdict not in VERDICTS:
        raise ValueError(f"unknown verdict: {verdict}")
    labels, states = _state_rows(payload)
    names = _judgment_names(states, judgment)
    return {
        name: csv_text(
            (
                {"state": labels[state["id"]], "id": state["id"]} | _claim_fields(claim)
                for state in states
                if (claim := state["assessments"].get(name)) is not None
                and (verdict is None or claim["verdict"] == verdict)
            ),
            ("state", *_CLAIM, "id"),
        )
        for name in names
    }


def state_judgment_stem(judgment: str) -> str:
    return "state-support" if judgment == "state" else f"state-{judgment}"


def _judgment_names(subjects: Iterable[dict], judgment: str | None) -> list[str]:
    names = {name for subject in subjects for name in subject["assessments"]}
    if judgment is None:
        return sorted(names)
    return [judgment] if judgment in names else []


def _state_rows(payload: dict) -> tuple[dict[str, str], list[dict]]:
    labels = state_labels(payload)
    states = sorted(payload["states"], key=lambda state: (labels[state["id"]], state["id"]))
    return labels, states


def _reaction_rows(payload: dict, reactions: Iterable[dict]) -> list[tuple[dict, dict]]:
    names = state_labels(payload)
    rows = [
        (
            {name: reaction.get(name) for name in (*_IDENTITY[1:], "id")}
            | {"equation": reaction_equation(reaction, names)},
            reaction,
        )
        for reaction in reactions
    ]
    return sorted(
        rows,
        key=lambda row: (row[0]["family"], row[0]["process"], row[0]["equation"], row[0]["id"]),
    )


def _claim_fields(claim: dict) -> dict:
    return {
        "verdict": claim["verdict"],
        "label": claim.get("label"),
        "proposition": claim.get("proposition"),
        "reason": claim.get("message"),
        "scope": claim.get("scope"),
        "blocking_causes": " | ".join(claim.get("blocking_causes", ())),
        "basis": " | ".join(claim.get("basis", ())),
        "depends_on": " | ".join(
            f"{state} / {judgment}" for state, judgment in claim.get("dependencies", ())
        ),
        "next_steps": _requirement_text(claim.get("requirements", ())),
    }


def _requirement_text(requirements: Iterable[dict]) -> str:
    return " | ".join(
        " · ".join(
            part
            for part in (
                f"{work['quantity']} ({work['target']})",
                f"paired state {work['related_state']}" if work.get("related_state") else None,
                work["responsibility"],
                work.get("reason"),
            )
            if part
        )
        for work in requirements
    )


def _judgment_values(reaction: dict, name: str, quantities: Mapping[str, dict]) -> dict:
    if name == "energy":
        values = energy_values(reaction, quantities)
        return {
            key: value for key, value in values.items() if key not in DECLARED_COLLISION_MARGINS
        }
    if name == "energy_comparison":
        values = energy_values(reaction, quantities)
        return {key: values[key] for key in _JUDGMENT_COLUMNS[name] if key in values}
    if name == "thermochemistry":
        thermal = {}
        for quantity, calculation in quantities.items():
            if calculation["status"] == "available":
                thermal[quantity] = calculation["value"]
                thermal.update(calculation["conditions"])
        return {
            quantity: thermal[quantity]
            for quantity in (*_THERMOCHEMISTRY_COLUMNS, *_STANDARD_ENTHALPY_COLUMNS)
            if quantity in thermal
        }
    if name == "kinetics":
        use = quantities["rate_coefficient"]
        return {
            "numerical_use": use.get("status"),
            "quantity": use.get("kind"),
            "value": use.get("value"),
            "unit": use.get("unit"),
            "dataset_id": use.get("dataset_id"),
            "next_steps": _requirement_text(use.get("requirements", ())),
        }
    return {}


def csv_text(rows: Iterable[dict], columns: tuple[str, ...]) -> str:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()
