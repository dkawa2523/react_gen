"""Project scientific identities and saved judgments for all figure consumers."""

from __future__ import annotations

from reactgen.figures.path_data import path_data, reaction_topology
from reactgen.figures.science import science_data
from reactgen.presentation import exploration_status_text, reaction_equation, saved_target_id
from reactgen.propositions import enabled_stage_judgments, judgment_propositions
from reactgen.reaction_selection import saved_scope_processes, view_scope
from reactgen.reaction_tables import state_labels
from reactgen.view_request import NETWORKS, ViewSelectionError, filter_reactions


def _rows(document: dict, labels: dict, kind: str) -> dict:
    coverage = (
        {
            row["target"]: row["disposition"]
            for row in document.get("delivery", {}).get("coverage", ())
        }
        if kind == "report"
        else {}
    )
    rows = {}
    for number, row in enumerate(sorted(document["reactions"], key=lambda r: r["id"]), 1):
        rid = row["id"]
        projected = {
            **{k: row[k] for k in ("family", "process", "depth")},
            **reaction_topology(row),
            "number": f"R{number:04d}",
            "equation": reaction_equation(row, labels),
        }
        claims = row["assessments"]
        if kind == "report":
            projected["processScope"] = sorted(saved_scope_processes(row))
            projected["disposition"] = coverage.get(
                rid, "outside_requested_scope" if "delivery" in document else ""
            )
            projected["assessments"] = {
                k: {field: v[field] for field in ("proposition", "verdict", "message")}
                | (
                    {"energy_constraint": v["energy_constraint"]}
                    if "energy_constraint" in v
                    else {}
                )
                for k, v in claims.items()
            }
        elif kind == "screening-outcomes":
            projected["assessments"] = {k: {"verdict": v["verdict"]} for k, v in claims.items()}
        elif kind == "energy-profile":
            projected["assessments"] = {
                "conservation": {"verdict": claims["conservation"]["verdict"]}
            }
        rows[rid] = projected
    return rows


def _initial(document: dict, kind: str, options: dict) -> dict:
    query = dict(options)
    scope = view_scope(options.get("scope"), has_delivery="delivery" in document, kind=kind)
    selected = filter_reactions(document, query, scope)
    states = {state["id"] for state in document["states"]}
    for key in ("start_state", "via_state", "target"):
        if key in query:
            query[key] = saved_target_id(document, query[key])
            if query[key] not in states:
                raise ViewSelectionError(f"unknown {key} in the saved result: {query[key]}")
    if "seeds" in query:
        query["seeds"] = sorted({saved_target_id(document, seed) for seed in query["seeds"]})
        if missing := set(query["seeds"]) - states:
            raise ViewSelectionError(f"unknown supply states: {sorted(missing)}")
    return query | {
        "scope": scope,
        "ids": [r["id"] for r in selected],
        "filtered": bool(set(options) - {"scope", "format"}),
    }


def figure_model(document: dict, kind: str, options: dict) -> dict:
    initial = _initial(document, kind, options)
    selection = document["delivery"]["selection"] if "delivery" in document else {}
    verdicts = selection.get("verdicts", {})
    groups = [
        name for stage in enabled_stage_judgments(document["input"]).values() for name in stage
    ]
    names = state_labels(document)
    order = {
        proposition: i
        for i, group in enumerate(groups)
        for proposition in judgment_propositions(group)
    }
    gates = [
        {"group": groups[order[k]], "proposition": k, "verdict": verdicts[k]}
        for k in sorted(verdicts, key=lambda key: (order[key], key))
    ]
    return {
        "name": " + ".join(document["input"]["gases"]) or "Reaction",
        "rows": _rows(document, names, kind),
        "layers": groups,
        "gates": gates,
        "delivered": document.get("delivery", {}).get("reaction_ids"),
        "initial": initial,
        "path": path_data(document, names),
        **({"science": science_data(document, names, kind)} if kind not in NETWORKS else {}),
        "conditions": document["input"]["conditions"],
        "exploration": exploration_status_text(
            document["metadata"]["generation"], document["input"]["limits"]
        ),
    }
