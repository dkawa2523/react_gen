"""Project qualified saved quantities onto comparable reaction endpoints and atomic levels."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from math import fsum, isclose, isfinite

from reactgen.model import ELECTRON
from reactgen.presentation import saved_target_id
from reactgen.reaction_tables import energy_quantity_index, energy_values
from reactgen.record_index import ScientificRecordIndex, record_quantity, scientific_record_index
from reactgen.records import normalized_formation_reference
from reactgen.thermo import complete_formation_reference, formation_state_reference

# In a threshold diagram each explicitly bound neutral ground and a free electron
# have zero energy. Both sides must have the same inventory of neutral references.
_THRESHOLD = "Separated neutral ground states; free electron at threshold"
_Offset = tuple[str, float]
_Levels = dict[str, tuple[str, float]]


def _point(row: dict) -> bool:
    return (
        row.get("status") == "available"
        and row.get("unit") == "eV"
        and isinstance(row.get("value"), int | float)
        and isfinite(row["value"])
    )


def _fixed(state: dict) -> bool:
    return (
        state["phase"] == "gas"
        and state["state"]["scope"] == "level"
        and state["identity_scope"] != "composition"
        and state.get("assessments", {}).get("identity", {}).get("verdict") == "pass"
    )


def _formation_basis(index: ScientificRecordIndex, term: dict, charge: int) -> str | None:
    record = index.get((term["target"], term["record_id"]), {}).get(term["record_ref"])
    prop = record_quantity(record, term["quantity"]) if record else None
    raw_ref = prop.get("formation_reference") if prop else None
    ref = formation_state_reference(normalized_formation_reference(raw_ref), charge)
    if ref and ref.temperature_K == 0 and complete_formation_reference(ref, charge, all_gas=True):
        pressure = (
            f"{ref.standard_pressure_Pa} Pa"
            if ref.standard_pressure_Pa is not None
            else "pressure unspecified"
        )
        return f"Standard elements at 0 K ({pressure})"
    return None


def _offset(term: dict) -> tuple[str, str, float] | None:
    # Input directions are those already bound by the saved energy model:
    # E(excited) - E(lower), E(cation) - E(neutral), E(neutral) - E(anion).
    target, other = term["target"], term.get("related_state")
    if not other:
        return None
    value = term["value_eV"]
    if term["quantity"] == "excitation_energy_eV":
        return target, other, value
    if term["quantity"] == "ionization_energy_eV":
        return other, target, value
    if term["quantity"] == "electron_affinity_eV":
        return other, target, -value
    return None


def _selected_terms(
    quantities: dict, document: dict, index: ScientificRecordIndex, *, formation: bool
) -> Iterable[dict]:
    names = {"excitation_energy_eV", "electron_affinity_eV", "ionization_energy_eV"}
    if formation:
        names.add("enthalpy_formation_eV")
    for values in quantities.values():
        gap = values.get("total_internal_state_difference_eV", {})
        if _point(gap):
            yield from (
                t
                for t in gap.get("inputs", ())
                if t.get("quantity") in names and "value_eV" in t and "target" in t
            )
    # Explicit state-property requests often bind a partner or a reference and
    # consequently do not appear in the unpaired reaction-baseline index.
    sources = {
        (target, ref): (identifier, record)
        for (target, identifier), records in index.items()
        for ref, record in records.items()
    }
    for q in document["quantity_results"].values():
        req = q["request"]
        if req["quantity"] not in names or not _point(q):
            continue
        for ref in q["selected_record_refs"]:
            source = sources.get((req["target"], ref))
            if not source:
                continue
            identifier, record = source
            prop = record_quantity(record, req["quantity"])
            if not prop or prop.get("qualifier"):
                continue
            other = req.get("related_state") or prop.get("related_state")
            yield {
                "target": req["target"],
                "quantity": req["quantity"],
                "value_eV": q["value"],
                "record_id": identifier,
                "record_ref": ref,
                "related_state": saved_target_id(document, other) if other else None,
            }


def _state_energies(states: dict[str, dict], terms: Iterable[dict], index: ScientificRecordIndex):
    offsets: defaultdict[str, set[_Offset]] = defaultdict(set)
    formations: defaultdict[str, defaultdict[str, set[float]]] = defaultdict(
        lambda: defaultdict(set)
    )
    for term in terms:
        state = states.get(term["target"])
        if not state or not _fixed(state):
            continue
        relation = _offset(term)
        if relation:
            child, parent, value = relation
            if child != parent and parent in states and child in states and _fixed(states[child]):
                offsets[child].add((parent, value))
        elif term["quantity"] == "enthalpy_formation_eV":
            basis = _formation_basis(index, term, state["charge"])
            if basis:
                formations[basis][state["id"]].add(term["value_eV"])

    return _ground_offsets(states, offsets), {
        basis: {sid: next(iter(vals)) for sid, vals in entries.items() if len(vals) == 1}
        for basis, entries in formations.items()
    }


def _ground_offsets(states: dict, offsets: dict[str, set[_Offset]]) -> _Levels:
    grounds = {
        key: (key, 0.0)
        for key, state in states.items()
        if _fixed(state) and state["charge"] == 0 and state["state"]["kind"] == "ground"
    }
    unresolved = set(offsets) - grounds.keys()
    # Only resolve a state after all of its qualified origins have been reconciled.
    # Unanchored or contradictory cycles stay unavailable.
    while unresolved:
        solved = {}
        for child in unresolved:
            origins = offsets[child]
            if all(parent in grounds for parent, _ in origins):
                values = sorted((grounds[p][0], grounds[p][1] + n) for p, n in origins)
                first, last = values[0], values[-1]
                if first[0] == last[0] and isclose(first[1], last[1], abs_tol=1e-9):
                    solved[child] = first
        if not solved:
            break
        grounds.update(solved)
        unresolved.difference_update(solved)
    return grounds


def _bound_levels(
    states: dict, grounds: _Levels, names: dict, quantities: dict
) -> tuple[dict, dict]:
    """An atomic level is below its ionization limit on the same threshold reference.

    Use the actual next-charge ground, preserving nuclear identity through the bound
    offset chain. Excited levels above threshold and unknown continua are excluded.
    The plotted zero is the ground of the same ionization stage (NIST ASD convention).
    """
    limits: defaultdict[tuple, set[float]] = defaultdict(set)
    for sid, (root, energy) in grounds.items():
        state = states[sid]
        if state["state"]["kind"] == "ground":
            limits[root, state["charge"]].add(energy)
    levels, issues = {}, {}
    for sid, (root, energy) in grounds.items():
        state = states[sid]
        assignment = quantities.get(sid, {}).get("electronic_state_assignment", {})
        j = assignment.get("j") if assignment.get("status") == "available" else None
        charge = state["charge"]
        baseline = limits[root, charge]
        continuum = limits[root, charge + 1]
        if (
            sum(state["composition"].values()) != 1
            or state["assessments"].get("state", {}).get("verdict") != "pass"
        ):
            issues[sid] = "Requires a supported atomic state"
            continue
        if j is None:
            issues[sid] = "No selected atomic level assignment with J"
            continue
        if len(baseline) != 1 or len(continuum) != 1:
            issues[sid] = "No common ground and ionization-limit reference"
            continue
        ground = next(iter(baseline))
        if ground <= energy < next(iter(continuum)):
            levels[sid] = [j, energy - ground, names[sid]]
        else:
            issues[sid] = "Level outside the bound interval"
    return levels, issues


def _inventory(side: list[dict], grounds: _Levels) -> Counter:
    reduced: Counter = Counter()
    for t in side:
        sid = t["species"]
        if sid != ELECTRON:
            reduced[grounds[sid][0]] += t["n"]
    return reduced


def _side_energy(side: list[dict], levels: Mapping[str, float]) -> float:
    return fsum(t["n"] * levels[t["species"]] for t in side if t["species"] != ELECTRON)


def _side_label(side: list[dict], names: dict) -> str:
    heavy = [t for t in side if t["species"] != ELECTRON]
    return " + ".join(
        (f"{t['n']:g} " if t["n"] != 1 else "") + names[t["species"]] for t in heavy or side
    )


def _endpoint(
    reaction: dict,
    gap: dict,
    grounds: _Levels,
    bases: dict[str, dict],
    names: dict,
    qualified: set[str],
) -> tuple[dict, str]:
    if not _point(gap):
        return {}, gap.get("reason") or "No qualified total internal energy difference"
    if reaction.get("surface") or reaction.get("third_body"):
        return {}, "External exchange or stabilization endpoint not resolved"
    left, right = reaction["reactants"], reaction["products"]
    participants = {t["species"] for t in (*left, *right)} - {ELECTRON}
    if not participants <= qualified:
        return {}, "Unresolved participant identity, phase or level"
    mismatch = False
    matched = {}
    for basis, values in bases.items():
        if not participants <= values.keys():
            continue
        if basis == _THRESHOLD and _inventory(left, grounds) != _inventory(right, grounds):
            continue
        a, b = _side_energy(left, values), _side_energy(right, values)
        if not isclose(b - a, gap["value"], rel_tol=1e-9, abs_tol=1e-8):
            mismatch = True
            continue
        matched[basis] = [a, b]
    if matched:
        # A reaction can be on both the threshold and formation scales. Keep
        # the other qualified scales for routes whose co-reactants require them.
        basis = next(iter(matched))
        return {
            "left": matched[basis][0],
            "right": matched[basis][1],
            "a": _side_label(left, names),
            "b": _side_label(right, names),
            "basis": basis,
            "other_bases": sorted(matched.keys() - {basis}),
        }, ""
    return (
        {},
        "Endpoint difference disagrees with reference"
        if mismatch
        else "No common endpoint reference",
    )


def _atomic_transition(
    r: dict,
    levels: dict,
    issues: dict,
    grounds: _Levels,
    states: dict,
    gap: dict,
) -> tuple[str, str] | str:
    if r["family"] != "electron" or r.get("surface") or r.get("third_body"):
        return "Outside isolated atomic electron collisions"
    sides = [r["reactants"], r["products"]]
    heavy = [[t for t in side if t["species"] != ELECTRON] for side in sides]
    if not all(len(side) == 1 and side[0]["n"] == 1 for side in heavy):
        return "Requires one heavy participant on each side"
    a, b = (side[0]["species"] for side in heavy)
    if a == b:
        return "Unchanged internal level"
    if states[a]["charge"] != states[b]["charge"] or not all(
        sum(t["n"] for t in side if t["species"] == ELECTRON) == 1 for side in sides
    ):
        return "Different ionization stage or electron inventory"
    for sid in (a, b):
        if sid not in levels:
            return issues.get(sid, "Unresolved atomic identity or level energy")
    if grounds[a][0] != grounds[b][0]:
        return "Different atomic references"
    delta = levels[b][1] - levels[a][1]
    if gap.get("status") == "conflict" or (
        _point(gap) and not isclose(delta, gap["value"], rel_tol=1e-9, abs_tol=1e-8)
    ):
        return "Conflicting reaction difference and level separation"
    return a, b


def _entrance(reaction: dict, quantities: dict, names: dict) -> str:
    en = energy_values(reaction, quantities)
    binding = en["projectile_state"], en["target_state"]
    if all(p in names for p in binding):
        pair = " + ".join(names[p] for p in binding)
    else:
        pair = " + ".join(
            (f"{t['n']:g} " if t["n"] != 1 else "") + names[t["species"]]
            for t in reaction["reactants"]
        )
    com, incident = en["relative_collision_energy_eV"], en["incident_energy_eV"]
    frame = en["incident_energy_frame"]
    if incident is not None and (com is None or frame != "com"):
        pair += f" · {incident} eV {frame or '(frame unknown)'}"
        if frame == "lab" and en["target_at_rest"]:
            pair += " (stationary target)"
    if com is not None:
        pair += f" · {com} eV COM"
    return pair


def science_data(document: dict, names: dict, kind: str) -> dict:
    """Project just the quantities consumed by a standalone figure or the full report."""
    quantities = energy_quantity_index(document)
    reactions = document["reactions"]
    data: dict[str, dict] = {}
    if kind in {"report", "screening-outcomes", "level-diagram"}:
        data["entrance"] = {
            r["id"]: _entrance(r, quantities.get(r["id"], {}), names) for r in reactions
        }
    if kind == "screening-outcomes":
        return data

    states = {s["id"]: s for s in document["states"]}
    index = scientific_record_index(document)
    terms = _selected_terms(quantities, document, index, formation=kind != "level-diagram")
    grounds, formation = _state_energies(states, terms, index)
    if kind in {"report", "energy-profile"}:
        bases = {
            _THRESHOLD: {sid: v for sid, (_, v) in grounds.items()},
            **dict(sorted(formation.items())),
        }
        qualified = {sid for sid, state in states.items() if _fixed(state)}
        endpoints, missing = {}, {}
        for reaction in reactions:
            rid = reaction["id"]
            gap = quantities.get(rid, {}).get("total_internal_state_difference_eV", {})
            point, reason = _endpoint(reaction, gap, grounds, bases, names, qualified)
            if point:
                endpoints[rid] = point
            else:
                missing[rid] = reason
        data.update(
            endpoints=endpoints,
            missing=missing,
            state_energies={b: {**e, ELECTRON: 0.0} for b, e in bases.items()},
        )
    if kind in {"report", "level-diagram"}:
        levels, issues = _bound_levels(states, grounds, names, quantities)
        transitions, level_missing = {}, {}
        for reaction in reactions:
            rid = reaction["id"]
            gap = quantities.get(rid, {}).get("total_internal_state_difference_eV", {})
            transition = _atomic_transition(reaction, levels, issues, grounds, states, gap)
            if isinstance(transition, str):
                level_missing[rid] = transition
            else:
                transitions[rid] = list(transition)
        data.update(levels=levels, transitions=transitions, level_missing=level_missing)
    return data
