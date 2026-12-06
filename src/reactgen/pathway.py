"""Pure target-centred reachability over reaction hypergraphs."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from heapq import heappop, heappush

from reactgen.model import stoichiometric_sum
from reactgen.outcomes import state_claim_references


@dataclass(frozen=True)
class Reachability:
    """Minimum AND-hypergraph distance from explicitly available states."""

    state_layers: dict[str, int]
    reaction_layers: dict[str, int]


def feed_state_ids(states: list[dict]) -> tuple[str, ...]:
    """Return explicitly marked particle supplies; seed electrons are not assumed."""

    return tuple(sorted(state["id"] for state in states if "feed" in state.get("classes", [])))


def reaction_reachability(
    states: list[dict],
    reactions: list[dict],
    *,
    seeds: Iterable[str] | None = None,
) -> Reachability:
    """Compute minimum production layers without using candidate generation depth.

    A reaction is reachable only after every explicit reactant is reachable. Only
    positive net products introduce a new state, so elastic and identity-preserving
    collisions cannot manufacture a pathway.
    """

    state_ids = {state["id"] for state in states}
    selected_seeds = feed_state_ids(states) if seeds is None else tuple(sorted(set(seeds)))
    unknown = set(selected_seeds) - state_ids
    if unknown:
        raise ValueError("unknown pathway seed states: " + ", ".join(sorted(unknown)))
    return _indexed_reachability(state_ids, reactions, selected_seeds)


def _indexed_reachability(
    state_ids: set[str], reactions: list[dict], seeds: tuple[str, ...]
) -> Reachability:
    """Settle each state once; an edge waits for every explicit reactant.

    Unit hyperedge cost and max-reactant depth are monotone, so a priority queue
    settles minimum AND depth without repeatedly scanning the complete network.
    """
    by_id = {reaction["id"]: reaction for reaction in reactions}
    remaining = {
        reaction["id"]: {term["species"] for term in reaction["reactants"]}
        for reaction in reactions
    }
    consumers: dict[str, list[str]] = {}
    for reaction_id, reactants in remaining.items():
        for state_id in reactants:
            consumers.setdefault(state_id, []).append(reaction_id)
    state_layers = dict.fromkeys(seeds, 0)
    reaction_layers: dict[str, int] = {}
    pending = [(0, state_id) for state_id in seeds]
    settled: set[str] = set()

    for reaction_id, reactants in remaining.items():
        if not reactants:
            _activate_reaction(
                by_id[reaction_id], state_ids, state_layers, reaction_layers, pending
            )
    while pending:
        layer, state_id = heappop(pending)
        if state_id in settled or layer != state_layers[state_id]:
            continue
        settled.add(state_id)
        for reaction_id in consumers.get(state_id, ()):
            remaining[reaction_id].discard(state_id)
            if not remaining[reaction_id]:
                _activate_reaction(
                    by_id[reaction_id], state_ids, state_layers, reaction_layers, pending
                )
    return Reachability(state_layers, reaction_layers)


def _activate_reaction(
    reaction: dict,
    state_ids: set[str],
    state_layers: dict[str, int],
    reaction_layers: dict[str, int],
    pending: list[tuple[int, str]],
) -> None:
    layer = _reaction_layer(reaction, state_layers)
    reaction_layers[reaction["id"]] = layer
    for product in _positive_products(reaction).intersection(state_ids):
        if product not in state_layers or layer < state_layers[product]:
            state_layers[product] = layer
            heappush(pending, (layer, product))


def _reaction_layer(reaction: dict, state_layers: dict[str, int]) -> int:
    return 1 + max((state_layers[term["species"]] for term in reaction["reactants"]), default=0)


def analyze_pathways(
    states: list[dict],
    reactions: list[dict],
    *,
    seeds: Iterable[str] | None = None,
) -> dict:
    """Index possible paths without an assumption about incident collision energy.

    Optional selection predicates are applied to reactions before this traversal.
    Rejected channel declarations or kinetic data do not refute the equation.
    """
    supplied = feed_state_ids(states) if seeds is None else tuple(sorted(set(seeds)))
    excluded, excluded_seeds = candidate_exclusions(states, reactions, supplied)
    graph = _pathway_mode(
        states, reactions, tuple(s for s in supplied if s not in excluded_seeds), excluded
    )
    if excluded_seeds:
        graph["excluded_seeds"] = excluded_seeds
    return {
        "seeds": list(supplied),
        "candidate": graph,
    }


def pathway_query(document: dict, reactions: list[dict] | None) -> dict:
    """Reuse the saved graph, or derive reachability within a selected reaction set."""
    if reactions is None:
        return document["pathways"]
    return analyze_pathways(
        document["states"],
        reactions,
        seeds=document["metadata"]["supply_state_ids"],
    )


def _participant_references(
    participants: set[str], references: dict[str, list[dict]]
) -> list[dict]:
    return [
        note for state in sorted(participants & references.keys()) for note in references[state]
    ]


def validate_saved_pathway_graph(states: list[dict], reactions: list[dict], analysis: dict) -> None:
    """Check saved AND distances, positive net producers and the supporting assessments."""
    excluded, excluded_seeds = candidate_exclusions(states, reactions, analysis["seeds"])
    if not _valid_pathway_mode(
        reactions, analysis["candidate"], analysis["seeds"], excluded, excluded_seeds
    ):
        raise ValueError("saved pathway index contradicts its edge set and supply")


def _valid_pathway_mode(
    reactions: list[dict],
    saved: dict,
    seeds: list[str],
    excluded: dict[str, list[dict]],
    excluded_seeds: dict[str, list[dict]],
) -> bool:
    if not _same_notes(saved["excluded"], excluded) or not _same_notes(
        saved.get("excluded_seeds", {}), excluded_seeds
    ):
        return False
    state_layers = dict.fromkeys(set(seeds) - excluded_seeds.keys(), 0)
    reaction_layers: dict[str, int] = {}
    producers: dict[str, list[str]] = {}
    unresolved = {}
    for reaction in reactions:
        reaction_id = reaction["id"]
        if reaction_id in excluded or reaction["depth"] == 0:
            continue
        if notes := _unresolved_edge(reaction):
            unresolved[reaction_id] = notes
        if not all(term["species"] in saved["state_layers"] for term in reaction["reactants"]):
            continue
        layer = _reaction_layer(reaction, saved["state_layers"])
        reaction_layers[reaction_id] = layer
        for state_id in _positive_products(reaction):
            producers.setdefault(state_id, []).append(reaction_id)
            state_layers[state_id] = min(state_layers.get(state_id, layer), layer)
    # A non-seed's minimum producer must depend on strictly earlier states.
    # This rules out self-supporting cycles without running another traversal.
    return (
        saved["state_layers"] == state_layers
        and saved["reaction_layers"] == reaction_layers
        and saved["producer_ids"] == {state: sorted(ids) for state, ids in producers.items()}
        and _same_notes(saved["unresolved"], unresolved)
    )


def _same_notes(saved: dict, expected: dict) -> bool:
    return saved.keys() == expected.keys() and all(
        len(saved[key]) == len(items) and all(item in saved[key] for item in items)
        for key, items in expected.items()
    )


def candidate_exclusions(
    states: list[dict], reactions: list[dict], seeds: Iterable[str]
) -> tuple[dict[str, list[dict]], dict[str, list[dict]]]:
    """Exclude only refuted equations, participant states and intrinsic exit models."""
    propositions = {
        "element_charge_conservation",
        "equation_consistency",
        "intrinsic_energy_balance",
    }
    excluded: dict[str, list[dict]] = {}
    for reaction in reactions:
        references = [
            {"assessment": name, "proposition": assessment["proposition"]}
            for name, assessment in reaction.get("assessments", {}).items()
            if assessment.get("proposition") in propositions and assessment.get("verdict") == "fail"
        ]
        if references:
            excluded[reaction["id"]] = references
    refuted = state_claim_references(states, "fail")
    if refuted:
        for reaction in reactions:
            if reasons := _participant_references(_participants(reaction), refuted):
                excluded.setdefault(reaction["id"], []).extend(reasons)
    return excluded, {state: refuted[state] for state in seeds if state in refuted}


def _pathway_mode(
    states: list[dict],
    reactions: list[dict],
    seeds: tuple[str, ...],
    excluded: dict[str, list[dict]],
) -> dict:
    # Depth zero reactions were kept for scientific inspection only, e.g. a
    # requested branch beyond an exploration limit. They supply no downstream states.
    eligible = [
        reaction
        for reaction in reactions
        if reaction["depth"] > 0 and reaction["id"] not in excluded
    ]
    reachability = reaction_reachability(states, eligible, seeds=seeds)
    producers = _producer_index(eligible, reachability)
    unresolved = {r["id"]: notes for r in eligible if (notes := _unresolved_edge(r))}
    return {
        "state_layers": dict(sorted(reachability.state_layers.items())),
        "reaction_layers": dict(sorted(reachability.reaction_layers.items())),
        "producer_ids": {key: sorted(value) for key, value in sorted(producers.items())},
        "excluded": dict(sorted(excluded.items())),
        "unresolved": dict(sorted(unresolved.items())),
    }


def _unresolved_edge(reaction: dict) -> list[dict]:
    # Keep undecided basic premises inspectable on a possible route. Optional
    # incident conditions and kinetic data are outside the basic graph.
    notes = [
        {"assessment": name, "proposition": assessment["proposition"]}
        for name, assessment in reaction.get("assessments", {}).items()
        if assessment.get("proposition")
        in {
            "element_charge_conservation",
            "equation_consistency",
            "participant_state_identity",
            "participant_state_support",
            "intrinsic_energy_balance",
        }
        and assessment.get("verdict") == "unknown"
    ]
    if reaction.get("third_body"):
        notes.append({"condition": "third_body_supply_and_energy_exchange"})
    if reaction.get("surface"):
        notes.append({"condition": "surface_exchange_outside_gas_model"})
    return notes


def _producer_index(reactions: list[dict], reachability: Reachability) -> dict[str, list[str]]:
    producers: dict[str, list[str]] = {}
    for reaction in reactions:
        if reaction["id"] in reachability.reaction_layers:
            for state_id in _positive_products(reaction):
                if state_id in reachability.state_layers:
                    producers.setdefault(state_id, []).append(reaction["id"])
    return producers


def minimum_support_reactions(reactions: list[dict], analysis: dict, target: str) -> set[str]:
    """Follow all tied minimum-depth producers and the inputs each requires."""
    selected = analysis["candidate"]
    if target not in selected["state_layers"]:
        return set()
    inputs = {r["id"]: [term["species"] for term in r["reactants"]] for r in reactions}
    seen = set(analysis["seeds"]) - selected.get("excluded_seeds", {}).keys()
    support: set[str] = set()
    pending = [target]
    while pending:
        state = pending.pop()
        if state in seen:
            continue
        seen.add(state)
        for rid in selected["producer_ids"].get(state, ()):
            if selected["reaction_layers"][rid] == selected["state_layers"][state]:
                support.add(rid)
                pending.extend(inputs[rid])
    return support


def _positive_products(reaction: dict) -> set[str]:
    species = {term["species"] for term in reaction["products"]}
    return {state_id for state_id in species if net_stoichiometry(reaction, state_id) > 0}


def _participants(reaction: dict) -> set[str]:
    return {term["species"] for term in (*reaction["reactants"], *reaction["products"])}


def net_stoichiometry(reaction: dict, state_id: str) -> float:
    """Project saved coefficients using the common declared-count arithmetic."""
    return stoichiometric_sum(
        sign * float(term["n"])
        for side, sign in (("products", 1), ("reactants", -1))
        for term in reaction[side]
        if term["species"] == state_id
    )
