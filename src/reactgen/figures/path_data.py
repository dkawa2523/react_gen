"""Project saved reaction participants, stoichiometry and path eligibility for plotting."""

from __future__ import annotations

from reactgen.model import Term, side_key
from reactgen.outcomes import state_claim_references
from reactgen.pathway import net_stoichiometry


def _side(terms: list[dict]) -> list:
    return list(side_key([Term(**item) for item in terms]))


def reaction_topology(reaction: dict) -> dict:
    left = _side(reaction["reactants"])
    right = _side(reaction["products"])
    net = {state: net_stoichiometry(reaction, state) for state, _ in (*left, *right)}
    consumes = sorted(s for s, value in net.items() if value < 0)
    produces = sorted(s for s, value in net.items() if value > 0)
    # Multiple distinct heavy inputs AND outputs determine a hyperedge, but the
    # stoichiometric equation alone does not identify a pairwise conversion.
    ambiguous = len(set(consumes) - {"e"}) > 1 and len(set(produces) - {"e"}) > 1
    return {
        "left": left,
        "right": right,
        "consumes": consumes,
        "produces": produces,
        "ambiguous": ambiguous,
        "thirdBody": reaction.get("third_body"),
        "surface": reaction.get("surface"),
        "stabilization": reaction.get("stabilization"),
    }


def path_data(document: dict, names: dict) -> dict:
    """Read the saved scope once, retaining reasons even for excluded or unexpanded branches."""
    states = document["states"]
    analysis = document["pathways"]
    generation = document["metadata"]["generation"]
    return {
        "states": names,
        "seeds": analysis["seeds"],
        "excluded": analysis["candidate"]["excluded"],
        "refutedSeeds": state_claim_references(states, "fail"),
        "unresolved": analysis["candidate"]["unresolved"],
        "stateClaims": state_claim_references(states, "unknown"),
        "unexpanded": {
            task["reaction"]: {"depth": task["depth"], "reason": task["reason"]}
            for task in generation.get("unexpanded", ())
            if task.get("operation") == "requested_channel_addition"
        },
    }
