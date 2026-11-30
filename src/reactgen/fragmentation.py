"""Identify a fragmented parent, its products and the heavy collision partner.

The same role and charge rules name candidate channels and qualify source
targets. They establish represented particle correspondence, not occurrence,
an activation mechanism or a collision coefficient.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Mapping
from dataclasses import replace

from reactgen.balance import conservation
from reactgen.chemistry import single_charge_partition
from reactgen.model import (
    ELECTRON,
    ReactionCandidate,
    StateCandidate,
    has_negative_electron_count,
    side_key,
    validate_stoichiometric_terms,
)
from reactgen.structure import (
    charge_target_correspondence,
    internal_state_change,
    same_nuclei,
    validate_graph_transformation,
)
from reactgen.transformations import transformation_witnesses

HEAVY_FRAGMENT_MODES = {
    "collision_induced_dissociation": "holding",
    "ion_pair_formation": "holding",
    "projectile_dissociation": "holding",
    "dissociation_with_level_transfer": "level_transfer",
    "dissociative_charge_transfer": "charge_transfer",
    "collisional_detachment": "detachment",
    "dissociative_detachment": "detachment",
    "collision_ionization": "ionization",
}

FragmentInventory = tuple[tuple[StateCandidate, int], ...]
FragmentRoles = tuple[StateCandidate, FragmentInventory, StateCandidate, StateCandidate]


def canonical_fragment_reaction(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> ReactionCandidate:
    """Name a uniquely proved neutral-parent ion-pair exit once.

    An unchanged ion collider and a neutral parent's positive/negative fragments
    are a subset of collision-induced dissociation. Declared maps remain intact
    and cannot be repaired by classification. Electron capture by a cation is
    a separate recombination process.
    """
    if (
        reaction.family not in {"ion", "neutral"}
        or reaction.process not in {"collision_induced_dissociation", "ion_pair_formation"}
        or reaction.third_body is not None
        or reaction.surface is not None
        or reaction.stabilization is not None
    ):
        return reaction
    try:
        validate_stoichiometric_terms(reaction.reactants)
        validate_stoichiometric_terms(reaction.products)
    except ValueError:
        return reaction
    balance = conservation(reaction.reactants, reaction.products, states)
    if (
        balance.missing
        or not balance.elements_conserved
        or not balance.charge_conserved
        or balance.isotope_conflicts
        or balance.isotope_unresolved
    ):
        return reaction
    if any(
        states[term.species].phase != "gas" or has_negative_electron_count(states[term.species])
        for term in (*reaction.reactants, *reaction.products)
    ):
        return reaction
    witnesses = (
        tuple(transformation_witnesses(reaction.transformation))
        if reaction.transformation
        else (None,)
    )
    roles = set()
    for declared in witnesses:
        if collision_fragment_pattern(reaction, states, declared) is not True:
            return reaction
        matches = {
            (parent.id, tuple((state.id, n) for state, n in fragments), collider.id, counterpart.id)
            for parent, fragments, collider, counterpart in collision_fragment_matches(
                reaction, states, declared
            )
            if _ion_pair_exit(parent, fragments)
        }
        if len(matches) != 1:
            return reaction
        roles.update(matches)
    return replace(reaction, process="ion_pair_formation") if len(roles) == 1 else reaction


def _ion_pair_exit(parent: StateCandidate, fragments: FragmentInventory) -> bool:
    """A neutral parent's products contain both ion signs, excluding the collider."""
    return (
        parent.charge == 0
        and sum(state.charge * count for state, count in fragments if state.charge > 0) == 1
        and sum(state.charge * count for state, count in fragments if state.charge < 0) == -1
    )


def collision_fragment_pattern(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    declared: dict | None = None,
) -> bool | None:
    """Check the parent partition and the declared collider/graph correspondence."""
    mode = HEAVY_FRAGMENT_MODES.get(reaction.process)
    matches = tuple(collision_fragment_matches(reaction, states, declared))
    graph = declared if declared is not None and declared.get("kind") == "graph_edit" else None
    if not matches:
        return False
    supported = tuple(match for match in matches if _single_fragment_model(*match, mode))
    if not supported:
        return None
    if graph is None:
        return True
    if mode not in {"holding", "level_transfer"}:
        return False
    # Only the parent participates in the cut. The role match validates the
    # collider's exit, so the collider itself needs no molecular graph.
    replays = {
        validate_graph_transformation(
            (parent,),
            tuple(state for state, count in fragments for _ in range(count)),
            graph,
            process="dissociation",
        )
        for parent, fragments, _, _ in supported
    }
    return True if True in replays else (None if None in replays else False)


def collision_fragment_matches(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    declared: dict | None = None,
) -> Iterator[FragmentRoles]:
    """Enumerate only role assignments satisfying the channel's complete equation."""
    mode = HEAVY_FRAGMENT_MODES.get(reaction.process)
    participants = _fragment_participants(reaction, states, mode, declared)
    if participants is None or mode is None:
        return
    left, right = participants
    for parent, collider in (left, left[::-1]):
        for counterpart, _ in right:
            fragments = tuple(
                (state, count)
                for state, coefficient in right
                if (count := coefficient - (state.id == counterpart.id))
            )
            if declared is not None and not _fragment_roles(
                declared, parent, collider, counterpart, fragments
            ):
                continue
            if reaction.process == "ion_pair_formation" and not _ion_pair_exit(parent, fragments):
                continue
            if _fragment_exit(fragments, parent, collider, counterpart, mode):
                yield parent, fragments, collider, counterpart


def _fragment_participants(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    mode: str | None,
    declared: dict | None,
) -> tuple[tuple[StateCandidate, StateCandidate], FragmentInventory] | None:
    terms = (*reaction.reactants, *reaction.products)
    if (
        mode is None
        or reaction.family not in {"ion", "neutral"}
        or (mode in {"detachment", "charge_transfer"} and reaction.family != "ion")
        or any(
            not float(term.n).is_integer()
            or (term.species != ELECTRON and term.species not in states)
            for term in terms
        )
        or any(term.species == ELECTRON for term in reaction.reactants)
    ):
        return None
    incoming = side_key(reaction.reactants)
    heavy_out = tuple((name, n) for name, n in side_key(reaction.products) if name != ELECTRON)
    outgoing = 1 if mode in {"detachment", "ionization"} else 0
    intact = reaction.process == "collisional_detachment"
    if (
        sum(n for _, n in incoming) != 2
        or sum(n for name, n in side_key(reaction.products) if name == ELECTRON) != outgoing
        or (sum(n for _, n in heavy_out) != 2 if intact else sum(n for _, n in heavy_out) < 3)
    ):
        return None
    if declared is not None:
        count = declared.get("outgoing_electrons", outgoing)
        if type(count) is not int or count != outgoing:
            return None
    left = tuple(states[name] for name, n in incoming for _ in range(int(n)))
    return (left[0], left[1]), tuple((states[name], int(n)) for name, n in heavy_out)


def _fragment_roles(
    declared: dict,
    parent: StateCandidate,
    collider: StateCandidate,
    counterpart: StateCandidate,
    fragments: FragmentInventory,
) -> bool:
    if declared.get("parent") != parent.id or declared.get("collider") != collider.id:
        return False
    if declared.get("kind") == "detachment":
        return (
            len(fragments) == 1
            and fragments[0][1] == 1
            and declared.get("product") == fragments[0][0].id
            and counterpart.key == collider.key
        )
    ids = declared.get("fragments")
    return (
        declared.get("collider_product") == counterpart.id
        and isinstance(ids, list)
        and all(isinstance(item, str) for item in ids)
        and Counter(ids) == {fragment.id: count for fragment, count in fragments}
    )


def _fragment_exit(
    fragments: FragmentInventory,
    parent: StateCandidate,
    collider: StateCandidate,
    counterpart: StateCandidate,
    mode: str,
) -> bool:
    same_collider = (
        charge_target_correspondence(collider, counterpart) is not False
        if mode == "charge_transfer"
        else same_nuclei(collider, counterpart)
    )
    if not same_collider:
        return False
    if not _fragment_inventory_matches(parent, fragments):
        return False
    charge_change = sum(fragment.charge * count for fragment, count in fragments) - parent.charge
    if mode == "charge_transfer":
        return counterpart.charge != collider.charge and (
            charge_change == collider.charge - counterpart.charge
        )
    if mode == "level_transfer":
        return charge_change == 0 and internal_state_change(collider, counterpart)
    if mode == "ionization":
        return (
            parent.charge >= 0
            and charge_change == 1
            and (counterpart.key == collider.key or internal_state_change(collider, counterpart))
        )
    if counterpart.key != collider.key:
        return False
    if mode == "detachment":
        single_fragment = len(fragments) == 1 and fragments[0][1] == 1
        return (
            parent.charge < 0
            and charge_change == 1
            and (
                not single_fragment
                or charge_target_correspondence(parent, fragments[0][0]) is not False
            )
        )
    return charge_change == 0


def _fragment_inventory_matches(parent: StateCandidate, fragments: FragmentInventory) -> bool:
    composition: dict[str, int] = {}
    for fragment, count in fragments:
        if fragment.phase != parent.phase:
            return False
        for element, number in fragment.composition.items():
            composition[element] = composition.get(element, 0) + number * count
    return composition == parent.composition


def _single_fragment_model(
    parent: StateCandidate,
    fragments: FragmentInventory,
    collider: StateCandidate,
    counterpart: StateCandidate,
    mode: str | None,
) -> bool:
    """Limit supported models independently of their conserved inventories."""
    if not single_charge_partition(
        parent.charge, ((state.charge, count) for state, count in fragments)
    ):
        return False
    return mode != "charge_transfer" or abs(collider.charge - counterpart.charge) == 1
