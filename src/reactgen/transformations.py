"""Read retained transformation declarations without judging their physical validity.

State references, role names and alternatives have one representation here.
Process matching owns physical correspondence; population selection owns the
stoichiometric allocation of these declared roles. Graph edits remain raw
scientific declarations and are replayed by the structure owner.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from copy import deepcopy

INPUT_ROLES = frozenset(
    {"parent", "initial", "collider", "target", "donor", "acceptor", "partners"}
)
OUTPUT_ROLES = frozenset(
    {
        "product",
        "final",
        "collider_product",
        "target",
        "donor_product",
        "acceptor_product",
        "partner_products",
        "fragments",
    }
)
_STATE_ROLES = INPUT_ROLES | OUTPUT_ROLES
StateRoles = dict[str, tuple[str, ...] | None]


def _role_states(value: object) -> tuple[str, ...] | None:
    """Read a named occurrence or ordered role list; preserve malformed declarations."""
    if isinstance(value, str):
        return (value,)
    if isinstance(value, list) and value and all(isinstance(state, str) for state in value):
        return tuple(value)
    return None


def state_role_bindings(declaration: dict) -> StateRoles:
    """Project only declared participant roles, keeping invalid values as unresolved."""
    return {
        name: _role_states(value) for name, value in declaration.items() if name in _STATE_ROLES
    }


def transformation_witnesses(declaration: dict) -> tuple[dict, ...]:
    """Expand retained alternative declarations, without choosing a physical mapping."""
    if declaration.get("kind") != "alternatives":
        return (declaration,)
    alternatives = declaration.get("alternatives")
    if (
        not isinstance(alternatives, list)
        or not alternatives
        or any(not isinstance(item, dict) for item in alternatives)
    ):
        return (declaration,)
    return tuple(
        witness for alternative in alternatives for witness in transformation_witnesses(alternative)
    )


def bind_transformation_states(declaration: dict, states: Mapping[str, str]) -> dict:
    """Bind participant IDs while retaining all nonidentity scientific declarations."""
    mapped = deepcopy(declaration)
    for name in (*_STATE_ROLES, "reactants"):
        value = mapped.get(name)
        if isinstance(value, str):
            mapped[name] = states.get(value, value)
        elif isinstance(value, list):
            mapped[name] = [
                states.get(item, item) if isinstance(item, str) else item for item in value
            ]
    for name in ("reactant_graphs", "products"):
        entries = mapped.get(name)
        if isinstance(entries, list):
            for entry in entries:
                if isinstance(entry, dict) and isinstance(entry.get("state"), str):
                    entry["state"] = states.get(entry["state"], entry["state"])
    alternatives = mapped.get("alternatives")
    if isinstance(alternatives, list):
        mapped["alternatives"] = [
            bind_transformation_states(item, states) if isinstance(item, dict) else item
            for item in alternatives
        ]
    return mapped


def combine_transformations(declarations: Iterable[dict]) -> dict:
    """Retain distinct alternative role maps for the same physical equation."""
    alternatives: list[dict] = []
    for declared in declarations:
        if not declared:
            continue
        for witness in transformation_witnesses(declared):
            if witness not in alternatives:
                alternatives.append(witness)
    if not alternatives:
        return {}
    if len(alternatives) == 1:
        return alternatives[0]
    return {"kind": "alternatives", "alternatives": alternatives}
