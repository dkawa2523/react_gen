"""Select saved reaction branches without interpreting their presentation."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from math import comb, isfinite
from typing import Literal

from reactgen.chemistry import parse_state_id
from reactgen.data_requests import baseline_quantity_index
from reactgen.model import (
    COLLISION_FAMILIES,
    Term,
    canonical_family,
    canonical_process,
    event_description_processes,
    reaction_scope_processes,
    side_key,
)
from reactgen.outcomes import assessment_by_proposition, state_claim_references
from reactgen.propositions import selectable_propositions
from reactgen.structure import state_domain_contains, state_reference_id
from reactgen.transformations import (
    INPUT_ROLES,
    OUTPUT_ROLES,
    StateRoles,
    state_role_bindings,
    transformation_witnesses,
)

VERDICTS = ("pass", "fail", "unknown", "not_applicable")
_LevelSide = tuple[tuple[str, float], ...]
_LevelPair = tuple[str, str]
_RoleAmounts = dict[_LevelPair, Fraction]


@dataclass(frozen=True)
class _LevelAllocation:
    amounts: _RoleAmounts
    unverified: bool = False


def selection_family(value: str | None) -> str | None:
    """Normalize the closed public collision-family vocabulary before selection."""
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError("reaction selection family must be nonempty text")
    family = canonical_family(value)
    if family not in COLLISION_FAMILIES:
        raise ValueError(f"unsupported reaction selection family: {value!r}")
    return family


def selection_process(value: str | None) -> str | None:
    """Normalize process spellings while retaining source-specific process names."""
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError("reaction selection process must be nonempty text")
    return canonical_process(value)


def validate_verdict_selection(payload: dict, filters: Mapping[str, str]) -> None:
    """Validate a query against its enabled scientific stages, even for an empty set."""
    allowed = selectable_propositions(payload)
    for name, verdict in filters.items():
        if name not in allowed:
            raise ValueError(f"reaction proposition {name!r} is not saved by the enabled layers")
        if verdict not in VERDICTS:
            raise ValueError(f"unknown verdict: {verdict}")


def view_scope(payload: dict, scope: str | None) -> str:
    """Default model views to the saved delivery when present."""
    if scope is not None and scope not in {"candidates", "delivered"}:
        raise ValueError("view reaction scope must be candidates or delivered")
    return scope if scope is not None else ("delivered" if "delivery" in payload else "candidates")


def scoped_reactions(payload: dict, scope: str, reactions: list[dict] | None = None) -> list[dict]:
    """Resolve an existing reaction set from its single canonical owner."""
    rows: list[dict] = payload["reactions"]
    if scope == "candidates":
        return rows if reactions is None else reactions
    if scope not in {"delivered", "requested"}:
        raise ValueError(f"unknown reaction scope: {scope!r}")
    if "delivery" not in payload:
        raise ValueError(f"reaction scope {scope!r} requires a saved delivery decision")
    delivery = payload["delivery"]
    identifiers = (
        set(delivery["reaction_ids"])
        if scope == "delivered"
        else {entry["target"] for entry in delivery["coverage"]}
    )
    return [row for row in (rows if reactions is None else reactions) if row["id"] in identifiers]


def selected_reactions(
    payload: dict,
    *,
    scope: str = "candidates",
    candidate_ids: Collection[str] | None = None,
    family: str | None = None,
    process: str | None = None,
    verdicts: Mapping[str, str] | None = None,
    available: Iterable[str] = (),
    level_resolution: str | None = None,
) -> list[dict]:
    """Validate against the full result, then select and project within the candidate scope."""
    family, process = selection_family(family), selection_process(process)
    rows = payload["reactions"]
    filters = verdicts or {}
    quantities = tuple(sorted(set(available)))
    values = (
        baseline_quantity_index(payload["quantity_results"], payload["input"]["conditions"])
        if quantities
        else {}
    )
    if filters:
        validate_verdict_selection(payload, filters)
    if quantities:
        saved = {name for row in rows for name in values.get(row["id"], {})}
        if missing := set(quantities) - saved:
            raise ValueError(f"baseline quantity {', '.join(sorted(missing))!r} is not saved")
    selected = [
        row
        for row in scoped_reactions(payload, scope)
        if (candidate_ids is None or row["id"] in candidate_ids)
        and (family is None or row["family"] == family)
        and (
            process is None
            or process
            in reaction_scope_processes(
                row["process"],
                row.get("transformation", {}).get("process_classification"),
                row.get("transformation"),
                family=row["family"],
            )
        )
        and all(
            (claim := assessment_by_proposition(row["assessments"], name)) is not None
            and claim[1].get("verdict") == value
            for name, value in filters.items()
        )
        and all(
            values.get(row["id"], {}).get(name, {}).get("status") == "available"
            for name in quantities
        )
    ]
    if level_resolution is None:
        return selected
    if scope == "delivered":
        raise ValueError("delivered reactions retain their saved population representation")
    if level_resolution not in {"group", "resolved"}:
        raise ValueError("level resolution must be group or resolved")
    return _project_reaction_levels(payload, selected, level_resolution)


def model_representation(
    payload: dict,
    reactions: list[dict],
    resolution: str | None,
    *,
    usable_ids: Collection[str] | None = None,
    require_population_choice: bool = False,
) -> dict:
    """Choose model populations without turning membership into a transition.

    The saved-view projection above is an inspection aid. A model representation
    must also preserve explicit supplies and every aggregate continuation; a
    local cover of reaction rows cannot distribute an aggregate population.
    """
    states = {row["id"]: row for row in payload["states"]}
    groups = _level_groups(states)
    overlaps = _level_overlaps(states, groups, reactions)
    used = {
        term["species"]
        for row in reactions
        for side in ("reactants", "products")
        for term in row[side]
    }
    active_groups = used & groups.keys()
    supplies = {row["id"] for row in payload["states"] if "feed" in row.get("classes", ())}
    excluded: dict[str, dict] = {}
    issues: list[dict] = []
    if resolution is None:
        return _with_population_obligations(
            _unspecified_population(reactions, groups, used, require_population_choice),
            states,
            reactions,
            require_population_choice,
            payload.get("metadata", {}).get("event_overlap_unresolved", ()),
            usable_ids,
        )
    if resolution not in {"group", "resolved"}:
        raise ValueError("level resolution must be group or resolved")
    closed = {row["id"] for row in states.values() if row.get("complete_membership_record")}
    by_id = {row["id"]: row for row in reactions}
    for group in sorted(active_groups):
        incompatible = supplies & ({group} if resolution == "resolved" else set(groups[group]))
        if incompatible:
            issues.append(
                {
                    "reason": "supplied_population_representation_incompatible",
                    "group": group,
                    "states": sorted(incompatible),
                    "required_representation": resolution,
                    "next_action": (
                        "Supply the requested resolved states explicitly, or choose "
                        "level_resolution: group for the supplied aggregate population; "
                        "membership does not allocate its components."
                        if resolution == "resolved"
                        else "Choose level_resolution: resolved for the supplied component "
                        "states, or supply the aggregate population without overlapping "
                        "component supplies."
                    ),
                }
            )
    for row in reactions:
        identifier = row["id"]
        present = {
            term["species"] for side in ("reactants", "products") for term in row[side]
        } & active_groups
        if not present:
            continue
        matches = overlaps.get(identifier, {})
        certain = [other for other, confirmed in matches.items() if confirmed]
        if resolution == "group":
            for other in certain:
                excluded[other] = {
                    "disposition": "superseded",
                    "reason": "aggregate_population_selected",
                    "alternative": identifier,
                }
            continue
        usable = (
            certain if usable_ids is None else [other for other in certain if other in usable_ids]
        )
        detail, issue = _resolved_population(row, present, usable, closed, groups, by_id)
        excluded[identifier] = detail
        issues.extend(issue)
    if resolution == "group":
        issues.extend(_unrepresented_components(reactions, active_groups, groups, excluded))
        issues.extend(_overlapping_populations(reactions, active_groups, groups, excluded))
    return _with_population_obligations(
        {
            "requested": resolution,
            "status": "unresolved" if issues else "compatible",
            "issues": issues,
            "excluded": excluded,
        },
        states,
        reactions,
        require_population_choice,
        payload.get("metadata", {}).get("event_overlap_unresolved", ()),
        usable_ids,
    )


def _with_population_obligations(
    representation: dict,
    states: dict[str, dict],
    reactions: list[dict],
    required: bool,
    event_groups: Iterable[dict],
    usable_ids: Collection[str] | None,
) -> dict:
    """A candidate hypothesis is not an established numerical population extent."""
    if not required:
        return representation
    undefined = {
        term["species"]
        for reaction in reactions
        for side in ("reactants", "products")
        for term in reaction[side]
        if states[term["species"]]["state"]["scope"] == "hypothesis"
    }
    if undefined:
        representation["status"] = "unresolved"
        representation["issues"].append(
            {
                "reason": "population_extent_undefined",
                "states": sorted(undefined),
                "next_action": "Identify the internal-state extent or provide a source-defined "
                "population; an excitation hypothesis supplies no membership "
                "or population closure.",
            }
        )
    for reaction in reactions:
        if any(
            term["species"] in undefined
            for side in ("reactants", "products")
            for term in reaction[side]
        ):
            representation["excluded"][reaction["id"]] = {
                "disposition": "alternative",
                "reason": "population_extent_undefined",
            }
    surviving = {reaction["id"] for reaction in reactions} - representation["excluded"].keys()
    if usable_ids is not None:
        surviving &= set(usable_ids)
    for group in event_groups:
        overlapping = sorted(surviving.intersection(group["reaction_ids"]))
        if len(overlapping) < 2:
            continue
        representation["status"] = "unresolved"
        representation["issues"].append(group | {"reaction_ids": overlapping})
        for identifier in overlapping:
            representation["excluded"][identifier] = {
                "disposition": "alternative",
                "reason": "event_role_equivalence_unresolved",
            }
    return representation


def _unspecified_population(
    reactions: list[dict], groups: dict[str, frozenset[str]], used: set[str], required: bool
) -> dict:
    mixed = (
        {
            group: sorted(used & members)
            for group, members in groups.items()
            if group in used and used & members
        }
        if required
        else {}
    )
    affected = {state for group, members in mixed.items() for state in (group, *members)}
    excluded = {
        row["id"]: {
            "disposition": "alternative",
            "reason": "population_representation_not_selected",
        }
        for row in reactions
        if any(
            term["species"] in affected for side in ("reactants", "products") for term in row[side]
        )
    }
    return {
        "requested": None,
        "status": "unresolved" if mixed else "unchanged",
        "issues": [
            {
                "reason": "population_representation_not_selected",
                "groups": mixed,
                "next_action": "Choose level_resolution: group or resolved consistently with "
                "the supplied states and required reaction continuations.",
            }
        ]
        if mixed
        else [],
        "excluded": excluded,
    }


def _unrepresented_components(
    reactions: list[dict],
    active_groups: set[str],
    groups: dict[str, frozenset[str]],
    excluded: dict[str, dict],
) -> list[dict]:
    issues = []
    members = {member for group in active_groups for member in groups[group]}
    for row in reactions:
        if row["id"] in excluded:
            continue
        participants = {term["species"] for side in ("reactants", "products") for term in row[side]}
        if participants & members:
            excluded[row["id"]] = {
                "disposition": "alternative",
                "reason": "component_channel_requires_population_resolution",
                "states": sorted(participants & members),
                "next_action": "Provide a source-defined aggregate channel and its required "
                "quantities for this component process, or choose a compatible resolved "
                "population model.",
            }
            issues.append({"target": row["id"], **excluded[row["id"]]})
    return issues


def _overlapping_populations(
    reactions: list[dict],
    active_groups: set[str],
    groups: dict[str, frozenset[str]],
    excluded: dict[str, dict],
) -> list[dict]:
    overlaps = {
        (left, right): sorted(groups[left] & groups[right])
        for left in active_groups
        for right in active_groups
        if left < right and groups[left] & groups[right]
    }
    affected = {group for pair in overlaps for group in pair}
    for row in reactions:
        present = {
            term["species"] for side in ("reactants", "products") for term in row[side]
        } & affected
        if present:
            excluded[row["id"]] = {
                "disposition": "alternative",
                "reason": "overlapping_aggregate_populations",
                "groups": sorted(present),
            }
    return [
        {
            "reason": "overlapping_aggregate_populations",
            "groups": list(pair),
            "members": members,
            "next_action": "Select nonoverlapping aggregate populations, or provide a "
            "compatible resolved model; shared members cannot be counted in both aggregates.",
        }
        for pair, members in sorted(overlaps.items())
    ]


def _resolved_population(
    row: dict,
    present: set[str],
    certain: list[str],
    closed: set[str],
    groups: dict[str, frozenset[str]],
    by_id: dict[str, dict],
) -> tuple[dict, list[dict]]:
    reason, expected, represented = _resolution_coverage(
        "resolved",
        _level_sides(row),
        present <= closed,
        groups,
        (by_id[other] for other in certain),
    )
    complete = expected is not None and expected == represented
    detail = {
        "disposition": "superseded" if complete else "alternative",
        "reason": "resolved_population_selected" if complete else reason,
        "required_combinations": expected,
        "represented_combinations": represented,
        "alternatives": sorted(certain),
    }
    issues = (
        []
        if complete
        else [
            {
                "target": row["id"],
                "reason": "aggregate_channel_has_no_complete_resolved_representation",
                "groups": sorted(present),
                "coverage": detail,
                "next_action": (
                    "Confirm the source-defined exhaustive group membership and provide "
                    "its resolved channels, or choose level_resolution: group."
                    if reason == "membership_closure_unverified"
                    else "Provide the missing resolved component channels with verified "
                    "stoichiometry, roles and usable required quantities, or choose "
                    "level_resolution: group for an aggregate model."
                ),
            }
        ]
    )
    return detail, issues


def _project_reaction_levels(payload: dict, reactions: list[dict], resolution: str) -> list[dict]:
    states = {row["id"]: row for row in payload["states"]}
    groups = _level_groups(states)
    if not groups:
        return reactions
    overlaps = _level_overlaps(states, groups, reactions)
    explanations: dict[str, list[dict]] = defaultdict(list)
    removed: set[str] = set()
    closed = {state["id"] for state in states.values() if state.get("complete_membership_record")}
    refuted = state_claim_references(payload["states"], "fail")
    by_id = {row["id"]: row for row in reactions}
    usable = {
        identifier for identifier, row in by_id.items() if _projection_candidate(row, refuted)
    }
    for reaction in reactions:
        identifier = reaction["id"]
        matches = overlaps.get(identifier, {})
        certain = sorted(other for other, confirmed in matches.items() if confirmed)
        uncertain = sorted(other for other, confirmed in matches.items() if not confirmed)
        sides = _level_sides(reaction)
        present = {state for side in sides for state, _ in side if state in groups}
        if not present or (resolution == "group" and not matches):
            continue
        available = [member for member in certain if member in usable]
        reason, expected, represented = _resolution_coverage(
            resolution, sides, present <= closed, groups, (by_id[member] for member in available)
        )
        detail = {
            "reason": reason,
            "group_reaction_id": identifier,
            "represented_combinations": represented,
            "required_combinations": expected,
            "group_members": {state: sorted(groups[state]) for state in sorted(present)},
            "unverified_role_reaction_ids": uncertain,
            "withheld_reaction_ids": certain,
        }
        if available and identifier not in usable:
            # A refuted group cannot represent viable finer branches in either mode.
            removed.add(identifier)
            for member in available:
                explanations[member].append(
                    detail | {"reason": "group_excluded", "withheld_reaction_ids": []}
                )
        elif expected is not None and expected == represented:
            removed.add(identifier)
        else:
            removed.update(certain)
            if resolution == "resolved" or uncertain:
                explanations[identifier].append(detail)
    return [
        row | {"level_resolution": explanations[row["id"]]} if row["id"] in explanations else row
        for row in reactions
        if row["id"] not in removed
    ]


def _resolution_coverage(
    resolution: str,
    sides: tuple[_LevelSide, _LevelSide],
    closed: bool,
    groups: dict[str, frozenset[str]],
    available: Iterable[dict],
) -> tuple[str, int | None, int | None]:
    if resolution == "group":
        return "reaction_roles_unverified", None, None
    represented = {
        fine
        for row in available
        if _is_integer_resolution(sides, fine := _level_sides(row), groups)
    }
    if not closed:
        return "membership_closure_unverified", None, len(represented)
    if (expected := _resolved_combination_count(sides, groups)) is None:
        return "combination_coverage_unverified", None, len(represented)
    return "resolved_combinations_missing", expected, len(represented)


def _resolved_combination_count(
    sides: tuple[_LevelSide, _LevelSide], groups: dict[str, frozenset[str]]
) -> int | None:
    """Count distinct member multisets without enumerating equations.

    Several overlapping group populations on one side or a noninteger group
    coefficient do not have this simple independent counting proof.
    """
    required = 1
    for side in sides:
        pools = [(len(groups[state]), count) for state, count in side if state in groups]
        if not pools:
            continue
        if len(pools) != 1 or not isfinite(pools[0][1]) or not pools[0][1].is_integer():
            return None
        member_count, count = pools[0]
        required *= comb(int(count) + member_count - 1, member_count - 1)
    return required


def _is_integer_resolution(
    broad: tuple[_LevelSide, _LevelSide],
    fine: tuple[_LevelSide, _LevelSide],
    groups: dict[str, frozenset[str]],
) -> bool:
    """Compare the population assigned to members, after unchanged terms are subtracted."""
    for broad_side, fine_side in zip(broad, fine, strict=True):
        unchanged = {
            state: Fraction(str(count)) for state, count in broad_side if state not in groups
        }
        if any(
            state in groups or (Fraction(str(count)) - unchanged.get(state, 0)).denominator != 1
            for state, count in fine_side
        ):
            return False
    return True


def _projection_candidate(reaction: dict, refuted: Collection[str]) -> bool:
    return (
        not any(
            term["species"] in refuted
            for side in ("reactants", "products")
            for term in reaction[side]
        )
        and all(
            reaction["assessments"].get(name, {}).get("verdict") == "pass"
            for name in ("conservation", "consistency")
        )
        and all(
            reaction["assessments"].get(name, {}).get("verdict") != "fail"
            for name in ("state", "energy")
        )
    )


def _level_sides(reaction: dict) -> tuple[_LevelSide, _LevelSide]:
    return (
        side_key([Term(**term) for term in reaction["reactants"]]),
        side_key([Term(**term) for term in reaction["products"]]),
    )


def reaction_level_relations(
    payload: dict, reactions: Iterable[dict]
) -> dict[str, dict[str, bool]]:
    """Return definite and unresolved group overlaps without changing the selected rows."""
    states = {row["id"]: row for row in payload["states"]}
    return _level_overlaps(states, _level_groups(states), reactions)


def _level_groups(states: dict[str, dict]) -> dict[str, frozenset[str]]:
    retained: dict[str, set[str]] = defaultdict(set)
    for identifier in states:
        retained[state_reference_id(identifier, {})].add(identifier)

    def members_of(row: dict) -> frozenset[str]:
        return frozenset(
            target
            for member in row.get("members", ())
            for target in retained.get(state_reference_id(member, {}), {member})
        )

    groups = {
        identifier: members_of(row)
        for identifier, row in states.items()
        if row["state"]["scope"] == "group"
    }
    parsed = {identifier: parse_state_id(identifier) for identifier in states}
    for identifier, row in states.items():
        if row["state"]["scope"] != "term":
            continue
        broad = parsed[identifier]
        members = set(members_of(row))
        if broad is not None:
            members.update(
                other
                for other, state in parsed.items()
                if state is not None and state_domain_contains(broad, state)
            )
        if members:
            groups[identifier] = frozenset(members)
    return groups


def _level_overlaps(
    states: dict[str, dict], members: dict[str, frozenset[str]], reactions: Iterable[dict]
) -> dict[str, dict[str, bool]]:
    """Find overlaps and indicate whether the saved roles establish replacement."""
    if not any(members.values()):
        return {}

    def inventory(identifier: str) -> tuple:
        state = states[identifier]
        return tuple(sorted(state["composition"].items())), state["phase"], state["charge"]

    def side_inventory(side: _LevelSide) -> tuple:
        totals: dict[tuple, Fraction] = defaultdict(Fraction)
        for state, count in side:
            totals[inventory(state)] += Fraction(str(count))
        return tuple(sorted(totals.items()))

    buckets: dict[tuple, list[tuple[dict, _LevelSide, _LevelSide]]] = defaultdict(list)
    for reaction in reactions:
        left, right = _level_sides(reaction)
        if not all(isfinite(count) and count > 0 for _, count in (*left, *right)):
            continue
        key = (
            *(reaction.get(name) for name in ("family", "stabilization", "third_body", "surface")),
            event_description_processes(reaction["process"]),
            side_inventory(left),
            side_inventory(right),
        )
        buckets[key].append((reaction, left, right))
    return {
        identifier: overlaps
        for entries in buckets.values()
        for identifier, overlaps in _level_bucket_overlaps(entries, members).items()
    }


def _level_bucket_overlaps(
    entries: list[tuple[dict, _LevelSide, _LevelSide]], members: dict[str, frozenset[str]]
) -> dict[str, dict[str, bool]]:
    overlapping = {}
    for group, left, right in entries:
        if not any(members.get(state) for state, _ in (*left, *right)):
            continue
        matches = {
            row["id"]: roles
            for row, other_left, other_right in entries
            if (left, right) != (other_left, other_right)
            and group["process"]
            in reaction_scope_processes(
                row["process"],
                row.get("transformation", {}).get("process_classification"),
                row.get("transformation"),
                family=row["family"],
            )
            and (incoming := _allocate_level_terms(left, other_left, members)) is not None
            and (outgoing := _allocate_level_terms(right, other_right, members)) is not None
            and (roles := _covers_level_roles(group, row, incoming, outgoing)) is not None
        }
        if matches:
            overlapping[group["id"]] = matches
    return overlapping


def _allocate_level_terms(
    broad: _LevelSide, fine: _LevelSide, members: dict[str, frozenset[str]]
) -> _LevelAllocation | None:
    """Reserve unchanged terms and allocate the remaining counts to their group owners."""
    sources = {state: Fraction(str(count)) for state, count in broad}
    targets = {state: Fraction(str(count)) for state, count in fine}
    amounts = {
        (state, state): min(sources[state], targets[state]) for state in sources.keys() & targets
    }
    for (state, _), count in amounts.items():
        sources[state] -= count
        targets[state] -= count
    supply = {state: count for state, count in sources.items() if count}
    demand = {state: count for state, count in targets.items() if count}
    if sum(supply.values()) != sum(demand.values()):
        return None
    while demand:
        owners = {
            state: [group for group in supply if state in members.get(group, ())]
            for state in demand
        }
        if any(
            sum(supply[group] for group in owners[state]) < count for state, count in demand.items()
        ):
            return None
        forced = {state: groups[0] for state, groups in owners.items() if len(groups) == 1}
        if not forced:
            # Multiple group owners still compete. An existence proof would need
            # additional allocation work; possible overlap carries no removal right.
            return _LevelAllocation(amounts, unverified=True)
        for state, group in forced.items():
            count = demand.pop(state)
            amounts[group, state] = count
            supply[group] -= count
        if any(count < 0 for count in supply.values()):
            return None
        supply = {state: count for state, count in supply.items() if count}
    return _LevelAllocation(amounts)


def _covers_level_roles(
    group: dict, member: dict, incoming: _LevelAllocation, outgoing: _LevelAllocation
) -> bool | None:
    """Check the saved role witnesses against the same two stoichiometric allocations."""
    if incoming.unverified or outgoing.unverified:
        return False
    broad, fine = _level_witnesses(group), _level_witnesses(member)
    comparisons = {
        (left_index, right_index): _compare_level_witnesses(left, right, incoming, outgoing)
        for left_index, left in enumerate(broad)
        for right_index, right in enumerate(fine)
    }
    if all(result is None for result in comparisons.values()):
        return None
    proven = {pair for pair, result in comparisons.items() if result}
    return len({left for left, _ in proven}) == len(broad) and len(
        {right for _, right in proven}
    ) == len(fine)


def _level_witnesses(reaction: dict) -> list[StateRoles]:
    return [
        state_role_bindings(item)
        for item in transformation_witnesses(reaction.get("transformation", {}))
    ]


def _compare_level_witnesses(
    broad: StateRoles, fine: StateRoles, incoming: _LevelAllocation, outgoing: _LevelAllocation
) -> bool | None:
    shared = broad.keys() & fine.keys()
    input_roles = shared.intersection(INPUT_ROLES)
    output_roles = shared.intersection(OUTPUT_ROLES)
    if "collider" in shared and "collider_product" not in (broad.keys() | fine.keys()):
        # These witnesses declare an unchanged partner on both sides.
        output_roles.add("collider")
    checks = (
        _compare_side_roles(broad, fine, input_roles, incoming.amounts),
        _compare_side_roles(broad, fine, output_roles, outgoing.amounts),
    )
    if None in checks:
        return None
    return bool(shared) and broad.keys() == fine.keys() and all(checks)


def _compare_side_roles(
    broad: StateRoles, fine: StateRoles, roles: set[str], amounts: _RoleAmounts
) -> bool | None:
    """Use allocated inventory for every named occurrence, including repeated roles."""
    required: Counter[_LevelPair] = Counter()
    for role in sorted(roles - {"fragments"}):
        origins, targets = (witness[role] for witness in (broad, fine))
        if origins is None or targets is None or len(origins) != len(targets):
            return False
        required.update(zip(origins, targets, strict=True))
    if any(not amounts.get(pair) for pair in required):
        return None
    if any(count > amounts[pair] for pair, count in required.items()):
        # A role list does not establish integer participant counts for a
        # scaled net equation. Leave the corresponding branch visible.
        return False
    if "fragments" in roles:
        remaining = {pair: stock - required[pair] for pair, stock in amounts.items()}
        fragments = _fragment_role_counts(broad["fragments"], fine["fragments"], remaining)
        if fragments is None or fragments is False:
            return fragments
        required.update(fragments)
    return all(
        origin == target or required[origin, target] == stock
        for (origin, target), stock in amounts.items()
    )


def _fragment_role_counts(
    broad: tuple[str, ...] | None, fine: tuple[str, ...] | None, available: _RoleAmounts
) -> Counter[_LevelPair] | Literal[False] | None:
    """Read an unordered fragment list using the allocated amounts, never fresh membership."""
    origins, targets = broad, fine
    if origins is None or targets is None or len(origins) != len(targets):
        return False
    required_origins, required_targets = Counter(origins), Counter(targets)
    fragment_amounts = {
        (origin, target): stock
        for (origin, target), stock in available.items()
        if stock > 0 and origin in required_origins and target in required_targets
    }
    if {origin for origin, _ in fragment_amounts} != required_origins.keys() or {
        target for _, target in fragment_amounts
    } != required_targets.keys():
        return None
    if any(stock.denominator != 1 for stock in fragment_amounts.values()):
        return False
    result: Counter[_LevelPair] = Counter()
    used_origins: Counter[str] = Counter()
    used_targets: Counter[str] = Counter()
    for (origin, target), stock in fragment_amounts.items():
        result[origin, target] = int(stock)
        used_origins[origin] += int(stock)
        used_targets[target] += int(stock)
    if used_origins != required_origins or used_targets != required_targets:
        return False
    return result
