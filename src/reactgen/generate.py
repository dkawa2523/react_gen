"""Bounded reaction hypotheses over one shared particle-state worklist.

Inventory operations do not assert structures or mechanisms. Explicit SMILES
use the optional graph recipes; evidence selection and energetic judgements
remain downstream. Added source states return through the same worklist.
"""

from __future__ import annotations

from collections import ChainMap, Counter, deque
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass, replace
from heapq import heappop, heappush
from itertools import product

from reactgen.balance import (
    conservation,
    declares_nuclides,
    mass_inventory,
    nuclide_correspondence,
    retained_nuclide_correspondence,
)
from reactgen.case import Limits, RequestedReaction, screening_processes
from reactgen.chemistry import (
    candidate_state,
    composition_groups,
    composition_partitions,
    electron_partition_process,
    electron_state,
    is_atom,
    is_noble,
    merge,
    single_charge_assignments,
    single_charge_partition,
    subtract,
)
from reactgen.elements import ATOMIC_NUMBERS
from reactgen.model import (
    ELECTRON,
    CandidateSet,
    ReactionCandidate,
    ReactionDeclaration,
    StateCandidate,
    StateKey,
    Term,
    event_description_processes,
    has_negative_electron_count,
    reaction_id,
    reaction_scope_processes,
)
from reactgen.process import (
    VERDICT_FAIL,
    canonical_event_reaction,
    checked_balance,
    classify_heavy_level_pair,
    equation_assessment,
    heavy_level_classification,
    heavy_level_correspondence,
    unresolved_event_groups,
)
from reactgen.structure import (
    PAIR_EDIT_PROCESSES,
    StructureUnavailable,
    bind_physical_state,
    bind_reaction_states,
    charge_target_correspondence,
    fragment_edits,
    level_representatives,
    pair_edits,
    physical_state_key,
    resonant_charge_correspondence,
    state_domains_overlap,
    structure_key,
)
from reactgen.transformations import combine_transformations


@dataclass(frozen=True)
class _Proposal:
    family: str
    process: str
    reactants: tuple[str, ...]
    products: tuple[StateCandidate, ...]
    depth: int
    transformation: dict
    stabilization: str | None = None


class _LimitReached(RuntimeError):
    pass


SourceChannel = tuple[ReactionCandidate, dict[str, StateCandidate]]

_ELECTRON_CHARGE = {"attachment", "detachment", "ionization", "recombination"}
_ELECTRON_LEVELS = {"excitation", "deexcitation", "level_transfer"}
_ELECTRON_PARTITIONS = {
    "dissociation",
    "dissociative_attachment",
    "dissociative_detachment",
    "dissociative_ionization",
    "dissociative_recombination",
    "ion_pair_formation",
}
_ION_EXCHANGE = {"charge_exchange", "mutual_neutralization", "resonant_charge_exchange"}
_HEAVY_TRANSFER = {"net_group_transfer", "net_group_exchange"}
_HEAVY_ASSOCIATION = {"net_association", "net_association_loss"}
_NEUTRAL_PARTITIONS = {
    "collision_induced_dissociation",
    "dissociation_with_level_transfer",
    "collision_ionization",
    "ion_pair_formation",
}
_ION_PARTITIONS = _NEUTRAL_PARTITIONS | {
    "dissociative_charge_transfer",
    "dissociative_detachment",
}
_ION_LEVELS = {"level_transfer", "ion_induced_excitation", "ion_induced_deexcitation"}
_NEUTRAL_LEVELS = {"level_transfer", "quenching", "v_t_relaxation", "r_t_relaxation"}
_HEAVY_SHARED = {"elastic"} | _HEAVY_TRANSFER | _HEAVY_ASSOCIATION | PAIR_EDIT_PROCESSES
_MECHANICAL_PROCESSES = {
    "electron": {"elastic"} | _ELECTRON_CHARGE | _ELECTRON_LEVELS | _ELECTRON_PARTITIONS,
    "ion": _HEAVY_SHARED
    | _ION_EXCHANGE
    | _ION_PARTITIONS
    | _ION_LEVELS
    | {"associative_detachment", "collisional_detachment"},
    "neutral": _HEAVY_SHARED
    | _NEUTRAL_LEVELS
    | _NEUTRAL_PARTITIONS
    | {"associative_ionization", "penning_ionization"},
}


# Explicit or source-supplied channels can still contain multiply charged states.
_MAX_MECHANICAL_CHARGE = 1


def expand(
    supplied: tuple[StateCandidate, ...],
    limits: Limits,
    gaps: list[dict],
    *,
    known_states: tuple[StateCandidate, ...] = (),
    source_channels: tuple[SourceChannel, ...] = (),
    requested: tuple[RequestedReaction, ...] = (),
    families: tuple[str, ...] | None = None,
    processes: tuple[str, ...] | None = None,
    identify_graph_state: Callable[[StateCandidate], StateCandidate | None] | None = None,
    state_aliases: Mapping[str, StateCandidate] | None = None,
    priority_pairs: tuple[tuple[str, str], ...] = (),
) -> CandidateSet:
    """Expand supplied particles with only the selected reaction families and processes.

    The same scope bounds the worklist and declared nominations. An explicit
    equation outside the scope is an input conflict; other declarations can
    still supply evidence to downstream evaluations.
    """
    finite = (
        *supplied,
        *known_states,
        *(state for _, states in source_channels for state in states.values()),
        *(state for item in requested for state in item.states),
    )
    state_aliases = level_representatives(finite, state_aliases)
    supplied = tuple(bind_physical_state(state, state_aliases) for state in supplied)
    known_states = tuple(bind_physical_state(state, state_aliases) for state in known_states)
    groups = {state.id: state.members for state in (*known_states, *supplied) if state.members}
    nominations = tuple(
        (
            item.candidate,
            {
                state.id: replace(
                    state,
                    origin="requested",
                    introduced_by=("input.reactions",),
                    members=groups.get(state.id, ()),
                )
                for state in item.states
            },
        )
        for item in requested
    )
    declared = (*source_channels, *nominations)
    participant_aliases = {name: state.id for name, state in state_aliases.items()}

    def bind_channel(channel: SourceChannel) -> SourceChannel:
        reaction, states = channel
        bound_states = {
            name: bind_physical_state(state, state_aliases) for name, state in states.items()
        }
        bindings = {name: state.id for name, state in bound_states.items()}
        bound = bind_reaction_states(reaction, bindings)
        return replace(bound, id=reaction_id(bound.key)), {
            state.id: state for state in bound_states.values()
        }

    bound_sources = tuple(bind_channel(channel) for channel in source_channels)
    bound_nominations = tuple(bind_channel(channel) for channel in nominations)
    result = _Generator(
        limits,
        gaps,
        known_states,
        bound_sources,
        bound_nominations,
        families,
        processes,
        identify_graph_state,
        state_aliases or {},
        priority_pairs,
    ).run(supplied)
    for (original, _), (bound, _) in zip(
        declared, (*bound_sources, *bound_nominations), strict=True
    ):
        retained = result.reaction_aliases.get(bound.id, bound.id)
        if original.id != retained and retained in result.reactions:
            result.reaction_aliases[original.id] = retained
            participants = {term.species for term in (*original.reactants, *original.products)}
            result.reaction_declarations[original.id] = ReactionDeclaration(
                original,
                {
                    name: target
                    for name, target in participant_aliases.items()
                    if name in participants
                },
            )
    return result


class _Generator:
    def __init__(
        self,
        limits: Limits,
        gaps: list[dict],
        known_states: tuple[StateCandidate, ...],
        source_channels: tuple[SourceChannel, ...],
        nominations: tuple[SourceChannel, ...],
        families: tuple[str, ...] | None,
        processes: tuple[str, ...] | None,
        identify_graph_state: Callable[[StateCandidate], StateCandidate | None] | None,
        state_aliases: Mapping[str, StateCandidate],
        priority_pairs: tuple[tuple[str, str], ...],
    ) -> None:
        self.limits = limits
        self._families = None if families is None else frozenset(families)
        offered_families = _MECHANICAL_PROCESSES.keys() | {
            reaction.family for reaction, _ in (*source_channels, *nominations)
        }
        self._processes = {
            family: screening_processes(processes, family) for family in offered_families
        }
        self._mechanical_families = {
            family
            for family, names in _MECHANICAL_PROCESSES.items()
            if (self._families is None or family in self._families)
            and self._allows_any(family, names)
        }
        self._max_atoms = limits.max_atoms or 2
        self.result = CandidateSet(completion={"mechanical": True, "attested": True})
        self._input_gaps = gaps
        self.feed: set[str] = set()
        self._state_keys: dict[StateKey, str] = {}
        self._inventory: dict[tuple, set[str]] = {}
        self._new_states: set[str] = set()
        self._priority_pairs = {tuple(sorted(pair)) for pair in priority_pairs}
        self._tasks: list[tuple[int, int, int, Iterator[_Proposal | None], dict]] = []
        self._active: dict | None = None
        self._first_state_limit: dict | None = None
        self._task_order = 0
        self._scheduled: set[str] = set()
        self._known: dict[tuple, dict[str, StateCandidate]] = {}
        self._graph_keys: dict[str, str | None] = {}
        self._identify_graph_state = identify_graph_state
        self._state_aliases = state_aliases
        self._identified_graph_states: dict[str, StateCandidate | None] = {}
        for state in known_states:
            if state.phase == "gas" and state.id != ELECTRON:
                self._known.setdefault(self._inventory_key(state), {})[state.id] = state
        offered, self._declared_levels = self._scope_declarations(source_channels, nominations)
        self._check_selected_processes(processes, offered)
        self._declared_channels = tuple(
            sorted(
                offered,
                key=lambda channel: (channel[0].origin == "requested", channel[0].id),
            )
        )
        requested_ids = {
            self.result.reaction_aliases.get(reaction.id, reaction.id)
            for reaction, _ in nominations
        }
        self._inspect_only = {
            reaction.id: (reaction, states)
            for reaction, states in offered
            if reaction.id in requested_ids
        }
        self._declared_waiting: dict[str, list[int]] = {}
        self._declared_unmet: list[int] = []
        self._declared_ready: list[tuple[int, int]] = []
        for index, (reaction, _) in enumerate(self._declared_channels):
            required = {term.species for term in reaction.reactants}
            self._declared_unmet.append(len(required))
            for identifier in required:
                self._declared_waiting.setdefault(identifier, []).append(index)
            if not required:
                heappush(self._declared_ready, (1, index))

    def _check_selected_processes(
        self, processes: tuple[str, ...] | None, declarations: list[SourceChannel]
    ) -> None:
        """Distinguish an unsupported selection from a supported empty search.

        Process vocabulary stays open to source-defined channels. A name is
        executable here only if a generator or an offered declaration supplies
        it in the selected families; spelling alone is not a capability.
        """
        capabilities = {family: set(names) for family, names in _MECHANICAL_PROCESSES.items()}
        for reaction, states in declarations:
            capabilities.setdefault(reaction.family, set()).update(
                reaction_scope_processes(
                    reaction.process,
                    heavy_level_classification(reaction, states),
                    reaction.transformation,
                    family=reaction.family,
                )
            )
        for entry in processes or ():
            qualifier, separator, _ = entry.partition(":")
            if self._families is not None and (
                not self._families or (separator and qualifier not in self._families)
            ):
                continue
            if any(
                (self._families is None or family in self._families)
                and not names.isdisjoint(screening_processes((entry,), family) or ())
                for family, names in capabilities.items()
            ):
                continue
            self._gap(
                entry,
                "selected_process",
                "no generator or supplied channel implements this selected process; "
                "check the process and family names or supply matching channel records",
            )

    def _allows(self, family: str, process: str) -> bool:
        selected = self._processes[family]
        return selected is None or not selected.isdisjoint(
            reaction_scope_processes(process, None, family=family)
        )

    def _allows_any(self, family: str, processes: Iterable[str]) -> bool:
        selected = self._processes[family]
        return selected is None or any(self._allows(family, process) for process in processes)

    def _allows_reaction(
        self, family: str, process: str, classification: str | None = None
    ) -> bool:
        return (self._families is None or family in self._families) and self._allows_any(
            family, reaction_scope_processes(process, classification, family=family)
        )

    def _scope_declarations(
        self, source_channels: tuple[SourceChannel, ...], nominations: tuple[SourceChannel, ...]
    ) -> tuple[list[SourceChannel], dict[tuple, SourceChannel]]:
        ordinary = []
        transitions: dict[tuple, list[SourceChannel]] = {}
        for reaction, states in (*source_channels, *nominations):
            normalized = canonical_event_reaction(reaction, states)
            if normalized.process != reaction.process:
                previous = reaction.id
                reaction = replace(normalized, id=reaction_id(normalized.key))
                self._remember_reaction_alias(previous, reaction.id)
            else:
                reaction = normalized
            reaction, correspondence, classification = _describe_level_declaration(reaction, states)
            if not self._allows_reaction(reaction.family, reaction.process, classification):
                if reaction.origin == "requested":
                    raise ValueError(
                        f"requested reaction is outside the selected reaction scope "
                        f"({reaction.family}/{reaction.process}): {reaction.equation}"
                    )
                continue
            if correspondence:
                transitions.setdefault((classification, reaction.equation_key), []).append(
                    (reaction, states)
                )
            else:
                ordinary.append((reaction, states))
        levels = {}
        for key, choices in transitions.items():
            preferred = _level_declaration(choices, classification=key[0])
            if preferred is None:
                ordinary.extend(choices)
                continue
            levels[key] = preferred
        return [*ordinary, *levels.values()], levels

    @staticmethod
    def _inventory_key(state: StateCandidate) -> tuple:
        return tuple(sorted(state.composition.items())), state.charge

    def run(self, supplied: tuple[StateCandidate, ...]) -> CandidateSet:
        needed = len({state.key for state in supplied})
        if needed > self.limits.max_species:
            raise ValueError(
                f"max_species cannot retain the input particles; use at least {needed}"
            )
        if any(sum(state.composition.values()) > self._max_atoms for state in supplied):
            raise ValueError("max_atoms cannot retain an input particle; increase max_atoms")
        for state in supplied:
            self._add_state(state, 0)
        self.feed = {state.id for state in self.result.states.values() if "feed" in state.classes}
        try:
            self._schedule_new()
            self._run_worklist()
        except _LimitReached as error:
            self.result.completion["mechanical"] = False
            self.result.stop_reason = str(error)
            self._record_unexpanded(str(error))
            while self._declared_ready:
                self._include_declared(cut_reason=str(error))
        self.result.generation_gaps.extend(
            gap
            for gap in self._input_gaps
            if gap["target"] in self.result.states and gap not in self.result.generation_gaps
        )
        if self.result.generation_gaps:
            self.result.completion["mechanical"] = False
            if self.result.stop_reason == "closure":
                self.result.stop_reason = "mechanical operations unavailable; see generation gaps"
        if self._first_state_limit is not None:
            self.result.unexpanded.append(self._first_state_limit)
        self._retain_for_inspection()
        self.result.reaction_aliases = {
            previous: retained
            for previous, retained in self.result.reaction_aliases.items()
            if retained in self.result.reactions
        }
        self.result.event_overlap_unresolved = unresolved_event_groups(
            self.result.reactions.values()
        )
        self.result.complete = all(self.result.completion.values())
        return self.result

    def _retain_for_inspection(self) -> None:
        # Direct requests and refuted source equations remain assessable. The
        # inspection inventory is separate from the bounded discovery frontier.
        for reaction, states in self._inspect_only.values():
            for term in (*reaction.reactants, *reaction.products):
                if (state := states.get(term.species)) is not None:
                    self.result.states.setdefault(
                        state.id, replace(state, classes=state.classes - {"feed"}, depth=0)
                    )
            retained = self.result.reaction_aliases.get(reaction.id, reaction.id)
            if retained not in self.result.reactions and not self._coalesce_event(
                reaction, tuple(states.values())
            ):
                self.result.reactions[reaction.id] = reaction

    def _add_state(self, state: StateCandidate, depth: int) -> str:
        existing = self._state_keys.get(state.key)
        if existing is not None:
            current = self.result.states[existing]
            self.result.states[existing] = replace(
                current,
                classes=current.classes | state.classes,
                depth=min(current.depth, depth),
                introduced_by=tuple(sorted(set(current.introduced_by) | set(state.introduced_by))),
                members=current.members or state.members,
            )
            return existing
        self.result.states[state.id] = replace(state, depth=depth)
        self._state_keys[state.key] = state.id
        self._inventory.setdefault(self._inventory_key(state), set()).add(state.id)
        self._new_states.add(state.id)
        for index in self._declared_waiting.pop(state.id, ()):
            self._declared_unmet[index] -= 1
            if not self._declared_unmet[index]:
                reaction, _ = self._declared_channels[index]
                branch_depth = self._reaction_depth(term.species for term in reaction.reactants)
                heappush(self._declared_ready, (branch_depth, index))
        return state.id

    def _reaction_depth(self, reactants: Iterable[str]) -> int:
        return 1 + max(self.result.states[identifier].depth for identifier in reactants)

    def _gap(self, target: str, operation: str, reason: str) -> None:
        item = {"target": target, "operation": operation, "reason": reason}
        if item not in self.result.generation_gaps:
            self.result.generation_gaps.append(item)

    def _schedule_new(self) -> None:
        pending = sorted(self._new_states - {ELECTRON})
        if ELECTRON in self._new_states and "electron" in self._mechanical_families:
            for target in sorted(self._scheduled):
                self._enqueue_electron(target)
            self._scheduled.add(ELECTRON)
        self._new_states.clear()
        for state_id in pending:
            state = self.result.states[state_id]
            if state.phase != "gas" or has_negative_electron_count(state):
                continue
            if not self._mechanical_families:
                continue
            # The state remains a candidate product and can satisfy a declared
            # channel. This scope only controls the mechanical worklist.
            if (
                not self.limits.expand_unresolved_states
                and state_id not in self.feed
                and (
                    state.identity_scope == "composition"
                    or state.state.scope not in {"level", "term"}
                )
            ):
                continue
            self._enqueue_state(state)

    def _enqueue_state(self, state: StateCandidate) -> None:
        self._scheduled.add(state.id)
        if ELECTRON in self._scheduled:
            self._enqueue_electron(state.id)
        for other_id in sorted(self._scheduled - {ELECTRON}):
            other = self.result.states[other_id]
            family = "ion" if state.charge or other.charge else "neutral"
            if family not in self._mechanical_families:
                continue
            depth = self._reaction_depth((state.id, other_id))
            self._enqueue(
                depth,
                self._heavy_pair(state, other, depth, family),
                {
                    "depth": depth,
                    "category": family,
                    "operation": "heavy_pair_transformations",
                    "participants": sorted((state.id, other.id)),
                },
            )

    def _enqueue_electron(self, target: str) -> None:
        depth = self._reaction_depth((ELECTRON, target))
        self._enqueue(
            depth,
            self._electron(self.result.states[target], depth),
            {
                "depth": depth,
                "category": "electron",
                "operation": "electron_transformations",
                "participants": [ELECTRON, target],
            },
        )

    def _enqueue(self, depth: int, iterator: Iterator[_Proposal | None], descriptor: dict) -> None:
        self._task_order += 1
        # A physical point names the pair whose bounded search the user is
        # investigating. Prefer that pair within a breadth-first layer without
        # pruning its producers, other pairs or the chosen reaction grammar.
        priority = int(tuple(sorted(descriptor["participants"])) not in self._priority_pairs)
        heappush(self._tasks, (depth, priority, self._task_order, iterator, descriptor))

    def _run_worklist(self) -> None:
        # A deeper declared path must not register a state before a shallower
        # mechanical proposal has a chance to introduce and schedule it.
        while self._tasks or self._declared_ready:
            if self._declared_precedes_next_task():
                self._include_declared()
                self._schedule_new()
                continue
            depth, _, _, iterator, descriptor = heappop(self._tasks)
            self._active = {**descriptor, "progress": "active"}
            try:
                proposal = next(iterator)
            except StopIteration:
                continue
            self._enqueue(depth, iterator, descriptor)
            reaction = None
            if proposal is not None:
                reaction = self._proposal_reaction(proposal)
                if not self._allows_reaction(
                    reaction.family,
                    reaction.process,
                    reaction.transformation.get("process_classification"),
                ):
                    continue
                self._active["next_process"] = reaction.process
            if self.result.trials >= self.limits.max_candidate_trials:
                raise _LimitReached(f"max_candidate_trials={self.limits.max_candidate_trials}")
            self.result.trials += 1
            if proposal is not None and reaction is not None:
                self._offer(proposal, reaction)
            self._schedule_new()
        self._active = None

    def _declared_precedes_next_task(self) -> bool:
        if not self._declared_ready:
            return False
        if not self._tasks:
            return True
        depth, index = self._declared_ready[0]
        task_depth = self._tasks[0][0]
        # At equal depth, preserve existing source precedence and give the
        # mechanical grammar the chance to discover a nominated duplicate.
        return depth < task_depth or (
            depth == task_depth and self._declared_channels[index][0].origin != "requested"
        )

    def _include_declared(self, *, cut_reason: str | None = None) -> None:
        depth, index = heappop(self._declared_ready)
        reaction, states = self._declared_channels[index]
        retained = self.result.reaction_aliases.get(reaction.id, reaction.id)
        existing = self.result.reactions.get(retained)
        if existing is not None:
            self._merge_transformation(existing, reaction.transformation)
            return
        available = ChainMap(self.result.states, states)
        equation, _ = equation_assessment(reaction, available, checked_balance(reaction, available))
        if equation.verdict == VERDICT_FAIL:
            # Keep the verdict inspectable without spending the frontier's budget.
            self._inspect_only[reaction.id] = (reaction, states)
            return
        if self._coalesce_event(
            reaction, tuple(states[term.species] for term in reaction.products)
        ):
            return
        if cut_reason is not None:
            self._record_declared_limit(reaction, depth, cut_reason)
            return
        products = tuple(
            replace(state, classes=state.classes - {"feed"})
            for term in reaction.products
            if (state := states.get(term.species)) is not None and state.key not in self._state_keys
        )
        if capacity := self._registration_limit(products, depth):
            limit, maximum = capacity
            self._record_declared_limit(reaction, depth, f"{limit}={maximum}")
            return
        for state in products:
            self._add_state(state, depth)
        self.result.reactions[reaction.id] = replace(reaction, depth=depth)

    def _record_declared_limit(self, reaction: ReactionCandidate, depth: int, reason: str) -> None:
        requested = reaction.origin == "requested"
        self.result.completion["mechanical" if requested else "attested"] = False
        if self.result.stop_reason == "closure":
            self.result.stop_reason = reason
        self.result.unexpanded.append(
            {
                "depth": depth,
                "operation": "requested_channel_addition"
                if requested
                else "source_channel_addition",
                "reaction": reaction.id,
                "participants": [term.species for term in reaction.reactants],
                "reason": reason,
            }
        )

    def _record_unexpanded(self, reason: str) -> None:
        """Expose remaining owned tasks, without serialising iterators or a resume checkpoint."""
        depth_limited = reason.startswith("max_depth=")
        pending = [
            {
                **entry[4],
                "progress": "depth_limited" if depth_limited else "pending",
                "reason": reason,
            }
            for entry in sorted(self._tasks, key=lambda entry: entry[:3])
        ]
        if self._active is not None:
            pending.append(
                {
                    **self._active,
                    "progress": "depth_limited" if depth_limited else self._active["progress"],
                    "reason": reason,
                }
            )
        for state_id in sorted(self._new_states - {ELECTRON}):
            state = self.result.states[state_id]
            if state.phase == "gas":
                pending.append(
                    {
                        "depth": state.depth + 1,
                        "category": "gas",
                        "operation": "state_expansion",
                        "participants": [state_id],
                        "progress": "pending",
                        "reason": reason,
                    }
                )
        tasks = {}
        for task in (*self.result.unexpanded, *pending):
            key = (
                task.get("depth"),
                task.get("category"),
                task.get("operation"),
                task.get("reaction"),
                tuple(task.get("participants", ())),
            )
            tasks[key] = task
        self.result.unexpanded = list(tasks.values())

    def _proposal_reaction(self, proposal: _Proposal) -> ReactionCandidate:
        """Resolve a proposal's physical process before scope selection and identity."""
        transformation = proposal.transformation
        if self._unresolved_nuclides(proposal):
            transformation = {**transformation, "unresolved_nuclides": True}
        reaction = ReactionCandidate(
            "",
            _terms(proposal.reactants),
            _terms(tuple(state.id for state in proposal.products)),
            proposal.family,
            proposal.process,
            "mechanical",
            "bounded." + proposal.process,
            proposal.depth,
            stabilization=proposal.stabilization,
            transformation=transformation,
        )
        return canonical_event_reaction(
            reaction, ChainMap({state.id: state for state in proposal.products}, self.result.states)
        )

    def _offer(self, proposal: _Proposal, reaction: ReactionCandidate) -> None:
        if any(sum(state.composition.values()) > self._max_atoms for state in proposal.products):
            return
        transformation = reaction.transformation
        if reaction.reactants == reaction.products and proposal.process not in {
            "elastic",
            "resonant_charge_exchange",
        }:
            return
        if transformation["kind"] == "level_transition" and (
            declared := self._declared_levels.get(
                (transformation.get("process_classification"), reaction.equation_key)
            )
        ):
            reaction = replace(reaction, process=declared[0].process)
        reaction = replace(reaction, id=reaction_id(reaction.key))
        if self._coalesce_event(reaction, proposal.products):
            return
        existing = self.result.reactions.get(reaction.id)
        if existing is not None:
            self._merge_transformation(existing, reaction.transformation)
            return
        if capacity := self._registration_limit(proposal.products, proposal.depth):
            limit, maximum = capacity
            reason = f"{limit}={maximum}"
            if limit in {"max_depth", "max_reactions"}:
                raise _LimitReached(reason)
            self._record_state_limit(proposal, reason)
            return
        for state in proposal.products:
            self._add_state(state, proposal.depth)
        self.result.reactions[reaction.id] = reaction

    def _coalesce_event(
        self, offered: ReactionCandidate, products: tuple[StateCandidate, ...]
    ) -> bool:
        """Unify two descriptions only after their combined role proof agrees."""
        states = ChainMap({state.id: state for state in products}, self.result.states)
        for description in sorted(event_description_processes(offered.process) - {offered.process}):
            previous = self.result.reactions.get(_same_equation_id(offered, description))
            if previous is None:
                continue
            declaration = combine_transformations((previous.transformation, offered.transformation))
            first = canonical_event_reaction(replace(previous, transformation=declaration), states)
            second = canonical_event_reaction(replace(offered, transformation=declaration), states)
            if first.key != second.key:
                continue
            declaration = combine_transformations((first.transformation, second.transformation))
            if classification := first.transformation.get("process_classification"):
                declaration = declaration | {"process_classification": classification}
            retained_id = reaction_id(first.key)
            base = self.result.reactions.get(retained_id, first)
            retained = replace(
                base,
                id=retained_id,
                depth=min(
                    (depth for depth in (previous.depth, offered.depth, base.depth) if depth > 0),
                    default=0,
                ),
                transformation=declaration,
            )
            if previous.id != retained_id:
                del self.result.reactions[previous.id]
            self.result.reactions[retained_id] = retained
            self._remember_reaction_alias(previous.id, retained_id)
            self._remember_reaction_alias(offered.id, retained_id)
            return True
        return False

    def _remember_reaction_alias(self, previous: str, retained: str) -> None:
        if not previous or previous == retained:
            return
        for source, target in tuple(self.result.reaction_aliases.items()):
            if target == previous:
                self.result.reaction_aliases[source] = retained
        self.result.reaction_aliases[previous] = retained

    def _record_state_limit(self, proposal: _Proposal, reason: str) -> None:
        """Retain the first skipped registration while exploring existing states."""
        self.result.completion["mechanical"] = False
        if self.result.stop_reason == "closure":
            self.result.stop_reason = reason
        if self._first_state_limit is None:
            self._first_state_limit = {
                "depth": proposal.depth,
                "category": proposal.family,
                "operation": "mechanical_state_registration",
                "participants": sorted(proposal.reactants),
                "next_process": proposal.process,
                "progress": "capacity_limited",
                "reason": reason,
            }

    def _registration_limit(
        self, products: tuple[StateCandidate, ...], depth: int
    ) -> tuple[str, int] | None:
        # A boundary state may have no selected transformation, or only yield
        # already registered branches. Check depth only after an actual new
        # branch is known. The shared worklist and trial budget bound inspection.
        if depth > self.limits.max_depth:
            return "max_depth", self.limits.max_depth
        additions = {state.key for state in products if state.key not in self._state_keys}
        if len(self.result.states) + len(additions) > self.limits.max_species:
            return "max_species", self.limits.max_species
        if len(self.result.reactions) >= self.limits.max_reactions:
            return "max_reactions", self.limits.max_reactions
        return None

    def _unresolved_nuclides(self, proposal: _Proposal) -> bool:
        transformation = proposal.transformation
        kind = transformation["kind"]
        if kind in {
            "charge_transfer",
            "group_exchange",
            "group_transfer",
            "graph_edit",
            "internal_identity",
            "level_transition",
            "two_level_transition",
        }:
            return False
        if kind in {"charge_change", "collision_ionization", "detachment"}:
            pairs = [(transformation["parent"], transformation["product"])]
            if collider := transformation.get("collider"):
                pairs.append((collider, transformation.get("collider_product", collider)))
            products = {state.id: state for state in proposal.products}
            return any(
                initial != final
                and nuclide_correspondence(self.result.states[initial], products[final]) is None
                for initial, final in pairs
            )
        if kind == "collision_partition":
            collider = self.result.states[transformation["collider"]]
            final_id = transformation.get("collider_product", collider.id)
            if any(
                state.id == final_id and state.structure == collider.structure
                for state in proposal.products
            ):
                # The exact nuclear structure of the mapped partner is retained.
                parent = self.result.states[transformation["parent"]]
                if not declares_nuclides(parent):
                    return False
                fragments = tuple(Term(name) for name in transformation["fragments"])
                inventory = {parent.id: parent, **{s.id: s for s in proposal.products}}
                balance = conservation((Term(parent.id),), fragments, inventory)
                return bool(balance.isotope_unresolved)
        return any(declares_nuclides(self.result.states[state]) for state in proposal.reactants)

    def _merge_transformation(self, reaction: ReactionCandidate, offered: dict) -> None:
        existing = reaction.transformation
        combined = combine_transformations(
            mapping
            for item in (existing, offered)
            if (
                mapping := {
                    key: value for key, value in item.items() if key != "process_classification"
                }
            )
        )
        if classification := existing.get("process_classification") or offered.get(
            "process_classification"
        ):
            combined = combined | {"process_classification": classification}
        if combined != reaction.transformation:
            self.result.reactions[reaction.id] = replace(reaction, transformation=combined)

    def _variants(
        self, composition: dict[str, int], charge: int, depth: int
    ) -> tuple[StateCandidate, ...]:
        key = tuple(sorted(composition.items())), charge
        identified = is_atom(composition)
        kind = "ground" if identified else "unspecified"
        base = candidate_state(
            composition,
            charge,
            kind,
            scope="level" if identified else "hypothesis",
            identity_scope="state" if identified else "composition",
            depth=depth,
            introduced_by=("inventory_hypothesis",),
        )
        base = bind_physical_state(base, self._state_aliases)
        found = {base.id: base}
        for identifier in self._inventory.get(key, ()):
            existing = self.result.states[identifier]
            if existing.phase == "gas" and existing.identity_scope == "state":
                found[existing.id] = replace(
                    existing, depth=depth, classes=existing.classes - {"feed"}
                )
        for known in self._known.get(key, {}).values():
            found[known.id] = replace(
                known,
                depth=depth,
                classes=known.classes - {"feed"},
                introduced_by=("known_state_alternative",),
            )
        return tuple(found[k] for k in sorted(found))

    def _products(
        self,
        parts: tuple[dict[str, int], ...],
        charges: tuple[int, ...],
        depth: int,
    ) -> Iterator[tuple[StateCandidate, ...]]:
        yield from product(
            *(
                self._variants(part, charge, depth)
                for part, charge in zip(parts, charges, strict=False)
            )
        )

    def _intact_charge_variants(
        self, target: StateCandidate, charge: int, depth: int
    ) -> Iterator[StateCandidate]:
        """Preserve known atomic nuclei and filter intact molecular hypotheses.

        Changing an atom's charge does not require rediscovering its explicitly
        declared isotope. For molecules, a charge change alone does not assign
        a Lewis graph or electronic state; retain composition hypotheses and
        only the known alternatives compatible with the parent's constraints.
        """
        variants = {state.id: state for state in self._variants(target.composition, charge, depth)}
        atomic_nucleus = None
        if (
            is_atom(target.composition)
            and (target.structure or "").startswith("smiles:")
            and declares_nuclides(target)
            and (nuclei := mass_inventory(target)) is not None
        ):
            element = next(iter(target.composition))
            mass = next(iter(nuclei)).removesuffix(element)
            sign = "+" if charge > 0 else "-" if charge < 0 else ""
            magnitude = str(abs(charge)) if abs(charge) > 1 else ""
            atomic_nucleus = candidate_state(
                target.composition,
                charge,
                phase=target.phase,
                structure=f"smiles:[{mass}{element}{sign}{magnitude}]",
                depth=depth,
                introduced_by=("intact_atomic_nucleus",),
            )
            atomic_nucleus = bind_physical_state(atomic_nucleus, self._state_aliases)
            variants.setdefault(atomic_nucleus.id, atomic_nucleus)
        for identifier in sorted(variants):
            variant = variants[identifier]
            if atomic_nucleus is not None and nuclide_correspondence(target, variant) is not True:
                continue
            if charge_target_correspondence(target, variant) is not False:
                yield variant

    def _electron(self, target: StateCandidate, depth: int) -> Iterator[_Proposal | None]:
        reactants = (ELECTRON, target.id)
        if self._allows("electron", "elastic"):
            yield _Proposal(
                "electron",
                "elastic",
                reactants,
                (electron_state(), target),
                depth,
                {"kind": "internal_identity", "target": target.id},
            )
        iterators: list[Iterator[_Proposal | None]] = []
        if self._allows_any("electron", _ELECTRON_CHARGE):
            iterators.append(self._electron_charge(target, depth))
        if self._allows_any("electron", _ELECTRON_LEVELS):
            iterators.append(self._level_transitions(target, depth))
        if self._allows_any("electron", _ELECTRON_PARTITIONS):
            iterators.append(self._electron_partitions(target, depth))
        if target.structure and self._allows_any(
            "electron", {"dissociation", "ion_pair_formation"}
        ):
            iterators.append(self._electron_graphs(target, depth))
        yield from _interleave(iterators)

    def _electron_charge(self, target: StateCandidate, depth: int) -> Iterator[_Proposal]:
        reactants = (ELECTRON, target.id)
        for delta, nout in ((1, 2), (-1, 0)):
            charge = target.charge + delta
            if abs(charge) > _MAX_MECHANICAL_CHARGE:
                continue
            process = (
                ("detachment" if target.charge < 0 else "ionization")
                if delta > 0
                else ("recombination" if target.charge > 0 else "attachment")
            )
            if not self._allows("electron", process):
                continue
            for state in self._intact_charge_variants(target, charge, depth):
                yield _Proposal(
                    "electron",
                    process,
                    reactants,
                    (electron_state(),) * nout + (state,),
                    depth,
                    {
                        "kind": "charge_change",
                        "parent": target.id,
                        "product": state.id,
                        "outgoing_electrons": nout,
                    },
                )

    def _electron_partitions(
        self, target: StateCandidate, depth: int
    ) -> Iterator[_Proposal | None]:
        reactants = (ELECTRON, target.id)
        for count in range(2, sum(target.composition.values()) + 1):
            for parts in composition_partitions(target.composition, count):
                for charges in single_charge_assignments(count, target.charge):
                    nout = _outgoing_electrons(1, target.charge, sum(charges))
                    if nout not in {0, 1, 2}:
                        if self._processes["electron"] is None:
                            yield None
                        continue
                    process = electron_partition_process(target.charge, nout, charges)
                    if not self._allows("electron", process):
                        continue
                    for fragments in self._products(parts, charges, depth):
                        yield _Proposal(
                            "electron",
                            process,
                            reactants,
                            (electron_state(),) * nout + fragments,
                            depth,
                            {
                                "kind": "electron_partition",
                                "resolution": "inventory",
                                "parent": target.id,
                                "fragments": [state.id for state in fragments],
                                "outgoing_electrons": nout,
                            },
                        )

    def _electron_graphs(self, target: StateCandidate, depth: int) -> Iterator[_Proposal | None]:
        for branch in self._fragment_graphs(target, depth):
            if branch is None:
                yield None
                continue
            products, transformation = branch
            yield _Proposal(
                "electron",
                electron_partition_process(target.charge, 1, (state.charge for state in products)),
                (ELECTRON, target.id),
                (electron_state(), *products),
                depth,
                {**transformation, "parent": target.id},
            )

    def _fragment_graphs(
        self, target: StateCandidate, depth: int, *, max_fragments: int | None = None
    ) -> Iterator[tuple[tuple[StateCandidate, ...], dict] | None]:
        try:
            for edit in fragment_edits(target, depth):
                if (
                    edit is None
                    or (max_fragments is not None and len(edit.products) > max_fragments)
                    or not single_charge_partition(
                        target.charge, ((state.charge, 1) for state in edit.products)
                    )
                ):
                    yield None
                    continue
                yield from self._graph_products(edit.products, edit.transformation, depth)
        except StructureUnavailable as error:
            self._gap(target.id, "graph_fragmentation", str(error))

    def _levels(self, target: StateCandidate, depth: int) -> tuple[StateCandidate, ...]:
        if target.identity_scope == "composition":
            return ()
        found = dict(self._known.get(self._inventory_key(target), {}))
        if target.state.kind != "ground" and is_atom(target.composition):
            # An atomic ground hypothesis preserves the declared nuclear identity.
            ground = candidate_state(
                target.composition, target.charge, structure=target.structure, phase=target.phase
            )
            ground = bind_physical_state(ground, self._state_aliases)
            found.setdefault(ground.id, ground)
        if target.state.kind == "ground" and target.charge < sum(
            ATOMIC_NUMBERS[element] * count for element, count in target.composition.items()
        ):
            hypotheses = (
                (("electronic", "metastable"), ("electronic", "resonant_radiative"))
                if target.charge == 0 and is_noble(target.composition)
                else (
                    (("electronic", "unspecified"),)
                    if is_atom(target.composition)
                    else (("vibrational", "unspecified"), ("electronic", "unspecified"))
                )
            )
            for kind, lifetime_class in hypotheses:
                state = candidate_state(
                    target.composition,
                    target.charge,
                    kind,
                    scope="hypothesis",
                    lifetime_class=lifetime_class,
                    structure=target.structure,
                    depth=depth,
                    classes=frozenset({"excited"}),
                    introduced_by=("unresolved_excitation_hypothesis",),
                )
                found[state.id] = state
        found.update(
            (identifier, self.result.states[identifier])
            for identifier in self._inventory.get(self._inventory_key(target), ())
        )
        target_structure = physical_state_key(target)[-1]
        return tuple(
            replace(state, depth=depth, classes=state.classes - {"feed"})
            for state in sorted(found.values(), key=lambda state: state.id)
            if state.state != target.state
            and state.identity_scope != "composition"
            and state.phase == target.phase
            and physical_state_key(state)[-1] == target_structure
            and not state_domains_overlap(target, state)
            and (
                "ground" in {target.state.kind, state.state.kind}
                or all(
                    candidate.state.scope in {"level", "term"} or candidate.members
                    for candidate in (target, state)
                )
            )
        )

    def _level_transitions(self, target: StateCandidate, depth: int) -> Iterator[_Proposal]:
        for state in self._levels(target, depth):
            if target.state.kind == "ground":
                process = "excitation"
            elif state.state.kind == "ground":
                process = "deexcitation"
            else:
                process = "level_transfer"
            if not self._allows("electron", process):
                continue
            yield _Proposal(
                "electron",
                process,
                (ELECTRON, target.id),
                (electron_state(), state),
                depth,
                {"kind": "level_transition", "initial": target.id, "final": state.id},
            )

    def _heavy_pair(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        """Schedule shared heavy-particle operations in their established budget order."""
        reactants = (left.id, right.id)
        if self._allows(family, "elastic"):
            yield _Proposal(
                family, "elastic", reactants, (left, right), depth, {"kind": "internal_identity"}
            )
        iterators: list[Iterator[_Proposal | None]] = []
        if family == "ion" and self._allows_any(family, _ION_EXCHANGE):
            iterators.append(self._charge_exchange(left, right, depth))
        if self._allows_any(family, _HEAVY_TRANSFER):
            iterators.append(self._transfers(left, right, depth, family))
        partitions = _ION_PARTITIONS if family == "ion" else _NEUTRAL_PARTITIONS
        association = _HEAVY_ASSOCIATION | {
            "associative_detachment" if family == "ion" else "associative_ionization"
        }
        # Preserve trial scheduling under finite budgets: neutral association
        # precedes fragmentation, whereas ion fragmentation precedes association.
        operations = ((partitions, self._heavy_partitions), (association, self._association))
        for processes, propose in operations if family == "ion" else reversed(operations):
            if self._allows_any(family, processes):
                iterators.append(propose(left, right, depth, family))
        levels = _ION_LEVELS if family == "ion" else _NEUTRAL_LEVELS
        if self._allows_any(family, levels):
            iterators.append(self._heavy_levels(left, right, depth, family))
        release = {
            "collision_ionization",
            "collisional_detachment" if family == "ion" else "penning_ionization",
        }
        if self._allows_any(family, release):
            iterators.append(self._heavy_electron_release(left, right, depth, family))
        if left.structure and right.structure and self._allows_any(family, PAIR_EDIT_PROCESSES):
            iterators.append(self._graphs(left, right, depth, family))
        yield from _interleave(iterators)

    def _charge_exchange(
        self, left: StateCandidate, right: StateCandidate, depth: int
    ) -> Iterator[_Proposal]:
        reactants = (left.id, right.id)
        for delta in (-1, 1):
            charges = left.charge + delta, right.charge - delta
            if any(abs(q) > _MAX_MECHANICAL_CHARGE for q in charges):
                continue
            if left.charge * right.charge < 0 and charges == (0, 0):
                process = "mutual_neutralization"
            else:
                process = "charge_exchange"
            if not self._allows("ion", process) and not (
                process == "charge_exchange" and self._allows("ion", "resonant_charge_exchange")
            ):
                continue
            for products in product(
                self._intact_charge_variants(left, charges[0], depth),
                self._intact_charge_variants(right, charges[1], depth),
            ):
                correspondence = tuple(
                    charge_target_correspondence(initial, final)
                    for initial, final in zip((left, right), products, strict=True)
                )
                if False in correspondence:
                    continue
                actual_process = _charge_exchange_process(process, left, right, products)
                if actual_process is None or not self._allows("ion", actual_process):
                    continue
                transformation = {
                    "kind": "charge_transfer",
                    "partners": list(reactants),
                    "partner_products": [state.id for state in products],
                    "charge_change": delta,
                }
                if None in correspondence:
                    transformation["unresolved_nuclides"] = True
                yield _Proposal(
                    "ion",
                    actual_process,
                    reactants,
                    products,
                    depth,
                    transformation,
                )

    def _transfers(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        iterators: list[Iterator[_Proposal | None]] = []
        if self._allows(family, "net_group_transfer"):
            iterators.extend(
                (
                    self._transfer_from(left, right, depth, family),
                    self._transfer_from(right, left, depth, family),
                )
            )
        if self._allows(family, "net_group_exchange"):
            iterators.append(self._exchanges(left, right, depth, family))
        yield from _interleave(iterators)

    def _transfer_from(
        self, donor: StateCandidate, acceptor: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        for group in composition_groups(donor.composition, self.limits.max_leaving_atoms):
            remainder = subtract(donor.composition, group)
            if not remainder:
                continue
            for qgroup in (-1, 0, 1) if family == "ion" else (0,):
                charges = donor.charge - qgroup, acceptor.charge + qgroup
                if any(abs(q) > _MAX_MECHANICAL_CHARGE for q in charges):
                    yield None
                    continue
                parts = remainder, merge(acceptor.composition, group)
                if parts == (acceptor.composition, donor.composition):
                    yield None
                    continue
                for products in self._products(parts, charges, depth):
                    donor_product, acceptor_product = products
                    correspondence = retained_nuclide_correspondence(
                        (donor, donor_product, donor_product.composition),
                        (acceptor, acceptor_product, acceptor.composition),
                    )
                    if correspondence is False:
                        yield None
                        continue
                    transformation = {
                        "kind": "group_transfer",
                        "resolution": "inventory",
                        "donor": donor.id,
                        "acceptor": acceptor.id,
                        "group": group,
                        "group_charge": qgroup,
                        "donor_product": donor_product.id,
                        "acceptor_product": acceptor_product.id,
                    }
                    if correspondence is None:
                        transformation["unresolved_nuclides"] = True
                    yield _Proposal(
                        family,
                        "net_group_transfer",
                        (donor.id, acceptor.id),
                        products,
                        depth,
                        transformation,
                    )

    def _exchanges(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        for a in composition_groups(left.composition, self.limits.max_leaving_atoms):
            for b in composition_groups(right.composition, self.limits.max_leaving_atoms):
                cores = subtract(left.composition, a), subtract(right.composition, b)
                if not all(cores) or a == b:
                    continue
                parts = merge(cores[0], b), merge(cores[1], a)
                if parts == (right.composition, left.composition):
                    # Same ordered inventories already require a == b. A
                    # reversal also leaves the net elemental partition intact.
                    yield None
                    continue
                for products in self._products(parts, (left.charge, right.charge), depth):
                    correspondence = retained_nuclide_correspondence(
                        (left, products[0], cores[0]), (right, products[1], cores[1])
                    )
                    if correspondence is False:
                        yield None
                        continue
                    transformation: dict[str, object] = {
                        "kind": "group_exchange",
                        "resolution": "inventory",
                        "partners": [left.id, right.id],
                        "partner_products": [state.id for state in products],
                        "groups": [a, b],
                    }
                    if correspondence is None:
                        transformation["unresolved_nuclides"] = True
                    yield _Proposal(
                        family,
                        "net_group_exchange",
                        (left.id, right.id),
                        products,
                        depth,
                        transformation,
                    )

    def _association(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        composition = merge(left.composition, right.composition)
        charge = left.charge + right.charge
        if self._allows(family, "net_association") and abs(charge) <= _MAX_MECHANICAL_CHARGE:
            for state in self._variants(composition, charge, depth):
                yield _Proposal(
                    family,
                    "net_association",
                    (left.id, right.id),
                    (state,),
                    depth,
                    {"kind": "association", "resolution": "inventory"},
                    "unspecified",
                )
        if (
            family == "ion"
            and self._allows(family, "associative_detachment")
            and (left.charge < 0 or right.charge < 0)
            and abs(charge + 1) <= 1
        ):
            for state in self._variants(composition, charge + 1, depth):
                yield _Proposal(
                    family,
                    "associative_detachment",
                    (left.id, right.id),
                    (state, electron_state()),
                    depth,
                    {"kind": "associative_detachment", "resolution": "inventory"},
                )
        if family == "neutral" and self._allows(family, "associative_ionization"):
            for state in self._variants(composition, 1, depth):
                yield _Proposal(
                    family,
                    "associative_ionization",
                    (left.id, right.id),
                    (state, electron_state()),
                    depth,
                    {"kind": "associative_ionization", "resolution": "inventory"},
                )
        if self._allows(family, "net_association_loss"):
            yield from self._association_loss(left, right, depth, family, composition, charge)

    def _association_loss(
        self,
        left: StateCandidate,
        right: StateCandidate,
        depth: int,
        family: str,
        composition: dict[str, int],
        charge: int,
    ) -> Iterator[_Proposal]:
        for leaving in composition_groups(composition, self.limits.max_leaving_atoms):
            core = subtract(composition, leaving)
            if (
                not core
                or abs(charge) > _MAX_MECHANICAL_CHARGE
                or (core, leaving)
                in ((left.composition, right.composition), (right.composition, left.composition))
            ):
                continue
            for products in self._products((core, leaving), (charge, 0), depth):
                yield _Proposal(
                    family,
                    "net_association_loss",
                    (left.id, right.id),
                    products,
                    depth,
                    {
                        "kind": "association_loss",
                        "resolution": "inventory",
                        "leaving_group": leaving,
                    },
                )

    def _heavy_partitions(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        parts = [self._heavy_inventory_partitions(left, right, depth, family)]
        for parent, collider in ((left, right), (right, left)):
            if (
                parent.structure
                and not is_atom(parent.composition)
                and self._allows_any(
                    family,
                    {
                        "collision_induced_dissociation",
                        "dissociation_with_level_transfer",
                        "ion_pair_formation",
                    },
                )
            ):
                parts.append(self._heavy_fragment_graphs(parent, collider, depth, family))
        yield from _interleave(parts)

    def _heavy_inventory_partitions(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        for parent, collider in ((left, right), (right, left)):
            if is_atom(parent.composition):
                continue
            changed_colliders = (
                self._excited_partner_exits(collider, depth)
                if self._allows_any(
                    family, {"dissociation_with_level_transfer", "collision_ionization"}
                )
                else ()
            )
            partitions = (
                parts
                for count in range(2, sum(parent.composition.values()) + 1)
                for parts in composition_partitions(parent.composition, count)
            )
            for parts in partitions:
                for charges in single_charge_assignments(len(parts), parent.charge):
                    fragment_charge = sum(charges)
                    counterparts = tuple(
                        self._partition_counterparts(
                            parent, collider, changed_colliders, fragment_charge, depth, family
                        )
                    )
                    if not counterparts:
                        if self._processes[family] is None:
                            yield None
                        continue
                    for fragments in self._products(parts, charges, depth):
                        for process, counterpart in counterparts:
                            nout = _outgoing_electrons(
                                0,
                                parent.charge + collider.charge,
                                fragment_charge + counterpart.charge,
                            )
                            yield _Proposal(
                                family,
                                process,
                                (parent.id, collider.id),
                                (*fragments, counterpart) + (electron_state(),) * nout,
                                depth,
                                {
                                    "kind": "collision_partition",
                                    "resolution": "inventory",
                                    "parent": parent.id,
                                    "collider": collider.id,
                                    "fragments": sorted(state.id for state in fragments),
                                    "collider_product": counterpart.id,
                                    "outgoing_electrons": nout,
                                },
                            )

    def _heavy_fragment_graphs(
        self, parent: StateCandidate, collider: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        exits = tuple(
            self._partition_counterparts(
                parent,
                collider,
                self._excited_partner_exits(collider, depth)
                if self._allows(family, "dissociation_with_level_transfer")
                else (),
                parent.charge,
                depth,
                family,
            )
        )
        if self._processes[family] is not None and not exits:
            return
        for branch in self._fragment_graphs(parent, depth):
            if branch is None:
                yield None
                continue
            fragments, transformation = branch
            for process, counterpart in exits:
                yield _Proposal(
                    family,
                    process,
                    (parent.id, collider.id),
                    (*fragments, counterpart),
                    depth,
                    {
                        **transformation,
                        "parent": parent.id,
                        "collider": collider.id,
                        "fragments": sorted(state.id for state in fragments),
                        "collider_product": counterpart.id,
                    },
                )

    def _partition_counterparts(
        self,
        parent: StateCandidate,
        collider: StateCandidate,
        changed_colliders: tuple[StateCandidate, ...],
        fragment_charge: int,
        depth: int,
        family: str,
    ) -> Iterator[tuple[str, StateCandidate]]:
        """Assign the collider's exit for a finite fragment charge partition."""
        delta = fragment_charge - parent.charge
        if delta == 0:
            if self._allows_any(family, {"collision_induced_dissociation", "ion_pair_formation"}):
                yield "collision_induced_dissociation", collider
            if self._allows(family, "dissociation_with_level_transfer"):
                for counterpart in changed_colliders:
                    yield "dissociation_with_level_transfer", counterpart
            return
        qcollider = collider.charge - delta
        if (
            abs(delta) == 1
            and family == "ion"
            and self._allows(family, "dissociative_charge_transfer")
            and abs(qcollider) <= _MAX_MECHANICAL_CHARGE
        ):
            for counterpart in self._intact_charge_variants(collider, qcollider, depth):
                yield "dissociative_charge_transfer", counterpart
        if self._allows(family, "dissociative_detachment") and parent.charge < 0 and delta == 1:
            yield "dissociative_detachment", collider
        if delta == 1 and parent.charge >= 0 and self._allows(family, "collision_ionization"):
            for counterpart in (collider, *changed_colliders):
                yield "collision_ionization", counterpart

    def _excited_partner_exits(
        self, collider: StateCandidate, depth: int
    ) -> tuple[StateCandidate, ...]:
        if collider.identity_scope == "composition" or collider.state.kind == "ground":
            return ()
        # A level change is a candidate even when its direction cannot yet be evaluated.
        return self._levels(collider, depth)

    def _heavy_levels(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        for parent, collider in ((left, right), (right, left)):
            for state in self._levels(parent, depth):
                classification = classify_heavy_level_pair(
                    family, (parent, collider), (state, collider)
                )
                process = classification or "level_transfer"
                if self._allows_reaction(family, process, classification):
                    transform = {
                        "kind": "level_transition",
                        "initial": parent.id,
                        "final": state.id,
                        "collider": collider.id,
                    }
                    if classification is not None:
                        transform["process_classification"] = classification
                    yield _Proposal(
                        family,
                        process,
                        (parent.id, collider.id),
                        (state, collider),
                        depth,
                        transform,
                    )
                if self._allows(family, "level_transfer"):
                    for final_collider in self._levels(collider, depth):
                        yield _Proposal(
                            family,
                            "level_transfer",
                            (parent.id, collider.id),
                            (state, final_collider),
                            depth,
                            {
                                "kind": "two_level_transition",
                                "initial": [parent.id, collider.id],
                                "final": [state.id, final_collider.id],
                            },
                        )

    def _heavy_electron_release(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal]:
        for target, collider in ((left, right), (right, left)):
            charge = target.charge + 1
            if abs(charge) > _MAX_MECHANICAL_CHARGE:
                continue
            detachment = target.charge < 0
            counterparts: tuple[StateCandidate, ...] = (collider,)
            if not detachment:
                counterparts += self._excited_partner_exits(collider, depth)
            for final_target in self._intact_charge_variants(target, charge, depth):
                for counterpart in counterparts:
                    process = "collisional_detachment" if detachment else "collision_ionization"
                    if (
                        counterpart.id != collider.id
                        and family == "neutral"
                        and collider.state.manifold == "electronic"
                        and counterpart.state.kind == "ground"
                    ):
                        process = "penning_ionization"
                    if not self._allows(family, process):
                        continue
                    transformation = {
                        "kind": "detachment" if detachment else "collision_ionization",
                        "parent": target.id,
                        "product": final_target.id,
                        "collider": collider.id,
                    }
                    if counterpart.id != collider.id:
                        transformation["collider_product"] = counterpart.id
                    yield _Proposal(
                        family,
                        process,
                        (target.id, collider.id),
                        (final_target, counterpart, electron_state()),
                        depth,
                        transformation,
                    )

    def _graphs(
        self, left: StateCandidate, right: StateCandidate, depth: int, family: str
    ) -> Iterator[_Proposal | None]:
        processes = frozenset(
            process for process in PAIR_EDIT_PROCESSES if self._allows(family, process)
        )
        try:
            for edit in pair_edits(left, right, depth, processes=processes):
                if edit is None:
                    yield None
                    continue
                for products, transformation in self._graph_products(
                    edit.products, edit.transformation, depth
                ):
                    yield _Proposal(
                        family,
                        edit.process,
                        (left.id, right.id),
                        products,
                        depth,
                        {**transformation, "reactants": [left.id, right.id]},
                    )
        except StructureUnavailable as error:
            self._gap(left.id + " + " + right.id, "graph_pair_edits", str(error))

    def _graph_products(
        self,
        products: tuple[StateCandidate, ...],
        transformation: dict,
        depth: int,
    ) -> Iterator[tuple[tuple[StateCandidate, ...], dict]]:
        """Apply scoped state identities while preserving unresolved graph hypotheses."""
        alternatives = [self._graph_states(state, depth) for state in products]
        for selected in product(*alternatives):
            mapped = [
                {**entry, "state": state.id}
                for state, entry in zip(selected, transformation["products"], strict=True)
            ]
            yield selected, {**transformation, "products": mapped}

    def _graph_states(self, state: StateCandidate, depth: int) -> tuple[StateCandidate, ...]:
        if self._identify_graph_state is not None:
            if state.id not in self._identified_graph_states:
                self._identified_graph_states[state.id] = self._identify_graph_state(state)
            if identified := self._identified_graph_states[state.id]:
                return (
                    replace(
                        identified,
                        depth=depth,
                        classes=(identified.classes | state.classes) - {"feed"},
                        introduced_by=tuple(
                            sorted(set(identified.introduced_by + state.introduced_by))
                        ),
                    ),
                )
        found = {state.id: state}
        key = self._graph_key(state)
        inventory = self._inventory_key(state)
        offered = {
            identifier: item
            for identifier in self._inventory.get(inventory, ())
            if (item := self.result.states[identifier]).identity_scope == "state"
        }
        offered.update(self._known.get(inventory, {}))
        for known in offered.values():
            same = key is not None and self._graph_key(known) == key
            atom = (
                is_atom(state.composition)
                and known.structure is None
                and not declares_nuclides(state)
            )
            if known.phase == state.phase and (same or atom):
                found[known.id] = replace(known, depth=depth, classes=known.classes - {"feed"})
        return tuple(found[name] for name in sorted(found))

    def _graph_key(self, state: StateCandidate) -> str | None:
        if state.id not in self._graph_keys:
            self._graph_keys[state.id] = structure_key(state)
        return self._graph_keys[state.id]


def _charge_exchange_process(
    process: str,
    left: StateCandidate,
    right: StateCandidate,
    products: tuple[StateCandidate, ...],
) -> str | None:
    if process != "charge_exchange" or {state.id for state in products} != {left.id, right.id}:
        return process
    if left.charge * right.charge != 0 or resonant_charge_correspondence(left, right) is False:
        return None
    return "resonant_charge_exchange"


def _same_equation_id(reaction: ReactionCandidate, process: str) -> str:
    return reaction_id(replace(reaction, process=process).key)


def _prefer_level_declaration(
    current: SourceChannel, offered: SourceChannel, classification: str
) -> SourceChannel:
    if current[0].id == offered[0].id:
        # One of the two may be a request for the existing source branch.
        return current if current[0].origin != "requested" else offered
    return min(
        (current, offered),
        key=lambda choice: (
            choice[0].origin != "requested",
            choice[0].process != classification,
            choice[0].id,
        ),
    )


def _describe_level_declaration(
    reaction: ReactionCandidate, states: dict[str, StateCandidate]
) -> tuple[ReactionCandidate, bool, str | None]:
    if "process_classification" in reaction.transformation:
        # A source supplies participant roles. The classification belongs to this run.
        transformation = reaction.transformation.copy()
        transformation.pop("process_classification")
        reaction = replace(reaction, transformation=transformation)
    if not heavy_level_correspondence(reaction, states):
        return reaction, False, None
    claim, _ = equation_assessment(reaction, states, checked_balance(reaction, states))
    if claim.verdict == VERDICT_FAIL:
        return reaction, False, None
    return reaction, True, heavy_level_classification(reaction, states)


def _level_declaration(
    choices: list[SourceChannel], *, classification: str | None
) -> SourceChannel | None:
    """Keep a single exact ID for a represented step when its declarations agree."""
    named = {reaction.process for reaction, _ in choices} - {"level_transfer"}
    requests = {reaction.id for reaction, _ in choices if reaction.origin == "requested"}
    if classification is None and (len(named) > 1 or len(requests) > 1):
        return None  # Retain competing directions for inspection.
    if len(requests) > 1:
        raise ValueError(
            f"requested reactions duplicate a proved level transition: {choices[0][0].equation}"
        )
    priority = classification or next(iter(named), "level_transfer")
    merged = choices[0]
    for offered in choices[1:]:
        merged = _prefer_level_declaration(merged, offered, priority)
    chosen, states = merged
    if classification is not None:
        chosen = replace(
            chosen,
            transformation=chosen.transformation | {"process_classification": classification},
        )
    return chosen, states


def _outgoing_electrons(incident: int, heavy_in_charge: int, heavy_out_charge: int) -> int:
    """Conserve total charge, including the incident and emitted free electrons."""
    return incident + heavy_out_charge - heavy_in_charge


def _interleave(iterators: list[Iterator[_Proposal | None]]) -> Iterator[_Proposal | None]:
    pending = deque(iterators)
    while pending:
        iterator = pending.popleft()
        try:
            yield next(iterator)
        except StopIteration:
            continue
        pending.append(iterator)


def _terms(species_ids: tuple[str, ...]) -> tuple[Term, ...]:
    counts = Counter(species_ids)
    return tuple(
        Term(state, float(counts[state]))
        for state in sorted(counts, key=lambda item: (item != ELECTRON, item))
    )
