"""Match a represented event to its declared process and retain usable participant roles."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, replace

from reactgen.balance import Balance, conservation, retained_nuclide_correspondence
from reactgen.chemistry import electron_partition_process, merge, subtract
from reactgen.model import (
    ELECTRON,
    Assessment,
    CandidateSet,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    ThermochemicalCalculation,
    binary_collision_partners,
    has_negative_electron_count,
    reaction_scope_processes,
    validate_stoichiometric_terms,
)
from reactgen.structure import (
    charge_target_correspondence,
    physical_state_key,
    resonant_charge_correspondence,
    state_domains_overlap,
    validate_graph_transformation,
)
from reactgen.transformations import (
    INPUT_ROLES,
    OUTPUT_ROLES,
    state_role_bindings,
    transformation_witnesses,
)

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict, not a credential
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"
VERDICT_NA = "not_applicable"


def assess_consistency(reaction: ReactionCandidate, candidates: CandidateSet) -> Assessment:
    """Check bookkeeping and the declared process pattern, not physical occurrence."""
    result, process = equation_assessment(
        reaction, candidates.states, checked_balance(reaction, candidates.states)
    )
    return directional_level_consistency(
        reaction, candidates.states, result, process.level_transitions
    )


def checked_balance(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> Balance | Assessment:
    try:
        validate_stoichiometric_terms(reaction.reactants)
        validate_stoichiometric_terms(reaction.products)
    except ValueError as error:
        return Assessment(VERDICT_FAIL, ("stoichiometry",), str(error))
    return conservation(reaction.reactants, reaction.products, states)


def equation_assessment(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate], balance: Balance | Assessment
) -> tuple[Assessment, ProcessMatch]:
    if isinstance(balance, Assessment):
        result, process = balance, ProcessMatch(False)
    else:
        result, process = _equation_consistency(reaction, states, balance)
    return replace(
        result,
        proposition="equation_consistency",
        scope=(
            "Represented gas-side change and declared material reservoir; wall mechanism and "
            "complete surface balance are undetermined."
            if reaction.process in _SURFACE_PROCESSES
            else "Element and charge accounting, participant family and defined process "
            "pattern; occurrence, activation and rates are undetermined."
        ),
    ), process


def _equation_consistency(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate], result: Balance
) -> tuple[Assessment, ProcessMatch]:
    if result.missing:
        return Assessment(
            VERDICT_FAIL,
            ("state index",),
            f"unknown states: {', '.join(result.missing)}",
        ), ProcessMatch(False)
    if participant_problem := _family_problem(reaction, states) or _electron_inventory_problem(
        reaction, states
    ):
        return Assessment(
            VERDICT_FAIL, ("collision participants",), participant_problem
        ), ProcessMatch(False)
    if reaction.surface is None and not result.charge_conserved:
        return Assessment(
            VERDICT_FAIL,
            ("charge conservation",),
            f"charge {result.left_charge:+g} -> {result.right_charge:+g}; "
            f"difference {result.charge_difference:+g}",
        ), ProcessMatch(False)
    if not result.elements_conserved and reaction.surface is None:
        return Assessment(
            VERDICT_FAIL,
            ("element conservation",),
            f"elements {result.left_elements} -> {result.right_elements}; "
            f"differences {result.element_differences}",
        ), ProcessMatch(False)
    if result.isotope_conflicts and reaction.surface is None:
        return Assessment(
            VERDICT_FAIL,
            ("isotope conservation",),
            "explicit isotope labels cannot balance for " + ", ".join(result.isotope_conflicts),
        ), ProcessMatch(False)
    process = _match_process(reaction, states)
    if process.pattern is False:
        return Assessment(
            VERDICT_FAIL,
            ("process equation pattern",),
            f"equation does not match the {reaction.process} participant/state pattern",
        ), process
    if not result.elements_conserved:
        return Assessment(
            VERDICT_UNKNOWN,
            (f"surface reservoir:{reaction.surface}",),
            "gas-phase element balance needs explicit surface stoichiometry",
            requirements=(
                Requirement(
                    "source_information",
                    reaction.id,
                    "surface_stoichiometry",
                    "specify the surface species and stoichiometry exchanged with the gas phase",
                ),
            ),
        ), process
    if process.pattern is None:
        return _unresolved_process_pattern(reaction, result.charge_conserved), process
    return _consistent_result(reaction, result.charge_conserved), process


_CHARGE_TRANSFER_PROCESSES = {
    "charge_exchange",
    "resonant_charge_exchange",
    "mutual_neutralization",
}
_GROUP_TRANSFER_PROCESSES = {"net_group_transfer", "ligand_transfer"}


def _unresolved_process_pattern(reaction: ReactionCandidate, charge_conserved: bool) -> Assessment:
    process = reaction.process
    if reaction.third_body is None and process in _LOCAL_GRAPH_PRODUCTS:
        message = "the local bond transformation requires compatible structures and atom mapping"
        requirement = Requirement("identity", reaction.id, "bond_transformation", message)
    elif reaction.third_body is None and process in _SURFACE_PROCESSES:
        message = "the represented gas-side change does not resolve the surface process"
        requirement = Requirement(
            "source_information",
            reaction.id,
            "surface_process",
            "provide the gas-side changes and the corresponding surface participation",
        )
    elif reaction.third_body is None and process in {
        *_CHARGE_TRANSFER_PROCESSES,
        *_GROUP_TRANSFER_PROCESSES,
        "net_group_exchange",
    }:
        if process == "resonant_charge_exchange":
            quantity = "resonant_charge_correspondence"
            message = "the ion and neutral cannot yet be identified as the same nuclear system"
        elif process in _GROUP_TRANSFER_PROCESSES:
            quantity = "group_transfer_correspondence"
            message = "the group transfer's per-particle nuclear correspondence is unresolved"
        elif process == "net_group_exchange":
            quantity = "group_exchange_correspondence"
            message = "the exchanged groups and retained nuclear inventories are unresolved"
        else:
            quantity = "charge_transfer_correspondence"
            message = "the charge transfer's per-particle nuclear correspondence is unresolved"
        requirement = Requirement(
            "identity",
            reaction.id,
            quantity,
            "resolve isotope and structure identity for the corresponding participants",
        )
    else:
        mapping_pending = (
            bool(reaction.transformation)
            and process in _HEAVY_FRAGMENTS
            and reaction.third_body is None
        )
        message = (
            "the declared fragmentation mapping could not be verified"
            if mapping_pending
            else f"process {process!r} has no defined equation pattern. "
            "Element and charge balance are accounted for. Process consistency is undetermined"
        )
        requirement = Requirement(
            "external_models",
            reaction.id,
            f"process_pattern:{process}",
            "verify the declared parent, fragments and collision partner with the "
            "structures and graph support needed for the mapping"
            if mapping_pending
            else "define the participant and state pattern for this physical process",
        )
    return Assessment(
        VERDICT_UNKNOWN,
        _balance_basis(reaction, charge_conserved),
        message,
        requirements=(requirement,),
    )


def _electron_inventory_problem(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> str | None:
    return next(
        (
            f"{term.species} has positive charge exceeding its nuclear charge"
            for term in (*reaction.reactants, *reaction.products)
            if has_negative_electron_count(states[term.species])
        ),
        None,
    )


def _family_problem(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> str | None:
    """Check the declared carriers and reservoir, without inventing missing context."""
    for name in ("surface", "third_body"):
        value = getattr(reaction, name)
        if value is not None and (not isinstance(value, str) or not value.strip()):
            return f"{name} must identify a nonempty reservoir or collision partner"
    if reaction.family == "surface" and reaction.surface is None:
        return "a surface process requires an explicit material reservoir"
    if reaction.surface is not None and reaction.family in {"electron", "ion", "neutral"}:
        return "an explicit surface reservoir contradicts the declared gas-collision family"
    if reaction.family in {"electron", "ion", "neutral"} and any(
        term.species != ELECTRON and states[term.species].phase not in {"gas", "unknown"}
        for term in (*reaction.reactants, *reaction.products)
    ):
        return "a nongas participant contradicts the declared gas-collision family"
    electron = any(term.species == ELECTRON for term in reaction.reactants)
    charged = any(
        states[term.species].charge for term in reaction.reactants if term.species != ELECTRON
    )
    if reaction.family == "electron" and not electron:
        return "an electron process requires an incident electron"
    if reaction.family == "ion" and electron:
        return "an incident electron belongs to the electron family, not an ion collision family"
    if reaction.family == "ion" and not charged:
        return "an ion process requires a charged heavy reactant"
    if reaction.family == "neutral" and (electron or charged):
        return "a neutral process has a charged reactant"
    return None


def _balance_basis(reaction: ReactionCandidate, charge_conserved: bool) -> tuple[str, ...]:
    return (
        "element conservation",
        "charge conservation"
        if charge_conserved
        else f"surface charge reservoir:{reaction.surface}",
    )


def _consistent_result(reaction: ReactionCandidate, charge_conserved: bool) -> Assessment:
    basis = (*_balance_basis(reaction, charge_conserved), "process equation pattern")
    notes = "equation, family, and process agree; physical occurrence is undetermined"
    if reaction.process in _SURFACE_PROCESSES:
        notes = "the represented gas-side change agrees; the surface mechanism is undetermined"
    if reaction.surface is not None and not charge_conserved:
        notes = "gas charge changes under the explicit surface-reservoir convention"
    if reaction.process in _ELECTRON_CHARGE_CHANGES or reaction.process in {
        "charge_exchange",
        "collision_ionization",
        "collisional_detachment",
        "dissociative_charge_transfer",
        "mutual_neutralization",
        "penning_ionization",
    }:
        notes += ". The formula match leaves any unverified structures unresolved"
    if (
        reaction.process in {"attachment", "recombination", "association"}
        and not reaction.third_body
    ):
        notes += (
            "; energy stabilization is unspecified"
            if reaction.stabilization in {None, "unspecified"}
            else f"; stabilization convention:{reaction.stabilization}"
        )
    if reaction.process == "dissociation" and reaction.family in {"neutral", "ion"}:
        notes += "; activation mechanism and product energy partition are undetermined"
    return Assessment(VERDICT_PASS, basis, notes)


def conservation_assessment(
    reaction: ReactionCandidate, result: Balance | Assessment
) -> Assessment:
    requirements: tuple[Requirement, ...] = ()
    if reaction.surface is not None:
        verdict, message = VERDICT_NA, "the gas-only balance excludes the material reservoir"
    elif isinstance(result, Assessment):
        verdict, message = result.verdict, result.message
    elif result.missing:
        verdict, message = VERDICT_UNKNOWN, "participant identities are missing"
    elif not result.elements_conserved or not result.charge_conserved:
        verdict = VERDICT_FAIL
        message = (
            f"element differences {result.element_differences}; "
            f"charge difference {result.charge_difference:g}"
        )
    elif result.isotope_conflicts:
        verdict = VERDICT_FAIL
        elements = ", ".join(result.isotope_conflicts)
        message = f"explicit isotope labels cannot balance for {elements}"
    elif result.isotope_unresolved:
        verdict = VERDICT_UNKNOWN
        elements = ", ".join(result.isotope_unresolved)
        message = f"element and charge balance hold; incomplete isotope identities for {elements}"
        requirements = (
            Requirement(
                "identity",
                reaction.id,
                "isotopic_composition",
                f"identify the isotope labels for {elements} in the unmatched participants",
            ),
        )
    else:
        verdict, message = VERDICT_PASS, "represented nuclear and charge inventories balance"
    return Assessment(
        verdict,
        ("declared reactant/product inventories",),
        message,
        proposition="element_charge_conservation",
        scope="Element and charge inventories, with explicit isotope identities when represented.",
        requirements=requirements,
    )


def isotope_inventory_requirements(conservation: Assessment) -> tuple[Requirement, ...]:
    """Return unresolved identities needed to apply quantities to the balanced endpoints."""
    return tuple(
        requirement
        for requirement in conservation.requirements
        if requirement.responsibility == "identity"
        and requirement.quantity == "isotopic_composition"
    )


@dataclass(frozen=True)
class _Participants:
    left: list[StateCandidate]
    right: list[StateCandidate]
    right_inventory: tuple[tuple[StateCandidate, float], ...]
    left_n: float
    right_n: float
    left_e: float
    right_e: float
    same_composition: bool
    same_species: bool
    integer_molecularity: bool

    @property
    def one_parent(self) -> bool:
        return self.left_n == 1 and len(self.left) == 1

    @property
    def parent_sign(self) -> int:
        if not self.left or not self.left[0].charge:
            return 0
        return 1 if self.left[0].charge > 0 else -1

    @property
    def collision(self) -> bool:
        return self.integer_molecularity and self.left_e == self.right_e == 0 and self.left_n == 2


def _participants(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> _Participants:
    sides = []
    bags: list[dict[tuple, float]] = []
    for terms in (reaction.reactants, reaction.products):
        heavy = [term for term in terms if term.species != ELECTRON]
        expandable = sum(term.n for term in heavy) <= 5 and all(
            term.n in {1.0, 2.0, 3.0} for term in heavy
        )
        sides.append(
            [
                states[term.species]
                for term in heavy
                for _ in range(int(term.n) if expandable else 1)
            ]
        )
        bag: dict[tuple, float] = {}
        for term in heavy:
            key = tuple(sorted(states[term.species].composition.items()))
            bag[key] = bag.get(key, 0.0) + term.n
        bags.append(bag)
    reactants, products = reaction.equation_key[2:]
    return _Participants(
        sides[0],
        sides[1],
        tuple((states[name], n) for name, n in products if name != ELECTRON),
        sum(term.n for term in reaction.reactants if term.species != ELECTRON),
        sum(term.n for term in reaction.products if term.species != ELECTRON),
        sum(term.n for term in reaction.reactants if term.species == ELECTRON),
        sum(term.n for term in reaction.products if term.species == ELECTRON),
        bags[0] == bags[1],
        reactants == products,
        all(float(term.n).is_integer() for term in (*reaction.reactants, *reaction.products)),
    )


_LOCAL_GRAPH_PRODUCTS = {
    "isotope_exchange": 2,
    "radical_abstraction": 2,
    "radical_disproportionation": 2,
    "radical_recombination": 1,
    "radical_addition": 1,
    "insertion": 1,
    "substitution": 2,
    "coordinate_addition": 1,
}
_SURFACE_PROCESSES = {"surface_recombination", "surface_neutralization"}


@dataclass(frozen=True, order=True)
class CollisionRoles:
    """Matched physical participants, independent of an energy model's prerequisites."""

    target: str
    product: str
    partner: str
    partner_product: str


@dataclass(frozen=True)
class ProcessMatch:
    pattern: bool | None
    level_transitions: tuple[tuple[str, str], ...] = ()
    collision_roles: tuple[CollisionRoles, ...] = ()


def _match_process(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> ProcessMatch:
    """Check a pattern in its declared family, without inventing an inducer.

    True/False concerns a defined participant/state pattern. None means the
    family or inducing process has no applicable pattern. Formula shape alone
    does not establish an elementary mechanism, rate, spin, or stabilization.
    """
    if reaction.family not in {"electron", "ion", "neutral", "surface"}:
        return ProcessMatch(None)
    participants = _participants(reaction, states)
    if not _local_graph_event(reaction, participants):
        return ProcessMatch(False)
    declared, level_options = _match_transformation(reaction, states, participants)
    if declared is False:
        return ProcessMatch(False)
    if reaction.process == "penning_ionization":
        return _match_penning(reaction, participants, declared, level_options)
    return _finish_process_match(reaction, participants, declared, level_options)


def _local_graph_event(reaction: ReactionCandidate, p: _Participants) -> bool:
    products = _LOCAL_GRAPH_PRODUCTS.get(reaction.process)
    if products is None:
        return True
    if not (reaction.family in {"ion", "neutral"} and p.collision and p.right_n == products):
        return False
    return reaction.process != "isotope_exchange" or (
        reaction.family == "neutral"
        and all(term.n == 1 for term in (*reaction.reactants, *reaction.products))
    )


def _finish_process_match(
    reaction: ReactionCandidate,
    participants: _Participants,
    declared: bool | None,
    level_options: set[tuple[tuple[str, str], ...]],
) -> ProcessMatch:
    ordinary = _ordinary_pattern(reaction, participants, declared)
    if (
        ordinary is True
        and declared is None
        and reaction.transformation
        and reaction.process
        in {
            *_HEAVY_FRAGMENTS,
            *_CHARGE_TRANSFER_PROCESSES,
            *_GROUP_TRANSFER_PROCESSES,
            "net_group_exchange",
        }
    ):
        return ProcessMatch(None, _unique_level_option(level_options))
    # A role map supports state correspondence. A named direction or exact
    # resonance also requires the corresponding physical pattern.
    independent = reaction.process in {"excitation", "deexcitation", "resonant_charge_exchange"}
    pattern = declared if declared is True and ordinary is None and not independent else ordinary
    if (
        pattern is True
        and reaction.third_body is not None
        and reaction.process != "three_body_association"
    ):
        # An implicit collider changes molecularity. Existing binary patterns
        # do not establish that additional collision model; a contradiction
        # of the named process itself still remains False. Verified state pairs
        # still describe independent internal level differences.
        return ProcessMatch(
            None,
            _matched_level_transitions(reaction, participants, None, level_options),
        )
    if pattern is False:
        return ProcessMatch(False)
    level_transitions = _matched_level_transitions(
        reaction,
        participants,
        pattern,
        level_options,
    )
    return ProcessMatch(pattern, level_transitions)


def _ordinary_pattern(
    reaction: ReactionCandidate,
    p: _Participants,
    declared: bool | None,
) -> bool | None:
    if reaction.process == "net_group_exchange" and declared is True:
        return True
    if reaction.process in _DIRECTIONAL_HEAVY_LEVELS:
        return None if reaction.family == "surface" else bool(_state_transfer_roles(reaction, p))
    if reaction.process == "level_transfer" and reaction.family != "electron":
        # Identical state inventories need an explicit map to distinguish an exchange.
        has_match = next(_heavy_level_matches(p), None) is not None
        return None if has_match and p.same_species else has_match
    return _participant_pattern(reaction, p)


def _participant_pattern(reaction: ReactionCandidate, participants: _Participants) -> bool | None:
    process = reaction.process
    if process == "elastic":
        return (
            participants.integer_molecularity
            and participants.same_species
            and participants.left_n + participants.left_e == 2
        )
    if process.startswith("net_") or process == "level_transfer":
        return _net_pattern(reaction, participants)
    if process in _LOCAL_GRAPH_PRODUCTS and process != "radical_abstraction":
        return None  # A formula pattern cannot establish a local graph edit.
    if process in {"associative_detachment", "associative_ionization"}:
        return _associative_electron_pattern(reaction, participants)
    if process == "three_body_association":
        return (
            reaction.third_body is not None
            and reaction.surface is None
            and participants.integer_molecularity
            and participants.left_n + participants.left_e == 2
            and participants.right_n + participants.right_e == 1
        )
    if process in _SURFACE_PROCESSES:
        return _surface_gas_pattern(reaction, participants)
    if reaction.family == "electron":
        electron_pattern = _electron_pattern(process, participants)
        if electron_pattern is not None:
            return electron_pattern and reaction.surface is None
        # A defined heavy-particle process can contradict this family, but an
        # unrecognized process is not made false merely for missing support.
        return _heavy_pattern(reaction, participants)
    if reaction.family in {"neutral", "ion"}:
        return _heavy_pattern(reaction, participants)
    return None


def _surface_gas_pattern(reaction: ReactionCandidate, p: _Participants) -> bool | None:
    if reaction.family != "surface" or reaction.surface is None or p.same_species:
        return False
    if p.left_e or p.right_e or any(state.phase != "gas" for state in (*p.left, *p.right)):
        return None
    if reaction.process == "surface_recombination":
        if _surface_recombination_products(reaction, p):
            return True
        return None
    if p.left_n == p.right_n == len(p.left) == len(p.right) == 1:
        initial, final = p.left[0], p.right[0]
        return (initial.charge != 0 and final.charge == 0) and charge_target_correspondence(
            initial, final
        )
    return None


def _surface_recombination_products(reaction: ReactionCandidate, p: _Participants) -> bool:
    if not (
        len(reaction.reactants) == len(reaction.products) == 1
        and len(p.left) > 0
        and len(p.right) > 0
        and p.left[0].charge == p.right[0].charge == 0
        and 0 < p.right_n < p.left_n
    ):
        return False
    # A wall recombination record may be normalized per lost gas particle.
    initial, product = p.left[0].composition, p.right[0].composition
    if not initial or initial.keys() != product.keys():
        return False
    element = next(iter(initial))
    count, remainder = divmod(product[element], initial[element])
    return (
        count >= 2
        and not remainder
        and all(product[key] == count * n for key, n in initial.items())
    )


def _associative_electron_pattern(reaction: ReactionCandidate, p: _Participants) -> bool:
    if not (
        p.integer_molecularity
        and p.left_e == 0
        and p.right_e == 1
        and p.left_n == 2
        and p.right_n == len(p.right) == 1
    ):
        return False
    if reaction.process == "associative_ionization":
        return (
            reaction.family == "neutral"
            and all(state.charge == 0 for state in p.left)
            and p.right[0].charge == 1
        )
    return reaction.family == "ion" and any(state.charge < 0 for state in p.left)


_DIRECTIONAL_ELECTRON_LEVELS = {"excitation": 1, "deexcitation": -1}


_ELECTRON_CHARGE_CHANGES = {
    "ionization": (2, 1, 0),
    "attachment": (0, -1, 0),
    "recombination": (0, -1, 1),
    "detachment": (2, 1, -1),
}


def _electron_pattern(process: str, p: _Participants) -> bool | None:
    if process in _ELECTRON_CHARGE_CHANGES:
        emitted, difference, sign = _ELECTRON_CHARGE_CHANGES[process]
        parent_sign_matches = p.parent_sign == sign or (
            process == "ionization" and p.parent_sign == 1
        )
        return (
            p.left_e == 1
            and p.right_e == emitted
            and p.one_parent
            and p.right_n == 1
            and len(p.right) == 1
            and parent_sign_matches
            and p.right[0].charge == p.left[0].charge + difference
            and _charge_change_target(p.left[0], p.right[0])
        )
    if process in {
        "dissociation",
        "dissociative_ionization",
        "dissociative_attachment",
        "dissociative_recombination",
        "dissociative_detachment",
        "ion_pair_formation",
    }:
        charges = (state.charge for state in p.right)
        return (
            p.integer_molecularity
            and p.left_e == 1
            and p.one_parent
            and p.right_n >= 2
            and p.right_e in {0, 1, 2}
            and electron_partition_process(p.left[0].charge, p.right_e, charges) == process
        )
    if process in _DIRECTIONAL_ELECTRON_LEVELS:
        valid = (
            p.left_e == p.right_e == 1
            and p.one_parent
            and p.right_n == 1
            and len(p.right) == 1
            and _internal_state_change(p.left[0], p.right[0])
        )
        if not valid:
            return False
        if p.left[0].state.kind != "ground" and p.right[0].state.kind != "ground":
            return True  # The signed gap determines the direction after endpoint reduction.
        return (
            p.right[0].state.kind != "ground"
            if process == "excitation"
            else p.left[0].state.kind != "ground"
        )
    return None


_HEAVY_FRAGMENTS = {
    "collision_induced_dissociation": "holding",
    "projectile_dissociation": "holding",
    "dissociation_with_level_transfer": "level_transfer",
    "dissociative_charge_transfer": "charge_transfer",
    "collisional_detachment": "detachment",
    "dissociative_detachment": "detachment",
}

_DIRECTIONAL_HEAVY_LEVELS = {
    "ion_induced_excitation": ("ion", 1),
    "ion_induced_deexcitation": ("ion", -1),
    "quenching": ("neutral", -1),
    "v_t_relaxation": ("neutral", -1),
}


def _heavy_pattern(reaction: ReactionCandidate, p: _Participants) -> bool | None:
    process = reaction.process
    if process in {"dissociation", "association"}:
        return _heavy_combination_pattern(reaction, p)
    if process in {"charge_exchange", "resonant_charge_exchange"}:
        valid = (
            reaction.family == "ion"
            and p.collision
            and p.right_n == len(p.left) == len(p.right) == 2
            and p.integer_molecularity
            and p.same_composition
            and any(state.charge for state in p.left)
        )
        if process == "resonant_charge_exchange":
            if not (valid and p.same_species and any(state.charge == 0 for state in p.left)):
                return False
            return resonant_charge_correspondence(p.left[0], p.left[1])
        return _charge_redistribution(p) if valid and not p.same_species else False
    if process == "mutual_neutralization":
        valid = (
            reaction.family == "ion"
            and p.collision
            and p.right_n == len(p.left) == len(p.right) == 2
            and p.same_composition
            and sorted(state.charge for state in p.left) == [-1, 1]
            and all(state.charge == 0 for state in p.right)
        )
        return _charge_redistribution(p) if valid else False
    if process in _HEAVY_FRAGMENTS:
        return _collision_fragment_pattern(reaction, p)
    return _heavy_reactive_pattern(reaction, p)


def _heavy_reactive_pattern(reaction: ReactionCandidate, p: _Participants) -> bool | None:
    process = reaction.process
    if process in {"ligand_transfer", "radical_abstraction"}:
        transfers = [
            (group, match)
            for group, charge, match in _inventory_transfers(
                p, require_partition_change=process != "radical_abstraction"
            )
            if charge == 0
        ]
        if process == "radical_abstraction":
            return None if any(group == {"H": 1} for group, _ in transfers) else False
        return _role_verdict(match for _, match in transfers)
    if process == "reactive_scattering":
        return p.collision and p.right_n >= 2 and not p.same_species
    if process in {"ionization", "collision_ionization"}:
        if process == "ionization" and p.left_e == 0 and p.left_n == 1:
            return None
        return _collision_ionization_pattern(reaction, p)
    return None


def _collision_ionization_pattern(
    reaction: ReactionCandidate, p: _Participants, declared: dict | None = None
) -> bool:
    return next(_collision_ionization_matches(reaction, p, declared), None) is not None


def _collision_ionization_matches(
    reaction: ReactionCandidate, p: _Participants, declared: dict | None = None
) -> Iterator[tuple[StateCandidate, StateCandidate, StateCandidate, StateCandidate]]:
    """Yield matched target, ion product, collider and collider product."""
    penning = reaction.process == "penning_ionization"
    if not (
        reaction.family in {"neutral", "ion"}
        and (not penning or reaction.family == "neutral")
        and p.integer_molecularity
        and p.left_e == 0
        and p.right_e == 1
        and p.left_n == p.right_n == len(p.left) == len(p.right) == 2
    ):
        return
    for target, collider in (p.left, p.left[::-1]):
        for product, counterpart in (p.right, p.right[::-1]):
            if (
                target.charge < 0
                or product.charge != target.charge + 1
                or not _charge_change_target(target, product)
                or not (
                    collider.key == counterpart.key
                    or _internal_state_change(
                        collider,
                        counterpart,
                        allow_missing_structure=penning and declared is None,
                    )
                )
                or (
                    penning
                    and (collider.state.manifold != "electronic" or collider.key == counterpart.key)
                )
            ):
                continue
            if declared is None:
                yield target, product, collider, counterpart
            elif declared.get("kind") == "penning":
                if (
                    declared.get("donor") == collider.id
                    and declared.get("donor_product") == counterpart.id
                    and declared.get("target") == target.id
                ):
                    yield target, product, collider, counterpart
            elif (
                declared.get("parent") == target.id
                and declared.get("product") == product.id
                and declared.get("collider") == collider.id
                and declared.get("collider_product", collider.id) == counterpart.id
            ):
                yield target, product, collider, counterpart


def _charge_redistribution(p: _Participants) -> bool | None:
    left, right = p.left
    options = [
        (charge_target_correspondence(left, a), charge_target_correspondence(right, b))
        for a, b in (p.right, p.right[::-1])
        if a.charge != left.charge and b.charge - right.charge == left.charge - a.charge
    ]
    if (True, True) in options:
        return True
    return None if any(False not in option for option in options) else False


def _heavy_combination_pattern(reaction: ReactionCandidate, p: _Participants) -> bool | None:
    """Check one-parent fragmentation or two-entity association equations.

    These are deliberately minimum equation patterns, using IUPAC dissociation
    D01801 and association A00472 (A + B -> AB is also the example in 08184).
    Their agreement does not prove a microscopic single step or a stable
    product. Other collision- or photon-induced fragmentation, and higher
    molecularity association, need their own declared process/model.
    """
    if (
        reaction.family not in {"neutral", "ion"}
        or p.left_e != 0
        or p.right_e != 0
        or reaction.surface is not None
    ):
        return False
    if reaction.process == "dissociation":
        if not p.one_parent or reaction.third_body is not None:
            return None
        return p.integer_molecularity and p.right_n >= 2
    if p.left_n > 2 and p.right_n == 1:
        return None
    return p.collision and p.right_n == 1 and reaction.third_body is None


def _state_transfer_roles(reaction: ReactionCandidate, p: _Participants) -> set[tuple[str, str]]:
    process = reaction.process
    family, direction = _DIRECTIONAL_HEAVY_LEVELS[process]
    if reaction.family != family:
        return set()
    roles = set()
    for changes in _heavy_level_matches(p):
        if len(changes) != 1:
            continue
        ((initial, final),) = changes
        upper, lower = (initial, final) if direction < 0 else (final, initial)
        if upper.state.kind == "ground":
            continue
        if process == "v_t_relaxation" and (
            upper.state.manifold != "vibrational"
            or lower.state.manifold not in {"vibrational", "ground"}
        ):
            continue
        roles.add((initial.id, final.id))
    return roles


def _heavy_level_matches(
    p: _Participants,
) -> Iterator[tuple[tuple[StateCandidate, StateCandidate], ...]]:
    if not (
        p.integer_molecularity
        and p.collision
        and p.right_n == 2
        and len(p.left) == len(p.right) == 2
    ):
        return
    yield from _paired_level_changes((p.left[0], p.left[1]), (p.right[0], p.right[1]))


def _paired_level_changes(
    left: tuple[StateCandidate, StateCandidate], right: tuple[StateCandidate, StateCandidate]
) -> Iterator[tuple[tuple[StateCandidate, StateCandidate], ...]]:
    for exit_pair in (right, right[::-1]):
        changes = tuple((a, b) for a, b in zip(left, exit_pair, strict=True) if a.key != b.key)
        if all(_internal_state_change(a, b) for a, b in changes):
            yield changes


def classify_heavy_level_pair(
    family: str,
    left: tuple[StateCandidate, StateCandidate],
    right: tuple[StateCandidate, StateCandidate],
) -> str | None:
    """Classify a unique state change with an unchanged collision partner.

    The ground/excited order supplies direction without a thermodynamic or
    kinetic calculation. Two changing participants and unresolved states keep
    their generic classification.
    """
    if any(state.id == ELECTRON or state.phase != "gas" for state in (*left, *right)) or family != (
        "ion" if any(state.charge for state in left) else "neutral"
    ):
        return None
    if (change := _single_level_change(left, right)) is None:
        return None
    initial_id, final_id = change
    initial = next(state for state in left if state.id == initial_id)
    final = next(state for state in right if state.id == final_id)
    if any(state.state.resolution != "resolved" for state in (*left, *right)) or (
        initial.state.kind == "ground"
    ) == (final.state.kind == "ground"):
        return None
    if family == "ion":
        return (
            "ion_induced_excitation"
            if initial.state.kind == "ground"
            else "ion_induced_deexcitation"
        )
    if family == "neutral" and final.state.kind == "ground":
        return "v_t_relaxation" if initial.state.manifold == "vibrational" else "quenching"
    return None


def _single_level_change(
    left: tuple[StateCandidate, StateCandidate], right: tuple[StateCandidate, StateCandidate]
) -> tuple[str, str] | None:
    paired = _unique_level_option(
        {
            tuple(sorted((initial.id, final.id) for initial, final in changes))
            for changes in _paired_level_changes(left, right)
        }
    )
    return paired[0] if len(paired) == 1 else None


def _heavy_level_participants(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> tuple[tuple[StateCandidate, StateCandidate], tuple[StateCandidate, StateCandidate]] | None:
    if (
        reaction.family not in {"neutral", "ion"}
        or reaction.process not in {"level_transfer", *_DIRECTIONAL_HEAVY_LEVELS}
        or reaction.third_body is not None
        or reaction.surface is not None
        or reaction.stabilization is not None
    ):
        return None
    left = binary_collision_partners(reaction.reactants)
    right = binary_collision_partners(reaction.products)
    if left is None or right is None or not all(key in states for key in (*left, *right)):
        return None
    return (states[left[0]], states[left[1]]), (states[right[0]], states[right[1]])


def heavy_level_correspondence(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> bool:
    """Match exact single-change endpoints even when a direction remains unresolved."""
    partners = _heavy_level_participants(reaction, states)
    return partners is not None and _single_level_change(*partners) is not None


def heavy_level_classification(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> str | None:
    """Return the proved subclass of a compatible ordinary binary declaration."""
    if (partners := _heavy_level_participants(reaction, states)) is None:
        return None
    classification = classify_heavy_level_pair(reaction.family, *partners)
    if classification is not None and reaction.process in reaction_scope_processes(
        "level_transfer", classification
    ):
        return classification
    return None


def _inferred_heavy_level_options(
    reaction: ReactionCandidate, p: _Participants
) -> set[tuple[tuple[str, str], ...]]:
    if reaction.process in _DIRECTIONAL_HEAVY_LEVELS:
        return {(pair,) for pair in _state_transfer_roles(reaction, p)}
    if reaction.process == "dissociation_with_level_transfer":
        return {
            ((collider.id, counterpart.id),)
            for _, _, collider, counterpart in _collision_fragment_matches(
                p, "level_transfer", None
            )
        }
    if reaction.process in {"ionization", "collision_ionization"}:
        return {
            () if collider.key == counterpart.key else ((collider.id, counterpart.id),)
            for _, _, collider, counterpart in _collision_ionization_matches(reaction, p)
        }
    if reaction.process == "level_transfer" and reaction.family in {"ion", "neutral"}:
        return {
            tuple(sorted((initial.id, final.id) for initial, final in changes))
            for changes in _heavy_level_matches(p)
        }
    return set()


def directional_level_orientation(reaction: ReactionCandidate) -> int | None:
    """Return the signed change required by the declared or established process."""
    if reaction.process == "penning_ionization":
        # The donor must release internal energy (IUPAC Gold Book 12520).
        return -1
    if reaction.family == "electron" and reaction.process in _DIRECTIONAL_ELECTRON_LEVELS:
        return _DIRECTIONAL_ELECTRON_LEVELS[reaction.process]
    level_process = reaction.transformation.get("process_classification", reaction.process)
    orientation = _DIRECTIONAL_HEAVY_LEVELS.get(level_process)
    return orientation[1] if orientation is not None else None


def directional_level_consistency(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    consistency: Assessment,
    transitions: tuple[tuple[str, str], ...],
    gap: ThermochemicalCalculation | None = None,
) -> Assessment:
    direction = directional_level_orientation(reaction)
    if consistency.verdict != VERDICT_PASS or direction is None:
        return consistency
    # IUPAC V06615 and Q05007 describe loss of excitation. The existing signed
    # state gap decides nominal direction independently of available collision energy.
    expected = "increase" if direction > 0 else "decrease"
    if gap is not None and gap.value is not None:
        supported = gap.value * direction > 0
        return replace(
            consistency,
            verdict=VERDICT_PASS if supported else VERDICT_FAIL,
            basis=(*consistency.basis, "calculation:level_gap_1_eV"),
            message=(
                f"equation pattern and nominal level gap ({gap.value:g} eV) support "
                f"the declared internal-energy {expected}. Physical occurrence is undetermined"
                if supported
                else f"nominal level gap ({gap.value:g} eV) contradicts the declared "
                f"internal-energy {expected}"
            ),
        )
    if len(transitions) == 1:
        initial, final = transitions[0]
        lower = states[initial if direction > 0 else final]
        if lower.state.kind == "ground":
            return consistency
    requirements = gap.requirements if gap is not None else ()
    if not requirements:
        requirement = (
            Requirement(
                "identity",
                reaction.id,
                "internal_level_correspondence",
                "identify the initial and final states of the same participant",
            )
            if len(transitions) != 1
            else Requirement(
                "source_information",
                reaction.id,
                "internal_level_gap",
                "provide the signed internal-energy gap between the represented levels",
            )
        )
        requirements = (requirement,)
    return replace(
        consistency,
        verdict=VERDICT_UNKNOWN,
        message=f"Equation pattern matches. The declared internal-energy {expected} is unresolved",
        requirements=requirements,
    )


def _role_verdict(matches: Iterator[bool | None]) -> bool | None:
    verdicts = set(matches)
    return True if True in verdicts else None if None in verdicts else False


def _inventory_transfers(
    p: _Participants, *, require_partition_change: bool = True
) -> Iterator[tuple[dict[str, int], int, bool | None]]:
    """Two conjugate inventory changes, without claiming a microscopic path."""
    if not _two_particle_products(p) or (require_partition_change and p.same_composition):
        return
    for donor, acceptor in (p.left, p.left[::-1]):
        for dproduct, aproduct in (p.right, p.right[::-1]):
            result = _group_transfer(donor, acceptor, dproduct, aproduct)
            if result is not None and result[2] is not False:
                yield result


def _two_particle_products(p: _Participants) -> bool:
    return p.collision and p.right_n == len(p.left) == len(p.right) == 2


def _group_transfer(
    donor: StateCandidate,
    acceptor: StateCandidate,
    donor_product: StateCandidate,
    acceptor_product: StateCandidate,
) -> tuple[dict[str, int], int, bool | None] | None:
    group = _positive_composition_difference(donor.composition, donor_product.composition)
    received = _positive_composition_difference(acceptor_product.composition, acceptor.composition)
    charge = donor.charge - donor_product.charge
    if group is None or received != group or acceptor_product.charge - acceptor.charge != charge:
        return None
    match = retained_nuclide_correspondence(
        (donor, donor_product, donor_product.composition),
        (acceptor, acceptor_product, acceptor.composition),
    )
    return group, charge, match


def _positive_composition_difference(
    whole: dict[str, int], part: dict[str, int]
) -> dict[str, int] | None:
    result = {element: whole.get(element, 0) - part.get(element, 0) for element in whole | part}
    return (
        {element: n for element, n in result.items() if n}
        if all(n >= 0 for n in result.values()) and any(result.values())
        else None
    )


def _collision_fragment_pattern(
    reaction: ReactionCandidate, p: _Participants, declared: dict | None = None
) -> bool | None:
    mode = _HEAVY_FRAGMENTS.get(reaction.process)
    if (
        mode is None
        or not p.integer_molecularity
        or reaction.family not in {"ion", "neutral"}
        or (mode in {"detachment", "charge_transfer"} and reaction.family != "ion")
        or p.left_n != 2
        or len(p.left) != 2
        or p.left_e != 0
    ):
        return False
    outgoing = 1 if mode == "detachment" else 0
    intact_detachment = reaction.process == "collisional_detachment"
    if p.right_e != outgoing or (p.right_n != 2 if intact_detachment else p.right_n < 3):
        return False
    if declared is not None:
        count = declared.get("outgoing_electrons", outgoing)
        if type(count) is not int or count != outgoing:
            return False
    graph = declared if declared is not None and declared.get("kind") == "graph_edit" else None
    matches = _collision_fragment_matches(p, mode, declared)
    if graph is None:
        return next(matches, None) is not None
    if mode not in {"holding", "level_transfer"}:
        return False
    # The collider's exit is validated by the role match. Only the declared
    # parent participates in this bond edit, so the collider needs no graph.
    replays = {
        validate_graph_transformation(
            (parent,),
            tuple(state for state, count in fragments for _ in range(count)),
            graph,
            process="dissociation",
        )
        for parent, fragments, _, _ in matches
    }
    return True if True in replays else (None if None in replays else False)


def _collision_fragment_matches(
    p: _Participants, mode: str, declared: dict | None
) -> Iterator[
    tuple[StateCandidate, tuple[tuple[StateCandidate, int], ...], StateCandidate, StateCandidate]
]:
    for parent, collider in (p.left, p.left[::-1]):
        for counterpart, _ in p.right_inventory:
            fragments = tuple(
                (state, count)
                for state, coefficient in p.right_inventory
                if (count := int(coefficient) - (state.id == counterpart.id))
            )
            if declared is not None and not _fragment_roles(
                declared, parent, collider, counterpart, fragments
            ):
                continue
            if _fragment_exit(fragments, parent, collider, counterpart, mode):
                yield parent, fragments, collider, counterpart


def _fragment_roles(
    declared: dict,
    parent: StateCandidate,
    collider: StateCandidate,
    counterpart: StateCandidate,
    fragments: tuple[tuple[StateCandidate, int], ...],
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
    fragments: tuple[tuple[StateCandidate, int], ...],
    parent: StateCandidate,
    collider: StateCandidate,
    counterpart: StateCandidate,
    mode: str,
) -> bool:
    same_collider = (
        _charge_change_target(collider, counterpart)
        if mode == "charge_transfer"
        else _same_nuclei(collider, counterpart)
    )
    if not same_collider:
        return False
    composition: dict[str, int] = {}
    for fragment, count in fragments:
        if fragment.phase != parent.phase:
            return False
        for element, n in fragment.composition.items():
            composition[element] = composition.get(element, 0) + n * count
    if composition != parent.composition:
        return False
    charge_change = sum(fragment.charge * count for fragment, count in fragments) - parent.charge
    if mode == "charge_transfer":
        return counterpart.charge != collider.charge and (
            charge_change == collider.charge - counterpart.charge
        )
    if mode == "level_transfer":
        return charge_change == 0 and _internal_state_change(collider, counterpart)
    if counterpart.key != collider.key:
        return False
    if mode == "detachment":
        single_fragment = len(fragments) == 1 and fragments[0][1] == 1
        return (
            parent.charge < 0
            and charge_change == 1
            and (not single_fragment or _charge_change_target(parent, fragments[0][0]))
        )
    return charge_change == 0


def _charge_change_target(initial: StateCandidate, final: StateCandidate) -> bool:
    """Test the formula pattern without assuming unknown isotope identity."""
    return charge_target_correspondence(initial, final) is not False


def _same_nuclei(
    left: StateCandidate, right: StateCandidate, *, allow_missing_structure: bool = False
) -> bool:
    return (
        left.composition == right.composition
        and left.phase == right.phase
        and (
            physical_state_key(left)[-1] == physical_state_key(right)[-1]
            or (allow_missing_structure and None in {left.structure, right.structure})
        )
    )


def _internal_state_change(
    initial: StateCandidate, final: StateCandidate, *, allow_missing_structure: bool = False
) -> bool:
    return (
        _same_nuclei(initial, final, allow_missing_structure=allow_missing_structure)
        and initial.charge == final.charge
        and initial.state != final.state
        and "composition" not in {initial.state.kind, final.state.kind}
        and not state_domains_overlap(initial, final)
    )


def _net_pattern(reaction: ReactionCandidate, p: _Participants) -> bool | None:
    process = reaction.process
    if process == "net_group_transfer":
        return _role_verdict(match for _, _, match in _inventory_transfers(p))
    if process == "net_group_exchange":
        return _exchange_pattern(p)
    if process == "net_association_loss":
        return p.collision and p.right_n == 2 and not p.same_composition
    if process == "net_association":
        return p.collision and p.right_n == 1
    if process == "level_transfer":
        return (
            p.left_e == p.right_e == 1
            and p.one_parent
            and p.right_n == len(p.right) == 1
            and _internal_state_change(p.left[0], p.right[0])
        )
    return None


def _match_transformation(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    participants: _Participants,
    declared: dict | None = None,
) -> tuple[bool | None, set[tuple[tuple[str, str], ...]]]:
    declared = reaction.transformation if declared is None else declared
    if not declared:
        return None, set()
    if declared.get("kind") == "alternatives":
        alternatives = declared.get("alternatives")
        if (
            not isinstance(alternatives, list)
            or not alternatives
            or any(not isinstance(item, dict) for item in alternatives)
        ):
            return False, set()
        answers = [
            _match_transformation(reaction, states, participants, item)
            for item in transformation_witnesses(declared)
        ]
        verdict = _role_verdict(verdict for verdict, _ in answers)
        return verdict, {option for _, options in answers for option in options}
    verdict = _declared_transform_pattern(reaction, states, participants, declared)
    kind = declared.get("kind")
    if verdict is True and kind == "collision_ionization":
        # A verified unchanged collider is also a role assignment. It competes
        # with any alternative that would attribute a level change to the collider.
        return verdict, {_declared_level_transitions(declared)}
    # A pending fragment graph replay leaves the already matched collider pair valid.
    collider_pair_verified = (
        verdict is None
        and kind == "graph_edit"
        and (reaction.process == "dissociation_with_level_transfer")
    )
    if (verdict is True or collider_pair_verified) and (
        pairs := _declared_level_transitions(declared)
    ):
        return verdict, {pairs}
    return verdict, set()


def _declared_transform_pattern(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    p: _Participants,
    declared: dict,
) -> bool | None:
    kind = declared.get("kind")
    if (
        (kind is not None and not isinstance(kind, str))
        or (reaction.process == "isotope_exchange" and kind != "graph_edit")
        or reaction.process not in _INVENTORY_MAP_PROCESSES.get(kind or "", (reaction.process,))
    ):
        return False
    if kind == "group_transfer":
        return _mapped_transfer(declared, reaction, states, p)
    if kind == "group_exchange":
        return _mapped_exchange(declared, p, states)
    if kind == "charge_transfer":
        return _mapped_charge_transfer(declared, reaction, states)
    if kind in {"collision_partition", "detachment"} or (
        kind == "graph_edit" and reaction.process in _HEAVY_FRAGMENTS
    ):
        return _collision_fragment_pattern(reaction, p, declared)
    if kind in {"collision_ionization", "penning"}:
        return reaction.process in {
            "collision_ionization",
            "ionization",
            "penning_ionization",
        } and _collision_ionization_pattern(reaction, p, declared)
    if kind in {"level_transition", "two_level_transition"}:
        return _mapped_level_pattern(declared, reaction, states, p)
    if kind == "graph_edit":
        # A graph edit only checks the cut. Electron partition rules check the charge class.
        process = (
            "dissociation"
            if reaction.family == "electron" and reaction.process == "ion_pair_formation"
            else reaction.process
        )
        return validate_graph_transformation(
            tuple(p.left), tuple(p.right), declared, process=process
        )
    if not _transformation_references(reaction, declared):
        return False
    return None


_INVENTORY_MAP_PROCESSES = {
    "charge_transfer": _CHARGE_TRANSFER_PROCESSES,
    "group_transfer": _GROUP_TRANSFER_PROCESSES,
    "group_exchange": {"net_group_exchange"},
}


def _transformation_references(reaction: ReactionCandidate, declared: dict) -> bool:
    roles = state_role_bindings(declared)
    for names, terms in (
        (INPUT_ROLES, reaction.reactants),
        (OUTPUT_ROLES, reaction.products),
    ):
        present = {term.species for term in terms}
        for name in names & roles.keys():
            references = roles[name]
            if references is None or any(item not in present for item in references):
                return False
    return True


def _mapped_charge_transfer(
    declared: dict, reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> bool | None:
    partners, products = declared.get("partners"), declared.get("partner_products")
    if (
        not isinstance(partners, list)
        or not isinstance(products, list)
        or len(partners) != 2
        or len(products) != 2
    ):
        return False
    if any(not isinstance(key, str) or key not in states for key in [*partners, *products]):
        return False
    if set(partners) != {term.species for term in reaction.reactants} or set(products) != {
        term.species for term in reaction.products
    }:
        return False
    a, b, ap, bp = [states[key] for key in [*partners, *products]]
    if ap.charge == a.charge or ap.charge - a.charge != b.charge - bp.charge:
        return False
    if ap.charge - a.charge != declared.get("charge_change"):
        return False
    matches = (charge_target_correspondence(a, ap), charge_target_correspondence(b, bp))
    return False if False in matches else None if None in matches else True


def _mapped_level_pattern(
    declared: dict,
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    p: _Participants,
) -> bool:
    if reaction.process not in {
        "level_transfer",
        "excitation",
        "deexcitation",
        *_DIRECTIONAL_HEAVY_LEVELS,
    }:
        return False
    pairs = _declared_level_transitions(declared)
    if not pairs or any(initial not in states or final not in states for initial, final in pairs):
        return False
    if reaction.process in _DIRECTIONAL_HEAVY_LEVELS and (
        len(pairs) != 1 or pairs[0] not in _state_transfer_roles(reaction, p)
    ):
        return False
    left, right = zip(*pairs, strict=True)
    collider = declared.get("collider")
    if collider is not None:
        if not isinstance(collider, str) or len(pairs) != 1:
            return False
        left, right = (*left, collider), (*right, collider)
    return (
        p.left_n == len(left)
        and p.right_n == len(right)
        and sorted(left) == sorted(state.id for state in p.left)
        and sorted(right) == sorted(state.id for state in p.right)
        and all(_internal_state_change(states[initial], states[final]) for initial, final in pairs)
    )


def _declared_level_transitions(declared: dict) -> tuple[tuple[str, str], ...]:
    kind = declared.get("kind")
    if not isinstance(kind, str):
        return ()
    roles = state_role_bindings(declared)
    if kind == "two_level_transition":
        initial, final = roles.get("initial"), roles.get("final")
        if initial is not None and final is not None and len(initial) == len(final) == 2:
            return tuple(sorted(zip(initial, final, strict=True)))
        return ()
    keys = {
        "level_transition": ("initial", "final"),
        "collision_partition": ("collider", "collider_product"),
        "graph_edit": ("collider", "collider_product"),
        "collision_ionization": ("collider", "collider_product"),
        "penning": ("donor", "donor_product"),
    }.get(kind)
    if keys is None:
        return ()
    initial, final = (roles.get(key) for key in keys)
    if initial is not None and final is not None and len(initial) == len(final) == 1:
        return () if initial == final else ((initial[0], final[0]),)
    return ()


def _matched_level_transitions(
    reaction: ReactionCandidate,
    participants: _Participants,
    pattern: bool | None,
    options: set[tuple[tuple[str, str], ...]],
) -> tuple[tuple[str, str], ...]:
    """Reuse verified mappings, or infer an unambiguous pair from the equation."""
    if reaction.process not in {
        "level_transfer",
        "excitation",
        "deexcitation",
        "dissociation_with_level_transfer",
        "ionization",
        "collision_ionization",
        *_DIRECTIONAL_HEAVY_LEVELS,
    }:
        return ()
    if options:
        return _unique_level_option(options)
    if pattern is not True:
        return ()
    if reaction.family == "electron" and reaction.process in {
        "level_transfer",
        "excitation",
        "deexcitation",
    }:
        return ((participants.left[0].id, participants.right[0].id),)
    return _unique_level_option(_inferred_heavy_level_options(reaction, participants))


def _mapped_transfer(
    declared: dict,
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    p: _Participants,
) -> bool | None:
    if not _two_particle_products(p) or p.same_composition:
        return False
    keys = ("donor", "acceptor", "donor_product", "acceptor_product")
    if any(not isinstance(declared.get(key), str) or declared[key] not in states for key in keys):
        return False
    donor, acceptor, dproduct, aproduct = [states[declared[key]] for key in keys]
    if sorted((donor.id, acceptor.id)) != sorted(state.id for state in p.left) or sorted(
        (dproduct.id, aproduct.id)
    ) != sorted(state.id for state in p.right):
        return False
    group = declared.get("group")
    charge = declared.get("group_charge")
    if not _valid_group(group) or type(charge) is not int:
        return False
    if reaction.process == "ligand_transfer" and charge != 0:
        return False
    result = _group_transfer(donor, acceptor, dproduct, aproduct)
    return result[2] if result is not None and result[:2] == (group, charge) else False


def _mapped_exchange(
    declared: dict, p: _Participants, states: Mapping[str, StateCandidate]
) -> bool | None:
    partners, groups = declared.get("partners"), declared.get("groups")
    if (
        not isinstance(partners, list)
        or len(partners) != 2
        or not isinstance(groups, list)
        or len(groups) != 2
    ):
        return False
    if any(not _valid_group(group) for group in groups) or any(
        not isinstance(key, str) or key not in states for key in partners
    ):
        return False
    if sorted(partners) != sorted(state.id for state in p.left):
        return False
    products = declared.get("partner_products")
    if "partner_products" in declared and (
        not isinstance(products, list)
        or any(not isinstance(key, str) for key in products)
        or sorted(products) != sorted(state.id for state in p.right)
        or len(products) != 2
    ):
        return False
    left, right = (states[key] for key in partners)
    exits = (states[products[0]], states[products[1]]) if products is not None else None
    return _exchange_pattern(p, (left, right), (groups[0], groups[1]), exits)


def _exchange_pattern(
    p: _Participants,
    partners: tuple[StateCandidate, StateCandidate] | None = None,
    groups: tuple[dict[str, int], dict[str, int]] | None = None,
    partner_products: tuple[StateCandidate, StateCandidate] | None = None,
) -> bool | None:
    """Check two retained elemental cores and two nonempty exchanged groups."""
    if not _two_particle_products(p) or p.same_composition:
        return False
    left, right = partners or (p.left[0], p.left[1])
    matches = []
    exits = (partner_products,) if partner_products is not None else (p.right, p.right[::-1])
    for left_product, right_product in exits:
        if (left.charge, right.charge) != (left_product.charge, right_product.charge):
            continue
        exchanged = groups or _inferred_exchange_groups(left, right, left_product, right_product)
        if exchanged is None:
            continue
        outgoing, incoming = exchanged
        left_core = _positive_composition_difference(left.composition, outgoing)
        right_core = _positive_composition_difference(right.composition, incoming)
        if (
            left_core
            and right_core
            and merge(left_core, incoming) == left_product.composition
            and merge(right_core, outgoing) == right_product.composition
        ):
            match = retained_nuclide_correspondence(
                (left, left_product, left_core), (right, right_product, right_core)
            )
            # An unmapped equation gives only one minimal elemental witness.
            # Other overlapping groups could move a label instead of retaining it.
            matches.append(None if match is False and groups is None else match)
    return _role_verdict(iter(matches))


def _inferred_exchange_groups(
    left: StateCandidate,
    right: StateCandidate,
    left_product: StateCandidate,
    right_product: StateCandidate,
) -> tuple[dict[str, int], dict[str, int]] | None:
    outgoing = dict(Counter(left.composition) - Counter(left_product.composition))
    incoming = dict(Counter(right.composition) - Counter(right_product.composition))
    if outgoing and incoming:
        return outgoing, incoming
    # An atom of the same element may appear in both groups and cancel in the
    # net changes. Both particles must still retain a nonempty inventory.
    left_core = subtract(left.composition, outgoing)
    right_core = subtract(right.composition, incoming)
    shared = left_core.keys() & right_core.keys()
    if not shared or min(sum(left_core.values()), sum(right_core.values())) < 2:
        return None
    common = {min(shared): 1}
    return merge(outgoing, common), merge(incoming, common)


def _valid_group(group: object) -> bool:
    return (
        isinstance(group, dict)
        and bool(group)
        and all(isinstance(key, str) and type(n) is int and n > 0 for key, n in group.items())
    )


def _match_penning(
    reaction: ReactionCandidate,
    participants: _Participants,
    declared: bool | None,
    level_options: set[tuple[tuple[str, str], ...]],
) -> ProcessMatch:
    roles = tuple(_collision_ionization_matches(reaction, participants))
    if not roles:
        return ProcessMatch(False)
    if reaction.third_body is not None:
        return ProcessMatch(None, _unique_level_option(level_options))
    if not level_options:
        pairs = {(donor.id, final.id): (donor, final) for _, _, donor, final in roles}
        if len(pairs) == 1:
            ((ids, (donor, final)),) = pairs.items()
            # The formula hypothesis can allow missing structure. The gap needs the same species.
            if _same_nuclei(donor, final):
                level_options = {(ids,)}
    if reaction.transformation and declared is not True:
        return ProcessMatch(True, _unique_level_option(level_options))
    matched_roles = set()
    for target, ion, donor, final in roles:
        if reaction.transformation and ((donor.id, final.id),) not in level_options:
            continue
        matched_roles.add(CollisionRoles(target.id, ion.id, donor.id, final.id))
    return ProcessMatch(
        True,
        _unique_level_option(level_options),
        tuple(sorted(matched_roles)),
    )


def _unique_level_option(
    options: set[tuple[tuple[str, str], ...]],
) -> tuple[tuple[str, str], ...]:
    return next(iter(options)) if len(options) == 1 else ()
