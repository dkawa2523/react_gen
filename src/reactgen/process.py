"""Match a represented event to its declared process and retain usable participant roles."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass, replace

from reactgen.balance import Balance, conservation, retained_nuclide_correspondence
from reactgen.chemistry import (
    electron_partition_process,
    merge,
    parse_equation,
    parse_state_id,
    single_charge_partition,
    subtract,
)
from reactgen.fragmentation import (
    HEAVY_FRAGMENT_MODES as _HEAVY_FRAGMENTS,
)
from reactgen.fragmentation import (
    canonical_fragment_reaction,
    collision_fragment_matches,
    collision_fragment_pattern,
)
from reactgen.model import (
    ELECTRON,
    Assessment,
    EquationKey,
    QuantityCalculation,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    binary_collision_partners,
    canonical_family,
    canonical_process,
    event_description_processes,
    has_negative_electron_count,
    internal_transition_axis,
    reaction_id,
    reaction_scope_processes,
    validate_stoichiometric_terms,
)
from reactgen.structure import (
    abstraction_transfer_roles,
    charge_target_correspondence,
    resonant_charge_correspondence,
    same_fully_assigned_level,
    validate_graph_transformation,
)
from reactgen.structure import (
    internal_state_change as _internal_state_change,
)
from reactgen.structure import (
    same_nuclei as _same_nuclei,
)
from reactgen.transformations import (
    INPUT_ROLES,
    OUTPUT_ROLES,
    combine_transformations,
    state_role_bindings,
    transformation_witnesses,
)

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict, not a credential
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"
VERDICT_NA = "not_applicable"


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
    if process in {"v_t_relaxation", "r_t_relaxation"}:
        message = "the initial/final quantum assignments do not establish a pure relaxation axis"
        requirement = Requirement(
            "external_models",
            reaction.id,
            "relaxation_axis_correspondence",
            "resolve both endpoint quantum assignments; combined-axis or parity-only changes "
            "require their own internal-transfer model",
        )
    elif reaction.third_body is None and process in _LOCAL_GRAPH_PRODUCTS:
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
    left_n: float
    right_n: float
    left_e: float
    right_e: float
    same_composition: bool
    same_species: bool
    integer_molecularity: bool
    right_inventory: tuple[tuple[StateCandidate, float], ...]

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
        sum(term.n for term in reaction.reactants if term.species != ELECTRON),
        sum(term.n for term in reaction.products if term.species != ELECTRON),
        sum(term.n for term in reaction.reactants if term.species == ELECTRON),
        sum(term.n for term in reaction.products if term.species == ELECTRON),
        bags[0] == bags[1],
        reactants == products,
        all(float(term.n).is_integer() for term in (*reaction.reactants, *reaction.products)),
        tuple((states[name], count) for name, count in products if name != ELECTRON),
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
    # Verdicts follow transformation_witnesses order, from the original match;
    # consumers must not replay native graphs just to filter role alternatives.
    transformation_patterns: tuple[bool | None, ...] = ()


def internal_state_preserving_pairs(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    match: ProcessMatch,
) -> tuple[tuple[str, str], ...]:
    """Project internal holding premises of an already matched event model.

    A repeated pair represents repeated participant occurrences. Only pairs
    common to every applicable retained role assignment are returned. Equal species in
    an equation, or an unassigned microscopic change inside a term/group,
    do not establish internal preservation. An unresolved graph replay does
    not discard an independently matched spectator role. This projection
    neither replays graph identity nor establishes a new process match. The
    existing binary holding models do not cover an additional third body.
    """
    if match.pattern is False or reaction.third_body is not None:
        return ()
    participants = _participants(reaction, states)
    if reaction.process == "elastic":
        return (
            tuple(sorted((state.id, state.id) for state in participants.left))
            if match.pattern is True
            else ()
        )
    if match.collision_roles:
        options = (
            tuple(
                (initial, final)
                for initial, final in (
                    (roles.target, roles.product),
                    (roles.partner, roles.partner_product),
                )
                if states[initial].key == states[final].key
            )
            for roles in match.collision_roles
        )
    else:
        declarations = (
            transformation_witnesses(reaction.transformation)
            if reaction.transformation
            else (None,)
        )
        if len(declarations) != len(match.transformation_patterns):
            return ()
        options = (
            pairs
            for declared, pattern in zip(declarations, match.transformation_patterns, strict=True)
            if pattern is not False
            for pairs in _internal_holding_options(
                reaction, states, participants, declared, pattern
            )
        )
    common = None
    for pairs in options:
        counts = Counter(pairs)
        common = counts if common is None else common & counts
    return tuple(sorted(common.elements())) if common is not None else ()


def _internal_holding_options(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    participants: _Participants,
    declared: dict | None,
    declared_pattern: bool | None,
) -> Iterator[tuple[tuple[str, str], ...]]:
    mode = _HEAVY_FRAGMENTS.get(reaction.process)
    roles: Iterator[tuple[StateCandidate, object, StateCandidate, StateCandidate]]
    if mode in {"holding", "detachment"}:
        roles = collision_fragment_matches(reaction, states, declared)
    elif (
        reaction.process in {"ionization", "collision_ionization"}
        and declared is not None
        and declared.get("kind") in {"collision_ionization", "collision_partition"}
    ):
        # Ionization can also change the collider's internal state. Its
        # explicit unchanged-collider assignment is required here.
        roles = (
            _collision_ionization_matches(reaction, participants, declared)
            if declared.get("kind") == "collision_ionization"
            else collision_fragment_matches(reaction, states, declared)
        )
    elif declared is not None and declared.get("kind") == "level_transition":
        collider = declared.get("collider")
        if collider is not None and declared_pattern is True:
            yield ((collider, collider),)
        else:
            yield ()
        return
    else:
        yield ()
        return
    # False declarations have already been excluded using the original
    # process proof. A still-possible role without a holding proof must remain
    # an empty set, just like a matched internally changing spectator.
    found = False
    for _, _, collider, counterpart in roles:
        found = True
        yield ((collider.id, counterpart.id),) if collider.key == counterpart.key else ()
    if not found:
        yield ()


def reaction_declaration_matches(
    declaration: dict[str, str | None],
    target: ReactionCandidate,
    *,
    comparison: Callable[[EquationKey], EquationKey] | None = None,
) -> bool:
    """Compare explicit target assertions; never interpret a source's free-text declaration.

    Missing fields make no assertion. An enclosing channel supplies the context,
    while every explicitly stated equation, process or physical condition must agree.
    This only identifies the quantity's target; it does not approve the reaction.
    """
    if "reaction_id" in declaration and declaration["reaction_id"] != reaction_id(target.key):
        return False
    if written := declaration.get("reaction"):
        parsed = parse_equation(written)
        if parsed is None:
            return False
        parsed_equation = parsed[0]
        equation = (parsed_equation[0], target.surface, parsed_equation[2], parsed_equation[3])
        if equation != target.equation_key and (
            comparison is None or comparison(equation) != comparison(target.equation_key)
        ):
            return False
    if (family := declaration.get("family")) and canonical_family(family) != target.family:
        return False
    if not _declaration_process_matches(declaration, target):
        return False
    if "stabilization" in declaration:
        stabilization = declaration["stabilization"]
        stabilization = stabilization or (
            "unspecified" if target.process in {"attachment", "recombination"} else None
        )
        if stabilization != target.stabilization:
            return False
    return all(
        name not in declaration or declaration[name] == getattr(target, name)
        for name in ("third_body", "surface")
    )


def _declaration_process_matches(
    declaration: dict[str, str | None], target: ReactionCandidate
) -> bool:
    if not (process := declaration.get("type")):
        return True
    declared_process = canonical_process(process)
    if declared_process == target.process:
        return True
    states = {
        term.species: state
        for term in (*target.reactants, *target.products)
        if (state := parse_state_id(term.species)) is not None
    }
    declared = canonical_event_reaction(replace(target, process=declared_process), states)
    return declared.process == target.process


def canonical_event_reaction(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> ReactionCandidate:
    """Canonicalize only classifications proved to describe the same event.

    The state/role proof precedes classification and ID construction. Unknown
    directions or incompatible role maps are retained, rather than merged by
    a vocabulary alias. The original source declaration belongs to its record.
    """
    if any(term.species not in states for term in (*reaction.reactants, *reaction.products)):
        return reaction
    reaction = canonical_fragment_reaction(reaction, states)
    if reaction.family in {"ion", "neutral"} and heavy_level_correspondence(reaction, states):
        claim, _ = _event_equation_assessment(reaction, states)
        classification = heavy_level_classification(reaction, states)
        if claim.verdict == VERDICT_PASS and classification is not None:
            return replace(
                reaction,
                process=classification,
                transformation=reaction.transformation | {"process_classification": classification},
            )
    if reaction.family != "neutral" or reaction.process not in {
        "net_group_transfer",
        "radical_abstraction",
    }:
        return reaction
    if not (roles := _proved_abstraction(reaction, states)):
        return reaction
    return replace(
        reaction,
        process="radical_abstraction",
        transformation=combine_transformations(
            (
                reaction.transformation,
                *(
                    {"kind": "group_transfer", "resolution": "graph_projection", **role}
                    for role in roles
                ),
            )
        ),
    )


def _proved_abstraction(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> tuple[dict, ...]:
    participants = tuple(states[term.species] for term in (*reaction.reactants, *reaction.products))
    if any(
        not state.structure
        or state.identity_scope != "state"
        or state.state.scope not in {"level", "term"}
        for state in participants
    ):
        return ()
    declarations = tuple(
        item for item in transformation_witnesses(reaction.transformation) if _h_witness_claim(item)
    )
    roles = []
    for declared in declarations:
        if declared.get("kind") != "graph_edit":
            continue
        mapped = replace(reaction, process="radical_abstraction", transformation=declared)
        claim, _ = _event_equation_assessment(mapped, states)
        if claim.verdict != VERDICT_PASS:
            return ()
        if (role := abstraction_transfer_roles(declared)) is None or not _h_role_assertions_match(
            declared, (role,)
        ):
            return ()
        roles.append(role)
    if not roles:
        return ()
    for declared in declarations:
        if declared.get("kind") == "graph_edit":
            continue
        if (
            declared.get("kind") != "group_transfer"
            or not _retained_h_roles(declared, reaction, states)
            or declared.get("unresolved_nuclides")
            or not any(
                all(declared.get(name) == value for name, value in role.items()) for role in roles
            )
        ):
            return ()
    return tuple(roles)


def _event_equation_assessment(
    reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> tuple[Assessment, ProcessMatch]:
    # Producer and record projections canonicalize before assigning the final
    # ID; unresolved role requirements must still refer to a nonempty target.
    target = reaction if reaction.id else replace(reaction, id=reaction_id(reaction.key))
    return equation_assessment(target, states, checked_balance(target, states))


def retained_event_equivalence(
    original: ReactionCandidate,
    retained: ReactionCandidate,
    states: Mapping[str, StateCandidate],
) -> bool:
    """Check a saved H-transfer binding without rediscovering native graph identity.

    The caller must first require the saved conservation and event-consistency
    passes. This checks their retained role projection and graph declaration;
    it neither replays SMILES nor supplies a new scientific proof on cold read.
    A group-inventory witness alone cannot establish an abstraction alias.
    """
    if (
        original.process != "net_group_transfer"
        or retained.process != "radical_abstraction"
        or original.family != retained.family
        or retained.family != "neutral"
        or original.equation_key != retained.equation_key
        or original.stabilization != retained.stabilization
        or any(term.species not in states for term in (*retained.reactants, *retained.products))
    ):
        return False
    declarations = tuple(
        item for item in transformation_witnesses(retained.transformation) if _h_witness_claim(item)
    )
    graphs = [item for item in declarations if item.get("kind") == "graph_edit"]
    projections = [
        item
        for item in declarations
        if item.get("kind") == "group_transfer" and item.get("resolution") == "graph_projection"
    ]
    if (
        not graphs
        or not projections
        or not all(_retained_h_graph(item, retained) for item in graphs)
    ):
        return False
    if not all(_retained_h_roles(item, retained, states) for item in projections) or not all(
        _h_role_assertions_match(item, tuple(projections)) for item in graphs
    ):
        return False
    if not _original_h_witnesses_retained(original, declarations, states):
        return False
    names = ("donor", "acceptor", "donor_product", "acceptor_product", "group", "group_charge")
    return all(
        item.get("kind") == "graph_edit"
        or (
            item.get("kind") == "group_transfer"
            and not item.get("unresolved_nuclides")
            and any(all(item.get(name) == role.get(name) for name in names) for role in projections)
        )
        for item in declarations
    )


def _original_h_witnesses_retained(
    original: ReactionCandidate,
    retained: tuple[dict, ...],
    states: Mapping[str, StateCandidate],
) -> bool:
    """Compare scientific assertions, not incidental source annotations."""
    candidates = [_h_witness_claim(item) for item in retained]
    for declared in transformation_witnesses(original.transformation):
        claim = _h_witness_claim(declared)
        if not claim:
            continue
        if declared.get("kind") == "group_transfer":
            valid = _retained_h_roles(declared, original, states)
        elif declared.get("kind") == "graph_edit":
            valid = _retained_h_graph(declared, original) and _h_role_assertions_match(
                declared, tuple(item for item in retained if item.get("kind") == "group_transfer")
            )
        else:
            return False
        if not valid or not any(
            all(candidate.get(name) == value for name, value in claim.items())
            for candidate in candidates
        ):
            return False
    return True


def _h_role_assertions_match(declared: dict, roles: tuple[dict, ...]) -> bool:
    """A graph map cannot silently overrule its own declared inventory roles."""
    names = INPUT_ROLES | OUTPUT_ROLES | {"group", "group_charge"}
    assertions = {name: declared[name] for name in names if name in declared}
    if (
        ("group" in assertions and not _valid_group(assertions["group"]))
        or ("group_charge" in assertions and type(assertions["group_charge"]) is not int)
        or declared.get("unresolved_nuclides")
    ):
        return False
    return any(all(role.get(name) == value for name, value in assertions.items()) for role in roles)


def _h_witness_claim(declared: dict) -> dict:
    """Physical H-transfer fields used by this model; retain notes elsewhere."""
    names = (
        INPUT_ROLES
        | OUTPUT_ROLES
        | {
            "kind",
            "group",
            "group_charge",
            "reactants",
            "charge_change",
            "outgoing_electrons",
            "unresolved_nuclides",
            "edits",
            "reactant_graphs",
            "products",
        }
    )
    claim = {name: declared[name] for name in names if name in declared}
    if declared.get("kind") == "graph_edit":
        edits = declared.get("edits")
        claim["edits"] = (
            tuple(
                (
                    item.get("action"),
                    tuple(item["atoms"])
                    if isinstance(item.get("atoms"), list)
                    else item.get("atoms"),
                )
                for item in edits
                if isinstance(item, dict)
            )
            if isinstance(edits, list)
            else edits
        )
        for field in ("reactant_graphs", "products"):
            entries = declared.get(field)
            claim[field] = (
                sorted(
                    (item.get("state"), item.get("mapped_smiles"))
                    for item in entries
                    if isinstance(item, dict)
                )
                if isinstance(entries, list)
                and all(
                    isinstance(item, dict)
                    and isinstance(item.get("state"), str)
                    and isinstance(item.get("mapped_smiles"), str)
                    for item in entries
                )
                else entries
            )
    return claim


def _retained_h_graph(declared: dict, reaction: ReactionCandidate) -> bool:
    edits = declared.get("edits")
    if not isinstance(edits, list) or len(edits) != 1 or not isinstance(edits[0], dict):
        return False
    atoms = edits[0].get("atoms")
    if (
        edits[0].get("action") != "hydrogen_transfer"
        or not isinstance(atoms, list)
        or len(atoms) != 3
        or any(type(atom) is not int or atom < 1 for atom in atoms)
        or len(set(atoms)) != 3
    ):
        return False
    for field, terms in (("reactant_graphs", reaction.reactants), ("products", reaction.products)):
        entries = declared.get(field)
        if (
            not isinstance(entries, list)
            or len(entries) != 2
            or any(
                not isinstance(item, dict)
                or not isinstance(item.get("state"), str)
                or not isinstance(item.get("mapped_smiles"), str)
                or not item["mapped_smiles"]
                for item in entries
            )
            or sorted(item["state"] for item in entries) != sorted(term.species for term in terms)
        ):
            return False
    return True


def _retained_h_roles(
    declared: dict, reaction: ReactionCandidate, states: Mapping[str, StateCandidate]
) -> bool:
    names = ("donor", "acceptor", "donor_product", "acceptor_product")
    if (
        not _valid_group(declared.get("group"))
        or declared.get("group") != {"H": 1}
        or type(declared.get("group_charge")) is not int
        or declared.get("group_charge") != 0
        or any(not isinstance(declared.get(name), str) for name in names)
        or any(declared[name] not in states for name in names)
        or any(term.n != 1 for term in (*reaction.reactants, *reaction.products))
    ):
        return False
    donor, acceptor, donor_product, acceptor_product = (states[declared[name]] for name in names)
    if (
        any(
            not state.structure
            or state.identity_scope != "state"
            or state.state.scope not in {"level", "term"}
            or state.phase != "gas"
            for state in (donor, acceptor, donor_product, acceptor_product)
        )
        or donor.id == acceptor.id
        or donor_product.id == acceptor_product.id
        or sorted((donor.id, acceptor.id)) != sorted(term.species for term in reaction.reactants)
        or sorted((donor_product.id, acceptor_product.id))
        != sorted(term.species for term in reaction.products)
    ):
        return False
    return (
        donor.composition == merge(donor_product.composition, {"H": 1})
        and acceptor_product.composition == merge(acceptor.composition, {"H": 1})
        and donor.charge == donor_product.charge
        and acceptor.charge == acceptor_product.charge
        and donor.phase == donor_product.phase
        and acceptor.phase == acceptor_product.phase
    )


def unresolved_event_groups(reactions: Iterable[ReactionCandidate]) -> list[dict]:
    """Describe remaining nonexclusive event descriptions, without choosing one.

    Generation has already coalesced proved equivalent role maps. A remaining
    same-entrance/exit description group is not a partition into independent
    sampling events. Feasibility remains each reaction's separate judgment;
    excluding or explicitly choosing one member removes double representation.
    """
    grouped: dict[tuple, list[ReactionCandidate]] = {}
    for reaction in reactions:
        descriptions = event_description_processes(reaction.process)
        if len(descriptions) == 1:
            continue
        key = reaction.family, reaction.equation_key, reaction.stabilization, descriptions
        grouped.setdefault(key, []).append(reaction)
    output = []
    for members in grouped.values():
        if len({reaction.process for reaction in members}) < 2:
            continue
        output.append(
            {
                "reaction_ids": sorted(reaction.id for reaction in members),
                "process_descriptions": sorted({reaction.process for reaction in members}),
                "reason": "event_role_equivalence_unresolved",
                "next_action": (
                    "Select one event representation, or supply participant-role or mechanism "
                    "evidence establishing equivalent or exclusive events before numerical use."
                ),
            }
        )
    return sorted(output, key=lambda row: row["reaction_ids"])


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
    declared, level_options, transformation_patterns = _match_transformation(
        reaction, states, participants
    )
    if declared is False:
        return ProcessMatch(False)
    if reaction.process == "penning_ionization":
        match = _match_penning(reaction, participants, declared, level_options)
    else:
        match = _finish_process_match(reaction, participants, declared, level_options)
    return replace(match, transformation_patterns=transformation_patterns)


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
        and reaction.family != "electron"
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
    independent = reaction.family == "electron" or reaction.process in {
        "excitation",
        "deexcitation",
        "resonant_charge_exchange",
    }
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
        return (
            None
            if reaction.family == "surface"
            else _role_verdict(match for _, match in _state_transfer_options(reaction, p))
        )
    if reaction.process == "level_transfer" and reaction.family != "electron":
        return _heavy_level_pattern(p)
    return _participant_pattern(reaction, p)


def _heavy_level_pattern(p: _Participants) -> bool | None:
    matches = tuple(_heavy_level_matches(p))
    if not matches:
        return False
    if not any(matches):
        # Every allowed nuclear assignment is unchanged. Only complete state
        # points exclude an internal transition hidden within a coarse domain.
        return False if all(fixed_internal_point(state) for state in (*p.left, *p.right)) else None
    # Distinct states of identical particles can swap while the species
    # inventory stays the same; a role witness must distinguish that event.
    return None if p.same_species else True


def fixed_internal_point(state: StateCandidate) -> bool:
    return (
        state.phase == "gas"
        and state.identity_scope == "state"
        and state.state.scope == "level"
        and (
            (
                sum(state.composition.values()) == 1
                and (
                    state.state.kind == "ground"
                    or (state.state.kind == "electronic" and bool(state.state.label))
                )
            )
            or same_fully_assigned_level(state, state)
        )
    )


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
        if process in {
            *_ELECTRON_CHARGE_CHANGES,
            *_ELECTRON_FRAGMENT_PROCESSES,
            *_DIRECTIONAL_ELECTRON_LEVELS,
        }:
            return _electron_pattern(process, participants) if reaction.surface is None else False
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

_ELECTRON_FRAGMENT_PROCESSES = frozenset(
    {
        "dissociation",
        "dissociative_ionization",
        "dissociative_attachment",
        "dissociative_recombination",
        "dissociative_detachment",
        "ion_pair_formation",
    }
)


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
    if process in _ELECTRON_FRAGMENT_PROCESSES:
        charges = tuple(state.charge for state, _ in p.right_inventory)
        valid = (
            p.integer_molecularity
            and p.left_e == 1
            and p.one_parent
            and p.right_n >= 2
            and p.right_e in {0, 1, 2}
            and electron_partition_process(p.left[0].charge, p.right_e, charges) == process
        )
        if not valid:
            return False
        return (
            True
            if single_charge_partition(
                p.left[0].charge, ((state.charge, count) for state, count in p.right_inventory)
            )
            else None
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


_DIRECTIONAL_HEAVY_LEVELS = {
    "ion_induced_excitation": ("ion", 1),
    "ion_induced_deexcitation": ("ion", -1),
    "quenching": ("neutral", -1),
    "v_t_relaxation": ("neutral", -1),
    "r_t_relaxation": ("neutral", -1),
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
    if process == "collision_ionization":
        return _collision_ionization_pattern(reaction, p)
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
) -> bool | None:
    if next(_collision_ionization_matches(reaction, p, declared), None) is not None:
        return True
    return collision_fragment_pattern(
        reaction, {state.id: state for state in (*p.left, *p.right)}, declared
    )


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
        if abs(a.charge - left.charge) == 1 and b.charge - right.charge == left.charge - a.charge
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


def _state_transfer_options(
    reaction: ReactionCandidate, p: _Participants
) -> Iterator[tuple[tuple[str, str], bool | None]]:
    process = reaction.process
    family, direction = _DIRECTIONAL_HEAVY_LEVELS[process]
    if reaction.family != family:
        return
    for changes in _heavy_level_matches(p):
        if len(changes) != 1:
            continue
        ((initial, final),) = changes
        upper = initial if direction < 0 else final
        if upper.state.kind == "ground":
            continue
        manifold = {"v_t_relaxation": "vibrational", "r_t_relaxation": "rotational"}.get(process)
        axis = internal_transition_axis(initial.state, final.state)
        matches = None if axis is None or axis == "rovibronic" else axis == manifold
        yield (initial.id, final.id), True if manifold is None else matches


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
    if any(
        state.identity_scope != "state" or state.state.scope not in {"level", "term"}
        for state in (*left, *right)
    ) or (initial.state.kind == "ground") == (final.state.kind == "ground"):
        return None
    if family == "ion":
        return (
            "ion_induced_excitation"
            if initial.state.kind == "ground"
            else "ion_induced_deexcitation"
        )
    if family == "neutral" and final.state.kind == "ground":
        axis = internal_transition_axis(initial.state, final.state)
        if axis is None:
            return None
        return {
            "vibrational": "v_t_relaxation",
            "rotational": "r_t_relaxation",
            "electronic": "quenching",
        }.get(axis)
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
        "level_transfer", classification, family=reaction.family
    ):
        return classification
    return None


def _inferred_heavy_level_options(
    reaction: ReactionCandidate, p: _Participants
) -> set[tuple[tuple[str, str], ...]]:
    if reaction.process in _DIRECTIONAL_HEAVY_LEVELS:
        return {
            (pair,) for pair, match in _state_transfer_options(reaction, p) if match is not False
        }
    if reaction.process == "dissociation_with_level_transfer":
        return {
            ((collider.id, counterpart.id),)
            for _, _, collider, counterpart in collision_fragment_matches(
                reaction, {state.id: state for state in (*p.left, *p.right)}
            )
        }
    if reaction.process in {"ionization", "collision_ionization"}:
        options: set[tuple[tuple[str, str], ...]] = {
            () if collider.key == counterpart.key else ((collider.id, counterpart.id),)
            for _, _, collider, counterpart in _collision_ionization_matches(reaction, p)
        }
        options.update(
            () if collider.key == counterpart.key else ((collider.id, counterpart.id),)
            for _, _, collider, counterpart in collision_fragment_matches(
                reaction, {state.id: state for state in (*p.left, *p.right)}
            )
        )
        return options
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
    gap: QuantityCalculation | None = None,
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
            basis=(*consistency.basis, "signed internal-energy gap"),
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
    states = {state.id: state for state in (*p.left, *p.right)}
    return collision_fragment_pattern(reaction, states, declared)


def _charge_change_target(initial: StateCandidate, final: StateCandidate) -> bool:
    """Test the formula pattern without assuming unknown isotope identity."""
    return charge_target_correspondence(initial, final) is not False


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
        if not (p.left_e == p.right_e == 1 and p.one_parent and p.right_n == len(p.right) == 1):
            return False
        initial, final = p.left[0], p.right[0]
        if initial.key == final.key:
            return False if fixed_internal_point(initial) else None
        return _internal_state_change(initial, final)
    return None


def _match_transformation(
    reaction: ReactionCandidate,
    states: Mapping[str, StateCandidate],
    participants: _Participants,
    declared: dict | None = None,
) -> tuple[bool | None, set[tuple[tuple[str, str], ...]], tuple[bool | None, ...]]:
    declared = reaction.transformation if declared is None else declared
    if not declared:
        return None, set(), (None,)
    if declared.get("kind") == "alternatives":
        alternatives = declared.get("alternatives")
        if (
            not isinstance(alternatives, list)
            or not alternatives
            or any(not isinstance(item, dict) for item in alternatives)
        ):
            return False, set(), (False,)
        answers = [
            _match_transformation(reaction, states, participants, item)
            for item in transformation_witnesses(declared)
        ]
        verdict = _role_verdict(verdict for verdict, _, _ in answers)
        return (
            verdict,
            {option for _, options, _ in answers for option in options},
            tuple(pattern for _, _, patterns in answers for pattern in patterns),
        )
    verdict = _declared_transform_pattern(reaction, states, participants, declared)
    kind = declared.get("kind")
    if verdict is True and kind == "collision_ionization":
        # A verified unchanged collider is also a role assignment. It competes
        # with any alternative that would attribute a level change to the collider.
        return verdict, {_declared_level_transitions(declared)}, (verdict,)
    # A pending fragment graph replay leaves the already matched collider pair valid.
    collider_pair_verified = (
        verdict is None
        and kind == "graph_edit"
        and (reaction.process == "dissociation_with_level_transfer")
    )
    if (verdict is True or collider_pair_verified) and (
        pairs := _declared_level_transitions(declared)
    ):
        return verdict, {pairs}, (verdict,)
    return verdict, set(), (verdict,)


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
        kind == "graph_edit"
        and reaction.family != "electron"
        and reaction.process in _HEAVY_FRAGMENTS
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
        return _reaction_graph_pattern(reaction, p, declared, process)
    if not _transformation_references(reaction, declared):
        return False
    return None


def _reaction_graph_pattern(
    reaction: ReactionCandidate, p: _Participants, declared: dict, process: str
) -> bool | None:
    """Replay finite mapped occurrences only after exact stoichiometric matching.

    Formula-pattern checks keep compact participants for large public counts.
    A mapped graph already declares a finite number of actual occurrences, so
    compare its counts before constructing that small replay input. A huge
    coefficient cannot allocate a huge particle list or be silently truncated.
    """
    states = {state.id: state for state in (*p.left, *p.right)}
    starts = _mapped_occurrences(reaction.equation_key[2], declared.get("reactant_graphs"), states)
    ends = _mapped_occurrences(
        tuple((state.id, count) for state, count in p.right_inventory),
        declared.get("products"),
        states,
    )
    if starts is None or ends is None:
        return False
    return validate_graph_transformation(starts, ends, declared, process=process)


def _mapped_occurrences(
    inventory: tuple[tuple[str, float], ...],
    declarations: object,
    states: Mapping[str, StateCandidate],
) -> tuple[StateCandidate, ...] | None:
    expected = {name: count for name, count in inventory if name != ELECTRON}
    if (
        not isinstance(declarations, list)
        or any(not float(count).is_integer() or count < 1 for count in expected.values())
        or any(
            not isinstance(item, dict)
            or not isinstance(item.get("state"), str)
            or item["state"] not in states
            for item in declarations
        )
        or Counter(item["state"] for item in declarations) != expected
    ):
        return None
    return tuple(states[item["state"]] for item in declarations)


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
) -> bool | None:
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
    direction_match: bool | None = True
    if reaction.process in _DIRECTIONAL_HEAVY_LEVELS:
        direction_match = _role_verdict(
            match for pair, match in _state_transfer_options(reaction, p) if pair in pairs
        )
        if len(pairs) != 1 or direction_match is False:
            return False
    left, right = zip(*pairs, strict=True)
    collider = declared.get("collider")
    if collider is not None:
        if not isinstance(collider, str) or len(pairs) != 1:
            return False
        left, right = (*left, collider), (*right, collider)
    correspondence = (
        p.left_n == len(left)
        and p.right_n == len(right)
        and sorted(left) == sorted(state.id for state in p.left)
        and sorted(right) == sorted(state.id for state in p.right)
        and all(_internal_state_change(states[initial], states[final]) for initial, final in pairs)
    )
    return direction_match if correspondence else False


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
