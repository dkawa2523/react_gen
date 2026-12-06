"""Small, deterministic chemistry grammar used by candidate generation.

The functions in this module know formulas and finite inventory partitions.
They do not infer a molecular structure, reactivity or valence from a formula,
and know nothing about Registry records, thermochemistry or kinetics.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from itertools import product
from urllib.parse import quote, unquote

from reactgen import naming
from reactgen.model import (
    ELECTRON,
    CandidateState,
    DiatomicQuantumAssignment,
    EquationKey,
    StateCandidate,
    Term,
    canonical_state_kind,
    side_key,
    validate_stoichiometric_terms,
)

Composition = dict[str, int]


def parse_equation(text: str) -> tuple[EquationKey, tuple[StateCandidate, ...]] | None:
    """Identify an explicitly written equation without asserting a channel exists."""
    left, separator, right = text.partition("->")
    if not separator:
        return None
    reactants, products = _parse_equation_side(left), _parse_equation_side(right)
    if reactants is None or products is None:
        return None
    left_terms, left_states, left_third = reactants
    right_terms, right_states, right_third = products
    if left_third != right_third:
        return None
    return (
        ("M" if left_third or right_third else None, None, left_terms, right_terms),
        tuple({state.id: state for state in (*left_states, *right_states)}.values()),
    )


def _parse_equation_side(
    text: str,
) -> tuple[tuple[tuple[str, float], ...], tuple[StateCandidate, ...], bool] | None:
    terms: list[Term] = []
    states: dict[str, StateCandidate] = {}
    third_body = False
    for piece in re.split(r"\s+\+\s+", text.strip()):
        token = piece.strip()
        if not token:
            continue
        count_text, separator, name = token.rpartition(" ")
        try:
            count = float(count_text) if separator else 1.0
        except ValueError:
            count, written = 1.0, token
        else:
            written = name if separator else token
        if written == "M":
            try:
                validate_stoichiometric_terms(((written, count),))
            except ValueError:
                return None
            if count != 1 or third_body:
                return None
            third_body = True
            continue
        state = parse_state_id(written)
        if state is None:
            return None
        terms.append(Term(state.id, count))
        states[state.id] = state
    try:
        validate_stoichiometric_terms(terms)
    except ValueError:
        return None
    return side_key(terms), tuple(states.values()), third_body


NOBLE_GASES = frozenset({"He", "Ne", "Ar", "Kr", "Xe"})
LIGANDS = frozenset({"H", "F", "Cl", "Br", "I"})
TERMINAL_ELEMENTS = LIGANDS | {"O"}


ELECTRONEGATIVITY = {
    "Cu": 1.90,
    "Si": 1.90,
    "B": 2.04,
    "H": 2.20,
    "P": 2.19,
    "C": 2.55,
    "S": 2.58,
    "I": 2.66,
    "Br": 2.96,
    "N": 3.04,
    "Cl": 3.16,
    "O": 3.44,
    "F": 3.98,
}


def formula(composition: Composition) -> str:
    order = sorted(
        composition,
        key=lambda element: (ELECTRONEGATIVITY.get(element, 2.0), element),
    )
    return "".join(
        f"{element}{composition[element] if composition[element] > 1 else ''}" for element in order
    )


def charged_formula(composition: Composition, charge: int) -> str:
    base = formula(composition)
    if charge == 0:
        return base
    sign = "+" if charge > 0 else "-"
    # A bare trailing digit belongs to the chemical formula (Ar2+ is Ar2
    # with charge +1).  Separate multivalent charge from the atom count.
    magnitude = "" if abs(charge) == 1 else f"^{abs(charge)}"
    return f"{base}{magnitude}{sign}"


def state_id(
    composition: Composition,
    charge: int,
    kind: str = "ground",
    label: str = "",
    *,
    scope: str | None = None,
    lifetime_class: str = "unspecified",
    identity_scope: str = "state",
    phase: str = "gas",
    structure: str | None = None,
) -> str:
    if not composition and charge == -1:
        return ELECTRON
    kind = canonical_state_kind(kind, label)
    state_name = label or (
        {"metastable": "metastable", "resonant_radiative": "resonant"}.get(lifetime_class, kind)
    )
    default_kind, default_scope, default_label, default_lifetime = _state_defaults(
        state_name, composition
    )
    scope = scope or _state_defaults(kind, composition)[1]
    CandidateState(kind, scope, label, lifetime_class)
    identity = ""
    if kind != default_kind:
        identity += f";kind={quote(kind, safe='')}"
    if scope != default_scope:
        identity += f";scope={quote(scope, safe='')}"
    if lifetime_class != default_lifetime:
        identity += f";lifetime_class={quote(lifetime_class, safe='')}"
    if identity_scope != "state":
        identity += f";identity_scope={quote(identity_scope, safe='')}"
    if label != default_label:
        identity += f";label={quote(label, safe='')}"
    if phase != "gas":
        identity += f";phase={quote(phase, safe='')}"
    if structure is not None:
        identity += f";structure={quote(structure, safe='')}"
    return f"{charged_formula(composition, charge)}@{quote(state_name, safe='')}{identity}"


def candidate_state(
    composition: Composition,
    charge: int,
    kind: str = "ground",
    *,
    label: str = "",
    scope: str | None = None,
    lifetime_class: str = "unspecified",
    identity_scope: str = "state",
    classes: frozenset[str] = frozenset(),
    origin: str = "mechanical",
    depth: int = 0,
    introduced_by: tuple[str, ...] = (),
    phase: str = "gas",
    structure: str | None = None,
) -> StateCandidate:
    kind = canonical_state_kind(kind, label)
    scope = scope or _state_defaults(label or kind, composition)[1]
    return StateCandidate(
        id=state_id(
            composition,
            charge,
            kind,
            label,
            scope=scope,
            lifetime_class=lifetime_class,
            identity_scope=identity_scope,
            phase=phase,
            structure=structure,
        ),
        composition=dict(composition),
        charge=charge,
        state=CandidateState(kind, scope, label, lifetime_class),
        classes=classes,
        origin=origin,
        depth=depth,
        introduced_by=introduced_by,
        phase=phase,
        structure=structure,
        identity_scope=identity_scope,
    )


def parse_state_id(written: str) -> StateCandidate | None:
    """Read either a canonical ``formula@state`` id or a chemical name."""

    if written.strip().lower() in naming.ELECTRON_NAMES:
        return electron_state()
    formula_text, separator, state_text = written.partition("@")
    parsed = naming.parse(formula_text if separator else written)
    if not parsed.composition:
        return None
    if separator and (parsed.excited or not state_text.partition(";")[0].strip()):
        # The left side of a canonical ID declares only formula and charge.
        # Accepting a named or starred level here would discard its state claim.
        return None
    if not separator:
        if parsed.state:
            label = naming.normalize_state(parsed.state) or ""
            kind, scope, _, lifetime_class = _state_defaults(label, parsed.composition)
            return candidate_state(
                parsed.composition,
                parsed.charge,
                kind,
                label=label,
                scope=scope,
                lifetime_class=lifetime_class,
            )
        if parsed.excited:
            return candidate_state(parsed.composition, parsed.charge, "electronic")
        return candidate_state(parsed.composition, parsed.charge, "ground")
    identity = _parse_identity_suffix(state_text)
    if identity is None:
        return None
    state_text, tags = identity
    kind, scope, label, lifetime_class = _state_defaults(state_text, parsed.composition)
    try:
        return candidate_state(
            parsed.composition,
            parsed.charge,
            tags.get("kind", kind),
            label=tags.get("label", label),
            scope=tags.get("scope", scope),
            lifetime_class=tags.get("lifetime_class", lifetime_class),
            identity_scope=tags.get("identity_scope", "state"),
            phase=tags.get("phase", "gas"),
            structure=tags.get("structure"),
        )
    except ValueError:
        return None


def declared_state_target(
    written: str, declaration: dict, *, default_phase: str = "unknown"
) -> StateCandidate | None:
    """Identify a formula/state declaration without choosing evidence or quantities.

    Identity suffixes and separately declared fields must agree. The calling
    source adapter states its phase scope; for material species an unspecified
    snapshot phase stays unknown. The free electron has its own fixed identity.
    """
    candidate = parse_state_id(written)
    if candidate is None:
        return None
    if candidate.id == ELECTRON:
        validate_bound_state_declaration(candidate, declaration)
        return candidate
    _validate_target_declaration(candidate, declaration)
    phase = declaration.get("phase")
    if phase is None:
        phase = candidate.phase if ";phase=" in written else default_phase
    structure = declaration.get("structure", candidate.structure)
    for name, value in (("phase", phase), ("structure", structure)):
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError(f"state declaration {name} must be nonempty text")
        if f";{name}=" in written and value != getattr(candidate, name):
            raise ValueError(f"state declaration {name} contradicts its physical target")
    return candidate_state(
        candidate.composition,
        candidate.charge,
        candidate.state.kind,
        label=candidate.state.label,
        scope=candidate.state.scope,
        lifetime_class=candidate.state.lifetime_class,
        identity_scope=candidate.identity_scope,
        phase=phase,
        structure=structure,
    )


def validate_bound_state_declaration(candidate: StateCandidate, declaration: dict) -> None:
    """Check explicitly supplied physical axes against an already bound target."""
    _validate_target_declaration(candidate, declaration)
    if candidate.id == ELECTRON and declaration.get("molecular_identity") is not None:
        raise ValueError("a free electron cannot have a molecular identity")
    for name in ("phase", "structure"):
        if name in declaration and declaration[name] != getattr(candidate, name):
            raise ValueError(f"state declaration {name} contradicts its physical target")


def _validate_target_declaration(candidate: StateCandidate, declaration: dict) -> None:
    if declaration.get("identity_scope", candidate.identity_scope) != candidate.identity_scope:
        raise ValueError("state declaration identity scope contradicts its physical target")
    composition = declaration.get("composition")
    if composition is not None and (
        not isinstance(composition, dict)
        or any(type(value) is not int or value <= 0 for value in composition.values())
        or composition != candidate.composition
    ):
        raise ValueError("state declaration composition contradicts its physical target")
    charge = declaration.get("charge")
    if charge is not None and (type(charge) is not int or charge != candidate.charge):
        raise ValueError("state declaration charge contradicts its physical target")
    state = declaration.get("state")
    if state is not None and (
        not isinstance(state, dict)
        or set(state) - {"kind", "scope", "label", "lifetime_class"}
        or any(getattr(candidate.state, name, None) != value for name, value in state.items())
    ):
        raise ValueError("state declaration contradicts its physical target")


def _state_defaults(name: str, composition: Composition) -> tuple[str, str, str, str]:
    ordinary_scope = "level" if is_atom(composition) else "term"
    if name == "ground":
        return "ground", ordinary_scope, "", "unspecified"
    if name in {"vibrational", "electronic", "rotational", "rovibronic", "unspecified"}:
        return name, "hypothesis", "", "unspecified"
    if name in {"metastable", "resonant"}:
        return (
            "electronic",
            "hypothesis",
            "",
            ("metastable" if name == "metastable" else "resonant_radiative"),
        )
    if DiatomicQuantumAssignment.from_label(name) is not None:
        return "rovibronic", "level", name, "unspecified"
    if re.fullmatch(r"v(?:\d+(?:=\d+)?|=\d+)", name):
        return "vibrational", "level", name, "unspecified"
    return "electronic", ordinary_scope, name, "unspecified"


def _parse_identity_suffix(text: str) -> tuple[str, dict[str, str]] | None:
    """Read canonical identity tags without treating them as state labels."""
    state, *fields = text.split(";")
    values: dict[str, str] = {}
    for field in fields:
        key, equals, value = field.partition("=")
        if (
            not equals
            or (not value and key != "label")
            or key
            not in {
                "kind",
                "scope",
                "label",
                "lifetime_class",
                "identity_scope",
                "phase",
                "structure",
            }
            or key in values
        ):
            return None
        values[key] = unquote(value)
    return unquote(state), values


def electron_state() -> StateCandidate:
    return StateCandidate(
        id=ELECTRON,
        composition={},
        charge=-1,
        state=CandidateState("electron", "level", "electron"),
        classes=frozenset({"electron"}),
    )


def is_atom(composition: Composition) -> bool:
    return sum(composition.values()) == 1


def is_noble(composition: Composition) -> bool:
    return is_atom(composition) and next(iter(composition)) in NOBLE_GASES


def formula_scope(composition: Composition) -> str:
    """Small structural scope in which bond operations have a clear meaning."""

    atoms = sum(composition.values())
    if atoms == 0:
        return "particle"
    if atoms == 1:
        return "atom"
    if atoms == 2:
        return "diatomic"
    if _central_ligand(composition) is not None:
        return "central_ligand"
    return "formula_only"


def _central_ligand(composition: Composition) -> str | None:
    """Terminal element for an unambiguous homoleptic ``AXn`` formula."""

    pair = _central_ligand_pair(composition)
    return pair[1] if pair is not None else None


def _central_ligand_pair(composition: Composition) -> tuple[str, str] | None:
    if len(composition) != 2:
        return None
    centres = [element for element, count in composition.items() if count == 1]
    if len(centres) != 1:
        return None
    ligand = next(element for element in composition if element != centres[0])
    return (centres[0], ligand) if ligand in TERMINAL_ELEMENTS else None


def merge(left: Composition, right: Composition) -> Composition:
    merged = dict(left)
    for element, count in right.items():
        merged[element] = merged.get(element, 0) + count
    return {element: count for element, count in merged.items() if count}


def composition_groups(composition: Composition, max_atoms: int) -> Iterator[Composition]:
    """Enumerate bounded nonempty inventory groups, without asserting a bond."""
    elements = sorted(composition)
    for counts in product(*(range(composition[element] + 1) for element in elements)):
        if 0 < sum(counts) <= max_atoms:
            yield {
                element: count for element, count in zip(elements, counts, strict=False) if count
            }


def subtract(composition: Composition, group: Composition) -> Composition:
    """Subtract a contained inventory; negative counts are an implementation error."""
    result = dict(composition)
    for element, count in group.items():
        if result.get(element, 0) < count:
            raise ValueError("group is not contained in the parent inventory")
        result[element] -= count
    return {element: count for element, count in result.items() if count}


def composition_partitions(
    composition: Composition, fragments: int = 2
) -> Iterator[tuple[Composition, ...]]:
    """Lazy unordered partitions into nonempty inventories, not bond cleavage.

    Each nonempty inventory is chosen in canonical order. Identical atoms do
    not create labelled permutations, and the recursion never constructs all
    fragment-order permutations before removing duplicates.
    """
    if type(fragments) is not int or fragments < 2:
        raise ValueError("a fragmentation needs at least two integer fragments")
    if sum(composition.values()) < fragments:
        return

    def distribute(
        remaining: Composition, count: int, previous: tuple[tuple[str, int], ...] = ()
    ) -> Iterator[tuple[Composition, ...]]:
        if count == 1:
            if (key := tuple(sorted(remaining.items()))) >= previous:
                yield (dict(remaining),)
            return
        elements = sorted(remaining)
        largest = sum(remaining.values()) - count + 1
        for allocation in product(*(range(remaining[element] + 1) for element in elements)):
            if not 0 < sum(allocation) <= largest:
                continue
            chosen = {
                element: number
                for element, number in zip(elements, allocation, strict=True)
                if number
            }
            key = tuple(chosen.items())
            if key < previous:
                continue
            rest = {
                element: number - chosen.get(element, 0)
                for element, number in remaining.items()
                if number > chosen.get(element, 0)
            }
            for following in distribute(rest, count - 1, key):
                yield (chosen, *following)

    yield from distribute(composition, fragments)


def electron_partition_process(
    parent_charge: int, outgoing: float, fragment_charges: Iterable[int]
) -> str:
    """Classify a charge-balanced split with one incident and up to two outgoing electrons.

    The positive/negative fragment pair of a neutral parent with one outgoing
    electron has its own class. IUPAC Orange Book, section 12.3.1.
    """
    if outgoing == 0:
        return "dissociative_recombination" if parent_charge > 0 else "dissociative_attachment"
    if outgoing == 2:
        return "dissociative_detachment" if parent_charge < 0 else "dissociative_ionization"
    return "ion_pair_formation" if parent_charge == 0 and any(fragment_charges) else "dissociation"


def single_charge_partition(
    parent_charge: int, fragment_charges: Iterable[tuple[int, float]]
) -> bool:
    """Whether a split belongs to the implemented single-electron/pair models.

    Charge conservation alone permits simultaneous ionization and pair creation,
    multiple ion pairs, or a doubly charged exit distributed across monocations.
    These require additional physical models. A single positive/negative pair
    may also be the neutral-net-charge exit of capture or detachment; its
    classification still depends on the parent and the free-electron balance.
    This is a model boundary, not a statement that other exits cannot occur.
    """
    charges = tuple(fragment_charges)
    if abs(parent_charge) > 1 or any(
        type(charge) is not int or abs(charge) > 1 or not float(count).is_integer() or count < 1
        for charge, count in charges
    ):
        return False
    positive = sum(charge * count for charge, count in charges if charge > 0)
    negative = -sum(charge * count for charge, count in charges if charge < 0)
    return positive <= 1 and negative <= 1


def single_charge_assignments(fragments: int, parent_charge: int) -> Iterator[tuple[int, ...]]:
    """Enumerate the supported charge partitions without an exponential product."""
    if abs(parent_charge) > 1:
        return
    yield (0,) * fragments
    for sign in (1, -1):
        for position in range(fragments):
            yield tuple(sign if index == position else 0 for index in range(fragments))
    for positive in range(fragments):
        for negative in range(fragments):
            if positive != negative:
                yield tuple(
                    1 if index == positive else (-1 if index == negative else 0)
                    for index in range(fragments)
                )


def reaction_family(equation: EquationKey) -> str:
    """Identify a collision family from canonical participants, not auxiliary records."""
    if equation[1] is not None:
        return "surface"
    identifiers = {name for name, _count in equation[2]}
    if ELECTRON in identifiers:
        return "electron"
    reactants = [parse_state_id(identifier) for identifier in identifiers]
    if any(state is None for state in reactants):
        raise ValueError("reaction family requires identified canonical participant states")
    return "ion" if any(state is not None and state.charge for state in reactants) else "neutral"
