"""Registry-independent candidate types and canonical keys."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from fractions import Fraction
from math import isfinite
from typing import NamedTuple

from reactgen.data_requests import DataRequest, owned_value
from reactgen.elements import ATOMIC_NUMBERS

ELECTRON = "e"
THIRD_BODY = "M"
COLLISION_FAMILIES = frozenset({"electron", "ion", "neutral", "surface"})
VERIFIED_STRUCTURE_BASIS = "verified_explicit_smiles"


def has_negative_electron_count(state: StateCandidate) -> bool:
    """Refute a nuclear particle whose claimed positive charge exceeds its nuclei."""
    return (
        state.charge > 0
        and bool(state.composition)
        and state.charge
        > sum(
            ATOMIC_NUMBERS.get(element, state.charge) * count
            for element, count in state.composition.items()
        )
    )


# One source record supplies the complete state difference in either direction.
DIRECT_STATE_RELATION = "direct_state_relation"
REVERSED_STATE_RELATION = "reversed_state_relation"
EXACT_STATE_RELATION_OPERATIONS = (DIRECT_STATE_RELATION, REVERSED_STATE_RELATION)
GROUP_ENERGY_LOWER = "state_energy_difference_lower_eV"
GROUP_ENERGY_UPPER = "state_energy_difference_upper_eV"
DECLARED_COLLISION_MARGINS = (
    "collision_energy_margin_declared_lower_eV",
    "collision_energy_margin_declared_upper_eV",
)

# The same physical-quantity vocabulary is used by evaluation and user-facing
# prerequisite labels. Values name actual fields of the validated Conditions.
CONDITION_INPUT_FIELDS = {
    "gas_temperature": "gas_temperature_K",
    "electron_temperature": "electron_temperature_eV",
    "reduced_field": "reduced_field_Td",
    "ion_energy": "ion_energy_eV",
    "ion_temperature": "ion_temperature_K",
    "surface_temperature": "surface_temperature_K",
    "projectile_temperature": "projectile_temperature_K",
    "target_temperature": "target_temperature_K",
    "electron_energy": "electron_energy_eV",
    "collision_energy": "collision_energy_eV",
}

# A selection group, not a claim that elastic collisions or level transitions
# share a coefficient or produce macroscopic relaxation at every condition.
NEUTRAL_RELAXATION_PROCESSES = frozenset({"elastic", "v_t_relaxation", "r_t_relaxation"})


def canonical_family(family: str) -> str:
    return _channel_name(family)


def canonical_process(process: str) -> str:
    """Normalize a declared process name without inferring its physical meaning."""
    return _channel_name(process)


def split_process_selector(value: str) -> tuple[str | None, str]:
    """Read a process name, optionally qualified by its collision family."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError("a process selector must be nonempty text")
    qualifier, separator, name = value.partition(":")
    if not separator:
        return None, canonical_process(value)
    family = canonical_family(qualifier)
    if family not in COLLISION_FAMILIES:
        # A source may name its process using its own namespace.
        return None, canonical_process(value)
    if not name.strip():
        raise ValueError(f"expected family:process, got {value!r}")
    return family, canonical_process(name)


def _channel_name(value: str) -> str:
    return value.strip().lower().replace("-", "_").replace(" ", "_")


class Term(NamedTuple):
    """One species with its stoichiometric count.

    The count is a float so surface channels can express a branching fraction
    such as ``F -> 0.5 F2``.
    """

    species: str
    n: float = 1.0

    def __str__(self) -> str:
        if self.n == 1:
            return self.species
        count = int(self.n) if self.n == int(self.n) else self.n
        return f"{count} {self.species}"


def validate_stoichiometric_terms(terms: Iterable[tuple[str, float]]) -> None:
    """Validate each source term before duplicate species can be combined.

    Scientific records require positive finite counts, including fractional
    counts. Candidate equations may still represent invalid hypotheses for
    assessment, so neither ``Term`` nor ``side_key`` enforces this boundary.
    """
    totals: dict[str, float] = {}
    for species, count in terms:
        if not isinstance(species, str) or not species.strip():
            raise ValueError("stoichiometric species must be nonempty text")
        finite = False
        if not isinstance(count, bool) and isinstance(count, int | float):
            try:
                finite = isfinite(count)
            except OverflowError:
                finite = False
        if not finite or count <= 0:
            raise ValueError(
                f"stoichiometric coefficient for {species!r} must be a finite positive number"
            )
        total = totals.get(species, 0.0) + count
        if not isfinite(total):
            raise ValueError(f"summed stoichiometric coefficient for {species!r} must be finite")
        totals[species] = total


def stoichiometric_sum(values: Iterable[float]) -> float:
    """Sum counts without treating small physical contributions as zero.

    Arithmetic uses the decimal representation retained by serialization,
    before one final conversion to float. Thus declared 0.1 + 0.2 cancels 0.3,
    while a separately declared tiny term survives beside a cancelled pair.
    This is canonical coefficient arithmetic, not measurement uncertainty.
    """
    terms = tuple(values)
    if any(not isfinite(value) for value in terms):
        # Invalid hypotheses remain representable for the consistency
        # assessment. Scientific-record boundaries reject these originals.
        return sum(terms)
    if all(abs(value) <= 2**53 and float(value).is_integer() for value in terms):
        return float(sum(int(value) for value in terms))
    return float(sum((Fraction(str(value)) for value in terms), start=Fraction()))


def stoichiometric_product(value: float, count: int) -> float:
    """Multiply a declared coefficient by an exact atom count or integer charge."""
    if not isfinite(value):
        return value * count
    if abs(value) <= 2**53 and float(value).is_integer():
        return float(int(value) * count)
    return float(Fraction(str(value)) * count)


def stoichiometric_difference(
    reactants: Iterable[Term], products: Iterable[Term]
) -> dict[str, float]:
    """Return signed nonzero coefficients, retaining decimal cancellation."""
    coefficients: dict[str, list[float]] = {}
    for terms, sign in ((products, 1.0), (reactants, -1.0)):
        for term in terms:
            coefficients.setdefault(term.species, []).append(sign * term.n)
    return {
        species: total
        for species, values in sorted(coefficients.items())
        if (total := stoichiometric_sum(values)) != 0
    }


class StateKey(NamedTuple):
    """Named physical axes; tuple encoding keeps content references independent of Python types."""

    composition: tuple[tuple[str, int], ...]
    charge: int
    kind: str
    label: str
    scope: str
    phase: str
    lifetime_class: str
    identity_scope: str
    structure: str | None


# A reaction channel is not identified by stoichiometry alone.  Elastic
# scattering and charge exchange can have the same equation while requiring
# different evidence and numerical data.
ReactionKey = tuple[str, str, str | None, str | None, str | None, tuple, tuple]
EquationKey = tuple[str | None, str | None, tuple, tuple]


def state_excitation(kind: str, label: str = "") -> str:
    """Return the physical excitation axis without resolution or lifetime semantics."""

    if kind in {"electronic", "rovibronic", "ground"}:
        assignment = DiatomicQuantumAssignment.from_label(label)
        if assignment is not None:
            return "rovibronic"
        if _vibrational_mode_label(label):
            return "vibrational"
        if _has_quantum_assignment(label):
            return "rovibronic"
    if kind == "vibrational":
        return "vibrational"
    if kind == "electronic":
        return "electronic"
    return kind


def _has_quantum_assignment(label: str) -> bool:
    """Recognize declared axes without interpreting an incomplete assignment."""
    return re.search(r"(?:^|,)\s*(?:v\d*|J)\s*=", label) is not None


def _vibrational_mode_label(label: str) -> bool:
    return re.fullmatch(r"v(?:\d+(?:=\d+)?|=\d+)", label) is not None


def state_lifetime_class(
    kind: str, classes: frozenset[str] | set[str], constraint: str = "unspecified"
) -> str:
    """Return the radiative/lifetime role independently of excitation and resolution."""

    if "mixed_lifetime" in classes:
        return "mixed_metastable_resonant"
    if constraint == "metastable" or "metastable" in classes:
        return "metastable"
    if constraint == "resonant_radiative" or "resonant" in classes:
        return "resonant_radiative"
    if state_excitation(kind) == "electronic" and kind != "ground":
        return "unspecified"
    return "not_applicable"


def canonical_state_label(kind: str, label: str = "") -> str:
    """Return a stable machine label; display symbols are a separate concern."""

    return label or kind


def canonical_state_kind(kind: str, label: str) -> str:
    """Classify a described state, independently of the reference used by a transition."""
    if kind in {"electronic", "vibrational", "rotational", "rovibronic"}:
        if DiatomicQuantumAssignment.from_label(label) is not None:
            return "rovibronic"
        if _vibrational_mode_label(label):
            return "vibrational"
    return kind


@dataclass(frozen=True)
class DiatomicQuantumAssignment:
    """The quantum numbers retained in a resolved diatomic state identity.

    This is the canonical v/J label grammar, optionally qualified by an
    electronic term and a complete Hund coupling assignment. Electronic
    columns describe the state; their presence does not identify which
    physical degree of freedom changes in a transition. ExoMol defines these
    axes separately: https://www.exomol.com/data/quantum-cases/ .
    """

    v: int
    j: Fraction
    electronic_term: str | None = None
    rotationless_parity: str | None = None
    total_parity: str | None = None
    coupling: tuple[tuple[str, Fraction], ...] = ()

    @property
    def label(self) -> str:
        label = f"v={self.v}, J={self.j}"
        if self.rotationless_parity is not None:
            label += f", {self.rotationless_parity}"
        if self.electronic_term is not None:
            label = f"{self.electronic_term}, {label}, {self.total_parity}"
            label += "".join(f", {name}={value}" for name, value in self.coupling)
        return label

    @classmethod
    def from_label(cls, label: str) -> DiatomicQuantumAssignment | None:
        """Read only complete physical assignments, never free-form descriptions."""
        pieces = tuple(piece.strip() for piece in label.split(","))
        term = None
        if pieces and not pieces[0].startswith("v="):
            term, pieces = pieces[0], pieces[1:]
        if len(pieces) < 2 or not re.fullmatch(r"v=\d+", pieces[0]):
            return None
        if not pieces[1].startswith("J="):
            return None
        try:
            v, j = int(pieces[0][2:]), Fraction(pieces[1][2:])
        except (ValueError, ZeroDivisionError):
            return None
        if j < 0 or j.denominator not in {1, 2}:
            return None
        remaining = pieces[2:]
        parity = remaining[0] if remaining and remaining[0] in {"e", "f"} else None
        if parity is not None:
            remaining = remaining[1:]
        if term is None:
            return cls(v, j, rotationless_parity=parity) if not remaining else None
        if parity is None or not remaining or remaining[0] not in {"+", "-"}:
            return None
        total, remaining = remaining[0], remaining[1:]
        coupling = cls._coupling_from_labels(remaining)
        return cls(v, j, term, parity, total, coupling) if coupling is not None else None

    @staticmethod
    def _coupling_from_labels(pieces: tuple[str, ...]) -> tuple[tuple[str, Fraction], ...] | None:
        coupling = {}
        for piece in pieces:
            name, equals, value = piece.partition("=")
            if not equals or name in coupling:
                return None
            try:
                coupling[name] = Fraction(value)
            except (ValueError, ZeroDivisionError):
                return None
        for scheme in (
            ("hunda:Lambda", "hunda:Sigma", "hunda:Omega"),
            ("hundb:Fi", "hundb:N"),
        ):
            if coupling.keys() == set(scheme):
                return tuple((name, coupling[name]) for name in scheme)
        return None

    def transition_axis(self, other: DiatomicQuantumAssignment) -> str | None:
        """Distinguish pure vibration/rotation from electronic or unresolved changes.

        J (and Hund-b N) changes at fixed electronic component, v and rotationless
        parity identify rotation. Total parity may then change with J. A parity
        change alone is not interpreted as an R-T event. Different electronic
        terms/components exclude a pure V-T or R-T event even if v/J also change.
        """
        if (self.electronic_term is None) != (other.electronic_term is None):
            return None
        first, second = dict(self.coupling), dict(other.coupling)
        if first.keys() != second.keys():
            return None
        electronic = tuple((name, value) for name, value in self.coupling if name != "hundb:N")
        other_electronic = tuple(
            (name, value) for name, value in other.coupling if name != "hundb:N"
        )
        if self.electronic_term != other.electronic_term or electronic != other_electronic:
            return "electronic"
        if self.rotationless_parity != other.rotationless_parity:
            return None
        vibration = self.v != other.v
        rotation = self.j != other.j or first.get("hundb:N") != second.get("hundb:N")
        if vibration and not rotation and self.total_parity == other.total_parity:
            return "vibrational"
        if rotation and not vibration:
            return "rotational"
        return None


@dataclass(frozen=True)
class CandidateState:
    """Internal assignment and its extent, without asserting population closure.

    A term identifies an electronic manifold with unassigned rovibrational
    degrees of freedom. A group is an explicitly defined collection; a
    hypothesis has no established internal-state extent. Lifetime constraints
    distinguish only group/hypothesis extents. A known level's radiative role
    belongs to its evidence/classes and does not create another physical ID.
    """

    kind: str
    scope: str = "hypothesis"
    label: str = ""
    lifetime_class: str = "unspecified"

    def __post_init__(self) -> None:
        if self.kind not in {
            "ground",
            "electronic",
            "vibrational",
            "rotational",
            "rovibronic",
            "electron",
            "unspecified",
        }:
            raise ValueError("unsupported internal-state kind")
        if self.scope not in {"level", "term", "group", "hypothesis"}:
            raise ValueError("unsupported internal-state scope")
        if self.lifetime_class not in {"unspecified", "metastable", "resonant_radiative"}:
            raise ValueError("unsupported lifetime constraint")
        if self.scope in {"level", "term"} and self.lifetime_class != "unspecified":
            raise ValueError("a level's lifetime is a property, not an identity constraint")

    @property
    def manifold(self) -> str:
        return state_excitation(self.kind, self.label)


def same_internal_level_assignment(first: CandidateState, second: CandidateState) -> bool:
    """Compare an explicit full assignment without supplying an electronic term.

    The ground flag is an ordinal declaration, not another quantum state.
    Both endpoints must name the same electronic term, parity and complete
    coupling assignment. Matching v/J alone cannot resolve an omitted term.
    Nuclear/phase/charge/structure correspondence belongs to the caller.
    """
    if first.scope != "level" or second.scope != "level":
        return False
    a = DiatomicQuantumAssignment.from_label(first.label)
    b = DiatomicQuantumAssignment.from_label(second.label)
    return (
        a is not None
        and a.electronic_term is not None
        and a == b
        and (first.kind == second.kind or {first.kind, second.kind} == {"ground", "rovibronic"})
        and first.lifetime_class == second.lifetime_class
    )


def internal_transition_axis(initial: CandidateState, final: CandidateState) -> str | None:
    """Compare retained quantum identities before using a declared excitation axis.

    Full v/J assignments require both endpoints: a bare ground name does not
    specify the missing quantum numbers, regardless of either state's kind.
    Simple mode labels and declared single-axis states retain their own scope.
    """
    first = DiatomicQuantumAssignment.from_label(initial.label)
    second = DiatomicQuantumAssignment.from_label(final.label)
    if first is not None and second is not None:
        return first.transition_axis(second)
    if first is not None or second is not None:
        return None
    for state in (initial, final):
        if _has_quantum_assignment(state.label) and not (
            _vibrational_mode_label(state.label)
            or (state.kind in {"vibrational", "rotational"} and "," not in state.label)
        ):
            return None
    manifolds = {initial.manifold, final.manifold} - {"ground"}
    return next(iter(manifolds)) if len(manifolds) == 1 else None


@dataclass(frozen=True)
class StateCandidate:
    id: str
    composition: dict[str, int]
    charge: int
    state: CandidateState
    classes: frozenset[str] = frozenset()
    origin: str = "mechanical"
    depth: int = 0
    introduced_by: tuple[str, ...] = ()
    phase: str = "gas"
    structure: str | None = None
    members: tuple[str, ...] = ()
    identity_scope: str = "state"

    def __post_init__(self) -> None:
        if self.identity_scope not in {"state", "composition"}:
            raise ValueError("unsupported state identity scope")
        if self.identity_scope == "composition" and (
            self.state.kind != "unspecified" or self.state.scope != "hypothesis"
        ):
            raise ValueError("a composition hypothesis cannot assert an internal state")

    @property
    def key(self) -> StateKey:
        return StateKey(
            tuple(sorted(self.composition.items())),
            self.charge,
            self.state.kind,
            self.state.label,
            self.state.scope,
            self.phase,
            self.state.lifetime_class,
            self.identity_scope,
            self.structure,
        )


def binary_collision_partners(terms: tuple[Term, ...]) -> tuple[str, str] | None:
    """The canonical pair for one integer two-particle entrance channel."""
    side = side_key(terms)
    if len(side) == 1 and side[0][1] == 2:
        return side[0][0], side[0][0]
    if len(side) == 2 and side[0][1] == side[1][1] == 1:
        return side[0][0], side[1][0]
    return None


def side_key(terms: tuple[Term, ...] | list[Term]) -> tuple[tuple[str, float], ...]:
    totals: dict[str, list[float]] = {}
    for term in terms:
        totals.setdefault(term.species, []).append(term.n)
    return tuple(
        (name, count)
        for name, values in sorted(totals.items())
        if (count := stoichiometric_sum(values)) != 0
    )


@dataclass(frozen=True)
class ReactionCandidate:
    id: str
    reactants: tuple[Term, ...]
    products: tuple[Term, ...]
    family: str
    process: str
    origin: str
    generation_rule: str
    depth: int
    third_body: str | None = None
    surface: str | None = None
    stabilization: str | None = None
    transformation: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "family", canonical_family(self.family))
        object.__setattr__(self, "process", canonical_process(self.process))
        if self.process in {"attachment", "recombination"} and self.stabilization is None:
            object.__setattr__(self, "stabilization", "unspecified")

    @property
    def key(self) -> ReactionKey:
        return (
            self.family,
            self.process,
            self.third_body,
            self.surface,
            self.stabilization,
            side_key(self.reactants),
            side_key(self.products),
        )

    @property
    def equation_key(self) -> EquationKey:
        return (
            self.third_body,
            self.surface,
            side_key(self.reactants),
            side_key(self.products),
        )

    @property
    def equation(self) -> str:
        return reaction_equation(self.reactants, self.products, self.third_body, self.surface)


def reaction_equation(
    reactants: Iterable[Term], products: Iterable[Term], third_body: str | None, surface: str | None
) -> str:
    """Render the retained physical sides, including material and environmental participants."""
    left = [str(term) for term in reactants]
    right = [str(term) for term in products]
    if third_body:
        left.append(THIRD_BODY)
        right.append(THIRD_BODY)
    if surface:
        left.append(f"[{surface}]")
    return f"{' + '.join(left)} -> {' + '.join(right)}"


def reaction_id(key: ReactionKey) -> str:
    encoded = json.dumps(key, separators=(",", ":"), ensure_ascii=True)
    return "rxn_" + hashlib.sha256(encoded.encode()).hexdigest()[:12]


def event_description_processes(process: str) -> frozenset[str]:
    """Possible descriptions to compare, never unconditional physical aliases."""
    for descriptions in (
        frozenset({"radical_abstraction", "net_group_transfer"}),
        frozenset({"ion_pair_formation", "collision_induced_dissociation"}),
        frozenset(
            {
                "level_transfer",
                "quenching",
                "v_t_relaxation",
                "r_t_relaxation",
                "ion_induced_excitation",
                "ion_induced_deexcitation",
            }
        ),
    ):
        if process in descriptions:
            return descriptions
    return frozenset({process})


def reaction_scope_processes(
    process: str,
    level_classification: str | None,
    *,
    family: str,
) -> frozenset[str]:
    """Keep the process labels supported by the branch's retained witnesses."""
    if process == "ion_pair_formation" and family in {"ion", "neutral"}:
        return frozenset({process, "collision_induced_dissociation"})
    if process == "radical_abstraction":
        return frozenset({process, "net_group_transfer"})
    if level_classification is None and process in {
        "quenching",
        "v_t_relaxation",
        "r_t_relaxation",
        "ion_induced_excitation",
        "ion_induced_deexcitation",
    }:
        level_classification = process
    if level_classification is None:
        scopes = frozenset({process})
    elif level_classification in {"v_t_relaxation", "r_t_relaxation"}:
        scopes = frozenset({process, level_classification, "quenching", "level_transfer"})
    else:
        scopes = frozenset({process, level_classification, "level_transfer"})
    if family == "neutral" and not scopes.isdisjoint(NEUTRAL_RELAXATION_PROCESSES):
        return scopes | {"energy_relaxation"}
    return scopes


@dataclass(frozen=True)
class ReactionDeclaration:
    """An original target and the established participant correspondence used with it."""

    reaction: ReactionCandidate
    state_aliases: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.reaction.id != reaction_id(self.reaction.key):
            raise ValueError("reaction declaration requires its canonical original ID")
        object.__setattr__(
            self,
            "reaction",
            replace(self.reaction, transformation=owned_value(self.reaction.transformation)),
        )
        object.__setattr__(self, "state_aliases", owned_value(self.state_aliases))


@dataclass
class CandidateSet:
    states: dict[str, StateCandidate] = field(default_factory=dict)
    reactions: dict[str, ReactionCandidate] = field(default_factory=dict)
    complete: bool = True
    stop_reason: str = "closure"
    completion: dict[str, bool] = field(default_factory=dict)
    trials: int = 0
    generation_gaps: list[dict] = field(default_factory=list)
    unexpanded: list[dict] = field(default_factory=list)
    reaction_aliases: dict[str, str] = field(default_factory=dict)
    reaction_declarations: dict[str, ReactionDeclaration] = field(default_factory=dict)
    event_overlap_unresolved: list[dict] = field(default_factory=list)

    def nongas_participants(self, reaction: ReactionCandidate) -> dict[str, str]:
        """Retain known and unknown material phases; the electron is intrinsic."""
        return {
            term.species: phase
            for term in (*reaction.reactants, *reaction.products)
            if term.species != ELECTRON and (phase := self.states[term.species].phase) != "gas"
        }


@dataclass(frozen=True)
class Requirement:
    """A missing prerequisite for a particular conclusion, with the work it needs.

    ``target`` identifies the state, reaction or source whose information is
    missing. ``quantity`` is an accepted input name only for ``user_inputs``;
    source declarations and unsupported models are not case input fields.
    ``related_state`` identifies the second endpoint when the quantity requires a pair.
    """

    responsibility: str
    target: str
    quantity: str
    reason: str = ""
    related_state: str | None = None
    data_request: DataRequest | None = field(default=None, hash=False, repr=False)

    def __post_init__(self) -> None:
        if self.data_request is not None and not isinstance(self.data_request, DataRequest):
            raise ValueError("requirement.data_request must be a complete DataRequest")
        for name in ("responsibility", "target", "quantity"):
            if not isinstance(getattr(self, name), str) or not getattr(self, name).strip():
                raise ValueError(f"requirement.{name} must be a nonempty string")
        if not isinstance(self.reason, str):
            raise ValueError("requirement.reason must be a string")
        if self.related_state is not None and (
            not isinstance(self.related_state, str) or not self.related_state.strip()
        ):
            raise ValueError("requirement.related_state must identify a state")


def quantity_availability_verdict(status: str, dataset_statuses: Iterable[str]) -> str:
    """Availability in supplied records, without judging channel occurrence.

    Rejected/inapplicable records can rule out their use. Conflicting records
    remain unresolved; they do not establish a coefficient's unavailability.
    """
    if status in {"coefficient", "available", "computed", "valid"}:
        return "pass"
    if status == "not_applicable":
        return "not_applicable"
    if status in {"invalid", "out_of_range"}:
        return "fail"
    offered = tuple(dataset_statuses)
    if offered and all(item in {"invalid", "out_of_range"} for item in offered):
        return "fail"
    return "unknown"


def participant_support_verdict(verdicts: Iterable[str]) -> str:
    """Aggregate the saved named state claims, preserving their individual scope."""
    values = tuple(verdicts)
    if "fail" in values:
        return "fail"
    return "unknown" if "unknown" in values else "pass"


@dataclass(frozen=True, order=True)
class ScientificRecordReference:
    target: str
    quantity: str
    record_id: str
    record_ref: str


@dataclass(frozen=True)
class EnergyConstraint:
    """Signed threshold envelope for E_COM >= 0 and its relation to each endpoint."""

    operator: str
    endpoint_lower_eV: float
    endpoint_upper_eV: float

    def __post_init__(self) -> None:
        bounds = (self.endpoint_lower_eV, self.endpoint_upper_eV)
        if (
            self.operator not in {"=", ">", ">="}
            or any(
                isinstance(x, bool) or not isinstance(x, int | float) or not isfinite(x)
                for x in bounds
            )
            or self.endpoint_lower_eV > self.endpoint_upper_eV
        ):
            raise ValueError("invalid intrinsic energy constraint")


@dataclass(frozen=True)
class Assessment:
    verdict: str  # pass | fail | unknown | not_applicable
    basis: tuple[str, ...] = ()
    message: str = ""
    proposition: str = ""
    scope: str = ""
    requirements: tuple[Requirement, ...] = ()
    # References to saved state assessments, not duplicate conclusions.
    dependencies: tuple[tuple[str, str], ...] = ()
    record_inputs: tuple[ScientificRecordReference, ...] = ()
    energy_constraint: EnergyConstraint | None = None
    method_comparisons: tuple[Mapping, ...] = ()
    method_verdicts: Mapping[str, str] = field(default_factory=dict)
    selected_method: str | None = None

    def __post_init__(self) -> None:
        # References identify a basis, not the number of independent records.
        # The complete declarations remain in evidence; public basis is unique.
        object.__setattr__(self, "basis", tuple(dict.fromkeys(self.basis)))
        object.__setattr__(self, "method_comparisons", owned_value(self.method_comparisons))
        object.__setattr__(self, "method_verdicts", owned_value(self.method_verdicts))
        if not isinstance(self.scope, str):
            raise ValueError("assessment.scope must be a string")
        if any(not isinstance(item, Requirement) for item in self.requirements):
            raise ValueError("assessment.requirements must contain Requirement records")
        object.__setattr__(self, "requirements", tuple(dict.fromkeys(self.requirements)))
        if any(
            len(item) != 2 or any(not isinstance(value, str) or not value for value in item)
            for item in self.dependencies
        ):
            raise ValueError("assessment.dependencies must identify a state and assessment")
        object.__setattr__(self, "dependencies", tuple(sorted(set(self.dependencies))))


def validate_calculation_value(status: str, value: object, requirements: Iterable[object]) -> None:
    """A calculated scalar exists exactly when its prerequisites are satisfied."""
    if status == "computed":
        if (
            not isinstance(value, int | float)
            or isinstance(value, bool)
            or not isfinite(value)
            or tuple(requirements)
        ):
            raise ValueError("computed quantity contradicts its value or prerequisites")
    elif value is not None:
        raise ValueError("only computed quantities may have a value")


@dataclass(frozen=True)
class QuantityCalculation:
    """Availability of one calculated quantity, independent of an energy claim.

    ``computed`` supplies a finite nominal value at the retained conditions.
    Other states retain the concrete prerequisites or an applicability limit.
    Source qualification and calculation applicability never establish channel
    occurrence, uncertainty propagation, or a reversible elementary mechanism.
    """

    status: str
    value: float | None
    unit: str
    reason: str
    requirements: tuple[Requirement, ...] = ()
    conditions: Mapping[str, float] = field(default_factory=dict)
    inputs: tuple[Mapping, ...] = ()
    operation: str = ""
    alternatives: tuple[Mapping, ...] = ()
    dependencies: tuple[DataRequest, ...] = ()

    def __post_init__(self) -> None:
        if any(not isinstance(item, DataRequest) for item in self.dependencies):
            raise ValueError("calculation dependencies must be complete quantity requests")
        if self.status not in {
            "computed",
            "needs_input",
            "unavailable",
            "out_of_range",
            "not_applicable",
        }:
            raise ValueError("unknown quantity calculation status")
        validate_calculation_value(self.status, self.value, self.requirements)
        if not isinstance(self.unit, str) or not self.unit:
            raise ValueError("quantity calculation unit must be nonempty")
        if not isinstance(self.reason, str) or not self.reason:
            raise ValueError("quantity calculation reason must be nonempty")
        if any(not isinstance(item, Requirement) for item in self.requirements):
            raise ValueError("quantity calculation requirements must be typed")
        if any(
            not isinstance(name, str) or not name or isinstance(value, bool) or not isfinite(value)
            for name, value in self.conditions.items()
        ):
            raise ValueError("quantity calculation conditions must be finite quantities")
        object.__setattr__(self, "requirements", tuple(dict.fromkeys(self.requirements)))
        if any(not isinstance(item, Mapping) for item in self.inputs):
            raise ValueError("calculation inputs must reference scientific records")
        object.__setattr__(self, "conditions", owned_value(self.conditions))
        for name in ("inputs", "alternatives"):
            object.__setattr__(self, name, tuple(owned_value(item) for item in getattr(self, name)))
        object.__setattr__(self, "dependencies", tuple(self.dependencies))

    def __deepcopy__(self, memo: dict) -> QuantityCalculation:
        return self
