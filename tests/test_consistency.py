"""Patterns have family/participant scope; missing support is not a denial."""

from dataclasses import replace
from itertools import permutations

import pytest

from reactgen.assessment import evaluate
from reactgen.balance import conservation
from reactgen.case import Conditions, RequestedReaction
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import CandidateSet, ReactionCandidate, Term, reaction_id
from reactgen.process import (
    CollisionRoles,
    assess_consistency,
    checked_balance,
    equation_assessment,
)
from reactgen.records import Property, ReactionRecord


def channel(process: str, products: tuple[Term, ...], **options) -> ReactionCandidate:
    reaction = ReactionCandidate(
        "",
        (Term("e"), Term("Ar@ground")),
        products,
        "electron",
        process,
        "test",
        "test",
        1,
        **options,
    )
    return replace(reaction, id=reaction_id(reaction.key))


@pytest.fixture
def argon_states() -> CandidateSet:
    return CandidateSet(
        {state.id: state for state in (candidate_state({"Ar": 1}, 0), electron_state())}
    )


def test_unsupported_process_keeps_known_balance_and_unknown_semantics(
    argon_states: CandidateSet,
) -> None:
    result = assess_consistency(
        channel("new_process", (Term("e"), Term("Ar@ground"))), argon_states
    )
    assert result.verdict == "unknown"
    assert {need.responsibility for need in result.requirements} == {"external_models"}


@pytest.mark.parametrize(("donor_exit", "ion_exit"), [("Ar", "Ne+"), ("Ar@lower", "Ne+@excited")])
def test_penning_pattern_retains_roles_without_choosing_a_ground_endpoint_model(
    donor_exit, ion_exit
):
    requested = RequestedReaction(
        f"Ar@upper + Ne -> {donor_exit} + {ion_exit} + e", "penning_ionization"
    )
    indexed = {state.id: state for state in requested.states}
    reaction = requested.candidate
    assessment, match = equation_assessment(reaction, indexed, checked_balance(reaction, indexed))
    assert assessment.verdict == "pass"
    assert match.pattern is True
    expected_exit = "Ar@ground" if donor_exit == "Ar" else donor_exit
    expected_ion = "Ne+@ground" if ion_exit == "Ne+" else ion_exit
    assert match.collision_roles == (
        CollisionRoles("Ne@ground", expected_ion, "Ar@upper", expected_exit),
    )


def test_malformed_alternative_cannot_hide_behind_a_matching_witness(argon_states):
    reaction = channel(
        "elastic",
        (Term("e"), Term("Ar@ground")),
        transformation={
            "kind": "alternatives",
            "alternatives": [{"kind": "internal_identity"}, None],
        },
    )
    assert assess_consistency(reaction, argon_states).verdict == "fail"


@pytest.mark.parametrize(
    "products",
    [
        (Term("e"), Term("Ar@ground", 2)),
        (Term("Ar@ground"),),
    ],
)
def test_unknown_process_cannot_hide_balance_violation(argon_states, products) -> None:
    result = assess_consistency(channel("new_process", products), argon_states)
    assert result.verdict == "fail"
    assert not result.requirements


@pytest.mark.parametrize(
    "process", ["ionization", "attachment", "dissociation", "penning_ionization", "quenching"]
)
def test_defined_process_mismatch_is_not_missing_support(argon_states, process) -> None:
    result = assess_consistency(channel(process, (Term("e"), Term("Ar@ground"))), argon_states)
    assert result.verdict == "fail"
    assert not result.requirements


def test_missing_reference_precedes_unsupported_process(argon_states) -> None:
    result = assess_consistency(
        channel("new_process", (Term("e"), Term("missing@ground"))), argon_states
    )
    assert result.verdict == "fail"
    assert "missing@ground" in result.message


@pytest.mark.parametrize(
    ("equation", "process", "verdict"),
    [
        ("He@metastable + He@excited -> He2+ + e", "associative_ionization", "pass"),
        ("H- + H -> H2 + e", "associative_ionization", "fail"),
        ("H- + H -> H2 + e", "associative_detachment", "pass"),
        ("0.5 N2 + 1.5 O2 -> NO3+ + e", "associative_ionization", "fail"),
    ],
)
def test_associative_ionization_has_its_own_collision_pattern(equation, process, verdict) -> None:
    request = RequestedReaction(equation, process)
    reaction = request.candidate
    state_set = CandidateSet({state.id: state for state in request.states})
    inventory = conservation(reaction.reactants, reaction.products, state_set.states)
    assert inventory.elements_conserved
    assert inventory.charge_conserved
    assert assess_consistency(reaction, state_set).verdict == verdict


@pytest.mark.parametrize(
    ("reactants", "products", "process", "verdict"),
    [
        ((Term("Ar@ground"),), (Term("Ar@ground"),), "surface_recombination", "fail"),
        ((Term("Ar@ground"),), (Term("Ar@ground"),), "surface_neutralization", "fail"),
        ((Term("O@ground"),), (Term("O2@ground", 0.5),), "surface_recombination", "pass"),
        (
            (Term("F@ground"), Term("O2@ground")),
            (Term("O2F@ground"),),
            "surface_recombination",
            "unknown",
        ),
    ],
)
def test_surface_process_is_limited_to_represented_gas_change(
    reactants, products, process, verdict
) -> None:
    states = [
        candidate_state(composition, 0)
        for composition in ({"Ar": 1}, {"O": 1}, {"O": 2}, {"F": 1}, {"F": 1, "O": 2})
    ]
    state_set = CandidateSet({state.id: state for state in states})
    reaction = combination_channel(process, reactants, products, "surface", surface="wall")
    assert assess_consistency(reaction, state_set).verdict == verdict


@pytest.mark.parametrize("coefficient", [True, "1", None, 0, -1, float("inf")])
def test_invalid_candidate_coefficients_are_failed_propositions(argon_states, coefficient) -> None:
    reaction = ReactionCandidate(
        "invalid",
        (Term("e"), Term("Ar@ground", coefficient)),
        (Term("e"), Term("Ar@ground")),
        "electron",
        "elastic",
        "test",
        "test",
        0,
    )
    result = assess_consistency(reaction, argon_states)
    assert result.verdict == "fail"
    assert not result.requirements


@pytest.mark.parametrize("resolution", ["resolved", "lumped"])
def test_quenching_to_a_non_ground_target_requires_its_signed_level_gap(resolution: str) -> None:
    upper = candidate_state({"Ne": 1}, 0, "resolved", label="upper")
    lower = candidate_state({"Ne": 1}, 0, "electronic", label="lower", resolution=resolution)
    partner = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (upper, lower, partner)})
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(partner.id))
    )
    result = assess_consistency(reaction, state_set)
    assert result.verdict == "unknown"
    assert "process equation pattern" in result.basis
    assert {need.quantity for need in result.requirements} == {"internal_level_gap"}


def test_state_transfer_does_not_treat_a_phase_change_as_ground_state_quenching() -> None:
    upper = candidate_state({"Ne": 1}, 0, "resolved", label="upper")
    lower = candidate_state({"Ne": 1}, 0, phase="solid")
    partner = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (upper, lower, partner)})
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(partner.id))
    )
    assert assess_consistency(reaction, state_set).verdict == "fail"


@pytest.mark.parametrize("changed", [{"phase": "solid"}, {"structure": "other"}])
def test_state_transfer_preserves_the_partner_physical_identity(changed: dict) -> None:
    upper = candidate_state({"Ne": 1}, 0, "resolved", label="upper")
    lower = candidate_state({"Ne": 1}, 0)
    partner = candidate_state({"H": 2}, 0)
    changed_partner = candidate_state({"H": 2}, 0, **changed)
    state_set = CandidateSet(
        {state.id: state for state in (upper, lower, partner, changed_partner)}
    )
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(changed_partner.id))
    )
    assert assess_consistency(reaction, state_set).verdict == "fail"


def test_vibrational_relaxation_requires_a_changing_vibrational_donor() -> None:
    excited = candidate_state({"Ne": 1}, 0, "electronic")
    atom = candidate_state({"Ne": 1}, 0)
    vibration = candidate_state({"H": 2}, 0, "vibrational", label="v1")
    molecule = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (excited, atom, vibration, molecule)})
    spectator = combination_channel(
        "v_t_relaxation",
        (Term(excited.id), Term(vibration.id)),
        (Term(atom.id), Term(vibration.id)),
    )
    donor = combination_channel(
        "v_t_relaxation",
        (Term(excited.id), Term(vibration.id)),
        (Term(excited.id), Term(molecule.id)),
    )
    assert assess_consistency(spectator, state_set).verdict == "fail"
    assert assess_consistency(donor, state_set).verdict == "pass"
    fractional = combination_channel(
        "v_t_relaxation",
        (Term(excited.id, 0.5), Term(vibration.id, 1.5)),
        (Term(excited.id, 0.5), Term(molecule.id, 1.5)),
    )
    assert assess_consistency(fractional, state_set).verdict == "fail"


@pytest.mark.parametrize("direction", [-1, 1])
def test_finite_vibration_relaxation_reuses_the_generic_signed_gap(direction: int) -> None:
    # IUPAC V06615 requires loss of vibrational excitation, whereas an
    # undirected level-transfer name is compatible with either endpoint ordering.
    low = candidate_state({"C": 1, "O": 1}, 0, "vibrational", label="v1", resolution="resolved")
    high = candidate_state(low.composition, 0, "vibrational", label="v2", resolution="resolved")
    ar = candidate_state({"Ar": 1}, 0)
    initial, final = (high, low) if direction < 0 else (low, high)
    reactants, products = (Term(ar.id), Term(initial.id)), (Term(final.id), Term(ar.id))
    named = combination_channel("v_t_relaxation", reactants, products)
    generic = combination_channel("level_transfer", reactants, products)
    state_set = CandidateSet(
        {state.id: state for state in (low, high, ar)},
        {reaction.id: reaction for reaction in (named, generic)},
    )
    unconditioned = assess_consistency(named, state_set)
    assert unconditioned.verdict == "unknown"
    assert {need.quantity for need in unconditioned.requirements} == {"internal_level_gap"}
    relation = combination_channel("level_transfer", (Term(low.id),), (Term(high.id),))
    spectrum = ReactionRecord(
        "synthetic vibrational gap",
        relation.equation_key,
        relation.family,
        relation.process,
        (low, high),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": Property(
                0.25,
                "eV",
                tier="reviewed",
                definition="products_minus_reactants",
                review_scope=("delta_e_eV",),
            )
        },
    )
    evidence = EvidenceCatalog(reaction_records=(spectrum,))
    conditions = Conditions(collision_energy_eV=0.5, collision_energy_frame="com")
    evaluation = evaluate(state_set, evidence, conditions)
    expected = "pass" if direction < 0 else "fail"
    assert evaluation.reaction_assessments[named.id]["consistency"].verdict == expected
    assert evaluation.reaction_assessments[generic.id]["consistency"].verdict == "pass"
    for reaction in (named, generic):
        calculated = evaluation.thermochemical_calculations[reaction.id]
        assert calculated["level_gap_1_eV"].value == direction * 0.25
        assert evaluation.reaction_assessments[reaction.id]["energy"].verdict == "pass"

    without_budget = evaluate(state_set, evidence, conditions, layers=())
    claims = without_budget.reaction_assessments[named.id]
    assert claims["consistency"] == evaluation.reaction_assessments[named.id]["consistency"]
    assert set(claims) == {"consistency", "conservation"}
    gap = without_budget.thermochemical_calculations[named.id]["level_gap_1_eV"]
    assert gap.value == direction * 0.25
    assert gap.dependencies == (DataRequest(named.id, "state_energy_difference_eV"),)
    assert set(without_budget.thermochemical_calculations[named.id]) == {
        "level_gap_1_eV",
        "state_energy_difference_eV",
    }
    assert not without_budget.thermochemical_calculations[generic.id]


def combination_channel(
    process: str,
    reactants: tuple[Term, ...],
    products: tuple[Term, ...],
    family: str = "neutral",
    **options,
) -> ReactionCandidate:
    reaction = ReactionCandidate(
        "", reactants, products, family, process, "test", "test", 1, **options
    )
    return replace(reaction, id=reaction_id(reaction.key))


@pytest.fixture(scope="module")
def oxygen_states() -> CandidateSet:
    # Generic physical identities, independent of Registry and generation rules.
    states = [candidate_state({"O": count}, charge) for count in (1, 2, 3) for charge in (0, 1)]
    return CandidateSet({state.id: state for state in (*states, electron_state())})


@pytest.mark.parametrize("charge", [0, 1])
def test_unimolecular_dissociation_has_a_non_electron_pattern(
    oxygen_states: CandidateSet, charge: int
) -> None:
    # IUPAC D01801: one entity separates into two or more; M03989 alone
    # cannot attest an elementary step or the activation that preceded it.
    suffix = "+" if charge else ""
    reaction = combination_channel(
        "dissociation",
        (Term(f"O3{suffix}@ground"),),
        (Term(f"O2{suffix}@ground"), Term("O@ground")),
        "ion" if charge else "unimolecular",
    )
    result = assess_consistency(reaction, oxygen_states)
    assert result.verdict == "pass"
    assert "physical occurrence is undetermined" in result.message
    assert "activation mechanism" in result.message


def test_same_fragments_have_a_distinct_electron_induced_pattern(
    oxygen_states: CandidateSet,
) -> None:
    reaction = combination_channel(
        "dissociation",
        (Term("e"), Term("O3@ground")),
        (Term("e"), Term("O2@ground"), Term("O@ground")),
        "electron",
    )
    assert assess_consistency(reaction, oxygen_states).verdict == "pass"
    mislabeled = replace(reaction, family="neutral")
    result = assess_consistency(mislabeled, oxygen_states)
    assert result.verdict == "fail"


@pytest.mark.parametrize("charge", [0, 1])
def test_two_particle_association_does_not_prove_stabilization(
    oxygen_states: CandidateSet, charge: int
) -> None:
    # IUPAC 08184 uses A + B -> AB; the equation is not a rate law review.
    suffix = "+" if charge else ""
    reaction = combination_channel(
        "association",
        (Term(f"O2{suffix}@ground"), Term("O@ground")),
        (Term(f"O3{suffix}@ground"),),
        "ion" if charge else "neutral",
    )
    result = assess_consistency(reaction, oxygen_states)
    assert result.verdict == "pass"
    assert "energy stabilization is unspecified" in result.message


def test_association_self_collision_counts_stoichiometry(oxygen_states: CandidateSet) -> None:
    reaction = combination_channel("association", (Term("O@ground", 2),), (Term("O2@ground"),))
    assert assess_consistency(reaction, oxygen_states).verdict == "pass"


@pytest.mark.parametrize(
    ("process", "reactants", "products"),
    [
        ("dissociation", (Term("O2@ground"),), (Term("O2@ground"),)),
        ("association", (Term("O2@ground"),), (Term("O2@ground"),)),
        (
            "association",
            (Term("O2@ground"), Term("O@ground")),
            (Term("O2@ground"), Term("O@ground")),
        ),
        # Existing reactive scattering must not be relaxed to absorb association.
        ("reactive_scattering", (Term("O2@ground"), Term("O@ground")), (Term("O3@ground"),)),
    ],
)
def test_defined_pattern_contradictions_remain_fail(
    oxygen_states: CandidateSet,
    process: str,
    reactants: tuple[Term, ...],
    products: tuple[Term, ...],
) -> None:
    result = assess_consistency(combination_channel(process, reactants, products), oxygen_states)
    assert result.verdict == "fail"
    assert not result.requirements


@pytest.mark.parametrize(
    ("family", "process", "reactants", "products"),
    [
        ("photon", "dissociation", (Term("O3@ground"),), (Term("O2@ground"), Term("O@ground"))),
        (
            "neutral",
            "photon_induced_dissociation",
            (Term("O3@ground"),),
            (Term("O2@ground"), Term("O@ground")),
        ),
        # Two parents do not reveal the inducing mechanism of generic dissociation.
        ("neutral", "dissociation", (Term("O2@ground", 2),), (Term("O@ground", 4),)),
        ("neutral", "association", (Term("O@ground", 3),), (Term("O3@ground"),)),
        # Ionization has a defined electron pattern, but this surface/neutral
        # inducing mechanism is not supplied merely by using that process name.
        ("neutral", "ionization", (Term("O3@ground"),), (Term("O3+@ground"), Term("e"))),
        ("surface", "surface_new_process", (Term("O2@ground"),), (Term("O2@ground"),)),
    ],
)
def test_unsupported_inducing_scope_is_unknown(
    oxygen_states: CandidateSet,
    family: str,
    process: str,
    reactants: tuple[Term, ...],
    products: tuple[Term, ...],
) -> None:
    reaction = combination_channel(
        process, reactants, products, family, **({"surface": "wall"} if family == "surface" else {})
    )
    result = assess_consistency(reaction, oxygen_states)
    assert result.verdict == "unknown"
    assert {need.responsibility for need in result.requirements} == {"external_models"}


@pytest.mark.parametrize("process", ["association", "dissociation"])
def test_combination_patterns_are_independent_of_term_and_state_order(
    oxygen_states: CandidateSet, process: str
) -> None:
    first, second = (Term("O2@ground"), Term("O@ground")), (Term("O3@ground"),)
    for reverse_states in (False, True):
        indexed = (
            CandidateSet(dict(reversed(list(oxygen_states.states.items()))))
            if reverse_states
            else oxygen_states
        )
        for terms in permutations(first):
            left, right = (terms, second) if process == "association" else (second, terms)
            result = assess_consistency(combination_channel(process, left, right), indexed)
            assert result.verdict == "pass"
