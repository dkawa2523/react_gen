"""Patterns have family/participant scope; missing support is not a denial."""

from dataclasses import replace
from itertools import permutations

import pytest
from quantity_helpers import calculation_payloads, consistency_claim, quantity_payload

from reactgen.assessment import evaluate
from reactgen.balance import conservation
from reactgen.case import Conditions, RequestedReaction
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import CandidateSet, ReactionCandidate, Term, reaction_id
from reactgen.process import (
    CollisionRoles,
    checked_balance,
    equation_assessment,
    internal_state_preserving_pairs,
)
from reactgen.quantities import resolve
from reactgen.records import Property, ReactionRecord, StateRecord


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
    result = consistency_claim(channel("new_process", (Term("e"), Term("Ar@ground"))), argon_states)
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
    assert consistency_claim(reaction, argon_states).verdict == "fail"


@pytest.mark.parametrize(
    "products",
    [
        (Term("e"), Term("Ar@ground", 2)),
        (Term("Ar@ground"),),
    ],
)
def test_unknown_process_cannot_hide_balance_violation(argon_states, products) -> None:
    result = consistency_claim(channel("new_process", products), argon_states)
    assert result.verdict == "fail"
    assert not result.requirements


@pytest.mark.parametrize(
    "process", ["ionization", "attachment", "dissociation", "penning_ionization", "quenching"]
)
def test_defined_process_mismatch_is_not_missing_support(argon_states, process) -> None:
    result = consistency_claim(channel(process, (Term("e"), Term("Ar@ground"))), argon_states)
    assert result.verdict == "fail"
    assert not result.requirements


def test_missing_reference_precedes_unsupported_process(argon_states) -> None:
    result = consistency_claim(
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
    assert consistency_claim(reaction, state_set).verdict == verdict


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
    assert consistency_claim(reaction, state_set).verdict == verdict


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
    result, _ = equation_assessment(
        reaction, argon_states.states, checked_balance(reaction, argon_states.states)
    )
    assert result.verdict == "fail"
    assert not result.requirements


@pytest.mark.parametrize("scope", ["level", "hypothesis"])
def test_quenching_to_a_non_ground_target_requires_its_signed_level_gap(scope: str) -> None:
    upper = candidate_state({"Ne": 1}, 0, "electronic", label="upper", scope="level")
    lower = candidate_state({"Ne": 1}, 0, "electronic", label="lower", scope=scope)
    partner = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (upper, lower, partner)})
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(partner.id))
    )
    result = consistency_claim(reaction, state_set)
    assert result.verdict == "unknown"
    assert "process equation pattern" in result.basis
    if scope == "hypothesis":
        assert any(
            need.responsibility == "identity" and need.target == lower.id
            for need in result.requirements
        )
    else:
        assert any(
            need.data_request == DataRequest(reaction.id, "level_gap_1_eV")
            for need in result.requirements
        )


def test_state_transfer_does_not_treat_a_phase_change_as_ground_state_quenching() -> None:
    upper = candidate_state({"Ne": 1}, 0, "electronic", label="upper", scope="level")
    lower = candidate_state({"Ne": 1}, 0, phase="solid")
    partner = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (upper, lower, partner)})
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(partner.id))
    )
    assert consistency_claim(reaction, state_set).verdict == "fail"


@pytest.mark.parametrize("changed", [{"phase": "solid"}, {"structure": "other"}])
def test_state_transfer_preserves_the_partner_physical_identity(changed: dict) -> None:
    upper = candidate_state({"Ne": 1}, 0, "electronic", label="upper", scope="level")
    lower = candidate_state({"Ne": 1}, 0)
    partner = candidate_state({"H": 2}, 0)
    changed_partner = candidate_state({"H": 2}, 0, **changed)
    state_set = CandidateSet(
        {state.id: state for state in (upper, lower, partner, changed_partner)}
    )
    reaction = combination_channel(
        "quenching", (Term(upper.id), Term(partner.id)), (Term(lower.id), Term(changed_partner.id))
    )
    assert consistency_claim(reaction, state_set).verdict == "fail"


@pytest.mark.parametrize(
    ("kind", "label", "process"),
    [("vibrational", "v1", "v_t_relaxation"), ("rotational", "J1", "r_t_relaxation")],
)
def test_internal_relaxation_requires_a_changing_donor_in_its_manifold(
    kind: str, label: str, process: str
) -> None:
    excited = candidate_state({"Ne": 1}, 0, "electronic")
    atom = candidate_state({"Ne": 1}, 0)
    internal = candidate_state({"H": 2}, 0, kind, label=label)
    molecule = candidate_state({"H": 2}, 0)
    state_set = CandidateSet({state.id: state for state in (excited, atom, internal, molecule)})
    spectator = combination_channel(
        process,
        (Term(excited.id), Term(internal.id)),
        (Term(atom.id), Term(internal.id)),
    )
    donor = combination_channel(
        process,
        (Term(excited.id), Term(internal.id)),
        (Term(excited.id), Term(molecule.id)),
    )
    assert consistency_claim(spectator, state_set).verdict == "fail"
    assert consistency_claim(donor, state_set).verdict == "pass"
    fractional = combination_channel(
        process,
        (Term(excited.id, 0.5), Term(internal.id, 1.5)),
        (Term(excited.id, 0.5), Term(molecule.id, 1.5)),
    )
    assert consistency_claim(fractional, state_set).verdict == "fail"


@pytest.mark.parametrize(
    ("initial", "final", "process", "expected"),
    [
        ("v=2, J=3", "v=1, J=3", "v_t_relaxation", "pass"),
        ("v=1, J=3", "v=1, J=2", "r_t_relaxation", "pass"),
        (
            "X(2Pi), v=1, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "X(2Pi), v=0, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "v_t_relaxation",
            "pass",
        ),
        (
            "X(2Pi), v=1, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "X(2Pi), v=1, J=1/2, e, +, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "r_t_relaxation",
            "pass",
        ),
        (
            "X(2Sigma+), v=1, J=3/2, e, -, hundb:Fi=1, hundb:N=1",
            "X(2Sigma+), v=0, J=3/2, e, -, hundb:Fi=1, hundb:N=1",
            "v_t_relaxation",
            "pass",
        ),
        (
            "X(2Sigma+), v=1, J=5/2, e, +, hundb:Fi=1, hundb:N=2",
            "X(2Sigma+), v=1, J=3/2, e, -, hundb:Fi=1, hundb:N=1",
            "r_t_relaxation",
            "pass",
        ),
        (
            "X(2Pi), v=1, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=1/2, hunda:Omega=3/2",
            "X(2Pi), v=0, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "v_t_relaxation",
            "fail",
        ),
        (
            "X(2Pi), v=1, J=3/2, f, +, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "X(2Pi), v=0, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "v_t_relaxation",
            "unknown",
        ),
        (
            "X(2Pi), v=1, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2",
            "X(2Pi), v=0, J=3/2, e, -, hunda:Lambda=1, hunda:Sigma=-1/2, hunda:Omega=1/2",
            "v_t_relaxation",
            "unknown",
        ),
    ],
)
def test_resolved_diatomic_relaxation_preserves_other_quantum_axes(
    initial, final, process, expected
):
    # These canonical state labels retain the electronic component and both
    # kinds of parity; v/J alone must not conceal another changing axis.
    upper = candidate_state({"N": 1, "O": 1}, 0, "rovibronic", label=initial, scope="level")
    lower = candidate_state(upper.composition, 0, "rovibronic", label=final, scope="level")
    ar = candidate_state({"Ar": 1}, 0)
    named = combination_channel(
        process, (Term(upper.id), Term(ar.id)), (Term(lower.id), Term(ar.id))
    )
    state_set = CandidateSet({state.id: state for state in (upper, lower, ar)}, {named.id: named})
    source = ReactionRecord(
        "resolved event energy",
        named.equation_key,
        named.family,
        named.process,
        (upper, lower, ar),
        energy_properties={
            "delta_e_eV": Property(
                -0.25,
                "eV",
                tier="reviewed",
                definition="products_minus_reactants",
                review_scope=("delta_e_eV",),
            )
        },
        candidate_scope="reference_only",
    )
    evaluation = evaluate(
        state_set,
        EvidenceCatalog(reaction_records=(source,)),
        Conditions(collision_energy_eV=0, collision_energy_frame="com"),
    )
    assert evaluation.reaction_assessments[named.id]["consistency"].verdict == expected


@pytest.mark.parametrize("direction", [-1, 1])
@pytest.mark.parametrize(
    ("kind", "labels", "process"),
    [
        ("vibrational", ("v1", "v2"), "v_t_relaxation"),
        ("rotational", ("J1", "J2"), "r_t_relaxation"),
    ],
)
def test_finite_internal_relaxation_reuses_the_generic_signed_gap(
    direction: int, kind: str, labels: tuple[str, str], process: str
) -> None:
    # Relaxation requires loss of the declared internal excitation; an
    # undirected level transfer is compatible with either endpoint ordering.
    low = candidate_state({"C": 1, "O": 1}, 0, kind, label=labels[0], scope="level")
    high = candidate_state(low.composition, 0, kind, label=labels[1], scope="level")
    ar = candidate_state({"Ar": 1}, 0)
    initial, final = (high, low) if direction < 0 else (low, high)
    reactants, products = (Term(ar.id), Term(initial.id)), (Term(final.id), Term(ar.id))
    named = combination_channel(process, reactants, products)
    generic = combination_channel("level_transfer", reactants, products)
    state_set = CandidateSet(
        {state.id: state for state in (low, high, ar)},
        {reaction.id: reaction for reaction in (named, generic)},
    )
    unconditioned = consistency_claim(named, state_set)
    assert unconditioned.verdict == "unknown"
    assert any(
        need.data_request == DataRequest(named.id, "state_energy_difference_eV")
        for need in unconditioned.requirements
    )
    relation = combination_channel("level_transfer", (Term(low.id),), (Term(high.id),))
    spectrum = ReactionRecord(
        "synthetic internal gap",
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
        calculated = calculation_payloads(evaluation, reaction.id)
        assert calculated["level_gap_1_eV"].value == direction * 0.25
        assert evaluation.reaction_assessments[reaction.id]["energy"].verdict == "pass"

    without_budget = evaluate(state_set, evidence, conditions, layers=())
    claims = without_budget.reaction_assessments[named.id]
    assert claims["consistency"] == evaluation.reaction_assessments[named.id]["consistency"]
    assert set(claims) == {"consistency", "conservation"}
    gap = quantity_payload(without_budget, named.id, "level_gap_1_eV")
    assert gap.value == direction * 0.25
    assert gap.dependencies == (
        DataRequest(
            named.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        ),
    )
    assert set(calculation_payloads(without_budget, named.id)) == {
        "level_gap_1_eV",
    }
    assert (
        DataRequest(
            named.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        ).key
        in without_budget.quantity_results
    )
    assert not calculation_payloads(without_budget, generic.id)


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


@pytest.mark.parametrize(
    ("kind", "scope", "label"),
    [
        ("ground", "term", ""),
        ("electronic", "group", "unresolved manifold"),
        ("unspecified", "hypothesis", ""),
        ("rovibronic", "level", "v=0,J=1"),
        ("vibrational", "level", "v=1"),
    ],
)
@pytest.mark.parametrize("family", ["neutral", "electron"])
def test_unchanged_coarse_internal_domains_do_not_prove_no_level_transfer(
    kind, scope, label, family
):
    molecule = candidate_state({"C": 1, "O": 1}, 0, kind, scope=scope, label=label)
    partner = electron_state() if family == "electron" else candidate_state({"He": 1}, 0)
    states = CandidateSet({state.id: state for state in (molecule, partner)})
    terms = (Term(molecule.id), Term(partner.id))
    reaction = combination_channel("level_transfer", terms, terms, family=family)
    assert consistency_claim(reaction, states).verdict == "unknown"


@pytest.mark.parametrize(
    ("equation", "process", "expected"),
    [
        ("CO + N2 -> CO + N2", "elastic", ("CO@ground", "N2@ground")),
        ("2 CO -> 2 CO", "elastic", ("CO@ground", "CO@ground")),
        (
            "CO2 + N2 -> CO + O + N2",
            "collision_induced_dissociation",
            ("N2@ground",),
        ),
        ("O2- + N2 -> O2 + N2 + e", "collisional_detachment", ("N2@ground",)),
        ("CO + N2 -> CO + N2", "level_transfer", ()),
        ("H3+ + NH3 -> H2 + NH4+", "net_group_transfer", ()),
    ],
)
def test_internal_holding_is_a_process_premise_not_stoichiometric_cancellation(
    equation, process, expected
):
    requested = RequestedReaction(equation, process)
    states = {state.id: state for state in requested.states}
    reaction = requested.candidate
    claim, match = equation_assessment(reaction, states, checked_balance(reaction, states))
    assert claim.verdict == ("unknown" if process == "level_transfer" else "pass")
    assert internal_state_preserving_pairs(reaction, states, match) == tuple(
        (state, state) for state in expected
    )


def test_internal_holding_of_an_ionization_collider_requires_its_explicit_role():
    requested = RequestedReaction("He + CO -> He+ + CO + e", "collision_ionization")
    states = {state.id: state for state in requested.states}
    reaction = requested.candidate
    claim, match = equation_assessment(reaction, states, checked_balance(reaction, states))
    assert claim.verdict == "pass"
    assert internal_state_preserving_pairs(reaction, states, match) == ()
    mapped = replace(
        reaction,
        transformation={
            "kind": "collision_ionization",
            "parent": "He@ground",
            "product": "He+@ground",
            "collider": "CO@ground",
            "collider_product": "CO@ground",
        },
    )
    claim, match = equation_assessment(mapped, states, checked_balance(mapped, states))
    assert claim.verdict == "pass"
    assert internal_state_preserving_pairs(mapped, states, match) == (("CO@ground", "CO@ground"),)


def test_unresolved_fragment_graph_preserves_its_independently_matched_collider(monkeypatch):
    requested = RequestedReaction("CO2 + N2 -> CO + O + N2", "collision_induced_dissociation")
    states = {state.id: state for state in requested.states}
    mapped = replace(
        requested.candidate,
        transformation={
            "kind": "graph_edit",
            "parent": "CO2@ground",
            "fragments": ["CO@ground", "O@ground"],
            "collider": "N2@ground",
            "collider_product": "N2@ground",
        },
    )
    graph_calls = []

    def unavailable_graph(*args, **kwargs):
        graph_calls.append(args)
        return None

    monkeypatch.setattr("reactgen.fragmentation.validate_graph_transformation", unavailable_graph)
    claim, match = equation_assessment(mapped, states, checked_balance(mapped, states))
    assert claim.verdict == "unknown"
    assert match.pattern is None
    assert len(graph_calls) == 1
    assert internal_state_preserving_pairs(mapped, states, match) == (("N2@ground", "N2@ground"),)
    assert len(graph_calls) == 1

    three_body = replace(mapped, third_body="M")
    claim, match = equation_assessment(three_body, states, checked_balance(three_body, states))
    assert claim.verdict == "unknown"
    assert match.pattern is None
    assert internal_state_preserving_pairs(three_body, states, match) == ()

    contradicted = replace(
        mapped, transformation=mapped.transformation | {"collider_product": "CO@ground"}
    )
    claim, match = equation_assessment(contradicted, states, checked_balance(contradicted, states))
    assert claim.verdict == "fail"
    assert internal_state_preserving_pairs(contradicted, states, match) == ()


@pytest.mark.parametrize(
    "roles",
    [
        ("valid",),
        ("valid", "invalid"),
        ("invalid", "valid"),
        ("invalid",),
        ("valid", "invalid_group"),
        ("invalid_group", "valid"),
        ("invalid_group",),
        ("valid", "unresolved"),
        ("unresolved", "valid"),
    ],
)
def test_only_applicable_roles_constrain_the_proved_internal_holding_and_energy(roles):
    requested = RequestedReaction("He + CO -> He+ + CO + e", "collision_ionization")
    states = {state.id: state for state in requested.states}
    declarations = {
        "valid": {
            "kind": "collision_ionization",
            "parent": "He@ground",
            "product": "He+@ground",
            "collider": "CO@ground",
            "collider_product": "CO@ground",
        },
        "invalid": {
            "kind": "collision_ionization",
            "parent": "CO@ground",
            "product": "He+@ground",
            "collider": "He@ground",
            "collider_product": "CO@ground",
        },
        "invalid_group": {
            "kind": "group_transfer",
            "donor": "He@ground",
            "acceptor": "CO@ground",
            "donor_product": "He+@ground",
            "acceptor_product": "CO@ground",
            "group": {"He": 1},
            "group_charge": 0,
        },
        "unresolved": {"kind": "notes"},
    }
    witnesses = [declarations[role] for role in roles]
    transformation = (
        witnesses[0] if len(witnesses) == 1 else {"kind": "alternatives", "alternatives": witnesses}
    )
    reaction = replace(requested.candidate, transformation=transformation)
    candidates = CandidateSet(states, {reaction.id: reaction})
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                "synthetic helium ionization",
                states["He@ground"],
                properties={
                    "ionization_energy_eV": Property(
                        1, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
                    )
                },
            ),
        )
    )
    conditions = Conditions(collision_energy_eV=2, collision_energy_frame="com")
    evaluation = evaluate(candidates, catalog, conditions, layers=("energy",))
    actual = resolve(
        DataRequest(
            reaction.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        ),
        candidates=candidates,
        catalog=catalog,
        evaluation=evaluation,
        conditions=conditions,
    ).document()
    claims = evaluation.reaction_assessments[reaction.id]
    if "valid" in roles:
        assert claims["consistency"].verdict == "pass"
    else:
        assert claims["consistency"].verdict == "fail"
    if "valid" in roles and "unresolved" not in roles:
        assert (actual["status"], actual["value"]) == ("available", 1)
        assert claims["energy"].verdict == "pass"
    else:
        assert actual["value"] is None
        assert claims["energy"].verdict == "unknown"


def test_internal_holding_must_be_common_to_alternative_ionization_roles():
    requested = RequestedReaction("Ar@upper + Ar@lower -> Ar+ + Ar@upper + e", "ionization")
    states = {state.id: state for state in requested.states}
    declarations = [
        {
            "kind": "collision_ionization",
            "parent": target,
            "product": "Ar+@ground",
            "collider": collider,
            "collider_product": "Ar@upper",
        }
        for target, collider in (("Ar@lower", "Ar@upper"), ("Ar@upper", "Ar@lower"))
    ]
    for declared, expected in zip(declarations, [(("Ar@upper", "Ar@upper"),), ()], strict=True):
        reaction = replace(requested.candidate, transformation=declared)
        claim, match = equation_assessment(reaction, states, checked_balance(reaction, states))
        assert claim.verdict == "pass"
        assert internal_state_preserving_pairs(reaction, states, match) == expected
    reaction = replace(
        requested.candidate,
        transformation={"kind": "alternatives", "alternatives": declarations},
    )
    claim, match = equation_assessment(reaction, states, checked_balance(reaction, states))
    assert claim.verdict == "pass"
    assert internal_state_preserving_pairs(reaction, states, match) == ()


def test_explicit_level_roles_preserve_the_collider_without_fixing_its_internal_point():
    requested = RequestedReaction("Ar@upper + CO -> Ar@lower + CO", "level_transfer")
    states = {state.id: state for state in requested.states}
    mapped = replace(
        requested.candidate,
        transformation={
            "kind": "level_transition",
            "initial": "Ar@upper",
            "final": "Ar@lower",
            "collider": "CO@ground",
        },
    )
    claim, match = equation_assessment(mapped, states, checked_balance(mapped, states))
    assert claim.verdict == "pass"
    assert states["CO@ground"].state.scope == "term"
    assert internal_state_preserving_pairs(mapped, states, match) == (("CO@ground", "CO@ground"),)
    undeclared = replace(mapped, transformation={})
    claim, match = equation_assessment(undeclared, states, checked_balance(undeclared, states))
    assert claim.verdict == "pass"
    assert internal_state_preserving_pairs(undeclared, states, match) == ()


def test_identical_particles_need_roles_to_distinguish_a_swap_of_different_levels():
    upper, lower = (
        candidate_state({"Ar": 1}, 0, "electronic", scope="level", label=label)
        for label in ("upper", "lower")
    )
    states = CandidateSet({state.id: state for state in (upper, lower)})
    terms = (Term(upper.id), Term(lower.id))
    reaction = combination_channel("level_transfer", terms, terms)
    assert consistency_claim(reaction, states).verdict == "unknown"
    mapped = replace(
        reaction,
        transformation={
            "kind": "two_level_transition",
            "initial": [upper.id, lower.id],
            "final": [lower.id, upper.id],
        },
    )
    assert consistency_claim(mapped, states).verdict == "pass"
    _, match = equation_assessment(mapped, states.states, checked_balance(mapped, states.states))
    assert internal_state_preserving_pairs(mapped, states.states, match) == ()


@pytest.mark.parametrize("family", ["neutral", "electron"])
def test_identical_complete_atomic_points_cannot_hide_a_level_change_in_any_role(family):
    atom = candidate_state({"Ar": 1}, 0)
    electron = electron_state()
    states = CandidateSet({state.id: state for state in (atom, electron)})
    terms = (Term(atom.id), Term(electron.id)) if family == "electron" else (Term(atom.id, 2),)
    reaction = combination_channel("level_transfer", terms, terms, family=family)
    assert consistency_claim(reaction, states).verdict == "fail"


def test_an_unnamed_atomic_electronic_state_is_not_a_proved_fixed_point():
    atom = candidate_state({"Ar": 1}, 0, "electronic", scope="level")
    partner = candidate_state({"He": 1}, 0)
    states = CandidateSet({state.id: state for state in (atom, partner)})
    terms = (Term(atom.id), Term(partner.id))
    reaction = combination_channel("level_transfer", terms, terms)
    assert consistency_claim(reaction, states).verdict == "unknown"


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
        "ion" if charge else "neutral",
    )
    result = consistency_claim(reaction, oxygen_states)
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
    assert consistency_claim(reaction, oxygen_states).verdict == "pass"
    mislabeled = replace(reaction, family="neutral")
    result = consistency_claim(mislabeled, oxygen_states)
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
    result = consistency_claim(reaction, oxygen_states)
    assert result.verdict == "pass"
    assert "energy stabilization is unspecified" in result.message


def test_association_self_collision_counts_stoichiometry(oxygen_states: CandidateSet) -> None:
    reaction = combination_channel("association", (Term("O@ground", 2),), (Term("O2@ground"),))
    assert consistency_claim(reaction, oxygen_states).verdict == "pass"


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
    result = consistency_claim(combination_channel(process, reactants, products), oxygen_states)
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
    result = consistency_claim(reaction, oxygen_states)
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
            result = consistency_claim(combination_channel(process, left, right), indexed)
            assert result.verdict == "pass"
