"""Inventory invariants, explicit supplies and finite shared generation."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import consistency_claim, expand_case, saved_quantities

from reactgen.balance import conservation
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import (
    candidate_state,
    composition_partitions,
    electron_state,
    parse_state_id,
)
from reactgen.cli import main
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog, snapshot_state
from reactgen.export import document, read, write
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.pathway import checked_pathway_query
from reactgen.pipeline import analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import FormationReference, Property, ReactionRecord, StateRecord
from reactgen.structure import (
    StructureUnavailable,
    bind_structure,
    fragment_edits,
    internal_state_change,
    pair_edits,
    state_domains_overlap,
    structure_key,
    validate_graph_transformation,
)

SMALL = Limits(max_depth=2, max_species=90, max_reactions=600, max_candidate_trials=3000)
CO_LEVEL = "X(1Sigma+), v=0, J=1, e, -, hunda:Lambda=0, hunda:Sigma=0, hunda:Omega=0"


@pytest.mark.parametrize(
    ("initial_label", "final_label"),
    [
        ("v=0,J=1", "v=0, J=1"),
        ("v=0,J=2/2", "v=0,J=1"),
        (CO_LEVEL, CO_LEVEL.replace(", J=1", ",J=2/2")),
    ],
)
def test_equivalent_complete_quantum_labels_are_not_a_saved_level_transfer(
    tmp_path, initial_label, final_label
):
    initial, final = (
        candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label=label, scope="level")
        for label in (initial_label, final_label)
    )
    # Canonical quantum grammar may already normalize the declared spellings.
    assert initial_label != final_label
    assert state_domains_overlap(initial, final)
    assert not internal_state_change(initial, final)
    declared = {"original_state": final.id, "original_label": final_label}
    record = StateRecord("original-quantum-declaration", final, source_declaration=declared)
    request = RequestedReaction(f"{initial.id} + He -> {final.id} + He", "level_transfer")
    case = Case(
        "quantum spelling",
        ("CO", "He"),
        supplies=(initial.id,),
        reactions=(request,),
        screening=Screening(
            families=("neutral",), processes=("level_transfer",), layers=("state",)
        ),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    result = analyze(case, EvidenceCatalog(state_records=(record,)))
    reaction_id = result.bind_request(
        DataRequest(request.candidate.id, "state_energy_difference_eV")
    ).target
    assert result.evaluation.reaction_assessments[reaction_id]["consistency"].verdict == "fail"
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
    states = {state["id"]: state for state in saved["states"]}
    initial_target, final_target = (
        result.bind_request(DataRequest(state.id, "mass_amu")).target for state in (initial, final)
    )
    assert {initial_target, final_target} <= states.keys()
    assert any(
        original["source_declaration"] == declared
        for original in states[final_target]["evidence"]["records"]
    )


def test_known_quantum_alternatives_do_not_generate_a_transition_between_spellings():
    initial, equivalent, different = (
        candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label=label, scope="level")
        for label in ("v=0,J=1", "v=0, J=2/2", "v=0, J=2")
    )
    generated = expand_case(
        Case(
            "generation",
            ("CO",),
            limits=Limits(max_depth=1, max_atoms=2),
            supplies=("e", initial.id),
            screening=Screening(families=("electron",), processes=("level_transfer",)),
        ),
        known_states=(equivalent, different),
    )
    transfers = {
        (
            tuple(term.species for term in reaction.reactants),
            tuple(term.species for term in reaction.products),
        )
        for reaction in generated.reactions.values()
    }
    assert not any(initial.id in left and equivalent.id in right for left, right in transfers)
    assert any(initial.id in left and different.id in right for left, right in transfers)


@pytest.mark.parametrize(
    "change",
    [
        {"label": CO_LEVEL.replace("X(1Sigma+)", "x(1Sigma+)")},
        {"label": CO_LEVEL.replace("v=0", "v=1")},
        {"label": CO_LEVEL.replace("J=1", "J=2")},
        {"label": CO_LEVEL.replace(", e,", ", f,")},
        {"label": CO_LEVEL.replace(", -,", ", +,")},
        {"label": CO_LEVEL.replace("hunda:Sigma=0", "hunda:Sigma=1")},
        {"phase": "solid"},
        {"charge": 1},
        {"scope": "group"},
        {"label": "v=0,J="},
        {"structure": "smiles:[13C-]#[16O+]"},
    ],
)
def test_quantum_domain_comparison_preserves_other_physical_axes(change):
    settings = {
        "composition": {"C": 1, "O": 1},
        "charge": 0,
        "kind": "rovibronic",
        "label": CO_LEVEL,
        "scope": "level",
        "structure": "smiles:[12C-]#[16O+]",
    }
    first = candidate_state(**settings)
    second = candidate_state(**(settings | change))
    assert not state_domains_overlap(first, second)


def test_complete_quantum_identity_is_not_changed_by_its_excitation_description():
    first = candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label=CO_LEVEL, scope="level")
    rotational = candidate_state({"C": 1, "O": 1}, 0, "rotational", label=CO_LEVEL, scope="level")
    assert state_domains_overlap(first, rotational)
    assert not internal_state_change(first, rotational)


def test_quantum_domains_use_known_group_members_without_merging_incomplete_hypotheses():
    member = candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label="v=0,J=1", scope="level")
    equivalent = candidate_state(
        {"C": 1, "O": 1}, 0, "rovibronic", label="v=0, J=2/2", scope="level"
    )
    group = candidate_state({"C": 1, "O": 1}, 0, "electronic", label="known subset", scope="group")
    assert not state_domains_overlap(group, equivalent)
    assert state_domains_overlap(replace(group, members=(member.id,)), equivalent)
    assert state_domains_overlap(equivalent, replace(group, members=(member.id,)))
    incomplete = candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label="v=0,J=", scope="level")
    other = candidate_state({"C": 1, "O": 1}, 0, "rovibronic", label="v=0, J=", scope="level")
    assert not state_domains_overlap(incomplete, other)


def test_bare_and_explicit_quantum_ground_are_descriptions_not_a_level_transfer(tmp_path):
    full = candidate_state(
        {"C": 1, "O": 1},
        0,
        "ground",
        label=CO_LEVEL.replace("J=1", "J=0").replace(", -,", ", +,"),
        scope="level",
    )
    bare = parse_state_id("CO")
    assert state_domains_overlap(bare, full)
    assert not internal_state_change(bare, full)
    requested = RequestedReaction(f"CO + He -> {full.id} + He", "level_transfer")
    case = Case(
        "ground description",
        ("CO", "He"),
        reactions=(requested,),
        screening=Screening(
            families=("neutral",), processes=("level_transfer",), layers=("state",)
        ),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    result = analyze(case, EvidenceCatalog())
    assert result.evaluation.reaction_assessments[requested.candidate.id][
        "consistency"
    ].verdict == ("fail")
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
    assert {bare.id, full.id} <= {state["id"] for state in saved["states"]}


def test_registry_group_membership_does_not_supply_a_level_transition():
    group = candidate_state({"Ar": 1}, 0, "electronic", label="4s", scope="group").id
    member = "Ar@1s5"
    case = Case(
        "excitation domains",
        ("Ar",),
        supplies=("e", member),
        reactions=(RequestedReaction(f"e + {member} -> e + {group}", "level_transfer"),),
        limits=Limits(max_depth=2, max_atoms=1),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).resolve().parents[1] / "registry",))
    result = analyze(case, catalog)
    assert member in result.candidates.states[group].members
    requested = next(
        row for row in result.candidates.reactions.values() if row.origin == "requested"
    )
    assert result.evaluation.reaction_assessments[requested.id]["consistency"].verdict == "fail"
    level_changes = {
        (row.reactants, row.products)
        for row in result.candidates.reactions.values()
        if row.process == "level_transfer" and row.origin == "mechanical"
    }
    assert (requested.reactants, requested.products) not in level_changes
    assert (requested.products, requested.reactants) not in level_changes


@pytest.mark.parametrize("reverse_order", [False, True])
def test_conflicting_complete_group_definitions_are_not_joined_as_one_candidate(reverse_order):
    group = candidate_state({"Ar": 1}, 0, "electronic", label="4s", scope="group")
    records = tuple(
        StateRecord(
            identifier,
            group,
            members=(member,),
            tier="reviewed",
            status="reviewed",
            review_scope=("state_membership_complete",),
            candidate_scope="nominate",
        )
        for identifier, member in (("first scope", "Ar@1s5"), ("second scope", "Ar@1s2"))
    )
    catalog = EvidenceCatalog(state_records=records[::-1] if reverse_order else records)
    assert catalog.declared_states(nomination_only=True) == ()
    assert catalog.complete_group(group) is None
    assert catalog.state(group).match == "compatible"
    assert {record.id for record in catalog.state(group).records} == {"first scope", "second scope"}


def test_partial_membership_lists_do_not_claim_a_closed_group_definition():
    group = candidate_state({"Ar": 1}, 0, "electronic", label="4s", scope="group")
    records = (
        StateRecord("first list", group, members=("Ar@1s5",)),
        StateRecord("second list", group, members=("Ar@1s2",)),
    )
    for offered in (records, records[::-1]):
        catalog = EvidenceCatalog(state_records=offered)
        assert catalog.with_members(group).members == ("Ar@1s2", "Ar@1s5")
        assert catalog.complete_group(group) is None
        assert {record.id for record in catalog.state(group).records} == {
            "first list",
            "second list",
        }


@pytest.mark.parametrize("gases", [("Ar",), ("Ar", "O2"), ("Ar", "CF4"), ("BCl3", "NH3")])
def test_generated_equations_conserve_inventory_and_have_no_partial_registration(gases):
    generated = expand_case(Case("generation", gases, limits=SMALL))
    for reaction in generated.reactions.values():
        balance = conservation(reaction.reactants, reaction.products, generated.states)
        assert not balance.missing
        assert balance.elements_conserved
        assert balance.charge_conserved
        assert consistency_claim(reaction, generated).verdict != "fail", reaction


@pytest.mark.parametrize("written", ["argon", "Ar+", "O2(v=1)", "O0", "not-a-formula", 3])
def test_gas_shorthand_is_neutral_ground_formula(written):
    with pytest.raises(ValueError, match="neutral ground-state"):
        expand_case(Case("generation", (written,), limits=SMALL))


def test_explicit_supplies_share_the_input_and_save_boundaries():
    case = Case.from_document(
        {
            "gases": ["NH3"],
            "supplies": ["e", "H3+"],
            "conditions": {"collision_energy_eV": 2, "collision_energy_frame": "com"},
        }
    )
    assert case.supplies == ("H3+@ground", "e")
    assert case.conditions.collision_energy_frame == "com"
    assert Case.from_document(case.document()) == case
    generated = expand_case(Case("generation", case.gases, limits=SMALL, supplies=case.supplies))
    assert {state.id for state in generated.states.values() if "feed" in state.classes} == {
        "e",
        "H3+@ground",
        "H3N@ground",
    }


def test_unsupplied_electron_does_not_use_neutral_exploration_capacity():
    case = Case(
        "one neutral branch",
        ("Ar",),
        conditions=Conditions(
            collision_energy_eV=20,
            collision_energy_frame="com",
            projectile_state="e",
            target_state="Ar",
        ),
        limits=Limits(max_depth=1, max_species=1, max_reactions=1),
        screening=Screening(processes=("elastic",), layers=()),
    )
    saved = document(analyze(case, EvidenceCatalog()))
    assert saved["metadata"]["generation"]["complete"]
    assert saved["metadata"]["supply_state_ids"] == ["Ar@ground"]
    assert [row["id"] for row in saved["states"]] == ["Ar@ground"]
    (branch,) = saved["reactions"]
    assert branch["family"] == "neutral"
    assert saved["pathways"]["conditioned"]["reaction_layers"] == {branch["id"]: 1}


@pytest.mark.parametrize("max_depth", [1, 2])
def test_electron_expands_from_its_production_depth(max_depth):
    case = Case(
        "internally produced electron",
        ("Ar",),
        limits=Limits(max_atoms=1, max_depth=max_depth),
        screening=Screening(
            processes=("neutral:collision_ionization", "electron:elastic"), layers=()
        ),
    )
    saved = document(analyze(case, EvidenceCatalog()))
    assert saved["metadata"]["supply_state_ids"] == ["Ar@ground"]
    electron = next(row for row in saved["states"] if row["id"] == "e")
    assert electron["depth"] == 1
    assert "input" not in electron["introduced_by"]
    branches = [row for row in saved["reactions"] if row["family"] == "electron"]
    if max_depth == 1:
        assert not branches
        assert saved["metadata"]["generation"]["stop_reason"] == "max_depth=1"
    else:
        assert len(branches) == 2
        for branch in branches:
            assert branch["depth"] == 2
            assert saved["pathways"]["candidate"]["reaction_layers"][branch["id"]] == 2


@pytest.mark.parametrize(
    "bad",
    [{"target_at_rest": 1}, {"collision_energy_frame": "mean"}, {"projectile_state": "nothing"}],
)
def test_non_numeric_collision_conditions_have_their_own_domain(bad):
    with pytest.raises(ValueError, match="boolean|com or lab|particle state"):
        Conditions(**bad)


def test_default_atom_envelope_holds_initial_binary_growth_and_is_explicit():
    case = Case("bound", ("SiH4",))
    assert case.limits.max_atoms == 10
    argon = Case("generation", ("Ar",))
    assert argon.limits.max_atoms == 2
    generated = expand_case(argon)
    assert generated.complete
    assert generated.unexpanded == []
    assert any(state.composition == {"Ar": 2} for state in generated.states.values())
    with pytest.raises(ValueError, match="max_atoms"):
        expand_case(Case("generation", ("SiH4",), limits=replace(SMALL, max_atoms=4)))


def test_family_qualified_scope_controls_which_channels_can_supply_the_frontier():
    limits = Limits(max_atoms=1, max_depth=2)
    scopes = ("electron:ionization", "ion:charge_exchange", "neutral:elastic")
    generated = expand_case(
        Case(
            "generation",
            ("Ar", "O"),
            limits=limits,
            supplies=("e",),
            screening=Screening(processes=scopes),
        )
    )
    assert {f"{row.family}:{row.process}" for row in generated.reactions.values()} == set(scopes)
    assert any(
        row.process == "charge_exchange" and row.depth == 2 and Term("O+@ground") in row.reactants
        for row in generated.reactions.values()
    )

    heavy_only = expand_case(
        Case(
            "generation",
            ("Ar", "O"),
            limits=limits,
            supplies=("e",),
            screening=Screening(processes=scopes[1:]),
        )
    )
    assert heavy_only.complete
    assert "O+@ground" not in heavy_only.states
    assert {f"{row.family}:{row.process}" for row in heavy_only.reactions.values()} == {
        "neutral:elastic"
    }


@pytest.mark.parametrize(
    ("scope", "extra_gases", "supplies", "initial_role"),
    [
        ("electron:ionization", [], ["e"], "parent"),
        ("ion:collision_ionization", [], ["e", "Ar+"], "parent"),
        ("neutral:collision_ionization", ["Ar"], ["e"], "parent"),
        ("ion:dissociative_charge_transfer", [], ["e", "H2+"], "collider"),
    ],
)
def test_intact_charge_change_supplies_only_compatible_states_to_the_frontier(
    scope, extra_gases, supplies, initial_role
):
    pytest.importorskip("rdkit.Chem")
    composition = {"C": 2, "H": 4, "O": 1}
    intact = bind_structure(candidate_state(composition, 1), "CC=[O+]")
    different_isomer = bind_structure(candidate_state(composition, 1), "C1C[O+]1")
    fallback = candidate_state(
        composition, 1, "unspecified", scope="hypothesis", identity_scope="composition"
    )
    catalog = EvidenceCatalog(
        state_records=tuple(
            StateRecord(
                state.id,
                state,
                existence="confirmed",
                existence_source="test graph",
                tier="reviewed",
                candidate_scope="nominate",
            )
            for state in (intact, different_isomer)
        ),
    )
    case = Case.from_document(
        {
            "gases": ["C2H4O", *extra_gases],
            "supplies": supplies,
            "structures": {"C2H4O": "CC=O"},
            "screening": {"processes": [scope, "electron:elastic"], "layers": ["state", "energy"]},
            "limits": {"max_atoms": 7, "max_depth": 2},
        }
    )
    generated = analyze(case, catalog).candidates
    parent = next(
        state.id for state in generated.states.values() if state.depth == 0 and state.structure
    )
    exits = {
        offered: row
        for row in generated.reactions.values()
        if f"{row.family}:{row.process}" == scope
        for roles in _interpretations(row.transformation)
        if roles.get(initial_role) == parent
        if (offered := roles.get("collider_product" if initial_role == "collider" else "product"))
        and generated.states[offered].charge == 1
    }
    assert set(exits) == {intact.id, fallback.id}
    assert consistency_claim(exits[intact.id], generated).verdict == "pass"
    assert different_isomer.id not in generated.states
    assert any(
        row.process == "elastic" and Term(intact.id) in row.reactants
        for row in generated.reactions.values()
    )


def test_exact_nuclide_ionization_uses_the_available_state_energy():
    pytest.importorskip("rdkit.Chem")
    neutral = bind_structure(candidate_state({"Ar": 1}, 0), "[36Ar]")
    ion = bind_structure(candidate_state({"Ar": 1}, 1), "[36Ar+]")
    energy = Property(
        15.8,
        "eV",
        tier="reviewed",
        review_scope=("ionization_energy_eV",),
        definition="adiabatic",
        related_state=ion.id,
    )
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(neutral.id, neutral, properties={"ionization_energy_eV": energy}),
            StateRecord(ion.id, ion, candidate_scope="nominate"),
        ),
    )
    case = Case(
        "labelled ionization",
        ("Ar",),
        supplies=("e",),
        structures={"Ar": "[36Ar]"},
        conditions=Conditions(collision_energy_eV=20, collision_energy_frame="com"),
        screening=Screening(processes=("electron:ionization",), layers=("state", "energy")),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    saved = document(analyze(case, catalog))
    exits = {row["transformation"]["product"]: row for row in saved["reactions"]}
    exact = exits[ion.id]
    assert exact["assessments"]["conservation"]["verdict"] == "pass"
    assert exact["assessments"]["energy"]["verdict"] == "pass"
    quantities = saved_quantities(saved, exact["id"])
    assert quantities["state_energy_difference_eV"]["value"] == pytest.approx(15.8)
    assert quantities["collision_energy_margin_eV"]["value"] == pytest.approx(4.2)
    assert set(exits) == {ion.id}


def test_intact_atomic_ionization_preserves_the_declared_nucleus_without_state_evidence():
    pytest.importorskip("rdkit.Chem")
    neutral = bind_structure(candidate_state({"Ar": 1}, 0), "[36Ar]")
    ion = bind_structure(candidate_state({"Ar": 1}, 1), "[36Ar+]")
    other_isotope = bind_structure(candidate_state({"Ar": 1}, 1), "[40Ar+]")
    result = analyze(
        Case(
            "labelled nucleus",
            ("Ar",),
            supplies=("e",),
            structures={"Ar": "[36Ar]"},
            screening=Screening(processes=("electron:ionization",), layers=("state", "energy")),
            limits=Limits(max_atoms=1, max_depth=1),
        ),
        EvidenceCatalog(
            state_records=(
                StateRecord(other_isotope.id, other_isotope, candidate_scope="nominate"),
            )
        ),
    )
    (reaction,) = result.candidates.reactions.values()
    assert set(reaction.reactants) == {Term(neutral.id), Term("e")}
    assert reaction.transformation["product"] == ion.id
    assert "unresolved_nuclides" not in reaction.transformation
    assert result.evaluation.reaction_assessments[reaction.id]["conservation"].verdict == "pass"
    assert result.evaluation.state_assessments[ion.id]["state"].verdict == "unknown"
    assert result.evaluation.reaction_assessments[reaction.id]["energy"].verdict == "unknown"
    assert other_isotope.id not in result.candidates.states
    assert "Ar+@ground" not in result.candidates.states
    assert result.candidates.complete


@pytest.mark.parametrize(
    ("scope", "gases", "supplies", "role"),
    [
        ("neutral:collision_ionization", ("Ar", "He"), (), "parent"),
        ("ion:collision_ionization", ("Ar",), ("He+",), "parent"),
        ("ion:charge_exchange", ("Ar",), ("He+",), "partners"),
        ("ion:dissociative_charge_transfer", ("Ar",), ("H2+",), "collider"),
    ],
)
def test_intact_atomic_nucleus_is_shared_by_heavy_charge_change_roles(scope, gases, supplies, role):
    pytest.importorskip("rdkit.Chem")
    neutral = bind_structure(candidate_state({"Ar": 1}, 0), "[36Ar]")
    generated = expand_case(
        Case(
            "generation",
            gases,
            limits=Limits(max_atoms=2, max_depth=1),
            supplies=supplies,
            structures={"Ar": "[36Ar]"},
            screening=Screening(processes=(scope,)),
        )
    )
    exits = []
    for reaction in generated.reactions.values():
        mapping = reaction.transformation
        if role == "partners":
            if neutral.id not in mapping["partners"]:
                continue
            target = mapping["partner_products"][mapping["partners"].index(neutral.id)]
        elif mapping.get(role) == neutral.id:
            target = mapping["collider_product" if role == "collider" else "product"]
        else:
            continue
        product = generated.states[target]
        sign = "+" if product.charge > 0 else "-"
        expected = bind_structure(candidate_state({"Ar": 1}, product.charge), f"[36Ar{sign}]")
        assert product.id == expected.id
        assert (
            conservation(reaction.reactants, reaction.products, generated.states).isotope_unresolved
            == ()
        )
        exits.append(target)
    assert exits


def test_depth_limit_only_blocks_an_actual_new_selected_branch():
    shallow = expand_case(
        Case(
            "generation",
            ("Ar",),
            supplies=("e",),
            limits=Limits(max_atoms=1, max_depth=1),
            screening=Screening(processes=("electron:ionization",)),
        )
    )
    deeper = expand_case(
        Case(
            "generation",
            ("Ar",),
            supplies=("e",),
            limits=Limits(max_atoms=1, max_depth=2),
            screening=Screening(processes=("electron:ionization",)),
        )
    )
    assert shallow.reactions.keys() == deeper.reactions.keys()
    assert shallow.complete
    assert deeper.complete
    assert shallow.unexpanded == deeper.unexpanded == []

    # Elastic scattering of the newly made ion is a real omitted branch.
    blocked = expand_case(
        Case(
            "generation",
            ("Ar",),
            supplies=("e",),
            limits=Limits(max_atoms=1, max_depth=1),
            screening=Screening(processes=("electron:ionization", "electron:elastic")),
        )
    )
    assert not blocked.complete
    assert blocked.stop_reason == "max_depth=1"
    assert any(
        task.get("progress") == "depth_limited" and task.get("next_process") == "elastic"
        for task in blocked.unexpanded
    )
    assert all(reaction.depth <= 1 for reaction in blocked.reactions.values())


def test_neutral_ground_quenching_is_scoped_without_duplicating_a_declared_branch(tmp_path):
    source = EvidenceCatalog.load_paths((Path(__file__).resolve().parents[1] / "registry",))
    scoped = Case(
        "ground quenching",
        ("He",),
        supplies=("Ar@1s5",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("state", "energy"), processes=("neutral:quenching",)),
    )
    catalog = EvidenceCatalog(state_records=source.state_records)
    declared = RequestedReaction("Ar@1s5 + He -> Ar + He", "level_transfer")
    expected_equation = declared.candidate.equation_key

    def matching(result):
        return [
            row
            for row in result.candidates.reactions.values()
            if row.equation_key == expected_equation
        ]

    result = analyze(scoped, catalog)
    (generated,) = matching(result)
    assert generated.process == "quenching"
    assert result.evaluation.reaction_assessments[generated.id]["energy"].verdict == "pass"
    for layers in (
        ("state", "energy", "reaction_evidence"),
        ("reaction_evidence", "state", "energy"),
    ):
        reordered = replace(scoped, screening=replace(scoped.screening, layers=layers))
        evaluated = analyze(reordered, catalog)
        (same,) = matching(evaluated)
        assert same.id == generated.id
        assert (
            evaluated.evaluation.reaction_assessments[same.id]["energy"]
            == result.evaluation.reaction_assessments[generated.id]["energy"]
        )
    broad = replace(
        scoped, screening=replace(scoped.screening, processes=("neutral:level_transfer",))
    )
    (same,) = matching(analyze(broad, catalog))
    assert same.id == generated.id
    # Evidence and generation identify the same physical event independently
    # of the source's broader process description; its record remains attached.
    anchored = EvidenceCatalog(
        state_records=source.state_records,
        reaction_records=(
            ReactionRecord(
                "known transition",
                expected_equation,
                "neutral",
                "level_transfer",
                declared.states,
                candidate_scope="nominate",
            ),
        ),
    )
    referenced = analyze(scoped, anchored)
    (known,) = matching(referenced)
    assert known.id == generated.id
    assert known.transformation["process_classification"] == "quenching"
    assert [
        record.id for record in referenced.evaluation.reaction_evidence[known.id].exact_records
    ] == ["known transition"]
    payload = write(tmp_path, referenced)
    assert read(tmp_path, verify_views=True) == payload
    assert known.id in {row["id"] for row in selected_reactions(payload, process="quenching")}
    network = tmp_path / "view"
    assert main(["view", str(tmp_path), "--kind", "network", "--out", str(network)]) == 0
    html = (network / "network.html").read_text(encoding="utf-8")
    data = json.loads(
        html.split('id="network-data" type="application/json">', 1)[1].split("</script>", 1)[0]
    )
    row = next(reaction for reaction in data["reactions"] if reaction["id"] == known.id)
    assert row["process_label"] == "quenching"
    assert row["process"] == "quenching"
    assert row["process_scope"] == ["level_transfer", "quenching"]


def test_vibrational_relaxation_scope_requires_a_vibrational_state_and_unique_collider():
    initial = parse_state_id("H2@v1")
    upper = parse_state_id("H2@v2")
    assert initial is not None
    assert upper is not None
    limits = Limits(max_atoms=2, max_depth=1)
    selected = expand_case(
        Case(
            "generation",
            ("H2", "He"),
            limits=limits,
            supplies=(initial.id,),
            screening=Screening(processes=("neutral:v_t_relaxation",)),
        ),
        known_states=(upper,),
    )
    assert any(
        row.process == "v_t_relaxation" and Term("He@ground") in row.reactants
        for row in selected.reactions.values()
    )
    assert all(Term(upper.id) not in row.products for row in selected.reactions.values())


def test_formula_partition_does_not_require_an_invented_bond_graph():
    parts = list(composition_partitions({"C": 1, "H": 4}, 3))
    assert parts
    assert len({tuple(tuple(sorted(p.items())) for p in row) for row in parts}) == len(parts)
    for row in parts:
        assert all(row)
        assert {element: sum(p.get(element, 0) for p in row) for element in ("C", "H")} == {
            "C": 1,
            "H": 4,
        }
    generated = expand_case(Case("generation", ("C2H6O",), limits=replace(SMALL, max_depth=1)))
    hypotheses = [
        state for state in generated.states.values() if state.identity_scope == "composition"
    ]
    assert hypotheses
    assert all(
        state.state.scope == "hypothesis" and state.structure is None for state in hypotheses
    )


def test_electron_partition_retains_balanced_channels_with_distinct_electron_counts():
    generated = expand_case(
        Case(
            "generation",
            ("CH4",),
            supplies=("e",),
            limits=replace(SMALL, max_depth=1, max_reactions=2000, max_species=300),
        )
    )
    exits = set()
    three_fragments = False
    for reaction in generated.reactions.values():
        transform = reaction.transformation
        if transform.get("kind") != "electron_partition":
            continue
        outgoing = sum(term.n for term in reaction.products if term.species == "e")
        assert transform["outgoing_electrons"] == outgoing
        assert conservation(
            reaction.reactants, reaction.products, generated.states
        ).charge_conserved
        exits.add(outgoing)
        three_fragments |= sum(term.n for term in reaction.products if term.species != "e") == 3
    assert exits == {0, 1, 2}
    assert three_fragments


def _interpretations(transformation):
    return transformation.get("alternatives", [transformation])


def test_dissociation_can_retain_or_change_the_exact_collider_state():
    excited = candidate_state(
        {"Ar": 1},
        0,
        "electronic",
        scope="hypothesis",
        lifetime_class="metastable",
        structure="smiles:[36Ar]",
    )
    ground = candidate_state({"Ar": 1}, 0, structure=excited.structure)
    generated = expand_case(
        Case("generation", ("H2",), limits=replace(SMALL, max_depth=1), supplies=(excited.id,))
    )
    exits = {
        (reaction.process, mapped["collider_product"])
        for reaction in generated.reactions.values()
        for mapped in _interpretations(reaction.transformation)
        if mapped.get("kind") == "collision_partition"
        and mapped["parent"] == "H2@ground"
        and mapped["collider"] == excited.id
        and mapped["fragments"] == ["H@ground", "H@ground"]
        and "unresolved_nuclides" not in mapped
    }
    assert exits == {
        ("collision_induced_dissociation", excited.id),
        ("dissociation_with_level_transfer", ground.id),
    }


def test_collision_dissociation_uses_exact_isotope_endpoints_and_parent_graph(monkeypatch):
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(parse_state_id("H2"), "[2H][2H]")
    fragment = bind_structure(parse_state_id("H"), "[2H]")
    d0 = ReactionCandidate(
        "d0",
        (Term(parent.id),),
        (Term(fragment.id, 2),),
        "neutral",
        "dissociation",
        "test",
        "test",
        0,
    )
    # Synthetic value tests exact participant identity and spectator cancellation.
    record = ReactionRecord(
        d0.id,
        d0.equation_key,
        d0.family,
        d0.process,
        (parent, fragment),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": Property(
                4.55,
                "eV",
                tier="reviewed",
                review_scope=("delta_e_eV",),
                definition="products_minus_reactants",
                formation_reference=FormationReference(0),
            )
        },
    )
    case = Case(
        "isotope dissociation",
        ("Ar", "H2"),
        Conditions(collision_energy_eV=8.0, collision_energy_frame="com"),
        limits=replace(SMALL, max_depth=1),
        structures={"H2": "[2H][2H]"},
    )
    result = analyze(
        case,
        EvidenceCatalog(
            state_records=(StateRecord(fragment.id, fragment, candidate_scope="nominate"),),
            reaction_records=(record,),
        ),
    )
    saved = document(result)
    exact = next(
        channel
        for channel in saved["reactions"]
        if channel["process"] == "collision_induced_dissociation"
        and {term["species"]: term["n"] for term in channel["products"]}
        == {"Ar@ground": 1, fragment.id: 2}
    )
    assessments = exact["assessments"]
    assert {assessments[key]["verdict"] for key in ("conservation", "consistency")} == {"pass"}
    assert assessments["energy"]["verdict"] == "unknown"
    assert saved_quantities(saved, exact["id"])["state_energy_difference_eV"][
        "value"
    ] == pytest.approx(4.55)
    # The exact isotopic D0 is a reference quantity. The parent term has no
    # assigned rovibrational population for an actual collision-energy budget.
    actual = result.query(
        DataRequest(
            exact["id"], "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        )
    ).document()
    assert actual["status"] != "available"
    assert actual["value"] is None
    graph = next(
        mapped
        for mapped in _interpretations(exact["transformation"])
        if mapped["kind"] == "graph_edit"
    )
    assert {item["state"] for item in graph["reactant_graphs"]} == {parent.id}
    assert graph["collider"] == graph["collider_product"] == "Ar@ground"
    reaction = result.candidates.reactions[exact["id"]]
    incorrect = {**graph, "edits": [{"action": "break", "atoms": [1, 3], "bond": "SINGLE"}]}
    assert (
        consistency_claim(replace(reaction, transformation=incorrect), result.candidates).verdict
        == "fail"
    )
    monkeypatch.setattr(
        "reactgen.fragmentation.validate_graph_transformation", lambda *a, **k: None
    )
    graph_only = replace(reaction, transformation=graph)
    pending = consistency_claim(graph_only, result.candidates)
    assert pending.verdict == "unknown"
    assert "fragmentation mapping" in pending.message
    assert consistency_claim(reaction, result.candidates).verdict == "pass"
    coarse = next(
        channel
        for channel in saved["reactions"]
        if channel["process"] == "collision_induced_dissociation"
        and {term["species"]: term["n"] for term in channel["products"]}
        == {"Ar@ground": 1, "H@ground": 2}
    )
    assert coarse["assessments"]["conservation"]["verdict"] == "unknown"
    assert coarse["assessments"]["energy"]["verdict"] == "unknown"


def test_heavy_detachment_emits_one_electron_and_is_not_ionization():
    generated = expand_case(
        Case("generation", ("Ar", "O2"), limits=replace(SMALL, max_depth=1), supplies=("O2-",))
    )
    exits = {
        (reaction.process, tuple(reaction.products))
        for reaction in generated.reactions.values()
        if {term.species for term in reaction.reactants} == {"Ar@ground", "O2-@ground"}
        and any(term.species == "e" for term in reaction.products)
        and any(
            mapped.get("parent") == "O2-@ground"
            for mapped in _interpretations(reaction.transformation)
        )
    }
    assert exits
    assert {process for process, _ in exits} == {
        "collisional_detachment",
        "dissociative_detachment",
    }
    assert all(("e", 1) in products for _, products in exits)
    assert any(
        process == "dissociative_detachment" and ("O@ground", 2) in products
        for process, products in exits
    )


def test_excited_ion_can_change_its_own_level_while_the_target_ionizes():
    generated = expand_case(
        Case(
            "generation", ("Ne",), limits=replace(SMALL, max_depth=1), supplies=("Ar+@metastable",)
        )
    )
    exits = {
        (mapped.get("collider_product", mapped.get("collider")), tuple(reaction.products))
        for reaction in generated.reactions.values()
        for mapped in _interpretations(reaction.transformation)
        if reaction.family == "ion"
        and reaction.process == "collision_ionization"
        and mapped.get("parent") == "Ne@ground"
        and mapped.get("collider") == "Ar+@metastable"
    }
    assert {
        ("Ar+@ground", (("e", 1), ("Ar+@ground", 1), ("Ne+@ground", 1))),
        ("Ar+@metastable", (("e", 1), ("Ar+@metastable", 1), ("Ne+@ground", 1))),
    } <= exits


def test_charged_group_transfer_discovers_proton_transfer_with_known_product_alternatives():
    identified = candidate_state({"N": 1, "H": 4}, 1, structure="source:ammonium")
    hydrogen = candidate_state({"H": 2}, 0)
    generated = expand_case(
        Case(
            "generation",
            ("NH3",),
            limits=replace(SMALL, max_depth=1, max_reactions=1000),
            supplies=("H3+",),
        ),
        known_states=(identified, hydrogen),
    )
    matching = []
    for reaction in generated.reactions.values():
        for transform in _interpretations(reaction.transformation):
            if (
                transform.get("kind") == "group_transfer"
                and transform.get("donor") == "H3+@ground"
                and transform.get("group") == {"H": 1}
                and transform.get("group_charge") == 1
            ):
                matching.append(reaction)
    assert matching
    assert any(identified.id in {term.species for term in r.products} for r in matching)
    unspecified = candidate_state(
        {"N": 1, "H": 4}, 1, "unspecified", scope="hypothesis", identity_scope="composition"
    )
    assert any(unspecified.id in {term.species for term in r.products} for r in matching)
    assert generated.states[identified.id].key != generated.states[unspecified.id].key


def test_closed_shell_inputs_keep_association_and_group_hypotheses():
    generated = expand_case(Case("generation", ("BCl3", "NH3"), limits=replace(SMALL, max_depth=1)))
    pair = {"BCl3@ground", "H3N@ground"}
    reactions = [
        r for r in generated.reactions.values() if {t.species for t in r.reactants} == pair
    ]
    assert {"net_association", "net_group_transfer"} <= {r.process for r in reactions}
    assert all(r.transformation for r in reactions)
    assert any(
        sum(generated.states[t.species].composition.values()) == 8
        for r in reactions
        for t in r.products
    )


def test_budgets_count_trials_and_stop_without_orphan_products():
    generated = expand_case(
        Case("generation", ("F2",), limits=replace(SMALL, max_candidate_trials=8))
    )
    assert generated.trials == 8
    assert not generated.complete
    assert "max_candidate_trials" in generated.stop_reason
    assert generated.unexpanded
    assert all(
        set(task["participants"]) <= generated.states.keys() for task in generated.unexpanded
    )
    tiny = expand_case(Case("generation", ("Ar",), supplies=("e",), limits=Limits(max_species=2)))
    assert set(tiny.states) == {"Ar@ground", "e"}
    assert not tiny.complete
    with pytest.raises(ValueError, match="cannot retain"):
        expand_case(Case("generation", ("Ar", "F2"), supplies=("e",), limits=Limits(max_species=2)))


def test_species_budget_leaves_existing_state_reactions_available():
    gases = ("Ar", "Ne")
    supplies = ("e", "Ar+", "Ne+")
    limits = Limits(max_depth=1, max_species=5, expand_unresolved_states=False)
    declared = RequestedReaction("e + Ne+ + M -> Ne + M", "three_body_association")
    case = Case(
        "fixed state inventory", gases, limits=limits, supplies=supplies, reactions=(declared,)
    )
    analysis = analyze(case, EvidenceCatalog())
    generated = analysis.candidates
    unrestricted = expand_case(
        Case("generation", gases, limits=replace(limits, max_species=300), supplies=supplies)
    )
    closed_inventory = {
        row.id
        for row in unrestricted.reactions.values()
        if all(term.species in generated.states for term in (*row.reactants, *row.products))
    }
    ionization = RequestedReaction("e + Ar -> 2 e + Ar+", "ionization")
    assert ionization.candidate.id in closed_inventory
    assert set(generated.reactions) == closed_inventory | {declared.candidate.id}
    assert generated.reactions[declared.candidate.id].depth == 1
    assert (
        analysis.evaluation.reaction_assessments[declared.candidate.id]["consistency"].verdict
        == "pass"
    )
    assert len(generated.states) == limits.max_species
    saved = document(analysis)
    generation = saved["metadata"]["generation"]
    assert not generation["complete"]
    assert generation["stop_reason"] == "max_species=5"
    assert any(
        task.get("progress") == "capacity_limited"
        and task.get("reason") == generation["stop_reason"]
        and all(name in generated.states for name in task["participants"])
        for task in generation["unexpanded"]
    )


def test_resolved_exploration_keeps_hypotheses_and_allows_declared_exits():
    ion = candidate_state(
        {"H": 2}, 1, "unspecified", scope="hypothesis", identity_scope="composition"
    )
    exit_channel = RequestedReaction(f"{ion.id} + e -> H+ + H + e", "dissociation")
    case = Case(
        "resolved exploration",
        ("H2",),
        supplies=("e",),
        limits=Limits(max_depth=2, expand_unresolved_states=False),
        reactions=(exit_channel,),
    )
    result = analyze(case, EvidenceCatalog())
    generated = result.candidates
    assert ion.id in generated.states
    assert any(
        row.origin == "mechanical" and ion.id in {term.species for term in row.products}
        for row in generated.reactions.values()
    )
    assert all(
        generated.states[term.species].identity_scope == "state"
        and generated.states[term.species].state.scope in {"level", "term"}
        for row in generated.reactions.values()
        if row.origin == "mechanical"
        for term in row.reactants
    )
    nominated = generated.reactions[exit_channel.candidate.id]
    assert nominated.origin == "requested"
    assert nominated.depth == 2
    assert any(
        row.depth == 2 and row.origin == "mechanical" and Term("H@ground") in row.reactants
        for row in generated.reactions.values()
    )
    saved = document(result)
    assert saved["input"]["limits"]["expand_unresolved_states"] is False

    supplied = expand_case(
        Case(
            "generation",
            case.gases,
            limits=replace(case.limits, max_depth=1),
            supplies=("e", ion.id),
        )
    )
    assert any(
        row.origin == "mechanical" and Term(ion.id) in row.reactants
        for row in supplied.reactions.values()
    )


@pytest.mark.parametrize(
    "declaration",
    [
        {"supplies": ("H@ground;structure=smiles:[O]",)},
        {"supplies": ("H",), "structures": {"H": "[O]"}},
    ],
)
def test_contradictory_input_structure_is_rejected_before_search(declaration):
    pytest.importorskip("rdkit.Chem")
    case = Case("structure", ("Ar",), limits=replace(SMALL, max_candidate_trials=1), **declaration)
    with pytest.raises(ValueError, match="SMILES composition or charge contradicts"):
        analyze(case, EvidenceCatalog())


def test_expansion_does_not_reassign_a_declared_collision_partner():
    pytest.importorskip("rdkit.Chem")
    fluorine = bind_structure(parse_state_id("F"), "[F]")
    case = Case(
        "collision pair",
        ("F",),
        supplies=("e",),
        structures={"F": "[F]"},
        conditions=Conditions(
            collision_energy_eV=2,
            collision_energy_frame="com",
            projectile_state="e",
            target_state="F",
        ),
        limits=Limits(max_atoms=1, max_depth=2, max_candidate_trials=2),
    )
    small, larger = (
        document(
            analyze(
                replace(case, limits=replace(case.limits, max_candidate_trials=limit)),
                EvidenceCatalog(),
            )
        )
        for limit in (2, 30)
    )
    assert small["metadata"]["generation"]["trials"] < larger["metadata"]["generation"]["trials"]
    for saved in (small, larger):
        # The declared unlabelled atomic graph identifies the same fluorine
        # state. More exploration must not introduce a second bare spelling.
        assert "F@ground" not in {state["id"] for state in saved["states"]}
        assert saved["input"]["conditions"]["target_state"] == fluorine.id
        collision = next(
            reaction
            for reaction in saved["reactions"]
            if reaction["process"] == "elastic"
            and {term["species"] for term in reaction["reactants"]} == {"e", fluorine.id}
        )
        assert collision["assessments"]["energy"]["verdict"] == "pass"


def test_explicit_collision_smiles_binds_to_the_same_input_graph():
    pytest.importorskip("rdkit.Chem")
    fluorine = bind_structure(parse_state_id("F2"), "[F][F]")
    case = Case(
        "collision pair",
        ("Ar",),
        supplies=("e", "F2"),
        structures={"F2": "[F][F]"},
        conditions=Conditions(
            collision_energy_eV=2,
            collision_energy_frame="com",
            projectile_state="e",
            target_state="F2@ground;structure=smiles:[F][F]",
        ),
        limits=Limits(max_atoms=2, max_depth=1, max_candidate_trials=250),
    )
    unrelated = StateRecord(
        "rejected structure",
        candidate_state({"F": 1}, 0, structure="smiles:[Cl]"),
        status="rejected",
    )
    saved = document(analyze(case, EvidenceCatalog(state_records=(unrelated,))))
    assert saved["input"]["conditions"]["target_state"] == fluorine.id
    collision = next(
        reaction
        for reaction in saved["reactions"]
        if reaction["process"] == "elastic"
        and {term["species"] for term in reaction["reactants"]} == {"e", fluorine.id}
    )
    assert collision["assessments"]["energy"]["verdict"] == "pass"


def test_input_order_and_duplicates_do_not_change_the_candidate_set():
    first = expand_case(Case("generation", ("Ar", "F2"), limits=SMALL))
    second = expand_case(Case("generation", ("F2", "Ar", "Ar"), limits=SMALL))
    assert first.states == second.states
    assert first.reactions == second.reactions


@pytest.mark.parametrize(
    ("charge", "kind", "scope", "identity"),
    [
        (-3, "ground", "term", "state"),
        (-1, "ground", "term", "state"),
        (0, "unspecified", "hypothesis", "composition"),
        (1, "electronic", "level", "state"),
        (3, "ground", "term", "state"),
    ],
)
def test_canonical_identity_roundtrip_keeps_scope_charge_and_structure(
    charge, kind, scope, identity
):
    state = candidate_state(
        {"C": 2, "H": 6, "O": 1},
        charge,
        kind,
        scope=scope,
        identity_scope=identity,
        structure="source:isomer;tag=2",
    )
    restored = parse_state_id(state.id)
    assert restored is not None
    assert restored.key == state.key


def test_missing_structure_dependency_retains_inventory_work_and_exact_cause(monkeypatch):
    def unavailable():
        raise StructureUnavailable("RDKit dependency cannot load") from ImportError("blocked DLL")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    generated = expand_case(
        Case("generation", ("Ar",), limits=Limits(max_atoms=1), structures={"Ar@ground": "[Ar]"})
    )
    assert generated.generation_gaps
    assert any(r.process == "ionization" for r in generated.reactions.values())
    assert any(
        state.structure == "smiles:[Ar]" and "feed" in state.classes
        for state in generated.states.values()
    )
    assert not any(
        state.id == "Ar@ground" and "feed" in state.classes for state in generated.states.values()
    )
    assert not generated.complete
    assert generated.completion["mechanical"] is False
    assert any("RDKit" in gap["reason"] for gap in generated.generation_gaps)
    # The available inventory work reached closure; unavailable graph tasks remain in gaps.
    assert generated.unexpanded == []


def test_unverified_smiles_is_saved_but_cannot_supply_a_checked_pathway(monkeypatch):
    def unavailable():
        raise StructureUnavailable("RDKit dependency cannot load")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    reaction = RequestedReaction("e + F@ground;structure=smiles:[F] -> e + F", "elastic")
    explicit_state = next(state.id for state in reaction.states if state.structure)
    case = Case(
        "declared structures",
        ("CF4",),
        supplies=("e",),
        structures={"CF4": "O"},
        reactions=(reaction,),
        limits=Limits(max_depth=1, max_reactions=3),
    )
    saved = document(analyze(case, EvidenceCatalog()))
    feed = next(state for state in saved["states"] if state.get("structure") == "smiles:O")
    assert feed["assessments"]["consistency"]["verdict"] == "unknown"
    assert feed["id"] in saved["pathways"]["seeds"]
    pathways = checked_pathway_query(saved["states"], saved["reactions"], saved["pathways"])
    checked = pathways["checked"]
    assert feed["id"] in checked["excluded_seeds"]
    explicit = next(row for row in saved["states"] if row["id"] == explicit_state)
    assert explicit["assessments"]["consistency"]["verdict"] == "unknown"
    assert any(
        gap["operation"] == "graph_input" and gap["target"] == feed["id"]
        for gap in saved["metadata"]["generation"]["gaps"]
    )
    assert all(gap["target"] != explicit_state for gap in saved["metadata"]["generation"]["gaps"])


def test_unreached_structure_source_request_does_not_block_exploration(tmp_path):
    case = Case.from_document(
        {
            "gases": ["Ar"],
            "reactions": [{"equation": "2 Ne -> 2 Ne", "process": "elastic"}],
            "structures": {"Ne": {"from": "evidence"}},
            "limits": {"max_depth": 1, "max_reactions": 1, "max_species": 1},
            "screening": {"families": ["neutral"], "processes": ["elastic"], "layers": []},
        }
    )
    write(tmp_path, analyze(case, EvidenceCatalog()))
    saved = read(tmp_path, verify_views=True)
    assert saved["metadata"]["generation"]["complete"]
    assert len(saved["pathways"]["candidate"]["reaction_layers"]) == 1
    assert len(saved["reactions"]) == 2
    assert saved_quantities(saved, "Ne@ground")["structure_identity"]["status"] == "unavailable"


def test_graph_process_requires_its_bond_change_and_collision_envelope():
    pytest.importorskip("rdkit.Chem")
    donor = bind_structure(parse_state_id("NH3"), "N")
    acceptor = bind_structure(parse_state_id("BCl3"), "ClB(Cl)Cl")
    edit = next(
        edit
        for edit in pair_edits(donor, acceptor, 1)
        if edit is not None and edit.process == "coordinate_addition"
    )
    assert validate_graph_transformation(
        (donor, acceptor), edit.products, edit.transformation, process="coordinate_addition"
    )
    assert (
        validate_graph_transformation(
            (donor, acceptor), edit.products, edit.transformation, process="radical_recombination"
        )
        is False
    )

    (product,) = edit.products
    electron = electron_state()
    state_set = CandidateSet({state.id: state for state in (donor, acceptor, product, electron)})
    reaction = ReactionCandidate(
        "coordinate addition",
        (Term(donor.id), Term(acceptor.id)),
        (Term(product.id),),
        "neutral",
        edit.process,
        "test",
        "test",
        1,
        transformation=edit.transformation,
    )
    fractional = replace(
        reaction,
        reactants=(Term(donor.id, 0.5), Term(acceptor.id, 0.5)),
        products=(Term(product.id, 0.5),),
    )
    spectator = replace(
        reaction,
        family="electron",
        reactants=(*reaction.reactants, Term(electron.id)),
        products=(*reaction.products, Term(electron.id)),
    )
    assert consistency_claim(reaction, state_set).verdict == "pass"
    for mismatch in (fractional, spectator):
        inventory = conservation(mismatch.reactants, mismatch.products, state_set.states)
        assert inventory.elements_conserved
        assert inventory.charge_conserved
        assert consistency_claim(mismatch, state_set).verdict == "fail"


def test_identified_graph_product_is_a_separate_branch_with_its_own_map_reference():
    identified = candidate_state({"C": 3, "H": 7}, 0, structure="smiles:CC[CH2]")
    other_isomer = candidate_state(identified.composition, 0, structure="smiles:C[CH]C")
    pytest.importorskip("rdkit.Chem")
    generated = expand_case(
        Case(
            "generation",
            ("CH3", "C2H4"),
            limits=replace(SMALL, max_depth=1),
            structures={"CH3": "[CH3]", "C2H4": "C=C"},
        ),
        known_states=(identified, other_isomer),
    )
    branches = [
        reaction
        for reaction in generated.reactions.values()
        if reaction.process == "radical_addition"
    ]
    targets = {term.species for reaction in branches for term in reaction.products}
    assert any(
        generated.states[target].identity_scope == "state"
        and structure_key(generated.states[target]) == structure_key(identified)
        for target in targets
    )
    assert all(
        structure_key(generated.states[target]) != structure_key(other_isomer) for target in targets
    )
    assert any(generated.states[target].identity_scope == "composition" for target in targets)
    for reaction in branches:
        for mapped in _interpretations(reaction.transformation):
            assert {entry["state"] for entry in mapped["products"]} == {
                term.species for term in reaction.products
            }
    assert all(consistency_claim(reaction, generated).verdict == "pass" for reaction in branches)


def test_verified_atomic_fragment_can_match_a_nominal_atom_without_assuming_an_isotope():
    pytest.importorskip("rdkit.Chem")

    atom = candidate_state({"F": 1}, 0)
    source = StateRecord(
        atom.id,
        atom,
        existence="confirmed",
        existence_source="assigned atomic state",
        status="reviewed",
        tier="reviewed",
        review_scope=("state_existence",),
        candidate_scope="nominate",
    )
    catalog = EvidenceCatalog((source,))
    nominal, isotope = (
        candidate_state(
            atom.composition,
            0,
            "unspecified",
            scope="hypothesis",
            identity_scope="composition",
            structure=structure,
        )
        for structure in ("smiles:[F]", "smiles:[18F]")
    )
    assert catalog.identified_graph_state(nominal) == atom
    assert catalog.identified_graph_state(isotope) is None
    assert EvidenceCatalog().identified_graph_state(nominal) is None


@pytest.mark.parametrize(
    ("left", "left_smiles", "right", "right_smiles", "process"),
    [
        ("F", "[F]", "SiH4", "[SiH4]", "radical_abstraction"),
        ("CH3", "[CH3]", "C2H5", "[CH2]C", "radical_disproportionation"),
        ("SiH2", "[SiH2]", "H2", "[H][H]", "insertion"),
        ("CH3", "[CH3]", "CH3", "[CH3]", "radical_recombination"),
        ("CH3", "[CH3]", "C2H4", "C=C", "radical_addition"),
        ("NH3", "N", "BCl3", "ClB(Cl)Cl", "coordinate_addition"),
        ("H2O", "O", "AlCl3", "Cl[Al](Cl)Cl", "coordinate_addition"),
        ("F", "[F]", "SiH4", "[SiH4]", "substitution"),
        ("F-", "[F-]", "CH3Cl", "CCl", "substitution"),
        ("F", "[F]", "SiH4", "[2H][Si]([2H])([2H])[2H]", "radical_abstraction"),
    ],
)
def test_explicit_graph_recipes_and_replay(left, left_smiles, right, right_smiles, process):
    pytest.importorskip("rdkit.Chem")
    a = bind_structure(parse_state_id(left), left_smiles)
    b = bind_structure(parse_state_id(right), right_smiles)
    edits = [item for item in pair_edits(a, b, 1) if item is not None and item.process == process]
    assert edits
    for edit in edits:
        assert (
            validate_graph_transformation(
                (a, b), edit.products, edit.transformation, process=process
            )
            is True
        )


@pytest.mark.parametrize(
    ("formula", "structure", "product", "max_atoms"),
    [
        ("H2", "[2H][2H]", "[1H][2H]", 2),
        ("SiH4", "[28Si]([2H])([2H])([2H])[2H]", "[1H][28Si]([2H])([2H])[2H]", 5),
    ],
)
def test_labelled_atom_exchange_keeps_maps_and_produces_a_saved_target(
    tmp_path, formula, structure, product, max_atoms
):
    pytest.importorskip("rdkit.Chem")
    case = Case(
        "isotope exchange",
        (formula,),
        Conditions(collision_energy_eV=1.0, collision_energy_frame="com"),
        limits=Limits(max_atoms=max_atoms, max_depth=1),
        supplies=("H",),
        structures={formula: structure, "H": "[1H]"},
    )
    result = analyze(case, EvidenceCatalog())
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
    exchange = next(
        reaction for reaction in saved["reactions"] if reaction["process"] == "isotope_exchange"
    )
    by_id = {state["id"]: state for state in saved["states"]}
    products = [by_id[term["species"]] for term in exchange["products"]]
    assert {state["structure"] for state in products} == {f"smiles:{product}", "smiles:[2H]"}
    target = next(state["id"] for state in products if state["structure"] == f"smiles:{product}")
    assert exchange["id"] in saved["pathways"]["conditioned"]["producer_ids"][target]
    assessments = exchange["assessments"]
    assert assessments["conservation"]["verdict"] == "pass"
    assert assessments["consistency"]["verdict"] == "pass"
    assert assessments["energy"]["verdict"] == "unknown"

    reaction = result.candidates.reactions[exchange["id"]]
    assert not any(
        other.equation_key == reaction.equation_key
        and other.process in {"substitution", "radical_abstraction"}
        for other in result.candidates.reactions.values()
    )
    if formula == "SiH4":
        assert any(
            item["process"] == "radical_abstraction"
            and any(
                by_id[term["species"]]["structure"] == "smiles:[1H][2H]"
                for term in item["products"]
            )
            for item in saved["reactions"]
        )
    declared = reaction.transformation["alternatives"][0]
    attacker, centre, leaving = declared["edits"][0]["atoms"]
    wrong_roles = {
        **declared,
        "edits": [{"action": "isotope_exchange", "atoms": [leaving, centre, attacker]}],
    }
    wrong = replace(reaction, transformation=wrong_roles)
    assert consistency_claim(wrong, result.candidates).verdict == "fail"
    unmapped = replace(reaction, transformation={})
    assert consistency_claim(unmapped, result.candidates).verdict == "unknown"


@pytest.mark.parametrize("incoming", ["[2H]", "[H]"])
def test_atom_diatom_exchange_does_not_infer_an_unlabelled_or_unchanged_isotope(incoming):
    pytest.importorskip("rdkit.Chem")
    atom = bind_structure(parse_state_id("H"), incoming)
    molecule = bind_structure(parse_state_id("H2"), "[2H][2H]")
    edits = list(pair_edits(atom, molecule, 1))
    assert all(item is None or item.process != "isotope_exchange" for item in edits)


def test_polyatomic_isotope_exchange_requires_a_connected_neutral_molecule():
    pytest.importorskip("rdkit.Chem")
    atom = bind_structure(parse_state_id("H"), "[1H]")
    disconnected = bind_structure(parse_state_id("HeSiH4"), "[28Si]([2H])([2H])([2H])[2H].[4He]")
    edits = list(pair_edits(atom, disconnected, 1))
    assert all(item is None or item.process != "isotope_exchange" for item in edits)


def test_explicit_fragment_cuts_and_dative_reversal_replay_with_atom_maps():
    pytest.importorskip("rdkit.Chem")
    ethane = bind_structure(parse_state_id("C2H6"), "CC")
    donor = bind_structure(parse_state_id("NH3"), "N")
    acceptor = bind_structure(parse_state_id("BCl3"), "ClB(Cl)Cl")
    adduct = next(
        edit.products[0]
        for edit in pair_edits(donor, acceptor, 1)
        if edit is not None and edit.process == "coordinate_addition"
    )
    literal_dative = bind_structure(candidate_state({"N": 1, "H": 3, "Cu": 1}, 1), "N->[Cu+]")
    for parent in (ethane, adduct, literal_dative):
        edits = [edit for edit in fragment_edits(parent, 1) if edit is not None]
        assert edits
        counts = {len(edit.products) for edit in edits}
        assert {2, 3} <= counts
        assert all(2 <= count <= sum(parent.composition.values()) for count in counts)
        for edit in edits:
            assert sum(state.charge for state in edit.products) == parent.charge
            assert (
                validate_graph_transformation(
                    (parent,), edit.products, edit.transformation, process="dissociation"
                )
                is True
            )
    originals = {structure_key(donor), structure_key(acceptor)}
    reversals = [
        edit
        for edit in fragment_edits(adduct, 1)
        if edit is not None
        and any(change["action"] == "coordinate_break" for change in edit.transformation["edits"])
    ]
    assert reversals
    assert any({structure_key(state) for state in edit.products} == originals for edit in reversals)
    assert all(sum(state.charge for state in edit.products) == adduct.charge for edit in reversals)
    assert any(
        change.get("bond") == "DATIVE"
        for edit in fragment_edits(literal_dative, 1)
        if edit is not None
        for change in edit.transformation["edits"]
    )


def test_external_graph_target_inventory_and_mapped_nuclides_must_agree():
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(parse_state_id("H2"), "[2H][2H]")
    edit = next(edit for edit in fragment_edits(parent, 1) if edit is not None)
    for species, smiles in (("CH4", "[CH3]"), ("CH3+", "[CH3]")):
        record = snapshot_state(
            {"species": species, "phase": "gas", "structure": "smiles:" + smiles}, {}
        )
        assert record is not None
        with pytest.raises(ValueError, match="SMILES composition or charge contradicts"):
            structure_key(record.candidate)
    assert validate_graph_transformation((parent,), edit.products, edit.transformation) is True
    mapped = edit.transformation["products"]
    wrong = [
        {**part, "mapped_smiles": part["mapped_smiles"].replace("[2H:", "[H:")} for part in mapped
    ]
    assert (
        validate_graph_transformation(
            (parent,), edit.products, {**edit.transformation, "products": wrong}
        )
        is False
    )
    unlabelled = candidate_state({"H": 1}, 0)
    unresolved = {
        **edit.transformation,
        "products": [{**part, "state": unlabelled.id} for part in mapped],
    }
    assert validate_graph_transformation((parent,), (unlabelled, unlabelled), unresolved) is None
