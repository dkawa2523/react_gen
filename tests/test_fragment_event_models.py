"""Finite fragment events preserve charge-model boundaries and physical roles."""

from dataclasses import replace

import pytest
from quantity_helpers import expand_case

from reactgen.balance import conservation
from reactgen.case import Case, Limits, RequestedReaction, Screening
from reactgen.chemistry import (
    candidate_state,
    composition_partitions,
    electron_state,
    parse_state_id,
)
from reactgen.evidence import EvidenceCatalog
from reactgen.export import document, read, write
from reactgen.generate import expand
from reactgen.model import ELECTRON, Term
from reactgen.pipeline import analyze
from reactgen.process import (
    canonical_event_reaction,
    checked_balance,
    equation_assessment,
    retained_event_equivalence,
    unresolved_event_groups,
)
from reactgen.records import StateRecord
from reactgen.structure import (
    StructureUnavailable,
    bind_structure,
    fragment_edits,
    validate_graph_transformation,
)
from reactgen.transformations import combine_transformations, transformation_witnesses

LIMITS = Limits(
    max_depth=1, max_atoms=5, max_species=200, max_reactions=5000, max_candidate_trials=30000
)


def test_complete_atomization_is_an_unordered_partition_not_an_invented_graph():
    partitions = list(composition_partitions({"N": 1, "H": 3}, 4))
    assert len(partitions) == 1
    assert sorted(tuple(part.items()) for part in partitions[0]) == [
        (("H", 1),),
        (("H", 1),),
        (("H", 1),),
        (("N", 1),),
    ]
    assert list(composition_partitions({"N": 1, "H": 3}, 5)) == []
    for count in (2, 3, 4):
        found = list(composition_partitions({"C": 1, "H": 4}, count))
        keys = {tuple(tuple(sorted(part.items())) for part in row) for row in found}
        assert len(keys) == len(found)
        for row in found:
            assert all(row)
            assert {atom: sum(part.get(atom, 0) for part in row) for atom in ("C", "H")} == {
                "C": 1,
                "H": 4,
            }


@pytest.mark.parametrize(
    ("process", "equation"),
    [
        ("collision_induced_dissociation", "He+ + NH3 -> He+ + N + 3 H"),
        ("dissociative_charge_transfer", "He+ + NH3 -> He + N+ + 3 H"),
        ("collision_ionization", "He+ + NH3 -> He+ + N+ + 3 H + e"),
        ("ion_pair_formation", "He+ + NH3 -> He+ + N+ + H- + 2 H"),
    ],
)
def test_public_analysis_generates_four_fragment_heavy_exits(process, equation):
    result = analyze(
        Case(
            "four fragments",
            ("NH3",),
            supplies=("He+",),
            limits=LIMITS,
            screening=Screening(families=("ion",), processes=(f"ion:{process}",), layers=()),
        ),
        EvidenceCatalog(),
    )
    expected = RequestedReaction(equation, process).candidate
    assert expected.id in result.candidates.reactions
    assert {
        result.evaluation.reaction_assessments[expected.id][name].verdict
        for name in ("conservation", "consistency")
    } == {"pass"}


def test_neutral_parent_ion_pair_and_cid_are_one_event_with_two_search_categories():
    result = expand_case(
        Case(
            "generation",
            ("NH3", "He"),
            limits=LIMITS,
            screening=Screening(
                families=("neutral",),
                processes=("ion_pair_formation", "collision_induced_dissociation"),
            ),
        )
    )
    expected = RequestedReaction("He + NH3 -> He + N+ + H- + 2 H", "ion_pair_formation")
    matching = [
        row
        for row in result.reactions.values()
        if row.equation_key == expected.candidate.equation_key
    ]
    assert len(matching) == 1
    assert matching[0].process == "ion_pair_formation"


def test_single_electron_generation_does_not_hide_double_charge_or_multiple_pairs_in_fragments():
    result = expand_case(
        Case(
            "generation",
            ("NH3",),
            limits=LIMITS,
            supplies=("e", "NH3+", "NH3-"),
            screening=Screening(
                families=("electron",),
                processes=(
                    "dissociation",
                    "dissociative_ionization",
                    "dissociative_attachment",
                    "dissociative_recombination",
                    "dissociative_detachment",
                    "ion_pair_formation",
                ),
            ),
        )
    )
    assert any(
        sum(t.n for t in row.products if t.species != ELECTRON) == 4
        for row in result.reactions.values()
    )
    for row in result.reactions.values():
        positive = sum(
            max(result.states[t.species].charge, 0) * t.n
            for t in row.products
            if t.species != ELECTRON
        )
        negative = sum(
            max(-result.states[t.species].charge, 0) * t.n
            for t in row.products
            if t.species != ELECTRON
        )
        emitted = sum(t.n for t in row.products if t.species == ELECTRON)
        assert positive <= 1
        assert negative <= 1
        assert emitted in (0, 1, 2)
        if positive and negative:
            assert row.process in {
                "ion_pair_formation",
                "dissociative_recombination",
                "dissociative_detachment",
            }
        assert conservation(row.reactants, row.products, result.states).charge_conserved


@pytest.mark.parametrize(
    ("equation", "process"),
    [
        ("e + NH3 -> e + N+ + H+ + 2 H-", "ion_pair_formation"),
        ("e + NH3 -> 3 e + N+ + 2 H+ + H-", "dissociative_ionization"),
        ("He+ + Ne- -> He- + Ne+", "charge_exchange"),
    ],
)
def test_conservation_does_not_approve_unimplemented_multiple_electron_models(equation, process):
    request = RequestedReaction(equation, process)
    result = analyze(
        Case(
            "model extent",
            ("NH3", "He", "Ne"),
            reactions=(request,),
            limits=LIMITS,
            screening=Screening(
                families=(request.candidate.family,), processes=(process,), layers=()
            ),
        ),
        EvidenceCatalog(),
    )
    checks = result.evaluation.reaction_assessments[request.candidate.id]
    assert checks["conservation"].verdict == "pass"
    assert checks["consistency"].verdict != "pass"


@pytest.mark.parametrize(
    ("collider", "process"),
    [("e", "dissociation"), ("He", "collision_induced_dissociation")],
)
def test_unsupported_charge_partition_is_unknown_in_both_collision_families(collider, process):
    request = RequestedReaction(f"{collider} + NH3^2+ -> {collider} + N+ + H+ + 2 H", process)
    result = analyze(
        Case(
            "unsupported fragment model",
            ("He",),
            supplies=("e", "NH3^2+"),
            reactions=(request,),
            limits=LIMITS,
            screening=Screening(
                families=(request.candidate.family,), processes=(process,), layers=()
            ),
        ),
        EvidenceCatalog(),
    )
    checks = result.evaluation.reaction_assessments[request.candidate.id]
    assert checks["conservation"].verdict == "pass"
    assert checks["consistency"].verdict == "unknown"
    assert request.candidate.id not in document(result)["pathways"]["conditioned"]["excluded"]


def test_valid_graph_edit_does_not_supply_an_unsupported_electron_partition_model():
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(candidate_state({"N": 1, "H": 3}, 2), "[N+2]([H])([H])[H]")
    edit = next(item for item in fragment_edits(parent, 1) if item is not None)
    assert (
        validate_graph_transformation(
            (parent,), edit.products, edit.transformation, process="dissociation"
        )
        is True
    )
    request = RequestedReaction(
        f"e + {parent.id} -> e + " + " + ".join(state.id for state in edit.products),
        "dissociation",
    )
    reaction = replace(request.candidate, transformation=edit.transformation)
    states = {state.id: state for state in (parent, electron_state(), *edit.products)}
    checks, _ = equation_assessment(reaction, states, checked_balance(reaction, states))
    assert checks.verdict == "unknown"


def test_proved_level_description_has_one_canonical_identity():
    upper = candidate_state({"Ar": 1}, 0, "electronic", label="upper", scope="level")
    request = RequestedReaction(f"{upper.id} + He -> Ar + He", "level_transfer")
    canonical = RequestedReaction(f"{upper.id} + He -> Ar + He", "quenching")
    case = Case(
        "level identity",
        ("He",),
        supplies=(upper.id,),
        reactions=(request,),
        limits=LIMITS,
        screening=Screening(families=("neutral",), processes=("quenching",), layers=()),
    )
    result = analyze(case, EvidenceCatalog())
    matching = [
        r
        for r in result.candidates.reactions.values()
        if r.equation_key == request.candidate.equation_key
    ]
    assert [r.id for r in matching] == [canonical.candidate.id]
    assert result.candidates.reaction_aliases[request.candidate.id] == canonical.candidate.id


def test_unresolved_direction_is_not_a_classification_alias():
    upper = candidate_state({"Ar": 1}, 0, "electronic", label="upper", scope="hypothesis")
    lower = candidate_state({"Ar": 1}, 0, "electronic", label="lower", scope="hypothesis")
    request = RequestedReaction(f"{upper.id} + He -> {lower.id} + He", "level_transfer")
    states = {state.id: state for state in request.states}
    generic = canonical_event_reaction(request.candidate, states)
    directional = canonical_event_reaction(replace(request.candidate, process="quenching"), states)
    assert generic.key != directional.key


def test_unproved_same_exit_descriptions_remain_candidates_with_an_overlap_requirement():
    upper = candidate_state({"Ar": 1}, 0, "electronic", label="upper", scope="hypothesis")
    lower = candidate_state({"Ar": 1}, 0, "electronic", label="lower", scope="hypothesis")
    equation = f"{upper.id} + He -> {lower.id} + He"
    requests = tuple(
        RequestedReaction(equation, process) for process in ("level_transfer", "quenching")
    )
    result = analyze(
        Case(
            "unproved event identity",
            ("He",),
            supplies=(upper.id,),
            reactions=requests,
            limits=LIMITS,
            screening=Screening(families=("neutral",), layers=()),
        ),
        EvidenceCatalog(),
    ).candidates
    requested_ids = {request.candidate.id for request in requests}
    assert requested_ids <= result.reactions.keys()
    assert any(
        set(group["reaction_ids"]) == requested_ids for group in result.event_overlap_unresolved
    )
    assert all(identifier not in result.reaction_aliases for identifier in requested_ids)
    chosen = [result.reactions[next(iter(requested_ids))]]
    assert unresolved_event_groups(chosen) == []


def test_elastic_and_resonant_charge_exchange_are_distinct_without_an_event_overlap_group():
    result = expand_case(
        Case(
            "generation",
            ("Ne",),
            limits=LIMITS,
            supplies=("Ne+",),
            screening=Screening(
                families=("ion",), processes=("elastic", "resonant_charge_exchange")
            ),
        )
    )
    expected = RequestedReaction("Ne+ + Ne -> Ne + Ne+", "resonant_charge_exchange")
    matching = [
        row
        for row in result.reactions.values()
        if row.equation_key == expected.candidate.equation_key
    ]
    assert {row.process for row in matching} == {"elastic", "resonant_charge_exchange"}
    assert unresolved_event_groups(matching) == []


def test_graph_and_inventory_h_transfer_share_one_retained_event_and_request_binding(monkeypatch):
    pytest.importorskip("rdkit.Chem")
    hydrogen = bind_structure(parse_state_id("H"), "[H]")
    methane = bind_structure(parse_state_id("CH4"), "C")
    molecule = bind_structure(parse_state_id("H2"), "[H][H]")
    methyl = bind_structure(parse_state_id("CH3"), "[CH3]")
    request = RequestedReaction(
        f"{hydrogen.id} + {methane.id} -> {molecule.id} + {methyl.id}", "net_group_transfer"
    )
    supplied = (replace(state, classes=frozenset({"feed"})) for state in (hydrogen, methane))
    result = expand(
        tuple(supplied),
        LIMITS,
        [],
        known_states=(molecule, methyl),
        requested=(request,),
        families=("neutral",),
        processes=("net_group_transfer", "radical_abstraction"),
    )
    matching = [
        r for r in result.reactions.values() if r.equation_key == request.candidate.equation_key
    ]
    assert len(matching) == 1
    assert matching[0].process == "radical_abstraction"
    assert result.reaction_aliases[request.candidate.id] == matching[0].id
    assert request.candidate.id not in result.reactions
    assert all(target in result.reactions for target in result.reaction_aliases.values())
    retained = matching[0]
    witnesses = transformation_witnesses(retained.transformation)
    graphs = tuple(item for item in witnesses if item.get("kind") == "graph_edit")
    projections = tuple(item for item in witnesses if item.get("resolution") == "graph_projection")
    assert graphs
    assert projections
    conflicting = replace(
        request.candidate,
        transformation=graphs[0] | {"donor": projections[0]["acceptor"]},
    )
    assert canonical_event_reaction(conflicting, result.states).process == "net_group_transfer"

    def unavailable():
        raise StructureUnavailable("optional graph engine is absent on cold read")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert retained_event_equivalence(request.candidate, retained, result.states)
    for original in (
        {"notes": "source-only annotation"},
        projections[0] | {"notes": "an inventory explanation", "resolution": "inventory"},
        graphs[0] | {"notes": "a graph explanation"},
    ):
        assert retained_event_equivalence(
            replace(request.candidate, transformation=original), retained, result.states
        )
    for original in (
        projections[0] | {"group_charge": 1},
        projections[0] | {"group_charge": False},
        projections[0] | {"group": {"H": True}},
        graphs[0] | {"donor": projections[0]["acceptor"]},
        graphs[0] | {"edits": [{"action": "hydrogen_transfer", "atoms": None}]},
        graphs[0] | {"reactant_graphs": [{"state": None, "mapped_smiles": "invalid"}]},
    ):
        assert not retained_event_equivalence(
            replace(request.candidate, transformation=original), retained, result.states
        )
    graph_claim = graphs[0] | {"edits": [{"action": "hydrogen_transfer", "atoms": [101, 102, 103]}]}
    assert not retained_event_equivalence(
        replace(request.candidate, transformation=graph_claim), retained, result.states
    )
    for declaration in (combine_transformations(graphs), combine_transformations(projections)):
        assert not retained_event_equivalence(
            request.candidate, replace(retained, transformation=declaration), result.states
        )
    invalid = projections[0] | {"group_charge": 1}
    assert not retained_event_equivalence(
        request.candidate,
        replace(retained, transformation=combine_transformations((*graphs, invalid))),
        result.states,
    )
    assert not retained_event_equivalence(
        replace(request.candidate, process="substitution"), retained, result.states
    )


def test_graph_fragmentation_exact_multiplicity_matches_grouped_and_split_terms(monkeypatch):
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(parse_state_id("CH4"), "[H]C([H])([H])[H]")
    result = analyze(
        Case(
            "mapped atomization",
            ("CH4",),
            limits=LIMITS,
            supplies=("e",),
            structures={"CH4": parent.structure.removeprefix("smiles:")},
            screening=Screening(families=("electron",), processes=("dissociation",), layers=()),
        ),
        EvidenceCatalog(),
    )
    graph_exits = [
        row
        for row in result.candidates.reactions.values()
        if sum(t.n for t in row.products if t.species != ELECTRON) > 3
        and any(w.get("kind") == "graph_edit" for w in transformation_witnesses(row.transformation))
    ]
    assert graph_exits
    for row in graph_exits:
        assert result.evaluation.reaction_assessments[row.id]["consistency"].verdict == "pass"
    atomized = next(row for row in graph_exits if any(t.n == 4 for t in row.products))
    split = replace(
        atomized,
        products=tuple(
            piece
            for term in atomized.products
            for piece in ((Term(term.species, 3), Term(term.species)) if term.n == 4 else (term,))
        ),
    )
    assert split.key == atomized.key
    indexed = result.candidates.states
    checks, _ = equation_assessment(split, indexed, checked_balance(split, indexed))
    assert checks.verdict == "pass"

    huge = replace(
        atomized,
        reactants=tuple(Term(term.species, term.n * 10**12) for term in atomized.reactants),
        products=tuple(Term(term.species, term.n * 10**12) for term in atomized.products),
    )

    def unexpected_replay(*args, **kwargs):
        pytest.fail("finite graph declarations must reject unequal counts before replay")

    monkeypatch.setattr("reactgen.process.validate_graph_transformation", unexpected_replay)
    checks, _ = equation_assessment(huge, indexed, checked_balance(huge, indexed))
    assert checks.verdict == "fail"


def test_saved_graph_event_binding_does_not_require_the_optional_engine_again(
    tmp_path, monkeypatch
):
    pytest.importorskip("rdkit.Chem")
    hydrogen = bind_structure(parse_state_id("H"), "[H]")
    methane = bind_structure(parse_state_id("CH4"), "C")
    molecule = bind_structure(parse_state_id("H2"), "[H][H]")
    methyl = bind_structure(parse_state_id("CH3"), "[CH3]")
    request = RequestedReaction(
        f"{hydrogen.id} + {methane.id} -> {molecule.id} + {methyl.id}", "net_group_transfer"
    )
    analysis = analyze(
        Case(
            "saved graph binding",
            ("H", "CH4"),
            structures={"H": "[H]", "CH4": "C"},
            reactions=(request,),
            limits=LIMITS,
            screening=Screening(
                families=("neutral",),
                processes=("net_group_transfer", "radical_abstraction"),
                layers=(),
            ),
        ),
        EvidenceCatalog(
            state_records=tuple(
                StateRecord(identifier, state, candidate_scope="nominate")
                for identifier, state in (("molecule", molecule), ("methyl", methyl))
            )
        ),
    )
    saved = write(tmp_path, analysis)
    retained = saved["metadata"]["reaction_aliases"][request.candidate.id]
    assert retained in {row["id"] for row in saved["reactions"]}

    def unavailable():
        raise StructureUnavailable("optional graph engine is absent on cold read")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert read(tmp_path) == saved
