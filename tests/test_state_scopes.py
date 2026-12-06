"""State extent is independent of lifetime, population closure and feed origin."""

import json
import subprocess
import sys
from copy import deepcopy
from dataclasses import asdict, replace

import pytest
from quantity_helpers import expand_case

from reactgen import export
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, parse_equation, parse_state_id
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog, reaction_record_candidate
from reactgen.model import CandidateSet, CandidateState, ReactionDeclaration, reaction_id
from reactgen.pipeline import analyze
from reactgen.reaction_selection import model_representation
from reactgen.record_codec import saved_scientific_record, scientific_record_payload
from reactgen.records import (
    Property,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    normalized_dataset,
    scientific_reaction_content,
)
from reactgen.result_validation import validate_result
from reactgen.structure import (
    internal_state_change,
    physical_state_key,
    state_domains_overlap,
    state_reference_id,
)


def test_electronic_term_does_not_fill_rovibrational_assignment():
    term = parse_state_id("N2(A)")
    assert term is not None
    assert term.state.kind == "electronic"
    assert term.state.scope == "term"
    assert term.state.label == "A"
    resolved = parse_state_id("CO(v=0, J=1)")
    assert resolved is not None
    assert resolved.state.kind == "rovibronic"
    assert resolved.state.scope == "level"
    assert not state_domains_overlap(term, resolved)


def test_lifetime_properties_do_not_create_new_identified_levels():
    level = parse_state_id("Ar(1s5)")
    assert level is not None
    metastable = replace(level, classes=level.classes | {"metastable"})
    assert metastable.id == level.id
    assert metastable.key == level.key
    assert state_domains_overlap(level, metastable)
    broad = parse_state_id("Ar@metastable")
    radiative = parse_state_id("Ar@resonant")
    assert broad is not None
    assert radiative is not None
    assert broad.state.scope == radiative.state.scope == "hypothesis"
    assert broad.state.kind == radiative.state.kind == "electronic"
    assert broad.key != radiative.key


def test_composition_and_internal_extent_are_separate_claims():
    fragment = candidate_state({"C": 1, "F": 2}, 1, "unspecified", identity_scope="composition")
    assert fragment.identity_scope == "composition"
    assert fragment.state.kind == "unspecified"
    assert fragment.state.scope == "hypothesis"
    assert parse_state_id(fragment.id) == fragment
    with pytest.raises(ValueError, match="composition hypothesis"):
        candidate_state({"C": 1, "F": 2}, 1, "electronic", identity_scope="composition")
    with pytest.raises(ValueError, match="unsupported internal-state kind"):
        CandidateState("composition")
    assert parse_state_id("Ar@4s;resolution=lumped") is None


def _row(state):
    return asdict(state)


def _branch(identifier, state):
    return {
        "id": identifier,
        "family": "electron",
        "process": "attested",
        "reactants": [{"species": "e", "n": 1}],
        "products": [{"species": state.id, "n": 1}],
    }


def test_numerical_population_cannot_use_an_undefined_excitation_extent():
    state = parse_state_id("N2*")
    electron = parse_state_id("e")
    assert state is not None
    assert electron is not None
    payload = {"states": [_row(state), _row(electron)]}
    branches = [_branch("hypothesis", state)]
    candidate = model_representation(payload, branches, None)
    assert candidate["status"] == "unchanged"
    numerical = model_representation(payload, branches, None, require_population_choice=True)
    assert numerical["status"] == "unresolved"
    assert numerical["issues"][0]["reason"] == "population_extent_undefined"


def test_named_term_and_qualified_component_are_overlapping_populations():
    term = parse_state_id("N2(A)")
    level = parse_state_id("N2(A, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    electron = parse_state_id("e")
    assert term is not None
    assert level is not None
    assert electron is not None
    assert state_domains_overlap(term, level)
    payload = {"states": [_row(state) for state in (term, level, electron)]}
    representation = model_representation(
        payload,
        [_branch("term", term), _branch("level", level)],
        None,
        require_population_choice=True,
    )
    assert representation["status"] == "unresolved"
    assert representation["issues"][0]["reason"] == "population_representation_not_selected"
    unrelated = parse_state_id("N2(a, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    assert unrelated is not None
    assert not state_domains_overlap(term, unrelated)


def test_ground_role_does_not_create_a_transition_between_identical_full_assignments():
    label = "X, v=0, J=0, e, +, hundb:Fi=1, hundb:N=0"
    ground = candidate_state({"H": 2}, 0, "ground", label=label, scope="level")
    resolved = candidate_state({"H": 2}, 0, "rovibronic", label=label, scope="level")
    assert ground.id != resolved.id
    assert state_domains_overlap(ground, resolved)
    assert not internal_state_change(ground, resolved)
    unassigned_ground = candidate_state({"H": 2}, 0, "ground", label="v=0, J=0", scope="level")
    unassigned_term = candidate_state({"H": 2}, 0, "rovibronic", label="v=0, J=0", scope="level")
    assert not state_domains_overlap(unassigned_ground, unassigned_term)


@pytest.mark.parametrize("gas", ["Ar", "Ne", "O"])
def test_generated_atomic_ions_receive_finite_excitation_alternatives_without_becoming_feed(gas):
    generated = expand_case(
        Case(
            "generation",
            (gas,),
            supplies=("e",),
            limits=Limits(max_atoms=1, max_depth=2),
            screening=Screening(families=("electron",), processes=("ionization", "excitation")),
        )
    )
    excited = parse_state_id(f"{gas}+*")
    assert excited is not None
    state = generated.states[excited.id]
    assert state.state.scope == "hypothesis"
    assert state.state.lifetime_class == "unspecified"
    assert "feed" not in state.classes
    assert any(
        reaction.process == "excitation"
        and state.id in {term.species for term in reaction.products}
        for reaction in generated.reactions.values()
    )


def test_molecular_ion_uses_its_own_known_terms_without_copying_neutral_terms():
    ground = parse_state_id("N2+")
    upper = parse_state_id("N2+(B)")
    assert ground is not None
    assert upper is not None
    generated = expand_case(
        Case(
            "generation",
            ("N2",),
            supplies=("e",),
            limits=Limits(max_atoms=2, max_depth=2),
            screening=Screening(families=("electron",), processes=("ionization", "excitation")),
        ),
        known_states=(ground, upper),
    )
    assert upper.id in generated.states
    assert "feed" not in generated.states[upper.id].classes
    assert generated.states[upper.id].state.scope == "term"
    assert any(
        reaction.process == "excitation"
        and ground.id in {term.species for term in reaction.reactants}
        and upper.id in {term.species for term in reaction.products}
        for reaction in generated.reactions.values()
    )


def test_unresolved_event_descriptions_require_one_numerical_choice():
    neutral = parse_state_id("Ar")
    electron = parse_state_id("e")
    assert neutral is not None
    assert electron is not None
    reactions = [_branch("one", neutral), _branch("two", neutral)]
    group = {
        "reaction_ids": ["one", "two"],
        "process_descriptions": ["first", "second"],
        "reason": "event_role_equivalence_unresolved",
        "next_action": "Specify event roles.",
    }
    payload = {
        "states": [_row(neutral), _row(electron)],
        "metadata": {"event_overlap_unresolved": [group]},
    }
    both = model_representation(payload, reactions, None, require_population_choice=True)
    assert both["status"] == "unresolved"
    assert both["issues"][0]["reason"] == "event_role_equivalence_unresolved"
    one = model_representation(payload, reactions[:1], None, require_population_choice=True)
    assert one["status"] == "unchanged"
    available_one = model_representation(
        payload, reactions, None, usable_ids={"one"}, require_population_choice=True
    )
    assert available_one["status"] == "unchanged"


def test_source_event_description_is_preserved_when_used_as_a_verified_event():
    parsed = parse_equation("Ar+ + F2 -> Ar+ + F+ + F-")
    assert parsed is not None
    equation, states = parsed
    source = ReactionRecord(
        "synthetic-pair",
        equation,
        states=states,
        family="ion",
        process="collision_induced_dissociation",
    )
    original = scientific_reaction_content(source)
    catalog = EvidenceCatalog(reaction_records=(source,))
    fingerprint = catalog.fingerprint
    event = reaction_record_candidate(source)
    assert event.process == "ion_pair_formation"
    assert source.process == "collision_induced_dissociation"
    assert scientific_reaction_content(source) == original
    assert EvidenceCatalog(reaction_records=(source,)).fingerprint == fingerprint


def test_total_internal_difference_is_a_distinct_reaction_quantity_definition():
    parsed = parse_equation("e + N2 -> e + N2(A)")
    assert parsed is not None
    equation, states = parsed
    full = ReactionRecord(
        "full-internal",
        equation,
        states=states,
        family="electron",
        process="excitation",
        energy_properties={
            "delta_e_eV": Property(1, "eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
        },
    )
    restored = saved_scientific_record(scientific_record_payload(full))
    assert isinstance(restored, ReactionRecord)
    assert restored.energy_properties["delta_e_eV"].definition == TOTAL_INTERNAL_STATE_DIFFERENCE
    reference = replace(
        full,
        energy_properties={"delta_e_eV": Property(1, "eV", definition="products_minus_reactants")},
    )
    assert scientific_reaction_content(full) != scientific_reaction_content(reference)
    with pytest.raises(ValueError, match="belongs to a reaction"):
        StateRecord(
            "not-a-full-rovib-level",
            states[-1],
            properties={
                "excitation_energy_eV": Property(
                    1, "eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
                )
            },
        )


_FULL_GROUND = "X, v=0, J=0, e, +, hundb:Fi=1, hundb:N=0"


@pytest.mark.parametrize("composition", [{"H": 1}, {"H": 2}, {"H": 3}, {"H": 2, "O": 1}])
def test_complete_diatomic_identity_is_shared_by_evidence_and_comparison(composition):
    ground = candidate_state(composition, 0, "ground", label=_FULL_GROUND, scope="level")
    level = candidate_state(composition, 0, "rovibronic", label=_FULL_GROUND, scope="level")
    catalog = EvidenceCatalog(state_records=(StateRecord(ground.id, ground),))
    same = sum(composition.values()) == 2
    assert (catalog.state(level).match == "exact") is same
    assert (physical_state_key(ground) == physical_state_key(level)) is same
    assert (state_reference_id(ground.id) == state_reference_id(level.id)) is same
    assert ground.id != level.id


@pytest.mark.parametrize("reverse", [False, True])
def test_complete_level_keeps_a_finite_ground_representative_and_raw_source(tmp_path, reverse):
    ground = candidate_state({"H": 2}, 0, "ground", label=_FULL_GROUND, scope="level")
    level = candidate_state({"H": 2}, 0, "rovibronic", label=_FULL_GROUND, scope="level")
    source = StateRecord(
        "measured-point",
        level,
        candidate_scope="reference_only",
        properties={"mass_amu": Property(2.1, "u", tier="reviewed", review_scope=("mass_amu",))},
        source_declaration={"species": level.id},
    )
    catalog = EvidenceCatalog(state_records=(source,))
    fingerprint = catalog.fingerprint
    supplied = (level.id, ground.id) if reverse else (ground.id, level.id)
    result = analyze(
        Case(
            "same point",
            ("H2",),
            supplies=supplied,
            screening=Screening(families=(), layers=()),
            limits=Limits(max_atoms=2),
        ),
        catalog,
    )
    assert ground.id in result.candidates.states
    assert level.id not in result.candidates.states
    assert result.bind_request(DataRequest(level.id, "mass_amu")).target == ground.id
    assert result.query(DataRequest(level.id, "mass_amu")).document()["value"] == 2.1
    assert catalog.fingerprint == fingerprint
    assert catalog.state_records[0].candidate.id == level.id
    saved = export.write(tmp_path / "result", result)
    assert export.read(tmp_path / "result", verify_views=True) == saved
    row = next(row for row in saved["states"] if row["id"] == ground.id)
    assert row["evidence"]["records"][0]["candidate"]["id"] == level.id
    assert row["evidence"]["records"][0]["source_declaration"] == {"species": level.id}


def test_an_observable_keeps_its_original_event_description_when_archived(tmp_path):
    channel = RequestedReaction("Ar+ + F2 -> Ar+ + F+ + F-", "ion_pair_formation")
    observable = ReactionObservable(
        1.0,
        "eV",
        definition="standard_reaction_enthalpy",
        reaction_conditions=StandardReactionConditions(300, 100000),
    )
    source = ReactionRecord(
        "observable-event",
        channel.candidate.equation_key,
        states=channel.states,
        family="ion",
        process="collision_induced_dissociation",
        channel_scope="energy_relation",
        energy_properties={"delta_h_standard_eV": observable},
    )
    result = analyze(
        Case(
            "observable alias",
            ("Ar", "F2"),
            supplies=("Ar+",),
            reactions=(channel,),
            screening=Screening(families=("ion",), processes=("ion_pair_formation",), layers=()),
            limits=Limits(max_atoms=2, max_depth=1, max_reactions=100),
        ),
        EvidenceCatalog(reaction_records=(source,)),
    )
    saved = export.write(tmp_path / "result", result)
    assert export.read(tmp_path / "result", verify_views=True) == saved
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    assert row["evidence"]["observable_records"][0]["process"] == source.process


def test_reference_only_ground_value_does_not_supply_a_ground_population():
    ground = candidate_state({"H": 2}, 0, "ground", label=_FULL_GROUND, scope="level")
    level = candidate_state({"H": 2}, 0, "rovibronic", label=_FULL_GROUND, scope="level")
    result = analyze(
        Case(
            "reference only",
            ("H2",),
            supplies=(level.id,),
            screening=Screening(families=(), layers=()),
            limits=Limits(max_atoms=2),
        ),
        EvidenceCatalog(state_records=(StateRecord(ground.id, ground),)),
    )
    assert level.id in result.candidates.states
    assert ground.id not in result.candidates.states
    assert ground.id not in result.target_aliases
    assert result.evaluation.state_evidence[level.id].records[0].candidate.id == ground.id


@pytest.mark.parametrize("description", ["level_transfer", "quenching"])
def test_original_overlay_target_follows_a_proved_event_alias(tmp_path, description):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", description)
    dataset = normalized_dataset(
        {
            "id": "original-rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "parameters": {"value": 1e-16},
            "unit": "m3/s",
            "reaction_order": 2,
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
            "reaction": channel.equation,
            "type": channel.process,
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 250,
                "maximum": 350,
                "unit": "K",
            },
        }
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: (dataset,)})
    fingerprint = catalog.fingerprint
    result = analyze(
        Case(
            "event alias",
            ("N2", "Ar"),
            supplies=("N2@v1=1",),
            reactions=(channel,),
            conditions=Conditions(gas_temperature_K=300),
            screening=Screening(families=("neutral",), processes=(description,), layers=()),
            limits=Limits(max_depth=1, max_atoms=3),
        ),
        catalog,
    )
    value = result.query(DataRequest(channel.candidate.id, "rate_coefficient")).document()
    assert value["status"] == "available", value
    assert value["value"] == 1e-16
    retained = result.target_aliases[channel.candidate.id]
    assert result.candidates.reactions[retained].process == "v_t_relaxation"
    assert catalog.fingerprint == fingerprint
    assert catalog.overlay_datasets[channel.candidate.id][0].reaction_target == channel.candidate.id
    saved = export.write(tmp_path / "result", result)
    assert export.read(tmp_path / "result", verify_views=True) == saved


def test_overlay_does_not_follow_an_arbitrary_or_physically_different_alias():
    raw = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "attested")
    target = RequestedReaction(raw.equation, "v_t_relaxation").candidate
    catalog = EvidenceCatalog(
        overlay_datasets={
            raw.candidate.id: (
                normalized_dataset(
                    {
                        "id": "not-the-event",
                        "kind": "rate_coefficient",
                        "form": "constant",
                        "parameters": {"value": 1e-16},
                        "unit": "m3/s",
                    }
                ),
            )
        }
    )
    candidates = CandidateSet(
        reactions={target.id: target},
        reaction_aliases={raw.candidate.id: target.id},
        reaction_declarations={raw.candidate.id: ReactionDeclaration(raw.candidate)},
    )
    with pytest.raises(ValueError, match="different physical reaction"):
        catalog.reaction(target, candidates=candidates)
    candidates.reaction_declarations.clear()
    assert catalog.reaction(target, candidates=candidates).overlay_datasets == ()
    with pytest.raises(ValueError, match="canonical original ID"):
        ReactionDeclaration(replace(raw.candidate, id="arbitrary-name"))


def test_reaction_declaration_owns_its_participant_and_role_binding():
    raw = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "level_transfer").candidate
    role = {"kind": "level_transition", "initial": "N2@v1%3D1", "final": "N2@ground"}
    aliases = {"N2@v1%3D1": "N2@v1%3D1"}
    original = replace(raw, transformation=role)
    declaration = ReactionDeclaration(original, aliases)
    role["initial"] = "Ar@ground"
    aliases.clear()
    assert declaration.reaction.transformation["initial"] == "N2@v1%3D1"
    assert dict(declaration.state_aliases) == {"N2@v1%3D1": "N2@v1%3D1"}
    with pytest.raises(TypeError):
        declaration.reaction.transformation["initial"] = "Ar@ground"


def test_group_membership_uses_the_same_complete_point_as_the_retained_population():
    ground = candidate_state({"H": 2}, 0, "ground", label=_FULL_GROUND, scope="level")
    level = candidate_state({"H": 2}, 0, "rovibronic", label=_FULL_GROUND, scope="level")
    group = candidate_state({"H": 2}, 0, "electronic", label="source population", scope="group")
    group = replace(group, members=(ground.id,))
    electron = parse_state_id("e")
    assert electron is not None
    payload = {"states": [_row(state) for state in (group, level, electron)]}
    result = model_representation(
        payload,
        [_branch("group", group), _branch("point", level)],
        None,
        require_population_choice=True,
    )
    assert result["status"] == "unresolved"
    assert result["issues"][0]["reason"] == "population_representation_not_selected"


def test_complete_level_binding_reaches_reaction_input_pair_and_overlay(tmp_path):
    ground = candidate_state({"H": 2}, 0, "ground", label=_FULL_GROUND, scope="level")
    level = candidate_state({"H": 2}, 0, "rovibronic", label=_FULL_GROUND, scope="level")
    upper = candidate_state(
        {"H": 2}, 0, "rovibronic", scope="level", label="X, v=1, J=0, e, +, hundb:Fi=1, hundb:N=0"
    )
    raw = RequestedReaction(f"e + {level.id} -> e + {upper.id}", "excitation")
    dataset = normalized_dataset(
        {
            "id": "point-rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "parameters": {"value": 1e-16},
            "unit": "m3/s",
            "reaction_order": 2,
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
            "reaction": raw.equation,
            "type": raw.process,
            "validity": {
                "quantity": "collision_energy",
                "minimum": 0,
                "maximum": 20,
                "unit": "eV",
                "unresolved_conditions": {"energy_frame": "com"},
            },
        }
    )
    catalog = EvidenceCatalog(overlay_datasets={raw.candidate.id: (dataset,)})
    fingerprint = catalog.fingerprint
    result = analyze(
        Case(
            "bound point",
            ("H2",),
            supplies=(ground.id, level.id),
            reactions=(raw,),
            conditions=Conditions(
                collision_energy_eV=10,
                collision_energy_frame="com",
                projectile_state="e",
                target_state=level.id,
            ),
            screening=Screening(families=("electron",), processes=("excitation",), layers=()),
            limits=Limits(max_atoms=2, max_depth=1),
        ),
        catalog,
    )
    target = result.candidates.reactions[result.target_aliases[raw.candidate.id]]
    assert ground.id in {term.species for term in target.reactants}
    assert level.id not in result.candidates.states
    request = result.bind_request(DataRequest(raw.candidate.id, "rate_coefficient"))
    assert request.target == reaction_id(target.key)
    assert request.document()["conditions"]["target_state"] == ground.id
    quantity = result.query(request).document()
    assert quantity["status"] == "available", quantity
    assert quantity["value"] == 1e-16
    assert catalog.fingerprint == fingerprint
    assert catalog.overlay_datasets[raw.candidate.id][0].declared_target["reaction"] == raw.equation
    saved = export.write(tmp_path / "result", result)
    assert export.read(tmp_path / "result", verify_views=True) == saved
    for tamper in ("original_id", "level", "structure", "remove_declaration"):
        changed = deepcopy(saved)
        declarations = changed["metadata"]["reaction_declarations"]
        declaration = declarations[raw.candidate.id]
        if tamper == "original_id":
            declaration["reaction"]["id"] = "rxn_000000000000"
        elif tamper == "level":
            declaration["state_aliases"][level.id] = upper.id
        elif tamper == "structure":
            altered = candidate_state(
                {"H": 2},
                0,
                "ground",
                label=_FULL_GROUND,
                scope="level",
                structure="smiles:[2H][2H]",
            )
            declaration["state_aliases"][level.id] = altered.id
        else:
            del declarations[raw.candidate.id]
        with pytest.raises(ValueError, match="alias|declaration|ID|correspondence"):
            validate_result(changed)
    program = """
import builtins, json, sys
original_import = builtins.__import__
def no_graph_engine(name, *args, **kwargs):
    if name == 'rdkit' or name.startswith('rdkit.'):
        raise ModuleNotFoundError('cold read has no graph engine', name='rdkit')
    return original_import(name, *args, **kwargs)
builtins.__import__ = no_graph_engine
from reactgen import export
saved = export.read(sys.argv[1], verify_views=True)
quantity = next(row for row in saved['quantity_results'].values()
                if row.get('dataset_id') == 'point-rate')
print(json.dumps({'value': quantity['value'],
                  'states': [row['id'] for row in saved['states']],
                  'request': quantity['request']}))
"""
    process = subprocess.run(  # noqa: S603 - fixed program and pytest-owned output directory
        [sys.executable, "-c", program, str(tmp_path / "result")],
        check=True,
        capture_output=True,
        text=True,
    )
    cold = json.loads(process.stdout)
    assert cold["value"] == 1e-16
    assert ground.id in cold["states"]
    assert level.id not in cold["states"]
    assert cold["request"] == request.document()
