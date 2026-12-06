"""EA describes electron binding, independently of lifetime and other instability."""

import json
import subprocess
import sys
from dataclasses import replace
from hashlib import sha256

import pytest

from reactgen import export
from reactgen.assessment import assess_energy_relation
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence
from reactgen.model import Assessment, CandidateSet, ReactionCandidate, Term
from reactgen.pipeline import analyze
from reactgen.process import checked_balance, conservation_assessment, equation_assessment
from reactgen.record_index import scientific_record_index, source_record
from reactgen.records import (
    Property,
    ReactionRecord,
    StateRecord,
    Uncertainty,
    calculation_record_reference,
    state_record_payload,
)
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.state_support import assess_state_support
from reactgen.structure import bind_structure
from reactgen.units import JOULE_PER_EV


def _binding(
    *properties: Property, scale: float = 1.0
) -> tuple[Assessment, Assessment, dict[str, float]]:
    neutral, anion = (candidate_state({"Ar": 1}, charge) for charge in (0, -1))
    candidates = CandidateSet(
        states={state.id: state for state in (neutral, anion, electron_state())}
    )
    evidence = {
        neutral.id: StateEvidence(
            "exact",
            tuple(
                StateRecord(str(index), neutral, properties={"electron_affinity_eV": prop})
                for index, prop in enumerate(properties)
            ),
        )
    }
    reaction = ReactionCandidate(
        "attachment",
        (Term("e", scale), Term(neutral.id, scale)),
        (Term(anion.id, scale),),
        "electron",
        "attachment",
        "test",
        "test",
        0,
    )
    state = assess_state_support(
        anion, candidates.states, {**evidence, anion.id: StateEvidence("none", ())}
    )["electron_binding"]
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    attachment, values = assess_energy_relation(
        reaction,
        candidates.states,
        evidence,
        ReactionEvidence(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    return state, attachment, values


def test_net_stoichiometry_cannot_assert_binary_attachment_binding() -> None:
    state, attachment, values = _binding(
        Property(1.0, "eV", tier="reviewed", review_scope=("electron_affinity_eV",)), scale=2
    )
    assert state.verdict == "pass"
    assert attachment.verdict == "unknown"
    assert {requirement.quantity for requirement in attachment.requirements} == {
        "attachment_energy_relation",
    }
    assert "electron_affinity_eV" not in values


@pytest.mark.parametrize(
    ("reviewed_binding", "independent", "verdict"),
    [(False, False, "unknown"), (True, False, "pass"), (False, True, "fail")],
)
def test_calculated_affinity_and_independent_electron_binding_evidence(
    reviewed_binding, independent, verdict
) -> None:
    parent, anion = (candidate_state({"F": 1}, charge) for charge in (0, -1))
    quantity = "electron_affinity_eV"
    prop = Property(
        1.0,
        "eV",
        tier="reviewed",
        source="endpoint calculation",
        method="calculated",
        review_scope=(quantity, "ground_anion_electron_binding")
        if reviewed_binding
        else (quantity,),
        related_state=anion.id,
        definition="atomic",
    )
    records = [StateRecord("endpoints", parent, properties={quantity: prop})]
    if independent:
        measured = replace(prop, value=-0.5, method="measured", source="independent measurement")
        records.append(StateRecord("measurement", parent, properties={quantity: measured}))
    request = DataRequest(parent.id, quantity, related_state=anion.id)
    reaction = RequestedReaction("e + F -> F-", "attachment")
    case = Case(
        "electron binding",
        ("F",),
        supplies=("e",),
        reactions=(reaction,),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(
            families=("electron",), processes=("attachment",), layers=("state", "energy")
        ),
        data_selection=DataSelection(
            quantities={quantity: QuantitySelection(methods=("calculated", "measured"))}
        ),
    )
    analysis = analyze(case, EvidenceCatalog(state_records=tuple(records)))
    assert analysis.query(request).document()["value"] == 1.0
    binding = analysis.evaluation.state_assessments[anion.id]["electron_binding"]
    relation = analysis.evaluation.reaction_assessments[reaction.candidate.id]["energy_relation"]
    assert binding.verdict == relation.verdict == verdict
    if independent:
        assert "independent measurement" in binding.basis
        assert "endpoint calculation" not in binding.basis
    if verdict == "unknown":
        for assessment in (binding, relation):
            assert {item.quantity for item in assessment.requirements} == {
                "ground_anion_electron_binding"
            }


@pytest.mark.parametrize("qualifier", ["upper limit", "lower limit", "approximate"])
def test_uninterpreted_affinity_qualifiers_cannot_assert_positive_electron_binding(
    qualifier: str,
) -> None:
    prop = Property(
        1.0, "eV", qualifier=qualifier, tier="reviewed", review_scope=("electron_affinity_eV",)
    )
    state, attachment, values = _binding(prop)
    assert state.verdict == attachment.verdict == "unknown"
    assert "electron_affinity_eV" not in values
    for judgment in (state, attachment):
        assert {(item.responsibility, item.quantity) for item in judgment.requirements} == {
            ("source_review", "electron_affinity_eV.qualifier"),
        }
    assert prop.qualifier == qualifier


@pytest.mark.parametrize("qualifier", [None, "unstable", "transient"])
def test_lifetime_and_other_instability_do_not_override_positive_electron_binding(
    qualifier: str | None,
) -> None:
    state, attachment, values = _binding(
        Property(
            1.0, "eV", qualifier=qualifier, tier="reviewed", review_scope=("electron_affinity_eV",)
        )
    )
    assert state.verdict == "pass"
    assert state.proposition == attachment.proposition == "ground_anion_electron_binding"
    assert attachment.verdict == "pass"
    assert "stabilization" in attachment.message
    assert values["electron_affinity_eV"] == 1.0


@pytest.mark.parametrize("qualifier", ["unstable", "transient"])
def test_lifetime_and_other_instability_alone_cannot_deny_electron_binding(qualifier: str) -> None:
    state, attachment, values = _binding(
        Property(qualifier=qualifier, tier="reviewed", review_scope=("electron_affinity_eV",))
    )
    assert state.verdict == attachment.verdict == "unknown"
    assert "electron_affinity_eV" not in values


def test_equal_ea_with_different_lifetime_annotations_remains_nonconflicting() -> None:
    properties = tuple(
        Property(
            1.0,
            "eV",
            source=f"source-{index}",
            qualifier=qualifier,
            tier="reviewed",
            review_scope=("electron_affinity_eV",),
        )
        for index, qualifier in enumerate((None, "unstable", "transient"))
    )
    first, second = _binding(*properties), _binding(*reversed(properties))
    assert first == second
    assert first[0].verdict == "pass"
    assert first[1].verdict == "pass"
    assert first[2]["electron_affinity_eV"] == 1.0
    assert {"source-0", "source-1", "source-2"} <= set(first[0].basis)
    assert len(first[0].record_inputs) == 3


@pytest.mark.parametrize(("unit", "scale"), [("eV", 1.0), ("J", JOULE_PER_EV)])
def test_positive_ea_and_explicit_nonbinding_are_a_conflict_in_every_supported_unit(
    unit: str,
    scale: float,
) -> None:
    state, attachment, values = _binding(
        Property(
            1.0 * scale,
            unit,
            qualifier="unbound",
            tier="reviewed",
            review_scope=("electron_affinity_eV",),
        )
    )
    assert state.verdict == attachment.verdict == "unknown"
    assert "conflict" in state.message
    assert "conflict" in attachment.message
    assert "electron_affinity_eV" not in values


def test_positive_ea_and_separate_nonbinding_evidence_are_not_selected_by_input_order() -> None:
    positive = Property(
        1.0, "eV", source="binding", tier="reviewed", review_scope=("electron_affinity_eV",)
    )
    unbound = Property(
        qualifier="unbound",
        source="nonbinding",
        tier="reviewed",
        review_scope=("electron_affinity_eV",),
    )
    first, second = _binding(positive, unbound), _binding(unbound, positive)
    assert first == second
    assert first[0].verdict == first[1].verdict == "unknown"
    assert {"binding", "nonbinding"} <= set(first[0].basis)
    assert len(first[0].record_inputs) == 2
    assert "electron_affinity_eV" not in first[2]


@pytest.mark.parametrize(
    ("qualifier", "value"), [(" Unbound ", None), ("UNBOUND", -1.0), ("\tunbound\n", 1.0)]
)
def test_known_ea_qualifier_spelling_has_one_scientific_meaning_and_retains_raw_text(
    qualifier: str,
    value: float | None,
) -> None:
    original = Property(
        value,
        "eV",
        qualifier=qualifier,
        source="first",
        tier="reviewed",
        review_scope=("electron_affinity_eV",),
    )
    equivalent = replace(original, qualifier="unbound", source="second")
    first, second = _binding(original, equivalent), _binding(equivalent, original)
    assert first == second
    assert first[0].verdict == first[1].verdict == ("unknown" if value == 1.0 else "fail")
    assert original.qualifier == qualifier
    assert equivalent.qualifier == "unbound"
    assert {"first", "second"} <= set(first[0].basis)
    assert len(first[0].record_inputs) == 2
    if value == 1.0:
        assert "electron_affinity_eV" not in first[2]


@pytest.mark.parametrize("value", [None, -1.0])
def test_consistent_reviewed_nonbinding_supports_only_the_electron_binding_exclusion(
    value: float | None,
) -> None:
    state, attachment, _ = _binding(
        Property(
            value,
            "eV",
            qualifier="unbound",
            tier="reviewed",
            review_scope=("electron_affinity_eV",),
        )
    )
    assert state.verdict == attachment.verdict == "fail"
    assert state.proposition == attachment.proposition == "ground_anion_electron_binding"
    assert "electron binding" in attachment.message


@pytest.mark.parametrize(
    ("value", "uncertainty"),
    [
        (0.0, None),
        (0.5, Uncertainty(absolute=1.0)),
        (-0.5, Uncertainty(absolute=1.0)),
        (-0.5, Uncertainty(note="precision not established")),
        (-0.5, Uncertainty(absolute=-1.0)),
    ],
)
def test_unbound_qualifier_does_not_hide_an_unresolved_or_invalid_ea_range(
    value: float,
    uncertainty: Uncertainty | None,
) -> None:
    state, attachment, _ = _binding(
        Property(
            value,
            "eV",
            qualifier="unbound",
            uncertainty=uncertainty,
            tier="reviewed",
            review_scope=("electron_affinity_eV",),
        )
    )
    assert state.verdict == attachment.verdict == "unknown"


@pytest.mark.parametrize(
    "excluded",
    [
        {"tier": "imported"},
        {"status": "rejected"},
        {"status": "conflicting"},
        {"review_scope": ("ionization_energy_eV",)},
    ],
)
def test_unqualified_nonbinding_does_not_cancel_independent_qualified_ea(excluded: dict) -> None:
    positive = Property(
        1.0, "eV", source="binding", tier="reviewed", review_scope=("electron_affinity_eV",)
    )
    unbound = replace(positive, value=None, qualifier="unbound", source="nonbinding", **excluded)
    first, second = _binding(positive, unbound), _binding(unbound, positive)
    assert first == second
    assert first[0].verdict == "pass"
    assert first[1].verdict == "pass"
    assert first[2]["electron_affinity_eV"] == 1.0
    assert "binding" in first[0].basis
    assert "nonbinding" not in first[0].basis
    assert len(first[0].record_inputs) == 1


def test_binding_conflict_excludes_only_ea_and_preserves_its_original_declaration() -> None:
    neutral = candidate_state({"Ar": 1}, 0)
    affinity = Property(
        1.0, "eV", qualifier="unbound", tier="reviewed", review_scope=("electron_affinity_eV",)
    )
    ionization = Property(10.0, "eV", tier="reviewed", review_scope=("ionization_energy_eV",))
    record = StateRecord(
        "source",
        neutral,
        properties={"electron_affinity_eV": affinity, "ionization_energy_eV": ionization},
    )
    analysis = analyze(
        Case("Ar properties", ("Ar",), screening=Screening(families=())),
        EvidenceCatalog(state_records=(record,)),
    )
    assert analysis.query(DataRequest(neutral.id, "electron_affinity_eV")).status == "conflict"
    assert (
        analysis.query(DataRequest(neutral.id, "ionization_energy_eV")).document()["value"]
        == ionization.value
    )
    assert record.properties["electron_affinity_eV"] == affinity


@pytest.mark.parametrize(
    ("affinity", "verdict"), [(None, "unknown"), (-1.0, "fail"), (1.0, "pass")]
)
@pytest.mark.parametrize("tier", ["imported", "reviewed"])
def test_short_lifetime_does_not_override_independent_ground_anion_binding(
    affinity: float | None,
    verdict: str,
    tier: str,
) -> None:
    neutral, anion = (candidate_state({"Ar": 1}, charge) for charge in (0, -1))
    candidates = CandidateSet(states={state.id: state for state in (neutral, anion)})
    lifetime = StateRecord(
        "short lived",
        anion,
        lifetime_s=1e-9,
        tier=tier,
    )
    parent = StateRecord(
        "binding",
        neutral,
        properties={
            "electron_affinity_eV": Property(
                affinity, "eV", tier="reviewed", review_scope=("electron_affinity_eV",)
            )
        },
    )
    evidence = {
        neutral.id: StateEvidence("exact", (parent,)),
        anion.id: StateEvidence("exact", (lifetime,)),
    }
    result = assess_state_support(
        anion, candidates.states, {**evidence, anion.id: evidence[anion.id]}
    )["electron_binding"]
    assert result.verdict == verdict
    assert result.proposition == "ground_anion_electron_binding"


@pytest.mark.parametrize("kind", ["ground", "electronic"])
def test_short_lifetime_does_not_assert_existence_or_electron_nonbinding(kind: str) -> None:
    state = candidate_state(
        {"Ar": 1}, 0, kind, label="upper" if kind != "ground" else "", scope="level"
    )
    lifetime = StateRecord(
        "short lived",
        state,
        lifetime_s=1e-9,
        tier="reviewed",
    )
    result = assess_state_support(
        state,
        {state.id: state},
        {state.id: StateEvidence("exact", (lifetime,))},
    )["state"]
    assert result.verdict == "unknown"
    assert result.proposition == "state_existence_support"


@pytest.mark.parametrize(
    ("existence", "verdict"), [("confirmed", "pass"), ("hypothetical", "unknown")]
)
def test_short_lifetime_does_not_conflict_with_an_independent_existence_assertion(
    existence: str,
    verdict: str,
) -> None:
    state = candidate_state({"Ar": 1}, 0)
    lifetime = StateRecord(
        "a-short-lived",
        state,
        lifetime_s=1e-9,
        tier="reviewed",
        review_scope=("state_existence",),
    )
    explicit = replace(
        lifetime, id="z-explicit", existence=existence, existence_source="existence evidence"
    )
    candidates = CandidateSet(states={state.id: state})
    first = assess_state_support(
        state, candidates.states, {state.id: StateEvidence("exact", (lifetime, explicit))}
    )["state"]
    second = assess_state_support(
        state, candidates.states, {state.id: StateEvidence("exact", (explicit, lifetime))}
    )["state"]
    assert first == second
    assert first.verdict == verdict
    assert first.proposition == "state_existence_support"


def _assigned_molecular_binding_case(
    affinity,
    *,
    ground_declaration=True,
    reverse=False,
    variant=None,
    molecule="O2",
    active_kind="rovibronic",
):
    label = "X, v=0, J=0, e, +, hundb:Fi=1, hundb:N=0"
    composition, graphs = (
        ({"C": 1, "O": 1}, ("[C-]#[O+]", "[C-]=O"))
        if molecule == "CO"
        else ({"O": 2}, ("O=O", "[O-][O]"))
    )

    def point(charge, kind, *, declared_label=label, structure=None):
        return bind_structure(
            candidate_state(composition, charge, kind, label=declared_label, scope="level"),
            structure or graphs[0 if charge == 0 else 1],
        )

    neutral, anion = (point(charge, active_kind) for charge in (0, -1))
    declared_label = (
        label.replace("X,", "a,")
        if variant == "other_term"
        else "X, v=0, J=0"
        if variant == "incomplete"
        else label.replace("J=0", "J=1")
        if variant == "other_level"
        else label
    )
    source_neutral, source_anion = (
        point(
            charge,
            "ground" if ground_declaration else "rovibronic",
            declared_label=declared_label,
            structure=("[18O]=[18O]" if charge == 0 else "[18O-][18O]")
            if variant == "other_isotope"
            else None,
        )
        for charge in (0, -1)
    )
    records = (
        StateRecord(
            "ground-affinity",
            source_neutral,
            record_id="ground-affinity",
            candidate_scope="reference_only",
            properties={
                "electron_affinity_eV": Property(
                    affinity,
                    "eV",
                    tier="reviewed",
                    definition="adiabatic",
                    related_state=source_anion.id,
                    review_scope=("electron_affinity_eV",),
                    source_declaration={"value": affinity, "unit": "eV"},
                )
            },
        ),
        StateRecord(
            "declared-anion",
            source_anion,
            record_id="declared-anion",
            candidate_scope="reference_only",
        ),
    )
    requested = RequestedReaction(f"e + {anion.id} -> 2 e + {neutral.id}", "detachment")
    full = ReactionRecord(
        "independent full difference",
        requested.candidate.equation_key,
        requested.candidate.family,
        requested.process,
        requested.states,
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": Property(
                1.0,
                "eV",
                tier="reviewed",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                review_scope=("delta_e_eV",),
            )
        },
    )
    supplies = ("e", neutral.id, anion.id)
    case = Case(
        "declared ground role at the same assigned level",
        ("He",),
        supplies=tuple(reversed(supplies)) if reverse else supplies,
        reactions=(requested,),
        conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(
            families=("electron",), processes=("detachment",), layers=("state", "energy")
        ),
    )
    catalog = EvidenceCatalog(
        state_records=tuple(reversed(records)) if reverse else records, reaction_records=(full,)
    )
    return case, catalog, requested, neutral, anion, records


@pytest.mark.parametrize("affinity", [-0.5, 0.5])
@pytest.mark.parametrize("reverse", [False, True])
def test_source_ground_role_preserves_binding_at_an_identical_rovibronic_input(
    tmp_path, affinity, reverse
):
    pytest.importorskip("rdkit.Chem")
    case, catalog, requested, neutral, anion, records = _assigned_molecular_binding_case(
        affinity, reverse=reverse
    )
    original = tuple(state_record_payload(record) for record in records)
    result = analyze(case, catalog)
    binding = result.evaluation.state_assessments[anion.id]["electron_binding"]
    assert binding.proposition == "ground_anion_electron_binding"
    assert binding.verdict == ("fail" if affinity < 0 else "pass")
    assert result.evaluation.state_assessments[anion.id]["state"].verdict == "unknown"
    assert result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == (
        "unknown" if affinity < 0 else "pass"
    )
    ea = result.query(
        DataRequest(
            neutral.id, "electron_affinity_eV", related_state=anion.id, definition="adiabatic"
        )
    ).document()
    assert ea["status"] == "available"
    assert ea["value"] == affinity
    assert ea["request"]["target"] == neutral.id
    assert ea["request"]["related_state"] == anion.id
    assert all(record.candidate.id not in result.candidates.states for record in records)
    assert result.candidates.states[neutral.id].state.kind == "rovibronic"
    assert result.candidates.states[anion.id].state.kind == "rovibronic"
    assert tuple(state_record_payload(record) for record in records) == original
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved
    source = source_record(
        scientific_record_index(saved),
        {
            "target": neutral.id,
            "record_id": "ground-affinity",
            "record_ref": calculation_record_reference(records[0]),
            "quantity": "electron_affinity_eV",
            "source_value": affinity,
            "source_unit": "eV",
        },
    )
    assert source is not None
    assert source["candidate"]["id"] == records[0].candidate.id
    assert source["properties"]["electron_affinity_eV"]["value"] == affinity
    assert source["properties"]["electron_affinity_eV"]["source_declaration"] == {
        "value": affinity,
        "unit": "eV",
    }


@pytest.mark.parametrize("reverse", [False, True])
def test_rovibronic_zero_quantum_numbers_do_not_invent_a_ground_role(reverse):
    pytest.importorskip("rdkit.Chem")
    case, catalog, requested, _, anion, _ = _assigned_molecular_binding_case(
        -0.5, ground_declaration=False, reverse=reverse
    )
    result = analyze(case, catalog)
    binding = result.evaluation.state_assessments[anion.id].get("electron_binding")
    assert binding is None or binding.verdict == "not_applicable"
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )


@pytest.mark.parametrize("variant", ["other_term", "other_level", "incomplete", "other_isotope"])
def test_unproved_ground_point_correspondence_cannot_supply_rovibronic_binding(variant):
    pytest.importorskip("rdkit.Chem")
    case, catalog, requested, neutral, anion, _ = _assigned_molecular_binding_case(
        -0.5, variant=variant
    )
    case, attachment = _with_attachment(case, neutral, anion)
    result = analyze(case, catalog)
    binding = result.evaluation.state_assessments[anion.id].get("electron_binding")
    assert binding is None or binding.verdict == "not_applicable"
    assert (
        result.evaluation.reaction_assessments[attachment.candidate.id]["energy_relation"].verdict
        == "unknown"
    )
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )


@pytest.mark.parametrize("status", ["rejected", "conflicting"])
def test_inactive_ground_sources_cannot_assign_the_rovibronic_input_a_ground_role(status):
    pytest.importorskip("rdkit.Chem")
    case, catalog, requested, _, anion, records = _assigned_molecular_binding_case(-0.5)
    inactive = tuple(replace(record, status=status) for record in records)
    result = analyze(
        case,
        EvidenceCatalog(state_records=inactive, reaction_records=catalog.reaction_records),
    )
    binding = result.evaluation.state_assessments[anion.id].get("electron_binding")
    assert binding is None or binding.verdict == "not_applicable"
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )
    assert all(record.candidate.id not in result.candidates.states for record in inactive)
    assert all(record.status == status for record in inactive)


@pytest.mark.parametrize("molecule", ["O2", "CO"])
def test_declared_ground_role_supplies_actual_detachment_energy_from_ea_only(tmp_path, molecule):
    pytest.importorskip("rdkit.Chem")
    case, catalog, requested, neutral, anion, records = _assigned_molecular_binding_case(
        0.5, molecule=molecule
    )
    originals = tuple(state_record_payload(record) for record in records)
    result = analyze(case, EvidenceCatalog(state_records=catalog.state_records))
    requests = (
        DataRequest(
            neutral.id, "electron_affinity_eV", related_state=anion.id, definition="adiabatic"
        ),
        DataRequest(requested.candidate.id, "state_energy_difference_eV"),
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        ),
        DataRequest(requested.candidate.id, "collision_energy_margin_eV"),
    )
    for request, expected in zip(requests, (0.5, 0.5, 0.5, 1.5), strict=True):
        outcome = result.query(request).document()
        assert outcome["status"] == "available"
        assert outcome["value"] == pytest.approx(expected)
    assert result.evaluation.state_assessments[anion.id]["electron_binding"].verdict == "pass"
    assert result.evaluation.state_assessments[anion.id]["state"].verdict == "unknown"
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )
    assert all(record.candidate.id not in result.candidates.states for record in records)
    assert result.candidates.states[neutral.id].state.kind == "rovibronic"
    assert result.candidates.states[anion.id].state.kind == "rovibronic"
    assert tuple(state_record_payload(record) for record in records) == originals
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize("molecule", ["O2", "CO"])
def test_exact_pair_selection_keeps_active_coordinates_through_ground_role_views(
    tmp_path, molecule
):
    pytest.importorskip("rdkit.Chem")
    case, _, requested, neutral, anion, records = _assigned_molecular_binding_case(
        0.5, molecule=molecule
    )
    chosen = next(record for record in records if "electron_affinity_eV" in record.properties)
    fallback = replace(
        chosen,
        id="negative-fallback",
        record_id="negative-fallback",
        properties={
            "electron_affinity_eV": replace(chosen.properties["electron_affinity_eV"], value=-0.5)
        },
    )
    pair = DataRequest(neutral.id, "electron_affinity_eV", related_state=anion.id)
    selection = DataSelection(
        quantities={"electron_affinity_eV": QuantitySelection(record=fallback.record_id)},
        requests=((pair, QuantitySelection(record=chosen.record_id)),),
    )
    catalog = EvidenceCatalog(state_records=(*records, fallback))
    originals = tuple(state_record_payload(record) for record in catalog.state_records)
    result = analyze(replace(case, data_selection=selection), catalog)
    assert result.query(pair).document()["value"] == 0.5
    assert result.query(DataRequest(neutral.id, "electron_affinity_eV")).document()["value"] == -0.5
    assert result.evaluation.state_assessments[anion.id]["electron_binding"].verdict == "pass"
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )
    actual = result.query(
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    assert actual["status"] == "available"
    assert actual["value"] == 0.5
    assert actual["selected_record_refs"] == [calculation_record_reference(chosen)]
    (source,) = [
        item for item in actual["inputs"] if item.get("quantity") == "electron_affinity_eV"
    ]
    assert (source["target"], source["related_state"]) == (neutral.id, anion.id)
    assert all(record.candidate.id not in result.candidates.states for record in records)
    assert tuple(state_record_payload(record) for record in catalog.state_records) == originals
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize("active_kind", ["ground", "rovibronic"])
@pytest.mark.parametrize("noncanonical_source", [False, True])
def test_ground_role_graph_proof_replays_without_rdkit(tmp_path, active_kind, noncanonical_source):
    pytest.importorskip("rdkit.Chem")
    case, _, requested, neutral, anion, records = _assigned_molecular_binding_case(
        0.5,
        active_kind=active_kind,
        ground_declaration=active_kind != "ground",
    )
    case, attachment = _with_attachment(case, neutral, anion)
    if noncanonical_source:
        source_anion = next(record.candidate for record in records if record.candidate.charge == -1)
        written = candidate_state(
            source_anion.composition,
            source_anion.charge,
            source_anion.state.kind,
            label=source_anion.state.label,
            scope=source_anion.state.scope,
            structure="smiles:[O-][O]",
        )
        records = tuple(
            replace(
                record,
                candidate=written if record.candidate.id == source_anion.id else record.candidate,
                properties={
                    name: replace(prop, related_state=written.id)
                    if prop.related_state == source_anion.id
                    else prop
                    for name, prop in record.properties.items()
                },
            )
            for record in records
        )
    originals = tuple(state_record_payload(record) for record in records)
    result = analyze(case, EvidenceCatalog(state_records=records))
    request = DataRequest(
        requested.candidate.id,
        "state_energy_difference_eV",
        definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
    )
    actual = result.query(request).document()
    assert actual["status"] == "available"
    assert actual["value"] == 0.5
    binding = result.evaluation.state_assessments[anion.id]["electron_binding"]
    attachment_claim = result.evaluation.reaction_assessments[attachment.candidate.id][
        "energy_relation"
    ]
    assert binding.verdict == attachment_claim.verdict == "pass"
    assert binding.record_inputs == attachment_claim.record_inputs
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["energy"].verdict == "pass"
    )
    assert tuple(state_record_payload(record) for record in records) == originals
    assert result.candidates.states[neutral.id].state.kind == active_kind
    assert result.candidates.states[anion.id].state.kind == active_kind
    destination = tmp_path / "saved"
    saved = export.write(destination, result)
    expected = sha256(json.dumps(saved, sort_keys=True, allow_nan=False).encode()).hexdigest()
    script = (
        "import sys,json,hashlib; sys.modules['rdkit']=None; "
        "from reactgen import export; "
        "restored=export.read(sys.argv[1],verify_views=True); "
        "print(hashlib.sha256(json.dumps(restored,sort_keys=True,allow_nan=False).encode()).hexdigest())"
    )
    replay = subprocess.run(  # noqa: S603 - fixed interpreter and test-owned script/path
        [sys.executable, "-c", script, str(destination)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert replay.returncode == 0, replay.stderr
    assert replay.stdout.strip() == expected


def _with_attachment(case, neutral, anion):
    attachment = RequestedReaction(f"e + {neutral.id} -> {anion.id}", "attachment")
    return replace(
        case,
        reactions=(*case.reactions, attachment),
        screening=replace(case.screening, processes=(*case.screening.processes, "attachment")),
    ), attachment
