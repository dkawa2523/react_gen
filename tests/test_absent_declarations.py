"""Missing assertions and empty placeholders are distinct from unreviewed evidence."""

from dataclasses import asdict, replace

import pytest

from reactgen import outcomes
from reactgen.assessment import evaluate
from reactgen.case import Conditions
from reactgen.chemistry import candidate_state
from reactgen.evidence import EvidenceCatalog, StateEvidence
from reactgen.model import CandidateSet
from reactgen.records import FormationReference, Property, StateRecord, calculation_record_reference
from reactgen.state_support import assess_state_support


def claim(*records):
    state = records[0].candidate
    return assess_state_support(
        state,
        {state.id: state},
        {state.id: StateEvidence("exact", tuple(records))},
    )["state"]


def label(result):
    return outcomes.assessment_outcome(asdict(result), {})


def binding(*records):
    neutral = records[0].candidate
    anion = candidate_state(neutral.composition, -1)
    return evaluate(
        CandidateSet(states={neutral.id: neutral, anion.id: anion}),
        EvidenceCatalog(state_records=records),
        Conditions(),
    ).state_assessments[anion.id]["electron_binding"]


@pytest.mark.parametrize("tier", ["imported", "derived", "reviewed", "curated"])
@pytest.mark.parametrize("status", ["imported", "conflicting"])
def test_property_record_qualification_is_not_a_missing_existence_assertion_review(tier, status):
    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        tier=tier,
        status=status,
        properties={
            "enthalpy_formation_eV": Property(
                1.0,
                "eV",
                tier="reviewed",
                review_scope=("enthalpy_formation_eV",),
                formation_reference=FormationReference(298.15, "standard_elements", 100000),
            )
        },
    )
    result = claim(record)
    assert result.verdict == "unknown"
    assert {item.responsibility for item in result.requirements} == {"source_information"}
    assert label(result) == {"label": "data_missing", "blocking_causes": ["data_missing"]}


@pytest.mark.parametrize("existence", ["unknown", "hypothetical"])
def test_lifetime_and_unresolved_labels_need_existence_data(existence):
    state = candidate_state({"Ar": 1}, 0)
    result = claim(
        StateRecord(
            state.id,
            state,
            existence=existence,
            existence_source="annotation source",
            tier="reviewed",
            lifetime_s=1e-8,
        )
    )
    assert result.verdict == "unknown"
    assert {item.responsibility for item in result.requirements} == {"source_information"}


def test_a_supplied_unreviewed_existence_assertion_keeps_its_review_work():
    state = candidate_state({"Ar": 1}, 0)
    result = claim(StateRecord(state.id, state, existence="confirmed", existence_source="source"))
    assert result.verdict == "unknown"
    assert label(result) == {"label": "review_required", "blocking_causes": ["review_required"]}


def test_missing_source_and_missing_assertion_review_can_coexist():
    state = candidate_state({"Ar": 1}, 0)
    result = claim(StateRecord(state.id, state, existence="confirmed"))
    assert result.verdict == "unknown"
    assert {item.responsibility for item in result.requirements} == {
        "source_information",
        "source_review",
    }


@pytest.mark.parametrize("reverse", [False, True])
def test_reviewed_exclusion_precedes_property_only_information_and_metadata_conflict(reverse):
    state = candidate_state({"Ar": 1}, 0)
    excluded = StateRecord(
        "exclusion",
        state,
        properties={
            "electron_affinity_eV": Property(
                None,
                "eV",
                qualifier="unbound",
                tier="reviewed",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    quantities = StateRecord(
        "properties",
        state,
        tier="curated",
        status="conflicting",
        properties={"enthalpy_formation_eV": Property(None, "eV")},
    )
    ordered = (quantities, excluded) if reverse else (excluded, quantities)
    result = binding(*ordered)
    assert result.verdict == "fail"
    assert result.requirements == ()
    assert {item.record_ref for item in result.record_inputs} == {
        calculation_record_reference(excluded)
    }
    assert "snapshot:properties" not in result.basis
    assert label(result) == {"label": "not_satisfied", "blocking_causes": []}


def test_reviewed_opposite_affinities_are_a_review_conflict_not_missing_data():
    state = candidate_state({"Ar": 1}, 0)
    excluded = StateRecord(
        "exclusion",
        state,
        properties={
            "electron_affinity_eV": Property(
                None,
                "eV",
                qualifier="unbound",
                tier="reviewed",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    supported = replace(
        excluded,
        id="support",
        properties={
            "electron_affinity_eV": Property(
                0.5,
                "eV",
                tier="reviewed",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    result = binding(excluded, supported)
    assert result.verdict == "unknown"
    assert label(result) == {"label": "review_required", "blocking_causes": ["review_required"]}


@pytest.mark.parametrize("tier", ["imported", "reviewed"])
def test_empty_affinity_placeholder_is_a_missing_value_not_an_assertion(tier):
    neutral, anion = (candidate_state({"Ar": 1}, charge) for charge in (0, -1))
    record = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": Property(
                None, "eV", tier=tier, review_scope=("electron_affinity_eV",)
            )
        },
    )
    result = evaluate(
        CandidateSet(states={neutral.id: neutral, anion.id: anion}),
        EvidenceCatalog(state_records=(record,)),
        Conditions(),
    ).state_assessments[anion.id]["electron_binding"]
    assert result.verdict == "unknown"
    assert result.proposition == "ground_anion_electron_binding"
    assert {item.responsibility for item in result.requirements} == {"source_information"}


@pytest.mark.parametrize(
    ("tier", "verdict", "cause"),
    [
        ("imported", "unknown", "review_required"),
        ("reviewed", "fail", "not_satisfied"),
    ],
)
def test_null_with_a_scientific_nonbinding_declaration_is_not_discarded(tier, verdict, cause):
    neutral, anion = (candidate_state({"Ar": 1}, charge) for charge in (0, -1))
    record = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": Property(
                None,
                "eV",
                qualifier="unbound",
                tier=tier,
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    result = evaluate(
        CandidateSet(states={neutral.id: neutral, anion.id: anion}),
        EvidenceCatalog(state_records=(record,)),
        Conditions(),
    ).state_assessments[anion.id]["electron_binding"]
    assert result.verdict == verdict
    assert label(result)["label"] == cause
