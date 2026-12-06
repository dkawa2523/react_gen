"""Missing scientific data never replace rejection or unrelated work causes."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict

import pytest

from reactgen import export, needs, outcomes, result_data
from reactgen.assessment import assess_reaction_evidence
from reactgen.case import (
    DEFAULT_SCREENING_LAYERS,
    Case,
    Conditions,
    Limits,
    RequestedReaction,
    Screening,
)
from reactgen.chemistry import candidate_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence
from reactgen.model import ReactionCandidate, Term
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.records import Property, StateRecord, normalized_dataset, selectable_state_record_id
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection


def saved() -> dict:
    case = Case(
        "coverage",
        ("Ar",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=(*DEFAULT_SCREENING_LAYERS, "rate_coefficient")),
    )
    return export.document(analyze(case, EvidenceCatalog.load_paths(())))


def test_same_proposition_rejection_wins_over_missing_dependencies() -> None:
    state = {
        "assessments": {
            "state": {
                "verdict": "unknown",
                "requirements": [
                    {"responsibility": "source_information", "target": "s", "quantity": "existence"}
                ],
            }
        }
    }
    claim = {"verdict": "fail", "dependencies": [["s", "state"]]}
    assert outcomes.assessment_outcome(claim, {"s": state}) == {
        "label": "not_satisfied",
        "blocking_causes": [],
    }
    claim["verdict"] = "unknown"
    assert outcomes.assessment_outcome(claim, {"s": state}) == {
        "label": "data_missing",
        "blocking_causes": ["data_missing"],
    }


@pytest.mark.parametrize("blocking_verdict", ["pass", "fail", "not_applicable"])
def test_dependency_causes_traverse_unknown_claims_only(blocking_verdict):
    states = {
        "s": {
            "assessments": {
                "identity": {
                    "verdict": "unknown",
                    "requirements": [{"responsibility": "identity"}],
                    "dependencies": [("s", "state")],
                },
                "state": {"verdict": "unknown", "dependencies": [("s", "identity")]},
                "blocked": {
                    "verdict": blocking_verdict,
                    "requirements": [{"responsibility": "source_information"}],
                    "dependencies": [("s", "unrelated")],
                },
                "unrelated": {
                    "verdict": "unknown",
                    "requirements": [{"responsibility": "user_inputs"}],
                },
            }
        }
    }
    claim = {"verdict": "unknown", "dependencies": [("s", "state"), ("s", "blocked")]}
    assert outcomes.assessment_outcome(claim, states) == {
        "label": "identity_unresolved",
        "blocking_causes": ["identity_unresolved"],
    }


def test_multistage_saved_dependencies_have_one_work_item_with_all_affected_conclusions():
    state = asdict(candidate_state({"Ar": 1}, 0))
    state["assessments"] = {
        "identity": {
            "verdict": "unknown",
            "proposition": "state_identity_resolution",
            "message": "identify the physical state",
            "requirements": [
                {
                    "responsibility": "identity",
                    "target": state["id"],
                    "quantity": "physical_state_identity",
                    "reason": "identify the physical state",
                }
            ],
        },
        "state": {
            "verdict": "unknown",
            "proposition": "state_existence_support",
            "message": "identity is unresolved",
            "dependencies": [(state["id"], "identity")],
        },
    }
    reaction = {
        "id": "r",
        "reactants": [{"species": state["id"], "n": 1}],
        "products": [{"species": state["id"], "n": 1}],
        "assessments": {
            "state": {
                "verdict": "unknown",
                "proposition": "participant_state_support",
                "message": "participant support is unresolved",
                "dependencies": [(state["id"], "state")],
            }
        },
    }
    document = {
        "input": {"conditions": {}},
        "states": [state],
        "reactions": [reaction],
        "quantity_results": {},
        "metadata": {"generation": {"complete": True}},
    }
    outcomes.add_labels(document)
    document["summary"] = {"coverage": outcomes.coverage([state], [reaction], {})}
    work = needs.build(document, detail=True)
    assert work["summary"]["known_prerequisites"] == 1
    (task,) = work["work_details"]
    assert {(item["subject"], item["id"], item["judgment"]) for item in task["affected"]} == {
        ("state", state["id"], "identity"),
        ("state", state["id"], "state"),
        ("reaction", "r", "state"),
    }
    assert {item["label"] for item in work["details"]} == {"identity_unresolved"}
    assert work["data_completion"] == []


@pytest.mark.parametrize(
    ("role", "cause"),
    [
        ("source_information", "data_missing"),
        ("source_review", "review_required"),
        ("source_selection", "selection_required"),
        ("identity", "identity_unresolved"),
        ("user_inputs", "input_missing"),
        ("external_models", "model_unsupported"),
        ("unsupported_inputs", "interface_unsupported"),
    ],
)
def test_unknown_work_causes_do_not_all_become_missing_data(role: str, cause: str) -> None:
    claim = {
        "verdict": "unknown",
        "requirements": [{"responsibility": role, "target": "s", "quantity": "q"}],
    }
    assert outcomes.assessment_outcome(claim, {}) == {
        "label": cause,
        "blocking_causes": [cause],
    }


@pytest.mark.parametrize(
    ("quantity", "options", "responsibility", "cause"),
    [
        (
            "mass_amu",
            {"conditions": {"gas_temperature_K": 350}},
            "unsupported_inputs",
            "interface_unsupported",
        ),
        (
            "mass_amu",
            {"reference": {"temperature_K": 0}},
            "unsupported_inputs",
            "interface_unsupported",
        ),
        (
            "mass_amu",
            {"related_state": "Ar+@ground"},
            "unsupported_inputs",
            "interface_unsupported",
        ),
        (
            "thermochemical_model",
            {"definition": "unimplemented_model"},
            "external_models",
            "model_unsupported",
        ),
        (
            "state_energy_difference_eV",
            {"definition": "unimplemented_model"},
            "external_models",
            "model_unsupported",
        ),
        (
            "energy_transfer_coefficient",
            {"definition": "unimplemented_model"},
            "external_models",
            "model_unsupported",
        ),
    ],
)
def test_unsupported_quantity_owner_preserves_cause_through_saved_coverage_and_needs(
    quantity, options, responsibility, cause
):
    reaction = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "unsupported request",
        ("Ar",),
        reactions=(reaction,),
        supplies=("e",),
        screening=Screening(layers=(), processes=("elastic",)),
    )
    result = analyze(case, EvidenceCatalog())
    target = (
        reaction.candidate.id
        if quantity in {"state_energy_difference_eV", "energy_transfer_coefficient"}
        else "Ar@ground"
    )
    request = result.bind_request(DataRequest(target, quantity, **options))
    outcome = result.query(request).document()
    assert outcome["status"] == "not_supported"
    assert (outcome["label"], outcome["blocking_causes"]) == (cause, [cause])
    assert [item["responsibility"] for item in outcome["requirements"]] == [responsibility]
    assert DataRequest(**outcome["requirements"][0]["data_request"]) == request
    document = export.document(result)
    validate_result(document)
    coverage = document["summary"]["coverage"]["quantities"][quantity]
    assert coverage["data_missing"] == 0
    assert coverage["unresolved_by_cause"][cause] == 1
    work = needs.build(document, detail=True)
    finding = next(item for item in work["details"] if item["id"] == request.key)
    assert (finding["label"], finding["responsibility"]) == (cause, responsibility)
    assert needs.build(document, data_missing_only=True)["data_completion"] == []


def test_saved_proposition_lookup_keeps_storage_key_and_rejects_ambiguity():
    claim = {"proposition": "collision_energy_necessary_condition", "verdict": "pass"}
    assessments = {"internal_energy_stage": claim}
    found = outcomes.assessment_by_proposition(assessments, claim["proposition"])
    assert found is not None
    assert found[0] == "internal_energy_stage"
    assert found[1] is claim
    assert outcomes.assessment_by_proposition(assessments, "state_existence_support") is None
    with pytest.raises(ValueError, match="ambiguous saved assessment proposition"):
        outcomes.assessment_by_proposition(assessments | {"duplicate": claim}, claim["proposition"])


def test_excluded_native_data_are_not_data_missing_or_reaction_rejection() -> None:
    record = {
        "status": "invalid",
        "requirements": [{"responsibility": "source_information", "target": "d", "quantity": "q"}],
    }
    assert outcomes.numerical_outcome(record) == {"label": "excluded", "blocking_causes": []}
    record["status"] = "out_of_range"
    assert outcomes.numerical_outcome(record) == {"label": "out_of_range", "blocking_causes": []}


@pytest.mark.parametrize(
    ("statuses", "label", "responsibility"),
    [
        (["invalid"], "excluded", "source_review"),
        (["out_of_range"], "out_of_range", "source_review"),
        (["invalid", "out_of_range"], "excluded", "source_review"),
        (["invalid", "unreviewed"], "review_required", "source_review"),
        (["invalid", "reference_only"], "data_missing", "source_information"),
    ],
)
def test_coefficient_exclusion_and_unresolved_work_are_distinct(
    statuses, label, responsibility
) -> None:
    use = {
        "status": "unavailable",
        "datasets": [{"status": status} for status in statuses],
        "requirements": [{"responsibility": responsibility, "target": "record", "quantity": "q"}],
    }
    assert outcomes.numerical_outcome(use) == {
        "label": label,
        "blocking_causes": [] if label in {"excluded", "out_of_range"} else [label],
    }


def test_missing_provenance_of_attested_channel_is_unknown_not_negative_evidence() -> None:
    reaction = ReactionCandidate(
        "r", (Term("A"),), (Term("B"),), "neutral", "dissociation", "attested_only", "source", 0
    )
    result = assess_reaction_evidence(reaction, ReactionEvidence())
    assert result.verdict == "unknown"
    assert result.requirements[0].responsibility == "source_information"
    assert result.proposition == "channel_evidence_support"


def test_result_reports_domain_denominators_and_completion_tasks() -> None:
    document = saved()
    coverage = document["summary"]["coverage"]
    consistency = coverage["judgments"]["reactions"]["consistency"]
    kinetics = coverage["judgments"]["reactions"]["rate_coefficient"]
    assert consistency["data_missing"] == 0
    assert kinetics["data_missing"] == kinetics["applicable"]
    assert kinetics["data_missing_fraction"] == 1
    work = needs.build(document, detail=True, data_missing_only=True)
    assert work["coverage"] == coverage
    assert work["data_completion"]
    assert all("data_missing" in item["blocking_causes"] for item in work["details"])
    assert all(item["status"] != "fail" for item in work["details"])
    assert all(
        task["responsibility"] in {"source_information", "investigation"}
        for task in work["data_completion"]
    )


def test_out_of_range_coefficient_is_an_exclusion_in_saved_work() -> None:
    case = Case(
        "range",
        ("Ar",),
        Conditions(gas_temperature_K=200),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
    )
    channel = next(
        item.id
        for item in analyze(case, EvidenceCatalog()).candidates.reactions.values()
        if item.family == "electron" and item.process == "elastic"
    )
    record = normalized_dataset(
        {
            "id": "gas-temperature-rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "unit": "m3/s",
            "observable": "reaction_rate",
            "status": "reviewed",
            "tier": "reviewed",
            "parameters": {"value": 1e-15},
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 300,
                "maximum": 1000,
                "unit": "K",
            },
            "review_scope": ["rate_coefficient"],
        }
    )
    analysis = analyze(case, EvidenceCatalog(overlay_datasets={channel: (record,)}))
    analysis.query(DataRequest(channel, "rate_coefficient"))
    document = export.document(analysis)
    (use,) = [
        item
        for item in needs.build(document, detail=True)["details"]
        if item.get("request", {}).get("target") == channel
        and item["judgment"] == "rate_coefficient"
    ]
    assert (use["label"], use["responsibility"], use["requirements"]) == (
        "out_of_range",
        "excluded_data",
        [],
    )


def test_failed_aggregate_is_not_an_affected_missing_data_conclusion() -> None:
    document = saved()
    reaction = next(
        item
        for item in document["reactions"]
        if item["assessments"]["state"]["verdict"] == "unknown"
    )
    reaction["assessments"]["state"]["verdict"] = "fail"
    outcomes.add_labels(document)
    document["summary"] = result_data.summary(document)
    work = needs.build(document, detail=True)
    for task in work["data_completion"]:
        assert not any(
            item["id"] == reaction["id"] and item["judgment"] == "state"
            for item in task["affected"]
        )


def test_label_and_count_tampering_is_rejected_without_scientific_reassessment() -> None:
    document = saved()
    edited = deepcopy(document)
    edited["states"][0]["assessments"]["consistency"]["label"] = "data_missing"
    with pytest.raises(ValueError, match="outcome label"):
        validate_result(edited)
    edited = deepcopy(document)
    edited["summary"]["coverage"]["judgments"]["states"]["state"]["data_missing"] += 1
    with pytest.raises(ValueError, match="summary contradicts"):
        validate_result(edited)


def test_anonymous_source_record_can_be_inspected_and_selected_without_changing_it() -> None:
    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        properties={
            "ionization_energy_eV": Property(
                15.8,
                "eV",
                tier="reviewed",
                definition="atomic",
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    catalog = EvidenceCatalog(state_records=(record,))
    case = Case("record", ("Ar",), limits=Limits(max_atoms=1, max_depth=1))
    baseline = export.document(analyze(case, catalog))
    identifier = selectable_state_record_id(record)
    listing = registered_records(baseline, state.id, "ionization_energy_eV")
    assert listing["records"][0]["record_id"] == identifier
    assert "source_declaration" not in listing["records"][0]
    assert "source_declaration" in registered_records(baseline, state.id, detail=True)["records"][0]
    policy = DataSelection.from_document(
        {"targets": {state.id: {"ionization_energy_eV": {"record": identifier}}}}
    )
    selected = export.document(
        analyze(Case("record", ("Ar",), limits=case.limits, data_selection=policy), catalog)
    )
    assert selected["summary"]["coverage"] == baseline["summary"]["coverage"]
    assert record.record_id is None
    assert selected["states"] == baseline["states"]
