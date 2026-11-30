"""Named scientific claims use only the quantities and conditions they consume.

Synthetic energies exercise logical boundaries. Observable definitions follow
NIST's gas-phase ion thermochemistry: https://webbook.nist.gov/chemistry/ion/ .
"""

from dataclasses import replace

import pytest

from reactgen.assessment import (
    assess_reaction_evidence,
    assess_thermochemistry,
    evaluate,
)
from reactgen.case import Conditions
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.process import checked_balance, conservation_assessment, equation_assessment
from reactgen.quantities import resolve
from reactgen.records import FormationReference, Property, ReactionRecord, StateRecord, Uncertainty
from reactgen.units import JOULE_PER_EV


def _ionization(
    properties: tuple[Property, ...],
    threshold: Property,
    *,
    molecular: bool = False,
    channel_tier: str = "imported",
    extra_threshold: Property | None = None,
    record_status: str = "imported",
    product_changes: dict | None = None,
):
    parent, ion = (
        candidate_state({"N": 2} if molecular else {"Ar": 1}, charge) for charge in (0, 1)
    )
    if product_changes:
        ion = candidate_state(ion.composition, ion.charge, **product_changes)
    electron = electron_state()
    candidates = CandidateSet(states={state.id: state for state in (parent, ion, electron)})
    reaction = ReactionCandidate(
        "ionization",
        (Term(parent.id), Term(electron.id)),
        (Term(ion.id), Term(electron.id, 2)),
        "electron",
        "ionization",
        "test",
        "test",
        0,
    )
    states = {
        parent.id: StateEvidence(
            "exact",
            tuple(
                StateRecord(
                    str(index),
                    parent,
                    status=record_status,
                    properties={"ionization_energy_eV": prop},
                )
                for index, prop in enumerate(properties)
            ),
        ),
    }
    record = ReactionRecord(
        "channel",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (),
        energy_properties={"threshold_eV": threshold},
        tier=channel_tier,
        review_scope=("channel_assertion",),
    )
    records = (
        (record,)
        if extra_threshold is None
        else (
            record,
            replace(record, energy_properties={"threshold_eV": extra_threshold}),
        )
    )
    evidence = ReactionEvidence(records)
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    result, values = assess_thermochemistry(
        reaction,
        candidates,
        states,
        evidence,
        Conditions(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    return result, values, assess_reaction_evidence(reaction, evidence)


@pytest.mark.parametrize("definition", [None, "vertical"])
def test_unspecified_or_vertical_molecular_ie_does_not_supply_the_adiabatic_lower_bound(
    definition: str | None,
) -> None:
    result, values, _ = _ionization(
        (
            Property(
                10,
                "eV",
                tier="reviewed",
                definition=definition,
                review_scope=("ionization_energy_eV",),
            ),
        ),
        Property(
            11,
            "eV",
            tier="reviewed",
            definition="channel_threshold",
            review_scope=("threshold_eV",),
        ),
        molecular=True,
    )
    assert result.verdict == "unknown"
    assert "ionization_energy_eV" not in values
    assert values["threshold_eV"] == 11
    assert any(item.quantity == "ionization_energy_eV.definition" for item in result.requirements)
    assert all(item.responsibility != "user_inputs" for item in result.requirements)


def test_vertical_ie_is_an_independent_observable_and_not_an_adiabatic_conflict() -> None:
    adiabatic = Property(
        10,
        "eV",
        source="adiabatic",
        tier="reviewed",
        definition="adiabatic",
        review_scope=("ionization_energy_eV",),
    )
    vertical = replace(adiabatic, value=14, source="vertical", definition="vertical")
    threshold = Property(
        11, "eV", tier="reviewed", definition="channel_threshold", review_scope=("threshold_eV",)
    )
    baseline = _ionization((adiabatic,), threshold, molecular=True)
    assert baseline[0].verdict == "pass"
    assert _ionization((adiabatic, vertical), threshold, molecular=True) == baseline
    assert _ionization((vertical, adiabatic), threshold, molecular=True) == baseline


@pytest.mark.parametrize(("unit", "scale"), [("eV", 1), ("J", JOULE_PER_EV)])
@pytest.mark.parametrize(
    ("center", "error", "verdict"), [(11, 2, "unknown"), (10.5, 0.1, "pass"), (9.5, 0.1, "fail")]
)
def test_ionization_compares_both_declared_uncertainty_ranges(
    unit: str,
    scale: float,
    center: float,
    error: float,
    verdict: str,
) -> None:
    result, _, _ = _ionization(
        (
            Property(
                10,
                "eV",
                tier="reviewed",
                uncertainty=Uncertainty(absolute=0.2),
                review_scope=("ionization_energy_eV",),
            ),
        ),
        Property(
            center * scale,
            unit,
            tier="reviewed",
            definition="channel_threshold",
            uncertainty=Uncertainty(absolute=error * scale),
            review_scope=("threshold_eV",),
        ),
    )
    assert result.verdict == verdict
    assert "both declared uncertainty ranges" in result.scope
    assert "occurrence" in result.scope
    assert "threshold declaration range" in result.message


def test_channel_review_and_energy_review_cannot_promote_each_other() -> None:
    ie = Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",))
    threshold = Property(
        11, "eV", tier="reviewed", definition="channel_threshold", review_scope=("threshold_eV",)
    )
    result, _, channel = _ionization((ie,), threshold)
    assert result.verdict == "pass"
    assert channel.verdict == "unknown"
    assert "Nominal" in result.scope
    result, values, channel = _ionization(
        (ie,), replace(threshold, tier="imported"), channel_tier="reviewed"
    )
    assert result.verdict == "unknown"
    assert "threshold_eV" not in values
    assert channel.verdict == "pass"
    assert any(
        item.responsibility == "source_review" and item.quantity == "threshold_eV"
        for item in result.requirements
    )


def test_an_appearance_quantity_does_not_conflict_with_the_actual_channel_threshold() -> None:
    threshold = Property(
        11, "eV", tier="reviewed", definition="channel_threshold", review_scope=("threshold_eV",)
    )
    ie = (Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)),)
    baseline = _ionization(ie, threshold)
    assert (
        _ionization(
            ie,
            threshold,
            extra_threshold=replace(threshold, value=9, definition="appearance_energy"),
        )
        == baseline
    )


def test_participant_aggregate_references_distinct_existence_and_binding_claims() -> None:
    neutral, anion = (candidate_state({"F": 1}, charge) for charge in (0, -1))
    electron = electron_state()
    reaction = ReactionCandidate(
        "attachment",
        (Term(electron.id), Term(neutral.id)),
        (Term(anion.id),),
        "electron",
        "attachment",
        "test",
        "test",
        0,
    )
    candidates = CandidateSet(
        states={state.id: state for state in (neutral, anion, electron)},
        reactions={reaction.id: reaction},
    )
    record = StateRecord(
        "neutral",
        neutral,
        existence="confirmed",
        existence_source="observed identity",
        tier="reviewed",
        properties={
            "electron_affinity_eV": Property(
                1, "eV", tier="reviewed", review_scope=("electron_affinity_eV",)
            )
        },
        review_scope=("state_existence",),
    )
    result = evaluate(candidates, EvidenceCatalog(state_records=(record,)), Conditions())
    assert result.state_assessments[neutral.id]["state"].proposition == "state_existence_support"
    existence = result.state_assessments[anion.id]["state"]
    assert existence.proposition == "state_existence_support"
    assert existence.verdict == "unknown"
    assert {(need.target, need.quantity) for need in existence.requirements} == {
        (anion.id, "state_existence")
    }
    electron_binding = result.state_assessments[anion.id]["electron_binding"]
    assert electron_binding.proposition == "ground_anion_electron_binding"
    assert electron_binding.verdict == "pass"
    aggregate = result.reaction_assessments[reaction.id]["state"]
    assert aggregate.proposition == "participant_state_support"
    assert aggregate.verdict == "unknown"
    assert set(aggregate.dependencies) == {(neutral.id, "state"), (anion.id, "state")}
    assert aggregate.requirements == ()
    binding = result.reaction_assessments[reaction.id]["thermochemistry"]
    assert binding.verdict == "pass"
    assert "stabilization" in binding.scope
    assert all(
        assessment.proposition and assessment.scope
        for findings in (*result.state_assessments.values(), *result.reaction_assessments.values())
        for assessment in findings.values()
    )
    observed = StateRecord(
        "independent anion observation",
        anion,
        existence="confirmed",
        existence_source="observed anion identity",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    supported = evaluate(
        candidates, EvidenceCatalog(state_records=(record, observed)), Conditions()
    )
    assert supported.state_assessments[anion.id]["state"].verdict == "pass"
    assert supported.state_assessments[anion.id]["electron_binding"] == electron_binding
    assert supported.reaction_assessments[reaction.id]["state"].verdict == "pass"


def test_calculable_delta_h_does_not_supply_an_unimplemented_occurrence_judgment() -> None:
    molecule, atom = candidate_state({"H": 2}, 0), candidate_state({"H": 1}, 0)
    reaction = ReactionCandidate(
        "split",
        (Term(molecule.id),),
        (Term(atom.id, 2),),
        "neutral",
        "dissociation",
        "test",
        "test",
        0,
    )
    states = {
        state.id: StateEvidence(
            "exact",
            (
                StateRecord(
                    state.id,
                    state,
                    properties={
                        "enthalpy_formation_eV": Property(
                            value,
                            "eV",
                            tier="reviewed",
                            formation_reference=FormationReference(0, "standard_elements", 100000),
                            review_scope=("enthalpy_formation_eV",),
                        ),
                    },
                ),
            ),
        )
        for state, value in ((molecule, 0), (atom, 1))
    }
    candidates = CandidateSet(
        states={state.id: state for state in (molecule, atom)}, reactions={reaction.id: reaction}
    )
    catalog = EvidenceCatalog(
        state_records=tuple(record for evidence in states.values() for record in evidence.records)
    )
    conditions = Conditions()
    evaluation = evaluate(candidates, catalog, conditions)
    quantity = resolve(
        DataRequest(reaction.id, "delta_h_eV"),
        candidates=candidates,
        evaluation=evaluation,
        catalog=catalog,
        conditions=conditions,
    ).document()
    result = evaluation.reaction_assessments[reaction.id]["thermochemistry"]
    assert quantity["status"] == "available"
    assert quantity["value"] == 2
    assert result.verdict == "not_applicable"
    assert result.proposition == "reaction_energy_relation"
    assert not result.requirements
    assert "No implemented energy relation" in result.scope
    assert "no applicable declaration comparison for process 'dissociation'" in result.message
    assert "evidence or required conditions are missing" not in result.message


@pytest.mark.parametrize(
    ("source_center", "uncertainty", "verdict"),
    [(-2.5, 0.4, "pass"), (-2, 0.4, "fail"), (-2.9999, None, "pass")],
)
def test_charge_transfer_compares_declared_defect_ranges_without_a_fixed_energy_tolerance(
    source_center: float,
    uncertainty: float | None,
    verdict: str,
) -> None:
    donor, ion, target, product = (
        candidate_state({"Ar": 1}, 0),
        candidate_state({"Ar": 1}, 1),
        candidate_state({"He": 1}, 0),
        candidate_state({"He": 1}, 1),
    )
    reaction = ReactionCandidate(
        "transfer",
        (Term(ion.id), Term(target.id)),
        (Term(donor.id), Term(product.id)),
        "ion",
        "charge_exchange",
        "test",
        "test",
        0,
    )
    states = {
        state.id: StateEvidence(
            "exact",
            (
                StateRecord(
                    state.id,
                    state,
                    properties={
                        "ionization_energy_eV": Property(
                            value,
                            "eV",
                            tier="reviewed",
                            uncertainty=Uncertainty(absolute=error),
                            review_scope=("ionization_energy_eV",),
                        ),
                    },
                ),
            ),
        )
        for state, value, error in ((donor, 10, 0.3), (target, 7, 0.2))
    }
    defect = Property(
        source_center,
        "eV",
        tier="reviewed",
        definition="products_minus_reactants",
        uncertainty=None if uncertainty is None else Uncertainty(absolute=uncertainty),
        review_scope=("delta_e_eV",),
    )
    record = ReactionRecord(
        "defect",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (),
        energy_properties={"delta_e_eV": defect},
    )
    relation_candidates = CandidateSet(
        states={state.id: state for state in (donor, ion, target, product)}
    )
    reaction_balance = checked_balance(reaction, relation_candidates.states)
    _, matched_process = equation_assessment(reaction, relation_candidates.states, reaction_balance)
    result, _ = assess_thermochemistry(
        reaction,
        relation_candidates,
        states,
        ReactionEvidence((record,)),
        Conditions(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    assert result.verdict == verdict
    assert "overlap does not establish equal true values" in result.scope
    if uncertainty is None:
        assert "nominal" in result.scope


@pytest.mark.parametrize(
    "product_changes",
    [
        {"phase": "solid"},
        {"structure": "another structure"},
        {"kind": "electronic", "label": "excited level", "scope": "level"},
    ],
)
def test_charge_transfer_model_mismatch_does_not_request_more_ground_ie(product_changes):
    donor, ion, target, ground_product = (
        candidate_state({"Ar": 1}, 0),
        candidate_state({"Ar": 1}, 1),
        candidate_state({"He": 1}, 0),
        candidate_state({"He": 1}, 1),
    )
    product = candidate_state({"He": 1}, 1, **product_changes)
    reaction = ReactionCandidate(
        "changed product",
        (Term(ion.id), Term(target.id)),
        (Term(donor.id), Term(product.id)),
        "ion",
        "charge_exchange",
        "test",
        "test",
        0,
    )
    states = {
        state.id: StateEvidence(
            "exact",
            (
                StateRecord(
                    state.id,
                    state,
                    properties={
                        "ionization_energy_eV": Property(
                            value, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
                        )
                    },
                ),
            ),
        )
        for state, value in ((donor, 10), (target, 7))
    }
    record = ReactionRecord(
        "actual channel defect",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (),
        energy_properties={
            "delta_e_eV": Property(
                -3,
                "eV",
                tier="reviewed",
                definition="products_minus_reactants",
                review_scope=("delta_e_eV",),
            )
        },
    )
    relation_candidates = CandidateSet(
        states={state.id: state for state in (donor, ion, target, ground_product, product)}
    )
    reaction_balance = checked_balance(reaction, relation_candidates.states)
    _, matched_process = equation_assessment(reaction, relation_candidates.states, reaction_balance)
    result, values = assess_thermochemistry(
        reaction,
        relation_candidates,
        states,
        ReactionEvidence((record,)),
        Conditions(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    assert result.verdict == "unknown"
    assert {(item.responsibility, item.quantity) for item in result.requirements} == {
        ("external_models", "charge_transfer_energy_relation")
    }
    assert "charge_transfer_energy_defect_eV" not in values
    assert values["source_delta_e_eV"] == -3


@pytest.mark.parametrize(
    ("value", "unit", "record_status", "field", "responsibility"),
    [
        (None, "eV", "imported", "value", "source_information"),
        (10, "unsupported unit", "imported", "unit", "source_information"),
        (10, "eV", "rejected", "record_status", "source_review"),
    ],
)
def test_energy_missing_work_identifies_the_actual_unusable_field(
    value: float | None,
    unit: str,
    record_status: str,
    field: str,
    responsibility: str,
) -> None:
    result, _, _ = _ionization(
        (Property(value, unit, tier="reviewed", review_scope=("ionization_energy_eV",)),),
        Property(
            11,
            "eV",
            tier="reviewed",
            definition="channel_threshold",
            review_scope=("threshold_eV",),
        ),
        record_status=record_status,
    )
    assert result.verdict == "unknown"
    assert {(item.responsibility, item.quantity) for item in result.requirements} == {
        (responsibility, f"ionization_energy_eV.{field}"),
    }


@pytest.mark.parametrize(
    ("threshold", "field"),
    [
        (
            Property(
                None,
                "eV",
                tier="reviewed",
                definition="channel_threshold",
                review_scope=("threshold_eV",),
            ),
            "value",
        ),
        (
            Property(
                11,
                "unsupported unit",
                tier="reviewed",
                definition="channel_threshold",
                review_scope=("threshold_eV",),
            ),
            "unit",
        ),
        (
            Property(
                11,
                "eV",
                tier="reviewed",
                definition="channel_threshold",
                qualifier="upper limit",
                review_scope=("threshold_eV",),
            ),
            "qualifier",
        ),
    ],
)
def test_channel_energy_work_does_not_request_an_already_known_definition(
    threshold: Property,
    field: str,
) -> None:
    result, _, _ = _ionization(
        (Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)),), threshold
    )
    assert result.verdict == "unknown"
    assert any(item.quantity == f"threshold_eV.{field}" for item in result.requirements)
    assert all(item.quantity != "threshold_eV.definition" for item in result.requirements)
    if field == "value":
        assert "supply a numerical value" in result.message
    if field == "unit":
        assert "state a supported energy unit" in result.message


@pytest.mark.parametrize("changes", [{"phase": "solid"}, {"structure": "different structure"}])
def test_parent_ie_does_not_supply_an_ionization_bound_for_another_phase_or_structure(
    changes: dict,
) -> None:
    result, values, _ = _ionization(
        (Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)),),
        Property(
            11,
            "eV",
            tier="reviewed",
            definition="channel_threshold",
            review_scope=("threshold_eV",),
        ),
        product_changes=changes,
    )
    assert result.verdict == "unknown"
    assert "ionization_energy_eV" not in values
    assert {item.responsibility for item in result.requirements} == {"external_models"}


def test_ground_parent_ie_is_only_a_lower_bound_for_the_corresponding_excited_ion() -> None:
    result, values, _ = _ionization(
        (Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)),),
        Property(
            11,
            "eV",
            tier="reviewed",
            definition="channel_threshold",
            review_scope=("threshold_eV",),
        ),
        product_changes={"kind": "electronic", "label": "declared excited level", "scope": "level"},
    )
    assert result.verdict == "pass"
    assert result.proposition == "ionization_threshold_lower_bound"
    assert values == {"ionization_energy_eV": 10, "threshold_eV": 11}


def test_solid_affinity_requires_a_phase_model_instead_of_a_repeated_definition() -> None:
    parent, anion = (candidate_state({"O": 2}, charge, phase="solid") for charge in (0, -1))
    electron = electron_state()
    reaction = ReactionCandidate(
        "attach",
        (Term(electron.id), Term(parent.id)),
        (Term(anion.id),),
        "electron",
        "attachment",
        "test",
        "test",
        0,
    )
    candidates = CandidateSet(states={state.id: state for state in (parent, anion, electron)})
    states = {
        parent.id: StateEvidence(
            "exact",
            (
                StateRecord(
                    "solid",
                    parent,
                    properties={
                        "electron_affinity_eV": Property(
                            1,
                            "eV",
                            tier="reviewed",
                            definition="adiabatic",
                            review_scope=("electron_affinity_eV",),
                        )
                    },
                ),
            ),
        )
    }
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    result, _ = assess_thermochemistry(
        reaction,
        candidates,
        states,
        ReactionEvidence(),
        Conditions(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    assert result.verdict == "unknown"
    assert {(item.responsibility, item.quantity) for item in result.requirements} == {
        ("external_models", "electron_affinity_eV.model")
    }


def test_same_source_energy_in_another_unit_retains_its_common_scientific_meaning() -> None:
    threshold = Property(
        11,
        "eV",
        tier="reviewed",
        definition="channel_threshold",
        uncertainty=Uncertainty(absolute=0.1),
        review_scope=("threshold_eV",),
    )
    alternate = replace(
        threshold,
        value=11 * JOULE_PER_EV,
        unit="J",
        uncertainty=Uncertainty(absolute=0.1 * JOULE_PER_EV),
    )
    ie = (
        Property(
            10,
            "eV",
            tier="reviewed",
            uncertainty=Uncertainty(absolute=0.2),
            review_scope=("ionization_energy_eV",),
        ),
    )
    first = _ionization(ie, threshold, extra_threshold=alternate)
    second = _ionization(ie, alternate, extra_threshold=threshold)
    assert first == second
    assert first[0].verdict == "pass"
    assert threshold.value == 11
    assert alternate.unit == "J"


def test_nearby_same_unit_source_values_are_not_rounded_into_one_declaration() -> None:
    threshold = Property(
        11, "eV", tier="reviewed", definition="channel_threshold", review_scope=("threshold_eV",)
    )
    result, values, _ = _ionization(
        (Property(10, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)),),
        threshold,
        extra_threshold=replace(threshold, value=11 + 1e-13),
    )
    assert result.verdict == "unknown"
    assert "threshold_eV" not in values


@pytest.mark.parametrize("qualifier", ["upper limit", "lower limit", "approximate"])
def test_a_qualified_state_ie_is_not_a_nominal_lower_bound_point(qualifier: str) -> None:
    prop = Property(
        10, "eV", tier="reviewed", qualifier=qualifier, review_scope=("ionization_energy_eV",)
    )
    result, values, _ = _ionization(
        (prop,),
        Property(
            9, "eV", tier="reviewed", definition="channel_threshold", review_scope=("threshold_eV",)
        ),
    )
    assert result.verdict == "unknown"
    assert "ionization_energy_eV" not in values
    assert {(item.responsibility, item.quantity) for item in result.requirements} == {
        ("source_review", "ionization_energy_eV.qualifier"),
    }
    assert prop.qualifier == qualifier
