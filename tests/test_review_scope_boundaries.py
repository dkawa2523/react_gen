"""A reviewed scientific claim cannot approve another quantity or proposition."""

from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import quantity_payload

from reactgen import export, ingest, yamlio
from reactgen.assessment import assess_reaction_evidence, evaluate
from reactgen.case import Case, Conditions, Limits, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence
from reactgen.pipeline import analyze
from reactgen.quantities import resolve
from reactgen.records import (
    FormationReference,
    Property,
    ReactionRecord,
    calculation_record_reference,
)


def snapshot(path: Path, scopes: list[str] | None) -> Path:
    record = {
        "id": "numerical-record",
        "reaction": "e + Ar -> e + e + Ar+",
        "type": "ionization",
        "kind": "rate_coefficient",
        "status": "reviewed",
        "form": "constant",
        "unit": "m3/s",
        "parameters": {"value": 1e-15},
        "independent_variable": "gas_temperature",
        "validity": {"quantity": "gas_temperature", "minimum": 300, "maximum": 300, "unit": "K"},
        "energy_properties": {
            quantity: {
                "value": value,
                "unit": "eV",
                "tier": "reviewed",
                "review_scope": [quantity] if scopes and quantity in scopes else [],
                "definition": "products_minus_reactants"
                if quantity == "delta_e_eV"
                else "channel_threshold",
                "formation_reference": {"temperature_K": 0} if quantity == "delta_e_eV" else None,
            }
            for quantity, value in (("threshold_eV", 17.0), ("delta_e_eV", 16.0))
        },
    }
    if scopes is not None:
        record["review_scope"] = scopes
    path.write_text(
        yamlio.dump({"snapshot_version": 3, "kind": "rate_coefficient", "records": [record]}),
        encoding="utf-8",
    )
    return path


def selected_reaction(analysis):
    return next(
        reaction
        for reaction in analysis.candidates.reactions.values()
        if reaction.process == "ionization"
        and any(term.species == "Ar+@ground" for term in reaction.products)
        and any(term.species == "Ar@ground" for term in reaction.reactants)
    )


def requested_energy_results(analysis, reaction, records):
    catalog = EvidenceCatalog(reaction_records=records)
    conditions = Conditions()
    evaluation = evaluate(analysis.candidates, catalog, conditions)
    return {
        quantity: resolve(
            DataRequest(reaction.id, quantity),
            candidates=analysis.candidates,
            evaluation=evaluation,
            catalog=catalog,
            conditions=conditions,
        )
        for quantity in ("threshold_eV", "state_energy_difference_eV")
    }


@pytest.mark.parametrize(
    "scopes",
    [None, [], ["rate_coefficient"], ["channel_assertion"], ["threshold_eV"], ["delta_e_eV"]],
)
def test_snapshot_review_qualifies_only_its_declared_claims(tmp_path: Path, scopes) -> None:
    source = snapshot(tmp_path / "snapshot.yaml", scopes)
    case = Case(
        "scope",
        ("Ar",),
        supplies=("e",),
        conditions=Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("state", "kinetics", "reaction_evidence")),
    )
    analysis = analyze(case, EvidenceCatalog.load_paths((source,)))
    reaction = selected_reaction(analysis)
    assessments = analysis.evaluation.reaction_assessments[reaction.id]
    values = requested_energy_results(
        analysis, reaction, analysis.evaluation.reaction_evidence[reaction.id].records
    )
    numerical = bool(scopes and "rate_coefficient" in scopes)
    assert assessments["reaction_evidence"].verdict == (
        "pass" if scopes and "channel_assertion" in scopes else "unknown"
    )
    assert quantity_payload(analysis.evaluation, reaction.id, "rate_coefficient").status == (
        "coefficient" if numerical else "unavailable"
    )
    assert (values["threshold_eV"].status == "available") == bool(
        scopes and "threshold_eV" in scopes
    )
    assert (values["state_energy_difference_eV"].status == "available") == bool(
        scopes and "delta_e_eV" in scopes
    )


def test_numerical_snapshot_and_ingest_agree_without_recreating_channel_review(tmp_path) -> None:
    source = snapshot(tmp_path / "snapshot.yaml", ["rate_coefficient"])
    case = Case(
        "scope",
        ("Ar",),
        supplies=("e",),
        conditions=Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("state", "kinetics", "reaction_evidence")),
    )
    direct = analyze(case, EvidenceCatalog.load_paths((source,)))
    bundle, overlay = tmp_path / "bundle", tmp_path / "matching" / "overlay.yaml"
    export.write(bundle, direct)
    assert ingest.ingest(source, bundle, overlay.parent).accepted == 1
    staged = analyze(case, EvidenceCatalog.load_paths((overlay,)))
    reaction = selected_reaction(direct)
    for analysis in (direct, staged):
        judgments = analysis.evaluation.reaction_assessments[reaction.id]
        assert judgments["reaction_evidence"].verdict == "unknown"
        values = requested_energy_results(
            analysis, reaction, analysis.evaluation.reaction_evidence[reaction.id].records
        )
        assert values["threshold_eV"].status != "available"
        assert values["state_energy_difference_eV"].status != "available"
        assert quantity_payload(analysis.evaluation, reaction.id, "rate_coefficient").value == 1e-15


@pytest.mark.parametrize("status", ["rejected", "conflicting"])
def test_rejected_or_conflicting_source_cannot_be_approved_by_a_reviewed_tier(tmp_path, status):
    source = snapshot(tmp_path / "snapshot.yaml", ["channel_assertion", "threshold_eV"])
    document = yamlio.load(source.read_text(encoding="utf-8"))
    document["records"][0].update(status=status, tier="reviewed")
    source.write_text(yamlio.dump(document), encoding="utf-8")
    case = Case(
        "scope",
        ("Ar",),
        supplies=("e",),
        conditions=Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("state", "kinetics", "reaction_evidence")),
    )
    analysis = analyze(case, EvidenceCatalog.load_paths((source,)))
    reaction = selected_reaction(analysis)
    assert (
        analysis.evaluation.reaction_assessments[reaction.id]["reaction_evidence"].verdict
        == "unknown"
    )
    values = requested_energy_results(
        analysis, reaction, analysis.evaluation.reaction_evidence[reaction.id].records
    )
    assert values["threshold_eV"].status != "available"
    use = quantity_payload(analysis.evaluation, reaction.id, "rate_coefficient")
    assert use.status == ("conflict" if status == "conflicting" else "unavailable")
    assert use.value is None


def channel_declaration(reaction) -> ReactionRecord:
    return ReactionRecord(
        "channel-record",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        tuple(
            parse_state_id(name)
            for name in sorted({term.species for term in (*reaction.reactants, *reaction.products)})
        ),
        energy_properties={
            "threshold_eV": Property(
                16.0,
                "eV",
                tier="reviewed",
                review_scope=("threshold_eV",),
                definition="channel_threshold",
            )
        },
        status="reviewed",
        tier="reviewed",
        review_scope=("channel_assertion", "threshold_eV"),
    )


@pytest.mark.parametrize(
    ("scopes", "verdict"),
    [
        (("channel_assertion",), "unknown"),
        (("threshold_eV",), "pass"),
        (("rate_coefficient",), "pass"),
    ],
)
def test_a_stated_conflict_affects_only_its_scoped_claim(scopes, verdict) -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = channel_declaration(reaction)
    conflicting = replace(
        reviewed,
        id="another-source",
        status="conflicting",
        review_scope=scopes,
        energy_properties={
            "threshold_eV": replace(
                reviewed.energy_properties["threshold_eV"], status="conflicting"
            )
        }
        if "threshold_eV" in scopes
        else {},
    )
    for ordered in ((reviewed, conflicting), (conflicting, reviewed)):
        evidence = ReactionEvidence(ordered)
        assert assess_reaction_evidence(reaction, evidence).verdict == verdict
        values = requested_energy_results(analysis, reaction, ordered)
        assert values["threshold_eV"].status == "available"
        assert values["threshold_eV"].payload["value"] == 16.0
        assert values["threshold_eV"].selected_record_refs == (
            calculation_record_reference(reviewed),
        )


@pytest.mark.parametrize("same_id", [False, True])
def test_another_energy_quantity_does_not_change_the_channel_assertion(same_id) -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = channel_declaration(reaction)
    changed = replace(
        reviewed,
        id=reviewed.id if same_id else "independent-source",
        energy_properties={
            "threshold_eV": Property(17.0, "eV", tier="reviewed", review_scope=("threshold_eV",))
        },
    )
    for ordered in ((reviewed, changed), (changed, reviewed)):
        result = assess_reaction_evidence(reaction, ReactionEvidence(ordered))
        assert result.verdict == "pass"


def test_reacquisition_context_alone_is_not_a_channel_record_identity_conflict() -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = replace(
        channel_declaration(reaction), source_declaration={"acquisition": {"retrieved_at": "A"}}
    )
    reacquired = replace(reviewed, source_declaration={"acquisition": {"retrieved_at": "B"}})
    assert (
        assess_reaction_evidence(reaction, ReactionEvidence((reviewed, reacquired))).verdict
        == "pass"
    )


@pytest.mark.parametrize("same_id", [False, True])
def test_a_conflict_for_another_process_is_relevant_only_when_its_record_id_collides(
    same_id,
) -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = channel_declaration(reaction)
    other_process = replace(
        reviewed,
        id=reviewed.id if same_id else "other-process",
        process="dissociation",
        status="conflicting",
        review_scope=("channel_assertion",),
    )
    evidence = ReactionEvidence((reviewed,), (other_process,))
    assert assess_reaction_evidence(reaction, evidence).verdict == (
        "unknown" if same_id else "pass"
    )


@pytest.mark.parametrize("changed", ["threshold_eV", "delta_e_eV"])
def test_same_record_other_scalar_conflict_does_not_discard_an_independent_energy_value(
    changed,
) -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = replace(
        channel_declaration(reaction),
        energy_properties=channel_declaration(reaction).energy_properties
        | {
            "delta_e_eV": Property(
                10.0,
                "eV",
                tier="reviewed",
                review_scope=("delta_e_eV",),
                definition="products_minus_reactants",
                formation_reference=FormationReference(0),
            )
        },
        review_scope=("channel_assertion", "threshold_eV", "delta_e_eV"),
        source_declaration={
            "energy_properties": {
                "threshold_eV": {"value": 16.0, "unit": "eV"},
                "delta_e_eV": {"value": 10.0, "unit": "eV"},
            }
        },
    )
    declaration = {
        "energy_properties": {
            name: dict(value)
            for name, value in reviewed.source_declaration["energy_properties"].items()
        }
    }
    declaration["energy_properties"][changed]["value"] = 20.0
    another = replace(
        reviewed,
        energy_properties=reviewed.energy_properties
        | {changed: replace(reviewed.energy_properties[changed], value=20.0)},
        source_declaration=declaration,
    )
    for ordered in ((reviewed, another), (another, reviewed)):
        evidence = ReactionEvidence(ordered)
        assert assess_reaction_evidence(reaction, evidence).verdict == "pass"
        values = requested_energy_results(analysis, reaction, ordered)
        changed_output = (
            "threshold_eV" if changed == "threshold_eV" else "state_energy_difference_eV"
        )
        retained_output = (
            "state_energy_difference_eV" if changed == "threshold_eV" else "threshold_eV"
        )
        assert values[changed_output].status != "available"
        assert values[retained_output].status == "available"


def test_channel_claim_projection_keeps_unknown_scientific_conditions() -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = replace(
        channel_declaration(reaction),
        source_declaration={"conditions": {"unmodelled_distribution": "A"}},
    )
    another = replace(reviewed, source_declaration={"conditions": {"unmodelled_distribution": "B"}})
    for ordered in ((reviewed, another), (another, reviewed)):
        assert assess_reaction_evidence(reaction, ReactionEvidence(ordered)).verdict == "unknown"


def test_channel_claim_projection_does_not_compare_coefficient_parameters() -> None:
    analysis = analyze(Case("scope", ("Ar",)), EvidenceCatalog())
    reaction = selected_reaction(analysis)
    reviewed = replace(
        channel_declaration(reaction),
        source_declaration={"form": "constant", "parameters": {"value": 1.0}, "unit": "m3/s"},
    )
    another = replace(
        reviewed,
        source_declaration={"form": "constant", "parameters": {"value": 2.0}, "unit": "m3/s"},
    )
    assert (
        assess_reaction_evidence(reaction, ReactionEvidence((reviewed, another))).verdict == "pass"
    )
