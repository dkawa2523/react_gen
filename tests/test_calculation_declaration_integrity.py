"""Unavailable originals stop their own values without rewriting source declarations."""

from copy import deepcopy
from dataclasses import replace

import pytest

from reactgen import export, outcomes, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence, snapshot_state
from reactgen.numeric import data_use
from reactgen.pipeline import analyze
from reactgen.qualification import property_offers
from reactgen.records import (
    Property,
    ReactionRecord,
    SourceRef,
    calculation_record_reference,
    channel_energy_offer,
    normalized_dataset,
)
from reactgen.result_validation import validate_result
from reactgen.scientific_assets import ScientificAsset


def _missing_snapshot(tmp_path):
    reference = {"path": "missing.json", "sha256": "a" * 64}
    calculated = {
        "tier": "reviewed",
        "method": "calculated",
        "provenance": {"provider": "psi4_calculation"},
        "source_declaration": {"report": reference},
    }
    record = {
        "species": "Ar@ground",
        "phase": "gas",
        "record_id": "original-declaration",
        "tier": "reviewed",
        "existence": "confirmed",
        "existence_source": "independent observation",
        "review_scope": ["state_existence"],
        "provenance": {"provider": "psi4_calculation"},
        "calculation_assets": [reference],
        "source_declaration": {"report": reference},
        "properties": {
            "ionization_energy_eV": calculated
            | {
                "value": 16,
                "unit": "eV",
                "definition": "atomic",
                "related_state": "Ar+@ground",
                "review_scope": ["ionization_energy_eV"],
            },
            "mass_amu": {
                "value": 40,
                "unit": "amu",
                "tier": "reviewed",
                "method": "measured",
                "review_scope": ["mass_amu"],
                "provenance": {"provider": "laboratory"},
            },
        },
        "thermo": calculated
        | {
            "low": [2.5, 0, 0, 0, 0, 0, 0],
            "high": [2.5, 0, 0, 0, 0, 0, 0],
            "t_min": 200,
            "t_mid": 1000,
            "t_max": 3000,
            "phase": "gas",
            "standard_pressure_Pa": 100000,
            "review_scope": ["thermochemical_model"],
        },
    }
    path = tmp_path / "snapshot.yaml"
    path.write_text(
        yamlio.dump({"snapshot_version": 3, "kind": "state_property", "records": [record]}),
        encoding="utf-8",
    )
    return path, snapshot_state(record, {})


def test_missing_original_preserves_review_source_reference_and_independent_mass(tmp_path):
    path, declared = _missing_snapshot(tmp_path)
    reference = calculation_record_reference(declared)
    catalog = EvidenceCatalog.load_paths((path,))
    candidate = parse_state_id("Ar")
    checked = catalog.state(candidate).records[0]
    assert calculation_record_reference(checked) == reference
    assert checked.properties == declared.properties
    assert checked.thermo == declared.thermo
    assert checked.calculation_asset_error
    assert not checked.checked_quantities
    result = analyze(
        Case(
            "independent declarations", ("Ar",), screening=Screening(families=(), layers=("state",))
        ),
        catalog,
    )
    assert result.evaluation.state_assessments[candidate.id]["state"].verdict == "pass"
    assert result.query(DataRequest(candidate.id, "mass_amu")).document()["value"] == 40
    ionization = result.query(
        DataRequest(
            candidate.id, "ionization_energy_eV", related_state="Ar+@ground", definition="atomic"
        )
    ).document()
    assert ionization["status"] != "available"
    assert any(
        "repair the calculation originals" in item["reason"] for item in ionization["requirements"]
    )
    model = result.query(DataRequest(candidate.id, "thermochemical_model")).document()
    assert model["status"] != "available"
    assert any(
        "repair the calculation originals" in item["reason"] for item in model["requirements"]
    )
    saved = export.write(tmp_path / "result", result)
    loaded = export.read(tmp_path / "result", verify_views=True)
    assert loaded["quantity_results"] == saved["quantity_results"]
    assert any(
        record["properties"]["ionization_energy_eV"]["tier"] == "reviewed"
        for state in loaded["states"]
        for record in state.get("evidence", {}).get("records", ())
        if "ionization_energy_eV" in record.get("properties", {})
    )


def _numeric_parent():
    reaction = RequestedReaction("e + Ar -> e + Ar", "elastic")

    def dataset(identifier, value, method, provider):
        return normalized_dataset(
            {
                "id": identifier,
                "kind": "rate_coefficient",
                "form": "constant",
                "parameters": {"value": value},
                "unit": "m3/s",
                "reaction_order": 2,
                "independent_variable": "gas_temperature",
                "validity": {
                    "quantity": "gas_temperature",
                    "minimum": 300,
                    "maximum": 1000,
                    "unit": "K",
                },
                "tier": "reviewed",
                "review_scope": ["rate_coefficient"],
                "method": method,
                "provenance": {"provider": provider},
            }
        )

    calculated = dataset("calculated", 9e-15, "calculated", "psi4_calculation")
    measured = dataset("measured", 2e-15, "measured", "laboratory")
    parent = ReactionRecord(
        "mixed sources",
        reaction.candidate.equation_key,
        reaction.candidate.family,
        reaction.process,
        reaction.states,
        datasets=(calculated, measured),
        energy_properties={
            "delta_e_eV": Property(
                0,
                "eV",
                tier="reviewed",
                method="calculated",
                definition="products_minus_reactants",
                review_scope=("delta_e_eV",),
            ),
            "threshold_eV": Property(
                0,
                "eV",
                tier="reviewed",
                method="measured",
                definition="channel_threshold",
                review_scope=("threshold_eV",),
            ),
        },
        provenance=SourceRef(provider="psi4_calculation"),
        calculation_asset_error="missing calculation report",
    )
    return reaction.candidate, parent


def test_unavailable_parent_originals_do_not_hide_an_independent_numerical_value():
    reaction, parent = _numeric_parent()
    reference = calculation_record_reference(parent)
    result = data_use(reaction, ReactionEvidence((parent,)), Conditions(gas_temperature_K=300))
    assert result.status == "coefficient"
    assert result.dataset_id == "measured"
    assert result.value == 2e-15
    by_id = {item.dataset_id: item for item in result.datasets}
    assert by_id["calculated"].status == "invalid"
    assert "missing calculation report" in by_id["calculated"].reason
    assert parent.datasets[0].tier == "reviewed"
    assert channel_energy_offer(parent, "delta_e_eV") is None
    assert channel_energy_offer(parent, "threshold_eV").value == 0
    assert calculation_record_reference(parent) == reference


def test_state_view_checks_raw_originals_before_offering_a_reviewed_calculated_value(tmp_path):
    _, declared = _missing_snapshot(tmp_path)
    raw = replace(declared, calculation_reports={"a" * 64: "changed retained report"})
    assert raw.calculation_asset_error is None
    view = StateEvidence("exact", (raw,), target=raw.candidate.id)
    assert property_offers(view, "ionization_energy_eV") == []
    assert [prop.value for _, prop in property_offers(view, "mass_amu")] == [40]
    assert view.records[0].reviewed_for("state_existence")
    assert calculation_record_reference(view.records[0]) == calculation_record_reference(raw)
    assert raw.calculation_asset_error is None


def test_reaction_view_rejects_damaged_calculation_and_uses_the_measurement():
    reaction, parent = _numeric_parent()
    raw = replace(
        parent,
        calculation_asset_error=None,
        calculation_assets=(ScientificAsset("report.json", "a" * 64),),
        calculation_reports={"a" * 64: "changed retained report"},
    )
    view = ReactionEvidence((raw,))
    conditions = Conditions(gas_temperature_K=300)
    aggregate = data_use(reaction, view, conditions)
    calculated = next(item for item in aggregate.datasets if item.dataset_id == "calculated")
    assert calculated.status == "invalid"
    assert "retained calculation original" in calculated.reason
    assert (aggregate.dataset_id, aggregate.value) == ("measured", 2e-15)
    assert calculation_record_reference(view.records[0]) == calculation_record_reference(raw)
    assert raw.calculation_asset_error is None


@pytest.mark.parametrize("overlay", [False, True])
def test_an_independent_offer_can_supply_the_same_numerical_declaration(overlay):
    reaction, parent = _numeric_parent()
    parent = replace(parent, datasets=(parent.datasets[0],))
    good = replace(parent, id="independent intact source", calculation_asset_error=None)
    evidence = (
        ReactionEvidence((parent,), overlay_datasets=parent.datasets)
        if overlay
        else ReactionEvidence((parent, good))
    )
    result = data_use(reaction, evidence, Conditions(gas_temperature_K=300))
    assert result.status == "coefficient"
    assert result.dataset_id == "calculated"


def test_saved_numerical_use_cannot_restore_a_value_from_unavailable_originals(tmp_path):
    reaction, parent = _numeric_parent()
    case = Case(
        "numerical originals",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(families=("electron",), processes=("elastic",), layers=()),
        conditions=Conditions(gas_temperature_K=300),
    )
    result = analyze(case, EvidenceCatalog(reaction_records=(parent,)))
    quantity = result.query(DataRequest(reaction.id, "rate_coefficient"))
    saved = export.write(tmp_path, result)
    loaded = export.read(tmp_path, verify_views=True)
    assert loaded["quantity_results"][quantity.request.key]["value"] == 2e-15
    changed = deepcopy(saved)
    assessment = next(
        value
        for value in changed["quantity_results"][quantity.request.key]["datasets"]
        if value["dataset_id"] == "calculated"
    )
    assessment.update(
        status="valid", value=9e-15, unit="m3/s", requirements=[], reason="claimed value"
    )
    outcomes.add_labels(changed)
    with pytest.raises(ValueError, match="calculation originals"):
        validate_result(changed)
