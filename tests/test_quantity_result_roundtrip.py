"""Requested uses retain their science and work outside the candidate graph."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from reactgen import export, needs, quantities
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.records import (
    Property,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    normalized_dataset,
)
from reactgen.selection import DataSelection, QuantitySelection


def _analysis(records=()):
    case = Case("independent quantities", ("Ar",), screening=Screening(families=(), layers=()))
    catalog = EvidenceCatalog(state_records=records)
    return case, catalog, analyze(case, catalog)


def _assess(request, case, catalog, result):
    return quantities.assess(
        request,
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=case.conditions,
    )


def test_conflicting_foreign_quantity_keeps_records_and_selection_work(tmp_path):
    helium = parse_state_id("He")
    records = tuple(
        StateRecord(
            name,
            helium,
            properties={
                "ionization_energy_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="atomic",
                    related_state="He+@ground",
                    review_scope=("ionization_energy_eV",),
                )
            },
            candidate_scope="reference_only",
        )
        for name, value in (("first", 24), ("second", 26))
    )
    case, catalog, result = _analysis(records)
    request = DataRequest("He@ground", "ionization_energy_eV", "He+@ground")
    value = _assess(request, case, catalog, result)
    assert value["status"] == "conflict"
    assert len(value["record_refs"]) == 2
    assert value["selected_record_refs"] == []
    export.write(tmp_path / "result", result)
    saved = export.read(tmp_path / "result", verify_views=True)
    assert "He@ground" not in {row["id"] for row in saved["states"]}
    assert saved["metadata"]["supply_state_ids"] == ["Ar@ground"]
    shown = registered_records(saved, request.target, request.quantity, detail=True)
    assert len(shown["records"]) == 2
    assert shown["quantity_results"][0] == value
    tasks = needs.build(saved, detail=True)["work_details"]
    assert any(task["responsibility"] == "source_selection" for task in tasks)


def test_saved_quantity_rejects_changed_request_or_selected_value():
    helium = parse_state_id("He")
    record = StateRecord(
        "mass",
        helium,
        properties={"mass_amu": Property(4, "amu", tier="reviewed", review_scope=("mass_amu",))},
    )
    case, catalog, result = _analysis((record,))
    request = DataRequest("He@ground", "mass_amu")
    value = _assess(request, case, catalog, result)
    assert value["status"] == "available"
    original = export.document(result)
    for field in ("value", "unit", "request"):
        changed = deepcopy(original)
        quantity = changed["quantity_results"][request.key]
        if field == "value":
            quantity["value"] = 5
        elif field == "unit":
            quantity["unit"] = "eV"
        else:
            quantity["request"]["target"] = "Ne@ground"
        with pytest.raises(ValueError, match="quantity"):
            export.validate(changed)


def test_missing_formation_references_remain_distinct_work():
    case, catalog, result = _analysis()
    for temperature in (0, 300):
        _assess(
            DataRequest(
                "He@ground",
                "enthalpy_formation_eV",
                reference={"temperature_K": temperature, "basis": "standard_elements"},
            ),
            case,
            catalog,
            result,
        )
    tasks = needs.build(export.document(result), detail=True)["work_details"]
    assert len(tasks) == 2
    assert {
        (task.get("data_request") or task["request"])["reference"]["temperature_K"]
        for task in tasks
    } == {0, 300}


def _rate_analysis(*, reverse=False, layers=("kinetics",)):
    channel = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "saved rate",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        screening=Screening(layers=layers, families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
        conditions=Conditions(gas_temperature_K=300),
        data_selection=DataSelection(
            quantities={"rate_coefficient": QuantitySelection(providers=("chosen",))}
        ),
    )
    datasets = tuple(
        normalized_dataset(
            {
                "id": name,
                "kind": "rate_coefficient",
                "form": "arrhenius",
                "unit": "cm3/s",
                "parameters": {"A": amplitude, "b": 1, "Ea": 0},
                "parameter_units": {"A": "cm3/s", "Ea": "eV"},
                "reference_temperature_K": 300,
                "reaction_order": 2,
                "observable": "reaction_rate",
                "independent_variable": "gas_temperature",
                "validity": {
                    "quantity": "gas_temperature",
                    "minimum": 100,
                    "maximum": 1000,
                    "unit": "K",
                },
                "status": "reviewed",
                "source": {"provider": name},
                "review_scope": ["rate_coefficient"],
            }
        )
        for name, amplitude in (("chosen", 2e-9), ("other", 4e-9))
    )
    catalog = EvidenceCatalog(
        overlay_datasets={channel.candidate.id: tuple(reversed(datasets)) if reverse else datasets}
    )
    return channel, case, catalog, analyze(case, catalog)


@pytest.mark.parametrize("field", ["value", "unit", "status", "selected_record_refs"])
def test_saved_case_point_quantity_cannot_disagree_with_its_row_projection(field):
    channel, case, catalog, result = _rate_analysis()
    outcome = _assess(DataRequest(channel.candidate.id, "rate_coefficient"), case, catalog, result)
    payload = export.document(result)
    saved = payload["quantity_results"][DataRequest(**outcome["request"]).key]
    saved[field] = {
        "value": 9e-15,
        "unit": "s-1",
        "status": "unavailable",
        "selected_record_refs": ["other"],
    }[field]
    with pytest.raises(ValueError, match="quantity"):
        export.validate(payload)


def _curve_analysis(*, layers=("kinetics",)):
    channel, case, _, _ = _rate_analysis(layers=layers)
    curve = normalized_dataset(
        {
            "id": "curve",
            "kind": "cross_section",
            "form": "constant",
            "parameters": {"value": 1e-20},
            "unit": "m2",
            "status": "reviewed",
            "observable": "momentum_transfer",
            "independent_variable": "electron_energy",
            "validity": {"quantity": "electron_energy", "minimum": 0, "maximum": 100, "unit": "eV"},
            "review_scope": ["cross_section"],
        }
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: (curve,)})
    return channel, case, catalog, analyze(case, catalog)


def test_saved_native_curve_keeps_the_analysis_source_policy(tmp_path):
    channel, case, catalog, result = _curve_analysis()
    outcome = _assess(
        DataRequest(channel.candidate.id, "cross_section", definition="momentum_transfer"),
        case,
        catalog,
        result,
    )
    assert outcome["status"] == "available"
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    changed = saved["quantity_results"][DataRequest(**outcome["request"]).key]
    changed["selection_policy"] = {"mode": "prefer", "providers": ["unlisted"]}
    with pytest.raises(ValueError, match="source policy"):
        export.validate(saved)


def _single_quantity_analysis(quantity):
    channel, case, catalog, _ = (
        _curve_analysis(layers=()) if quantity == "cross_section" else _rate_analysis(layers=())
    )
    dataset = catalog.reaction(channel.candidate).datasets[0]
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: (dataset,)})
    return channel, case, catalog, analyze(case, catalog)


@pytest.mark.parametrize("quantity", ["cross_section", "rate_coefficient"])
@pytest.mark.parametrize("change", ["status", "scope", "tier", "applicability", "parameters"])
def test_saved_available_quantity_requires_eligible_source_declarations(quantity, change):
    channel, case, catalog, result = _single_quantity_analysis(quantity)
    request = DataRequest(channel.candidate.id, quantity)
    assert _assess(request, case, catalog, result)["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    source = row["evidence"]["overlay_datasets"][0]
    if change == "status":
        source["status"] = "rejected"
    elif change == "scope":
        source["review_scope"] = []
    elif change == "tier":
        source["tier"] = "imported"
    elif change == "applicability":
        source["validity"]["unresolved_conditions"] = {"wall_material": "specified surface"}
    else:
        source["parameters"]["value" if quantity == "cross_section" else "A"] = -1

    changed_catalog = EvidenceCatalog(
        overlay_datasets={channel.candidate.id: (normalized_dataset(source),)}
    )
    changed = analyze(case, changed_catalog)
    assert _assess(request, case, changed_catalog, changed)["status"] != "available"
    with pytest.raises(ValueError, match="quantity|data_use|dataset|numerical"):
        export.validate(saved)


def test_saved_rate_requires_its_own_declared_application_range():
    channel, case, catalog, result = _single_quantity_analysis("rate_coefficient")
    request = DataRequest(channel.candidate.id, "rate_coefficient")
    assert _assess(request, case, catalog, result)["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    row["evidence"]["overlay_datasets"][0]["validity"]["maximum"] = 250
    with pytest.raises(ValueError, match="quantity|data_use|dataset|numerical"):
        export.validate(saved)


def _energy_rate_analysis(*, source_frame="lab"):
    channel, case, _, _ = _rate_analysis(layers=())
    case = replace(
        case,
        conditions=Conditions(
            collision_energy_eV=10,
            collision_energy_frame="lab",
            projectile_state="e",
            target_state="Ar@ground",
            target_at_rest=True,
        ),
    )
    source = normalized_dataset(
        {
            "id": "beam rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "parameters": {"value": 1e-15},
            "unit": "m3/s",
            "reaction_order": 2,
            "observable": "reaction_rate",
            "independent_variable": "electron_energy",
            "validity": {
                "quantity": "electron_energy",
                "minimum": 1,
                "maximum": 100,
                "unit": "eV",
                "unresolved_conditions": {
                    "energy_frame": source_frame,
                    "projectile_state": "e",
                    "target_state": "Ar@ground",
                },
            },
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
            "source": {"provider": "chosen"},
        }
    )
    argon = parse_state_id("Ar@ground")
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                "argon mass",
                argon,
                properties={
                    "mass_amu": Property(39.948, "amu", tier="reviewed", review_scope=("mass_amu",))
                },
            ),
        ),
        overlay_datasets={channel.candidate.id: (source,)},
    )
    return channel, case, catalog, analyze(case, catalog)


@pytest.mark.parametrize("alternate_point", [False, True])
@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("energy_frame", "unidentified"),
        ("projectile_state", "Ne@ground"),
        ("target_state", "Ne@ground"),
    ],
)
def test_saved_rate_requires_its_own_incident_coordinate_declaration(field, value, alternate_point):
    channel, case, catalog, result = _energy_rate_analysis()
    request = DataRequest(
        channel.candidate.id,
        "rate_coefficient",
        conditions={"collision_energy_eV": 20} if alternate_point else {},
    )
    assert _assess(request, case, catalog, result)["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    source = row["evidence"]["overlay_datasets"][0]
    source["validity"]["unresolved_conditions"][field] = value

    changed_catalog = replace(
        catalog,
        overlay_datasets={channel.candidate.id: (normalized_dataset(source),)},
    )
    changed = analyze(case, changed_catalog)
    assert _assess(request, case, changed_catalog, changed)["status"] != "available"
    with pytest.raises(ValueError, match="quantity|data_use|dataset|numerical"):
        export.validate(saved)


def test_saved_rate_retains_the_observed_coordinate_conversion(tmp_path):
    channel, case, catalog, result = _energy_rate_analysis(source_frame="com")
    outcome = _assess(DataRequest(channel.candidate.id, "rate_coefficient"), case, catalog, result)
    assert outcome["status"] == "available"
    assert outcome["value"] == pytest.approx(1e-15)
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize("quantity", ["cross_section", "rate_coefficient"])
@pytest.mark.parametrize("independent", [False, True])
def test_stopped_parent_keeps_only_independently_qualified_numerical_offers(quantity, independent):
    channel, case, catalog, _ = _single_quantity_analysis(quantity)
    dataset = catalog.reaction(channel.candidate).datasets[0]
    parent = ReactionRecord(
        "parent",
        channel.candidate.equation_key,
        channel.candidate.family,
        channel.process,
        channel.states,
        datasets=(dataset,),
        status="reviewed",
        tier="reviewed",
        review_scope=("channel_assertion",),
    )
    overlays = {channel.candidate.id: (dataset,)} if independent else {}
    catalog = EvidenceCatalog(reaction_records=(parent,), overlay_datasets=overlays)
    result = analyze(case, catalog)
    request = DataRequest(channel.candidate.id, quantity)
    assert _assess(request, case, catalog, result)["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    next(record for record in row["evidence"]["records"] if record["id"] == "parent")["status"] = (
        "rejected"
    )

    stopped = EvidenceCatalog(
        reaction_records=(replace(parent, status="rejected"),), overlay_datasets=overlays
    )
    fresh = analyze(case, stopped)
    assert (_assess(request, case, stopped, fresh)["status"] == "available") == independent
    if independent:
        export.validate(saved)
    else:
        with pytest.raises(ValueError, match="quantity|data_use|dataset|numerical"):
            export.validate(saved)


def test_quantity_projection_failure_does_not_publish_a_canonical_file(tmp_path):
    channel, case, catalog, result = _rate_analysis()
    outcome = _assess(DataRequest(channel.candidate.id, "rate_coefficient"), case, catalog, result)
    key = DataRequest(**outcome["request"]).key
    owned = result.quantity_results[key]
    result.quantity_results[key] = replace(owned, payload=replace(owned.payload, value=9e-15))
    with pytest.raises(ValueError, match="quantity|data_use"):
        export.write(tmp_path / "invalid", result)
    assert not (tmp_path / "invalid" / "result.yaml").exists()


@pytest.mark.parametrize("quantity", ["cross_section", "rate_coefficient"])
def test_saved_table_point_does_not_reopen_its_original_asset(tmp_path, monkeypatch, quantity):
    channel, case, _, _ = _rate_analysis()
    curve = quantity == "cross_section"
    axis = "electron_energy" if curve else "gas_temperature"
    original = tmp_path / "values.csv"
    original.write_text(
        "energy_eV,sigma_m2\n1,1e-20\n100,2e-20\n"
        if curve
        else "temperature_K,k_m3_s\n200,2e-15\n600,6e-15\n",
        encoding="utf-8",
    )
    dataset = normalized_dataset(
        {
            "id": "table",
            "kind": quantity,
            "form": "table",
            "unit": "m2" if curve else "m3/s",
            "reaction_order": None if curve else 2,
            "observable": "momentum_transfer" if curve else "reaction_rate",
            "independent_variable": axis,
            "asset": original.name,
            "validity": {
                "quantity": axis,
                "minimum": 1 if curve else 200,
                "maximum": 100 if curve else 600,
                "unit": "eV" if curve else "K",
            },
            "status": "reviewed",
            "review_scope": [quantity],
        },
        base=tmp_path,
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: (dataset,)})
    result = analyze(case, catalog)
    assert (
        _assess(DataRequest(channel.candidate.id, quantity), case, catalog, result)["status"]
        == "available"
    )
    saved = export.write(tmp_path / "result", result)
    original.unlink()
    read_bytes = Path.read_bytes

    def without_original(path):
        assert path != original
        return read_bytes(path)

    monkeypatch.setattr(Path, "read_bytes", without_original)
    assert export.read(tmp_path / "result", verify_views=True) == saved
    for checksum in (None, "bad"):
        changed = deepcopy(saved)
        row = next(row for row in changed["reactions"] if row["id"] == channel.candidate.id)
        row["evidence"]["overlay_datasets"][0]["asset"]["sha256"] = checksum
        with pytest.raises(ValueError, match="asset observation"):
            export.validate(changed)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("field", ["value", "unit", "selection_policy"])
def test_alternate_rate_point_keeps_source_arithmetic_units_and_policy(tmp_path, reverse, field):
    channel, case, catalog, result = _rate_analysis(reverse=reverse)
    point = DataRequest(
        channel.candidate.id,
        "rate_coefficient",
        conditions={"gas_temperature_K": 600},
        definition="reaction_rate",
    )
    outcome = _assess(point, case, catalog, result)
    assert outcome["value"] == pytest.approx(4e-15)
    assert result.evaluation.data_use[channel.candidate.id].value == pytest.approx(2e-15)
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    changed = saved["quantity_results"][DataRequest(**outcome["request"]).key]
    if field == "selection_policy":
        changed[field] = {"mode": "only", "providers": ["other"]}
    else:
        changed[field] = 8e-15 if field == "value" else "s-1"
        # Keep the local projection internally consistent: the selected source
        # and its native units still have to justify this different point.
        selected = next(row for row in changed["datasets"] if row["dataset_id"] == "chosen")
        selected[field] = changed[field]
    with pytest.raises(ValueError, match="quantity|data_use"):
        export.validate(saved)


def test_alternate_direct_standard_quantity_validates_its_own_saved_point_and_source(tmp_path):
    channel = RequestedReaction("H2 -> 2 H", "dissociation")
    case = Case(
        "standard points",
        ("H2",),
        reactions=(channel,),
        screening=Screening(layers=(), families=("neutral",), processes=("dissociation",)),
        limits=Limits(max_atoms=2, max_depth=1),
        conditions=Conditions(gas_temperature_K=300),
    )
    records = tuple(
        ReactionRecord(
            f"point-{temperature}",
            channel.candidate.equation_key,
            channel.candidate.family,
            channel.process,
            channel.states,
            channel_scope="energy_relation",
            candidate_scope="reference_only",
            energy_properties={
                "delta_g_standard_eV": ReactionObservable(
                    value,
                    "eV",
                    tier="reviewed",
                    review_scope=("delta_g_standard_eV",),
                    definition="standard_reaction_gibbs_energy",
                    reaction_conditions=StandardReactionConditions(temperature, 100000),
                )
            },
        )
        for temperature, value in ((300, 0.1), (600, 0.4))
    )
    catalog = EvidenceCatalog(reaction_records=records)
    result = analyze(case, catalog)
    outcome = _assess(
        DataRequest(channel.candidate.id, "delta_g_eV", conditions={"gas_temperature_K": 600}),
        case,
        catalog,
        result,
    )
    assert outcome["value"] == 0.4
    assert outcome["conditions"] == {"temperature_K": 600, "standard_pressure_Pa": 100000}
    export.write(tmp_path, result)
    original = export.read(tmp_path, verify_views=True)
    key = DataRequest(**outcome["request"]).key
    for field, value in (
        ("value", 0.8),
        ("unit", "J"),
        ("conditions", {"temperature_K": 300, "standard_pressure_Pa": 100000}),
    ):
        changed = deepcopy(original)
        changed["quantity_results"][key][field] = value
        with pytest.raises(ValueError, match="source value or conditions"):
            export.validate(changed)
