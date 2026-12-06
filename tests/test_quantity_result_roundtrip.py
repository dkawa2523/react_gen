"""Requested uses retain their science and work outside the candidate graph."""

import importlib.util
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from reactgen import export, needs, outcomes, structure, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.records import (
    MolecularIdentity,
    Property,
    ReactionObservable,
    ReactionPathReference,
    ReactionRecord,
    SourceRef,
    StandardReactionConditions,
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.result_data import summary
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection


def _analysis(records=()):
    case = Case("independent quantities", ("Ar",), screening=Screening(families=(), layers=()))
    catalog = EvidenceCatalog(state_records=records)
    return case, catalog, analyze(case, catalog)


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
    value = result.query(request).document()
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
    value = result.query(request).document()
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
            validate_result(changed)


def test_missing_formation_references_remain_distinct_work():
    case, catalog, result = _analysis()
    for temperature in (0, 300):
        result.query(
            DataRequest(
                "He@ground",
                "enthalpy_formation_eV",
                reference={"temperature_K": temperature, "basis": "standard_elements"},
            )
        ).document()
    tasks = needs.build(export.document(result), detail=True)["work_details"]
    assert len(tasks) == 2
    assert {
        (task.get("data_request") or task["request"])["reference"]["temperature_K"]
        for task in tasks
    } == {0, 300}


def _rate_analysis(*, reverse=False, layers=("rate_coefficient",)):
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
    outcome = result.query(DataRequest(channel.candidate.id, "rate_coefficient")).document()
    payload = export.document(result)
    saved = payload["quantity_results"][DataRequest(**outcome["request"]).key]
    saved[field] = {
        "value": 9e-15,
        "unit": "s-1",
        "status": "unavailable",
        "selected_record_refs": ["other"],
    }[field]
    with pytest.raises(ValueError, match="quantity"):
        validate_result(payload)


def _curve_analysis(*, layers=("rate_coefficient",)):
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
    outcome = result.query(
        DataRequest(channel.candidate.id, "cross_section", definition="momentum_transfer")
    ).document()
    assert outcome["status"] == "available"
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    changed = saved["quantity_results"][DataRequest(**outcome["request"]).key]
    changed["selection_policy"] = {"mode": "prefer", "providers": ["unlisted"]}
    with pytest.raises(ValueError, match="source policy"):
        validate_result(saved)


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
    assert result.query(request).document()["status"] == "available"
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
    assert changed.query(request).document()["status"] != "available"
    with pytest.raises(ValueError, match="quantity|dataset|numerical"):
        validate_result(saved)


def test_saved_rate_requires_its_own_declared_application_range():
    channel, case, catalog, result = _single_quantity_analysis("rate_coefficient")
    request = DataRequest(channel.candidate.id, "rate_coefficient")
    assert result.query(request).document()["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    row["evidence"]["overlay_datasets"][0]["validity"]["maximum"] = 250
    with pytest.raises(ValueError, match="quantity|dataset|numerical"):
        validate_result(saved)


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
    assert result.query(request).document()["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    source = row["evidence"]["overlay_datasets"][0]
    source["validity"]["unresolved_conditions"][field] = value

    changed_catalog = EvidenceCatalog(
        state_records=catalog.state_records,
        overlay_datasets={channel.candidate.id: (normalized_dataset(source),)},
    )
    changed = analyze(case, changed_catalog)
    assert changed.query(request).document()["status"] != "available"
    with pytest.raises(ValueError, match="quantity|dataset|numerical"):
        validate_result(saved)


def test_saved_rate_retains_the_observed_coordinate_conversion(tmp_path):
    channel, case, catalog, result = _energy_rate_analysis(source_frame="com")
    outcome = result.query(DataRequest(channel.candidate.id, "rate_coefficient")).document()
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
    assert result.query(request).document()["status"] == "available"
    saved = export.document(result)
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    next(record for record in row["evidence"]["records"] if record["id"] == "parent")["status"] = (
        "rejected"
    )

    stopped = EvidenceCatalog(
        reaction_records=(replace(parent, status="rejected"),), overlay_datasets=overlays
    )
    fresh = analyze(case, stopped)
    assert (fresh.query(request).document()["status"] == "available") == independent
    if independent:
        validate_result(saved)
    else:
        with pytest.raises(ValueError, match="quantity|dataset|numerical"):
            validate_result(saved)


def test_public_quantity_store_cannot_replace_a_result(tmp_path):
    channel, case, catalog, result = _rate_analysis()
    outcome = result.query(DataRequest(channel.candidate.id, "rate_coefficient")).document()
    key = DataRequest(**outcome["request"]).key
    owned = result.quantity_results[key]
    with pytest.raises(TypeError):
        result.quantity_results[key] = replace(owned, payload=replace(owned.payload, value=9e-15))
    with pytest.raises(AttributeError):
        result.quantity_results = {}
    with pytest.raises(TypeError):
        result.evaluation.quantity_results[key] = owned
    export.write(tmp_path, result)
    assert export.read(tmp_path)["quantity_results"][key] == outcome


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
        result.query(DataRequest(channel.candidate.id, quantity)).document()["status"]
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
            validate_result(changed)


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
    outcome = result.query(point).document()
    assert outcome["value"] == pytest.approx(4e-15)
    assert result.query(DataRequest(channel.candidate.id, "rate_coefficient")).document()[
        "value"
    ] == pytest.approx(2e-15)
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
    with pytest.raises(ValueError, match="quantity"):
        validate_result(saved)


def _standard_reaction_analysis():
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
    return channel, result


def test_alternate_direct_standard_quantity_validates_its_own_saved_point_and_source(tmp_path):
    channel, result = _standard_reaction_analysis()
    outcome = result.query(
        DataRequest(channel.candidate.id, "delta_g_eV", conditions={"gas_temperature_K": 600})
    ).document()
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
    with pytest.raises(ValueError, match="calculated quantity"):
        validate_result(changed)


@pytest.mark.parametrize("quantity", ["mass_amu", "ionization_energy_eV"])
@pytest.mark.parametrize("reverse", [False, True])
def test_state_quantity_cannot_hide_a_qualified_comparison_source(quantity, reverse):
    state = parse_state_id("Ar")
    records = tuple(
        StateRecord(
            state.id,
            state,
            record_id=name,
            properties={
                quantity: Property(
                    value,
                    "amu" if quantity == "mass_amu" else "eV",
                    tier="reviewed",
                    definition=None if quantity == "mass_amu" else "atomic",
                    review_scope=(quantity,),
                )
            },
        )
        for name, value in (("one", 39.9), ("two", 41.0))
    )
    _, _, analysis = _analysis(tuple(reversed(records)) if reverse else records)
    outcome = analysis.query(DataRequest(state.id, quantity)).document()
    assert outcome["status"] == "conflict"
    document = export.document(analysis)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    first = calculation_record_reference(records[0])
    changed.update(status="available", value=39.9, requirements=[], selected_record_refs=[first])
    if "records" in changed:
        changed["records"] = [item for item in changed["records"] if item["record_ref"] == first]
    changed.update(outcomes.numerical_outcome(changed))
    document["summary"] = summary(document)
    with pytest.raises(ValueError, match="state quantity is not qualified"):
        validate_result(document)


def test_state_quantity_sources_remain_scoped_to_definition_pair_reference_and_review():
    state = parse_state_id("Ar")
    good = StateRecord(
        state.id,
        state,
        record_id="atomic",
        properties={
            "ionization_energy_eV": Property(
                15.8,
                "eV",
                definition="atomic",
                tier="reviewed",
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    unreviewed = replace(
        good,
        record_id="unreviewed",
        properties={
            "ionization_energy_eV": replace(
                good.properties["ionization_energy_eV"], value=900, tier="imported"
            )
        },
    )
    vertical = replace(
        good,
        record_id="different_definition",
        properties={
            "ionization_energy_eV": replace(
                good.properties["ionization_energy_eV"], value=20, definition="vertical"
            )
        },
    )
    _, _, analysis = _analysis((unreviewed, vertical, good))
    outcome = analysis.query(
        DataRequest(
            state.id,
            "ionization_energy_eV",
            related_state="Ar+@ground",
            definition="atomic",
            reference={"temperature_K": 0},
        )
    ).document()
    assert (outcome["status"], outcome["value"]) == ("available", 15.8)
    document = export.document(analysis)
    validate_result(document)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    changed.update(selected_record_refs=[], value=900)
    with pytest.raises(ValueError, match="quantity value"):
        validate_result(document)


def test_archived_nasa_model_uses_its_own_original_and_selected_source():
    state = parse_state_id("Ar")
    coefficients = (2.5, 0, 0, 0, 0, 0, 0)
    record = StateRecord(
        state.id,
        state,
        record_id="NASA",
        thermo=Thermo(
            coefficients,
            coefficients,
            200,
            1000,
            3000,
            phase="gas",
            standard_pressure_Pa=100000,
            tier="reviewed",
            review_scope=("thermochemical_model",),
        ),
    )
    _, _, analysis = _analysis((record,))
    outcome = analysis.query(
        DataRequest(
            state.id,
            "thermochemical_model",
            definition="NASA7",
            conditions={"gas_temperature_K": 300},
        )
    ).document()
    assert outcome["status"] == "available"
    document = export.document(analysis)
    validate_result(document)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    changed["model"]["low"][0] = 3.5
    with pytest.raises(ValueError, match="quantity model"):
        validate_result(document)

    # Agreement on the low-temperature polynomial does not identify the whole
    # model a recipient could evaluate above 1000 K.
    alternative = replace(
        record,
        record_id="different-high-range",
        thermo=replace(
            record.thermo,
            high=(3.5, 0, 0, 0, 0, 0, 0),
            t_max=4000,
            provenance=SourceRef(provider="extended_range"),
        ),
    )
    case, catalog, ambiguous = _analysis((alternative, record))
    request = DataRequest(**outcome["request"])
    conflict = ambiguous.query(request).document()
    assert conflict["status"] == "conflict"
    assert conflict["selected_record_refs"] == []
    assert conflict["requirements"][0]["responsibility"] == "source_selection"
    validate_result(export.document(ambiguous))
    reference_point = replace(request, conditions={}, reference={"temperature_K": 300})
    case = replace(
        case,
        data_selection=DataSelection(
            requests=((reference_point, QuantitySelection(record=record.record_id)),)
        ),
    )
    preferred = analyze(case, catalog)
    chosen = preferred.query(request)
    assert preferred.query(reference_point) is chosen
    assert chosen.document()["model"]["high"] == list(coefficients)
    preferred_source = ambiguous.query(
        request,
        selection=DataSelection(
            quantities={request.quantity: QuantitySelection(providers=("extended_range",))}
        ),
    ).document()
    assert preferred_source["status"] == "available"
    assert preferred_source["model"]["t_max"] == 4000

    for requested_point in (
        {"thermochemistry_standard_pressure_Pa": 200000},
        {"gas_temperature_K": 300, "thermochemistry_standard_pressure_Pa": 200000},
        {"gas_temperature_K": 9000, "thermochemistry_standard_pressure_Pa": 100000},
    ):
        outside = analysis.query(replace(request, conditions=requested_point)).document()
        assert outside["status"] == "out_of_range"
        assert outside["requirements"][0]["responsibility"] == "source_information"
    validate_result(export.document(analysis))


def _direct_reaction_analysis(quantity, values=(2.0,)):
    channel = RequestedReaction("H2 -> 2 H", "dissociation")
    case = Case(
        "reaction scalar",
        ("H2",),
        reactions=(channel,),
        screening=Screening(layers=(), families=("neutral",), processes=("dissociation",)),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    records = tuple(
        ReactionRecord(
            str(index),
            channel.candidate.equation_key,
            channel.candidate.family,
            channel.process,
            channel.states,
            candidate_scope="reference_only",
            channel_scope="product_resolved" if quantity == "threshold_eV" else "energy_relation",
            energy_properties={
                quantity: Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="channel_threshold",
                    review_scope=(quantity,),
                )
                if quantity == "threshold_eV"
                else ReactionObservable(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="separated_reactants",
                    review_scope=(quantity,),
                    reaction_conditions=ReactionPathReference("specified path", "forward"),
                )
            },
        )
        for index, value in enumerate(values)
    )
    return channel, records, analyze(case, EvidenceCatalog(reaction_records=records))


@pytest.mark.parametrize("quantity", ["threshold_eV", "electronic_barrier_eV"])
def test_direct_reaction_quantity_requires_its_qualified_source(quantity):
    channel, _, analysis = _direct_reaction_analysis(quantity)
    outcome = analysis.query(DataRequest(channel.candidate.id, quantity)).document()
    assert (outcome["status"], outcome["value"]) == ("available", 2.0)
    document = export.document(analysis)
    saved = document["quantity_results"][DataRequest(**outcome["request"]).key]
    saved.update(selected_record_refs=[], value=900)
    with pytest.raises(ValueError, match="reaction quantity"):
        validate_result(document)


def test_reaction_quantity_cannot_hide_a_qualified_comparison_source():
    channel, records, analysis = _direct_reaction_analysis("threshold_eV", (2.0, 3.0))
    outcome = analysis.query(DataRequest(channel.candidate.id, "threshold_eV")).document()
    assert outcome["status"] == "conflict"
    document = export.document(analysis)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    changed.update(
        status="available",
        value=2.0,
        unit="eV",
        numerical_use="reviewed",
        requirements=[],
        selected_record_refs=[calculation_record_reference(records[0])],
    )
    changed.update(outcomes.numerical_outcome(changed))
    document["summary"] = summary(document)
    with pytest.raises(ValueError, match="reaction quantity is not qualified"):
        validate_result(document)


@pytest.mark.parametrize(
    "damage", ["dependency_point", "dependency_and_input_point", "value", "unit", "conditions"]
)
def test_equilibrium_quantity_uses_its_own_saved_gibbs_request(damage):
    channel, analysis = _standard_reaction_analysis()
    outcome = analysis.query(
        DataRequest(channel.candidate.id, "equilibrium_constant_number_density")
    ).document()
    other = analysis.query(
        DataRequest(channel.candidate.id, "delta_g_eV", conditions={"gas_temperature_K": 600})
    ).document()
    assert outcome["status"] == "available"
    assert outcome["unit"] == "m-3"
    document = export.document(analysis)
    saved = document["quantity_results"][DataRequest(**outcome["request"]).key]
    if damage in {"dependency_point", "dependency_and_input_point"}:
        saved["dependency_requests"] = [other["request"]]
        saved["selected_record_refs"] = other["selected_record_refs"]
        if damage == "dependency_and_input_point":
            saved["inputs"][0]["request_key"] = DataRequest(**other["request"]).key
    elif damage == "value":
        saved["value"] *= 2
    elif damage == "unit":
        saved["unit"] = "dimensionless"
    else:
        saved["conditions"]["temperature_K"] = 600
    with pytest.raises(ValueError, match="calculated quantity|quantity calculation"):
        validate_result(document)


def _calculated_endpoint_analysis(values=(15.0,)):
    channel = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    state = parse_state_id("Ar")
    records = tuple(
        StateRecord(
            f"endpoint source {index}",
            state,
            properties={
                "ionization_energy_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="atomic",
                    related_state="Ar+@ground",
                    review_scope=("ionization_energy_eV",),
                )
            },
        )
        for index, value in enumerate(values)
    )
    case = Case(
        "saved calculated endpoint",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        conditions=Conditions(collision_energy_eV=17, collision_energy_frame="com"),
        screening=Screening(layers=(), families=("electron",), processes=("ionization",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    return channel, analyze(case, EvidenceCatalog(state_records=records))


@pytest.mark.parametrize(
    ("quantity", "damage"),
    [
        ("state_energy_difference_eV", "value"),
        ("state_energy_difference_eV", "input"),
        ("collision_energy_margin_eV", "value"),
        ("collision_energy_margin_eV", "conditions"),
    ],
)
def test_saved_calculated_endpoint_and_margin_keep_their_scientific_inputs(
    tmp_path, quantity, damage
):
    channel, analysis = _calculated_endpoint_analysis()
    request = DataRequest(channel.candidate.id, quantity)
    outcome = analysis.query(request).document()
    assert (outcome["status"], outcome["value"]) == (
        "available",
        15 if quantity == "state_energy_difference_eV" else 2,
    )
    document = export.document(analysis)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    if damage == "input":
        changed["inputs"][0]["value_eV"] = 999
    elif damage == "conditions":
        changed["conditions"]["relative_collision_energy_eV"] = 999
    else:
        changed["value"] = 999
    (tmp_path / "result.yaml").write_text(yamlio.dump(document), encoding="utf-8")
    with pytest.raises(ValueError, match="calculated quantity"):
        export.read(tmp_path)


@pytest.mark.parametrize("reverse", [False, True])
def test_saved_calculated_endpoint_cannot_hide_an_applicable_source(reverse):
    channel, analysis = _calculated_endpoint_analysis((16, 15) if reverse else (15, 16))
    outcome = analysis.query(
        DataRequest(channel.candidate.id, "state_energy_difference_eV")
    ).document()
    assert outcome["status"] == "unavailable"
    document = export.document(analysis)
    changed = document["quantity_results"][DataRequest(**outcome["request"]).key]
    changed.update(changed["alternatives"][0])
    changed.update(status="available", requirements=[], alternatives=[])
    changed["selected_record_refs"] = [changed["inputs"][0]["record_ref"]]
    changed.update(outcomes.numerical_outcome(changed))
    document["summary"] = summary(document)
    with pytest.raises(ValueError, match="calculated quantity"):
        validate_result(document)


def test_saved_calculated_endpoint_keeps_verified_graphs_without_the_graph_engine(
    tmp_path, monkeypatch
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    state = parse_state_id("N2@ground;structure=smiles:N#N")
    structure.structure_key(state)
    source = SourceRef(citation="specified molecular graph", url="https://example.com/identity")
    records = tuple(
        StateRecord(
            name,
            parse_state_id(name),
            origin="registry",
            tier="reviewed",
            existence="confirmed",
            existence_source="literature",
            review_scope=("state_existence",),
            molecular_identity=MolecularIdentity(smiles, source),
            properties={
                "ionization_energy_eV": Property(
                    15,
                    "eV",
                    tier="reviewed",
                    definition="adiabatic",
                    related_state="N2+@ground",
                    review_scope=("ionization_energy_eV",),
                )
            }
            if name == "N2"
            else {},
        )
        for name, smiles in (("N2", "N#N"), ("N2+", "[N+]#N"))
    )
    case = Case(
        "saved molecular endpoint",
        ("N2",),
        supplies=("e",),
        reactions=(RequestedReaction("e + N2 -> 2 e + N2+", "ionization"),),
        screening=Screening(layers=(), families=("electron",), processes=("ionization",)),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    analysis = analyze(case, EvidenceCatalog(state_records=records))
    reaction = next(
        reaction
        for reaction in analysis.candidates.reactions.values()
        if "composition" not in reaction.equation
    )
    outcome = analysis.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()
    assert (outcome["status"], outcome["value"]) == ("available", 15)
    export.write(tmp_path, analysis)

    def unavailable():
        raise structure.StructureUnavailable("graph engine is not installed")

    monkeypatch.setattr(structure, "_chem", unavailable)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][DataRequest(**outcome["request"]).key] == outcome
