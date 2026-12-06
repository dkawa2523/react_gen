"""Explicit numerical use keeps original calculation review and assertions intact."""

import importlib.util
import json
import subprocess
import sys
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
from quantity_helpers import record_for_use

from reactgen import export, yamlio
from reactgen.calculation_originals import archived_document
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.records import (
    Property,
    ReactionRecord,
    SourceRef,
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_dataset,
    state_record_payload,
)
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.text_output import records_text
from reactgen.units import energy_eV
from reactgen_compute import endpoints, levels, thermal
from reactgen_compute.archive import asset_reference
from reactgen_compute.psi4 import StationaryPoint


def _endpoint_run(tmp_path, monkeypatch, *, molecule=None):
    class Backend:
        engine = SimpleNamespace(__version__="qualification-test")

        def __init__(self, *args, **kwargs):
            pass

        def minimum(self, geometry, log):
            log.write_text("retained native output", encoding="utf-8")
            if geometry.atoms == ("F", "F"):
                return StationaryPoint(
                    -2.0, (900.0,), tuple(geometry.coordinates), (19.0, 19.0), 0.0
                )
            if geometry.atoms == ("F",):
                return StationaryPoint(-0.9, (), ((0.0, 0.0, 0.0),), (19.0,), 0.75)
            energy = -1.0 if geometry.charge == 0 else -0.5
            return StationaryPoint(
                energy, (), ((0.0, 0.0, 0.0),), (1.0,), 0.75 if geometry.charge == 0 else 0
            )

        def options(self, geometry):
            return {"reference": "uks" if geometry.charge == 0 else "rks"}

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    job = tmp_path / "job.yaml"
    job.write_text(
        yamlio.dump(
            {
                "model": {"method": "hf", "basis": "test"},
                "states": {
                    name: {
                        "atoms": ["H"],
                        "geometry": [[0, 0, 0]],
                        "units": "bohr",
                        "multiplicity": multiplicity,
                        "electronic_state": "specified ground term",
                    }
                    for name, multiplicity in (("H", 2), ("H+", 1))
                },
                "quantities": [
                    {"quantity": "ionization_energy_eV", "state": "H", "related_state": "H+"},
                    {
                        "quantity": "delta_e_eV",
                        "reaction": "e + H -> H+ + 2 e",
                        "process": "ionization",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    out = tmp_path / "endpoint"
    if molecule is not None:
        target = parse_state_id(f"F2@ground;structure=smiles:{molecule}").id
        document = yamlio.load(job.read_bytes())
        document["states"] = {
            target: {
                "atoms": ["F", "F"],
                "geometry": [[0, 0, 0], [2.6456, 0, 0]],
                "units": "bohr",
                "multiplicity": 1,
                "electronic_state": "declared singlet",
            },
            "F": {
                "atoms": ["F"],
                "geometry": [[0, 0, 0]],
                "units": "bohr",
                "multiplicity": 2,
                "electronic_state": "declared doublet",
            },
        }
        document["quantities"] = [
            {
                "quantity": "delta_e_eV",
                "reaction": f"e + {target} -> e + 2 F",
                "process": "dissociation",
            }
        ]
        job.write_text(yamlio.dump(document), encoding="utf-8")
    assert endpoints.run_job(job, out) == 0
    return out / "snapshot.yaml"


def _case(selection=None):
    return Case(
        "calculation use",
        ("H",),
        supplies=("e",),
        reactions=(RequestedReaction("e + H -> H+ + 2 e", "ionization"),),
        conditions=Conditions(collision_energy_eV=20, collision_energy_frame="com"),
        limits=Limits(max_atoms=1, max_depth=1),
        data_selection=selection or DataSelection(),
    )


def _reviewed_calculations(catalog):
    def reviewed(record):
        values = record.properties if hasattr(record, "properties") else record.energy_properties
        properties = {
            name: replace(prop, tier="reviewed", status="reviewed", review_scope=(name,))
            if prop.method == "calculated"
            else prop
            for name, prop in values.items()
        }
        return replace(
            record,
            **{"properties" if hasattr(record, "properties") else "energy_properties": properties},
        )

    return EvidenceCatalog(
        state_records=tuple(reviewed(record) for record in catalog.state_records),
        reaction_records=tuple(reviewed(record) for record in catalog.reaction_records),
    )


def _query(case, catalog, quantity):
    result = analyze(case, catalog)
    bound = Case.from_document(result.input)
    request = DataRequest(bound.reactions[0].candidate.id, quantity)
    return result.query(request, selection=case.data_selection).document(), result


def test_energy_relation_compares_both_methods_before_applying_user_decision(tmp_path, monkeypatch):
    archive = EvidenceCatalog.load_paths((_endpoint_run(tmp_path, monkeypatch),))
    calc = archive.state_records[0]
    observable = archive.reaction_records[0]
    ionization = "ionization_energy_eV"
    reference = StateRecord(
        "independent-ie",
        calc.candidate,
        properties={
            ionization: Property(
                16.0,
                "eV",
                tier="reviewed",
                review_scope=(ionization,),
                method="calculated",
                provenance=SourceRef(provider="NIST", collection="SRD 69"),
            )
        },
    )
    threshold = ReactionRecord(
        "appearance",
        observable.equation_key,
        observable.family,
        observable.process,
        observable.states,
        energy_properties={
            "threshold_eV": Property(15.0, "eV", tier="reviewed", review_scope=("threshold_eV",))
        },
    )
    catalog = EvidenceCatalog(
        state_records=(reference, calc), reaction_records=(threshold, observable)
    )
    request = DataRequest("H@ground", ionization, related_state="H+@ground")
    for decision, expected in (("reference", "fail"), ("calculation", "pass"), ("either", "pass")):
        policy = QuantitySelection(
            judge_by=decision,
            enabled_methods=("reference", "calculation"),
            reference_providers=("nist_webbook",),
            calculation_records=(calculation_record_reference(calc),),
        )
        case = _case(DataSelection(requests=((request, policy),)))
        result = analyze(case, catalog)
        point = result.query(request).document()
        assert point["method_results"]["reference"]["value"] == 16
        assert point["method_results"]["calculation"]["value"] == pytest.approx(
            energy_eV(0.5, "Hartree")
        )
        assert point["selected_method"] == (
            "calculation" if decision == "calculation" else "reference"
        )
        claim = result.evaluation.reaction_assessments[case.reactions[0].candidate.id][
            "energy_relation"
        ]
        assert claim.method_verdicts == {"reference": "fail", "calculation": "pass"}
        assert claim.verdict == expected
        assert claim.selected_method == ("reference" if decision == "reference" else "calculation")
    independent_measurement = replace(
        reference,
        id="measured-ie",
        properties={
            ionization: replace(reference.properties[ionization], value=12, method="measured")
        },
    )
    catalog = EvidenceCatalog(
        state_records=(reference, independent_measurement, calc),
        reaction_records=(threshold, observable),
    )
    scoped = DataSelection(
        quantities={ionization: QuantitySelection(methods=("measured",))},
        requests=((request, replace(policy, judge_by="either")),),
    )
    preferred = analyze(_case(scoped), catalog).query(request).document()
    assert preferred["selected_method"] == "reference"
    assert preferred["value"] == 12
    assert preferred["method_results"]["calculation"]["value"] == pytest.approx(
        energy_eV(0.5, "Hartree")
    )
    source = QuantitySelection(mode="only", providers=("other_db",))
    scoped = DataSelection(
        quantities={ionization: source}, requests=((request, replace(policy, judge_by="either")),)
    )
    fallback = analyze(_case(scoped), catalog).query(request).document()
    assert fallback["method_results"]["reference"]["status"] != "available"
    assert fallback["selected_method"] == "calculation"
    assert fallback["value"] == pytest.approx(energy_eV(0.5, "Hartree"))
    assert fallback["selection_policy"]["reference_selection"] == source.document()
    missing = replace(
        policy, judge_by="either", calculation_records=(), reference_providers=("other_db",)
    )
    result = analyze(_case(DataSelection(requests=((request, missing),))), catalog)
    denied = result.query(request).document()
    assert denied["status"] != "available"
    assert denied["selected_method"] is None
    assert all(item["status"] != "available" for item in denied["method_results"].values())
    assert result.query(replace(request, definition="atomic")).status != "available"
    # The separate checked reaction archive is not authorized by a state-only method.
    for records, expected in (((), False), ((calculation_record_reference(observable),), True)):
        endpoint = QuantitySelection(judge_by="calculation", calculation_records=records)
        endpoint_case = _case(DataSelection(quantities={"state_energy_difference_eV": endpoint}))
        value, _ = _query(endpoint_case, catalog, "state_energy_difference_eV")
        assert (value["status"] == "available") is expected
        assert set(value["method_results"]) == {"calculation"}


def test_charge_exchange_can_use_calculated_donor_and_tabulated_acceptor(tmp_path, monkeypatch):
    archive = EvidenceCatalog.load_paths((_endpoint_run(tmp_path, monkeypatch),))
    hydrogen = archive.state_records[0]
    ie = "ionization_energy_eV"
    helium = parse_state_id("He")
    he_ie = StateRecord(
        "test-he-ie",
        helium,
        properties={ie: Property(24.6, "eV", tier="reviewed", review_scope=(ie,))},
    )
    hypothesis = RequestedReaction("H+ + He -> H + He+", "charge_exchange")
    exchange = hypothesis.candidate
    difference = 24.6 - energy_eV(0.5, "Hartree")
    channel = ReactionRecord(
        "test-defect",
        exchange.equation_key,
        exchange.family,
        exchange.process,
        hypothesis.states,
        energy_properties={
            "delta_e_eV": Property(difference, "eV", tier="reviewed", review_scope=("delta_e_eV",))
        },
    )
    policy = QuantitySelection(
        judge_by="either", calculation_records=(calculation_record_reference(hydrogen),)
    )
    case = replace(
        _case(DataSelection(quantities={ie: policy})),
        gases=("H", "He"),
        supplies=("H+",),
        reactions=(hypothesis,),
    )
    catalog = EvidenceCatalog(state_records=(hydrogen, he_ie), reaction_records=(channel,))
    result = analyze(case, catalog)
    claim = result.evaluation.reaction_assessments[exchange.id]["energy_relation"]
    assert claim.verdict == "pass"
    (selected,) = (item for item in claim.method_comparisons if item["selected"])
    assert {part["request"]["target"]: part["method"] for part in selected["inputs"]} == {
        "H@ground": "calculation",
        "He@ground": "reference",
    }
    assert all(
        item["verdict"] != "pass" for item in claim.method_comparisons if not item["selected"]
    )
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved
    row = next(reaction for reaction in saved["reactions"] if reaction["id"] == exchange.id)
    listing = registered_records(saved, exchange.id)
    assert row["assessments"]["energy_relation"] in listing["assessment_method_results"]
    text = records_text(listing)
    assert "H@ground ionization_energy_eV=calculation" in text
    assert "He@ground ionization_energy_eV=reference" in text
    assert "(selected): pass" in text
    chosen = next(
        c for c in row["assessments"]["energy_relation"]["method_comparisons"] if c["selected"]
    )
    chosen["inputs"][0]["method"] = (
        "reference" if chosen["inputs"][0]["method"] == "calculation" else "calculation"
    )
    with pytest.raises(ValueError, match="method verdict"):
        validate_result(saved)


def _replace_original(snapshot, name, report, document):
    raw = json.dumps(report).encode()
    (snapshot.parent / name).write_bytes(raw)
    digest = sha256(raw).hexdigest()
    for record in document["records"]:
        for asset in record["calculation_assets"]:
            if asset["path"] == name:
                asset["sha256"] = digest
        reference = record["source_declaration"].get("report")
        if reference is not None and reference["path"] == name:
            reference["sha256"] = digest
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")


def _replace_input_original(snapshot, report_name, job, document):
    report = json.loads((snapshot.parent / report_name).read_bytes())
    original = report["input"]
    old_digest = original["sha256"]
    raw = yamlio.dump(job).encode()
    digest = sha256(raw).hexdigest()
    (snapshot.parent / original["path"]).write_bytes(raw)
    original["sha256"] = digest
    for record in document["records"]:
        reference = record["source_declaration"].get("input")
        if reference is not None and reference["sha256"] == old_digest:
            reference["sha256"] = digest
        for asset in record["calculation_assets"]:
            if asset["sha256"] == old_digest:
                asset["sha256"] = digest
    _replace_original(snapshot, report_name, report, document)


def _damage_saved_declaration(document, damage):
    for record in document["records"]:
        if damage == "value":
            if "energy_properties" in record:
                record["energy_properties"]["delta_e_eV"]["value"] += 1
            continue
        declaration = record["source_declaration"]
        if damage == "wrong_report_role":
            declaration["report"] = declaration["input"]
        else:
            declaration.pop("input" if damage == "missing_input_role" else "report")


def test_checked_numerical_use_preserves_review_and_channel_support(
    tmp_path, monkeypatch, renamed_calculation_snapshot
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    catalog = EvidenceCatalog.load_paths((snapshot,))
    raw = catalog.state_records[0]
    assert not raw.checked_quantities
    checked = record_for_use(catalog, raw)
    assert checked.checked_quantities == frozenset({"ionization_energy_eV"})
    renamed = EvidenceCatalog.load_paths((renamed_calculation_snapshot(snapshot),))
    assert (
        record_for_use(renamed, renamed.state_records[0]).checked_quantities
        == checked.checked_quantities
    )
    assert (
        record_for_use(renamed, renamed.reaction_records[0]).checked_quantities
        == record_for_use(catalog, catalog.reaction_records[0]).checked_quantities
    )
    assert _query(_case(), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    selection = DataSelection(
        quantities={"state_energy_difference_eV": QuantitySelection(use="checked_calculation")}
    )
    case = _case(selection)
    outcome, result = _query(
        replace(case, screening=replace(case.screening, layers=("state", "reaction_evidence"))),
        catalog,
        "state_energy_difference_eV",
    )
    assert outcome["status"] == "available"
    assert outcome["value"] == pytest.approx(energy_eV(0.5, "Hartree"))
    assert any(item.get("numerical_use") == "checked_calculation" for item in outcome["inputs"])
    assert (
        result.evaluation.reaction_assessments[
            Case.from_document(result.input).reactions[0].candidate.id
        ]["reaction_evidence"].verdict
        != "pass"
    )
    assert not any(record.reviewed_for("state_existence") for record in catalog.state_records)
    assert not any(record.reviewed_for("channel_assertion") for record in catalog.reaction_records)
    assert all(
        prop.tier == prop.status == "imported"
        for record in catalog.state_records
        for prop in record.properties.values()
    )
    saved = export.document(result)
    validate_result(saved)
    declaration = raw.source_declaration
    assert set(saved["calculation_reports"]) == {
        declaration[role]["sha256"] for role in ("report", "input")
    }
    assert all(
        "checked_quantities" not in record for record in saved["scientific_records"].values()
    )
    assert (
        saved["input"]["data_selection"]["quantities"]["state_energy_difference_eV"]["use"]
        == "checked_calculation"
    )
    assert catalog.state_records[0] == raw
    ref = calculation_record_reference(raw)
    denied = DataSelection(
        quantities={"ionization_energy_eV": QuantitySelection(use="checked_calculation")},
        targets={"H@ground": {"ionization_energy_eV": QuantitySelection(record=ref)}},
    )
    state_request = DataRequest("H@ground", "ionization_energy_eV", related_state="H+@ground")
    allowed = DataSelection(quantities=denied.quantities)
    evaluated = analyze(_case(allowed), catalog)
    point = evaluated.query(state_request, selection=allowed).document()
    assert point["status"] == "available"
    assert point["numerical_use"] == "checked_calculation"
    evaluated = analyze(_case(denied), catalog)
    assert evaluated.query(state_request, selection=denied).document()["status"] != "available"
    only_other = DataSelection(
        quantities={
            "state_energy_difference_eV": QuantitySelection(
                use="checked_calculation", mode="only", providers=("other",)
            )
        }
    )
    assert (
        _query(_case(only_other), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    )


@pytest.mark.parametrize("source_kind", ["state", "reaction"])
def test_catalog_update_rechecks_changed_typed_calculation_values(
    tmp_path, monkeypatch, source_kind
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    loaded = EvidenceCatalog.load_paths((snapshot,))
    declaration = loaded.state_records[0] if source_kind == "state" else loaded.reaction_records[0]
    source = record_for_use(loaded, declaration)
    field = "properties" if source_kind == "state" else "energy_properties"
    quantity = "ionization_energy_eV" if source_kind == "state" else "delta_e_eV"
    original = getattr(source, field)[quantity]
    changed = replace(source, **{field: {quantity: replace(original, value=999)}})
    records = {f"{source_kind}_records": (source,)}
    catalog = EvidenceCatalog(**records)
    fingerprint = catalog.fingerprint
    policy = DataSelection(
        quantities={
            name: QuantitySelection(use="checked_calculation")
            for name in ("ionization_energy_eV", "state_energy_difference_eV")
        }
    )
    normal, _ = _query(_case(policy), catalog, "state_energy_difference_eV")
    assert normal["status"] == "available"
    assert normal["value"] == pytest.approx(energy_eV(0.5, "Hartree"))

    records[f"{source_kind}_records"] = (changed,)
    updated = EvidenceCatalog(**records)
    outcome, _ = _query(_case(policy), updated, "state_energy_difference_eV")
    assert outcome["status"] != "available"
    assert outcome.get("value") is None
    assert not record_for_use(
        updated, getattr(updated, f"{source_kind}_records")[0]
    ).checked_quantities
    assert changed.checked_quantities == source.checked_quantities
    assert catalog.fingerprint == fingerprint
    assert updated.fingerprint != fingerprint
    assert _query(_case(policy), catalog, "state_energy_difference_eV")[0] == normal


@pytest.mark.parametrize(
    "damage", ["missing_originals", "changed_original", "changed_target", "declared_checked"]
)
def test_typed_calculation_flags_do_not_bypass_original_and_target_binding(
    tmp_path, monkeypatch, damage
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    record = EvidenceCatalog.load_paths((snapshot,)).state_records[0]
    if damage == "missing_originals":
        record = replace(record, calculation_reports={})
    elif damage == "changed_original":
        digest = next(iter(record.calculation_reports))
        record = replace(
            record,
            calculation_reports=record.calculation_reports
            | {digest: record.calculation_reports[digest] + "\n"},
        )
    elif damage == "changed_target":
        record = replace(record, candidate=replace(record.candidate, charge=1))
    else:
        record = replace(
            record,
            calculation_assets=(),
            calculation_reports={},
            checked_quantities=frozenset({"ionization_energy_eV"}),
        )
    catalog = EvidenceCatalog(state_records=(record,))
    assert not record_for_use(catalog, catalog.state_records[0]).checked_quantities


def test_checked_catalog_clone_uses_retained_originals_without_reopening_files(
    tmp_path, monkeypatch
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    catalog = EvidenceCatalog.load_paths((snapshot,))

    def no_read(*_args, **_kwargs):
        pytest.fail("catalog cloning must use retained calculation originals")

    monkeypatch.setattr(Path, "read_bytes", no_read)
    monkeypatch.setattr(Path, "read_text", no_read)
    cloned = EvidenceCatalog.combine((catalog,))
    assert (
        record_for_use(cloned, cloned.state_records[0]).checked_quantities
        == record_for_use(catalog, catalog.state_records[0]).checked_quantities
    )
    assert (
        record_for_use(cloned, cloned.reaction_records[0]).checked_quantities
        == record_for_use(catalog, catalog.reaction_records[0]).checked_quantities
    )
    assert cloned.fingerprint == catalog.fingerprint


@pytest.mark.parametrize("entry", ["typed", "file"])
def test_broken_calculation_keeps_independent_reviewed_quantities_and_state_claims(
    tmp_path, monkeypatch, entry
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    record = EvidenceCatalog.load_paths((snapshot,)).state_records[0]
    independent = SourceRef(provider="independent_reference")
    mass = Property(
        1.00794,
        "amu",
        tier="reviewed",
        status="reviewed",
        method="evaluated",
        review_scope=("mass_amu",),
        provenance=independent,
    )
    nasa = Thermo(
        (2.5, 0, 0, 0, 0, 0, 0),
        (2.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        phase="gas",
        standard_pressure_Pa=100000,
        tier="reviewed",
        status="reviewed",
        method="evaluated",
        review_scope=("thermochemical_model",),
        provenance=independent,
    )
    record = replace(
        record,
        properties=record.properties | {"mass_amu": mass},
        thermo=nasa,
        existence="confirmed",
        existence_source="independent state observation",
        tier="reviewed",
        status="reviewed",
        review_scope=("state_existence",),
    )
    if entry == "typed":
        digest = next(iter(record.calculation_reports))
        damaged = replace(
            record,
            calculation_reports=record.calculation_reports
            | {digest: record.calculation_reports[digest] + "changed"},
        )
        catalog = EvidenceCatalog(state_records=(damaged,))
    else:
        portable = replace(
            record,
            calculation_assets=tuple(
                replace(asset, path=Path(asset.path).relative_to(snapshot.parent).as_posix())
                for asset in record.calculation_assets
            ),
        )
        overlay = snapshot.parent / "overlay.yaml"
        overlay.write_text(
            yamlio.dump({"state_records": {record.candidate.id: [state_record_payload(portable)]}}),
            encoding="utf-8",
        )
        output = next(
            Path(asset.path) for asset in record.calculation_assets if asset.path.endswith(".out")
        )
        output.write_text("changed native output", encoding="utf-8")
        catalog = EvidenceCatalog.load_paths((overlay,))
    current = record_for_use(catalog, catalog.state_records[0])
    assert current.calculation_asset_error
    assert not current.checked_quantities
    assert current.properties["mass_amu"].reviewed_for("mass_amu")
    assert current.thermo.reviewed_for("thermochemical_model")
    assert current.reviewed_for("state_existence")
    case = replace(
        _case(),
        conditions=Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000),
    )
    analysis = analyze(case, catalog)
    mass_result = analysis.query(DataRequest("H", "mass_amu")).document()
    assert (mass_result["status"], mass_result["value"]) == ("available", mass.value)
    assert analysis.query(DataRequest("H", "thermochemical_model")).status == "available"
    checked = DataSelection(
        quantities={"ionization_energy_eV": QuantitySelection(use="checked_calculation")}
    )
    assert (
        analysis.query(
            DataRequest("H", "ionization_energy_eV", related_state="H+@ground"), checked
        ).status
        != "available"
    )


def test_broken_calculation_keeps_independent_measured_reaction_dataset(tmp_path, monkeypatch):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    record = EvidenceCatalog.load_paths((snapshot,)).reaction_records[0]
    measured = normalized_dataset(
        {
            "id": "independent-rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "parameters": {"value": 1e-15},
            "unit": "m3/s",
            "tier": "reviewed",
            "status": "reviewed",
            "method": "measured",
            "review_scope": ["rate_coefficient"],
            "source": {"provider": "independent_measured_rate"},
        }
    )
    digest = next(iter(record.calculation_reports))
    damaged = replace(
        record,
        datasets=(measured,),
        calculation_reports=record.calculation_reports | {digest: "changed report"},
    )
    changed_catalog = EvidenceCatalog(reaction_records=(damaged,))
    current = record_for_use(changed_catalog, damaged)
    assert current.calculation_asset_error
    assert not current.checked_quantities
    assert current.datasets[0].tier == "reviewed"
    assert current.datasets[0].method == "measured"
    assert current.energy_properties["delta_e_eV"].tier == "imported"


@pytest.mark.parametrize(
    "damage",
    [
        "value",
        "spin",
        "missing_output",
        "unsupported_report",
        "missing_report_role",
        "wrong_report_role",
        "missing_input_role",
    ],
)
def test_engine_success_does_not_replace_quantity_and_original_checks(
    tmp_path, monkeypatch, damage
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    if damage == "value":
        _damage_saved_declaration(document, damage)
    elif damage == "missing_output":
        next((snapshot.parent / "logs").glob("*.out")).unlink()
    elif damage == "unsupported_report":
        document["source"]["collection"] = "gas_phase_electronic_terms"
        for record in document["records"]:
            record["source"]["collection"] = "gas_phase_electronic_terms"
    elif damage in {"missing_report_role", "wrong_report_role", "missing_input_role"}:
        _damage_saved_declaration(document, damage)
    else:
        report_path = snapshot.parent / "report.json"
        report = json.loads(report_path.read_bytes())
        report["states"]["H@ground"]["spin_squared"] = 100
        raw = json.dumps(report).encode()
        report_path.write_bytes(raw)
        for record in document["records"]:
            for asset in record["calculation_assets"]:
                if asset["path"] == "report.json":
                    asset["sha256"] = sha256(raw).hexdigest()
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    selection = DataSelection(
        quantities={"state_energy_difference_eV": QuantitySelection(use="checked_calculation")}
    )
    catalog = EvidenceCatalog.load_paths((snapshot,))
    assert not any(
        record_for_use(catalog, record).checked_quantities for record in catalog.reaction_records
    )
    assert (
        _query(_case(selection), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    )


@pytest.mark.parametrize(
    ("field", "value", "explanation"),
    [
        ("spin_squared", 100.0, "spin-purity"),
        ("atoms", ["He"], "isotope inventory"),
        ("e0_eV", 0.0, "energy reconstruction"),
    ],
)
def test_quantity_check_reason_survives_query_and_saved_read_without_blocking_independent_mass(
    tmp_path, monkeypatch, field, value, explanation
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    report = json.loads((snapshot.parent / "report.json").read_bytes())
    report["states"]["H@ground"][field] = value
    _replace_original(snapshot, "report.json", report, document)
    original = EvidenceCatalog.load_paths((snapshot,))
    mass = Property(
        1.00794,
        "amu",
        tier="reviewed",
        status="reviewed",
        method="evaluated",
        review_scope=("mass_amu",),
        provenance=SourceRef(provider="independent_reference"),
    )
    record = original.state_records[0]
    catalog = EvidenceCatalog(
        state_records=(replace(record, properties=record.properties | {"mass_amu": mass}),),
        reaction_records=original.reaction_records,
    )
    assert catalog.state_records[0].calculation_asset_error is None
    assert (
        explanation
        in record_for_use(catalog, catalog.state_records[0])
        .calculation_issues["ionization_energy_eV"]
        .reason
    )
    public_record = record_for_use(catalog, catalog.state_records[0])
    with pytest.raises(TypeError):
        public_record.calculation_issues["ionization_energy_eV"] = None
    assert (
        explanation
        in record_for_use(catalog, catalog.state_records[0])
        .calculation_issues["ionization_energy_eV"]
        .reason
    )
    selection = DataSelection(
        quantities={
            name: QuantitySelection(use="checked_calculation")
            for name in ("ionization_energy_eV", "state_energy_difference_eV")
        }
    )
    analysis = analyze(_case(selection), catalog)
    direct = analysis.query(DataRequest("H", "ionization_energy_eV", related_state="H+"))
    assert direct.status != "available"
    assert any(explanation in item["reason"] for item in direct.document()["requirements"])
    reaction = Case.from_document(analysis.input).reactions[0].candidate.id
    endpoint = analysis.query(DataRequest(reaction, "state_energy_difference_eV"))
    assert endpoint.status != "available"
    assert any(explanation in item["reason"] for item in endpoint.document()["requirements"])
    assert analysis.query(DataRequest("H", "mass_amu")).document()["value"] == mass.value
    saved = export.write(tmp_path / "saved", analysis)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


def test_unsupported_calculation_format_needs_model_support_not_source_approval(
    tmp_path, monkeypatch
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    report = json.loads((snapshot.parent / "report.json").read_bytes())
    report["version"] = 99
    _replace_original(snapshot, "report.json", report, document)
    selection = DataSelection(
        quantities={"ionization_energy_eV": QuantitySelection(use="checked_calculation")}
    )
    analysis = analyze(_case(selection), EvidenceCatalog.load_paths((snapshot,)))
    result = analysis.query(DataRequest("H", "ionization_energy_eV", related_state="H+"))
    assert result.status != "available"
    assert any(
        item["responsibility"] == "external_models" and "version" in item["reason"]
        for item in result.document()["requirements"]
    )
    reviewed = _reviewed_calculations(EvidenceCatalog.load_paths((snapshot,)))
    independently_reviewed = analyze(_case(), reviewed).query(
        DataRequest("H", "ionization_energy_eV", related_state="H+")
    )
    assert independently_reviewed.status == "available"


@pytest.mark.parametrize(
    "damage", ["reported_model", "reported_multiplicity", "unrequested_quantity"]
)
def test_endpoint_acceptance_binds_the_report_to_its_original_physical_job(
    tmp_path, monkeypatch, damage
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    report = json.loads((snapshot.parent / "report.json").read_bytes())
    if damage == "reported_model":
        report["model"] = {"method": "pbe0", "basis": "def2-tzvp"}
        for record in document["records"]:
            record["source_declaration"]["model"] = report["model"]
        _replace_original(snapshot, "report.json", report, document)
    elif damage == "reported_multiplicity":
        report["states"]["H@ground"].update(multiplicity=4, spin_squared=3.75)
        _replace_original(snapshot, "report.json", report, document)
    else:
        job = yamlio.load((snapshot.parent / report["input"]["path"]).read_bytes())
        job["quantities"] = [
            quantity
            for quantity in job["quantities"]
            if quantity["quantity"] != "ionization_energy_eV"
        ]
        _replace_input_original(snapshot, "report.json", job, document)
    catalog = EvidenceCatalog.load_paths((snapshot,))
    assert not record_for_use(catalog, catalog.state_records[0]).checked_quantities
    selection = DataSelection(
        quantities={
            name: QuantitySelection(use="checked_calculation")
            for name in ("ionization_energy_eV", "state_energy_difference_eV")
        }
    )
    analysis = analyze(_case(selection), catalog)
    assert (
        analysis.query(DataRequest("H", "ionization_energy_eV", related_state="H+")).status
        != "available"
    )
    reviewed_analysis = analyze(_case(), _reviewed_calculations(catalog))
    rejected = reviewed_analysis.query(DataRequest("H", "ionization_energy_eV", related_state="H+"))
    assert rejected.status != "available"
    assert any(
        item["responsibility"] == "source_review" for item in rejected.document()["requirements"]
    )
    if damage == "unrequested_quantity":
        target = Case.from_document(analysis.input).reactions[0].candidate.id
        assert (
            analysis.query(DataRequest(target, "state_energy_difference_eV")).status == "available"
        )
        assert (
            reviewed_analysis.query(DataRequest(target, "state_energy_difference_eV")).status
            == "available"
        )


def test_harmonic_level_and_thermal_record_require_original_endpoint_checks(
    tmp_path, renamed_calculation_snapshot
):
    source = tmp_path / "source"
    source.mkdir()
    job = source / "job.yaml"
    rows = {}
    for state, atoms, mult, spin, energy, modes, geometry, masses in (
        ("H@ground", ["H"], 2, 0.75, -0.5, [], [[0, 0, 0]], [1.0]),
        ("H2@ground", ["H", "H"], 1, 0, -1.17, [4000], [[0, 0, 0], [1.4, 0, 0]], [1.0, 1.0]),
    ):
        log = source / (state + ".out")
        log.write_text("completed native output", encoding="utf-8")
        rows[state] = {
            "status": "computed",
            "atoms": atoms,
            "charge": 0,
            "multiplicity": mult,
            "spin_squared": spin,
            "spin_squared_tolerance": 0.05,
            "electronic_state": "specified ground term",
            "energy_hartree": energy,
            "frequencies_cm": modes,
            "geometry_bohr": geometry,
            "masses_amu": masses,
            "e0_eV": energy_eV(energy, "Hartree") + sum(modes) * energy_eV(1, "cm-1") / 2,
            "output": asset_reference(log, source),
        }
    job.write_text(
        yamlio.dump(
            {
                "model": {"method": "hf", "basis": "test"},
                "states": {
                    state: {
                        "atoms": point["atoms"],
                        "geometry": point["geometry_bohr"],
                        "units": "bohr",
                        "multiplicity": point["multiplicity"],
                        "electronic_state": point["electronic_state"],
                    }
                    for state, point in rows.items()
                },
                "quantities": [],
                "archive_states": list(rows),
            }
        ),
        encoding="utf-8",
    )
    report = {
        "version": 1,
        "states": rows,
        "model": {"method": "hf", "basis": "test"},
        "input": asset_reference(job, source),
    }
    (source / "report.json").write_text(json.dumps(report), encoding="utf-8")
    thermal_job = tmp_path / "thermal.yaml"
    thermal_job.write_text(
        yamlio.dump(
            {
                "endpoint_report": "source/report.json",
                "equation": "H2 -> 2 H",
                "process": "dissociation",
                "temperature_K": 300,
                "standard_pressure_Pa": 100000,
                "states": {
                    "H@ground": {"symmetry_number": 1, "electronic_degeneracy": 2},
                    "H2@ground": {"symmetry_number": 2, "electronic_degeneracy": 1},
                },
            }
        ),
        encoding="utf-8",
    )
    thermal.run_job(thermal_job, tmp_path / "thermal")
    thermal_catalog = EvidenceCatalog.load_paths((tmp_path / "thermal" / "snapshot.yaml",))
    assert record_for_use(
        thermal_catalog, thermal_catalog.reaction_records[0]
    ).checked_quantities == frozenset({"delta_h_standard_eV", "delta_g_standard_eV"})
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    case = Case(
        "thermal",
        ("H2",),
        reactions=(reaction,),
        conditions=Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000),
        screening=Screening(layers=("thermochemistry",)),
        limits=Limits(max_atoms=2, max_depth=1),
        data_selection=DataSelection(
            quantities={"delta_h_standard_eV": QuantitySelection(use="checked_calculation")}
        ),
    )
    # Keeping the report's 300 K scalar internally consistent is insufficient
    # when the retained job requested another point or population model.
    thermal_snapshot = tmp_path / "thermal" / "snapshot.yaml"
    thermal_report_path = thermal_snapshot.parent / "thermal.json"
    original_snapshot, original_report = (
        thermal_snapshot.read_bytes(),
        thermal_report_path.read_bytes(),
    )
    input_path = thermal_snapshot.parent / json.loads(original_report)["input"]["path"]
    original_input = input_path.read_bytes()
    original_job = yamlio.load(original_input)
    original_settings = original_job["states"]
    changes = {
        "temperature_K": {"temperature_K": 600},
        "standard_pressure_Pa": {"standard_pressure_Pa": 200000},
        "equation": {"equation": "2 H2 -> 4 H"},
        "process": {"process": "association"},
        "stabilization": {"stabilization": "declared_environment"},
        "endpoint_stage": {"endpoint_stage": "refined"},
        "parent_reference": {"endpoint_report_sha256": "0" * 64},
        "symmetry_number": {
            "states": original_settings
            | {"H2@ground": original_settings["H2@ground"] | {"symmetry_number": 3}}
        },
        "electronic_degeneracy": {
            "states": original_settings
            | {"H@ground": original_settings["H@ground"] | {"electronic_degeneracy": 4}}
        },
        "state_inventory": {"states": {"H2@ground": original_settings["H2@ground"]}},
        "duplicate_state": {"states": original_settings | {"H": original_settings["H@ground"]}},
    }
    for damage, changed in changes.items():
        changed_document = yamlio.load(original_snapshot)
        changed_job = original_job | changed
        try:
            _replace_input_original(thermal_snapshot, "thermal.json", changed_job, changed_document)
            invalid = EvidenceCatalog.load_paths((thermal_snapshot,))
            assert not record_for_use(invalid, invalid.reaction_records[0]).checked_quantities, (
                damage
            )
            assert invalid.reaction_records[0].calculation_asset_error is None
            assert any(
                item.responsibility == "source_review"
                for item in record_for_use(
                    invalid, invalid.reaction_records[0]
                ).calculation_issues.values()
            )
            assert _query(case, invalid, "delta_h_standard_eV")[0]["status"] != "available", damage
            reviewed = _reviewed_calculations(invalid)
            reviewed_case = replace(case, data_selection=DataSelection())
            outcome = _query(reviewed_case, reviewed, "delta_h_standard_eV")[0]
            assert outcome["status"] != "available", damage
            assert any(
                item["responsibility"] == "source_review" for item in outcome["requirements"]
            ), (damage, outcome["requirements"])
        finally:
            thermal_snapshot.write_bytes(original_snapshot)
            thermal_report_path.write_bytes(original_report)
            input_path.write_bytes(original_input)
    without_originals = EvidenceCatalog(
        state_records=thermal_catalog.state_records,
        reaction_records=tuple(
            replace(record, calculation_reports={}) for record in thermal_catalog.reaction_records
        ),
    )
    assert not record_for_use(
        without_originals, without_originals.reaction_records[0]
    ).checked_quantities
    assert without_originals.fingerprint != thermal_catalog.fingerprint
    renamed = EvidenceCatalog.load_paths(
        (renamed_calculation_snapshot(tmp_path / "thermal" / "snapshot.yaml"),)
    )
    assert renamed.fingerprint == thermal_catalog.fingerprint
    assert renamed.input_files != thermal_catalog.input_files
    assert (
        record_for_use(renamed, renamed.reaction_records[0]).checked_quantities
        == record_for_use(thermal_catalog, thermal_catalog.reaction_records[0]).checked_quantities
    )
    outcome, analysis = _query(case, thermal_catalog, "delta_h_standard_eV")
    assert outcome["status"] == "available"
    missing, _ = _query(case, without_originals, "delta_h_standard_eV")
    assert missing["status"] != "available"
    assert missing.get("value") is None
    assert (
        analysis.query(DataRequest(reaction.candidate.id, "delta_h_standard_eV")).document()
        == outcome
    )
    originals = tmp_path / "thermal"
    moved = tmp_path / "moved-thermal"
    originals.rename(moved)
    try:
        saved = export.write(tmp_path / "standalone", analysis)
        assert export.read(tmp_path / "standalone", verify_views=True) == saved
    finally:
        moved.rename(originals)
    assert (
        thermal_catalog.reaction_records[0].source_declaration["report"]["sha256"]
        in saved["calculation_reports"]
    )
    for failure in ("reviewed", "provider", "target_override", "missing_report", "changed_report"):
        changed = deepcopy(saved)
        policies = changed["input"]["data_selection"]
        if failure == "reviewed":
            policies["quantities"]["delta_h_standard_eV"].pop("use")
        elif failure == "provider":
            policies["quantities"]["delta_h_standard_eV"].update(mode="only", providers=["other"])
        elif failure == "target_override":
            policies["targets"] = {
                reaction.candidate.id: {"delta_h_standard_eV": {"mode": "prefer"}}
            }
        elif failure == "missing_report":
            changed.pop("calculation_reports")
        else:
            digest = next(iter(changed["calculation_reports"]))
            changed["calculation_reports"][digest] += " "
        # Reach the scientific-use validation with a canonical case document;
        # explicitly writing a default policy would instead test input format.
        changed["input"] = Case.from_document(changed["input"]).document()
        with pytest.raises(
            ValueError, match="qualified|selection|checksum|source policy|calculated quantity"
        ):
            validate_result(changed)
    assert _query(case, thermal_catalog, "delta_g_eV")[0]["status"] != "available"
    assert (
        _query(
            replace(case, conditions=replace(case.conditions, gas_temperature_K=350)),
            thermal_catalog,
            "delta_h_standard_eV",
        )[0]["status"]
        != "available"
    )
    level_job = tmp_path / "levels.yaml"
    level_job.write_text(
        yamlio.dump(
            {
                "endpoint_report": "source/report.json",
                "state": "H2",
                "vibrations": [{"mode": "v1", "indices": [1]}],
            }
        ),
        encoding="utf-8",
    )
    levels.run_job(level_job, tmp_path / "levels")
    level_catalog = EvidenceCatalog.load_paths((tmp_path / "levels" / "snapshot.yaml",))
    level_record = record_for_use(level_catalog, level_catalog.state_records[0])
    assert level_record.checked_quantities == frozenset({"excitation_energy_eV"})
    renamed = EvidenceCatalog.load_paths(
        (renamed_calculation_snapshot(tmp_path / "levels" / "snapshot.yaml"),)
    )
    assert (
        record_for_use(renamed, renamed.state_records[0]).checked_quantities
        == level_record.checked_quantities
    )
    assert not level_record.reviewed_for("state_existence")
    assert not level_record.properties["excitation_energy_eV"].reviewed_for("excitation_energy_eV")
    level_case = Case(
        "level",
        ("H2",),
        supplies=("e",),
        reactions=(RequestedReaction(f"e + H2 -> e + {level_record.id}", "excitation"),),
        conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
        screening=Screening(layers=("state", "energy")),
        limits=Limits(max_atoms=2, max_depth=1),
        data_selection=DataSelection(
            quantities={"excitation_energy_eV": QuantitySelection(use="checked_calculation")}
        ),
    )
    difference, _ = _query(level_case, level_catalog, "state_energy_difference_eV")
    assert difference["status"] == "available"
    assert difference["value"] == level_record.properties["excitation_energy_eV"].value

    # A coherent label/value/report and valid hashes must not bypass the same
    # mode vocabulary that the producer requires at its scientific input.
    level_snapshot = tmp_path / "levels" / "snapshot.yaml"
    level_report_path = level_snapshot.parent / "levels.json"
    original_snapshot, original_report = level_snapshot.read_bytes(), level_report_path.read_bytes()
    level_input = level_snapshot.parent / json.loads(original_report)["input"]["path"]
    original_level_input = level_input.read_bytes()
    parent_digest = json.loads(original_report)["endpoint_report"]["sha256"]
    for expected in (None, "0" * 64, parent_digest):
        changed_document = yamlio.load(original_snapshot)
        changed_job = yamlio.load(original_level_input) | {"endpoint_report_sha256": expected}
        try:
            _replace_input_original(level_snapshot, "levels.json", changed_job, changed_document)
            changed_catalog = EvidenceCatalog.load_paths((level_snapshot,))
            checked = record_for_use(changed_catalog, changed_catalog.state_records[0])
            assert bool(checked.checked_quantities) == (expected == parent_digest)
            assert any(
                "SHA-256" in issue.reason for issue in checked.calculation_issues.values()
            ) == (expected != parent_digest)
        finally:
            level_snapshot.write_bytes(original_snapshot)
            level_report_path.write_bytes(original_report)
            level_input.write_bytes(original_level_input)
    for field, value, mode in (
        ("label", "v0=1", "v0"),
        ("label", "v2=1", "v2"),
        ("mode_resolution_cm", 0.1, "v1"),
    ):
        changed_report = json.loads(original_report)
        changed_document = yamlio.load(original_snapshot)
        changed_report["levels"][0][field] = value
        declaration = changed_document["records"][0]
        declaration["species"] = declaration["species"].replace("v1", mode)
        declaration["source_declaration"]["level"] = changed_report["levels"][0]
        try:
            _replace_original(level_snapshot, "levels.json", changed_report, changed_document)
            invalid = EvidenceCatalog.load_paths((level_snapshot,))
            invalid_record = record_for_use(invalid, invalid.state_records[0])
            assert invalid_record.calculation_asset_error is None
            assert not invalid_record.checked_quantities
            mode_case = Case(
                "invalid mode",
                ("H2",),
                screening=Screening(layers=(), families=()),
                data_selection=level_case.data_selection,
            )
            mode_request = DataRequest(
                invalid_record.candidate.id,
                "excitation_energy_eV",
                related_state="H2@ground",
                definition="harmonic_fundamental",
            )
            assert analyze(mode_case, invalid).query(mode_request).status != "available"
            reviewed = analyze(
                replace(mode_case, data_selection=DataSelection()), _reviewed_calculations(invalid)
            ).query(mode_request)
            assert reviewed.status != "available"
            assert any(
                item["responsibility"] == "source_review"
                for item in reviewed.document()["requirements"]
            )
        finally:
            level_snapshot.write_bytes(original_snapshot)
            level_report_path.write_bytes(original_report)

    # Matching a changed scalar to a changed original is insufficient: the
    # model must still reproduce it from the verified parent endpoint.
    snapshot = tmp_path / "thermal" / "snapshot.yaml"
    thermal_report = json.loads((snapshot.parent / "thermal.json").read_bytes())
    thermal_report["states"]["H@ground"]["enthalpy_increment_eV"] += 1
    thermal_report["delta_h_standard_eV"] += 2
    document = yamlio.load(snapshot.read_bytes())
    document["records"][0]["energy_properties"]["delta_h_standard_eV"]["value"] += 2
    _replace_original(snapshot, "thermal.json", thermal_report, document)
    mismatched = EvidenceCatalog.load_paths((snapshot,))
    assert not record_for_use(mismatched, mismatched.reaction_records[0]).checked_quantities
    assert _query(case, mismatched, "delta_h_standard_eV")[0]["status"] != "available"

    snapshot = tmp_path / "levels" / "snapshot.yaml"
    level_report = json.loads((snapshot.parent / "levels.json").read_bytes())
    level_report["levels"][0]["energy_eV"] += 1
    document = yamlio.load(snapshot.read_bytes())
    document["records"][0]["value"] += 1
    document["records"][0]["source_declaration"]["level"] = level_report["levels"][0]
    _replace_original(snapshot, "levels.json", level_report, document)
    mismatched = EvidenceCatalog.load_paths((snapshot,))
    assert not record_for_use(mismatched, mismatched.state_records[0]).checked_quantities
    assert _query(level_case, mismatched, "state_energy_difference_eV")[0]["status"] != "available"


def test_consistent_energy_and_checksums_do_not_qualify_impossible_atomic_modes(
    tmp_path, monkeypatch
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    report = json.loads((snapshot.parent / "report.json").read_bytes())
    for point in report["states"].values():
        point["frequencies_cm"] = [1000.0]
        point["e0_eV"] = energy_eV(point["energy_hartree"], "Hartree") + energy_eV(1000, "cm-1") / 2
    # Equal spurious ZPEs cancel from IE and delta-E, retaining all scalar checks.
    _replace_original(snapshot, "report.json", report, document)
    catalog = EvidenceCatalog.load_paths((snapshot,))
    assert all(
        not record_for_use(catalog, record).checked_quantities
        for record in (*catalog.state_records, *catalog.reaction_records)
    )
    selection = DataSelection(
        quantities={"state_energy_difference_eV": QuantitySelection(use="checked_calculation")}
    )
    assert (
        _query(_case(selection), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    )


def test_calculation_original_parser_preserves_json_numbers_and_rejects_duplicate_claims():
    assert archived_document('{"spin": 1e-08}') == {"spin": 1e-8}
    assert archived_document("model: {method: hf, basis: test}\n") == {
        "model": {"method": "hf", "basis": "test"}
    }
    for original in ('{"spin": 0, "spin": 100}', "spin: 0\nspin: 100\n"):
        with pytest.raises(ValueError, match="duplicate|valid"):
            archived_document(original)


@pytest.mark.parametrize(("original", "declared"), [("FF", "[F][F]"), ("[F][F]", "FF")])
def test_calculated_graph_aliases_keep_their_proof_in_a_cold_reader(
    tmp_path, monkeypatch, original, declared
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    snapshot = _endpoint_run(tmp_path, monkeypatch, molecule=original)
    original_state = parse_state_id(f"F2@ground;structure=smiles:{original}")
    declared_state = parse_state_id(f"F2@ground;structure=smiles:{declared}")
    document = yamlio.load(snapshot.read_bytes())
    originals = {
        item["path"]: (snapshot.parent / item["path"]).read_bytes()
        for item in document["records"][0]["calculation_assets"]
    }
    document["records"][0]["reaction"] = document["records"][0]["reaction"].replace(
        original_state.id, declared_state.id
    )
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    catalog = EvidenceCatalog.load_paths((snapshot,))
    declaration = catalog.reaction_records[0]
    reference = calculation_record_reference(declaration)
    case = Case(
        "calculated graph alias",
        ("F2",),
        supplies=("e",),
        structures={"F2": "FF"},
        screening=Screening(layers=(), families=("electron",), processes=("dissociation",)),
        limits=Limits(max_depth=1, max_atoms=2),
        data_selection=DataSelection(
            quantities={"state_energy_difference_eV": QuantitySelection(use="checked_calculation")}
        ),
    )
    result = analyze(case, catalog)
    quantities = [
        result.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()
        for reaction in result.candidates.reactions.values()
    ]
    expected = energy_eV(0.2, "Hartree") - energy_eV(450, "cm-1")
    (selected,) = [item for item in quantities if item["status"] == "available"]
    assert selected["value"] == pytest.approx(expected)
    output = tmp_path / "saved"
    saved = export.write(output, result)
    correspondence = saved["metadata"]["molecular_source_bindings"][reference]
    assert correspondence[original_state.id]["status"] == "bound"
    assert correspondence[declared_state.id]["status"] == "bound"
    target = correspondence[declared_state.id]["target"]
    assert correspondence[original_state.id]["target"] == target
    assert calculation_record_reference(catalog.reaction_records[0]) == reference
    assert originals == {name: (snapshot.parent / name).read_bytes() for name in originals}
    missing = deepcopy(saved)
    required_source = original_state.id if original_state.id != target else declared_state.id
    del missing["metadata"]["molecular_source_bindings"][reference][required_source]
    with pytest.raises(ValueError, match="binding"):
        validate_result(missing)
    invalid = deepcopy(saved)
    invalid["metadata"]["molecular_source_bindings"][reference][required_source]["target"] = (
        "F@ground"
    )
    with pytest.raises(ValueError, match="binding"):
        validate_result(invalid)
    script = """
import json, sys
from pathlib import Path
from reactgen import export, structure
def unavailable():
    raise structure.StructureUnavailable('native dependency unavailable in cold reader')
structure._chem = unavailable
saved = export.read(Path(sys.argv[1]), verify_views=True)
assert not any(name == 'rdkit' or name.startswith('rdkit.') for name in sys.modules)
print(json.dumps([item['value'] for item in saved['quantity_results'].values()
    if item['quantity'] == 'state_energy_difference_eV' and item['status'] == 'available']))
"""
    completed = subprocess.run(  # noqa: S603 - fixed Python code and a pytest temporary directory
        [sys.executable, "-c", script, str(output)], capture_output=True, text=True, check=True
    )
    assert json.loads(completed.stdout) == pytest.approx([expected])
