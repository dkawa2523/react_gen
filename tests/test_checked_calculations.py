"""Explicit numerical use keeps original calculation review and assertions intact."""

import json
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
from types import SimpleNamespace

import pytest

from reactgen import export, yamlio
from reactgen.calculation_originals import archived_document
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.quantities import assess
from reactgen.records import calculation_record_reference
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.units import energy_eV
from reactgen_compute import endpoints, levels, thermal
from reactgen_compute.archive import asset_reference
from reactgen_compute.psi4 import StationaryPoint


def _endpoint_run(tmp_path, monkeypatch):
    class Backend:
        engine = SimpleNamespace(__version__="qualification-test")

        def __init__(self, *args, **kwargs):
            pass

        def minimum(self, geometry, log):
            log.write_text("retained native output", encoding="utf-8")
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


def _query(case, catalog, quantity):
    result = analyze(case, catalog)
    bound = Case.from_document(result.input)
    request = DataRequest(bound.reactions[0].candidate.id, quantity)
    return assess(
        request,
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=bound.conditions,
        selection=case.data_selection,
    ), result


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


def test_checked_numerical_use_preserves_review_and_channel_support(tmp_path, monkeypatch):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    catalog = EvidenceCatalog.load_paths((snapshot,))
    raw = catalog.state_records[0]
    assert raw.checked_quantities == frozenset({"ionization_energy_eV"})
    assert _query(_case(), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    selection = DataSelection(
        quantities={"delta_e_eV": QuantitySelection(use="checked_calculation")}
    )
    outcome, result = _query(_case(selection), catalog, "state_energy_difference_eV")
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
    export.validate(saved)
    assert len(saved["calculation_reports"]) == 1
    assert all(
        "checked_quantities" not in record for record in saved["scientific_records"].values()
    )
    assert (
        saved["input"]["data_selection"]["quantities"]["delta_e_eV"]["use"] == "checked_calculation"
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
    point = assess(
        state_request,
        candidates=evaluated.candidates,
        evaluation=evaluated.evaluation,
        catalog=catalog,
        conditions=Case.from_document(evaluated.input).conditions,
        selection=allowed,
    )
    assert point["status"] == "available"
    assert point["numerical_use"] == "checked_calculation"
    evaluated = analyze(_case(denied), catalog)
    assert (
        assess(
            state_request,
            candidates=evaluated.candidates,
            evaluation=evaluated.evaluation,
            catalog=catalog,
            conditions=Case.from_document(evaluated.input).conditions,
            selection=denied,
        )["status"]
        != "available"
    )
    only_other = DataSelection(
        quantities={
            "delta_e_eV": QuantitySelection(
                use="checked_calculation", mode="only", providers=("other",)
            )
        }
    )
    assert (
        _query(_case(only_other), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    )


@pytest.mark.parametrize("damage", ["value", "spin", "missing_output", "unsupported_report"])
def test_engine_success_does_not_replace_quantity_and_original_checks(
    tmp_path, monkeypatch, damage
):
    snapshot = _endpoint_run(tmp_path, monkeypatch)
    document = yamlio.load(snapshot.read_bytes())
    if damage == "value":
        for record in document["records"]:
            if "energy_properties" in record:
                record["energy_properties"]["delta_e_eV"]["value"] += 1
    elif damage == "missing_output":
        next((snapshot.parent / "logs").glob("*.out")).unlink()
    elif damage == "unsupported_report":
        document["source"]["collection"] = "gas_phase_electronic_terms"
        for record in document["records"]:
            record["source"]["collection"] = "gas_phase_electronic_terms"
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
        quantities={"delta_e_eV": QuantitySelection(use="checked_calculation")}
    )
    catalog = EvidenceCatalog.load_paths((snapshot,))
    assert not any(record.checked_quantities for record in catalog.reaction_records)
    assert (
        _query(_case(selection), catalog, "state_energy_difference_eV")[0]["status"] != "available"
    )


def test_harmonic_level_and_thermal_record_require_original_endpoint_checks(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    job = source / "job.yaml"
    job.write_text("native input", encoding="utf-8")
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
    assert thermal_catalog.reaction_records[0].checked_quantities == frozenset(
        {"delta_h_standard_eV", "delta_g_standard_eV"}
    )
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
    outcome, analysis = _query(case, thermal_catalog, "delta_h_standard_eV")
    assert outcome["status"] == "available"
    originals = tmp_path / "thermal"
    moved = tmp_path / "moved-thermal"
    originals.rename(moved)
    try:
        saved = export.write(tmp_path / "standalone", analysis)
        assert export.read(tmp_path / "standalone", verify_views=True) == saved
    finally:
        moved.rename(originals)
    assert len(saved["calculation_reports"]) == 2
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
        with pytest.raises(ValueError, match="qualified|selection|checksum"):
            export.validate(changed)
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
    level_record = level_catalog.state_records[0]
    assert level_record.checked_quantities == frozenset({"excitation_energy_eV"})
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
    assert not mismatched.reaction_records[0].checked_quantities
    assert _query(case, mismatched, "delta_h_standard_eV")[0]["status"] != "available"

    snapshot = tmp_path / "levels" / "snapshot.yaml"
    level_report = json.loads((snapshot.parent / "levels.json").read_bytes())
    level_report["levels"][0]["energy_eV"] += 1
    document = yamlio.load(snapshot.read_bytes())
    document["records"][0]["value"] += 1
    document["records"][0]["source_declaration"]["level"] = level_report["levels"][0]
    _replace_original(snapshot, "levels.json", level_report, document)
    mismatched = EvidenceCatalog.load_paths((snapshot,))
    assert not mismatched.state_records[0].checked_quantities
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
        not record.checked_quantities
        for record in (*catalog.state_records, *catalog.reaction_records)
    )
    selection = DataSelection(
        quantities={"delta_e_eV": QuantitySelection(use="checked_calculation")}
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
