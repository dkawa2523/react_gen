import json
from copy import deepcopy

import pytest
from quantity_helpers import record_for_use

from reactgen import export, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.stationary_models import harmonic_fundamental, zero_point_eV
from reactgen.units import energy_eV
from reactgen_compute.archive import asset_reference
from reactgen_compute.levels import run_job
from reactgen_compute.resolver import execute_job, prepare_jobs, supports


@pytest.mark.parametrize("refinement_failed", [False, True])
def test_level_job_stages_values_and_uses_only_the_reviewed_energy(tmp_path, refinement_failed):
    source = tmp_path / "source"
    source.mkdir()
    copied_input = source / "job.yaml"
    parent_job = {
        "model": {"method": "PBE0", "basis": "TEST"},
        "states": {
            "HCl": {
                "atoms": ["H", "Cl"],
                "geometry": [[0, 0, 0], [0, 0, 2.408]],
                "units": "bohr",
                "multiplicity": 1,
                "electronic_state": "specified ground singlet",
            }
        },
        "quantities": [],
        "archive_states": ["HCl"],
    }
    if refinement_failed:
        parent_job["electronic_model"] = {"method": "pbe0", "basis": "requested-refinement"}
    copied_input.write_text(yamlio.dump(parent_job), encoding="utf-8")
    log = source / "001.out"
    log.write_text("archived engine output", encoding="utf-8")
    modes = [2990.0]
    archive = {
        "version": 1,
        "model": {"method": "pbe0", "basis": "test"},
        "input": asset_reference(copied_input, source),
        "states": {
            "HCl@ground": {
                "status": "computed",
                "atoms": ["H", "Cl"],
                "charge": 0,
                "multiplicity": 1,
                "electronic_state": "specified ground singlet",
                "spin_squared": 0.0,
                "spin_squared_tolerance": 0.05,
                "geometry_bohr": [[0.0, 0.0, 0.0], [0.0, 0.0, 2.408]],
                "masses_amu": [1.007825, 34.968853],
                "frequencies_cm": modes,
                "energy_hartree": -100.0,
                "e0_eV": energy_eV(-100.0, "Hartree") + zero_point_eV(modes),
                "output": asset_reference(log, source),
            }
        },
    }
    if refinement_failed:
        original = archive["states"]["HCl@ground"]
        archive["electronic_model"] = {"method": "pbe0", "basis": "unavailable"}
        archive["states"]["HCl@ground"] = {
            "status": "unavailable",
            "reason": "the single-point method did not finish",
            "multiplicity": 1,
            "output": original.pop("output"),
            "baseline": original,
            "electronic_refinement": {"output": {"path": "failed-single-point.out"}},
        }
    (source / "report.json").write_text(json.dumps(archive), encoding="utf-8")
    job = tmp_path / "job.yaml"
    job.write_text(
        yamlio.dump(
            {
                "endpoint_report": "source/report.json",
                "state": "HCl",
                "vibrations": [{"mode": "v1", "indices": [1]}],
                "rotation": {"electronic_symmetry": "sigma", "J": [1, 2]},
            }
        ),
        encoding="utf-8",
    )
    output = tmp_path / "levels"
    report = json.loads(run_job(job, output).read_bytes())
    vibration, j1, j2 = report["levels"]
    assert vibration["energy_eV"] == energy_eV(2990.0, "cm-1")
    assert j1["energy_eV"] == pytest.approx(energy_eV(2 * 10.5933, "cm-1"), rel=0.0005)
    assert j2["energy_eV"] == pytest.approx(3 * j1["energy_eV"])
    snapshot = output / "snapshot.yaml"
    checked = EvidenceCatalog.load_paths((snapshot,))
    assert all(
        "excitation_energy_eV" in record_for_use(checked, record).checked_quantities
        for record in checked.state_records
    )
    staged = yamlio.load(snapshot.read_bytes())
    vibration, first, _ = staged["records"]
    assert staged["candidate_scope"] == "reference_only"
    assert vibration["species"] == "HCl@v1%3D1"
    assert vibration["related_state"] == first["related_state"] == "HCl@ground"
    declaration = first["source_declaration"]
    assert declaration["calculation"]["endpoint_report"] == report["endpoint_report"]
    assert first["source_declaration"]["input"] == report["input"]
    assert report["endpoint_report"]["calculation_stage"] == "baseline"
    assert first["status"] == "imported"
    scalar_case = Case(
        "component declaration scope",
        ("HCl",),
        screening=Screening(families=(), layers=()),
        data_selection=DataSelection(
            quantities={"excitation_energy_eV": QuantitySelection(use="checked_calculation")}
        ),
    )
    scalar_request = DataRequest(
        vibration["species"],
        "excitation_energy_eV",
        vibration["related_state"],
        definition=vibration["definition"],
    )
    scalar = analyze(scalar_case, checked).query(scalar_request).document()
    assert supports("levels", scalar_request)
    assert scalar["status"] == "available"
    assert scalar["value"] == vibration["value"]
    original_snapshot = snapshot.read_bytes()
    for suffix in (";scope=group", ";kind=ground"):
        altered = deepcopy(staged)
        altered["records"][0]["species"] += suffix
        try:
            snapshot.write_text(yamlio.dump(altered), encoding="utf-8")
            altered_catalog = EvidenceCatalog.load_paths((snapshot,))
        finally:
            snapshot.write_bytes(original_snapshot)
        raw = altered_catalog.state_records[0]
        accepted = record_for_use(altered_catalog, raw)
        assert accepted.calculation_asset_error is None
        assert not accepted.checked_quantities
        assert set(accepted.calculation_issues) == {"excitation_energy_eV"}
        assert accepted.calculation_issues["excitation_energy_eV"].responsibility == "source_review"
        request = DataRequest(
            raw.candidate.id,
            scalar_request.quantity,
            scalar_request.related_state,
            definition=scalar_request.definition,
        )
        assert not supports("levels", request)
        altered_case = Case.from_document(scalar_case.document() | {"supplies": [raw.candidate.id]})
        replay = analyze(altered_case, altered_catalog)
        outcome = replay.query(request).document()
        assert outcome["status"] == "unavailable"
        assert outcome["selected_record_refs"] == []
        directory = tmp_path / ("wrong-group" if suffix == ";scope=group" else "wrong-kind")
        saved = export.write(directory, replay)
        assert export.read(directory, verify_views=True) == saved
        state = next(row for row in saved["states"] if row["id"] == raw.candidate.id)
        source_record = state["evidence"]["records"][0]
        assert source_record["candidate"]["id"] == raw.candidate.id
        assert source_record["properties"]["excitation_energy_eV"]["value"] == vibration["value"]
        assert source_record["source_declaration"] == raw.source_declaration
        assert all(
            raw.source_declaration[key] == value
            for key, value in vibration["source_declaration"].items()
        )
    inputs = {
        "endpoint_report": str((source / "report.json").resolve()),
        "electronic_symmetry": "sigma",
    }
    request = DataRequest(first["species"], "excitation_energy_eV", first["related_state"])
    jobs, blocked = prepare_jobs("levels", (request,), inputs)
    assert not blocked
    assert len(jobs) == 1
    prepared = execute_job(jobs[0], tmp_path / "prepared")
    assert prepared.status == "completed"
    assert prepared.attempts[0].status == "produced"
    jobs, blocked = prepare_jobs("levels", (request,), inputs | {"electronic_symmetry": "pi"})
    assert jobs == ()
    assert blocked[0].status == "not_supported"

    reaction = RequestedReaction(f"e + HCl -> e + {first['species']}", "excitation")
    case = Case(
        "HCl levels",
        ("HCl",),
        supplies=("e",),
        reactions=(reaction,),
        conditions=Conditions(collision_energy_eV=0.003, collision_energy_frame="com"),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    unavailable = analyze(case, EvidenceCatalog.load_paths((snapshot,)))
    target = reaction.candidate.id
    quantity = "state_energy_difference_eV"
    difference = unavailable.query(DataRequest(target, quantity)).document()
    assert difference.get("value") is None
    assert any(item["responsibility"] == "source_review" for item in difference["requirements"])
    first.update(tier="reviewed", status="reviewed")
    snapshot.write_text(yamlio.dump(staged), encoding="utf-8")
    available = analyze(case, EvidenceCatalog.load_paths((snapshot,)))
    assert available.candidates == unavailable.candidates
    component = available.query(
        DataRequest(
            first["species"],
            "excitation_energy_eV",
            first["related_state"],
            definition=first["definition"],
        )
    ).document()
    assert component["status"] == "available"
    assert component["value"] == j1["energy_eV"]
    assert component["request"]["definition"] == "rigid_rotor_at_equilibrium_geometry"
    assert available.query(DataRequest(target, quantity)).document()["value"] == j1["energy_eV"]
    # This producer supplies B_e J(J+1), referenced to its archived equilibrium
    # geometry. It does not assign the electronic/vibrational population or
    # provide the actual collision's complete internal-state difference.
    full = available.query(
        DataRequest(target, quantity, definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
    ).document()
    assert full["status"] == "unavailable"
    assert full["value"] is None


def test_harmonic_band_requires_an_explicit_complete_group_at_the_reported_resolution():
    frequencies = [902.66, 902.67, 902.68, 1009.0, 1009.0]
    band = harmonic_fundamental("v4", [3, 1, 2], frequencies, 0.1)
    assert band["wavenumber_cm"] == pytest.approx(902.67)
    assert band["mode_indices"] == [1, 2, 3]
    with pytest.raises(ValueError, match="unassigned component"):
        harmonic_fundamental("v4", [1, 2], frequencies, 0.1)
    with pytest.raises(ValueError, match="unassigned component"):
        harmonic_fundamental("v2", [4], frequencies, 0.0)
    with pytest.raises(ValueError, match="selected components exceed"):
        harmonic_fundamental("v4", [1, 2, 3, 4, 5], frequencies, 0.1)
    for invalid_mode in ("v0", "v01", "unassigned"):
        with pytest.raises(ValueError, match="numbered fundamental"):
            harmonic_fundamental(invalid_mode, [1, 2, 3], frequencies, 0.1)


@pytest.mark.parametrize("ground", ["H2", "HCl+", "H2O", "Ar"])
def test_known_rotor_model_domain_is_reported_before_requesting_an_endpoint(ground):
    from reactgen.chemistry import parse_state_id, state_id

    particle = parse_state_id(ground)
    target = state_id(particle.composition, particle.charge, "rotational", "v=0, J=1")
    jobs, blocked = prepare_jobs(
        "levels", (DataRequest(target, "excitation_energy_eV", particle.id),), {}
    )
    assert jobs == ()
    assert len(blocked) == 1
    assert blocked[0].status == "not_supported"


@pytest.mark.parametrize(
    ("target", "definition"),
    [
        ("HCl@v1=1", "harmonic_fundamental"),
        ("HCl@v=0,J=1", "rigid_rotor_at_equilibrium_geometry"),
        ("HCl@v=0, J=1", "rigid_rotor_at_equilibrium_geometry"),
    ],
)
def test_assigned_component_model_requests_reach_their_required_inputs(target, definition):
    jobs, blocked = prepare_jobs(
        "levels", (DataRequest(target, "excitation_energy_eV", "HCl", definition=definition),), {}
    )
    assert jobs == ()
    assert blocked[0].status == "needs_input"


@pytest.mark.parametrize(
    ("target", "definition"),
    [
        ("HCl@v1=2", None),
        ("HCl@v=1", None),
        ("HCl@J=1", None),
        ("HCl@v=1,J=1", None),
        ("HCl@v=0,J=3/2", None),
        ("HCl@v=0, J=1, e", None),
        ("HCl(X, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)", None),
        ("HCl@v1=1", "rigid_rotor_at_equilibrium_geometry"),
        ("HCl@v=0,J=1", "harmonic_fundamental"),
    ],
)
def test_component_dispatch_does_not_fill_missing_or_mixed_assignments(target, definition):
    jobs, blocked = prepare_jobs(
        "levels", (DataRequest(target, "excitation_energy_eV", "HCl", definition=definition),), {}
    )
    assert jobs == ()
    assert blocked[0].status == "not_supported"
