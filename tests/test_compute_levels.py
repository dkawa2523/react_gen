import json

import pytest

from reactgen import yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.units import energy_eV
from reactgen_compute.archive import asset_reference
from reactgen_compute.levels import _vibrations, run_job
from reactgen_compute.states import zero_point_eV


@pytest.mark.parametrize("refinement_failed", [False, True])
def test_level_job_stages_values_and_uses_only_the_reviewed_energy(tmp_path, refinement_failed):
    source = tmp_path / "source"
    source.mkdir()
    copied_input = source / "job.yaml"
    copied_input.write_text("archived endpoint job", encoding="utf-8")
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
                "multiplicity": 1,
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
    staged = yamlio.load(snapshot.read_bytes())
    vibration, first, _ = staged["records"]
    assert staged["candidate_scope"] == "reference_only"
    assert vibration["species"] == "HCl@v1%3D1"
    assert vibration["related_state"] == first["related_state"] == "HCl@ground"
    assert first["source_declaration"]["endpoint_report"] == report["endpoint_report"]
    assert report["endpoint_report"]["calculation_stage"] == "baseline"
    assert first["status"] == "imported"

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
    difference = unavailable.evaluation.thermochemical_calculations[target][quantity]
    assert difference.value is None
    assert any(item.responsibility == "source_review" for item in difference.requirements)
    first.update(tier="reviewed", status="reviewed")
    snapshot.write_text(yamlio.dump(staged), encoding="utf-8")
    available = analyze(case, EvidenceCatalog.load_paths((snapshot,)))
    assert available.candidates == unavailable.candidates
    assert (
        available.evaluation.thermochemical_calculations[target][quantity].value == j1["energy_eV"]
    )


def test_harmonic_band_requires_an_explicit_complete_group_at_the_reported_resolution():
    frequencies = [902.66, 902.67, 902.68, 1009.0, 1009.0]
    explicit = [{"mode": "v4", "indices": [3, 1, 2]}]
    (band,) = _vibrations(explicit, frequencies, 0.1)
    assert band["wavenumber_cm"] == pytest.approx(902.67)
    assert band["mode_indices"] == [1, 2, 3]
    with pytest.raises(ValueError, match="unassigned component"):
        _vibrations([{"mode": "v4", "indices": [1, 2]}], frequencies, 0.1)
    with pytest.raises(ValueError, match="unassigned component"):
        _vibrations([{"mode": "v2", "indices": [4]}], frequencies, 0.0)
    with pytest.raises(ValueError, match="selected components exceed"):
        _vibrations([{"mode": "v4", "indices": [1, 2, 3, 4, 5]}], frequencies, 0.1)
