"""Check RRHO terms against analytical limits of the ideal-gas model."""

import json
import math
from hashlib import sha256

import pytest

from reactgen import yamlio
from reactgen.units import EV_PER_K, energy_eV
from reactgen_compute.archive import asset_reference
from reactgen_compute.cli import main
from reactgen_compute.states import zero_point_eV
from reactgen_compute.thermal import declared_requests, reaction_target, rrho, run_job


def test_thermal_channel_context_requires_a_process_when_stabilization_is_given(tmp_path):
    assert reaction_target({"equation": "2 H -> H2"}) is None
    incomplete = {"equation": "2 H -> H2", "stabilization": "radiative"}
    with pytest.raises(ValueError, match="requires an explicit process"):
        declared_requests(incomplete)
    job = tmp_path / "incomplete.yaml"
    job.write_text(yamlio.dump(incomplete), encoding="utf-8")
    with pytest.raises(ValueError, match="requires an explicit process"):
        run_job(job, tmp_path / "output")


def test_atom_has_only_translation_and_explicit_electronic_degeneracy():
    point = {"geometry_bohr": [[0, 0, 0]], "masses_amu": [1], "frequencies_cm": [], "e0_eV": -13}
    temperature = 300
    reference = rrho(point, temperature, 100000, 1, 1)
    compressed = rrho(point, temperature, 200000, 1, 1)
    degenerate = rrho(point, temperature, 100000, 1, 2)
    kT = temperature * EV_PER_K
    assert reference.e0_eV == -13
    assert reference.enthalpy_increment_eV == pytest.approx(2.5 * kT)
    assert compressed.enthalpy_increment_eV == reference.enthalpy_increment_eV
    assert compressed.gibbs_increment_eV - reference.gibbs_increment_eV == pytest.approx(
        kT * math.log(2)
    )
    assert degenerate.entropy_eV_per_K - reference.entropy_eV_per_K == pytest.approx(
        EV_PER_K * math.log(2)
    )


def test_linear_rotor_symmetry_and_harmonic_population():
    point = {
        "geometry_bohr": [[0, 0, 0], [1.4, 0, 0]],
        "masses_amu": [1, 1],
        "frequencies_cm": [4000],
        "e0_eV": -30,
    }
    temperature = 300
    kT = temperature * EV_PER_K
    distinct = rrho(point, temperature, 100000, 1, 1)
    equivalent = rrho(point, temperature, 100000, 2, 1)
    assert equivalent.enthalpy_increment_eV == pytest.approx(3.5 * kT, rel=1e-6)
    assert equivalent.gibbs_increment_eV - distinct.gibbs_increment_eV == pytest.approx(
        kT * math.log(2)
    )
    with pytest.raises(ValueError, match="classical rotor limit"):
        rrho(point, 20, 100000, 2, 1)
    point["frequencies_cm"] = [-4000]
    with pytest.raises(ValueError, match="harmonic frequency"):
        rrho(point, temperature, 100000, 2, 1)


def test_thermal_checks_only_contributing_archives_and_rejects_a_changed_total(tmp_path, capsys):
    source = tmp_path / "source"
    source.mkdir()
    copied_input = source / "job.yaml"
    copied_input.write_text("copied calculation input", encoding="utf-8")
    rows = {}
    for key, mass, energy, modes, coords in (
        ("H@ground", [1.0], -0.5, [], [[0, 0, 0]]),
        ("H2@ground", [1.0, 1.0], -1.17, [4000], [[0, 0, 0], [1.4, 0, 0]]),
        ("He@ground", [4.0], -2.9, [], [[0, 0, 0]]),
    ):
        log = source / (key + ".out")
        log.write_text(key, encoding="utf-8")
        rows[key] = {
            "status": "computed",
            "energy_hartree": energy,
            "masses_amu": mass,
            "frequencies_cm": modes,
            "geometry_bohr": coords,
            "e0_eV": energy_eV(energy, "Hartree") + zero_point_eV(modes),
            "output": asset_reference(log, source),
        }
    report = {
        "version": 1,
        "states": rows,
        "model": {"method": "hf", "basis": "test"},
        "input": asset_reference(copied_input, source),
    }
    path = source / "report.json"
    path.write_text(json.dumps(report), encoding="utf-8")
    (source / "He@ground.out").unlink()
    job = tmp_path / "thermal.yaml"
    request = {
        "endpoint_report": "source/report.json",
        "equation": "H2 + He -> 2 H + He",
        "process": "dissociation",
        "temperature_K": 300,
        "standard_pressure_Pa": 100000,
        "states": {
            "H@ground": {"symmetry_number": 1, "electronic_degeneracy": 2},
            "H2@ground": {"symmetry_number": 2, "electronic_degeneracy": 1},
        },
    }
    job.write_text(yamlio.dump(request), encoding="utf-8")
    output = tmp_path / "valid"
    result_path = run_job(job, output)
    result = json.loads(result_path.read_bytes())
    assert result["delta_e0_eV"] == pytest.approx(
        2 * rows["H@ground"]["e0_eV"] - rows["H2@ground"]["e0_eV"]
    )
    assert result["endpoint_report"]["electronic_model"] == report["model"]
    pending = yamlio.load((output / "snapshot.yaml").read_bytes())
    assert pending["candidate_scope"] == "reference_only"
    (record,) = pending["records"]
    assert record["reaction"] == request["equation"]
    assert record["type"] == result["process"] == request["process"]
    assert record["status"] == "imported"
    assert (
        record["source_declaration"]["report"]["sha256"]
        == sha256(result_path.read_bytes()).hexdigest()
    )
    assert (output / "thermal-input.yaml").read_bytes() == job.read_bytes()
    properties = record["energy_properties"]
    assert set(properties) == {"delta_h_standard_eV", "delta_g_standard_eV"}
    for name, quantity in properties.items():
        assert quantity["value"] == result[name]
        assert quantity["reaction_conditions"] == {
            "temperature_K": 300.0,
            "standard_pressure_Pa": 100000.0,
        }
    blocked = tmp_path / "existing"
    blocked.mkdir()
    old_snapshot = blocked / "snapshot.yaml"
    old_snapshot.write_text("independent input", encoding="utf-8")
    with pytest.raises(FileExistsError):
        run_job(job, blocked)
    assert list(blocked.iterdir()) == [old_snapshot]
    assert old_snapshot.read_text(encoding="utf-8") == "independent input"
    cold = tmp_path / "cold.yaml"
    cold.write_text(yamlio.dump(request | {"temperature_K": 20}), encoding="utf-8")
    assert main(["thermal", str(cold), "--out", str(tmp_path / "cold")]) == 1
    assert "unavailable: H2@ground:" in capsys.readouterr().err
    rows["H2@ground"]["e0_eV"] += 10
    path.write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="H2@ground: archived E0 disagrees"):
        run_job(job, tmp_path / "invalid")

    rows["H2@ground"]["e0_eV"] -= 10
    report["electronic_model"] = {"method": "pbe0", "basis": "other"}
    for name in ("H@ground", "H2@ground"):
        baseline = rows[name].copy()
        single_point = source / (name + "-electronic.out")
        single_point.write_text(name, encoding="utf-8")
        rows[name].update(
            baseline=baseline,
            electronic_refinement={
                "stationary_energy_hartree": baseline["energy_hartree"],
                "output": asset_reference(single_point, source),
            },
            energy_hartree=baseline["energy_hartree"] + 0.1,
            e0_eV=baseline["e0_eV"] + energy_eV(0.1, "Hartree"),
        )
    rows["H2@ground"].update(status="unavailable", reason="single-point SCF failed")
    path.write_text(json.dumps(report), encoding="utf-8")
    assert main(["thermal", str(job), "--out", str(tmp_path / "unavailable")]) == 1
    assert "unavailable: H2@ground: single-point SCF failed" in capsys.readouterr().err

    job.write_text(yamlio.dump(request | {"endpoint_stage": "baseline"}), encoding="utf-8")
    selected = json.loads(run_job(job, tmp_path / "baseline").read_bytes())
    assert selected["endpoint_report"]["electronic_model"] == report["model"]
    assert selected["endpoint_report"]["calculation_stage"] == "baseline"
    assert selected["delta_h_standard_eV"] == pytest.approx(result["delta_h_standard_eV"])
