"""Operation APIs preserve job provenance and return actual quantity outcomes."""

import json
from types import SimpleNamespace

import pytest

from reactgen import yamlio
from reactgen.case import RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen_compute import endpoints, operations, thermal
from reactgen_compute.archive import asset_reference
from reactgen_compute.psi4 import BackendError, StationaryPoint


def _job():
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    return {
        "model": {"method": "hf", "basis": "aug-cc-pvdz"},
        "states": {
            state: atom | {"multiplicity": spin, "electronic_state": term}
            for state, spin, term in (
                ("F", 2, "ground 2P"),
                ("F+", 3, "ground 3P"),
                ("F-", 1, "ground 1S"),
            )
        },
        "quantities": [
            {"quantity": name, "state": "F", "related_state": related}
            for name, related in (("ionization_energy_eV", "F+"), ("electron_affinity_eV", "F-"))
        ],
    }


def test_invalid_endpoint_geometry_is_reported_from_the_worker(tmp_path):
    job = _job()
    job["states"]["F"].pop("multiplicity")
    out = tmp_path / "invalid-geometry"
    with pytest.raises(ValueError, match="multiplicity"):
        operations.run("endpoints", job, out, {"timeout_s": 10})
    assert json.loads((out / "execution.json").read_bytes())["status"] == "invalid_input"
    assert yamlio.load((out / "job.yaml").read_bytes()) == job


@pytest.mark.parametrize("failed_charge", [None, -1])
def test_operation_reports_partial_quantities_and_retains_unreviewed_records(
    tmp_path, monkeypatch, failed_charge, engine_producer
):
    options = []

    class Backend:
        engine = SimpleNamespace(__version__="test")

        def __init__(self, _model, **resources):
            options.append(resources)

        def options(self, _geometry):
            return {}

        def minimum(self, geometry, log):
            log.write_text("native endpoint", encoding="utf-8")
            if geometry.charge == failed_charge:
                raise BackendError("the anion calculation did not converge")
            return StationaryPoint(
                {-1: -100.1, 0: -100, 1: -99.5}[geometry.charge],
                (),
                ((0, 0, 0),),
                (19,),
                {-1: 0, 0: 0.75, 1: 2}[geometry.charge],
            )

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    job = _job()
    reaction = RequestedReaction("e + F -> F+ + 2 e", "ionization")
    job["quantities"].append(
        {"quantity": "delta_e_eV", "reaction": reaction.equation, "process": reaction.process}
    )
    result = operations.run("endpoints", job, tmp_path / "out", {"threads": 2, "memory": "2 GiB"})
    assert yamlio.load(result.artifacts["input"].read_bytes()) == job
    assert options == [{"threads": 2, "memory": "2 GiB"}]
    statuses = {item.request.quantity: item.status for item in result.attempts}
    assert statuses == {
        "ionization_energy_eV": "produced",
        "electron_affinity_eV": "produced" if failed_charge is None else "failed",
        "state_energy_difference_eV": "produced",
    }
    assert result.status == ("completed" if failed_charge is None else "failed")
    assert {item.request.target for item in result.attempts} == {"F@ground", reaction.candidate.id}
    report = json.loads(result.artifacts["report"].read_bytes())
    assert report["quantities"][-1]["quantity"] == "delta_e_eV"
    catalog = EvidenceCatalog.load_paths((result.artifacts["snapshot"],))
    expected_properties = {"ionization_energy_eV"} | (
        {"electron_affinity_eV"} if failed_charge is None else set()
    )
    assert {name for record in catalog.state_records for name in record.properties} == (
        expected_properties
    )
    assert catalog.declared_states(nomination_only=True) == ()
    assert all(
        not prop.reviewed_for(name)
        for record in catalog.state_records
        for name, prop in record.properties.items()
    )


@pytest.mark.parametrize("stabilization", [None, "radiative"])
def test_thermal_model_limit_is_reported_for_each_standard_quantity(
    tmp_path, monkeypatch, stabilization
):
    def unsupported(*_args):
        raise thermal.ThermalModelUnavailable("H2@ground: classical rotor limit")

    monkeypatch.setattr(thermal, "run_job", unsupported)
    job = {
        "endpoint_report": str(tmp_path / "parent" / "report.json"),
        "equation": "H2 -> 2 H",
        "process": "dissociation",
    }
    if stabilization is not None:
        job["stabilization"] = stabilization
    result = operations.run("thermal", job, tmp_path / "thermal")
    reaction = RequestedReaction(job["equation"], job["process"], stabilization).candidate.id
    assert {
        item.request.quantity for item in result.attempts if item.request.target == reaction
    } == {
        "delta_h_standard_eV",
        "delta_g_eV",
    }
    assert {item.status for item in result.attempts} == {"not_supported"}
    for state in ("H@ground", "H2@ground"):
        assert {
            item.request.quantity for item in result.attempts if item.request.target == state
        } == set(thermal.RRHO_STATE_POINTS)
    assert set(result.artifacts) == {"input"}


def test_unsuccessful_archived_endpoint_remains_a_calculation_failure(tmp_path, capsys):
    from reactgen_compute.cli import main

    parent = tmp_path / "parent"
    parent.mkdir()
    original = parent / "job.yaml"
    original.write_text("states: {}\n", encoding="utf-8")
    report = parent / "report.json"
    report.write_text(
        json.dumps(
            {
                "version": 1,
                "input": asset_reference(original, parent),
                "states": {
                    name: {"status": "unavailable", "reason": "SCF did not converge"}
                    for name in ("H2@ground", "H@ground")
                },
            }
        ),
        encoding="utf-8",
    )
    job = {
        "endpoint_report": str(report),
        "equation": "H2 -> 2 H",
        "temperature_K": 300,
        "standard_pressure_Pa": 100000,
        "states": {
            "H2": {"symmetry_number": 2, "electronic_degeneracy": 1},
            "H": {"symmetry_number": 1, "electronic_degeneracy": 2},
        },
    }
    result = operations.run("thermal", job, tmp_path / "thermal")
    assert result.status == "failed"
    assert {item.status for item in result.attempts} == {"failed"}
    assert all("SCF did not converge" in item.reason for item in result.attempts)
    assert set(result.artifacts) == {"input"}
    path = tmp_path / "thermal.yaml"
    path.write_text(yamlio.dump(job), encoding="utf-8")
    assert main(["thermal", str(path), "--out", str(tmp_path / "cli")]) == 1
    assert "SCF did not converge" in capsys.readouterr().err


@pytest.mark.parametrize("operation", ["levels", "thermal"])
@pytest.mark.parametrize("checksum", [None, "", False, 42, "A" * 64, "0" * 63, "z" * 64])
def test_native_parent_checksum_requires_a_lowercase_sha256(tmp_path, operation, checksum):
    scientific = {
        "state": "H2",
        "vibrations": [{"mode": "v1", "indices": [1]}],
    }
    if operation == "thermal":
        scientific = {
            "equation": "H2 -> 2 H",
            "temperature_K": 300,
            "standard_pressure_Pa": 100000,
            "states": {},
        }
    job = scientific | {
        "endpoint_report": str(tmp_path / "parent" / "report.json"),
        "endpoint_report_sha256": checksum,
    }
    out = tmp_path / "invalid-checksum"
    with pytest.raises(ValueError, match="lowercase SHA-256 digest"):
        operations.run(operation, job, out)
    assert not (out / "snapshot.yaml").exists()
