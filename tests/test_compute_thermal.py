"""Check RRHO terms against analytical limits of the ideal-gas model."""

import json
import math
from hashlib import sha256
from types import SimpleNamespace

import pytest

from reactgen import yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import RRHO_STATE_POINTS, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.stationary_models import zero_point_eV
from reactgen.units import EV_PER_K, energy_eV
from reactgen_compute import endpoints
from reactgen_compute.archive import (
    archived_endpoint_files,
    asset_reference,
    publish_calculation,
)
from reactgen_compute.cli import main
from reactgen_compute.psi4 import StationaryPoint
from reactgen_compute.thermal import declared_requests, reaction_target, rrho, run_job


def test_thermal_cli_normalizes_state_spelling_and_qualifies_the_retained_raw_input(
    tmp_path, monkeypatch, capsys
):
    pytest.importorskip("rdkit.Chem", exc_type=ImportError)

    class Backend:
        engine = SimpleNamespace(__version__="input-normalization-test")

        def __init__(self, *args, **kwargs):
            pass

        def minimum(self, geometry, log):
            log.write_text("completed native output", encoding="utf-8")
            molecular = len(geometry.atoms) == 2
            return StationaryPoint(
                -1.17 if molecular else -0.5,
                (4000,) if molecular else (),
                geometry.coordinates,
                tuple(1.007825 for _ in geometry.atoms),
                0 if molecular else 0.75,
            )

        def options(self, geometry):
            return {"reference": "rhf" if geometry.multiplicity == 1 else "uhf"}

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    names = ("H2@ground;structure=smiles:[1H][1H]", "H@ground;structure=smiles:[1H]")
    equation = f"{names[0]} -> 2 {names[1]}"
    endpoint_input = {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            name: {
                "atoms": ["H"] * count,
                "mass_numbers": [1] * count,
                "geometry": [[0, 0, 0], [1.4, 0, 0]][:count],
                "units": "bohr",
                "multiplicity": 1 if count == 2 else 2,
                "electronic_state": "specified ground term",
            }
            for name, count in zip(names, (2, 1), strict=True)
        },
        "quantities": [],
        "archive_states": list(names),
    }
    endpoint_job = tmp_path / "endpoints.yaml"
    endpoint_job.write_text(yamlio.dump(endpoint_input), encoding="utf-8")
    assert endpoints.run_job(endpoint_job, tmp_path / "endpoints") == 0
    molecular_id = parse_state_id(names[0]).id
    with pytest.raises(ValueError, match="duplicate canonical state"):
        endpoints.job_inputs(
            endpoint_input
            | {
                "states": endpoint_input["states"]
                | {molecular_id: endpoint_input["states"][names[0]]}
            }
        )
    job_data = {
        "endpoint_report": "endpoints/report.json",
        "equation": equation,
        "process": "dissociation",
        "temperature_K": 300,
        "standard_pressure_Pa": 100000,
        "states": {
            name: {"symmetry_number": symmetry, "electronic_degeneracy": degeneracy}
            for name, symmetry, degeneracy in zip(names, (2, 1), (1, 2), strict=True)
        },
    }
    job = tmp_path / "thermal.yaml"
    job.write_text(yamlio.dump(job_data), encoding="utf-8")
    out = tmp_path / "thermal"
    assert main(["thermal", str(job), "--out", str(out)]) == 0
    report = json.loads((out / "thermal.json").read_bytes())
    canonical = {parse_state_id(name).id for name in names}
    assert set(report["states"]) == canonical
    assert (out / "thermal-input.yaml").read_bytes() == job.read_bytes()
    reaction = RequestedReaction(equation, "dissociation")
    case = Case(
        "raw state spelling",
        ("H2",),
        reactions=(reaction,),
        conditions=Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(layers=(), families=("neutral",), processes=("dissociation",)),
        data_selection=DataSelection(
            quantities={
                q: QuantitySelection(use="checked_calculation")
                for q in ("delta_h_standard_eV", *RRHO_STATE_POINTS)
            }
        ),
    )
    quantity = analyze(case, EvidenceCatalog.load_paths((out / "snapshot.yaml",))).query(
        DataRequest(reaction.candidate.id, "delta_h_standard_eV")
    )
    assert quantity.status == "available"
    assert quantity.document()["value"] == pytest.approx(report["delta_h_standard_eV"])

    # Independent ground-state point queries retain their own T, p and source.
    result = analyze(case, EvidenceCatalog.load_paths((out / "snapshot.yaml",)))
    points = {}
    for state in canonical:
        points[state] = {}
        for q, (field, unit) in RRHO_STATE_POINTS.items():
            observation = result.query(DataRequest(state, q)).document()
            assert observation["status"] == "available", observation
            assert observation["unit"] == unit
            assert observation["value"] == report["states"][state][field]
            assert observation["selected_record_refs"]
            points[state][field] = observation["value"]
        mismatch = result.query(
            DataRequest(state, "rrho_enthalpy_increment_eV", conditions={"gas_temperature_K": 400})
        )
        assert mismatch.status == "unavailable"
    for field, quantity in (
        ("enthalpy_increment_eV", "delta_h_standard_eV"),
        ("gibbs_increment_eV", "delta_g_standard_eV"),
    ):
        assert sum(
            (p["e0_eV"] + p[field]) * report["states"][state]["coefficient"]
            for state, p in points.items()
        ) == pytest.approx(report[quantity])
    state_job = {k: v for k, v in job_data.items() if k not in {"equation", "process", "states"}}
    state_job.update(state=names[0], states={names[0]: job_data["states"][names[0]]})
    isolated_path = tmp_path / "state.yaml"
    isolated_path.write_text(yamlio.dump(state_job), encoding="utf-8")
    standalone = tmp_path / "state-only"
    assert main(["thermal", str(isolated_path), "--out", str(standalone)]) == 0
    (only,) = yamlio.load((standalone / "snapshot.yaml").read_bytes())["records"]
    assert only["species"] == molecular_id
    assert only["properties"].keys() == RRHO_STATE_POINTS.keys()
    state_result = analyze(case, EvidenceCatalog.load_paths((standalone / "snapshot.yaml",)))
    assert (
        state_result.query(DataRequest(molecular_id, "rrho_entropy_eV_per_K")).document()["value"]
        == points[molecular_id]["entropy_eV_per_K"]
    )

    for outside in ("e", "Ar@4s;scope=group"):
        assert state_result.query(DataRequest(outside, "rrho_entropy_eV_per_K")).status in {
            "not_supported",
            "identity_unresolved",
        }
    snapshot_file = standalone / "snapshot.yaml"
    staged = yamlio.load(snapshot_file.read_bytes())
    staged["records"][0]["properties"]["rrho_entropy_eV_per_K"]["value"] *= 2
    snapshot_file.write_text(yamlio.dump(staged), encoding="utf-8")
    modified = analyze(case, EvidenceCatalog.load_paths((snapshot_file,)))
    assert (
        modified.query(DataRequest(molecular_id, "rrho_entropy_eV_per_K")).status == "unavailable"
    )
    assert (
        modified.query(DataRequest(molecular_id, "rrho_enthalpy_increment_eV")).status
        == "available"
    )
    (standalone / "thermal-input.yaml").unlink()
    missing = analyze(case, EvidenceCatalog.load_paths((snapshot_file,)))
    assert (
        missing.query(DataRequest(molecular_id, "rrho_enthalpy_increment_eV")).status
        == "unavailable"
    )

    duplicate = tmp_path / "duplicate.yaml"
    duplicate.write_text(
        yamlio.dump(
            job_data
            | {
                "states": job_data["states"]
                | {parse_state_id(names[0]).id: job_data["states"][names[0]]}
            }
        ),
        encoding="utf-8",
    )
    assert main(["thermal", str(duplicate), "--out", str(tmp_path / "duplicate")]) == 2
    assert "duplicate canonical state" in capsys.readouterr().err


def test_changed_parent_original_is_rejected_before_publishing_a_snapshot(tmp_path):
    source = tmp_path / "parent"
    source.mkdir()
    report = source / "report.json"
    report.write_text("{}", encoding="utf-8")
    original = source / "job.yaml"
    original.write_text("original input", encoding="utf-8")
    archive = {"input": asset_reference(original, source), "states": {}}
    _, copies = archived_endpoint_files(report, sha256(report.read_bytes()).hexdigest(), archive)
    original.write_text("changed input", encoding="utf-8")
    out = tmp_path / "derived"
    with pytest.raises(ValueError, match="checksum mismatch while copying"):
        publish_calculation(out, copies, {}, [{"species": "H@ground"}])
    assert not (out / "snapshot.yaml").exists()
    assert not any(out.rglob("*"))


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
    (record,) = [r for r in pending["records"] if "reaction" in r]
    assert {r["species"] for r in pending["records"] if "species" in r} == set(request["states"])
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
