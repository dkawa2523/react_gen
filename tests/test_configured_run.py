"""Required quantities own fallback, persistence and delivery in one workflow."""

from types import SimpleNamespace

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import operation_result

from acquire.snapshot import raw_input
from acquire.snapshot import write as snapshot
from reactgen import export, needs, yamlio
from reactgen.case import RequestedReaction
from reactgen.cli import main
from reactgen.data_requests import DataResult, PreparedJob
from reactgen.delivery import read_delivery
from reactgen.evidence import EvidenceCatalog
from reactgen_workflow import runner
from reactgen_workflow.config import Config


def write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


def config(tmp_path, *, requirements=None, providers=(), evidence=(), persist=None, **case):
    document = {
        "case": {"gases": ["Ar"], "screening": {"families": [], "layers": []}} | case,
        "requirements": {"states": ["mass_amu"]} if requirements is None else requirements,
        "providers": list(providers),
        "evidence": list(map(str, evidence)),
        "output": {"directory": "out", "views": [{"kind": "network"}, {"kind": "dnt"}]},
    }
    if persist is not None:
        document["persist"] = persist
    return Config.load(write(tmp_path / "config.yaml", document))


def provider(identifier, *, when="missing", enabled=True):
    return {
        "id": identifier,
        "operation": "acquire",
        "source": "pubchem",
        "when": when,
        "enabled": enabled,
        "inputs": {"citation": identifier},
    }


def mass(out, source="table", *, reviewed=True, value=39.948):
    return snapshot(
        out,
        "state_property",
        {"provider": source},
        [
            {
                "species": "Ar@ground",
                "phase": "gas",
                "candidate_scope": "reference_only",
                "property": "mass_amu",
                "value": value,
                "unit": "amu",
                "source": {"provider": source},
                "method": "evaluated",
                "tier": "reviewed" if reviewed else "imported",
                "status": "reviewed" if reviewed else "imported",
                "review_scope": ["mass_amu"] if reviewed else [],
            }
        ],
    )


def test_quantities_must_be_declared(tmp_path):
    path = write(tmp_path / "config.yaml", {"case": {"gases": ["Ar"]}})
    with pytest.raises(ValueError, match="declare requirements"):
        Config.load(path)


def test_numerical_matching_does_not_run_inside_physical_data_preparation(tmp_path, monkeypatch):
    # Even a future adapter advertising a coefficient must not feed its whole
    # snapshot back into candidate generation or physical energy judgments.
    monkeypatch.setattr(runner, "acquisition_supports", lambda *_args: True)
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("numerical matching is a later step")
    )
    case = {
        "supplies": ["e"],
        "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
    }
    baseline = runner.run(config(tmp_path / "baseline", requirements={}, **case))
    requested = runner.run(
        config(
            tmp_path / "requested",
            requirements={"reactions": ["rate_coefficient"]},
            providers=[provider("later_match")],
            **case,
        )
    )
    first = export.read(baseline.directory)
    second = export.read(requested.directory)
    assert baseline.complete
    assert not requested.complete
    assert export.read(requested.directory)["metadata"]["generation"]["complete"]
    assert requested.report["providers"] == []
    assert [(row["id"], row["assessments"]) for row in first["reactions"]] == [
        (row["id"], row["assessments"]) for row in second["reactions"]
    ]
    assert first["states"] == second["states"]
    assert requested.report["preparation"]
    assert all(
        attempt["status"] == "not_supported" and "saved physical result" in attempt["reason"]
        for row in requested.report["preparation"]
        for attempt in row["attempts"]
    )


def test_failed_existing_thermal_parent_does_not_satisfy_always(tmp_path, monkeypatch):
    from reactgen_compute import endpoints
    from reactgen_compute.psi4 import BackendError

    class Backend:
        engine = SimpleNamespace(__version__="failed-parent-regression")

        def __init__(self, *_args, **_kwargs):
            pass

        def minimum(self, _geometry, log):
            log.write_text("SCF did not converge", encoding="utf-8")
            raise BackendError("SCF did not converge")

        def options(self, _geometry):
            return {"reference": "rhf"}

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    job = write(
        tmp_path / "parent.yaml",
        {
            "model": {"method": "hf", "basis": "test"},
            "states": {
                "H2": {
                    "atoms": ["H", "H"],
                    "geometry": [[0, 0, 0], [1.4, 0, 0]],
                    "units": "bohr",
                    "multiplicity": 1,
                    "electronic_state": "specified ground term",
                },
                "H": {
                    "atoms": ["H"],
                    "geometry": [[0, 0, 0]],
                    "units": "bohr",
                    "multiplicity": 2,
                    "electronic_state": "specified ground term",
                },
            },
            "quantities": [],
            "archive_states": ["H2", "H"],
        },
    )
    parent = tmp_path / "parent"
    assert endpoints.run_job(job, parent) == 1
    local = snapshot(
        tmp_path / "local",
        "calculated",
        {"provider": "evaluated-table"},
        [
            {
                "reaction": "H2 -> 2 H",
                "type": "dissociation",
                "channel_scope": "energy_relation",
                "energy_properties": {
                    "delta_g_standard_eV": {
                        "value": 4,
                        "unit": "eV",
                        "definition": "standard_reaction_gibbs_energy",
                        "reaction_conditions": {
                            "temperature_K": 298.15,
                            "standard_pressure_Pa": 100000,
                        },
                        "method": "evaluated",
                        "status": "reviewed",
                        "tier": "reviewed",
                        "review_scope": ["delta_g_standard_eV"],
                    }
                },
            }
        ],
    )
    result = runner.run(
        config(
            tmp_path / "run",
            gases=["H2"],
            reactions=[{"equation": "H2 -> 2 H", "process": "dissociation"}],
            screening={"families": ["neutral"], "processes": ["dissociation"], "layers": []},
            conditions={
                "gas_temperature_K": 298.15,
                "thermochemistry_standard_pressure_Pa": 100000,
            },
            requirements={"targets": {"g": {"target": "H2 -> 2 H", "quantity": "delta_g_eV"}}},
            evidence=[local],
            providers=[
                {
                    "id": "rrho",
                    "operation": "compute.thermal",
                    "when": "always",
                    "inputs": {
                        "endpoint_report": str(parent / "report.json"),
                        "states": {
                            "H2": {"symmetry_number": 2, "electronic_degeneracy": 1},
                            "H": {"symmetry_number": 1, "electronic_degeneracy": 2},
                        },
                    },
                }
            ],
        )
    )
    assert not result.complete
    assert not result.report["completion"]["forced_providers"]
    assert next(iter(required_run_quantities(result).values()))["status"] == "available"
    attempt = result.report["providers"][0]["attempts"][0]
    assert attempt["status"] == "failed"
    assert "SCF did not converge" in attempt["reason"]


def test_every_reaction_is_required_and_empty_delivery_cannot_claim_success(tmp_path):
    request = config(
        tmp_path,
        requirements={"reactions": ["rate_coefficient"]},
        supplies=["e"],
        screening={
            "families": ["electron"],
            "processes": ["elastic"],
            "layers": ["state", "energy", "kinetics"],
        },
    )
    result = runner.run(request)
    saved = export.read(result.directory)
    assert saved["metadata"]["generation"]["complete"]
    assert not result.complete
    assert saved["delivery"]["reaction_ids"] == []
    assert saved["delivery"]["excluded"]
    assert saved["reactions"]
    keys = saved["delivery"]["required_keys"]
    assert keys
    expected = [saved["quantity_results"][key] for key in keys]
    assert all(value["status"] != "available" for value in expected)
    report = needs.build(saved, detail=True)["required_quantities"]
    assert report == expected
    report[0]["request"]["quantity"] = "changed returned document"
    assert expected[0]["request"]["quantity"] == "rate_coefficient"


def test_local_values_skip_providers_and_preserve_canonical_result(tmp_path, monkeypatch):
    local = mass(tmp_path / "local")
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("local data were available")
    )
    result = runner.run(config(tmp_path, evidence=[local], providers=[provider("unused")]))
    assert result.complete
    assert result.report["providers"] == []
    saved = export.read(result.directory / "result", verify_views=True)
    assert saved["states"]
    (mass_result,) = required_run_quantities(result).values()
    assert mass_result["value"] == 39.948
    assert (result.directory / "views/1/network.html").is_file()
    assert (result.directory / "views/2/dnt_inputs.yaml").is_file()


def test_non_supporting_provider_remains_visible_without_executing(tmp_path, monkeypatch):
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("unsupported provider must not execute")
    )
    result = runner.run(
        config(
            tmp_path,
            providers=[{"id": "atomic_source", "operation": "acquire", "source": "atoms"}],
        )
    )
    assert not result.complete
    assert result.report["providers"] == []
    preparation = result.report["preparation"]
    assert len(preparation) == 1
    assert preparation[0]["id"] == "atomic_source"
    attempt = preparation[0]["attempts"][0]
    assert attempt["status"] == "not_supported"
    assert attempt["request"]["quantity"] == "mass_amu"
    assert attempt["reason"]
    saved = yamlio.load((result.directory / "run.yaml").read_bytes())
    assert saved["preparation"] == preparation


def test_forced_provider_outside_its_supported_scope_does_not_leave_obsolete_preparation(
    tmp_path, monkeypatch, capsys
):
    local = mass(tmp_path / "local")
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("unsupported provider must not execute")
    )
    result = runner.run(
        config(
            tmp_path,
            evidence=[local],
            providers=[
                {"id": "atomic_source", "operation": "acquire", "source": "atoms", "when": "always"}
            ],
        )
    )
    assert result.complete
    assert result.report["completion"]["forced_providers"]
    assert result.report["providers"] == []
    assert result.report["preparation"] == []
    assert main(["needs", str(result.directory), "--detail"]) == 0
    assert yamlio.load(capsys.readouterr().out)["run"]["preparation"] == []


@pytest.mark.parametrize("measured", [True, False])
def test_forced_calculation_outside_its_model_domain_does_not_require_execution(
    tmp_path, monkeypatch, capsys, measured
):
    def acquire(job, out):
        if not measured:
            return operation_result(job, statuses=dict.fromkeys(job.outputs, "not_found"))
        request = job.requests[0]
        saved = snapshot(
            out,
            "state_property",
            {"provider": "reviewed measurement fixture"},
            [
                {
                    "species": request.target,
                    "phase": "gas",
                    "property": request.quantity,
                    "value": 11.5,
                    "unit": "eV",
                    "definition": "level_energy_above_ground",
                    "related_state": request.related_state,
                    "method": "evaluated",
                    "status": "reviewed",
                    "tier": "reviewed",
                    "review_scope": [request.quantity],
                    "candidate_scope": "reference_only",
                }
            ],
        )
        return operation_result(job, {"snapshot": saved})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    monkeypatch.setattr(
        runner, "calculate_job", lambda *_args: pytest.fail("an unsupported model must not execute")
    )
    request = config(
        tmp_path,
        requirements={
            "targets": {
                "level": {
                    "target": "Ar@reviewed-level;kind=electronic",
                    "quantity": "excitation_energy_eV",
                    "related_state": "Ar@ground",
                }
            }
        },
        providers=[
            {"id": "model", "operation": "compute.electronic", "when": "always", "inputs": {}},
            {"id": "measurement", "operation": "acquire", "source": "asd"},
        ],
    )
    assert main(["run", "--config", str(request.path)]) == (0 if measured else 1)
    capsys.readouterr()
    report = yamlio.load((request.output / "run.yaml").read_bytes())
    assert report["completion"]["forced_providers"]
    assert [row["id"] for row in report["providers"]] == ["measurement"]
    assert bool(report["preparation"]) != measured
    if not measured:
        assert report["preparation"][0]["attempts"][0]["status"] == "not_supported"
    assert main(["needs", str(request.output), "--detail"]) == 0
    assert yamlio.load(capsys.readouterr().out)["run"]["preparation"] == report["preparation"]


def test_missing_acquisition_requires_explicit_evidence_to_reuse_persisted_record(
    tmp_path, monkeypatch
):
    calls = []

    def acquire(job, out):
        inputs = job.payload["inputs"]
        calls.append((inputs["citation"], job.requests[0].target))
        if inputs["citation"] == "first":
            return operation_result(job, statuses=dict.fromkeys(job.outputs, "not_found"))
        return operation_result(job, {"snapshot": mass(out, "second")})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(
        config(tmp_path, providers=[provider("first"), provider("second")], persist="db")
    )
    assert result.complete
    assert calls == [("first", "Ar@ground"), ("second", "Ar@ground")]
    assert result.report["persistence"][0]["written"]
    assert not result.report["persistence"][0]["unplaced"]
    destination = tmp_path / "db"
    second = runner.run(config(tmp_path / "write-only", persist=str(destination)))
    assert not second.complete
    assert not second.report["evidence_inputs"]
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("persistent data not reused")
    )
    direct = config(tmp_path / "reuse", evidence=[destination], providers=[provider("unused")])
    assert runner.run(direct).complete
    replay = config(tmp_path / "replay", evidence=[result.directory / "evidence-supplement.yaml"])
    repeated = runner.run(replay)
    assert repeated.complete
    assert (
        repeated.report["final_evidence_fingerprint"] == result.report["final_evidence_fingerprint"]
    )
    assert required_run_quantities(repeated) == required_run_quantities(result)


def test_provider_applies_the_requested_claim_and_preserves_its_full_source(tmp_path, monkeypatch):
    declaration = {
        "species": "Ar@ground",
        "phase": "gas",
        "properties": {
            "mass_amu": {
                "value": 39.948,
                "unit": "amu",
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["mass_amu"],
            },
            "ionization_energy_eV": {"value": 15.7, "unit": "eV"},
        },
    }

    def acquire(job, out):
        offered = snapshot(
            out,
            "state_property",
            {"provider": "table"},
            [
                declaration,
                {"species": "Ar+@ground", "phase": "gas", "candidate_scope": "nominate"},
            ],
        )
        return operation_result(job, {"snapshot": offered})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(config(tmp_path, providers=[provider("source")], persist="db"))
    assert result.complete
    supplement = result.directory / result.report["artifacts"]["supplement"]["path"]
    applied = EvidenceCatalog.load_paths((supplement,))
    written = EvidenceCatalog.load_paths((tmp_path / "db",))
    for catalog in (applied, written):
        (record,) = (record for record in catalog.state_records if record.candidate.id != "e")
        assert record.candidate.id == "Ar@ground"
        assert record.candidate_scope == "reference_only"
        assert set(record.properties) == {"mass_amu"}
        assert record.source_declaration["properties"] == declaration["properties"]


def test_registry_write_failure_does_not_change_the_analysis_or_handoff(tmp_path, monkeypatch):
    def busy(*_args, **_kwargs):
        raise BlockingIOError("Registry already has an active writer")

    monkeypatch.setattr(
        runner,
        "adopt",
        SimpleNamespace(
            adopt=busy,
            AdoptionRecoveryError=runner.adopt.AdoptionRecoveryError,
            AdoptionConflict=runner.adopt.AdoptionConflict,
        ),
    )
    monkeypatch.setattr(
        runner, "acquire_job", lambda job, out: operation_result(job, {"snapshot": mass(out)})
    )
    saved = runner.run(config(tmp_path / "method", providers=[provider("source")]))
    blocked = runner.run(config(tmp_path / "busy", providers=[provider("source")], persist="db"))
    assert saved.complete
    assert not blocked.complete
    assert not blocked.report["completion"]["persistence"]
    assert blocked.report["persistence"][0]["status"] == "failed"
    assert (
        blocked.report["artifacts"]["result"]["sha256"]
        == saved.report["artifacts"]["result"]["sha256"]
    )
    handoff = tmp_path / "delivery"
    assert main(["export", str(blocked.directory), "--out", str(handoff)]) == 1
    delivery = read_delivery(handoff)
    assert delivery["source_run"]["output_publication"] == "complete"
    assert not delivery["source_run"]["completion"]["persistence"]
    assert {value["value"] for value in delivery["quantities"].values()} == {39.948}


def test_supplement_publish_failure_leaves_receivable_scientific_result(tmp_path, monkeypatch):
    save = runner._save

    def fail_supplement(path, document):
        if path.name == "evidence-supplement.yaml":
            raise OSError("supplement cannot be published")
        return save(path, document)

    monkeypatch.setattr(runner, "_save", fail_supplement)
    monkeypatch.setattr(
        runner, "acquire_job", lambda job, out: operation_result(job, {"snapshot": mass(out)})
    )
    request = config(tmp_path, providers=[provider("source")], persist="db")
    assert main(["run", "--config", str(request.path)]) == 1
    destination = tmp_path / "delivery"
    assert main(["export", str(request.output), "--out", str(destination)]) == 1
    data = read_delivery(destination)
    assert {value["value"] for value in data["quantities"].values()} == {39.948}
    assert not data["source_run"]["completion"]["persistence"]
    assert data["source_run"]["output_publication"] == "incomplete"


def test_changed_provider_original_prevents_publication_but_keeps_result(tmp_path, monkeypatch):
    originals = []

    def acquire(job, out):
        original = raw_input("source.txt", b"measured mass declaration")
        originals.append(out / original[1]["raw_path"])
        claim = {
            "species": "Ar@ground",
            "phase": "gas",
            "property": "mass_amu",
            "value": 39.948,
            "unit": "amu",
            "method": "evaluated",
            "status": "reviewed",
            "tier": "reviewed",
            "review_scope": ["mass_amu"],
        }
        produced = snapshot(
            out, "state_property", {"provider": "table"}, [claim], input_data=original
        )
        return operation_result(job, {"snapshot": produced})

    write_result = export.write

    def change_original_after_scientific_result(directory, analysis):
        payload = write_result(directory, analysis)
        originals[0].write_bytes(b"changed")
        return payload

    monkeypatch.setattr(runner, "acquire_job", acquire)
    monkeypatch.setattr(export, "write", change_original_after_scientific_result)
    request = config(tmp_path, providers=[provider("source")])
    assert main(["run", "--config", str(request.path)]) == 1
    saved = export.read_artifact(request.output)
    assert all(saved.payload["delivery"]["completion"].values())
    assert set(saved.run["artifacts"]) == {"result"}
    assert "acquisition asset checksum mismatch" in saved.run["error"]


def test_unrelated_named_endpoint_is_not_admitted_under_the_quantity_name(tmp_path, monkeypatch):
    def acquire(job, out):
        produced = snapshot(
            out,
            "state_property",
            {"provider": "table"},
            [
                {
                    "species": "Ar@ground",
                    "phase": "gas",
                    "property": "ionization_energy_eV",
                    "unit": "eV",
                    "value": 15.7,
                    "definition": "atomic",
                    "related_state": "Ar^2+@ground",
                }
            ],
        )
        return operation_result(job, {"snapshot": produced})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    request = config(
        tmp_path,
        providers=[{"id": "table", "operation": "acquire", "source": "atoms"}],
        requirements={
            "targets": {
                "ie": {
                    "target": "Ar",
                    "quantity": "ionization_energy_eV",
                    "related_state": "Ar+",
                }
            }
        },
    )
    result = runner.run(request)
    assert not result.complete
    assert set(result.report["artifacts"]) == {"result"}
    assert "snapshot" in result.report["providers"][0]["artifacts"]
    assert [row["status"] for row in result.report["providers"][0]["attempts"]] == ["produced"]
    assert next(iter(required_run_quantities(result).values()))["status"] != "available"


@pytest.mark.parametrize("temperature", [None, 0.0, 298.15])
def test_provider_admits_reference_alternatives_only_without_explicit_conflict(
    tmp_path, monkeypatch, temperature
):
    def acquire(job, out):
        claim = {
            "species": "Ar@ground",
            "phase": "gas",
            "property": "enthalpy_formation_eV",
            "value": 0.0,
            "unit": "eV",
            "method": "evaluated",
            "status": "reviewed",
            "tier": "reviewed",
            "review_scope": ["enthalpy_formation_eV"],
        }
        if temperature is not None:
            claim["formation_reference"] = {
                "temperature_K": temperature,
                "standard_pressure_Pa": 100000.0,
                "basis": "standard_elements",
            }
        produced = snapshot(out, "state_property", {"provider": "table"}, [claim])
        return operation_result(job, {"snapshot": produced})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(
        config(
            tmp_path,
            providers=[{"id": "table", "operation": "acquire", "source": "webbook"}],
            requirements={
                "targets": {
                    "hf": {
                        "target": "Ar",
                        "quantity": "enthalpy_formation_eV",
                        "reference": {"temperature_K": 0.0},
                    }
                }
            },
        )
    )
    assert ("supplement" in result.report["artifacts"]) is (temperature != 298.15)
    assert result.complete is (temperature == 0.0)


def test_provider_cannot_identify_a_different_particle_as_the_requested_target(
    tmp_path, monkeypatch
):
    def acquire(job, out):
        produced = snapshot(
            out,
            "state_property",
            {"provider": "table"},
            [
                {
                    "species": "F@ground",
                    "phase": "gas",
                    "property": "mass_amu",
                    "value": 19.0,
                    "unit": "amu",
                }
            ],
        )
        return operation_result(job, {"snapshot": produced}, identified_target="F@ground")

    monkeypatch.setattr(runner, "acquire_job", acquire)
    request = config(tmp_path, providers=[provider("source")], persist="db")
    with pytest.raises(ValueError, match="identifies a different target"):
        runner.run(request)
    assert not (tmp_path / "db").exists()


@pytest.mark.parametrize("source_point", [(1000.0, 100000.0), (300.0, 101325.0)])
def test_standard_reaction_output_admitted_at_its_actual_point(tmp_path, monkeypatch, source_point):
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")

    def prepare(_operation, requests, *_args, **_kwargs):
        return (PreparedJob("compute.thermal", {}, requests, tuple(r.key for r in requests)),), ()

    def calculate(job, out):
        temperature, pressure = source_point
        claim = {
            "reaction": reaction.equation,
            "type": reaction.process,
            "channel_scope": "energy_relation",
            "energy_properties": {
                "delta_h_standard_eV": {
                    "value": 4.5,
                    "unit": "eV",
                    "definition": "standard_reaction_enthalpy",
                    "method": "evaluated",
                    "status": "reviewed",
                    "tier": "reviewed",
                    "review_scope": ["delta_h_standard_eV"],
                    "reaction_conditions": {
                        "temperature_K": temperature,
                        "standard_pressure_Pa": pressure,
                    },
                }
            },
            "status": "reviewed",
            "tier": "reviewed",
            "review_scope": ["delta_h_standard_eV"],
        }
        produced = snapshot(out, "calculated", {"provider": "table"}, [claim])
        return operation_result(job, {"snapshot": produced})

    monkeypatch.setattr(runner, "prepare_calculation", prepare)
    monkeypatch.setattr(runner, "calculate_job", calculate)
    request = config(
        tmp_path,
        gases=["H2"],
        reactions=[{"equation": reaction.equation, "process": reaction.process}],
        screening={"families": ["neutral"], "processes": ["dissociation"], "layers": []},
        providers=[{"id": "calc", "operation": "compute.thermal"}],
        conditions={
            "gas_temperature_K": 1000.0,
            "thermochemistry_standard_pressure_Pa": 100000.0,
        },
        requirements={
            "targets": {
                "dh": {
                    "target": reaction.candidate.id,
                    "quantity": "delta_h_standard_eV",
                }
            }
        },
    )
    result = runner.run(request)
    matches = source_point == (1000.0, 100000.0)
    assert ("supplement" in result.report["artifacts"]) is matches
    assert result.complete is matches


def test_forced_provider_and_source_selection_are_independent(tmp_path, monkeypatch):
    local = mass(tmp_path / "local", "old", value=40)
    calls = []

    def acquire(job, out):
        calls.append(1)
        return operation_result(job, {"snapshot": mass(out, "preferred")})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(
        config(
            tmp_path,
            evidence=[local],
            providers=[provider("new", when="always")],
            data_selection={"targets": {"Ar": {"mass_amu": {"providers": ["preferred", "old"]}}}},
        )
    )
    assert result.complete
    assert calls == [1]
    assert next(iter(required_run_quantities(result).values()))["value"] == 39.948


@pytest.mark.parametrize("attempts", ["partial", "empty", "omitted"])
def test_forced_partial_acquisition_does_not_hide_unfulfilled_attempts(
    tmp_path, monkeypatch, attempts
):
    declarations = [
        {
            "species": "Ar",
            "phase": "gas",
            "property": quantity,
            "value": value,
            "unit": unit,
            "definition": "atomic" if quantity == "ionization_energy_eV" else None,
            "method": "evaluated",
            "status": "reviewed",
            "tier": "reviewed",
            "review_scope": [quantity],
        }
        for quantity, value, unit in (
            ("ionization_energy_eV", 15.7, "eV"),
            ("polarizability_A3", 1.6, "A3"),
        )
    ]
    local = snapshot(tmp_path / "local", "state_property", {"provider": "local"}, declarations)

    def acquire(job, out):
        saved = snapshot(out, "state_property", {"provider": "forced"}, declarations[:1])
        result = operation_result(
            job,
            {"snapshot": saved},
            statuses={
                slot: "produced" if index == 0 else "not_found"
                for index, slot in enumerate(job.outputs)
            },
        )
        if attempts != "partial":
            return DataResult(result.artifacts, result.attempts[: 0 if attempts == "empty" else 1])
        return result

    monkeypatch.setattr(runner, "acquire_job", acquire)
    forced = {"id": "force", "operation": "acquire", "source": "atoms", "when": "always"}
    request = config(
        tmp_path,
        requirements={"states": ["ionization_energy_eV", "polarizability_A3"]},
        providers=[forced],
        evidence=[local],
    )
    if attempts != "partial":
        with pytest.raises(ValueError, match="omitted requested outputs"):
            runner.run(request)
        report = yamlio.load((request.output / "run.yaml").read_bytes())
        assert report["status"] == report["providers"][-1]["status"] == "failed"
        return
    result = runner.run(request)
    assert result.report["completion"]["requirements"]
    assert all(value["status"] == "available" for value in required_run_quantities(result).values())
    assert not result.report["completion"]["forced_providers"]
    assert not result.complete


@pytest.mark.parametrize("when", ["missing", "always"])
def test_partial_batch_does_not_retry_an_unchanged_failed_quantity_in_a_smaller_batch(
    tmp_path, monkeypatch, when
):
    calls = []

    def calculate(job, out):
        calls.append(job)
        saved = snapshot(
            out,
            "state_property",
            {"provider": "independent fixture"},
            [
                {
                    "species": "F",
                    "phase": "gas",
                    "candidate_scope": "reference_only",
                    "property": "ionization_energy_eV",
                    "value": 17.4,
                    "unit": "eV",
                    "definition": "atomic",
                    "related_state": "F+@ground",
                    "method": "evaluated",
                    "status": "reviewed",
                    "tier": "reviewed",
                    "review_scope": ["ionization_energy_eV"],
                }
            ],
        )
        return operation_result(
            job,
            {"snapshot": saved},
            statuses={
                slot: "produced" if request.quantity == "ionization_energy_eV" else "failed"
                for request, slot in zip(job.requests, job.outputs, strict=True)
            },
        )

    monkeypatch.setattr(runner, "calculate_job", calculate)
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    result = runner.run(
        config(
            tmp_path,
            gases=["F"],
            requirements={
                "targets": {
                    "ie": {
                        "target": "F",
                        "quantity": "ionization_energy_eV",
                        "related_state": "F+",
                    },
                    "ea": {
                        "target": "F",
                        "quantity": "electron_affinity_eV",
                        "related_state": "F-",
                    },
                }
            },
            providers=[
                {
                    "id": "qc",
                    "operation": "compute.endpoints",
                    "when": when,
                    "inputs": {
                        "model": {"method": "hf", "basis": "aug-cc-pvdz"},
                        "states": {
                            "F": atom | {"multiplicity": 2, "electronic_state": "ground 2P"},
                            "F+": atom | {"multiplicity": 3, "electronic_state": "ground 3P"},
                            "F-": atom | {"multiplicity": 1, "electronic_state": "ground 1S"},
                        },
                    },
                }
            ],
        )
    )
    assert len(calls) == 1
    assert {request.quantity for request in calls[0].requests} == {
        "ionization_energy_eV",
        "electron_affinity_eV",
    }
    values = {value["quantity"]: value for value in required_run_quantities(result).values()}
    assert values["ionization_energy_eV"]["status"] == "available"
    assert values["ionization_energy_eV"]["value"] == 17.4
    assert values["electron_affinity_eV"]["status"] != "available"
    assert not result.complete
    assert result.report["completion"]["forced_providers"] == (when == "missing")


def test_disabled_calculation_needs_neither_engine_nor_input_file(tmp_path, monkeypatch):
    monkeypatch.setattr(
        runner, "calculate_job", lambda *_args, **_kw: pytest.fail("disabled calculation")
    )
    compute = {
        "id": "off",
        "operation": "compute.endpoints",
        "enabled": False,
        "inputs": "absent.yaml",
    }
    result = runner.run(config(tmp_path, providers=[compute]))
    assert not result.complete
    assert result.report["providers"] == []


def test_unreviewed_values_are_preserved_and_not_delivered_as_qualified(tmp_path, monkeypatch):
    monkeypatch.setattr(
        runner,
        "acquire_job",
        lambda job, out: operation_result(job, {"snapshot": mass(out, reviewed=False)}),
    )
    result = runner.run(config(tmp_path, providers=[provider("raw")]))
    assert not result.complete
    assert result.report["providers"][0]["attempts"][0]["status"] == "produced"
    assert next(iter(required_run_quantities(result).values()))["status"] != "available"


def test_provider_order_and_off_do_not_change_same_evidence_conclusion(tmp_path, monkeypatch):
    monkeypatch.setattr(
        runner,
        "acquire_job",
        lambda job, out: operation_result(
            job, {"snapshot": mass(out, job.payload["inputs"]["citation"])}
        ),
    )
    values = []
    for index, names in enumerate((("one", "two"), ("two", "one"))):
        result = runner.run(
            config(
                tmp_path / str(index), providers=[provider(name, when="always") for name in names]
            )
        )
        values.append(next(iter(required_run_quantities(result).values()))["value"])
    assert values == [39.948, 39.948]


def test_condition_and_target_are_not_duplicated_in_provider_input(tmp_path):
    with pytest.raises(ValueError, match="declare requirements once"):
        config(
            tmp_path,
            providers=[
                {"id": "duplicate", "operation": "compute.endpoints", "inputs": {"quantities": []}}
            ],
        )
    with pytest.raises(ValueError, match="unsupported fields"):
        config(
            tmp_path,
            requirements={
                "targets": {
                    "mass": {
                        "target": "Ar",
                        "quantity": "mass_amu",
                        "conditions": {"gas_temperature_K": 300},
                    }
                }
            },
        )


def test_no_unknown_source_is_silently_successful(tmp_path):
    with pytest.raises(ValueError, match="no executable source"):
        config(
            tmp_path, providers=[{"id": "bad", "operation": "acquire", "source": "not_a_source"}]
        )


@pytest.mark.parametrize("error_type", [OSError, RuntimeError])
def test_failure_is_saved_and_prior_run_is_not_overwritten(tmp_path, monkeypatch, error_type):
    def fail(*_args):
        raise error_type("cannot save acquisition")

    monkeypatch.setattr(runner, "acquire_job", fail)
    request = config(tmp_path, providers=[provider("bad")])
    with pytest.raises(error_type, match="cannot save"):
        runner.run(request)
    report = yamlio.load((request.output / "run.yaml").read_bytes())
    assert report["status"] == "failed"
    assert report["providers"][-1]["status"] == "failed"
    original = (request.output / "run.yaml").read_bytes()
    with pytest.raises(ValueError, match="new or empty"):
        runner.run(request)
    assert (request.output / "run.yaml").read_bytes() == original


def test_config_and_case_input_bytes_are_captured_once(tmp_path):
    case = write(tmp_path / "case.yaml", {"gases": ["Ar"]})
    path = write(
        tmp_path / "config.yaml",
        {"case": "case.yaml", "requirements": {}, "output": {"directory": "out"}},
    )
    request = Config.load(path)
    original = path.read_bytes()
    source = case.read_bytes()
    path.write_text("changed", encoding="utf-8")
    case.write_text("changed", encoding="utf-8")
    result = runner.run(request)
    assert (result.directory / "config.yaml").read_bytes() == original
    assert (result.directory / "inputs/1/case.yaml").read_bytes() == source


@pytest.mark.parametrize("pair_list", [False, True])
def test_requirement_binding_and_single_case_conditions_are_shared(tmp_path, pair_list):
    reaction = RequestedReaction("e + F2 -> e + F2", "elastic")
    entrance = {
        "projectile_state": "e",
        "target_state": "F2",
        "collision_energy_eV": 7,
        "collision_energy_frame": "com",
    }
    result = runner.run(
        config(
            tmp_path,
            requirements={
                "targets": {
                    "point": {
                        "target": reaction.candidate.id,
                        "quantity": "collision_energy_margin_eV",
                    }
                }
            },
            gases=["F2"],
            supplies=["e"],
            structures={"F2": "FF"},
            reactions=[reaction.document()],
            conditions={"collision_pairs": [entrance]} if pair_list else entrance,
            screening={
                "families": ["electron"],
                "processes": ["elastic"],
                "layers": ["state", "energy"],
            },
            limits={"max_depth": 1, "max_atoms": 2},
        )
    )
    value = next(iter(required_run_quantities(result).values()))
    assert value["target"] != reaction.candidate.id
    assert value["status"] == "available"
    assert value["value"] == 7
    saved = export.read(result.directory / "result")
    bound = RequestedReaction(**saved["input"]["reactions"][0]).candidate
    assert value["target"] == bound.id


def test_required_values_are_not_hidden_by_selection_of_only_successes(tmp_path):
    request = config(
        tmp_path,
        requirements={"reactions": ["rate_coefficient"]},
        supplies=["e"],
        screening={
            "families": ["electron"],
            "processes": ["elastic"],
            "layers": ["state", "energy", "kinetics"],
        },
    )
    document = yamlio.load(request.raw)
    document["output"]["selection"] = {"verdicts": {"rate_coefficient_availability": "pass"}}
    result = runner.run(Config.load(write(request.path, document)))
    assert not result.complete
    assert required_run_quantities(result)
    assert export.read(result.directory)["delivery"]["selection_pending"]


def test_calculation_preparation_is_visible_separately_from_scientific_data(tmp_path, capsys):
    result = runner.run(
        config(
            tmp_path,
            gases=["F"],
            requirements={
                "targets": {
                    "ie": {
                        "target": "F",
                        "quantity": "ionization_energy_eV",
                        "related_state": "F+",
                    }
                }
            },
            providers=[{"id": "calc", "operation": "compute.endpoints", "inputs": {}}],
        )
    )
    artifact = export.read_artifact(result.directory)
    assert artifact.run is not None
    expected = needs.build(artifact.payload, detail=True, preparation=artifact.run["preparation"])
    attempt = expected["run"]["preparation"][0]["attempts"][0]
    assert attempt["status"] == "needs_input"
    assert "model.method" in attempt["reason"]
    assert "model.basis" in attempt["reason"]
    assert expected["summary"] == needs.build(artifact.payload, detail=True)["summary"]
    assert main(["needs", str(result.directory), "--detail"]) == 0
    assert yamlio.load(capsys.readouterr().out) == expected
    assert main(["needs", str(result.directory / "run.yaml"), "--format", "text", "--detail"]) == 0
    text = capsys.readouterr().out
    assert "Run preparation:" in text
    assert "calc: compute.endpoints" in text
    assert "model.method" in text
    assert "model.basis" in text
    assert "related_state: F+@ground" in text

    # A standalone scientific result remains usable after its run context is removed.
    (result.directory / "run.yaml").unlink()
    canonical = result.directory / "result"
    standalone_artifact = export.read_artifact(canonical)
    assert standalone_artifact.payload == artifact.payload
    assert standalone_artifact.run is None
    assert main(["needs", str(canonical), "--detail"]) == 0
    standalone = yamlio.load(capsys.readouterr().out)
    assert "run" not in standalone
    assert standalone["summary"] == expected["summary"]


@pytest.mark.parametrize("when", ["missing", "always"])
def test_missing_calculation_input_allows_a_later_database_provider(
    tmp_path, monkeypatch, capsys, when
):
    def acquire(job, out):
        target = job.requests[0].target
        path = snapshot(
            out,
            "state_property",
            {"provider": "table"},
            [
                {
                    "species": target,
                    "phase": "gas",
                    "property": "ionization_energy_eV",
                    "value": 15.7,
                    "unit": "eV",
                    "definition": "atomic",
                    "method": "evaluated",
                    "status": "reviewed",
                    "tier": "reviewed",
                    "review_scope": ["ionization_energy_eV"],
                }
            ],
        )
        return operation_result(job, {"snapshot": path})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(
        config(
            tmp_path,
            requirements={
                "targets": {
                    "ie": {
                        "target": "Ar",
                        "quantity": "ionization_energy_eV",
                        "related_state": "Ar+",
                    }
                }
            },
            providers=[
                {"id": "calc", "operation": "compute.endpoints", "inputs": {}, "when": when},
                {"id": "table", "operation": "acquire", "source": "atoms"},
            ],
        )
    )
    assert result.complete == (when == "missing")
    if when == "always":
        assert result.report["preparation"][0]["attempts"][0]["status"] == "needs_input"
    else:
        assert result.report["preparation"] == []
    assert [row["id"] for row in result.report["providers"]] == ["table"]
    assert next(iter(required_run_quantities(result).values()))["value"] == 15.7
    assert main(["needs", str(result.directory), "--detail"]) == 0
    assert bool(yamlio.load(capsys.readouterr().out)["run"]["preparation"]) == (when == "always")


def test_request_driven_calculation_is_used_only_under_explicit_policy(
    tmp_path, monkeypatch, engine_producer
):
    from reactgen_compute import endpoints
    from reactgen_compute.psi4 import StationaryPoint

    class Backend:
        engine = SimpleNamespace(__version__="test")

        def __init__(self, _model, **_resources):
            pass

        def options(self, _geometry):
            return {}

        def minimum(self, geometry, log):
            log.write_text("native endpoint", encoding="utf-8")
            return StationaryPoint(
                -100 + 0.5 * geometry.charge,
                (),
                ((0, 0, 0),),
                (19,),
                0.75 if geometry.charge == 0 else 2,
            )

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    inputs = {
        "model": {"method": "hf", "basis": "aug-cc-pvdz"},
        "states": {
            "F": atom | {"multiplicity": 2, "electronic_state": "ground 2P"},
            "F+": atom | {"multiplicity": 3, "electronic_state": "ground 3P"},
        },
    }
    for allow in (False, True):
        policy = (
            {"quantities": {"ionization_energy_eV": {"use": "checked_calculation"}}}
            if allow
            else {}
        )
        result = runner.run(
            config(
                tmp_path / str(allow),
                gases=["F"],
                requirements={"states": ["ionization_energy_eV"]},
                providers=[{"id": "qc", "operation": "compute.endpoints", "inputs": inputs}],
                data_selection=policy,
            )
        )
        assert result.complete == allow
        assert result.report["providers"][0]["attempts"][0]["status"] == "produced"
        snapshot_path = result.report["providers"][0]["artifacts"]["snapshot"]["path"]
        catalog = EvidenceCatalog.load_paths((result.directory / snapshot_path,))
        assert all(record.status == "imported" for record in catalog.state_records)
        assert all(
            not prop.reviewed_for(quantity)
            for record in catalog.state_records
            for quantity, prop in record.properties.items()
        )


def test_cli_uses_shared_requirement_completion(tmp_path):
    request = config(tmp_path)
    assert main(["run", "--config", str(request.path)]) == 1


def test_always_without_quantities_does_not_import_a_source(tmp_path, monkeypatch):
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("no quantity requires an operation")
    )
    result = runner.run(
        config(tmp_path, requirements={}, providers=[provider("source", when="always")])
    )
    assert result.complete
    assert result.report["providers"] == []
    assert result.report["preparation"] == []


def test_forced_alternative_scope_does_not_expand_an_earlier_missing_provider(
    tmp_path, monkeypatch
):
    local = snapshot(
        tmp_path / "local",
        "state_property",
        {"provider": "local"},
        [
            {
                "species": "F",
                "phase": "gas",
                "property": "ionization_energy_eV",
                "value": 17.4,
                "unit": "eV",
                "definition": "atomic",
                "related_state": "F+@ground",
                "method": "evaluated",
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["ionization_energy_eV"],
            }
        ],
    )
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    inputs = {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            "F": atom | {"multiplicity": 2, "electronic_state": "specified ground term"},
            "F+": atom | {"multiplicity": 3, "electronic_state": "specified ground term"},
        },
    }
    calls = []

    def calculate(job, out):
        calls.append(out.parent.name)
        return operation_result(job, statuses=dict.fromkeys(job.outputs, "not_found"))

    monkeypatch.setattr(runner, "calculate_job", calculate)
    request = config(
        tmp_path,
        gases=["F"],
        supplies=["e"],
        conditions={"collision_energy_eV": 1, "collision_energy_frame": "com"},
        screening={
            "families": ["electron"],
            "processes": ["ionization"],
            "layers": ["state", "energy"],
        },
        limits={"max_atoms": 1, "max_depth": 1},
        requirements={"reactions": ["state_energy_difference_eV"]},
        evidence=[local],
        providers=[
            {"id": name, "operation": "compute.endpoints", "when": when, "inputs": inputs}
            for name, when in (("missing", "missing"), ("forced", "always"))
        ],
    )
    document = yamlio.load(request.raw)
    document["output"]["selection"] = {"verdicts": {"collision_energy_necessary_condition": "pass"}}
    result = runner.run(Config.load(write(request.path, document)))
    assert calls == ["forced"]
    assert not export.read(result.directory)["delivery"]["reaction_ids"]
    assert not result.complete
