"""Required quantities own fallback, persistence and delivery in one workflow."""

from types import SimpleNamespace

import pytest
from workflow_fakes import operation_result

from acquire.snapshot import write as snapshot
from reactgen import export, yamlio
from reactgen.case import RequestedReaction
from reactgen.cli import main
from reactgen.data_requests import DataResult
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
                "evidence_tier": "reviewed" if reviewed else "imported",
                "status": "reviewed" if reviewed else "imported",
                "review_scope": ["mass_amu"] if reviewed else [],
            }
        ],
    )


def test_quantities_must_be_declared(tmp_path):
    path = write(tmp_path / "config.yaml", {"case": {"gases": ["Ar"]}})
    with pytest.raises(ValueError, match="declare requirements"):
        Config.load(path)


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
    assert result.report["generation"]["complete"]
    assert not result.complete
    assert result.report["requirements"]
    assert all(value["status"] != "available" for value in result.report["requirements"].values())
    assert result.report["selection"]["reaction_ids"] == []
    assert result.report["excluded_from_delivery"]
    assert export.read(result.directory / "result")["reactions"]
    assert yamlio.load((result.directory / "needs.yaml").read_bytes())["required_quantities"]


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
    data = yamlio.load((result.directory / "selected/data.yaml").read_bytes())
    assert data["quantities"][0]["value"] == 39.948
    assert (result.directory / "views/1/network.html").is_file()
    assert (result.directory / "views/2/dnt_inputs.yaml").is_file()


def test_missing_acquisition_is_persisted_and_reused(tmp_path, monkeypatch):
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
    second = config(
        tmp_path / "reuse", persist=str(tmp_path / "db"), providers=[provider("unused")]
    )
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("persistent data not reused")
    )
    assert runner.run(second).complete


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
    assert next(iter(result.report["requirements"].values()))["value"] == 39.948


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
            "evidence_tier": "reviewed",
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
    assert all(value["status"] == "available" for value in result.report["requirements"].values())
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
                    "evidence_tier": "reviewed",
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
    values = {value["quantity"]: value for value in result.report["requirements"].values()}
    assert values["ionization_energy_eV"]["status"] == "available"
    assert values["ionization_energy_eV"]["value"] == 17.4
    assert values["electron_affinity_eV"]["status"] != "available"
    assert not result.complete
    assert result.report["completion"]["forced_providers"] == (when == "missing")
    delivered = yamlio.load((result.directory / "selected/data.yaml").read_bytes())
    assert [value["quantity"] for value in delivered["quantities"]] == ["ionization_energy_eV"]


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
    assert next(iter(result.report["requirements"].values()))["status"] != "available"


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
        values.append(next(iter(result.report["requirements"].values()))["value"])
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
    value = next(iter(result.report["requirements"].values()))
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
    document["output"]["selection"] = {"verdicts": {"kinetics": "pass"}}
    result = runner.run(Config.load(write(request.path, document)))
    assert not result.complete
    assert result.report["requirements"]
    assert result.report["selection_pending"]


def test_missing_calculation_input_allows_a_later_database_provider(tmp_path, monkeypatch):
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
                    "evidence_tier": "reviewed",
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
                {"id": "calc", "operation": "compute.endpoints", "inputs": {}},
                {"id": "table", "operation": "acquire", "source": "atoms"},
            ],
        )
    )
    assert result.complete
    assert result.report["preparation"][0]["attempts"][0]["status"] == "needs_input"
    assert [row["id"] for row in result.report["providers"]] == ["table"]
    assert next(iter(result.report["requirements"].values()))["value"] == 15.7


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
                "evidence_tier": "reviewed",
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
    document["output"]["selection"] = {"verdicts": {"energy": "pass"}}
    result = runner.run(Config.load(write(request.path, document)))
    assert calls == ["forced"]
    assert not result.report["selection"]["reaction_ids"]
    assert not result.complete
