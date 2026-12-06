"""Required quantities own fallback, persistence and delivery in one workflow."""

from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import operation_result, state_support

from acquire.snapshot import raw_input
from acquire.snapshot import write as snapshot
from reactgen import export, needs, yamlio
from reactgen.case import Case, RequestedReaction
from reactgen.case_input import analysis_configuration
from reactgen.cli import main
from reactgen.data_requests import DataRequest, DataResult, PreparedJob
from reactgen.delivery import read_delivery
from reactgen.evidence import EvidenceCatalog
from reactgen.records import calculation_record_reference
from reactgen_workflow import runner
from reactgen_workflow.config import Config
from reactgen_workflow.produced_evidence import ProducedEvidence
from reactgen_workflow.work import evaluate


def write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


def test_independent_mass_needs_no_feed_and_round_trips(tmp_path):
    root = Path(__file__).resolve().parents[1]
    path = write(
        tmp_path / "input.yaml",
        {
            "data": {"initial": [str(root / "registry")]},
            "delivery": {
                "quantities": {"targets": {"electron": {"target": "e", "quantity": "mass_amu"}}}
            },
        },
    )
    out, handoff = tmp_path / "run", tmp_path / "model"
    assert main(["check", "--config", str(path)]) == 0
    assert main(["run", "--config", str(path), "--out", str(out)]) == 0
    result = export.read(out)
    assert not result["states"]
    assert not result["reactions"]
    assert not result["metadata"]["supply_state_ids"]
    assert main(["export", str(out), "--out", str(handoff)]) == 0
    received = read_delivery(handoff)
    (mass,) = received["quantities"].values()
    assert mass["request"]["target"] == "e"
    assert mass["unit"] == "amu"
    assert mass["value"] == pytest.approx(0.0005485799090441, rel=1e-12)
    assert not received["supply_state_ids"]


def test_generated_equation_binds_only_a_unique_matching_channel(tmp_path, capsys):
    equation = "Ar + Ar+ -> Ar+ + Ar"
    quantity = "state_energy_difference_eV"
    requests = {
        "ambiguous": {"target": equation, "quantity": quantity},
        "missing": {"target": "2 F -> F2", "quantity": quantity},
        "namespaced": {"target": equation, "quantity": quantity, "process": "ion:electron:vendor"},
        "elastic": {"target": equation, "quantity": quantity, "process": "ion:elastic"},
        "exchange": {
            "target": equation,
            "quantity": quantity,
            "roles": {"partners": ["Ar", "Ar+"]},
        },
    }
    config_path = write(
        tmp_path / "config.yaml",
        {
            "case": {"gases": ["Ar"], "supplies": ["Ar+"]},
            "exploration": {
                "families": ["ion"],
                "processes": ["elastic", "resonant_charge_exchange"],
            },
            "delivery": {"quantities": {"targets": requests}},
        },
    )
    out, handoff = tmp_path / "run", tmp_path / "model"
    assert main(["check", "--config", str(config_path)]) == 0
    assert main(["run", "--config", str(config_path), "--out", str(out)]) == 1
    payload = export.read(out)
    assert "F@ground" not in {row["id"] for row in payload["states"]}
    issues = {row["name"]: row for row in payload["delivery"]["excluded"] if "name" in row}
    assert not issues["missing"]["matching_reaction_ids"]
    assert not issues["namespaced"]["matching_reaction_ids"]
    assert issues["namespaced"]["process"] == "electron:vendor"
    matched = set(issues["ambiguous"]["matching_reaction_ids"])
    assert len(matched) == 2
    requests = [
        payload["quantity_results"][k]["request"] for k in payload["delivery"]["independent_keys"]
    ]
    assert {row["target"] for row in requests} == matched
    assert {row["process"] for row in payload["reactions"] if row["id"] in matched} == {
        "elastic",
        "resonant_charge_exchange",
    }
    assert main(["needs", str(out), "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert all(identifier in text for identifier in matched)
    assert main(["export", str(out), "--out", str(handoff)]) == 1
    received = read_delivery(handoff)
    assert {row["name"]: row for row in received["source_run"]["unresolved_targets"]} == issues


def config(tmp_path, *, requirements=None, providers=(), evidence=(), persist=None, **case):
    physical = {"gases": ["Ar"], "screening": {"families": [], "layers": []}} | case
    document = analysis_configuration(Case.from_document(physical))
    document.setdefault("data", {}).update(
        initial=list(map(str, evidence)),
        operations=[{"for": ["delivery"]} | item for item in providers],
    )
    if persist is not None:
        document["data"]["persist"] = persist
    document["delivery"] = {
        "quantities": {"per_state": ["mass_amu"]} if requirements is None else requirements
    }
    document["output"] = {"directory": "out", "views": [{"kind": "report"}, {"kind": "dnt"}]}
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


def test_gas_only_input_selects_basic_assessments_without_quantity_goals(tmp_path, capsys):
    path = write(tmp_path / "config.yaml", {"case": {"gases": ["Ar"]}})
    assert main(["check", "--config", str(path)]) == 0
    summary = yamlio.load(capsys.readouterr().out)
    assert [stage["layer"] for stage in summary["assessments"]] == [
        "state",
        "thermochemistry",
        "energy",
        "reaction_evidence",
    ]
    assert set(summary["always_checked"]) == {"conservation", "consistency"}
    assert summary["exploration"]["limits"]["max_depth"] == 3
    assert summary["delivery"]["verdicts"]["participant_state_identity"] == "pass"
    assert summary["delivery"]["quantities"] == {"per_state": [], "per_reaction": [], "targets": {}}
    assert summary["output"]["directory"] == str(tmp_path / "result")
    assert not (tmp_path / "result").exists()


def test_check_config_reports_permitted_operations_without_running_them(tmp_path, capsys):
    path = write(
        tmp_path / "config.yaml",
        {
            "case": {"gases": ["F"]},
            "exploration": {"families": []},
            "assessments": [],
            "data": {
                "operations": [
                    {"id": "nist", "operation": "acquire", "source": "asd", "for": ["delivery"]},
                    {
                        "id": "calculate",
                        "operation": "compute.endpoints",
                        "for": ["delivery"],
                        "inputs": {"model": {"method": "hf", "basis": "aug-cc-pvdz"}},
                        "resources": {"threads": 1},
                    },
                ]
            },
            "delivery": {
                "quantities": {
                    "targets": {
                        "ie": {
                            "target": "F",
                            "quantity": "ionization_energy_eV",
                            "related_state": "F+",
                        }
                    }
                }
            },
        },
    )
    assert main(["check", "--config", str(path)]) == 0
    summary = yamlio.load(capsys.readouterr().out)
    nist, calculation = summary["data"]["operations"]
    assert (nist["source"], nist["for"], nist["when"]) == ("asd", ["delivery"], "missing")
    assert (calculation["operation"], calculation["enabled"]) == ("compute.endpoints", True)
    assert calculation["inputs"]["model"] == {"method": "hf", "basis": "aug-cc-pvdz"}
    assert calculation["resources"]["threads"] == 1
    assert summary["delivery"]["quantities"]["targets"]["ie"]["quantity"] == "ionization_energy_eV"
    assert list(tmp_path.iterdir()) == [path]
    write(path, {"case": {"gases": ["F"]}, "assessments": []})
    assert main(["check", "--config", str(path)]) == 2
    assert "basic reaction delivery" in capsys.readouterr().err


def test_check_shows_selected_calculation_and_named_reference_without_running(tmp_path, capsys):
    path = Path(__file__).resolve().parents[1] / "cases" / "ar" / "energy_methods.yaml"
    assert main(["check", "--config", str(path)]) == 0
    settings = yamlio.load(capsys.readouterr().out)
    method = next(stage for stage in settings["assessments"] if stage["layer"] == "energy")[
        "methods"
    ][0]
    (source,) = settings["data"]["operations"]
    assert method["reference"] == {"acquire": source["id"]}
    assert source["inputs"]["species"] == [{"id": "Ar", "query": "C7440371"}]
    assert source["access"] == "explicit_public_query"
    assert source["always_for_methods"][0]["quantity"] == method["quantity"]
    assert method["calculation"]["operation"] == "endpoints"
    assert method["judge_by"] == "calculation"
    assert settings["data"]["selection"] == {
        "quantities": {"ionization_energy_eV": {"mode": "prefer", "methods": ["evaluated"]}}
    }
    assert main(["analyze", "--input", str(path), "--out", str(tmp_path / "out")]) == 2
    assert "run --config" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_reaction_exceptions_share_states_and_resolve_models_independently_of_order(tmp_path):
    equations = ("H2 -> 2 H", "O2 -> 2 O")
    quantities = ["delta_h_standard_eV", "delta_g_eV"]
    default = {
        "quantity": quantities,
        "reference": {"local": True},
        "calculation": {"operation": "thermal"},
        "judge_by": "either",
    }
    exception = {
        "quantity": quantities,
        "target": equations[1],
        "calculation": {"inputs": {"model": {"method": "mp2"}}, "resources": {"threads": 2}},
        "judge_by": "calculation",
    }
    model = {"method": "hf", "basis": "cc-pvdz"}
    state = {"symmetry_number": 2, "electronic_degeneracy": 1, "multiplicity": 1}
    states = write(tmp_path / "states.yaml", {"H2": state})
    for rules in ([default, exception], [exception, default]):
        document = {
            "case": {
                "gases": ["H2", "O2"],
                "thermochemical_reference": {"temperature_K": 500, "standard_pressure_Pa": 100000},
                "explicit_reactions": [
                    {"equation": eq, "process": "dissociation"} for eq in equations
                ],
            },
            "exploration": {
                "families": ["neutral"],
                "processes": ["dissociation"],
                "limits": {"max_depth": 1, "max_atoms": 2},
            },
            "calculations": {
                "states": states.name,
                "thermal": {"inputs": {"model": model}, "resources": {"threads": 1}},
            },
            "assessments": [
                {"layer": "state"},
                {"layer": "thermochemistry", "methods": rules},
                {"layer": "energy"},
            ],
            "data": {
                "operations": [
                    {"id": "state_endpoints", "for": ["delivery"], "operation": "compute.endpoints"}
                ]
            },
        }
        loaded = Config.load(write(tmp_path / "c.yaml", document))
        common, specific = (RequestedReaction(eq, "dissociation").candidate.id for eq in equations)
        effective = evaluate(loaded, EvidenceCatalog())
        assert loaded.input_files[states] == states.read_bytes()
        endpoints, *providers = loaded.providers
        assert list(endpoints.inputs["states"].values()) == [{"multiplicity": 1}]
        for op in providers:
            assert list(op.inputs["states"].values()) == [state]
            requests = list(effective.method_requests[op.method].values())
            targets = {request.target for request in requests}
            if op.method.target:
                assert targets == {specific}
            else:
                assert common in targets
                assert specific not in targets
            policy = loaded.case.data_selection.for_request(requests[0])
            assert policy.judge_by == ("calculation" if op.method.target else "either")
            assert op.inputs["model"] == {
                "method": "mp2" if op.method.target else "hf",
                "basis": "cc-pvdz",
            }
            assert op.resources["threads"] == (2 if op.method.target else 1)


def test_shared_calculations_reject_duplicate_or_unconsumed_state_inputs(tmp_path):
    rule = {
        "quantity": "ionization_energy_eV",
        "calculation": {"operation": "endpoints", "inputs": {"states": {"Ar": {}}}},
    }
    document = {
        "case": {"gases": ["Ar"]},
        "calculations": {"states": {"Ar": {"multiplicity": 1}}},
        "assessments": [{"layer": "state"}, {"layer": "energy", "methods": [rule]}],
    }
    with pytest.raises(ValueError, match="once in calculations.states"):
        Config.load(write(tmp_path / "invalid.yaml", document))
    del rule["calculation"]["inputs"]
    document["assessments"][1]["methods"].append(dict(rule))
    with pytest.raises(ValueError, match="overlapping method rules"):
        Config.load(write(tmp_path / "invalid.yaml", document))
    document["assessments"][1]["methods"] = [
        {"quantity": rule["quantity"], "reference": {"local": True}}
    ]
    with pytest.raises(ValueError, match="no enabled calculation"):
        Config.load(write(tmp_path / "invalid.yaml", document))


def test_thermal_parent_supplies_its_geometry_and_rejects_unused_engine_settings(tmp_path):
    common = {"inputs": {"endpoint_stage": "baseline"}}
    statistics = {"symmetry_number": 1, "electronic_degeneracy": 1}
    method = {
        "quantity": "delta_g_eV",
        "calculation": {"operation": "thermal", "inputs": {"endpoint_report": "parent.json"}},
    }
    document = {
        "case": {"gases": ["Ar"]},
        "calculations": {"thermal": common, "states": {"Ar": statistics | {"multiplicity": 1}}},
        "assessments": [
            {"layer": "state"},
            {"layer": "thermochemistry", "methods": [method]},
            {"layer": "energy"},
        ],
    }
    path = tmp_path / "config.yaml"
    (operation,) = Config.load(write(path, document)).providers
    assert operation.inputs == {
        "endpoint_stage": "baseline",
        "endpoint_report": str(tmp_path / "parent.json"),
        "states": {"Ar@ground": statistics},
    }
    for default, error in (
        ({"inputs": {"model": {"method": "hf"}}}, "archive supplies its own model"),
        ({"resources": {"threads": 1}}, "does not use engine resources"),
    ):
        document["calculations"]["thermal"] = default
        with pytest.raises(ValueError, match=error):
            Config.load(write(path, document))


def test_explicit_standard_enthalpy_without_temperature_survives_saved_run(tmp_path, capsys):
    config = yamlio.load(Path("cases/h2_thermochemistry/methods.yaml").read_bytes())
    config.pop("calculations", None)
    del config["case"]["thermochemical_reference"]
    method = {"quantity": "delta_h_standard_eV", "reference": {"local": True}}
    config["assessments"] = {
        "configure": {"thermochemistry": {"methods": [method]}},
        "append": [{"layer": "cross_section"}],
    }
    config["delivery"] = {"quantities": {"per_reaction": [method["quantity"]]}}
    config["data"]["initial"] = [str(Path("registry").resolve())]
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    assert main(["check", "--config", str(path), "--show-assessments"]) == 0
    preview = yamlio.load(capsys.readouterr().out)
    choices = preview["reaction_verdict_options"]
    assert list(choices) == [
        "state",
        "conservation",
        "consistency",
        "thermochemistry",
        "energy",
        "reaction_evidence",
        "cross_section",
    ]
    assert choices["conservation"] == [{"proposition": "element_charge_conservation"}]
    claims = {row["proposition"]: row["quantity"] for row in choices["thermochemistry"]}
    assert claims["standard_reaction_enthalpy_availability"] == method["quantity"]
    assert "standard_reaction_gibbs_availability" not in claims
    out = tmp_path / "run"
    assert main(["run", "--config", str(path), "--out", str(out)]) == 1
    saved = export.read(out)
    (reaction,) = saved["reactions"]
    assert reaction["assessments"]["standard_enthalpy"]["verdict"] == "unknown"
    assert "standard_gibbs" not in reaction["assessments"]
    value = next(
        row for row in saved["quantity_results"].values() if row["quantity"] == method["quantity"]
    )
    assert value["method_results"]["reference"]["status"] == "needs_input"
    for delivery, suggestion in (
        ({"verdicts": {method["quantity"]: "pass"}}, "standard_reaction_enthalpy_availability"),
        ({"verdicts": {"standard_reaction_gibbs_availability": "pass"}}, "temperature_K"),
        ({"verdicts": {"rate_coefficient_availability": "pass"}}, "Enable the 'rate_coefficient'"),
        (
            {"quantities": {"per_reaction": ["standard_reaction_enthalpy_availability"]}},
            method["quantity"],
        ),
    ):
        config["delivery"] = delivery
        path.write_text(yamlio.dump(config), encoding="utf-8")
        assert main(["check", "--config", str(path)]) == 2
        assert suggestion in capsys.readouterr().err


@pytest.mark.parametrize(
    ("method", "error"),
    [
        ({"reference": {"local": True}, "judge_by": "calculation"}, "judge_by"),
        ({"reference": {"acquire": "webbook"}}, "CAS"),
        ({"reference": {"local": True, "providers": []}}, "reference.providers"),
        ({"reference": {"local": True, "providers": ["ATcT", "atct"]}}, "distinct"),
        ({"reference": {"acquire": "atoms", "providers": ["atct"]}}, "local: true"),
        ({"reference": {"acquire": "undeclared"}}, "enabled acquisition"),
        (
            {
                "target": "Ar",
                "reference": {"acquire": "neon"},
            },
            "must include Ar",
        ),
        ({"reference": {"acquire": "cccbdb"}}, "does not supply"),
        ({"calculation": {"operation": "thermal"}}, "does not produce"),
    ],
)
def test_method_rule_rejects_impossible_operations_before_run(tmp_path, capsys, method, error):
    name = method.get("reference", {}).get("acquire")
    operations = []
    if name in {"webbook", "cccbdb", "atoms", "neon"}:
        operations.append(
            {
                "id": name,
                "operation": "acquire",
                "source": "webbook" if name == "neon" else name,
                **({"inputs": {"queries": {"Ne": "C7440019"}}} if name == "neon" else {}),
            }
        )
    config_path = write(
        tmp_path / "config.yaml",
        {
            "case": {"gases": ["Ar"]},
            "data": {"operations": operations},
            "assessments": [
                {"layer": "state"},
                {"layer": "energy", "methods": [{"quantity": "ionization_energy_eV"} | method]},
            ],
        },
    )
    assert main(["check", "--config", str(config_path)]) == 2
    err = capsys.readouterr().err
    assert error in err
    assert ("data.operations[0]" if error == "CAS" else "assessments[1].methods[0]") in err


def test_method_rules_preserve_the_declared_reference_policy(tmp_path, capsys):
    path = Path(__file__).resolve().parents[1] / "cases" / "ar" / "energy_methods.yaml"
    document = yamlio.load(path.read_bytes())
    quantity = document["assessments"][1]["methods"][0]["quantity"]
    document["data"].pop("initial")
    document["data"]["selection"] = {"targets": {"Ar": {quantity: {"methods": ["evaluated"]}}}}
    trial = write(tmp_path / "input.yaml", document)
    assert main(["check", "--config", str(trial)]) == 0
    shown = yamlio.load(capsys.readouterr().out)
    assert shown["data"]["selection"]["targets"]["Ar"][quantity]["methods"] == ["evaluated"]
    policy = Config.load(trial).case.data_selection.for_request(
        DataRequest("Ar@ground", quantity, "Ar+@ground")
    )
    # The physical case binds input aliases during analysis.
    assert policy.judge_by == "calculation"
    document["data"]["selection"]["targets"]["Ar"][quantity] = {
        "judge_by": "calculation",
        "calculation_records": ["foreign"],
    }
    trial = write(trial, document)
    assert main(["check", "--config", str(trial)]) == 2
    assert "under assessments" in capsys.readouterr().err


def test_duplicate_acquisition_configuration_can_share_one_operation(tmp_path, capsys):
    pubchem = {"operation": "acquire", "source": "pubchem"}
    operations = [
        pubchem | {"id": "structures", "for": ["state"]},
        pubchem | {"id": "same_lookup", "for": ["delivery"]},
    ]
    document = {"case": {"gases": ["Ar"]}, "data": {"operations": operations}}
    path = write(tmp_path / "input.yaml", document)
    assert main(["check", "--config", str(path)]) == 2
    assert "duplicates acquisition structures" in capsys.readouterr().err
    operations.pop()
    operations[0]["for"].append("delivery")
    write(path, document)
    assert main(["check", "--config", str(path)]) == 0


def test_argon_example_delivers_secondary_ion_collisions_on_physical_criteria():
    example = Config.load(Path(__file__).resolve().parents[1] / "config.yaml")
    work = evaluate(example, EvidenceCatalog.load_paths(example.evidence))
    assert "Ar+@ground" not in work.analysis.metadata["supply_state_ids"]
    candidates = work.analysis.candidates.reactions.values()
    assert any(branch.family == "ion" and branch.depth == 3 for branch in candidates)
    delivered = work.delivery.reactions
    ionization = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    assert ionization.candidate.id in {row["id"] for row in delivered}
    assert {"elastic", "resonant_charge_exchange"} <= {
        row["process"] for row in delivered if row["family"] == "ion"
    }
    for row in delivered:
        assert all(
            row["assessments"][layer]["verdict"] == "pass"
            for layer in ("conservation", "consistency", "energy")
        )
    assert {"rate_coefficient", "cross_section"}.isdisjoint(
        result.request.quantity for result in work.analysis.quantity_results.values()
    )


def test_numerical_matching_does_not_run_inside_physical_data_preparation(tmp_path, monkeypatch):
    # Even a future adapter advertising a coefficient must not feed its whole
    # snapshot back into candidate generation or physical energy judgments.
    monkeypatch.setattr("reactgen_workflow.work.acquisition_supports", lambda *_args: True)
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_args: pytest.fail("numerical matching is a later step")
    )
    case = {
        "evidence": [state_support(tmp_path / "states", "Ar@ground")],
        "supplies": ["e"],
        "screening": {
            "families": ["electron"],
            "processes": ["elastic"],
            "layers": ["state", "energy"],
        },
    }
    baseline = runner.run(config(tmp_path / "baseline", requirements={}, **case))
    requested = runner.run(
        config(
            tmp_path / "requested",
            requirements={"per_reaction": ["rate_coefficient"]},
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
    assert requested.report["preparation"] == []
    assert requested.report["operation_activity"][0]["matched_requests"] == 0
    assert any(
        q["request"]["quantity"] == "rate_coefficient" and q["status"] != "available"
        for q in required_run_quantities(requested).values()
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
            screening={
                "families": ["neutral"],
                "processes": ["dissociation"],
                "layers": ["state", "energy"],
            },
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
        requirements={"per_reaction": ["rate_coefficient"]},
        supplies=["e"],
        screening={
            "families": ["electron"],
            "processes": ["elastic"],
            "layers": ["state", "energy", "rate_coefficient"],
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
    saved = export.read(result.directory / "candidates", verify_views=True)
    assert saved["states"]
    (mass_result,) = required_run_quantities(result).values()
    assert mass_result["value"] == 39.948
    assert (result.directory / "figures/index.html").is_file()
    assert (result.directory / "delivered/dnt/dnt_inputs.yaml").is_file()


def test_general_source_outside_its_domain_leaves_only_the_scientific_need(tmp_path, monkeypatch):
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
    saved = yamlio.load((result.directory / "run.yaml").read_bytes())
    assert saved["preparation"] == []
    (activity,) = saved["operation_activity"]
    assert activity["id"] == "atomic_source"
    assert activity["status"] == "no_matching_request"
    assert activity["blocked"] == activity["matched_requests"] == activity["jobs"] == 0
    (quantity,) = required_run_quantities(result).values()
    assert quantity["request"]["quantity"] == "mass_amu"
    assert quantity["status"] != "available"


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


def test_source_restricted_to_another_isomer_does_not_query_or_block(tmp_path, monkeypatch):
    from reactgen.structure import physical_state_id

    pytest.importorskip("rdkit.Chem")
    monkeypatch.setattr(
        runner, "acquire_job", lambda *_: pytest.fail("a different isomer was requested")
    )
    request = config(
        tmp_path,
        gases=["C2H6O"],
        structures={"H6C2O@ground": "CCO"},
        providers=[
            provider("ether")
            | {"inputs": {"species": [{"id": "C2H6O", "structure": "smiles:COC"}]}}
        ],
    )
    result = runner.run(request)
    (record,) = required_run_quantities(result).values()
    assert record["request"]["target"] == physical_state_id("H6C2O@ground;structure=smiles:CCO")
    assert record["status"] != "available"
    assert not result.complete
    assert result.report["operation_activity"][0]["status"] == "no_matching_request"
    assert result.report["preparation"] == []


@pytest.mark.parametrize(
    ("measured", "when"), [(True, "always"), (False, "always"), (True, "missing")]
)
def test_general_calculation_outside_its_model_domain_does_not_require_execution(
    tmp_path, monkeypatch, capsys, measured, when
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
    providers = [
        {"id": "model", "operation": "compute.electronic", "when": when, "inputs": {}},
        {"id": "measurement", "operation": "acquire", "source": "asd"},
    ]
    if when == "missing":
        # A value found before the model is reached cannot expand its physical domain.
        providers.reverse()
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
        providers=providers,
    )
    assert main(["run", "--config", str(request.path)]) == (0 if measured else 1)
    capsys.readouterr()
    report = yamlio.load((request.output / "run.yaml").read_bytes())
    assert report["completion"]["forced_providers"]
    assert [row["id"] for row in report["providers"]] == ["measurement"]
    assert report["preparation"] == []
    model = next(entry for entry in report["operation_activity"] if entry["id"] == "model")
    assert model["matched_requests"] == model["blocked"] == 0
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
    reuse = runner.run(direct)
    assert reuse.complete
    (entry,) = reuse.report["operation_activity"]
    assert (entry["status"], entry["jobs"], entry["already_available"]) == (
        "already_available",
        0,
        1,
    )
    assert [op["status"] for op in result.report["operation_activity"]] == [
        "attempted",
        "attempted",
    ]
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
            providers=[
                {
                    "id": "table",
                    "operation": "acquire",
                    "source": "webbook",
                    "inputs": {"queries": {"Ar": "C7440371"}},
                }
            ],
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
        evidence=[state_support(tmp_path / "states", "H2@ground", "H@ground")],
        reactions=[{"equation": reaction.equation, "process": reaction.process}],
        screening={
            "families": ["neutral"],
            "processes": ["dissociation"],
            "layers": ["state", "energy"],
        },
        providers=[
            {
                "id": "calc",
                "operation": "compute.thermal",
                "inputs": {
                    "states": {
                        "H2": {"electronic_state": "X", "multiplicity": 1},
                        "H": {"electronic_state": "2S", "multiplicity": 2},
                    }
                },
            }
        ],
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


def test_requested_energy_from_mixed_record_keeps_cross_section_in_original(tmp_path):
    reaction = RequestedReaction("e + H2 -> e + 2 H", "dissociation")
    request = DataRequest(reaction.candidate.id, "state_energy_difference_eV")
    job = PreparedJob("compute.endpoints", {}, (request,), (request.key,))
    curve = b"x,y\n10,1e-21\n20,2e-21\n"
    record = {
        "reaction": reaction.equation,
        "type": reaction.process,
        "kind": "cross_section",
        "form": "table",
        "asset": {"path": "curve.csv", "sha256": sha256(curve).hexdigest()},
        "unit": "m2",
        "independent_variable": "electron_energy",
        "parameter_units": {"x": "eV"},
        "energy_properties": {
            "delta_e_eV": {"value": 4.5, "unit": "eV", "definition": "products_minus_reactants"}
        },
    }
    raw = snapshot(tmp_path / "job", "calculated", {"provider": "fixture"}, [record])
    raw.with_name("curve.csv").write_bytes(curve)
    (original,) = EvidenceCatalog.load_paths((raw,)).reaction_records
    assert original.datasets[0].asset.read_bytes() == curve
    digest = sha256(raw.read_bytes()).hexdigest()
    evidence = ProducedEvidence(tmp_path)
    assert evidence.add(operation_result(job, {"snapshot": raw}), digest, bind_calculation=True)
    supplement = write(tmp_path / "evidence-supplement.yaml", evidence.document())
    (selected,) = EvidenceCatalog.load_paths((supplement,)).reaction_records
    assert set(selected.energy_properties) == {"delta_e_eV"}
    assert not selected.datasets
    assert evidence.calculation_records()[request.key] == (
        request,
        (calculation_record_reference(selected),),
    )
    assert sha256(raw.read_bytes()).hexdigest() == digest


def test_forced_provider_and_source_selection_are_independent(tmp_path, monkeypatch, capsys):
    local = mass(tmp_path / "local", "old", value=40)
    calls = []

    def acquire(job, out):
        calls.append(1)
        return operation_result(job, {"snapshot": mass(out, "preferred")})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    request = config(
        tmp_path,
        evidence=[local],
        providers=[provider("new", when="always")],
        data_selection={"targets": {"Ar": {"mass_amu": {"providers": ["preferred", "old"]}}}},
    )
    assert main(["check", "--config", str(request.path), "--show-sources"]) == 0
    inventory = yamlio.load(capsys.readouterr().out)["data"]["source_inventory"]
    assert inventory == {"initial_providers": ["old"], "unobserved_provider_filters": ["preferred"]}
    assert not calls
    result = runner.run(request)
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
        requirements={"per_state": ["ionization_energy_eV", "polarizability_A3"]},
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


@pytest.mark.parametrize(
    ("operation", "field"),
    [
        (
            {"operation": "acquire", "source": "asd", "inputs": {"misspelled_option": True}},
            "misspelled_option",
        ),
        ({"operation": "compute.endpoints", "resources": {"threads": -1}}, "threads"),
        ({"operation": "acquire", "source": "cccbdb", "inputs": {"page": "absent.html"}}, "page"),
    ],
)
def test_invalid_operation_without_requests_fails_before_creating_run(
    tmp_path, capsys, operation, field
):
    path = write(
        tmp_path / "config.yaml",
        {
            "case": {"gases": ["Ar"]},
            "exploration": {"families": []},
            "assessments": [],
            "data": {"operations": [{"id": "unused", "for": ["delivery"]} | operation]},
        },
    )
    out = tmp_path / "run"
    assert main(["run", "--config", str(path), "--out", str(out)]) == 2
    error = capsys.readouterr().err
    assert "data.operations[0]" in error
    assert field in error
    assert not out.exists()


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
    with pytest.raises(ValueError, match="delivery.quantities"):
        config(
            tmp_path,
            providers=[
                {"id": "duplicate", "operation": "compute.endpoints", "inputs": {"quantities": []}}
            ],
        )
    with pytest.raises(ValueError, match=r"delivery\.quantities\.targets\.mass\.conditions"):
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
        {"case": "case.yaml", "output": {"directory": "out"}, "delivery": {"quantities": {}}},
    )
    request = Config.load(path)
    original = path.read_bytes()
    source = case.read_bytes()
    path.write_text("changed", encoding="utf-8")
    case.write_text("changed", encoding="utf-8")
    result = runner.run(request)
    assert (result.directory / "inputs/config.yaml").read_bytes() == original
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
                "layers": ["state", "energy", "collision"],
            },
            limits={"max_depth": 1, "max_atoms": 2},
        )
    )
    value = next(iter(required_run_quantities(result).values()))
    assert value["target"] != reaction.candidate.id
    assert value["status"] == "available"
    assert value["value"] == 7
    saved = export.read(result.directory / "candidates")
    bound = RequestedReaction(**saved["input"]["reactions"][0]).candidate
    assert value["target"] == bound.id


def test_required_values_are_not_hidden_by_selection_of_only_successes(tmp_path):
    request = config(
        tmp_path,
        requirements={"per_reaction": ["rate_coefficient"]},
        supplies=["e"],
        screening={
            "families": ["electron"],
            "processes": ["elastic"],
            "layers": ["state", "energy", "rate_coefficient"],
        },
    )
    document = yamlio.load(request.raw)
    document["delivery"]["verdicts"] = {"rate_coefficient_availability": "pass"}
    result = runner.run(Config.load(write(request.path, document)))
    assert not result.complete
    assert required_run_quantities(result)
    assert export.read(result.directory)["delivery"]["selection_pending"]


def test_calculation_preparation_is_visible_separately_from_scientific_data(tmp_path, capsys):
    result = runner.run(
        config(
            tmp_path,
            gases=["F"],
            evidence=[Path("registry").resolve()],
            data_selection={
                "quantities": {"ionization_energy_eV": {"mode": "only", "methods": ["calculated"]}}
            },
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
    expected = needs.build(artifact.payload, detail=True, run=artifact.run)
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
    canonical = result.directory / "candidates"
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
                requirements={"per_state": ["ionization_energy_eV"]},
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
            "layers": ["state", "energy", "collision"],
        },
        limits={"max_atoms": 1, "max_depth": 1},
        requirements={
            "targets": {
                "ie": {"target": "F", "related_state": "F+", "quantity": "ionization_energy_eV"}
            }
        },
        evidence=[local],
        providers=[
            {"id": name, "operation": "compute.endpoints", "when": when, "inputs": inputs}
            for name, when in (("missing", "missing"), ("forced", "always"))
        ],
    )
    document = yamlio.load(request.raw)
    document["delivery"]["verdicts"] = {"collision_energy_necessary_condition": "pass"}
    result = runner.run(Config.load(write(request.path, document)))
    assert calls == ["forced"]
    assert not export.read(result.directory)["delivery"]["reaction_ids"]
    assert not result.complete
