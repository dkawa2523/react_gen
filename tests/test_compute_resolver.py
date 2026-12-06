"""Requested quantities, physical inputs and calculation artifacts stay aligned."""

import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
from quantity_helpers import record_for_use, required_run_quantities

from reactgen import yamlio
from reactgen.calculation_checks import check_calculation
from reactgen.calculation_originals import archived_document
from reactgen.case import RequestedReaction
from reactgen.chemistry import state_id
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataAttempt,
    DataRequest,
    DataResult,
)
from reactgen.evidence import EvidenceCatalog
from reactgen.scientific_assets import calculation_assets, verified_asset
from reactgen.stationary_models import zero_point_eV
from reactgen_compute import electronic, endpoints, operations, path, resolver, seeds, states
from reactgen_compute.archive import asset_reference, read_endpoint_report
from reactgen_compute.psi4 import BackendError, StationaryPoint

pytestmark = pytest.mark.usefixtures("engine_producer")


@pytest.mark.parametrize(
    ("operation", "inputs", "resources", "reason"),
    [
        ("endpoints", {"wrong_model": "hf"}, {}, "wrong_model"),
        ("endpoints", {"model": {"method": "hf", "bases": "cc-pvdz"}}, {}, "bases"),
        ("endpoints", {"states": {"H": {"geometry": [[1, 2]]}}}, {}, "coordinates"),
        ("endpoints", {"atomic_references": [{"state": "H", "unt": "eV"}]}, {}, "unt"),
        ("thermal", {}, {"threads": -1}, "threads"),
        ("thermal", {"endpoint_report": "parent.yaml"}, {"threads": 2}, "engine resources"),
        ("thermal", {"states": {"H": {"symmetry_number": 0}}}, {}, "symmetry_number"),
        ("levels", {"endpoint_report": "   "}, {}, "endpoint_report"),
        ("levels", {"mode_resolution_cm": -1}, {}, "mode_resolution_cm"),
        ("barrier", {"paths": {"R": {"irc_points": 1}}}, {}, "irc_points"),
        (
            "electronic",
            {"state_model": "lowest_triplet", "bond_step_angstrom": 0.1},
            {},
            "bond_step",
        ),
    ],
)
def test_invalid_calculation_settings_rejected_without_selected_requests(
    tmp_path, operation, inputs, resources, reason
):
    bound = resolver.bind_inputs(operation, inputs, tmp_path)
    with pytest.raises(ValueError, match=reason):
        resolver.prepare_jobs(operation, (), bound, resources)


def test_declarations_can_be_incomplete_until_the_requested_target_is_known():
    cases = [
        ("endpoints", {"model": {"method": "hf"}, "states": {"F": {"multiplicity": 2}}}, {}),
        ("thermal", {}, {"threads": 2}),
        ("thermal", {"endpoint_report": "not-opened.yaml"}, {}),
        ("levels", {"endpoint_report": "not-opened.yaml"}, {}),
    ]
    for operation, inputs, resources in cases:
        assert resolver.prepare_jobs(operation, (), inputs, resources) == ((), ())


@pytest.mark.parametrize("memory", ["250 MiB", "262144 kB", ".6 GiB", "600 mb"])
def test_engine_resources_use_psi4_memory_units_and_minimum(memory):
    assert operations.validated_resources("endpoints", {"memory": memory})["memory"] == memory


@pytest.mark.parametrize("memory", ["250 MB", "249 MiB", "0 GiB", "-3 GiB", "1e5 gb", "garbage"])
def test_invalid_engine_memory_is_rejected_before_any_calculation(memory):
    with pytest.raises(ValueError, match="memory"):
        resolver.prepare_jobs("endpoints", (), {}, {"memory": memory})


def _only_artifact(result: DataResult, name: str) -> Path:
    (path,) = [path for path in result.artifacts.values() if path.name == name]
    return path


def test_reference_endpoint_producer_does_not_claim_a_full_internal_difference():
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    reference = DataRequest(reaction.candidate.id, "state_energy_difference_eV")
    internal = replace(reference, definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
    assert resolver.supports("endpoints", reference)
    assert not resolver.supports("endpoints", internal)
    jobs, blocked = resolver.prepare_jobs("endpoints", (internal,), {})
    assert jobs == ()
    assert [(attempt.request, attempt.status) for attempt in blocked] == [
        (internal, "not_supported")
    ]


@pytest.mark.parametrize(
    ("target", "status"),
    [
        ("O2@a1Delta", "not_supported"),
        ("Ne@ground;phase=solid", "not_supported"),
        ("Ne@ground;phase=unknown", "identity_unresolved"),
        ("O2@electronic", "identity_unresolved"),
    ],
)
def test_endpoint_model_domain_is_separate_from_missing_target_identity(target, status):
    request = DataRequest(target, "ionization_energy_eV")
    assert resolver.applicable_request("endpoints", request, {}, {}) == (status != "not_supported")
    jobs, blocked = resolver.prepare_jobs("endpoints", (request,), {})
    assert jobs == ()
    assert [(attempt.request, attempt.status) for attempt in blocked] == [(request, status)]


@pytest.mark.parametrize(
    ("target", "related", "definition", "status", "reason"),
    [
        ("Ar@2P", "Ar", None, "not_supported", "neutral gas molecular states"),
        ("CO@a3Pi", "CO", "vertical", "not_supported", "adiabatic 0 K"),
        ("CO@a3Pi", None, None, "identity_unresolved", "ground reference"),
        ("CO@a3Pi", "CO", None, "needs_input", "state_model"),
    ],
)
def test_general_term_gap_domain_and_explicit_preparation(
    target, related, definition, status, reason
):
    request = DataRequest(target, "excitation_energy_eV", related, definition)
    assert resolver.applicable_request("electronic", request, {}, {}) == (status != "not_supported")
    jobs, (attempt,) = resolver.prepare_jobs("electronic", (request,), {})
    assert not jobs
    assert attempt.status == status
    assert reason in attempt.reason


def _atom_inputs():
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    return {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            "F": atom | {"multiplicity": 2, "electronic_state": "ground 2P"},
            "F+": atom | {"multiplicity": 3, "electronic_state": "ground 3P"},
        },
    }


def _fake_backend(monkeypatch, *, fail_molecule=False, failed_charge=None):
    calls = []

    class Backend:
        engine = SimpleNamespace(__version__="fixture")

        def __init__(self, _model, **_resources):
            pass

        def options(self, _geometry):
            return {}

        def minimum(self, geometry, log):
            calls.append(geometry)
            log.write_text("original native output", encoding="utf-8")
            molecule = len(geometry.atoms) == 2
            if geometry.charge == failed_charge:
                raise BackendError("the selected atomic charge did not converge")
            if molecule and fail_molecule:
                raise BackendError("molecular endpoint did not converge")
            if geometry.atoms == ("F",):
                energy = -100 + geometry.charge * 0.5
                masses = (19,)
            else:
                energy = -1.17 if molecule else -0.5
                masses = (1.0,) * len(geometry.atoms)
            spin = (geometry.multiplicity - 1) / 2
            return StationaryPoint(
                energy,
                (4000.0,) if molecule else (),
                geometry.coordinates,
                masses,
                spin * (spin + 1),
            )

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    monkeypatch.setattr(electronic, "Psi4", Backend)
    # Native graph validation is covered by the state tests; these tests exercise request binding.
    monkeypatch.setattr(states, "match_geometry", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(endpoints, "match_geometry", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(electronic, "match_geometry", lambda *_args, **_kwargs: None)
    return calls


def _hydrogen_inputs():
    return {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            "H": {
                "atoms": ["H"],
                "geometry": [[0, 0, 0]],
                "units": "bohr",
                "multiplicity": 2,
                "electronic_state": "ground 2S",
                "symmetry_number": 1,
                "electronic_degeneracy": 2,
            },
            "H2": {
                "atoms": ["H", "H"],
                "geometry": [[0, 0, 0], [1.4, 0, 0]],
                "units": "bohr",
                "multiplicity": 1,
                "electronic_state": "X 1Sigma",
                "symmetry_number": 2,
                "electronic_degeneracy": 1,
            },
        },
    }


def test_required_thermal_calculation_runs_alongside_nasa_and_cannot_reuse_an_old_job(
    tmp_path, monkeypatch, capsys
):
    from reactgen import export, needs
    from reactgen.cli import main
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    root = Path(__file__).resolve().parents[1]
    config = yamlio.load((root / "cases/h2_thermochemistry/config.yaml").read_bytes())
    quantity = "delta_h_standard_eV"
    rule = {
        "quantity": quantity,
        "reference": {"local": True},
        "calculation": {"operation": "thermal", "inputs": _hydrogen_inputs()},
        "judge_by": "either",
    }
    gibbs_rule = {
        "quantity": "delta_g_eV",
        "calculation": {"operation": "thermal", "inputs": _hydrogen_inputs()},
    }
    config["data"] = {"initial": [str(root / "registry")]}
    config["assessments"] = [
        {"layer": "state"},
        {"layer": "thermochemistry", "methods": [rule, gibbs_rule]},
        {"layer": "energy"},
    ]
    config["delivery"] = {"quantities": {"per_reaction": [quantity]}}
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    calls = _fake_backend(monkeypatch)
    first = run(Config.load(path, out=tmp_path / "first"))
    assert first.complete
    assert len(calls) == 2
    method, gibbs_method = first.report["assessment_methods"]
    (shared_job,) = first.report["providers"]
    assert shared_job["provider_requests"] == {
        row["calculation_provider"]: row["request_keys"] for row in (method, gibbs_method)
    }
    (key,) = method["request_keys"]
    (gibbs_key,) = gibbs_method["request_keys"]
    quantities = export.read(first.directory)["quantity_results"]
    assert quantities[gibbs_key]["selected_method"] == "calculation"
    assert quantities[gibbs_key]["selected_record_refs"]
    value = quantities[key]
    reference, calculation = (
        value["method_results"][name] for name in ("reference", "calculation")
    )
    assert reference["status"] == calculation["status"] == "available"
    assert reference["operation"] == "NASA7_standard_enthalpy_difference"
    assert calculation["value"] != reference["value"]
    assert calculation["selected_record_refs"] == value["selection_policy"]["calculation_records"]
    assert value["selected_method"] == "reference"

    # A checked result in the initial catalog cannot stand in for the new
    # model that was explicitly requested and failed to converge.
    config["data"]["initial"].append(
        str(first.directory / first.report["artifacts"]["supplement"]["path"])
    )
    rule["calculation"]["inputs"]["model"]["basis"] = "different"
    rule["judge_by"] = "calculation"
    gibbs_rule.update(reference={"local": True}, judge_by="reference")
    path.write_text(yamlio.dump(config), encoding="utf-8")
    failed_calls = _fake_backend(monkeypatch, fail_molecule=True)
    failed = run(Config.load(path, out=tmp_path / "failed"))
    assert len(failed_calls) == 4
    assert len(failed.report["providers"]) == 2
    assert not failed.report["completion"]["forced_providers"]
    failed_payload = export.read(failed.directory)
    outcome = failed_payload["quantity_results"][key]
    assert outcome["selection_policy"]["calculation_records"] == []
    assert outcome["method_results"]["reference"]["status"] == "available"
    assert outcome["status"] != "available"
    assert outcome["selected_method"] is None
    assert failed_payload["quantity_results"][gibbs_key]["selected_method"] == "reference"
    capsys.readouterr()
    assert main(["needs", str(failed.directory)]) == 0
    diagnostic = yamlio.load(capsys.readouterr().out)
    issues = diagnostic["run"]["operation_issues"]
    assert {issue["request"]["quantity"] for issue in issues} == {quantity, "delta_g_eV"}
    assert all(issue["status"] == "failed" for issue in issues)
    assert diagnostic["summary"] == needs.build(failed_payload)["summary"]
    scoped = needs.build(failed_payload, run=failed.report, reactions=[])
    assert scoped["run"]["status"] == "incomplete"
    assert scoped["run"]["operation_issues"] == []
    assert main(["needs", str(failed.directory), "--format", "text"]) == 0
    lines = capsys.readouterr().out
    assert "Run: incomplete" in lines
    assert "thermochemistry, calculation, compute.thermal, delta_g_eV" in lines
    assert issues[0]["reason"] in lines


@pytest.mark.parametrize(
    ("scope", "when", "fails", "separate_resources"),
    [
        ("delivery", "missing", False, False),
        ("delivery", "missing", True, False),
        ("thermochemistry", "always", True, False),
        ("thermochemistry", "always", False, True),
    ],
)
def test_thermal_receipt_shared_between_scoped_operations_and_judgments(
    tmp_path, monkeypatch, scope, when, fails, separate_resources
):
    from reactgen import export, needs
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    config = yamlio.load(Path("cases/h2_thermochemistry/methods.yaml").read_bytes())
    operation = {
        "id": "supplement_rrho",
        "operation": "compute.thermal",
        "for": [scope],
        "when": when,
    }
    if separate_resources:
        operation["resources"] = {"threads": 2}
    config["data"] = {"initial": [str(Path("registry").resolve())], "operations": [operation]}
    path = tmp_path / "case.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    calls = _fake_backend(monkeypatch, fail_molecule=fails)
    result = run(Config.load(path, out=tmp_path / "run"))
    report = result.report
    jobs = report["providers"]
    assert result.complete == (not fails)
    assert len(jobs) == (2 if separate_resources else 1)
    assert len(calls) == 2 * len(jobs)  # one optimization for each of H and H2
    payload = export.read(result.directory)
    enthalpy, gibbs = report["assessment_methods"]
    (h,) = enthalpy["request_keys"]
    (g,) = gibbs["request_keys"]
    coverage = report["coverage"]
    assert set(coverage["supplement_rrho"]) == ({g} if when == "missing" else {h, g})
    for method, key in ((enthalpy, h), (gibbs, g)):
        receipt = coverage[method["calculation_provider"]][key]
        assert receipt["job"] == jobs[-1]["job"]["id"]
        assert receipt["required"]
        assert key in jobs[-1]["provider_requests"][method["calculation_provider"]]
        if key in coverage["supplement_rrho"]:
            assert (receipt["job"] != coverage["supplement_rrho"][key]["job"]) == separate_resources
    assert payload["quantity_results"][h]["selected_method"] == "reference"
    assert payload["quantity_results"][g]["selected_method"] == (None if fails else "calculation")
    issues = needs.build(payload, run=report)["run"]["operation_issues"]
    mandatory = {(rule["calculation_provider"], rule["quantity"]) for rule in (enthalpy, gibbs)}
    if when == "always":
        mandatory.update(("supplement_rrho", rule["quantity"]) for rule in (enthalpy, gibbs))
    assert {(i["provider"], i["request"]["quantity"]) for i in issues} == (
        mandatory if fails else set()
    )


def test_thermal_exception_reuses_the_matching_reaction_in_a_mixed_batch(tmp_path, monkeypatch):
    from reactgen import export, needs
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    example = Path("cases/h2_n2_thermochemistry/config.yaml")
    config = yamlio.load(example.read_bytes())
    data = config["data"]
    data["initial"] = [str((example.parent / path).resolve()) for path in data["initial"]]
    data["operations"] = [
        {
            "id": "all_rrho",
            "operation": "compute.thermal",
            "for": ["thermochemistry"],
            "when": "always",
        }
    ]
    path = tmp_path / "case.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    calls = _fake_backend(monkeypatch, fail_molecule=True)
    result = run(Config.load(path, out=tmp_path / "run"))
    common, exception = result.report["providers"]
    assert len(calls) == 6  # H, H2, N, N2 in the common model, H and H2 in the exception.
    expected = set()
    for rule in result.report["assessment_methods"]:
        (key,) = rule["request_keys"]
        source = exception if rule.get("target") else common
        actual = result.report["coverage"][rule["calculation_provider"]][key]
        assert actual["job"] == source["job"]["id"]
        if source is common:
            assert actual["output"] == result.report["coverage"]["all_rrho"][key]["output"]
        expected.update(
            (operation, key) for operation in ("all_rrho", rule["calculation_provider"])
        )
    issues = needs.build(export.read(result.directory), run=result.report)["run"][
        "operation_issues"
    ]
    assert {
        (issue["provider"], DataRequest(**issue["request"]).key) for issue in issues
    } == expected


@pytest.mark.parametrize("use_common_report", [False, True])
def test_thermal_pair_uses_only_the_selected_scalar_methods(
    tmp_path, monkeypatch, use_common_report
):
    from reactgen import delivery, export
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    path = tmp_path / "pair.yaml"
    example = Path("cases/h2_thermochemistry/methods.yaml")
    config = yamlio.load(example.read_bytes())
    config["data"]["initial"] = [str(Path("registry").resolve())]
    config["delivery"]["quantities"] = {"per_reaction": ["standard_thermochemistry_pair"]}
    if use_common_report:
        config["assessments"][1]["methods"].append(
            {
                "quantity": ["delta_h_standard_eV", "delta_g_eV"],
                "target": "H2 -> 2 H",
                "judge_by": "calculation",
            }
        )
    path.write_text(yamlio.dump(config), encoding="utf-8")
    calls = _fake_backend(monkeypatch)
    result = run(Config.load(path, out=tmp_path / "run"))
    assert len(calls) == 2
    assert result.report["completion"]["forced_providers"]
    saved = export.read(result.directory)
    (key,) = saved["delivery"]["required_keys"]
    pair = saved["quantity_results"][key]
    parts = [saved["quantity_results"][term["request_key"]] for term in pair["inputs"]]
    assert all(part["status"] == "available" for part in parts)
    handoff = tmp_path / "handoff"
    delivery.write_delivery(result.directory, handoff)
    package = delivery.read_delivery(handoff)
    if not use_common_report:
        assert [p["selected_method"] for p in parts] == ["reference", "calculation"]
        assert not result.complete
        assert package["reactions"] == []
        assert key not in package["quantities"]
        (issue,) = package["source_run"]["unavailable_requests"]
        assert issue["request"] == pair["request"]
        assert issue["reason"] == pair["reason"]
        return

    assert result.complete
    assert all(p["selected_method"] == "calculation" for p in parts)
    assert len(package["reactions"]) == 1
    for method in result.report["assessment_methods"]:
        if "target" in method:
            assert method["target"] == pair["target"]
            assert method["request_keys"]
        else:
            assert method["reason"] == "overridden_by_target"
    basis = package["quantities"][key]["thermal_basis"]
    assert basis["model"] == "gas_ideal_rrho"
    assert set(package["thermal_reports"]) == set(basis["report_sha256_by_role"].values())
    assert len(package["thermal_reports"]) == 1
    channel = package["reactions"][0]
    channel["process"] = "attachment"
    (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="requested channel"):
        delivery.read_delivery(handoff)
    channel["process"] = "dissociation"
    basis["states"][0]["electronic_degeneracy"] += 1
    (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="RRHO origin"):
        delivery.read_delivery(handoff)


def test_energy_rule_fetches_and_calculates_only_the_selected_charge_pair(tmp_path, monkeypatch):
    from workflow_fakes import operation_result

    from reactgen import export, needs
    from reactgen_workflow import runner
    from reactgen_workflow.config import Config

    root = Path(__file__).resolve().parents[1]
    looked_up = []

    def missing(job, _out):
        looked_up.extend(job.requests)
        return operation_result(job, statuses=dict.fromkeys(job.outputs, "not_found"))

    monkeypatch.setattr(runner, "acquire_job", missing)
    calls = _fake_backend(monkeypatch)
    rule = {
        "quantity": "ionization_energy_eV",
        "target": "F",
        "related_state": "F+",
        "reference": {"acquire": "atomic_data"},
        "calculation": {"operation": "endpoints", "inputs": _atom_inputs()},
        "judge_by": "calculation",
    }
    config = {
        "case": {"gases": ["F"], "supplies": ["e"]},
        "exploration": {
            "limits": {"max_depth": 1, "max_atoms": 1},
            "processes": ["electron:ionization"],
        },
        "assessments": [{"layer": "state"}, {"layer": "energy", "methods": [rule]}],
        "data": {
            "initial": [str(root / "registry")],
            "operations": [
                {"id": "atomic_data", "operation": "acquire", "source": "atoms", "for": ["energy"]}
            ],
        },
    }
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    result = runner.run(Config.load(path, out=tmp_path / "run"))
    assert len(calls) == 2
    assert [(r.target, r.quantity, r.related_state) for r in looked_up] == [
        ("F@ground", "ionization_energy_eV", "F+@ground")
    ]
    assert {operation["route"] for operation in result.report["providers"]} == {
        "reference",
        "calculation",
    }
    (key,) = result.report["assessment_methods"][0]["request_keys"]
    q = export.read(result.directory)["quantity_results"][key]
    assert q["selected_method"] == "calculation"
    assert q["value"] == pytest.approx(0.5 * 27.21138625, rel=1e-7)

    rule.update(target="Ne", related_state="Ne+")
    del config["data"]["operations"][0]["for"]
    path.write_text(yamlio.dump(config), encoding="utf-8")
    unmatched = runner.run(Config.load(path, out=tmp_path / "unmatched"))
    artifact = export.read_artifact(unmatched.directory)
    (issue,) = needs.build(artifact.payload, run=artifact.run)["run"]["operation_issues"]
    assert {op["status"] for op in unmatched.report["operation_activity"]} == {
        "no_matching_request"
    }
    assert issue["reason"] == "no_matching_stage_quantity"
    assert (issue["layer"], issue["target"], issue["related_state"]) == (
        "energy",
        "Ne@ground",
        "Ne+@ground",
    )
    assert len(calls) == 2


def _thermal_requests(reaction):
    return tuple(
        DataRequest(
            reaction.id,
            quantity,
            conditions={"gas_temperature_K": 300, "thermochemistry_standard_pressure_Pa": 100000},
        )
        for quantity in ("delta_h_standard_eV", "delta_g_eV")
    )


@pytest.mark.parametrize("same_statistics", [False, True])
def test_standard_pair_checks_rrho_origin_and_statistics_across_selected_records(
    tmp_path, monkeypatch, same_statistics
):
    from reactgen import export
    from reactgen.case import Case, Conditions, Limits
    from reactgen.pipeline import analyze
    from reactgen.records import calculation_record_reference
    from reactgen.selection import DataSelection, QuantitySelection

    _fake_backend(monkeypatch)
    channel = RequestedReaction("H2 -> 2 H", "dissociation")
    reaction = channel.candidate
    snapshots, policies = [], {}
    parent = None
    for quantity, degeneracy in (
        ("delta_h_standard_eV", 1),
        ("delta_g_eV", 1 if same_statistics else 2),
    ):
        settings = _hydrogen_inputs()
        settings["states"]["H2"]["electronic_degeneracy"] = degeneracy
        if parent is not None:
            settings = {
                "endpoint_report": str(parent),
                "states": {
                    name: {key: info[key] for key in ("symmetry_number", "electronic_degeneracy")}
                    for name, info in settings["states"].items()
                },
            }
        job = resolver.resolve(
            "thermal",
            _thermal_requests(reaction),
            settings,
            tmp_path / quantity,
            candidates={reaction.id: reaction},
        )
        snapshot = job.artifacts["snapshot"]
        if parent is None:
            parent = _only_artifact(job, endpoints.REPORT_FILE)
        if same_statistics and quantity == "delta_g_eV":
            # A duplicate thermal evaluation can serialize the original differently.
            report = _only_artifact(job, "thermal.json")
            raw = report.read_bytes()
            different = json.dumps(json.loads(raw), sort_keys=True).encode()
            report.write_bytes(different)
            snapshot.write_text(
                snapshot.read_text(encoding="utf-8").replace(
                    sha256(raw).hexdigest(), sha256(different).hexdigest()
                ),
                encoding="utf-8",
            )
        catalog = EvidenceCatalog.load_paths((snapshot,))
        (record,) = catalog.reaction(reaction).observable_records
        assert record.checked_quantities == {"delta_h_standard_eV", "delta_g_standard_eV"}
        policies[quantity] = QuantitySelection(
            record=calculation_record_reference(record), use="checked_calculation"
        )
        snapshots.append(snapshot)
    case = Case(
        "rrho_selected_statistics",
        ("H2",),
        Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000),
        reactions=(channel,),
        limits=Limits(max_atoms=2, max_depth=1),
        data_selection=DataSelection(quantities=policies),
    )
    analysis = analyze(case, EvidenceCatalog.load_paths(snapshots))
    for q in policies:
        scalar = analysis.query(DataRequest(reaction.id, q))
        assert scalar.status == "available"
        assert scalar.selected_record_refs == (policies[q].record,)
    pair = analysis.query(DataRequest(reaction.id, "standard_thermochemistry_pair")).document()
    if same_statistics:
        assert pair["status"] == "available"
        assert len(set(pair["thermal_basis"]["report_sha256_by_role"].values())) == 2
        written = export.write(tmp_path / "result", analysis)
        assert export.read(tmp_path / "result") == written
    else:
        assert pair["status"] == "unavailable"
        assert pair["label"] == "selection_required"
        assert pair["selected_record_refs"] == []
        assert "thermal_basis" not in pair


def test_endpoint_partial_input_does_not_block_a_calculable_request(tmp_path, monkeypatch):
    calls = _fake_backend(monkeypatch)
    requests = (
        DataRequest("F@ground", "ionization_energy_eV", "F+@ground"),
        DataRequest("F@ground", "electron_affinity_eV", "F-@ground"),
    )
    result = resolver.resolve("endpoints", requests, _atom_inputs(), tmp_path / "out")
    assert {item.request.quantity: item.status for item in result.attempts} == {
        "ionization_energy_eV": "produced",
        "electron_affinity_eV": "needs_input",
    }
    assert len(calls) == 2
    catalog = EvidenceCatalog.load_paths((result.artifacts["snapshot"],))
    assert catalog.declared_states(nomination_only=True) == ()
    assert len(catalog.state_records) == 1
    assert catalog.state_records[0].status == "imported"
    assert record_for_use(catalog, catalog.state_records[0]).checked_quantities == {
        "ionization_energy_eV"
    }


def test_missing_model_is_pending_input_while_contradictory_geometry_is_an_error(tmp_path):
    request = DataRequest("F", "ionization_energy_eV", "F+")
    inputs = _atom_inputs()
    inputs.pop("model")
    result = resolver.resolve("endpoints", (request,), inputs, tmp_path / "missing")
    assert result.attempts[0].status == "needs_input"
    assert set(result.artifacts) == {"input"}
    assert yamlio.load(result.artifacts["input"].read_bytes())["requests"] == [request.document()]
    inputs = _atom_inputs()
    inputs["states"]["F+"]["charge"] = 0
    with pytest.raises(ValueError, match="contradicts"):
        resolver.resolve("endpoints", (request,), inputs, tmp_path / "invalid")


@pytest.mark.parametrize(
    ("fail_molecule", "stabilization"),
    [(False, None), (False, "declared_environment"), (True, None)],
)
def test_thermal_automatically_computes_shared_endpoints_and_retains_originals(
    tmp_path, monkeypatch, fail_molecule, stabilization
):
    calls = _fake_backend(monkeypatch, fail_molecule=fail_molecule)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation", stabilization).candidate
    requests = _thermal_requests(candidate)
    result = resolver.resolve(
        "thermal",
        requests,
        _hydrogen_inputs(),
        tmp_path / "rrho",
        candidates={candidate.id: candidate},
    )
    assert len(calls) == 2
    assert {(item.request.target, item.request.quantity) for item in result.attempts} == {
        (item.target, item.quantity) for item in requests
    }
    assert {item.status for item in result.attempts} == (
        {"failed"} if fail_molecule else {"produced"}
    )
    assert _only_artifact(result, endpoints.REPORT_FILE).is_file()
    if fail_molecule:
        assert not any(path.name == "thermal.json" for path in result.artifacts.values())
        return
    report_path = _only_artifact(result, "thermal.json")
    report = json.loads(report_path.read_bytes())
    assert report["temperature_K"] == 300
    assert report["standard_pressure_Pa"] == 100000
    assert report["process"] == candidate.process
    assert report.get("stabilization") == stabilization
    snapshot = result.artifacts["snapshot"]
    document = yamlio.load(snapshot.read_bytes())
    assert document["candidate_scope"] == "reference_only"
    assert {item["status"] for item in document["records"]} == {"imported"}
    for record in document["records"]:
        for asset in calculation_assets(record):
            verified_asset(asset, snapshot.parent, {})
    catalog = EvidenceCatalog.load_paths((snapshot,))
    assert catalog.declared_states(nomination_only=True) == ()
    thermal_record = next(
        record
        for record in catalog.reaction_records
        if record.provenance.collection == "gas_phase_rrho"
    )
    thermal_record = record_for_use(catalog, thermal_record)
    assert thermal_record.checked_quantities == {"delta_h_standard_eV", "delta_g_standard_eV"}
    # A net-zero spectator still identifies the channel. Two known spellings of
    # its methanol graph bind to one spectator without adding a thermal contribution.
    from reactgen.thermal_pair import rrho_common_basis

    different, retained = (
        RequestedReaction(
            f"H2 + CH4O@ground;structure=smiles:{graph} -> "
            f"2 H + CH4O@ground;structure=smiles:{graph}",
            candidate.process,
            stabilization,
        ).candidate
        for graph in ("OC", "CO")
    )
    digest = thermal_record.source_declaration["report"]["sha256"]
    originals = {"enthalpy": (digest, report), "gibbs": (digest, report)}
    with pytest.raises(ValueError, match="inventory|equation"):
        rrho_common_basis(originals, retained, {})
    original_names = {term.species for term in different.reactants}
    retained_names = {term.species for term in retained.reactants}
    (declared,), (target,) = original_names - retained_names, retained_names - original_names
    alias = {declared: target}
    source = report | {"equation": different.equation}
    # Relocating the same parent is not a change of energy origin or model.
    relocated = source | {"endpoint_report": source["endpoint_report"] | {"path": "elsewhere"}}
    reports = {
        role: (sha256(json.dumps(doc).encode()).hexdigest(), doc)
        for role, doc in (("enthalpy", source), ("gibbs", relocated))
    }
    rebased = rrho_common_basis(reports, retained, alias)
    assert rebased["state_aliases"] == alias
    assert [row["coefficient"] for row in rebased["states"]] == [-1, 2]
    assert len(set(rebased["report_sha256_by_role"].values())) == 2
    reports = {
        digest: archived_document(original)
        for digest, original in thermal_record.calculation_reports.items()
    }
    gibbs = thermal_record.energy_properties["delta_g_standard_eV"]
    changed = replace(
        thermal_record,
        energy_properties=thermal_record.energy_properties
        | {"delta_g_standard_eV": replace(gibbs, value=gibbs.value + 1)},
    )
    checked = check_calculation(changed, reports)
    assert checked.quantities == {"delta_h_standard_eV"}
    assert checked.issues["delta_g_standard_eV"].responsibility == "source_review"
    assert "delta_h_standard_eV" not in checked.issues
    assert thermal_record.stabilization == stabilization
    assert thermal_record in catalog.reaction(candidate).observable_records
    if stabilization is not None:
        reports = {
            digest: archived_document(original)
            for digest, original in thermal_record.calculation_reports.items()
        }
        assert not check_calculation(
            replace(thermal_record, stabilization="different_context"), reports
        ).quantities

    altered = json.loads(report_path.read_bytes())
    altered["model"] = "unsupported_thermal_model"
    raw = json.dumps(altered).encode()
    report_path.write_bytes(raw)
    digest = asset_reference(report_path, snapshot.parent)
    for record in document["records"]:
        if record["source"]["collection"] != "gas_phase_rrho":
            continue
        declaration = record["source_declaration"]
        old_digest = declaration["report"]["sha256"]
        declaration["report"] = digest
        declaration["calculation"]["model"] = altered["model"]
        for asset in record["calculation_assets"]:
            if asset["sha256"] == old_digest:
                asset["sha256"] = digest["sha256"]
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    unsupported = EvidenceCatalog.load_paths((snapshot,))
    current = next(
        record
        for record in unsupported.reaction_records
        if record.provenance.collection == "gas_phase_rrho"
    )
    current = record_for_use(unsupported, current)
    assert not current.checked_quantities
    assert {item.responsibility for item in current.calculation_issues.values()} == {
        "external_models"
    }


def test_thermal_preparation_preserves_fractional_extensivity(tmp_path, monkeypatch):
    """A standard reaction quantity scales with its declared stoichiometry."""
    calls = _fake_backend(monkeypatch)
    values = []
    state_values = []
    for index, equation in enumerate(("H2 -> 2 H", "0.5 H2 -> H")):
        candidate = RequestedReaction(equation, "dissociation").candidate
        result = resolver.resolve(
            "thermal",
            _thermal_requests(candidate),
            _hydrogen_inputs(),
            tmp_path / str(index),
            candidates={candidate.id: candidate},
        )
        assert {attempt.status for attempt in result.attempts} == {"produced"}
        report = next(path for path in result.artifacts.values() if path.name == "thermal.json")
        saved = json.loads(report.read_bytes())
        values.append([saved[name] for name in ("delta_h_standard_eV", "delta_g_standard_eV")])
        records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
        reaction_records = [record for record in records if "reaction" in record]
        assert {record["reaction"] for record in reaction_records} == {candidate.equation}
        assert all("delta_e_eV" not in record["energy_properties"] for record in reaction_records)
        state_values.append(
            {
                record["species"]: {
                    key: prop["value"] for key, prop in record["properties"].items()
                }
                for record in records
                if "species" in record
            }
        )
    assert len(calls) == 4
    assert set(state_values[0]) == {"H@ground", "H2@ground"}
    assert state_values[0] == state_values[1]
    assert values[1] == pytest.approx([value / 2 for value in values[0]])


@pytest.mark.parametrize(
    ("conditions", "status"),
    [
        ({}, "needs_input"),
        (
            {
                "gas_temperature_K": 300,
                "thermochemistry_standard_pressure_Pa": 100000,
                "electron_temperature_eV": 3,
            },
            "not_supported",
        ),
    ],
)
def test_thermal_missing_or_unhandled_conditions_never_start_an_engine(
    tmp_path, monkeypatch, conditions, status
):
    calls = _fake_backend(monkeypatch)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    request = DataRequest(candidate.id, "delta_g_eV", conditions=conditions)
    result = resolver.resolve(
        "thermal",
        (request,),
        _hydrogen_inputs(),
        tmp_path / "out",
        candidates={candidate.id: candidate},
    )
    assert result.attempts[0].status == status
    assert calls == []
    assert "snapshot" not in result.artifacts


def test_requested_level_uses_the_explicit_parent_and_ground_reference(tmp_path, monkeypatch):
    _fake_backend(monkeypatch)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    parent = resolver.resolve(
        "thermal",
        _thermal_requests(candidate),
        _hydrogen_inputs(),
        tmp_path / "parent",
        candidates={candidate.id: candidate},
    )
    target = state_id({"H": 2}, 0, "vibrational", "v1=1", scope="level")
    request = DataRequest(target, "excitation_energy_eV", "H2@ground", "harmonic_fundamental")
    result = resolver.resolve(
        "levels",
        (request,),
        {
            "endpoint_report": str(_only_artifact(parent, endpoints.REPORT_FILE)),
            "mode_indices": {target: [1]},
        },
        tmp_path / "level",
    )
    assert [(item.request.target, item.status) for item in result.attempts] == [
        (target, "produced")
    ]
    (record,) = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    assert record["species"] == target
    assert record["related_state"] == request.related_state
    assert record["status"] == "imported"
    catalog = EvidenceCatalog.load_paths((result.artifacts["snapshot"],))
    loaded = record_for_use(catalog, catalog.state_records[0])
    assert loaded.checked_quantities == {"excitation_energy_eV"}
    bad = DataRequest(target, request.quantity, "HF@ground", request.definition)
    rejected = resolver.resolve("levels", (bad,), {}, tmp_path / "different")
    assert rejected.attempts[0].status == "identity_unresolved"


@pytest.mark.parametrize("operation", ["levels", "thermal"])
@pytest.mark.parametrize("replacement", ["whitespace", "changed_frequency"])
def test_prepared_parent_is_checked_before_and_during_consumption(
    tmp_path, monkeypatch, operation, replacement
):
    calls = _fake_backend(monkeypatch)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    calculated = resolver.resolve(
        "thermal",
        _thermal_requests(candidate),
        _hydrogen_inputs(),
        tmp_path / "parent",
        candidates={candidate.id: candidate},
    )
    parent = _only_artifact(calculated, endpoints.REPORT_FILE)
    inputs = {"endpoint_report": str(parent)}
    if operation == "levels":
        target = state_id({"H": 2}, 0, "vibrational", "v1=1", scope="level")
        requests = (DataRequest(target, "excitation_energy_eV", "H2@ground"),)
        inputs["mode_indices"] = {target: [1]}
    else:
        requests = _thermal_requests(candidate)
        inputs["states"] = {
            key: {
                name: value
                for name, value in state.items()
                if name in {"symmetry_number", "electronic_degeneracy"}
            }
            for key, state in _hydrogen_inputs()["states"].items()
        }
    candidates = {candidate.id: candidate}
    (job,), blocked = resolver.prepare_jobs(operation, requests, inputs, candidates=candidates)
    assert not blocked
    control = resolver.execute_job(job, tmp_path / "control")
    assert {attempt.status for attempt in control.attempts} == {"produced"}
    report = json.loads(control.artifacts["calculation-1.report"].read_bytes())
    assert report["endpoint_report"]["sha256"] == job.payload["parent_sha256"]
    original = parent.read_bytes()
    changed = _replaced_parent(original, replacement)
    # Both replacements remain valid archives; they differ from the prepared input.
    parent.write_bytes(changed)
    read_endpoint_report(parent)
    parent.write_bytes(original)
    run = operations.run

    def replace_before_consumption(*args, **kwargs):
        parent.write_bytes(changed)
        return run(*args, **kwargs)

    with monkeypatch.context() as execution:
        execution.setattr(operations, "run", replace_before_consumption)
        with pytest.raises(ValueError, match="prepared endpoint asset checksum mismatch"):
            resolver.execute_job(job, tmp_path / "replaced-during-execution")
    assert not list((tmp_path / "replaced-during-execution").rglob("snapshot.yaml"))
    parent.write_bytes(original)
    # Even a valid report with only whitespace changed is a different declared input.
    parent.write_bytes(parent.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="prepared endpoint asset checksum mismatch"):
        resolver.execute_job(job, tmp_path / "changed")
    assert not (tmp_path / "changed").exists()
    (updated,), blocked = resolver.prepare_jobs(operation, requests, inputs, candidates=candidates)
    assert not blocked
    assert updated.key != job.key
    result = resolver.execute_job(updated, tmp_path / "reprepared")
    assert {attempt.status for attempt in result.attempts} == {"produced"}
    report = json.loads(result.artifacts["calculation-1.report"].read_bytes())
    assert report["endpoint_report"]["sha256"] == updated.payload["parent_sha256"]
    parent.unlink()
    with pytest.raises(ValueError, match="prepared endpoint asset cannot be read"):
        resolver.execute_job(updated, tmp_path / "missing")
    assert not (tmp_path / "missing").exists()
    assert len(calls) == 2


def _replaced_parent(raw, replacement):
    if replacement == "whitespace":
        return raw + b"\n"
    report = json.loads(raw)
    endpoint = report["states"]["H2@ground"]
    endpoint["frequencies_cm"] = [4400.0]
    endpoint["zpe_eV"] = zero_point_eV(endpoint["frequencies_cm"])
    endpoint["e0_eV"] = endpoint["electronic_energy_eV"] + endpoint["zpe_eV"]
    return json.dumps(report).encode()


@pytest.mark.parametrize("replacement", ["whitespace", "changed_frequency"])
def test_generated_thermal_parent_is_bound_to_the_consumed_report(
    tmp_path, monkeypatch, replacement
):
    calls = _fake_backend(monkeypatch)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    (job,), blocked = resolver.prepare_jobs(
        "thermal",
        _thermal_requests(candidate),
        _hydrogen_inputs(),
        candidates={candidate.id: candidate},
    )
    assert not blocked
    assert "endpoint_report" not in job.payload
    run = operations.run

    def replace_before_thermal(operation, scientific, *args, **kwargs):
        if operation == "thermal":
            parent = Path(scientific["endpoint_report"])
            parent.write_bytes(_replaced_parent(parent.read_bytes(), replacement))
            read_endpoint_report(parent)
        return run(operation, scientific, *args, **kwargs)

    monkeypatch.setattr(operations, "run", replace_before_thermal)
    with pytest.raises(ValueError, match="prepared endpoint asset checksum mismatch"):
        resolver.execute_job(job, tmp_path / "generated-parent")
    assert not list((tmp_path / "generated-parent").rglob("snapshot.yaml"))
    assert len(calls) == 2


def _capture_scientific_jobs(monkeypatch):
    calls = []

    def run(operation, job, out, resources=None):
        calls.append((operation, job))
        requests, outputs = operations.PRODUCERS[operation].declared_requests(job)
        return DataResult(
            {},
            tuple(
                DataAttempt(request, "produced", output=output)
                for request, output in zip(requests, outputs, strict=True)
            ),
        )

    monkeypatch.setattr(operations, "run", run)
    return calls


def test_projection_binds_requested_states_and_reports_missing_path_inputs(tmp_path, monkeypatch):
    calls = _capture_scientific_jobs(monkeypatch)
    upper = state_id({"H": 2}, 0, "electronic", "a3Sigma", scope="term")
    request = DataRequest(upper, "excitation_energy_eV", "H2@ground", electronic.DEFINITION)
    inputs = _hydrogen_inputs()
    ground = {
        name: value
        for name, value in inputs["states"]["H2"].items()
        if name not in {"symmetry_number", "electronic_degeneracy"}
    }
    inputs["states"] = {
        "H2": ground,
        upper: ground | {"multiplicity": 3, "electronic_state": "a 3Sigma"},
    }
    inputs["state_model"] = "lowest_triplet"
    result = resolver.resolve("electronic", (request,), inputs, tmp_path / "electronic")
    assert result.attempts[0].request.target == upper
    assert calls[0][1]["ground"]["state"] == request.related_state
    assert calls[0][1]["lowest_triplet"]["state"] == request.target
    candidate = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    missing = resolver.resolve(
        "barrier",
        (DataRequest(candidate.id, "electronic_barrier_eV"),),
        {},
        tmp_path / "barrier",
        candidates={candidate.id: candidate},
    )
    assert missing.attempts[0].status == "needs_input"
    assert len(calls) == 1


@pytest.mark.parametrize("stabilization", [None, "declared_environment"])
def test_barrier_derives_fragment_targets_from_the_candidate_and_keeps_atom_assignment(
    tmp_path, monkeypatch, stabilization
):
    calls = _capture_scientific_jobs(monkeypatch)
    monkeypatch.setattr(states, "match_geometry", lambda *_args, **_kwargs: None)
    candidate = RequestedReaction("H2 -> 2 H", "dissociation", stabilization).candidate
    inputs = _hydrogen_inputs()
    inputs["states"] = {
        key: {
            name: value
            for name, value in document.items()
            if name not in {"symmetry_number", "electronic_degeneracy"}
        }
        for key, document in inputs["states"].items()
    }
    inputs["paths"] = {
        candidate.id: {
            "saddle": {
                name: value
                for name, value in inputs["states"]["H2"].items()
                if name != "electronic_state"
            }
            | {"charge": 0},
            "atom_mapping": {"reactants": [[1, 2]], "products": [[1], [2]]},
            "irc_points": 8,
        }
    }
    requests = tuple(
        DataRequest(candidate.id, quantity, definition="separated_reactants")
        for quantity in ("electronic_barrier_eV", "zero_point_corrected_barrier_eV")
    )
    result = resolver.resolve(
        "barrier", requests, inputs, tmp_path / "mapped", candidates={candidate.id: candidate}
    )
    assert [(item.request.target, item.status) for item in result.attempts] == [
        (candidate.id, "produced")
    ] * 2
    assert len(calls) == 1
    assert calls[0][1]["reaction"] == {
        "reactants": [{"state": "H2@ground", "atoms": [1, 2]}],
        "products": [{"state": "H@ground", "atoms": [1]}, {"state": "H@ground", "atoms": [2]}],
    }
    assert calls[0][1]["irc_points"] == 8
    assert calls[0][1]["process"] == candidate.process
    assert calls[0][1].get("stabilization") == stabilization


@pytest.mark.parametrize(
    ("equation", "process"), [("e + H -> e + H", "elastic"), ("e + H -> e + H@2P", "excitation")]
)
def test_unsupported_endpoint_model_does_not_abort_other_request_processing(
    tmp_path, equation, process
):
    candidate = RequestedReaction(equation, process).candidate
    request = DataRequest(candidate.id, "state_energy_difference_eV")
    result = resolver.resolve(
        "endpoints", (request,), {}, tmp_path / "out", candidates={candidate.id: candidate}
    )
    assert result.attempts[0].status == "not_supported"
    assert "snapshot" not in result.artifacts


def test_equivalent_material_sides_have_no_configured_barrier_quantity(tmp_path, monkeypatch):
    candidate = RequestedReaction("H + H2 -> H2 + H", "elastic").candidate

    def unexpected(*_args, **_kwargs):
        raise AssertionError("a permutation does not require a quantity-producing calculation")

    monkeypatch.setattr(operations, "run", unexpected)
    result = resolver.resolve(
        "barrier",
        (DataRequest(candidate.id, "electronic_barrier_eV"),),
        {},
        tmp_path / "out",
        candidates={candidate.id: candidate},
    )
    assert result.attempts[0].status == "not_supported"
    assert "distinct material sides" in result.attempts[0].reason
    assert "snapshot" not in result.artifacts


@pytest.mark.parametrize("operation", ["endpoints", "electronic", "barrier"])
def test_preparation_stops_before_every_native_input_boundary(monkeypatch, operation):
    def forbidden(*_args, **_kwargs):
        raise AssertionError("preparation must not execute a native input or producer")

    monkeypatch.setattr(states, "load_state_input", forbidden)
    monkeypatch.setattr(seeds, "initial_geometry", forbidden)
    monkeypatch.setattr(electronic, "_endpoint", forbidden)
    monkeypatch.setattr(path.BarrierInput, "from_document", forbidden)
    monkeypatch.setattr(operations, "run", forbidden)
    inputs = _hydrogen_inputs()
    inputs["states"] = {
        key: {
            name: value
            for name, value in declaration.items()
            if name not in {"symmetry_number", "electronic_degeneracy"}
        }
        for key, declaration in inputs["states"].items()
    }
    reaction = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    if operation == "electronic":
        upper = state_id({"H": 2}, 0, "electronic", "a3Sigma", scope="term")
        inputs["states"][upper] = inputs["states"]["H2"] | {
            "multiplicity": 3,
            "electronic_state": "a 3Sigma",
        }
        inputs["state_model"] = "lowest_triplet"
        request = DataRequest(upper, "excitation_energy_eV", "H2@ground", electronic.DEFINITION)
    else:
        request = DataRequest(
            reaction.id,
            "state_energy_difference_eV" if operation == "endpoints" else "electronic_barrier_eV",
        )
    if operation == "barrier":
        inputs["paths"] = {
            reaction.id: {
                "saddle": {
                    name: value
                    for name, value in inputs["states"]["H2"].items()
                    if name != "electronic_state"
                }
                | {"charge": 0},
                "atom_mapping": {"reactants": [[1, 2]], "products": [[1], [2]]},
            }
        }
    jobs, blocked = resolver.prepare_jobs(
        operation, (request,), inputs, candidates={reaction.id: reaction}
    )
    assert blocked == ()
    assert len(jobs) == 1
    assert jobs[0].requests == (request,)


def test_shared_output_preserves_each_complete_request(tmp_path, monkeypatch):
    calls = _fake_backend(monkeypatch)
    requests = tuple(
        DataRequest("F@ground", "ionization_energy_eV", "F+@ground", definition)
        for definition in (None, "atomic")
    )
    jobs, pending = resolver.prepare_jobs("endpoints", requests, _atom_inputs())
    assert pending == ()
    assert jobs[0].outputs == ("quantity:0", "quantity:0")
    result = resolver.resolve("endpoints", requests, _atom_inputs(), tmp_path / "complete")
    assert [attempt.request for attempt in result.attempts] == list(requests)
    assert {attempt.status for attempt in result.attempts} == {"produced"}
    assert len(calls) == 2


def test_request_input_identity_ignores_other_batch_inputs():
    inputs = _atom_inputs()
    inputs["states"]["F-"] = inputs["states"]["F"] | {
        "multiplicity": 1,
        "electronic_state": "ground 1S",
    }
    requests = (
        DataRequest("F@ground", "ionization_energy_eV", "F+@ground"),
        DataRequest("F@ground", "electron_affinity_eV", "F-@ground"),
    )
    grouped, _ = resolver.prepare_jobs("endpoints", requests, inputs)
    single, _ = resolver.prepare_jobs("endpoints", requests[:1], inputs)
    assert grouped[0].input_keys[0] == single[0].input_keys[0]
    changed = inputs | {
        "states": inputs["states"] | {"F-": inputs["states"]["F-"] | {"geometry": [[1, 0, 0]]}}
    }
    updated, _ = resolver.prepare_jobs("endpoints", requests, changed)
    assert updated[0].input_keys[0] == grouped[0].input_keys[0]
    assert updated[0].input_keys[1] != grouped[0].input_keys[1]


def test_prepared_calculation_owns_the_input_used_by_its_identity(tmp_path, monkeypatch):
    calls = _fake_backend(monkeypatch)
    inputs = _atom_inputs()
    request = DataRequest("F@ground", "ionization_energy_eV", "F+@ground")
    (job,), blocked = resolver.prepare_jobs("endpoints", (request,), inputs)
    assert not blocked
    prepared = job.document()
    inputs["model"]["basis"] = "another-basis"
    inputs["states"]["F"]["geometry"][0][0] = 2
    projection = job.document()
    projection["payload"]["job"]["model"]["basis"] = "changed-projection"
    job.payload["job"]["states"]["F@ground"]["geometry"][0][0] = 3
    assert job.document() == prepared
    assert job.input_keys == (job.key,)
    result = resolver.execute_job(job, tmp_path / "owned")
    assert result.attempts[0].status == "produced"
    assert all(geometry.coordinates == ((0, 0, 0),) for geometry in calls)
    actual = yamlio.load((tmp_path / "owned/calculation/job.yaml").read_bytes())
    assert actual["model"]["basis"] == "test"
    saved = yamlio.load((tmp_path / "owned/request.yaml").read_bytes())
    assert saved == prepared


def test_thermal_request_identity_uses_only_its_own_point_before_batching():
    reaction = RequestedReaction("H2 -> 2 H", "dissociation").candidate
    requests = tuple(
        DataRequest(
            reaction.id,
            "delta_h_standard_eV",
            conditions={
                "gas_temperature_K": temperature,
                "thermochemistry_standard_pressure_Pa": 100000,
            },
        )
        for temperature in (300, 600)
    )
    grouped, pending = resolver.prepare_jobs(
        "thermal", requests, _hydrogen_inputs(), candidates={reaction.id: reaction}
    )
    assert not pending
    reversed_points, _ = resolver.prepare_jobs(
        "thermal", requests[::-1], _hydrogen_inputs(), candidates={reaction.id: reaction}
    )
    assert reversed_points[0].key == grouped[0].key
    for index, request in enumerate(requests):
        single, pending = resolver.prepare_jobs(
            "thermal", (request,), _hydrogen_inputs(), candidates={reaction.id: reaction}
        )
        assert not pending
        assert grouped[0].input_keys[index] == single[0].key
        assert grouped[0].outputs[index] == single[0].outputs[0]
    assert grouped[0].input_keys[0] != grouped[0].input_keys[1]


def test_failed_quantity_is_not_reexecuted_after_partial_batch(tmp_path, monkeypatch):
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    calls = _fake_backend(monkeypatch, failed_charge=-1)
    inputs = _atom_inputs()
    inputs["states"]["F-"] = inputs["states"]["F"] | {
        "multiplicity": 1,
        "electronic_state": "ground 1S",
    }
    quantities = ("ionization_energy_eV", "electron_affinity_eV")
    document = {
        "case": {"gases": ["F"]},
        "exploration": {"families": []},
        "assessments": [{"layer": "state"}],
        "data": {
            "operations": [
                {
                    "id": "qc",
                    "operation": "compute.endpoints",
                    "when": "always",
                    "inputs": inputs,
                    "for": ["delivery"],
                }
            ],
            "selection": {
                "quantities": {
                    name: {"use": "checked_calculation", "mode": "only", "methods": ["calculated"]}
                    for name in quantities
                }
            },
        },
        "output": {"directory": "run"},
        "delivery": {
            "quantities": {
                "targets": {
                    name: {"target": "F", "quantity": name, "related_state": related}
                    for name, related in zip(quantities, ("F+", "F-"), strict=True)
                }
            }
        },
    }
    # The second operation sees only the failed affinity and prepares a
    # one-quantity job. Its receipt must still point to the original batch slot.
    document["data"]["operations"].append(
        document["data"]["operations"][0] | {"id": "missing_endpoint", "when": "missing"}
    )
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(document), encoding="utf-8")
    result = run(Config.load(path))
    assert len(calls) == 3
    assert len(result.report["providers"]) == 1
    ((affinity, receipt),) = result.report["coverage"]["missing_endpoint"].items()
    assert receipt["request"]["quantity"] == "electron_affinity_eV"
    assert receipt["output"] == result.report["coverage"]["qc"][affinity]["output"]
    assert receipt["job"] == result.report["coverage"]["qc"][affinity]["job"]
    assert result.report["completion"]["forced_providers"] is False
    assert {row["quantity"]: row["status"] for row in required_run_quantities(result).values()} == {
        "ionization_energy_eV": "available",
        "electron_affinity_eV": "unavailable",
    }
