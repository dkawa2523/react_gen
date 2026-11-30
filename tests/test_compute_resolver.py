"""Requested quantities, physical inputs and calculation artifacts stay aligned."""

import json
from dataclasses import replace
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
    jobs, blocked = resolver.prepare_jobs("endpoints", (request,), {})
    assert jobs == ()
    assert [(attempt.request, attempt.status) for attempt in blocked] == [(request, status)]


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


def _thermal_requests(reaction):
    return tuple(
        DataRequest(
            reaction.id,
            quantity,
            conditions={"gas_temperature_K": 300, "thermochemistry_standard_pressure_Pa": 100000},
        )
        for quantity in ("delta_h_standard_eV", "delta_g_eV")
    )


def test_endpoint_partial_input_does_not_block_a_calculable_request(tmp_path, monkeypatch):
    calls = _fake_backend(monkeypatch)
    requests = (
        DataRequest("F@ground", "ionization_energy_eV", "F+@ground"),
        DataRequest("F@ground", "electron_affinity_eV", "F-@ground"),
    )
    result = resolver.resolve("endpoints", requests, _atom_inputs(), tmp_path / "out")
    assert {item.quantity: item.status for item in result.attempts} == {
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
    assert {(item.target, item.quantity) for item in result.attempts} == {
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
        assert {record["reaction"] for record in records} == {candidate.equation}
        assert all("delta_e_eV" not in record["energy_properties"] for record in records)
    assert len(calls) == 4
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
    assert [(item.target, item.status) for item in result.attempts] == [(target, "produced")]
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


def test_projection_binds_requested_states_and_reports_missing_path_inputs(tmp_path, monkeypatch):
    calls = []

    def run(operation, job, out, resources=None, *, requests, outputs):
        calls.append((operation, job))
        return DataResult(
            {},
            tuple(
                DataAttempt(request, "produced", output=output)
                for request, output in zip(requests, outputs, strict=True)
            ),
        )

    monkeypatch.setattr(operations, "run", run)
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
    assert result.attempts[0].target == upper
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
    calls = []
    monkeypatch.setattr(states, "match_geometry", lambda *_args, **_kwargs: None)

    def run(operation, job, out, resources=None, *, requests, outputs):
        calls.append((operation, job))
        return DataResult(
            {},
            tuple(
                DataAttempt(request, "produced", output=output)
                for request, output in zip(requests, outputs, strict=True)
            ),
        )

    monkeypatch.setattr(operations, "run", run)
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
    assert [(item.target, item.status) for item in result.attempts] == [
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
    for index, request in enumerate(requests):
        single, pending = resolver.prepare_jobs(
            "thermal", (request,), _hydrogen_inputs(), candidates={reaction.id: reaction}
        )
        assert not pending
        assert grouped[0].input_keys[index] == single[0].key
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
        "case": {
            "gases": ["F"],
            "screening": {"families": [], "layers": ["state"]},
            "data_selection": {
                "quantities": {
                    name: {"use": "checked_calculation", "mode": "only", "methods": ["calculated"]}
                    for name in quantities
                }
            },
        },
        "requirements": {
            "targets": {
                name: {"target": "F", "quantity": name, "related_state": related}
                for name, related in zip(quantities, ("F+", "F-"), strict=True)
            }
        },
        "providers": [
            {"id": "qc", "operation": "compute.endpoints", "when": "always", "inputs": inputs}
        ],
        "output": {"directory": "run"},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(document), encoding="utf-8")
    result = run(Config.load(path))
    assert len(calls) == 3
    assert len(result.report["providers"]) == 1
    assert result.report["completion"]["forced_providers"] is False
    assert {row["quantity"]: row["status"] for row in required_run_quantities(result).values()} == {
        "ionization_energy_eV": "available",
        "electron_affinity_eV": "unavailable",
    }
