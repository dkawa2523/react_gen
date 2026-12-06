"""A local model gap stays a reference-only property of the selected term."""

import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from quantity_helpers import record_for_use, required_run_quantities
from workflow_fakes import operation_result

from acquire.snapshot import write as write_snapshot
from reactgen import yamlio
from reactgen.chemistry import state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen_compute import diatomic_eom, electronic, resolver, states
from reactgen_compute.errors import CalculationInputError
from reactgen_compute.psi4 import StationaryPoint
from reactgen_workflow import runner
from reactgen_workflow.config import Config


def _term_inputs(
    composition=None,
    *,
    charge=0,
    phase="gas",
    scope="term",
    lifetime_class="unspecified",
    kind="electronic",
    role="lowest_triplet",
):
    composition = {"H": 1, "F": 1} if composition is None else composition
    ground = state_id(composition, charge, phase=phase)
    upper = state_id(
        composition,
        charge,
        kind,
        "selected-term",
        scope=scope,
        lifetime_class=lifetime_class,
        phase=phase,
    )
    atoms = [symbol for symbol, number in composition.items() for _ in range(number)]
    geometry = {
        "atoms": atoms,
        "geometry": [[0, 0, index] for index in range(len(atoms))],
        "units": "angstrom",
    }
    inputs = {
        "model": {
            "method": "eom-ccsd" if role == "lowest_singlet_pi" else "hf",
            "basis": "test",
        },
        "state_model": role,
        "states": {
            ground: geometry | {"multiplicity": 1, "electronic_state": "specified singlet"},
            upper: geometry
            | {
                "multiplicity": 1 if role == "lowest_singlet_pi" else 3,
                "electronic_state": "specified term",
            },
        },
    }
    if role == "lowest_singlet_pi":
        inputs["bond_step_angstrom"] = 0.04
    return DataRequest(upper, "excitation_energy_eV", ground), inputs


@pytest.mark.parametrize(
    ("target", "expected"),
    [
        ({"composition": {"Ar": 1}}, "not_supported"),
        ({"composition": {"C": 1, "H": 1}}, "not_supported"),
        ({"charge": 1}, "not_supported"),
        ({"phase": "liquid"}, "not_supported"),
        ({"scope": "group"}, "identity_unresolved"),
        ({"scope": "hypothesis", "lifetime_class": "resonant_radiative"}, "identity_unresolved"),
        ({"composition": {"H": 2}, "role": "lowest_singlet_pi"}, "not_supported"),
        ({"composition": {"C": 1, "O": 2}, "role": "lowest_singlet_pi"}, "not_supported"),
    ],
)
def test_electronic_model_domain_is_shared_by_preparation_and_native_input(
    tmp_path, monkeypatch, target, expected
):
    request, inputs = _term_inputs(**target)
    jobs, blocked = resolver.prepare_jobs("electronic", (request,), inputs)
    assert not jobs
    assert [(attempt.request, attempt.status) for attempt in blocked] == [(request, expected)]
    role = inputs["state_model"]
    native = {
        "model": inputs["model"],
        "ground": {"state": request.related_state, **inputs["states"][request.related_state]},
        role: {"state": request.target, **inputs["states"][request.target]},
    }
    if "bond_step_angstrom" in inputs:
        native["bond_step_angstrom"] = inputs["bond_step_angstrom"]
    job = tmp_path / "native.yaml"
    job.write_text(yamlio.dump(native), encoding="utf-8")
    monkeypatch.setattr(states, "match_geometry", lambda *_args, **_kwargs: None)

    def forbidden(*_args, **_kwargs):
        pytest.fail("a rejected model domain must not start an engine")

    monkeypatch.setattr(electronic, "Psi4", forbidden)
    with pytest.raises(CalculationInputError):
        electronic.run_job(job, tmp_path / "native-result", threads=1, memory="1 GiB")
    assert not (tmp_path / "native-result").exists()


@pytest.mark.parametrize(
    "missing", ["state_model", "model", "states", "reference", "other_reference"]
)
def test_electronic_preparation_separates_input_and_identity_work(missing):
    request, inputs = _term_inputs()
    if missing == "reference":
        request = replace(request, related_state=None)
    elif missing == "other_reference":
        request = replace(request, related_state="CO@ground")
    else:
        inputs.pop(missing)
    jobs, blocked = resolver.prepare_jobs("electronic", (request,), inputs)
    assert not jobs
    assert [attempt.status for attempt in blocked] == [
        "identity_unresolved" if missing in {"reference", "other_reference"} else "needs_input"
    ]


@pytest.mark.parametrize("damage", ["ground_spin", "upper_spin", "boolean_spin", "unused_step"])
def test_electronic_preparation_rejects_explicit_model_contradictions(damage):
    request, inputs = _term_inputs()
    if damage == "unused_step":
        inputs["bond_step_angstrom"] = 0.04
    else:
        target = request.related_state if damage == "ground_spin" else request.target
        inputs["states"][target]["multiplicity"] = True if damage == "boolean_spin" else 2
    with pytest.raises(ValueError, match="applies only|multiplicity"):
        resolver.prepare_jobs("electronic", (request,), inputs)


@pytest.mark.parametrize("damage", ["valid", "method", "step", "missing_step"])
def test_singlet_pi_preparation_validates_its_specific_model_inputs(damage):
    request, inputs = _term_inputs({"C": 1, "O": 1}, role="lowest_singlet_pi")
    if damage == "valid":
        jobs, blocked = resolver.prepare_jobs("electronic", (request,), inputs)
        assert not blocked
        assert len(jobs) == 1
        return
    if damage == "missing_step":
        inputs.pop("bond_step_angstrom")
        jobs, blocked = resolver.prepare_jobs("electronic", (request,), inputs)
        assert not jobs
        assert [attempt.status for attempt in blocked] == ["needs_input"]
        return
    if damage == "method":
        inputs["model"]["method"] = "hf"
    else:
        inputs["bond_step_angstrom"] = 0
    with pytest.raises(ValueError, match="requires model.method|positive finite"):
        resolver.prepare_jobs("electronic", (request,), inputs)


def test_unsupported_electronic_model_allows_a_later_acquisition(tmp_path, monkeypatch):
    request, inputs = _term_inputs({"Ar": 1})
    config = {
        "case": {"gases": ["Ar"]},
        "exploration": {"families": []},
        "assessments": [],
        "data": {
            "operations": [
                {
                    "id": "model",
                    "operation": "compute.electronic",
                    "inputs": inputs,
                    "for": ["delivery"],
                },
                {"id": "measurement", "operation": "acquire", "source": "asd", "for": ["delivery"]},
            ]
        },
        "delivery": {"quantities": {"targets": {"level": request.document()}}},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")

    def acquire(job, out):
        snapshot = write_snapshot(
            out,
            "state_property",
            {"provider": "reviewed-synthetic-test"},
            [
                {
                    "species": request.target,
                    "phase": "gas",
                    "property": request.quantity,
                    "value": 11.5,
                    "unit": "eV",
                    "definition": "level_energy_above_ground",
                    "related_state": request.related_state,
                    "status": "reviewed",
                    "review_scope": [request.quantity],
                    "candidate_scope": "reference_only",
                }
            ],
        )
        return operation_result(job, {"snapshot": snapshot})

    def forbidden(*_args, **_kwargs):
        pytest.fail("an unsupported calculation must not execute")

    monkeypatch.setattr(runner, "acquire_job", acquire)
    monkeypatch.setattr(runner, "calculate_job", forbidden)
    result = runner.run(Config.load(path, out=tmp_path / "run"))
    assert result.complete, required_run_quantities(result)
    assert [provider["id"] for provider in result.report["providers"]] == ["measurement"]
    assert [value["status"] for value in required_run_quantities(result).values()] == ["available"]


@pytest.mark.parametrize(
    ("ground", "upper"),
    [
        (
            "CO@ground;structure=smiles:[13C-]#[O+]",
            "CO@a3Pi;structure=smiles:[C]=O",
        ),
        (
            "C2H6O@ground;structure=smiles:CCO",
            "C2H6O@a3Pi;structure=smiles:COC",
        ),
    ],
)
def test_electronic_pair_scope_preserves_nuclides_and_nuclear_connectivity(ground, upper):
    request = DataRequest(upper, "excitation_energy_eV", ground)
    jobs, blocked = resolver.prepare_jobs("electronic", (request,), {})
    assert not jobs
    assert [attempt.status for attempt in blocked] == ["identity_unresolved"]


def test_electronic_pair_accepts_different_lewis_assignments_of_the_same_nuclei(
    tmp_path, monkeypatch, engine_producer
):
    ground = "CO@ground;structure=smiles:[C-]#[O+]"
    upper = "CO@a3Pi;structure=smiles:[C]=O"
    request = DataRequest(upper, "excitation_energy_eV", ground)
    _, inputs = _term_inputs({"C": 1, "O": 1})
    declarations = tuple(inputs["states"].values())
    inputs["states"] = {ground: declarations[0], upper: declarations[1]}

    class Backend:
        engine = SimpleNamespace(__version__="nuclear-pair-test")

        def __init__(self, *_args, **_kwargs):
            pass

        def options(self, _geometry):
            return {}

        def minimum(self, geometry, log):
            log.write_text("synthetic molecular endpoint", encoding="utf-8")
            triplet = geometry.multiplicity == 3
            return StationaryPoint(
                -100.0 + (0.04 if triplet else 0),
                (800.0,) if triplet else (1000.0,),
                tuple((0, 0, index * 2.0) for index in range(len(geometry.atoms))),
                (12.0, 15.99491461957),
                2.0 if triplet else 0.0,
            )

    monkeypatch.setattr(electronic, "Psi4", Backend)
    result = resolver.resolve("electronic", (request,), inputs, tmp_path / "result")
    assert [attempt.status for attempt in result.attempts] == ["produced"]
    catalog = EvidenceCatalog.load_paths((result.artifacts["snapshot"],))
    (declaration,) = catalog.state_records
    qualified = record_for_use(catalog, declaration)
    assert qualified.checked_quantities == {"excitation_energy_eV"}
    assert qualified.properties["excitation_energy_eV"].value == pytest.approx(1.07606, abs=1e-5)


def _triplet_run(tmp_path, monkeypatch, triplet_spin, structure=None):
    geometry = {"atoms": ["H", "F"], "geometry": [[0, 0, 0], [0, 0, 1]], "units": "angstrom"}
    ground = geometry | {"state": "HF", "multiplicity": 1, "electronic_state": "X1Sigma"}
    triplet = geometry | {
        "state": "HF@a3Sigma",
        "multiplicity": 3,
        "electronic_state": "a3Sigma",
    }
    if structure is not None:
        ground["state"] = "HF@ground;structure=smiles:" + structure
        triplet["state"] += ";structure=smiles:" + structure
    job = tmp_path / "job.yaml"
    job.write_text(
        yaml.safe_dump(
            {
                "model": {"method": "hf", "basis": "cc-pvdz"},
                "ground": ground,
                "lowest_triplet": triplet,
            }
        ),
        encoding="utf-8",
    )

    point = StationaryPoint(-100.0, (1000.0,), ((0, 0, 0), (0, 0, 2)), (1.0, 19.0), 0.0)

    class Backend:
        def __init__(self, *_args, **_kwargs):
            self.engine = SimpleNamespace(__version__="test")

        def options(self, _geometry):
            return {}

        def minimum(self, geometry, path: Path):
            path.write_text("test endpoint", encoding="utf-8")
            if geometry.multiplicity == 3:
                return replace(
                    point, energy_hartree=-99.96, frequencies_cm=(800.0,), spin_squared=triplet_spin
                )
            return point

    def skip_geometry_check(*_args, **_kwargs):
        return None

    monkeypatch.setattr(electronic, "Psi4", Backend)
    monkeypatch.setattr(electronic, "match_geometry", skip_geometry_check)
    monkeypatch.setattr(states, "match_geometry", skip_geometry_check)
    out = tmp_path / "result"
    exit_code = electronic.run_job(job, out, threads=1, memory="1 GiB")
    return out, exit_code


@pytest.mark.parametrize("triplet_spin", [2.002, 2.2])
def test_electronic_gap_stages_only_a_spin_qualified_term(
    tmp_path, monkeypatch, triplet_spin, renamed_calculation_snapshot
):
    out, exit_code = _triplet_run(tmp_path, monkeypatch, triplet_spin)
    assert (out / "electronic.json").is_file()
    if triplet_spin > 2.05:
        assert exit_code == 1
        assert not (out / "snapshot.yaml").exists()
        assert "reference determinant fails" in (out / "electronic.json").read_text()
        return
    assert exit_code == 0
    catalog = EvidenceCatalog.load_paths((out / "snapshot.yaml",))
    (declaration,) = catalog.state_records
    record = record_for_use(catalog, declaration)
    prop = record.properties["excitation_energy_eV"]
    assert prop.value == pytest.approx(1.07606, abs=1e-5)
    assert prop.related_state == "HF@ground"
    assert prop.definition == "adiabatic_0k_term_gap"
    assert not prop.reviewed_for("excitation_energy_eV")
    assert record.checked_quantities == frozenset({"excitation_energy_eV"})
    assert record.candidate_scope == "reference_only"
    renamed = EvidenceCatalog.load_paths((renamed_calculation_snapshot(out / "snapshot.yaml"),))
    assert (
        record_for_use(renamed, renamed.state_records[0]).checked_quantities
        == record.checked_quantities
    )


def test_prepared_and_native_electronic_jobs_retain_the_same_qualified_gap(
    tmp_path, monkeypatch, engine_producer
):
    direct, code = _triplet_run(tmp_path, monkeypatch, 2.002)
    assert code == 0
    native = yamlio.load((tmp_path / "job.yaml").read_bytes())
    ground, upper = native["ground"], native["lowest_triplet"]
    request = DataRequest(upper["state"], "excitation_energy_eV", ground["state"])
    result = resolver.resolve(
        "electronic",
        (request,),
        {
            "state_model": "lowest_triplet",
            "model": native["model"],
            "states": {
                item["state"]: {key: value for key, value in item.items() if key != "state"}
                for item in (ground, upper)
            },
        },
        tmp_path / "prepared",
    )
    assert [attempt.status for attempt in result.attempts] == ["produced"]
    expected = json.loads((direct / "electronic.json").read_bytes())["excitation_energy_eV"]
    catalog = EvidenceCatalog.load_paths((result.artifacts["snapshot"],))
    (declaration,) = catalog.state_records
    qualified = record_for_use(catalog, declaration)
    assert qualified.properties["excitation_energy_eV"].value == expected
    assert qualified.checked_quantities == {"excitation_energy_eV"}
    assert declaration.status == "imported"


@pytest.mark.parametrize(
    ("state", "qualified"),
    [
        ("HF@a3Sigma;structure=smiles:[H]F", True),
        ("HF@a3Sigma;structure=smiles:[2H]F", False),
        ("HF@b3Sigma;structure=smiles:[H]F", False),
    ],
)
def test_electronic_original_matches_verified_target_alias_without_reassigning_state_or_nuclide(
    tmp_path, monkeypatch, state, qualified
):
    pytest.importorskip("rdkit.Chem")
    out, code = _triplet_run(tmp_path, monkeypatch, 2.002, structure="F")
    assert code == 0
    snapshot = out / "snapshot.yaml"
    document = yamlio.load(snapshot.read_bytes())
    record = document["records"][0]
    record["species"] = state
    record["related_state"] = "HF@ground;structure=smiles:[H]F"
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    catalog = EvidenceCatalog.load_paths((snapshot,))
    bound = record_for_use(catalog, catalog.state_records[0])
    assert bool(bound.checked_quantities) is qualified


@pytest.mark.parametrize("upper_result", ["isolated", "split", "outside"])
def test_singlet_pi_stages_only_an_isolated_relaxed_term(tmp_path, monkeypatch, upper_result):
    geometry = {"atoms": ["C", "O"], "units": "angstrom", "multiplicity": 1}
    ground = geometry | {
        "state": "CO",
        "geometry": [[0, 0, 0], [0, 0, 1.132]],
        "electronic_state": "X1Sigma+",
    }
    upper = geometry | {
        "state": "CO@A1Pi",
        "geometry": [[0, 0, 0], [0, 0, 1.24]],
        "electronic_state": "A1Pi",
    }
    job = tmp_path / "job.yaml"
    job.write_text(
        yaml.safe_dump(
            {
                "model": {"method": "eom-ccsd", "basis": "cc-pvtz"},
                "ground": ground,
                "lowest_singlet_pi": upper,
                "bond_step_angstrom": 0.04,
            }
        ),
        encoding="utf-8",
    )

    def energy(_backend, geo, log, root):
        log.write_text("radial endpoint", encoding="utf-8")
        radius = geo.coordinates[1][2]
        if root is None:
            value = -110.0 + (radius - 1.132) ** 2
            return value, (12.0, 16.0), value
        minimum = 1.34 if upper_result == "outside" else 1.24
        shift = 0.005 if upper_result == "split" and root == (4, 1) else 0
        root_spacing = 0.2 if root == (3, 2) else 0
        return -109.7 + (radius - minimum) ** 2 + shift + root_spacing, (12.0, 16.0), -110.0

    monkeypatch.setattr(diatomic_eom, "_energy", energy)
    monkeypatch.setattr(diatomic_eom, "match_geometry", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(states, "match_geometry", lambda *_args, **_kwargs: None)
    backend = SimpleNamespace(engine=SimpleNamespace(__version__="test"))
    monkeypatch.setattr(electronic, "Psi4", lambda *_args, **_kwargs: backend)
    out = tmp_path / "result"
    exit_code = electronic.run_job(job, out, threads=1, memory="1 GiB")
    report = (out / "electronic.json").read_text(encoding="utf-8")
    if upper_result != "isolated":
        assert exit_code == 1
        assert not (out / "snapshot.yaml").exists()
        message = "degenerate B1/B2" if upper_result == "split" else "bracket a local minimum"
        assert message in report
        return
    assert exit_code == 0
    assert "next_b1_hartree" in report
    catalog = EvidenceCatalog.load_paths((out / "snapshot.yaml",))
    (declaration,) = catalog.state_records
    record = record_for_use(catalog, declaration)
    prop = record.properties["excitation_energy_eV"]
    assert prop.value == pytest.approx(8.1634, abs=1e-4)
    assert prop.related_state == "CO@ground"
    assert prop.definition == "adiabatic_0k_term_gap"
    assert not prop.reviewed_for("excitation_energy_eV")
    assert record.checked_quantities == frozenset({"excitation_energy_eV"})


@pytest.mark.parametrize(
    "damage", ["spin", "empty_output", "gap", "boolean_input_spin", "odd_electron_endpoints"]
)
def test_electronic_checked_use_reconstructs_originals_even_with_consistent_labels(
    tmp_path, monkeypatch, damage
):
    out, exit_code = _triplet_run(tmp_path, monkeypatch, 2.002)
    assert exit_code == 0
    snapshot = out / "snapshot.yaml"
    document = yamlio.load(snapshot.read_bytes())
    report = json.loads((out / "electronic.json").read_bytes())
    record = document["records"][0]
    if damage == "spin":
        report["lowest_triplet"]["spin_squared"] = 100
        record["source_declaration"]["terms"]["lowest_triplet"]["spin_squared"] = 100
    elif damage == "empty_output":
        report["ground"]["output"] = []
        record["source_declaration"]["terms"]["ground"]["output"] = []
        record["calculation_assets"] = [
            asset for asset in record["calculation_assets"] if asset["path"] != "logs/ground.out"
        ]
    elif damage == "gap":
        report["excitation_energy_eV"] += 1
        report["electronic_gap_eV"] += 1
        record["value"] += 1
        record["source_declaration"]["electronic_gap_eV"] += 1
    else:
        job = out / "job.yaml"
        native = yamlio.load(job.read_bytes())
        if damage == "boolean_input_spin":
            native["ground"]["multiplicity"] = True
        else:
            for role, target in (("ground", "CH@ground"), ("lowest_triplet", "CH@a3Sigma")):
                native[role].update(state=target, atoms=["C", "H"])
                report[role].update(state=target, masses_amu=[12.0, 1.007825])
                record["source_declaration"]["terms"][role]["state"] = target
            record.update(species="CH@a3Sigma", related_state="CH@ground")
        original = yamlio.dump(native).encode()
        job.write_bytes(original)
        digest = sha256(original).hexdigest()
        report["input"]["sha256"] = digest
        record["source_declaration"]["input"]["sha256"] = digest
        for asset in record["calculation_assets"]:
            if asset["path"] == "job.yaml":
                asset["sha256"] = digest
    raw = json.dumps(report).encode()
    (out / "electronic.json").write_bytes(raw)
    digest = sha256(raw).hexdigest()
    record["source_declaration"]["report"]["sha256"] = digest
    for asset in record["calculation_assets"]:
        if asset["path"] == "electronic.json":
            asset["sha256"] = digest
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    catalog = EvidenceCatalog.load_paths((snapshot,))
    loaded = record_for_use(catalog, catalog.state_records[0])
    assert not loaded.checked_quantities
    assert not loaded.properties["excitation_energy_eV"].reviewed_for("excitation_energy_eV")
