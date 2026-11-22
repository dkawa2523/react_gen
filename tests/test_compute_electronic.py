"""A local model gap stays a reference-only property of the selected term."""

import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from reactgen import yamlio
from reactgen.evidence import EvidenceCatalog
from reactgen_compute import diatomic_eom, electronic, states
from reactgen_compute.psi4 import StationaryPoint


def _triplet_run(tmp_path, monkeypatch, triplet_spin):
    geometry = {"atoms": ["H", "F"], "geometry": [[0, 0, 0], [0, 0, 1]], "units": "angstrom"}
    ground = geometry | {"state": "HF", "multiplicity": 1, "electronic_state": "X1Sigma"}
    triplet = geometry | {
        "state": "HF@a3Sigma",
        "multiplicity": 3,
        "electronic_state": "a3Sigma",
    }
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
def test_electronic_gap_stages_only_a_spin_qualified_term(tmp_path, monkeypatch, triplet_spin):
    out, exit_code = _triplet_run(tmp_path, monkeypatch, triplet_spin)
    assert (out / "electronic.json").is_file()
    if triplet_spin > 2.05:
        assert exit_code == 1
        assert not (out / "snapshot.yaml").exists()
        assert "reference determinant fails" in (out / "electronic.json").read_text()
        return
    assert exit_code == 0
    catalog = EvidenceCatalog.load_paths((out / "snapshot.yaml",))
    (record,) = catalog.state_records
    prop = record.properties["excitation_energy_eV"]
    assert prop.value == pytest.approx(1.07606, abs=1e-5)
    assert prop.related_state == "HF@ground"
    assert prop.definition == "adiabatic_0k_term_gap"
    assert not prop.reviewed_for("excitation_energy_eV")
    assert record.checked_quantities == frozenset({"excitation_energy_eV"})
    assert record.candidate_scope == "reference_only"
    assert record.checked_quantities == frozenset({"excitation_energy_eV"})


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
    (record,) = catalog.state_records
    prop = record.properties["excitation_energy_eV"]
    assert prop.value == pytest.approx(8.1634, abs=1e-4)
    assert prop.related_state == "CO@ground"
    assert prop.definition == "adiabatic_0k_term_gap"
    assert not prop.reviewed_for("excitation_energy_eV")
    assert record.checked_quantities == frozenset({"excitation_energy_eV"})


@pytest.mark.parametrize("damage", ["spin", "empty_output", "gap"])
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
    else:
        report["excitation_energy_eV"] += 1
        report["electronic_gap_eV"] += 1
        record["value"] += 1
        record["source_declaration"]["electronic_gap_eV"] += 1
    raw = json.dumps(report).encode()
    (out / "electronic.json").write_bytes(raw)
    digest = sha256(raw).hexdigest()
    record["source_declaration"]["report"]["sha256"] = digest
    for asset in record["calculation_assets"]:
        if asset["path"] == "electronic.json":
            asset["sha256"] = digest
    snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    (loaded,) = EvidenceCatalog.load_paths((snapshot,)).state_records
    assert not loaded.checked_quantities
    assert not loaded.properties["excitation_energy_eV"].reviewed_for("excitation_energy_eV")
