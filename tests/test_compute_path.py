from __future__ import annotations

import json
from contextlib import nullcontext
from dataclasses import replace
from types import SimpleNamespace

import pytest
from quantity_helpers import record_for_use

from reactgen import yamlio
from reactgen.case import RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen.geometry import aligned_displacement
from reactgen.units import energy_eV
from reactgen_compute import path, states
from reactgen_compute.observables import write_result
from reactgen_compute.psi4 import StationaryPoint


def _input() -> dict:
    atom = {"atoms": ["H"], "geometry": [[0, 0, 0]], "units": "bohr", "multiplicity": 2}
    return {
        "model": {"method": "hf", "basis": "cc-pvdz"},
        "states": {
            "H": atom | {"electronic_state": "ground doublet atom"},
            "H2": atom
            | {
                "atoms": ["H", "H"],
                "geometry": [[0, 0, 0], [0, 0, 1.4]],
                "multiplicity": 1,
                "electronic_state": "X singlet",
            },
        },
        "saddle": atom
        | {
            "atoms": ["H", "H", "H"],
            "geometry": [[0, 0, -1.8], [0, 0, 0], [0, 0, 1.8]],
            "charge": 0,
        },
        "reaction": {
            "reactants": [{"state": "H2", "atoms": [1, 2]}, {"state": "H", "atoms": [3]}],
            "products": [{"state": "H2", "atoms": [2, 3]}, {"state": "H", "atoms": [1]}],
        },
    }


def _mapped_input(variation):
    document = _input()
    if variation == "isotope_exchange":
        hydrogen = "H@ground;structure=smiles:[1H]"
        h2 = "H2@ground;structure=smiles:[1H][1H]"
        deuterium = "H@ground;structure=smiles:[2H]"
        hd = "H2@ground;structure=smiles:[1H][2H]"
        atom, molecule = document["states"]["H"], document["states"]["H2"]
        document["states"] = {
            hydrogen: atom | {"mass_numbers": [1]},
            h2: molecule | {"mass_numbers": [1, 1]},
            deuterium: atom | {"mass_numbers": [2]},
            hd: molecule | {"mass_numbers": [1, 2]},
        }
        document["saddle"]["mass_numbers"] = [1, 1, 2]
        document["reaction"] = {
            "reactants": [{"state": h2, "atoms": [1, 2]}, {"state": deuterium, "atoms": [3]}],
            "products": [{"state": hd, "atoms": [2, 3]}, {"state": hydrogen, "atoms": [1]}],
        }
    return document


def _check_path_snapshot(output, variation, renamed_calculation_snapshot):
    if variation != "isotope_exchange":
        assert not (output / "snapshot.yaml").exists()
        return
    catalog = EvidenceCatalog.load_paths((output / "snapshot.yaml",))
    expected = frozenset({"electronic_barrier_eV", "zero_point_corrected_barrier_eV"})
    assert len(catalog.reaction_records) == 2
    assert all(
        record_for_use(catalog, record).checked_quantities == expected
        for record in catalog.reaction_records
    )
    renamed = EvidenceCatalog.load_paths((renamed_calculation_snapshot(output / "snapshot.yaml"),))
    assert all(
        record_for_use(renamed, record).checked_quantities == expected
        for record in renamed.reaction_records
    )


def _irc_original(saddle, direction, variation):
    start, energy = saddle.geometry_bohr, saddle.energy_hartree
    first = ((0.0, 0.0, -1.8), (0.0, 0.0, -0.1), (0.0, 0.0, 1.8))
    left = ((10.0, 2.0, 0.0), (11.4, 2.0, 0.0), (16.0, 2.0, 0.0))
    right = ((5.0, 3.0, 0.0), (10.0, 3.0, 0.0), (11.4, 3.0, 0.0))
    step, endpoint = 1, left
    if direction == "backward":
        step, endpoint = -1, left if variation == "same_endpoint" else right
        if variation != "same_departure":
            first = ((0.0, 0.0, -1.8), (0.0, 0.0, 0.1), (0.0, 0.0, 1.8))
        if variation == "different_start_geometry":
            start = ((0.0, 0.0, -1.81), (0.0, 0.0, 0.0), (0.0, 0.0, 1.8))
        if variation == "different_start_energy":
            energy += 0.01
        if variation == "no_departure":
            first = start
    return {
        "success": True,
        "extras": {
            "irc_rxn_path": [
                {"step_number": 0, "energy": energy, "x": start},
                {"step_number": step, "x": first},
                {"step_number": step * 2, "x": endpoint},
                {"step_number": step * 3, "x": left},
            ]
        },
        "final_geometry": endpoint,
    }


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"multiplicity": 4}, "cannot couple to the declared saddle multiplicity"),
        ({"mass_numbers": [None, None, 2]}, "disagrees with saddle elements and isotopes"),
        ({"charge": 1}, "does not conserve charge"),
    ],
)
def test_barrier_rejects_invalid_mapped_surface(monkeypatch, change, message):
    monkeypatch.setattr(states, "match_geometry", lambda *_a, **_kw: None)
    doc = _input()
    doc["saddle"].update(change)
    with pytest.raises(ValueError, match=message):
        path.BarrierInput.from_document(doc)


@pytest.mark.parametrize(
    ("variation", "failure_stage"),
    [
        ("valid", None),
        ("isotope_exchange", None),
        ("same_endpoint", "endpoint_assignment"),
        ("different_start_geometry", "irc-backward"),
        ("different_start_energy", "irc-backward"),
        ("no_departure", "irc-backward"),
        ("same_departure", "irc_departure"),
        ("contaminated_endpoint", "endpoint:H@ground"),
        ("contaminated_saddle", "saddle"),
    ],
)
def test_barrier_needs_opposed_paths_from_the_saddle_with_matching_endpoints(
    tmp_path, monkeypatch, variation, failure_stage, renamed_calculation_snapshot
):
    monkeypatch.setattr(states, "match_geometry", lambda *_a, **_kw: None)
    monkeypatch.setattr(path, "match_geometry", lambda *_a, **_kw: None)
    atom = StationaryPoint(
        -0.50, (), ((0.0, 0.0, 0.0),), (1.0,), 1.0 if variation == "contaminated_endpoint" else 0.75
    )
    diatom = StationaryPoint(-1.10, (4400.0,), ((0.0, 0.0, 0.0), (0.0, 0.0, 1.4)), (1.0, 1.0), 0.0)
    saddle = StationaryPoint(
        -1.58,
        (-2000.0, 850.0, 850.0, 1900.0),
        ((0.0, 0.0, -1.8), (0.0, 0.0, 0.0), (0.0, 0.0, 1.8)),
        {"isotope_exchange": (1.0, 1.0, 2.0)}.get(variation, (1.0, 1.0, 1.0)),
        1.0 if variation == "contaminated_saddle" else 0.75,
    )
    chem = SimpleNamespace(
        __version__="test", covalentradii=SimpleNamespace(get=lambda *_a, **_k: 0.5858)
    )
    opt = SimpleNamespace(__version__="test")
    real_import = path.import_module
    monkeypatch.setattr(
        path,
        "import_module",
        lambda name: {"optking": opt, "qcelemental": chem}.get(name) or real_import(name),
    )

    def make_backend(*_args, **_kwargs):
        def stationary_point(*_args, **_kwargs):
            (tmp_path / "report" / "raw" / "reactgen-saddle.1.hess").write_text("test")
            (tmp_path / "report" / "raw" / "saddle.out").write_text("native saddle log")
            return saddle

        def minimum(geometry, log):
            log.write_text("native endpoint log")
            point = {1: atom, 2: diatom}[len(geometry.atoms)]
            return replace(
                point, masses_amu=tuple(2.0 if mass == 2 else 1.0 for mass in geometry.mass_numbers)
            )

        return SimpleNamespace(
            engine=SimpleNamespace(__version__="test"),
            minimum=minimum,
            calculation=lambda *_args, **_kwargs: nullcontext(),
            stationary_point=stationary_point,
        )

    def trace(_backend, _saddle, _hessian, _raw, direction, _points):
        original = _irc_original(saddle, direction, variation)
        stage = _raw / f"irc-{direction}"
        stage.mkdir()
        (stage / "optking.json").write_text(json.dumps(original))
        return path.accepted_irc_branch(original, 3)

    monkeypatch.setattr(path, "Psi4", make_backend)
    monkeypatch.setattr(path, "_trace", trace)
    input_path = tmp_path / "job.yaml"
    document = _mapped_input(variation)
    input_path.write_text(yamlio.dump(document), encoding="utf-8")
    output = tmp_path / "report"
    exit_code = path.run_job(input_path, output, threads=2, memory="1 GiB")
    result = json.loads((output / "barrier.json").read_text(encoding="utf-8"))
    assert (output / "raw" / "job.yaml").read_bytes() == input_path.read_bytes()
    assert "raw/job.yaml" in result["raw_sha256"]
    # The mapped H permutation shares its material equation with elastic H + H2;
    # neither that path nor an unsuccessful job supplies an equation-level value.
    _check_path_snapshot(output, variation, renamed_calculation_snapshot)
    spin_failure = variation.startswith("contaminated_")
    assert ("spin-purity" in result.get("reason", "")) == spin_failure
    forward = result.get("irc_endpoint_checks", {}).get("forward", {})
    assert bool(forward.get("reactants", {}).get("matches")) is (not spin_failure)
    if failure_stage:
        assert exit_code == 1
        assert result["status"] == "unresolved"
        assert result["stage"] == failure_stage
        assert "energies" not in result
    else:
        assert exit_code == 0
        assert result["status"] == "calculated"
        assert result["irc_endpoint_checks"]["backward"]["products"]["matches"]
        assert result["irc_first_displacement_cosine"] == pytest.approx(-1.0)
        energies = result["energies"]
        electronic = energy_eV(0.02, "Hartree")
        zpe_correction = energy_eV((850 + 850 + 1900 - 4400) / 2, "cm^-1")
        assert electronic is not None
        assert zpe_correction is not None
        assert energies["forward_barrier"]["electronic_eV"] == pytest.approx(electronic)
        assert energies["forward_barrier"]["electronic_plus_harmonic_zpe_eV"] == pytest.approx(
            electronic + zpe_correction
        )
        assert energies["reaction_energy"]["electronic_eV"] == pytest.approx(0.0)


def test_barrier_snapshot_uses_each_direction_and_separated_reference():
    job = SimpleNamespace(
        reactants=(path.Fragment("H2", (0, 1)), path.Fragment("F", (2,))),
        products=(path.Fragment("H", (0,)), path.Fragment("FH", (1, 2))),
    )
    values = {
        "status": "calculated",
        "path_id": "input-and-mapping-digest",
        "energies": {
            "forward_barrier": {"electronic_eV": -0.01, "electronic_plus_harmonic_zpe_eV": 0.0},
            "reverse_barrier": {"electronic_eV": 0.25, "electronic_plus_harmonic_zpe_eV": 0.22},
        },
    }
    (left, forward), (right, reverse) = path._path_quantities(job, values)
    assert left == "F + H2 -> FH + H"
    assert right == "FH + H -> F + H2"
    assert forward["electronic_barrier_eV"] == {
        "value": -0.01,
        "definition": "separated_reactants",
        "reaction_conditions": {"path_id": values["path_id"], "direction": "forward"},
    }
    assert reverse["zero_point_corrected_barrier_eV"] == {
        "value": 0.22,
        "definition": "separated_reactants",
        "reaction_conditions": {"path_id": values["path_id"], "direction": "reverse"},
    }


def test_proper_rotation_fit_preserves_scale_atom_order_and_handedness():
    tetrahedron = ((0, 0, 0), (1, 0, 0), (0, 2, 0), (0, 0, 3))
    rotated = tuple((10 - y, 20 + x, 30 + z) for x, y, z in tetrahedron)
    assert aligned_displacement(tetrahedron, rotated) == pytest.approx((0, 0), abs=1e-12)
    assert aligned_displacement(((0, 0, 0),), ((7, 8, 9),)) == (0, 0)
    assert aligned_displacement(((0, 0, 0), (1, 0, 0)), ((3, 4, 5), (3, 5, 5))) == pytest.approx(
        (0, 0), abs=1e-12
    )
    mirrored = tuple((-x, y, z) for x, y, z in tetrahedron)
    assert aligned_displacement(tetrahedron, mirrored)[0] > 0.1
    assert aligned_displacement(tetrahedron, tetrahedron[::-1])[0] > 0.1
    assert (
        aligned_displacement(tetrahedron, tuple(tuple(2 * v for v in row) for row in tetrahedron))[
            0
        ]
        > 0.1
    )


def test_reaction_quantity_publication_binds_only_the_declared_direction(tmp_path):
    target = RequestedReaction("H2 -> 2 H", "dissociation", "declared_environment")
    quantities = tuple(
        (
            equation,
            {
                "electronic_barrier_eV": {
                    "value": 0.3,
                    "definition": "separated_reactants",
                    "reaction_conditions": {"path_id": "fixture", "direction": direction},
                }
            },
        )
        for direction, equation in (("forward", target.equation), ("reverse", "2 H -> H2"))
    )
    report = tmp_path / "matching" / "barrier.json"
    write_result(
        report,
        {"target": target.document()},
        collection="gas_phase_mapped_barriers",
        quantities=quantities,
        calculation={},
        target=target,
    )
    catalog = EvidenceCatalog.load_paths((report.parent / "snapshot.yaml",))
    forward, reverse = (record_for_use(catalog, record) for record in catalog.reaction_records)
    assert (forward.process, forward.stabilization) == (target.process, target.stabilization)
    assert reverse.process != target.process
    assert reverse.stabilization is None
    assert not forward.checked_quantities
    assert not reverse.checked_quantities
    wrong = tmp_path / "mismatched" / "barrier.json"
    with pytest.raises(ValueError, match="declared target"):
        write_result(
            wrong,
            {},
            collection="gas_phase_mapped_barriers",
            quantities=quantities,
            calculation={},
            target=RequestedReaction("HF -> H + F", "dissociation"),
        )
    assert not wrong.exists()
