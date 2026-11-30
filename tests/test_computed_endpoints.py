"""Verify staged quantities and prevent modeled values from asserting occurrence."""

import json
from collections import Counter
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from quantity_helpers import record_for_use

from reactgen.chemistry import candidate_state, state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.stationary_models import zero_point_eV
from reactgen.structure import StructureUnavailable, bind_structure, charge_target_correspondence
from reactgen_compute import endpoints, states
from reactgen_compute.archive import read_endpoint_report
from reactgen_compute.psi4 import BackendError, Geometry, Psi4, StationaryPoint


@pytest.mark.parametrize(
    ("atoms", "coordinates", "declared", "opposite", "unassigned"),
    [
        (
            ("C", "F", "Cl", "Br", "H"),
            (
                (0, 0, 0),
                (0.8, 0.8, 0.8),
                (-1.03, -1.03, 1.03),
                (-1.12, 1.12, -1.12),
                (0.63, -0.63, -0.63),
            ),
            "[C@H](F)(Cl)Br",
            "[C@@H](F)(Cl)Br",
            "C(F)(Cl)Br",
        ),
        (
            ("C", "C", "F", "F", "H", "H"),
            (
                (-0.66, 0, 0),
                (0.66, 0, 0),
                (-1.34, 1.18, 0),
                (1.34, -1.18, 0),
                (-1.2, -0.94, 0),
                (1.2, 0.94, 0),
            ),
            "F/C=C/F",
            "F/C=C\\F",
            "FC=CF",
        ),
    ],
)
def test_geometry_requires_agreement_with_declared_stereoisomer(
    atoms, coordinates, declared, opposite, unassigned
):
    pytest.importorskip("rdkit.Chem")
    geometry = Geometry(atoms[::-1], coordinates[::-1], "angstrom", 0, 1, (None,) * len(atoms))

    def check(smiles):
        state = candidate_state(dict(Counter(atoms)), 0, structure=f"smiles:{smiles}")
        states.match_geometry(state, geometry, geometry.coordinates, units="angstrom")

    check(declared)
    with pytest.raises(ValueError, match="contradicts the declared stereochemistry"):
        check(opposite)
    with pytest.raises(ValueError, match="specify the tetrahedral and double-bond stereochemistry"):
        check(unassigned)


def test_perpendicular_double_bond_ligands_have_no_verified_ez_assignment():
    pytest.importorskip("rdkit.Chem")
    atoms = ("C", "C", "F", "F", "H", "H")
    coordinates = (
        (-0.66, 0, 0),
        (0.66, 0, 0),
        (-1.34, 1.18, 0),
        (1.34, 0, 1.18),
        (-1.2, -0.94, 0),
        (1.2, 0, -0.94),
    )
    geometry = Geometry(atoms, coordinates, "angstrom", 0, 1, (None,) * len(atoms))
    state = candidate_state(dict(Counter(atoms)), 0, structure="smiles:F/C=C/F")
    with pytest.raises(ValueError, match="Cartesian stereochemistry is indeterminate"):
        states.match_geometry(state, geometry, geometry.coordinates, units="angstrom")


def test_charge_step_keeps_the_stereoisomer():
    pytest.importorskip("rdkit.Chem")
    composition = {"H": 2, "C": 2, "F": 2, "O": 1}
    neutral = candidate_state(composition, 0, structure="smiles:F/C=C/OF")
    same = candidate_state(composition, 1, structure="smiles:F/C=C/[O+]F")
    opposite = candidate_state(composition, 1, structure="smiles:F/C=C\\[O+]F")
    assert charge_target_correspondence(neutral, same) is True
    assert charge_target_correspondence(neutral, opposite) is None


def test_relative_stereo_stays_unsupported_during_graph_binding():
    pytest.importorskip("rdkit.Chem")
    state = candidate_state({"C": 1, "H": 1, "F": 1, "Cl": 1, "Br": 1}, 0)
    with pytest.raises(StructureUnavailable, match="enhanced stereo groups"):
        bind_structure(state, "[C@H](F)(Cl)Br |&1:0|")


def test_coordinate_override_reaches_only_molecular_minimum_options(monkeypatch, tmp_path):
    calls = []

    @contextmanager
    def calculation(self, output, geometry, **options):
        calls.append(options)
        yield

    backend = object.__new__(Psi4)
    backend.optimization_coordinates = "cartesian"
    monkeypatch.setattr(Psi4, "calculation", calculation)
    monkeypatch.setattr(
        Psi4, "stationary_point", lambda self, geometry: SimpleNamespace(frequencies_cm=())
    )
    atom = Geometry(("H",), ((0.0, 0.0, 0.0),), "bohr", 0, 2, (None,))
    molecule = Geometry(("H", "H"), ((0.0, 0.0, 0.0), (0.0, 0.0, 1.0)), "bohr", 0, 1, (None, None))
    backend.minimum(atom, tmp_path / "atom.out")
    backend.minimum(molecule, tmp_path / "molecule.out")
    assert calls == [{}, {"optking__opt_coordinates": "cartesian"}]


def test_atomic_energy_job_preserves_qualification_and_calculation_artifacts(tmp_path, monkeypatch):
    calls = []

    class TestBackend:
        engine = SimpleNamespace(__version__="test")

        def __init__(self, *args, **kwargs):
            pass

        def minimum(self, geometry, log: Path):
            calls.append(geometry.charge)
            log.write_text(f"retained raw result for charge {geometry.charge}", encoding="utf-8")
            value = {-1: -100.125, 0: -100.0, 1: -99.5}[geometry.charge]
            spin_squared = {-1: 0.0, 0: 0.75, 1: 2.0}[geometry.charge]
            return StationaryPoint(value, (), ((0.0, 0.0, 0.0),), (19.0,), spin_squared)

        def options(self, geometry):
            return {"reference": "rks" if geometry.multiplicity == 1 else "uks"}

    monkeypatch.setattr(endpoints, "Psi4", TestBackend)
    job = tmp_path / "request.yaml"
    state = {
        "atoms": ["F"],
        "units": "angstrom",
        "geometry": [[0, 0, 0]],
        "electronic_state": "declared term",
    }
    job.write_text(
        yaml.safe_dump(
            {
                "model": {"method": "wb97x-d3", "basis": "def2-tzvpd"},
                "states": {
                    name: state | {"multiplicity": spin}
                    for name, spin in (
                        ("F", 2),
                        ("F-", 1),
                        ("F+", 3),
                    )
                },
                "quantities": [
                    {"quantity": "ionization_energy_eV", "state": "F", "related_state": "F+"},
                    {"quantity": "electron_affinity_eV", "state": "F", "related_state": "F-"},
                    {
                        "quantity": "delta_e_eV",
                        "reaction": "e + F -> F+ + 2 e",
                        "process": "ionization",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    output = tmp_path / "run"
    assert endpoints.run_job(job, output) == 0
    assert sorted(calls) == [-1, 0, 1]
    report, _ = read_endpoint_report(output / "report.json")
    values = report["quantities"]
    assert [item["value"] for item in values] == pytest.approx(
        [0.5 * endpoints.HARTREE_EV, 0.125 * endpoints.HARTREE_EV, 0.5 * endpoints.HARTREE_EV]
    )
    catalog = EvidenceCatalog.load_paths((output / "snapshot.yaml",))
    assert catalog.attested_candidates() == []
    assert catalog.declared_states(nomination_only=True) == ()
    for declaration in catalog.state_records:
        record = record_for_use(catalog, declaration)
        for name, prop in record.properties.items():
            assert prop.method == "calculated"
            assert not prop.reviewed_for(name)
            assert record.endpoint_series == (
                name,
                record.calculation_assets[-1].sha256,
                "baseline",
            )
    (output / "logs" / "001.out").write_text("altered", encoding="utf-8")
    with pytest.raises(ValueError, match="checksum mismatch"):
        read_endpoint_report(output / "report.json")


@pytest.mark.parametrize("archives", [["Ar"], ["Ar@ground"]])
def test_endpoint_archive_uses_the_same_state_identity_as_geometry_inputs(archives):
    job = {
        "model": {"method": "hf", "basis": "sto-3g"},
        "states": {
            "Ar": {
                "atoms": ["Ar"],
                "geometry": [[0, 0, 0]],
                "units": "angstrom",
                "multiplicity": 1,
                "electronic_state": "ground singlet",
            }
        },
        "quantities": [],
        "archive_states": archives,
    }
    assert set(endpoints.job_inputs(job)[2]) == {"Ar@ground"}
    with pytest.raises(ValueError, match="distinct supplied endpoint"):
        endpoints.job_inputs(job | {"archive_states": ["Ar", "Ar@ground"]})
    with pytest.raises(ValueError, match="distinct supplied endpoint"):
        endpoints.job_inputs(job | {"archive_states": ["He"]})


def test_undeclared_isotopic_mass_cannot_be_assigned_to_a_nominal_state():
    with pytest.raises(ValueError, match="Cartesian mass numbers"):
        states.load_states(
            {
                "H": {
                    "atoms": ["H"],
                    "geometry": [[0, 0, 0]],
                    "units": "angstrom",
                    "multiplicity": 2,
                    "electronic_state": "2S",
                    "mass_numbers": [2],
                },
            }
        )


@pytest.mark.parametrize("failure", [None, "refinement_scf", "stationary_spin", "refinement_spin"])
def test_electronic_refinement_reuses_minimum_and_keeps_both_sources(
    tmp_path, monkeypatch, failure
):
    class TestBackend:
        engine = SimpleNamespace(__version__="test")

        def __init__(self, model, *, memory, threads, optimization_coordinates=None):
            self.model = model
            self.optimization_coordinates = optimization_coordinates

        def minimum(self, geometry, log):
            assert self.model.basis == "cc-pvdz"
            assert self.optimization_coordinates == "cartesian"
            log.write_text("stationary calculation", encoding="utf-8")
            if len(geometry.atoms) == 1:
                return StationaryPoint(-0.49, (), ((0.0, 0.0, 0.0),), (1.0,), 0.75)
            return StationaryPoint(
                -1.10,
                (4000.0,),
                ((0.0, 0.0, -0.7), (0.0, 0.0, 0.7)),
                (1.0, 1.0),
                0.15 if failure == "stationary_spin" else 0.0,
            )

        def refine(self, geometry, minimum, log):
            assert self.model.basis == "cc-pvtz"
            assert self.optimization_coordinates is None
            log.write_text("fixed electronic calculation", encoding="utf-8")
            if minimum.frequencies_cm:
                assert minimum.geometry_bohr[1][2] == 0.7
                if failure == "refinement_scf":
                    raise BackendError("SCF did not converge")
                return replace(
                    minimum,
                    energy_hartree=-1.17,
                    spin_squared=0.15 if failure == "refinement_spin" else 0.0,
                )
            return replace(minimum, energy_hartree=-0.50)

        def options(self, geometry):
            return {"basis": self.model.basis}

    monkeypatch.setattr(endpoints, "Psi4", TestBackend)
    monkeypatch.setattr(states, "match_geometry", lambda *args, **kwargs: None)
    monkeypatch.setattr(endpoints, "match_geometry", lambda *args, **kwargs: None)
    job = tmp_path / "refinement.yaml"
    job.write_text(
        """model: {method: hf, basis: cc-pvdz}
electronic_model: {method: hf, basis: cc-pvtz}
optimization_coordinates: cartesian
states:
  H: {atoms: [H], geometry: [[0, 0, 0]], units: bohr, multiplicity: 2, electronic_state: ground}
  H2:
    atoms: [H, H]
    geometry: [[0, 0, -0.8], [0, 0, 0.8]]
    units: bohr
    multiplicity: 1
    electronic_state: ground
quantities:
  - {quantity: dissociation_energy_eV, reaction: 'H2 -> 2 H', process: dissociation}
""",
        encoding="utf-8",
    )
    output = tmp_path / "run"
    assert endpoints.run_job(job, output) == int(failure is not None)
    report, _ = read_endpoint_report(output / "report.json")
    assert report["model"]["basis"] == "cc-pvdz"
    assert report["electronic_model"]["basis"] == "cc-pvtz"
    assert report["optimization_coordinates"] == "cartesian"
    molecule = report["states"]["H2@ground"]
    value = report["quantities"][0]
    if failure == "stationary_spin":
        assert molecule["spin_squared"] == 0.15
        assert "spin-purity" in molecule["reason"]
        assert "electronic_refinement" not in molecule
        assert molecule["output"]["path"].endswith(".out")
        assert value["status"] == "unavailable"
        assert value["baseline"]["status"] == "unavailable"
        assert value["baseline"]["missing_endpoints"] == ["H2@ground"]
        assert not (output / "snapshot.yaml").exists()
        return

    refinement = molecule["electronic_refinement"]
    assert refinement["stationary_energy_hartree"] == -1.10
    assert refinement["stationary_spin_squared"] == 0.0
    assert refinement["output"]["path"].endswith("-electronic.out")
    if failure is not None:
        expected_spin, reason = {
            "refinement_scf": (None, "SCF did not converge"),
            "refinement_spin": (0.15, "spin-purity"),
        }[failure]
        assert refinement.get("spin_squared") == expected_spin
        assert "electronic refinement failed" in molecule["reason"]
        assert reason in molecule["reason"]
        assert value["status"] == "unavailable"
        assert value["baseline"]["value"] == pytest.approx(
            0.12 * endpoints.HARTREE_EV - molecule["baseline"]["zpe_eV"]
        )
        assert not (output / "snapshot.yaml").exists()
        return
    assert molecule["energy_hartree"] == -1.17
    assert value["value"] == pytest.approx(0.17 * endpoints.HARTREE_EV - molecule["zpe_eV"])
    assert value["baseline"]["value"] == pytest.approx(
        0.12 * endpoints.HARTREE_EV - molecule["baseline"]["zpe_eV"]
    )
    assert value["difference_from_baseline_eV"] == pytest.approx(0.05 * endpoints.HARTREE_EV)
    snapshot = yaml.safe_load((output / "snapshot.yaml").read_text(encoding="utf-8"))
    refined, baseline = snapshot["records"]
    declaration = refined["source_declaration"]
    assert declaration["calculation_stage"] == "refined"
    assert declaration["electronic_model"]["basis"] == "cc-pvtz"
    assert declaration["optimization_coordinates"] == "cartesian"
    assert declaration["endpoints"]["H2@ground"]["spin_squared_tolerance"] == 0.05
    original = baseline["source_declaration"]
    assert original["calculation_stage"] == "baseline"
    assert original["model"]["basis"] == "cc-pvdz"
    assert original["optimization_coordinates"] == "cartesian"
    assert "electronic_model" not in original
    archived = original["endpoints"]["H2@ground"]
    assert archived["energy_hartree"] == -1.10
    assert archived["output"] == molecule["output"]
    assert "electronic_refinement" not in archived

    catalog = EvidenceCatalog.load_paths((output / "snapshot.yaml",))
    assert len({record.id for record in catalog.reaction_records}) == 2
    assert {
        record_for_use(catalog, record).endpoint_series for record in catalog.reaction_records
    } == {
        ("delta_e_eV", refined["calculation_assets"][-1]["sha256"], stage)
        for stage in ("baseline", "refined")
    }
    assert sorted(
        record.energy_properties["delta_e_eV"].value for record in catalog.reaction_records
    ) == pytest.approx([value["baseline"]["value"], value["value"]])
    assert all(
        not record.energy_properties["delta_e_eV"].reviewed_for("delta_e_eV")
        for record in catalog.reaction_records
    )
    declaration["calculation_stage"] = "baseline"
    mislabeled = output / "mislabeled.yaml"
    mislabeled.write_text(yaml.safe_dump(snapshot | {"records": [refined]}), encoding="utf-8")
    mislabeled_catalog = EvidenceCatalog.load_paths((mislabeled,))
    record = record_for_use(mislabeled_catalog, mislabeled_catalog.reaction_records[0])
    assert record.endpoint_series is None
    assert record.calculation_asset_error == (
        "declared endpoint quantity or stage differs from its original report"
    )

    # Missing refined output cannot be silently treated as a stationary-only result.
    del refinement["output"]
    (output / "report.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="incomplete electronic refinement provenance"):
        read_endpoint_report(output / "report.json")
    stationary, _ = read_endpoint_report(output / "report.json", stage="baseline")
    assert stationary["states"]["H2@ground"]["e0_eV"] == molecule["baseline"]["e0_eV"]

    del molecule["baseline"]
    (output / "report.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="a declared baseline endpoint is required"):
        read_endpoint_report(output / "report.json", stage="baseline")


@pytest.mark.parametrize("reference_pressure", [None, 100000])
@pytest.mark.parametrize("isotopes", [None, (None, 2), (1, 2)])
def test_formation_cycle_uses_the_declared_atomic_reference(
    monkeypatch, reference_pressure, isotopes
):
    # The isolated-atom and molecule energies are synthetic. This tests the
    # reference signs and the serialized quantity, leaving DFT to a native job.
    monkeypatch.setattr(states, "match_geometry", lambda *args, **kwargs: None)
    atom = {
        "atoms": ["H"],
        "geometry": [[0, 0, 0]],
        "units": "angstrom",
        "multiplicity": 2,
        "electronic_state": "2S",
    }
    molecule = atom | {
        "atoms": ["H", "H"],
        "geometry": [[0, 0, 0], [0, 0, 0.74]],
        "multiplicity": 1,
        "electronic_state": "singlet",
    }
    smiles = "".join(f"[{mass or ''}H]" for mass in isotopes) if isotopes else None
    target = state_id({"H": 2}, 0, "ground", structure=f"smiles:{smiles}") if smiles else "H2"
    atomic_ids = (
        [
            state_id({"H": 1}, 0, "ground", structure=f"smiles:[{mass}H]") if mass else "H@ground"
            for mass in isotopes
        ]
        if isotopes
        else ["H@ground"]
    )
    declarations = {
        identifier: atom | ({"mass_numbers": [mass]} if mass else {})
        for identifier, mass in zip(atomic_ids, isotopes or (None,), strict=True)
    }
    state_inputs = states.load_states(
        declarations | {target: molecule | ({"mass_numbers": list(isotopes)} if isotopes else {})}
    )
    reference = {
        "state": "H",
        "value": 2.0,
        "unit": "eV",
        "tier": "reviewed",
        "status": "reviewed",
        "review_scope": ["enthalpy_formation_eV"],
        "source": {"provider": "test", "record_id": "atomic"},
        "formation_reference": {
            "temperature_K": 0,
            "basis": "standard_elements",
            **(
                {"standard_pressure_Pa": reference_pressure}
                if reference_pressure is not None
                else {}
            ),
        },
    }
    references = [
        reference | {"state": identifier, "value": 2.0 + i}
        for i, identifier in enumerate(atomic_ids)
    ]
    request = {
        "quantity": "enthalpy_formation_eV",
        "state": target,
        "atomic_references": references,
    }
    quantity = endpoints._load_quantity(request, state_inputs)
    point = StationaryPoint(-0.5, (), ((0, 0, 0),), (1.0,))
    points = dict.fromkeys(atomic_ids, point)
    points[quantity.target] = StationaryPoint(
        -1.15, (4000,), ((0, 0, 0), (0, 0, 1)), (1.0, 2.0) if isotopes else (1.0, 1.0)
    )
    result, value = endpoints._quantity_result(quantity, points)
    atomic_sum = 5.0 if isotopes else 4.0
    assert result["atomic_formation_sum_eV"] == atomic_sum
    assert value == pytest.approx(atomic_sum - 0.15 * endpoints.HARTREE_EV + zero_point_eV((4000,)))
    reversed_quantity = endpoints._load_quantity(
        request | {"atomic_references": references[::-1]}, state_inputs
    )
    assert endpoints._quantity_result(reversed_quantity, points)[1] == value
    recycled = endpoints._snapshot_record(quantity, value, {}, {}, {})
    assert recycled["formation_reference"]["temperature_K"] == 0
    assert recycled["formation_reference"]["standard_pressure_Pa"] == reference_pressure
    assert recycled["property"] == "enthalpy_formation_eV"
    with pytest.raises(ValueError, match="reviewed atomic formation"):
        endpoints._load_quantity(
            request | {"atomic_references": [entry | {"tier": "imported"} for entry in references]},
            state_inputs,
        )
    if isotopes:
        with pytest.raises(ValueError, match="every target element and isotope"):
            endpoints._load_quantity(request | {"atomic_references": references[:1]}, state_inputs)
        with pytest.raises(ValueError, match="uniquely cover"):
            endpoints._load_quantity(request | {"atomic_references": references * 2}, state_inputs)
        with pytest.raises(ValueError, match="same 0 K standard reference"):
            endpoints._load_quantity(
                request
                | {
                    "atomic_references": [
                        references[0],
                        references[1]
                        | {
                            "formation_reference": references[1]["formation_reference"]
                            | {"standard_pressure_Pa": 101325}
                        },
                    ]
                },
                state_inputs,
            )
