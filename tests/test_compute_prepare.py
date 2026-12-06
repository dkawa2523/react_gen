"""Endpoint preparation binds physical requests to explicit model and state inputs."""

import pytest

from reactgen import yamlio
from reactgen.case import RequestedReaction
from reactgen.chemistry import state_id
from reactgen.data_requests import DataRequest
from reactgen_compute import endpoints, seeds, states
from reactgen_compute.cli import main
from reactgen_compute.resolver import prepare_jobs


def _inputs():
    atom = {"atoms": ["H"], "geometry": [[0, 0, 0]], "units": "angstrom"}
    return {
        "model": {"method": "hf", "basis": "cc-pvdz"},
        "states": {
            "H": atom | {"multiplicity": 2, "electronic_state": "ground doublet"},
            "H+": atom | {"multiplicity": 1, "electronic_state": "bare nucleus"},
            "H-": {},  # An unfinished state outside the requested quantity.
        },
    }


def _prepared_job(requests, inputs, candidates=None):
    jobs, pending = prepare_jobs("endpoints", requests, inputs, candidates=candidates)
    assert pending == ()
    (job,) = jobs
    return job.payload["job"]


def test_prepare_cli_binds_candidate_and_common_requests_with_shared_endpoints(tmp_path):
    reaction = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    requests = {
        "requests": [
            {"target": reaction.candidate.id, "quantity": "state_energy_difference_eV"},
            {"target": "H@ground", "quantity": "ionization_energy_eV", "related_state": "H+"},
        ],
        "reactions": [{"equation": reaction.equation, "process": reaction.process}],
    }
    request_file, settings, output = (
        tmp_path / name for name in ("requests.yaml", "inputs.yaml", "job.yaml")
    )
    request_file.write_text(yamlio.dump(requests), encoding="utf-8")
    settings.write_text(
        yamlio.dump(_inputs() | {"optimization_coordinates": "cartesian"}), encoding="utf-8"
    )
    assert main(["prepare", str(request_file), "--using", str(settings), "--out", str(output)]) == 0
    _, _, states, quantities, coordinates = endpoints.job_inputs(yamlio.load(output.read_bytes()))
    assert set(states) == {"H@ground", "H+@ground"}
    assert coordinates == "cartesian"
    assert quantities[0].coefficients == quantities[1].coefficients
    assert quantities[0].reaction.candidate.id == reaction.candidate.id


def test_prepare_cli_outputs_available_requests_and_reports_missing_inputs(tmp_path):
    requests, settings, output = (
        tmp_path / name for name in ("requests.yaml", "inputs.yaml", "job.yaml")
    )
    requests.write_text(
        yamlio.dump(
            {
                "requests": [
                    {"target": "H", "quantity": "ionization_energy_eV", "related_state": "H+"},
                    {"target": "H", "quantity": "electron_affinity_eV", "related_state": "H-"},
                ]
            }
        ),
        encoding="utf-8",
    )
    settings.write_text(yamlio.dump(_inputs()), encoding="utf-8")
    assert main(["prepare", str(requests), "--using", str(settings), "--out", str(output)]) == 1
    _, _, states, quantities, _ = endpoints.job_inputs(yamlio.load(output.read_bytes()))
    assert set(states) == {"H@ground", "H+@ground"}
    assert [quantity.name for quantity in quantities] == ["ionization_energy_eV"]


def test_prepare_deduplicates_physical_requests_and_requires_reaction_identity():
    request = DataRequest("H@ground", "ionization_energy_eV", "H+@ground")
    job = _prepared_job((request, request), _inputs())
    assert job["quantities"] == [
        {
            "quantity": request.quantity,
            "state": request.target,
            "related_state": request.related_state,
        }
    ]
    jobs, (pending,) = prepare_jobs(
        "endpoints", (DataRequest("unknown reaction", "state_energy_difference_eV"),), _inputs()
    )
    assert not jobs
    assert pending.status == "identity_unresolved"


@pytest.mark.parametrize("quantity", ["ionization_energy_eV", "electron_affinity_eV"])
def test_prepare_unique_charge_partner_is_identified_from_explicit_physical_states(quantity):
    partner = "H+@ground" if quantity == "ionization_energy_eV" else "H-@ground"
    inputs = _inputs()
    if quantity == "electron_affinity_eV":
        inputs["states"]["H-"] = inputs["states"]["H+"] | {"electronic_state": "ground singlet"}
    requests = (DataRequest("H@ground", quantity),)
    assert _prepared_job(requests, inputs)["quantities"][0]["related_state"] == partner
    inputs["states"].pop("H+" if quantity == "ionization_energy_eV" else "H-")
    jobs, (pending,) = prepare_jobs("endpoints", requests, inputs)
    assert not jobs
    assert pending.status == "identity_unresolved"


def test_prepare_separates_missing_physical_inputs_from_contradictory_inputs():
    request = DataRequest("H@ground", "ionization_energy_eV", "H+@ground")
    inputs = _inputs()
    inputs["states"]["H+"].pop("multiplicity")
    jobs, (pending,) = prepare_jobs("endpoints", (request,), inputs)
    assert not jobs
    assert pending.status == "needs_input"
    assert "multiplicity" in pending.reason
    inputs = _inputs()
    inputs["states"]["H+"]["charge"] = 0
    with pytest.raises(ValueError, match="contradicts"):
        prepare_jobs("endpoints", (request,), inputs)
    with pytest.raises(ValueError, match="contradicts"):
        states.load_states(inputs["states"])


@pytest.mark.parametrize(
    "conditions", [{"gas_temperature_K": 300}, {"thermochemistry_standard_pressure_Pa": 100000}]
)
def test_endpoint_does_not_relabel_other_conditions_as_a_zero_kelvin_request(conditions):
    request = DataRequest("H", "enthalpy_formation_eV", conditions=conditions)
    jobs, (pending,) = prepare_jobs("endpoints", (request,), _inputs())
    assert not jobs
    assert pending.status == "not_supported"
    assert pending.request.conditions == conditions


def test_endpoint_preserves_explicit_quantity_definition():
    request = DataRequest("H", "ionization_energy_eV", "H+", definition="vertical")
    jobs, (pending,) = prepare_jobs("endpoints", (request,), _inputs())
    assert not jobs
    assert pending.status == "not_supported"
    assert pending.request.definition == "vertical"


def test_prepare_preserves_stabilization_when_binding_reaction_identity():
    reaction = RequestedReaction("H+ + H- -> 2 H", "mutual_neutralization")
    inputs = _inputs()
    inputs["states"]["H-"] = inputs["states"]["H+"] | {"electronic_state": "ground singlet"}
    request = DataRequest(reaction.candidate.id, "state_energy_difference_eV")
    job = _prepared_job((request,), inputs, {reaction.candidate.id: reaction.candidate})
    assert endpoints.job_inputs(job)[3][0].reaction.candidate.id == request.target


def test_prepare_geometry_alias_preserves_the_requested_endpoint_and_isotope_scope():
    pytest.importorskip("rdkit.Chem", exc_type=ImportError)
    saved, alias, isotope = (
        state_id({"C": 1, "O": 1}, 0, "ground", structure=f"smiles:{smiles}")
        for smiles in ("[C-]#[O+]", "[O+]#[C-]", "[13C-]#[O+]")
    )
    reaction = RequestedReaction(f"e + {saved} -> e + C + O", "dissociation").candidate
    request = DataRequest(reaction.id, "state_energy_difference_eV")
    geometry = {
        "atoms": ["C", "O"],
        "geometry": [[0, 0, 0], [1.13, 0, 0]],
        "units": "angstrom",
        "multiplicity": 1,
        "electronic_state": "X 1Sigma+",
    }
    atoms = {
        element: {
            "atoms": [element],
            "geometry": [[0, 0, 0]],
            "units": "angstrom",
            "multiplicity": 3,
            "electronic_state": "ground triplet",
        }
        for element in ("C", "O")
    }
    inputs = _inputs() | {"states": atoms | {alias: geometry}}
    assert _prepared_job((request,), inputs, {reaction.id: reaction})["states"][saved] == geometry
    jobs, (pending,) = prepare_jobs(
        "endpoints",
        (request,),
        inputs | {"states": atoms | {isotope: geometry}},
        candidates={reaction.id: reaction},
    )
    assert not jobs
    assert pending.status == "needs_input"
    assert saved in pending.reason


def test_worker_input_materializes_reproducible_coordinates_without_inventing_isotopes():
    pytest.importorskip("rdkit.Chem.rdDistGeom", exc_type=ImportError)
    molecule = state_id({"H": 1, "F": 1}, 0, "ground", structure="smiles:[2H]F")
    deuterium = state_id({"H": 1}, 0, "ground", structure="smiles:[2H]")
    reaction = RequestedReaction(f"e + {molecule} -> e + {deuterium} + F", "dissociation").candidate
    request = DataRequest(reaction.id, "state_energy_difference_eV")
    seeded = {
        "initial_geometry": {"method": "etkdgv3", "seed": 23},
        "multiplicity": 1,
        "electronic_state": "ground singlet",
    }
    atom = {
        "geometry": [[0, 0, 0]],
        "units": "angstrom",
        "multiplicity": 2,
        "electronic_state": "ground doublet",
    }
    inputs = _inputs() | {
        "states": {
            molecule: seeded,
            deuterium: atom | {"atoms": ["H"], "mass_numbers": [2]},
            "F": atom | {"atoms": ["F"]},
        }
    }
    job = _prepared_job((request,), inputs, {reaction.id: reaction})
    assert job["states"][molecule] == seeded
    assert "geometry" not in job["states"][molecule]
    parsed_states = endpoints.job_inputs(job)[2]
    repeated = endpoints.job_inputs(job)[2]
    assert parsed_states[molecule].geometry == repeated[molecule].geometry
    assert parsed_states[molecule].geometry_source == repeated[molecule].geometry_source
    assert parsed_states[molecule].geometry_source["seed"] == seeded["initial_geometry"]["seed"]
    assert ("H", 2) in zip(
        parsed_states[molecule].geometry.atoms,
        parsed_states[molecule].geometry.mass_numbers,
        strict=True,
    )
    inputs["states"][molecule] = seeded | {"geometry": [[0, 0, 0], [1, 0, 0]]}
    with pytest.raises(ValueError, match="geometry"):
        prepare_jobs("endpoints", (request,), inputs, candidates={reaction.id: reaction})


def test_prepare_keeps_seed_declarations_without_running_coordinate_generation(monkeypatch):
    neutral = state_id({"H": 2, "O": 1}, 0, "ground", structure="smiles:O")
    ion = state_id({"H": 2, "O": 1}, 1, "ground", structure="smiles:[OH2+]")
    seed = {
        "initial_geometry": {"method": "etkdgv3", "seed": 42},
        "multiplicity": 1,
        "electronic_state": "requester declared singlet",
    }
    monkeypatch.setattr(
        seeds, "_embed", lambda *_args: pytest.fail("prepare must not generate a conformer")
    )
    inputs = _inputs() | {"states": {neutral: seed, ion: seed | {"multiplicity": 2}}}
    job = _prepared_job((DataRequest(neutral, "ionization_energy_eV", ion),), inputs)
    assert job["states"][neutral] == seed
    assert job["states"][ion]["initial_geometry"] == seed["initial_geometry"]
    assert all("geometry" not in state for state in job["states"].values())


def test_formation_preparation_selects_complete_atomic_isotope_inventory():
    light, heavy = (
        state_id({"H": 1}, 0, "ground", structure=f"smiles:[{mass}H]") for mass in (1, 2)
    )
    target = state_id({"H": 2}, 0, "ground", structure="smiles:[1H][2H]")
    reference = {"temperature_K": 0, "basis": "standard_elements"}
    atom = _inputs()["states"]["H"]
    references = [
        {
            "state": identifier,
            "value": value,
            "unit": "eV",
            "tier": "reviewed",
            "status": "reviewed",
            "review_scope": ["enthalpy_formation_eV"],
            "source": {"provider": "test", "record_id": identifier},
            "formation_reference": reference,
        }
        for identifier, value in (("H", 2.0), (light, 2.0), (heavy, 3.0))
    ]
    inputs = _inputs() | {
        "states": {
            target: atom
            | {
                "atoms": ["H", "H"],
                "mass_numbers": [1, 2],
                "geometry": [[0, 0, 0], [0, 0, 0.74]],
                "multiplicity": 1,
                "electronic_state": "ground singlet",
            },
            light: atom | {"mass_numbers": [1]},
            heavy: atom | {"mass_numbers": [2]},
            # An unrelated nominal isotope declaration must not be required.
            "H": {},
        },
        "atomic_references": references,
    }
    request = DataRequest(target, "enthalpy_formation_eV", reference=reference)
    job = _prepared_job((request,), inputs)
    assert set(job["states"]) == {target, light, heavy}
    assert job["quantities"][0]["atomic_references"] == references[1:]
    for incomplete, nucleus in (
        (references[:2], "2H"),
        ([references[0], references[2]], "1H"),
    ):
        jobs, (pending,) = prepare_jobs(
            "endpoints", (request,), inputs | {"atomic_references": incomplete}
        )
        assert not jobs
        assert pending.status == "needs_input"
        assert nucleus in pending.reason
    with pytest.raises(ValueError, match="uniquely cover"):
        prepare_jobs(
            "endpoints", (request,), inputs | {"atomic_references": [*references, references[1]]}
        )
    jobs, (pending,) = prepare_jobs(
        "endpoints",
        (request,),
        inputs
        | {
            "atomic_references": [
                entry | {"formation_reference": reference | {"temperature_K": 298.15}}
                for entry in references
            ]
        },
    )
    assert not jobs
    assert pending.status == "not_supported"
    assert pending.request.reference == reference
