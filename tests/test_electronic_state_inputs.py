"""Spectroscopic assignments are qualified for a state before becoming compute inputs."""

from dataclasses import replace
from pathlib import Path

import pytest

from reactgen import delivery, export, yamlio
from reactgen.case import Case, Screening
from reactgen.chemistry import parse_state_id
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.electronic_terms import ASSIGNMENT
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import SourceRef, StateRecord
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection
from reactgen_workflow import state_inputs, work
from reactgen_workflow.config import Config, Provider

ROOT = Path(__file__).resolve().parents[1]


def test_term_multiplicity_uses_specific_spin_coupling_and_conflicts_stay_local():
    catalog = EvidenceCatalog.load_paths((ROOT / "registry",))
    case = Case("F terms", ("F",), screening=Screening(families=(), layers=()))
    ar = analyze(case, catalog).query(DataRequest("Ar@1s5", ASSIGNMENT)).document()
    assert ar["status"] == "available"
    assert ar["electronic_state"] == "2[3/2]°"
    assert ar["j"] == 2
    assert "multiplicity" not in ar  # J=2 and g=5 do not determine total spin.
    records = [r for r in catalog.state_records if r.reviewed_for(ASSIGNMENT)]
    neutral = next(r for r in records if r.candidate.id == "F@ground")
    for fields, expected in (
        ({"term": "²P*", "j": "1.5"}, "available"),
        ({"term": "2Po", "j": None}, "available"),
        ({"j": "1/2"}, "conflict"),
        ({"j": "9/2"}, "conflict"),
        ({"parity": "even"}, "conflict"),
        ({"term": "4P°"}, "conflict"),
        ({"term": "3P"}, "conflict"),
    ):
        conflicting = replace(neutral, **fields)
        for offered in ((neutral, conflicting), (conflicting, neutral)):
            data = EvidenceCatalog(state_records=(*offered, *(r for r in records if r != neutral)))
            result = analyze(case, data)
            assignment = result.query(DataRequest("F", ASSIGNMENT)).document()
            assert assignment["status"] == expected
            if expected == "available":
                assert (assignment["electronic_state"], assignment["j"]) == ("2P°", 1.5)
            assert result.query(DataRequest("F+", ASSIGNMENT)).document()["multiplicity"] == 3

    # In F I the two 2P° levels have J=3/2 and 1/2. An unresolved label supplies the
    # term alone. A well-formed but different J cannot be substituted in the archive.
    request = DataRequest("F@ground", ASSIGNMENT)
    undecided = EvidenceCatalog(state_records=(replace(neutral, j="1/2 or 3/2"),))
    assignment = analyze(case, undecided).query(request).document()
    assert assignment["status"] == "available"
    assert assignment["multiplicity"] == 2
    assert "j" not in assignment
    available = analyze(case, EvidenceCatalog(state_records=(neutral,)))
    available.query(request)
    payload = export.document(available)
    payload["quantity_results"][request.key]["j"] = 0.5
    with pytest.raises(ValueError, match="j contradicts"):
        validate_result(payload)


def test_diatomic_term_spellings_keep_the_same_symmetry_and_spin():
    # O2 X 3Σg- in NIST Chemistry WebBook, constants of diatomic molecules.
    case = Case("O2 term", ("O2",), screening=Screening(families=(), layers=()))
    state = parse_state_id("O2@ground")
    original = StateRecord(
        state.id,
        state,
        term="X 3Sigma_g-",
        status="reviewed",
        tier="reviewed",
        review_scope=(ASSIGNMENT,),
        provenance=SourceRef(provider="local_A", citation="NIST SRD 69, O2"),
    )
    printed = replace(original, term="X³Σg\N{MINUS SIGN}")
    request = DataRequest(state.id, ASSIGNMENT)
    analysis = analyze(case, EvidenceCatalog(state_records=(original, printed)))
    result = analysis.query(request)
    assert result.document()["electronic_state"] == "X3Σg-"
    assert result.document()["multiplicity"] == 3
    assert "j" not in result.document()
    job = Provider("test", "compute.thermal", True, "missing", None, {}, {}, ("delivery",))
    point = DataRequest(
        state.id,
        "rrho_e0_eV",
        conditions={"gas_temperature_K": 500, "thermochemistry_standard_pressure_Pa": 100000},
    )
    for label in (original.term, printed.term):
        inputs = {"states": {state.id: {"electronic_state": label, "multiplicity": 3}}}
        bound, active, blocked = state_inputs.bind(job, (point,), inputs, analysis)
        assert active == (point,)
        assert not blocked
        assert (
            bound["states"][state.id]["electronic_state"] == result.document()["electronic_state"]
        )
    different = replace(
        printed, term="X1Σg+", provenance=SourceRef(provider="local_B", citation="test conflict")
    )
    analysis = analyze(case, EvidenceCatalog(state_records=(original, different)))
    for providers in (["local_A", "local_B"], ["local_B", "local_A"]):
        policy = {"mode": "only", "providers": providers}
        selection = DataSelection.from_document({"quantities": {ASSIGNMENT: policy}})
        assert analysis.query(request, selection).status == "conflict"


def test_portable_atomic_assignment_checks_its_reviewed_sources(tmp_path):
    config = {
        "case": {"gases": ["Ar"]},
        "exploration": {"families": []},
        "assessments": [],
        "data": {"initial": [str(ROOT / "registry")]},
        "delivery": {"quantities": {"targets": {"term": {"target": "Ar", "quantity": ASSIGNMENT}}}},
    }
    path, run, handoff = tmp_path / "config.yaml", tmp_path / "run", tmp_path / "handoff"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    assert main(["run", "--config", str(path), "--out", str(run)]) == 0
    assert main(["export", str(run), "--out", str(handoff)]) == 0
    package = delivery.read_delivery(handoff)
    (value,) = package["quantities"].values()
    assert (value["electronic_state"], value["multiplicity"], value["j"]) == ("1S", 1, 0)
    (source,) = value["sources"].values()
    for row, name, wrong in [
        (value, "j", 2.5),
        (value, "multiplicity", 41),
        (source, "target", "O@ground"),
        (source, "review_scope", ["state_existence_support"]),
    ]:
        prior = row[name]
        row[name] = wrong
        (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
        with pytest.raises(ValueError, match="electronic term|source state binding"):
            delivery.read_delivery(handoff)
        row[name] = prior


def test_charge_step_resolves_both_terms_and_rejects_incompatible_explicit_inputs():
    config = Config.load(ROOT / "cases/f_ionization_energy/config.yaml")
    analysis = analyze(config.case, EvidenceCatalog.load_paths(config.evidence))
    op = next(p for p in config.providers if p.operation == "compute.endpoints")
    request = DataRequest("F@ground", "ionization_energy_eV", "F+@ground")
    assert {r.target for r in state_inputs.dependencies(op, request, analysis)} == {
        "F@ground",
        "F+@ground",
    }
    inputs, active, blocked = state_inputs.bind(op, (request,), op.inputs, analysis)
    assert active == (request,)
    assert not blocked
    for target, mult in (("F@ground", 2), ("F+@ground", 3)):
        assigned = analysis.query(DataRequest(target, ASSIGNMENT)).document()
        point = inputs["states"][target]
        assert point["multiplicity"] == mult
        assert point["electronic_state_records"] == assigned["selected_record_refs"]
        assert point["geometry"] == [[0, 0, 0]]
    for mismatch in ({"multiplicity": 4}, {"multiplicity": 2, "electronic_state": "4S"}):
        wrong = op.inputs | {"states": {"F@ground": mismatch}}
        _, active, blocked = state_inputs.bind(op, (request,), wrong, analysis)
        assert not active
        assert blocked[0].status == "identity_unresolved"


@pytest.mark.parametrize(("scope", "expected"), [("state", {"F+@ground"}), ("delivery", set())])
def test_state_scope_can_investigate_one_specified_spectrum_without_delivery_goals(
    tmp_path, scope, expected
):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"], "supplies": ["F+"]},
                "exploration": {"families": []},
                "assessments": [{"layer": "state"}],
                "data": {
                    "operations": [
                        {
                            "id": "source",
                            "operation": "acquire",
                            "source": "asd",
                            "for": [scope],
                            "inputs": {"species": ["F+"]},
                        }
                    ]
                },
            }
        ),
        encoding="utf-8",
    )
    config = Config.load(path)
    evaluated = work.evaluate(config, EvidenceCatalog())
    assert {
        r.target for r in work.needed(evaluated, config.providers[0]) if r.quantity == ASSIGNMENT
    } == expected
