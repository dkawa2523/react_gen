"""A disputed declaration affects only relations that consume its quantity.

The synthetic energies test logical dependencies, not empirical gas values.
"""

from dataclasses import asdict, replace
from pathlib import Path

import pytest

from reactgen import export, yamlio
from reactgen.assessment import assess_energy_relation, assess_reaction_evidence, evaluate
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import (
    EvidenceCatalog,
    ReactionEvidence,
    StateEvidence,
    reaction_record_candidate,
)
from reactgen.model import CandidateSet, ReactionCandidate, StateCandidate, Term
from reactgen.pipeline import analyze
from reactgen.process import checked_balance, conservation_assessment, equation_assessment
from reactgen.quantities import resolve
from reactgen.records import (
    FormationReference,
    Property,
    ReactionRecord,
    StateRecord,
    Thermo,
    reaction_record_payload,
)
from reactgen.selection import DataSelection, QuantitySelection


def _state_record(state: StateCandidate, **energies: float) -> StateRecord:
    return StateRecord(
        state.id,
        state,
        properties={
            name: Property(
                value,
                "eV",
                tier="reviewed",
                definition="adiabatic"
                if name in {"ionization_energy_eV", "electron_affinity_eV"}
                else None,
                formation_reference=FormationReference(0, "standard_elements", 100000)
                if name == "enthalpy_formation_eV"
                else None,
                review_scope=(name,),
            )
            for name, value in energies.items()
        },
    )


def _case(process: str):
    atom = candidate_state({"Ar": 1}, 0)
    cation = candidate_state({"Ar": 1}, 1)
    anion = candidate_state({"Ar": 1}, -1)
    target = candidate_state({"O": 2}, 0)
    product = candidate_state({"O": 2}, 1)
    excited = candidate_state({"Ar": 1}, 0, "electronic", label="level", scope="level")
    electron = electron_state()
    states = (atom, cation, anion, target, product, excited, electron)
    evidence = {
        record.candidate.id: StateEvidence("exact", (record,))
        for record in (
            _state_record(atom, ionization_energy_eV=10.0, electron_affinity_eV=-1.0),
            _state_record(target, ionization_energy_eV=7.0),
            _state_record(excited, excitation_energy_eV=12.0),
        )
    }
    if process == "ionization":
        left, right, family, threshold, delta = (
            (Term(atom.id), Term(electron.id)),
            (Term(cation.id), Term(electron.id, 2)),
            "electron",
            11.0,
            10.0,
        )
    elif process == "elastic":
        left = right = (Term(atom.id), Term(electron.id))
        family, threshold, delta = "electron", 0.0, 0.0
    elif process == "penning_ionization":
        left, right, family, threshold, delta = (
            (Term(excited.id), Term(target.id)),
            (Term(atom.id), Term(product.id), Term(electron.id)),
            "neutral",
            0.0,
            -5.0,
        )
    elif process == "attachment":
        left, right, family, threshold, delta = (
            (Term(atom.id), Term(electron.id)),
            (Term(anion.id),),
            "electron",
            0.0,
            1.0,
        )
    else:
        resonant = process == "resonant_charge_exchange"
        left, right, family, threshold, delta = (
            (Term(cation.id), Term(atom.id if resonant else target.id)),
            (Term(atom.id), Term(cation.id if resonant else product.id)),
            "ion",
            0.0,
            0.0 if resonant else -3.0,
        )
    reaction = ReactionCandidate("energy-scope", left, right, family, process, "test", "test", 0)
    candidates = CandidateSet(states={state.id: state for state in states})
    record = ReactionRecord(
        "first-declaration",
        reaction.equation_key,
        family,
        process,
        states,
        energy_properties={
            "threshold_eV": Property(
                threshold, "eV", tier="reviewed", review_scope=("threshold_eV",)
            ),
            "delta_e_eV": Property(delta, "eV", tier="reviewed", review_scope=("delta_e_eV",)),
        },
        tier="reviewed",
        review_scope=("channel_assertion", "threshold_eV", "delta_e_eV"),
    )
    return reaction, candidates, evidence, record


@pytest.mark.parametrize(
    ("process", "baseline", "threshold_verdict", "delta_verdict"),
    [
        ("ionization", "pass", "unknown", "pass"),
        ("elastic", "pass", "unknown", "unknown"),
        ("charge_exchange", "pass", "pass", "unknown"),
        ("resonant_charge_exchange", "pass", "pass", "unknown"),
        ("penning_ionization", "pass", "pass", "pass"),
        ("attachment", "fail", "fail", "fail"),
    ],
)
@pytest.mark.parametrize("quantity", ["threshold_eV", "delta_e_eV"])
@pytest.mark.parametrize("same_id", [False, True])
def test_disagreement_is_local_to_the_relation_that_requires_the_quantity(
    process: str,
    baseline: str,
    threshold_verdict: str,
    delta_verdict: str,
    quantity: str,
    same_id: bool,
) -> None:
    reaction, candidates, states, record = _case(process)
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    original, original_values = assess_energy_relation(
        reaction,
        candidates.states,
        states,
        ReactionEvidence((record,)),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    assert original.verdict == baseline
    declared_value = record.energy_properties[quantity].value
    assert declared_value is not None
    another = replace(
        record,
        id=record.id if same_id else "independent-declaration",
        energy_properties=record.energy_properties
        | {quantity: replace(record.energy_properties[quantity], value=declared_value + 1.0)},
    )
    results = []
    for ordered in ((record, another), (another, record)):
        evidence = ReactionEvidence(ordered)
        reaction_balance = checked_balance(reaction, candidates.states)
        _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
        result, values = assess_energy_relation(
            reaction,
            candidates.states,
            states,
            evidence,
            conservation=conservation_assessment(reaction, reaction_balance),
            process=matched_process,
        )
        assert result.verdict == (
            threshold_verdict if quantity == "threshold_eV" else delta_verdict
        )
        output = "threshold_eV" if quantity == "threshold_eV" else "source_delta_e_eV"
        assert output not in values
        assert values == {name: value for name, value in original_values.items() if name != output}
        applicable = (
            process == "elastic"
            or (quantity == "threshold_eV" and process == "ionization")
            or (
                quantity == "delta_e_eV"
                and process in {"charge_exchange", "resonant_charge_exchange"}
            )
        )
        if applicable:
            assert output in result.message
        else:
            assert output not in result.message
            assert all(source.quantity != quantity for source in original.record_inputs)
        assert assess_reaction_evidence(reaction, evidence).verdict == "pass"
        results.append((result, values))
    assert results[0] == results[1]


def test_penning_energy_binds_the_configured_excitation_pair() -> None:
    reaction, candidates, states, record = _case("penning_ionization")
    donor = reaction.reactants[0].species
    ground = reaction.products[0].species
    pair = DataRequest(donor, "excitation_energy_eV", related_state=ground)
    policy = QuantitySelection(judge_by="calculation", calculation_records=())
    selection = DataSelection(requests=((pair, policy),))
    balance = checked_balance(reaction, candidates.states)
    _, process = equation_assessment(reaction, candidates.states, balance)
    claim, _ = assess_energy_relation(
        reaction,
        candidates.states,
        {key: replace(value, selection=selection) for key, value in states.items()},
        ReactionEvidence((record,), selection=selection),
        conservation=conservation_assessment(reaction, balance),
        process=process,
    )
    assert claim.verdict == "unknown"
    assert claim.method_verdicts == {"calculation": "unknown"}
    assert any(work.related_state == ground for work in claim.requirements)


def test_charge_defect_compares_only_endpoint_references() -> None:
    reaction, candidates, states, record = _case("charge_exchange")
    zero = replace(
        record.energy_properties["delta_e_eV"],
        definition="products_minus_reactants",
        formation_reference=FormationReference(0, "standard_elements", 100000),
    )
    reference = replace(record, energy_properties={"delta_e_eV": zero})
    thermal = replace(
        reference,
        energy_properties={
            "delta_e_eV": replace(zero, value=-4.0, formation_reference=FormationReference(298.15))
        },
    )

    def compare(*records):
        reaction_balance = checked_balance(reaction, candidates.states)
        _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
        return assess_energy_relation(
            reaction,
            candidates.states,
            states,
            ReactionEvidence(records),
            conservation=conservation_assessment(reaction, reaction_balance),
            process=matched_process,
        )

    assert compare(reference)[0].verdict == "pass"
    assert compare(reference, thermal) == compare(thermal, reference) == compare(reference)
    pending, values = compare(thermal)
    assert pending.verdict == "unknown"
    assert values["charge_transfer_energy_defect_eV"] == -3
    assert "source_delta_e_eV" not in values
    assert pending.requirements[0].quantity == "delta_e_eV.formation_reference.temperature_K"


@pytest.mark.parametrize("quantity", ["threshold_eV", "delta_e_eV"])
@pytest.mark.parametrize("invalid", [float("nan"), float("inf")])
def test_invalid_declaration_is_rejected_at_the_quantity_boundary(
    quantity: str, invalid: float
) -> None:
    _, _, _, record = _case("ionization")
    with pytest.raises(ValueError, match="must be finite"):
        replace(
            record,
            energy_properties=record.energy_properties
            | {quantity: replace(record.energy_properties[quantity], value=invalid)},
        )


@pytest.mark.parametrize("status", ["conflicting", "rejected"])
@pytest.mark.parametrize("scope", ["threshold_eV", "delta_e_eV"])
def test_lifecycle_and_claim_scope_remain_independent_of_other_quantities(
    status: str, scope: str
) -> None:
    reaction, candidates, states, record = _case("ionization")
    another = replace(
        record,
        id="another-declaration",
        energy_properties={
            scope: replace(record.energy_properties[scope], value=20.0, status=status)
        },
    )
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    result, values = assess_energy_relation(
        reaction,
        candidates.states,
        states,
        ReactionEvidence((record, another)),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )
    expected = "unknown" if status == "conflicting" and scope == "threshold_eV" else "pass"
    assert result.verdict == expected
    assert ("threshold_eV" in values) == (expected == "pass")


@pytest.mark.parametrize("quantity", ["threshold_eV", "delta_e_eV"])
def test_direct_and_saved_declarations_preserve_quantity_dependencies(tmp_path: Path, quantity):
    reaction, candidates, states, record = _case("ionization")
    entry = {
        "id": "first-declaration",
        "reaction": "Ar + e -> Ar+ + 2 e",
        "type": "ionization",
        "status": "reviewed",
        "source": {"citation": "laboratory first declaration"},
        "review_scope": ["channel_assertion"],
        "energy_properties": {
            name: asdict(prop) for name, prop in record.energy_properties.items()
        },
    }
    other = {
        **entry,
        "id": "independent-declaration",
        "source": {"citation": "laboratory second declaration"},
        "energy_properties": entry["energy_properties"]
        | {
            quantity: entry["energy_properties"][quantity]
            | {"value": entry["energy_properties"][quantity]["value"] + 1}
        },
    }
    rate = {
        **entry,
        "id": "rate-only",
        "source": {"citation": "unrelated kinetic study"},
        "review_scope": ["rate_coefficient"],
        "energy_properties": {},
        "kind": "rate_coefficient",
        "form": "constant",
        "unit": "m3/s",
        "parameters": {"value": 1e-15},
        "reaction_order": 2,
        "observable": "reaction_rate",
        "tier": "reviewed",
    }
    source = tmp_path / "snapshot.yaml"
    source.write_text(
        yamlio.dump(
            {"records": [entry, other, rate], "snapshot_version": 3, "kind": "scientific_records"}
        ),
        encoding="utf-8",
    )
    direct = EvidenceCatalog.load_paths((source,))
    target = reaction_record_candidate(direct.reaction_records[0])
    overlay = tmp_path / "overlay.yaml"
    overlay.write_text(
        yamlio.dump(
            {
                "reaction_records": {
                    target.id: [
                        reaction_record_payload(item) for item in reversed(direct.reaction_records)
                    ]
                }
            }
        ),
        encoding="utf-8",
    )
    staged = EvidenceCatalog.load_paths((overlay,))
    reaction_balance = checked_balance(target, candidates.states)
    _, matched_process = equation_assessment(target, candidates.states, reaction_balance)
    before = assess_energy_relation(
        target,
        candidates.states,
        states,
        direct.reaction(target),
        conservation=conservation_assessment(target, reaction_balance),
        process=matched_process,
    )
    reaction_balance = checked_balance(target, candidates.states)
    _, matched_process = equation_assessment(target, candidates.states, reaction_balance)
    after = assess_energy_relation(
        target,
        candidates.states,
        states,
        staged.reaction(target),
        conservation=conservation_assessment(target, reaction_balance),
        process=matched_process,
    )
    assert before == after
    assert before[0].verdict == ("unknown" if quantity == "threshold_eV" else "pass")
    assert "unrelated kinetic study" not in before[0].basis
    for label in ("laboratory first declaration", "laboratory second declaration"):
        assert label in before[0].basis
    request = RequestedReaction(entry["reaction"], entry["type"])
    case = Case(
        "ionization energy sources",
        ("Ar",),
        supplies=("e",),
        reactions=(request,),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(layers=("energy",), processes=("ionization",), families=("electron",)),
    )
    result = analyze(
        case,
        EvidenceCatalog(
            reaction_records=direct.reaction_records,
            state_records=tuple(
                record for evidence in states.values() for record in evidence.records
            ),
        ),
    )
    saved = export.write(tmp_path / "result", result)
    restored = export.read(tmp_path / "result", verify_views=True)
    row = next(row for row in restored["reactions"] if row["id"] == request.candidate.id)
    assert set(row["assessments"]["energy_relation"]["basis"]) == set(before[0].basis)
    assert saved == restored


def test_source_disagreement_preserves_independent_formation_and_gibbs_calculations() -> None:
    atom, molecule = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 2}, 0)
    reaction = ReactionCandidate(
        "association",
        (Term(atom.id, 2),),
        (Term(molecule.id),),
        "neutral",
        "association",
        "test",
        "test",
        0,
    )
    candidates = CandidateSet(
        states={state.id: state for state in (atom, molecule)}, reactions={reaction.id: reaction}
    )
    coefficients = (2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    thermo = Thermo(
        coefficients,
        coefficients,
        200,
        1000,
        2000,
        tier="reviewed",
        phase="gas",
        standard_pressure_Pa=100000,
        review_scope=("thermochemical_model",),
    )
    states = {
        state.id: StateEvidence(
            "exact",
            (replace(_state_record(state, enthalpy_formation_eV=value), thermo=thermo),),
        )
        for state, value in ((atom, 0.0), (molecule, 1.0))
    }
    record = ReactionRecord(
        "first",
        reaction.equation_key,
        "neutral",
        "association",
        (atom, molecule),
        energy_properties={
            "threshold_eV": Property(1.0, "eV", tier="reviewed", review_scope=("threshold_eV",)),
            "delta_e_eV": Property(1.0, "eV", tier="reviewed", review_scope=("delta_e_eV",)),
        },
        tier="reviewed",
    )
    conditions = Conditions(gas_temperature_K=300)

    def quantities(records):
        catalog = EvidenceCatalog(
            state_records=tuple(row for evidence in states.values() for row in evidence.records),
            reaction_records=records,
        )
        evaluation = evaluate(candidates, catalog, conditions)
        results = {
            name: resolve(
                DataRequest(reaction.id, name),
                evaluation=evaluation,
                conditions=conditions,
            ).document()
            for name in (
                "delta_h_eV",
                "delta_g_eV",
                "equilibrium_constant_number_density",
            )
        }
        return results

    original = quantities((record,))
    disputed = quantities(
        (
            record,
            replace(
                record,
                id="another",
                energy_properties={
                    "threshold_eV": Property(
                        2.0, "eV", tier="reviewed", review_scope=("threshold_eV",)
                    ),
                    "delta_e_eV": Property(
                        2.0, "eV", tier="reviewed", review_scope=("delta_e_eV",)
                    ),
                },
            ),
        )
    )
    for name in ("delta_h_eV", "delta_g_eV", "equilibrium_constant_number_density"):
        assert original[name]["status"] == disputed[name]["status"] == "available"
        assert original[name]["value"] == disputed[name]["value"]
        assert original[name]["conditions"] == disputed[name]["conditions"]
