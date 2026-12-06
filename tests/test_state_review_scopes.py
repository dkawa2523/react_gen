"""Source review qualifies its named claim and never a neighbouring claim.

These are synthetic declarations. The tests concern qualification boundaries,
not the physical values or existence of the example chemical targets.
"""

from dataclasses import replace

import pytest

from reactgen.assessment import assess_state_thermochemistry, evaluate
from reactgen.case import Case, Conditions, Screening
from reactgen.chemistry import candidate_state, parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.pipeline import analyze
from reactgen.quantities import resolve
from reactgen.records import (
    Property,
    StateRecord,
    Thermo,
    normalized_property,
    normalized_state_record,
    normalized_thermo,
    state_record_payload,
)
from reactgen.state_support import assess_state_support


def test_unknown_phase_does_not_become_an_identified_atomic_state() -> None:
    state = candidate_state({"Ar": 1}, 0, phase="unknown")
    evaluation = evaluate(
        CandidateSet(states={state.id: state}), EvidenceCatalog(), Conditions(), layers=("state",)
    )
    identity = evaluation.state_assessments[state.id]["identity"]
    assert identity.verdict == "unknown"
    assert {(item.responsibility, item.quantity) for item in identity.requirements} == {
        ("identity", "phase")
    }


def test_formula_mass_does_not_identify_a_molecular_isomer() -> None:
    state = candidate_state({"C": 2, "H": 6, "O": 1}, 0)
    record = StateRecord(
        "composition mass",
        state,
        properties={"mass_amu": Property(46, "amu", tier="reviewed", review_scope=("mass_amu",))},
    )
    analysis = analyze(
        Case("isomer identity", ("C2H6O",), screening=Screening(layers=("state",), families=())),
        EvidenceCatalog(state_records=(record,)),
    )
    assert analysis.evaluation.state_evidence[state.id].match == "exact"
    identity = analysis.evaluation.state_assessments[state.id]["identity"]
    assert identity.verdict == "unknown"
    assert any(item.quantity == "structure_identity" for item in identity.requirements)
    assert analysis.query(DataRequest(state.id, "mass_amu")).document()["value"] == 46


@pytest.mark.parametrize("target", ["CO@ground", "CO@v=0,J=1", "Ar@3P1"])
def test_declared_fixed_domain_identity_is_independent_of_numerical_records(target: str) -> None:
    state = parse_state_id(target)
    assert state is not None
    mass = StateRecord(
        "independent mass",
        state,
        properties={"mass_amu": Property(40, "amu", tier="reviewed", review_scope=("mass_amu",))},
    )
    before = assess_state_support(
        state, {state.id: state}, {state.id: EvidenceCatalog().state(state)}
    )
    after = assess_state_support(
        state,
        {state.id: state},
        {state.id: EvidenceCatalog(state_records=(mass,)).state(state)},
    )
    assert before["identity"].verdict == "pass"
    assert before["identity"] == after["identity"]
    assert before["state"].verdict == after["state"].verdict == "unknown"


@pytest.mark.parametrize(
    ("scopes", "verdict"),
    [
        ((), "unknown"),
        (("state_existence",), "pass"),
        (("rate_coefficient",), "unknown"),
        (("ionization_energy_eV",), "unknown"),
        (("thermochemical_model",), "unknown"),
    ],
)
def test_existence_review_is_scoped_to_its_assertion(scopes, verdict) -> None:
    state = candidate_state({"F": 2}, 0)
    record = StateRecord(
        "declaration",
        state,
        existence="confirmed",
        existence_source="existence evidence",
        tier="reviewed",
        review_scope=scopes,
    )
    candidates = CandidateSet(states={state.id: state})
    judgment = assess_state_support(
        state, candidates.states, {state.id: EvidenceCatalog(state_records=(record,)).state(state)}
    )["state"]
    assert judgment.verdict == verdict
    assert judgment.proposition == "state_existence_support"


def test_an_out_of_scope_existence_assertion_neither_wins_nor_creates_a_conflict() -> None:
    state = candidate_state({"F": 2}, 0)
    supported = StateRecord(
        "supported",
        state,
        existence="confirmed",
        existence_source="existence evidence",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    unrelated = replace(
        supported,
        id="another claim",
        tier="curated",
        existence="hypothetical",
        review_scope=("rate_coefficient",),
    )
    for records in ((supported, unrelated), (unrelated, supported)):
        evidence = EvidenceCatalog(state_records=records).state(state)
        assert evidence.match == "exact"
        assert (
            assess_state_support(state, {state.id: state}, {state.id: evidence})["state"].verdict
            == "pass"
        )
        assert len(evidence.records) == 2


def test_anion_binding_can_use_affinity_without_promoting_an_out_of_scope_existence_claim() -> None:
    neutral, anion = (candidate_state({"F": 1}, charge) for charge in (0, -1))
    affinity = StateRecord(
        "affinity",
        neutral,
        properties={
            "electron_affinity_eV": Property(
                1.0, "eV", tier="reviewed", review_scope=("electron_affinity_eV",)
            )
        },
    )
    unrelated = StateRecord(
        "unqualified existence",
        anion,
        existence="hypothetical",
        existence_source="another claim",
        tier="reviewed",
        review_scope=("rate_coefficient",),
    )
    catalog = EvidenceCatalog(state_records=(unrelated, affinity))
    states = CandidateSet(states={state.id: state for state in (neutral, anion)})
    evidence = {state.id: catalog.state(state) for state in (neutral, anion)}
    claims = assess_state_support(anion, states.states, {**evidence, anion.id: evidence[anion.id]})
    assert claims["state"].verdict == "unknown"
    assert claims["state"].proposition == "state_existence_support"
    assert claims["electron_binding"].verdict == "pass"
    assert claims["electron_binding"].proposition == "ground_anion_electron_binding"


@pytest.mark.parametrize("quantity", ["ionization_energy_eV", "electron_affinity_eV"])
def test_property_scope_is_its_quantity_name_and_does_not_qualify_another_property(
    quantity,
) -> None:
    state = candidate_state({"F": 1}, 0)
    prop = Property(1.0, "eV", tier="reviewed", review_scope=(quantity,))
    record = StateRecord(
        "properties",
        state,
        properties=dict.fromkeys(("ionization_energy_eV", "electron_affinity_eV"), prop),
    )
    analysis = analyze(
        Case("F properties", ("F",), screening=Screening(families=())),
        EvidenceCatalog(state_records=(record,)),
    )
    for name in record.properties:
        assert (analysis.query(DataRequest(state.id, name)).status == "available") == (
            name == quantity
        )
    assert set(analysis.evaluation.state_evidence[state.id].records[0].properties) == {
        "ionization_energy_eV",
        "electron_affinity_eV",
    }


@pytest.mark.parametrize("status", ["rejected", "conflicting"])
def test_rejected_property_is_preserved_but_cannot_conflict_with_a_qualified_value(status) -> None:
    state = candidate_state({"F": 1}, 0)
    qualified = StateRecord(
        "qualified",
        state,
        properties={
            "ionization_energy_eV": Property(
                1.0, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
            )
        },
    )
    invalid = replace(
        qualified,
        id="not qualified",
        properties={
            "ionization_energy_eV": normalized_property(
                {"value": 2.0, "unit": "eV", "tier": "curated", "status": status}
            )
        },
    )
    for records in ((qualified, invalid), (invalid, qualified)):
        analysis = analyze(
            Case("F properties", ("F",), screening=Screening(families=())),
            EvidenceCatalog(state_records=records),
        )
        assert (
            analysis.query(DataRequest(state.id, "ionization_energy_eV")).document()["value"] == 1.0
        )
        assert len(analysis.evaluation.state_evidence[state.id].records) == 2
    reread = normalized_state_record(state_record_payload(invalid), state)
    assert reread.properties["ionization_energy_eV"].status == status


def test_scoped_property_conflict_only_excludes_its_qualified_quantity() -> None:
    state = candidate_state({"F": 1}, 0)
    first = StateRecord(
        "first",
        state,
        properties={
            "ionization_energy_eV": Property(
                1.0, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
            ),
            "electron_affinity_eV": Property(
                2.0, "eV", tier="reviewed", review_scope=("electron_affinity_eV",)
            ),
        },
    )
    another = replace(
        first,
        id="another",
        properties={
            "ionization_energy_eV": Property(
                3.0, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
            ),
            "electron_affinity_eV": Property(
                4.0, "eV", tier="curated", review_scope=("rate_coefficient",)
            ),
        },
    )
    for records in ((first, another), (another, first)):
        analysis = analyze(
            Case("F properties", ("F",), screening=Screening(families=())),
            EvidenceCatalog(state_records=records),
        )
        assert analysis.query(DataRequest(state.id, "ionization_energy_eV")).status == "conflict"
        assert (
            analysis.query(DataRequest(state.id, "electron_affinity_eV")).document()["value"] == 2.0
        )


def thermal_records() -> tuple[ReactionCandidate, tuple[StateRecord, StateRecord]]:
    atom, molecule = (candidate_state({"F": count}, 0) for count in (1, 2))
    thermo = Thermo(
        (3.5, 0, 0, 0, 0, 0, 0),
        (3.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        tier="reviewed",
        phase="gas",
        standard_pressure_Pa=100000,
        review_scope=("thermochemical_model",),
    )
    reaction = ReactionCandidate(
        "split",
        (Term(molecule.id),),
        (Term(atom.id, 2),),
        "neutral",
        "dissociation",
        "test",
        "test",
        0,
    )
    return reaction, (
        StateRecord("atom", atom, thermo=thermo),
        StateRecord("molecule", molecule, thermo=thermo),
    )


def thermal_values(reaction: ReactionCandidate, records: tuple[StateRecord, ...]):
    catalog = EvidenceCatalog(state_records=records)
    states = {record.candidate.id: record.candidate for record in records}
    evidence = {state.id: catalog.state(state) for state in states.values()}
    availability = assess_state_thermochemistry(
        states[reaction.reactants[0].species], evidence[reaction.reactants[0].species]
    )
    candidates = CandidateSet(states=states, reactions={reaction.id: reaction})
    conditions = Conditions(gas_temperature_K=300)
    evaluation = evaluate(candidates, catalog, conditions)
    values = {
        quantity: resolve(
            DataRequest(reaction.id, quantity),
            evaluation=evaluation,
            conditions=conditions,
        ).document()
        for quantity in ("delta_g_eV", "equilibrium_constant_number_density")
    }
    return availability, values


@pytest.mark.parametrize(
    ("scopes", "usable"),
    [
        ((), False),
        (("thermochemical_model",), True),
        (("rate_coefficient",), False),
        (("state_existence",), False),
    ],
)
def test_nasa_availability_and_all_calculated_outputs_share_model_qualification(
    scopes, usable
) -> None:
    reaction, (atom, molecule) = thermal_records()
    assert molecule.thermo is not None
    molecule = replace(molecule, thermo=replace(molecule.thermo, review_scope=scopes))
    availability, values = thermal_values(reaction, (atom, molecule))
    assert (availability.verdict == "pass") is usable
    assert (values["delta_g_eV"]["status"] == "available") is usable
    assert (values["equilibrium_constant_number_density"]["status"] == "available") is usable
    if usable:
        assert values["delta_g_eV"]["conditions"]["standard_pressure_Pa"] == 100000


def test_thermal_representation_keeps_its_own_source_with_independent_existence_evidence() -> None:
    reaction, (atom, molecule) = thermal_records()
    existence = replace(
        molecule,
        id="existence",
        thermo=None,
        tier="reviewed",
        review_scope=("state_existence",),
        existence="confirmed",
        existence_source="independent existence evidence",
    )
    for records in ((atom, molecule, existence), (existence, atom, molecule)):
        availability, values = thermal_values(reaction, records)
        assert availability.verdict == "pass"
        assert availability.basis == (molecule.label,)
        assert values["delta_g_eV"]["status"] == "available"


@pytest.mark.parametrize("status", ["rejected", "conflicting"])
def test_rejected_nasa_does_not_qualify_or_mask_an_independent_model(status) -> None:
    reaction, (atom, molecule) = thermal_records()
    assert molecule.thermo is not None
    baseline = thermal_values(reaction, (atom, molecule))
    wrong = replace(
        molecule,
        id="wrong",
        thermo=replace(molecule.thermo, status=status, low=(4.0, 0, 0, 0, 0, 0, 0)),
    )
    assert thermal_values(reaction, (atom, wrong))[0].verdict == "unknown"
    for records in ((atom, wrong, molecule), (molecule, atom, wrong)):
        assert thermal_values(reaction, records) == baseline
    reread = normalized_thermo(state_record_payload(wrong)["thermo"])
    assert reread is not None
    assert reread.status == status


def test_explicit_energy_property_has_its_own_review_despite_parent_existence_scope() -> None:
    state = candidate_state({"F": 1}, 0, "electronic", label="level", scope="level")
    record = StateRecord(
        "independent quantity",
        state,
        tier="reviewed",
        review_scope=("state_existence",),
        properties={
            "excitation_energy_eV": Property(
                1.0, "eV", tier="reviewed", review_scope=("excitation_energy_eV",)
            )
        },
    )
    assert record.properties["excitation_energy_eV"].reviewed_for("excitation_energy_eV")
