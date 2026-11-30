"""Check endpoint correspondence and evidence scope with fixtures and Registry data."""

from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import calculation_payloads, consistency_claim, quantity_payload

from reactgen.assessment import (
    QuantityCalculation,
    assess_reaction_evidence,
    assess_thermochemistry,
    evaluate,
    kinetics_assessment,
)
from reactgen.case import Case, CollisionPair, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, electron_state
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence
from reactgen.model import Assessment, CandidateSet, ReactionCandidate, StateCandidate, Term
from reactgen.numeric import data_use
from reactgen.outcomes import assessment_by_proposition
from reactgen.pipeline import analyze
from reactgen.process import checked_balance, conservation_assessment, equation_assessment
from reactgen.quantities import resolve as resolve_quantity
from reactgen.records import (
    MolecularIdentity,
    NumericDataset,
    Property,
    ReactionRecord,
    SourceRef,
    StateRecord,
    Thermo,
    Validity,
    calculation_record_reference,
)
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import StructureUnavailable, structure_key


def _proposition(claims: dict[str, Assessment], name: str) -> Assessment:
    found = assessment_by_proposition(claims, name)
    assert found is not None
    return found[1]


def _endpoint_quantities(result, reaction):
    """Ask separately for a reference origin and the actual full internal change."""
    reference = result.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()
    internal = result.query(
        DataRequest(
            reaction.id, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        )
    ).document()
    return reference, internal


def _energy_record(state: StateCandidate, value: float) -> StateRecord:
    return StateRecord(
        state.id,
        state,
        properties={
            name: Property(
                value,
                "eV",
                source=f"energy:{state.id}",
                tier="reviewed",
                definition="adiabatic",
                review_scope=(name,),
            )
            for name in ("ionization_energy_eV", "electron_affinity_eV")
        },
    )


def _transfer(
    ion: StateCandidate,
    target: StateCandidate,
    donor_product: StateCandidate,
    acceptor_product: StateCandidate,
) -> ReactionCandidate:
    return ReactionCandidate(
        "transfer",
        (Term(ion.id), Term(target.id)),
        (Term(donor_product.id), Term(acceptor_product.id)),
        "ion",
        "charge_exchange",
        "test",
        "test",
        0,
    )


def _energy_result(
    reaction: ReactionCandidate,
    states: tuple[StateCandidate, ...],
    records: tuple[StateRecord, ...] = (),
) -> tuple[Assessment, dict[str, float]]:
    candidates = CandidateSet(states={state.id: state for state in states})
    catalog = EvidenceCatalog(state_records=records)
    evidence = {state.id: catalog.state(state) for state in states}
    reaction_balance = checked_balance(reaction, candidates.states)
    _, matched_process = equation_assessment(reaction, candidates.states, reaction_balance)
    return assess_thermochemistry(
        reaction,
        candidates,
        evidence,
        ReactionEvidence(),
        Conditions(),
        conservation=conservation_assessment(reaction, reaction_balance),
        process=matched_process,
    )


@pytest.mark.parametrize("charge", [-1, 1])
@pytest.mark.parametrize(
    "unrelated",
    [
        candidate_state({"Ar": 1}, 0, phase="solid"),
        candidate_state({"Ar": 1}, 0, structure="another structure"),
        candidate_state({"Ar": 1}, 0, "electronic"),
        candidate_state({"Ar": 1}, 2),
    ],
)
def test_charge_transfer_ignores_unrelated_ground_parent_candidates_in_either_order(
    charge: int, unrelated: StateCandidate
) -> None:
    donor = candidate_state({"Ar": 1}, 0)
    ion = candidate_state({"Ar": 1}, charge)
    target = candidate_state({"O": 2}, 0)
    product = candidate_state({"O": 2}, charge)
    states = (donor, ion, target, product)
    records = (_energy_record(donor, 15.0), _energy_record(target, 12.0))
    reaction = _transfer(ion, target, donor, product)
    baseline = _energy_result(reaction, states, records)
    assert baseline[1]["charge_transfer_energy_defect_eV"] == -3.0 * charge

    for ordered in ((unrelated, *states), (*reversed(states), unrelated)):
        actual = _energy_result(reaction, ordered, (*records, _energy_record(unrelated, 5.0)))
        assert actual == baseline


@pytest.mark.parametrize("phase_or_structure", [{"phase": "solid"}, {"structure": "other"}])
def test_only_an_unrelated_parent_record_cannot_supply_charge_transfer_energy(
    phase_or_structure: dict,
) -> None:
    donor = candidate_state({"Ar": 1}, 0)
    ion = candidate_state({"Ar": 1}, 1)
    target = candidate_state({"O": 2}, 0)
    product = candidate_state({"O": 2}, 1)
    unrelated = candidate_state({"Ar": 1}, 0, **phase_or_structure)
    states = (unrelated, donor, ion, target, product)
    records = (_energy_record(unrelated, 5.0), _energy_record(target, 12.0))
    reaction = _transfer(ion, target, donor, product)
    for ordered in (states, tuple(reversed(states))):
        judgment, values = _energy_result(reaction, ordered, records)
        assert judgment.verdict == "unknown"
        assert "charge_transfer_energy_defect_eV" not in values


def test_multiple_corresponding_ground_representations_remain_unresolved() -> None:
    donor = candidate_state({"Ar": 1}, 0)
    alternative = candidate_state({"Ar": 1}, 0, label="another ground representation")
    ion = candidate_state({"Ar": 1}, 1)
    target = candidate_state({"O": 2}, 0)
    product = candidate_state({"O": 2}, 1)
    reaction = _transfer(ion, target, donor, product)
    states = (donor, alternative, ion, target, product)
    records = tuple(_energy_record(state, 12.0) for state in (donor, alternative, target))
    for ordered in (states, tuple(reversed(states))):
        judgment, values = _energy_result(reaction, ordered, records)
        assert judgment.verdict == "unknown"
        assert "charge_transfer_energy_defect_eV" not in values


def test_same_composition_in_different_structures_is_not_resonant_identity() -> None:
    donor = candidate_state({"C": 1, "H": 2}, 0, structure="source:fixture:A")
    ion = candidate_state(donor.composition, 1, structure=donor.structure)
    target = candidate_state(donor.composition, 0, structure="source:fixture:B")
    product = candidate_state(target.composition, 1, structure=target.structure)
    reaction = _transfer(ion, target, donor, product)
    records = (_energy_record(donor, 15.0), _energy_record(target, 12.0))
    candidates = CandidateSet(states={s.id: s for s in (donor, ion, target, product)})
    assert consistency_claim(reaction, candidates).verdict == "pass"
    result = _energy_result(reaction, (donor, ion, target, product), records)
    assert result[1]["charge_transfer_energy_defect_eV"] == -3.0


@pytest.mark.parametrize(
    ("structure", "scope"),
    [(None, "nominate"), (None, "reference_only"), ("CCO", "nominate"), ("COC", "nominate")],
)
def test_nominal_gas_does_not_inherit_one_of_several_named_graphs(
    structure: str | None, scope: str
) -> None:
    gas = candidate_state({"C": 2, "H": 6, "O": 1}, 0)
    ion = candidate_state(gas.composition, 1)

    def structure_record(name: str, smiles: str, properties: dict) -> StateRecord:
        return StateRecord(
            name,
            gas,
            properties=properties,
            existence="confirmed",
            existence_source=f"Synthetic {name} state evidence",
            tier="reviewed",
            origin="registry",
            molecular_identity=MolecularIdentity(
                smiles, SourceRef(citation=f"Synthetic {name}", url="https://example.org")
            ),
            review_scope=("state_existence",),
        )

    ethanol = structure_record(
        "ethanol",
        "CCO",
        {
            "ionization_energy_eV": Property(
                7,
                "eV",
                tier="reviewed",
                definition="adiabatic",
                related_state=ion.id,
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    ether = replace(structure_record("ether", "COC", {}), candidate_scope=scope)
    formula = StateRecord(
        "formula", gas, properties={"mass_amu": Property(46, "amu", review_scope=("mass_amu",))}
    )
    hypothesis = RequestedReaction(f"e + {gas.id} -> {ion.id} + 2 e", "ionization")
    claim = ReactionRecord(
        "ethanol-channel",
        hypothesis.candidate.equation_key,
        "electron",
        "ionization",
        (electron_state(), gas, ion),
        energy_properties={
            "delta_e_eV": Property(
                7,
                "eV",
                tier="reviewed",
                definition="products_minus_reactants",
                review_scope=("delta_e_eV",),
            )
        },
        tier="reviewed",
        origin="registry",
        molecular_identities={gas.id: ethanol.molecular_identity},
    )
    if structure is not None:
        try:
            structure_key(candidate_state(gas.composition, 0, structure=f"smiles:{structure}"))
        except StructureUnavailable as error:
            pytest.skip(str(error))
    case = Case(
        "ambiguous molecule",
        ("C2H6O",),
        supplies=("e",),
        reactions=(hypothesis,),
        conditions=Conditions(collision_pairs=(CollisionPair("e", gas.id, 8, "com"),)),
        limits=Limits(max_depth=1),
        screening=Screening(
            processes=("electron:ionization",), layers=("state", "energy", "reaction_evidence")
        ),
        structures={gas.id: structure} if structure is not None else {},
    )
    catalog = EvidenceCatalog((formula, ether, ethanol), (claim,))
    result = analyze(case, catalog)
    if structure is not None:
        supplied = next(state for state in result.metadata["supply_state_ids"] if state != "e")
        (reaction,) = [
            candidate
            for candidate in result.candidates.reactions.values()
            if {term.species for term in candidate.reactants} == {"e", supplied}
            and {term.species for term in candidate.products} == {"e", ion.id}
        ]
        reference, internal = _endpoint_quantities(result, reaction)
        claim = _proposition(
            result.evaluation.reaction_assessments[reaction.id],
            "collision_energy_necessary_condition",
        )
        # The correctly identified isomer retains its 0 K source value. The
        # molecular terms leave v/J unspecified, so that value does not fix
        # the actual internal change even for the matching ethanol graph.
        assert claim.verdict == "unknown"
        assert reference["status"] == ("available" if structure == "CCO" else "unavailable")
        assert reference["value"] == (7 if structure == "CCO" else None)
        assert internal["status"] == "unavailable"
        return
    assert gas.id in result.metadata["supply_state_ids"]
    source = result.evaluation.state_evidence[gas.id]
    assert source.match == "exact"
    assert [record.id for record in source.records] == [formula.id]
    assert {record.id for record in source.related_records} == {ethanol.id, ether.id}
    channel = result.evaluation.reaction_evidence[hypothesis.candidate.id]
    assert not channel.records
    assert [record.id for record in channel.related_records] == [claim.id]
    outcomes = result.evaluation.reaction_assessments[hypothesis.candidate.id]
    assert outcomes["energy"].verdict == "unknown"
    assert any(
        need.responsibility == "identity" and need.target == gas.id
        for need in outcomes["energy"].requirements
    )
    assert outcomes["reaction_evidence"].verdict == "unknown"


def test_charge_transfer_energy_requires_the_corresponding_actual_products() -> None:
    donor = candidate_state({"Ar": 1}, 0)
    ion = candidate_state({"Ar": 1}, 1)
    target = candidate_state({"O": 2}, 0)
    product = candidate_state({"O": 2}, 1)
    changed_product = candidate_state(donor.composition, 0, phase="solid")
    reaction = _transfer(ion, target, changed_product, product)
    states = (donor, ion, target, product, changed_product)
    records = tuple(_energy_record(state, 12.0) for state in (donor, target, changed_product))
    judgment, values = _energy_result(reaction, states, records)
    assert judgment.verdict == "unknown"
    assert "charge_transfer_energy_defect_eV" not in values


def test_resonant_identity_needs_no_invented_ionization_energy() -> None:
    donor = candidate_state({"Ar": 1}, 0)
    ion = candidate_state({"Ar": 1}, 1)
    reaction = replace(_transfer(ion, donor, donor, ion), process="resonant_charge_exchange")
    _, values = _energy_result(reaction, (donor, ion))
    assert values["charge_transfer_energy_defect_eV"] == 0.0


def test_charge_transfer_uses_named_ground_endpoint_in_both_energy_comparisons() -> None:
    try:
        structure_key(candidate_state({"O": 2}, 0, structure="smiles:O=O"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    case = Case(
        "Ar ion to molecular oxygen charge exchange",
        ("O2",),
        supplies=("Ar+",),
        conditions=Conditions(collision_pairs=(CollisionPair("Ar+", "O2", 1, "com"),)),
        limits=Limits(max_atoms=2, max_depth=1),
        screening=Screening(
            processes=("ion:charge_exchange",), layers=("state", "energy", "thermochemistry")
        ),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",))
    result = analyze(case, catalog)
    oxygen = result.metadata["verified_state_aliases"]["O2@ground"]
    (reaction,) = [
        item
        for item in result.candidates.reactions.values()
        if {term.species for term in item.reactants} == {"Ar+@ground", oxygen}
        and {term.species for term in item.products} == {"Ar@ground", "O2+@ground"}
    ]
    claims = result.evaluation.reaction_assessments[reaction.id]
    reference, internal = _endpoint_quantities(result, reaction)
    difference = quantity_payload(result.evaluation, reaction.id, "state_energy_difference_eV")
    assert _proposition(claims, "collision_energy_necessary_condition").verdict == "unknown"
    assert reference["status"] == "available"
    assert internal["status"] == "unavailable"
    assert difference.value == pytest.approx(-3.68991, abs=1e-5)
    # The independent reaction-level defect declaration is still missing.
    assert claims["thermochemistry"].verdict == "unknown"
    assert {need.quantity for need in claims["thermochemistry"].requirements} == {"delta_e_eV"}

    thermal_only = replace(case, screening=replace(case.screening, layers=("thermochemistry",)))
    thermal = analyze(thermal_only, catalog)
    resolve_quantity(
        DataRequest(reaction.id, "state_energy_difference_eV"),
        candidates=thermal.candidates,
        evaluation=thermal.evaluation,
        catalog=catalog,
        conditions=thermal_only.conditions,
    ).document()
    assert (
        thermal.evaluation.reaction_assessments[reaction.id]["thermochemistry"]
        == claims["thermochemistry"]
    )
    assert (
        quantity_payload(thermal.evaluation, reaction.id, "state_energy_difference_eV")
        == difference
    )


def test_penning_budget_uses_reviewed_ionization_energy_for_named_ground_product() -> None:
    try:
        structure_key(candidate_state({"Si": 1, "H": 2}, 0, structure="smiles:[SiH2]"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    case = Case(
        "Penning ionization of silylene by Ar(1s5)",
        ("SiH2",),
        supplies=("Ar@1s5",),
        conditions=Conditions(collision_pairs=(CollisionPair("Ar@1s5", "SiH2", 1, "com"),)),
        limits=Limits(max_atoms=3, max_depth=1),
        screening=Screening(
            processes=("neutral:penning_ionization",), layers=("state", "energy", "thermochemistry")
        ),
        reactions=(RequestedReaction("Ar@1s5 + SiH2 -> Ar + SiH2+ + e", "penning_ionization"),),
    )
    result = analyze(case, EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",)))
    neutral = result.metadata["verified_state_aliases"]["SiH2@ground"]
    (reaction,) = [
        item
        for item in result.candidates.reactions.values()
        if {term.species for term in item.reactants} == {"Ar@1s5", neutral}
        and {term.species for term in item.products} == {"Ar@ground", "SiH2+@ground", "e"}
    ]
    claims = result.evaluation.reaction_assessments[reaction.id]
    reference, internal = _endpoint_quantities(result, reaction)
    difference = quantity_payload(result.evaluation, reaction.id, "state_energy_difference_eV")
    assert _proposition(claims, "collision_energy_necessary_condition").verdict == "unknown"
    assert reference["status"] == "available"
    assert internal["status"] == "unavailable"
    # The Registry excitation has a center and explicitly lacks numerical uncertainty.
    assert claims["thermochemistry"].verdict == "unknown"
    assert {item.quantity for item in claims["thermochemistry"].requirements} == {
        "excitation_energy_eV.uncertainty"
    }
    assert difference.value == pytest.approx(-2.388355, abs=1e-5)
    assert any(
        term.get("quantity") == "ionization_energy_eV"
        and term.get("related_state") == "SiH2+@ground"
        for term in difference.inputs
    )


@pytest.mark.parametrize(
    ("structure", "verdict"),
    [("smiles:[36Ar]", "pass"), ("smiles:[40Ar]", "fail"), (None, "unknown")],
)
def test_resonant_charge_exchange_compares_nuclides_per_particle(structure, verdict) -> None:
    # The unchanged net isotope inventory alone cannot distinguish these
    # three cases. Different isotopes are near-resonant systems.
    # https://doi.org/10.1021/jp905184a
    ion = candidate_state({"Ar": 1}, 1, structure="smiles:[36Ar+]")
    neutral = candidate_state({"Ar": 1}, 0, structure=structure)
    pair = f"{ion.id} + {neutral.id}"
    hypothesis = RequestedReaction(f"{pair} -> {pair}", "resonant_charge_exchange")
    case = Case(
        "Resonant isotope correspondence",
        ("Ar",),
        supplies=(ion.id, neutral.id),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=1),
        reactions=(hypothesis,),
    )
    result = analyze(case, EvidenceCatalog())
    reaction = result.candidates.reactions[hypothesis.candidate.id]
    claims = result.evaluation.reaction_assessments[reaction.id]
    assert claims["conservation"].verdict == "pass"
    assert claims["consistency"].verdict == verdict
    if verdict == "pass":
        assert not reaction.transformation.get("unresolved_nuclides")
        assert claims["energy"].verdict == "pass"
    elif verdict == "fail":
        assert reaction.origin == "requested"
    else:
        assert claims["consistency"].requirements[0].responsibility == "identity"


def test_isotope_preserving_nonresonant_charge_transfer_is_still_generated() -> None:
    lighter = candidate_state({"Ar": 1}, 1, structure="smiles:[36Ar+]")
    heavier = candidate_state({"Ar": 1}, 0, structure="smiles:[40Ar]")
    lighter_product = candidate_state({"Ar": 1}, 0, structure="smiles:[36Ar]")
    heavier_product = candidate_state({"Ar": 1}, 1, structure="smiles:[40Ar+]")
    equation = f"{lighter.id} + {heavier.id} -> {lighter_product.id} + {heavier_product.id}"
    hypothesis = RequestedReaction(equation, "charge_exchange")
    case = Case(
        "Nonresonant isotope correspondence",
        ("Ar",),
        supplies=(lighter.id, heavier.id),
        limits=Limits(max_depth=1, max_atoms=1),
        reactions=(hypothesis,),
    )
    known_products = tuple(
        StateRecord(state.id, state) for state in (lighter_product, heavier_product)
    )
    result = analyze(case, EvidenceCatalog(state_records=known_products))
    reaction = result.candidates.reactions[hypothesis.candidate.id]
    assert reaction.origin == "mechanical"
    assert result.evaluation.reaction_assessments[reaction.id]["consistency"].verdict == "pass"


def test_resonant_molecular_exchange_checks_charge_stripped_graphs() -> None:
    pytest.importorskip("rdkit.Chem")
    composition = {"C": 2, "H": 6, "O": 1}
    ion = candidate_state(composition, 1, structure="smiles:CC[OH+]")
    for structure, verdict in (("smiles:CCO", "pass"), ("smiles:COC", "fail"), (None, "unknown")):
        neutral = candidate_state(composition, 0, structure=structure)
        reaction = replace(
            _transfer(ion, neutral, neutral, ion), process="resonant_charge_exchange"
        )
        states = CandidateSet(states={state.id: state for state in (ion, neutral)})
        assert consistency_claim(reaction, states).verdict == verdict


def test_resonant_molecular_exchange_cannot_be_decided_by_an_opaque_label() -> None:
    neutral = candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="unresolved")
    ion = candidate_state(neutral.composition, 1, structure=neutral.structure)
    reaction = replace(_transfer(ion, neutral, neutral, ion), process="resonant_charge_exchange")
    states = CandidateSet(states={state.id: state for state in (ion, neutral)})
    assert consistency_claim(reaction, states).verdict == "unknown"


def test_elastic_energy_identity_is_checked_without_requiring_energy_data() -> None:
    molecule, atom, electron = (
        candidate_state({"F": 2}, 0),
        candidate_state({"F": 1}, 0),
        electron_state(),
    )
    states = (molecule, atom, electron)
    reaction = ReactionCandidate(
        "elastic",
        (Term(electron.id), Term(molecule.id)),
        (Term(molecule.id), Term(electron.id)),
        "electron",
        "elastic",
        "test",
        "test",
        0,
    )
    valid, values = _energy_result(reaction, states)
    assert valid.verdict == "pass"
    assert valid.proposition == "elastic_internal_energy_identity"
    assert values == {}
    candidates = CandidateSet(
        states={state.id: state for state in states}, reactions={reaction.id: reaction}
    )
    catalog = EvidenceCatalog()
    conditions = Conditions()
    requested = resolve_quantity(
        DataRequest(reaction.id, "delta_h_eV"),
        candidates=candidates,
        evaluation=evaluate(candidates, catalog, conditions, layers=()),
        catalog=catalog,
        conditions=conditions,
    ).document()
    assert (requested["status"], requested["value"]) == ("available", 0.0)
    assert requested["record_refs"] == []

    dissociation = replace(reaction, products=(Term(electron.id), Term(atom.id, 2)))
    assert consistency_claim(
        dissociation, CandidateSet(states={s.id: s for s in states})
    ).verdict == ("fail")
    invalid, values = _energy_result(dissociation, states)
    assert invalid.verdict == "fail"
    assert invalid.proposition == "elastic_internal_energy_identity"
    assert values == {}


def _binding_result(
    affinity: float, declarations: tuple[StateRecord, ...] = ()
) -> tuple[dict[str, Assessment], StateEvidence]:
    parent = candidate_state({"O": 2}, 0)
    anion = candidate_state({"O": 2}, -1)
    candidates = CandidateSet(states={state.id: state for state in (parent, anion)})
    catalog = EvidenceCatalog(state_records=(_energy_record(parent, affinity), *declarations))
    evaluation = evaluate(candidates, catalog, Conditions(), layers=("state",))
    return evaluation.state_assessments[anion.id], evaluation.state_evidence[anion.id]


@pytest.mark.parametrize("affinity", [-1.0, 1.0])
@pytest.mark.parametrize("tier", ["imported", "reviewed"])
def test_unknown_placeholder_retains_the_existing_affinity_binding_conclusion(
    affinity: float, tier: str
) -> None:
    anion = candidate_state({"O": 2}, -1)
    placeholder = StateRecord(
        "placeholder", anion, existence="unknown", tier=tier, review_scope=("state_existence",)
    )
    baseline_claims, _ = _binding_result(affinity)
    claims, evidence = _binding_result(affinity, (placeholder,))
    baseline = _proposition(baseline_claims, "ground_anion_electron_binding")
    actual = _proposition(claims, "ground_anion_electron_binding")
    assert actual == baseline
    assert actual.verdict == ("pass" if affinity > 0 else "fail")
    assert actual.proposition == "ground_anion_electron_binding"
    assert _proposition(claims, "state_existence_support").verdict == "unknown"
    assert {item.quantity for item in actual.record_inputs} == {"electron_affinity_eV"}
    assert {item.target for item in actual.record_inputs} == {"O2@ground"}
    assert evidence.match == "exact"
    assert evidence.records == (placeholder,)


@pytest.mark.parametrize("affinity", [-1.0, 1.0])
@pytest.mark.parametrize(
    ("existence", "expected"), [("confirmed", "pass"), ("hypothetical", "unknown")]
)
def test_reviewed_existence_and_electron_binding_are_independent(
    existence: str, affinity: float, expected: str
) -> None:
    anion = candidate_state({"O": 2}, -1)
    declared = StateRecord(
        "explicit",
        anion,
        existence=existence,
        existence_source="explicit existence source",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    claims, evidence = _binding_result(affinity, (declared,))
    judgment = _proposition(claims, "state_existence_support")
    assert judgment.verdict == expected
    assert judgment.proposition == "state_existence_support"
    assert evidence.records == (declared,)
    binding = _proposition(claims, "ground_anion_electron_binding")
    assert binding.verdict == ("pass" if affinity > 0 else "fail")
    assert {item.quantity for item in binding.record_inputs} == {"electron_affinity_eV"}
    assert calculation_record_reference(declared) not in {
        item.record_ref for item in binding.record_inputs
    }


@pytest.mark.parametrize("existence", ["confirmed", "hypothetical"])
def test_positive_affinity_does_not_review_an_existence_assertion(existence: str) -> None:
    anion = candidate_state({"O": 2}, -1)
    declared = StateRecord(
        "unreviewed",
        anion,
        existence=existence,
        existence_source="unreviewed existence source",
        review_scope=("state_existence",),
    )
    claims, evidence = _binding_result(1.0, (declared,))
    judgment = _proposition(claims, "state_existence_support")
    assert judgment.verdict == "unknown"
    assert {item.quantity for item in judgment.requirements} == {"state_existence"}
    assert {item.responsibility for item in judgment.requirements} == {
        "source_review" if existence == "confirmed" else "source_information"
    }
    assert _proposition(claims, "ground_anion_electron_binding").verdict == "pass"
    assert evidence.records == (declared,)


def test_competing_reviewed_existence_assertions_remain_unknown_with_affinity() -> None:
    anion = candidate_state({"O": 2}, -1)
    confirmed = StateRecord(
        "confirmed",
        anion,
        existence="confirmed",
        existence_source="positive existence source",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    conflicting = replace(confirmed, id="disputed", status="conflicting")
    for declarations in ((confirmed, conflicting), (conflicting, confirmed)):
        claims, evidence = _binding_result(1.0, declarations)
        judgment = _proposition(claims, "state_existence_support")
        assert judgment.verdict == "unknown"
        assert evidence.match == "exact"
        assert {
            (need.responsibility, need.target, need.quantity) for need in judgment.requirements
        } == {("source_review", anion.id, "state_existence")}
        assert {record.id for record in evidence.records} == {record.id for record in declarations}
        assert _proposition(claims, "ground_anion_electron_binding").verdict == "pass"


def _thermal_inputs() -> tuple[ReactionCandidate, tuple[StateRecord, StateRecord]]:
    """An analytical NASA model whose F2 -> 2F standard Gibbs change is zero."""
    atom = candidate_state({"F": 1}, 0)
    molecule = candidate_state({"F": 2}, 0)
    atomic = Thermo(
        (3.5, 0, 0, 0, 0, 0, 0),
        (3.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        source="fit A",
        tier="reviewed",
        phase="gas",
        standard_pressure_Pa=100000,
        review_scope=("thermochemical_model",),
    )
    diatomic = replace(
        atomic,
        low=tuple(2 * value for value in atomic.low),
        high=tuple(2 * value for value in atomic.high),
    )
    records = (
        StateRecord("atom", atom, thermo=atomic),
        StateRecord("molecule A", molecule, thermo=diatomic),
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
    return reaction, records


def _thermal_result(
    reaction: ReactionCandidate, records: tuple[StateRecord, ...], *, quantities: tuple[str, ...]
) -> tuple[Assessment, Assessment, dict[str, QuantityCalculation]]:
    catalog = EvidenceCatalog(state_records=records)
    states = {record.candidate.id: record.candidate for record in records}
    molecule = states[reaction.reactants[0].species]
    candidates = CandidateSet(states=states, reactions={reaction.id: reaction})
    conditions = Conditions(gas_temperature_K=300)
    evaluation = evaluate(candidates, catalog, conditions)
    for quantity in quantities:
        resolve_quantity(
            DataRequest(reaction.id, quantity),
            candidates=candidates,
            evaluation=evaluation,
            catalog=catalog,
            conditions=conditions,
        ).document()
    return (
        evaluation.state_assessments[molecule.id]["thermochemistry"],
        evaluation.reaction_assessments[reaction.id]["thermochemistry"],
        calculation_payloads(evaluation, reaction.id),
    )


def test_duplicate_nasa_citations_preserve_scientific_values_and_original_records() -> None:
    reaction, (atom, molecule) = _thermal_inputs()
    assert molecule.thermo is not None
    another = replace(
        molecule,
        id="molecule B",
        thermo=replace(molecule.thermo, source="fit B", tier="curated"),
    )
    baseline = _thermal_result(reaction, (atom, molecule), quantities=("delta_g_eV",))
    for records in ((atom, molecule, another), (another, molecule, atom), (atom, another)):
        availability, relation, calculations = _thermal_result(
            reaction, records, quantities=("delta_g_eV",)
        )
        assert availability.verdict == baseline[0].verdict == "pass"
        assert availability.proposition == "thermochemical_representation_availability"
        assert relation.verdict == baseline[1].verdict == "not_applicable"
        assert relation.proposition == "reaction_energy_relation"
        assert not relation.requirements
        for quantity, calculated in calculations.items():
            previous = baseline[2][quantity]
            assert calculated.status == previous.status
            assert calculated.value == previous.value
            assert calculated.unit == previous.unit
            assert calculated.conditions == previous.conditions
        assert calculations["delta_g_eV"].value == pytest.approx(0, abs=1e-12)
        assert len(EvidenceCatalog(state_records=records).state_records) == len(records)


@pytest.mark.parametrize(
    ("change", "point_conflict"),
    [
        ({"low": (7.1, 0, 0, 0, 0, 0, 0)}, True),
        ({"high": (7.1, 0, 0, 0, 0, 0, 0)}, False),
        ({"t_min": 250}, False),
        ({"t_min": 500}, False),
        ({"t_mid": 1200}, False),
        ({"t_max": 5000}, False),
        ({"phase": "solid"}, False),
        ({"standard_pressure_Pa": 101325}, False),
    ],
)
def test_nasa_point_conflict_requires_distinct_applicable_contributions(change, point_conflict):
    reaction, (atom, molecule) = _thermal_inputs()
    assert molecule.thermo is not None
    another = replace(molecule, id="other fit", thermo=replace(molecule.thermo, **change))
    requested = ("delta_g_eV", "equilibrium_constant_number_density")
    baseline = _thermal_result(reaction, (atom, molecule), quantities=requested)[2]
    for records in ((atom, molecule, another), (another, molecule, atom)):
        availability, relation, calculations = _thermal_result(
            reaction, records, quantities=requested
        )
        assert availability.verdict == "unknown"
        assert relation.verdict == "not_applicable"
        assert not relation.requirements
        assert availability.proposition == "thermochemical_representation_availability"
        assert {(need.responsibility, need.quantity) for need in availability.requirements} == {
            ("source_review", "NASA7")
        }
        assert relation.proposition == "reaction_energy_relation"
        if point_conflict:
            assert calculations["delta_g_eV"].status == "unavailable"
            assert all(item.quantity == "NASA7" for item in calculations["delta_g_eV"].requirements)
            assert calculations["delta_g_eV"].value is None
            assert calculations["equilibrium_constant_number_density"].value is None
        else:
            assert calculations["delta_g_eV"].status == "computed"
            assert calculations == baseline


@pytest.mark.parametrize("keep_nasa", [False, True])
def test_formation_conflict_does_not_hide_an_independent_nasa_model(keep_nasa: bool) -> None:
    reaction, (atom, molecule) = _thermal_inputs()
    molecule = replace(
        molecule,
        thermo=molecule.thermo if keep_nasa else None,
        properties={
            "enthalpy_formation_eV": Property(
                1, "eV", tier="reviewed", review_scope=("enthalpy_formation_eV",)
            )
        },
    )
    another = replace(
        molecule,
        id="other formation value",
        properties={
            "enthalpy_formation_eV": Property(
                2, "eV", tier="reviewed", review_scope=("enthalpy_formation_eV",)
            )
        },
    )
    for records in ((atom, molecule, another), (another, molecule, atom)):
        availability, relation, calculations = _thermal_result(
            reaction, records, quantities=("delta_h_eV", "delta_g_eV")
        )
        assert availability.verdict == ("pass" if keep_nasa else "unknown")
        assert availability.proposition == "thermochemical_representation_availability"
        assert relation.proposition == "reaction_energy_relation"
        assert calculations["delta_h_eV"].status == "unavailable"
        assert any(
            need.responsibility == "source_review"
            and need.quantity == "enthalpy_formation_eV"
            and need.target == molecule.candidate.id
            for need in calculations["delta_h_eV"].requirements
        )
        assert calculations["delta_h_eV"].value is None
        assert (calculations["delta_g_eV"].value is not None) == keep_nasa


def test_unqualified_null_does_not_hide_a_reviewed_formation_value() -> None:
    from reactgen.records import FormationReference

    reference = FormationReference(0, "standard_elements", 100000)
    reaction, (atom, molecule) = _thermal_inputs()
    atom = replace(
        atom,
        properties={
            "enthalpy_formation_eV": Property(
                0,
                "eV",
                tier="reviewed",
                formation_reference=reference,
                review_scope=("enthalpy_formation_eV",),
            )
        },
    )
    molecule = replace(
        molecule,
        thermo=None,
        properties={
            "enthalpy_formation_eV": Property(
                1,
                "eV",
                tier="reviewed",
                formation_reference=reference,
                review_scope=("enthalpy_formation_eV",),
            )
        },
    )
    null = replace(
        molecule,
        id="unqualified null",
        properties={
            "enthalpy_formation_eV": Property(
                None, "eV", tier="curated", review_scope=("enthalpy_formation_eV",)
            )
        },
    )
    baseline = _thermal_result(reaction, (atom, molecule), quantities=("delta_h_eV",))
    for records in ((atom, molecule, null), (null, molecule, atom)):
        actual = _thermal_result(reaction, records, quantities=("delta_h_eV",))
        assert actual == baseline
        assert actual[0].verdict == "pass"
        assert actual[2]["delta_h_eV"].value == -1


def _elastic_rate() -> tuple[ReactionCandidate, NumericDataset]:
    electron, atom = electron_state(), candidate_state({"Ar": 1}, 0)
    reaction = ReactionCandidate(
        "elastic rate",
        (Term(electron.id), Term(atom.id)),
        (Term(electron.id), Term(atom.id)),
        "electron",
        "elastic",
        "test",
        "test",
        0,
    )
    dataset = NumericDataset(
        "reviewed numerical value",
        "rate_coefficient",
        "constant",
        unit="m3/s",
        independent_variable="gas_temperature",
        observable="reaction_rate",
        parameters={"value": 1e-15},
        validity=Validity("gas_temperature", 300, 300, "K"),
        tier="reviewed",
        review_scope=("rate_coefficient",),
    )
    return reaction, dataset


@pytest.mark.parametrize("unit", ["m3/s", "s-1"])
def test_reviewed_numerical_data_does_not_establish_a_channel_assertion(unit: str) -> None:
    reaction, dataset = _elastic_rate()
    evidence = ReactionEvidence(overlay_datasets=(replace(dataset, unit=unit),))
    channel = assess_reaction_evidence(reaction, evidence)
    numerical = kinetics_assessment(data_use(reaction, evidence, Conditions(gas_temperature_K=300)))
    assert channel.verdict == "unknown"
    assert channel.proposition == "channel_evidence_support"
    assert numerical.verdict == ("pass" if unit == "m3/s" else "fail")


def test_invalid_numerical_data_does_not_deny_an_explicit_reviewed_channel() -> None:
    reaction, dataset = _elastic_rate()
    record = ReactionRecord(
        "channel assertion",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (),
        tier="reviewed",
        review_scope=("channel_assertion",),
    )
    evidence = ReactionEvidence((record,), overlay_datasets=(replace(dataset, unit="s-1"),))
    assert assess_reaction_evidence(reaction, evidence).verdict == "pass"
    assert (
        kinetics_assessment(data_use(reaction, evidence, Conditions(gas_temperature_K=300))).verdict
        == "fail"
    )


def test_evaluation_forwards_numeric_selection_without_qualifying_channel_or_state() -> None:
    reaction, first = _elastic_rate()
    second = replace(first, id="requested value", parameters={"value": 2e-15})
    states = (electron_state(), candidate_state({"Ar": 1}, 0))
    candidates = CandidateSet(
        states={state.id: state for state in states}, reactions={reaction.id: reaction}
    )
    catalog = EvidenceCatalog(overlay_datasets={reaction.id: (first, second)})
    selection = DataSelection({"rate_coefficient": QuantitySelection(record=second.id)})
    result = evaluate(
        candidates,
        catalog,
        Conditions(gas_temperature_K=300),
        selection,
        layers=("state", "kinetics", "reaction_evidence"),
    )
    assert quantity_payload(result, reaction.id, "rate_coefficient").dataset_id == second.id
    assert quantity_payload(result, reaction.id, "rate_coefficient").value == 2e-15
    assert result.reaction_assessments[reaction.id]["reaction_evidence"].verdict == "unknown"
    assert (
        _proposition(result.state_assessments["Ar@ground"], "state_existence_support").verdict
        == "unknown"
    )
