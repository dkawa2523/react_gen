"""Calculation inputs remain separate from reaction-energy propositions.

The synthetic NASA7 polynomials assign twice the atomic H/RT and S/R to
the molecule. Thus F2 -> 2 F has zero standard Gibbs change and a known
number-density equilibrium dimension, independent of the chosen Hf values.
The standard concentration relation is described by Cantera:
https://www.cantera.org/stable/cxx/d7/dfa/classCantera_1_1IdealGasPhase.html .
"""

from csv import DictReader
from dataclasses import replace

import pytest
from quantity_helpers import calculation_payloads, quantity_payload, saved_quantities

from reactgen import export
from reactgen.assessment import assess_state_thermochemistry, evaluate
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, electron_state, parse_state_id
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, StateEvidence
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.pipeline import analyze
from reactgen.quantities import resolve as resolve_quantity
from reactgen.records import (
    FormationReference,
    Property,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.thermo import AVOGADRO, GAS_CONSTANT, formation_delta, net_stoichiometry


def inputs():
    atom, molecule = (candidate_state({"F": count}, 0) for count in (1, 2))
    nasa = Thermo(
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
    reference = FormationReference(298.15, "standard_elements", 100000)
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "enthalpy_formation_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    formation_reference=reference,
                    review_scope=("enthalpy_formation_eV",),
                )
            },
            thermo=nasa
            if state == atom
            else replace(
                nasa,
                low=tuple(2 * coefficient for coefficient in nasa.low),
                high=tuple(2 * coefficient for coefficient in nasa.high),
            ),
        )
        for state, value in ((atom, 1.0), (molecule, 3.0))
    )
    reaction = ReactionCandidate(
        "thermal",
        (Term(molecule.id),),
        (Term(atom.id, 2),),
        "neutral",
        "dissociation",
        "test",
        "test",
        0,
    )
    return reaction, records


def result(reaction, records, temperature=300, *, quantities):
    states = {record.candidate.id: record.candidate for record in records}
    if any(term.species == "e" for term in (*reaction.reactants, *reaction.products)):
        states["e"] = electron_state()
    candidates = CandidateSet(states=states, reactions={reaction.id: reaction})
    catalog = EvidenceCatalog(state_records=records)
    conditions = Conditions(gas_temperature_K=temperature)
    evaluation = evaluate(candidates, catalog, conditions)
    for quantity in quantities:
        resolve_quantity(
            DataRequest(reaction.id, quantity),
            evaluation=evaluation,
            conditions=conditions,
        ).document()
    return (
        calculation_payloads(evaluation, reaction.id),
        evaluation.reaction_assessments[reaction.id]["energy_relation"],
    )


def _analyze_quantities(case, catalog, requests):
    analysis = analyze(case, catalog)
    for target, quantities in requests.items():
        for quantity in quantities:
            analysis.query(DataRequest(target, quantity)).document()
    return analysis


@pytest.mark.parametrize("change", ["same_fit", "missing_origin", "other_origin", "other_fit"])
def test_standard_pair_uses_qualified_models_and_common_reference(change):
    from reactgen.thermal_pair import pair_component_requests, standard_thermochemistry_pair

    reaction, (atom, molecule) = inputs()
    reference = {
        "element_basis": "elements_standard_states",
        "formation_temperature_K": 298.15,
        "standard_pressure_Pa": 100000,
    }
    original = {"thermodynamic_reference": reference}
    atom = replace(atom, thermo=replace(atom.thermo, source_declaration=original))
    molecule = replace(molecule, thermo=replace(molecule.thermo, source_declaration=original))
    # The supplier, point and low-temperature numbers agree in all four cases.
    # The second fit is independently selected for Gibbs and has its own record ID.
    other = replace(atom, id="second-fit")
    if change == "missing_origin":
        other = replace(other, thermo=replace(other.thermo, source_declaration={}))
    elif change == "other_origin":
        other = replace(
            other,
            thermo=replace(
                other.thermo,
                source_declaration={
                    "thermodynamic_reference": reference | {"formation_temperature_K": 273.15}
                },
            ),
        )
    elif change == "other_fit":
        other = replace(other, thermo=replace(other.thermo, high=(4.0, *other.thermo.high[1:])))
    conditions = Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000)
    candidates = CandidateSet(
        states={r.candidate.id: r.candidate for r in (atom, molecule)},
        reactions={reaction.id: reaction},
    )
    catalog = EvidenceCatalog(state_records=(molecule, atom, other))
    evaluation = evaluate(candidates, catalog, conditions)
    pair = DataRequest(
        reaction.id, "standard_thermochemistry_pair", conditions=conditions.document()
    )
    components = []
    for request, record in zip(pair_component_requests(pair), (atom, other), strict=True):
        policy = DataSelection(
            targets={
                atom.candidate.id: {
                    "thermochemical_model": QuantitySelection(
                        record=calculation_record_reference(record)
                    )
                }
            }
        )
        value = resolve_quantity(
            request, evaluation=evaluation, conditions=conditions, selection=policy
        )
        assert value.status == "available"
        assert value.document()["value"] == pytest.approx(0.0, abs=1e-12)
        components.append(value)
    paired = standard_thermochemistry_pair(
        pair,
        reaction,
        tuple(components),
        evaluation.state_evidence,
        evaluation.reaction_evidence[reaction.id],
    )
    if change == "same_fit":
        assert paired["status"] == "available"
        basis = paired["thermal_basis"]
        assert basis["energy_reference"]["formation_temperature_K"] == 298.15
        atomic = next(item for item in basis["states"] if item["target"] == atom.candidate.id)
        assert set(atomic["record_refs"]) == {
            calculation_record_reference(r) for r in (atom, other)
        }
        assert atomic["coefficient"] == 2
    else:
        assert paired["status"] == "unavailable"
        assert "thermal_basis" not in paired


def test_formation_balance_and_standard_point_follow_their_own_method():
    reaction, records = inputs()
    catalog = EvidenceCatalog(state_records=records)
    states = {record.candidate.id: record.candidate for record in records}
    candidates = CandidateSet(states=states, reactions={reaction.id: reaction})
    conditions = Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000)
    methods = {
        "delta_h_standard_eV": QuantitySelection(judge_by="either", calculation_records=()),
        "enthalpy_formation_eV": QuantitySelection(judge_by="calculation", calculation_records=()),
    }
    selection = DataSelection(quantities=methods)
    evaluation = evaluate(candidates, catalog, conditions, selection=selection)

    def point(name, policy=selection):
        return resolve_quantity(
            DataRequest(reaction.id, name),
            evaluation=evaluation,
            conditions=conditions,
            selection=policy,
        ).document()

    standard = point("delta_h_standard_eV")
    assert standard["selected_method"] == "reference"
    assert standard["method_results"]["reference"]["value"] == pytest.approx(0, abs=1e-12)
    assert standard["method_results"]["calculation"]["status"] != "available"
    only_engine = DataSelection(
        quantities={
            "delta_h_standard_eV": replace(methods["delta_h_standard_eV"], judge_by="calculation")
        }
    )
    assert point("delta_h_standard_eV", only_engine)["status"] != "available"
    assert point("delta_h_eV")["status"] != "available"
    assert point("delta_h_eV", DataSelection())["value"] == pytest.approx(-1.0)


def test_thermal_calculations_keep_conditions_and_reaction_claim_separate():
    reaction, records = inputs()
    calculations, energy = result(
        reaction,
        records,
        quantities=(
            "state_energy_difference_eV",
            "delta_h_eV",
            "delta_h_standard_eV",
            "delta_g_eV",
            "equilibrium_constant_number_density",
        ),
    )
    thermal = {
        name: calculations[name]
        for name in (
            "delta_h_eV",
            "delta_h_standard_eV",
            "delta_g_eV",
            "equilibrium_constant_number_density",
        )
    }
    assert all(calculation.status == "computed" for calculation in thermal.values())
    # Finite-temperature H/G are independent results, not zero-K state differences.
    assert calculations["state_energy_difference_eV"].status == "unavailable"
    assert all(calculation.requirements == () for calculation in thermal.values())
    assert calculations["delta_h_eV"].value == -1.0
    assert calculations["delta_h_eV"].conditions["delta_h_reference_temperature_K"] == 298.15
    assert calculations["delta_h_standard_eV"].value == pytest.approx(0, abs=1e-12)
    assert calculations["delta_h_standard_eV"].conditions == {
        "delta_h_standard_temperature_K": 300,
        "delta_h_standard_reference_pressure_Pa": 100000,
    }
    assert calculations["delta_g_eV"].value == pytest.approx(0, abs=1e-12)
    constant = calculations["equilibrium_constant_number_density"]
    assert constant.value == pytest.approx(100000 / (GAS_CONSTANT * 300) * AVOGADRO)
    assert constant.unit == "m-3"
    assert energy.verdict == "not_applicable"
    assert not energy.requirements


def test_nonconserved_equation_cannot_supply_reaction_quantities_after_save(tmp_path):
    _, records = inputs()
    case = Case.from_document(
        {
            "gases": ["F2"],
            "conditions": {"gas_temperature_K": 300},
            "limits": {"max_atoms": 2, "max_depth": 1},
            "reactions": [{"equation": "F2 -> F", "process": "dissociation"}],
            "screening": {"layers": ["state", "thermochemistry", "energy", "rate_coefficient"]},
        }
    )
    target = case.reactions[0].candidate.id
    source = normalized_dataset(
        {
            "id": "test-rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "unit": "s-1",
            "status": "reviewed",
            "parameters": {"value": 1e5},
            "validity": {"quantity": "gas_temperature", "unit": "K", "minimum": 250},
            "review_scope": ["rate_coefficient"],
        }
    )
    catalog = EvidenceCatalog(state_records=records, overlay_datasets={target: (source,)})
    export.write(
        tmp_path,
        _analyze_quantities(
            case,
            catalog,
            {
                target: (
                    "delta_h_eV",
                    "delta_h_standard_eV",
                    "delta_g_eV",
                    "equilibrium_constant_number_density",
                    "standard_thermochemistry_pair",
                )
            },
        ),
    )
    saved = export.read(tmp_path, verify_views=True)
    reaction = next(item for item in saved["reactions"] if item["id"] == target)
    assert reaction["assessments"]["conservation"]["verdict"] == "fail"
    assert reaction["assessments"]["rate_coefficient"]["verdict"] == "not_applicable"
    quantities = saved_quantities(saved, reaction["id"])
    assert {calc["status"] for calc in quantities.values()} == {"not_applicable"}
    assert {calc["value"] for calc in quantities.values() if "value" in calc} == {None}
    pair = quantities["standard_thermochemistry_pair"]
    assert "value" not in pair
    assert pair["requirements"] == []
    assert saved_quantities(saved, reaction["id"])["rate_coefficient"]["status"] == "not_applicable"
    assert saved_quantities(saved, reaction["id"])["rate_coefficient"]["value"] is None
    assert (
        saved_quantities(saved, reaction["id"])["rate_coefficient"]["datasets"][0]["value"] == 1e5
    )


def test_unresolved_isotope_inventory_blocks_only_the_unresolved_reaction_quantities(tmp_path):
    molecule = "O2@ground;structure=smiles:[18O]=[18O]"
    fragment = "O@ground;structure=smiles:[18O]"
    case = Case.from_document(
        {
            "gases": ["Ar"],
            "supplies": [molecule],
            "conditions": {"gas_temperature_K": 300},
            "limits": {"max_atoms": 2, "max_depth": 1},
            "screening": {"layers": ["thermochemistry"], "processes": ["neutral:dissociation"]},
            "reactions": [
                {"equation": f"Ar + {molecule} -> Ar + 2 O", "process": "dissociation"},
                {"equation": f"Ar + {molecule} -> Ar + 2 {fragment}", "process": "dissociation"},
            ],
        }
    )
    # Give every state a complete synthetic declaration so only the isotope balance differs.
    _, (atom, dimer) = inputs()
    records = []
    for identifier, source in ((fragment, atom), ("O", atom), (molecule, dimer)):
        state = parse_state_id(identifier)
        assert state is not None
        records.append(replace(source, id=state.id, candidate=state))
    requested = {
        item.candidate.id: (
            "delta_h_eV",
            "delta_h_standard_eV",
            "delta_g_eV",
            "equilibrium_constant_number_density",
        )
        for item in case.reactions
    }
    export.write(
        tmp_path,
        _analyze_quantities(
            case,
            EvidenceCatalog(state_records=tuple(records)),
            requested,
        ),
    )
    saved = export.read(tmp_path, verify_views=True)
    requested = {item.candidate.id for item in case.reactions}
    reactions = {
        any("18O" in term["species"] for term in row["products"]): row
        for row in saved["reactions"]
        if row["id"] in requested
    }
    incomplete, exact = reactions[False], reactions[True]
    inventory = incomplete["assessments"]["conservation"]
    assert inventory["verdict"] == "unknown"
    assert {need["quantity"] for need in inventory["requirements"]} == {"isotopic_composition"}
    for calculation in saved_quantities(saved, incomplete["id"]).values():
        assert calculation["status"] == "unavailable"
        assert calculation["value"] is None
        assert [
            {name: value for name, value in item.items() if value is not None}
            for item in calculation["requirements"]
        ] == inventory["requirements"]
    assert exact["assessments"]["conservation"]["verdict"] == "pass"
    assert saved_quantities(saved, exact["id"])["delta_h_eV"]["value"] == -1.0
    assert all(
        calculation["status"] == "available"
        for calculation in saved_quantities(saved, exact["id"]).values()
    )


@pytest.mark.parametrize("temperature", [None, 150, 7000])
def test_temperature_input_and_domain_limits_do_not_change_reference_formation_delta(temperature):
    reaction, records = inputs()
    calculations, energy = result(
        reaction,
        records,
        temperature,
        quantities=("delta_h_eV", "delta_g_eV", "equilibrium_constant_number_density"),
    )
    assert calculations["delta_h_eV"].status == "computed"
    assert calculations["delta_h_eV"].value == -1.0
    expected = "needs_input" if temperature is None else "out_of_range"
    for quantity in ("delta_g_eV", "equilibrium_constant_number_density"):
        calculation = calculations[quantity]
        assert calculation.status == expected
        assert calculation.value is None
        if temperature is None:
            assert all(item.responsibility == "user_inputs" for item in calculation.requirements)
            assert {item.quantity for item in calculation.requirements} == {"gas_temperature_K"}
        else:
            assert calculation.conditions["temperature_K"] == temperature
            assert all(
                item.responsibility == "source_information" for item in calculation.requirements
            )
            assert all("extrapolating" in item.reason for item in calculation.requirements)
    assert energy.verdict == "not_applicable"
    assert not energy.requirements
    assert "gas_temperature_K" not in energy.message


@pytest.mark.parametrize("qualifier", ["upper limit", "lower limit", "approximately", "unknown"])
def test_formation_qualifier_is_not_consumed_as_a_point_and_preserves_independent_nasa(qualifier):
    reaction, (atom, molecule) = inputs()
    original = atom.properties["enthalpy_formation_eV"]
    atom = replace(
        atom,
        properties={"enthalpy_formation_eV": replace(original, qualifier=qualifier)},
    )
    calculations, energy = result(
        reaction,
        (atom, molecule),
        quantities=("delta_h_eV", "delta_g_eV", "equilibrium_constant_number_density"),
    )
    enthalpy = calculations["delta_h_eV"]
    assert enthalpy.status == "unavailable"
    assert any(item.quantity == "enthalpy_formation_eV.qualifier" for item in enthalpy.requirements)
    assert calculations["delta_g_eV"].status == "computed"
    assert calculations["equilibrium_constant_number_density"].status == "computed"
    assert "enthalpy_formation_eV" not in energy.message
    assert formation_delta(reaction, {item.id: item for item in (atom, molecule)}) is None
    assert atom.properties["enthalpy_formation_eV"].qualifier == qualifier


def test_missing_reference_is_a_calculation_prerequisite_and_not_an_energy_model_prerequisite():
    reaction, (atom, molecule) = inputs()
    atom = replace(
        atom,
        properties={
            "enthalpy_formation_eV": replace(
                atom.properties["enthalpy_formation_eV"], formation_reference=None
            )
        },
    )
    calculations, energy = result(
        reaction,
        (atom, molecule),
        quantities=("delta_h_eV", "delta_g_eV"),
    )
    enthalpy = calculations["delta_h_eV"]
    assert enthalpy.status == "unavailable"
    assert {(item.target, item.quantity) for item in enthalpy.requirements} == {
        (atom.id, "enthalpy_formation_eV.formation_reference")
    }
    assert calculations["delta_g_eV"].status == "computed"
    assert "formation reference" not in energy.message


@pytest.mark.parametrize("reverse_order", [False, True])
def test_same_state_spectator_does_not_require_its_enthalpy_or_nasa(reverse_order):
    reaction, records = inputs()
    requested = ("delta_h_eV", "delta_g_eV", "equilibrium_constant_number_density")
    baseline = result(reaction, records, quantities=requested)
    spectator = candidate_state({"Ar": 1}, 0)
    reaction = replace(
        reaction,
        reactants=(*reaction.reactants, Term(spectator.id, 0.1), Term(spectator.id, 0.2)),
        products=(*reaction.products, Term(spectator.id, 0.3)),
    )
    records = (*records, StateRecord("spectator", spectator))
    if reverse_order:
        reaction = replace(
            reaction,
            reactants=tuple(reversed(reaction.reactants)),
            products=tuple(reversed(reaction.products)),
        )
        records = tuple(reversed(records))
    calculations, _ = result(reaction, records, quantities=requested)
    assert calculations == baseline[0]
    assert spectator.id not in net_stoichiometry(reaction)
    assert spectator.id in {term.species for term in reaction.reactants}


def test_distinct_state_identity_is_not_cancelled_as_a_spectator():
    reaction, records = inputs()
    gas = candidate_state({"Ar": 1}, 0)
    solid = candidate_state({"Ar": 1}, 0, phase="solid")
    reaction = replace(
        reaction,
        reactants=(*reaction.reactants, Term(gas.id)),
        products=(*reaction.products, Term(solid.id)),
    )
    calculations, _ = result(
        reaction,
        (*records, StateRecord("gas spectator", gas), StateRecord("solid product", solid)),
        quantities=("delta_h_eV", "delta_g_eV"),
    )
    assert {gas.id, solid.id} <= net_stoichiometry(reaction).keys()
    assert calculations["delta_h_eV"].status == "unavailable"
    assert any(
        item.responsibility == "external_models" and item.target == solid.id
        for item in calculations["delta_g_eV"].requirements
    )


def test_electron_spectator_remains_outside_the_nasa_channel_contract():
    reaction, records = inputs()
    reaction = replace(
        reaction,
        reactants=(Term("e"), *reaction.reactants),
        products=(Term("e"), *reaction.products),
        family="electron",
    )
    calculations, _ = result(reaction, records, quantities=("delta_h_eV", "delta_g_eV"))
    assert calculations["delta_h_eV"].status == "computed"
    assert calculations["delta_g_eV"].status == "unavailable"
    assert not calculations["delta_g_eV"].requirements
    assert "exclude electron channels" in calculations["delta_g_eV"].reason


def test_nasa_qualification_and_temperature_input_are_not_the_same_missing_information():
    reaction, (atom, molecule) = inputs()
    atom = replace(atom, thermo=replace(atom.thermo, tier="imported"))
    calculations, _ = result(
        reaction,
        (atom, molecule),
        None,
        quantities=("delta_h_eV", "delta_g_eV"),
    )
    assert calculations["delta_g_eV"].status == "unavailable"
    assert {item.responsibility for item in calculations["delta_g_eV"].requirements} == {
        "source_review"
    }
    assert calculations["delta_h_eV"].value == -1.0


def test_equilibrium_numerical_underflow_does_not_discard_a_finite_gibbs_value():
    reaction, (atom, molecule) = inputs()
    extreme = (3.5, 0, 0, 0, 0, 1e10, 0)
    atom = replace(atom, thermo=replace(atom.thermo, low=extreme, high=extreme))
    calculations, _ = result(
        reaction,
        (atom, molecule),
        quantities=("delta_g_eV", "equilibrium_constant_number_density"),
    )
    assert calculations["delta_g_eV"].status == "computed"
    assert calculations["delta_g_eV"].value > 0.0
    constant = calculations["equilibrium_constant_number_density"]
    assert constant.status == "unavailable"
    assert "numerical_range" in constant.requirements[0].quantity


def test_surface_reservoir_is_not_silently_omitted_from_reaction_thermochemistry():
    reaction, records = inputs()
    requested = ("delta_h_eV", "delta_g_eV", "equilibrium_constant_number_density")
    calculations, _ = result(
        replace(reaction, family="surface", surface="wall"), records, quantities=requested
    )
    assert all(calculation.status == "unavailable" for calculation in calculations.values())
    assert all(
        item.quantity == "surface_thermochemical_balance"
        for calculation in calculations.values()
        for item in calculation.requirements
    )


@pytest.mark.parametrize("phase", ["solid", "unknown"])
def test_model_representation_does_not_borrow_a_different_target_phase(phase):
    _, (atom, _) = inputs()
    state = candidate_state({"F": 1}, 0, phase=phase)
    record = replace(atom, id=state.id, candidate=state, properties={})
    availability = assess_state_thermochemistry(state, StateEvidence("exact", (record,)))
    assert availability.verdict == "unknown"
    assert availability.requirements[0].responsibility == (
        "identity" if phase == "unknown" else "source_review"
    )
    assert availability.requirements[0].quantity == (
        "phase" if phase == "unknown" else "thermochemical_model.phase"
    )


def _identity_evaluation(
    state,
    temperature,
    *,
    electron=False,
    surface=None,
    evidence=None,
    quantities=(),
):
    collider = candidate_state({"He": 1}, 0)
    terms = (Term(state.id), Term(collider.id))
    states = {item.id: item for item in (state, collider)}
    if electron:
        terms = (*terms, Term("e"))
        states["e"] = electron_state()
    reaction = ReactionCandidate(
        "identity",
        terms,
        tuple(reversed(terms)),
        "surface" if surface else "electron" if electron else "neutral",
        "elastic",
        "test",
        "test",
        0,
        surface=surface,
    )
    candidates = CandidateSet(states=states, reactions={reaction.id: reaction})
    catalog = evidence or EvidenceCatalog()
    conditions = Conditions(gas_temperature_K=temperature)
    evaluation = evaluate(
        candidates,
        catalog,
        conditions,
        layers=("state", "thermochemistry", "energy", "rate_coefficient", "reaction_evidence"),
    )
    for quantity in quantities:
        resolve_quantity(
            DataRequest(reaction.id, quantity),
            evaluation=evaluation,
            conditions=conditions,
        ).document()
    return evaluation, reaction


@pytest.mark.parametrize("temperature", [None, 150, 300, 7000])
def test_thermal_identity_does_not_require_or_consume_temperature_pressure_or_polynomials(
    temperature,
):
    state = candidate_state({"Ar": 1}, 0)
    evaluation, reaction = _identity_evaluation(
        state,
        temperature,
        quantities=(
            "delta_h_eV",
            "delta_h_standard_eV",
            "delta_g_eV",
            "equilibrium_constant_number_density",
        ),
    )
    calculations = calculation_payloads(evaluation, reaction.id)
    for quantity, value in (("delta_g_eV", 0.0), ("equilibrium_constant_number_density", 1.0)):
        result = calculations[quantity]
        assert result.status == "computed"
        assert result.value == value
        assert result.requirements == ()
        assert "temperature_K" not in result.conditions
        assert "standard_pressure_Pa" not in result.conditions
    assert calculations["delta_g_eV"].conditions == {}
    assert calculations["equilibrium_constant_number_density"].conditions == {
        "equilibrium_constant_density_power": 0.0
    }
    assert calculations["delta_h_eV"].value == 0.0
    assert calculations["delta_h_standard_eV"].value == 0.0
    pair = resolve_quantity(
        DataRequest(reaction.id, "standard_thermochemistry_pair"),
        evaluation=evaluation,
        conditions=evaluation.conditions,
    )
    assert pair.status == "not_applicable"
    assert pair.selected_record_refs == ()
    assert calculations["state_energy_difference_eV"].value == 0.0
    for quantity in ("delta_g_eV", "state_energy_difference_eV"):
        reference = DataSelection(quantities={quantity: QuantitySelection(judge_by="reference")})
        requested = resolve_quantity(
            DataRequest(reaction.id, quantity),
            evaluation=evaluation,
            conditions=evaluation.conditions,
            selection=reference,
        )
        assert requested.status != "available"
        assert requested.selected_method is None

    assert evaluation.state_assessments[state.id]["state"].verdict == "unknown"
    assert evaluation.state_assessments[state.id]["thermochemistry"].verdict == "unknown"
    claims = evaluation.reaction_assessments[reaction.id]
    assert claims["state"].verdict == "unknown"
    assert claims["energy_relation"].verdict == "pass"
    assert claims["reaction_evidence"].verdict == claims["rate_coefficient"].verdict == "unknown"


@pytest.mark.parametrize("temperature", [None, 300])
@pytest.mark.parametrize(
    "state_changes",
    [
        {"phase": "unknown"},
        {"phase": "solid"},
        {"kind": "electronic", "label": "4s", "scope": "level"},
    ],
)
def test_thermal_identity_stays_inside_the_identified_gas_ground_scope(state_changes, temperature):
    state = candidate_state({"Ar": 1}, 0, **state_changes)
    evaluation, reaction = _identity_evaluation(
        state,
        temperature,
        quantities=("delta_g_eV", "equilibrium_constant_number_density"),
    )
    calculations = calculation_payloads(evaluation, reaction.id)
    for quantity in ("delta_g_eV", "equilibrium_constant_number_density"):
        result = calculations[quantity]
        assert result.status == "unavailable"
        assert result.value is None
        assert {item.responsibility for item in result.requirements} == (
            {"identity"} if state.phase == "unknown" else {"external_models"}
        )
        assert all(item.target == state.id for item in result.requirements)
    assert evaluation.reaction_assessments[reaction.id]["rate_coefficient"].verdict == "unknown"


@pytest.mark.parametrize("temperature", [None, 300])
@pytest.mark.parametrize("excluded_channel", ["electron", "surface"])
def test_thermal_identity_does_not_bypass_electron_or_surface_model_exclusions(
    excluded_channel, temperature
):
    state = candidate_state({"Ar": 1}, 0)
    evaluation, reaction = _identity_evaluation(
        state,
        temperature,
        electron=excluded_channel == "electron",
        surface="wall" if excluded_channel == "surface" else None,
        quantities=("delta_g_eV", "equilibrium_constant_number_density"),
    )
    calculations = calculation_payloads(evaluation, reaction.id)
    for quantity in ("delta_g_eV", "equilibrium_constant_number_density"):
        result = calculations[quantity]
        assert result.status == "unavailable"
        assert result.value is None
        if excluded_channel == "electron":
            assert not result.requirements
            assert "exclude electron channels" in result.reason
        else:
            assert {item.quantity for item in result.requirements} == {
                "surface_thermochemical_balance"
            }


def test_thermal_identity_does_not_resolve_a_conflicting_energy_declaration():
    state = candidate_state({"Ar": 1}, 0)
    _, reaction = _identity_evaluation(state, None)
    record = ReactionRecord(
        "inconsistent elastic threshold",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (),
        energy_properties={
            "threshold_eV": Property(
                1.0,
                "eV",
                tier="reviewed",
                definition="channel_threshold",
                review_scope=("threshold_eV",),
            )
        },
    )
    evaluation, reaction = _identity_evaluation(
        state,
        None,
        evidence=EvidenceCatalog(reaction_records=(record,)),
        quantities=("delta_g_eV", "equilibrium_constant_number_density"),
    )
    calculations = calculation_payloads(evaluation, reaction.id)
    assert calculations["delta_g_eV"].value == 0.0
    assert calculations["equilibrium_constant_number_density"].value == 1.0
    claims = evaluation.reaction_assessments[reaction.id]
    assert claims["energy_relation"].verdict == "fail"
    assert claims["rate_coefficient"].verdict == claims["state"].verdict == "unknown"


def _direct_standard_record(request, identifier, values, *, temperature=300, pressure=100000):
    return ReactionRecord(
        identifier,
        request.candidate.equation_key,
        request.candidate.family,
        request.process,
        request.states,
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        stabilization=request.stabilization,
        energy_properties={
            quantity: ReactionObservable(
                values[quantity],
                "eV",
                tier="reviewed",
                definition=definition,
                review_scope=(quantity,),
                reaction_conditions=StandardReactionConditions(temperature, pressure),
            )
            for quantity, definition in (
                ("delta_h_standard_eV", "standard_reaction_enthalpy"),
                ("delta_g_standard_eV", "standard_reaction_gibbs_energy"),
            )
            if quantity in values
        },
    )


def test_direct_standard_values_match_branch_direction_and_point_in_saved_csv(tmp_path):
    request = RequestedReaction("F2 -> 2 F", "dissociation")
    values = {"delta_h_standard_eV": -0.2, "delta_g_standard_eV": 0.3}
    good = _direct_standard_record(request, "standard", values)
    different_branch = RequestedReaction(request.equation, "attested")
    different_stabilization = RequestedReaction(
        request.equation, request.process, stabilization="isolated"
    )
    reverse = RequestedReaction("2 F -> F2", "association")
    alternatives = (
        _direct_standard_record(request, "other temperature", values, temperature=500),
        _direct_standard_record(request, "other pressure", values, pressure=101325),
        _direct_standard_record(different_branch, "no branch assignment", values),
        _direct_standard_record(different_stabilization, "other stabilization", values),
        _direct_standard_record(reverse, "opposite direction", values),
    )
    conditions = Conditions(gas_temperature_K=300, thermochemistry_standard_pressure_Pa=100000)
    case = Case(
        "standard",
        ("F2",),
        conditions=conditions,
        reactions=(request,),
        screening=Screening(layers=("state", "thermochemistry", "energy", "reaction_evidence")),
        limits=Limits(
            max_atoms=2,
            max_depth=1,
        ),
    )
    catalog = EvidenceCatalog(reaction_records=(*alternatives, good))
    baseline = _analyze_quantities(
        case,
        EvidenceCatalog(reaction_records=alternatives),
        {request.candidate.id: ("delta_h_standard_eV",)},
    )
    assert (
        quantity_payload(baseline.evaluation, request.candidate.id, "delta_h_standard_eV").status
        == "out_of_range"
    )
    written = export.write(
        tmp_path,
        _analyze_quantities(
            case,
            catalog,
            {
                request.candidate.id: (
                    "delta_h_eV",
                    "delta_h_standard_eV",
                    "delta_g_eV",
                    "equilibrium_constant_number_density",
                )
            },
        ),
    )
    assert export.read(tmp_path, verify_views=True) == written
    row = next(item for item in written["reactions"] if item["id"] == request.candidate.id)
    assert {record["id"] for record in row["evidence"]["related_records"]} == {
        "no branch assignment",
        "other stabilization",
    }
    with (tmp_path / "reaction_quantities.csv").open(encoding="utf-8", newline="") as stream:
        assert {
            item["record_id"] for item in DictReader(stream) if item["id"] == request.candidate.id
        } == {"standard", "other pressure", "other temperature"}
    calculations = saved_quantities(written, row["id"])
    assert calculations["delta_h_eV"]["value"] is None
    assert calculations["delta_h_standard_eV"]["value"] == -0.2
    assert calculations["delta_g_eV"]["value"] == 0.3
    assert calculations["delta_g_eV"]["inputs"][0]["record_id"] == good.id
    assert calculations["equilibrium_constant_number_density"]["inputs"] == [
        {
            "request_key": DataRequest(**calculations["delta_g_eV"]["request"]).key,
            "coefficient": 1.0,
        }
    ]
    assert row["assessments"]["reaction_evidence"]["verdict"] == "unknown"
    assert (
        main(
            [
                "view",
                str(tmp_path),
                "--kind",
                "csv",
                "--judgment",
                "standard_enthalpy",
                "--require-available",
                "delta_h_standard_eV",
            ]
        )
        == 0
    )
    path = tmp_path / "selection" / "standard_enthalpy.filtered.csv"
    with path.open(encoding="utf-8", newline="") as stream:
        selected = next(item for item in DictReader(stream) if item["id"] == request.candidate.id)
    assert selected["delta_h_standard_eV"] == "-0.2"
    assert selected["delta_h_standard_temperature_K"] == "300"
    result = calculations["delta_h_standard_eV"]
    result["conditions"]["delta_h_standard_temperature_K"] = 500
    with pytest.raises(
        ValueError,
        match="calculated quantity",
    ):
        validate_result(written)


def test_disagreeing_standard_source_can_be_selected_without_changing_other_quantities():
    request = RequestedReaction("F2 -> 2 F", "dissociation")
    _, state_records = inputs()
    record = _direct_standard_record(request, "preferred observation", {"delta_h_standard_eV": 0.2})
    catalog = EvidenceCatalog(state_records=state_records, reaction_records=(record,))
    case = Case(
        "comparison",
        ("F2",),
        Conditions(gas_temperature_K=300),
        reactions=(request,),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    requested = {request.candidate.id: ("delta_h_eV", "delta_h_standard_eV", "delta_g_eV")}
    results = calculation_payloads(
        _analyze_quantities(case, catalog, requested).evaluation, request.candidate.id
    )
    enthalpy = results["delta_h_standard_eV"]
    assert enthalpy.status == "unavailable"
    assert {item["value"] for item in enthalpy.alternatives} == {0.0, 0.2}
    assert results["delta_g_eV"].status == "computed"
    selection = DataSelection.from_document(
        {"targets": {request.candidate.id: {"delta_h_standard_eV": {"record": record.id}}}}
    )
    new = _analyze_quantities(replace(case, data_selection=selection), catalog, requested)
    selected = calculation_payloads(new.evaluation, request.candidate.id)
    assert selected["delta_h_standard_eV"].value == 0.2
    assert selected["delta_h_standard_eV"].alternatives[0]["value"] == 0.0
    assert selected["delta_h_eV"] == results["delta_h_eV"]
    assert selected["delta_g_eV"] == results["delta_g_eV"]
    model_selection = DataSelection.from_document(
        {"quantities": {"delta_h_standard_eV": {"methods": ["calculated"]}}}
    )
    new = _analyze_quantities(
        replace(case, data_selection=model_selection),
        catalog,
        {request.candidate.id: ("delta_h_standard_eV",)},
    )
    chosen = quantity_payload(new.evaluation, request.candidate.id, "delta_h_standard_eV")
    assert chosen.value == 0.0
    assert chosen.alternatives[0]["value"] == 0.2
    reference = calculation_record_reference(record)
    shadow = _direct_standard_record(request, reference, {"delta_h_standard_eV": 0.8})
    exact = DataSelection.from_document(
        {"targets": {request.candidate.id: {"delta_h_standard_eV": {"record": reference}}}}
    )
    for records in ((record, shadow), (shadow, record)):
        selected = calculation_payloads(
            _analyze_quantities(
                replace(case, data_selection=exact),
                EvidenceCatalog(state_records=state_records, reaction_records=records),
                requested,
            ).evaluation,
            request.candidate.id,
        )
        assert selected["delta_h_standard_eV"].value == 0.2
        assert selected["delta_h_standard_eV"].inputs[0]["record_ref"] == reference
        assert selected["delta_h_eV"] == results["delta_h_eV"]
        assert selected["delta_g_eV"] == results["delta_g_eV"]


@pytest.mark.parametrize(
    ("temperature", "pressure", "expected"),
    [(300, None, "available"), (300, 100000, "unavailable"), (500, None, "unavailable")],
)
def test_fixed_standard_record_uses_its_pressure_when_none_is_requested(
    tmp_path, temperature, pressure, expected
):
    request = RequestedReaction("F2 -> 2 F", "dissociation")
    _, states = inputs()
    quantity = "delta_h_standard_eV"
    record = _direct_standard_record(request, "one atmosphere", {quantity: 0.2}, pressure=101325)
    catalog = EvidenceCatalog(state_records=states, reaction_records=(record,))
    case = Case(
        "fixed thermal reference",
        ("F2",),
        Conditions(
            gas_temperature_K=temperature,
            thermochemistry_standard_pressure_Pa=pressure,
        ),
        reactions=(request,),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    requested = {request.candidate.id: (quantity,)}
    natural = calculation_payloads(
        _analyze_quantities(case, catalog, requested).evaluation, request.candidate.id
    )
    assert natural[quantity].conditions["delta_h_standard_reference_pressure_Pa"] == 100000
    selection = DataSelection.from_document(
        {"targets": {request.candidate.id: {quantity: {"record": record.id}}}}
    )
    saved = export.write(
        tmp_path, _analyze_quantities(replace(case, data_selection=selection), catalog, requested)
    )
    assert export.read(tmp_path, verify_views=True) == saved
    reaction = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    result = saved_quantities(saved, reaction["id"])[quantity]
    assert result["status"] == expected
    if expected == "available":
        assert result["value"] == 0.2
        assert result["conditions"]["delta_h_standard_reference_pressure_Pa"] == 101325
        assert result["inputs"][0]["record_id"] == record.id
        assert not result.get("alternatives")
    method = QuantitySelection(
        judge_by="reference", reference_selection=QuantitySelection(record=record.id)
    )
    scoped = DataSelection(targets={request.candidate.id: {quantity: method}})
    value = (
        analyze(replace(case, data_selection=scoped), catalog)
        .query(DataRequest(request.candidate.id, quantity))
        .document()
    )
    assert (value["status"] == "available") == (expected == "available")
    if expected == "available":
        assert value["method_results"]["reference"]["value"] == 0.2
        assert value["conditions"]["delta_h_standard_reference_pressure_Pa"] == 101325
