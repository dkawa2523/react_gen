"""Keep declared coefficients through endpoint arithmetic and cancellation."""

from dataclasses import replace

import pytest

from reactgen.chemistry import candidate_state
from reactgen.energy import (
    EnergyInput,
    EnergyRelation,
    EnergyRelations,
    physical_coefficients,
    reduced_differences,
    signature,
)


def _energy(target: str, quantity: str, value: float) -> EnergyInput:
    return EnergyInput(target, target, target, quantity, value, value, "eV")


def test_physical_aliases_use_declared_decimal_cancellation():
    atom = candidate_state({"H": 1}, 0)
    first = replace(atom, id="first_alias")
    second = replace(atom, id="second_alias")
    states = {state.id: state for state in (atom, first, second)}
    contributors = {atom.id: -0.3, first.id: 0.1, second.id: 0.2}

    assert physical_coefficients(contributors, states) == {}
    assert physical_coefficients(contributors | {second.id: 0.2000000000001}, states) == {
        atom.key: 1e-13
    }


def test_decimal_transfer_cycle_matches_exact_signed_remainder():
    ground = candidate_state({"H": 1}, 0)
    excited = candidate_state({"H": 1}, 0, "electronic", label="2p")
    first = candidate_state({"H": 2}, 0)
    second = candidate_state({"H": 2}, 0, "vibrational", label="v1")
    cuts = EnergyRelations(
        (
            EnergyRelation(
                signature({first.key: -1, ground.key: 0.1, excited.key: 1.9}),
                _energy("first_cut", "delta_e_eV", 4),
            ),
            EnergyRelation(
                signature({second.key: -1, ground.key: 0.3, excited.key: 1.7}),
                _energy("second_cut", "delta_e_eV", 3),
            ),
        )
    )
    transfer = {first.key: -1, second.key: 1, ground.key: -0.2, excited.key: 0.2}

    (difference,) = cuts.difference(transfer)
    assert difference.operation == "two_dissociation_transfer_cycle"
    assert difference.value == 1
    assert not cuts.difference(
        transfer | {ground.key: -0.2000000000001, excited.key: 0.2000000000001}
    )


def test_decimal_charge_steps_do_not_require_a_cancelled_lower_reference():
    ground, first, second, third = (candidate_state({"Ar": 1}, charge) for charge in range(4))
    states = {state.id: state for state in (ground, first, second, third)}
    quantity = "ionization_energy_eV"
    values = {(state.id, quantity): (_energy(state.id, quantity, 2),) for state in (first, second)}
    contributors = {first.id: -0.3, second.id: 0.2, third.id: 0.1}
    requirements = []

    (difference,) = reduced_differences(
        contributors, states, values, EnergyRelations(()), requirements
    )
    assert difference.value == pytest.approx(0.8)
    assert {item["target"]: item["coefficient"] for item in difference.inputs} == {
        first.id: 0.3,
        second.id: 0.1,
    }
    assert not requirements


def test_small_charge_term_survives_two_projections_before_cancellation():
    grounds = tuple(candidate_state({"Ar": 1}, charge) for charge in range(5))
    neutral, first, _, third, fourth = grounds
    states = {state.id: state for state in grounds}
    quantity = "ionization_energy_eV"
    values = {(state.id, quantity): (_energy(state.id, quantity, 2),) for state in grounds[:-1]}
    contributors = {neutral.id: -1e-17, first.id: -1, third.id: 1e-17, fourth.id: 1}

    (difference,) = reduced_differences(contributors, states, values, EnergyRelations(()))
    assert difference.value == pytest.approx(6)
    assert (
        next(item for item in difference.inputs if item["target"] == neutral.id)["coefficient"]
        == 1e-17
    )
