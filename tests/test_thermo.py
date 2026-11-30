"""NASA7 reference conditions and number-density equilibrium dimensions.

The analytical polynomials assign twice the atomic H/RT and S/R to the
diatomic species, giving zero reaction standard Gibbs energy at any T.
"""

from __future__ import annotations

from dataclasses import replace
from math import log

import pytest
from quantity_helpers import calculation_payloads

from reactgen.assessment import evaluate
from reactgen.case import Conditions
from reactgen.chemistry import candidate_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.quantities import resolve as resolve_quantity
from reactgen.records import StateRecord, Thermo
from reactgen.thermo import (
    AVOGADRO,
    GAS_CONSTANT,
    valid_thermo,
)


def _reaction(left, right) -> ReactionCandidate:
    return ReactionCandidate("test", left, right, "neutral", "association", "mechanical", "test", 1)


def _species() -> dict[str, StateRecord]:
    atomic = Thermo(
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
    diatomic = replace(
        atomic,
        low=tuple(2 * value for value in atomic.low),
        high=tuple(2 * value for value in atomic.high),
    )
    atom = candidate_state({"F": 1}, 0)
    molecule = candidate_state({"F": 2}, 0)
    return {
        atom.id: StateRecord(atom.id, atom, thermo=atomic),
        molecule.id: StateRecord(molecule.id, molecule, thermo=diatomic),
    }


def _thermal_results(reaction, species, temperature_K):
    candidates = CandidateSet(
        states={key: record.candidate for key, record in species.items()},
        reactions={reaction.id: reaction},
    )
    catalog = EvidenceCatalog(state_records=tuple(species.values()))
    conditions = Conditions(gas_temperature_K=temperature_K)
    result = evaluate(
        candidates,
        catalog,
        conditions,
        layers=("thermochemistry",),
    )
    for quantity in ("delta_g_eV", "equilibrium_constant_number_density"):
        resolve_quantity(
            DataRequest(reaction.id, quantity),
            candidates=candidates,
            evaluation=result,
            catalog=catalog,
            conditions=conditions,
        ).document()
    return calculation_payloads(result, reaction.id)


@pytest.mark.parametrize("direction", [-1, 0, 1])
def test_number_density_equilibrium_constant_has_the_delta_nu_exponent(direction: int) -> None:
    if direction == 1:
        reaction = _reaction((Term("F2@ground"),), (Term("F@ground", 2),))
    elif direction == -1:
        reaction = _reaction((Term("F@ground", 2),), (Term("F2@ground"),))
    else:
        reaction = _reaction(
            (Term("F@ground"), Term("F2@ground")), (Term("F@ground"), Term("F2@ground"))
        )
    temperature = 300.0
    reference_number_density = 100000.0 / (GAS_CONSTANT * temperature) * AVOGADRO
    results = _thermal_results(reaction, _species(), temperature)
    gibbs = results["delta_g_eV"].value
    constant = results["equilibrium_constant_number_density"].value
    assert gibbs == pytest.approx(0, abs=1e-12)
    assert constant == pytest.approx(reference_number_density**direction, rel=1e-12, abs=0)


@pytest.mark.parametrize(
    "change",
    [
        {"phase": "solid"},
        {"standard_pressure_Pa": None},
        {"standard_pressure_Pa": 101325},
        {"t_min": 400.0},
    ],
)
def test_incompatible_phase_reference_or_temperature_is_not_evaluated(change: dict) -> None:
    reaction = _reaction((Term("F2@ground"),), (Term("F@ground", 2),))
    species = _species()
    record = species["F2@ground"]
    species[record.id] = replace(record, thermo=replace(record.thermo, **change))
    results = _thermal_results(reaction, species, 300)
    assert results["delta_g_eV"].value is None
    assert results["equilibrium_constant_number_density"].value is None


@pytest.mark.parametrize("midpoint", [200, 6000])
def test_single_region_polynomial_does_not_require_an_artificial_split(midpoint: float) -> None:
    thermo = next(iter(_species().values())).thermo
    assert thermo is not None
    single = replace(thermo, t_mid=midpoint)
    assert valid_thermo(single)
    assert not valid_thermo(replace(single, high=tuple(value + 1 for value in single.low)))


@pytest.mark.parametrize("density_power", [-1, 1])
def test_density_equilibrium_keeps_finite_values_when_its_factors_exceed_float_range(
    density_power: int,
) -> None:
    # An analytic NASA7 fixture changes only the integration constant in H/RT.
    # At 300 K, Kp=exp(+/-750) cannot be represented, but Kn can.
    species = _species()
    molecule = species["F2@ground"]
    assert molecule.thermo is not None
    coefficients = (7.0, 0, 0, 0, 0, -225000, 0)
    species[molecule.id] = replace(
        molecule, thermo=replace(molecule.thermo, low=coefficients, high=coefficients)
    )
    association = _reaction((Term("F@ground", 2),), (Term("F2@ground"),))
    # Choose the density exponent that compensates the large/small Kp factor.
    reaction = (
        association
        if density_power < 0
        else replace(association, reactants=association.products, products=association.reactants)
    )
    results = _thermal_results(reaction, species, 300)
    gibbs = results["delta_g_eV"].value
    constant = results["equilibrium_constant_number_density"].value
    assert gibbs is not None
    assert constant is not None
    assert constant > 0
    number_density = 100000 / (GAS_CONSTANT * 300) * AVOGADRO
    assert log(constant) == pytest.approx(density_power * (-750 + log(number_density)))


def test_unrepresentable_equilibrium_does_not_remove_finite_gibbs_energy() -> None:
    species = _species()
    molecule = species["F2@ground"]
    assert molecule.thermo is not None
    coefficients = (7.0, 0, 0, 0, 0, -300000, 0)
    species[molecule.id] = replace(
        molecule, thermo=replace(molecule.thermo, low=coefficients, high=coefficients)
    )
    reaction = _reaction((Term("F@ground", 2),), (Term("F2@ground"),))
    results = _thermal_results(reaction, species, 300)
    gibbs = results["delta_g_eV"].value
    constant = results["equilibrium_constant_number_density"].value
    assert gibbs is not None
    assert constant is None
