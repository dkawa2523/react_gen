"""Physical invariants independent of any engine's report or source acceptance."""

from dataclasses import replace
from math import pi, sqrt

import pytest

from reactgen.mapped_path import barrier_energies
from reactgen.stationary_models import (
    StationaryEnergy,
    diatomic_minimum,
    harmonic_fundamental,
    rotational_levels,
    zero_point_eV,
)
from reactgen.units import energy_eV


def test_harmonic_quantum_and_zero_point_use_only_real_modes():
    fundamental = harmonic_fundamental("v1", [1], [1000.0], 0.0)
    assert fundamental["energy_eV"] == 2 * zero_point_eV([1000.0])
    assert zero_point_eV([]) == 0
    for modes in ([0.0], [-1000.0], [float("nan")]):
        with pytest.raises(ValueError, match="positive|finite"):
            zero_point_eV(modes)
        with pytest.raises(ValueError, match="positive|finite"):
            harmonic_fundamental("v1", [1], modes, 0.0)


def test_rigid_rotor_scales_with_mass_distance_and_angular_momentum():
    physical = {
        "composition": {"H": 1, "Cl": 1},
        "charge": 0,
        "multiplicity": 1,
        "electronic_symmetry": "sigma",
        "bond_length_bohr": 2.4,
        "masses_amu": (1.0, 35.0),
    }
    j1, j2 = rotational_levels([1, 2], **physical)
    assert j2["energy_eV"] == pytest.approx(3 * j1["energy_eV"])
    (heavier,) = rotational_levels([1], **(physical | {"masses_amu": (2.0, 70.0)}))
    (longer,) = rotational_levels([1], **(physical | {"bond_length_bohr": 4.8}))
    assert heavier["energy_eV"] == pytest.approx(j1["energy_eV"] / 2)
    assert longer["energy_eV"] == pytest.approx(j1["energy_eV"] / 4)
    for invalid in ({"charge": 1}, {"multiplicity": 3}, {"bond_length_bohr": 0}):
        with pytest.raises(ValueError, match="rotation requires"):
            rotational_levels([1], **(physical | invalid))


def test_local_diatomic_parabola_recovers_minimum_and_mass_scaling():
    # Exact local potential E=-100 + (r-1.203)^2/4 in Hartree and angstrom.
    radii = [1.2 + 0.01 * i for i in range(-2, 3)]
    energies = [-100 + (radius - 1.203) ** 2 / 4 for radius in radii]
    inputs = {"radii_angstrom": radii, "energies_hartree": energies, "step_angstrom": 0.02}
    minimum = diatomic_minimum(masses_amu=(1.0, 35.0), **inputs)
    assert minimum.inner.bond_length_angstrom == pytest.approx(1.203)
    assert minimum.inner.energy_hartree == pytest.approx(-100.0)
    assert minimum.inner.frequency_cm == pytest.approx(minimum.outer.frequency_cm)
    # Independent SI route: nu_tilde=sqrt(k/mu)/(2*pi*c), CODATA 2022 Hartree
    # https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf
    spring_N_m = 0.5 * 4.3597447222060e-18 / 1e-20
    reduced_mass_kg = 35 / 36 * 1.66053906892e-27
    reference_cm = sqrt(spring_N_m / reduced_mass_kg) / (2 * pi * 2.99792458e10)
    assert minimum.inner.frequency_cm == pytest.approx(reference_cm, rel=1e-8)
    heavier = diatomic_minimum(masses_amu=(4.0, 140.0), **inputs)
    assert heavier.inner.frequency_cm == pytest.approx(minimum.inner.frequency_cm / 2)
    with pytest.raises(ValueError, match="step"):
        diatomic_minimum(masses_amu=(1.0, 35.0), **(inputs | {"step_angstrom": 0.03}))
    with pytest.raises(ValueError, match="bracket"):
        diatomic_minimum(
            masses_amu=(1.0, 35.0),
            **(inputs | {"energies_hartree": [-value for value in energies]}),
        )


def test_barrier_cycle_and_common_energy_reference_cancel():
    reactant = StationaryEnergy(-10.0, (1000.0,))
    product = StationaryEnergy(-10.1, (800.0,))
    saddle = StationaryEnergy(-9.9, (-500.0, 1200.0))
    values = barrier_energies((reactant,), (product,), saddle)
    for definition in ("electronic_eV", "electronic_plus_harmonic_zpe_eV"):
        assert values["forward_barrier"][definition] - values["reverse_barrier"][definition] == (
            pytest.approx(values["reaction_energy"][definition])
        )
    assert values["reaction_energy"]["electronic_eV"] == pytest.approx(energy_eV(-0.1, "Hartree"))
    shifted = barrier_energies(
        (replace(reactant, energy_hartree=-5.0),),
        (replace(product, energy_hartree=-5.1),),
        replace(saddle, energy_hartree=-4.9),
    )
    for quantity, definitions in values.items():
        assert shifted[quantity] == pytest.approx(definitions)
    with pytest.raises(ValueError, match="finite"):
        barrier_energies((StationaryEnergy(-10, (float("nan"),)),), (product,), saddle)
