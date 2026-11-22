"""Rigid nuclear motion fixes the mode count before thermal or endpoint use."""

from dataclasses import asdict
from math import sqrt
from types import SimpleNamespace

import pytest

from reactgen.thermo import molecular_motion, rrho
from reactgen.units import EV_PER_K
from reactgen_compute import psi4


@pytest.mark.parametrize(
    ("geometry", "masses", "frequencies", "rotations"),
    [
        ([[4, 5, 6]], [2], [], 0),
        ([[1, 2, 3], [2, 3, 4]], [1, 2], [1000], 2),
        ([[-1, 0, 0], [0, 0, 0], [1, 0, 0]], [16, 12, 18], [100, 200, 300, 400], 2),
        ([[0, 0, 0], [2, 0, 0], [0, 2, 0]], [16, 1, 2], [100, 200, 300], 3),
    ],
)
def test_geometry_owns_atom_linear_and_nonlinear_mode_counts(
    geometry, masses, frequencies, rotations
):
    assert molecular_motion(geometry, masses, frequencies).rotational_dof == rotations
    with pytest.raises(ValueError, match="requires.*vibrational modes"):
        molecular_motion(geometry, masses, [*frequencies, 500])


@pytest.mark.parametrize("mass", [[16, 1, 1], [18, 1, 2]])
def test_translation_rotation_unit_scale_and_isotopes_cannot_change_dimensionality(mass):
    point = [[0, 0, 0], [2, 0, 0], [0, 2, 0]]
    modes = [1000, 2000, 3000]
    rotated = [[(x - y) / sqrt(2) + 13, (x + y) / sqrt(2) - 7, z + 3] for x, y, z in point]
    permuted = rotated[::-1]
    reference = {"geometry_bohr": point, "masses_amu": mass, "frequencies_cm": modes, "e0_eV": -100}
    thermal = rrho(reference, 300, 100000, 1, 1)
    transformed = rrho(
        reference | {"geometry_bohr": permuted, "masses_amu": mass[::-1]}, 300, 100000, 1, 1
    )
    assert asdict(transformed) == pytest.approx(asdict(thermal), abs=1e-12)
    for scale in (1, 0.529177210544, 1e-3, 1000):
        geometry = [[scale * coordinate for coordinate in row] for row in permuted]
        assert molecular_motion(geometry, mass[::-1], modes).rotational_dof == 3


def test_nonlinear_rigid_rotor_has_the_classical_enthalpy_limit():
    point = {
        "geometry_bohr": [[0, 0, 0], [2, 0, 0], [0, 2, 0]],
        "masses_amu": [16, 1, 1],
        "frequencies_cm": [40000] * 3,
        "e0_eV": -100,
    }
    value = rrho(point, 300, 100000, 1, 1)
    assert value.enthalpy_increment_eV == pytest.approx(4 * 300 * EV_PER_K)
    with pytest.raises(ValueError, match="requires 3 vibrational modes"):
        rrho(point | {"frequencies_cm": [40000] * 4}, 300, 100000, 1, 1)


@pytest.mark.parametrize(("offset", "modes", "rotations"), [(2e-8, 4, 2), (2e-6, 3, 3)])
def test_well_defined_sides_of_the_coordinate_precision_boundary(offset, modes, rotations):
    geometry = [[-1, 0, 0], [0, offset, 0], [1, 0, 0]]
    assert molecular_motion(geometry, [1, 2, 3], [1000] * modes).rotational_dof == rotations


@pytest.mark.parametrize("modes", [3, 4])
def test_near_linear_shape_is_not_chosen_to_fit_a_reported_mode_count(modes):
    with pytest.raises(ValueError, match="near-linear"):
        molecular_motion([[-1, 0, 0], [0, 2e-7, 0], [1, 0, 0]], [1, 2, 3], [1000] * modes)


@pytest.mark.parametrize(
    ("geometry", "masses", "modes"),
    [
        ([], [], []),
        ([[0, 0, 0], [0, 0, 0]], [1, 1], [1000]),
        ([[0, 0, float("inf")]], [1], []),
        ([[0, 0, True]], [1], []),
        ([[0, 0, 0]], [0], []),
        ([[0, 0, 0]], [True], []),
        ([[0, 0, 0]], [], []),
        ([[0, 0, 0], [1, 0, 0]], [1, 1], [float("nan")]),
        ([[0, 0, 0], [1, 0, 0]], [1, 1], [True]),
    ],
)
def test_malformed_motion_cannot_enter_the_model(geometry, masses, modes):
    with pytest.raises(ValueError, match="geometry|coordinates|mass|wavenumber"):
        molecular_motion(geometry, masses, modes)


@pytest.mark.parametrize("units", ["bohr", "angstrom"])
def test_native_result_uses_the_same_geometry_rule_without_starting_an_engine(monkeypatch, units):
    coordinates = ((0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 2.0, 0.0))
    atoms, masses = ("O", "H", "H"), (16.0, 1.0, 2.0)
    factor = 1 if units == "bohr" else psi4.BOHR_ANGSTROM
    declared = psi4.Geometry(
        atoms, tuple(tuple(x * factor for x in row) for row in coordinates), units, 0, 1, (16, 1, 2)
    )
    molecule = SimpleNamespace(
        natom=lambda: 3,
        symbol=lambda i: atoms[i],
        mass=lambda i: masses[i],
        mass_number=lambda i: (16, 1, 2)[i],
        molecular_charge=lambda: 0,
        multiplicity=lambda: 1,
        x=lambda i: coordinates[i][0],
        y=lambda i: coordinates[i][1],
        z=lambda i: coordinates[i][2],
    )
    wavefunction = SimpleNamespace(molecule=lambda: molecule)
    monkeypatch.setattr(psi4, "_reference_spin", lambda _wave: 0.0)
    point = psi4._stationary_result(declared, -75.0, wavefunction, (1000, 2000, 3000), ())
    assert point.geometry_bohr == coordinates
    assert point.masses_amu == masses
    with pytest.raises(psi4.BackendError, match="requires 3 vibrational modes"):
        psi4._stationary_result(declared, -75.0, wavefunction, (1000, 2000, 3000, 4000), ())
