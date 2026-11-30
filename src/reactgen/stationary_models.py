"""Energy-level models over explicit physical inputs, independent of engine reports.

Callers bind these inputs to a particle, engine output and scientific source.
Agreement with these models is not an electronic-term assignment or a source review.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from math import fsum, isclose, isfinite, pi, sqrt
from typing import TYPE_CHECKING, Literal

from reactgen.elements import ATOMIC_NUMBERS
from reactgen.model import DiatomicQuantumAssignment
from reactgen.units import ATOMIC_MASS_KG, BOHR_M, JOULE_PER_EV, PLANCK_J_S, energy_eV

if TYPE_CHECKING:
    from reactgen.model import StateCandidate

SPIN_SQUARED_TOLERANCE = 0.05

LevelComponentModel = Literal["harmonic_fundamental", "rigid_rotor_at_equilibrium_geometry"]


def rigid_rotor_quantum(label: str) -> int | None:
    """Read only the explicit v=0 integer-J assignment covered by this rotor.

    Electronic terms, parity and coupling labels describe additional physics;
    this component model neither discards them nor supplies a missing v.
    """
    assignment = DiatomicQuantumAssignment.from_label(label)
    if (
        assignment is None
        or assignment.v != 0
        or assignment.j.denominator != 1
        or assignment.j < 1
        or assignment.electronic_term is not None
        or assignment.rotationless_parity is not None
        or assignment.total_parity is not None
        or assignment.coupling
    ):
        return None
    return int(assignment.j)


def level_component_model(
    state: StateCandidate | None, definition: str | None
) -> LevelComponentModel | None:
    """Identify a gas-level component model without interpreting its display manifold."""
    if (
        state is None
        or state.phase != "gas"
        or state.identity_scope != "state"
        or state.state.scope != "level"
        or sum(state.composition.values()) < 2
    ):
        return None
    if (
        state.state.kind == "vibrational"
        and re.fullmatch(r"v[1-9][0-9]*=1", state.state.label)
        and definition in {None, "harmonic_fundamental"}
    ):
        return "harmonic_fundamental"
    if (
        state.state.kind == "rovibronic"
        and rigid_rotor_quantum(state.state.label) is not None
        and definition in {None, "rigid_rotor_at_equilibrium_geometry"}
    ):
        return "rigid_rotor_at_equilibrium_geometry"
    return None


def electronic_term_problem(
    state: StateCandidate | None, *, ground: bool
) -> tuple[Literal["identity_unresolved", "not_supported"], str] | None:
    """Domain of a bound molecular term-gap model, without engine or source claims.

    Recognized atoms, ions and non-gas states lie outside this model. A
    molecular state lacking the required resolution or ground reference still
    needs identification; supplying a calculation method does not resolve it.
    Singlet/triplet endpoints need even N: N = N_alpha + N_beta and
    2*S = N_alpha - N_beta for these integer-spin models.
    """
    if state is None:
        return "identity_unresolved", "identify the electronic term and ground reference"
    if state.phase != "gas" or state.charge != 0 or sum(state.composition.values()) < 2:
        return "not_supported", "this electronic model requires neutral gas molecular states"
    electrons = sum(ATOMIC_NUMBERS[element] * count for element, count in state.composition.items())
    if electrons % 2:
        return "not_supported", "the singlet ground models require an even number of electrons"
    if state.identity_scope != "state" or state.state.scope not in {"level", "term"}:
        return "identity_unresolved", "identify a molecular electronic term or level"
    if ground:
        if state.state.kind != "ground":
            return "identity_unresolved", "identify the molecular ground-state reference"
    elif state.state.manifold != "electronic":
        return "not_supported", "this electronic model requires a bound electronic term"
    elif not state.state.label:
        return "identity_unresolved", "identify the molecular electronic term"
    return None


def singlet_pi_scope(state: StateCandidate) -> bool:
    """The radial singlet-Pi model follows a heteronuclear diatomic bond."""
    return len(state.composition) == sum(state.composition.values()) == 2


def finite_scalar(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise ValueError(f"{name} must be a finite number")
    try:
        number = float(value)
    except OverflowError as error:
        raise ValueError(f"{name} is outside the numerical range") from error
    if not isfinite(number):
        raise ValueError(f"{name} must be a finite number")
    return number


def zero_point_eV(frequencies_cm: Iterable[float]) -> float:
    """Harmonic h*c*sum(wavenumber)/2 over real physical modes (empty for atoms).

    Frequencies are wavenumbers in cm^-1, not angular frequencies. Imaginary
    saddle modes must be removed explicitly by the transition-state model.
    """
    modes = tuple(finite_scalar(value, "harmonic wavenumber") for value in frequencies_cm)
    if any(mode <= 0 for mode in modes):
        raise ValueError("harmonic zero-point energy requires positive real modes")
    value = fsum(modes) * _energy(1.0, "cm^-1") / 2
    if not isfinite(value):
        raise ValueError("harmonic zero-point energy is outside the numerical range")
    return value


def _energy(value: float, unit: str) -> float:
    converted = energy_eV(value, unit)
    if converted is None:
        raise ValueError("energy is outside the numerical range")
    return converted


def harmonic_fundamental(
    mode: str, indices: Sequence[int], frequencies_cm: Sequence[float], resolution_cm: float
) -> dict:
    """One quantum h*c*wavenumber for an explicitly assigned complete band.

    The resolution checks archived numerical degeneracy only; it does not make
    a spectroscopic assignment or an anharmonic correction (NIST CCCBDB
    https://cccbdb.nist.gov/vibnotesx.asp).
    """
    if not isinstance(mode, str) or re.fullmatch(r"v[1-9][0-9]*", mode) is None:
        raise ValueError("mode must identify a numbered fundamental, for example v1")
    frequencies = tuple(finite_scalar(value, "harmonic wavenumber") for value in frequencies_cm)
    resolution = finite_scalar(resolution_cm, "mode_resolution_cm")
    if resolution < 0 or any(frequency <= 0 for frequency in frequencies):
        raise ValueError("harmonic modes must be positive and resolution nonnegative")
    if (
        not indices
        or any(type(index) is not int or index < 1 for index in indices)
        or len(set(indices)) != len(indices)
    ):
        raise ValueError(f"{mode} indices must list distinct positive integers")
    ordered = sorted(indices)
    if ordered[-1] > len(frequencies):
        raise ValueError(f"{mode}: index outside the archived vibrational modes")
    selected = [frequencies[index - 1] for index in ordered]
    low, high = min(selected), max(selected)
    if high - low > resolution:
        raise ValueError(f"{mode}: selected components exceed mode_resolution_cm")
    if any(
        low - resolution <= frequency <= high + resolution and index not in ordered
        for index, frequency in enumerate(frequencies, start=1)
    ):
        raise ValueError(f"{mode}: unassigned component within mode_resolution_cm")
    wavenumber = fsum(selected) / len(selected)
    return {
        "kind": "vibrational",
        "label": f"{mode}=1",
        "definition": "harmonic_fundamental",
        "energy_eV": _energy(wavenumber, "cm-1"),
        "mode_indices": ordered,
        "components_cm": selected,
        "wavenumber_cm": wavenumber,
        "mode_resolution_cm": resolution,
    }


def rotational_model_problem(
    *,
    composition: Mapping[str, int],
    charge: int,
    multiplicity: int | None = None,
    electronic_symmetry: str | None = None,
) -> str | None:
    """Domain of the neutral heteronuclear singlet-Sigma rigid-rotor model.

    Composition and charge can reject a request before an endpoint is supplied.
    Spin and symmetry are checked when those physical inputs are bound.
    Missing inputs do not establish that the complete model is applicable.
    """
    if (
        charge != 0
        or len(composition) != 2
        or any(count != 1 for count in composition.values())
        or (multiplicity is not None and multiplicity != 1)
        or (electronic_symmetry is not None and electronic_symmetry != "sigma")
    ):
        return (
            "rotation requires a neutral heteronuclear diatomic in a declared singlet Sigma state"
        )
    return None


def rotational_levels(
    quantum_numbers: Sequence[int],
    *,
    composition: Mapping[str, int],
    charge: int,
    multiplicity: int,
    electronic_symmetry: str,
    bond_length_bohr: float,
    masses_amu: Sequence[float],
) -> list[dict]:
    """Neutral heteronuclear singlet-Sigma rigid rotor: E_J=hbar^2*J(J+1)/(2I).

    I=mu*r_e^2 uses the supplied nuclear masses and equilibrium distance.
    This model excludes vibrational averaging, centrifugal distortion,
    electronic angular momentum and nuclear-spin statistical populations.
    """
    if problem := rotational_model_problem(
        composition=composition,
        charge=charge,
        multiplicity=multiplicity,
        electronic_symmetry=electronic_symmetry,
    ):
        raise ValueError(problem)
    if (
        not quantum_numbers
        or any(type(j) is not int or j < 1 for j in quantum_numbers)
        or len(set(quantum_numbers)) != len(quantum_numbers)
    ):
        raise ValueError("rotation.J must list distinct positive integers")
    if len(masses_amu) != 2:
        raise ValueError("rotation requires two nuclear masses")
    radius = finite_scalar(bond_length_bohr, "bond length")
    m1, m2 = (finite_scalar(mass, "nuclear mass") for mass in masses_amu)
    if min(radius, m1, m2) <= 0:
        raise ValueError("rotation requires positive bond length and nuclear masses")
    reduced_mass = m1 * m2 / (m1 + m2)
    inertia = reduced_mass * ATOMIC_MASS_KG * (radius * BOHR_M) ** 2
    if not isfinite(inertia) or inertia <= 0:
        raise ValueError("moment of inertia is outside the numerical range")
    b_e = (PLANCK_J_S / (2 * pi)) ** 2 / (2 * inertia * JOULE_PER_EV)
    return [
        {
            "kind": "rotational",
            "label": f"v=0, J={j}",
            "definition": "rigid_rotor_at_equilibrium_geometry",
            "energy_eV": b_e * j * (j + 1),
            "J": j,
            "v": 0,
            "electronic_symmetry": "sigma",
            "B_e_eV": b_e,
            "bond_length_bohr": radius,
            "reduced_mass_amu": reduced_mass,
        }
        for j in sorted(quantum_numbers)
    ]


@dataclass(frozen=True)
class DiatomicFit:
    bond_length_angstrom: float
    energy_hartree: float
    frequency_cm: float

    def __post_init__(self) -> None:
        finite_scalar(self.energy_hartree, "fitted electronic energy")
        if (
            finite_scalar(self.bond_length_angstrom, "fitted bond length") <= 0
            or finite_scalar(self.frequency_cm, "fitted harmonic wavenumber") <= 0
        ):
            raise ValueError("a diatomic minimum needs a positive radius and real harmonic mode")


@dataclass(frozen=True)
class DiatomicMinimum:
    inner: DiatomicFit
    outer: DiatomicFit


def diatomic_minimum(
    *,
    radii_angstrom: Sequence[float],
    energies_hartree: Sequence[float],
    masses_amu: Sequence[float],
    step_angstrom: float,
) -> DiatomicMinimum:
    """Local parabolas on five points; curvature gives omega=sqrt(k/mu).

    The inner samples are spaced step/2 and the outer samples step. Curvature
    in Hartree/angstrom^2 and mass in kg give omega in s^-1. hbar*omega is
    converted to a harmonic wavenumber. The outer fit measures step sensitivity,
    not an uncertainty bound or an independent electronic-term assignment.
    """
    radii = tuple(finite_scalar(value, "radial sample") for value in radii_angstrom)
    energies = tuple(finite_scalar(value, "radial energy") for value in energies_hartree)
    masses = tuple(finite_scalar(value, "nuclear mass") for value in masses_amu)
    step = finite_scalar(step_angstrom, "radial step")
    if len(radii) != 5 or len(energies) != 5 or len(masses) != 2 or min(*radii, *masses, step) <= 0:
        raise ValueError("radial minimum needs five finite samples, two positive masses and step")
    if not all(
        isclose(radius, radii[2] + step * index / 2, rel_tol=0, abs_tol=1e-12)
        for radius, index in zip(radii, range(-2, 3), strict=True)
    ):
        raise ValueError("radial samples disagree with the declared step")
    reduced_mass = masses[0] * masses[1] / fsum(masses) * ATOMIC_MASS_KG
    if not isfinite(reduced_mass) or reduced_mass <= 0:
        raise ValueError("reduced mass is outside the numerical range")

    def fit(left: float, center: float, right: float, spacing: float) -> DiatomicFit:
        forward, backward = right - center, left - center
        change = forward + backward
        if change <= 1e-6:
            raise ValueError("the radial samples do not bracket a local minimum")
        curvature = change / spacing**2
        slope = (forward - backward) / (2 * spacing)
        offset = -slope / curvature
        if abs(offset) >= spacing:
            raise ValueError("the radial samples do not bracket a local minimum")
        omega = sqrt(curvature * _energy(1, "Hartree") * JOULE_PER_EV * 1e20 / reduced_mass)
        frequency = PLANCK_J_S * omega / (2 * pi * JOULE_PER_EV * _energy(1, "cm^-1"))
        return DiatomicFit(radii[2] + offset, center - 0.5 * slope**2 / curvature, frequency)

    return DiatomicMinimum(
        fit(energies[1], energies[2], energies[3], step / 2),
        fit(energies[0], energies[2], energies[4], step),
    )


@dataclass(frozen=True)
class StationaryEnergy:
    """Electronic energy plus physical mode wavenumbers; no raw-report identity."""

    energy_hartree: float
    frequencies_cm: tuple[float, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "energy_hartree",
            finite_scalar(self.energy_hartree, "stationary electronic energy"),
        )
        object.__setattr__(
            self,
            "frequencies_cm",
            tuple(
                finite_scalar(mode, "stationary harmonic wavenumber")
                for mode in self.frequencies_cm
            ),
        )
