"""Pure arithmetic over selected thermochemical inputs.

Source qualification belongs to ``qualification``; callers own missing-input explanations.
These functions check numerical shape and physical reference compatibility;
they do not approve a source, identify a state, or establish channel occurrence.
NASA7 calculations cover thermal gas ground states and exclude electron
channels. A computed equilibrium constant does not choose a reverse channel.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from math import dist, exp, expm1, fsum, hypot, isfinite, log, pi

from reactgen.balance import retained_nuclide_correspondence
from reactgen.model import ELECTRON, ReactionCandidate, StateCandidate, stoichiometric_difference
from reactgen.records import (
    FormationReference,
    RegistryReaction,
    StateRecord,
    Thermo,
    property_has_point_qualifier,
)
from reactgen.units import ATOMIC_MASS_KG, BOHR_M, BOLTZMANN, EV_PER_K, PLANCK_J_S, energy_eV

GAS_CONSTANT = 8.314462618  # J/(mol K)
AVOGADRO = 6.02214076e23
JOULE_PER_EV = 1.602176634e-19


ReactionLike = RegistryReaction | ReactionCandidate


def proton_conjugate(base: StateCandidate, acid: StateCandidate) -> bool | None:
    """Check the represented gas pair B + H+ -> BH+, without inferring a protomer.

    PA and GB refer to this protonation reaction (NIST WebBook ion-thermochemistry
    definitions). Explicit nuclear labels must retain the base nuclei; no
    isotope of the added hydrogen is inferred. Incomplete labels leave that
    correspondence unresolved. The quantity record must separately identify the
    acid's state and structure; inventory agreement does not establish a site.
    """
    if not (
        acid.composition == base.composition | {"H": base.composition.get("H", 0) + 1}
        and acid.charge == base.charge + 1
        and all(state.phase in {"gas", "unknown"} for state in (base, acid))
    ):
        return False
    if any(
        state.phase != "gas"
        or state.identity_scope == "composition"
        or state.state.scope not in {"level", "term"}
        for state in (base, acid)
    ):
        return None
    return retained_nuclide_correspondence((base, acid, base.composition))


def formation_state_reference(
    reference: FormationReference | None, charge: int, *, electron_required: bool = False
) -> FormationReference | None:
    """Project the reference onto the terms relevant to a state and calculation."""
    if reference is None:
        return None
    convention = reference.electron_convention if charge and reference.temperature_K != 0 else None
    return replace(
        reference,
        electron_convention=convention,
        electron_enthalpy_eV=reference.electron_enthalpy_eV
        if electron_required and convention == "ion"
        else None,
    )


def formation_requires_pressure(reference: FormationReference, all_gas: bool) -> bool:
    """A wholly unstated pressure can be retained for gas formation differences at 0 K."""
    return not (all_gas and reference.temperature_K == 0)


def complete_formation_reference(reference: FormationReference, charge: int, all_gas: bool) -> bool:
    if not formation_requires_pressure(reference, all_gas):
        return reference.basis == "standard_elements"
    return reference.complete_for_charge(charge)


def formation_delta(
    reaction: ReactionLike,
    species: Mapping[str, StateRecord],
) -> float | None:
    """Products-minus-reactants enthalpy at one common, stated reference.

    This is neither an appearance threshold nor an occurrence or rate test.
    Values at an unspecified or incompatible reference cannot be subtracted.
    Electron formation enthalpy is zero at 0 K and in the electron convention;
    the finite-T ion convention needs its electron term when it does not cancel.
    No electron heat-capacity model or temperature correction is assumed.
    """
    coefficients = net_stoichiometry(reaction)
    if not coefficients:
        return 0.0
    reference = formation_reference(reaction, species)
    if reference is None:
        return None
    total = 0.0
    for species_id, coefficient in coefficients.items():
        if species_id == ELECTRON:
            total += coefficient * (reference.electron_enthalpy_eV or 0.0)
            continue
        found = species.get(species_id)
        prop = None if found is None else found.properties.get("enthalpy_formation_eV")
        # A free upper-limit/approximation annotation is not a point value.
        # Source review is upstream; the calculator cannot ignore its meaning.
        value = (
            energy_eV(prop.value, prop.unit)
            if prop is not None and prop.value is not None and property_has_point_qualifier(prop)
            else None
        )
        if value is None:
            return None
        total += coefficient * value
    return total if isfinite(total) else None


def formation_reference(
    reaction: ReactionLike,
    species: Mapping[str, StateRecord],
) -> FormationReference | None:
    """Common elemental reference, including the ion/electron convention.

    Neutral references do not depend on the electron convention. The two ion
    conventions agree at 0 K; finite-temperature conversion is deliberately
    not inferred. Phase is supplied by the identified state, never a formula.
    """
    inputs = _formation_inputs(reaction, species)
    if inputs is None:
        return None
    references, charged_references, electron_count, all_gas = inputs
    if (
        not references
        or len({(ref.temperature_K, ref.basis, ref.standard_pressure_Pa) for ref in references})
        != 1
    ):
        return None
    reference = references[0]
    pressure = reference.standard_pressure_Pa
    if formation_requires_pressure(reference, all_gas) and pressure is None:
        return None
    if reference.temperature_K == 0:
        return FormationReference(
            0.0,
            reference.basis,
            pressure,
            "electron" if charged_references else None,
            0.0,
        )
    conventions = {ref.electron_convention for ref in charged_references}
    if charged_references and (None in conventions or len(conventions) != 1):
        return None
    convention = next(iter(conventions)) if conventions else None
    electron_enthalpy = 0.0
    if electron_count and convention == "ion":
        values = {ref.electron_enthalpy_eV for ref in charged_references}
        if None in values or len(values) != 1:
            return None
        declared = next(iter(values))
        if declared is None:
            return None
        electron_enthalpy = declared
    return FormationReference(
        reference.temperature_K,
        reference.basis,
        pressure,
        convention,
        electron_enthalpy,
    )


def _formation_inputs(
    reaction: ReactionLike,
    species: Mapping[str, StateRecord],
) -> tuple[list[FormationReference], list[FormationReference], float, bool] | None:
    """Collect references only for states contributing to the difference."""
    references = []
    charged_references = []
    all_gas = True
    for species_id in net_stoichiometry(reaction):
        if species_id == ELECTRON:
            continue
        found = species.get(species_id)
        if found is None:
            return None
        state = found.candidate
        prop = found.properties.get("enthalpy_formation_eV")
        reference = None if prop is None else prop.formation_reference
        if (
            state.phase == "unknown"
            or reference is None
            or reference.temperature_K is None
            or reference.basis is None
        ):
            return None
        all_gas &= state.phase == "gas"
        references.append(reference)
        if state.charge:
            charged_references.append(reference)
    return references, charged_references, net_electron_coefficient(reaction), all_gas


def net_electron_coefficient(reaction: ReactionLike) -> float:
    """Products-minus-reactants free electrons, using common declared-coefficient arithmetic."""
    return net_stoichiometry(reaction).get(ELECTRON, 0.0)


def net_stoichiometry(reaction: ReactionLike) -> dict[str, float]:
    """Signed coefficients for thermochemical differences, retaining state identity.

    The same state on both sides cancels before demanding its physical values.
    Its role as a collision participant or catalyst remains in the reaction.
    Opposing terms use the retained decimal coefficient values for exact
    cancellation. A one-sided contribution is retained at any scale; small
    coefficients do not identify different states or approve a process.
    """
    return stoichiometric_difference(reaction.reactants, reaction.products)


def enthalpy_RT(thermo: Thermo, temperature_K: float) -> float:
    if not valid_thermo(thermo) or not thermo.t_min <= temperature_K <= thermo.t_max:
        raise ValueError(
            "NASA7 evaluation requires finite coefficients and an in-range temperature"
        )
    a = thermo.coefficients(temperature_K)
    t = temperature_K
    return a[0] + a[1] * t / 2 + a[2] * t**2 / 3 + a[3] * t**3 / 4 + a[4] * t**4 / 5 + a[5] / t


def entropy_R(thermo: Thermo, temperature_K: float) -> float:
    if not valid_thermo(thermo) or not thermo.t_min <= temperature_K <= thermo.t_max:
        raise ValueError(
            "NASA7 evaluation requires finite coefficients and an in-range temperature"
        )
    a = thermo.coefficients(temperature_K)
    t = temperature_K
    return a[0] * log(t) + a[1] * t + a[2] * t**2 / 2 + a[3] * t**3 / 3 + a[4] * t**4 / 4 + a[6]


def standard_thermal_point_RT(thermo: Thermo, temperature_K: float, *, gibbs: bool) -> float | None:
    """Evaluate one qualified NASA7 H/RT or G/RT contribution at a point."""
    try:
        value = enthalpy_RT(thermo, temperature_K)
        if gibbs:
            value -= entropy_R(thermo, temperature_K)
    except OverflowError:
        return None
    return value if isfinite(value) else None


def standard_reaction_point(
    coefficients: Mapping[str, float],
    models: Mapping[str, Thermo],
    temperature_K: float,
    *,
    gibbs: bool,
) -> float | None:
    """Sum the selected standard NASA7 contributions and express them in eV/event."""
    terms = []
    for state_id, coefficient in coefficients.items():
        point = standard_thermal_point_RT(models[state_id], temperature_K, gibbs=gibbs)
        if point is None:
            return None
        terms.append(coefficient * point)
    try:
        value = (GAS_CONSTANT / (AVOGADRO * JOULE_PER_EV)) * temperature_K * fsum(terms)
    except (ValueError, OverflowError):
        return None
    return value if isfinite(value) else None


def number_density_equilibrium(
    gibbs_eV: float, temperature_K: float, pressure_Pa: float, density_power: float
) -> float | None:
    """Apply the ideal-gas standard number density to the accepted standard Gibbs energy."""
    thermal_eV = (GAS_CONSTANT / (AVOGADRO * JOULE_PER_EV)) * temperature_K
    return (
        _equilibrium_from_reduced_gibbs(
            gibbs_eV / thermal_eV, temperature_K, pressure_Pa, density_power
        )
        if thermal_eV
        else None
    )


def _equilibrium_from_reduced_gibbs(
    gibbs_RT: float, temperature_K: float, pressure_Pa: float, density_power: float
) -> float | None:
    # Keep the standard-concentration factor in log space, where an extreme
    # equilibrium ratio or standard density alone need not overflow first.
    log_concentration = fsum(
        (log(pressure_Pa), log(AVOGADRO), -log(GAS_CONSTANT), -log(temperature_K))
    )
    try:
        value = exp(fsum((-gibbs_RT, density_power * log_concentration)))
    except (ValueError, OverflowError):
        return None
    return value if isfinite(value) and value > 0 else None


def nasa_covers_point(
    thermo: Thermo, temperature_K: float | None, standard_pressure_Pa: float | None
) -> bool:
    """Check the specified point against the source model's reference and closed fit interval."""
    return (
        standard_pressure_Pa is None or thermo.standard_pressure_Pa == standard_pressure_Pa
    ) and (temperature_K is None or thermo.t_min <= temperature_K <= thermo.t_max)


def valid_thermo(thermo: Thermo) -> bool:
    """NASA7 shape, domain, and gas reference metadata; not source approval."""
    return (
        len(thermo.low) == len(thermo.high) == 7
        and all(
            isfinite(value)
            for value in (*thermo.low, *thermo.high, thermo.t_min, thermo.t_mid, thermo.t_max)
        )
        and 0 < thermo.t_min < thermo.t_max
        and (
            thermo.t_min < thermo.t_mid < thermo.t_max
            or (thermo.low == thermo.high and thermo.t_min <= thermo.t_mid <= thermo.t_max)
        )
        and thermo.phase == "gas"
        and thermo.standard_pressure_Pa is not None
        and isfinite(thermo.standard_pressure_Pa)
        and thermo.standard_pressure_Pa > 0
    )


def reference_pressure(
    reaction: ReactionLike,
    species: Mapping[str, StateRecord],
) -> float | None:
    """Common stated reference pressure; no implicit 1 atm convention."""
    pressures = set()
    if any(term.species == ELECTRON for term in (*reaction.reactants, *reaction.products)):
        return None
    for species_id in net_stoichiometry(reaction):
        found = species.get(species_id)
        if found is None or found.thermo is None or not valid_thermo(found.thermo):
            return None
        if found.candidate.phase != "gas":
            return None
        pressures.add(found.thermo.standard_pressure_Pa)
    return next(iter(pressures)) if len(pressures) == 1 else None


class ThermalModelUnavailable(ValueError):
    """The specified archive stage or physical conditions do not support thermal evaluation."""


def rrho_endpoint(state: StateCandidate | None) -> bool:
    """One identified material ground state forms one ideal gas RRHO population."""
    return (
        state is not None
        and state.id != ELECTRON
        and state.phase == "gas"
        and state.state.kind == "ground"
        and state.state.scope not in {"group", "hypothesis"}
        and state.identity_scope == "state"
    )


@dataclass(frozen=True)
class ThermalPoint:
    e0_eV: float
    enthalpy_increment_eV: float
    entropy_eV_per_K: float
    gibbs_increment_eV: float


def rrho_reaction_difference(terms: Sequence[tuple[float, float, float]]) -> float:
    """Return ΔH° or ΔG° in eV from signed counts, E0 and the matching thermal increments."""
    return fsum(count * e0 for count, e0, _ in terms) + fsum(
        count * increment for count, _, increment in terms
    )


def _positive(value: object, label: str) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, int | float)
        or not isfinite(value)
        or value <= 0
    ):
        raise ValueError(f"{label} must be a positive finite number")
    return float(value)


def _count(value: object, label: str) -> int:
    if type(value) is not int or value < 1:
        raise ValueError(f"{label} must be a positive integer")
    return value


def _coordinate(row: object) -> tuple[float, float, float]:
    if not isinstance(row, list | tuple) or len(row) != 3:
        raise ValueError("endpoint geometry must contain Cartesian triples")
    x, y, z = row
    if any(
        isinstance(item, bool) or not isinstance(item, int | float) or not isfinite(item)
        for item in row
    ):
        raise ValueError("endpoint coordinates must be finite numbers")
    return float(x), float(y), float(z)


@dataclass(frozen=True)
class MolecularMotion:
    """Validated nuclear coordinates, masses and complete internal normal modes."""

    geometry_bohr: tuple[tuple[float, float, float], ...]
    masses_amu: tuple[float, ...]
    frequencies_cm: tuple[float, ...]
    rotational_dof: int


def molecular_motion(
    geometry_bohr: object, masses_amu: object, frequencies_cm: object
) -> MolecularMotion:
    """Bind 3N-3-r modes to nuclear geometry, independently of their frequencies.

    A free atom has r=0; a collinear molecule r=2; another molecule r=3.
    The dimensionless maximum transverse displacement from the longest nuclear
    pair defines collinearity. <=1e-8 is numerical collinearity, >=1e-6 is
    nonlinear; intermediate shapes are rejected rather than choosing the mode
    count that happened to be reported. These are conservative coordinate
    acceptance tolerances, not a physical linear-molecule approximation.

    The rigid-motion/vibration decomposition follows Psi4's geometry-based
    translation/rotation projection (harmonic_analysis):
    https://github.com/psi4/psi4/blob/v1.10/psi4/driver/qcdb/vib.py
    Unlike its engine-specific projection threshold, this acceptance rule is
    invariant under translation, rotation, isotope substitution and length unit.
    Positive/imaginary-mode criteria belong to the minimum or saddle owner.
    """
    if not isinstance(geometry_bohr, list | tuple) or not geometry_bohr:
        raise ValueError("endpoint geometry must contain Cartesian triples")
    if not isinstance(masses_amu, list | tuple) or len(masses_amu) != len(geometry_bohr):
        raise ValueError("endpoint geometry and masses must cover the same atoms")
    if not isinstance(frequencies_cm, list | tuple) or any(
        type(value) not in (int, float) or not isfinite(value) for value in frequencies_cm
    ):
        raise ValueError("vibrational modes must be finite wavenumbers")
    geometry = tuple(_coordinate(row) for row in geometry_bohr)
    masses = tuple(_positive(mass, "nuclear mass") for mass in masses_amu)
    rotational = _geometry_rotation_dof(geometry)
    expected = 3 * len(geometry) - 3 - rotational
    if len(frequencies_cm) != expected:
        raise ValueError(
            f"nuclear geometry requires {expected} vibrational modes; "
            f"the report contains {len(frequencies_cm)}"
        )
    return MolecularMotion(geometry, masses, tuple(map(float, frequencies_cm)), rotational)


def _geometry_rotation_dof(geometry: tuple[tuple[float, float, float], ...]) -> int:
    if len(geometry) == 1:
        return 0
    pairs = [
        (dist(first, second), first, second)
        for index, first in enumerate(geometry)
        for second in geometry[index + 1 :]
    ]
    if any(not isfinite(length) or length <= 0 for length, _, _ in pairs):
        raise ValueError("nuclear geometry must have distinct finite positions")
    length, first, last = max(pairs)
    axis = tuple((b - a) / length for a, b in zip(first, last, strict=True))
    transverse = []
    for point in geometry:
        vector = tuple((x - a) / length for x, a in zip(point, first, strict=True))
        transverse.append(
            hypot(
                axis[1] * vector[2] - axis[2] * vector[1],
                axis[2] * vector[0] - axis[0] * vector[2],
                axis[0] * vector[1] - axis[1] * vector[0],
            )
        )
    departure = max(transverse)
    if departure <= 1e-8:
        return 2
    if departure < 1e-6:
        raise ValueError("near-linear nuclear geometry has unresolved rotational dimensionality")
    return 3


def _rotation_log_partition(
    masses: tuple[float, ...],
    geometry: tuple[tuple[float, ...], ...],
    dof: int,
    kT_J: float,
    symmetry: int,
) -> float:
    if dof == 0:
        return 0.0
    center = tuple(
        fsum(m * r[i] for m, r in zip(masses, geometry, strict=True)) / fsum(masses)
        for i in range(3)
    )
    centered = tuple(tuple(x - c for x, c in zip(r, center, strict=True)) for r in geometry)
    xx, yy, zz = tuple(
        fsum(m * r[i] ** 2 for m, r in zip(masses, centered, strict=True)) for i in range(3)
    )
    scale = 8 * pi**2 * kT_J * ATOMIC_MASS_KG * BOHR_M**2 / PLANCK_J_S**2
    if dof == 2:
        # The nonzero principal moments of a linear rotor are equal.
        weight = scale * _positive(xx + yy + zz, "linear moment of inertia")
        if weight <= 1:
            raise ThermalModelUnavailable(
                "temperature is at or below the classical rotor limit (T <= theta_rot)"
            )
        return log(weight) - log(symmetry)
    a, b, c = yy + zz, zz + xx, xx + yy
    d, e, f = tuple(
        -fsum(m * r[i] * r[j] for m, r in zip(masses, centered, strict=True))
        for i, j in ((0, 1), (0, 2), (1, 2))
    )
    determinant = _positive(
        a * b * c + 2 * d * e * f - a * f**2 - b * e**2 - c * d**2, "inertia determinant"
    )
    # tr(I^-1)/3 is a rotation-invariant lower bound on the largest inverse moment.
    inverse_mean = (a * b + a * c + b * c - d**2 - e**2 - f**2) / (3 * determinant)
    if scale <= inverse_mean:
        raise ThermalModelUnavailable(
            "temperature is at or below the classical rotor limit (T <= mean theta_rot)"
        )
    return 1.5 * log(scale) + 0.5 * log(pi * determinant) - log(symmetry)


def rrho(
    point: dict, temperature: float, pressure: float, symmetry: int, degeneracy: int
) -> ThermalPoint:
    """Thermal increments relative to E_el + ZPE, per particle, at explicit T and p."""
    temperature = _positive(temperature, "temperature_K")
    pressure = _positive(pressure, "standard_pressure_Pa")
    symmetry = _count(symmetry, "symmetry_number")
    degeneracy = _count(degeneracy, "electronic_degeneracy")
    if not {"masses_amu", "geometry_bohr", "frequencies_cm", "e0_eV"} <= point.keys():
        raise ValueError("endpoint requires geometry, masses, harmonic modes and E0")
    motion = molecular_motion(point["geometry_bohr"], point["masses_amu"], point["frequencies_cm"])
    masses, geometry = motion.masses_amu, motion.geometry_bohr
    frequencies, dof = motion.frequencies_cm, motion.rotational_dof
    if dof == 0 and symmetry != 1:
        raise ValueError("an atom must have no harmonic modes and rotational symmetry 1")
    kT = _positive(EV_PER_K * temperature, "thermal energy")
    kT_J = _positive(BOLTZMANN * temperature, "thermal energy")
    mode_ratios = []
    for value in frequencies:
        converted = energy_eV(_positive(value, "harmonic frequency"), "cm-1")
        if converted is None:
            raise ValueError("harmonic frequency cannot be converted to eV")
        mode_ratios.append(_positive(converted / kT, "harmonic frequency relative to kT"))

    mass_kg = fsum(masses) * ATOMIC_MASS_KG
    translation = 1.5 * log(2 * pi * mass_kg * kT_J / PLANCK_J_S**2) + log(kT_J) - log(pressure)
    rotation = _rotation_log_partition(masses, geometry, dof, kT_J, symmetry)
    vibration = -fsum(log(-expm1(-ratio)) for ratio in mode_ratios)
    vibration_h = fsum(ratio * exp(-ratio) / -expm1(-ratio) for ratio in mode_ratios)
    enthalpy = kT * (2.5 + dof / 2 + vibration_h)
    gibbs = -kT * fsum((translation, rotation, vibration, log(degeneracy)))
    e0 = float(point["e0_eV"])
    if not all(isfinite(item) for item in (e0, enthalpy, gibbs)):
        raise ValueError("RRHO result is outside the numerical range")
    return ThermalPoint(e0, enthalpy, (enthalpy - gibbs) / temperature, gibbs)
