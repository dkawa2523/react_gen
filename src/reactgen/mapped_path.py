"""Mapped path context and barrier arithmetic, independent of original acceptance."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from math import fsum

from reactgen.case import RequestedReaction
from reactgen.model import Term
from reactgen.stationary_models import (
    SPIN_SQUARED_TOLERANCE,
    StationaryEnergy,
    zero_point_eV,
)
from reactgen.units import energy_eV

BARRIER_SETTINGS = {
    "minimum_imaginary_magnitude_cm-1": 20.0,
    "spin_squared_tolerance": SPIN_SQUARED_TOLERANCE,
    "maximum_irc_start_geometry_displacement_bohr": 1e-6,
    "maximum_irc_start_energy_difference_hartree": 1e-6,
    "minimum_irc_first_displacement_bohr_sqrt_amu": 1e-6,
    "maximum_fragment_rmsd_angstrom": 0.10,
    "maximum_aligned_atom_displacement_angstrom": 0.20,
    "minimum_interfragment_covalent_radii_sum_factor": 1.20,
}


def mapped_equation(sides: dict, *, reverse: bool = False) -> str:
    """Material equation of the mapped fragments, independent of channel labels."""
    order = ("products", "reactants") if reverse else ("reactants", "products")
    return " -> ".join(
        " + ".join(
            str(Term(state, count))
            for state, count in sorted(Counter(state for state, _ in sides[name]).items())
        )
        for name in order
    )


def mapped_target(job: dict, sides: dict) -> RequestedReaction | None:
    """Bind explicit channel context to the input direction; infer no reverse process."""
    process, stabilization = job.get("process"), job.get("stabilization")
    if process is None:
        if stabilization is not None:
            raise ValueError("mapped path stabilization requires an explicit process")
        return None
    if not isinstance(process, str) or (
        stabilization is not None and not isinstance(stabilization, str)
    ):
        raise ValueError("mapped path process and stabilization must be names")
    return RequestedReaction(mapped_equation(sides), process, stabilization)


def spin_coupling_supported(multiplicities: Iterable[int], total_multiplicity: object) -> bool:
    """Angular momentum triangle rule in integer units of 2S."""
    coupled = {0}
    for multiplicity in multiplicities:
        if type(multiplicity) is not int or multiplicity < 1:
            return False
        spin = multiplicity - 1
        coupled = {
            value for prior in coupled for value in range(abs(prior - spin), prior + spin + 1, 2)
        }
    return type(total_multiplicity) is int and total_multiplicity - 1 in coupled


def barrier_energies(
    reactants: Iterable[StationaryEnergy],
    products: Iterable[StationaryEnergy],
    saddle: StationaryEnergy,
) -> dict[str, dict[str, float]]:
    """Separated-side differences, with harmonic ZPE over positive saddle modes.

    The caller must identify the mapped endpoints and establish a connected
    first-order saddle. These sums alone establish neither that connection nor
    a reaction channel. Repeated fragments contribute once per occurrence.
    """
    groups = (tuple(reactants), tuple(products), (saddle,))
    if not groups[0] or not groups[1]:
        raise ValueError("barrier energies require both separated endpoint sides")
    if any(mode <= 0 for group in groups[:2] for point in group for mode in point.frequencies_cm):
        raise ValueError("barrier endpoint energies require real harmonic modes")
    reactant, product, transition = (
        fsum(point.energy_hartree for point in group) for group in groups
    )
    rz, pz, tz = (
        zero_point_eV(mode for point in group for mode in point.frequencies_cm if mode > 0)
        for group in groups
    )
    values = {}
    for name, native, zpe in (
        ("forward_barrier", transition - reactant, tz - rz),
        ("reverse_barrier", transition - product, tz - pz),
        ("reaction_energy", product - reactant, pz - rz),
    ):
        electronic = energy_eV(native, "Hartree")
        if electronic is None:
            raise ValueError("barrier difference is outside the numerical range")
        values[name] = {
            "electronic_eV": electronic,
            "electronic_plus_harmonic_zpe_eV": electronic + zpe,
        }
    return values
