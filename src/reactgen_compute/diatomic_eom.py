"""Harmonic term origins from isolated diatomic singlet EOM-CCSD curves."""

from __future__ import annotations

from dataclasses import replace
from math import dist, isfinite
from pathlib import Path
from typing import cast

from reactgen.stationary_models import diatomic_minimum
from reactgen_compute.archive import asset_reference
from reactgen_compute.psi4 import BOHR_ANGSTROM, BackendError, Geometry, Psi4, StationaryPoint
from reactgen_compute.states import StateInput, match_geometry

ROOT_RESOLUTION_HARTREE = 1e-6


def bond_length(item: StateInput) -> float:
    geometry = item.geometry
    if len(geometry.atoms) != 2 or len(set(geometry.atoms)) != 2:
        raise ValueError("the singlet Pi calculation requires a heteronuclear diatomic")
    first, second = geometry.coordinates
    return dist(first, second) * (BOHR_ANGSTROM if geometry.units == "bohr" else 1.0)


def _energy(
    backend: Psi4, geometry: Geometry, output: Path, root: tuple[int, int] | None
) -> tuple[float, tuple[float, ...], float]:
    options = {"scf_type": "pk", "reference": "rhf", "freeze_core": True}
    if root is not None:
        irrep, number = root
        eom_options = {
            "roots_per_irrep": [number if index == irrep else 0 for index in range(1, 5)],
            "cceom__prop_sym": irrep,
            "cceom__prop_root": number,
            "cceom__e_convergence": 1e-8,
            "cceom__r_convergence": 1e-8,
            "cceom__rhf_triplets": False,
        }
    else:
        eom_options = {}
    with backend.calculation(output, geometry, **(options | eom_options)):
        molecule = backend.molecule(geometry, symmetry="c2v")
        if molecule.irrep_labels() != ["A1", "A2", "B1", "B2"]:
            raise BackendError("unexpected molecule symmetry or Psi4 irrep ordering")
        energy, wfn = backend.engine.energy(
            "ccsd" if root is None else "eom-ccsd", molecule=molecule, return_wfn=True
        )
        masses = tuple(float(wfn.molecule().mass(i)) for i in range(2))
        if not isfinite(energy) or any(not isfinite(mass) or mass <= 0 for mass in masses):
            raise BackendError("invalid energy or nuclear mass from Psi4")
        reference_energy = float(wfn.variable("CCSD TOTAL ENERGY"))
        if not isfinite(reference_energy) or (root is not None and energy <= reference_energy):
            raise BackendError("the selected singlet root lies at or below the reference")
        return float(energy), masses, reference_energy


def _sample(
    backend: Psi4, geometry: Geometry, prefix: Path, *, excited: bool
) -> tuple[float, tuple[float, ...], dict, tuple[Path, ...]]:
    if not excited:
        log = prefix.with_suffix(".out")
        energy, masses, _ = _energy(backend, geometry, log, None)
        return energy, masses, {"ccsd_hartree": energy}, (log,)
    b1_log, b2_log, next_log = (
        prefix.with_name(f"{prefix.name}-{name}.out") for name in ("b1", "b2", "b1-next")
    )
    b1, masses, b1_reference = _energy(backend, geometry, b1_log, (3, 1))
    b2, b2_masses, b2_reference = _energy(backend, geometry, b2_log, (4, 1))
    next_b1, next_masses, next_reference = _energy(backend, geometry, next_log, (3, 2))
    if masses != b2_masses or masses != next_masses:
        raise BackendError("the EOM runs refer to different nuclear masses")
    if abs(b1 - b2) > ROOT_RESOLUTION_HARTREE or next_b1 - max(b1, b2) <= ROOT_RESOLUTION_HARTREE:
        raise BackendError("no isolated, degenerate B1/B2 singlet pair at the sampled bond length")
    return (
        (b1 + b2) / 2,
        masses,
        {
            "b1_hartree": b1,
            "b2_hartree": b2,
            "next_b1_hartree": next_b1,
            "reference_ccsd_hartree": [b1_reference, b2_reference, next_reference],
        },
        (b1_log, b2_log, next_log),
    )


def _minimum_point(
    radii: list[float], energies: list[float], masses: tuple[float, ...], step: float
) -> tuple[StationaryPoint, dict]:
    try:
        minimum = diatomic_minimum(
            radii_angstrom=radii, energies_hartree=energies, masses_amu=masses, step_angstrom=step
        )
    except ValueError as error:
        raise BackendError(str(error)) from error
    point = StationaryPoint(
        minimum.inner.energy_hartree,
        (minimum.inner.frequency_cm,),
        ((0, 0, 0), (0, 0, minimum.inner.bond_length_angstrom / BOHR_ANGSTROM)),
        masses,
    )
    return point, {
        "bond_length_angstrom": minimum.inner.bond_length_angstrom,
        "outer_fit": {
            "bond_length_angstrom": minimum.outer.bond_length_angstrom,
            "energy_hartree": minimum.outer.energy_hartree,
            "frequencies_cm": [minimum.outer.frequency_cm],
        },
    }


def minimum(
    backend: Psi4, item: StateInput, out: Path, role: str, step: float, *, excited: bool
) -> tuple[StationaryPoint, dict]:
    center = bond_length(item)
    radii = [center + step * i / 2 for i in range(-2, 3)]
    energies = []
    samples = []
    masses: tuple[float, ...] | None = None
    for index, radius in enumerate(radii):
        geometry = replace(item.geometry, coordinates=((0, 0, 0), (0, 0, radius)), units="angstrom")
        try:
            match_geometry(item.state, geometry, geometry.coordinates, units="angstrom")
        except ValueError as error:
            raise BackendError(str(error)) from error
        energy, found, detail, files = _sample(
            backend, geometry, out / "logs" / f"{role}-{index}", excited=excited
        )
        if masses is not None and found != masses:
            raise BackendError("the radial scan does not preserve the nuclear masses")
        masses = found
        energies.append(energy)
        samples.append(
            detail
            | {
                "bond_length_angstrom": radius,
                "output": [asset_reference(file, out) for file in files],
            }
        )
    point, fit = _minimum_point(radii, energies, cast(tuple[float, ...], masses), step)
    return point, fit | {"radial_samples": samples}
