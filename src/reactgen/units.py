"""Conversions used by evidence calculations, with explicit physical quantities.

Temperature in eV denotes k_B T, not a particle's collision energy. These
conversions never infer an EEDF or interchange gas and electron temperatures.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from math import isfinite

JOULE_PER_EV = 1.602176634e-19
BOLTZMANN = 1.380649e-23
AVOGADRO = 6.02214076e23
PLANCK_J_S = 6.62607015e-34
BOHR_M = 5.29177210544e-11
ATOMIC_MASS_KG = 1.66053906892e-27
ELECTRON_MASS_U = 0.0005485799090441  # CODATA 2022, Rev. Mod. Phys. 97, 025002, Table XXXIII.
EV_PER_K = BOLTZMANN / JOULE_PER_EV
TEMPERATURE_QUANTITIES = frozenset(
    {
        "gas_temperature",
        "electron_temperature",
        "ion_temperature",
        "surface_temperature",
        "projectile_temperature",
        "target_temperature",
    }
)
DIMENSIONLESS_UNITS = ("1", "dimensionless")


def energy_eV(value: float, unit: str | None) -> float | None:
    """Energy per particle; molar energy units are explicitly converted."""
    factors = {
        "eV": 1.0,
        "J": 1.0 / JOULE_PER_EV,
        "J/mol": 1.0 / (AVOGADRO * JOULE_PER_EV),
        "kJ/mol": 1000.0 / (AVOGADRO * JOULE_PER_EV),
        "kcal/mol": 4184.0 / (AVOGADRO * JOULE_PER_EV),  # thermochemical calorie
        "K": EV_PER_K,
        "cm-1": PLANCK_J_S * 299792458.0 * 100.0 / JOULE_PER_EV,
        "cm^-1": PLANCK_J_S * 299792458.0 * 100.0 / JOULE_PER_EV,
        "Hz": PLANCK_J_S / JOULE_PER_EV,
        "MHz": PLANCK_J_S * 1e6 / JOULE_PER_EV,
        "Hartree": 27.211386245981,
    }
    factor = factors.get(unit or "")
    if factor is None or not isfinite(value):
        return None
    converted = value * factor
    return converted if isfinite(converted) else None


def quantity_value(value: float, quantity: str, source_unit: str, target_unit: str) -> float | None:
    """Convert a value without changing its named physical quantity."""
    if not isfinite(value):
        return None
    if quantity in TEMPERATURE_QUANTITIES:
        units = {"K": EV_PER_K, "eV": 1.0}
    elif quantity in {"collision_energy", "electron_energy", "ion_energy"}:
        units = {"eV": 1.0, "J": 1.0 / JOULE_PER_EV}
    elif quantity == "reduced_field":
        units = {"Td": 1.0, "V*m2": 1e21}
    elif quantity in {"gas_pressure", "pressure"}:
        units = {
            "Pa": 1.0,
            "kPa": 1000.0,
            "bar": 1e5,
            "atm": 101325.0,
            "Torr": 101325.0 / 760.0,
            "mTorr": 101325.0 / 760000.0,
        }
    else:
        return None
    if source_unit not in units or target_unit not in units:
        return None
    if source_unit == target_unit:
        return value
    converted = value * units[source_unit] / units[target_unit]
    return converted if isfinite(converted) else None


def canonical_axis_unit(quantity: str | None) -> str | None:
    if quantity in TEMPERATURE_QUANTITIES:
        return "K"
    if quantity in {"collision_energy", "electron_energy", "ion_energy"}:
        return "eV"
    if quantity in {"gas_pressure", "pressure"}:
        return "Pa"
    return "Td" if quantity == "reduced_field" else None


def table_axis_unit(parameter_units: Mapping[str, str], validity_unit: str | None) -> str | None:
    """The explicit abscissa unit takes precedence over the applicability range's unit."""
    return parameter_units.get("x", validity_unit)


def numerical_unit(unit: str | None, kind: str, order: float | None) -> tuple[str, float] | None:
    """Check the declared coefficient dimension against its required rate order."""
    basis = numerical_unit_basis(unit, kind)
    if kind == "energy_transfer_coefficient":
        return basis if order == 2 else None
    if basis is None or kind != "rate_coefficient":
        return basis
    if order is None or not isfinite(order):
        return None
    exponent = 0.0 if basis[0] == "s-1" else float(basis[0][1:-2])
    return basis if abs(exponent - 3 * (order - 1)) <= 1e-9 else None


def same_numerical_unit(first: object, second: object, kind: str) -> bool:
    """Compare both dimension and scale of explicit coefficient or cross-section units."""
    if not isinstance(first, str) or not isinstance(second, str):
        return False
    basis = numerical_unit_basis(first, kind)
    return basis is not None and basis == numerical_unit_basis(second, kind)


def numerical_unit_basis(unit: str | None, kind: str) -> tuple[str, float] | None:
    """Return a quantity's dimension and scale without assigning a kinetic order.

    This supports representation comparison. Numerical use still calls
    ``numerical_unit`` with the order required by the actual rate law.
    """
    written = (unit or "").lower().replace("^", "").replace(" ", "")
    if kind == "cross_section":
        return {"m2": ("m2", 1.0), "cm2": ("m2", 1e-4)}.get(written)
    if kind == "sticking_coefficient":
        return ("1", 1.0) if written in DIMENSIONLESS_UNITS else None
    if kind == "energy_transfer_coefficient":
        match = re.fullmatch(r"(ev|j)\*?(m|cm)3/s", written)
        if match is None:
            return None
        scale = (1.0 if match[1] == "ev" else 1.0 / JOULE_PER_EV) * (
            1.0 if match[2] == "m" else 1e-6
        )
        return "eV*m3/s", scale
    if kind != "rate_coefficient":
        return None
    if written in {"s-1", "1/s"}:
        return ("s-1", 1.0)
    match = re.fullmatch(r"(m|cm)(\d+(?:\.\d+)?)/s", written)
    if match is None:
        return None
    exponent = float(match[2])
    if not isfinite(exponent):
        return None
    if exponent == 0:
        return "s-1", 1.0
    # Preserve the dimension when a fractional exponent needs more than six
    # significant figures; the canonical label must not weaken order checks.
    canonical = f"m{exponent:.17g}/s"
    scale = 10.0 ** (-2 * exponent) if match[1] == "cm" else 1.0
    return (canonical, scale) if isfinite(scale) and scale > 0 else None
