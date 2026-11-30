"""Read elemental ground-state properties from `mendeleev`.

First ionization energies and electron affinities identify atomic quantities;
they do not qualify an attachment channel, its stabilization or reaction rate.
Source review and uncertainty remain separate from successful acquisition.
Dipole polarizability is converted from atomic units to cubic angstroms.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from acquire import targets
from acquire.results import Acquired, source_issue
from reactgen.data_requests import DataRequest

# mendeleev reports dipole polarizability in atomic units.
CUBIC_ANGSTROM_PER_AU = 0.1481847113


@dataclass(frozen=True)
class Atom:
    symbol: str
    ionization_eV: float | None = None
    affinity_eV: float | None = None
    polarizability_A3: float | None = None
    error: str | None = None
    attempt_status: str | None = None

    @property
    def nominal_ea_positive(self) -> bool | None:
        """The nominal atomic-EA sign; this does not evaluate uncertainty."""
        return (
            None
            if self.affinity_eV is None or not math.isfinite(self.affinity_eV)
            else self.affinity_eV > 0
        )


def available() -> bool:
    try:
        import mendeleev  # noqa: F401
    except ModuleNotFoundError as error:
        if error.name != "mendeleev":
            raise
        return False
    return True


def fetch(symbols: list[str]) -> list[Atom]:
    if not available():
        return [
            Atom(s, error="mendeleev is not installed", attempt_status="failed") for s in symbols
        ]
    return [_one(symbol) for symbol in symbols]


def _one(symbol: str) -> Atom:
    from mendeleev import element

    try:
        found = element(symbol)
    except Exception as error:  # mendeleev raises bare exceptions for an unknown symbol
        if type(error) is not Exception and not isinstance(error, ValueError | LookupError):
            raise
        return Atom(
            symbol, error=f"{type(error).__name__}: {str(error)[:50]}", attempt_status="not_found"
        )
    polarizability = getattr(found, "dipole_polarizability", None)
    return Atom(
        symbol=symbol,
        ionization_eV=found.ionenergies.get(1),
        affinity_eV=found.electron_affinity,
        polarizability_A3=(
            None if polarizability is None else round(polarizability * CUBIC_ANGSTROM_PER_AU, 4)
        ),
    )


def records(found: list[Atom], citation: str) -> list[dict]:
    """Property records for `rgen ingest`, one per value that exists."""

    out = []
    for atom in found:
        if atom.ionization_eV is not None:
            out.append(_record(atom, "ionization_energy_eV", atom.ionization_eV, "eV", citation))
        if atom.affinity_eV is not None:
            out.append(_record(atom, "electron_affinity_eV", atom.affinity_eV, "eV", citation))
        if atom.polarizability_A3 is not None:
            out.append(
                _record(
                    atom,
                    "polarizability_A3",
                    atom.polarizability_A3,
                    "A3",
                    f"{citation}, dipole polarizability in atomic units",
                )
            )
    return out


def _record(atom: Atom, name: str, value: float, unit: str, citation: str) -> dict:
    record = {
        "species": atom.symbol,
        "property": name,
        "value": value,
        "unit": unit,
        "phase": "gas",
        "source": {"citation": citation},
    }
    if name in {"ionization_energy_eV", "electron_affinity_eV"}:
        record["definition"] = "atomic"
    return record


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    symbols, data = targets.atomic_inputs("atoms", inputs, requests)
    citation = inputs.get("citation", "mendeleev package, bundled periodic table")
    found = fetch(symbols)
    data.records = records(found, citation)
    for atom in found:
        if atom.error:
            data.failures[atom.symbol, None] = source_issue(atom)
        sign = {True: "nominal EA > 0", False: "nominal EA <= 0", None: "finite EA unavailable"}[
            atom.nominal_ea_positive
        ]
        data.messages.append(
            f"{atom.symbol}: IE={atom.ionization_eV}, EA={atom.affinity_eV}; {sign}"
        )
    data.source = {"provider": "mendeleev", "source_type": "mendeleev", "citation": citation}
    return data


INPUT_FIELDS = frozenset(["citation", "queries", "species"])
FILE_FIELDS = frozenset(["species"])
