"""Parse a CHEMKIN thermodynamic file into NASA 7-coefficient records.

The format Burcat, Cantera and every CHEMKIN mechanism share: four fixed-column
lines per species, holding the polynomial twice — once for the low temperature
range and once for the high one.

::

    CF3               J 6/77 C  1.F  3.   0.G   300.000  5000.000 1000.00      1
     0.05563634E+02 0.02214913E-01 ...                                         2
     ...                                                                       3
     ...                                                                       4

Phase and the common midpoint temperature are part of the original format:
https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/chemkin_in/ckin_therm_sec_defaut.html
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from pathlib import Path

from acquire.results import Acquired, read_thermochemistry_input
from reactgen.data_requests import DataRequest

WIDTH = 15  # each coefficient occupies fifteen columns
ELEMENT_FIELD = slice(24, 44)
TEMPERATURE_FIELD = slice(45, 73)


@dataclass(frozen=True)
class Entry:
    """One species and its two-range polynomial, as the registry records them."""

    name: str
    composition: dict[str, int]
    low: tuple[float, ...]
    high: tuple[float, ...]
    t_min: float
    t_mid: float
    t_max: float
    phase: str
    charge: int


def parse_text(text: str) -> list[Entry]:
    """Convert the same captured bytes that the acquisition operation archives."""
    lines = text.splitlines()
    midpoint = None
    for index, line in enumerate(lines):
        if line.strip().split()[:1] not in (["THERMO"], ["THER"]):
            continue
        for following in lines[index + 1 :]:
            if not following.strip() or following.lstrip().startswith("!"):
                continue
            temperatures = _fixed_fields(following, (10, 10, 10))
            if len(temperatures) == 3:
                midpoint = temperatures[1]
            break
        break
    return [entry for block in _blocks(lines) if (entry := _entry(block, midpoint)) is not None]


def _blocks(lines: list[str]) -> list[list[str]]:
    """Group the file into the four-line records the format is written in.

    The standard marker is in column 80. Shorter records can place that marker
    at their last non-space character; extended compositions are rejected.
    """

    blocks: list[list[str]] = []
    current: list[str] = []
    for line in lines:
        stripped = line.rstrip()
        marker = line[79:80] if len(line) >= 80 else stripped[-1:]
        if marker == "1":
            if stripped[80:]:
                raise ValueError("CHEMKIN extended compositions after column 80 are not supported")
            current = [line]
        elif current and marker in {"2", "3", "4"}:
            current.append(line)
            if marker == "4":
                blocks.append(current)
                current = []
    return blocks


def _entry(block: list[str], default_midpoint: float | None = None) -> Entry | None:
    if len(block) != 4:
        return None
    head = block[0]
    composition = _composition(head[ELEMENT_FIELD] + head[73:78])
    temperatures = _fixed_fields(head[TEMPERATURE_FIELD], (10, 10, 8))
    if not head[65:73].strip() and default_midpoint is not None and len(temperatures) == 2:
        temperatures.append(default_midpoint)
    coefficients = [value for line in block[1:] for value in _floats(line[:75])]
    if not composition or len(temperatures) != 3 or len(coefficients) != 14:
        return None

    low, high, mid = temperatures
    if not all(isfinite(t) for t in temperatures) or not 0 < low <= mid <= high:
        return None
    phase = {"G": "gas", "L": "liquid", "S": "solid"}.get(head[44:45], "unknown")
    charge = -composition.pop("E", 0)
    # The file writes the high range first, then the low one.
    return Entry(
        name=head[:18].strip(),
        composition=composition,
        low=tuple(coefficients[7:14]),
        high=tuple(coefficients[0:7]),
        t_min=low,
        t_mid=mid,
        t_max=high,
        phase=phase,
        charge=charge,
    )


def _composition(field: str) -> dict[str, int]:
    """Standard five-column elemental fields, including the optional fifth."""

    counts: dict[str, int] = {}
    for start in range(0, len(field), 5):
        chunk = field[start : start + 5]
        symbol = chunk[:2].strip().title()
        number = chunk[2:].strip()
        if not symbol or not number:
            continue
        try:
            declared = float(number)
        except ValueError as error:
            raise ValueError("CHEMKIN element count must be a finite integer") from error
        if not isfinite(declared) or not declared.is_integer():
            raise ValueError("CHEMKIN element count must be a finite integer")
        value = int(declared)
        if value < 0 and symbol != "E":
            raise ValueError("CHEMKIN nuclear atom counts cannot be negative")
        if value:
            counts[symbol] = counts.get(symbol, 0) + value
    return counts


def _fixed_fields(text: str, widths: tuple[int, ...]) -> list[float]:
    """Read adjacent full-width temperature fields without requiring spaces."""
    values = []
    start = 0
    for width in widths:
        token = text[start : start + width].strip()
        start += width
        if not token:
            continue
        try:
            values.append(float(token))
        except ValueError:
            return []
    return values


def _floats(text: str) -> list[float]:
    """Fixed-width numbers, read a line at a time.

    Each coefficient line holds five fields of fifteen columns. Reading across
    a line break would split one number in half, so callers pass one line.
    """

    values = []
    for start in range(0, len(text) - WIDTH + 1, WIDTH):
        chunk = text[start : start + WIDTH].strip()
        if not chunk:
            continue
        try:
            values.append(float(chunk))
        except ValueError:
            continue
    return values


def records(
    entries: list[Entry], citation: str, standard_pressure_Pa: float | None = None
) -> list[dict]:
    """Species records carrying the polynomial, for `rgen ingest`."""

    return [
        {
            "species": entry.name,
            "thermo": {
                "low": list(entry.low),
                "high": list(entry.high),
                "t_min": entry.t_min,
                "t_mid": entry.t_mid,
                "t_max": entry.t_max,
                "phase": entry.phase,
                "standard_pressure_Pa": standard_pressure_Pa,
            },
            "composition": entry.composition,
            "charge": entry.charge,
            "phase": entry.phase,
            "source": {"citation": citation},
        }
        for entry in entries
    ]


def acquire(inputs: dict, _requests: tuple[DataRequest, ...], _out: Path) -> Acquired:
    citation = inputs.get("citation", "CHEMKIN thermodynamic file; cite the original compilation")
    data, raw = read_thermochemistry_input("chemkin", inputs)
    pressure = inputs.get("standard_pressure_Pa")
    if pressure is not None and (
        isinstance(pressure, bool)
        or not isinstance(pressure, int | float)
        or not isfinite(pressure)
        or pressure <= 0
    ):
        raise ValueError("standard_pressure_Pa must be a positive pressure in Pa")
    data.records = records(
        parse_text(raw.decode("utf-8", errors="replace")),
        citation,
        pressure,
    )
    return data


INPUT_FIELDS = frozenset(["citation", "file", "standard_pressure_Pa"])
FILE_FIELDS = frozenset(["file"])
