"""Read atomic spectra and qualified level summaries from NIST ASD.

ASD marks semi-empirical energies with square brackets and calculated energies
with parentheses. Question marks/daggers denote doubts; ``+x`` denotes an
unknown connection between level systems. Preserve these declarations rather
than interpreting every number as a definite absolute threshold. See:
https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html

The E1 summaries check parity and J constraints over returned levels. They do
not establish transition probabilities, lifetimes, collisions or populations.
Ground-term fine structure is excluded only from the term-level summaries.
Candidate transitions require a strictly lower energy, as photon energy is
the upper-minus-lower difference. Parity/J alone are necessary constraints,
not sufficient transition-strength evidence. See the ASD Lines Help:
https://physics.nist.gov/PhysRefData/ASD/Html/lineshelp.html
"""

from __future__ import annotations

import csv
import hashlib
import io
import math
import re
from collections import Counter
from dataclasses import dataclass, field, replace
from fractions import Fraction
from pathlib import Path
from urllib.parse import urlencode

from acquire import http, snapshot, targets
from acquire.results import Acquired, http_originals, source_issue
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataRequest
from reactgen.electronic_terms import term_key
from reactgen.elements import ATOMIC_NUMBERS
from reactgen.model import StateCandidate

ENDPOINT = "https://physics.nist.gov/cgi-bin/ASD/energy1.pl"
TIMEOUT_S = 40
NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")


@dataclass(frozen=True)
class Levels:
    """Summaries plus original levels; absent summaries remain unresolved."""

    symbol: str
    no_lower_e1_candidate_eV: float | None = None
    ground_e1_candidate_eV: float | None = None
    lowest_eV: float | None = None
    no_lower_e1_candidate_levels: tuple[Level, ...] = ()
    error: str | None = None
    levels: tuple[Level, ...] = ()
    raw_response: str = ""
    query_url: str = ""
    notes: tuple[str, ...] = ()
    attempt_status: str | None = None
    response: http.Response | None = field(default=None, repr=False)

    @property
    def known(self) -> bool:
        return self.lowest_eV is not None


@dataclass(frozen=True)
class Level:
    configuration: str
    term: str
    j: Fraction | None
    energy_eV: float | None
    uncertainty_eV: float | None = None
    energy_origin: str = "unknown"
    withheld_reason: str | None = None
    source_row: int | None = None
    source_record: dict[str, str] = field(default_factory=dict)
    autoionization_marked: bool = False
    level_id: str | None = None

    @property
    def odd(self) -> bool:
        return term_key(self.term, atomic=True).endswith("°")

    @property
    def term_identity(self) -> tuple[str, str]:
        return self.configuration, term_key(self.term, atomic=True)


def fetch(symbols: list[str]) -> list[Levels]:
    return [_one(symbol) for symbol in symbols]


def _one(symbol: str) -> Levels:
    url = _query_url(symbol)
    response = http.get(url, timeout_s=TIMEOUT_S)
    if response.body is None:
        return Levels(
            symbol,
            error=response.error or "no response body",
            query_url=url,
            attempt_status="not_found" if response.failure_kind == "not_found" else "failed",
            response=response,
        )
    try:
        text = response.body.decode("utf-8")
    except UnicodeError as error:
        return Levels(
            symbol, error=str(error), query_url=url, attempt_status="failed", response=response
        )
    try:
        levels = _parse(text)
    except (ValueError, csv.Error) as error:
        return Levels(
            symbol,
            error=str(error),
            raw_response=text,
            query_url=url,
            attempt_status="failed",
            response=response,
        )
    return replace(_summaries(symbol, levels, text, url), response=response)


def _summaries(symbol: str, levels: list[Level], text: str, url: str) -> Levels:
    original = Levels(symbol, levels=tuple(levels), raw_response=text, query_url=url)
    represented = _ordered([level for level in levels if level.term.lower() != "limit"])
    reasons = [
        f"row {level.source_row}: {level.withheld_reason}"
        for level in represented
        if level.withheld_reason
    ]
    if reasons:
        # Removing an uncertain row does not prove the next row is the minimum.
        return replace(
            original,
            error="absolute threshold summary withheld: " + "; ".join(reasons),
            attempt_status="identity_unresolved",
        )
    if not represented or represented[0].energy_eV != 0.0:
        return replace(
            original,
            error="no definite zero-energy ground level returned",
            attempt_status="identity_unresolved",
        )
    ground = represented[0]
    if any(
        level.energy_eV == 0 and level.term_identity != ground.term_identity
        for level in represented
    ):
        return replace(
            original,
            error="ambiguous zero-energy ground term returned",
            attempt_status="identity_unresolved",
        )
    excited = [level for level in represented[1:] if level.term_identity != ground.term_identity]
    if not excited:
        return replace(original, error="ground term only", attempt_status="not_found")
    if any(level.j is None for level in represented):
        return replace(
            original,
            lowest_eV=excited[0].energy_eV,
            notes=("E1 parity/J summaries withheld: missing or unresolved J",),
        )
    no_lower = [
        level
        for level in no_lower_e1_candidates(represented)
        if level.term_identity != ground.term_identity
    ]
    return replace(
        original,
        no_lower_e1_candidate_eV=no_lower[0].energy_eV if no_lower else None,
        ground_e1_candidate_eV=_lowest(ground, excited),
        lowest_eV=excited[0].energy_eV,
        no_lower_e1_candidate_levels=tuple(_distinct(no_lower)),
    )


def _query_url(symbol: str) -> str:
    element, charge = _spectrum(symbol)
    query = {
        "de": "0",
        "spectrum": f"{element} {_roman_stage(charge + 1)}",
        "units": "1",
        "format": "3",
        "output": "0",
        "page_size": "15",
        "multiplet_ordered": "0",
        "conf_out": "on",
        "term_out": "on",
        "level_out": "on",
        "unc_out": "1",
        "j_out": "on",
        "biblio": "on",
        "ids_out": "1",
        "temp": "",
        "submit": "Retrieve Data",
    }
    return f"{ENDPOINT}?{urlencode(query)}"


def _spectrum(target: str) -> tuple[str, int]:
    match = re.fullmatch(r"([A-Z][a-z]?)(\+(?:[2-9]|[1-9][0-9])?)?", target)
    if match is None:
        raise ValueError("ASD target must be an element symbol or cation such as Ar, Ar+ or Ar+2")
    suffix = match[2] or ""
    return match[1], int(suffix[1:] or "1") if suffix else 0


def _roman_stage(stage: int) -> str:
    parts = []
    for value, token in (
        (100, "C"),
        (90, "XC"),
        (50, "L"),
        (40, "XL"),
        (10, "X"),
        (9, "IX"),
        (5, "V"),
        (4, "IV"),
        (1, "I"),
    ):
        count, stage = divmod(stage, value)
        parts.append(token * count)
    return "".join(parts)


def _cell(value: str) -> str:
    """Read ASD's optional spreadsheet text wrapper without evaluating it."""
    value = value.strip()
    if value.startswith('="') and value.endswith('"'):
        return value[2:-1]
    return value


def _columns(header: list[str]) -> dict[str, int]:
    names = [re.sub(r"\s+", "", _cell(name).lower()) for name in header]
    if len(set(names)) != len(names):
        raise ValueError("unsupported ASD header: duplicate columns")
    required = {name: names.index(name) for name in ("configuration", "term", "j") if name in names}
    for quantity in ("level", "uncertainty"):
        for index, name in enumerate(names):
            if name == f"{quantity}(ev)":
                required[quantity] = index
            elif quantity == "uncertainty" and name.startswith("uncertainty"):
                raise ValueError("unsupported ASD uncertainty header: eV units are required")
    if {"configuration", "term", "j", "level"} - required.keys():
        raise ValueError(
            "unsupported ASD header: configuration, term, J and Level (eV) are required"
        )
    required.update(
        {name: names.index(name) for name in ("prefix", "suffix", "levelid") if name in names}
    )
    return required


def _parse(text: str) -> list[Level]:
    """Parse named eV columns and retain every data row and source annotation."""
    rows = csv.reader(io.StringIO(text), delimiter="\t")
    header = next(rows, [])
    columns = _columns(header)
    found = []
    configuration = term = ""
    for row_number, row in enumerate(rows, 2):
        if not row or all(not cell.strip() for cell in row):
            continue
        if len(row) == 1 and row[0].startswith("Bibliographic References"):
            break  # Reference text remains in the complete response.
        if len(row) != len(header):
            raise ValueError(
                f"unsupported ASD row {row_number}: expected {len(header)} columns, "
                f"found {len(row)}"
            )
        cells = [_cell(cell) for cell in row]
        if cells[columns["configuration"]] not in ("", configuration):
            term = ""  # A new configuration cannot inherit an unrelated term.
        configuration = cells[columns["configuration"]] or configuration
        term = cells[columns["term"]] or term
        found.append(_level(configuration, term, cells, columns, header, row_number))
    return _ordered(found)


def _ordered(levels: list[Level]) -> list[Level]:
    """Stable physical ordering; source row positions are not energy ordering."""
    return sorted(
        levels,
        key=lambda level: (
            float("inf") if level.energy_eV is None else level.energy_eV,
            level.configuration,
            level.term,
            Fraction(-1) if level.j is None else level.j,
        ),
    )


def _level(
    configuration: str,
    term: str,
    cells: list[str],
    columns: dict[str, int],
    header: list[str],
    row_number: int,
) -> Level:
    energy_text = "".join(
        cells[columns[name]] for name in ("prefix", "level", "suffix") if name in columns
    )
    energy, origin, reason = _energy(energy_text)
    if not configuration or not term or "?" in configuration + term:
        reason = reason or "missing or doubtful configuration/term assignment"
    uncertainty = None
    if "uncertainty" in columns:
        written = cells[columns["uncertainty"]]
        if written:
            uncertainty = _float(written)
            if uncertainty is None or uncertainty < 0:
                reason = reason or f"unsupported uncertainty declaration: {written}"
    return Level(
        configuration,
        term,
        _fraction(cells[columns["j"]]),
        energy,
        uncertainty,
        origin,
        reason,
        row_number,
        dict(zip(header, cells, strict=True)),
        energy_text.rstrip().endswith("a"),
        (cells[columns["levelid"]] or None) if "levelid" in columns else None,
    )


def _energy(text: str) -> tuple[float | None, str, str | None]:
    """Keep notation; uncertain offsets are not definite absolute values."""
    text = re.sub(r"\s+", "", text)
    origin = "unknown"
    if text.startswith(("[", "(")):
        closing = "]" if text[0] == "[" else ")"
        end = text.find(closing)
        if end == -1:
            return None, origin, f"unsupported level declaration: {text}"
        origin = "semi_empirical" if text[0] == "[" else "calculated"
        text = text[1:end] + text[end + 1 :]
    match = NUMBER.match(text)
    if match is None:
        return None, origin, f"missing or unsupported level declaration: {text}"
    energy = _float(match[0])
    if energy is None or energy < 0:
        return None, origin, f"invalid energy declaration: {text}"
    return energy, origin, _annotation_reason(text[match.end() :])


def _annotation_reason(suffix: str) -> str | None:
    if re.search(r"\+[a-z]", suffix):
        return "unknown absolute energy offset"
    if "?" in suffix or "\u2020" in suffix:
        return "doubtful level energy or assignment"
    if suffix == "a":
        # Broadening is not an unknown absolute offset. The suffix remains in
        # the source row; an E1-only summary does not establish its lifetime.
        return None
    return f"unsupported level annotation: {suffix}" if suffix else None


def _distinct(levels: list[Level]) -> list[Level]:
    """One summary per term; original J components remain in source records."""
    seen: set[tuple[str, str]] = set()
    out = []
    for level in levels:
        key = level.term_identity
        if key not in seen:
            seen.add(key)
            out.append(level)
    return out


def _lowest(ground: Level, excited: list[Level]) -> float | None:
    """Lowest positive ground-level parity/J candidate, regardless of row order."""
    return min(
        (
            level.energy_eV
            for level in excited
            if level.energy_eV is not None
            and ground.energy_eV is not None
            and level.energy_eV > ground.energy_eV
            and _e1_parity_j(ground, level)
        ),
        default=None,
    )


def _e1_parity_j(lower: Level, level: Level) -> bool:
    """Satisfies parity/J E1 constraints; a matrix element is not established."""
    if lower.j is None or level.j is None or lower.odd == level.odd:
        return False
    return abs(level.j - lower.j) <= 1 and not (level.j == 0 and lower.j == 0)


def no_lower_e1_candidates(levels: list[Level]) -> list[Level]:
    """No lower returned level satisfies parity/J E1 constraints.

    The zero-energy ground level is excluded. Equal-energy levels cannot emit
    a positive-energy photon into each other. This alone does not establish
    transition strength or lifetime. Inputs require unambiguous absolute
    energies/J values. The provided set defines the comparison scope;
    completeness over all physical levels is not established.
    """
    if any(
        level.withheld_reason
        or level.j is None
        or level.energy_eV is None
        or not math.isfinite(level.energy_eV)
        or level.energy_eV < 0
        for level in levels
    ):
        raise ValueError("E1 classification requires definite absolute levels and J values")
    return [
        level
        for level in _ordered(levels)
        if level.energy_eV is not None
        and level.energy_eV > 0
        and not any(
            lower.energy_eV is not None
            and lower.energy_eV < level.energy_eV
            and _e1_parity_j(lower, level)
            for lower in levels
        )
    ]


def _fraction(text: str) -> Fraction | None:
    try:
        value = Fraction(text)
    except (ValueError, ZeroDivisionError):
        return None
    return value if value >= 0 else None


def _float(text: str) -> float | None:
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


PROPERTY = {
    "no_lower_e1_candidate_eV": "no_lower_e1_candidate_energy_eV",
    "ground_e1_candidate_eV": "ground_e1_candidate_energy_eV",
    "lowest_eV": "lowest_excitation_energy_eV",
}


def _source_level(level: Level) -> dict:
    return {
        "row": level.source_row,
        "level_id": level.level_id,
        "declared": level.source_record,
        "configuration": level.configuration,
        "term": level.term,
        "J": str(level.j) if level.j is not None else None,
        "declared_numeric_component_eV": level.energy_eV,
        "energy_origin": level.energy_origin,
        "uncertainty": {
            "absolute": level.uncertainty_eV,
            "unit": "eV",
            "interpretation": "one standard deviation when declared by ASD",
        },
        "withheld_reason": level.withheld_reason,
    }


def _bound_reference(item: Levels) -> tuple[Level, Level] | None:
    element, charge = _spectrum(item.symbol)
    # The ASD default hydrogen query is explicitly 1H. It cannot define a
    # level of the engine's isotope-unspecified H state.
    if element == "H" or element not in ATOMIC_NUMBERS:
        return None
    levels = [level for level in item.levels if level.term.casefold() != "limit"]
    zero = [level for level in levels if level.energy_eV == 0]
    if (
        len(zero) != 1
        or zero[0].withheld_reason
        or zero[0].j is None
        or zero[0].autoionization_marked
    ):
        return None
    limits = _ordered([level for level in item.levels if level.term.casefold() == "limit"])
    if not limits:
        return None
    limit = limits[0]
    limit_eV = limit.energy_eV
    if limit.withheld_reason or limit_eV is None:
        return None
    # The TSV has no separate spectrum column. Its principal limit names
    # the next spectrum, independently of the requested URL.
    if limit.configuration.split()[:2] != [element, _roman_stage(charge + 2)]:
        return None
    return zero[0], limit


def _absolute_bound_level(level: Level, limit: Level) -> bool:
    return (
        level.term.casefold() != "limit"
        and level.energy_eV is not None
        and limit.energy_eV is not None
        and 0 < level.energy_eV < limit.energy_eV
        and level.j is not None
        and not level.withheld_reason
        and not level.autoionization_marked
    )


def _level_context(item: Levels, citation: str, reference: tuple[Level, Level]) -> dict:
    element, charge = _spectrum(item.symbol)
    ground, limit = reference
    source = {
        "provider": "nist_asd",
        "collection": "SRD78",
        "citation": citation,
        "url": item.query_url,
    }
    return {
        "phase": "gas",
        "property": "excitation_energy_eV",
        "unit": "eV",
        "definition": "level_energy_above_ground",
        "related_state": state_id({element: 1}, charge),
        "status": "imported",
        "source": source,
        "source_declaration": {
            "spectrum": item.symbol,
            "ground": _source_level(ground),
            "ionization_limit": _source_level(limit),
            "response_sha256": hashlib.sha256(item.raw_response.encode("utf-8")).hexdigest(),
        },
    }


def _level_record(level: Level, target: str, context: dict) -> dict:
    record = context | {
        "species": target,
        "value": level.energy_eV,
        "configuration": level.configuration,
        "term": level.term,
        "J": str(level.j),
        "source_declaration": context["source_declaration"] | {"level": _source_level(level)},
    }
    if level.uncertainty_eV is not None:
        record["uncertainty"] = {"absolute": level.uncertainty_eV, "unit": "eV"}
    if level.energy_origin == "calculated":
        record["method"] = "calculated"
    return record


def resolved_records(item: Levels, citation: str, maximum_eV: float) -> list[dict]:
    """Stage bound gaps with unique generated configuration, term and J names."""
    reference = _bound_reference(item)
    if reference is None:
        return []
    element, charge = _spectrum(item.symbol)
    context = _level_context(item, citation, reference) | {"candidate_scope": "nominate"}
    named = [
        (level, f"ASD {level.configuration} | {level.term} | J={level.j}")
        for level in item.levels
        if level.term.casefold() != "limit"
    ]
    counts = Counter(label for _, label in named)
    return [
        _level_record(
            level,
            state_id({element: 1}, charge, "electronic", label, scope="level"),
            context,
        )
        for level, label in named
        if _absolute_bound_level(level, reference[1])
        and level.energy_eV is not None
        and level.energy_eV <= maximum_eV
        and counts[label] == 1
    ]


def level_assignments(value: object) -> dict[str, str]:
    """Validate an explicit one-to-one mapping from named atomic levels to ASD rows."""
    if not isinstance(value, list) or not value:
        raise ValueError("ASD assign must list [state, level ID] pairs")
    targets: dict[str, str] = {}
    selected = set()
    for pair in value:
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or not all(isinstance(text, str) and text.strip() for text in pair)
        ):
            raise ValueError("ASD assign must list [state, level ID] pairs")
        written, native_id = pair
        target = parse_state_id(written)
        if (
            target is None
            or target.phase != "gas"
            or target.structure is not None
            or sum(target.composition.values()) != 1
            or target.state.scope != "level"
            or target.state.manifold != "electronic"
            or not target.state.label
        ):
            raise ValueError(f"{written!r}: select an exact resolved gas atomic electronic state")
        key = next(iter(target.composition)), target.charge, native_id
        if target.id in targets or key in selected:
            raise ValueError(f"{written!r}: target and ASD row may each be assigned once")
        targets[target.id] = native_id
        selected.add(key)
    return targets


def supports_level_request(
    state: StateCandidate, request: DataRequest, inputs: dict | None
) -> bool:
    """An excited-state assignment requires a named source row in the same spectrum."""
    if inputs is not None and "assign" in inputs:
        if state.id not in level_assignments(inputs["assign"]) or request.quantity not in {
            "electronic_state_assignment",
            "excitation_energy_eV",
        }:
            return False
    elif request.quantity == "electronic_state_assignment" and state.state.kind != "ground":
        return False
    return state.charge >= 0 and (
        request.quantity != "electronic_state_assignment"
        or (
            state.structure is None
            and "H" not in state.composition
            and state.charge < ATOMIC_NUMBERS[next(iter(state.composition))]
            and request.related_state is None
            and request.definition is None
            and not request.conditions
            and not request.reference
        )
    )


def assigned_records(
    found: list[Levels], assignments: dict[str, str], citation: str
) -> tuple[list[dict], dict[str, tuple[str, str]]]:
    """Bind explicit rows without inferring a level ID from its energy or name."""
    spectra = {_spectrum(item.symbol): item for item in found}
    out = []
    failures = {}
    for written, native_id in assignments.items():
        target = parse_state_id(written)
        if target is None:
            raise ValueError(f"{written!r}: unresolved atomic state")
        item = spectra.get((next(iter(target.composition)), target.charge))
        if item is None:
            raise ValueError(f"{written!r}: no requested ASD spectrum matches the target")
        if not item.levels and item.error:
            failures[target.id] = (item.attempt_status or "failed", item.error)
            continue
        rows = [level for level in item.levels if level.level_id == native_id]
        if len(rows) != 1:
            failures[written] = (
                "identity_unresolved" if rows else "not_found",
                f"{item.symbol} ASD level ID {native_id!r} did not match exactly one row",
            )
            continue
        reference = _bound_reference(item)
        if reference is None:
            failures[written] = (
                "identity_unresolved",
                "no definite same-spectrum ground and principal limit",
            )
            continue
        level = rows[0]
        if not _absolute_bound_level(level, reference[1]):
            failures[written] = (
                "identity_unresolved",
                f"{item.symbol} ASD level ID {native_id!r} is not a definite bound level",
            )
            continue
        record = _level_record(level, target.id, _level_context(item, citation, reference))
        record["candidate_scope"] = "reference_only"
        record["review_scope"] = ["electronic_state_assignment", "excitation_energy_eV"]
        record["source_declaration"]["assigned_state"] = target.id
        out.append(record)
    return out, failures


def records(found: list[Levels], citation: str) -> list[dict]:
    """Ground-state summaries plus intact acquisition evidence.

    Original levels are not assigned to invented excited-state identities or
    promoted to existence evidence. A withheld summary has no numeric value.
    """
    out = []
    for item in found:
        records_for_atom = [
            {
                "species": item.symbol,
                "property": name,
                "value": value,
                "unit": "eV",
                "phase": "gas",
                "status": "imported",
                "qualifier": (
                    "returned-level term summary; "
                    "E1 parity/J constraints do not establish a lifetime"
                ),
                "source": {"citation": citation, "query_url": item.query_url},
            }
            for field, name in PROPERTY.items()
            if (value := getattr(item, field)) is not None
        ]
        if not records_for_atom and item.raw_response:
            records_for_atom.append(
                {
                    "species": item.symbol,
                    "property": "lowest_excitation_energy_eV",
                    "value": None,
                    "unit": "eV",
                    "phase": "gas",
                    "status": "imported",
                    "qualifier": item.error or "absolute threshold is unresolved",
                    "source": {"citation": citation, "query_url": item.query_url},
                }
            )
        if records_for_atom:
            records_for_atom[0]["source_levels"] = [_source_level(level) for level in item.levels]
            records_for_atom[0]["source_response"] = {
                "text": item.raw_response,
                "sha256": hashlib.sha256(item.raw_response.encode("utf-8")).hexdigest(),
            }
            records_for_atom[0]["review_notes"] = list(item.notes)
        out.extend(records_for_atom)
    return out


def _ground_assignments(found: list[Levels], requests: tuple[DataRequest, ...], citation: str):
    wanted = {
        state.id
        for req in requests
        if req.quantity == "electronic_state_assignment"
        if (state := parse_state_id(req.target)) is not None
    }
    for item in found:
        element, charge = _spectrum(item.symbol)
        if requests and state_id({element: 1}, charge) not in wanted:
            continue
        reference = _bound_reference(item)
        if reference is None:
            continue
        ground, _ = reference
        if not ground.term or not ground.configuration:
            continue
        context = _level_context(item, citation, reference)
        yield {
            "species": item.symbol,
            "phase": "gas",
            "term": ground.term,
            "configuration": ground.configuration,
            "J": str(ground.j),
            "status": "imported",
            "method": "evaluated",
            "review_scope": ["electronic_state_assignment"],
            "source": context["source"],
            "source_declaration": context["source_declaration"],
        }


def validate_level_scope(inputs: dict) -> None:
    if "resolved_below" in inputs and "assign" in inputs:
        raise ValueError("ASD assign and resolved_below are mutually exclusive")
    if "resolved_below" in inputs:
        maximum = inputs["resolved_below"]
        if (
            isinstance(maximum, bool)
            or not isinstance(maximum, int | float)
            or not math.isfinite(maximum)
            or maximum <= 0
        ):
            raise ValueError("ASD resolved_below must be finite and positive")
    if "assign" in inputs:
        level_assignments(inputs["assign"])


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    symbols, data = targets.atomic_inputs("asd", inputs, requests)
    citation = inputs.get("citation", "NIST Atomic Spectra Database, energy levels")
    data.source = {"provider": "nist_asd", "source_type": "nist_asd", "citation": citation}
    maximum = inputs.get("resolved_below")
    assignments = level_assignments(inputs["assign"]) if "assign" in inputs else {}
    found_levels = fetch(symbols)
    if assignments:
        data.records, failures = assigned_records(found_levels, assignments, citation)
        data.failures.update(((target, None), issue) for target, issue in failures.items())
        pages = {
            item.symbol: snapshot.raw_input(f"{item.symbol}.tsv", item.raw_response.encode())
            for item in found_levels
            if item.raw_response
        }
        for record in data.records:
            declaration = record["source_declaration"]
            declaration["response_path"] = pages[declaration["spectrum"]][1]["raw_path"]
        data.pages = tuple(pages.values())
        data.targets = [r["species"] for r in data.records] + list(failures)
    else:
        data.records = records(found_levels, citation)
        for item in found_levels:
            if maximum is not None:
                data.records.extend(resolved_records(item, citation, maximum))
            if item.error:
                data.failures[item.symbol, None] = source_issue(item)
    if requests or (not inputs.get("assign") and maximum is None):
        data.records.extend(_ground_assignments(found_levels, requests, citation))
    responses = tuple(item.response for item in found_levels if item.response is not None)
    originals, attempts = http_originals(responses, "nist_asd", data.pages)
    data.pages = (*data.pages, *originals)
    if attempts:
        data.source["acquisition"] = {"http_attempts": attempts}
    return data


INPUT_FIELDS = frozenset(["assign", "citation", "queries", "resolved_below", "species"])
FILE_FIELDS = frozenset(["species"])
