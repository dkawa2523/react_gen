"""Import gas-phase NASA7 fits from an explicitly supplied YAML original.

Composition and charge narrow the match; competing structural identities are
not selected by file order. This adapter does not establish state existence or
derive excited-state thermodynamic populations. Reference pressure belongs to
the original compilation. It must be declared in the input or supplied
explicitly; no software default or filename establishes a standard state.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from acquire import targets
from acquire.results import Acquired, read_thermochemistry_input, source_issue
from acquire.targets import source_structure
from reactgen import yamlio
from reactgen.chemistry import candidate_state, declared_state_target, parse_state_id, state_id
from reactgen.data_requests import DataRequest
from reactgen.model import StateCandidate
from reactgen.structure import StructureUnavailable, bind_structure

# The NASA YAML composition convention uses E for electrons.
ELECTRON_ELEMENT = "E"


class _SourceIdentityConflict(ValueError):
    """Well-formed source identity declarations disagree with one another."""


@dataclass(frozen=True)
class Polynomial:
    """One species' thermodynamic fit, or why there is none."""

    species: str
    model: str | None = None
    temperature_ranges: list[float] = field(default_factory=list)
    coefficients: list[list[float]] = field(default_factory=list)
    listed_as: str | None = None
    origin: str | None = None
    error: str | None = None
    phase: str = "gas"
    standard_pressure_Pa: float | None = None
    structure: str | None = None
    source_declaration: dict[str, Any] = field(default_factory=dict)
    attempt_status: str | None = None

    @property
    def known(self) -> bool:
        return self.nasa7 != (None, None)

    @property
    def nasa7(self) -> tuple[tuple[float, ...] | None, tuple[float, ...] | None]:
        """The low and high seven-term rows, or a pair of None for anything else."""

        rows = [tuple(row) for row in self.coefficients]
        if (
            self.model != "NASA7"
            or len(rows) not in {1, 2}
            or any(len(row) != 7 for row in rows)
            or len(self.temperature_ranges) != len(rows) + 1
        ):
            return None, None
        if any(not math.isfinite(value) for row in rows for value in row) or any(
            not math.isfinite(value) or value <= 0 for value in self.temperature_ranges
        ):
            return None, None
        if any(
            left >= right
            for left, right in zip(
                self.temperature_ranges, self.temperature_ranges[1:], strict=False
            )
        ):
            return None, None
        return (rows[0], rows[-1])

    @property
    def unusable(self) -> str | None:
        """Why a matched species still yields nothing, for the run to report."""

        if self.error or self.known:
            return None
        return f"{self.model or 'no'} fit, which the registry's NASA7 field cannot hold"


def catalog(
    document: dict, *, standard_pressure_Pa: float | None = None, source_phase: str | None = None
) -> dict[tuple[tuple[tuple[str, int], ...], int], list[dict[str, Any]]]:
    """Keep source identities and their explicitly declared thermodynamic scope."""

    found: dict[tuple[tuple[tuple[str, int], ...], int], list[dict[str, Any]]] = {}
    source_phase = _source_phase(document.get("phase", source_phase or "unknown"))
    declared = document.get("reference-pressure")
    if declared is not None:
        document_pressure = _reference_pressure(declared)
        if document_pressure is None:
            raise ValueError("NASA YAML reference-pressure must be a positive pressure")
        if standard_pressure_Pa is not None and standard_pressure_Pa != document_pressure:
            raise ValueError("source standard pressure contradicts the NASA YAML declaration")
        standard_pressure_Pa = document_pressure
    for entry in document.get("species") or []:
        if not isinstance(entry, dict):
            raise ValueError("NASA YAML species must be mappings")
        if not entry.get("thermo"):
            continue
        if not isinstance(entry["thermo"], dict):
            raise ValueError("NASA YAML thermo must be a mapping")
        key = _key(entry.get("composition") or {})
        if key is None:
            raise ValueError(f"unsupported NASA source composition for {entry.get('name')!r}")
        found.setdefault(key, []).append(
            {
                **entry,
                "source_reference_pressure_Pa": standard_pressure_Pa,
                "source_phase": entry.get("phase", source_phase),
            }
        )
    return found


def _key(composition: dict) -> tuple[tuple[tuple[str, int], ...], int] | None:
    try:
        if (
            not isinstance(composition, dict)
            or not composition
            or any(
                isinstance(v, bool) or not math.isfinite(float(v)) or float(v) != int(v)
                for v in composition.values()
            )
        ):
            return None
        counts = {str(k): int(v) for k, v in composition.items()}
    except (TypeError, ValueError):  # a fractional composition is not a species here
        return None
    charge = -counts.pop(ELECTRON_ELEMENT, 0)
    if any(value <= 0 for value in counts.values()):
        return None
    return tuple(sorted(counts.items())), charge


def _one(item: dict, listed: dict) -> Polynomial:
    name = str(item.get("id"))
    candidate = declared_state_target(name, item, default_phase="gas")
    phase = candidate.phase if candidate is not None else item.get("phase", "gas")
    if phase != "gas":
        return Polynomial(
            name, error="this adapter supplies gas-phase fits only", attempt_status="not_supported"
        )
    kind = (
        candidate.state.kind
        if candidate is not None
        else str((item.get("state") or {}).get("kind", "ground"))
    )
    if kind not in ("ground", "ion"):
        return Polynomial(
            name,
            error=f"{kind} state; its thermodynamic populations need independent evidence",
            attempt_status="not_supported",
        )
    composition, charge = _target_key(item, candidate)
    key = (tuple(sorted(composition.items())), charge)
    entries = listed.get(key, [])
    if not entries:
        return Polynomial(
            name, error="no source fit for this composition and charge", attempt_status="not_found"
        )
    structure = candidate.structure if candidate is not None else item.get("structure")
    source_species = item.get("query")
    if source_species is not None and (
        not isinstance(source_species, str) or not source_species.strip()
    ):
        raise ValueError("NASA query must be nonempty text")
    if source_species:
        entries = [entry for entry in entries if entry.get("name") == source_species]
    if not entries:
        return Polynomial(name, error="no source species matches query", attempt_status="not_found")
    target = candidate or candidate_state(
        composition, charge, kind, phase=phase, structure=structure
    )
    offers = [_source_fit(entry, target, composition, charge) for entry in entries]
    matching = [offer for offer in offers if offer.error is None]
    if not matching:
        status = next(
            status
            for status in ("failed", "identity_unresolved", "not_supported")
            if any(offer.attempt_status == status for offer in offers)
        )
        return Polynomial(
            name,
            error="; ".join(sorted({offer.error for offer in offers if offer.error})),
            attempt_status=status,
        )
    if len(matching) != 1:
        return Polynomial(
            name,
            error="ambiguous structural identity; specify query",
            structure=structure,
            attempt_status="identity_unresolved",
        )
    acquisition: dict[str, Any] = {"request": {"target": name, "query": source_species}}
    issues = [offer.source_declaration for offer in offers if offer.attempt_status == "failed"]
    if issues:
        acquisition["source_identity_issues"] = issues
    return replace(
        matching[0],
        source_declaration=matching[0].source_declaration | {"acquisition": acquisition},
    )


def _source_target(entry: dict, composition: dict[str, int], charge: int) -> StateCandidate:
    """Interpret the original identity before relating its fit to a request.

    A recognised formula/state name and separately stated identity fields are
    independent assertions and must agree. Opaque native names retain their
    existing source-scoped role; an explicit state describes that native
    species, never a replacement state borrowed from the requested target.
    """
    name = entry.get("name")
    if not isinstance(name, str) or not name.strip():
        raise ValueError("NASA source name must be nonempty text")
    phase = _source_phase(entry.get("source_phase", "unknown"))
    stated_charge = entry.get("charge")
    if stated_charge is not None and type(stated_charge) is not int:
        raise ValueError("NASA source charge must be an integer")
    if stated_charge is not None and stated_charge != charge:
        raise _SourceIdentityConflict("NASA source charge contradicts its electron composition")
    declaration: dict[str, Any] = {"composition": composition, "charge": charge}
    if phase != "unknown" or ";phase=" not in name:
        declaration["phase"] = phase
    state = _source_state_fields(entry.get("state", {}))
    declaration["state"] = state
    named = parse_state_id(name)
    if named is None:
        if "@" in name:
            raise ValueError("NASA source name contains an invalid physical state ID")
        name = state_id(
            composition,
            charge,
            state.get("kind", "ground"),
            state.get("label", ""),
            scope=state.get("scope"),
            lifetime_class=state.get("lifetime_class", "unspecified"),
            phase=phase,
        )
    try:
        source = declared_state_target(name, declaration, default_phase=phase)
    except ValueError as error:
        raise _SourceIdentityConflict(str(error)) from error
    if source is None:
        raise ValueError("NASA source state is not identified by its declaration")
    explicit = entry.get("structure")
    if explicit is not None and (not isinstance(explicit, str) or not explicit.strip()):
        raise ValueError("NASA source structure must be nonempty text")
    return source


def _source_state_fields(value: object) -> dict:
    state = yamlio.mapping(value, "NASA source state", {"kind", "label", "scope", "lifetime_class"})
    if any(not isinstance(value, str) for value in state.values()):
        raise ValueError("NASA source state fields must be text")
    if not state.get("kind", "ground") or state.get("scope", "term") not in {
        "level",
        "term",
        "group",
        "hypothesis",
    }:
        raise ValueError("NASA source state needs a kind and a valid internal-state scope")
    return state


def _source_phase(value: object) -> str:
    if not isinstance(value, str) or value not in {"gas", "liquid", "solid", "unknown"}:
        raise ValueError("NASA source phase must be gas, liquid, solid or unknown")
    return value


def _source_structured_target(source: StateCandidate, explicit: str | None) -> StateCandidate:
    checked: str | None
    if explicit is not None:
        checked = _checked_structure(source, explicit)
        if source.structure is not None and checked != _checked_structure(source, source.structure):
            raise _SourceIdentityConflict(
                "NASA source structure contradicts its named physical target"
            )
    else:
        checked = _checked_structure(source, source.structure) if source.structure else None
    return candidate_state(
        source.composition,
        source.charge,
        source.state.kind,
        label=source.state.label,
        scope=source.state.scope,
        lifetime_class=source.state.lifetime_class,
        identity_scope=source.identity_scope,
        phase=source.phase,
        structure=checked,
    )


def _checked_structure(source: StateCandidate, structure: str) -> str:
    if structure.startswith(("smiles:", "SMILES=")):
        return bind_structure(source, structure[7:]).structure or structure
    return structure


def _source_structure(entry: dict, source: StateCandidate, target: StateCandidate) -> str | None:
    identity: dict[str, Any] = {"composition": source.composition, "name": entry["name"]}
    if source.structure is not None:
        identity["name"] = source.structure
        if source.structure.startswith(("smiles:", "SMILES=")):
            identity["smiles"] = source.structure[7:]
        elif source.structure.startswith("InChI="):
            identity["inChI"] = source.structure
    matched = source_structure(identity, target)
    # Even a one-atom or two-atom original can explicitly distinguish nuclei
    # or native identities. A source declaration must survive that shortcut.
    return source.structure or matched


def _known_structure_mismatch(source: StateCandidate, target: StateCandidate) -> bool:
    return bool(
        source.structure
        and target.structure
        and source.structure.startswith("smiles:")
        and target.structure.startswith(("smiles:", "SMILES="))
        and source.structure != _checked_structure(target, target.structure)
    )


def _source_fit(
    entry: dict, target: StateCandidate, composition: dict[str, int], charge: int
) -> Polynomial:
    try:
        source = _source_target(entry, composition, charge)
        if source.phase != "gas":
            return Polynomial(
                target.id,
                error="identify a gas-phase source fit before assigning it to this target",
                attempt_status="identity_unresolved"
                if source.phase == "unknown"
                else "not_supported",
            )
        if source.state != target.state:
            return Polynomial(
                target.id,
                error=f"source state {source.id} differs from the requested internal state",
                attempt_status="not_supported",
            )
        source = _source_structured_target(source, entry.get("structure"))
        different_graph = _known_structure_mismatch(source, target)
    except _SourceIdentityConflict as error:
        return Polynomial(
            target.id,
            error=str(error),
            attempt_status="failed",
            source_declaration={"source_entry": entry, "reason": str(error)},
        )
    except StructureUnavailable as error:
        return Polynomial(target.id, error=str(error), attempt_status="identity_unresolved")
    if different_graph:
        return Polynomial(
            target.id,
            error="source structure or nuclides differ from the requested physical target",
            attempt_status="not_supported",
        )
    try:
        structure = _source_structure(entry, source, target)
    except ValueError as error:
        return Polynomial(target.id, error=str(error), attempt_status="identity_unresolved")
    thermo = entry["thermo"]
    declared_pressure = thermo.get("reference-pressure")
    if declared_pressure is not None and _reference_pressure(declared_pressure) is None:
        raise ValueError("NASA thermo reference-pressure must be a positive pressure")
    compilation_pressure = entry.get("source_reference_pressure_Pa")
    pressure = declared_pressure if declared_pressure is not None else compilation_pressure
    return Polynomial(
        species=state_id(
            composition,
            charge,
            target.state.kind,
            target.state.label,
            scope=target.state.scope,
            lifetime_class=target.state.lifetime_class,
            identity_scope=target.identity_scope,
            phase=source.phase,
            structure=structure,
        ),
        model=str(thermo.get("model")),
        temperature_ranges=[float(t) for t in thermo.get("temperature-ranges") or []],
        coefficients=[[float(c) for c in row] for row in thermo.get("data") or []],
        listed_as=str(entry.get("name")),
        origin="explicit NASA YAML original",
        standard_pressure_Pa=_reference_pressure(pressure),
        structure=structure,
        source_declaration={
            "source_entry": entry,
            "declared_reference_pressure": declared_pressure,
            "compilation_reference_pressure": compilation_pressure,
            "reference_pressure_source": (
                "explicit YAML declaration"
                if declared_pressure is not None
                else "explicit source standard pressure"
                if compilation_pressure is not None
                else "not declared"
            ),
        },
    )


def _target_key(item: dict, candidate) -> tuple[dict[str, int], int]:
    composition = item.get("composition")
    if composition is None:
        composition = candidate.composition if candidate is not None else {}
    charge = item.get("charge", candidate.charge if candidate is not None else 0)
    if not isinstance(composition, dict) or any(
        not isinstance(element, str) or type(count) is not int or count <= 0
        for element, count in composition.items()
    ):
        raise ValueError("NASA target composition must contain positive integer atom counts")
    if type(charge) is not int:
        raise ValueError("NASA target charge must be an integer")
    return composition, charge


def records(found: list[Polynomial], citation: str) -> list[dict]:
    """Thermo records for `rgen ingest`, one per species with a usable fit.

    The registry holds a NASA 7-coefficient polynomial with a low and a high
    range, so that is what is emitted. A bundled fit with one range fills both
    from it, which is what a single-range fit means. NASA9 is left alone rather
    than truncated to seven terms -- the two forms are different functions, and
    silently dropping the T^-2 and T^-1 terms would move Cp near 300 K.
    """

    out = []
    for item in found:
        low, high = item.nasa7
        if low is None or high is None:
            continue
        boundaries = item.temperature_ranges
        out.append(
            {
                "species": item.species,
                "thermo": {
                    "low": list(low),
                    "high": list(high),
                    "t_min": boundaries[0],
                    "t_mid": boundaries[1] if len(boundaries) > 2 else boundaries[-1],
                    "t_max": boundaries[-1],
                    "source": f"{citation}, listed as {item.listed_as} in {item.origin}",
                    "phase": item.phase,
                    "standard_pressure_Pa": item.standard_pressure_Pa,
                },
                "phase": item.phase,
                "structure": item.structure,
                "source_species": item.listed_as,
                "source_declaration": item.source_declaration,
            }
        )
    return out


def _reference_pressure(value: object) -> float | None:
    """Read a source pressure in Pa or with an explicit supported unit."""
    if isinstance(value, int | float) and not isinstance(value, bool):
        return float(value) if math.isfinite(value) and value > 0 else None
    written = str(value).split()
    if len(written) != 2:
        return None
    factor = {"Pa": 1.0, "kPa": 1000.0, "bar": 100000.0, "atm": 101325.0}.get(written[1])
    try:
        number = float(written[0])
    except ValueError:
        return None
    converted = number * factor if factor else math.nan
    return converted if math.isfinite(converted) and converted > 0 else None


def acquire(inputs: dict, requests: tuple[DataRequest, ...], _out: Path) -> Acquired:
    items = targets.items(inputs, requests)
    citation = inputs.get("citation", "NASA thermodynamic YAML; cite the compilation")
    data, raw = read_thermochemistry_input("nasa", inputs)
    document = yamlio.load(raw)
    if not isinstance(document, dict) or not isinstance(document.get("species"), list):
        raise ValueError("NASA YAML source must contain a species list")
    pressure = inputs.get("standard_pressure_Pa")
    if pressure is not None:
        pressure = _reference_pressure(pressure)
        if pressure is None:
            raise ValueError("standard_pressure_Pa must be a positive pressure in Pa")
    listed = catalog(
        document, standard_pressure_Pa=pressure, source_phase=inputs.get("source_phase")
    )
    found = [_one(item, listed) for item in items]
    data.targets = [str(item["id"]) for item in items]
    for requested, item in zip(items, found, strict=True):
        data.add(records([item], citation), str(requested["id"]))
        if reason := item.error or item.unusable:
            data.failures[item.species, None] = source_issue(
                item, reason, default="not_supported" if item.unusable else "failed"
            )
    return data


INPUT_FIELDS = frozenset(
    ["citation", "file", "queries", "source_phase", "species", "standard_pressure_Pa"]
)
FILE_FIELDS = frozenset(["file", "species"])
