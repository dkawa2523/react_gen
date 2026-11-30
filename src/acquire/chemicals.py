"""Import selected transport and thermodynamic properties from ``chemicals``.

One lookup identifies the requested neutral gas ground state. Transport tables
and standard thermochemical tables retain their distinct quantities, units and
references; obtaining either does not establish existence or reaction kinetics.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

from acquire import targets
from acquire.results import Acquired, canonical, source_issue
from acquire.targets import chemical_identity, ground_problem
from reactgen.data_requests import DataRequest
from reactgen.naming import parse_formula

TRANSPORT_QUANTITIES = frozenset({"dipole_moment_D", "collision_radius_A", "well_depth_K"})
THERMODYNAMIC_QUANTITIES = frozenset({"enthalpy_formation_eV", "entropy_J_mol_K"})
QUANTITIES = TRANSPORT_QUANTITIES | THERMODYNAMIC_QUANTITIES
JOULE_PER_EV = 96485.33212  # J/mol per eV/molecule


@dataclass(frozen=True)
class Chemical:
    species: str
    cas: str | None = None
    formula: str | None = None
    dipole_D: float | None = None
    collision_radius_A: float | None = None
    well_depth_K: float | None = None
    enthalpy_eV: float | None = None
    entropy_J_mol_K: float | None = None
    enthalpy_method: str | None = None
    entropy_method: str | None = None
    package_version: str | None = None
    identity: dict = field(default_factory=dict)
    error: str | None = None
    attempt_status: str | None = None

    @property
    def known(self) -> bool:
        return any(
            value is not None
            for value in (
                self.dipole_D,
                self.collision_radius_A,
                self.well_depth_K,
                self.enthalpy_eV,
                self.entropy_J_mol_K,
            )
        )


def available() -> bool:
    try:
        import chemicals  # noqa: F401
    except ModuleNotFoundError as error:
        if error.name != "chemicals":
            raise
        return False
    return True


def fetch(
    names: list[str],
    composition: dict[str, dict[str, int]] | None = None,
    *,
    quantities: frozenset[str] = QUANTITIES,
) -> list[Chemical]:
    """Identify once and query only the tables needed by the selected quantities."""
    if quantities - QUANTITIES:
        raise ValueError("unknown chemicals quantity")
    if not available():
        return [
            Chemical(name, error="chemicals is not installed", attempt_status="failed")
            for name in names
        ]
    return [_one(name, (composition or {}).get(name), quantities) for name in names]


def _one(name: str, wanted: dict[str, int] | None, quantities: frozenset[str]) -> Chemical:
    if problem := ground_problem(name):
        return Chemical(name, error=problem, attempt_status="not_supported")
    import chemicals
    from chemicals.identifiers import CAS_from_any, search_chemical

    try:
        cas = CAS_from_any(name)
        metadata = search_chemical(cas)
    except Exception as error:  # the upstream name search also raises bare Exception
        if type(error) is not Exception and not isinstance(error, ValueError | LookupError):
            raise
        return Chemical(name, error=f"{type(error).__name__}: {error}", attempt_status="not_found")
    formula = metadata.formula
    target = wanted or parse_formula(name)
    if target and parse_formula(formula) != target:
        return Chemical(
            name,
            cas,
            formula,
            error=f"resolves to {formula}, a different compound",
            attempt_status="identity_unresolved",
        )
    return Chemical(
        name,
        cas,
        formula,
        **_transport_values(cas, quantities),
        **_thermodynamic_values(cas, quantities),
        package_version=chemicals.__version__,
        identity=chemical_identity(metadata, cas),
    )


def _number(value) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError("chemicals source property must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("chemicals source property must be a finite number")
    return number


def _transport_values(cas: str, quantities: frozenset[str]) -> dict:
    if not quantities.intersection(TRANSPORT_QUANTITIES):
        return {}
    from chemicals import dipole, lennard_jones

    result: dict = {}
    if "dipole_moment_D" in quantities:
        result["dipole_D"] = _number(dipole.dipole_moment(CASRN=cas))
    if "collision_radius_A" in quantities:
        diameter = _number(lennard_jones.molecular_diameter(CASRN=cas))
        # Source sigma is a collision diameter; the model's radius is sigma / 2.
        result["collision_radius_A"] = None if diameter is None else round(diameter * 0.5, 4)
    if "well_depth_K" in quantities:
        result["well_depth_K"] = _number(lennard_jones.Stockmayer(CASRN=cas))
    return result


def _thermodynamic_values(cas: str, quantities: frozenset[str]) -> dict:
    if not quantities.intersection(THERMODYNAMIC_QUANTITIES):
        return {}
    from chemicals import Hfg, Hfg_methods, S0g, S0g_methods

    result: dict = {}
    if "enthalpy_formation_eV" in quantities:
        methods = Hfg_methods(cas)
        method = methods[0] if methods else None
        value = _number(Hfg(cas, method=method)) if method is not None else None
        result.update(
            enthalpy_method=method, enthalpy_eV=None if value is None else value / JOULE_PER_EV
        )
    if "entropy_J_mol_K" in quantities:
        methods = S0g_methods(cas)
        method = methods[0] if methods else None
        result.update(
            entropy_method=method,
            entropy_J_mol_K=_number(S0g(cas, method=method)) if method is not None else None,
        )
    return result


def records(found: list[Chemical], citation: str) -> list[dict]:
    fields = (
        ("dipole_D", "dipole_moment_D", "D"),
        ("collision_radius_A", "collision_radius_A", "A"),
        ("well_depth_K", "well_depth_K", "K"),
        ("enthalpy_eV", "enthalpy_formation_eV", "eV"),
        ("entropy_J_mol_K", "entropy_J_mol_K", "J/mol/K"),
    )
    return [
        _record(item, quantity, value, unit, citation)
        for item in found
        for attribute, quantity, unit in fields
        if (value := getattr(item, attribute)) is not None
    ]


def _record(item: Chemical, name: str, value: float, unit: str, citation: str) -> dict:
    method = {
        "enthalpy_formation_eV": item.enthalpy_method,
        "entropy_J_mol_K": item.entropy_method,
    }.get(name)
    source = {
        "provider": "chemicals",
        "source_type": "thermo" if name in THERMODYNAMIC_QUANTITIES else "molecular",
        "release": item.package_version,
        "record_id": f"{item.cas}:{name}",
        "citation": f"{citation}, CAS {item.cas}" + (f", table {method}" if method else ""),
    }
    if method is not None:
        source["collection"] = method
    record = {
        "species": item.species,
        "property": name,
        "value": value,
        "unit": unit,
        "phase": "gas",
        "source_species": item.formula,
        "source_identity": item.identity,
        "source": source,
    }
    if name == "enthalpy_formation_eV":
        # These tables state 298.15 K. Other reference conditions remain unknown:
        # https://atct.anl.gov/Thermochemical%20Data/version%201.112/
        # https://chemicals.readthedocs.io/chemicals.heat_capacity.html
        record["formation_reference"] = {
            "temperature_K": 298.15 if method in {"ATCT_G", "CRC"} else None,
            "basis": "standard_elements",
        }
    return record


def _lookup_targets(
    requested: list[targets.GroundRequest], requests: tuple[DataRequest, ...]
) -> tuple[dict[str, Chemical], dict[str, frozenset[str]]]:
    fields: dict[str, frozenset[str]] = {}
    for quantity_request in requests:
        target = canonical(quantity_request.target)
        fields[target] = fields.get(target, frozenset()) | {quantity_request.quantity}
    compositions: dict[str, dict[str, int]] = {}
    queries: dict[str, frozenset[str]] = {}
    for request in requested:
        target = canonical(request.target.id)
        selected = fields.get(target, frozenset()) if requests else QUANTITIES
        if not selected:
            continue
        fields[target] = selected
        if (
            request.query in compositions
            and compositions[request.query] != request.target.composition
        ):
            raise ValueError("the same source query is assigned to different compositions")
        compositions[request.query] = request.target.composition
        queries[request.query] = queries.get(request.query, frozenset()) | selected
    groups: dict[frozenset[str], list[str]] = {}
    for query, quantities in queries.items():
        groups.setdefault(quantities, []).append(query)
    by_query: dict[str, Chemical] = {}
    for quantities, names in groups.items():
        by_query.update(
            (item.species, item) for item in fetch(names, compositions, quantities=quantities)
        )
    return by_query, fields


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    citation = inputs.get("citation", "chemicals package, bundled property tables")
    data = Acquired(source={"provider": "chemicals", "citation": citation})
    requested = targets.ground_inputs(inputs, requests, data)
    by_query, fields = _lookup_targets(requested, requests)
    for request in requested:
        selected = fields.get(canonical(request.target.id), frozenset())
        if not selected:
            continue
        item = by_query[request.query]
        if item.error:
            data.failures[request.target.id, None] = source_issue(item)
        declarations = [
            record for record in records([item], citation) if record["property"] in selected
        ]
        data.add(targets.records_for(request, declarations), request.target.id)
    return data


INPUT_FIELDS = frozenset({"citation", "queries", "species"})
FILE_FIELDS = frozenset({"species"})
