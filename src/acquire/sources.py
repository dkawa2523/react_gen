"""Executable source capabilities, separate from data existence and qualification.

``queryable`` means that the core can assess a request for that quantity.
``raw_only`` quantities can still be acquired and retained as original records;
this label does not classify their scientific quality or usefulness elsewhere.
The access and rights catalog adds documentation, never executable commands.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from types import ModuleType

from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest

DEFAULT_CATALOG = Path(__file__).with_name("source_catalog.yaml")


@dataclass(frozen=True)
class SourceCapabilities:
    quantities: tuple[str, ...]
    bulk: bool = False

    @property
    def queryable(self) -> tuple[str, ...]:
        from reactgen.selection import STATE_QUANTITIES

        return tuple(quantity for quantity in self.quantities if quantity in STATE_QUANTITIES)

    @property
    def raw_only(self) -> tuple[str, ...]:
        return tuple(quantity for quantity in self.quantities if quantity not in self.queryable)


SOURCES = {
    "chemkin": SourceCapabilities(("thermochemical_model",), bulk=True),
    "atoms": SourceCapabilities(
        ("ionization_energy_eV", "electron_affinity_eV", "polarizability_A3"),
    ),
    "asd": SourceCapabilities(
        (
            "electronic_state_assignment",
            "excitation_energy_eV",
            "lowest_excitation_energy_eV",
            "no_lower_e1_candidate_energy_eV",
            "ground_e1_candidate_energy_eV",
        ),
    ),
    "exomol": SourceCapabilities(("excitation_energy_eV",), bulk=True),
    "chemicals": SourceCapabilities(
        (
            "dipole_moment_D",
            "collision_radius_A",
            "well_depth_K",
            "enthalpy_formation_eV",
            "entropy_J_mol_K",
        )
    ),
    "nasa": SourceCapabilities(("thermochemical_model",), bulk=True),
    "cccbdb": SourceCapabilities(("polarizability_A3",)),
    "webbook": SourceCapabilities(
        ("enthalpy_formation_eV", "ionization_energy_eV", "electron_affinity_eV"),
    ),
    "pubchem": SourceCapabilities(("identity", "mass_amu", "structure_identity")),
}


def capabilities(source: str) -> SourceCapabilities | None:
    return SOURCES.get(source)


def record_provider(source: str) -> str:
    """Provenance name declared by an on-demand source's scientific records."""
    return {
        "asd": "nist_asd",
        "webbook": "nist_webbook",
        "atoms": "mendeleev",
        "cccbdb": "nist_cccbdb",
    }.get(source, source)


def load_adapter(source: str) -> ModuleType:
    """Load only the selected executable adapter, never when listing capabilities."""
    if source not in SOURCES:
        raise ValueError(f"no executable source adapter: {source}")
    return import_module(f"acquire.{source}")


def supports(source: str, request: DataRequest, inputs: dict | None = None) -> bool:
    """Whether this adapter can try to obtain the requested source declaration.

    This does not promise a matching entry, required conditions, review, or a
    usable value. File adapters may additionally require a supplied source file
    or a direct download route. Unknown physical names need explicit resolution.
    """
    capability = capabilities(source)
    if capability is None or request.quantity not in capability.quantities:
        return False
    state = parse_state_id(request.target)
    if state is None:
        return source == "pubchem" and request.quantity == "identity"
    if source == "exomol":
        return state.phase == "gas"
    if state.phase != "gas":
        return False
    if source in {"atoms", "asd"}:
        if len(state.composition) != 1 or sum(state.composition.values()) != 1:
            return False
        if source == "asd":
            from acquire.asd import supports_level_request

            return supports_level_request(state, request, inputs)
        return (
            state.charge == 0
            and state.state.kind == "ground"
            and request.definition
            in {
                None,
                "atomic",
            }
        )
    if source in {"nasa", "chemkin"}:
        return state.state.kind == "ground"
    return state.charge == 0 and state.state.kind == "ground"


def read_catalog(path: Path) -> dict:
    """Read source access and provenance without loading quantity evaluation."""
    catalog = yamlio.load(path.read_text(encoding="utf-8"))
    if not isinstance(catalog, dict) or not isinstance(catalog.get("sources"), list):
        raise ValueError("source catalog must contain a sources list")
    if "schema_version" in catalog and (
        type(catalog["schema_version"]) is not int or catalog["schema_version"] != 3
    ):
        raise ValueError("unsupported source catalog schema_version (expected 3)")
    identifiers = set()
    for entry in catalog["sources"]:
        identifier = _catalog_identifier(entry)
        if identifier in identifiers:
            raise ValueError(f"source catalog repeats source_id: {identifier}")
        identifiers.add(identifier)
        if (
            display := {"provides", "queryable", "raw_only", "executable", "record_provider"}
            & entry.keys()
        ):
            raise ValueError(
                f"source catalog {identifier}: adapter capabilities are generated: "
                + ", ".join(sorted(display))
            )
    return catalog


def source_catalog(path: Path) -> dict:
    """Attach current adapter capabilities to the access and rights declarations."""
    catalog = read_catalog(path)
    for entry in catalog["sources"]:
        identifier = entry["source_id"]
        capability = capabilities(identifier)
        if capability is not None:
            entry["provides"] = list(capability.quantities)
            entry["queryable"] = list(capability.queryable)
            entry["raw_only"] = list(capability.raw_only)
            entry["executable"] = True
            if not capability.bulk:
                entry["record_provider"] = record_provider(identifier)
        else:
            entry["executable"] = False
    return catalog


def _catalog_identifier(entry: object) -> str:
    if not isinstance(entry, dict):
        raise ValueError("source catalog entries must be mappings")
    identifier = entry.get("source_id")
    if not isinstance(identifier, str) or not identifier.strip():
        raise ValueError("source catalog entries require a nonempty source_id")
    for name in ("provider", "collection", "release", "file", "format", "format_version"):
        value = entry.get(name)
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError(f"source catalog {identifier}: {name} must be nonempty text")
    return identifier


def lookup_sources(catalog: dict, target: str, quantity: str) -> dict:
    """Inspect run lookup capabilities without contacting sources or selecting evidence."""
    from reactgen.selection import STATE_QUANTITIES

    state = parse_state_id(target)
    if state is None:
        raise ValueError(f"expected a state ID for the lookup: {target}")
    if quantity not in STATE_QUANTITIES:
        raise ValueError(f"expected a state quantity for the lookup: {quantity}")
    request = DataRequest(state.id, quantity)
    return {
        "request": request.document(),
        "sources": [
            entry
            for entry in catalog["sources"]
            if (adapter := capabilities(entry["source_id"])) is not None
            and not adapter.bulk
            and supports(entry["source_id"], request)
        ],
    }
