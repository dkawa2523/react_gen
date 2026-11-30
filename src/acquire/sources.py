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
        from reactgen.quantities import REACTION_QUANTITIES, STATE_QUANTITIES

        supported = STATE_QUANTITIES | REACTION_QUANTITIES
        return tuple(quantity for quantity in self.quantities if quantity in supported)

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


def load_adapter(source: str) -> ModuleType:
    """Load only the selected executable adapter, never when listing capabilities."""
    if source not in SOURCES:
        raise ValueError(f"no executable source adapter: {source}")
    return import_module(f"acquire.{source}")


def supports(source: str, request: DataRequest) -> bool:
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
            return state.charge >= 0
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


def source_catalog(path: Path) -> dict:
    """Read access/rights declarations and attach the authoritative adapter capabilities."""
    catalog = yamlio.load(path.read_text(encoding="utf-8"))
    if not isinstance(catalog, dict) or not isinstance(catalog.get("sources"), list):
        raise ValueError("source catalog must contain a sources list")
    identifiers = set()
    for entry in catalog["sources"]:
        identifier = catalog_identifier(entry)
        if identifier in identifiers:
            raise ValueError(f"source catalog repeats source_id: {identifier}")
        identifiers.add(identifier)
        capability = capabilities(identifier)
        if capability is not None:
            if "provides" in entry and set(entry["provides"]) != set(capability.quantities):
                raise ValueError(
                    f"source catalog {identifier}: provides duplicates adapter capabilities"
                )
            entry["provides"] = list(capability.quantities)
            entry["queryable"] = list(capability.queryable)
            entry["raw_only"] = list(capability.raw_only)
            entry["executable"] = True
        else:
            entry["executable"] = False
    return catalog


def catalog_identifier(entry: object) -> str:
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
