"""Executable source capabilities, separate from data existence and qualification.

``queryable`` means that the core can assess a request for that quantity.
``raw_only`` quantities can still be acquired and retained as original records;
this label does not classify their scientific quality or usefulness elsewhere.
The access and rights catalog adds documentation, never executable commands.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest, normalize_quantity


@dataclass(frozen=True)
class SourceCapabilities:
    quantities: tuple[str, ...]
    aliases: tuple[str, ...] = ()
    catalog_id: str | None = None

    @property
    def queryable(self) -> tuple[str, ...]:
        from reactgen.quantities import REACTION_QUANTITIES, STATE_QUANTITIES

        supported = STATE_QUANTITIES | REACTION_QUANTITIES
        return tuple(quantity for quantity in self.quantities if quantity in supported)

    @property
    def raw_only(self) -> tuple[str, ...]:
        return tuple(quantity for quantity in self.quantities if quantity not in self.queryable)


SOURCES = {
    "lxcat": SourceCapabilities(("cross_section", "threshold_eV")),
    "collisiondb": SourceCapabilities(
        ("cross_section", "threshold_eV"), ("iaea_collisiondb",), "iaea_collisiondb"
    ),
    "umist": SourceCapabilities(("rate_coefficient",)),
    "chemkin": SourceCapabilities(("thermochemical_model",)),
    "atoms": SourceCapabilities(
        ("ionization_energy_eV", "electron_affinity_eV", "polarizability_A3"),
        ("mendeleev",),
        "mendeleev",
    ),
    "asd": SourceCapabilities(
        (
            "excitation_energy_eV",
            "lowest_excitation_energy_eV",
            "no_lower_e1_candidate_energy_eV",
            "ground_e1_candidate_energy_eV",
        ),
        ("nist_asd",),
        "nist_asd",
    ),
    "exomol": SourceCapabilities(("excitation_energy_eV",)),
    "molecular": SourceCapabilities(("dipole_moment_D", "collision_radius_A", "well_depth_K")),
    "thermo": SourceCapabilities(("enthalpy_formation_eV", "entropy_J_mol_K")),
    "idealgas": SourceCapabilities(("enthalpy_eV",), ("ideal_gas", "pyromat"), "pyromat"),
    "vibration": SourceCapabilities(
        ("effective_vibrational_quantum", "vibrational_quantum_eV"),
        ("internal_vibration",),
        "internal_vibration",
    ),
    "nasa": SourceCapabilities(("thermochemical_model",), ("cantera",), "cantera"),
    "cccbdb": SourceCapabilities(("polarizability_A3",), ("nist_cccbdb",), "nist_cccbdb"),
    "additivity": SourceCapabilities(
        ("polarizability_A3",), ("internal_additivity",), "internal_additivity"
    ),
    "webbook": SourceCapabilities(
        ("enthalpy_formation_eV", "ionization_energy_eV", "electron_affinity_eV"),
        ("nist_webbook",),
        "nist_webbook",
    ),
    "pubchem": SourceCapabilities(("identity", "mass_amu", "structure_identity")),
}
SOURCES["chemicals"] = SourceCapabilities(
    (*SOURCES["molecular"].quantities, *SOURCES["thermo"].quantities)
)
ALIASES = {alias: name for name, item in SOURCES.items() for alias in (name, *item.aliases)}
CAPABILITIES = {name: item.quantities for name, item in SOURCES.items()}
BULK_SOURCES = frozenset({"lxcat", "collisiondb", "umist", "chemkin", "exomol"})


def canonical_source(source: str) -> str:
    """Accept known adapter aliases without rewriting recorded source declarations."""
    return ALIASES.get(source.casefold(), source)


def capabilities(source: str) -> SourceCapabilities | None:
    return SOURCES.get(canonical_source(source))


def supports(source: str, request: DataRequest) -> bool:
    """Whether this adapter can try to obtain the requested source declaration.

    This does not promise a matching entry, required conditions, review, or a
    usable value. File adapters may additionally require a supplied source file
    or a direct download route. Unknown physical names need explicit resolution.
    """
    capability = capabilities(source)
    if capability is None or normalize_quantity(request.quantity) not in capability.quantities:
        return False
    adapter = canonical_source(source)
    state = parse_state_id(request.target)
    if adapter in {"lxcat", "collisiondb", "umist"}:
        return state is None and request.related_state is None
    if state is None:
        return adapter == "pubchem" and request.quantity == "identity"
    if adapter == "exomol":
        return state.phase == "gas"
    if state.phase != "gas":
        return False
    if adapter in {"atoms", "asd"}:
        if len(state.composition) != 1 or sum(state.composition.values()) != 1:
            return False
        if adapter == "asd":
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
    if adapter in {"nasa", "chemkin"}:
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
