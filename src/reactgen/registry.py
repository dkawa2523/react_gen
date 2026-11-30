"""Read the local registry into the model.

Layout consumed here::

    registry/species/*.yaml         one species per file
    registry/reactions/<group>/*.yaml   explicitly declared channels per stored pair
    registry/materials/*.yaml       one surface material per file
    registry/assets/**              numerical tables referenced by datasets
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from pathlib import Path

from reactgen import naming, yamlio
from reactgen.chemistry import (
    candidate_state,
    declared_state_target,
    electron_state,
    parse_equation,
    state_id,
)
from reactgen.model import (
    COLLISION_FAMILIES,
    ELECTRON,
    ReactionCandidate,
    ReactionKey,
    StateCandidate,
    Term,
    canonical_family,
    reaction_id,
)
from reactgen.process import reaction_declaration_matches
from reactgen.records import (
    Material,
    MolecularIdentity,
    NumericDataset,
    Property,
    ReactionRecord,
    RegistryReaction,
    RegistryState,
    Species,
    StateRecord,
    bind_dataset_target,
    normalized_dataset,
    normalized_number,
    normalized_reaction_energy_properties,
    normalized_reaction_record,
    normalized_source,
    normalized_state_record,
    review_scope,
    scientific_method,
    source_information,
    validate_numerical_targets,
)
from reactgen.structure import StructureUnavailable, physical_state_key, structure_key
from reactgen.transformations import bind_transformation_states

PairKey = tuple[str, str, str | None]  # family, indexed projectile, optional peer/material
ChannelLocation = tuple[Path, int, ReactionCandidate]


@dataclass
class Registry:
    root: Path
    species: dict[str, Species]
    channels: dict[PairKey, list[RegistryReaction]]
    materials: dict[str, Material]
    species_locations: dict[str, Path] = field(default_factory=dict, repr=False, compare=False)
    channel_locations: dict[str, ChannelLocation] = field(
        default_factory=dict, repr=False, compare=False
    )
    document_hashes: dict[Path, bytes] = field(default_factory=dict, repr=False, compare=False)

    @classmethod
    def load(cls, root: str | Path) -> Registry:
        root = Path(root)
        if not root.is_dir():
            raise FileNotFoundError(f"registry not found: {root}")
        hashes: dict[Path, bytes] = {}
        species, species_locations = _load_species(root / "species", hashes)
        channels, channel_locations = _load_reactions(root / "reactions", root, species, hashes)
        return cls(
            root=root,
            species=species,
            channels=channels,
            materials=_load_materials(root / "materials", hashes),
            species_locations=species_locations,
            channel_locations=channel_locations,
            document_hashes=hashes,
        )


def _load_species(
    directory: Path, hashes: dict[Path, bytes]
) -> tuple[dict[str, Species], dict[str, Path]]:
    out: dict[str, Species] = {}
    locations: dict[str, Path] = {}
    for path in sorted(directory.glob("*.yaml")):
        data = _read(path, hashes)
        composition = data.get("composition") or {}
        if not isinstance(composition, dict) or any(
            isinstance(v, bool) or not isinstance(v, int) or v <= 0 for v in composition.values()
        ):
            raise ValueError(f"{path}: composition must have positive integer atom counts")
        charge = data.get("charge", 0)
        if isinstance(charge, bool) or not isinstance(charge, int):
            raise ValueError(f"{path}: charge must be an integer")
        unsupported = data.keys() - {
            "id",
            "composition",
            "charge",
            "classes",
            "state",
            "phase",
            "structure",
            "molecular_identity",
            "candidate_scope",
            "identity_scope",
            "metadata",
            "records",
        }
        if unsupported:
            raise ValueError(
                f"{path}: unsupported species fields: {', '.join(sorted(unsupported))}"
            )
        species = Species(
            id=data["id"],
            composition=composition,
            charge=charge,
            classes=frozenset(data.get("classes") or []),
            state=_state(data.get("state") or {}),
            phase=str(data.get("phase") or "unknown"),
            structure=data.get("structure"),
            molecular_identity=read_molecular_identity(data.get("molecular_identity")),
            candidate_scope=data.get("candidate_scope", "nominate"),
            identity_scope=data.get("identity_scope", "state"),
        )
        if species.molecular_identity is not None:
            try:
                molecular_identity_state(
                    registry_state_candidate(species),
                    species.molecular_identity,
                    verify_graph=False,
                )
            except ValueError as error:
                raise ValueError(f"{path}: {error}") from error
        species = replace(species, records=_scientific_states(data, species, path))
        if species.id in out:
            raise ValueError(f"{path}: duplicate species id {species.id}")
        out[species.id] = species
        locations[species.id] = path
    out.setdefault(
        "e",
        Species(
            id="e",
            composition={},
            charge=-1,
            classes=frozenset({"electron"}),
            records=(
                StateRecord(
                    id="e",
                    candidate=electron_state(),
                    record_id="physical-constant:electron-mass",
                    properties={
                        "mass_amu": Property(
                            5.4858e-4,
                            "amu",
                            "physical constant",
                            tier="curated",
                            review_scope=("mass_amu",),
                        )
                    },
                    origin="registry",
                ),
            ),
        ),
    )
    return out, locations


def read_molecular_identity(declaration: object) -> MolecularIdentity | None:
    if declaration is None:
        return None
    if not isinstance(declaration, dict) or set(declaration) != {"smiles", "source"}:
        raise ValueError("molecular_identity must contain smiles and source")
    return MolecularIdentity(declaration["smiles"], normalized_source(declaration["source"]))


def molecular_identity_state(
    nominal: StateCandidate, identity: MolecularIdentity, *, verify_graph: bool = True
) -> StateCandidate | None:
    """Apply the cited graph only to its declared phase, charge and level."""
    if not nominal.composition or nominal.structure is not None or nominal.phase == "unknown":
        raise ValueError("molecular_identity requires a structure-free species in a declared phase")
    level = nominal.state
    structure = "smiles:" + identity.smiles
    identifier = state_id(
        nominal.composition,
        nominal.charge,
        level.kind,
        level.label,
        scope=level.scope,
        lifetime_class=level.lifetime_class,
        identity_scope=nominal.identity_scope,
        phase=nominal.phase,
        structure=structure,
    )
    candidate = replace(nominal, id=identifier, structure=structure)
    if verify_graph:
        try:
            structure_key(candidate)
        except StructureUnavailable:
            return None
    return candidate


def _scientific_states(data: dict, species: Species, path: Path) -> tuple[StateRecord, ...]:
    entries = data.get("records") or []
    if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
        raise ValueError(f"{path}: records must be a list of scientific state records")
    nominal = registry_state_candidate(species)
    declarations = []
    for entry in entries:
        candidate = _equivalent_record_target(nominal, entry, species.id)
        if nominal.structure is None and entry.get("structure") is not None:
            scoped = declared_state_target(
                str(entry.get("species") or nominal.id), entry, default_phase=nominal.phase
            )
            if scoped is None or not scoped_registry_state(nominal, scoped):
                raise ValueError(f"{path}: scoped record has a different state target")
            candidate = scoped
        if entry.get("species") not in {None, species.id, nominal.id, candidate.id}:
            raise ValueError(f"{path}: scientific record names a different species")
        for name, expected in (("phase", candidate.phase), ("structure", candidate.structure)):
            if name in entry and entry[name] != expected:
                raise ValueError(f"{path}: scientific record {name} contradicts the target")
        state = entry.get("state") or {}
        if not isinstance(state, dict) or any(
            getattr(candidate.state, name, None) != value for name, value in state.items()
        ):
            raise ValueError(f"{path}: scientific record state contradicts the target")
        record = normalized_state_record(
            entry, candidate, origin="registry", preserved_record_id=True
        )
        if identity := read_molecular_identity(entry.get("molecular_identity")):
            molecular_identity_state(candidate, identity, verify_graph=False)
            record = replace(record, molecular_identity=identity)
        declarations.append(record)
    return tuple(declarations)


def _equivalent_record_target(
    nominal: StateCandidate, entry: dict, species_id: str
) -> StateCandidate:
    """Retain a record's internally consistent target when its explicit graph is identical."""
    written = entry.get("species")
    if nominal.structure is None or written in {None, species_id, nominal.id}:
        return nominal
    offered = declared_state_target(str(written), entry, default_phase=nominal.phase)
    if offered is not None and physical_state_key(offered) == physical_state_key(nominal):
        return offered
    return nominal


def scoped_registry_state(nominal: StateCandidate, offered: StateCandidate) -> bool:
    """A formula entry can hold a reference scoped to an explicit graph.

    Opaque source structure names identify separate hypotheses; merely making
    their records reference-only does not bind them to the formula's target.
    """
    return (
        nominal.structure is None
        and (offered.structure or "").startswith("smiles:")
        and nominal.phase != "unknown"
        and nominal.key[:-1] == offered.key[:-1]
    )


def _state(data: dict) -> RegistryState:
    unsupported = data.keys() - {"kind", "label", "scope", "lifetime_class"}
    if unsupported:
        raise ValueError("unsupported state identity fields: " + ", ".join(sorted(unsupported)))
    return RegistryState(
        kind=data.get("kind", "ground"),
        label=data.get("label", ""),
        scope=data.get("scope"),
        lifetime_class=data.get("lifetime_class", "unspecified"),
    )


def _load_reactions(
    directory: Path, root: Path, species: dict[str, Species], hashes: dict[Path, bytes]
) -> tuple[dict[PairKey, list[RegistryReaction]], dict[str, ChannelLocation]]:
    """Retain every pair's channels with unique IDs across the Registry.

    Repeated IDs are input errors even when their declarations agree: adoption
    must have one unambiguous file and channel to update. Independent sources
    need distinct record IDs. A dataset ID must identify one physical channel;
    conflicts within that target remain numerical evidence for ``data_use``.
    Sorting pairs and channel IDs makes the returned order reproducible; it
    does not assign priority to any source or numerical declaration.
    """
    channels: dict[PairKey, list[RegistryReaction]] = {}
    locations: dict[str, tuple[PairKey, dict, Path, int]] = {}
    resolved: dict[str, ChannelLocation] = {}
    numerical_bindings: list[tuple[str, str]] = []
    scientific_bindings: list[tuple[str, ReactionKey]] = []
    for path in sorted(directory.glob("*/*.yaml")):
        data = _read(path, hashes)
        if unsupported := data.keys() - {"pair", "channels", "metadata"}:
            raise ValueError(
                f"{path}: unsupported reaction fields: {', '.join(sorted(unsupported))}"
            )
        key = _pair_key(data.get("pair"), path)
        family = key[0]
        group = channels.setdefault(key, [])
        for index, entry in enumerate(data.get("channels") or [], start=1):
            channel_id = entry.get("id")
            if not isinstance(channel_id, str) or not channel_id.strip():
                raise ValueError(f"{path}: channel {index} id must be nonempty text")
            if channel_id in locations:
                previous_key, previous_entry, previous_path, previous_index = locations[channel_id]
                content = (
                    "same declaration"
                    if (key, entry) == (previous_key, previous_entry)
                    else "different declarations"
                )
                raise ValueError(
                    f"duplicate channel id {channel_id!r} ({content}): "
                    f"{previous_path} channel {previous_index} and {path} channel {index}; "
                    "independent source records require distinct IDs"
                )
            locations[channel_id] = (key, entry, path, index)
            try:
                channel = _channel(entry, family, key, root)
            except ValueError as error:
                raise ValueError(f"{path}: channel {channel_id!r}: {error}") from error
            target = _bind_channel_datasets(channel, species, path)
            resolved[channel.id] = path, index - 1, target
            numerical_bindings.extend((dataset.id, target.id) for dataset in channel.datasets)
            channel.records = _scientific_reactions(entry, target, species, path)
            scientific_bindings.append((channel.id, target.key))
            scientific_bindings.extend((record.id, target.key) for record in channel.records)
            group.append(channel)
    validate_numerical_targets(numerical_bindings)
    validate_reaction_record_targets(scientific_bindings)
    return (
        {
            key: sorted(group, key=lambda channel: channel.id)
            for key, group in sorted(
                channels.items(), key=lambda item: (item[0][0], item[0][1], item[0][2] or "")
            )
        },
        resolved,
    )


def _pair_key(value: object, path: Path) -> PairKey:
    if not isinstance(value, dict) or value.keys() - {"family", "projectile", "target"}:
        raise ValueError(f"{path}: pair must declare family, projectile and optional target")
    family, projectile, target = (value.get(name) for name in ("family", "projectile", "target"))
    if not isinstance(family, str) or canonical_family(family) not in COLLISION_FAMILIES:
        raise ValueError(f"{path}: pair.family must identify a current collision family")
    family = canonical_family(family)
    if not isinstance(projectile, str) or not projectile.strip():
        raise ValueError(f"{path}: pair.projectile must identify a particle")
    if target is not None and (not isinstance(target, str) or not target.strip()):
        raise ValueError(f"{path}: pair.target must identify a particle or material")
    if family == "surface" and target is None:
        raise ValueError(f"{path}: a surface pair requires its material target")
    return family, projectile, target


def validate_reaction_record_targets(bindings: Iterable[tuple[str, ReactionKey]]) -> None:
    """An independent scientific ID must keep the same full physical channel."""
    targets: dict[str, ReactionKey] = {}
    for identifier, target in bindings:
        if targets.setdefault(identifier, target) != target:
            raise ValueError(
                "scientific reaction record ID is assigned to different physical targets: "
                f"{identifier}"
            )


def _bind_channel_datasets(
    channel: RegistryReaction, species: dict[str, Species], path: Path
) -> ReactionCandidate:
    target = registry_reaction_candidate(channel, species)
    if target is None:
        missing = sorted(
            {term.species for term in (*channel.reactants, *channel.products)} - species.keys()
        )
        raise ValueError(
            f"{path}: channel {channel.id!r} references unregistered species: {', '.join(missing)}"
        )
    bound = []
    for dataset in channel.datasets:
        if not reaction_declaration_matches(dataset.declared_target, target):
            raise ValueError(
                f"{path}: dataset {dataset.id!r} contradicts channel {channel.id!r} physical target"
            )
        try:
            bound.append(bind_dataset_target(dataset, target.id))
        except ValueError as error:
            raise ValueError(f"{path}: channel {channel.id!r}: {error}") from error
    channel.datasets = bound
    return target


def _channel(entry: dict, family: str, key: PairKey, root: Path) -> RegistryReaction:
    unsupported = entry.keys() - {
        "id",
        "type",
        "reactants",
        "products",
        "energy_properties",
        "third_body",
        "data",
        "provenance",
        "source_declaration",
        "status",
        "stabilization",
        "transformation",
        "method",
        "review_scope",
        "candidate_scope",
        "records",
        "notes",
    }
    if unsupported:
        raise ValueError("unsupported channel fields: " + ", ".join(sorted(unsupported)))
    _, projectile, target = key
    reactants = _channel_terms(entry.get("reactants"), "reactants")
    products = _channel_terms(entry.get("products"), "products")
    participants = {term.species for term in reactants}
    if projectile not in participants or (
        family != "surface" and target is not None and target not in participants
    ):
        raise ValueError("channel.reactants contradicts its declared pair")
    source_data = entry.get("provenance") or {}
    provenance, declaration = source_information(entry | {"source": source_data})
    return RegistryReaction(
        id=entry["id"],
        family=family,
        type=entry.get("type", "unspecified"),
        reactants=reactants,
        products=products,
        energy_properties=normalized_reaction_energy_properties(entry | {"source": source_data}),
        third_body=entry.get("third_body"),
        surface=target if family == "surface" else None,
        datasets=_datasets(entry, root),
        source=_source(source_data),
        status=entry.get("status", "draft"),
        stabilization=entry.get("stabilization"),
        transformation=entry.get("transformation", {}),
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(entry, source_data),
        review_scope=review_scope(entry),
        candidate_scope=entry.get("candidate_scope", "nominate"),
    )


def _channel_terms(value: object, side: str) -> list[Term]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"channel.{side} must be a nonempty list of particle terms")
    terms = []
    for item in value:
        if not isinstance(item, dict):
            raise ValueError(f"channel.{side} must contain particle term mappings")
        unsupported = item.keys() - {"species", "n"}
        if unsupported:
            raise ValueError(
                f"unsupported channel.{side} term fields: "
                + ", ".join(sorted(map(str, unsupported)))
            )
        species = item.get("species")
        if not isinstance(species, str) or not species.strip():
            raise ValueError(f"channel.{side} term species must be nonempty text")
        terms.append(Term(species, _stoichiometric_number(item.get("n", 1))))
    return terms


def _stoichiometric_number(value: object) -> float:
    try:
        number = normalized_number(value, "stoichiometric coefficient")
    except OverflowError as error:
        raise ValueError("stoichiometric coefficient must be finite") from error
    if number is None:
        raise ValueError("stoichiometric coefficient must be a number, not null")
    return number


def _datasets(entry: dict, root: Path) -> list[NumericDataset]:
    data = entry.get("data") or {}
    if not isinstance(data, dict) or data.keys() - {"datasets"}:
        raise ValueError("channel.data must contain only independent datasets")
    records = list(data.get("datasets") or [])
    return [
        normalized_dataset(
            record,
            base=root,
            allowed_asset_root=root,
        )
        for record in records
    ]


def _source(data: dict) -> dict[str, str]:
    return {str(key): str(value) for key, value in data.items() if value is not None}


def registry_reaction_candidate(
    record: RegistryReaction, species: dict[str, Species]
) -> ReactionCandidate | None:
    """Map one Registry channel to its complete physical target."""
    mapped = {}
    for term in (*record.reactants, *record.products):
        found = species.get(term.species)
        if found is None:
            return None
        state = registry_state_candidate(found)
        mapped[term.species] = state.id
    candidate = ReactionCandidate(
        id="",
        reactants=tuple(Term(mapped[term.species], term.n) for term in record.reactants),
        products=tuple(Term(mapped[term.species], term.n) for term in record.products),
        family=record.family,
        process=record.type,
        origin="attested_only",
        generation_rule=f"registry:{record.id}",
        depth=0,
        third_body=record.third_body,
        surface=record.surface,
        stabilization=record.stabilization,
        transformation=bind_transformation_states(record.transformation, mapped),
    )
    return replace(candidate, id=reaction_id(candidate.key))


def _scientific_reactions(
    data: dict, target: ReactionCandidate, species: dict[str, Species], path: Path
) -> tuple[ReactionRecord, ...]:
    entries = data.get("records") or []
    if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
        raise ValueError(f"{path}: records must be a list of scientific reaction records")
    if not entries:
        return ()
    declarations = []
    for entry in entries:
        if "datasets" in entry:
            raise ValueError(f"{path}: scientific reaction records use data.datasets for numbers")
        parsed = parse_equation(str(entry.get("reaction") or ""))
        if parsed is None:
            raise ValueError(f"{path}: scientific reaction record has an invalid equation")
        equation, states = parsed
        if entry.get("third_body") not in {None, equation[0]}:
            raise ValueError(
                f"{path}: scientific reaction record third_body contradicts its equation"
            )
        equation = equation[0], entry.get("surface"), equation[2], equation[3]
        record = normalized_reaction_record(
            entry, equation, states, origin="registry", preserved_record_id=True
        )
        if (
            record.equation_key != target.equation_key
            or (record.family is not None and record.family != target.family)
            or record.process != target.process
            or record.stabilization != target.stabilization
        ):
            raise ValueError(f"{path}: scientific reaction record contradicts its channel target")
        mapped = {key: registry_state_candidate(value).id for key, value in species.items()}
        declarations.append(
            replace(
                record, transformation=bind_transformation_states(record.transformation, mapped)
            )
        )
    return tuple(declarations)


def registry_state_candidate(record: Species) -> StateCandidate:
    """One physical target mapping for Registry loading, evaluation and adoption."""
    if record.id == ELECTRON:
        return replace(electron_state(), origin="attested_only", introduced_by=("registry",))
    state = record.state
    # Canonical IDs already encode the declared state axes. Folding their label
    # again (e.g. a1pi -> a1p) changes the target during persistence. Source-local
    # names below use the external-spelling adapter.
    stated = candidate_state(
        record.composition,
        record.charge,
        state.kind,
        label=state.label,
        scope=state.scope,
        lifetime_class=state.lifetime_class,
        identity_scope=record.identity_scope,
        classes=record.classes,
        origin="attested_only",
        introduced_by=(f"registry:{record.id}",),
        phase=record.phase,
        structure=record.structure,
    )
    if stated.id == record.id:
        return stated
    label = naming.normalize_state(state.label) or ""
    return candidate_state(
        record.composition,
        record.charge,
        state.kind,
        label=label,
        scope=state.scope,
        lifetime_class=state.lifetime_class,
        identity_scope=record.identity_scope,
        classes=record.classes,
        origin="attested_only",
        introduced_by=(f"registry:{record.id}",),
        phase=record.phase,
        structure=record.structure,
    )


def _load_materials(directory: Path, hashes: dict[Path, bytes]) -> dict[str, Material]:
    if not directory.is_dir():
        return {}
    out = {}
    for path in sorted(directory.glob("*.yaml")):
        data = _read(path, hashes)
        if unsupported := data.keys() - {"id", "name", "notes"}:
            raise ValueError(
                f"{path}: unsupported material fields: {', '.join(sorted(unsupported))}"
            )
        out[data["id"]] = Material(
            id=data["id"], name=data.get("name", data["id"]), notes=data.get("notes", "")
        )
    return out


def _read(path: Path, hashes: dict[Path, bytes]) -> dict:
    body = path.read_bytes()
    hashes[path] = hashlib.sha256(body).digest()
    data = yamlio.load(body.decode("utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path}: Registry documents must be mappings")
    if "status" in (data.get("metadata") or {}):
        raise ValueError(f"{path}: scientific status belongs to an individual record")
    return data
