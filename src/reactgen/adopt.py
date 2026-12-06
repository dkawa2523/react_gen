"""Explicitly persist an overlay or snapshot without upgrading scientific quality.

Existing values and qualified negative evidence are retained. Each written
value keeps its source and quality; adopting a file is not scientific review.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path

import yaml

from reactgen import yamlio
from reactgen.evidence import (
    EvidenceCatalog,
    dataset_for_reaction,
    reaction_record_candidate,
    scientific_states_equivalent,
    snapshot_records,
    state_declarations_equivalent,
)
from reactgen.model import ELECTRON, ReactionCandidate, StateCandidate, Term
from reactgen.output import single_writer
from reactgen.records import (
    NumericDataset,
    ReactionRecord,
    RegistryReaction,
    RegistryState,
    Species,
    StateRecord,
    dataset_payload,
    reaction_record_payload,
    scientific_datasets_equivalent,
    scientific_reaction_content,
    scientific_record_key,
    state_record_payload,
    validate_numerical_targets,
)
from reactgen.registry import (
    Registry,
    registry_state_candidate,
    scoped_registry_state,
    validate_reaction_record_targets,
)
from reactgen.scientific_assets import (
    ScientificAssetCopy,
    ScientificAssetFile,
    write_asset_content,
)
from reactgen.structure import physical_state_key


class AdoptionRecoveryError(OSError):
    """Adoption and rollback failed; retained recovery files are named in the error."""


class AdoptionConflict(ValueError):
    """The destination precludes recording this otherwise independent declaration."""


@dataclass
class Adoption:
    """What one pass over the registry wrote, kept, and could not place."""

    written: dict[str, list[str]] = field(default_factory=dict)
    kept: dict[str, list[str]] = field(default_factory=dict)
    unplaced: list[str] = field(default_factory=list)

    @property
    def values(self) -> int:
        return sum(len(names) for names in self.written.values())

    @property
    def held(self) -> int:
        return sum(len(names) for names in self.kept.values())


def adopt(
    source: Path, registry_root: Path, dry_run: bool = False, *, expected_sha256: str | None = None
) -> Adoption:
    """Prepare all changes before writing; restore originals on a save exception.

    A nonwaiting writer lock protects Registry loading through commit. File
    replacement prevents truncation; rollback covers ordinary I/O errors, not
    simultaneous readers or process/power interruption.
    If restoring files also fails, backups are retained and the error names
    their location. Scientific quality is preserved, never approved here.
    The Registry directory must already exist; it may be empty. A snapshot's
    independent typed records use the same persistence path as an overlay.
    """

    root = Path(registry_root).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"registry directory not found: {root}")
    if dry_run:
        return _adopt(source, root, True, expected_sha256)
    with single_writer(root.parent / f".{root.name}.adopt.lock", root):
        return _adopt(source, root, False, expected_sha256)


def _adopt(source: Path, root: Path, dry_run: bool, expected_sha256: str | None) -> Adoption:
    report = Adoption()
    path = Path(source)
    content = path.read_bytes()
    if expected_sha256 is not None and hashlib.sha256(content).hexdigest() != expected_sha256:
        raise ValueError("scientific record input changed before adoption")
    document = yamlio.load(content)
    if not isinstance(document, dict):
        raise ValueError("scientific record input must be a snapshot or overlay mapping")
    if "snapshot_version" in document or "records" in document:
        states, reactions = snapshot_records(document, path.parent)
        if not states and not reactions:
            raise ValueError("snapshot contains no scientific records to adopt")
        catalog = EvidenceCatalog(
            tuple(replace(record, id=record.candidate.id) for record in states), tuple(reactions)
        )
        requested_states: set[str] = set()
        requested_reactions: set[str] = set()
    else:
        catalog = EvidenceCatalog.from_overlay(document, path.parent)
        requested_states = set(document.get("state_records") or {})
        requested_reactions = set(document.get("reaction_records") or {})
    datasets = _adoption_datasets(catalog)
    asset_copy = ScientificAssetCopy(path.parent, root)
    registry = Registry.load(root, allow_empty=True)
    destinations = _reaction_destinations(registry)
    documents: dict[Path, dict] = {}
    targets = _new_targets(catalog, registry, destinations, documents)
    _validate_dataset_targets(datasets, registry, destinations)
    assets: dict[Path, bytes | ScientificAssetFile] = {}
    placed_records: list[dict] = []
    _prepare_species(
        requested_states, catalog, registry, targets, report, documents, asset_copy, placed_records
    )
    _prepare_reaction_records(
        catalog.reaction_records,
        requested_reactions,
        destinations,
        registry,
        report,
        documents,
        asset_copy,
        placed_records,
    )
    _prepare_datasets(
        datasets, destinations, registry, report, documents, assets, asset_copy, placed_records
    )
    assets.update(asset_copy.files_for(placed_records))
    changes = assets | {
        path: yaml.safe_dump(document, sort_keys=False, allow_unicode=True).encode("utf-8")
        for path, document in documents.items()
    }
    for target in changes:
        if root not in target.resolve().parents:
            raise ValueError(f"adoption target is outside the Registry: {target}")
    if not dry_run:
        _commit_changes(root, changes)
    return report


def _adoption_datasets(catalog: EvidenceCatalog) -> dict[str, tuple[NumericDataset, ...]]:
    """Index snapshot and overlay quantities by the channel that stores them."""
    datasets = {target: list(records) for target, records in catalog.overlay_datasets.items()}
    for record in catalog.reaction_records:
        if record.datasets:
            datasets.setdefault(reaction_record_candidate(record).id, []).extend(record.datasets)
    return {target: tuple(records) for target, records in datasets.items()}


def _new_targets(
    catalog: EvidenceCatalog,
    registry: Registry,
    destinations: dict[str, tuple[ReactionCandidate, Path, int]],
    documents: dict[Path, dict],
) -> dict[str, StateCandidate]:
    """Create storage containers without adding a scientific assertion or nomination.

    The independent records retain their original qualification and candidate
    scope. A newly created container is reference-only; storing evidence does
    not create a second, implicitly nominated state or channel declaration.
    """
    targets = {
        name: registry_state_candidate(registry.species[name])
        for name in registry.species_locations
    }
    for state_record in catalog.state_records:
        if not _species_matches(state_record, targets):
            _new_state(state_record.candidate, targets, registry, documents)
    for reaction_record in catalog.reaction_records:
        candidate = reaction_record_candidate(reaction_record)
        if candidate.id in destinations:
            continue
        names = {
            state.id: _new_state(state, targets, registry, documents)
            for state in reaction_record.states
        }
        path = registry.root / "reactions" / "adopted" / f"{candidate.id}.yaml"
        if path.exists():
            raise AdoptionConflict(
                f"new reaction container conflicts with an existing file: {path}"
            )
        reactants = [Term(names[term.species], term.n) for term in candidate.reactants]
        products = [Term(names[term.species], term.n) for term in candidate.products]
        if not reactants:
            raise ValueError("a stored reaction must identify its material reactants")
        projectile, target = _storage_pair(candidate, reactants, registry)
        channel = {
            "id": candidate.id,
            "type": candidate.process,
            "reactants": [{"species": term.species, "n": term.n} for term in reactants],
            "products": [{"species": term.species, "n": term.n} for term in products],
            "status": "imported",
            "candidate_scope": "reference_only",
        }
        for name in ("third_body", "stabilization"):
            if (value := getattr(candidate, name)) is not None:
                channel[name] = value
        documents[path] = {
            "pair": {"family": candidate.family, "projectile": projectile}
            | ({"target": target} if target is not None else {}),
            "channels": [channel],
        }
        stored = RegistryReaction(
            candidate.id,
            candidate.family,
            candidate.process,
            reactants,
            products,
            third_body=candidate.third_body,
            surface=candidate.surface,
            stabilization=candidate.stabilization,
            status="imported",
            candidate_scope="reference_only",
        )
        registry.channels.setdefault((candidate.family, projectile, target), []).append(stored)
        registry.channel_locations[candidate.id] = path, 0, candidate
        destinations[candidate.id] = candidate, path, 0

    return targets


def _storage_pair(
    candidate: ReactionCandidate, reactants: list[Term], registry: Registry
) -> tuple[str, str | None]:
    """Index the stated reactants without supplying a peer for one-particle chemistry."""
    names = [term.species for term in reactants]
    projectile = names[0]
    if candidate.family == "electron" and "e" in names:
        projectile = "e"
    elif candidate.family == "ion":
        projectile = next((name for name in names if registry.species[name].charge), projectile)
    target = candidate.surface or next((name for name in names if name != projectile), None)
    if target is None and any(term.species == projectile and term.n > 1 for term in reactants):
        target = projectile
    return projectile, target


def _new_state(
    state: StateCandidate,
    targets: dict[str, StateCandidate],
    registry: Registry,
    documents: dict[Path, dict],
) -> str:
    for name, target in targets.items():
        if _same_state(target, state):
            return name
    if not state.composition and state.id != ELECTRON:
        raise ValueError(f"cannot create a material state container: {state.id}")
    path = (
        registry.root
        / "species"
        / f"adopted-{hashlib.sha256(state.id.encode()).hexdigest()[:20]}.yaml"
    )
    if path.exists() or state.id in targets:
        raise AdoptionConflict(f"new state container conflicts with an existing target: {state.id}")
    level = state.state
    document = {
        "id": state.id,
        "composition": dict(state.composition),
        "charge": state.charge,
        "phase": state.phase,
        "classes": [],
        "state": {
            "kind": level.kind,
            "label": level.label,
            "scope": level.scope,
            "lifetime_class": level.lifetime_class,
        },
        "identity_scope": state.identity_scope,
        "candidate_scope": "reference_only",
    }
    if state.structure is not None:
        document["structure"] = state.structure
    species = Species(
        state.id,
        dict(state.composition),
        state.charge,
        frozenset(),
        state=RegistryState(
            kind=level.kind,
            label=level.label,
            scope=level.scope,
            lifetime_class=level.lifetime_class,
        ),
        identity_scope=state.identity_scope,
        phase=state.phase,
        structure=state.structure,
        candidate_scope="reference_only",
    )
    if registry_state_candidate(species).key != state.key:
        raise ValueError(f"Registry cannot represent the stated physical state: {state.id}")
    documents[path] = document
    registry.species[state.id] = species
    registry.species_locations[state.id] = path
    targets[state.id] = state
    return state.id


def _validate_dataset_targets(
    offered: dict[str, tuple[NumericDataset, ...]],
    registry: Registry,
    destinations: dict[str, tuple[ReactionCandidate, Path, int]],
) -> None:
    channels = [channel for group in registry.channels.values() for channel in group]
    bindings = [
        (dataset.id, dataset.reaction_target or "")
        for channel in channels
        for dataset in channel.datasets
    ]
    for identifier, datasets in offered.items():
        destination = destinations.get(identifier)
        for dataset in datasets:
            if destination is not None:
                dataset_for_reaction(dataset, destination[0])
            bindings.append((dataset.id, identifier))
    validate_numerical_targets(bindings)


def _prepare_species(
    requested: set[str],
    catalog: EvidenceCatalog,
    registry: Registry,
    state_targets: dict[str, StateCandidate],
    report: Adoption,
    documents: dict[Path, dict],
    asset_copy: ScientificAssetCopy,
    placed_records: list[dict],
) -> None:
    """Store independent scientific declarations in their state containers.

    Existing Registry declarations remain in their original fields. Incoming
    records are appended to the scientific record array rather than choosing
    a permanent representative value or overwriting an existence assertion.
    """
    offered_targets = {record.id for record in catalog.state_records}
    report.unplaced.extend(sorted(requested - offered_targets))
    if not offered_targets:
        return
    all_existing = [
        state_record_payload(record)
        for species in registry.species.values()
        for record in species.records
    ]
    for incoming in catalog.state_records:
        candidate_id = incoming.id
        offered = asset_copy.portable(state_record_payload(incoming))
        matches = _species_matches(incoming, state_targets)
        if len(matches) != 1:
            report.unplaced.append(candidate_id)
            continue
        path = registry.species_locations.get(matches[0])
        if path is None:
            report.unplaced.append(candidate_id)
            continue
        document = _edit_document(path, documents, registry)
        held = document.setdefault("records", [])
        if not isinstance(held, list):
            raise ValueError(f"{path}: scientific records must be a list")
        placed_records.append(offered)

        existing = [
            item
            for item in all_existing
            if scientific_record_key(item) == scientific_record_key(offered)
        ]
        if any(not scientific_states_equivalent(item, offered) for item in existing):
            raise AdoptionConflict(
                f"scientific record ID has different content: {incoming.record_id}"
            )
        if existing:
            offered = offered | {"record_id": min(str(item["record_id"]) for item in existing)}
        if any(state_declarations_equivalent(item, offered) for item in existing):
            report.kept.setdefault(candidate_id, []).append(str(offered["record_id"]))
            continue
        held.append(offered)
        all_existing.append(offered)
        report.written.setdefault(candidate_id, []).append(str(offered["record_id"]))
        documents[path] = document


def _same_state(first: StateCandidate, second: StateCandidate) -> bool:
    return (
        first.composition == second.composition
        and first.charge == second.charge
        and first.phase == second.phase
        and physical_state_key(first) == physical_state_key(second)
    )


def _species_matches(incoming: StateRecord, targets: dict[str, StateCandidate]) -> list[str]:
    matches = [
        name for name, candidate in targets.items() if _same_state(candidate, incoming.candidate)
    ]
    if matches or (incoming.candidate_scope != "reference_only" and not incoming.asserts_structure):
        return matches
    return [
        name
        for name, candidate in targets.items()
        if scoped_registry_state(candidate, incoming.candidate)
    ]


def _prepare_reaction_records(
    records: tuple[ReactionRecord, ...],
    requested_ids: set[str],
    destinations: dict[str, tuple[ReactionCandidate, Path, int]],
    registry: Registry,
    report: Adoption,
    documents: dict[Path, dict],
    asset_copy: ScientificAssetCopy,
    placed_records: list[dict],
) -> None:
    """Persist independently qualified claims without replacing their channel."""
    requested: dict[str, list[ReactionRecord]] = {target: [] for target in requested_ids}
    for record in records:
        requested.setdefault(reaction_record_candidate(record).id, []).append(record)
    validate_reaction_record_targets(
        [
            (identifier, target.key)
            for identifier, (_, _, target) in registry.channel_locations.items()
        ]
        + [
            (record.id, destinations[target][0].key)
            for target, group in requested.items()
            if target in destinations
            for record in group
        ]
    )
    existing: dict[str, list[dict]] = {}
    for group in registry.channels.values():
        for reaction in group:
            for record in reaction.records:
                existing.setdefault(record.id, []).append(reaction_record_payload(record))
    for candidate_id, declarations in sorted(requested.items()):
        location = destinations.get(candidate_id)
        if location is None:
            report.unplaced.append(candidate_id)
            continue
        _, path, index = location
        document = _edit_document(path, documents, registry)
        channel = document["channels"][index]
        held = channel.setdefault("records", [])
        if not isinstance(held, list):
            raise ValueError(f"{path}: channel scientific records must be a list")
        offered = [asset_copy.portable(reaction_record_payload(record)) for record in declarations]
        placed_records.extend(offered)
        additions, kept = _reaction_record_additions(offered, existing)
        if additions:
            held.extend(additions)
            report.written.setdefault(candidate_id, []).extend(item["id"] for item in additions)
            documents[path] = document
        if kept:
            report.kept.setdefault(candidate_id, []).extend(kept)


def _reaction_record_additions(
    records: list[dict], previous: dict[str, list[dict]]
) -> tuple[list[dict], list[str]]:
    """Validate same-ID science before preserving distinct acquisition declarations."""
    additions, kept = [], []
    for offered in records:
        identifier = offered["id"]
        existing = previous.get(identifier, [])
        if any(
            scientific_reaction_content(record) != scientific_reaction_content(offered)
            for record in existing
        ):
            raise AdoptionConflict(f"reaction record ID has different content: {identifier}")
        if offered in existing:
            kept.append(identifier)
        else:
            additions.append(offered)
            previous.setdefault(identifier, []).append(offered)
    return additions, kept


def _prepare_datasets(
    datasets: dict[str, tuple[NumericDataset, ...]],
    destinations: dict[str, tuple[ReactionCandidate, Path, int]],
    registry: Registry,
    report: Adoption,
    documents: dict[Path, dict],
    assets: dict[Path, bytes | ScientificAssetFile],
    asset_copy: ScientificAssetCopy,
    placed_records: list[dict],
) -> None:
    existing: dict[str, list[NumericDataset]] = {}
    for group in registry.channels.values():
        for reaction in group:
            for dataset in reaction.datasets:
                existing.setdefault(dataset.id, []).append(dataset)
    for candidate_id, records in sorted(datasets.items()):
        # Equivalent physical channels may have several independent source
        # records. The stable container ID only decides where to persist data;
        # it neither chooses a scientific source nor changes evaluation.
        location = destinations.get(candidate_id)
        if location is None:
            report.unplaced.append(candidate_id)
            continue
        _, path, index = location
        document = _edit_document(path, documents, registry)
        channel = document["channels"][index]
        held = channel.setdefault("data", {}).setdefault("datasets", [])
        portable = tuple(
            replace(
                record,
                source_declaration=asset_copy.portable(
                    {"source_declaration": record.source_declaration}
                )["source_declaration"],
            )
            for record in records
        )
        additions, kept = _dataset_additions(portable, existing, registry.root, assets)
        placed_records.extend(additions)
        if additions:
            held.extend(additions)
            written = report.written.setdefault(candidate_id, [])
            written.extend(str(item["id"]) for item in additions)
            documents[path] = document
        if kept:
            report.kept.setdefault(candidate_id, []).extend(kept)


def _dataset_additions(
    records: tuple[NumericDataset, ...],
    existing: dict[str, list[NumericDataset]],
    root: Path,
    assets: dict[Path, bytes | ScientificAssetFile],
) -> tuple[list[dict], list[str]]:
    """An existing numerical ID can be repeated, never silently replaced."""
    additions = []
    kept = []
    for normalized in records:
        dataset_id = normalized.id
        previous = existing.get(dataset_id, [])
        if previous:
            if any(not scientific_datasets_equivalent(item, normalized) for item in previous):
                raise AdoptionConflict(f"dataset ID has different content: {dataset_id}")
            if any(
                _dataset_storage_content(normalized) == _dataset_storage_content(item)
                for item in previous
            ):
                kept.append(str(dataset_id))
                continue
        # An agreeing scientific declaration with a distinct acquisition is
        # persisted alongside the originals rather than overwritten.
        additions.append(_registry_dataset(normalized, root, assets))
        existing.setdefault(dataset_id, []).append(normalized)
    return additions, kept


def _dataset_storage_content(dataset: NumericDataset) -> dict:
    """Keep original declarations/acquisitions; ignore only a verified copy's path."""
    content = dataset_payload(dataset)
    if dataset.asset is not None and dataset.asset.read_bytes(False) is not None:
        content["asset"].pop("path", None)
    return content


def _edit_document(path: Path, staged: dict[Path, dict], registry: Registry) -> dict:
    if path in staged:
        return staged[path]
    body = path.read_bytes()
    if hashlib.sha256(body).digest() != registry.document_hashes[path]:
        raise AdoptionConflict(f"{path}: Registry changed while preparing adoption")
    document = yamlio.load(body.decode("utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: Registry document must be a mapping")
    return document


def _reaction_destinations(registry: Registry) -> dict[str, tuple[ReactionCandidate, Path, int]]:
    """Choose a storage container for a physical target, without choosing its evidence."""
    destinations: dict[str, tuple[ReactionCandidate, Path, int]] = {}
    for _, (path, index, candidate) in sorted(registry.channel_locations.items()):
        destinations.setdefault(candidate.id, (candidate, path, index))
    return destinations


def _commit_changes(root: Path, changes: dict[Path, bytes | ScientificAssetFile]) -> None:
    """Stage changed files and backups, replacing files with rollback on OSError."""

    if not changes:
        return
    staging = Path(tempfile.mkdtemp(prefix=".adopt-", dir=root.parent))
    committed: list[Path] = []
    created_dirs: list[Path] = []
    preserve_backup = False
    try:
        prepared, originals = _stage_changes(root, staging, changes)
        try:
            for target, prepared_file in prepared.items():
                _create_parents(target.parent, created_dirs)
                os.replace(prepared_file, target)
                committed.append(target)
        except OSError as original_error:
            failures = _restore_changes(staging, committed, originals, created_dirs)
            if failures:
                preserve_backup = True
                raise AdoptionRecoveryError(
                    f"adoption failed and rollback was incomplete; recovery files: {staging}"
                ) from ExceptionGroup("adoption and rollback errors", [original_error, *failures])
            raise
    finally:
        if not preserve_backup:
            if staging.resolve().parent != root.parent or not staging.name.startswith(".adopt-"):
                raise ValueError(f"refusing cleanup outside adoption staging directory: {staging}")
            shutil.rmtree(staging)


def _stage_changes(
    root: Path, staging: Path, changes: dict[Path, bytes | ScientificAssetFile]
) -> tuple[dict[Path, Path], dict[Path, Path | None]]:
    prepared = {}
    originals = {}
    manifest = []
    for index, (target, content) in enumerate(sorted(changes.items())):
        prepared_file = staging / f"{index}.new"
        with prepared_file.open("wb") as stream:
            write_asset_content(stream, content)
        original = staging / f"{index}.original" if target.is_file() else None
        if target.exists() and original is None:
            raise AdoptionConflict(f"adoption target is not a file: {target}")
        if original is not None:
            shutil.copyfile(target, original)
        prepared[target] = prepared_file
        originals[target] = original
        manifest.append(
            {
                "target": target.relative_to(root).as_posix(),
                "original": original.name if original else None,
            }
        )
    (staging / "recovery.yaml").write_text(
        yaml.safe_dump({"registry": str(root), "files": manifest}), encoding="utf-8"
    )
    return prepared, originals


def _create_parents(directory: Path, created: list[Path]) -> None:
    missing = []
    while not directory.is_dir():
        missing.append(directory)
        directory = directory.parent
    for directory in reversed(missing):
        directory.mkdir()
        created.append(directory)


def _restore_changes(
    staging: Path,
    committed: list[Path],
    originals: dict[Path, Path | None],
    created_dirs: list[Path],
) -> list[OSError]:
    failures = []
    for index, target in enumerate(reversed(committed)):
        try:
            original = originals[target]
            if original is None:
                target.unlink()
            else:
                restore = staging / f"{index}.restore"
                shutil.copyfile(original, restore)
                os.replace(restore, target)
        except OSError as error:
            failures.append(error)
    for directory in reversed(created_dirs):
        try:
            if not any(directory.iterdir()):
                directory.rmdir()
        except OSError as error:
            failures.append(error)
    return failures


def _registry_dataset(
    dataset: NumericDataset,
    registry_root: Path,
    assets: dict[Path, bytes | ScientificAssetFile],
) -> dict:
    record = dataset_payload(dataset)
    asset = record.get("asset")
    preserved_asset = dict(asset) if isinstance(asset, dict) else {}
    asset_path = asset.get("path") if isinstance(asset, dict) else asset
    if asset_path:
        content = dataset.asset.read_bytes(False) if dataset.asset is not None else None
        if content is None or dataset.asset is None or dataset.asset.local_path is None:
            raise ValueError(
                f"overlay asset not found or differs from its recorded checksum: {asset_path}"
            )
        resolved = dataset.asset.local_path
        root = registry_root.resolve()
        if root not in resolved.parents:
            checksum = hashlib.sha256(content).hexdigest()
            target = root / "assets" / "adopted" / f"{checksum[:16]}{resolved.suffix.lower()}"
            if target.exists() and (not target.is_file() or target.read_bytes() != content):
                raise AdoptionConflict(
                    f"adopted asset name conflicts with existing content: {target}"
                )
            if not target.exists():
                assets[target] = content
            resolved = target
        asset_path = os.path.relpath(resolved, root).replace("\\", "/")
    return {
        key: value
        for key, value in {
            "id": record.get("id"),
            "kind": record.get("kind"),
            "form": record["form"],
            "unit": record.get("unit"),
            "independent_variable": record.get("independent_variable"),
            "observable": record.get("observable"),
            "channel_scope": record.get("channel_scope", "product_resolved"),
            "parameters": record.get("parameters") or {},
            "asset": preserved_asset | {"path": asset_path} if asset_path else None,
            "validity": record.get("validity"),
            "uncertainty": record.get("uncertainty"),
            "source": record.get("source") or {},
            "provenance": record.get("provenance"),
            "source_declaration": record.get("source_declaration"),
            "method": record.get("method", "unknown"),
            "review_scope": record.get("review_scope"),
            "status": record.get("status", "imported"),
            "tier": record["tier"],
            "reaction_order": record.get("reaction_order"),
            "parameter_units": record.get("parameter_units"),
            "reference_temperature_K": record.get("reference_temperature_K"),
            "reaction_target": record.get("reaction_target"),
            "declared_target": record.get("declared_target"),
        }.items()
        if value not in (None, {}, [])
    }
