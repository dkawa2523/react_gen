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
    registry_state_candidate,
)
from reactgen.model import ReactionCandidate, StateCandidate, Term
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
    scientific_state_content,
    state_record_content,
    state_record_payload,
    validate_numerical_targets,
)
from reactgen.registry import Registry, scoped_registry_state, validate_reaction_record_targets
from reactgen.scientific_assets import ScientificAssetCopy


class AdoptionRecoveryError(OSError):
    """Adoption and rollback failed; retained recovery files are named in the error."""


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


def adopt(overlay: Path, registry_root: Path, dry_run: bool = False) -> Adoption:
    """Prepare all changes before writing; restore originals on a save exception.

    File replacement prevents truncated files. Rollback covers ordinary I/O
    errors, not simultaneous readers/writers or process/power interruption.
    If restoring files also fails, backups are retained and the error names
    their location. Scientific quality is preserved, never approved here.
    The Registry directory must already exist; it may be empty. A snapshot's
    independent typed records use the same persistence path as an overlay.
    """

    report = Adoption()
    root = Path(registry_root).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"registry directory not found: {root}")
    overlay_path = Path(overlay)
    overlay_data = yamlio.load(overlay_path.read_text(encoding="utf-8"))
    if overlay_data is None:
        overlay_data = {}
    if not isinstance(overlay_data, dict):
        raise ValueError("overlay must be a mapping")
    if "records" in overlay_data:
        overlay_data = _snapshot_overlay(overlay_path)
    # Parse all typed declarations before any writes. This validates format,
    # not scientific approval; missing assets are checked when placing data.
    catalog = EvidenceCatalog.from_overlay(overlay_data, overlay_path.parent)
    asset_copy = ScientificAssetCopy(overlay_path.parent, root)
    registry = Registry.load(root)
    destinations = _reaction_destinations(registry)
    datasets = catalog.overlay_datasets
    documents: dict[Path, dict] = {}
    _new_targets(catalog, registry, destinations, documents)
    _validate_dataset_targets(datasets, registry, destinations)
    assets: dict[Path, bytes] = {}
    placed_records: list[dict] = []
    _prepare_species(overlay_data, catalog, registry, report, documents, asset_copy, placed_records)
    _prepare_reaction_records(
        catalog.reaction_records,
        set(overlay_data.get("reaction_records") or {}),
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


def _snapshot_overlay(path: Path) -> dict:
    """Adapt independent snapshot records without persisting participant projections."""
    catalog = EvidenceCatalog.load_paths((path,))
    states: dict[str, list[dict]] = {}
    reactions: dict[str, list[dict]] = {}
    datasets: dict[str, list[dict]] = {}
    for state_record in catalog.state_records:
        # A snapshot reaction also projects unqualified participants. They
        # have no scientific record ID; the reaction itself already keeps
        # their physical targets and original source declaration.
        if state_record.record_id is not None:
            states.setdefault(state_record.candidate.id, []).append(
                _snapshot_record_payload(state_record, path.parent)
            )
    for reaction_record in catalog.reaction_records:
        target = reaction_record_candidate(reaction_record).id
        reactions.setdefault(target, []).append(
            _snapshot_record_payload(reaction_record, path.parent)
        )
        datasets.setdefault(target, []).extend(
            dataset_payload(item) for item in reaction_record.datasets
        )
    if not states and not reactions:
        raise ValueError("snapshot contains no scientific records to adopt")
    return {"state_records": states, "reaction_records": reactions, "datasets": datasets}


def _snapshot_record_payload(record: StateRecord | ReactionRecord, base: Path) -> dict:
    """Return verified local dependencies to the snapshot's relative namespace.

    Evidence binds assets to absolute paths for evaluation. Persisting a snapshot
    must serialize them relative to that same input boundary before copying them.
    An unverified declaration must never acquire legitimacy through relocation.
    """
    if record.calculation_asset_error:
        raise ValueError(record.calculation_asset_error)
    payload = (
        state_record_payload(record)
        if isinstance(record, StateRecord)
        else reaction_record_payload(record)
    )
    if record.calculation_assets:
        payload["calculation_assets"] = [
            replace(asset, path=Path(asset.path).relative_to(base.resolve()).as_posix()).payload()
            for asset in record.calculation_assets
        ]
    return payload


def _new_targets(
    catalog: EvidenceCatalog,
    registry: Registry,
    destinations: dict[str, tuple[ReactionCandidate, Path, int]],
    documents: dict[Path, dict],
) -> None:
    """Create storage containers without adding a scientific assertion or nomination.

    The independent records retain their original qualification and candidate
    scope. A newly created container is reference-only; storing evidence does
    not create a second, implicitly nominated state or channel declaration.
    """
    for state_record in catalog.state_records:
        targets = {
            name: registry_state_candidate(species) for name, species in registry.species.items()
        }
        if not _species_matches(state_record, targets):
            _new_state(state_record.candidate, registry, documents)
    for reaction_record in catalog.reaction_records:
        candidate = reaction_record_candidate(reaction_record)
        if candidate.id in destinations:
            continue
        names = {
            state.id: _new_state(state, registry, documents) for state in reaction_record.states
        }
        path = registry.root / "reactions" / "adopted" / f"{candidate.id}.yaml"
        if path.exists():
            raise ValueError(f"new reaction container conflicts with an existing file: {path}")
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
            "schema_version": 1,
            "pair": {"family": candidate.family, "projectile": projectile, "target": target},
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


def _storage_pair(
    candidate: ReactionCandidate, reactants: list[Term], registry: Registry
) -> tuple[str, str]:
    names = [term.species for term in reactants]
    projectile = names[0]
    if candidate.family == "electron" and "e" in names:
        projectile = "e"
    elif candidate.family == "ion":
        projectile = next((name for name in names if registry.species[name].charge), projectile)
    target = candidate.surface or next((name for name in names if name != projectile), projectile)
    return projectile, target


def _new_state(state: StateCandidate, registry: Registry, documents: dict[Path, dict]) -> str:
    for name, species in registry.species.items():
        if registry_state_candidate(species).key == state.key:
            return name
    if not state.composition:
        raise ValueError(f"cannot create a material state container: {state.id}")
    path = (
        registry.root
        / "species"
        / f"adopted-{hashlib.sha256(state.id.encode()).hexdigest()[:20]}.yaml"
    )
    if path.exists() or state.id in registry.species:
        raise ValueError(f"new state container conflicts with an existing target: {state.id}")
    level = state.state
    document = {
        "schema_version": 1,
        "id": state.id,
        "composition": dict(state.composition),
        "charge": state.charge,
        "phase": state.phase,
        "classes": [],
        "state": {"kind": level.kind, "label": level.label, "resolution": level.resolution},
        "candidate_scope": "reference_only",
    }
    if state.structure is not None:
        document["structure"] = state.structure
    species = Species(
        state.id,
        dict(state.composition),
        state.charge,
        frozenset(),
        state=RegistryState(kind=level.kind, label=level.label, resolution=level.resolution),
        phase=state.phase,
        structure=state.structure,
        candidate_scope="reference_only",
    )
    if registry_state_candidate(species).key != state.key:
        raise ValueError(f"Registry cannot represent the stated physical state: {state.id}")
    documents[path] = document
    registry.species[state.id] = species
    registry.species_locations[state.id] = path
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
    overlay_data: dict,
    catalog: EvidenceCatalog,
    registry: Registry,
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
    state_targets = {
        species.id: registry_state_candidate(species) for species in registry.species.values()
    }
    requested = set(overlay_data.get("state_records") or {})
    offered_targets = {record.id for record in catalog.state_records}
    report.unplaced.extend(sorted(requested - offered_targets))
    all_existing = [
        state_record_payload(record)
        for species in registry.species.values()
        for record in species.records
    ]
    for incoming in catalog.state_records:
        candidate_id = incoming.id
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
        offered = asset_copy.portable(state_record_payload(incoming))
        placed_records.append(offered)

        existing = [
            item
            for item in all_existing
            if scientific_record_key(item) == scientific_record_key(offered)
        ]
        if any(
            scientific_state_content(item) != scientific_state_content(offered) for item in existing
        ):
            raise ValueError(f"scientific record ID has different content: {incoming.record_id}")
        if existing:
            offered = offered | {"record_id": min(str(item["record_id"]) for item in existing)}
        if any(state_record_content(item) == state_record_content(offered) for item in existing):
            report.kept.setdefault(candidate_id, []).append(str(offered["record_id"]))
            continue
        held.append(offered)
        all_existing.append(offered)
        report.written.setdefault(candidate_id, []).append(str(offered["record_id"]))
        documents[path] = document


def _species_matches(incoming: StateRecord, targets: dict[str, StateCandidate]) -> list[str]:
    matches = [
        name for name, candidate in targets.items() if candidate.key == incoming.candidate.key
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
        requested[reaction_record_candidate(record).id].append(record)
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
            raise ValueError(f"reaction record ID has different content: {identifier}")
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
    assets: dict[Path, bytes],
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
    assets: dict[Path, bytes],
) -> tuple[list[dict], list[str]]:
    """An existing numerical ID can be repeated, never silently replaced."""
    additions = []
    kept = []
    for normalized in records:
        dataset_id = normalized.id
        previous = existing.get(dataset_id, [])
        if previous:
            if any(not scientific_datasets_equivalent(item, normalized) for item in previous):
                raise ValueError(f"dataset ID has different content: {dataset_id}")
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
        raise ValueError(f"{path}: Registry changed while preparing adoption")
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


def _commit_changes(root: Path, changes: dict[Path, bytes]) -> None:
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
    root: Path, staging: Path, changes: dict[Path, bytes]
) -> tuple[dict[Path, Path], dict[Path, bytes | None]]:
    prepared = {}
    originals = {}
    manifest = []
    for index, (target, content) in enumerate(sorted(changes.items())):
        prepared_file = staging / f"{index}.new"
        prepared_file.write_bytes(content)
        original = target.read_bytes() if target.is_file() else None
        if target.exists() and original is None:
            raise ValueError(f"adoption target is not a file: {target}")
        backup = f"{index}.original" if original is not None else None
        if backup:
            (staging / backup).write_bytes(original or b"")
        prepared[target] = prepared_file
        originals[target] = original
        manifest.append({"target": target.relative_to(root).as_posix(), "original": backup})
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
    originals: dict[Path, bytes | None],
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
                restore.write_bytes(original)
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
    assets: dict[Path, bytes],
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
                raise ValueError(f"adopted asset name conflicts with existing content: {target}")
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
