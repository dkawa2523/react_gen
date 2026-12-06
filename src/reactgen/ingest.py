"""Match a local snapshot onto canonical identities in an analysis result."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field, replace
from hashlib import sha256
from pathlib import Path
from uuid import uuid4

import yaml

from reactgen import yamlio
from reactgen.chemistry import (
    declared_state_target,
    parse_equation,
    parse_state_id,
)
from reactgen.evidence import (
    EvidenceCatalog,
    dataset_for_reaction,
    reaction_record_candidate,
    scientific_states_equivalent,
    snapshot_state_record,
    state_declarations_equivalent,
)
from reactgen.export import read_artifact
from reactgen.model import (
    EquationKey,
    ReactionCandidate,
    StateCandidate,
    Term,
)
from reactgen.output import single_writer
from reactgen.process import reaction_declaration_matches
from reactgen.records import (
    REACTION_OBSERVABLE_DEFINITIONS,
    STRUCTURE_IDENTITY,
    NumericDataset,
    ReactionRecord,
    bind_dataset_target,
    dataset_payload,
    dataset_target_declaration,
    normalized_dataset,
    normalized_reaction_record,
    numerical_record_id,
    parse_reaction_record,
    reaction_has_numeric_declaration,
    reaction_record_payload,
    relocated_asset_payload,
    review_scope,
    scientific_datasets_equivalent,
    scientific_reaction_content,
    scientific_record_key,
    snapshot_content,
    source_information,
    state_record_payload,
    validate_numerical_targets,
)
from reactgen.scientific_assets import (
    ScientificAssetCopy,
    ScientificAssetFile,
    write_asset_content,
)
from reactgen.structure import physical_equation_key, physical_state_id, structure_key
from reactgen.transformations import bind_transformation_states

OVERLAY_NAME = "overlay.yaml"
REVIEW_NAME = "review_queue.yaml"


@dataclass
class Report:
    accepted: int = 0
    review: list[dict] = field(default_factory=list)
    pending_total: int = 0


@dataclass(frozen=True)
class BundleIndex:
    sha256: str
    states: frozenset[str]
    state_spellings: dict[str, tuple[str, ...]]
    reactions: dict[str, ReactionCandidate]
    equations: dict[EquationKey, tuple[str, ...]]

    @classmethod
    def load(cls, directory: Path) -> BundleIndex:
        artifact = read_artifact(directory)
        document = artifact.payload
        states = frozenset(item["id"] for item in document["states"])
        state_spellings: dict[str, list[str]] = {}
        for identifier in sorted(states):
            state_spellings.setdefault(physical_state_id(identifier), []).append(identifier)
        equations: dict[EquationKey, list[str]] = {}
        reactions = {}
        for item in document["reactions"]:
            candidate = ReactionCandidate(
                str(item["id"]),
                _terms(item["reactants"]),
                _terms(item["products"]),
                str(item["family"]),
                str(item["process"]),
                "attested_only",
                "ingest target reference",
                0,
                item.get("third_body"),
                item.get("surface"),
                stabilization=item.get("stabilization"),
            )
            reactions[candidate.id] = candidate
            equations.setdefault(physical_equation_key(candidate.equation_key), []).append(
                candidate.id
            )
        return cls(
            artifact.sha256,
            states,
            {key: tuple(ids) for key, ids in state_spellings.items()},
            reactions,
            {key: tuple(sorted(ids)) for key, ids in equations.items()},
        )

    def state(self, written: str) -> str | None:
        if written in self.states:
            return written
        candidate = parse_state_id(written)
        if candidate is None:
            return None
        if candidate.id in self.states:
            return candidate.id
        matched = self.state_spellings.get(physical_state_id(candidate.id), ())
        return matched[0] if len(matched) == 1 else None

    def structure_target(self, state: StateCandidate) -> str | None:
        """Keep a verified graph under its own ID when only its inventory was requested."""
        if structure_key(state) is None:
            raise ValueError("structure_identity requires an explicit SMILES graph")
        if matched := self.state(state.id):
            return matched
        for identifier in self.states:
            candidate = parse_state_id(identifier)
            if (
                candidate is not None
                and candidate.structure is None
                and candidate.phase == state.phase
                and candidate.composition == state.composition
                and candidate.charge == state.charge
                and (candidate.state == state.state or candidate.identity_scope == "composition")
            ):
                return state.id
        return None


def ingest(
    snapshot_path: Path,
    bundle_path: Path,
    directory: Path,
) -> Report:
    """Append one snapshot's matching outcomes to an explicitly chosen case directory."""
    raw = snapshot_path.read_bytes()
    records, source, kind = snapshot_content(yamlio.load(raw))
    bundle = BundleIndex.load(bundle_path)
    directory = directory.resolve()
    directory.parent.mkdir(parents=True, exist_ok=True)
    with single_writer(directory.parent / f".{directory.name}.ingest.lock", directory):
        matches, prior_queue = _read_case(directory)
        context = {
            "snapshot": str(snapshot_path.resolve()),
            "snapshot_sha256": sha256(raw).hexdigest(),
            "result_sha256": bundle.sha256,
        }
        overlay_path = directory / OVERLAY_NAME
        overlay = _read(overlay_path, bundle)
        report = Report()
        accepted = []
        accepted_assets = []
        asset_copy = ScientificAssetCopy(snapshot_path.parent, overlay_path.parent)

        for index, original in enumerate(records):
            try:
                record = asset_copy.portable(original)
                record_source = asset_copy.portable({"source_declaration": source})[
                    "source_declaration"
                ]
            except ValueError as error:
                subject = "state" if original.get("species") else "reaction"
                report.review.append(_queued(original, index, (), subject, str(error)))
                continue
            entry = {"kind": kind, "source": source, "original_record": original}
            key = _queue_key(entry)
            previous_target = matches.get(key, {}).get("target")
            if record.get("species"):
                target = _state_record(
                    record, index, bundle, overlay, record_source, report, previous_target
                )
            else:
                target = _reaction_record(
                    record,
                    index,
                    kind,
                    bundle,
                    overlay,
                    record_source,
                    snapshot_path,
                    overlay_path,
                    report,
                    previous_target,
                )
            if target is not None:
                report.accepted += 1
                matches[key] = {**context, "record": index, "target": target}
                accepted.append(key)
                accepted_assets.append(
                    record | {"source_declaration": source_information(record, record_source)[1]}
                )
            elif original is not record:
                report.review[-1]["original_record"] = deepcopy(original)

        current_queue = [
            entry | context | {"kind": kind, "source": source} for entry in report.review
        ]
        remaining = _merge_queue(prior_queue, current_queue, accepted)
        _write_outputs(
            {
                overlay_path: overlay,
                directory / REVIEW_NAME: {
                    "queue_version": 2,
                    "matches": matches,
                    "review": remaining,
                },
            },
            asset_copy.files_for(accepted_assets),
        )
        report.pending_total = len(remaining)
        return report


def _state_record(
    record: dict,
    index: int,
    bundle: BundleIndex,
    overlay: dict,
    source: dict,
    report: Report,
    previous_target: str | None,
) -> str | None:
    written = str(record["species"])
    try:
        declared = declared_state_target(written, record)
    except ValueError:
        target = bundle.state(written)
        targets = (target,) if target is not None else ()
        report.review.append(
            _queued(record, index, targets, "state", "physical state declaration mismatch")
        )
        return None
    if declared is None:
        report.review.append(_queued(record, index, (), "state", "no match"))
        return None
    if declared.phase == "unknown":
        related = bundle.state(written)
        report.review.append(
            _queued(
                record, index, (related,) if related else (), "state", "physical phase unspecified"
            )
        )
        return None
    try:
        target = (
            bundle.structure_target(declared)
            if STRUCTURE_IDENTITY in review_scope(record)
            else bundle.state(declared.id)
        )
    except ValueError as error:
        report.review.append(_queued(record, index, (), "state", str(error)))
        return None
    if target is None:
        related = bundle.state(written)
        report.review.append(
            _queued(
                record,
                index,
                (related,) if related else (),
                "state",
                "physical identity mismatch" if related else "no match",
            )
        )
        return None
    if previous_target is not None and target != previous_target:
        report.review.append(
            _queued(
                record,
                index,
                (previous_target, target),
                "state",
                "same input matched another target in this case",
            )
        )
        return None
    bound = declared if target == declared.id else parse_state_id(target)
    if bound is None:
        raise ValueError(f"bundle state has an invalid target: {target}")
    offered = _state_payload(record, source, bound)
    if not offered:
        report.review.append(
            _queued(
                record,
                index,
                (target,),
                "state",
                "no property, thermo, structure identity or explicit existence payload",
            )
        )
        return None
    staged = _stage_state_payload(overlay, target, offered)
    if staged is None:
        report.review.append(
            _queued(
                record,
                index,
                (target,),
                "state",
                "scientific record ID already has different content",
            )
        )
        return None
    overlay.clear()
    overlay.update(staged)
    return target


def _state_payload(record: dict, source: dict, target: StateCandidate) -> dict:
    """Normalize one complete scientific declaration without approving it."""
    normalized = snapshot_state_record(record, target, source)
    if (
        not normalized.properties
        and normalized.thermo is None
        and not normalized.asserts_structure
        and not any(
            name in record
            for name in (
                "existence",
                "existence_source",
                "members",
                "configuration",
                "term",
                "J",
                "parity",
                "degeneracy",
                "lifetime_s",
            )
        )
    ):
        return {}
    return state_record_payload(normalized)


def _stage_state_payload(overlay: dict, target: str, offered: dict) -> dict | None:
    """Append one independent declaration; a scientific ID never overwrites data."""
    staged = dict(overlay)
    subjects = dict(staged.get("state_records") or {})
    staged["state_records"] = subjects
    held = list(subjects.get(target) or [])
    subjects[target] = held
    existing = [
        item
        for entries in subjects.values()
        for item in entries
        if scientific_record_key(item) == scientific_record_key(offered)
    ]
    if any(not scientific_states_equivalent(item, offered) for item in existing):
        return None
    if existing:
        offered = offered | {"record_id": min(str(item["record_id"]) for item in existing)}
    if not any(state_declarations_equivalent(item, offered) for item in existing):
        held.append(offered)
    return staged


def _reaction_record(
    record: dict,
    index: int,
    kind: str,
    bundle: BundleIndex,
    overlay: dict,
    source: dict,
    snapshot_path: Path,
    overlay_path: Path,
    report: Report,
    previous_target: str | None,
) -> str | None:
    targets: tuple[str, ...]
    if record.get("reaction_id"):
        targets = _explicit_target(record, bundle)
        if targets and not _matches_declared_channel(record, target=targets[0], bundle=bundle):
            report.review.append(
                _queued(
                    record, index, targets, "reaction", "reaction ID contradicts declared channel"
                )
            )
            return None
    else:
        targets = _equation_targets(record, bundle)
    if len(targets) != 1:
        reason = "no match" if not targets else "several matches"
        report.review.append(_queued(record, index, targets, "reaction", reason))
        return None

    target = targets[0]
    if previous_target is not None and target != previous_target:
        report.review.append(
            _queued(
                record,
                index,
                (previous_target, target),
                "reaction",
                "same input matched another target in this case",
            )
        )
        return None
    if record.get("channel_scope") == "total":
        report.review.append(
            _queued(
                record,
                index,
                targets,
                "reaction",
                "total process cannot be assigned to a product-resolved channel",
            )
        )
        return None
    dataset = _snapshot_dataset(record, source, kind, snapshot_path, overlay_path)
    candidate = bundle.reactions[target]
    if dataset is not None:
        if not reaction_declaration_matches(dataset.declared_target, candidate):
            # The matched target equation is the overlay reference; the author's
            # spelling remains in the dataset's original source declaration.
            dataset = replace(
                dataset, declared_target=dataset.declared_target | {"reaction": candidate.equation}
            )
        dataset = dataset_for_reaction(dataset, candidate)
    claim = _matched_reaction_claim(record, source, candidate, dataset)
    if reaction_record_candidate(claim).id != target:
        report.review.append(
            _queued(
                record,
                index,
                targets,
                "reaction",
                "reaction process or physical target is not identified by the declaration",
            )
        )
        return None
    staged, reason = _stage_reaction_payload(overlay, target, claim, dataset, overlay_path.parent)
    if staged is None:
        report.review.append(_queued(record, index, targets, "reaction", reason))
        return None
    overlay.clear()
    overlay.update(staged)
    return target


def _snapshot_dataset(
    record: dict,
    source: dict,
    kind: str,
    snapshot_path: Path,
    overlay_path: Path,
) -> NumericDataset | None:
    """Read only explicitly stated quantities and relocate their asset reference."""
    if not reaction_has_numeric_declaration(record):
        return None
    dataset = normalized_dataset(
        record,
        base=snapshot_path.parent,
        default_kind=kind,
        default_source=source,
    )
    if dataset.asset is not None:
        payload = relocated_asset_payload(dataset.asset, snapshot_path.parent, overlay_path.parent)
        dataset = replace(dataset, asset=replace(dataset.asset, reference=str(payload["path"])))
    return dataset


def _matched_reaction_claim(
    record: dict,
    source: dict,
    target: ReactionCandidate,
    dataset: NumericDataset | None,
) -> ReactionRecord:
    quantities = (dataset,) if dataset is not None else ()
    claim = parse_reaction_record(record, source, datasets=quantities)
    if claim is not None and not claim.is_observable and claim.equation_key == target.equation_key:
        return claim
    # The explicit bundle ID is a physical target reference. Keep the original
    # declaration separately from the physical context supplied by that reference.
    equation = target.equation_key
    states = tuple(
        parse_state_id(identifier)
        for identifier in sorted({term[0] for side in equation[2:] for term in side})
    )
    if any(state is None for state in states):
        raise ValueError(f"bundle reaction has an invalid state target: {target.id}")
    bound = tuple(state for state in states if state is not None)
    if claim is not None and claim.is_observable:
        return replace(
            claim,
            equation_key=equation,
            states=bound,
            family=target.family,
            process=target.process,
            stabilization=target.stabilization,
        )
    if claim is not None:
        by_physical_id = {physical_state_id(state.id): state.id for state in bound}
        aliases = {state.id: by_physical_id[physical_state_id(state.id)] for state in claim.states}
        return replace(
            claim,
            equation_key=equation,
            states=bound,
            transformation=bind_transformation_states(claim.transformation, aliases),
        )
    return normalized_reaction_record(
        record
        | {
            "type": record.get("type") or target.process,
            "family": record.get("family") or target.family,
            "stabilization": target.stabilization,
            "source_declaration": source_information(record, source)[1],
        },
        equation,
        bound,
        source,
        datasets=quantities,
    )


def _stage_reaction_payload(
    overlay: dict,
    target: str,
    claim: ReactionRecord,
    dataset: NumericDataset | None,
    base: Path,
) -> tuple[dict | None, str]:
    entry = dataset_payload(dataset) if dataset is not None else None
    # Stage both declarations together. A numerical collision must not leave
    # only its channel claim behind, or conversely drop a qualified threshold.
    staged = dict(overlay)
    held: list[dict] = []
    existing: list[NumericDataset] = []
    if dataset is not None:
        quantities = dict(staged.get("datasets") or {})
        staged["datasets"] = quantities
        held = list(quantities.get(target) or [])
        quantities[target] = held
        try:
            validate_numerical_targets(
                [(dataset.id, target)]
                + [
                    (numerical_record_id(item), identifier)
                    for identifier, entries in quantities.items()
                    for item in entries
                ]
            )
        except ValueError:
            return None, "numerical dataset ID is assigned to different physical targets"
        existing = [
            bind_dataset_target(normalized_dataset(item, base=base), identifier)
            for identifier, entries in quantities.items()
            for item in entries
            if numerical_record_id(item) == dataset.id
        ]
        if any(not scientific_datasets_equivalent(item, dataset) for item in existing):
            return None, "dataset id already exists"
    declaration = reaction_record_payload(claim)
    subjects = dict(staged.get("reaction_records") or {})
    staged["reaction_records"] = subjects
    claims = list(subjects.get(target) or [])
    subjects[target] = claims
    previous = [
        item
        for entries in subjects.values()
        for item in entries
        if item.get("id") == declaration["id"]
    ]
    if any(
        scientific_reaction_content(item) != scientific_reaction_content(declaration)
        for item in previous
    ):
        return None, "reaction record ID already has different content"
    if declaration not in previous:
        claims.append(declaration)
    # Preserve distinct acquisitions without overwriting their original declarations.
    if entry is not None and entry not in [dataset_payload(item) for item in existing]:
        held.append(entry)
    return staged, ""


def _terms(records: list[dict]) -> tuple[Term, ...]:
    return tuple(Term(str(item["species"]), float(item.get("n", 1.0))) for item in records)


def _explicit_target(record: dict, bundle: BundleIndex) -> tuple[str, ...]:
    identifier = str(record["reaction_id"])
    return (identifier,) if identifier in bundle.reactions else ()


def _equation_targets(record: dict, bundle: BundleIndex) -> tuple[str, ...]:
    parsed = parse_equation(str(record.get("reaction") or ""))
    targets = () if parsed is None else bundle.equations.get(physical_equation_key(parsed[0]), ())
    return tuple(
        target
        for target in targets
        if _matches_declared_channel(record, target=target, bundle=bundle)
    )


def _matches_declared_channel(record: dict, *, target: str, bundle: BundleIndex) -> bool:
    if record.get("reaction_target") not in {None, target}:
        return False
    candidate = bundle.reactions[target]
    if not reaction_declaration_matches(
        dataset_target_declaration(record), candidate, comparison=physical_equation_key
    ):
        return False
    properties = record.get("energy_properties")
    if isinstance(properties, dict) and properties.keys() & REACTION_OBSERVABLE_DEFINITIONS.keys():
        # The exact directional equation carries the observable. Registry
        # placement can additionally require selecting a process alias.
        return parse_equation(str(record.get("reaction") or "")) is not None
    stabilization = record.get("stabilization")
    if stabilization is None and candidate.process in {"attachment", "recombination"}:
        stabilization = "unspecified"
    return stabilization == candidate.stabilization


def _queued(
    record: dict,
    index: int,
    targets: tuple[str, ...],
    subject: str,
    reason: str,
) -> dict:
    return {
        "record": index,
        "subject": subject,
        "wrote": record.get("reaction") or record.get("reaction_id") or record.get("species"),
        "candidates": list(targets),
        "reason": reason,
        "original_record": deepcopy(record),
    }


def _read(path: Path, bundle: BundleIndex) -> dict:
    if not path.is_file():
        return {}
    document = yamlio.load(path.read_text(encoding="utf-8"))
    if document is None:
        document = {}
    if not isinstance(document, dict):
        raise ValueError("overlay must be a mapping")
    catalog = EvidenceCatalog.from_overlay(document, path.parent)
    for identifier, datasets in catalog.overlay_datasets.items():
        if identifier in bundle.reactions:
            for dataset in datasets:
                dataset_for_reaction(dataset, bundle.reactions[identifier])
    return document


def _digest(value: object) -> bool:
    return isinstance(value, str) and len(value) == 64 and set(value) <= set("0123456789abcdef")


def _validate_match_context(entry: dict) -> None:
    if not isinstance(entry.get("snapshot"), str) or not entry["snapshot"].strip():
        raise ValueError("matching case entries require a snapshot path")
    if not all(_digest(entry.get(key)) for key in ("snapshot_sha256", "result_sha256")):
        raise ValueError("matching case entries require snapshot and result SHA-256 references")
    if type(entry.get("record")) is not int or entry["record"] < 0:
        raise ValueError("matching case entries require a nonnegative record index")


def _read_case(directory: Path) -> tuple[dict, list[dict]]:
    """Open a new case or both products from one existing case."""
    if not directory.exists():
        return {}, []
    if not directory.is_dir():
        raise ValueError(f"matching case must be a directory: {directory}")
    if not any(directory.iterdir()):
        return {}, []
    path = directory / REVIEW_NAME
    if not (directory / OVERLAY_NAME).is_file() or not path.is_file():
        raise ValueError(
            f"existing matching case requires {OVERLAY_NAME} and {REVIEW_NAME}: {directory}"
        )
    document = yamlio.load(path.read_bytes())
    yamlio.mapping(document, "matching case", {"queue_version", "review", "matches"})
    if type(document.get("queue_version")) is not int or document["queue_version"] != 2:
        raise ValueError("unsupported matching case queue version")
    matches = document.get("matches")
    if not isinstance(matches, dict):
        raise ValueError("matching case requires an input-to-target mapping")
    for key, entry in matches.items():
        if (
            not _digest(key)
            or not isinstance(entry, dict)
            or not isinstance(entry.get("target"), str)
            or not entry["target"].strip()
        ):
            raise ValueError("invalid matched input or target in matching case")
        _validate_match_context(entry)
    return matches, _review_entries(document)


def _review_entries(document: dict) -> list[dict]:
    if not isinstance(document, dict) or not isinstance(document.get("review"), list):
        raise ValueError("review queue must contain a review list")
    entries = []
    for item in document["review"]:
        if not isinstance(item, dict) or not isinstance(item.get("original_record"), dict):
            raise ValueError("review queue entries require original_record mappings")
        if not isinstance(item.get("kind"), str) or not item["kind"].strip():
            raise ValueError("review queue entries require a nonempty kind")
        if not isinstance(item.get("source"), dict):
            raise ValueError("review queue source must be a mapping")
        _validate_match_context(item)
        entries.append(deepcopy(item))
    return entries


class _DeclarationDumper(yaml.SafeDumper):
    """A retry identifies the declared values regardless of YAML anchors or native emitter."""

    def ignore_aliases(self, data: object) -> bool:
        return True


def _queue_key(entry: dict) -> str:
    context = {name: entry[name] for name in ("kind", "source", "original_record")}
    encoded = yaml.dump(context, Dumper=_DeclarationDumper, sort_keys=True, allow_unicode=True)
    return sha256(encoded.encode()).hexdigest()


def _merge_queue(prior: list[dict], current: list[dict], accepted: list[str]) -> list[dict]:
    """Resolve only the same accepted input; keep other source declarations intact."""
    remaining = {_queue_key(entry): entry for entry in prior}
    for key in accepted:
        remaining.pop(key, None)
    for entry in current:
        remaining[_queue_key(entry)] = entry
    return list(remaining.values())


def _write_outputs(
    payloads: dict[Path, dict], assets: dict[Path, bytes | ScientificAssetFile] | None = None
) -> None:
    """Commit overlay and its queue together, restoring both on ordinary IO failure."""
    if assets and set(assets).intersection(path.resolve() for path in payloads):
        raise ValueError("overlay outputs must not overwrite a calculation asset")
    token = uuid4().hex
    staged: list[tuple[Path, Path, Path | None]] = []
    committed: list[tuple[Path, Path, Path | None]] = []
    created_dirs: set[Path] = set()
    preserve_backup = False
    try:
        content = (assets or {}) | {
            path: yamlio.dump(payload, sort_keys=False, allow_unicode=True).encode("utf-8")
            for path, payload in payloads.items()
        }
        for path, data in content.items():
            created_dirs.update(parent for parent in path.parents if not parent.exists())
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.exists() and not path.is_file():
                raise ValueError(f"ingest output is not a file: {path}")
            temporary = path.with_name(f".{path.name}.{token}.tmp")
            backup = path.with_name(f".{path.name}.{token}.backup") if path.is_file() else None
            staged.append((path, temporary, backup))
            with temporary.open("wb") as stream:
                write_asset_content(stream, data)
            if backup is not None:
                backup.write_bytes(path.read_bytes())
        try:
            for path, temporary, backup in staged:
                temporary.replace(path)
                committed.append((path, temporary, backup))
        except OSError as original:
            failures = _restore_outputs(committed)
            if failures:
                preserve_backup = True
                recovery = [str(backup) for _, _, backup in staged if backup is not None]
                raise OSError(
                    "ingest save failed and rollback was incomplete; recovery files: "
                    + ", ".join(recovery)
                ) from ExceptionGroup("ingest and rollback errors", [original, *failures])
            raise
    finally:
        for _, temporary, backup in staged:
            temporary.unlink(missing_ok=True)
            if backup is not None and not preserve_backup:
                backup.unlink(missing_ok=True)
        _discard_empty_directories(created_dirs)


def _discard_empty_directories(created: set[Path]) -> None:
    """A rolled-back first import must leave a new or empty case available for retry."""
    for directory in sorted(created, key=lambda p: len(p.parts), reverse=True):
        if directory.is_dir() and not any(directory.iterdir()):
            directory.rmdir()


def _restore_outputs(staged: list[tuple[Path, Path, Path | None]]) -> list[OSError]:
    failures = []
    for path, _, backup in reversed(staged):
        try:
            if backup is None:
                path.unlink(missing_ok=True)
            else:
                # Copy to a restore file: a failed restore must leave its
                # backup available for recovery.
                restore = backup.with_suffix(".restore")
                try:
                    restore.write_bytes(backup.read_bytes())
                    restore.replace(path)
                finally:
                    restore.unlink(missing_ok=True)
        except OSError as error:
            failures.append(error)
    return failures
