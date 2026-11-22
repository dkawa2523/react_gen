"""Normalize and index read-only evidence for generated candidates."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterable, Mapping
from copy import deepcopy
from dataclasses import dataclass, field, replace
from functools import cached_property
from pathlib import Path
from typing import TypeVar, cast

from reactgen import yamlio
from reactgen.balance import declares_nuclides
from reactgen.calculation_checks import checked_quantities
from reactgen.calculation_originals import archived_document
from reactgen.chemistry import (
    candidate_state,
    declared_state_target,
    parse_state_id,
    reaction_declaration_matches,
    reaction_family,
)
from reactgen.chemistry import parse_equation as parse_equation
from reactgen.data_requests import DataRequest
from reactgen.model import (
    CandidateSet,
    EquationKey,
    ReactionCandidate,
    ReactionKey,
    StateCandidate,
    StateKey,
    Term,
    reaction_id,
)
from reactgen.records import (
    STRUCTURE_IDENTITY,
    TIER_RANK,
    MolecularIdentity,
    NumericDataset,
    ReactionRecord,
    StateRecord,
    bind_dataset_target,
    calculation_record_reference,
    dataset_payload,
    evidence_tier,
    normalized_dataset,
    normalized_reaction_record,
    normalized_state_record,
    reaction_has_numeric_declaration,
    review_scope_covers,
    scientific_dataset_content,
    scientific_reaction_content,
    scientific_record_key,
    scientific_state_content,
    selectable_state_record_id,
    snapshot_content,
    state_record_payload,
    validate_numerical_targets,
)
from reactgen.registry import (
    Registry,
    molecular_identity_state,
    validate_reaction_record_targets,
)
from reactgen.registry import (
    registry_reaction_candidate as registry_reaction_candidate,
)
from reactgen.registry import (
    registry_state_candidate as registry_state_candidate,
)
from reactgen.scientific_assets import ScientificAsset, verified_asset
from reactgen.selection import DataSelection
from reactgen.structure import (
    StructureUnavailable,
    bind_physical_state,
    endpoint_structure_matches,
    physical_equation_key,
    physical_reaction_key,
    physical_state_id,
    physical_state_key,
    structure_key,
    unscoped_opaque_structure,
)
from reactgen.transformations import bind_transformation_states, combine_transformations

_OVERLAY_SECTIONS = {
    "datasets",
    "state_records",
    "reaction_records",
}

StateIdentityKey = tuple[tuple[tuple[str, int], ...], int]
_SourceOffer = tuple[ReactionRecord, ReactionCandidate, dict[str, StateCandidate]]


@dataclass(frozen=True)
class StateEvidence:
    match: str  # exact | compatible | ambiguous | none
    records: tuple[StateRecord, ...]
    selection: DataSelection | None = None
    target: str | None = None
    related_records: tuple[StateRecord, ...] = ()

    @property
    def preferred(self) -> StateRecord | None:
        return min(self.records, key=_state_preference) if self.records else None

    @property
    def sources(self) -> tuple[str, ...]:
        return tuple(sorted({record.label for record in self.records}))

    def unbound_molecular_records(self, target: str) -> tuple[StateRecord, ...]:
        """Retain measurements of specified graphs when the target is nominal."""
        return tuple(
            record
            for record in self.related_records
            if record.candidate.id == target
            and record.molecular_identity is not None
            and _active(record, False)
        )


@dataclass(frozen=True)
class ReactionEvidence:
    records: tuple[ReactionRecord, ...] = ()
    related_records: tuple[ReactionRecord, ...] = ()
    overlay_datasets: tuple[NumericDataset, ...] = ()
    structure_aliases: dict[str, str] = field(default_factory=dict)
    observable_records: tuple[ReactionRecord, ...] = ()
    observable_structure_aliases: dict[str, str] = field(default_factory=dict)
    selection: DataSelection | None = None
    target: str | None = None

    @property
    def exact_records(self) -> tuple[ReactionRecord, ...]:
        return tuple(
            record for record in self.records if record.channel_scope == "product_resolved"
        )

    @property
    def total_records(self) -> tuple[ReactionRecord, ...]:
        return tuple(record for record in self.records if record.channel_scope == "total")

    @property
    def related_channel_records(self) -> tuple[ReactionRecord, ...]:
        return tuple(record for record in self.related_records if not record.is_observable)

    @property
    def sources(self) -> tuple[str, ...]:
        found = {record.label for record in (*self.records, *self.related_channel_records)}
        found.update(
            dataset.source.get("citation")
            or dataset.source.get("source_id")
            or dataset.source.get("source_type")
            or "reviewed overlay"
            for dataset in self.overlay_datasets
        )
        return tuple(sorted(found))

    @property
    def datasets(self) -> tuple[NumericDataset, ...]:
        return tuple(dataset for record in self.records for dataset in record.datasets) + (
            self.overlay_datasets
        )

    @property
    def reviewed(self) -> bool:
        return any(record.reviewed_for("channel_assertion") for record in self.exact_records)


@dataclass(frozen=True, init=False)
class EvidenceCatalog:
    """An evidence snapshot whose records and indexes cannot diverge.

    Inputs and returned records are independent copies. To change evidence,
    construct or load a new catalog; mutating a retrieved record does not
    change this snapshot or its fingerprint. The fingerprint covers both
    normalized scientific records and the loaded source-file content.
    """

    _state_records: tuple[StateRecord, ...] = field(repr=False)
    _reaction_records: tuple[ReactionRecord, ...] = field(repr=False)
    _overlay_datasets: dict[str, tuple[NumericDataset, ...]] = field(repr=False)
    materials: frozenset[str]
    fingerprint: str = field(init=False)
    _source_fingerprint: str | None = field(repr=False)
    _state_index: dict[StateIdentityKey, tuple[StateRecord, ...]] = field(init=False, repr=False)
    _reaction_index: dict[EquationKey, tuple[ReactionRecord, ...]] = field(init=False, repr=False)
    _source_channel_ids: dict[str, str] = field(init=False, repr=False)
    _group_members: dict[str, tuple[str, ...] | None] = field(init=False, repr=False)
    _complete_groups: dict[str, StateRecord] = field(init=False, repr=False)

    def __init__(
        self,
        state_records: tuple[StateRecord, ...] | None = None,
        reaction_records: tuple[ReactionRecord, ...] | None = None,
        overlay_datasets: Mapping[str, tuple[NumericDataset, ...]] | None = None,
        materials: frozenset[str] = frozenset(),
        fingerprint: str | None = None,
        *,
        _state_records: tuple[StateRecord, ...] = (),
        _reaction_records: tuple[ReactionRecord, ...] = (),
        _overlay_datasets: Mapping[str, tuple[NumericDataset, ...]] | None = None,
        _source_fingerprint: str | None = None,
    ) -> None:
        """Construct a snapshot; ``fingerprint`` is a source-file base digest.

        The public attribute is the derived digest of this snapshot. Clone or
        update an existing snapshot with ``dataclasses.replace`` rather than
        passing its already-derived digest as a new source-file base.
        """
        # dataclasses.replace supplies stored fields; explicit public inputs
        # override them and rebuild the snapshot and both physical indexes.
        states_input = _state_records if state_records is None else state_records
        reactions_input = _reaction_records if reaction_records is None else reaction_records
        datasets_input = _overlay_datasets if overlay_datasets is None else overlay_datasets
        copied = deepcopy(
            (
                tuple(states_input),
                tuple(reactions_input),
                {target: tuple(records) for target, records in (datasets_input or {}).items()},
            )
        )
        bound_records, source_channel_ids = _bind_reaction_records(copied[1])
        snapshot = (
            copied[0],
            bound_records,
            {
                target: tuple(
                    bind_dataset_target(dataset, target)
                    if re.fullmatch(r"rxn_[0-9a-f]{12}", target)
                    else dataset
                    for dataset in records
                )
                for target, records in copied[2].items()
            },
        )
        validate_numerical_targets(
            (dataset.id, source_channel_ids.get(dataset.reaction_target, dataset.reaction_target))
            for dataset in (
                *(dataset for record in snapshot[1] for dataset in record.datasets),
                *(dataset for records in snapshot[2].values() for dataset in records),
            )
            if dataset.reaction_target is not None
        )
        object.__setattr__(self, "_state_records", snapshot[0])
        groups, complete_groups = _declared_group_members(snapshot[0])
        object.__setattr__(self, "_group_members", groups)
        object.__setattr__(self, "_complete_groups", complete_groups)
        object.__setattr__(self, "_reaction_records", snapshot[1])
        object.__setattr__(self, "_overlay_datasets", snapshot[2])
        object.__setattr__(self, "_source_channel_ids", source_channel_ids)
        object.__setattr__(self, "materials", frozenset(materials))
        source_fingerprint = fingerprint if fingerprint is not None else _source_fingerprint
        object.__setattr__(self, "_source_fingerprint", source_fingerprint)
        object.__setattr__(
            self,
            "fingerprint",
            _snapshot_fingerprint(*snapshot, frozenset(materials), source_fingerprint),
        )
        states: dict[StateIdentityKey, list[StateRecord]] = {}
        state_targets: dict[tuple, StateKey] = {}
        for state_record in self._state_records:
            identifier = selectable_state_record_id(state_record)
            state_identity = scientific_record_key(
                state_record_payload(state_record) | {"record_id": identifier}
            )
            state_target = physical_state_key(state_record.candidate)
            if state_identity in state_targets and state_targets[state_identity] != state_target:
                raise ValueError(
                    "scientific state record ID is assigned to different physical targets: "
                    f"{identifier}"
                )
            state_targets[state_identity] = state_target
            states.setdefault(_state_identity(state_record.candidate), []).append(state_record)
        reactions: dict[EquationKey, list[ReactionRecord]] = {}
        for reaction_record in self._reaction_records:
            key = _equation_lookup_key(reaction_record.equation_key)
            reactions.setdefault(key, []).append(reaction_record)
        object.__setattr__(
            self,
            "_state_index",
            {key: tuple(sorted(records, key=_state_preference)) for key, records in states.items()},
        )
        object.__setattr__(
            self,
            "_reaction_index",
            {
                key: tuple(
                    sorted(records, key=lambda item: (item.label, item.id, item.candidate_scope))
                )
                for key, records in reactions.items()
            },
        )

    @property
    def state_records(self) -> tuple[StateRecord, ...]:
        return deepcopy(self._state_records)

    @property
    def reaction_records(self) -> tuple[ReactionRecord, ...]:
        return deepcopy(self._reaction_records)

    def query(
        self, request: DataRequest, *, candidates: CandidateSet
    ) -> tuple[StateCandidate, StateEvidence] | tuple[ReactionCandidate, ReactionEvidence]:
        """Resolve a request against this snapshot using ordinary identity matching.

        This is record lookup, not scientific approval. Quantity qualification,
        conditions and source selection remain with the quantity evaluator.
        """
        if request.target in candidates.reactions:
            reaction = candidates.reactions[request.target]
            return reaction, self.reaction(reaction)
        state = candidates.states.get(request.target)
        aliases = self.verified_state_aliases()
        if state is None:
            state = aliases.get(request.target)
        if state is None:
            state = parse_state_id(request.target)
            if state is not None:
                state = aliases.get(state.id, state)
        if state is None:
            raise ValueError(
                f"data request target is not a known reaction or state: {request.target}"
            )
        return state, self.state(state)

    @property
    def overlay_datasets(self) -> dict[str, tuple[NumericDataset, ...]]:
        return deepcopy(self._overlay_datasets)

    def identified_graph_state(self, hypothesis: StateCandidate) -> StateCandidate | None:
        """Offer one independently supported resolved state for an edited graph."""
        try:
            graph = structure_key(hypothesis)
        except StructureUnavailable:
            return None
        if graph is None:
            return None
        forms: dict[StateKey, tuple[StateCandidate, list[StateRecord]]] = {}
        for record in self._state_index.get(_state_identity(hypothesis), ()):
            state = record.candidate
            if (
                record.status == "rejected"
                or state.phase != hypothesis.phase
                or state.state.kind == "composition"
                or state.state.resolution != "resolved"
            ):
                continue
            try:
                matched = _matching_state(hypothesis, record, exact=True)
                if matched is None or (
                    structure_key(matched) != graph
                    and not (
                        matched.structure is None
                        and endpoint_structure_matches(
                            physical_state_key(hypothesis), physical_state_key(matched)
                        )
                    )
                ):
                    continue
            except StructureUnavailable:
                continue
            group = forms.setdefault(physical_state_key(matched), (matched, []))
            group[1].append(record)
        identified = None
        for state, records in forms.values():
            support = [record for record in records if _supported_state(record)]
            if not support:
                continue
            if (
                identified is not None
                or state_existence_conflicts(records)
                or not any(record.candidate_scope == "nominate" for record in support)
            ):
                return None
            identified = state
        return deepcopy(bind_physical_state(identified, {})) if identified is not None else None

    def verified_state_aliases(self) -> dict[str, StateCandidate]:
        """Return independent copies of the verified candidate representatives."""
        return deepcopy(self._verified_state_aliases)

    @cached_property
    def _verified_state_aliases(self) -> dict[str, StateCandidate]:
        """Resolve named Registry states with a unique, reviewed, unlabelled graph."""
        offers: dict[str, dict[str, StateCandidate]] = {}
        for record in self._state_records:
            nominal = record.candidate
            identity = record.molecular_identity
            if (
                identity is None
                or nominal.phase != "gas"
                or nominal.state.resolution != "resolved"
                or nominal.state.kind == "composition"
                or not _supported_state(record)
                or record.candidate_scope != "nominate"
                or _molecular_nuclides(nominal, identity)
            ):
                continue
            explicit = molecular_identity_state(nominal, identity)
            if explicit is None:
                continue
            bound = bind_physical_state(explicit, {})
            offers.setdefault(nominal.id, {})[bound.id] = bound
        verified = {
            nominal: state
            for nominal, graphs in offers.items()
            if len(graphs) == 1 and nominal not in self._ambiguous_molecular_states
            for state in graphs.values()
            if not state_existence_conflicts(self.state(state).records)
        }
        # Transform a level together with its molecular ground reference. A
        # lone scoped level remains available when the case identifies its graph.
        return {
            name: state
            for name, state in verified.items()
            if state.state.kind == "ground" or _verified_ground_graph(state, verified)
        }

    @cached_property
    def _ambiguous_molecular_states(self) -> frozenset[str]:
        """Find nominal states with multiple qualified, unlabelled structure declarations."""
        forms: dict[str, set[str]] = {}
        records = (
            (record.candidate, record.molecular_identity)
            for record in self._state_records
            if _qualified_molecular_scope(record)
        )
        participants = (
            (state, record.molecular_identities.get(state.id))
            for record in self._reaction_records
            if _qualified_molecular_scope(record)
            for state in record.states
        )
        for state, identity in (*records, *participants):
            nominal = state.id.split(";structure=", 1)[0]
            explicit = (
                molecular_identity_state(state, identity, verify_graph=False) if identity else state
            )
            if (
                explicit is not None
                and (explicit.structure or "").startswith("smiles:")
                and not declares_nuclides(explicit)
            ):
                # Canonical spelling collapses graph aliases when available. Without
                # RDKit distinct declarations still cannot establish one graph.
                forms.setdefault(nominal, set()).add(physical_state_id(explicit.id))
        return frozenset(name for name, structures in forms.items() if len(structures) > 1)

    def molecularly_scoped_participants(self, record: ReactionRecord) -> set[str]:
        """Nominal source spellings which require a matching explicit representation."""
        return {
            state.id
            for state in record.states
            if state.id in record.molecular_identities
            and (
                state.id in self._ambiguous_molecular_states
                or _molecular_nuclides(state, record.molecular_identities[state.id])
            )
        }

    def declared_states(
        self,
        *,
        structural_context: Iterable[StateCandidate] = (),
        nomination_only: bool = False,
    ) -> tuple[StateCandidate, ...]:
        """Expose identities for reference, or only those offered to candidate discovery."""
        active = [
            record
            for record in self._state_records
            if _active(record, nomination_only)
            and (not nomination_only or self._defined_state(record.candidate))
            and (
                not nomination_only
                or not _molecular_nuclides(record.candidate, record.molecular_identity)
            )
        ]
        found = {record.candidate.id: record.candidate for record in active}
        for reaction in self._reaction_records:
            if _active(reaction, nomination_only) and (
                not nomination_only or all(map(self._defined_state, reaction.states))
            ):
                labelled = (
                    self.molecularly_scoped_participants(reaction) if nomination_only else set()
                )
                found.update(
                    (state.id, state) for state in reaction.states if state.id not in labelled
                )
        for record in active:
            for prop in record.properties.values():
                if prop.related_state is not None:
                    related = parse_state_id(prop.related_state)
                    if related is not None:
                        found.setdefault(related.id, related)
        scoped = self.scoped_molecular_states(structural_context, nomination_only=nomination_only)
        for group in scoped.values():
            found.update((state.id, state) for state in group)
        return deepcopy(tuple(self.with_members(found[key]) for key in sorted(found)))

    def with_members(self, state: StateCandidate) -> StateCandidate:
        """Attach known group members without changing the declared state identity."""
        members = self._group_members.get(physical_state_id(state.id))
        return replace(state, members=self._canonical_members(members)) if members else state

    def complete_group(self, state: StateCandidate) -> tuple[tuple[str, ...], StateRecord] | None:
        """Return an explicitly reviewed exhaustive definition, separate from known members."""
        key = physical_state_id(state.id)
        members = self._group_members.get(key)
        if members and (record := self._complete_groups.get(key)) is not None:
            return self._canonical_members(members), deepcopy(record)
        return None

    def _canonical_members(self, members: tuple[str, ...]) -> tuple[str, ...]:
        aliases = self._verified_state_aliases
        return tuple(
            sorted({aliases[member].id if member in aliases else member for member in members})
        )

    def _defined_state(self, state: StateCandidate) -> bool:
        if unscoped_opaque_structure(state):
            return False
        if state.state.resolution != "lumped":
            return True
        members = self._group_members.get(physical_state_id(state.id), ())
        if state.state.kind in {"electronic", "vibrational", "metastable", "resonant"}:
            return members is not None and bool(state.state.label or members)
        return members is not None

    def scoped_molecular_states(
        self, context: Iterable[StateCandidate], *, nomination_only: bool = False
    ) -> dict[str, tuple[StateCandidate, ...]]:
        """Project individually identified records onto a graph already in the case."""
        representatives: dict[str, StateCandidate] = {}
        for state in context:
            if (state.structure or "").startswith("smiles:"):
                representatives.setdefault(physical_state_id(state.id), state)
        if not representatives:
            return {}
        scopes = {_molecular_scope(state) for state in representatives.values()}
        inventories = {scope[:-1] for scope in scopes}
        found: dict[str, dict[str, StateCandidate]] = {}
        for record in self._state_records:
            nominal = record.candidate
            if (
                record.molecular_identity is None
                or not _active(record, nomination_only)
                or _molecular_scope(nominal)[:-1] not in inventories
            ):
                continue
            explicit = molecular_identity_state(nominal, record.molecular_identity)
            if explicit is not None and _molecular_scope(explicit) in scopes:
                state = bind_physical_state(explicit, representatives)
                found.setdefault(nominal.id, {})[state.id] = state
        return {
            nominal: tuple(states[key] for key in sorted(states))
            for nominal, states in found.items()
        }

    @classmethod
    def load(
        cls,
        registry_path: str | Path | None,
        overlay: str | Path | None = None,
        known: tuple[Path, ...] = (),
    ) -> EvidenceCatalog:
        sources: list[tuple[Path, str | None]] = []
        if registry_path is not None:
            sources.append((Path(registry_path), "registry"))
        sources.extend((path, "snapshot") for path in known)
        if overlay is not None:
            sources.append((Path(overlay), "overlay"))
        return cls._read_sources(sources)

    @classmethod
    def load_paths(cls, paths: tuple[Path, ...]) -> EvidenceCatalog:
        """Load explicit local Registry, snapshot and overlay inputs once.

        Source order never resolves competing evidence. Analysis remains
        read-only and performs no external acquisition or adoption.
        """
        return cls._read_sources(
            [(path, None) for path in sorted({Path(p).resolve() for p in paths})]
        )

    @classmethod
    def from_overlay(cls, document: dict, base: Path) -> EvidenceCatalog:
        """Validate an already-read overlay for inspection or explicit adoption."""
        unsupported = document.keys() - _OVERLAY_SECTIONS
        if unsupported:
            raise ValueError("unsupported overlay fields: " + ", ".join(sorted(unsupported)))
        return cls(
            tuple(_unique_states(_overlay_states(document))),
            tuple(_overlay_reactions(document, base)),
            _overlay_datasets(document, base),
        )

    @classmethod
    def _read_sources(cls, sources: list[tuple[Path, str | None]]) -> EvidenceCatalog:
        states: list[StateRecord] = []
        reactions: list[ReactionRecord] = []
        datasets: dict[str, list[NumericDataset]] = {}
        materials: set[str] = set()
        source_digests: dict[Path, bytes] = {}
        calculation_digests: dict[Path, str] = {}
        calculation_reports: dict[str, dict] = {}
        calculation_report_texts: dict[str, str] = {}
        registry_files: set[Path] = set()
        for path, kind in sources:
            if kind == "registry" or (kind is None and path.is_dir()):
                if kind is None and not (path / "species").is_dir():
                    raise ValueError(f"not a Registry directory: {path}")
                registry = Registry.load(path)
                states.extend(
                    _verified_calculation_records(
                        _registry_states(registry),
                        path,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
                reactions.extend(
                    _verified_calculation_records(
                        _registry_reactions(registry),
                        path,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
                materials.update(registry.materials)
                source_digests.update(registry.document_hashes)
                registry_files.update(file for file in path.rglob("*") if file.is_file())
                continue
            document, source_digests[path] = _read_source_document(path, kind)
            if kind == "snapshot" or (kind is None and "records" in document):
                snapshot_states, snapshot_reactions = _snapshot_records(path, document)
                states.extend(
                    _verified_calculation_records(
                        snapshot_states,
                        path.parent,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
                reactions.extend(
                    _verified_calculation_records(
                        snapshot_reactions,
                        path.parent,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
            elif kind == "overlay" or _OVERLAY_SECTIONS.intersection(document):
                unsupported = document.keys() - _OVERLAY_SECTIONS
                if unsupported:
                    raise ValueError(
                        "unsupported overlay fields: " + ", ".join(sorted(unsupported))
                    )
                states.extend(
                    _verified_calculation_records(
                        _overlay_states(document),
                        path.parent,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
                reactions.extend(
                    _verified_calculation_records(
                        _overlay_reactions(document, path.parent),
                        path.parent,
                        calculation_digests,
                        calculation_reports,
                        calculation_report_texts,
                    )
                )
                for target, records in _overlay_datasets(document, path.parent).items():
                    datasets.setdefault(target, []).extend(records)
            else:
                raise ValueError(f"unrecognized snapshot or overlay: {path}")
        # The normalized asset carries the byte observation from this read.
        # A second file read could hash different bytes from the declaration.
        for path, checksum in _asset_digests(
            [*(record.datasets for record in reactions), *datasets.values()]
        ):
            source_digests.setdefault(path, checksum)
        source_digests.update(
            (path, bytes.fromhex(digest)) for path, digest in calculation_digests.items()
        )
        source_digests.update(
            (file, hashlib.sha256(file.read_bytes()).digest())
            for file in registry_files - source_digests.keys()
        )
        digest = hashlib.sha256(b"".join(sorted(source_digests.values()))).hexdigest()
        return cls(
            tuple(_unique_states(states)),
            tuple(reactions),
            {target: tuple(records) for target, records in datasets.items()},
            frozenset(materials),
            digest,
        )

    def attested_candidates(
        self,
        surfaces: tuple[str, ...] = (),
        *,
        representatives: Mapping[str, StateCandidate] | None = None,
    ) -> list[tuple[ReactionCandidate, dict[str, StateCandidate]]]:
        """Group active product-resolved proposals by physical channel."""
        found: dict[str, list[_SourceOffer]] = {}
        for record in self._reaction_records:
            if (
                record.channel_scope != "product_resolved"
                or not _active(record, True)
                or not all(map(self._defined_state, record.states))
            ):
                continue
            surface = record.equation_key[1]
            if surface is not None and surface not in surfaces:
                continue
            reaction, states = _source_candidate(record, representatives or {})
            unresolved_alias = any(
                (representative := (representatives or {}).get(name)) is not None
                and representative.id != name
                for name in states
            )
            if unresolved_alias or self.molecularly_scoped_participants(record).intersection(
                states
            ):
                continue
            states = {identifier: self.with_members(state) for identifier, state in states.items()}
            found.setdefault(reaction.id, []).append((record, reaction, states))
        return deepcopy([_source_candidate_group(found[key]) for key in sorted(found)])

    def state(self, candidate: StateCandidate) -> StateEvidence:
        """Keep preferred matches and related targets separate; assess only the former."""
        records = self._state_index.get(_state_identity(candidate), ())
        blocked = (
            tuple(
                record
                for record in records
                if record.candidate.id == candidate.id and record.molecular_identity is not None
            )
            if candidate.id in self._ambiguous_molecular_states
            else ()
        )
        available = (
            tuple(record for record in records if record not in blocked) if blocked else records
        )
        exact = (
            tuple(record for record in available if _state_matches(candidate, record, exact=True))
            if self._defined_state(candidate)
            else ()
        )
        ambiguous = tuple(record for record in blocked if _active(record, False))
        compatible = tuple(
            record for record in available if _state_matches(candidate, record, exact=False)
        )
        match, selected = next(
            (
                (name, matches)
                for name, matches in (
                    ("exact", exact),
                    ("ambiguous", ambiguous),
                    ("compatible", compatible),
                )
                if matches
            ),
            ("none", ()),
        )
        return StateEvidence(
            match,
            deepcopy(selected),
            related_records=deepcopy(tuple(record for record in records if record not in selected)),
        )

    def reaction(self, candidate: ReactionCandidate) -> ReactionEvidence:
        offered = tuple(
            dataset_for_reaction(dataset, candidate)
            for dataset in self._overlay_datasets.get(candidate.id, ())
        )
        equation = candidate.equation_key
        physical = physical_equation_key(equation)
        possible = (
            (record, molecular_equation(record.equation_key, record.molecular_identities, equation))
            for record in self._reaction_index.get(_equation_lookup_key(equation), ())
            if record.family is None or record.family == candidate.family
        )
        matched = [
            (record, key) for record, key in possible if physical_equation_key(key) == physical
        ]
        exact: list[tuple[ReactionRecord, EquationKey]] = []
        related: list[tuple[ReactionRecord, EquationKey]] = []
        observables: list[tuple[ReactionRecord, EquationKey]] = []
        for record, key in matched:
            participants = {name for side in key[2:] for name, _ in side}
            applicable = all(map(self._defined_state, record.states)) and not (
                self.molecularly_scoped_participants(record) & participants
            )
            if (
                not applicable
                or record.process != candidate.process
                or record.stabilization != candidate.stabilization
            ):
                related.append((record, key))
            elif record.is_observable:
                observables.append((record, key))
            else:
                exact.append((record, key))
        return deepcopy(
            ReactionEvidence(
                tuple(record for record, _ in exact),
                tuple(record for record, _ in related),
                offered,
                _comparison_aliases(equation, (key for _, key in (*exact, *related))),
                tuple(record for record, _ in observables),
                _comparison_aliases(equation, (key for _, key in observables)),
            )
        )

    def validate_targets(self, candidates: CandidateSet) -> None:
        """Resolve candidate references before checking numerical physical identities.

        API callers may name their candidates independently of canonical physical
        IDs. Unused evidence references remain available for other analyses.
        """
        bindings = [
            (
                dataset.id,
                self._source_channel_ids.get(dataset.reaction_target, dataset.reaction_target),
            )
            for record in self._reaction_records
            for dataset in record.datasets
            if dataset.reaction_target is not None
        ]
        for reference, datasets in self._overlay_datasets.items():
            target = candidates.reactions.get(reference)
            for dataset in datasets:
                resolved = dataset_for_reaction(dataset, target) if target is not None else dataset
                if resolved.reaction_target is not None:
                    physical_id = (
                        reaction_id(physical_reaction_key(target))
                        if target is not None
                        else self._source_channel_ids.get(
                            resolved.reaction_target, resolved.reaction_target
                        )
                    )
                    bindings.append((resolved.id, physical_id))
        validate_numerical_targets(bindings)


def _active(record: StateRecord | ReactionRecord, nomination_only: bool) -> bool:
    if record.status in {"rejected", "conflicting"}:
        return False
    if not nomination_only:
        return True
    if record.candidate_scope != "nominate":
        return False
    if not isinstance(record, StateRecord) or not record.asserts_structure:
        return True
    if not record.reviewed_for(STRUCTURE_IDENTITY):
        return False
    try:
        return structure_key(record.candidate) is not None
    except StructureUnavailable:
        return False


def _supported_state(record: StateRecord) -> bool:
    return record.reviewed and record.existence == "confirmed" and bool(record.existence_source)


def _qualified_molecular_scope(record: StateRecord | ReactionRecord) -> bool:
    if not _active(record, False):
        return False
    if isinstance(record, StateRecord):
        return (
            _supported_state(record)
            or (record.asserts_structure and record.reviewed_for(STRUCTURE_IDENTITY))
            or any(prop.reviewed_for(name) for name, prop in record.properties.items())
        )
    return record.reviewed_for("channel_assertion") or any(
        prop.reviewed_for(name) for name, prop in record.energy_properties.items()
    )


def _verified_ground_graph(state: StateCandidate, verified: Mapping[str, StateCandidate]) -> bool:
    ground = candidate_state(state.composition, state.charge, phase=state.phase)
    reference = verified.get(ground.id)
    return reference is not None and reference.structure == state.structure


def state_existence_conflicts(records: Iterable[StateRecord]) -> bool:
    """Determine whether independent assertions conflict for one exact state."""
    assertions = set()
    for record in records:
        if record.status == "conflicting" and review_scope_covers(
            record.review_scope, "state_existence"
        ):
            return True
        if (
            record.reviewed
            and record.existence_source
            and record.existence in {"confirmed", "unbound"}
        ):
            assertions.add(record.existence)
    return len(assertions) > 1


def dataset_for_reaction(
    dataset: NumericDataset,
    target: ReactionCandidate,
    *,
    source: ReactionRecord | None = None,
) -> NumericDataset:
    """Identify an offered quantity's channel, without interpreting or approving its source."""
    raw_target = reaction_record_candidate(source) if source is not None else target
    if source is not None and raw_target.key != target.key:
        projected = molecular_equation(
            raw_target.equation_key, source.molecular_identities, target.equation_key
        )
        if raw_target.key[:5] != target.key[:5] or physical_equation_key(
            projected
        ) != physical_equation_key(target.equation_key):
            raise ValueError(f"dataset {dataset.id} declares a different physical reaction target")
        bound = dataset_for_reaction(dataset, raw_target)
        declaration = bound.declared_target.copy()
        if "reaction" in declaration:
            declaration["reaction"] = target.equation
        if "reaction_id" in declaration:
            declaration["reaction_id"] = reaction_id(target.key)
        dataset = replace(bound, reaction_target=None, declared_target=declaration)
    if not reaction_declaration_matches(dataset.declared_target, target):
        raise ValueError(f"dataset {dataset.id} declares a different physical reaction target")
    return bind_dataset_target(dataset, reaction_id(target.key))


def _bind_reaction_records(
    records: tuple[ReactionRecord, ...],
) -> tuple[tuple[ReactionRecord, ...], dict[str, str]]:
    targets: list[tuple[str, ReactionKey]] = []
    source_channel_ids: dict[str, str] = {}
    bound = []
    for record in records:
        reaction = reaction_record_candidate(record)
        if record.is_observable:
            # Ingestion may bind the same directional observable to an
            # installed process without changing what was calculated.
            relation = replace(
                reaction,
                family=reaction_family(record.equation_key),
                process="attested",
                stabilization=None,
            )
            targets.append((record.id, physical_reaction_key(relation)))
            bound.append(record)
            continue
        key = physical_reaction_key(reaction)
        targets.append((record.id, key))
        source_channel_ids[reaction.id] = reaction_id(key)
        datasets = tuple(dataset_for_reaction(dataset, reaction) for dataset in record.datasets)
        bound.append(replace(record, datasets=datasets) if datasets else record)
    validate_reaction_record_targets(targets)
    return tuple(bound), source_channel_ids


def _read_source_document(path: Path, kind: str | None) -> tuple[dict, bytes]:
    if not path.is_file():
        raise FileNotFoundError(f"{kind or 'evidence path'} not found: {path}")
    body = path.read_bytes()
    document = yamlio.load(body.decode("utf-8"))
    if kind == "overlay" and document is None:
        document = {}
    if not isinstance(document, dict):
        raise ValueError(f"{kind or 'evidence'} must be a mapping: {path}")
    return document, hashlib.sha256(body).digest()


_ScientificRecord = TypeVar("_ScientificRecord", StateRecord, ReactionRecord)


def _verified_calculation_records(
    records: Iterable[_ScientificRecord],
    base: Path,
    checked: dict[Path, str],
    calculation_reports: dict[str, dict],
    calculation_report_texts: dict[str, str],
) -> Iterable[_ScientificRecord]:
    for record in records:
        if not record.calculation_assets:
            yield record
            continue
        try:
            assets = []
            for asset in record.calculation_assets:
                path, content = verified_asset(asset, base, checked)
                if (
                    record.provenance.provider == "psi4_calculation"
                    and (
                        Path(asset.original_path or asset.path).suffix.lower() == ".json"
                        or (
                            record.provenance.collection
                            in {"gas_phase_electronic_terms", "gas_phase_mapped_barriers"}
                            and Path(asset.original_path or asset.path).name == "job.yaml"
                        )
                    )
                    and asset.sha256 not in calculation_reports
                ):
                    if content is None:
                        _, content = verified_asset(asset, base, {})
                    calculation_reports[asset.sha256] = _calculation_report(content)
                    if content is not None:
                        try:
                            calculation_report_texts[asset.sha256] = content.decode("utf-8")
                        except UnicodeDecodeError:
                            calculation_reports[asset.sha256] = {}
                assets.append(replace(asset, path=path.as_posix()))
        except ValueError as error:
            yield cast(_ScientificRecord, _unverified_calculation_record(record, str(error)))
            continue
        record = replace(record, calculation_assets=tuple(assets))
        record = cast(_ScientificRecord, _checked_endpoint_record(record, calculation_reports))
        yield replace(
            record,
            checked_quantities=checked_quantities(record, calculation_reports),
            calculation_reports={
                asset.sha256: calculation_report_texts[asset.sha256]
                for asset in assets
                if asset.sha256 in calculation_report_texts
            },
        )


def _checked_endpoint_record(
    record: StateRecord | ReactionRecord, reports: Mapping[str, dict]
) -> StateRecord | ReactionRecord:
    if not any(_is_endpoint_report(record, asset) for asset in record.calculation_assets):
        return record
    if series := _endpoint_series(record, reports):
        return replace(record, endpoint_series=series)
    declaration = record.source_declaration
    if isinstance(declaration, dict) and "quantity_components" in declaration:
        return _unverified_calculation_record(
            record, "declared endpoint quantity or stage differs from its original report"
        )
    return record


def _is_endpoint_report(record: StateRecord | ReactionRecord, asset: ScientificAsset) -> bool:
    return (
        record.provenance.provider == "psi4_calculation"
        and record.provenance.collection == "gas_phase_endpoints"
        and Path(asset.original_path or asset.path).name == "report.json"
    )


def _calculation_report(content: bytes | None) -> dict:
    if content is None:
        return {}
    try:
        report = archived_document(content)
    except ValueError:
        return {}
    return report if isinstance(report, dict) else {}


def _endpoint_series(
    record: StateRecord | ReactionRecord, reports: Mapping[str, dict]
) -> tuple[str, str, str] | None:
    """Bind one saved quantity to a checked original endpoint report and calculation stage."""
    source = record.source_declaration
    if not isinstance(source, dict):
        return None
    entry, stage = source.get("quantity_components"), source.get("calculation_stage", "baseline")
    if not isinstance(entry, dict) or stage not in ("baseline", "refined"):
        return None
    quantity = _endpoint_quantity(record, entry)
    if quantity is None:
        return None
    origins = {
        asset.sha256
        for asset in record.calculation_assets
        if _is_endpoint_report(record, asset)
        and _endpoint_stage_matches(reports[asset.sha256], entry, stage)
    }
    return (quantity, next(iter(origins)), stage) if len(origins) == 1 else None


def _endpoint_quantity(record: StateRecord | ReactionRecord, entry: dict) -> str | None:
    quantity, target = entry.get("quantity"), entry.get("target")
    if (
        not isinstance(quantity, str)
        or not isinstance(target, str)
        or entry.get("status") != "computed"
    ):
        return None
    if isinstance(record, StateRecord):
        prop = record.properties.get(quantity)
        if (
            prop is None
            or physical_state_id(target) != physical_state_id(record.id)
            or entry.get("related_state") != prop.related_state
        ):
            return None
    else:
        prop = record.energy_properties.get("delta_e_eV")
        parsed = parse_equation(target)
        if (
            quantity not in {"delta_e_eV", "dissociation_energy_eV"}
            or parsed is None
            or physical_equation_key(parsed[0]) != physical_equation_key(record.equation_key)
        ):
            return None
        quantity = "delta_e_eV"
    return (
        quantity
        if prop is not None
        and prop.method == "calculated"
        and prop.unit == "eV"
        and prop.value == entry.get("value")
        else None
    )


def _endpoint_stage_matches(report: dict, entry: dict, stage: str) -> bool:
    results = report.get("quantities")
    has_refinement = "electronic_model" in report
    if not isinstance(results, list) or (stage == "refined" and not has_refinement):
        return False
    return any(
        entry == result.get("baseline")
        if has_refinement and stage == "baseline"
        else entry
        == {
            key: value
            for key, value in result.items()
            if key not in {"baseline", "difference_from_baseline_eV"}
        }
        for result in results
        if isinstance(result, dict)
    )


def _unverified_calculation_record(
    record: StateRecord | ReactionRecord, reason: str
) -> StateRecord | ReactionRecord:
    """Retain a declaration for inspection without using its unverified values."""
    if isinstance(record, StateRecord):
        return replace(
            record,
            candidate_scope="reference_only",
            tier="imported",
            calculation_asset_error=reason,
            checked_quantities=frozenset(),
            properties={
                name: replace(prop, tier="imported") for name, prop in record.properties.items()
            },
            thermo=replace(record.thermo, tier="imported") if record.thermo is not None else None,
        )
    return replace(
        record,
        candidate_scope="reference_only",
        tier="imported",
        calculation_asset_error=reason,
        checked_quantities=frozenset(),
        energy_properties={
            name: replace(prop, tier="imported") for name, prop in record.energy_properties.items()
        },
        datasets=tuple(replace(dataset, tier="imported") for dataset in record.datasets),
    )


def _asset_digests(
    groups: list[list[NumericDataset] | tuple[NumericDataset, ...]],
) -> list[tuple[Path, bytes]]:
    return [
        (asset.local_path, bytes.fromhex(asset.sha256))
        for datasets in groups
        for dataset in datasets
        if (asset := dataset.asset) is not None and asset.local_path is not None and asset.sha256
    ]


def _registry_states(registry: Registry) -> list[StateRecord]:
    """Use only explicit independent scientific records from each state container."""
    return [item for species in registry.species.values() for item in species.records]


def _registry_reactions(registry: Registry) -> list[ReactionRecord]:
    found = []
    states_by_name = {
        name: registry_state_candidate(species) for name, species in registry.species.items()
    }
    identities = {
        states_by_name[name].id: species.molecular_identity
        for name, species in registry.species.items()
        if species.molecular_identity is not None
    }
    for reaction in (item for group in registry.channels.values() for item in group):
        candidate = registry.channel_locations[reaction.id][2]
        states = tuple(
            {
                states_by_name[term.species].id: states_by_name[term.species]
                for term in (*reaction.reactants, *reaction.products)
            }.values()
        )
        source = dict(reaction.source) or {"source_id": f"registry:{reaction.id}"}
        found.append(
            ReactionRecord(
                id=reaction.id,
                equation_key=candidate.equation_key,
                family=candidate.family,
                process=candidate.process,
                states=states,
                datasets=tuple(reaction.datasets),
                energy_properties=reaction.energy_properties,
                status=reaction.status,
                tier=evidence_tier(reaction.status),
                source=source,
                origin="registry",
                stabilization=reaction.stabilization,
                provenance=reaction.provenance,
                source_declaration=reaction.source_declaration,
                method=reaction.method,
                review_scope=reaction.review_scope,
                transformation=candidate.transformation,
                candidate_scope=reaction.candidate_scope,
                molecular_identities={
                    state.id: identities[state.id] for state in states if state.id in identities
                },
            )
        )
        found.extend(reaction.records)
    return found


def _snapshot_records(path: Path, document: dict) -> tuple[list[StateRecord], list[ReactionRecord]]:
    records, source_data, default_kind = snapshot_content(document)
    states: list[StateRecord] = []
    reactions: list[ReactionRecord] = []
    for index, record in enumerate(records):
        written = record.get("reaction")
        if not written:
            state = snapshot_state(record, source_data)
            if state is None:
                raise ValueError(
                    f"snapshot record {index} has an unidentified state target; "
                    "use ingest to retain unresolved declarations in its review queue"
                )
            states.append(state)
            continue
        datasets = (
            (
                normalized_dataset(
                    record,
                    base=path.parent,
                    default_kind=default_kind,
                    default_source=source_data,
                ),
            )
            if reaction_has_numeric_declaration(record)
            else ()
        )
        reaction = snapshot_reaction(record, source_data, datasets=datasets)
        if reaction is None:
            raise ValueError(
                f"snapshot record {index} has an unidentified reaction target; "
                "use ingest to retain unresolved declarations in its review queue"
            )
        reactions.append(reaction)
        if reaction.is_observable or reaction.status in {"rejected", "conflicting"}:
            continue
        states.extend(
            StateRecord(
                id=state.id,
                candidate=replace(
                    state,
                    origin="attested_only",
                    introduced_by=(f"snapshot:{path.stem}",),
                ),
                existence="unknown",
                source={key: value for key, value in reaction.source.items() if key != "record_id"},
                provenance=replace(reaction.provenance, record_id=None),
                source_declaration={
                    "derived_from_reaction": reaction.id,
                    "reaction_source": deepcopy(reaction.source),
                    "reaction_declaration": deepcopy(reaction.source_declaration),
                },
                origin="snapshot",
                candidate_scope=reaction.candidate_scope,
            )
            for state in reaction.states
        )
    return states, reactions


def snapshot_reaction(
    record: dict,
    default_source: dict | None = None,
    *,
    origin: str = "snapshot",
    base: Path | None = None,
    datasets: tuple[NumericDataset, ...] | None = None,
    preserved_record_id: bool = False,
) -> ReactionRecord | None:
    """Normalize the same physical reaction claim at every local data boundary."""
    parsed = parse_equation(str(record.get("reaction") or ""))
    if parsed is None:
        return None
    equation, states = parsed
    stated_third = record.get("third_body")
    if stated_third is not None and stated_third != equation[0]:
        raise ValueError("reaction record third_body contradicts its equation")
    equation = equation[0], record.get("surface"), equation[2], equation[3]
    if datasets is None:
        entries = record.get("datasets")
        if entries is not None:
            if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
                raise ValueError("reaction record datasets must be a list of records")
            datasets = tuple(normalized_dataset(item, base=base) for item in entries)
        elif preserved_record_id or not reaction_has_numeric_declaration(record):
            datasets = ()
        else:
            datasets = (normalized_dataset(record, base=base, default_source=default_source),)
    return normalized_reaction_record(
        record,
        equation,
        states,
        default_source,
        origin=origin,
        datasets=datasets,
        preserved_record_id=preserved_record_id,
    )


def reaction_record_candidate(record: ReactionRecord) -> ReactionCandidate:
    """Resolve a record's target; existence and data qualification are separate."""
    third_body, surface, reactants, products = record.equation_key
    candidate = ReactionCandidate(
        id="",
        reactants=tuple(Term(name, count) for name, count in reactants),
        products=tuple(Term(name, count) for name, count in products),
        family=record.family or reaction_family(record.equation_key),
        process=record.process,
        origin="attested_only",
        generation_rule=f"{record.origin}:{record.id}",
        depth=0,
        third_body=third_body,
        surface=surface,
        stabilization=record.stabilization,
        transformation=record.transformation,
    )
    return replace(candidate, id=reaction_id(candidate.key))


def _source_candidate(
    record: ReactionRecord, representatives: Mapping[str, StateCandidate]
) -> tuple[ReactionCandidate, dict[str, StateCandidate]]:
    candidate = reaction_record_candidate(record)
    bound = bound_molecular_participants(record, representatives)
    states = {
        state.id: bind_physical_state(bound.get(state.id, state), representatives)
        for state in record.states
    }
    aliases = {name: state.id for name, state in states.items() if state.id != name}
    if aliases:
        _, _, reactants, products = physical_equation_key(record.equation_key, aliases)
        candidate = replace(
            candidate,
            reactants=tuple(Term(*term) for term in reactants),
            products=tuple(Term(*term) for term in products),
            transformation=bind_transformation_states(record.transformation, aliases),
        )
        candidate = replace(candidate, id=reaction_id(candidate.key))
    return candidate, {state.id: state for state in states.values()}


def bound_molecular_participants(
    record: ReactionRecord, representatives: Mapping[str, StateCandidate]
) -> dict[str, StateCandidate]:
    """Find explicit representatives of the locally identified Registry participants."""
    if not record.molecular_identities:
        return {}
    structured = {
        state.id.split(";structure=", 1)[0]
        for state in representatives.values()
        if (state.structure or "").startswith("smiles:")
    }
    bound = {}
    for state in record.states:
        identity = record.molecular_identities.get(state.id)
        scoped = _molecular_nuclides(state, identity)
        if identity is None or (state.id not in structured and not scoped):
            continue
        if (explicit := molecular_identity_state(state, identity)) is None:
            continue
        representative = representatives.get(physical_state_id(explicit.id))
        if representative is not None or scoped:
            bound[state.id] = representative or explicit
    return bound


def _molecular_nuclides(state: StateCandidate, identity: MolecularIdentity | None) -> bool:
    return identity is not None and declares_nuclides(
        replace(state, structure="smiles:" + identity.smiles)
    )


def _molecular_scope(state: StateCandidate) -> tuple:
    key = physical_state_key(state)
    return key[0], key[1], key[5], key[6]


def molecular_reference_id(
    record: StateRecord,
    target: str,
    reference: str | None,
    *,
    aliases: Mapping[str, str] | None = None,
) -> str | None:
    """Bind a named endpoint to its verified representative in the actual state set."""
    if reference is not None and aliases is not None and reference in aliases:
        return aliases[reference]
    identity = record.molecular_identity
    if identity is None or reference is None or ";structure=" not in target:
        return reference
    related, bound = parse_state_id(reference), parse_state_id(target)
    if (
        related is None
        or bound is None
        or related.structure is not None
        or related.state.kind != "ground"
        or related.state.resolution != "resolved"
        or _molecular_scope(related)[:-1] != _molecular_scope(bound)[:-1]
    ):
        return reference
    explicit = molecular_identity_state(record.candidate, identity)
    if explicit is None or physical_state_key(explicit) != physical_state_key(bound):
        return reference
    projected = molecular_identity_state(related, identity, verify_graph=False)
    return physical_state_id(projected.id) if projected is not None else reference


def _comparison_aliases(equation: EquationKey, found: Iterable[EquationKey]) -> dict[str, str]:
    compared = [key for key in found if key != equation]
    return {
        state: normalized
        for key in (equation, *compared)
        if compared
        for side in key[2:]
        for state, _ in side
        if (normalized := physical_state_id(state)) != state
    }


def _equation_lookup_key(equation: EquationKey) -> EquationKey:
    """Group possible targets by the state axes that require no graph matching."""
    aliases = {
        name: name.split(";structure=", 1)[0]
        for side in equation[2:]
        for name, _ in side
        if ";structure=" in name
    }
    return physical_equation_key(equation, aliases)


def molecular_equation(
    equation: EquationKey,
    identities: Mapping[str, MolecularIdentity],
    target: EquationKey,
    *,
    saved_aliases: Mapping[str, str] | None = None,
) -> EquationKey:
    """Project only this Registry record's qualified nominal participants."""
    if not identities:
        return equation

    def comparison(identifier: str) -> str:
        if saved_aliases is not None:
            return saved_aliases.get(identifier, identifier)
        return physical_state_id(identifier)

    participant_ids = {
        comparison(name) for side in target[2:] for name, _ in side if ";structure=" in name
    }
    nominal_ids = {name.split(";structure=", 1)[0] for name in participant_ids}
    aliases = {}
    for name, identity in identities.items():
        if name not in nominal_ids:
            continue
        state = parse_state_id(name)
        if state is None:
            raise ValueError(f"invalid nominal molecular identity target: {name}")
        explicit = molecular_identity_state(state, identity, verify_graph=saved_aliases is None)
        if explicit is not None and comparison(explicit.id) in participant_ids:
            aliases[name] = explicit.id
    return physical_equation_key(equation, aliases)


def _source_candidate_group(
    offers: list[_SourceOffer],
) -> tuple[ReactionCandidate, dict[str, StateCandidate]]:
    # The representative names discovery provenance only. Each independently
    # qualified transformation can describe a different valid role mapping.
    _, candidate, states = min(offers, key=lambda offer: (offer[0].id, offer[0].label))
    reviewed_mapping = any(
        reaction.transformation and record.reviewed_for("channel_assertion")
        for record, reaction, _ in offers
    )
    mappings: dict[str, list[dict]] = {}
    for record, reaction, _ in offers:
        usable = (
            record.reviewed_for("channel_assertion")
            if reviewed_mapping
            else review_scope_covers(record.review_scope, "channel_assertion")
        )
        if usable and reaction.transformation:
            mappings.setdefault(record.id, []).append(reaction.transformation)
    transformations = combine_transformations(
        sorted(
            (
                choices[0]
                for choices in mappings.values()
                if all(choice == choices[0] for choice in choices)
            ),
            key=_encode_declaration,
        )
    )
    return replace(candidate, transformation=transformations), states


def snapshot_state(
    record: dict,
    default_source: dict[str, str],
    *,
    preserved_record_id: bool = False,
) -> StateRecord | None:
    written = record.get("species")
    candidate = declared_state_target(str(written), record) if written else None
    if candidate is None:
        return None
    return snapshot_state_record(
        record, candidate, default_source, preserved_record_id=preserved_record_id
    )


def snapshot_state_record(
    record: dict,
    candidate: StateCandidate,
    default_source: dict[str, str],
    *,
    preserved_record_id: bool = False,
) -> StateRecord:
    """Normalize the payload for a target resolved from the same declaration."""
    candidate = replace(
        candidate,
        origin="attested_only",
        introduced_by=("snapshot",),
    )
    return normalized_state_record(
        record, candidate, default_source, preserved_record_id=preserved_record_id
    )


def _overlay_states(overlay: dict) -> list[StateRecord]:
    """Keep each source declaration intact; quantity selection handles alternatives."""
    records: list[StateRecord] = []
    grouped = _overlay_mapping(overlay, "state_records")
    for state_id, entries in sorted(grouped.items()):
        if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
            raise ValueError("overlay.state_records entries must be lists of scientific records")
        for entry in entries:
            if entry.get("species") not in {None, state_id}:
                raise ValueError("overlay state record contradicts its target ID")
            incoming = snapshot_state({"species": state_id, **entry}, {}, preserved_record_id=True)
            if incoming is None:
                raise ValueError(f"overlay state record has an invalid target: {state_id}")
            records.append(replace(incoming, origin="overlay"))
    return records


def _overlay_datasets(
    overlay: dict,
    base: Path | None,
) -> dict[str, tuple[NumericDataset, ...]]:
    grouped = _overlay_mapping(overlay, "datasets")
    found = {}
    for reaction_id_, items in grouped.items():
        if not isinstance(items, list) or any(not isinstance(item, dict) for item in items):
            raise ValueError("overlay.datasets entries must be lists of numeric records")
        found[reaction_id_] = tuple(
            normalized_dataset(
                item,
                base=base,
            )
            for item in items
        )
    return found


def _overlay_mapping(overlay: dict, name: str) -> dict:
    """Validate current target-indexed sections before interpreting scientific records."""
    value = overlay.get(name)
    if value is None:
        return {}
    if not isinstance(value, dict) or any(
        not isinstance(target, str) or not target.strip() for target in value
    ):
        raise ValueError(f"overlay.{name} must be a mapping with nonempty target IDs")
    return value


def _overlay_reactions(overlay: dict, base: Path | None) -> list[ReactionRecord]:
    grouped = _overlay_mapping(overlay, "reaction_records")
    found = []
    for target, entries in sorted(grouped.items()):
        if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
            raise ValueError("overlay.reaction_records entries must be lists of scientific records")
        for entry in entries:
            if "datasets" in entry:
                raise ValueError("reaction_records use overlay.datasets for numerical records")
            record = snapshot_reaction(entry, origin="overlay", base=base, preserved_record_id=True)
            if record is None or reaction_record_candidate(record).id != target:
                raise ValueError("overlay reaction record contradicts its target ID")
            found.append(record)
    return found


def _state_matches(candidate: StateCandidate, record: StateRecord, *, exact: bool) -> bool:
    exact = exact or record.asserts_structure
    found = _matching_state(candidate, record, exact)
    if found is None:
        return False
    if found.composition != candidate.composition or found.charge != candidate.charge:
        return False
    if found.phase != candidate.phase and (
        exact or "unknown" not in {found.phase, candidate.phase}
    ):
        return False
    if (exact or (found.structure is not None and candidate.structure is not None)) and (
        physical_state_key(found)[-1] != physical_state_key(candidate)[-1]
    ):
        return False
    if found.state.kind == candidate.state.kind and found.state.label == candidate.state.label:
        return not exact or found.state.resolution == candidate.state.resolution
    if exact or candidate.state.resolution != "lumped":
        return False
    if candidate.state.kind == "electronic":
        return found.state.kind in {"electronic", "metastable", "resonant", "resolved"}
    if candidate.state.kind in {"metastable", "resonant"}:
        return found.state.kind == "electronic" and found.state.resolution == "lumped"
    if candidate.state.kind == "vibrational":
        return found.state.kind == "resolved" and found.state.label.startswith("v")
    return False


def _matching_state(
    candidate: StateCandidate, record: StateRecord, exact: bool
) -> StateCandidate | None:
    found = record.candidate
    identity = record.molecular_identity
    if candidate.structure is not None and identity is not None:
        return molecular_identity_state(found, identity) or found
    if exact and _molecular_nuclides(found, identity):
        # A nominal spelling cannot adopt the property of an explicitly labelled specimen.
        return None
    return found


def _state_preference(record: StateRecord) -> tuple[int, int, int, str, str, str]:
    assertion = (
        record.reviewed
        and record.existence_source is not None
        and record.existence not in {"unknown", "hypothetical"}
    )
    origin_rank = {"registry": 0, "overlay": 1, "snapshot": 2}.get(record.origin, 3)
    return (
        0 if assertion else 1,
        TIER_RANK.get(record.tier, 5),
        origin_rank,
        record.id,
        record.label,
        record.candidate_scope,
    )


def _state_identity(candidate: StateCandidate) -> StateIdentityKey:
    return (tuple(sorted(candidate.composition.items())), candidate.charge)


def _unique_states(records: list[StateRecord]) -> list[StateRecord]:
    """Remove identical declarations without merging independent scientific records."""
    found: dict[tuple, list[StateRecord]] = {}
    for record in records:
        group = found.setdefault(record.candidate.key, [])
        if record not in group:
            group.append(record)
    return [record for group in found.values() for record in group]


def _declared_group_members(
    records: tuple[StateRecord, ...],
) -> tuple[dict[str, tuple[str, ...] | None], dict[str, StateRecord]]:
    """Separate positive membership declarations from reviewed exhaustive definitions.

    Partial lists do not deny omitted members. Only independently qualified
    exhaustive definitions can contradict an existing exhaustive definition;
    other declarations remain available in their original records.
    """
    active = tuple(record for record in records if _active(record, False))
    targets: dict[str, dict[str, StateCandidate]] = {}
    known: dict[str, set[str]] = {}
    exhaustive: dict[str, dict[tuple[str, ...], list[StateRecord]]] = {}
    for record in active:
        state = record.candidate
        targets.setdefault(record.id, {})[state.id] = state
    for record in active:
        group = record.candidate
        if group.state.resolution != "lumped" or not record.members:
            continue
        members = {
            member
            for identifier in record.members
            if (member := _resolved_group_member(group, identifier, targets.get(identifier)))
            is not None
        }
        if not members:
            continue
        key = physical_state_id(group.id)
        known.setdefault(key, set()).update(members)
        if (
            len(members) == len(record.members)
            and "state_membership_complete" in record.review_scope
            and record.reviewed_for("state_membership_complete")
        ):
            exhaustive.setdefault(key, {}).setdefault(tuple(sorted(members)), []).append(record)
    definitions: dict[str, tuple[str, ...] | None] = {
        key: tuple(sorted(members)) for key, members in known.items()
    }
    complete: dict[str, StateRecord] = {}
    for key, alternatives in exhaustive.items():
        if len(alternatives) != 1:
            # Competing exhaustive ranges cannot nominate the same physical group.
            definitions[key] = None
            continue
        exhaustive_members, declarations = next(iter(alternatives.items()))
        definitions[key] = exhaustive_members
        complete[key] = min(declarations, key=calculation_record_reference)
    return definitions, complete


def _resolved_group_member(
    group: StateCandidate, identifier: str, candidates: dict[str, StateCandidate] | None
) -> str | None:
    if candidates and len(candidates) != 1:
        return None
    member = next(iter(candidates.values())) if candidates else parse_state_id(identifier)
    if (
        member is None
        or member.id == group.id
        or member.state.resolution != "resolved"
        or member.composition != group.composition
        or member.charge != group.charge
        or member.phase != group.phase
        or physical_state_key(member)[-1] != physical_state_key(group)[-1]
    ):
        return None
    return physical_state_id(member.id)


def _encode_declaration(value: object) -> str:
    return json.dumps(value, sort_keys=True, ensure_ascii=True, default=str)


def _snapshot_fingerprint(
    states: tuple[StateRecord, ...],
    reactions: tuple[ReactionRecord, ...],
    datasets: dict[str, tuple[NumericDataset, ...]],
    materials: frozenset[str],
    source_fingerprint: str | None,
) -> str:
    """Identify the actual snapshot, including explicit in-memory evidence updates.

    Sorting removes input order, and the existing science-content views keep
    asset storage paths out when saved checksums identify the bytes. This
    operation never reads assets: evaluation verifies their current integrity.
    """

    def numeric_content(records: tuple[NumericDataset, ...]) -> list[str]:
        return sorted(
            _encode_declaration(scientific_dataset_content(dataset_payload(record)))
            for record in records
        )

    content = {
        "states": sorted(
            _encode_declaration(
                {
                    "id": record.id,
                    "record_id": record.record_id,
                    "content": scientific_state_content(record),
                    **(
                        {"candidate_scope": record.candidate_scope}
                        if record.candidate_scope != "nominate"
                        else {}
                    ),
                    **(
                        {"molecular_identity": record.molecular_identity}
                        if record.molecular_identity is not None
                        else {}
                    ),
                }
            )
            for record in states
        ),
        "reactions": sorted(
            _encode_declaration(
                {
                    "content": scientific_reaction_content(record),
                    "datasets": numeric_content(record.datasets),
                    **(
                        {"candidate_scope": record.candidate_scope}
                        if record.candidate_scope != "nominate"
                        else {}
                    ),
                    **(
                        {"molecular_identities": record.molecular_identities}
                        if record.molecular_identities
                        else {}
                    ),
                }
            )
            for record in reactions
        ),
        "overlay_datasets": {
            target: numeric_content(records) for target, records in datasets.items()
        },
        "materials": sorted(materials),
        "source_files": source_fingerprint,
    }
    return hashlib.sha256(_encode_declaration(content).encode("utf-8")).hexdigest()
