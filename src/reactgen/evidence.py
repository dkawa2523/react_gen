"""Normalize and index read-only evidence for generated candidates."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Callable, Iterable, Mapping
from copy import deepcopy
from dataclasses import dataclass, field, replace
from functools import cached_property
from pathlib import Path
from typing import TypeVar, cast

from reactgen import chemistry, yamlio
from reactgen import registry as _registry
from reactgen.balance import declares_nuclides
from reactgen.calculation_checks import check_calculation
from reactgen.calculation_originals import archived_document, calculation_target_states, has_asset
from reactgen.chemistry import (
    candidate_state,
    declared_state_target,
    parse_state_id,
    reaction_family,
)
from reactgen.data_requests import DataRequest, owned_value
from reactgen.model import (
    CandidateSet,
    EquationKey,
    ReactionCandidate,
    ReactionDeclaration,
    ReactionKey,
    StateCandidate,
    StateKey,
    Term,
    reaction_id,
)
from reactgen.process import (
    canonical_event_reaction,
    reaction_declaration_matches,
    retained_event_equivalence,
)
from reactgen.record_codec import saved_scientific_record
from reactgen.record_index import reaction_dataset_records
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
    normalized_state_record,
    parse_reaction_record,
    reaction_has_numeric_declaration,
    review_scope_covers,
    scientific_dataset_content,
    scientific_reaction_content,
    scientific_record_key,
    scientific_state_content,
    selectable_state_record_id,
    snapshot_content,
    state_record_content,
    state_record_payload,
    validate_numerical_targets,
)
from reactgen.registry import (
    Registry,
    molecular_identity_state,
    validate_reaction_record_targets,
)
from reactgen.scientific_assets import document_references, verified_asset
from reactgen.selection import DataSelection
from reactgen.structure import (
    StructureUnavailable,
    bind_equation_key,
    bind_physical_state,
    bind_reaction_states,
    endpoint_structure_matches,
    level_representatives,
    physical_equation_key,
    physical_reaction_key,
    physical_state_id,
    physical_state_key,
    same_fully_assigned_level,
    saved_structure_alias_matches,
    state_reference_id,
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
_EvidenceRecord = TypeVar("_EvidenceRecord", StateRecord, ReactionRecord, NumericDataset)


@dataclass(frozen=True)
class EvidenceInput:
    """A file observation from loading scientific input, for execution provenance."""

    path: Path
    sha256: str

    def document(self) -> dict[str, str]:
        return {"path": str(self.path), "sha256": self.sha256}


@dataclass(frozen=True)
class StateEvidence:
    match: str  # exact | compatible | ambiguous | none
    records: tuple[StateRecord, ...]
    selection: DataSelection | None = None
    target: str | None = None
    related_records: tuple[StateRecord, ...] = ()
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = field(
        default=None, repr=False
    )
    charge_pairs: Mapping[str, Mapping] | None = field(default=None, repr=False)

    def __post_init__(self) -> None:
        for name in ("source_bindings", "charge_pairs"):
            if (value := getattr(self, name)) is not None:
                object.__setattr__(self, name, owned_value(value))
        object.__setattr__(
            self,
            "records",
            _qualified_view_records(self.records, self.source_bindings)
            if self.match == "exact"
            else _raw_view_records(self.records),
        )
        object.__setattr__(self, "related_records", _raw_view_records(self.related_records))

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
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = field(
        default=None, repr=False
    )

    def __post_init__(self) -> None:
        if self.source_bindings is not None:
            object.__setattr__(self, "source_bindings", owned_value(self.source_bindings))
        for name in ("records", "observable_records"):
            object.__setattr__(
                self, name, _qualified_view_records(getattr(self, name), self.source_bindings)
            )
        object.__setattr__(self, "related_records", _raw_view_records(self.related_records))
        for name in ("overlay_datasets", "structure_aliases", "observable_structure_aliases"):
            object.__setattr__(self, name, deepcopy(getattr(self, name)))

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
    change this snapshot or its fingerprint. The fingerprint covers scientific
    declarations and observed asset integrity. Original files and exact byte
    observations are recorded separately as execution provenance.
    """

    _state_records: tuple[StateRecord, ...] = field(repr=False)
    _reaction_records: tuple[ReactionRecord, ...] = field(repr=False)
    _state_definitions: tuple[StateCandidate, ...] = field(repr=False)
    _overlay_datasets: dict[str, tuple[NumericDataset, ...]] = field(repr=False)
    materials: frozenset[str]
    fingerprint: str = field(init=False)
    input_files: tuple[EvidenceInput, ...] = field(repr=False)
    _state_index: dict[StateIdentityKey, tuple[StateRecord, ...]] = field(init=False, repr=False)
    _reaction_index: dict[EquationKey, tuple[ReactionRecord, ...]] = field(init=False, repr=False)
    _source_channel_ids: dict[str, str] = field(init=False, repr=False)

    def __init__(
        self,
        state_records: tuple[StateRecord, ...] = (),
        reaction_records: tuple[ReactionRecord, ...] = (),
        overlay_datasets: Mapping[str, tuple[NumericDataset, ...]] | None = None,
        materials: frozenset[str] = frozenset(),
        *,
        input_files: tuple[EvidenceInput, ...] = (),
        state_definitions: tuple[StateCandidate, ...] = (),
    ) -> None:
        """Construct one scientific snapshot from typed declarations."""
        copied = deepcopy(
            (
                tuple(state_records),
                tuple(reaction_records),
                {target: tuple(records) for target, records in (overlay_datasets or {}).items()},
                tuple(state_definitions),
            )
        )
        copied_states = _unique_declarations(
            (_record_declaration(record) for record in copied[0]),
            lambda record: record.candidate.key,
            lambda record: record.calculation_reports,
        )
        copied_reactions = _unique_declarations(
            (_record_declaration(record) for record in copied[1]),
            lambda record: (record.id, record.equation_key),
            lambda record: (
                record.calculation_reports,
                tuple(_table_file(dataset) for dataset in record.datasets),
            ),
        )
        definitions = _normalize_state_definitions(copied[3])
        bound_records, source_channel_ids = _bind_reaction_records(copied_reactions)
        snapshot = (
            copied_states,
            bound_records,
            {
                target: _unique_declarations(
                    (
                        bind_dataset_target(dataset, target)
                        if re.fullmatch(r"rxn_[0-9a-f]{12}", target)
                        else dataset
                        for dataset in records
                    ),
                    lambda dataset: dataset.id,
                    _table_file,
                )
                for target, records in copied[2].items()
            },
        )
        numerical_records = (
            *(dataset for record in snapshot[1] for dataset in record.datasets),
            *(dataset for records in snapshot[2].values() for dataset in records),
        )
        validate_numerical_targets(
            (dataset.id, source_channel_ids.get(dataset.reaction_target, dataset.reaction_target))
            for dataset in numerical_records
            if dataset.reaction_target is not None
        )
        object.__setattr__(self, "_state_records", snapshot[0])
        object.__setattr__(self, "_reaction_records", snapshot[1])
        object.__setattr__(self, "_state_definitions", definitions)
        object.__setattr__(self, "_overlay_datasets", snapshot[2])
        object.__setattr__(self, "_source_channel_ids", source_channel_ids)
        object.__setattr__(self, "materials", frozenset(materials))
        observed_inputs = set(input_files)
        observed_inputs.update(
            EvidenceInput(*asset.observed_input)
            for dataset in numerical_records
            if (asset := dataset.asset) is not None and asset.observed_input is not None
        )
        object.__setattr__(
            self,
            "input_files",
            tuple(sorted(observed_inputs, key=lambda item: (str(item.path), item.sha256))),
        )
        object.__setattr__(
            self,
            "fingerprint",
            _snapshot_fingerprint(*snapshot, frozenset(materials), definitions),
        )
        states: dict[StateIdentityKey, list[StateRecord]] = {}
        state_targets: dict[tuple, StateCandidate] = {}
        for state_record in self._state_records:
            identifier = selectable_state_record_id(state_record)
            state_identity = _state_source_identity(state_record)
            previous = state_targets.get(state_identity)
            if previous is not None and previous.key[:-1] != state_record.candidate.key[:-1]:
                raise ValueError(
                    "scientific state record ID is assigned to different physical targets: "
                    f"{identifier}"
                )
            state_targets[state_identity] = state_record.candidate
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

    def provider_origins(self) -> set[tuple[str, str | None]]:
        """Scientific provenance labels present in the loaded declarations, before selection."""
        origins = []
        for state in self._state_records:
            origins.append(state.provenance)
            origins.extend(value.provenance for value in state.properties.values())
            if state.thermo is not None:
                origins.append(state.thermo.provenance)
        for reaction in self._reaction_records:
            origins.append(reaction.provenance)
            origins.extend(value.provenance for value in reaction.energy_properties.values())
            origins.extend(dataset.provenance for dataset in reaction.datasets)
        for datasets in self._overlay_datasets.values():
            origins.extend(dataset.provenance for dataset in datasets)
        return {(source.provider, source.collection) for source in origins if source.provider}

    @property
    def state_records(self) -> tuple[StateRecord, ...]:
        """Return owned source declarations, without evaluating numerical models."""
        return deepcopy(self._state_records)

    @property
    def reaction_records(self) -> tuple[ReactionRecord, ...]:
        """Return owned source declarations, without evaluating numerical models."""
        return deepcopy(self._reaction_records)

    @property
    def state_definitions(self) -> tuple[StateCandidate, ...]:
        """Return explicit model identities, independently of scientific records."""
        return deepcopy(self._state_definitions)

    @cached_property
    def _state_definition_keys(self) -> frozenset[StateKey]:
        return frozenset(state.key for state in self._state_definitions)

    def _nominates_state(self, record: StateRecord) -> bool:
        """A model definition can use qualified reference records without changing their role."""
        return (
            record.candidate_scope == "nominate"
            or record.candidate.key in self._state_definition_keys
        )

    def query(
        self, request: DataRequest, *, candidates: CandidateSet
    ) -> tuple[StateCandidate, StateEvidence] | tuple[ReactionCandidate, ReactionEvidence]:
        """Resolve a request against this snapshot using ordinary identity matching.

        This is record lookup, not scientific approval. Quantity qualification,
        conditions and source selection remain with the quantity evaluator.
        """
        if request.target in candidates.reactions:
            reaction = candidates.reactions[request.target]
            return reaction, self.reaction(reaction, candidates=candidates)
        state = candidates.states.get(request.target)
        aliases = self.verified_state_aliases((request.target,))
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
                or state.identity_scope == "composition"
                or state.state.scope not in {"level", "term"}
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
                or not any(self._nominates_state(record) for record in support)
            ):
                return None
            identified = state
        return deepcopy(bind_physical_state(identified, {})) if identified is not None else None

    def verified_state_aliases(
        self, targets: Iterable[str] | None = None
    ) -> dict[str, StateCandidate]:
        """Resolve the requested named states and their molecular ground references.

        Name filtering precedes graph interpretation. Unrelated declarations
        therefore do not require an optional graph engine for an atomic query.
        Omitting targets explicitly asks to inspect every named declaration.
        """
        requested = None if targets is None else tuple(targets)
        wanted = (
            None if requested is None else {name.split(";structure=", 1)[0] for name in requested}
        )
        names = {
            record.candidate.id
            for record in self._state_records
            if wanted is None or record.candidate.id.split(";structure=", 1)[0] in wanted
        }
        names.update(
            state.id
            for state in self._state_definitions
            if wanted is None or state.id.split(";structure=", 1)[0] in wanted
        )
        grounds = {
            candidate_state(state.composition, state.charge, phase=state.phase).id
            for name in names
            if (state := parse_state_id(name)) is not None and state.state.kind != "ground"
        }
        verified = {
            name: state
            for name in names | grounds
            if (state := self._verified_state_alias(name)) is not None
        }
        verified = {
            name: state
            for name, state in verified.items()
            if state.state.kind == "ground" or _verified_ground_graph(state, verified)
        }
        finite = requested if requested is not None else tuple(names)
        points = tuple(state for name in finite if (state := parse_state_id(name)) is not None)
        return deepcopy(level_representatives(points, verified))

    def state_alias_records(self, aliases: Mapping[str, str]) -> tuple[StateRecord, ...]:
        """Retain the original identity declarations for aliases actually consumed by a query."""
        return deepcopy(
            tuple(record for record in self._state_records if record.candidate.id in aliases)
        )

    @cached_property
    def _verified_alias_cache(self) -> dict[str, StateCandidate | None]:
        return {}

    def _verified_state_alias(self, name: str) -> StateCandidate | None:
        if name in self._verified_alias_cache:
            return self._verified_alias_cache[name]
        offers: dict[str, StateCandidate] = {}
        for record in self._state_records:
            nominal = record.candidate
            identity = record.molecular_identity
            if (
                nominal.id != name
                or identity is None
                or nominal.phase != "gas"
                or nominal.state.scope not in {"level", "term"}
                or nominal.identity_scope == "composition"
                or not _supported_state(record)
                or not self._nominates_state(record)
                or _molecular_nuclides(nominal, identity)
            ):
                continue
            explicit = molecular_identity_state(nominal, identity)
            if explicit is None:
                continue
            bound = bind_physical_state(explicit, {})
            offers[bound.id] = bound
        state = next(iter(offers.values())) if len(offers) == 1 else None
        if state is not None and (
            self._molecular_state_ambiguous(name)
            or state_existence_conflicts(
                record
                for record in self._state_index.get(_state_identity(state), ())
                if _state_matches(state, record, exact=True)
            )
        ):
            state = None
        self._verified_alias_cache[name] = state
        return state

    @cached_property
    def _molecular_ambiguity_cache(self) -> dict[str, bool]:
        return {}

    @cached_property
    def _molecular_declarations(
        self,
    ) -> dict[str, tuple[tuple[StateCandidate, MolecularIdentity | None], ...]]:
        """Index declared names without performing physical graph comparisons."""
        declarations: dict[str, list[tuple[StateCandidate, MolecularIdentity | None]]] = {}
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
            declarations.setdefault(nominal, []).append((state, identity))
        return {name: tuple(values) for name, values in declarations.items()}

    def _molecular_state_ambiguous(self, name: str) -> bool:
        """Compare graph offers only for the nominal state being used."""
        if ";structure=" in name:
            return False  # A specified graph is not an ambiguous nominal target.
        if name in self._molecular_ambiguity_cache:
            return self._molecular_ambiguity_cache[name]
        forms: set[str] = set()
        for state, identity in self._molecular_declarations.get(name, ()):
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
                forms.add(physical_state_id(explicit.id))
        ambiguous = len(forms) > 1
        self._molecular_ambiguity_cache[name] = ambiguous
        return ambiguous

    def molecularly_scoped_participants(
        self,
        record: ReactionRecord,
        *,
        state_filter: Callable[[StateCandidate], bool] | None = None,
    ) -> set[str]:
        """Nominal source spellings which require a matching explicit representation."""
        return {
            state.id
            for state in record.states
            if (state_filter is None or state_filter(state))
            and state.id in record.molecular_identities
            and (
                self._molecular_state_ambiguous(state.id)
                or _molecular_nuclides(state, record.molecular_identities[state.id])
            )
        }

    def declared_states(
        self,
        *,
        structural_context: Iterable[StateCandidate] = (),
        nomination_only: bool = False,
        state_filter: Callable[[StateCandidate], bool] | None = None,
    ) -> tuple[StateCandidate, ...]:
        """Expose identities for reference, or only those offered to candidate discovery."""
        active = [
            record
            for record in self._state_records
            if (state_filter is None or state_filter(record.candidate))
            and _active(record, nomination_only)
            and (not nomination_only or self._defined_state(record.candidate))
            and (
                not nomination_only
                or not _molecular_nuclides(record.candidate, record.molecular_identity)
            )
        ]
        found = {
            state.id: state
            for state in self._state_definitions
            if (state_filter is None or state_filter(state))
            and (not nomination_only or self._defined_state(state))
        }
        found.update((record.candidate.id, record.candidate) for record in active)
        for reaction in self._reaction_records:
            selected = tuple(
                state for state in reaction.states if state_filter is None or state_filter(state)
            )
            if not selected:
                continue
            if _active(reaction, nomination_only) and (
                not nomination_only or all(map(self._defined_state, selected))
            ):
                labelled = (
                    self.molecularly_scoped_participants(reaction, state_filter=state_filter)
                    if nomination_only
                    else set()
                )
                found.update((state.id, state) for state in selected if state.id not in labelled)
        for record in active:
            for prop in record.properties.values():
                if prop.related_state is not None:
                    related = parse_state_id(prop.related_state)
                    if related is not None and (state_filter is None or state_filter(related)):
                        found.setdefault(related.id, related)
        scoped = self.scoped_molecular_states(structural_context, nomination_only=nomination_only)
        for group in scoped.values():
            found.update(
                (state.id, state) for state in group if state_filter is None or state_filter(state)
            )
        return deepcopy(tuple(self.with_members(found[key]) for key in sorted(found)))

    def with_members(self, state: StateCandidate) -> StateCandidate:
        """Attach known group members without changing the declared state identity."""
        if state.state.scope not in {"group", "term"}:
            return state
        groups, _ = self._group_definitions(state)
        if not groups:
            return state
        nominal = state.id.split(";structure=", 1)[0]
        if not any(key.split(";structure=", 1)[0] == nominal for key in groups):
            return state
        members = groups.get(physical_state_id(state.id))
        return replace(state, members=self._canonical_members(members)) if members else state

    def complete_group(self, state: StateCandidate) -> tuple[tuple[str, ...], StateRecord] | None:
        """Return an explicitly reviewed exhaustive definition, separate from known members."""
        if state.state.scope not in {"group", "term"}:
            return None
        groups, complete = self._group_definitions(state)
        if not groups:
            return None
        key = physical_state_id(state.id)
        members = groups.get(key)
        if members and (record := complete.get(key)) is not None:
            return self._canonical_members(members), deepcopy(record)
        return None

    @cached_property
    def _group_cache(
        self,
    ) -> dict[StateIdentityKey, tuple[dict[str, tuple[str, ...] | None], dict[str, StateRecord]]]:
        return {}

    def _group_definitions(
        self, state: StateCandidate
    ) -> tuple[dict[str, tuple[str, ...] | None], dict[str, StateRecord]]:
        key = _state_identity(state)
        if key not in self._group_cache:
            self._group_cache[key] = _declared_group_members(
                self._state_index.get(key, ()), self._state_records
            )
        return self._group_cache[key]

    def _canonical_members(self, members: tuple[str, ...]) -> tuple[str, ...]:
        aliases = self.verified_state_aliases(members)
        return tuple(
            sorted({aliases[member].id if member in aliases else member for member in members})
        )

    def _defined_state(self, state: StateCandidate) -> bool:
        if unscoped_opaque_structure(state):
            return False
        if state.identity_scope == "composition" or state.state.scope == "hypothesis":
            return False
        if state.state.scope != "group":
            return True
        groups, _ = self._group_definitions(state)
        members = groups.get(physical_state_id(state.id), ()) if groups else ()
        return members is not None and bool(state.state.label or members)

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
                or _molecular_scope(nominal)[:-1] not in inventories
            ):
                continue
            # An existing definition can bind to the case's explicit graph
            # through qualified identity evidence. This does not authorize
            # a reference record to introduce an unspecified isotopologue.
            if not _active(record, nomination_only) and not (
                nomination_only
                and _active(record, False)
                and nominal.key in self._state_definition_keys
                and _supported_state(record)
                and not _molecular_nuclides(nominal, record.molecular_identity)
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
    def load_paths(cls, paths: tuple[Path, ...]) -> EvidenceCatalog:
        """Load explicit local Registry, snapshot and overlay inputs once.

        Source order never resolves competing evidence. Analysis remains
        read-only and performs no external acquisition or adoption.
        """
        return cls._read_sources(sorted({Path(p).resolve() for p in paths}))

    @classmethod
    def from_overlay(cls, document: dict, base: Path) -> EvidenceCatalog:
        """Validate an already-read overlay for inspection or explicit adoption."""
        states, reactions, datasets = _overlay_records(document, base)
        return cls(tuple(states), tuple(reactions), datasets)

    @classmethod
    def combine(cls, catalogs: tuple[EvidenceCatalog, ...]) -> EvidenceCatalog:
        """Combine typed evidence and its already observed inputs without reloading files."""
        datasets: dict[str, list[NumericDataset]] = {}
        for catalog in catalogs:
            for target, records in catalog._overlay_datasets.items():
                datasets.setdefault(target, []).extend(records)
        return cls(
            tuple(row for catalog in catalogs for row in catalog._state_records),
            tuple(row for catalog in catalogs for row in catalog._reaction_records),
            {target: tuple(records) for target, records in datasets.items()},
            frozenset(item for catalog in catalogs for item in catalog.materials),
            input_files=tuple(row for catalog in catalogs for row in catalog.input_files),
            state_definitions=tuple(
                row for catalog in catalogs for row in catalog._state_definitions
            ),
        )

    @classmethod
    def _read_sources(cls, sources: list[Path]) -> EvidenceCatalog:
        states: list[StateRecord] = []
        definitions: list[StateCandidate] = []
        reactions: list[ReactionRecord] = []
        datasets: dict[str, list[NumericDataset]] = {}
        materials: set[str] = set()
        input_files: list[EvidenceInput] = []
        originals = _CalculationInputs()
        for path in sources:
            if path.is_dir():
                registry = Registry.load(path)
                definitions.extend(
                    _registry.registry_state_candidate(species)
                    for species in registry.species.values()
                    if species.candidate_scope == "nominate"
                )
                states.extend(
                    _verified_calculation_records(_registry_states(registry), path, originals)
                )
                reactions.extend(
                    _verified_calculation_records(_registry_reactions(registry), path, originals)
                )
                materials.update(registry.materials)
                input_files.extend(
                    EvidenceInput(file, digest.hex())
                    for file, digest in registry.document_hashes.items()
                )
                continue
            document, digest = _read_source_document(path)
            input_files.append(EvidenceInput(path, digest.hex()))
            if "snapshot_version" in document or "records" in document:
                file_states, file_reactions = snapshot_records(document, path.parent)
            elif _OVERLAY_SECTIONS.intersection(document):
                file_states, file_reactions, file_datasets = _overlay_records(document, path.parent)
                for target, records in file_datasets.items():
                    datasets.setdefault(target, []).extend(records)
            else:
                raise ValueError(f"unrecognized snapshot or overlay: {path}")
            states.extend(_verified_calculation_records(file_states, path.parent, originals))
            reactions.extend(_verified_calculation_records(file_reactions, path.parent, originals))
        return cls(
            tuple(states),
            tuple(reactions),
            {target: tuple(records) for target, records in datasets.items()},
            frozenset(materials),
            input_files=(*input_files, *originals.input_files),
            state_definitions=tuple(definitions),
        )

    def attested_candidates(
        self,
        surfaces: tuple[str, ...] = (),
        *,
        representatives: Mapping[str, StateCandidate] | None = None,
        reactant_filter: Callable[[StateCandidate], bool] | None = None,
    ) -> list[tuple[ReactionCandidate, dict[str, StateCandidate]]]:
        """Group active product-resolved proposals by physical channel."""
        found: dict[str, list[_SourceOffer]] = {}
        for record in self._reaction_records:
            states_by_id = {state.id: state for state in record.states}
            if reactant_filter is not None and any(
                not reactant_filter(states_by_id[identifier])
                for identifier, _ in record.equation_key[2]
                if identifier in states_by_id
            ):
                continue
            if (
                record.channel_scope != "product_resolved"
                or not _active(record, True)
                or not all(map(self._defined_state, record.states))
            ):
                continue
            surface = record.equation_key[1]
            if surface is not None and surface not in surfaces:
                continue
            reaction, states, _ = _source_candidate(record, representatives or {})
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
        _validate_state_target_usage(
            record
            for record in records
            if _state_level_matches(candidate, record.candidate, exact=True)
            and candidate.phase == record.candidate.phase
        )
        blocked = (
            tuple(
                record
                for record in records
                if record.candidate.id == candidate.id and record.molecular_identity is not None
            )
            if self._molecular_state_ambiguous(candidate.id)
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
            selected,
            related_records=tuple(record for record in records if record not in selected),
        )

    def reaction(
        self, candidate: ReactionCandidate, *, candidates: CandidateSet | None = None
    ) -> ReactionEvidence:
        _validate_reaction_target_usage(
            self._reaction_index.get(_equation_lookup_key(candidate.equation_key), ())
        )
        offered = self._datasets_for_candidate(candidate, candidates)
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
                or not _record_process_matches(record, candidate)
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

    def _datasets_for_candidate(
        self, target: ReactionCandidate, candidates: CandidateSet | None
    ) -> tuple[NumericDataset, ...]:
        offered: list[NumericDataset] = []
        for reference, datasets in self._overlay_datasets.items():
            declaration = (
                candidates.reaction_declarations.get(reference)
                if candidates is not None
                and candidates.reaction_aliases.get(reference) == target.id
                else None
            )
            if reference == target.id:
                offered.extend(dataset_for_reaction(dataset, target) for dataset in datasets)
            elif declaration is not None:
                if reference != reaction_id(declaration.reaction.key):
                    raise ValueError("reaction correspondence changes its original declaration ID")
                offered.extend(
                    dataset_for_reaction(dataset, target, declaration=declaration)
                    for dataset in datasets
                )
            else:
                for record in self._reaction_records:
                    if _declared_reaction_candidate(record).id != reference:
                        continue
                    event, _, _ = _source_candidate(
                        record,
                        {
                            term.species: state
                            for term in (*target.reactants, *target.products)
                            if (state := parse_state_id(term.species)) is not None
                        },
                    )
                    if event.key == target.key:
                        offered.extend(
                            dataset_for_reaction(dataset, target, source=record)
                            for dataset in datasets
                        )
                        break
        return tuple(offered)

    def validate_targets(self, candidates: CandidateSet) -> None:
        """Resolve candidate references before checking numerical physical identities.

        API callers may name their candidates independently of canonical physical
        IDs. Unused evidence references remain available for other analyses.
        """
        source_ids = self._used_source_channel_ids(candidates)
        bindings = [
            (
                dataset.id,
                source_ids.get(dataset.reaction_target, dataset.reaction_target),
            )
            for record in self._reaction_records
            for dataset in record.datasets
            if dataset.reaction_target is not None
        ]
        for reference, datasets in self._overlay_datasets.items():
            target = candidates.reactions.get(candidates.reaction_aliases.get(reference, reference))
            for dataset in datasets:
                declaration = candidates.reaction_declarations.get(reference)
                resolved = (
                    dataset_for_reaction(dataset, target, declaration=declaration)
                    if target is not None
                    else dataset
                )
                if resolved.reaction_target is not None:
                    physical_id = (
                        reaction_id(physical_reaction_key(target))
                        if target is not None
                        else source_ids.get(resolved.reaction_target, resolved.reaction_target)
                    )
                    bindings.append((resolved.id, physical_id))
        validate_numerical_targets(bindings)

    def used_reaction_declarations(
        self, candidates: CandidateSet
    ) -> dict[str, tuple[str, ReactionDeclaration]]:
        """Bind original source IDs only where their own event/state proof identifies one use."""
        indexed: dict[EquationKey, list[ReactionCandidate]] = {}
        for target in candidates.reactions.values():
            indexed.setdefault(_equation_lookup_key(target.equation_key), []).append(target)
        offered: dict[str, dict[str, ReactionDeclaration]] = {}
        for record in self._reaction_records:
            original = _declared_reaction_candidate(record)
            for target in indexed.get(_equation_lookup_key(original.equation_key), ()):
                if original.id == target.id:
                    continue
                representatives = {
                    term.species: state
                    for term in (*target.reactants, *target.products)
                    if (state := parse_state_id(term.species)) is not None
                }
                event, _, _ = _source_candidate(record, representatives)
                if event.key != target.key:
                    continue
                projected = bound_molecular_participants(record, representatives)
                bindings = {
                    state.id: bound.id
                    for state in record.states
                    if (
                        bound := bind_physical_state(
                            projected.get(state.id, state), representatives
                        )
                    ).id
                    != state.id
                }
                declaration = ReactionDeclaration(original, bindings)
                if reaction_declaration_projects_to(declaration, target):
                    offered.setdefault(original.id, {})[target.id] = declaration
        for original_id, choices in offered.items():
            if len(choices) > 1 and original_id in self._overlay_datasets:
                raise ValueError("overlay reaction target names more than one physical channel")
        return {
            original: next(iter(choices.items()))
            for original, choices in offered.items()
            if len(choices) == 1
        }

    def _used_source_channel_ids(self, candidates: CandidateSet) -> dict[str, str]:
        """Resolve only source channels whose declarative scope can match this analysis."""
        resolved = dict(self._source_channel_ids)
        for candidate in candidates.reactions.values():
            physical = physical_equation_key(candidate.equation_key)
            for record in self._reaction_index.get(
                _equation_lookup_key(candidate.equation_key), ()
            ):
                if (
                    record.stabilization != candidate.stabilization
                    or (record.family is not None and record.family != candidate.family)
                    or not _record_process_matches(record, candidate)
                ):
                    continue
                projected = molecular_equation(
                    record.equation_key, record.molecular_identities, candidate.equation_key
                )
                if physical_equation_key(projected) == physical:
                    source = _declared_reaction_candidate(record)
                    resolved[source.id] = reaction_id(physical_reaction_key(candidate))
        return resolved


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


def state_aliases_from_bindings(
    records: Iterable[StateRecord],
    bindings: Mapping[str, Mapping[str, Mapping]],
    definitions: Iterable[StateCandidate] = (),
) -> dict[str, str]:
    """Read reviewed nominal identities using already validated record-local graph decisions.

    This preserves query-only identities without nominating them as candidate
    states or establishing graph equivalence again during archive IO.
    """
    defined = {state.key for state in definitions}
    grouped: dict[str, list[StateRecord]] = {}
    for record in records:
        if record.molecular_identity is not None:
            grouped.setdefault(record.candidate.id, []).append(record)
    aliases: dict[str, StateCandidate] = {}
    for name, declarations in grouped.items():
        resolved = [
            _bound_alias_state(record, bindings)
            for record in declarations
            if _qualified_molecular_scope(record)
        ]
        targets = {state.id if state is not None else None for state in resolved}
        nominated = any(
            _supported_state(record)
            and (record.candidate_scope == "nominate" or record.candidate.key in defined)
            for record in declarations
        )
        if (
            len(targets) == 1
            and None not in targets
            and nominated
            and not state_existence_conflicts(declarations)
        ):
            aliases[name] = next(state for state in resolved if state is not None)
    return {
        name: state.id
        for name, state in aliases.items()
        if state.state.kind == "ground" or _verified_ground_graph(state, aliases)
    }


def _bound_alias_state(
    record: StateRecord, bindings: Mapping[str, Mapping[str, Mapping]]
) -> StateCandidate | None:
    nominal, identity = record.candidate, record.molecular_identity
    if (
        identity is None
        or nominal.phase != "gas"
        or nominal.identity_scope == "composition"
        or nominal.state.scope not in {"level", "term"}
        or _molecular_nuclides(nominal, identity)
    ):
        return None
    explicit = molecular_identity_state(nominal, identity, verify_graph=False)
    if explicit is None:
        return None
    decision = bindings.get(calculation_record_reference(record), {}).get(explicit.id, {})
    target = (
        parse_state_id(decision.get("target", "")) if decision.get("status") == "bound" else None
    )
    return target if target is not None and target.key[:-1] == nominal.key[:-1] else None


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
    """Retain an explicit review conflict without inventing a negative existence claim."""
    return any(
        record.status == "conflicting"
        and review_scope_covers(record.review_scope, "state_existence")
        for record in records
    )


def dataset_for_reaction(
    dataset: NumericDataset,
    target: ReactionCandidate,
    *,
    source: ReactionRecord | None = None,
    declaration: ReactionDeclaration | None = None,
) -> NumericDataset:
    """Identify an offered quantity's channel, without interpreting or approving its source."""
    if declaration is not None:
        if source is not None:
            raise ValueError("numerical target has more than one original declaration")
        bound = dataset_for_reaction(dataset, declaration.reaction)
        if not reaction_declaration_projects_to(declaration, target):
            raise ValueError(f"dataset {dataset.id} declares a different physical reaction target")
        dataset = _runtime_dataset_target(bound, target, declaration.state_aliases)
    elif source is not None:
        raw_target = _declared_reaction_candidate(source)
        bound = dataset_for_reaction(dataset, raw_target)
        if raw_target.key == target.key:
            return bound
        representatives = {
            term.species: state
            for term in (*target.reactants, *target.products)
            if (state := parse_state_id(term.species)) is not None
        }
        event, _, aliases = _source_candidate(source, representatives)
        projected = molecular_equation(
            raw_target.equation_key, source.molecular_identities, target.equation_key
        )
        if event.key[:5] != target.key[:5] or physical_equation_key(
            projected
        ) != physical_equation_key(target.equation_key):
            raise ValueError(f"dataset {dataset.id} declares a different physical reaction target")
        dataset = _runtime_dataset_target(bound, target, aliases)
    if not reaction_declaration_matches(dataset.declared_target, target):
        raise ValueError(f"dataset {dataset.id} declares a different physical reaction target")
    return bind_dataset_target(dataset, reaction_id(target.key))


def _runtime_dataset_target(
    dataset: NumericDataset, target: ReactionCandidate, aliases: Mapping[str, str]
) -> NumericDataset:
    """Project a record's entrance roles through its own proven reaction correspondence."""
    declaration = dataset.declared_target.copy()
    if "reaction" in declaration:
        declaration["reaction"] = target.equation
    if "reaction_id" in declaration:
        declaration["reaction_id"] = reaction_id(target.key)
    validity = dataset.validity
    if validity is not None and (
        updates := bound_dataset_roles(validity.unresolved_conditions, aliases)
    ):
        validity = replace(validity, unresolved_conditions=validity.unresolved_conditions | updates)
    return replace(dataset, reaction_target=None, declared_target=declaration, validity=validity)


def bound_dataset_roles(scope: Mapping[str, object], aliases: Mapping[str, str]) -> dict[str, str]:
    """Project only source-declared roles whose participant correspondence is established."""
    roles = {}
    for role in ("projectile_state", "target_state"):
        value = scope.get(role)
        state = parse_state_id(value) if isinstance(value, str) else None
        if state is not None and state.id in aliases:
            roles[role] = aliases[state.id]
    return roles


def bound_reaction_dataset_records(
    reaction: dict, source_bindings: Mapping
) -> dict[str, list[dict]]:
    """Read the original records using their saved, record-local participant correspondence."""
    evidence = reaction["evidence"]
    projected = []
    for record in evidence.get("records", []):
        datasets = record.get("datasets", [])
        if any(
            isinstance(row, dict)
            and row.get("reaction_target") != reaction["id"]
            and {"projectile_state", "target_state"}
            & ((row.get("validity") or {}).get("unresolved_conditions") or {}).keys()
            for row in datasets
        ):
            parent = saved_scientific_record(record | {"datasets": []})
            if not isinstance(parent, ReactionRecord):
                raise ValueError("numerical record must belong to a reaction")
            representatives = {
                state.id: state
                for term in (*reaction["reactants"], *reaction["products"])
                if (state := parse_state_id(term["species"])) is not None
            }
            states = source_participants(
                parent,
                representatives,
                saved_bindings=source_bindings.get(calculation_record_reference(record), {}),
            )
            aliases = {name: state.id for name, state in states.items() if name != state.id}
            datasets = [_saved_dataset_roles(row, aliases) for row in datasets]
            record = record | {"datasets": datasets}
        projected.append(record)
    return reaction_dataset_records(reaction | {"evidence": evidence | {"records": projected}})


def _saved_dataset_roles(row: dict, aliases: Mapping[str, str]) -> dict:
    validity = row.get("validity") or {}
    scope = validity.get("unresolved_conditions") or {}
    if updates := bound_dataset_roles(scope, aliases):
        return row | {"validity": validity | {"unresolved_conditions": scope | updates}}
    return row


def reaction_declaration_projects_to(
    declaration: ReactionDeclaration, target: ReactionCandidate
) -> bool:
    """Consume established state bindings and prove this declaration's retained event."""
    original = declaration.reaction
    participants = {term.species for term in (*original.reactants, *original.products)}
    if declaration.state_aliases.keys() - participants:
        return False
    for source, retained in declaration.state_aliases.items():
        first, second = parse_state_id(source), parse_state_id(retained)
        if (
            first is None
            or second is None
            or physical_state_key(first, {})[:-1] != physical_state_key(second, {})[:-1]
        ):
            return False
    bound = bind_reaction_states(original, declaration.state_aliases)
    states = {
        term.species: state
        for term in (*bound.reactants, *bound.products)
        if (state := parse_state_id(term.species)) is not None
    }
    event = canonical_event_reaction(bound, states)
    return event.key == target.key or retained_event_equivalence(event, target, states)


def _bind_reaction_records(
    records: tuple[ReactionRecord, ...],
) -> tuple[tuple[ReactionRecord, ...], dict[str, str]]:
    declarations = tuple((record, _declared_reaction_candidate(record)) for record in records)
    targets: list[tuple[str, ReactionKey]] = []
    source_channel_ids: dict[str, str] = {}
    bound = []
    for record, reaction in declarations:
        target = _record_comparison_target(record, reaction)
        key = _declared_channel_key(target)
        targets.append((record.id, key))
        if record.is_observable:
            bound.append(record)
            continue
        source_channel_ids[reaction.id] = reaction_id(key)
        datasets = tuple(dataset_for_reaction(dataset, reaction) for dataset in record.datasets)
        bound.append(replace(record, datasets=datasets) if datasets else record)
    validate_reaction_record_targets(targets)
    return tuple(bound), source_channel_ids


def _declared_channel_key(reaction: ReactionCandidate) -> ReactionKey:
    """A static channel identity cannot establish equivalence between graph spellings."""
    equation = _equation_lookup_key(reaction.equation_key)
    return (*reaction.key[:5], equation[2], equation[3])


def _state_source_identity(record: StateRecord) -> tuple:
    return scientific_record_key(
        state_record_payload(record) | {"record_id": selectable_state_record_id(record)}
    )


def _validate_state_target_usage(records: Iterable[StateRecord]) -> None:
    """Check graph-dependent source-ID consistency only for a state being used."""
    targets: dict[tuple, StateCandidate] = {}
    for record in records:
        previous = targets.setdefault(_state_source_identity(record), record.candidate)
        if previous.key != record.candidate.key and physical_state_key(
            previous
        ) != physical_state_key(record.candidate):
            raise ValueError(
                "scientific state record ID is assigned to different physical targets: "
                f"{selectable_state_record_id(record)}"
            )


def _validate_reaction_target_usage(records: tuple[ReactionRecord, ...]) -> None:
    """Keep scientific/numerical IDs tied to their used physical channel."""
    declarations = tuple((record, reaction_record_candidate(record)) for record in records)
    comparisons = _channel_keys_requiring_comparison(declarations)
    scientific: list[tuple[str, ReactionKey]] = []
    numerical: list[tuple[str, str]] = []
    for record, reaction in declarations:
        target = _record_comparison_target(record, reaction)
        key = physical_reaction_key(target) if target.key in comparisons else target.key
        scientific.append((record.id, key))
        numerical.extend((dataset.id, reaction_id(key)) for dataset in record.datasets)
    validate_reaction_record_targets(scientific)
    validate_numerical_targets(numerical)


def _record_comparison_target(
    record: ReactionRecord, reaction: ReactionCandidate
) -> ReactionCandidate:
    if not record.is_observable:
        return reaction
    # An independent directional observable retains its target when ingestion
    # binds it to an installed process, without changing what was calculated.
    return replace(
        reaction,
        family=reaction_family(record.equation_key),
        process="attested",
        stabilization=None,
    )


def _channel_keys_requiring_comparison(
    declarations: tuple[tuple[ReactionRecord, ReactionCandidate], ...],
) -> set[ReactionKey]:
    """Interpret graphs only when one scientific ID has distinct declared targets."""
    targets: dict[tuple[str, str], set[ReactionKey]] = {}
    for record, reaction in declarations:
        key = _record_comparison_target(record, reaction).key
        identifiers = (("record", record.id), *(("dataset", value.id) for value in record.datasets))
        for identifier in identifiers:
            targets.setdefault(identifier, set()).add(key)
    return {
        key for alternatives in targets.values() if len(alternatives) > 1 for key in alternatives
    }


def _read_source_document(path: Path) -> tuple[dict, bytes]:
    if not path.is_file():
        raise FileNotFoundError(f"evidence path not found: {path}")
    body = path.read_bytes()
    document = yamlio.load(body.decode("utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"evidence must be a mapping: {path}")
    return document, hashlib.sha256(body).digest()


_ScientificRecord = TypeVar("_ScientificRecord", StateRecord, ReactionRecord)


def _record_declaration(record: _ScientificRecord) -> _ScientificRecord:
    """Own declarations without trusting supplied derived qualification fields."""
    if not isinstance(record.calculation_reports, dict) or any(
        not isinstance(digest, str) or not isinstance(content, str)
        for digest, content in record.calculation_reports.items()
    ):
        raise ValueError("calculation_reports must map original hashes to retained text")
    return replace(
        record, checked_quantities=frozenset(), calculation_issues={}, endpoint_series=None
    )


def calculation_state_aliases(
    record: StateRecord | ReactionRecord,
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None,
) -> dict[str, str] | None:
    """Use only this record's established graph correspondences, or live inference."""
    if source_bindings is None:
        return None
    return {
        source: decision["target"]
        for source, decision in source_bindings.get(
            calculation_record_reference(record), {}
        ).items()
        if decision["status"] == "bound"
    }


def _raw_view_records(records: tuple[_ScientificRecord, ...]) -> tuple[_ScientificRecord, ...]:
    return tuple(_record_declaration(record) for record in deepcopy(records))


def _qualified_view_records(
    records: tuple[_ScientificRecord, ...],
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None,
) -> tuple[_ScientificRecord, ...]:
    return tuple(
        qualify_calculation_record(
            record, state_aliases=calculation_state_aliases(record, source_bindings)
        )
        for record in deepcopy(records)
    )


def qualify_calculation_record(
    record: _ScientificRecord, *, state_aliases: Mapping[str, str] | None = None
) -> _ScientificRecord:
    """Reconstruct numerical use for one selected record from retained originals.

    This is an explicit evaluation, separate from declaration enumeration. The
    reader already retained verified report bytes; no filesystem, acquisition
    or scientific engine runs here. Unknown implementation errors propagate.
    """
    reports: dict[str, dict] = {}
    record = _record_declaration(record)
    if not (
        record.calculation_assets
        or record.calculation_reports
        or record.provenance.provider == "psi4_calculation"
    ):
        return record
    assets = {asset.sha256 for asset in record.calculation_assets}
    originals = {}
    retained = {}
    for digest, original in record.calculation_reports.items():
        if (
            not isinstance(original, str)
            or hashlib.sha256(original.encode("utf-8")).hexdigest() != digest
            or digest not in assets
        ):
            return cast(
                _ScientificRecord,
                _calculation_original_error(
                    replace(record, calculation_reports={}),
                    "retained calculation original differs from its declared asset",
                ),
            )
        if digest not in reports:
            reports[digest] = _calculation_report(original.encode("utf-8"))
        if reports[digest]:
            originals[digest] = reports[digest]
            retained[digest] = original
    record = replace(record, calculation_reports=retained)
    if record.calculation_assets and record.calculation_asset_error is None:
        record = cast(
            _ScientificRecord,
            _checked_endpoint_record(record, originals, state_aliases=state_aliases),
        )
    checks = check_calculation(record, originals, state_aliases=state_aliases)
    return replace(record, checked_quantities=checks.quantities, calculation_issues=checks.issues)


@dataclass
class _CalculationInputs:
    verified: dict[Path, str] = field(default_factory=dict)
    observed: dict[Path, str] = field(default_factory=dict)
    reports: dict[str, dict] = field(default_factory=dict)
    report_texts: dict[str, str] = field(default_factory=dict)

    @property
    def input_files(self) -> tuple[EvidenceInput, ...]:
        return tuple(EvidenceInput(path, digest) for path, digest in self.observed.items())


class SnapshotReader:
    """Verify originals once while reading successive projections of one captured snapshot."""

    def __init__(self) -> None:
        self._originals = _CalculationInputs()

    def read(self, document: dict, base: Path) -> EvidenceCatalog:
        states, reactions = snapshot_records(document, base)
        return EvidenceCatalog(
            tuple(_verified_calculation_records(states, base, self._originals)),
            tuple(_verified_calculation_records(reactions, base, self._originals)),
            input_files=self._originals.input_files,
        )


def _verified_calculation_records(
    records: Iterable[_ScientificRecord],
    base: Path,
    originals: _CalculationInputs,
) -> Iterable[_ScientificRecord]:
    for record in records:
        if not record.calculation_assets:
            yield record
            continue
        try:
            assets = []
            for asset in record.calculation_assets:
                path, _ = verified_asset(
                    asset,
                    base,
                    originals.verified,
                    read_content=False,
                    observations=originals.observed,
                )
                assets.append(replace(asset, path=path.as_posix()))
            if record.provenance.provider == "psi4_calculation":
                _read_calculation_documents(record, base, originals.reports, originals.report_texts)
        except ValueError as error:
            yield cast(_ScientificRecord, _calculation_original_error(record, str(error)))
            continue
        record = replace(record, calculation_assets=tuple(assets))
        yield replace(
            record,
            calculation_reports={
                asset.sha256: originals.report_texts[asset.sha256]
                for asset in assets
                if asset.sha256 in originals.report_texts
            },
        )


def _read_calculation_documents(
    record: StateRecord | ReactionRecord,
    base: Path,
    reports: dict[str, dict],
    texts: dict[str, str],
) -> None:
    by_digest = {asset.sha256: asset for asset in record.calculation_assets}
    pending = list(document_references(record.source_declaration or {}))
    visited: set[str] = set()
    while pending:
        reference = pending.pop()
        digest = reference["sha256"]
        if digest in visited or digest not in by_digest:
            continue
        visited.add(digest)
        if digest not in reports:
            _, content = verified_asset(by_digest[digest], base, {})
            reports[digest] = _calculation_report(content)
            if content is not None and reports[digest]:
                try:
                    texts[digest] = content.decode("utf-8")
                except UnicodeDecodeError:
                    reports[digest] = {}
        pending.extend(document_references(reports[digest]))


def _checked_endpoint_record(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> StateRecord | ReactionRecord:
    if (
        record.provenance.provider != "psi4_calculation"
        or record.provenance.collection != "gas_phase_endpoints"
    ):
        return record
    if series := _endpoint_series(record, reports, state_aliases=state_aliases):
        return replace(record, endpoint_series=series)
    declaration = record.source_declaration
    if isinstance(declaration, dict) and "quantity_components" in declaration:
        return _calculation_original_error(
            record, "declared endpoint quantity or stage differs from its original report"
        )
    return record


def _calculation_report(content: bytes | None) -> dict:
    if content is None:
        return {}
    try:
        report = archived_document(content)
    except ValueError:
        return {}
    return report if isinstance(report, dict) else {}


def _endpoint_series(
    record: StateRecord | ReactionRecord,
    reports: Mapping[str, dict],
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> tuple[str, str, str] | None:
    """Bind one saved quantity to a checked original endpoint report and calculation stage."""
    source = record.source_declaration
    if not isinstance(source, dict):
        return None
    entry, stage = source.get("quantity_components"), source.get("calculation_stage", "baseline")
    if not isinstance(entry, dict) or stage not in ("baseline", "refined"):
        return None
    quantity = _endpoint_quantity(record, entry, state_aliases=state_aliases)
    if quantity is None:
        return None
    reference = source.get("report")
    assets = {asset.sha256 for asset in record.calculation_assets}
    if has_asset(reference, assets):
        digest = cast(dict, reference)["sha256"]
        if _endpoint_stage_matches(reports.get(digest, {}), entry, stage):
            return quantity, digest, stage
    return None


def _endpoint_quantity(
    record: StateRecord | ReactionRecord,
    entry: dict,
    *,
    state_aliases: Mapping[str, str] | None = None,
) -> str | None:
    quantity, target = entry.get("quantity"), entry.get("target")
    if (
        not isinstance(quantity, str)
        or not isinstance(target, str)
        or entry.get("status") != "computed"
    ):
        return None
    if isinstance(record, StateRecord):
        prop = record.properties.get(quantity)
        target_state = parse_state_id(target)
        if (
            prop is None
            or target_state is None
            or (
                target_state.key != record.candidate.key
                and physical_state_key(target_state, state_aliases)
                != physical_state_key(record.candidate, state_aliases)
            )
            or entry.get("related_state") != prop.related_state
        ):
            return None
    else:
        prop = record.energy_properties.get("delta_e_eV")
        parsed = chemistry.parse_equation(target)
        if (
            quantity not in {"delta_e_eV", "dissociation_energy_eV"}
            or parsed is None
            or (
                parsed[0] != record.equation_key
                and physical_equation_key(parsed[0], state_aliases)
                != physical_equation_key(record.equation_key, state_aliases)
            )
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


def _calculation_original_error(
    record: StateRecord | ReactionRecord, reason: str
) -> StateRecord | ReactionRecord:
    """Retain the original failure without rewriting scientific declarations.

    Qualification excludes only quantities which depend on these originals.
    Independent measured values and existence assertions retain their review.
    """
    return replace(
        record,
        calculation_asset_error=reason,
        checked_quantities=frozenset(),
        calculation_issues={},
        endpoint_series=None,
    )


def _registry_states(registry: Registry) -> list[StateRecord]:
    """Use only explicit independent scientific records from each state container."""
    return [item for species in registry.species.values() for item in species.records]


def _registry_reactions(registry: Registry) -> list[ReactionRecord]:
    found = []
    states_by_name = {
        name: _registry.registry_state_candidate(species)
        for name, species in registry.species.items()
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


def snapshot_records(document: dict, base: Path) -> tuple[list[StateRecord], list[ReactionRecord]]:
    """Read independent declarations, with participant identities owned by each reaction."""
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
                    base=base,
                    default_kind=default_kind,
                    default_source=source_data,
                ),
            )
            if reaction_has_numeric_declaration(record)
            else ()
        )
        reaction = parse_reaction_record(record, source_data, datasets=datasets)
        if reaction is None:
            raise ValueError(
                f"snapshot record {index} has an unidentified reaction target; "
                "use ingest to retain unresolved declarations in its review queue"
            )
        reactions.append(reaction)
    return states, reactions


def reaction_record_candidate(record: ReactionRecord) -> ReactionCandidate:
    """Resolve a record's target; existence and data qualification are separate."""
    candidate = canonical_event_reaction(
        _declared_reaction_candidate(record), {state.id: state for state in record.states}
    )
    return replace(candidate, id=reaction_id(candidate.key))


def _declared_reaction_candidate(record: ReactionRecord) -> ReactionCandidate:
    """Read a source declaration without a backend-dependent physical reinterpretation."""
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
) -> tuple[ReactionCandidate, dict[str, StateCandidate], dict[str, str]]:
    candidate = reaction_record_candidate(record)
    states = source_participants(record, representatives)
    aliases = {name: state.id for name, state in states.items() if state.id != name}
    if aliases:
        _, _, reactants, products = bind_equation_key(record.equation_key, aliases)
        candidate = replace(
            candidate,
            reactants=tuple(Term(*term) for term in reactants),
            products=tuple(Term(*term) for term in products),
            transformation=bind_transformation_states(record.transformation, aliases),
        )
        candidate = replace(candidate, id=reaction_id(candidate.key))
    states = {state.id: state for state in states.values()}
    candidate = canonical_event_reaction(candidate, states)
    return replace(candidate, id=reaction_id(candidate.key)), states, aliases


def source_participants(
    record: ReactionRecord,
    representatives: Mapping[str, StateCandidate],
    *,
    saved_bindings: Mapping[str, Mapping[str, str]] | None = None,
) -> dict[str, StateCandidate]:
    """Resolve each participant of this original record to its analysis representative."""
    bound = bound_molecular_participants(record, representatives, saved_bindings=saved_bindings)
    return {
        state.id: bind_physical_state(bound.get(state.id, state), representatives)
        for state in record.states
    }


def _record_process_matches(record: ReactionRecord, target: ReactionCandidate) -> bool:
    """Compare the process after the same verified state/role binding as nomination."""
    if record.process == target.process:
        return True
    representatives = {
        term.species: state
        for term in (*target.reactants, *target.products)
        if (state := parse_state_id(term.species)) is not None
    }
    offered, _, _ = _source_candidate(record, representatives)
    return offered.process == target.process


def declared_molecular_states(record: StateRecord | ReactionRecord) -> dict[str, StateCandidate]:
    """Read each source's explicit identity without choosing a model target."""
    states = (record.candidate,) if isinstance(record, StateRecord) else record.states
    identities = (
        {record.candidate.id: record.molecular_identity}
        if isinstance(record, StateRecord)
        else record.molecular_identities
    )
    explicit = {}
    for state in states:
        identity = identities.get(state.id)
        if identity is not None:
            identified = molecular_identity_state(state, identity, verify_graph=False)
        else:
            identified = state if (state.structure or "").startswith("smiles:") else None
        if identified is not None:
            explicit[state.id] = identified
    if isinstance(record, StateRecord):
        for prop in record.properties.values():
            related = parse_state_id(prop.related_state) if prop.related_state is not None else None
            if related is not None and (related.structure or "").startswith("smiles:"):
                explicit[related.id] = related
    for state in calculation_target_states(record):
        if (state.structure or "").startswith("smiles:"):
            explicit.setdefault(state.id, state)
    return explicit


def bound_molecular_participants(
    record: ReactionRecord,
    representatives: Mapping[str, StateCandidate],
    *,
    saved_bindings: Mapping[str, Mapping[str, str]] | None = None,
    state_filter: Callable[[StateCandidate], bool] | None = None,
) -> dict[str, StateCandidate]:
    """Find explicit representatives of the locally identified Registry participants."""
    declared = declared_molecular_states(record)
    if not declared:
        return {}
    structured = {
        state_reference_id(state.id).split(";structure=", 1)[0]
        for state in representatives.values()
        if (state.structure or "").startswith("smiles:")
    }
    bound = {}
    for state in record.states:
        identity = record.molecular_identities.get(state.id)
        scoped = _molecular_nuclides(state, identity)
        if (
            state.id not in declared
            or (
                identity is not None
                and state_reference_id(state.id) not in structured
                and not scoped
            )
            or (state_filter is not None and not state_filter(declared[state.id]))
        ):
            continue
        explicit = declared[state.id]
        if identity is not None and saved_bindings is None:
            verified = molecular_identity_state(state, identity)
            if verified is None:
                continue
            explicit = verified
        if saved_bindings is not None:
            decision = saved_bindings.get(explicit.id, {})
            target = decision.get("target") if decision.get("status") == "bound" else None
            if target is None or not saved_structure_alias_matches(explicit.id, target):
                continue
            representative = representatives.get(target)
            if representative is None:
                continue
        else:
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
    return key.composition, key.charge, key.phase, key.structure


def molecular_reference_id(
    record: StateRecord,
    target: str,
    reference: str | None,
    *,
    aliases: Mapping[str, str] | None = None,
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = None,
) -> str | None:
    """Bind a named endpoint to its verified representative in the actual state set."""
    if reference is not None and source_bindings is not None:
        decision = source_bindings.get(calculation_record_reference(record), {}).get(reference)
        if decision is not None:
            return decision["target"] if decision["status"] == "bound" else reference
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
        or related.state.scope not in {"level", "term"}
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
            return state_reference_id(identifier, saved_aliases)
        return state_reference_id(identifier)

    participant_ids = {
        comparison(name) for side in target[2:] for name, _ in side if ";structure=" in name
    }
    nominal_ids = {name.split(";structure=", 1)[0] for name in participant_ids}
    aliases = {}
    for name, identity in identities.items():
        if state_reference_id(name, {}) not in nominal_ids:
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


def _overlay_records(
    document: dict, base: Path
) -> tuple[list[StateRecord], list[ReactionRecord], dict[str, tuple[NumericDataset, ...]]]:
    unsupported = document.keys() - _OVERLAY_SECTIONS
    if unsupported:
        raise ValueError("unsupported overlay fields: " + ", ".join(sorted(unsupported)))
    return (
        _overlay_states(document),
        _overlay_reactions(document),
        _overlay_datasets(document, base),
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


def _overlay_reactions(overlay: dict) -> list[ReactionRecord]:
    grouped = _overlay_mapping(overlay, "reaction_records")
    found = []
    for target, entries in sorted(grouped.items()):
        if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
            raise ValueError("overlay.reaction_records entries must be lists of scientific records")
        for entry in entries:
            if "datasets" in entry:
                raise ValueError("reaction_records use overlay.datasets for numerical records")
            record = parse_reaction_record(entry, origin="overlay", preserved_record_id=True)
            if record is None or _declared_reaction_candidate(record).id != target:
                raise ValueError("overlay reaction record contradicts its target ID")
            found.append(record)
    return found


def _state_matches(candidate: StateCandidate, record: StateRecord, *, exact: bool) -> bool:
    exact = exact or record.asserts_structure
    found = record.candidate
    if not _state_level_matches(candidate, found, exact=exact):
        return False
    if found.composition != candidate.composition or found.charge != candidate.charge:
        return False
    if found.phase != candidate.phase and (
        exact or "unknown" not in {found.phase, candidate.phase}
    ):
        return False
    matched = _matching_state(candidate, record, exact)
    if matched is None:
        return False
    return not (
        (exact or (matched.structure is not None and candidate.structure is not None))
        and physical_state_key(matched)[-1] != physical_state_key(candidate)[-1]
    )


def _state_level_matches(candidate: StateCandidate, found: StateCandidate, *, exact: bool) -> bool:
    """Reject unrelated internal states before optional graph interpretation."""
    if found.identity_scope != candidate.identity_scope:
        return False
    if found.state == candidate.state:
        return True
    if (
        candidate.phase != "unknown"
        and found.phase == candidate.phase
        and same_fully_assigned_level(found, candidate)
    ):
        return True
    if exact or candidate.state.scope not in {"group", "hypothesis"}:
        return False
    if candidate.state.kind == "electronic":
        return found.state.kind in {"electronic", "rovibronic"}
    if candidate.state.kind == "vibrational":
        return found.state.manifold in {"vibrational", "rovibronic"}
    return False


def _matching_state(
    candidate: StateCandidate, record: StateRecord, exact: bool
) -> StateCandidate | None:
    if record.asserts_structure:
        try:
            if structure_key(record.candidate) is None:
                return None
        except ValueError:
            return None  # An invalid or unavailable graph cannot identify a source target.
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


def _table_file(dataset: NumericDataset) -> tuple[Path | None, tuple[Path, str] | None] | None:
    asset = dataset.asset
    return None if asset is None else (asset.local_path, asset.observed_input)


def _unique_declarations(
    records: Iterable[_EvidenceRecord],
    identity: Callable[[_EvidenceRecord], object],
    original_inputs: Callable[[_EvidenceRecord], object],
) -> tuple[_EvidenceRecord, ...]:
    """Remove exact repeats and keep distinct originals, observations and acquisitions."""
    found: dict[object, list[tuple[_EvidenceRecord, object]]] = {}
    ordered = []
    for record in records:
        group = found.setdefault(identity(record), [])
        entry = (record, original_inputs(record))
        if entry not in group:
            group.append(entry)
            ordered.append(record)
    return tuple(ordered)


def _declared_group_members(
    records: tuple[StateRecord, ...],
    references: tuple[StateRecord, ...],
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
    for record in references:
        if not _active(record, False):
            continue
        state = record.candidate
        targets.setdefault(record.id, {})[state.id] = state
    for record in active:
        group = record.candidate
        if group.state.scope not in {"group", "term"} or not record.members:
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
        or member.state.scope not in {"level", "term"}
        or member.composition != group.composition
        or member.charge != group.charge
        or member.phase != group.phase
        or physical_state_key(member)[-1] != physical_state_key(group)[-1]
    ):
        return None
    return physical_state_id(member.id)


def _encode_declaration(value: object) -> str:
    return json.dumps(value, sort_keys=True, ensure_ascii=True, default=str)


def _calculation_input_fingerprint(record: StateRecord | ReactionRecord) -> dict:
    """Keep original observations in snapshot identity, not derived model flags."""
    return {
        "expected_assets": sorted({asset.sha256 for asset in record.calculation_assets}),
        "asset_error": record.calculation_asset_error is not None,
        "retained_originals": {
            digest: hashlib.sha256(content.encode("utf-8")).hexdigest()
            for digest, content in record.calculation_reports.items()
        },
    }


def _without_calculation_paths(content: dict, record: StateRecord | ReactionRecord) -> dict:
    """Content-identified inputs retain document roles, independent of the local path."""
    expected = {asset.sha256 for asset in record.calculation_assets}
    for reference in document_references(content.get("source_declaration")):
        if reference["sha256"] in expected:
            reference.pop("path", None)
            reference.pop("original_path", None)
    return content


def _state_definition_content(state: StateCandidate) -> dict:
    """Fingerprint declared identities without a graph engine or scientific qualification."""
    return {
        "id": state.id,
        "identity": state.key,
        "classes": sorted(state.classes),
        "members": sorted(state.members),
        "origin": state.origin,
        "depth": state.depth,
        "introduced_by": sorted(state.introduced_by),
    }


def _normalize_state_definitions(states: tuple[StateCandidate, ...]) -> tuple[StateCandidate, ...]:
    """Merge one model identity without inventing a scientific record or complete membership."""
    groups: dict[StateKey, list[StateCandidate]] = {}
    for state in states:
        if not isinstance(state, StateCandidate):
            raise ValueError("state_definitions must contain StateCandidate values")
        if (
            not isinstance(state.id, str)
            or type(state.charge) is not int
            or not isinstance(state.composition, dict)
            or any(type(count) is not int or count <= 0 for count in state.composition.values())
        ):
            raise ValueError("state definition has invalid composition, charge or ID")
        identified = parse_state_id(state.id)
        if identified is None or identified.key != state.key:
            raise ValueError("state definition ID contradicts its declared physical identity")
        groups.setdefault(state.key, []).append(replace(state, id=identified.id))
    combined = []
    for group in groups.values():
        original = group[0]
        origins = {state.origin for state in group}
        introduced = {item for state in group for item in state.introduced_by}
        if len(origins) > 1:
            introduced.update(f"definition_origin:{origin}" for origin in origins)
        combined.append(
            replace(
                original,
                classes=frozenset(item for state in group for item in state.classes),
                depth=min(state.depth for state in group),
                introduced_by=tuple(sorted(introduced)),
                members=tuple(sorted({item for state in group for item in state.members})),
                origin=original.origin if len(origins) == 1 else "definition",
            )
        )
    return tuple(
        sorted(combined, key=lambda state: _encode_declaration(_state_definition_content(state)))
    )


def _snapshot_fingerprint(
    states: tuple[StateRecord, ...],
    reactions: tuple[ReactionRecord, ...],
    datasets: dict[str, tuple[NumericDataset, ...]],
    materials: frozenset[str],
    definitions: tuple[StateCandidate, ...],
) -> str:
    """Identify the actual snapshot, including explicit in-memory evidence updates.

    Sorting removes input order, and the existing science-content views keep
    asset storage paths out when checksums identify the bytes. The load's
    asset observations are already bound, so this operation does not do I/O.
    """

    def numeric_content(records: tuple[NumericDataset, ...]) -> list[str]:
        return sorted(_encode_declaration(_numerical_input_content(record)) for record in records)

    content = {
        "states": sorted(
            _encode_declaration(
                {
                    "id": record.id,
                    "record_id": record.record_id,
                    "origin": record.origin,
                    "content": _without_calculation_paths(scientific_state_content(record), record),
                    "calculation_inputs": _calculation_input_fingerprint(record),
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
                    "origin": record.origin,
                    "content": _without_calculation_paths(
                        scientific_reaction_content(record), record
                    ),
                    "datasets": numeric_content(record.datasets),
                    "calculation_inputs": _calculation_input_fingerprint(record),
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
        "state_definitions": sorted(
            _encode_declaration(_state_definition_content(state)) for state in definitions
        ),
    }
    return hashlib.sha256(_encode_declaration(content).encode("utf-8")).hexdigest()


def _numerical_input_content(record: NumericDataset) -> dict:
    content = scientific_dataset_content(dataset_payload(record))
    if (asset := record.asset) is not None:
        observation = asset.observed_input
        content["asset_input"] = {
            "located": asset.local_path is not None,
            "observed_sha256": observation[1] if observation is not None else None,
        }
    return content


def scientific_states_equivalent(left: StateRecord | dict, right: StateRecord | dict) -> bool:
    """Compare record science using verified target aliases when a merge needs it.

    Declaration fingerprints retain the written targets without graph inference.
    Ingestion and adoption call this separate comparison before accepting a
    second declaration under the same scientific source identity. Species and
    a separate structure field are verified independently, so an inconsistent
    target is never repaired by borrowing the other field.
    """
    return _state_contents_equivalent(
        scientific_state_content(left), scientific_state_content(right)
    )


def state_declarations_equivalent(left: StateRecord | dict, right: StateRecord | dict) -> bool:
    """Match one acquisition through verified target aliases, without losing copies."""
    return _state_contents_equivalent(state_record_content(left), state_record_content(right))


def _state_contents_equivalent(first: dict, second: dict) -> bool:
    """Explicit physical comparison, never a declaration hash or stored rewrite."""
    if first == second:
        return True
    target_fields = {"species", "structure"}
    if {key: value for key, value in first.items() if key not in target_fields} != {
        key: value for key, value in second.items() if key not in target_fields
    }:
        return False
    for content in (first, second):
        written = content.get("species")
        state = parse_state_id(written) if isinstance(written, str) else None
        if state is None:
            return False
        content["species"] = physical_state_id(state.id)
        if isinstance(structure := content.get("structure"), str):
            content["structure"] = physical_state_key(replace(state, structure=structure))[-1]
    return first == second
