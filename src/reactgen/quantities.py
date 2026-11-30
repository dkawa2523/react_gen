"""Assess requested quantities using canonical evidence and scientific evaluations.

This module binds quantity requests and projects their qualified results. It does
not generate candidates, fetch data, run engines, or approve source records.
"""

from __future__ import annotations

from collections.abc import Mapping
from copy import copy, deepcopy
from dataclasses import asdict, dataclass, field, replace
from re import fullmatch
from typing import TYPE_CHECKING, Literal, cast

from reactgen import data_requests
from reactgen.case import Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataRequest,
    bind_request_conditions,
    normalize_request,
    owned_value,
)
from reactgen.energy import ordinary_charge_partner
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence
from reactgen.model import (
    DECLARED_COLLISION_MARGINS,
    GROUP_ENERGY_LOWER,
    GROUP_ENERGY_UPPER,
    CandidateSet,
    QuantityCalculation,
    ReactionCandidate,
    Requirement,
    StateCandidate,
)
from reactgen.numeric import (
    ENERGY_TRANSFER_DEFINITIONS,
    INTERNAL_ENERGY_TRANSFER,
    DataUse,
    data_use,
    energy_transfer_direct_rank,
    energy_transfer_nominal_disagreement,
    energy_transfer_source_choice,
)
from reactgen.outcomes import numerical_outcome
from reactgen.process import heavy_level_correspondence
from reactgen.qualification import (
    FORMATION_ENTHALPY,
    affinity_qualifier,
    calculation_requirements,
    calculation_source_axes,
    calculation_source_inputs,
    collision_properties,
    energy_reference_key,
    energy_requirements,
    nasa_point_inputs,
    paired_property_evidence,
    preferred_property_key,
    preferred_thermo_key,
    property_declarations_conflict,
    property_offers,
    quantity_source_axes,
    reaction_quantity_offers,
    request_reference_matches,
    screening_inputs,
    state_quantity_policy,
    state_selection_requirement,
    thermal_representation_offer,
    thermo_declarations,
    thermo_offers,
    thermo_physical_key,
)
from reactgen.reaction_quantities import (
    ReactionContext,
    calculated_quantity,
    equilibrium_from_gibbs,
    quantity_collision,
    relaxation_energy_transfer,
)
from reactgen.records import (
    COLLISION_PROPERTY_UNITS,
    Property,
    ReactionObservable,
    ReactionRecord,
    StateRecord,
    Thermo,
    calculation_record_reference,
    energy_declarations_agree,
    property_has_point_qualifier,
    records_for_selection,
)
from reactgen.screening import calculation_reason
from reactgen.selection import (
    NUMERICAL_QUANTITIES,
    REACTION_RECORD_QUANTITIES,
    STATE_QUANTITIES,
    DataSelection,
)
from reactgen.state_support import assess_state_consistency
from reactgen.structure import physical_state_id
from reactgen.structure_inputs import structure_input
from reactgen.thermo import complete_formation_reference, proton_conjugate
from reactgen.units import energy_eV

if TYPE_CHECKING:
    from reactgen.assessment import Evaluation


CALCULATED_QUANTITIES = frozenset(
    {
        "state_energy_difference_eV",
        "delta_h_eV",
        "delta_h_standard_eV",
        "delta_g_eV",
        "equilibrium_constant_number_density",
        "collision_energy_margin_eV",
        "level_gap_1_eV",
        "level_gap_2_eV",
        GROUP_ENERGY_LOWER,
        GROUP_ENERGY_UPPER,
        *DECLARED_COLLISION_MARGINS,
        "proton_transfer_delta_h_eV",
        "proton_transfer_delta_g_eV",
    }
)
REACTION_QUANTITIES = NUMERICAL_QUANTITIES | REACTION_RECORD_QUANTITIES | CALCULATED_QUANTITIES


def validate_request(
    request: DataRequest, *, subject: Literal["state", "reaction"] | None = None
) -> None:
    """Reject invalid quantity/target combinations before looking for evidence.

    DataRequest also carries acquisition receipts, so the scientific quantity
    vocabulary belongs to this query boundary. Bound callers supply the actual
    subject; standalone configuration can use a physical state or reaction ID.
    Missing records and unimplemented definitions are separate outcomes.
    """
    if request.quantity not in STATE_QUANTITIES | REACTION_QUANTITIES:
        raise ValueError(f"unsupported quantity: {request.quantity}")
    if subject is None:
        if fullmatch(r"rxn_[0-9a-f]{12}", request.target):
            subject = "reaction"
        elif parse_state_id(request.target) is not None:
            subject = "state"
    if subject is not None:
        supported = STATE_QUANTITIES if subject == "state" else REACTION_QUANTITIES
        if request.quantity not in supported:
            raise ValueError(f"quantity {request.quantity!r} does not apply to a {subject} target")


@dataclass(frozen=True)
class QuantityResult:
    """One owned scientific outcome; public dictionaries are disposable projections.

    Calculations and coefficient use retain their existing physical result types.
    Point properties and structure inputs retain their quantity-specific payload.
    Complete dependencies are supplied by the calculation that consumed them.
    """

    request: DataRequest
    payload: QuantityCalculation | DataUse | Mapping
    selection_policy: Mapping = field(default_factory=dict)
    record_refs: tuple[str, ...] = ()
    selected_record_refs: tuple[str, ...] = ()
    dependencies: tuple[DataRequest, ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.payload, Mapping):
            envelope = {
                "target",
                "quantity",
                "related_state",
                "definition",
                "reference",
                "request",
                "selection_policy",
                "record_refs",
                "selected_record_refs",
                "dependency_requests",
            }
            object.__setattr__(
                self,
                "payload",
                owned_value(
                    {key: value for key, value in self.payload.items() if key not in envelope}
                ),
            )
        object.__setattr__(self, "selection_policy", owned_value(self.selection_policy))
        for name in ("record_refs", "selected_record_refs", "dependencies"):
            object.__setattr__(self, name, tuple(getattr(self, name)))

    @property
    def status(self) -> str:
        status = (
            self.payload.get("status") if isinstance(self.payload, Mapping) else self.payload.status
        )
        return (
            "available" if status in {"computed", "coefficient", "qualified"} else cast(str, status)
        )

    def document(self) -> dict:
        payload = (
            deepcopy(dict(self.payload))
            if isinstance(self.payload, Mapping)
            else asdict(self.payload)
        )
        payload.pop("dependencies", None)
        payload.pop("selection", None)
        payload.setdefault("requirements", [])
        result = (
            self.request.document()
            | payload
            | {
                "status": self.status,
                "request": self.request.document(),
                "selection_policy": deepcopy(self.selection_policy),
                "record_refs": list(self.record_refs),
                "selected_record_refs": list(self.selected_record_refs),
            }
        )
        if self.dependencies:
            result["dependency_requests"] = [item.document() for item in self.dependencies]
        for dataset in result.get("datasets", ()):
            dataset.update(numerical_outcome(dataset))
        result.update(numerical_outcome(result))
        return _document_value(result)

    def __deepcopy__(self, memo: dict) -> QuantityResult:
        return self


def _document_value(value):
    """Project owned payload containers to ordinary document dictionaries and lists."""
    if isinstance(value, dict):
        return {key: _document_value(item) for key, item in value.items()}
    if isinstance(value, tuple | list):
        return [_document_value(item) for item in value]
    return value


def energy_quantities(
    reaction: ReactionCandidate,
    evaluation: Evaluation,
    *,
    direction_only: bool = False,
) -> dict:
    """Publish the energy owner's typed outputs before a proposition consumes them."""
    if evaluation.conditions is None or evaluation.reaction_context is None:
        raise ValueError("energy quantities require a bound evaluation")
    inputs = evaluation.reaction_context
    batch = inputs.energy(reaction, evaluation.conditions)
    for quantity, calculation in batch.calculations.items():
        if direction_only and quantity != "level_gap_1_eV":
            continue
        if quantity == "state_energy_difference_eV" and calculation.status != "computed":
            # An omitted optional reference is not a physical prerequisite.
            # Explicit queries still retain its absence and source work.
            continue
        resolve(
            DataRequest(reaction.id, quantity),
            candidates=inputs.candidates,
            evaluation=evaluation,
            catalog=inputs.catalog,
            conditions=evaluation.conditions,
        )
    return batch.claims


def available_state_properties(evaluation: Evaluation) -> None:
    """Evaluate the point properties actually supplied by the selected local records."""
    if evaluation.conditions is None or evaluation.reaction_context is None:
        raise ValueError("state properties require a bound evaluation")
    inputs = evaluation.reaction_context
    for target, evidence in evaluation.state_evidence.items():
        for quantity in collision_properties(target, evidence, inputs.values):
            resolve(
                DataRequest(target, quantity),
                candidates=inputs.candidates,
                evaluation=evaluation,
                catalog=inputs.catalog,
                conditions=evaluation.conditions,
            )


def resolve(
    request: DataRequest,
    *,
    candidates: CandidateSet,
    evaluation: Evaluation,
    catalog: EvidenceCatalog,
    conditions: Conditions,
    selection: DataSelection | None = None,
) -> QuantityResult:
    """Own one complete scientific result, independently of optional proposition stages.

    Other source policies are transient queries. This evaluation owns the
    original asset locations; using another catalog requires a new analysis.
    """
    if evaluation.reaction_context is None or evaluation.reaction_context.catalog is not catalog:
        raise ValueError("evidence catalog differs from the evaluation; analyze again")
    validate_request(
        request,
        subject="reaction"
        if request.target in candidates.reactions
        else "state"
        if request.target in candidates.states
        else None,
    )
    request = data_requests.bound_request(request, conditions)
    if selection is None:
        selection = evaluation.data_selection
    if selection is not None:
        selection = selection.bound(conditions)
    if selection != evaluation.data_selection:
        evaluation = _query_evaluation(evaluation, selection)
    if (cached := evaluation.quantity_results.get(request.key)) is not None:
        return cached
    payload = _assess(
        request,
        candidates=candidates,
        evaluation=evaluation,
        catalog=catalog,
        conditions=conditions,
        selection=selection,
    )
    dependencies = (
        payload.dependencies
        if isinstance(payload, QuantityCalculation)
        else payload.get("dependencies", ())
        if isinstance(payload, dict)
        else ()
    )
    document, refs, selected, available = _result_sources(payload)
    selected_requests = {
        term["request_key"] for term in document.get("inputs", ()) if "request_key" in term
    }
    if isinstance(payload, QuantityCalculation):
        _, evidence = catalog.query(request, candidates=candidates)
        refs.update(_matching_record_refs(request, evidence))
    for dependency in dependencies:
        if dependency.key == request.key:
            raise ValueError("a calculation cannot depend on its own quantity request")
        outcome = resolve(
            dependency,
            candidates=candidates,
            evaluation=evaluation,
            catalog=catalog,
            conditions=conditions,
            selection=selection,
        )
        refs.update(outcome.record_refs)
        if available and outcome.request.key in selected_requests:
            selected.update(outcome.selected_record_refs)
    refs.update(_requirement_references(document, catalog, candidates))
    policy = selection.for_request(request) if selection else None
    result = QuantityResult(
        request,
        payload,
        policy.document() if policy else {},
        tuple(sorted(refs)),
        tuple(sorted(selected)),
        dependencies,
    )
    _retain_referenced_sources(evaluation, catalog, refs)
    evaluation._quantity_results[request.key] = result
    return result


def _query_evaluation(evaluation: Evaluation, selection: DataSelection | None) -> Evaluation:
    """Own tentative quantities without publishing an unselected source route.

    Immutable results can be reused under the same policy. A transient policy
    gets an empty quantity cache, shared only by its own dependency evaluation.
    """
    branch = copy(evaluation)
    branch._quantity_results = (
        dict(evaluation.quantity_results) if selection == evaluation.data_selection else {}
    )
    branch.data_selection = selection
    branch.calculation_sources = dict(evaluation.calculation_sources)
    branch.referenced_state_records = dict(evaluation.referenced_state_records)
    return branch


def _result_sources(
    payload: QuantityCalculation | DataUse | dict,
) -> tuple[dict, set[str], set[str], bool]:
    document = asdict(payload) if not isinstance(payload, dict) else payload
    refs = set(document.get("record_refs", ())) | _input_references(document)
    selected = set(document.get("selected_record_refs", document.get("record_refs", ())))
    selected.update(_input_references(document.get("inputs", ())))
    if isinstance(payload, DataUse) and payload.dataset_id:
        refs.add(payload.dataset_id)
        selected.add(payload.dataset_id)
    status = document["status"]
    available = status in {"computed", "coefficient", "qualified", "available"}
    return document, refs, selected if available else set(), available


def _requirement_references(
    document: dict, catalog: EvidenceCatalog, candidates: CandidateSet
) -> set[str]:
    refs: set[str] = set()
    quoted = {
        item["target"]
        for item in document.get("requirements", ())
        if item["target"].startswith("record-ref:")
    }
    if quoted:
        # A review can cite an original declaration that is not an eligible
        # offer for its data request. Retain that exact declaration, without
        # changing its target, qualification or numerical meaning.
        originals: list[StateRecord | ReactionRecord] = [
            *catalog.state_records,
            *catalog.reaction_records,
        ]
        refs.update(
            reference
            for record in originals
            if (reference := calculation_record_reference(record)) in quoted
        )
    for requirement in document.get("requirements", ()):
        if declared := requirement.get("data_request"):
            dependency = normalize_request(DataRequest(**declared))
            _, evidence = catalog.query(dependency, candidates=candidates)
            refs.update(_matching_record_refs(dependency, evidence))
    return refs


def _reaction_context(evaluation: Evaluation, selection: DataSelection | None) -> ReactionContext:
    if evaluation.reaction_context is None:
        raise ValueError("reaction inputs are not bound to the evaluation; analyze again")
    return evaluation.reaction_context.for_selection(selection)


def _assess(
    request: DataRequest,
    *,
    candidates: CandidateSet,
    evaluation: Evaluation,
    catalog: EvidenceCatalog,
    conditions: Conditions,
    selection: DataSelection | None,
) -> QuantityCalculation | DataUse | dict:
    if problem := _request_problem(request):
        responsibility, reason = problem
        return _request_failure(request, "not_supported", reason, responsibility=responsibility)
    effective = bind_request_conditions(request, conditions)
    if request.target not in candidates.reactions and fullmatch(
        r"rxn_[0-9a-f]{12}", request.target
    ):
        reason = "the requested reaction has not been generated in this candidate scope"
        return _request_failure(
            request,
            "not_generated",
            reason,
            (Requirement("identity", request.target, request.quantity, reason),),
        )
    if request.quantity == "structure_identity":
        return structure_input(request, catalog, selection or DataSelection())
    candidate: StateCandidate | ReactionCandidate
    evidence: StateEvidence | ReactionEvidence
    if request.target in candidates.reactions and request.target in evaluation.reaction_evidence:
        candidate = candidates.reactions[request.target]
        evidence = evaluation.reaction_evidence[request.target]
    elif request.target in evaluation.state_evidence:
        state_candidate = candidates.states.get(request.target) or parse_state_id(request.target)
        if state_candidate is None:
            raise ValueError("state evaluation has no identified target")
        candidate = state_candidate
        evidence = evaluation.state_evidence[request.target]
    else:
        candidate, evidence = catalog.query(request, candidates=candidates)
    refs = _matching_record_refs(request, evidence)
    validate_request(
        request, subject="reaction" if isinstance(candidate, ReactionCandidate) else "state"
    )
    if isinstance(candidate, ReactionCandidate):
        result = _reaction_data_request(
            request,
            candidate,
            replace(cast(ReactionEvidence, evidence), selection=selection, target=candidate.id),
            evaluation,
            effective,
            selection,
            catalog,
            candidates,
        )
    else:
        if request.quantity in {"ionization_energy_eV", "electron_affinity_eV"}:
            evidence = _charge_request_evidence(
                request,
                candidate,
                cast(StateEvidence, evidence),
                _reaction_context(evaluation, selection),
            )
        result = _matched_state_request(
            request,
            candidate,
            cast(StateEvidence, evidence),
            candidates,
            effective,
            catalog,
            selection,
        )
    if isinstance(result, dict):
        result["selected_record_refs"] = (
            list(result.get("selected_record_refs", result.get("record_refs", ())))
            if result["status"] == "available"
            else []
        )
        result["record_refs"] = sorted(set(result.get("record_refs", ())) | refs)
    return result


def _charge_request_evidence(
    request: DataRequest,
    candidate: StateCandidate,
    evidence: StateEvidence,
    context: ReactionContext,
) -> StateEvidence:
    """Pass retained model applications to the exact charge-quantity consumer.

    The context proves ground roles and native correspondences; a request or
    source preference alone cannot create those roles. Other leaf quantities
    do not prepare charge-pair model inputs.
    """
    targets = {candidate.id: candidate}
    if request.related_state is not None:
        related = parse_state_id(request.related_state)
        if related is not None:
            targets[related.id] = related
    return replace(
        evidence,
        source_bindings=context.bindings_for_targets(targets),
        charge_pairs=context.pairs_for_targets(
            targets,
            source_quantities={
                calculation_record_reference(record): {request.quantity}
                for record in (*evidence.records, *evidence.related_records)
            },
        ),
    )


def _input_references(value: object) -> set[str]:
    if isinstance(value, dict):
        own = {
            value[name] for name in ("record_ref", "dataset_id") if isinstance(value.get(name), str)
        }
        return own | {ref for item in value.values() for ref in _input_references(item)}
    if isinstance(value, tuple | list):
        return {ref for item in value for ref in _input_references(item)}
    return set()


def _matching_record_refs(
    request: DataRequest, evidence: StateEvidence | ReactionEvidence
) -> set[str]:
    if isinstance(evidence, StateEvidence):
        return {
            calculation_record_reference(record)
            for record in (*evidence.records, *evidence.related_records)
            if request.quantity in record.properties
            or (request.quantity == "thermochemical_model" and record.thermo is not None)
        }
    quantity = {
        "state_energy_difference_eV": "delta_e_eV",
        "delta_g_eV": "delta_g_standard_eV",
    }.get(request.quantity, request.quantity)
    refs = {
        calculation_record_reference(record)
        for record in (*evidence.records, *evidence.observable_records, *evidence.related_records)
        if quantity in record.energy_properties
    }
    refs.update(
        dataset.id
        for dataset in evidence.datasets
        if dataset.kind == request.quantity and request.definition in {None, dataset.observable}
    )
    return refs


def _retain_referenced_sources(
    evaluation: Evaluation, catalog: EvidenceCatalog, refs: set[str]
) -> None:
    if not refs:
        return
    if evaluation.quantity_source_index is None:
        represented = {
            calculation_record_reference(record)
            for matched in evaluation.state_evidence.values()
            for record in (*matched.records, *matched.related_records)
        }
        represented.update(
            calculation_record_reference(record)
            for matched in evaluation.reaction_evidence.values()
            for record in (*matched.records, *matched.related_records, *matched.observable_records)
        )
        originals: list[StateRecord | ReactionRecord] = list(catalog.state_records)
        originals.extend(catalog.reaction_records)
        evaluation.quantity_source_index = {
            ref: record
            for record in originals
            if (ref := calculation_record_reference(record)) not in represented
        }
    for ref in sorted(refs):
        record = evaluation.quantity_source_index.get(ref)
        if isinstance(record, StateRecord):
            held = evaluation.referenced_state_records.get(record.candidate.id, ())
            if record not in held:
                evaluation.referenced_state_records[record.candidate.id] = (*held, record)
        elif isinstance(record, ReactionRecord):
            evaluation.calculation_sources[ref] = record


def _matched_state_request(
    request: DataRequest,
    candidate: StateCandidate,
    evidence: StateEvidence,
    candidates: CandidateSet,
    effective: Conditions,
    catalog: EvidenceCatalog,
    selection: DataSelection | None,
) -> dict:
    matched = replace(evidence, target=candidate.id, selection=selection)
    aliases = (
        {
            name: state.id
            for name, state in catalog.verified_state_aliases(
                (request.target, request.related_state)
            ).items()
        }
        if request.related_state is not None
        else {}
    )
    if issue := _proton_pair_issue(request, candidate, aliases):
        return issue
    if issue := _thermal_model_identity_issue(request, candidate):
        return issue
    representation = assess_state_consistency(candidate)
    if representation.verdict == "fail":
        return _request_failure(
            request,
            "not_applicable",
            "quantity target has an inconsistent representation: " + representation.message,
        )
    if representation.verdict == "unknown" and matched.match != "exact":
        return _request_failure(
            request,
            "identity_unresolved",
            representation.message,
            representation.requirements,
        )
    affinity = request.quantity in {"proton_affinity_eV", "gas_basicity_eV"}
    if matched.match != "exact" and not (affinity and matched.match == "none"):
        if matched.match == "none":
            reason = "no state record supplies the requested target and quantity"
            return _request_failure(
                request,
                "unavailable",
                reason,
                (Requirement("source_information", candidate.id, request.quantity, reason),),
            )
        reason = f"state records match {matched.match}, not the exact target"
        return _request_failure(
            request,
            "identity_unresolved",
            reason,
            (Requirement("identity", candidate.id, request.quantity, reason),),
        )
    result = state_data_request(
        request,
        candidate,
        matched,
        effective,
        states=candidates.states,
        related_aliases=aliases,
    )
    related_target = request.related_state or ""
    related_names = {
        prop.related_state
        for record in matched.records
        if (prop := record.properties.get(request.quantity)) is not None
        and prop.related_state is not None
        and prop.related_state in aliases
        and aliases[prop.related_state] == aliases.get(related_target, related_target)
    }
    if related_names:
        result["selected_record_refs"] = (
            list(result.get("record_refs", ())) if result["status"] == "available" else []
        )
        result["record_refs"] = sorted(
            set(result.get("record_refs", ()))
            | {
                calculation_record_reference(record)
                for record in catalog.state_alias_records(
                    {name: aliases[name] for name in related_names}
                )
            }
        )
    return result


def _request_problem(
    request: DataRequest,
) -> tuple[Literal["unsupported_inputs", "external_models"], str] | None:
    """Check query coordinates and implemented models independently of record coverage."""
    if reason := _request_input_problem(request):
        return "unsupported_inputs", reason
    if request.definition is None:
        return None
    definitions = {
        "state_energy_difference_eV": {
            "products_minus_reactants",
            TOTAL_INTERNAL_STATE_DIFFERENCE,
        },
        "delta_h_standard_eV": {"standard_reaction_enthalpy"},
        "delta_g_eV": {"standard_reaction_gibbs_energy"},
    }
    if request.quantity in CALCULATED_QUANTITIES and (
        request.definition not in definitions.get(request.quantity, set())
    ):
        return "external_models", "the requested definition is not implemented for this calculation"
    if request.quantity == "energy_transfer_coefficient" and (
        request.definition not in ENERGY_TRANSFER_DEFINITIONS
    ):
        return "external_models", "unsupported energy-transfer definition"
    if request.quantity == "thermochemical_model" and request.definition != "NASA7":
        return "external_models", "the requested thermochemical model definition is not implemented"
    return None


def _request_input_problem(request: DataRequest) -> str | None:
    if problem := _reference_problem(request):
        return problem
    if set(request.conditions) - data_requests.condition_fields(request.quantity):
        return "the quantity does not consume the requested conditions"
    if request.related_state is not None:
        if request.quantity in REACTION_QUANTITIES:
            return "reaction quantities do not accept related_state"
        if request.quantity not in {
            "ionization_energy_eV",
            "electron_affinity_eV",
            "excitation_energy_eV",
            "proton_affinity_eV",
            "gas_basicity_eV",
        }:
            return "this quantity has no implemented related-state query"
    return None


def _reference_problem(request: DataRequest) -> str | None:
    if not request.reference:
        return None
    if request.quantity in {"proton_affinity_eV", "gas_basicity_eV"}:
        allowed = {"temperature_K"}
        if request.quantity == "gas_basicity_eV":
            allowed.add("standard_pressure_Pa")
        return (
            "the affinity reference accepts only " + ", ".join(sorted(allowed))
            if set(request.reference) - allowed
            else None
        )
    if request.quantity == "thermochemical_model":
        return (
            "NASA7 consumes a temperature and standard pressure reference"
            if set(request.reference) - {"temperature_K", "standard_pressure_Pa"}
            else None
        )
    return (
        None
        if request.quantity
        in {
            FORMATION_ENTHALPY,
            "proton_affinity_eV",
            "gas_basicity_eV",
            "ionization_energy_eV",
            "electron_affinity_eV",
            "excitation_energy_eV",
        }
        else "the quantity does not consume a reference"
    )


def data_prerequisites(outcome: dict) -> tuple[DataRequest, ...]:
    """Read the explicit request references emitted by quantity owners."""
    return tuple(
        DataRequest(**item["data_request"])
        for item in outcome.get("requirements", ())
        if item.get("data_request") is not None
    )


def _request_failure(
    request: DataRequest,
    status: str,
    reason: str,
    requirements: tuple[Requirement, ...] = (),
    *,
    responsibility: Literal["unsupported_inputs", "external_models"] | None = None,
) -> dict:
    if status == "not_supported":
        if responsibility is None:
            raise ValueError("an unsupported quantity request needs its owning responsibility")
        requirements = (
            Requirement(
                responsibility,
                request.target,
                request.quantity,
                reason,
                related_state=request.related_state,
                data_request=request,
            ),
        )
    requirements = tuple(
        replace(item, data_request=request)
        if item.data_request is not None
        and (item.data_request.target, item.data_request.quantity)
        == (request.target, request.quantity)
        else item
        for item in requirements
    )
    return request.document() | {
        "status": status,
        "reason": reason,
        "requirements": [asdict(item) for item in requirements],
        "record_refs": [],
    }


def _reaction_data_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    conditions: Conditions,
    selection: DataSelection | None,
    catalog: EvidenceCatalog,
    candidates: CandidateSet,
) -> QuantityCalculation | DataUse | dict:
    if request.quantity == "rate_coefficient":
        return _coefficient_request(
            request,
            reaction,
            evidence,
            evaluation,
            conditions,
            selection,
        )
    if request.quantity == "energy_transfer_coefficient":
        return _energy_transfer_request(
            request, reaction, evidence, evaluation, conditions, selection, catalog, candidates
        )
    if request.quantity in NUMERICAL_QUANTITIES:
        return _native_data_request(request, reaction, evidence, conditions, selection)
    if request.quantity in REACTION_RECORD_QUANTITIES:
        return reaction_record_request(request, evidence)
    return _calculated_reaction_request(
        request, reaction, evidence, evaluation, conditions, selection, catalog, candidates
    )


def _calculated_reaction_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    conditions: Conditions,
    selection: DataSelection | None,
    catalog: EvidenceCatalog,
    candidates: CandidateSet,
) -> QuantityCalculation | dict:
    result = None
    if request.quantity in CALCULATED_QUANTITIES:
        if request.quantity == "equilibrium_constant_number_density":
            dependency_request = equilibrium_gibbs_request(request, conditions)
            dependency = resolve(
                dependency_request,
                candidates=candidates,
                evaluation=evaluation,
                catalog=catalog,
                conditions=conditions,
                selection=selection,
            )
            if not isinstance(dependency.payload, QuantityCalculation):
                raise TypeError("standard Gibbs evaluation must return a calculated quantity")
            result = equilibrium_from_gibbs(reaction, dependency.payload, dependency.request)
        else:
            result = calculated_quantity(
                request,
                reaction,
                _reaction_context(evaluation, selection),
                conditions,
                evidence,
            )
    if result is None:
        return _request_failure(
            request,
            "not_applicable",
            "the requested quantity has no applicable calculation for this reaction",
        )
    return result


def _coefficient_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    conditions: Conditions,
    selection: DataSelection | None,
) -> DataUse:
    if request.definition is not None:
        evidence = replace(
            evidence,
            records=tuple(
                replace(
                    record,
                    datasets=tuple(
                        dataset
                        for dataset in record.datasets
                        if dataset.observable == request.definition
                    ),
                )
                for record in evidence.records
            ),
            overlay_datasets=tuple(
                dataset
                for dataset in evidence.overlay_datasets
                if dataset.observable == request.definition
            ),
        )
    inputs = _reaction_context(evaluation, selection)
    return data_use(
        reaction,
        evidence,
        conditions,
        selection.for_leaf(request) if selection else None,
        equation_refuted=inputs.facts[reaction.id].conservation.verdict == "fail",
        collision=quantity_collision(
            reaction,
            _reaction_context(evaluation, selection),
            conditions,
        ),
    )


def _energy_transfer_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    conditions: Conditions,
    selection: DataSelection | None,
    catalog: EvidenceCatalog,
    candidates: CandidateSet,
) -> QuantityCalculation | dict:
    context = _reaction_context(evaluation, selection)
    facts = context.facts[reaction.id]
    consistency = (
        context.event_consistency(reaction, conditions)
        if facts.conservation.verdict != "fail"
        else facts.consistency
    )
    if any(claim.verdict == "fail" for claim in (facts.conservation, consistency)):
        rejected = facts.conservation if facts.conservation.verdict == "fail" else consistency
        return _request_failure(
            request,
            "not_applicable",
            "energy transfer requires a conserved, consistent event: " + rejected.message,
        )
    direct = _native_data_request(request, reaction, evidence, conditions, selection)
    policy = selection.for_request(request) if selection else None
    if (
        request.definition != INTERNAL_ENERGY_TRANSFER
        or not heavy_level_correspondence(reaction, candidates.states)
        or (policy is not None and policy.record is not None)
    ):
        return direct
    trial = (
        _query_evaluation(evaluation, selection)
        if direct["status"] in {"available", "conflict"}
        else evaluation
    )
    derived, derived_rank = _derived_energy_transfer_request(
        request, reaction, evidence, trial, conditions, selection, catalog, candidates
    )
    if derived.status != "computed":
        return direct if direct["status"] in {"available", "conflict"} else derived
    if direct["status"] not in {"available", "conflict"}:
        return derived
    direct_rank = energy_transfer_direct_rank(direct, evidence.datasets, policy)
    native = direct | {
        "operation": "direct_energy_transfer",
        "inputs": [{"dataset_id": direct["dataset_id"]}] if direct["status"] == "available" else [],
    }
    disagrees = direct["status"] == "conflict"
    if direct["status"] == "available":
        dataset = next(item for item in evidence.datasets if item.id == direct["dataset_id"])
        disagrees = energy_transfer_nominal_disagreement(
            dataset, direct["value"], cast(float, derived.value), reaction
        )
    choice = energy_transfer_source_choice(direct["status"], direct_rank, derived_rank, disagrees)
    if choice == "direct" and direct["status"] == "conflict":
        return direct
    if trial is not evaluation:
        evaluation._quantity_results.update(trial.quantity_results)
        evaluation.calculation_sources.update(trial.calculation_sources)
        evaluation.referenced_state_records.update(trial.referenced_state_records)
    return _energy_transfer_source_result(request, native, derived, choice, disagrees)


def _energy_transfer_source_result(
    request: DataRequest,
    direct: dict,
    derived: QuantityCalculation,
    choice: str,
    disagrees: bool,
) -> dict:
    calculated = asdict(derived)
    calculated.pop("dependencies")
    reason = (
        "direct and closed-event nominal energy-transfer values differ at the same conditions"
        if disagrees
        else "direct and closed-event nominal energy-transfer values are compatible "
        "within source-declared bounds or numerical precision"
    )
    if choice == "conflict":
        result = _request_failure(
            request,
            "conflict",
            reason,
            (
                Requirement(
                    "source_selection",
                    request.target,
                    request.quantity,
                    "select between the direct and closed-event sources with data_selection",
                ),
            ),
        ) | {"value": None, "unit": "eV*m3/s", "inputs": [], "alternatives": [direct, calculated]}
    else:
        result = deepcopy(direct) if choice == "direct" else calculated
        result["status"] = "available"
        result["alternatives"] = [calculated if choice == "direct" else direct]
        result["reason"] += "; " + reason + "; selected by the source policy"
    return result | {
        "operation": "energy_transfer_source_selection",
        "dependencies": derived.dependencies,
    }


def _derived_energy_transfer_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    conditions: Conditions,
    selection: DataSelection | None,
    catalog: EvidenceCatalog,
    candidates: CandidateSet,
) -> tuple[QuantityCalculation, tuple[int, ...]]:
    context = _reaction_context(evaluation, selection)
    policy = selection.for_request(request) if selection else None
    dependencies = tuple(
        data_requests.bound_request(
            DataRequest(
                reaction.id,
                name,
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE
                if name == "state_energy_difference_eV"
                else None,
                conditions={
                    key: value
                    for key, value in request.conditions.items()
                    if key in data_requests.condition_fields(name)
                },
            ),
            conditions,
        )
        for name in ("state_energy_difference_eV", "rate_coefficient")
    )
    endpoint, rate = (
        resolve(
            dependency,
            candidates=candidates,
            evaluation=evaluation,
            catalog=catalog,
            conditions=conditions,
            selection=selection,
        ).payload
        for dependency in dependencies
    )
    if not isinstance(endpoint, QuantityCalculation) or not isinstance(rate, DataUse):
        reason = "the endpoint or event coefficient has no supported evaluation for this event"
        return QuantityCalculation(
            "unavailable",
            None,
            "eV*m3/s",
            reason,
            tuple(
                Requirement(
                    "external_models",
                    dependency.target,
                    dependency.quantity,
                    reason,
                    data_request=dependency,
                )
                for dependency in dependencies
            ),
            inputs=tuple({"request_key": dependency.key} for dependency in dependencies),
            operation="isolated_binary_nonradiative_internal_transfer",
            dependencies=dependencies,
        ), ()
    result = relaxation_energy_transfer(
        reaction, context, endpoint, rate, input_requests=dependencies
    )
    rank: tuple[int, ...] = ()
    if result.status == "computed" and policy is not None:
        source_records: tuple[StateRecord | ReactionRecord, ...] = (
            *catalog.state_records,
            *catalog.reaction_records,
        )
        sources = {calculation_record_reference(record): record for record in source_records}
        source_inputs = calculation_source_inputs(
            endpoint.inputs,
            {
                key: value.document().get("inputs", ())
                for key, value in evaluation.quantity_results.items()
            },
        )
        axes = list(calculation_source_axes(source_inputs, sources))
        axes.extend(
            (dataset.method, dataset.provenance.provider, dataset.provenance.collection)
            for dataset in evidence.datasets
            if dataset.id == rate.dataset_id
        )
        selected_rank = policy.route_rank(axes)
        if selected_rank is None:
            reason = "contributing energy and rate sources do not satisfy energy-transfer selection"
            result = replace(
                result,
                status="unavailable",
                value=None,
                reason=reason,
                requirements=(
                    Requirement("source_selection", request.target, request.quantity, reason),
                ),
            )
        elif policy.mode == "prefer":
            rank = selected_rank
    return result, rank


def equilibrium_gibbs_request(request: DataRequest, conditions: Conditions) -> DataRequest:
    """Bind the standard Gibbs dependency at the equilibrium request's own point."""
    return data_requests.bound_request(
        DataRequest(request.target, "delta_g_eV", conditions=request.conditions), conditions
    )


def reaction_record_request(request: DataRequest, evidence: ReactionEvidence) -> dict:
    """Evaluate matched channel/path scalars without lookup, IO or engine execution.

    Runtime and archive validation supply every matching declaration. This owner
    qualifies, selects and compares the quantity and its path/definition scope.
    """
    validate_request(request, subject="reaction")
    if problem := _request_problem(request):
        responsibility, reason = problem
        return _request_failure(request, "not_supported", reason, responsibility=responsibility)
    if evidence.selection is not None:
        evidence = replace(evidence, selection=evidence.selection.for_leaf(request))
    policy = evidence.selection.for_request(request) if evidence.selection else None
    records = (*evidence.records, *evidence.observable_records)
    offers = reaction_quantity_offers(evidence, request.quantity, definition=request.definition)
    if not offers:
        if reaction_quantity_offers(
            evidence, request.quantity, definition=request.definition, apply_selection=False
        ):
            return _request_failure(
                request,
                "unavailable",
                "qualified declarations are excluded by the requested record or only restrictions",
                (
                    Requirement(
                        "source_selection",
                        request.target,
                        request.quantity,
                        "choose an eligible record or relax data_selection",
                    ),
                ),
            )
        scoped = (
            records_for_selection(records, policy.record)
            if policy is not None and policy.record is not None
            else records
        )
        declared = [
            record
            for record in scoped
            if request.quantity in record.energy_properties
            and (
                policy is None
                or policy.allows(*quantity_source_axes(record.energy_properties[request.quantity]))
            )
        ]
        reason = "no qualified reaction record supplies the requested quantity and definition"
        requirements = tuple(
            replace(item, data_request=request)
            for record in declared
            for item in calculation_requirements((record,), request.quantity, policy)
            or (
                Requirement(
                    "source_review",
                    calculation_record_reference(record),
                    request.quantity,
                    "review this record's target, definition, reference and qualification",
                ),
            )
        )
        return _request_failure(
            request,
            "review_required" if declared else "unavailable",
            reason,
            requirements
            or (
                Requirement(
                    "source_information",
                    request.target,
                    request.quantity,
                    reason,
                    data_request=request,
                ),
            ),
        ) | {"record_refs": sorted(calculation_record_reference(record) for record in declared)}
    references = {repr(getattr(prop, "reaction_conditions", None)) for _, prop in offers}
    if len(references) != 1 or not energy_declarations_agree([prop for _, prop in offers]):
        return _request_failure(
            request,
            "conflict",
            "qualified reaction quantities differ in value or path reference; review the "
            "records and use data_selection to choose the intended source or path",
            (
                Requirement(
                    "source_selection",
                    request.target,
                    request.quantity,
                    "resolve conflicting values or path references with data_selection",
                ),
            ),
        ) | {"record_refs": sorted(calculation_record_reference(record) for record, _ in offers)}
    record, prop = min(offers, key=lambda offer: calculation_record_reference(offer[0]))
    return request.document() | {
        "status": "available",
        "value": energy_eV(cast(float, prop.value), prop.unit),
        "unit": "eV",
        "record_refs": [calculation_record_reference(record)],
        "numerical_use": "reviewed"
        if prop.reviewed_for(request.quantity)
        else "checked_calculation",
        "conditions": asdict(prop.reaction_conditions)
        if isinstance(prop, ReactionObservable)
        else {},
    }


def _native_data_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    conditions: Conditions,
    selection: DataSelection | None,
) -> dict:
    def applies(dataset) -> bool:
        return dataset.kind == request.quantity and request.definition in {None, dataset.observable}

    scoped = replace(
        evidence,
        records=tuple(
            replace(record, datasets=tuple(filter(applies, record.datasets)))
            for record in evidence.records
        ),
        overlay_datasets=tuple(filter(applies, evidence.overlay_datasets)),
    )
    if not scoped.datasets:
        return _request_failure(
            request,
            "unavailable",
            "no numerical record supplies this native quantity and definition",
            (
                Requirement(
                    "source_information",
                    request.target,
                    request.quantity,
                    "obtain a native numerical representation for this target and definition",
                    data_request=request,
                ),
            ),
        )
    use = data_use(
        reaction,
        scoped,
        conditions,
        selection.for_leaf(request) if selection else None,
        native_quantity=request.quantity,
    )
    result = asdict(use)
    if request.quantity != "rate_coefficient" and use.dataset_id is not None:
        native = next(item for item in use.datasets if item.dataset_id == use.dataset_id)
        result = asdict(native)
        result["status"] = "available" if native.status == "valid" else native.status
    elif use.status == "coefficient":
        result["status"] = "available"
    if (
        request.quantity == "energy_transfer_coefficient"
        and use.status == "unavailable"
        and use.datasets
        and all(item.status == "out_of_range" for item in use.datasets)
    ):
        result["status"] = "out_of_range"
    return request.document() | result | {"record_refs": [use.dataset_id] if use.dataset_id else []}


def state_data_request(
    request: DataRequest,
    state: StateCandidate,
    evidence: StateEvidence,
    conditions: Conditions,
    *,
    states: Mapping[str, StateCandidate],
    related_aliases: Mapping[str, str],
) -> dict:
    """Evaluate matched state declarations without record lookup, IO or model execution.

    Runtime and archive validation supply the identified target, qualified originals
    and validated aliases. This owner retains quantity-specific comparison and scope.
    """
    validate_request(request, subject="state")
    if problem := _request_problem(request):
        responsibility, reason = problem
        return _request_failure(request, "not_supported", reason, responsibility=responsibility)
    if evidence.selection is not None:
        evidence = replace(evidence, selection=evidence.selection.for_leaf(request))
    if request.quantity == "thermochemical_model":
        return _thermal_model_request(request, state, evidence, conditions)
    if issue := _proton_pair_issue(request, state, related_aliases):
        return issue
    if request.related_state is not None:
        scoped = _paired_state_evidence(request, state, evidence, states, related_aliases)
        if isinstance(scoped, dict):
            return scoped
        evidence = scoped
    if request.definition is not None:
        evidence = replace(
            evidence,
            records=tuple(
                record
                for record in evidence.records
                if record.properties.get(request.quantity) is not None
                and record.properties[request.quantity].definition == request.definition
            ),
        )
    if request.quantity in COLLISION_PROPERTY_UNITS:
        values = screening_inputs({state.id: evidence}, {state.id: state}, quantities=("mass_amu",))
        result = collision_properties(state.id, evidence, values).get(request.quantity)
        if result is None:
            return _request_failure(
                request,
                "unavailable",
                "no qualified selected point property",
                _state_quantity_work(request, evidence),
            )
        return (
            request.document()
            | result
            | {
                "status": "available" if result["status"] == "qualified" else result["status"],
                "record_refs": [item["record_ref"] for item in result["records"]],
                "requirements": [asdict(item) for item in _state_quantity_work(request, evidence)]
                if result["status"] == "conflict"
                else [],
                "reason": "qualified selected point property"
                if result["status"] == "qualified"
                else "qualified point properties require source selection",
            }
        )
    return _energy_property_request(request, state, evidence, conditions)


def _paired_state_evidence(
    request: DataRequest,
    state: StateCandidate,
    evidence: StateEvidence,
    states: Mapping[str, StateCandidate],
    aliases: Mapping[str, str],
) -> StateEvidence | dict:
    scoped = _request_related_evidence(request, state, evidence, states, aliases)
    if (
        request.quantity not in {"proton_affinity_eV", "gas_basicity_eV"}
        and not scoped.records
        and any(request.quantity in record.properties for record in evidence.records)
    ):
        reason = "the offered quantity does not identify the requested endpoint pair"
        return _request_failure(
            request,
            "identity_unresolved",
            reason,
            (
                Requirement(
                    "identity",
                    state.id,
                    request.quantity,
                    reason,
                    related_state=request.related_state,
                ),
            ),
        )
    return scoped


def _proton_pair_issue(
    request: DataRequest, state: StateCandidate, aliases: Mapping[str, str]
) -> dict | None:
    """Apply the same gas conjugate-pair scope before lookup and archived evaluation."""
    if request.quantity not in {"proton_affinity_eV", "gas_basicity_eV"}:
        return None
    if state.phase not in {"gas", "unknown"}:
        return _request_failure(request, "not_applicable", "PA/GB describe gas protonation")
    if request.related_state is None:
        return None
    acid = parse_state_id(aliases.get(request.related_state, request.related_state))
    correspondence = proton_conjugate(state, acid) if acid is not None else False
    if correspondence is True:
        return None
    if correspondence is False:
        return _request_failure(
            request, "not_applicable", "the requested states are not a gas protonation pair"
        )
    reason = (
        "resolve the phase, internal state and retained isotope inventory of the conjugate pair"
    )
    return _request_failure(
        request,
        "identity_unresolved",
        reason,
        (
            Requirement(
                "identity", state.id, request.quantity, reason, related_state=request.related_state
            ),
        ),
    )


def _state_quantity_work(request: DataRequest, evidence: StateEvidence) -> tuple[Requirement, ...]:
    if requirements := state_selection_requirement(evidence, request.quantity):
        return tuple(replace(item, data_request=request) for item in requirements)
    if requirements := calculation_requirements(
        evidence.records, request.quantity, state_quantity_policy(evidence, request.quantity)
    ):
        return tuple(replace(item, data_request=request) for item in requirements)
    models = request.quantity == "thermochemical_model"
    offers = [
        record
        for record in evidence.records
        if (record.thermo is not None if models else request.quantity in record.properties)
    ]
    if offers:
        qualified = (
            all(thermal_representation_offer(record) is not None for record in offers)
            if models
            else len(property_offers(evidence, request.quantity)) == len(offers)
        )
        role = "source_selection" if len(offers) > 1 and qualified else "source_review"
        reason = (
            "choose among the qualified quantity declarations"
            if role == "source_selection"
            else (
                "review this quantity's qualification, definition and unit "
                "independently of state support"
            )
        )
    else:
        role, reason = (
            "source_information",
            "obtain a declaration for this exact target and quantity",
        )
    return (Requirement(role, request.target, request.quantity, reason, data_request=request),)


def _request_related_evidence(
    request: DataRequest,
    state: StateCandidate,
    evidence: StateEvidence,
    states: Mapping[str, StateCandidate],
    aliases: Mapping[str, str],
) -> StateEvidence:
    parsed = parse_state_id(cast(str, request.related_state))
    related = parsed.id if parsed is not None else cast(str, request.related_state)
    related = aliases.get(related, related)
    affinity = request.quantity in {"proton_affinity_eV", "gas_basicity_eV"}
    scoped = paired_property_evidence(
        evidence, request.quantity, state.id, related, aliases, require_named=affinity
    )
    if affinity:
        return scoped
    partner = parse_state_id(related)
    states = (
        dict(states) | {state.id: state} | ({partner.id: partner} if partner is not None else {})
    )
    implicit = (
        ordinary_charge_partner(
            state, states, request.quantity, correspondences=evidence.charge_pairs
        )
        if request.quantity != "excitation_energy_eV"
        else None
    )
    return replace(
        scoped,
        records=tuple(
            record
            for record in scoped.records
            if record.properties.get(request.quantity) is not None
            and (
                record.properties[request.quantity].related_state is not None
                or (
                    implicit is not None
                    and physical_state_id(implicit.id) == physical_state_id(related)
                )
            )
        ),
    )


def _energy_property_request(
    request: DataRequest, state: StateCandidate, evidence: StateEvidence, conditions: Conditions
) -> dict:
    allowed = data_requests.condition_fields(request.quantity)
    reference_conditions = {
        key: value for key in allowed if (value := getattr(conditions, key)) is not None
    }
    reference_conditions = {
        key: value
        for key, value in reference_conditions.items()
        if {
            "gas_temperature_K": "temperature_K",
            "thermochemistry_standard_pressure_Pa": "standard_pressure_Pa",
        }[key]
        not in request.reference
    }
    query = replace(request, conditions=reference_conditions)
    evidence = replace(
        evidence,
        records=tuple(
            record
            for record in evidence.records
            if (prop := record.properties.get(request.quantity)) is not None
            and request_reference_matches(query, prop)
        ),
    )
    offers = [
        (record, prop)
        for record, prop in property_offers(evidence, request.quantity)
        if prop.value is not None
        and (
            property_has_point_qualifier(prop)
            or (
                request.quantity == "electron_affinity_eV"
                and affinity_qualifier(prop) in {None, "unbound"}
            )
        )
        and energy_eV(prop.value, prop.unit) is not None
    ]
    if request.quantity == FORMATION_ENTHALPY:
        offers = [
            (record, prop)
            for record, prop in offers
            if prop.formation_reference is not None
            and complete_formation_reference(
                prop.formation_reference, state.charge, state.phase == "gas"
            )
        ]
    if not offers:
        requirements = energy_requirements(
            state.id,
            evidence,
            request.quantity,
            related_state=request.related_state,
            reference=request.reference or None,
        )
        if request.quantity in {"proton_affinity_eV", "gas_basicity_eV"}:
            requirements = tuple(
                replace(item, data_request=request)
                if item.responsibility != "external_models"
                else item
                for item in requirements
            )
        return _request_failure(
            request,
            "unavailable",
            "no qualified selected value covers the target, definition and reference",
            requirements,
        )
    references = {_property_reference_key(request, state, prop) for _, prop in offers}
    if len(references) > 1 or property_declarations_conflict(
        request.quantity, [prop for _, prop in offers]
    ):
        return _request_failure(
            request,
            "conflict",
            "qualified values or reference conditions require source selection",
            (
                Requirement(
                    "source_selection",
                    request.target,
                    request.quantity,
                    "choose the intended qualified value and reference with data_selection",
                    related_state=request.related_state,
                ),
            ),
        )
    record, prop = min(offers, key=preferred_property_key)
    return request.document() | {
        "status": "available",
        "value": energy_eV(cast(float, prop.value), prop.unit),
        "unit": "eV",
        "conditions": asdict(prop.formation_reference)
        if prop.formation_reference is not None
        else {},
        "record_refs": [calculation_record_reference(record)],
        "numerical_use": "reviewed"
        if prop.reviewed_for(request.quantity)
        else "checked_calculation",
        "reason": "qualified point value for the requested state and reference",
    }


def _property_reference_key(request: DataRequest, state: StateCandidate, prop: Property) -> object:
    if request.related_state is not None and request.quantity in {
        "proton_affinity_eV",
        "gas_basicity_eV",
    }:
        # Pair matching already consumed the live or archived source binding.
        # Compare that requested endpoint without asking the graph engine again.
        prop = replace(prop, related_state=request.related_state)
    return energy_reference_key(request.quantity, prop, state.charge)


def _thermal_model_identity_issue(request: DataRequest, state: StateCandidate) -> dict | None:
    if request.quantity != "thermochemical_model" or (
        state.identity_scope == "state"
        and state.state.scope != "hypothesis"
        and state.phase != "unknown"
    ):
        return None
    reason = "identify the phase and physical population represented by the thermal model"
    return _request_failure(
        request,
        "identity_unresolved",
        reason,
        (Requirement("identity", state.id, "thermal_model_target", reason, data_request=request),),
    )


def _thermal_model_request(
    request: DataRequest, state: StateCandidate, evidence: StateEvidence, conditions: Conditions
) -> dict:
    if issue := _thermal_model_identity_issue(request, state):
        return issue
    offers = [
        (record, thermo)
        for record, thermo in thermo_declarations(evidence)
        if thermal_representation_offer(record) is not None
        and conditions.thermochemistry_standard_pressure_Pa in {None, thermo.standard_pressure_Pa}
    ]
    if not offers:
        return _request_failure(
            request,
            "unavailable",
            "no qualified NASA7 model",
            _state_quantity_work(request, evidence),
        )
    if conditions.gas_temperature_K is not None:
        pressures = {
            cast(float, thermo.standard_pressure_Pa)
            for _, thermo in offers
            if conditions.thermochemistry_standard_pressure_Pa
            in {None, thermo.standard_pressure_Pa}
        }
        if not pressures:
            return _request_failure(
                request, "out_of_range", "no NASA7 model covers the requested standard pressure"
            )
        selected: dict[str, StateRecord] = {}
        for gibbs in (False, True):
            selected, status, requirements = nasa_point_inputs(
                state.id,
                {state.id: evidence},
                {state.id: offers},
                pressures,
                conditions.gas_temperature_K,
                gibbs=gibbs,
            )
            if requirements:
                return _request_failure(
                    request, status, calculation_reason(requirements), requirements
                )
        record = selected[state.id]
    else:
        evidence = replace(evidence, records=tuple(record for record, _ in offers))
        offers = thermo_offers(evidence)
        if len({thermo_physical_key(thermo) for _, thermo in offers}) != 1:
            return _request_failure(request, "conflict", "select a common NASA7 representation")
        record, _ = min(offers, key=preferred_thermo_key)
    return request.document() | {
        "status": "available",
        "model": _document_value(asdict(cast(Thermo, record.thermo))),
        "record_refs": [calculation_record_reference(record)],
        "conditions": conditions.document(),
    }
