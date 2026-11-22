"""Assess requested quantities using canonical evidence and scientific evaluations.

This module binds quantity requests and projects their qualified results. It does
not generate candidates, fetch data, run engines, or approve source records.
"""

from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict, dataclass, field, replace
from re import fullmatch
from typing import TYPE_CHECKING, cast

from reactgen.case import Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    DataRequest,
    bind_request_conditions,
    normalize_quantity,
    normalize_request,
    source_quantity,
)
from reactgen.energy import ordinary_charge_partner
from reactgen.evidence import EvidenceCatalog, ReactionEvidence, StateEvidence
from reactgen.model import (
    CONDITION_INPUT_FIELDS,
    DECLARED_COLLISION_MARGINS,
    GROUP_ENERGY_LOWER,
    GROUP_ENERGY_UPPER,
    CandidateSet,
    ReactionCandidate,
    Requirement,
    StateCandidate,
    ThermochemicalCalculation,
)
from reactgen.numeric import DataUse, data_use
from reactgen.qualification import (
    FORMATION_ENTHALPY,
    affinity_qualifier,
    collision_properties,
    energy_reference_key,
    energy_requirements,
    nasa_point_inputs,
    paired_property_evidence,
    preferred_property_key,
    preferred_thermo_key,
    property_declarations_conflict,
    property_offers,
    qualified_thermal_representation,
    quantity_source_axes,
    reaction_quantity_offers,
    request_reference_matches,
    screening_inputs,
    state_selection_requirement,
    thermo_declarations,
    thermo_offers,
    thermo_physical_key,
)
from reactgen.reaction_quantities import (
    ReactionContext,
    calculated_quantity,
    equilibrium_from_gibbs,
    quantity_collision,
)
from reactgen.records import (
    COLLISION_PROPERTY_UNITS,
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
from reactgen.structure import physical_state_id
from reactgen.structure_inputs import structure_input
from reactgen.thermo import complete_formation_reference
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

_REFERENCE_CONDITIONS = frozenset({"gas_temperature_K", "thermochemistry_standard_pressure_Pa"})
_COLLISION_CONDITIONS = frozenset(
    {
        "collision_pairs",
        "collision_energy_eV",
        "collision_energy_frame",
        "projectile_state",
        "target_state",
        "target_at_rest",
        "electron_energy_eV",
        "ion_energy_eV",
    }
)


@dataclass(frozen=True)
class QuantityResult:
    """One owned scientific outcome; public dictionaries are disposable projections.

    Calculations and coefficient use retain their existing physical result types.
    Point properties and structure inputs retain their quantity-specific payload.
    Complete dependencies are supplied by the calculation that consumed them.
    """

    request: DataRequest
    payload: ThermochemicalCalculation | DataUse | dict
    selection_policy: dict = field(default_factory=dict)
    record_refs: tuple[str, ...] = ()
    selected_record_refs: tuple[str, ...] = ()
    dependencies: tuple[DataRequest, ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.payload, dict):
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
                deepcopy(
                    {key: value for key, value in self.payload.items() if key not in envelope}
                ),
            )
        object.__setattr__(self, "selection_policy", deepcopy(self.selection_policy))

    @property
    def status(self) -> str:
        status = (
            self.payload.get("status") if isinstance(self.payload, dict) else self.payload.status
        )
        return (
            "available" if status in {"computed", "coefficient", "qualified"} else cast(str, status)
        )

    def document(self) -> dict:
        payload = deepcopy(self.payload) if isinstance(self.payload, dict) else asdict(self.payload)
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
        return _document_value(result)


def _document_value(value):
    """Project owned payload containers to ordinary document dictionaries and lists."""
    if isinstance(value, dict):
        return {key: _document_value(item) for key, item in value.items()}
    if isinstance(value, tuple | list):
        return [_document_value(item) for item in value]
    return value


def condition_fields(quantity: str) -> frozenset[str]:
    """Case condition fields the quantity's evaluator can consume.

    A record's own reference is retained even where no condition-query model
    exists. Declaring an unrelated condition on a request is never a conversion.
    """
    quantity = normalize_quantity(quantity)
    if quantity in {
        "enthalpy_formation_eV",
        "proton_affinity_eV",
        "gas_basicity_eV",
        "thermochemical_model",
        "delta_h_standard_eV",
        "delta_g_eV",
        "equilibrium_constant_number_density",
    }:
        return _REFERENCE_CONDITIONS
    if quantity in NUMERICAL_QUANTITIES:
        return _COLLISION_CONDITIONS | frozenset(CONDITION_INPUT_FIELDS.values())
    if quantity == "collision_energy_margin_eV" or quantity in DECLARED_COLLISION_MARGINS:
        return _COLLISION_CONDITIONS
    return frozenset()


def assess(
    request: DataRequest,
    *,
    candidates: CandidateSet,
    evaluation: Evaluation,
    catalog: EvidenceCatalog,
    conditions: Conditions,
    selection: DataSelection | None = None,
) -> dict:
    """Public document projection of the same owned result used by propositions."""
    return resolve(
        request,
        candidates=candidates,
        evaluation=evaluation,
        catalog=catalog,
        conditions=conditions,
        selection=selection,
    ).document()


def bound_request(request: DataRequest, conditions: Conditions) -> DataRequest:
    """Normalize a complete request and bind only the physical conditions it consumes."""
    request = normalize_request(request)
    fields = condition_fields(request.quantity)
    explicit = {
        field
        for field, name in (
            ("gas_temperature_K", "temperature_K"),
            ("thermochemistry_standard_pressure_Pa", "standard_pressure_Pa"),
        )
        if name in request.reference
    }
    return replace(
        request,
        conditions={
            name: value
            for name, value in conditions.document().items()
            if name in fields - explicit
        }
        | request.conditions,
    )


def is_baseline(request: DataRequest, conditions: Conditions | dict) -> bool:
    """Compare normalized physical coordinates without rebuilding every input object."""
    point = conditions.document() if isinstance(conditions, Conditions) else conditions
    return (
        request.related_state is None
        and request.definition is None
        and not request.reference
        and request.conditions
        == {
            name: value
            for name, value in point.items()
            if name in condition_fields(request.quantity)
        }
    )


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
    for quantity in batch.calculations:
        if direction_only and quantity != "level_gap_1_eV":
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
        support = evaluation.state_assessments[target].get("state")
        if support is not None and support.verdict == "fail":
            continue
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

    Other source policies are transient queries. Changing the evidence snapshot
    requires a new analysis; returned documents never mutate this result.
    """
    if evaluation.evidence_fingerprint != catalog.fingerprint:
        raise ValueError("evidence catalog differs from the evaluation; analyze again")
    request = bound_request(request, conditions)
    if selection is None:
        selection = evaluation.data_selection
    primary = selection == evaluation.data_selection
    if primary and (cached := evaluation.quantity_results.get(request.key)) is not None:
        return cached
    payload = _assess(
        request,
        candidates=candidates,
        evaluation=evaluation,
        catalog=catalog,
        conditions=conditions,
        selection=selection,
    )
    dependencies = payload.dependencies if isinstance(payload, ThermochemicalCalculation) else ()
    document, refs, selected, available = _result_sources(payload)
    if isinstance(payload, ThermochemicalCalculation):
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
        if available:
            selected.update(outcome.selected_record_refs)
    refs.update(_requirement_references(document, catalog, candidates))
    policy = (
        selection.for_quantity(source_quantity(request.quantity), request.target)
        if selection
        else None
    )
    result = QuantityResult(
        request,
        payload,
        policy.document() if policy else {},
        tuple(sorted(refs)),
        tuple(sorted(selected)),
        dependencies,
    )
    if primary:
        _retain_referenced_sources(evaluation, catalog, refs)
        evaluation.quantity_results[request.key] = result
    return result


def _result_sources(
    payload: ThermochemicalCalculation | DataUse | dict,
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
    refs = set()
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
) -> ThermochemicalCalculation | DataUse | dict:
    if problem := _reference_problem(request):
        return _request_failure(request, "not_supported", problem)
    if set(request.conditions) - condition_fields(request.quantity):
        return _request_failure(
            request, "not_supported", "the quantity does not consume the requested conditions"
        )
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
    candidate, evidence = catalog.query(request, candidates=candidates)
    refs = _matching_record_refs(request, evidence)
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
            list(result.get("record_refs", ())) if result["status"] == "available" else []
        )
        result["record_refs"] = sorted(set(result.get("record_refs", ())) | refs)
    return result


def _input_references(value: object) -> set[str]:
    if isinstance(value, dict):
        own = {value["record_ref"]} if isinstance(value.get("record_ref"), str) else set()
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
    if request.quantity not in STATE_QUANTITIES:
        return _request_failure(
            request, "not_supported", "no state-quantity evaluator supports this request"
        )
    if matched.match != "exact":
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
    return _state_data_request(request, candidate, matched, candidates, effective, catalog)


def _reference_problem(request: DataRequest) -> str | None:
    if not request.reference:
        return None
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
    request: DataRequest, status: str, reason: str, requirements: tuple[Requirement, ...] = ()
) -> dict:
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
) -> ThermochemicalCalculation | DataUse | dict:
    if request.related_state is not None:
        return _request_failure(
            request, "not_supported", "reaction quantities do not accept related_state"
        )
    if request.quantity == "rate_coefficient":
        return _coefficient_request(
            request,
            reaction,
            evidence,
            evaluation,
            candidates,
            conditions,
            selection,
        )
    if request.quantity in NUMERICAL_QUANTITIES:
        return _native_data_request(request, reaction, evidence, conditions, selection)
    if request.quantity in REACTION_RECORD_QUANTITIES:
        return _reaction_record_request(request, evidence)
    definitions = {
        "state_energy_difference_eV": "products_minus_reactants",
        "delta_h_standard_eV": "standard_reaction_enthalpy",
        "delta_g_eV": "standard_reaction_gibbs_energy",
    }
    if request.definition is not None and definitions.get(request.quantity) != request.definition:
        return _request_failure(
            request,
            "not_supported",
            "the requested definition is not implemented for this calculation",
        )
    result = None
    if request.quantity in CALCULATED_QUANTITIES:
        if request.quantity == "equilibrium_constant_number_density":
            dependency_request = bound_request(
                DataRequest(reaction.id, "delta_g_eV", conditions=request.conditions), conditions
            )
            dependency = resolve(
                dependency_request,
                candidates=candidates,
                evaluation=evaluation,
                catalog=catalog,
                conditions=conditions,
                selection=selection,
            )
            if not isinstance(dependency.payload, ThermochemicalCalculation):
                raise TypeError("standard Gibbs evaluation must return a calculated quantity")
            result = replace(
                equilibrium_from_gibbs(reaction, dependency.payload),
                dependencies=(dependency_request,),
            )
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
            "not_applicable" if request.quantity in CALCULATED_QUANTITIES else "not_supported",
            "the requested quantity has no applicable calculation for this reaction",
        )
    return result


def _coefficient_request(
    request: DataRequest,
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    evaluation: Evaluation,
    candidates: CandidateSet,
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
        selection,
        equation_refuted=inputs.facts[reaction.id].conservation.verdict == "fail",
        collision=quantity_collision(
            reaction,
            _reaction_context(evaluation, selection),
            conditions,
        ),
    )


def _reaction_record_request(request: DataRequest, evidence: ReactionEvidence) -> dict:
    policy = (
        evidence.selection.for_quantity(request.quantity, request.target)
        if evidence.selection
        else None
    )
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
            Requirement(
                "source_review",
                calculation_record_reference(record),
                request.quantity,
                "review this record's target, definition, reference and qualification",
            )
            for record in declared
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
    use = data_use(reaction, scoped, conditions, selection, native_quantity=request.quantity)
    result = asdict(use)
    if request.quantity != "rate_coefficient" and use.dataset_id is not None:
        native = next(item for item in use.datasets if item.dataset_id == use.dataset_id)
        result = asdict(native)
        result["status"] = "available" if native.status == "valid" else native.status
    elif use.status == "coefficient":
        result["status"] = "available"
    return request.document() | result | {"record_refs": [use.dataset_id] if use.dataset_id else []}


def _state_data_request(
    request: DataRequest,
    state: StateCandidate,
    evidence: StateEvidence,
    candidates: CandidateSet,
    conditions: Conditions,
    catalog: EvidenceCatalog,
) -> dict:
    if request.quantity == "thermochemical_model":
        return _thermal_model_request(request, state, evidence, conditions)
    if request.related_state is not None:
        if request.quantity not in {
            "ionization_energy_eV",
            "electron_affinity_eV",
            "excitation_energy_eV",
        }:
            return _request_failure(
                request, "not_supported", "this quantity has no implemented related-state query"
            )
        scoped = _request_related_evidence(request, state, evidence, candidates, catalog)
        if not scoped.records and any(
            request.quantity in record.properties for record in evidence.records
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


def _state_quantity_work(request: DataRequest, evidence: StateEvidence) -> tuple[Requirement, ...]:
    if requirements := state_selection_requirement(evidence, request.quantity):
        return tuple(replace(item, data_request=request) for item in requirements)
    models = request.quantity == "thermochemical_model"
    offers = [
        record
        for record in evidence.records
        if (record.thermo is not None if models else request.quantity in record.properties)
    ]
    if offers:
        qualified = (
            all(qualified_thermal_representation(record) is not None for record in offers)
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
    candidates: CandidateSet,
    catalog: EvidenceCatalog,
) -> StateEvidence:
    aliases = {name: target.id for name, target in catalog.verified_state_aliases().items()}
    parsed = parse_state_id(cast(str, request.related_state))
    related = parsed.id if parsed is not None else cast(str, request.related_state)
    related = aliases.get(related, related)
    scoped = paired_property_evidence(evidence, request.quantity, state.id, related, aliases)
    partner = parse_state_id(related)
    states = (
        candidates.states
        | {state.id: state}
        | ({partner.id: partner} if partner is not None else {})
    )
    implicit = (
        ordinary_charge_partner(state, states, request.quantity)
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
    allowed = condition_fields(request.quantity)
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
        return _request_failure(
            request,
            "unavailable",
            "no qualified selected value covers the target, definition and reference",
            energy_requirements(
                state.id, evidence, request.quantity, reference=request.reference or None
            ),
        )
    references = {energy_reference_key(request.quantity, prop, state.charge) for _, prop in offers}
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


def _thermal_model_request(
    request: DataRequest, state: StateCandidate, evidence: StateEvidence, conditions: Conditions
) -> dict:
    if request.related_state is not None or request.definition not in {None, "NASA7"}:
        return _request_failure(
            request, "not_supported", "NASA7 query accepts temperature and standard pressure"
        )
    offers = [
        (record, thermo)
        for record, thermo in thermo_declarations(evidence)
        if qualified_thermal_representation(record) is not None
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
        "model": asdict(cast(Thermo, record.thermo)),
        "record_refs": [calculation_record_reference(record)],
        "conditions": conditions.document(),
    }
