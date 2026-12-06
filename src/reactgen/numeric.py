"""Assess every numerical record before choosing a value for the given inputs.

This module can return a coefficient, a probability, or an unevaluated curve.
It does not solve distributions, surface fluxes, or a reaction mechanism.
Arrhenius convention: k=A (T/Tref)^b exp(-Ea/(k_B T)). Both Tref and
the energy unit are declared, rather than inferred from a parameter name.
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Iterable
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from itertools import combinations, pairwise
from math import exp, inf, isclose, isfinite, log
from operator import itemgetter
from typing import TypeGuard

from reactgen.case import TWO_MAXWELLIANS_COMMON_BULK_VELOCITY, Conditions
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest, bound_request
from reactgen.evidence import ReactionEvidence, dataset_for_reaction
from reactgen.model import (
    ELECTRON,
    ReactionCandidate,
    Requirement,
    binary_collision_partners,
    reaction_scope_processes,
)
from reactgen.process import heavy_level_classification
from reactgen.qualification import (
    checked_use,
    competing_reaction_records,
    requested_quantity_records,
)
from reactgen.records import (
    TIER_RANK,
    NumericDataset,
    Property,
    ReactionRecord,
    calculation_originals_unavailable,
    channel_energy_offer,
    channel_energy_status,
    energy_declarations_agree,
    energy_properties_equivalent,
    property_energy_bounds,
    reaction_energy_definition_compatible,
    review_scope_covers,
    scientific_datasets_equivalent,
)
from reactgen.screening import CollisionCondition, resolve_collision
from reactgen.selection import (
    NUMERICAL_QUANTITIES,
    DataSelection,
    QuantitySelection,
    ranked_candidates,
)
from reactgen.units import (
    DIMENSIONLESS_UNITS,
    EV_PER_K,
    canonical_axis_unit,
    energy_eV,
    numerical_unit,
    quantity_value,
    same_numerical_unit,
    table_axis_unit,
)

_ENTRANCE_ENERGIES = frozenset({"collision_energy", "electron_energy", "ion_energy"})
_OPERATING_PRESSURES = frozenset({"gas_pressure", "pressure"})
INTERNAL_ENERGY_TRANSFER = "internal_to_translational_energy_transfer"
TARGET_ENERGY_TRANSFER = "projectile_to_target_translational_energy_transfer"
ENERGY_TRANSFER_DEFINITIONS = frozenset({INTERNAL_ENERGY_TRANSFER, TARGET_ENERGY_TRANSFER})

_Points = list[tuple[float, float]]
_Disagreements = set[tuple[str, str]]


def is_internal_relaxation(reaction: ReactionCandidate) -> bool:
    """Use the shared physical classifier, including before a candidate is registered."""
    if reaction.process in {"v_t_relaxation", "r_t_relaxation"}:
        return True
    states = {
        term.species: state
        for term in reaction.reactants + reaction.products
        if (state := parse_state_id(term.species)) is not None
    }
    return heavy_level_classification(reaction, states) in {"v_t_relaxation", "r_t_relaxation"}


def energy_transfer_value_in_range(
    value: float, dataset: NumericDataset, reaction: ReactionCandidate, conditions: Conditions
) -> bool:
    """Check the signed source observable in its declared collision model.

    With a common bulk velocity two Maxwellian populations exchange net energy
    from hot to cold; equality gives zero (Banks 1966, Scientific Report 271, Sec. II).
    A stationary beam target instead has nonnegative gain. These are source
    consistency conditions, not a calculated energy-transfer coefficient.
    """
    if dataset.observable == INTERNAL_ENERGY_TRANSFER:
        return value >= 0 or not is_internal_relaxation(reaction)
    scope = dataset.validity.unresolved_conditions if dataset.validity else {}
    axis = dataset.independent_variable or (dataset.validity.quantity if dataset.validity else None)
    if axis not in _ENTRANCE_ENERGIES:
        target_temperature = scope.get("target_temperature_K")
        projectile_temperature = conditions.projectile_temperature_K
        if (
            scope.get("distribution_model") != TWO_MAXWELLIANS_COMMON_BULK_VELOCITY
            or projectile_temperature is None
            or not _positive_temperature(target_temperature)
        ):
            return True  # The unsupported/incomplete source remains unavailable.
        return not (
            (projectile_temperature > target_temperature and value < 0)
            or (projectile_temperature < target_temperature and value > 0)
            or (projectile_temperature == target_temperature and value != 0)
        )
    return value >= 0


def _positive_temperature(value: object) -> TypeGuard[int | float]:
    return (
        isinstance(value, int | float)
        and not isinstance(value, bool)
        and isfinite(value)
        and value > 0
    )


@dataclass(frozen=True)
class _PointEnergy:
    value: float | None = None
    description: str = ""
    requirements: tuple[Requirement, ...] = ()
    in_scope: bool = True


@dataclass(frozen=True)
class DatasetAssessment:
    dataset_id: str
    status: str
    reason: str
    value: float | None = None
    unit: str | None = None
    kind: str | None = None
    observable: str | None = None
    scope: str = ""
    requirements: tuple[Requirement, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "requirements", tuple(self.requirements))


@dataclass(frozen=True)
class DataUse:
    status: str = "unavailable"
    reason: str = "no numerical data"
    dataset_id: str | None = None
    kind: str | None = None
    value: float | None = None
    unit: str | None = None
    estimated: bool = False
    datasets: tuple[DatasetAssessment, ...] = ()
    disagreements: tuple[str, ...] = ()
    scope: str = (
        "Rate-coefficient use from supplied evidence under supplied conditions; "
        "a native curve or probability "
        "does not supply a coefficient without its separate conversion."
    )
    requirements: tuple[Requirement, ...] = ()

    def __post_init__(self) -> None:
        for name in ("datasets", "disagreements", "requirements"):
            object.__setattr__(self, name, tuple(getattr(self, name)))


def data_use(
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    conditions: Conditions,
    selection: DataSelection | None = None,
    *,
    equation_refuted: bool = False,
    collision: CollisionCondition | None = None,
    native_quantity: str | None = None,
) -> DataUse:
    """Record-level validity is distinct from reaction existence or feasibility."""
    selection = evidence.selection if selection is None else selection
    if selection is not None and not isinstance(selection, DataSelection):
        raise ValueError("selection must be a validated DataSelection")
    selection = (selection or DataSelection()).bound(conditions)
    evidence = replace(evidence, selection=selection, target=reaction.id)
    grouped: dict[str, list[NumericDataset]] = {}
    parents: dict[str, list[ReactionRecord | None]] = {}
    offers: list[tuple[ReactionRecord | None, tuple[NumericDataset, ...]]] = [
        (None, evidence.overlay_datasets)
    ] + [(record, record.datasets) for record in evidence.records]
    for parent, datasets in offers:
        for dataset in datasets:
            dataset = dataset_for_reaction(dataset, reaction, source=parent)
            parents.setdefault(dataset.id, []).append(parent)
            group = grouped.setdefault(dataset.id, [])
            if all(not scientific_datasets_equivalent(dataset, held) for held in group):
                group.append(dataset)
    assessed: list[DatasetAssessment] = []
    tables: dict[str, _Points] = {}
    accepted: list[tuple[NumericDataset, DatasetAssessment]] = []
    for dataset_id, group in sorted(grouped.items()):
        if len(group) > 1:
            assessed.append(
                DatasetAssessment(
                    dataset_id,
                    "conflict",
                    "same ID has different content",
                    scope=(
                        "Conflicting numerical-record identity; no unambiguous "
                        "native quantity or evaluation is established."
                    ),
                    requirements=(
                        Requirement(
                            "source_review",
                            dataset_id,
                            "record_identity",
                            "resolve different scientific declarations sharing one record ID",
                        ),
                    ),
                )
            )
            continue
        dataset = group[0]
        result = _assess_dataset(
            dataset, parents[dataset_id], reaction, evidence, conditions, collision, tables
        )
        assessed.append(result)
        if result.status in {"valid", "needs_input"}:
            accepted.append((dataset, result))
    results = tuple(assessed)
    known = [
        (grouped[result.dataset_id][0], result)
        for result in results
        if known_applicability_value(result.status, result.value, result.requirements)
    ]
    if equation_refuted:
        return DataUse(
            status="not_applicable",
            reason="rate-coefficient use requires a conserved reaction equation",
            datasets=results,
        )
    selected, notes = _selection_candidates(
        accepted, evidence.datasets, selection, reaction, conditions
    )
    facts = [
        item
        for item in (*accepted, *known)
        if native_quantity is None or item[0].kind == native_quantity
    ]
    differences = dataset_disagreements(facts, reaction, tables)
    use = _purpose_use(native_quantity, accepted, selected, results, reaction, differences)
    use = _known_scope_conflict(
        use,
        accepted
        if native_quantity is not None
        else [item for item in accepted if item[0].kind != "energy_transfer_coefficient"],
        facts
        if native_quantity is not None
        else [item for item in facts if item[0].kind != "energy_transfer_coefficient"],
        evidence.datasets,
        selection,
        reaction,
        conditions,
        differences,
    )
    disagreement_ids = {identifier for pair in differences for identifier in pair}
    disagreement_ids.update(item.dataset_id for item in results if item.status == "conflict")
    if use.dataset_id is not None:
        disagreement_ids.discard(use.dataset_id)
    return replace(
        use,
        reason="; ".join((use.reason, *notes)),
        disagreements=tuple(sorted(disagreement_ids)),
    )


def known_applicability_value(
    status: str, value: float | None, requirements: Iterable[Requirement]
) -> bool:
    """Keep qualified scalar facts whose applicability alone is not evaluated.

    Such a value cannot be applied or adopted. Its source-defined common scope
    can still expose a numerical contradiction with another qualified fact.
    """
    assigned = tuple(requirements)
    return (
        status == "unavailable"
        and value is not None
        and isfinite(value)
        and bool(assigned)
        and all(
            item.responsibility in {"source_information", "external_models", "unsupported_inputs"}
            and item.quantity.startswith("dataset_applicability")
            for item in assigned
        )
    )


def _known_scope_conflict(
    use: DataUse,
    accepted: list[tuple[NumericDataset, DatasetAssessment]],
    facts: list[tuple[NumericDataset, DatasetAssessment]],
    offered: tuple[NumericDataset, ...],
    selection: DataSelection,
    reaction: ReactionCandidate,
    conditions: Conditions,
    differences: _Disagreements,
) -> DataUse:
    if accepted or use.status != "unavailable":
        return use
    scoped, _ = _selection_candidates(facts, offered, selection, reaction, conditions)
    if not scoped:
        return use
    requirements = _requirements(*(result.requirements for _, result in scoped))
    if not _contains_disagreement(scoped, differences):
        return replace(use, requirements=requirements)
    return replace(
        use,
        status="conflict",
        reason="qualified numerical declarations disagree within their common source scope; "
        "applicability to the supplied conditions remains unevaluated",
        requirements=_requirements(
            requirements,
            (
                Requirement(
                    "source_review",
                    reaction.id,
                    "numerical_disagreement",
                    "review disagreeing values of the same quantity "
                    "in common declared applicability",
                ),
            ),
        ),
    )


def _purpose_use(
    native_quantity: str | None,
    accepted: list[tuple[NumericDataset, DatasetAssessment]],
    selected: list[tuple[NumericDataset, DatasetAssessment]],
    results: tuple[DatasetAssessment, ...],
    reaction: ReactionCandidate,
    differences: _Disagreements,
) -> DataUse:
    if native_quantity is not None and native_quantity not in NUMERICAL_QUANTITIES:
        raise ValueError("unsupported native numerical quantity")
    if native_quantity is not None:
        return replace(
            _choose_data(selected, results, reaction, differences, coefficient_use=False)
            if selected
            else _requested_use(
                accepted, selected, results, reaction, differences, coefficient_use=False
            ),
            scope="Native numerical quantity under its declared conditions; "
            "coefficient-producing conversions are separate requests.",
        )
    return _requested_use(accepted, selected, results, reaction, differences)


def parent_qualification(
    dataset: NumericDataset, parents: list[ReactionRecord | None]
) -> DatasetAssessment | None:
    """Stopped or damaged offers do not invalidate an independent usable offer."""
    if dataset.status in {"rejected", "conflicting"} or not parents:
        return None
    restrictions = tuple(
        None if parent is None else _parent_restriction(dataset, parent) for parent in parents
    )
    if any(item is None for item in restrictions):
        return None
    requirements = tuple(item for item in restrictions if item is not None)
    conflict = any(parent is not None and parent.status == "conflicting" for parent in parents)
    return _dataset_result(
        dataset,
        "conflict" if conflict else "invalid",
        "; ".join(dict.fromkeys(item.reason for item in requirements)),
        requirements=requirements,
    )


def _parent_restriction(dataset: NumericDataset, parent: ReactionRecord) -> Requirement | None:
    if parent.status in {"rejected", "conflicting"}:
        return Requirement(
            "source_review",
            parent.id,
            "record_status",
            f"containing reaction record {parent.id!r} is {parent.status}; "
            "its numerical declaration is not independently qualified",
        )
    if calculation_originals_unavailable(parent, dataset):
        return Requirement(
            "source_information",
            parent.id,
            dataset.kind,
            f"repair the calculation originals: {parent.calculation_asset_error}",
        )
    return None


def _requested_use(
    accepted: list[tuple[NumericDataset, DatasetAssessment]],
    selected: list[tuple[NumericDataset, DatasetAssessment]],
    results: tuple[DatasetAssessment, ...],
    reaction: ReactionCandidate,
    differences: _Disagreements,
    *,
    coefficient_use: bool = True,
) -> DataUse:
    """Apply coefficient-purpose compatibility after a source request."""
    if coefficient_use:
        accepted = [item for item in accepted if item[0].kind != "energy_transfer_coefficient"]
        selected = [item for item in selected if item[0].kind != "energy_transfer_coefficient"]
    applicable_to_rate = [
        (dataset, result) for dataset, result in selected if _coefficient_observable(dataset)
    ]
    if not accepted:
        rate_results = tuple(
            item
            for item in results
            if not coefficient_use or item.kind != "energy_transfer_coefficient"
        )
        conflict = any(item.status == "conflict" for item in rate_results)
        unresolved = tuple(
            item for item in rate_results if item.status not in {"invalid", "out_of_range"}
        )
        relevant = unresolved or rate_results
        requirements = _requirements(*(item.requirements for item in relevant))
        status = (
            "conflict"
            if conflict
            else "needs_input"
            if any(item.responsibility == "user_inputs" for item in requirements)
            else "unavailable"
        )
        return DataUse(
            status,
            "numerical records conflict"
            if conflict
            else "no numerical value is available from the supplied records under these conditions",
            datasets=results,
            requirements=requirements
            if relevant
            else (
                Requirement(
                    "source_information",
                    reaction.id,
                    "rate_coefficient",
                    "no numerical record is matched to this channel in the supplied evidence; "
                    "obtain a channel-appropriate coefficient representation",
                ),
            ),
        )
    elif not selected:
        return DataUse(
            "unavailable",
            "no eligible numerical records satisfy the request",
            datasets=results,
            requirements=(
                Requirement(
                    "source_selection",
                    reaction.id,
                    "requested_numerical_record",
                    "check the requested record or source restrictions against eligible records",
                ),
            ),
        )
    elif not applicable_to_rate:
        return DataUse(
            "unavailable",
            "native transport or energy-transfer quantities do not determine "
            "a reaction collision-rate coefficient",
            datasets=results,
            requirements=tuple(
                Requirement(
                    "source_information",
                    dataset.id,
                    "reaction_collision_cross_section",
                    "obtain the reaction collision cross section; a momentum-weighted "
                    "transport quantity cannot supply it by distribution integration alone",
                )
                for dataset, _ in selected
            ),
        )
    return _choose_data(applicable_to_rate, results, reaction, differences)


def _coefficient_observable(dataset: NumericDataset) -> bool:
    """Purpose compatibility is separate from native quantity qualification.

    A reaction collision cross section determines collision counts. The angular
    momentum weighting of transport cross sections defines a different quantity;
    an energy-distribution integral alone cannot remove that weighting.
    """
    return dataset.kind != "energy_transfer_coefficient" and (
        dataset.kind != "cross_section"
        or dataset.observable
        not in {
            "momentum_transfer",
            "effective_momentum_transfer",
        }
    )


def _selection_candidates(
    accepted: list[tuple[NumericDataset, DatasetAssessment]],
    offered: tuple[NumericDataset, ...],
    selection: DataSelection,
    reaction: ReactionCandidate,
    conditions: Conditions,
) -> tuple[list[tuple[NumericDataset, DatasetAssessment]], list[str]]:
    selected = []
    notes: list[str] = []
    kinds = sorted(
        {dataset.kind for dataset in offered}
        | (
            (set(selection.quantities) | selection.target_quantities().get(reaction.id, set()))
            & NUMERICAL_QUANTITIES
        )
    )
    for kind in kinds:
        group = [(dataset, result) for dataset, result in accepted if dataset.kind == kind]
        policy = selection.for_request(bound_request(DataRequest(reaction.id, kind), conditions))
        if policy is None:
            selected.extend(group)
            continue
        if policy.record is not None:
            chosen = _requested_candidates(kind, policy, offered, group)
        else:
            # A source priority ranks alternatives for the same quantity. It
            # must not turn a different observable or rate law into that quantity.
            quantities: dict[tuple[str | None, float | None], list] = {}
            for dataset, result in group:
                key = (
                    dataset.observable,
                    _coefficient_order(dataset, reaction) if kind == "rate_coefficient" else None,
                )
                quantities.setdefault(key, []).append((dataset, result))
            chosen = [
                item
                for comparable in quantities.values()
                for item in _requested_candidates(kind, policy, offered, comparable)
            ]
        selected.extend(chosen)
        notes.append(_request_reason(kind, policy, chosen))
    return selected, notes


def _source_axes(dataset: NumericDataset) -> tuple[str, str | None, str | None]:
    return dataset.method, dataset.provenance.provider, dataset.provenance.collection


def _requested_candidates(
    kind: str,
    policy: QuantitySelection,
    offered: tuple[NumericDataset, ...],
    eligible: list[tuple[NumericDataset, DatasetAssessment]],
) -> list[tuple[NumericDataset, DatasetAssessment]]:
    matches = [dataset for dataset in offered if dataset.id == policy.record]
    if policy.record is not None:
        if any(dataset.kind != kind for dataset in matches):
            raise ValueError(
                f"data.selection {kind}: record {policy.record!r} describes another quantity"
            )
        if any(not policy.allows(*_source_axes(dataset)) for dataset in matches):
            raise ValueError(
                f"data.selection {kind}: record {policy.record!r} contradicts only restrictions"
            )
        return [(dataset, result) for dataset, result in eligible if dataset.id == policy.record]
    return ranked_candidates(
        (
            (offer, policy.rank(*_source_axes(offer[0])))
            for offer in eligible
            if policy.allows(*_source_axes(offer[0]))
        ),
        prefer=policy.mode == "prefer",
    )


def _request_reason(
    kind: str,
    policy: QuantitySelection,
    chosen: list[tuple[NumericDataset, DatasetAssessment]],
) -> str:
    if policy.record is not None:
        return f"{kind}: requested record {policy.record!r}" + (
            "" if chosen else " is unavailable or inapplicable"
        )
    if not chosen:
        return f"{kind}: no eligible record satisfies the {policy.mode} request"
    fallback = [
        name
        for name, rank in zip(
            (name for name in ("methods", "providers", "collections") if getattr(policy, name)),
            policy.rank(*_source_axes(chosen[0][0])),
            strict=True,
        )
        if rank == len(getattr(policy, name))
    ]
    return f"{kind}: {policy.mode} request applied" + (
        f"; fallback used for {', '.join(fallback)}" if policy.mode == "prefer" and fallback else ""
    )


def _choose_data(
    accepted: list[tuple[NumericDataset, DatasetAssessment]],
    results: tuple[DatasetAssessment, ...],
    reaction: ReactionCandidate,
    differences: _Disagreements,
    *,
    coefficient_use: bool = True,
) -> DataUse:
    # This operation chooses a route to a coefficient. Native probabilities and
    # curves retain their own assessments and cannot obstruct an available rate.
    rates = [
        (dataset, result) for dataset, result in accepted if dataset.kind == "rate_coefficient"
    ]
    selected = rates or accepted
    applicable = [(dataset, result) for dataset, result in selected if result.status == "valid"]
    pending_rates = [result for _, result in rates if result.status == "needs_input"]
    if pending_rates and applicable:
        pending_work = _requirements(*(result.requirements for result in pending_rates))
        return DataUse(
            "needs_input"
            if any(item.responsibility == "user_inputs" for item in pending_work)
            else "unavailable",
            "unresolved applicability must be determined before rate-law source selection",
            requirements=pending_work,
            datasets=results,
        )
    choices = applicable or selected
    requirements = _requirements(*(result.requirements for _, result in choices))
    unlike_quantities = any(
        left.kind == right.kind and not _same_quantity(left, right, reaction)
        for left, right in combinations([dataset for dataset, _ in choices], 2)
    )
    if unlike_quantities:
        selection_quantity = "data_selection" if rates else "numerical_quantity_selection"
        return DataUse(
            "needs_input"
            if any(item.responsibility == "user_inputs" for item in requirements)
            else "unavailable",
            "missing conditions must determine rate-law applicability before source selection"
            if requirements
            else (
                "sources describe different numerical quantities or rate laws; "
                "explicit source selection is required"
            ),
            requirements=requirements
            if requirements
            else (
                Requirement(
                    "source_selection",
                    reaction.id,
                    selection_quantity,
                    "select the intended quantity or rate law explicitly with data.selection",
                ),
            ),
            datasets=results,
        )
    if _contains_disagreement(choices, differences):
        return DataUse(
            "conflict",
            "numerical sources disagree at the supplied conditions"
            if applicable and all(dataset.kind != "cross_section" for dataset, _ in choices)
            else "numerical sources disagree at checked points of overlapping applicability",
            requirements=_requirements(
                requirements,
                *(
                    _conversion_requirements(dataset, reaction)
                    for dataset, _ in choices
                    if coefficient_use
                ),
                (
                    Requirement(
                        "source_review",
                        reaction.id,
                        "numerical_disagreement",
                        "review disagreeing values of the same quantity in common applicability",
                    ),
                ),
            ),
            datasets=results,
        )
    if len(choices) > 1 and requirements:
        return DataUse(
            "needs_input"
            if any(item.responsibility == "user_inputs" for item in requirements)
            else "unavailable",
            "conditions are needed to select a source; finite-point checks do not establish "
            "continuous-domain equivalence",
            requirements=requirements,
            datasets=results,
        )
    dataset, result = min(
        choices,
        key=lambda item: (
            TIER_RANK.get(item[0].tier, 5),
            0 if item[0].kind == "rate_coefficient" else 1,
            item[0].id,
        ),
    )
    conversion = _conversion_requirements(dataset, reaction) if coefficient_use else ()
    requirements = _requirements(result.requirements, conversion)
    roles = {item.responsibility for item in requirements}
    status = (
        "needs_input"
        if "user_inputs" in roles
        else "needs_transform"
        if "transforms" in roles
        else "unavailable"
        if requirements or result.status != "valid"
        else "coefficient"
    )
    reason = result.reason
    if conversion:
        reason += "; coefficient-producing conversion is not performed"
    if len(choices) > 1:
        reason += (
            "; no detected disagreement in common applicability; "
            "selected by quality, kind, then stable ID"
        )
    return DataUse(
        status,
        reason,
        dataset.id,
        dataset.kind,
        result.value,
        result.unit,
        estimated=dataset.estimated,
        datasets=results,
        requirements=requirements,
    )


def _requirements(*groups: tuple[Requirement, ...]) -> tuple[Requirement, ...]:
    return tuple(
        sorted(
            {item for group in groups for item in group},
            key=lambda item: (
                item.responsibility,
                item.target,
                item.quantity,
                item.reason,
            ),
        )
    )


def _conversion_requirements(
    dataset: NumericDataset,
    reaction: ReactionCandidate,
) -> tuple[Requirement, ...]:
    """Separate coefficient-producing work from native quantity assessment."""
    if dataset.kind == "cross_section":
        electron = reaction.family == "electron"
        return (
            Requirement(
                "external_models",
                dataset.id,
                "electron_energy_distribution" if electron else "collision_energy_distribution",
                "provide an explicit normalized particle energy distribution and its domain",
            ),
            Requirement(
                "transforms",
                dataset.id,
                "eedf_integration" if electron else "energy_distribution_integration",
                "integrate a suitable cross-section quantity over the explicit distribution; "
                "not implemented",
            ),
        )
    if dataset.kind == "sticking_coefficient":
        return (
            Requirement(
                "external_models",
                dataset.id,
                "surface_incident_flux_model",
                "provide the particle incidence model for this probability",
            ),
            Requirement(
                "transforms",
                dataset.id,
                "surface_flux_conversion",
                "convert probability and incidence to the required surface rate; not implemented",
            ),
        )
    return ()


def _dataset_result(
    dataset: NumericDataset,
    status: str,
    reason: str,
    value: float | None = None,
    unit: str | None = None,
    requirements: tuple[Requirement, ...] = (),
) -> DatasetAssessment:
    scope = {
        "cross_section": (
            "Cross-section curve representation within its declared energy domain; scalar point "
            "evaluation, distribution coverage and integration are not performed."
        ),
        "sticking_coefficient": (
            "Native probability at supplied conditions; incidence and surface-rate "
            "conversion are not performed."
        ),
        "rate_coefficient": (
            "Native rate coefficient at supplied conditions; channel occurrence "
            "and reaction rates are undetermined."
        ),
        "energy_transfer_coefficient": (
            "Signed energy transfer per binary event-rate density under the source's "
            "declared definition and conditions; no temperature evolution is computed."
        ),
    }.get(
        dataset.kind,
        "Unsupported native numerical quantity; evaluation and coefficient use "
        "are not implemented.",
    )
    return DatasetAssessment(
        dataset.id,
        status,
        reason,
        value,
        unit,
        dataset.kind,
        dataset.observable,
        scope,
        _requirements(requirements),
    )


def _assess_dataset(
    dataset: NumericDataset,
    parents: list[ReactionRecord | None],
    reaction: ReactionCandidate,
    evidence: ReactionEvidence,
    conditions: Conditions,
    collision: CollisionCondition | None,
    tables: dict[str, _Points],
) -> DatasetAssessment:
    if parent_problem := parent_qualification(dataset, parents):
        return parent_problem
    declaration = dataset_declaration_assessment(dataset, reaction)
    if declaration is not None and declaration.status != "unreviewed":
        return declaration
    points = table_points(dataset) if dataset.form == "table" else None
    if (asset_problem := _asset_integrity_problem(dataset)) is not None:
        quantity, reason = asset_problem
        return _dataset_result(
            dataset,
            "invalid",
            reason,
            requirements=(Requirement("source_review", dataset.id, quantity, reason),),
        )
    if dataset.form == "table" and (problem := _table_problem(dataset, evidence, reaction, points)):
        return _dataset_result(
            dataset,
            "invalid",
            problem,
            requirements=(
                Requirement("source_review", dataset.id, "numerical_representation", problem),
            ),
        )
    if points is not None:
        tables[dataset.id] = points
    return declaration or _evaluated_dataset(dataset, reaction, conditions, collision, points)


def dataset_declaration_assessment(
    dataset: NumericDataset, reaction: ReactionCandidate
) -> DatasetAssessment | None:
    """Check a numerical declaration without opening its asset or evaluating a point.

    Analysis additionally checks the observed asset bytes. Saved-result validation
    reuses this boundary while retaining the archived table observation.
    """
    # Scientific rejection/conflict is independent of whether a numerical
    # representation has been obtained. Do not turn either into missing data,
    # or turn an unresolved conflict into a conclusive record exclusion.
    if dataset.status in {"rejected", "conflicting"}:
        reason = f"source status is {dataset.status}"
        return _dataset_result(
            dataset,
            "conflict" if dataset.status == "conflicting" else "invalid",
            reason,
            requirements=(Requirement("source_review", dataset.id, "record_status", reason),),
        )
    if dataset.form == "reference_only":
        return _dataset_result(
            dataset,
            "reference_only",
            "source has no numerical representation",
            requirements=(
                Requirement(
                    "source_information",
                    dataset.id,
                    "numerical_representation",
                    "obtain the numerical representation identified by this reference",
                ),
            ),
        )
    problem = _metadata_problem(dataset, reaction)
    if problem is None and (representation := _representation_problem(dataset)) is not None:
        problem = "numerical_representation", representation
    if problem is not None:
        quantity, reason = problem
        return _dataset_result(
            dataset,
            "invalid",
            reason,
            requirements=(
                Requirement(
                    "source_review",
                    dataset.id,
                    quantity,
                    reason,
                ),
            ),
        )
    if dataset.tier not in {
        "curated",
        "reviewed",
        "derived",
        "estimated",
    } or not review_scope_covers(dataset.review_scope, dataset.kind):
        return _dataset_result(
            dataset,
            "unreviewed",
            "numerical source has not been reviewed for this quantity",
            requirements=(
                Requirement(
                    "source_review",
                    dataset.id,
                    dataset.kind,
                    "review this quantity independently of its containing channel "
                    "or other quantities",
                ),
            ),
        )
    return None


def _coefficient_order(dataset: NumericDataset, reaction: ReactionCandidate) -> float | None:
    if dataset.reaction_order is not None:
        return dataset.reaction_order
    if reaction.surface is not None:
        return None
    return sum(term.n for term in reaction.reactants) + bool(reaction.third_body)


def _metadata_problem(
    dataset: NumericDataset,
    reaction: ReactionCandidate,
) -> tuple[str, str] | None:
    numerical_problem = _uncertainty_problem(dataset)
    if numerical_problem is not None:
        return numerical_problem
    if dataset.channel_scope != "product_resolved":
        return "channel_scope", (
            "total data do not determine this product channel"
            if dataset.channel_scope in {"total", "total_process"}
            else "source does not declare product-resolved channel scope"
        )
    if not _observable_matches(dataset, reaction):
        return "observable", "observable is missing or describes a different quantity"
    if numerical_unit(dataset.unit, dataset.kind, _coefficient_order(dataset, reaction)) is None:
        return "unit", "unit does not match quantity and reaction order"
    if dataset.kind == "sticking_coefficient" and reaction.surface is None:
        return "surface_material", "sticking probability requires a surface"
    return None


def _asset_integrity_problem(dataset: NumericDataset) -> tuple[str, str] | None:
    if dataset.asset is not None and not dataset.asset.integrity_ok:
        return "asset_integrity", (
            "asset is unavailable or differs from its recorded or declared checksum"
        )
    return None


def _uncertainty_problem(
    dataset: NumericDataset,
    value: float | Fraction | None = 1.0,
) -> tuple[str, str] | None:
    if dataset.uncertainty is None or value is None:
        return None
    try:
        dataset.uncertainty.bounds(float(value))
    except ValueError as error:
        return "uncertainty", str(error)
    return None


def _application_requirements(
    dataset: NumericDataset,
    conditions: Conditions,
    energy: float | None,
) -> tuple[tuple[Requirement, ...], bool]:
    requirements: list[Requirement] = []
    validity = dataset.validity
    if validity is not None:
        requirements.extend(
            Requirement(
                "external_models",
                dataset.id,
                f"dataset_applicability.{name}",
                f"evaluate the source-declared applicability condition {name}; "
                "checking this condition is not implemented",
            )
            for name in validity.unresolved_conditions
            if name not in _handled_coordinate_declarations(dataset)
        )
    if validity is None or (validity.minimum is None and validity.maximum is None):
        requirements.append(
            Requirement(
                "source_information",
                dataset.id,
                "dataset_applicability_conditions",
                "establish the source applicability domain; "
                "adding a user condition does not establish it",
            )
        )
    elif validity.quantity in _OPERATING_PRESSURES:
        requirements.append(
            Requirement(
                "external_models",
                dataset.id,
                "dataset_applicability.pressure",
                "evaluate the declared operating-pressure range in a model that uses it",
            )
        )
    elif dataset.kind != "cross_section":
        condition = condition_value(conditions, validity.quantity, validity.unit, energy=energy)
        if condition is None:
            field = Conditions.input_field(validity.quantity)
            if field is not None and validity.quantity not in _ENTRANCE_ENERGIES:
                requirements.append(
                    Requirement(
                        "user_inputs",
                        dataset.id,
                        f"conditions.{field}",
                        "supply this physical condition to check the declared applicability domain",
                    )
                )
        elif not validity.covers(condition):
            return _requirements(tuple(requirements)), True
    return _requirements(tuple(requirements)), False


def dataset_applicability(
    dataset: NumericDataset,
    reaction: ReactionCandidate,
    conditions: Conditions,
    collision: CollisionCondition | None = None,
) -> tuple[_PointEnergy, tuple[Requirement, ...], bool]:
    """Bind the point and check the declared domain without opening source assets.

    Source-coordinate declarations are checked independently of point binding.
    A saved observation need not reconstruct masses or reopen a source table,
    but its declared coordinate and entrance states must still be consistent.
    """
    frame, projectile, source_requirements = _source_coordinate(dataset, reaction)
    point = (
        _PointEnergy(requirements=source_requirements)
        if source_requirements
        else _point_energy(
            dataset, reaction, conditions, collision, frame=frame, projectile=projectile
        )
    )
    requirements, out_of_range = _application_requirements(dataset, conditions, point.value)
    if dataset.kind == "energy_transfer_coefficient":
        transfer_requirements, transfer_outside = _energy_transfer_applicability(
            dataset, reaction, conditions
        )
        requirements = _requirements(requirements, transfer_requirements)
        out_of_range = out_of_range or transfer_outside
    return point, _requirements(requirements, source_requirements), out_of_range


def _energy_transfer_applicability(
    dataset: NumericDataset, reaction: ReactionCandidate, conditions: Conditions
) -> tuple[tuple[Requirement, ...], bool]:
    """Bind a directional direct transfer to either explicit supported population model."""
    if dataset.observable != TARGET_ENERGY_TRANSFER:
        return (), False
    scope = dataset.validity.unresolved_conditions if dataset.validity else {}
    axis = dataset.independent_variable or (dataset.validity.quantity if dataset.validity else None)
    if (
        axis == "projectile_temperature"
        or {"distribution_model", "target_temperature_K"} & scope.keys()
    ):
        return _thermal_transfer_applicability(dataset, reaction, conditions)
    if axis not in _ENTRANCE_ENERGIES:
        return (
            (
                Requirement(
                    "external_models",
                    dataset.id,
                    "two_population_energy_transfer",
                    "use a source collision-energy coordinate for a stationary-target beam, "
                    "or projectile_temperature for two explicit Maxwellian populations "
                    "with a common bulk velocity",
                ),
            ),
            False,
        )
    partners = binary_collision_partners(reaction.reactants)
    written_roles = tuple(scope.get(name) for name in ("projectile_state", "target_state"))
    roles = tuple(
        parse_state_id(value) if isinstance(value, str) else None for value in written_roles
    )
    role_ids = tuple(role.id for role in roles if role is not None)
    frame = _energy_frame(scope.get("energy_frame"))
    if (
        partners is None
        or any(role is None for role in roles)
        or frame is None
        or scope.get("target_at_rest") is not True
        or sorted(role_ids) != sorted(partners)
    ):
        return (
            (
                Requirement(
                    "source_information",
                    dataset.id,
                    "energy_transfer_collision_roles",
                    "the directional source must identify its entrance projectile, "
                    "stationary target and energy frame",
                ),
            ),
            False,
        )
    pair = conditions.collision_pair_index.get((min(partners), max(partners)))
    specified = pair[1] if pair else conditions
    if conditions.distribution_model is not None:
        return (), True
    if (
        specified.projectile_state is None
        or specified.target_state is None
        or specified.collision_energy_frame is None
        or specified.target_at_rest is not True
    ):
        return (
            (
                Requirement(
                    "user_inputs",
                    reaction.id,
                    "conditions.collision_pairs",
                    "specify the projectile, stationary target, frame and collision energy for "
                    "this directional transfer",
                ),
            ),
            False,
        )
    if (
        specified.projectile_state,
        specified.target_state,
    ) != role_ids or specified.collision_energy_frame != frame:
        return (), True
    return (), False


def _thermal_transfer_applicability(
    dataset: NumericDataset, reaction: ReactionCandidate, conditions: Conditions
) -> tuple[tuple[Requirement, ...], bool]:
    """Use one source temperature axis at its explicitly fixed secondary temperature."""
    scope = dataset.validity.unresolved_conditions if dataset.validity else {}
    axis = dataset.independent_variable or (dataset.validity.quantity if dataset.validity else None)
    model = scope.get("distribution_model")
    if model is None:
        return (
            (
                Requirement(
                    "source_information",
                    dataset.id,
                    "distribution_model",
                    "identify the source's population distribution model",
                ),
            ),
            False,
        )
    if model != TWO_MAXWELLIANS_COMMON_BULK_VELOCITY or axis != "projectile_temperature":
        return (
            (
                Requirement(
                    "external_models",
                    dataset.id,
                    "thermal_transfer_model",
                    "this source's distribution model or temperature coordinate is unsupported",
                ),
            ),
            False,
        )
    target_temperature = scope.get("target_temperature_K")
    partners = binary_collision_partners(reaction.reactants)
    written_roles = tuple(scope.get(name) for name in ("projectile_state", "target_state"))
    roles = tuple(
        parse_state_id(value) if isinstance(value, str) else None for value in written_roles
    )
    role_ids = tuple(role.id for role in roles if role is not None)
    if (
        not _positive_temperature(target_temperature)
        or partners is None
        or len(role_ids) != 2
        or sorted(role_ids) != sorted(partners)
    ):
        return (
            (
                Requirement(
                    "source_information",
                    dataset.id,
                    "thermal_transfer_populations",
                    "identify the source entrance populations and fixed positive "
                    "target temperature",
                ),
            ),
            False,
        )
    required = (
        "projectile_state",
        "target_state",
        "projectile_temperature_K",
        "target_temperature_K",
        "distribution_model",
    )
    if conditions.collision_pairs or any(
        value is not None
        for value in (
            conditions.collision_energy_eV,
            conditions.electron_energy_eV,
            conditions.ion_energy_eV,
        )
    ):
        return (), True
    missing = tuple(
        Requirement(
            "user_inputs",
            reaction.id,
            f"conditions.{name}",
            "supply the two named thermal populations, temperatures and distribution model",
        )
        for name in required
        if getattr(conditions, name) is None
    )
    if missing:
        return missing, False
    if (
        conditions.projectile_state,
        conditions.target_state,
    ) != role_ids or conditions.target_temperature_K != target_temperature:
        return (), True
    return (), False


def _handled_coordinate_declarations(dataset: NumericDataset) -> frozenset[str]:
    validity = dataset.validity
    if validity is None:
        return frozenset()
    if (
        dataset.kind == "energy_transfer_coefficient"
        and dataset.observable == TARGET_ENERGY_TRANSFER
        and (
            dataset.independent_variable == "projectile_temperature"
            or validity.quantity == "projectile_temperature"
            or {"distribution_model", "target_temperature_K"}
            & validity.unresolved_conditions.keys()
        )
    ):
        return frozenset(
            {"distribution_model", "target_temperature_K", "projectile_state", "target_state"}
        )
    if dataset.kind == "cross_section":
        return (
            frozenset({"energy_frame"})
            if _energy_frame(validity.unresolved_conditions.get("energy_frame")) is not None
            else frozenset()
        )
    if {dataset.independent_variable, validity.quantity} & _ENTRANCE_ENERGIES:
        return frozenset({"energy_frame", "projectile_state", "target_state"}) | (
            {"target_at_rest"} if dataset.kind == "energy_transfer_coefficient" else set()
        )
    return frozenset()


def _source_coordinate(
    dataset: NumericDataset, reaction: ReactionCandidate
) -> tuple[str | None, str | None, tuple[Requirement, ...]]:
    """Identify a point source's coordinate and entrance without evaluating energy.

    Curves retain their own declared domain; this does not turn them into point
    queries. Unsupported collision models remain distinct from missing source
    information. Known scalar values survive either kind of unresolved work.
    """
    validity = dataset.validity
    axis = dataset.independent_variable or (validity.quantity if validity is not None else None)
    if dataset.kind == "cross_section" or axis not in _ENTRANCE_ENERGIES:
        return None, None, ()
    partners = binary_collision_partners(reaction.reactants)
    if partners is None or reaction.surface is not None or reaction.third_body is not None:
        return (
            None,
            None,
            (
                Requirement(
                    "external_models",
                    dataset.id,
                    "collision_energy_coordinate",
                    "evaluate this source coordinate in its entrance collision model",
                ),
            ),
        )
    scope = validity.unresolved_conditions if validity is not None else {}
    frame = _energy_frame(scope.get("energy_frame"))
    if frame is None:
        return (
            None,
            None,
            (
                Requirement(
                    "source_information",
                    dataset.id,
                    "energy_frame",
                    "determine the source's collision-energy coordinate before point evaluation",
                ),
            ),
        )
    projectile = _axis_projectile(scope.get("projectile_state"), partners, axis=axis)
    target = scope.get("target_state")
    required_projectile = (
        scope.get("projectile_state") is not None or frame == "lab" or axis != "collision_energy"
    )
    if required_projectile and projectile is None:
        return (
            None,
            None,
            (
                Requirement(
                    "source_information",
                    dataset.id,
                    "projectile_state",
                    "identify the incident state for this source coordinate and entrance pair",
                ),
            ),
        )
    if target is not None:
        target_state = parse_state_id(target) if isinstance(target, str) else None
        expected_targets = (
            partners
            if projectile is None
            else (partners[1] if projectile == partners[0] else partners[0],)
        )
        if target_state is None or target_state.id not in expected_targets:
            return (
                None,
                None,
                (
                    Requirement(
                        "source_information",
                        dataset.id,
                        "target_state",
                        "reconcile the source target with its entrance pair and projectile",
                    ),
                ),
            )
    return frame, projectile, ()


def _point_energy(
    dataset: NumericDataset,
    reaction: ReactionCandidate,
    conditions: Conditions,
    collision: CollisionCondition | None,
    *,
    frame: str | None,
    projectile: str | None,
) -> _PointEnergy:
    """Bind a validated source coordinate to the available collision evidence."""
    validity = dataset.validity
    axis = dataset.independent_variable or (validity.quantity if validity is not None else None)
    if dataset.kind == "cross_section" or axis not in _ENTRANCE_ENERGIES:
        return _PointEnergy()
    if frame is None:
        raise ValueError("source coordinate was not validated")
    collision = collision or resolve_collision(reaction, conditions)
    if collision.point_exclusion is not None:
        return _PointEnergy(requirements=(collision.point_exclusion,), in_scope=False)
    value, requirements = collision.energy_on_axis(frame, projectile)
    if value is None and not requirements:
        requirements = (
            Requirement(
                "user_inputs",
                reaction.id,
                "conditions.collision_energy_eV",
                "supply an energy in the source coordinate for this entrance pair",
            ),
        )
    coordinate = frame if frame == "com" else f"lab ({projectile} incident)"
    return _PointEnergy(
        value, f" at {value:g} eV {coordinate}" if value is not None else "", requirements
    )


def _native_value(
    dataset: NumericDataset,
    conditions: Conditions,
    energy: float | None,
    points: _Points | None,
) -> tuple[float | Fraction | None, Requirement | None, str | None]:
    """Evaluate a native scalar, or retain a curve without an implicit point query."""
    if (
        dataset.kind == "cross_section"
        and dataset.validity is not None
        and dataset.validity.quantity not in _OPERATING_PRESSURES
        and (dataset.validity.minimum is not None or dataset.validity.maximum is not None)
        and _range(dataset, points) is None
    ):
        return None, None, "numerical curve and declared applicability have no common domain"
    # Curves are native representations, not implicit scalar-energy queries.
    value = None if dataset.kind == "cross_section" else _value(dataset, conditions, energy, points)
    if dataset.kind != "cross_section" and value is None and dataset.form != "constant":
        axis = dataset.independent_variable or ""
        coordinate = condition_value(
            conditions,
            axis,
            _axis_unit(dataset) if dataset.form == "table" else "K",
            energy=energy,
        )
        if coordinate is not None:
            return (
                None,
                None,
                (
                    "supplied condition is outside the numerical table; "
                    "extrapolation is not performed"
                ),
            )
        field = Conditions.input_field(axis)
        if field is not None and axis not in _ENTRANCE_ENERGIES:
            return (
                None,
                Requirement(
                    "user_inputs",
                    dataset.id,
                    f"conditions.{field}",
                    "supply this physical condition to evaluate "
                    "the declared numerical representation",
                ),
                None,
            )
    return value, None, None


def _evaluated_dataset(
    dataset: NumericDataset,
    reaction: ReactionCandidate,
    conditions: Conditions,
    collision: CollisionCondition | None,
    points: _Points | None,
) -> DatasetAssessment:
    point, requirements, out_of_range = dataset_applicability(
        dataset, reaction, conditions, collision
    )
    requirements = _requirements(requirements, point.requirements)
    if out_of_range:
        return _dataset_result(dataset, "out_of_range", "outside the declared applicability range")
    native, missing, domain_problem = _native_value(dataset, conditions, point.value, points)
    numerical_problem = _uncertainty_problem(dataset, native)
    if numerical_problem is not None:
        quantity, reason = numerical_problem
        return _dataset_result(
            dataset,
            "invalid",
            reason,
            requirements=(Requirement("source_review", dataset.id, quantity, reason),),
        )
    if domain_problem is not None:
        return _dataset_result(dataset, "out_of_range", domain_problem)
    if missing is not None and not any(
        (item.responsibility, item.target, item.quantity)
        == (
            missing.responsibility,
            missing.target,
            missing.quantity,
        )
        for item in requirements
    ):
        requirements = _requirements(requirements, (missing,))
    unit = numerical_unit(dataset.unit, dataset.kind, _coefficient_order(dataset, reaction))
    if unit is None:
        return _dataset_result(dataset, "invalid", "unsupported numerical unit")
    value = None
    if native is not None:
        value = _normalized_value(dataset, native, unit[1])
        if value is None:
            reason = (
                "the numerical arithmetic cannot represent the evaluated value for "
                "these declarations; the physical quantity is not thereby disproved"
            )
            return _dataset_result(
                dataset,
                "unavailable",
                reason,
                unit=unit[0],
                requirements=_requirements(
                    requirements,
                    (
                        Requirement(
                            "external_models", dataset.id, "numerical_evaluation_range", reason
                        ),
                    ),
                ),
            )
        if (
            not energy_transfer_value_in_range(value, dataset, reaction, conditions)
            if dataset.kind == "energy_transfer_coefficient"
            else value < 0.0 or (dataset.kind == "sticking_coefficient" and value > 1.0)
        ):
            return _dataset_result(
                dataset,
                "invalid",
                "evaluated value is outside its physical range",
                requirements=(
                    Requirement(
                        "source_review",
                        dataset.id,
                        "numerical_representation",
                        "correct the representation whose evaluated value "
                        "violates its physical range",
                    ),
                ),
            )
    reason = {
        "cross_section": "curve representation checked within its declared energy domain",
        "sticking_coefficient": "native probability evaluated for the supplied conditions",
    }.get(dataset.kind, "coefficient evaluated for the supplied conditions")
    reason += point.description
    if requirements:
        reason = "; ".join(dict.fromkeys(item.reason for item in requirements))
    unavailable = not point.in_scope or (
        dataset.validity is not None and dataset.validity.quantity in _OPERATING_PRESSURES
    )
    return _dataset_result(
        dataset,
        "unavailable"
        if unavailable
        else "needs_input"
        if any(item.responsibility == "user_inputs" for item in requirements)
        else "unavailable"
        if requirements
        else "valid",
        reason,
        value,
        unit[0],
        requirements,
    )


def _observable_matches(dataset: NumericDataset, reaction: ReactionCandidate) -> bool:
    if dataset.kind == "rate_coefficient":
        return dataset.observable == "reaction_rate"
    if dataset.kind == "sticking_coefficient":
        return dataset.observable == "sticking_probability"
    if dataset.kind == "energy_transfer_coefficient":
        if (
            reaction.family not in {"ion", "neutral"}
            or reaction.surface is not None
            or reaction.third_body is not None
            or binary_collision_partners(reaction.reactants) is None
            or binary_collision_partners(reaction.products) is None
        ):
            return False
        if dataset.observable == TARGET_ENERGY_TRANSFER:
            return reaction.process == "elastic"
        return dataset.observable == INTERNAL_ENERGY_TRANSFER and reaction.process in {
            "v_t_relaxation",
            "r_t_relaxation",
            "level_transfer",
            "quenching",
            "ion_induced_excitation",
            "ion_induced_deexcitation",
        }
    if dataset.kind != "cross_section":
        return False
    allowed = {"reaction", reaction.process}
    if reaction.process == "elastic":
        allowed = {"elastic", "momentum_transfer", "effective_momentum_transfer"}
    elif reaction.process == "resonant_charge_exchange":
        allowed = {"charge_exchange", "momentum_transfer"}
    elif reaction.process == "ion_pair_formation" and reaction.family == "ion":
        allowed.update(reaction_scope_processes(reaction.process, None, family=reaction.family))
    return dataset.observable in allowed


def _representation_problem(dataset: NumericDataset) -> str | None:
    axis = dataset.independent_variable
    if axis is not None and canonical_axis_unit(axis) is None:
        return "physical quantity is unspecified or unsupported"
    if dataset.kind == "cross_section" and axis not in {
        "collision_energy",
        "electron_energy",
        "ion_energy",
    }:
        return "cross section requires a collision-energy axis"
    problem = _validity_problem(dataset)
    if problem is not None:
        return problem
    if dataset.form == "constant":
        return _constant_problem(dataset)
    if dataset.form == "arrhenius":
        return _arrhenius_problem(dataset)
    if dataset.form == "table":
        x_unit = _axis_unit(dataset)
        axis_unit = canonical_axis_unit(axis)
        if axis is None or x_unit is None or axis_unit is None:
            return "table coordinate quantity and unit must be declared"
        if quantity_value(1.0, axis, x_unit, axis_unit) is None:
            return "table coordinate unit is incompatible with its quantity"
        return None
    return "unsupported numerical representation"


def _validity_problem(dataset: NumericDataset) -> str | None:
    axis = dataset.independent_variable
    validity = dataset.validity
    if validity is not None:
        canonical = canonical_axis_unit(validity.quantity)
        if canonical is None or validity.unit is None:
            return "validity physical quantity or unit is unspecified or unsupported"
        if (
            axis is not None
            and axis != validity.quantity
            and validity.quantity not in _OPERATING_PRESSURES
            and not (
                dataset.kind == "cross_section"
                and "collision_energy" in {axis, validity.quantity}
                and {axis, validity.quantity}
                <= {"collision_energy", "electron_energy", "ion_energy"}
            )
        ):
            return "validity quantity differs from the independent variable"
        bounds = [value for value in (validity.minimum, validity.maximum) if value is not None]
        if any(
            quantity_value(value, validity.quantity, validity.unit, canonical) is None
            for value in bounds
        ):
            return "validity unit is incompatible with its quantity"
        if any(value < 0 or not isfinite(value) for value in bounds):
            return "validity bounds must be finite and non-negative"
        if (
            validity.minimum is not None
            and validity.maximum is not None
            and validity.minimum > validity.maximum
        ):
            return "validity bounds are reversed"
    return None


def _constant_problem(dataset: NumericDataset) -> str | None:
    if (unit := dataset.parameter_units.get("value")) is not None and not same_numerical_unit(
        unit, dataset.unit, dataset.kind
    ):
        return "parameter_units.value must match the dimension and scale of the dataset unit"
    value = dataset.parameters.get("value")
    if (
        value is None
        or not isfinite(value)
        or (value < 0.0 and dataset.kind != "energy_transfer_coefficient")
    ):
        return "constant must be finite and non-negative"
    if dataset.kind == "sticking_coefficient" and value > 1.0:
        return "sticking probability must be between zero and one"
    return None


def _arrhenius_problem(dataset: NumericDataset) -> str | None:
    if (unit := dataset.parameter_units.get("A")) is not None and not same_numerical_unit(
        unit, dataset.unit, dataset.kind
    ):
        return "parameter_units.A must match the dimension and scale of the dataset unit"
    if dataset.parameter_units.get("b", "1") not in DIMENSIONLESS_UNITS:
        return "the Arrhenius temperature exponent b must be dimensionless"
    axis = dataset.independent_variable
    if axis not in {
        "gas_temperature",
        "electron_temperature",
        "ion_temperature",
        "surface_temperature",
        "projectile_temperature",
        "target_temperature",
    }:
        return "Arrhenius requires a declared temperature quantity"
    if {"A", "b", "Ea"} - dataset.parameters.keys():
        return "Arrhenius requires A, b, Ea in the declared convention"
    if not all(isfinite(dataset.parameters[name]) for name in ("A", "b", "Ea")) or (
        dataset.parameters["A"] < 0.0 and dataset.kind != "energy_transfer_coefficient"
    ):
        return "Arrhenius parameters must be finite and A non-negative"
    reference = dataset.reference_temperature_K
    if reference is None or not isfinite(reference) or reference <= 0.0:
        return "Arrhenius requires a positive reference_temperature_K"
    if energy_eV(dataset.parameters["Ea"], dataset.parameter_units.get("Ea")) is None:
        return "Arrhenius activation energy unit is missing or unsupported"
    if dataset.kind == "sticking_coefficient":
        return _arrhenius_probability_problem(dataset)
    return None


def _table_problem(
    dataset: NumericDataset,
    evidence: ReactionEvidence,
    reaction: ReactionCandidate,
    points: _Points | None,
) -> str | None:
    if points is None or len(points) < 2:
        return "table is missing or is not a two-column finite numerical table"
    if any(right[0] <= left[0] for left, right in pairwise(points)):
        return "table coordinates must increase strictly"
    if any(
        x < 0.0 or (y < 0.0 and dataset.kind != "energy_transfer_coefficient") for x, y in points
    ):
        return "table coordinates and values must be non-negative"
    if dataset.kind == "sticking_coefficient" and any(y > 1.0 for _, y in points):
        return "sticking probability must be between zero and one throughout the table"
    axis = dataset.independent_variable
    x_unit = _axis_unit(dataset)
    axis_unit = canonical_axis_unit(axis)
    if axis is None or x_unit is None or axis_unit is None:
        raise ValueError("table coordinate was not validated")
    if quantity_value(points[0][0], axis, x_unit, axis_unit) is None:
        return "table coordinate unit is incompatible with its quantity"
    return _threshold_problem(dataset, evidence, reaction, points, x_unit)


def _threshold_problem(
    dataset: NumericDataset,
    evidence: ReactionEvidence,
    reaction: ReactionCandidate,
    points: list[tuple[float, float]],
    x_unit: str,
) -> str | None:
    if dataset.kind != "cross_section" or dataset.validity is None:
        return None
    axis = dataset.validity.unresolved_conditions
    frame = _energy_frame(axis.get("energy_frame"))
    if frame is None or reaction.surface is not None or reaction.third_body is not None:
        return None
    partners = binary_collision_partners(reaction.reactants)
    if partners is None:
        return None
    declaration = _threshold_declaration_bound(evidence, frame, axis, partners)
    if declaration is None:
        return None
    threshold, nominal = declaration
    if any(
        (energy := energy_eV(x, x_unit)) is not None and energy < threshold - 1e-9 and y > 0.0
        for x, y in points
    ):
        meaning = (
            "nominal declared channel threshold (uncertainty is unspecified)"
            if nominal
            else "lower bound of the declared channel-threshold interval"
        )
        return (
            f"positive cross section lies below the {meaning}; "
            "this is declaration consistency, not a measured absolute limit"
        )
    return None


def _energy_frame(value: object) -> str | None:
    # CollisionDB's target frame is the lab frame with a stationary target.
    # https://doi.org/10.1088/1741-4326/acf5da
    if value == "com":
        return "com"
    return "lab" if value in ("lab", "target") else None


def _axis_projectile(
    value: object, partners: tuple[str, str], *, axis: str | None = None
) -> str | None:
    eligible: tuple[str, ...] = partners
    if axis == "electron_energy":
        eligible = tuple(identifier for identifier in partners if identifier == ELECTRON)
    elif axis == "ion_energy":
        eligible = tuple(
            identifier
            for identifier in partners
            if identifier != ELECTRON and (state := parse_state_id(identifier)) and state.charge
        )
    if value is None:
        if ELECTRON in eligible:
            return ELECTRON
        return eligible[0] if len(set(eligible)) == 1 else None
    state = parse_state_id(value) if isinstance(value, str) else None
    return state.id if state is not None and state.id in eligible else None


def _threshold_on_curve_axis(
    prop: Property,
    frame: str,
    axis: dict[str, object],
    partners: tuple[str, str],
) -> Property | None:
    declaration = prop.source_declaration
    if not isinstance(declaration, dict) or prop.value is None:
        return None
    threshold_frame = _energy_frame(declaration.get("energy_frame"))
    if threshold_frame is None:
        return None
    if frame == threshold_frame:
        if frame == "com":
            return prop
        curve_projectile = _axis_projectile(axis.get("projectile_state"), partners)
        threshold_projectile = _axis_projectile(declaration.get("projectile_state"), partners)
        return (
            prop
            if curve_projectile is not None and curve_projectile == threshold_projectile
            else None
        )
    # Identical represented particles have equal mass. A distinct pair would
    # require qualified masses and a confirmed stationary-target convention.
    if partners[0] != partners[1]:
        return None
    lab_declaration = axis if frame == "lab" else declaration
    if _axis_projectile(lab_declaration.get("projectile_state"), partners) is None:
        return None
    scale = 0.5 if frame == "com" else 2.0
    uncertainty = prop.uncertainty
    if uncertainty is not None and uncertainty.absolute is not None:
        uncertainty = replace(uncertainty, absolute=uncertainty.absolute * scale)
    return replace(prop, value=prop.value * scale, uncertainty=uncertainty)


def _threshold_declaration_bound(
    evidence: ReactionEvidence,
    frame: str,
    axis: dict[str, object],
    partners: tuple[str, str],
) -> tuple[float, bool] | None:
    """Find the conservative threshold lower edge on the curve's coordinate."""
    policy = (
        evidence.selection.for_quantity("threshold_eV", evidence.target)
        if evidence.selection
        else None
    )
    declared = [
        (record, compatible)
        for record in evidence.exact_records
        if (
            prop := channel_energy_offer(
                record, "threshold_eV", allow_checked_calculation=checked_use(policy)
            )
        )
        is not None
        and (compatible := _threshold_on_curve_axis(prop, frame, axis, partners)) is not None
        and property_energy_bounds(compatible) is not None
    ]
    if policy is not None:
        declared = requested_quantity_records(evidence.records, "threshold_eV", policy, declared)
    if not declared:
        return None
    # Keep stopped/colliding declarations only within the selected source
    # alternatives. A use override alone does not discard a stated conflict.
    records = competing_reaction_records(
        (*evidence.records, *evidence.related_records), "threshold_eV", policy, declared
    )
    if any(
        channel_energy_status(record, "threshold_eV") == "conflicting"
        and review_scope_covers(prop.review_scope, "threshold_eV")
        and reaction_energy_definition_compatible(prop, "threshold_eV")
        and _threshold_on_curve_axis(prop, frame, axis, partners) is not None
        for record in records
        if record in evidence.exact_records
        and (prop := record.energy_properties.get("threshold_eV")) is not None
    ):
        return None
    identifiers = {record.id for record, _ in declared}
    same_record: dict[str, tuple[tuple, Property]] = {}
    for record in records:
        prop = record.energy_properties.get("threshold_eV")
        if (
            record.id not in identifiers
            or prop is None
            or not review_scope_covers(prop.review_scope, "threshold_eV")
            or not reaction_energy_definition_compatible(prop, "threshold_eV")
            or (compatible := _threshold_on_curve_axis(prop, frame, axis, partners)) is None
        ):
            continue
        if channel_energy_status(record, "threshold_eV") == "conflicting":
            return None
        target = (
            record.equation_key,
            record.process,
            record.channel_scope,
            channel_energy_status(record, "threshold_eV"),
        )
        previous = same_record.get(record.id)
        if previous is not None and (
            previous[0] != target or not energy_properties_equivalent(previous[1], compatible)
        ):
            return None
        same_record[record.id] = target, compatible
    bounds = [property_energy_bounds(prop) for _, prop in declared]
    if any(interval is None for interval in bounds):
        return None
    if not energy_declarations_agree([prop for _, prop in declared]):
        return None
    # Use the union's lower edge: an uncertain threshold cannot exclude points
    # inside its declared interval. An omitted uncertainty remains nominal.
    return (
        min(interval[0] for interval in bounds if interval is not None),
        any(prop.uncertainty is None for _, prop in declared),
    )


def _arrhenius_probability_problem(dataset: NumericDataset) -> str | None:
    validity = dataset.validity
    if validity is None or validity.minimum is None or validity.maximum is None:
        return "temperature-dependent probability requires a finite validity range"
    minimum = quantity_value(validity.minimum, validity.quantity, validity.unit or "", "K")
    maximum = quantity_value(validity.maximum, validity.quantity, validity.unit or "", "K")
    if minimum is None or maximum is None or minimum <= 0.0:
        return "probability temperature range must be positive"
    temperatures = [minimum, maximum]
    activation = energy_eV(dataset.parameters["Ea"], dataset.parameter_units.get("Ea"))
    exponent = dataset.parameters["b"]
    if activation is not None and exponent != 0.0:
        stationary = -activation / (EV_PER_K * exponent)
        if minimum < stationary < maximum:
            temperatures.append(stationary)
    values = [_arrhenius(dataset, temperature) for temperature in temperatures]
    return (
        "sticking probability exceeds zero-to-one range"
        if any(value is None or value > 1.0 for value in values)
        else None
    )


def table_points(dataset: NumericDataset) -> list[tuple[float, float]] | None:
    asset = dataset.asset
    content = asset.read_bytes() if asset is not None else None
    if content is None:
        return None
    try:
        lines = content.decode("utf-8-sig").splitlines()
    except UnicodeError:
        return None
    points: list[tuple[float, float]] = []
    header = False
    for line in lines:
        fields = line.split("#", 1)[0].replace(",", " ").split()
        if not fields:
            continue
        if len(fields) != 2:
            return None
        try:
            point = (float(fields[0]), float(fields[1]))
        except ValueError:
            if points or header or not _table_header(fields):
                return None
            header = True
            continue
        if not all(
            _table_number_representable(value, field)
            for value, field in zip(point, fields, strict=True)
        ):
            return None
        points.append(point)
    return points


def _table_number_representable(value: float, text: str) -> bool:
    """Keep declared zeros distinct from nonzero decimal inputs that underflow."""
    try:
        return isfinite(value) and (value != 0 or Decimal(text).is_zero())
    except InvalidOperation:
        return False


def _table_header(fields: list[str]) -> bool:
    """A partially numerical row is broken data, never a column header."""
    for value in fields:
        try:
            float(value)
        except ValueError:
            continue
        return False
    return True


def _axis_unit(dataset: NumericDataset) -> str | None:
    return table_axis_unit(
        dataset.parameter_units, dataset.validity.unit if dataset.validity else None
    )


def condition_value(
    conditions: Conditions, quantity: str, unit: str | None, *, energy: float | None = None
) -> float | None:
    value = energy if quantity in _ENTRANCE_ENERGIES else conditions.value_of(quantity)
    if value is None or unit is None:
        return None
    source = (
        "eV"
        if quantity in _ENTRANCE_ENERGIES or quantity == "electron_temperature"
        else canonical_axis_unit(quantity)
    )
    return None if source is None else quantity_value(value, quantity, source, unit)


def _value(
    dataset: NumericDataset, conditions: Conditions, energy: float | None, points: _Points | None
) -> float | Fraction | None:
    if dataset.form in {"constant", "arrhenius"}:
        return inline_scalar_value(dataset, conditions)
    axis = dataset.independent_variable or ""
    coordinate = condition_value(conditions, axis, _axis_unit(dataset), energy=energy)
    return None if coordinate is None else _table_value(points, coordinate)


def inline_scalar_value(dataset: NumericDataset, conditions: Conditions) -> float | None:
    """Evaluate saved inline arithmetic in native units, without assets or qualification.

    Archive validation shares this arithmetic and the unit conversion owner with
    ordinary evaluation; it does not review the source or reopen a numerical table.
    """
    if dataset.form == "constant":
        return dataset.parameters.get("value")
    if dataset.form == "arrhenius":
        temperature = condition_value(conditions, dataset.independent_variable or "", "K")
        return None if temperature is None else _arrhenius(dataset, temperature)
    return None


def _arrhenius(dataset: NumericDataset, temperature_K: float) -> float | None:
    """Evaluate the declared fit without overflowing its cancelling factors.

    The modified Arrhenius law is documented in Cantera's reaction-rate
    reference. Logarithmic composition changes only numerical evaluation;
    the declared reference temperature, units and validity remain unchanged.
    """
    activation = energy_eV(dataset.parameters.get("Ea", 0.0), dataset.parameter_units.get("Ea"))
    reference = dataset.reference_temperature_K
    if activation is None or reference is None or temperature_K <= 0:
        return None
    amplitude = dataset.parameters["A"]
    if amplitude == 0:
        return 0.0
    denominator = EV_PER_K * temperature_K
    activation_term = (
        activation / denominator
        if denominator != 0
        else 0.0
        if activation == 0
        else inf
        if activation > 0
        else -inf
    )
    scale = dataset.parameters["b"] * (log(temperature_K) - log(reference)) - activation_term
    if scale == 0:
        return amplitude
    try:
        return (1.0 if amplitude > 0 else -1.0) * exp(log(abs(amplitude)) + scale)
    except OverflowError:
        return float("inf") if amplitude > 0 else -float("inf")


def _table_value(points: _Points | None, coordinate: float) -> float | Fraction | None:
    """Interpolate verified, increasing knots in native units, including exact endpoints."""
    if not points or not points[0][0] <= coordinate <= points[-1][0]:
        return None
    index = bisect_left(points, coordinate, key=itemgetter(0))
    x1, y1 = points[index]
    if coordinate == x1:
        return y1
    x0, y0 = points[index - 1]
    if y0 == y1:
        return y0
    # Exact arithmetic on the parsed knots avoids cancellation and underflow of
    # an intermediate weight. Round after conversion to the requested unit.
    weight = (Fraction(coordinate) - Fraction(x0)) / (Fraction(x1) - Fraction(x0))
    return Fraction(y0) + weight * (Fraction(y1) - Fraction(y0))


def _normalized_value(
    dataset: NumericDataset, native: float | Fraction, scale: float
) -> float | None:
    if isinstance(native, Fraction):
        try:
            value = float(native * Fraction(scale))
        except OverflowError:
            return None
    else:
        value = native * scale
    if value == 0 and (
        native != 0 or (dataset.form == "arrhenius" and dataset.parameters["A"] != 0)
    ):
        return None
    return value if isfinite(value) else None


def _range(dataset: NumericDataset, points: _Points | None) -> tuple[str, float, float] | None:
    validity = dataset.validity
    if validity is None or (validity.minimum is None and validity.maximum is None):
        return None
    unit = canonical_axis_unit(validity.quantity)
    if unit is None or validity.unit is None:
        return None
    low = (
        -inf
        if validity.minimum is None
        else quantity_value(validity.minimum, validity.quantity, validity.unit, unit)
    )
    high = (
        inf
        if validity.maximum is None
        else quantity_value(validity.maximum, validity.quantity, validity.unit, unit)
    )
    if low is None or high is None:
        return None
    if dataset.form == "table":
        if validity.quantity in _OPERATING_PRESSURES and dataset.independent_variable not in (
            _OPERATING_PRESSURES
        ):
            return None
        if not points:
            return None
        numeric_low = quantity_value(
            points[0][0], validity.quantity, _axis_unit(dataset) or "", unit
        )
        numeric_high = quantity_value(
            points[-1][0], validity.quantity, _axis_unit(dataset) or "", unit
        )
        if numeric_low is None or numeric_high is None:
            return None
        low, high = max(low, numeric_low), min(high, numeric_high)
    return None if low > high else (validity.quantity, low, high)


def _comparison_samples(
    left: NumericDataset, right: NumericDataset, tables: dict[str, _Points]
) -> tuple[str, set[float]] | None:
    left_range, right_range = _range(left, tables.get(left.id)), _range(right, tables.get(right.id))
    if not left_range or not right_range:
        return None
    if left_range[0] != right_range[0]:
        return None
    low, high = max(left_range[1], right_range[1]), min(left_range[2], right_range[2])
    if low > high:
        return None
    axis = left_range[0]
    samples = {bound for bound in (low, high) if isfinite(bound)}
    if isfinite(low) and isfinite(high):
        samples.add(low + (high - low) / 2.0)
    for dataset in (left, right):
        for x, _ in tables.get(dataset.id, []):
            converted = quantity_value(
                x, axis, _axis_unit(dataset) or "", canonical_axis_unit(axis) or ""
            )
            if converted is not None and low <= converted <= high:
                samples.add(converted)
    return axis, samples


def _same_quantity(
    left: NumericDataset, right: NumericDataset, reaction: ReactionCandidate
) -> bool:
    """Comparable coefficient values need the same declared rate order and dimension."""
    if left.kind != right.kind or left.observable != right.observable:
        return False
    left_order, right_order = (
        _coefficient_order(left, reaction),
        _coefficient_order(right, reaction),
    )
    if left.kind == "rate_coefficient" and left_order != right_order:
        return False
    left_unit = numerical_unit(left.unit, left.kind, left_order)
    right_unit = numerical_unit(right.unit, right.kind, right_order)
    return left_unit is not None and right_unit is not None and left_unit[0] == right_unit[0]


def dataset_disagreements(
    facts: list[tuple[NumericDataset, DatasetAssessment]],
    reaction: ReactionCandidate,
    tables: dict[str, _Points],
) -> _Disagreements:
    """Compare supplied point evaluations or verified curves once per source pair."""
    return {
        (left[0].id, right[0].id)
        for left, right in combinations(facts, 2)
        if _datasets_disagree(left, right, reaction, tables)
    }


def _contains_disagreement(
    assessed: list[tuple[NumericDataset, DatasetAssessment]], differences: _Disagreements
) -> bool:
    ids = {dataset.id for dataset, _ in assessed}
    return any(left in ids and right in ids for left, right in differences)


def _datasets_disagree(
    first: tuple[NumericDataset, DatasetAssessment],
    second: tuple[NumericDataset, DatasetAssessment],
    reaction: ReactionCandidate,
    tables: dict[str, _Points],
) -> bool:
    left, a = first
    right, b = second
    if not _same_quantity(left, right, reaction) or _comparison_scope(left) != _comparison_scope(
        right
    ):
        return False
    if a.status == b.status == "valid" and a.value is not None and b.value is not None:
        return _disagree(left, right, a.value, b.value, reaction)
    comparison = _comparison_samples(left, right, tables)
    if comparison is None:
        return False
    axis, samples = comparison
    for sample in samples:
        left_value = _sample_value(left, sample, axis, reaction, tables.get(left.id))
        right_value = _sample_value(right, sample, axis, reaction, tables.get(right.id))
        if (
            left_value is not None
            and right_value is not None
            and _disagree(left, right, left_value, right_value, reaction)
        ):
            return True
    return False


def _comparison_scope(dataset: NumericDataset) -> dict:
    """Compare source coordinates using the same explicit roles and frame vocabulary.

    This is a disposable comparison view. Original declarations and unknown
    auxiliary conditions stay intact; no absent role or physical model is filled.
    """
    scope = dict(dataset.validity.unresolved_conditions) if dataset.validity is not None else {}
    for name in ("projectile_state", "target_state"):
        written = scope.get(name)
        state = parse_state_id(written) if isinstance(written, str) else None
        if state is not None:
            scope[name] = state.id
    if (frame := _energy_frame(scope.get("energy_frame"))) is not None:
        scope["energy_frame"] = frame
    return scope


def _sample_value(
    dataset: NumericDataset,
    sample: float,
    axis: str,
    reaction: ReactionCandidate,
    points: _Points | None,
) -> float | None:
    value: float | Fraction | None
    if dataset.form == "constant":
        value = dataset.parameters.get("value")
    elif dataset.form == "arrhenius":
        value = _arrhenius(dataset, sample) if axis == dataset.independent_variable else None
    else:
        coordinate = quantity_value(
            sample, axis, canonical_axis_unit(axis) or "", _axis_unit(dataset) or ""
        )
        value = None if coordinate is None else _table_value(points, coordinate)
    if value is None or not isfinite(value) or _uncertainty_problem(dataset, value) is not None:
        return None
    unit = numerical_unit(dataset.unit, dataset.kind, _coefficient_order(dataset, reaction))
    return None if unit is None else _normalized_value(dataset, value, unit[1])


def _disagree(
    left: NumericDataset,
    right: NumericDataset,
    first: float,
    second: float,
    reaction: ReactionCandidate,
) -> bool:
    left_bounds = _bounds(left, first, reaction)
    right_bounds = _bounds(right, second, reaction)
    separated = left_bounds[1] < right_bounds[0] or right_bounds[1] < left_bounds[0]
    return separated and not isclose(first, second, rel_tol=1e-9, abs_tol=0.0)


def _bounds(
    dataset: NumericDataset, value: float, reaction: ReactionCandidate
) -> tuple[float, float]:
    unit = numerical_unit(dataset.unit, dataset.kind, _coefficient_order(dataset, reaction))
    if dataset.uncertainty is None or unit is None:
        return value, value
    bounds = dataset.uncertainty.bounds(value / unit[1])
    return (bounds[0] * unit[1], bounds[1] * unit[1]) if bounds is not None else (value, value)


def energy_transfer_nominal_disagreement(
    dataset: NumericDataset, direct_value: float, derived_value: float, reaction: ReactionCandidate
) -> bool:
    """Compare a model's nominal point with the direct source's declared bounds.

    No uncertainty is invented or propagated for the endpoint-times-rate model.
    Its small energy-volume/time scale must not inherit an absolute eV tolerance.
    """
    lower, upper = _bounds(dataset, direct_value, reaction)
    return not lower <= derived_value <= upper and not isclose(
        direct_value, derived_value, rel_tol=1e-9, abs_tol=0.0
    )


def energy_transfer_source_choice(
    direct_status: str,
    direct_rank: tuple[int, ...] | None,
    derived_rank: tuple[int, ...],
    disagrees: bool,
) -> str:
    """Choose between the qualified native and explicit closed-event calculations."""
    if direct_status not in {"available", "conflict"}:
        return "derived"
    if direct_rank is None:
        return "direct"
    if derived_rank < direct_rank:
        return "derived"
    if direct_rank < derived_rank or direct_status == "conflict":
        return "direct"
    return "conflict" if disagrees else "direct"


def energy_transfer_direct_rank(
    direct: dict, datasets: Iterable[NumericDataset], policy: QuantitySelection | None
) -> tuple[int, ...] | None:
    """Rank the best direct source, retaining same-rank conflicts as one candidate."""
    identifiers = (
        {direct["dataset_id"]}
        if direct["status"] == "available"
        else {
            item["dataset_id"]
            for item in direct.get("datasets", ())
            if item["status"] in {"valid", "needs_input", "conflict"}
        }
    )
    ranks = [
        policy.rank(*_source_axes(dataset))
        if policy is not None and policy.mode == "prefer"
        else ()
        for dataset in datasets
        if dataset.id in identifiers and (policy is None or policy.allows(*_source_axes(dataset)))
    ]
    return min(ranks) if ranks else None
