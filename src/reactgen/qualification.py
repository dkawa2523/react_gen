"""Shared qualification, reference and source selection for scientific quantities.

These functions consume already normalized scientific records. They neither run
candidate judgments nor fetch, calculate, review, persist or display records.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import replace
from math import isfinite
from typing import TypeVar, cast

from reactgen.chemistry import (
    parse_state_id,
)
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.energy import (
    EnergyInput,
    charge_pair_name_requirement,
    ground_reference_state,
    ordinary_charge_partner,
)
from reactgen.evidence import (
    ReactionEvidence,
    StateEvidence,
    molecular_reference_id,
)
from reactgen.model import (
    Requirement,
    StateCandidate,
)
from reactgen.records import (
    COLLISION_PROPERTY_UNITS,
    TIER_RANK,
    FormationReference,
    Property,
    ReactionRecord,
    SelectableRecord,
    StateRecord,
    Thermo,
    calculation_originals_unavailable,
    calculation_record_reference,
    channel_energy_offer,
    collision_point_value,
    energy_declarations_agree,
    excitation_endpoint_issue,
    property_energy_bounds,
    property_has_point_qualifier,
    property_use_policy_allows,
    reaction_observable_offer,
    records_for_selection,
    selectable_state_record_id,
    zero_kelvin_reference_compatible,
)
from reactgen.selection import (
    STATE_QUANTITIES,
    DataSelection,
    QuantitySelection,
    ranked_candidates,
)
from reactgen.structure import (
    endpoint_structure_matches,
    physical_state_key,
    state_reference_id,
)
from reactgen.thermo import (
    formation_state_reference,
    proton_conjugate,
    standard_thermal_point_RT,
    valid_thermo,
)
from reactgen.units import energy_eV

SCREENING_QUANTITIES = (
    "enthalpy_formation_eV",
    "ionization_energy_eV",
    "electron_affinity_eV",
    "excitation_energy_eV",
    "proton_affinity_eV",
    "gas_basicity_eV",
    "mass_amu",
)

FORMATION_ENTHALPY = "enthalpy_formation_eV"
SelectedQuantity = TypeVar("SelectedQuantity", Property, Thermo)


def energy_reference_key(quantity: str, prop: Property, charge: int) -> object:
    """Compare the physical reference consumed by an already qualified quantity.

    Qualified IE, EA and ground-referenced level offsets are 0 K endpoint
    differences. An omitted reference and an explicit zero temperature express
    that same reference. Formation and finite-temperature quantities retain
    their own thermochemical reference, including relevant electron conventions.
    Endpoint identity and the quantity definition are qualified separately.
    """
    if quantity in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}:
        return ("zero_kelvin_endpoint",)
    if quantity in {"proton_affinity_eV", "gas_basicity_eV"}:
        reference = prop.formation_reference
        return (
            state_reference_id(prop.related_state) if prop.related_state is not None else None,
            reference.temperature_K if reference is not None else None,
            reference.standard_pressure_Pa
            if reference is not None and quantity == "gas_basicity_eV"
            else None,
        )
    return formation_state_reference(prop.formation_reference, charge)


def request_reference_matches(request: DataRequest, prop: Property) -> bool:
    """Match the explicitly requested reference without supplying thermal conditions."""
    reference = prop.formation_reference
    if request.quantity in {"proton_affinity_eV", "gas_basicity_eV"} and (
        reference is None
        or reference.temperature_K is None
        or (request.quantity == "gas_basicity_eV" and reference.standard_pressure_Pa is None)
    ):
        return False
    if request.reference:
        if (
            reference is None
            and request.reference == {"temperature_K": 0}
            and request.quantity
            in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}
        ):
            return zero_kelvin_reference_compatible(prop)
        if reference is None or any(
            getattr(reference, name) != value for name, value in request.reference.items()
        ):
            return False
    return all(
        reference is not None and getattr(reference, attribute) == request.conditions[key]
        for key, attribute in (
            ("gas_temperature_K", "temperature_K"),
            ("thermochemistry_standard_pressure_Pa", "standard_pressure_Pa"),
        )
        if key in request.conditions
    )


def explicit_electron_nonbinding(prop: Property) -> bool:
    return affinity_qualifier(prop) == "unbound"


def affinity_qualifier(prop: Property) -> str | None:
    """Normalize interpreted EA words; retain unknown qualifiers as declared."""
    word = (prop.qualifier or "").strip().lower()
    if word == "unbound":
        return word
    return None if word in {"", "unstable", "transient"} else prop.qualifier


def thermal_representation_offer(record: StateRecord) -> Thermo | None:
    """Offer a reviewed model shape and phase; a qualified view owns original checks."""
    thermo = record.thermo
    return (
        thermo
        if thermo is not None
        and not calculation_originals_unavailable(record, thermo)
        and thermo.reviewed_for("thermochemical_model")
        and valid_thermo(thermo)
        and thermo.phase == record.candidate.phase
        else None
    )


def energy_requirements(
    state_id: str,
    evidence: StateEvidence | None,
    name: str,
    *,
    related_state: str | None = None,
    reference: Mapping | None = None,
) -> tuple[Requirement, ...]:
    """Return work and its explicit data dependency for the consumed quantity.

    An unselected formation reference is human/source work, not a request at
    the operating gas temperature. The caller that consumes a particular
    formation reference must supply it here.
    """
    requirements = unbound_energy_requirements(state_id, evidence, name)
    request = (
        DataRequest(state_id, name, related_state, reference=reference or {})
        if name != FORMATION_ENTHALPY or reference is not None
        else None
    )
    return tuple(
        replace(
            item,
            related_state=related_state or item.related_state,
            data_request=request if item.responsibility != "external_models" else None,
        )
        for item in requirements
    )


def unbound_energy_requirements(
    state_id: str,
    evidence: StateEvidence | None,
    name: str,
) -> tuple[Requirement, ...]:
    """Qualify the offered quantity before binding a known physical counterpart."""
    if evidence is None or evidence.match == "none":
        return (
            Requirement(
                "source_information",
                state_id,
                name,
                "obtain a qualified energy declaration for this exact state",
            ),
        )
    if evidence.match != "exact":
        return (
            Requirement(
                "identity", state_id, name, "identify the exact target of this energy declaration"
            ),
        )
    supplied = [
        (record, record.properties[name])
        for record in evidence.records
        if name in record.properties
        and (
            record.properties[name].value is not None
            or bool((record.properties[name].qualifier or "").strip())
        )
    ]
    if not supplied:
        if any(
            name in record.properties for record in evidence.unbound_molecular_records(state_id)
        ):
            return (
                Requirement(
                    "identity",
                    state_id,
                    name,
                    "identify the graph to which the offered energy applies",
                ),
            )
        placeholder = any(name in record.properties for record in evidence.records)
        return (
            Requirement(
                "source_information",
                state_id,
                f"{name}.value" if placeholder else name,
                "supply a numerical value; an empty placeholder is not a scientific declaration"
                if placeholder
                else "obtain a sourced value with its physical definition "
                "and uncertainty information",
            ),
        )
    eligible = [
        (record, prop)
        for record, prop in supplied
        if record.status not in {"rejected", "conflicting"}
    ]
    if not eligible:
        return (
            Requirement(
                "source_review",
                state_id,
                f"{name}.record_status",
                (
                    "resolve the rejected or conflicting record qualification before "
                    "consuming its quantity"
                ),
            ),
        )
    policy = state_quantity_policy(evidence, name)
    reviewed = [
        (record, prop)
        for record, prop in eligible
        if property_use_policy_allows(record, name, allow_checked_calculation=checked_use(policy))
    ]
    if not reviewed:
        return calculation_requirements((record for record, _ in eligible), name, policy) or (
            Requirement(
                "source_review",
                state_id,
                name,
                "review this energy quantity independently of state existence or another quantity",
            ),
        )
    context = energy_context_requirement(state_id, reviewed, name, evidence.charge_pairs)
    if context:
        return context
    choices = property_choices(evidence, name)
    selection_requirements = state_selection_requirement(evidence, name)
    if selection_requirements:
        return selection_requirements
    # Formation declarations compare only within a reference; that comparison
    # belongs to the formation calculation and state representation availability.
    if name != FORMATION_ENTHALPY and property_declarations_conflict(name, choices):
        return (
            Requirement(
                "source_review",
                state_id,
                name,
                f"resolve conflicting declarations of {name}",
            ),
        )
    return energy_numeric_requirement(state_id, choices, name)


def energy_context_requirement(
    state_id: str,
    declarations: list[tuple[StateRecord, Property]],
    name: str,
    correspondences: Mapping[str, Mapping] | None = None,
) -> tuple[Requirement, ...]:
    issues = {
        state_energy_incompatibility(prop, name, record.candidate, correspondences)
        for record, prop in declarations
    }
    if None in issues:
        return ()
    reasons = {
        "model": (
            "the current gas-phase ground-state energy relation does not cover this "
            "phase or state; changing a quantity definition cannot supply that model"
        ),
        "definition": (
            "supply an energy offset for the represented level above its material ground state"
            if name == "excitation_energy_eV"
            else "supply a compatible atomic or adiabatic definition; a vertical or "
            "unspecified molecular value does not decide this ground-state relation"
        ),
        "formation_reference.temperature_K": (
            "supply an energy on the 0 K reference for the represented endpoints"
        ),
        "qualifier": (
            "review the qualified energy declaration or obtain usable numerical bounds; "
            "an unsupported limit or annotation cannot be consumed as a point value"
        ),
        "relation": (
            "the declared related state does not match the actual charge/ground counterpart; "
            "resolve this target relationship before using the quantity"
        ),
        "value": "a ground-state ionization energy must be positive; verify the declared quantity",
    }
    responsibilities = {
        "model": "external_models",
        "definition": "source_information",
        "formation_reference.temperature_K": "source_information",
        "qualifier": "source_review",
        "relation": "identity",
        "value": "source_review",
    }
    return tuple(
        Requirement(responsibilities[issue], state_id, f"{name}.{issue}", reasons[issue])
        for issue in sorted(item for item in issues if item is not None)
    )


def energy_numeric_requirement(
    state_id: str,
    choices: list[Property],
    name: str,
) -> tuple[Requirement, ...]:
    numerical = [prop for prop in choices if prop.value is not None]
    if not numerical:
        return (
            Requirement(
                "source_information",
                state_id,
                f"{name}.value",
                (
                    "supply a numerical value; a qualitative annotation alone does not "
                    "decide the energy relation"
                ),
            ),
        )
    if any(prop.value is not None and not isfinite(prop.value) for prop in numerical):
        return (
            Requirement(
                "source_review",
                state_id,
                f"{name}.value",
                "correct the nonfinite numerical declaration before evaluating this relation",
            ),
        )
    if any(
        prop.value is not None and energy_eV(prop.value, prop.unit) is None for prop in numerical
    ):
        return (
            Requirement(
                "source_information",
                state_id,
                f"{name}.unit",
                "state a supported energy unit so this declared value can be converted",
            ),
        )
    if any(property_energy_bounds(prop) is None for prop in numerical):
        return (
            Requirement(
                "source_review",
                state_id,
                f"{name}.uncertainty",
                (
                    "provide valid numerical uncertainty ranges; invalid or qualitative "
                    "ranges cannot be consumed"
                ),
            ),
        )
    return (
        Requirement(
            "source_information",
            state_id,
            f"{name}.uncertainty",
            (
                "obtain declaration ranges that resolve the energy relation; an "
                "overlapping or marginal declaration is inconclusive"
            ),
        ),
    )


def nasa_point_inputs(
    reaction_id: str,
    evidence: dict[str, StateEvidence],
    offers: dict[str, list[tuple[StateRecord, Thermo]]],
    pressures: set[float],
    temperature_K: float,
    *,
    gibbs: bool,
    reaction_sources: QuantitySelection | None,
) -> tuple[dict[str, StateRecord], str, tuple[Requirement, ...]]:
    fits: dict[float, dict[str, list[tuple[StateRecord, Thermo]]]] = {}
    out_of_range: set[str] = set()
    unrepresentable: set[str] = set()
    for pressure in sorted(pressures):
        applicable = {
            state_id: [
                (record, thermo)
                for record, thermo in choices
                if thermo.standard_pressure_Pa == pressure
                and thermo.t_min <= temperature_K <= thermo.t_max
            ]
            for state_id, choices in offers.items()
        }
        if not all(applicable.values()):
            out_of_range.update(state_id for state_id, choices in applicable.items() if not choices)
            continue
        for state_id, choices in applicable.items():
            applicable[state_id] = [
                (record, thermo)
                for record, thermo in choices
                if standard_thermal_point_RT(thermo, temperature_K, gibbs=gibbs) is not None
            ]
        if all(applicable.values()):
            fits[pressure] = applicable
        else:
            unrepresentable.update(
                state_id for state_id, choices in applicable.items() if not choices
            )
    if not fits and unrepresentable:
        return (
            {},
            "unavailable",
            tuple(
                Requirement(
                    "external_models",
                    state_id,
                    "thermochemical_model.numerical_range",
                    f"NASA7 cannot evaluate a finite contribution at {temperature_K:g} K",
                )
                for state_id in sorted(unrepresentable)
            ),
        )
    if not fits:
        return (
            {},
            "out_of_range",
            tuple(
                Requirement(
                    "source_information",
                    state_id,
                    "thermochemical_model.temperature_range",
                    f"obtain a NASA7 fit covering {temperature_K:g} K at a common standard "
                    "pressure rather than extrapolating",
                    data_request=DataRequest(
                        state_id,
                        "thermochemical_model",
                        conditions={"gas_temperature_K": temperature_K}
                        | (
                            {"thermochemistry_standard_pressure_Pa": next(iter(pressures))}
                            if len(pressures) == 1
                            else {}
                        ),
                    ),
                )
                for state_id in sorted(out_of_range)
            ),
        )
    if len(fits) > 1:
        return (
            {},
            "unavailable",
            (
                Requirement(
                    "source_selection",
                    reaction_id,
                    "thermochemical_model.standard_pressure_Pa",
                    "multiple complete NASA7 standard pressures cover the specified temperature; "
                    "use data.selection to choose the intended common reference",
                ),
            ),
        )
    selected, requirements = select_nasa_point_records(
        next(iter(fits.values())),
        evidence,
        temperature_K,
        gibbs=gibbs,
        reaction_sources=reaction_sources,
    )
    return selected, "unavailable", requirements


def select_nasa_point_records(
    fits: dict[str, list[tuple[StateRecord, Thermo]]],
    evidence: dict[str, StateEvidence],
    temperature_K: float,
    *,
    gibbs: bool,
    reaction_sources: QuantitySelection | None,
) -> tuple[dict[str, StateRecord], tuple[Requirement, ...]]:
    selected = {}
    requirements = []
    for state_id, choices in fits.items():
        matched = evidence[state_id]
        policy = state_quantity_policy(matched, "thermochemical_model")
        if policy is not None and policy.record is None and policy.mode == "prefer":
            choices = requested_quantity_records(
                matched.records, "thermochemical_model", policy, choices
            )
        if reaction_sources and reaction_sources.mode == "prefer":
            choices = ranked_candidates(
                (
                    (
                        item,
                        reaction_sources.rank(
                            "calculated", item[1].provenance.provider, item[1].provenance.collection
                        ),
                    )
                    for item in choices
                ),
                prefer=True,
            )
        values = {
            standard_thermal_point_RT(thermo, temperature_K, gibbs=gibbs) for _, thermo in choices
        }
        if len(values) > 1:
            requirements.append(
                Requirement(
                    "source_review",
                    state_id,
                    "NASA7",
                    "resolve different thermal contributions at the specified temperature and "
                    "common standard pressure",
                )
            )
            continue
        selected[state_id], _ = min(choices, key=preferred_thermo_key)
    return ({} if requirements else selected), tuple(requirements)


def preferred_property_key(offer: tuple[StateRecord, Property]) -> tuple:
    record, prop = offer
    return (
        TIER_RANK.get(prop.tier, 5),
        prop.source or "",
        repr(prop),
        record.id,
        calculation_record_reference(record),
    )


def usable_property_records(
    evidence: StateEvidence, name: str
) -> list[tuple[StateRecord, Property]]:
    policy = state_quantity_policy(evidence, name)
    return [
        (record, prop)
        for record, prop in _compatible_property_records(evidence, name)
        if (policy is None or policy.accepts_record(record, name))
        and property_use_policy_allows(
            record,
            name,
            allow_checked_calculation=checked_use(policy),
        )
    ]


def _compatible_property_records(
    evidence: StateEvidence, name: str
) -> list[tuple[StateRecord, Property]]:
    """Establish the declaration's target/model scope before selecting its use."""
    return [
        (record, prop)
        for record in evidence.records
        if record.status not in {"rejected", "conflicting"}
        and (prop := record.properties.get(name)) is not None
        and state_energy_incompatibility(prop, name, record.candidate, evidence.charge_pairs)
        is None
    ]


def paired_property_evidence(
    evidence: StateEvidence,
    quantity: str,
    source: str,
    target: str,
    aliases: Mapping[str, str] | None,
    *,
    require_named: bool = False,
) -> StateEvidence:
    """Keep declarations that can refer to this pair before source selection."""
    representative = state_reference_id(target)
    records = []
    for record in evidence.records:
        prop = record.properties.get(quantity)
        if prop is None or prop.related_state is None:
            if require_named:
                continue
        else:
            related = molecular_reference_id(
                record,
                source,
                prop.related_state,
                aliases=aliases,
                source_bindings=evidence.source_bindings,
            )
            if related is None or state_reference_id(related) != representative:
                continue
        records.append(record)
    # ``source`` locates the original declaration. A proved ground-role view
    # can retain it under another active point's request; keep that coordinate.
    requested_source = evidence.target or source
    request = DataRequest(requested_source, quantity, related_state=target)
    return replace(
        evidence,
        records=tuple(records),
        target=requested_source,
        selection=evidence.selection.for_leaf(request) if evidence.selection else None,
    )


def property_choices(evidence: StateEvidence, name: str) -> list[Property]:
    return [prop for _, prop in property_offers(evidence, name)]


def property_offers(
    evidence: StateEvidence, name: str, *, electron_required: bool = False
) -> list[tuple[StateRecord, Property]]:
    """Apply qualification and selection to the original record-property pairs."""
    return select_property_offers(
        evidence,
        name,
        usable_property_records(evidence, name),
        state_quantity_policy(evidence, name),
        electron_required=electron_required,
    )


def select_property_offers(
    evidence: StateEvidence,
    name: str,
    choices: list[tuple[StateRecord, Property]],
    policy: QuantitySelection | None,
    *,
    electron_required: bool = False,
) -> list[tuple[StateRecord, Property]]:
    if policy is not None and (policy.record is not None or policy.mode == "only"):
        choices = requested_quantity_records(evidence.records, name, policy, choices)
    informative = [
        (record, prop)
        for record, prop in choices
        if prop.value is not None or prop.qualifier is not None
    ]
    choices = informative or choices
    if policy is None or policy.record is not None:
        return choices
    if name == FORMATION_ENTHALPY:
        groups = tuple(
            group_formation_offers(choices, electron_required=electron_required).values()
        )
    else:
        groups = (choices,)
    return [
        item
        for group in groups
        for item in requested_quantity_records(
            evidence.records,
            name,
            policy,
            [
                (record, prop)
                for record, prop in group
                if property_energy_bounds(prop) is not None
                or (name == "electron_affinity_eV" and explicit_electron_nonbinding(prop))
            ]
            or group,
        )
    ]


def state_quantity_policy(evidence: StateEvidence, quantity: str) -> QuantitySelection | None:
    target = evidence.target or (evidence.records[0].candidate.id if evidence.records else None)
    return (
        evidence.selection.for_record_quantity(quantity, target)
        if evidence.selection is not None
        else None
    )


def checked_use(policy: QuantitySelection | None) -> bool:
    return policy is not None and policy.use == "checked_calculation"


def calculation_requirements(
    records: Iterable[StateRecord | ReactionRecord],
    quantity: str,
    policy: QuantitySelection | None,
) -> tuple[Requirement, ...]:
    """Report dependent original defects and the requested model-acceptance work.

    A known contradiction is relevant even to a reviewed calculated value.
    Unimplemented acceptance models alone do not overturn independent review.
    """
    scoped = tuple(records)
    if policy is not None and policy.record is not None:
        scoped = records_for_selection(scoped, policy.record)
    issues = []
    for record in scoped:
        properties = (
            record.properties if isinstance(record, StateRecord) else record.energy_properties
        )
        prop = (
            record.thermo
            if quantity == "thermochemical_model" and isinstance(record, StateRecord)
            else properties.get(quantity)
        )
        if prop is None or (policy is not None and not policy.allows(*quantity_source_axes(prop))):
            continue
        issue = record.calculation_issues.get(quantity)
        if (
            issue is not None
            and issue.responsibility == "external_models"
            and not checked_use(policy)
        ):
            issue = None
        if calculation_originals_unavailable(record, prop):
            issue = Requirement(
                "source_information",
                calculation_record_reference(record),
                quantity,
                f"repair the calculation originals: {record.calculation_asset_error}",
            )
        if issue is not None:
            issues.append(issue)
    return tuple(dict.fromkeys(issues))


def quantity_source_axes(value: Property | Thermo) -> tuple[str, str | None, str | None]:
    return value.method, value.provenance.provider, value.provenance.collection


def calculation_source_inputs(
    inputs: Iterable[Mapping], dependency_inputs: Mapping[str, Iterable[Mapping]]
) -> tuple[Mapping, ...]:
    """Follow consumed complete requests to their scalar scientific sources."""
    pending = list(inputs)
    visited: set[str] = set()
    sources = []
    while pending:
        term = pending.pop()
        if "record_ref" in term:
            sources.append(term)
        if (key := term.get("request_key")) is not None and key not in visited:
            if key not in dependency_inputs:
                raise ValueError("calculation input has no canonical dependency result")
            visited.add(key)
            pending.extend(dependency_inputs[key])
    return tuple(sources)


def calculation_source_axes(
    inputs: Iterable[Mapping], records: Mapping[str, StateRecord | ReactionRecord]
) -> tuple[tuple[str, str | None, str | None], ...]:
    """Read contributing scalar provenance from its typed scientific record.

    The calculation owns these consumed source references; this does not
    qualify a source or reinterpret a native report or a display trace.
    """
    axes = []
    for term in inputs:
        if "record_ref" not in term:
            continue
        record = records.get(term["record_ref"])
        if record is None:
            raise ValueError("calculation input has no scientific source record")
        properties = (
            record.properties if isinstance(record, StateRecord) else record.energy_properties
        )
        quantity = term.get("quantity")
        if not isinstance(quantity, str):
            raise ValueError("calculation input has no scalar quantity name")
        prop = properties.get(quantity)
        if prop is None:
            raise ValueError("calculation input does not identify its scalar source quantity")
        axes.append(quantity_source_axes(prop))
    return tuple(axes)


def reaction_quantity_offers(
    evidence: ReactionEvidence,
    quantity: str,
    *,
    definition: str | None = None,
    apply_selection: bool = True,
) -> list[tuple[ReactionRecord, Property]]:
    """Qualify the exact channel or path quantity before selecting its source."""
    policy = (
        evidence.selection.for_record_quantity(
            quantity,
            evidence.target,
            request=DataRequest(
                evidence.target, "state_energy_difference_eV", definition=definition
            )
            if quantity == "delta_e_eV" and evidence.target
            else None,
        )
        if evidence.selection
        else None
    )
    channel = quantity in {"threshold_eV", "delta_e_eV"}
    records = evidence.exact_records if channel else evidence.observable_records
    offers: list[tuple[ReactionRecord, Property]] = []
    for record in records:
        prop = (
            channel_energy_offer(record, quantity, allow_checked_calculation=checked_use(policy))
            if channel
            else reaction_observable_offer(
                record, quantity, allow_checked_calculation=checked_use(policy)
            )
        )
        if (
            prop is not None
            and definition in {None, prop.definition}
            and not (
                definition is None
                and quantity == "delta_e_eV"
                and prop.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
            )
            and property_energy_bounds(prop) is not None
        ):
            offers.append((record, prop))
    if policy is not None and apply_selection:
        return requested_quantity_records(
            (*evidence.records, *evidence.observable_records), quantity, policy, offers
        )
    return offers


def validate_fixed_state_records(
    selection: DataSelection, evidence: Mapping[str, StateEvidence]
) -> None:
    """Check explicit record bindings even when a reaction does not consume the value."""
    declared = [
        (target, name, policy)
        for target, policies in ((None, selection.quantities), *selection.targets.items())
        for name, policy in policies.items()
    ]
    declared.extend((req.target, req.quantity, policy) for req, policy in selection.requests)
    for target, quantity, declared_policy in declared:
        policy = declared_policy.source_policy
        if (
            policy is None
            or policy.record is None
            or quantity not in STATE_QUANTITIES
            or quantity in {"structure_identity", "electronic_state_assignment"}
        ):
            continue
        targets = (
            (
                name
                for name in evidence
                if (override := selection.targets.get(name, {}).get(quantity)) is None
                or override.source_policy is None
            )
            if target is None
            else (target,)
        )
        for name in targets:
            if (matched := evidence.get(name)) is not None and matched.match == "exact":
                _fixed_quantity_records(matched.records, quantity, policy, policy.record)


def _fixed_quantity_records(
    records: Iterable[SelectableRecord], quantity: str, policy: QuantitySelection, selector: str
) -> tuple[SelectableRecord, ...]:
    offered = records_for_selection(records, selector)
    for record in offered:
        if isinstance(record, StateRecord):
            value = (
                record.thermo
                if quantity == "thermochemical_model"
                else record.properties.get(quantity)
            )
        else:
            value = record.energy_properties.get(quantity)
        if value is None:
            raise ValueError(
                f"data.selection {quantity}: record {selector!r} describes another quantity"
            )
        if not policy.allows(*quantity_source_axes(value)):
            raise ValueError(
                f"data.selection {quantity}: record {selector!r} contradicts only restrictions"
            )
    return offered


def requested_quantity_records(
    records: Iterable[SelectableRecord],
    quantity: str,
    policy: QuantitySelection,
    eligible: list[tuple[SelectableRecord, SelectedQuantity]],
) -> list[tuple[SelectableRecord, SelectedQuantity]]:
    """Rank already qualified alternatives; raw declarations remain untouched."""
    if policy.judge_by is not None:
        reference = [
            item for item in eligible if policy.record_method(item[0], quantity) == "reference"
        ]
        if policy.reference_selection and policy.judge_by != "calculation":
            reference = requested_quantity_records(
                records, quantity, policy.reference_selection, reference
            )
        if policy.judge_by == "reference":
            return reference
        calculated = [
            item for item in eligible if policy.record_method(item[0], quantity) == "calculation"
        ]
        points: list[Property] = [value for _, value in reference if isinstance(value, Property)]
        if policy.judge_by == "calculation" or (
            calculated and (not reference or property_declarations_conflict(quantity, points))
        ):
            return calculated
        return reference
    if policy.record is not None:
        offered = _fixed_quantity_records(records, quantity, policy, policy.record)
        return [(record, value) for record, value in eligible if record in offered]
    return ranked_candidates(
        (
            (offer, policy.rank(*quantity_source_axes(offer[1])))
            for offer in eligible
            if policy.allows(*quantity_source_axes(offer[1]))
        ),
        prefer=policy.mode == "prefer",
    )


def competing_reaction_records(
    records: Iterable[ReactionRecord],
    quantity: str,
    policy: QuantitySelection | None,
    selected: list[tuple[ReactionRecord, Property]],
) -> tuple[ReactionRecord, ...]:
    """Retain stopped/colliding declarations in the selected source scope.

    This does not qualify a value. A use override alone retains all stated
    conflicts; a preference keeps conflicts tied with its qualified sources.
    """
    if policy is None:
        return tuple(records)
    if policy.reference_selection is not None and policy.judge_by == "reference":
        return competing_reaction_records(
            (record for record in records if policy.accepts_record(record, quantity)),
            quantity,
            policy.reference_selection,
            selected,
        )
    if policy.record is not None:
        return records_for_selection(records, policy.record)
    ranks = {policy.rank(*quantity_source_axes(prop)) for _, prop in selected}
    return tuple(
        record
        for record in records
        if (prop := record.energy_properties.get(quantity)) is not None
        and policy.accepts_record(record, quantity)
        and policy.allows(*quantity_source_axes(prop))
        and (policy.mode == "only" or policy.rank(*quantity_source_axes(prop)) in ranks)
    )


def group_formation_offers(
    offers: list[tuple[StateRecord, Property]],
    *,
    electron_required: bool = False,
) -> dict[FormationReference | None, list[tuple[StateRecord, Property]]]:
    groups: dict[FormationReference | None, list[tuple[StateRecord, Property]]] = {}
    for record, prop in offers:
        key = formation_state_reference(
            prop.formation_reference, record.candidate.charge, electron_required=electron_required
        )
        groups.setdefault(key, []).append((record, prop))
    return groups


def state_energy_incompatibility(
    prop: Property,
    name: str,
    state: StateCandidate,
    correspondences: Mapping[str, Mapping] | None = None,
) -> str | None:
    """Identify why this declaration cannot supply the consumed energy quantity.

    NIST distinguishes vertical and adiabatic IE/EA. Only the applicable
    ground-state quantity decides binding or the ground ionization bound.
    Free numerical qualifiers are not numerical bounds: an upper limit may
    include negative EA or an IE below a proposed threshold. Known EA words
    retain their explicit electron-binding or lifetime meanings.
    https://webbook.nist.gov/chemistry/ion/
    """
    if name == "enthalpy_formation_eV":
        return None if property_has_point_qualifier(prop) else "qualifier"
    if name in {"proton_affinity_eV", "gas_basicity_eV"}:
        return _proton_affinity_incompatibility(prop, state)
    if name not in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}:
        return None
    if not related_energy_target_matches(prop, name, state, correspondences):
        return "relation"
    if name != "excitation_energy_eV" and not _ground_charge_model_applies(
        prop, name, state, correspondences
    ):
        return "model"
    qualifier = (prop.qualifier or "").strip().lower()
    supported = {"", "unbound", "unstable", "transient"} if name == "electron_affinity_eV" else {""}
    if qualifier not in supported:
        return "qualifier"
    if name == "excitation_energy_eV":
        return excitation_endpoint_issue(prop, state)
    if not zero_kelvin_reference_compatible(prop):
        return "formation_reference.temperature_K"
    return _ground_charge_energy_incompatibility(prop, name, state)


def _ground_charge_model_applies(
    prop: Property,
    name: str,
    state: StateCandidate,
    correspondences: Mapping[str, Mapping] | None,
) -> bool:
    """Consume only this exact pair's retained ground-model application.

    The context's charge-pair builder accepts ground-model views only. A raw
    nonground source can receive that view only after an explicit same-point
    ground declaration is proved; archive validation reconstructs that scope.
    Another pair, an unresolved graph, or a bare R-only source proves no role.
    """
    if state.phase != "gas":
        return False
    if state.state.kind == "ground":
        return True
    if (
        correspondences is None
        or prop.related_state is None
        or state.state.scope not in {"level", "term"}
    ):
        return False
    request = DataRequest(state.id, name, related_state=prop.related_state)
    pair = correspondences.get(request.key, {})
    return pair.get("request") == request.document() and pair.get("correspondence") in {
        "ordinary",
        "named",
    }


def _ground_charge_energy_incompatibility(
    prop: Property, name: str, state: StateCandidate
) -> str | None:
    if name == "ionization_energy_eV" and prop.value is not None and prop.value <= 0:
        return "value"
    if name == "electron_affinity_eV" and prop.value is None and explicit_electron_nonbinding(prop):
        return None
    atom = sum(state.composition.values()) == 1
    compatible = prop.definition == "adiabatic" or (atom and prop.definition in {None, "atomic"})
    return None if compatible else "definition"


def _proton_affinity_incompatibility(prop: Property, state: StateCandidate) -> str | None:
    related = parse_state_id(prop.related_state) if prop.related_state is not None else None
    if related is None or proton_conjugate(state, related) is not True:
        return "relation"
    return None if property_has_point_qualifier(prop) else "qualifier"


def related_energy_target_matches(
    prop: Property,
    name: str,
    state: StateCandidate,
    correspondences: Mapping[str, Mapping] | None = None,
) -> bool:
    if prop.related_state is None:
        return True
    related = parse_state_id(prop.related_state)
    if related is None:
        return False
    if name in {"ionization_energy_eV", "electron_affinity_eV"}:
        named = charge_pair_name_requirement(state, related, name, correspondences)
        return named is False or (named is True and prop.definition == "adiabatic")
    return (
        related.composition == state.composition
        and related.charge == state.charge
        and related.phase == state.phase
        and endpoint_structure_matches(physical_state_key(state), physical_state_key(related))
        and related.state.kind == "ground"
        and related.state.scope in {"level", "term"}
    )


def property_declarations_conflict(name: str, properties: list[Property]) -> bool:
    """Exclude contradictory quantities without suppressing independent properties."""
    if name.endswith("_eV"):
        disagree = not energy_declarations_agree(
            [prop for prop in properties if prop.value is not None]
        )
    else:
        values = {(prop.value, prop.unit) for prop in properties if prop.value is not None}
        disagree = len(values) > 1
    qualifiers = {
        qualifier
        for prop in properties
        if (
            qualifier := affinity_qualifier(prop)
            if name == "electron_affinity_eV"
            else prop.qualifier
        )
        is not None
    }
    inconsistent_binding = (
        name == "electron_affinity_eV"
        and any(explicit_electron_nonbinding(prop) for prop in properties)
        and any(
            (bounds := property_energy_bounds(prop)) is not None and bounds[0] > 0.0
            for prop in properties
        )
    )
    return disagree or len(qualifiers) > 1 or inconsistent_binding


def thermo_choices(evidence: StateEvidence) -> list[Thermo]:
    return [thermo for _, thermo in thermo_offers(evidence)]


def thermo_declarations(evidence: StateEvidence) -> list[tuple[StateRecord, Thermo]]:
    declarations = [
        (record, record.thermo)
        for record in evidence.records
        if record.status not in {"rejected", "conflicting"}
        and record.thermo is not None
        and not calculation_originals_unavailable(record, record.thermo)
        and record.thermo.reviewed_for("thermochemical_model")
    ]
    policy = state_quantity_policy(evidence, "thermochemical_model")
    if policy is not None and (policy.record is not None or policy.mode == "only"):
        return requested_quantity_records(
            evidence.records, "thermochemical_model", policy, declarations
        )
    return declarations


def thermo_offers(evidence: StateEvidence) -> list[tuple[StateRecord, Thermo]]:
    """Model representations for a state in the absence of a reaction query."""
    declarations = thermo_declarations(evidence)
    policy = state_quantity_policy(evidence, "thermochemical_model")
    if policy is None or policy.record is not None:
        return declarations
    applicable = [
        (record, thermo)
        for record, thermo in declarations
        if thermal_representation_offer(record) is not None
    ]
    declarations = applicable or declarations
    if policy.mode == "only":
        return declarations
    groups: dict[tuple, list[tuple[StateRecord, Thermo]]] = {}
    for record, thermo in declarations:
        key = (thermo.phase, thermo.standard_pressure_Pa, thermo.t_min, thermo.t_max)
        groups.setdefault(key, []).append((record, thermo))
    return [
        item
        for group in groups.values()
        for item in requested_quantity_records(
            evidence.records, "thermochemical_model", policy, group
        )
    ]


def state_selection_requirement(
    evidence: StateEvidence,
    quantity: str,
) -> tuple[Requirement, ...]:
    """An excluded qualified value needs selection, not invented source data."""
    if state_quantity_policy(evidence, quantity) is None:
        return ()
    unrestricted = replace(evidence, selection=None)
    if quantity == "thermochemical_model":
        selected: list = thermo_choices(evidence)
        offered: list = thermo_choices(unrestricted)
    else:
        selected = property_choices(evidence, quantity)
        offered = property_choices(unrestricted, quantity)
    if selected or not offered:
        return ()
    target = evidence.records[0].candidate.id if evidence.records else ""
    return (
        Requirement(
            "source_selection",
            target,
            quantity,
            "choose an eligible record or relax data.selection; qualified declarations "
            "are present but excluded by the requested record or only restrictions",
        ),
    )


def preferred_thermo_key(source: tuple[StateRecord, Thermo]) -> tuple:
    record, thermo = source
    return (
        TIER_RANK.get(thermo.tier, 5),
        thermo.source or "",
        record.id,
        calculation_record_reference(record),
    )


def thermo_physical_key(thermo: Thermo) -> tuple:
    """NASA7 equality concerns its model and reference domain, not its citation."""
    return (
        thermo.low,
        thermo.high,
        thermo.t_min,
        thermo.t_mid,
        thermo.t_max,
        thermo.phase,
        thermo.standard_pressure_Pa,
    )


def screening_inputs(
    evidence: dict[str, StateEvidence],
    states: Mapping[str, StateCandidate],
    *,
    apply_selection: bool = True,
    quantities: tuple[str, ...] = SCREENING_QUANTITIES,
    related_aliases: Mapping[str, str] | None = None,
) -> dict[tuple[str, str], tuple[EnergyInput, ...]]:
    """Keep selected input identities instead of losing them in a composite state."""
    output = {}
    for state_id, matched in evidence.items():
        if matched.match != "exact":
            continue
        for quantity in quantities:
            choices = screening_property_inputs(
                state_id, matched, quantity, apply_selection, related_aliases, states
            )
            if choices:
                output[state_id, quantity] = tuple(choices)
    return output


def screening_property_inputs(
    state_id: str,
    evidence: StateEvidence,
    quantity: str,
    apply_selection: bool,
    related_aliases: Mapping[str, str] | None,
    states: Mapping[str, StateCandidate],
) -> list[EnergyInput]:
    target = parse_state_id(state_id) if quantity == "mass_amu" else None
    requested_source = evidence.target or state_id
    groups = screening_offer_groups(
        state_id,
        quantity,
        _compatible_property_records(evidence, quantity),
        states,
        related_aliases,
        evidence.source_bindings,
    )
    selected: list[tuple[tuple, StateRecord, Property]] = []
    for scope, group in groups.items():
        scoped = replace(
            evidence, records=tuple(record for record, _ in group), target=requested_source
        )
        related = (
            scope[0]
            if quantity in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}
            else scope[3]
            if quantity in {"proton_affinity_eV", "gas_basicity_eV"}
            else None
        )
        if related is not None and scoped.selection is not None:
            scoped = replace(
                scoped,
                selection=scoped.selection.for_leaf(
                    DataRequest(requested_source, quantity, related_state=related)
                ),
            )
        qualification_policy = state_quantity_policy(scoped, quantity)
        group = [
            (record, prop)
            for record, prop in group
            if property_use_policy_allows(
                record, quantity, allow_checked_calculation=checked_use(qualification_policy)
            )
        ]
        policy = qualification_policy if apply_selection else None
        if quantity == "electron_affinity_eV" and not bound_affinity_scope(scoped, group, policy):
            continue
        points = [
            (record, prop)
            for record, prop in group
            if property_has_point_qualifier(prop)
            and prop.value is not None
            and screening_value(prop, quantity, target or record.candidate) is not None
        ]
        if not points:
            continue
        offered = (
            requested_quantity_records(scoped.records, quantity, policy, points)
            if policy
            else points
        )
        if (
            apply_selection
            and offered
            and not any(record.endpoint_series for record, _ in offered)
            and same_screening_value(offered, quantity, target)
        ):
            offered = [
                min(
                    offered,
                    key=lambda pair: (
                        TIER_RANK.get(pair[1].tier, 5),
                        pair[0].id,
                        calculation_record_reference(pair[0]),
                    ),
                )
            ]
        selected.extend((scope, record, prop) for record, prop in offered)
    return [
        EnergyInput(
            selectable_state_record_id(record),
            calculation_record_reference(record),
            requested_source,
            quantity,
            cast(float, screening_value(prop, quantity, target or record.candidate)),
            cast(float, prop.value),
            prop.unit,
            prop.definition,
            prop.formation_reference,
            scope[0]
            if quantity in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}
            else molecular_reference_id(
                record,
                state_id,
                prop.related_state,
                aliases=related_aliases,
                source_bindings=evidence.source_bindings,
            ),
            prop.method,
            prop.provenance.provider,
            prop.provenance.collection,
            declared_range=declared_energy_range(prop),
            series=quantity_series(record.endpoint_series, quantity),
            property_record=prop
            if quantity in {"enthalpy_formation_eV", "excitation_energy_eV"}
            else None,
            numerical_use="reviewed" if prop.reviewed_for(quantity) else "checked_calculation",
        )
        for scope, record, prop in selected
    ]


def screening_offer_groups(
    state_id: str,
    quantity: str,
    declarations: list[tuple[StateRecord, Property]],
    states: Mapping[str, StateCandidate],
    aliases: Mapping[str, str] | None,
    source_bindings: Mapping[str, Mapping[str, Mapping[str, str]]] | None = None,
) -> dict[tuple, list[tuple[StateRecord, Property]]]:
    charge_step = quantity in {"ionization_energy_eV", "electron_affinity_eV"}
    partner = (
        ordinary_charge_partner(states[state_id], states, quantity)
        if charge_step
        and state_id in states
        and any(prop.related_state is None for _, prop in declarations)
        else None
    )
    if (
        quantity == "excitation_energy_eV"
        and state_id in states
        and any(prop.related_state is None for _, prop in declarations)
    ):
        partner = ground_reference_state(states[state_id], states, states[state_id].charge)
    groups: dict[tuple, list[tuple[StateRecord, Property]]] = {}
    for record, prop in declarations:
        related = molecular_reference_id(
            record, state_id, prop.related_state, aliases=aliases, source_bindings=source_bindings
        )
        ref = prop.formation_reference
        key: tuple
        if charge_step:
            # Both atom definitions accepted above and molecular adiabatic records
            # describe the same 0 K charge step when their endpoints agree.
            endpoint = related or (partner.id if partner is not None else None)
            key = (
                state_reference_id(endpoint, aliases=aliases) if endpoint is not None else None,
                energy_reference_key(quantity, prop, record.candidate.charge),
            )
        elif quantity == "excitation_energy_eV":
            # Equal numbers with different named endpoints are different relations.
            # Preserve each relation for the event's closed endpoint calculation.
            endpoint = related or (partner.id if partner is not None else None)
            key = (
                state_reference_id(endpoint, aliases=aliases) if endpoint is not None else None,
                energy_reference_key(quantity, prop, record.candidate.charge),
            )
        else:
            key = (
                ref.temperature_K if ref else None,
                ref.basis if ref else None,
                prop.definition,
                related,
                ref.standard_pressure_Pa
                if ref is not None and quantity in {FORMATION_ENTHALPY, "gas_basicity_eV"}
                else None,
            )
        groups.setdefault(key, []).append((record, prop))
    return groups


def bound_affinity_scope(
    evidence: StateEvidence,
    group: list[tuple[StateRecord, Property]],
    policy: QuantitySelection | None,
) -> bool:
    """A nonbinding declaration precludes a bound-endpoint anchor for this pair."""
    quantity = "electron_affinity_eV"
    assessed = select_property_offers(evidence, quantity, group, policy)
    affinities = [prop for _, prop in assessed]
    if any(explicit_electron_nonbinding(prop) for prop in affinities):
        return False
    return not property_declarations_conflict(quantity, affinities) or all(
        (bounds := property_energy_bounds(prop)) is not None and bounds[0] > 0
        for prop in affinities
    )


def declared_energy_range(prop: Property) -> tuple[float, float] | None:
    return property_energy_bounds(prop) if prop.uncertainty is not None else None


def same_screening_value(
    offers: list[tuple[StateRecord, Property]], quantity: str, target: StateCandidate | None
) -> bool:
    # Even close energies from different units can lie on opposite sides of a collision threshold.
    return (
        len(
            {
                (
                    screening_value(prop, quantity, target or record.candidate),
                    declared_energy_range(prop),
                )
                for record, prop in offers
            }
        )
        == 1
    )


def collision_property(state: StateCandidate, evidence: StateEvidence, name: str) -> dict | None:
    """Select one transport property of the specified target."""
    if evidence.match != "exact":
        return None
    if name == "mass_amu":
        points = {
            (item.value, item.record_id, item.record_ref)
            for item in screening_property_inputs(
                state.id, evidence, name, True, None, {state.id: state}
            )
        }
    else:
        offers = [
            (record, prop)
            for record, prop in usable_property_records(evidence, name)
            if collision_point_value(prop, name, record.candidate) is not None
        ]
        policy = state_quantity_policy(evidence, name)
        if policy is not None:
            offers = requested_quantity_records(evidence.records, name, policy, offers)
        points = {
            (
                cast(float, prop.value),
                selectable_state_record_id(record),
                calculation_record_reference(record),
            )
            for record, prop in offers
        }
    if not points:
        return None
    values = {value for value, _, _ in points}
    return {
        "unit": COLLISION_PROPERTY_UNITS[name],
        "value": next(iter(values)) if len(values) == 1 else None,
        "status": "available" if len(values) == 1 else "conflict",
        "records": [
            {"record_id": record_id, "record_ref": ref}
            for record_id, ref in sorted({(record_id, ref) for _, record_id, ref in points})
        ],
    }


def screening_value(prop: Property, quantity: str, state: StateCandidate) -> float | None:
    if prop.value is None:
        return None
    if quantity == "mass_amu":
        return collision_point_value(prop, quantity, state)
    return energy_eV(prop.value, prop.unit)


def quantity_series(origin: tuple[str, str, str] | None, quantity: str) -> tuple[str, str] | None:
    return (origin[1], origin[2]) if origin is not None and origin[0] == quantity else None
