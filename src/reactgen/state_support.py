"""State representation, existence and binding prerequisites.

Quantity use and optional judgments share these same physical checks.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace

from reactgen.data_requests import DataRequest
from reactgen.energy import (
    charge_pair_name_requirement,
    charge_references,
)
from reactgen.evidence import (
    StateEvidence,
    state_existence_conflicts,
)
from reactgen.model import (
    ELECTRON,
    VERIFIED_STRUCTURE_BASIS,
    Assessment,
    Requirement,
    ScientificRecordReference,
    StateCandidate,
    has_negative_electron_count,
)
from reactgen.qualification import (
    energy_requirements,
    explicit_electron_nonbinding,
    paired_property_evidence,
    property_declarations_conflict,
    property_offers,
    select_property_offers,
    state_quantity_policy,
    usable_property_records,
)
from reactgen.records import (
    Property,
    StateRecord,
    calculation_record_reference,
    energy_declarations_agree,
    property_energy_bounds,
    selectable_state_record_id,
)
from reactgen.structure import (
    StructureUnavailable,
    structure_key,
)

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"
_IDENTITY_SCOPE = (
    "Distinguishability of the explicitly declared target and internal-state domain; "
    "spectroscopic assignment, observation and source equivalence are separate."
)


def _state_identity_requirements(
    state_assessments: dict[str, dict[str, Assessment]],
) -> dict[str, tuple[Requirement, ...]]:
    result = {}
    for state_id, claims in state_assessments.items():
        if support := claims.get("identity"):
            requirements = tuple(
                item for item in support.requirements if item.responsibility == "identity"
            )
            if requirements:
                result[state_id] = requirements
    return result


def assess_state_support(
    state: StateCandidate,
    reference_states: Mapping[str, StateCandidate],
    evidence: dict[str, StateEvidence],
    related_aliases: Mapping[str, str] | None = None,
    *,
    ground_role: StateCandidate | None = None,
    representation: Assessment | None = None,
) -> dict[str, Assessment]:
    """Keep target identification, existence evidence and electron binding distinct."""
    matched = evidence[state.id]
    identity = _state_identity_assessment(state, matched, representation)
    binding = (
        _assess_anion_from_affinity(
            state, reference_states, evidence, related_aliases, ground_role=ground_role
        )
        if state.charge == -1 and (state.state.kind == "ground" or ground_role is not None)
        else None
    )
    claims = {"identity": identity, "state": _state_existence_assessment(state, matched, identity)}
    if binding is not None:
        claims["electron_binding"] = binding
    return claims


def assess_state_consistency(state: StateCandidate) -> Assessment:
    """Check the candidate representation; this does not identify a physical state."""
    return replace(
        _state_consistency(state),
        proposition="state_representation_consistency",
        scope=(
            "Composition, feasible integer charge and validation of any "
            "explicit SMILES. Physical identity and existence are undetermined."
        ),
    )


def _state_consistency(state: StateCandidate) -> Assessment:
    if state.id == ELECTRON:
        valid = not state.composition and state.charge == -1
        return Assessment(VERDICT_PASS if valid else VERDICT_FAIL, ("electron carrier",), "")
    if (
        not state.composition
        or any(
            isinstance(count, bool) or not isinstance(count, int) or count <= 0
            for count in state.composition.values()
        )
        or isinstance(state.charge, bool)
        or not isinstance(state.charge, int)
    ):
        return Assessment(VERDICT_FAIL, ("formula",), "composition is empty or non-positive")
    basis: tuple[str, ...] = ("parsed formula", "integer charge")
    if has_negative_electron_count(state):
        return Assessment(
            VERDICT_FAIL,
            (*basis, "nuclear_charge_and_electron_count"),
            "the declared positive charge exceeds the total nuclear charge",
        )
    if state.structure and state.structure.startswith("smiles:"):
        try:
            structure_key(state)
        except StructureUnavailable as error:
            return Assessment(
                VERDICT_UNKNOWN,
                basis,
                str(error),
                requirements=(
                    Requirement("external_models", state.id, "structure_validation", str(error)),
                ),
            )
        except ValueError as error:
            return Assessment(VERDICT_FAIL, basis, str(error))
        basis += (VERIFIED_STRUCTURE_BASIS,)
    return Assessment(VERDICT_PASS, basis, "candidate representation is well formed")


def _state_identity_assessment(
    state: StateCandidate, evidence: StateEvidence, representation: Assessment | None
) -> Assessment:
    """Identify the declared state domain without asserting an observed population.

    A level or term declares its intended domain; this is not verification of
    spectroscopic assignment or observed existence. A group needs a named range
    declaration, while completeness is a separate member-calculation prerequisite.
    Hypotheses do not identify their constituent states. No isotope, rovibrational
    population or omitted quantum number is supplied here.
    """
    requirements = []
    basis = list(evidence.sources)
    if state.phase == "unknown":
        requirements.append(
            Requirement("identity", state.id, "phase", "identify the particle's physical phase")
        )
    if sum(state.composition.values()) > 2:
        needs_structure = not state.structure or (
            not state.structure.startswith("smiles:")
            and not any(record.reviewed_for("structure_identity") for record in evidence.records)
        )
        if needs_structure:
            requirements.append(
                Requirement(
                    "identity",
                    state.id,
                    "structure_identity",
                    "identify the molecular structure; matching composition or numerical "
                    "properties do not distinguish isomers",
                    data_request=DataRequest(state.id, "structure_identity"),
                )
            )
    if state.identity_scope == "composition" or state.state.scope == "hypothesis":
        unresolved = _unresolved_state_identity(state)
        requirements.extend(unresolved.requirements)
        basis.extend(unresolved.basis)
    if requirements:
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(basis),
            "; ".join(item.reason for item in requirements),
            proposition="state_identity_resolution",
            scope=_IDENTITY_SCOPE,
            requirements=tuple(requirements),
        )
    if representation is None:
        representation = assess_state_consistency(state)
    if representation.verdict != VERDICT_PASS:
        return replace(
            representation,
            proposition="state_identity_resolution",
            scope=_IDENTITY_SCOPE,
            requirements=(),
            dependencies=((state.id, "consistency"),),
        )
    declared_group = state.state.scope == "group" and bool(state.state.label or state.members)
    if state.id == ELECTRON or state.state.scope in {"level", "term"} or declared_group:
        return Assessment(
            VERDICT_PASS,
            ("declared particle and internal-state domain",),
            "the particle and internal-state domain are identified at their declared scope; "
            "group membership completeness and observational existence are separate",
            proposition="state_identity_resolution",
            scope=_IDENTITY_SCOPE,
        )
    reason = "declare the source-defined group's physical range or known member identities"
    return Assessment(
        VERDICT_UNKNOWN,
        evidence.sources,
        reason,
        proposition="state_identity_resolution",
        scope=_IDENTITY_SCOPE,
        requirements=(Requirement("identity", state.id, "state_group_definition", reason),),
    )


def _state_existence_assessment(
    state: StateCandidate, evidence: StateEvidence, identity: Assessment
) -> Assessment:
    result = (
        _existence_support(state, evidence)
        if identity.verdict == VERDICT_PASS
        else Assessment(
            VERDICT_UNKNOWN,
            (),
            "existence evidence requires an identified state domain",
            dependencies=((state.id, "identity"),),
        )
    )
    return replace(
        result,
        proposition="state_existence_support",
        scope=(
            "Evidence that the identified state is observed or otherwise established; "
            "electron binding, population, lifetime and reaction rates are separate."
        ),
    )


def _unresolved_state_identity(state: StateCandidate) -> Assessment:
    if (state.structure or "").startswith("smiles:"):
        quantity = "internal_state_identity"
        basis = "Lewis graph hypothesis"
        reason = (
            "identify the internal state for the specified graph and charge before using its energy"
        )
    elif state.identity_scope == "composition":
        quantity = "state_identity"
        basis = "composition hypothesis"
        reason = "identify an actual structure and state before assigning its existence or energy"
    else:
        quantity = "internal_state_identity"
        basis = "internal-state hypothesis"
        reason = (
            "identify the levels, electronic term or source-defined group behind this hypothesis"
        )
    return Assessment(
        VERDICT_UNKNOWN,
        (basis,),
        reason,
        proposition="state_identity_resolution",
        scope=_IDENTITY_SCOPE,
        requirements=(Requirement("identity", state.id, quantity, reason),),
    )


def _existence_support(
    state: StateCandidate,
    evidence: StateEvidence,
) -> Assessment:
    if state.id == ELECTRON:
        return Assessment(VERDICT_PASS, ("physical carrier",), "electron is explicitly represented")
    if evidence.match == "ambiguous":
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "several identity records match this state",
            requirements=(
                Requirement(
                    "identity",
                    state.id,
                    "state_identity",
                    "disambiguate the matching phase, structure and physical state",
                ),
            ),
        )
    if evidence.match == "exact":
        return _exact_existence_support(state, evidence)
    if evidence.match == "compatible":
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "related state records exist but do not attest this candidate representation",
            requirements=(
                Requirement(
                    "identity",
                    state.id,
                    "state_identity",
                    "identify evidence for this exact phase, structure and physical state",
                ),
            ),
        )
    if "feed" in state.classes and state.state.kind == "ground":
        return Assessment(
            VERDICT_UNKNOWN,
            ("case input",),
            "input gas is a generation seed, not evidence that the state exists",
            requirements=(
                Requirement(
                    "source_information",
                    state.id,
                    "state_existence",
                    (
                        "obtain existence evidence for this exact state; repeating the input "
                        "gas does not supply it"
                    ),
                ),
            ),
        )
    return Assessment(
        VERDICT_UNKNOWN,
        (),
        "no state record matches this candidate",
        requirements=(
            Requirement(
                "source_information",
                state.id,
                "state_existence",
                "obtain evidence supporting this exact state",
            ),
        ),
    )


def _exact_existence_support(state: StateCandidate, evidence: StateEvidence) -> Assessment:
    declarations = tuple(record for record in evidence.records if record.existence == "confirmed")
    if state_existence_conflicts(evidence.records):
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "reviewed existence assertions conflict for this exact state identity",
            requirements=(
                Requirement(
                    "source_review",
                    state.id,
                    "state_existence",
                    (
                        "resolve the contradictory reviewed existence assertions for this exact"
                        " identity"
                    ),
                ),
            ),
        )
    qualified = [
        record for record in declarations if record.reviewed and record.existence_source is not None
    ]
    if qualified:
        return Assessment(
            VERDICT_PASS,
            tuple(sorted({record.label for record in qualified})),
            "reviewed existence evidence supports this identity; electron binding and "
            "population are undetermined",
        )
    if not declarations:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "no supporting existence assertion is supplied for this state",
            requirements=(
                Requirement(
                    "source_information",
                    state.id,
                    "state_existence",
                    (
                        "obtain evidence supporting this exact state; numerical "
                        "properties, lifetime and hypothetical labels do not establish existence"
                    ),
                ),
            ),
        )
    requirements = []
    if any(record.existence_source is not None for record in declarations) or not any(
        record.reviewed for record in declarations
    ):
        requirements.append(
            Requirement(
                "source_review",
                state.id,
                "state_existence",
                "review the supplied existence assertion independently of numerical properties",
            )
        )
    if not any(record.existence_source is not None for record in declarations):
        requirements.append(
            Requirement(
                "source_information",
                state.id,
                "existence_source",
                "identify the evidence supporting the supplied existence assertion",
            )
        )
    return Assessment(
        VERDICT_UNKNOWN,
        evidence.sources,
        "the supplied existence assertions lack review or a supporting source",
        requirements=tuple(requirements),
    )


def _assess_anion_from_affinity(
    state: StateCandidate,
    states: Mapping[str, StateCandidate],
    evidence: dict[str, StateEvidence],
    related_aliases: Mapping[str, str] | None = None,
    *,
    ground_role: StateCandidate | None = None,
) -> Assessment:
    quantity = "electron_affinity_eV"
    pairs = []
    matched_state = evidence.get(state.id)
    for parent, named in charge_references(
        ground_role or state,
        states,
        correspondences=matched_state.charge_pairs if matched_state else None,
    ):
        parent_evidence = evidence.get(parent.id, StateEvidence("none", ()))
        actual_parent = states.get(parent_evidence.target or parent.id, parent)
        actual_named = charge_pair_name_requirement(
            actual_parent,
            state,
            quantity,
            matched_state.charge_pairs if matched_state else None,
        )
        if actual_named is None:
            continue
        matched = paired_property_evidence(
            parent_evidence,
            quantity,
            parent.id,
            state.id,
            related_aliases,
            require_named=named or actual_named,
        )
        offers = _binding_offers(matched)
        if offers or not named or (matched.match == "exact" and property_offers(matched, quantity)):
            pairs.append((parent, matched, offers))
    selected = [pair for pair in pairs if pair[2]] or pairs
    routes: dict[tuple[str, str], tuple[StateCandidate, StateEvidence, list]] = {}
    for parent, matched, offers in selected:
        key = (matched.target or parent.id, state.id)
        if key in routes:
            previous_parent, previous, previous_offers = routes[key]
            combined = {
                calculation_record_reference(record): (record, prop)
                for record, prop in (*previous_offers, *offers)
            }
            records = {
                calculation_record_reference(record): record
                for record in (*previous.records, *matched.records)
            }
            routes[key] = (
                previous_parent,
                replace(previous, records=tuple(records[name] for name in sorted(records))),
                [combined[name] for name in sorted(combined)],
            )
        else:
            routes[key] = (parent, matched, offers)
    selected = list(routes.values())
    if len(selected) != 1:
        result = Assessment(
            VERDICT_UNKNOWN,
            (),
            "a unique corresponding neutral parent is missing",
            requirements=(
                Requirement(
                    "identity",
                    state.id,
                    "neutral_parent",
                    "identify a unique corresponding neutral ground state with the same "
                    "phase and structure",
                ),
            ),
        )
    else:
        parent, matched, offers = selected[0]
        result = _electron_binding_support(matched, offers)
        if result.verdict == VERDICT_UNKNOWN and not result.requirements:
            result = replace(
                result,
                requirements=energy_requirements(
                    matched.target or parent.id, matched, quantity, related_state=state.id
                ),
            )
    return replace(
        result,
        proposition="ground_anion_electron_binding",
        scope=(
            "Electron-detachment binding of the corresponding ground anion; "
            "lifetime, population, stabilization and occurrence are undetermined."
        ),
    )


def _binding_offers(evidence: StateEvidence) -> list[tuple[StateRecord, Property]]:
    """Apply binding qualification before ranking eligible sources for this parent."""
    if evidence.match != "exact":
        return []
    quantity = "electron_affinity_eV"
    offers = [
        (record, prop)
        for record, prop in usable_property_records(evidence, quantity)
        if prop.reviewed_for(quantity)
        and (prop.method != "calculated" or prop.reviewed_for("ground_anion_electron_binding"))
    ]
    return select_property_offers(
        evidence, quantity, offers, state_quantity_policy(evidence, quantity)
    )


def _missing_binding_evidence(evidence: StateEvidence) -> Assessment:
    numeric = property_offers(evidence, "electron_affinity_eV") if evidence.match == "exact" else []
    if numeric and all(prop.method == "calculated" for _, prop in numeric):
        reason = "a calculated electron affinity needs independent review for electron binding"
        target = evidence.target or numeric[0][0].candidate.id
        return Assessment(
            VERDICT_UNKNOWN,
            tuple(sorted({prop.source or record.label for record, prop in numeric})),
            reason,
            requirements=(
                Requirement("source_review", target, "ground_anion_electron_binding", reason),
            ),
        )
    return Assessment(VERDICT_UNKNOWN, (), "no reviewed electron affinity declaration")


def _electron_binding_support(
    evidence: StateEvidence, offers: list[tuple[StateRecord, Property]] | None = None
) -> Assessment:
    """Judge electron detachment binding, not lifetime or stability to other reactions.

    A positive EA range supports binding; a negative range excludes it. Only
    the explicit ``unbound`` qualifier declares electron nonbinding. IUPAC's
    ``unstable`` and ``transient`` concern thermodynamic comparison and lifetime,
    respectively, and do not supply that declaration. A contradictory or
    unresolved numerical declaration never becomes a definite exclusion.
    """
    name = "electron_affinity_eV"
    if offers is None:
        offers = _binding_offers(evidence)
    if not offers:
        return _missing_binding_evidence(evidence)
    properties = [prop for _, prop in offers]
    bounds, sources = _bounds_from_offers(offers)
    record_inputs: tuple[ScientificRecordReference, ...] = ()
    if evidence.target is not None:
        record_inputs = tuple(
            sorted(
                {
                    ScientificRecordReference(
                        evidence.target,
                        name,
                        selectable_state_record_id(record),
                        calculation_record_reference(record),
                    )
                    for record, _ in offers
                }
            )
        )
        sources = (*sources, *(item.record_id for item in record_inputs))

    def result(verdict: str, message: str) -> Assessment:
        return Assessment(verdict, sources, message, record_inputs=record_inputs)

    if property_declarations_conflict(name, properties):
        return result(VERDICT_UNKNOWN, "reviewed electron affinity declarations conflict")
    if any(explicit_electron_nonbinding(prop) for prop in properties):
        if any(prop.value is not None for prop in properties) and (
            bounds is None or bounds[1] >= 0.0
        ):
            return result(
                VERDICT_UNKNOWN,
                "unbound declaration and electron affinity range do not establish "
                "a consistent electron nonbinding conclusion",
            )
        return result(VERDICT_FAIL, "reviewed evidence explicitly declares electron nonbinding")
    if bounds is not None and bounds[1] < 0.0:
        return result(VERDICT_FAIL, "negative electron affinity range excludes electron binding")
    if bounds is not None and bounds[0] > 0.0:
        return result(VERDICT_PASS, "positive electron affinity range supports electron binding")
    return result(VERDICT_UNKNOWN, "electron affinity evidence is inconclusive")


def _bounds_from_offers(
    properties: list[tuple[StateRecord, Property]],
) -> tuple[tuple[float, float] | None, tuple[str, ...]]:
    sources = tuple(sorted({prop.source or record.label for record, prop in properties}))
    ranges: list[tuple[float, float]] = []
    for _, prop in properties:
        bounds = property_energy_bounds(prop)
        if bounds is None:
            return None, sources
        ranges.append(bounds)
    if not energy_declarations_agree([prop for _, prop in properties]):
        return None, sources
    return (
        ((min(low for low, _ in ranges), max(high for _, high in ranges)), sources)
        if ranges
        else (None, sources)
    )
