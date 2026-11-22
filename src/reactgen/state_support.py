"""State representation, existence and binding prerequisites.

Quantity use and optional judgments share these same physical checks.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace

from reactgen.energy import (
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
    CandidateSet,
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
)
from reactgen.records import (
    REVIEWED_TIERS,
    Property,
    StateRecord,
    calculation_record_reference,
    energy_declarations_agree,
    property_energy_bounds,
    review_scope_covers,
    selectable_state_record_id,
)
from reactgen.structure import (
    StructureUnavailable,
    structure_key,
)

VERDICT_PASS = "pass"  # noqa: S105 - scientific verdict
VERDICT_FAIL = "fail"
VERDICT_UNKNOWN = "unknown"


def _state_identity_requirements(
    state_assessments: dict[str, dict[str, Assessment]],
) -> dict[str, tuple[Requirement, ...]]:
    result = {}
    for state_id, claims in state_assessments.items():
        if support := claims.get("state"):
            requirements = tuple(
                item for item in support.requirements if item.responsibility == "identity"
            )
            if requirements:
                result[state_id] = requirements
    return result


def _state_support_claims(
    state: StateCandidate,
    reference_states: Mapping[str, StateCandidate],
    evidence: dict[str, StateEvidence],
    related_aliases: Mapping[str, str] | None = None,
) -> dict[str, Assessment]:
    matched = evidence[state.id]
    binding = (
        _assess_anion_from_affinity(state, reference_states, evidence, related_aliases)
        if state.charge == -1 and state.state.kind == "ground"
        else None
    )
    support = _state_assessment(state, matched, binding)
    claims = {"state": support}
    if binding is not None and support.proposition != binding.proposition:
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


def assess_state(
    state: StateCandidate,
    evidence: StateEvidence,
    candidates: CandidateSet,
    all_evidence: dict[str, StateEvidence] | None = None,
) -> Assessment:
    binding = (
        _assess_anion_from_affinity(state, candidates.states, all_evidence)
        if all_evidence is not None and state.charge == -1 and state.state.kind == "ground"
        else None
    )
    return _state_assessment(state, evidence, binding)


def _state_assessment(
    state: StateCandidate, evidence: StateEvidence, binding: Assessment | None
) -> Assessment:
    if has_negative_electron_count(state):
        return Assessment(
            VERDICT_FAIL,
            ("nuclear_charge_and_electron_count",),
            "the declared positive charge exceeds the total nuclear charge",
            proposition="state_existence_support",
            scope="Nonnegative electron count for a particle with the declared nuclear inventory.",
        )
    if state.state.kind == "composition":
        return _inventory_state_assessment(state)
    result = _assess_state_support(state, evidence, binding)
    if result.proposition == "ground_anion_electron_binding":
        return result
    return replace(
        result,
        proposition="state_existence_support",
        scope=(
            "Evidence supporting the represented state identity; its population, "
            "lifetime and reaction rates are undetermined."
        ),
    )


def _inventory_state_assessment(state: StateCandidate) -> Assessment:
    if (state.structure or "").startswith("smiles:"):
        quantity = "internal_state_identity"
        basis = "Lewis graph hypothesis"
        reason = (
            "identify the internal state for the specified graph and charge before using its energy"
        )
    else:
        quantity = "state_identity"
        basis = "composition hypothesis"
        reason = "identify an actual structure and state before assigning its existence or energy"
    return Assessment(
        VERDICT_UNKNOWN,
        (basis,),
        reason,
        proposition="state_identity_resolution",
        scope="The generated candidate does not establish an observed or bound molecular state.",
        requirements=(Requirement("identity", state.id, quantity, reason),),
    )


def _assess_state_support(
    state: StateCandidate,
    evidence: StateEvidence,
    binding: Assessment | None,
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
        recorded = _assess_exact_state(state, evidence)
        if (
            recorded.verdict == VERDICT_UNKNOWN
            and binding is not None
            and binding.verdict != VERDICT_UNKNOWN
            and all(
                not review_scope_covers(record.review_scope, "state_existence")
                or (record.existence in {"unknown", "transient"} and record.status != "conflicting")
                for record in evidence.records
            )
        ):
            # Unknown or short-lived declarations do not decide electron
            # binding. Retain its independent evidence, without overriding an
            # explicit bound, unbound, hypothetical, or conflicting assertion.
            return binding
        return recorded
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
    if binding is not None:
        return binding
    return Assessment(
        VERDICT_UNKNOWN,
        (),
        "no state record matches this candidate",
        requirements=(
            Requirement(
                "source_information",
                state.id,
                "state_existence",
                "obtain evidence supporting or excluding this exact state",
            ),
        ),
    )


def _assess_exact_state(state: StateCandidate, evidence: StateEvidence) -> Assessment:
    declarations = tuple(
        record for record in evidence.records if record.existence in {"confirmed", "unbound"}
    )
    reviewed = tuple(
        record
        for record in declarations
        if record.tier in REVIEWED_TIERS
        and review_scope_covers(record.review_scope, "state_existence")
    )
    declared_conflicts = tuple(
        record
        for record in evidence.records
        if record in reviewed
        or (record.status == "conflicting" and "state_existence" in record.review_scope)
    )
    if state_existence_conflicts(declared_conflicts):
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
        excluded = qualified[0].existence == "unbound"
        return Assessment(
            VERDICT_FAIL if excluded else VERDICT_PASS,
            tuple(sorted({record.label for record in qualified})),
            "the source explicitly identifies this state as unbound"
            if excluded
            else "reviewed existence evidence supports this identity; population is undetermined",
        )
    if not declarations:
        return Assessment(
            VERDICT_UNKNOWN,
            evidence.sources,
            "short lifetime is declared; this alone does not establish or exclude a bound state"
            if any(record.existence == "transient" for record in evidence.records)
            else "no supporting or excluding existence assertion is supplied for this state",
            requirements=(
                Requirement(
                    "source_information",
                    state.id,
                    "state_existence",
                    (
                        "obtain evidence supporting or excluding this exact state; numerical "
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
) -> Assessment:
    quantity = "electron_affinity_eV"
    pairs = []
    for parent, named in charge_references(state, states):
        matched = paired_property_evidence(
            evidence.get(parent.id, StateEvidence("none", ())),
            quantity,
            parent.id,
            state.id,
            related_aliases,
            require_named=named,
        )
        offers = property_offers(matched, quantity) if matched.match == "exact" else []
        if offers or not named:
            pairs.append((parent, matched, offers))
    selected = [pair for pair in pairs if pair[2]] or pairs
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
                    parent.id, matched, quantity, related_state=state.id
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
        offers = property_offers(evidence, name) if evidence.match == "exact" else []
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

    if not properties:
        return result(VERDICT_UNKNOWN, "no reviewed electron affinity declaration")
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
