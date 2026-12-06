"""Public reaction propositions and the screening stages that evaluate them."""

from collections.abc import Iterable

from reactgen.case import DEFAULT_SCREENING_LAYERS, SCREENING_LAYERS, Conditions
from reactgen.selection import DataSelection

STANDARD_THERMAL_QUANTITIES = {
    "standard_enthalpy": "delta_h_standard_eV",
    "standard_gibbs": "delta_g_eV",
}


def standard_thermal_quantities(
    conditions: Conditions, selection: DataSelection | None, target: str | None = None
) -> dict[str, str]:
    """Include explicit point judgments even when their temperature still needs input."""
    if conditions.thermal_temperature_K is not None:
        return dict(STANDARD_THERMAL_QUANTITIES)
    if selection is None:
        return {}
    if target is not None:
        return {
            claim: quantity
            for claim, quantity in STANDARD_THERMAL_QUANTITIES.items()
            if (policy := selection.for_quantity(quantity, target)) and policy.judge_by
        }
    routed = {
        quantity
        for policies in (selection.quantities, *selection.targets.values())
        for quantity, policy in policies.items()
        if policy.judge_by
    } | {request.quantity for request, policy in selection.requests if policy.judge_by}
    return {claim: q for claim, q in STANDARD_THERMAL_QUANTITIES.items() if q in routed}


CHARGE_DEFECT_PROCESSES = frozenset({"charge_exchange", "resonant_charge_exchange"})

_CHARGE_DEFECT = (
    "charge_transfer_energy_defect_consistency",
    "Consistency of comparable products-minus-reactants internal-energy defects; "
    "rates and occurrence are undetermined.",
)
_DEFAULT_ENERGY_RELATION = (
    "reaction_energy_relation",
    "No implemented energy relation for this process; calculated enthalpy, "
    "Gibbs energy or equilibrium constants alone do not establish occurrence.",
)
_ENERGY_RELATIONS = {
    "elastic": (
        "elastic_internal_energy_identity",
        "Identity of participant internal energies; translational energy transfer, "
        "probability and occurrence are undetermined.",
    ),
    "ionization": (
        "ionization_threshold_lower_bound",
        "Consistency of a declared threshold with the ground-parent ionization "
        "lower bound; rates and occurrence are undetermined.",
    ),
    "penning_ionization": (
        "penning_internal_energy_sufficiency",
        "Internal excitation alone covers the ionization requirement; "
        "probabilities and occurrence are undetermined.",
    ),
    "attachment": (
        "ground_anion_electron_binding",
        "Electron binding of the corresponding ground anion; stabilization, "
        "rate and occurrence are undetermined.",
    ),
    **dict.fromkeys(CHARGE_DEFECT_PROCESSES, _CHARGE_DEFECT),
}

# Each availability proposition projects one canonical quantity for the reaction.
JUDGMENT_QUANTITIES = {
    "rate_coefficient": "rate_coefficient",
    "cross_section": "cross_section",
    "thermochemistry": "delta_h_eV",
    "standard_enthalpy": "delta_h_standard_eV",
    "standard_gibbs": "delta_g_eV",
}

_REACTION_PROPOSITIONS = {
    "conservation": "element_charge_conservation",
    "consistency": "equation_consistency",
    "state": "participant_state_support",
    "identity": "participant_state_identity",
    "electron_binding": "participant_ground_anion_electron_binding",
    "energy": "intrinsic_energy_balance",
    "collision": "collision_energy_necessary_condition",
    "thermochemistry": "common_reference_reaction_enthalpy_availability",
    "standard_enthalpy": "standard_reaction_enthalpy_availability",
    "standard_gibbs": "standard_reaction_gibbs_availability",
    "penning_collision": "penning_energy_requirement",
    "cross_section": "cross_section_availability",
    "collision_comparison": "collision_energy_condition_across_compared_evidence",
    "rate_coefficient": "rate_coefficient_availability",
    "reaction_evidence": "channel_evidence_support",
}


def energy_relation(process: str) -> tuple[str, str]:
    return _ENERGY_RELATIONS.get(process, _DEFAULT_ENERGY_RELATION)


def reaction_proposition(judgment: str, process: str) -> str:
    if judgment == "energy_relation":
        return energy_relation(process)[0]
    return _REACTION_PROPOSITIONS[judgment]


def _stage_judgments(layer: str) -> tuple[str, ...]:
    return {
        "state": ("identity", "state", "electron_binding"),
        "energy": ("energy", "energy_relation"),
        "collision": ("collision", "collision_comparison", "penning_collision"),
        "thermochemistry": ("thermochemistry", *STANDARD_THERMAL_QUANTITIES),
    }.get(layer, (layer,))


def reaction_judgments(layers: Iterable[str]) -> set[str]:
    """Return the judgment groups supported by the requested stages."""
    return {"conservation", "consistency"} | {
        group for layer in layers for group in _stage_judgments(layer)
    }


def enabled_stage_judgments(inputs: dict) -> dict[str, tuple[str, ...]]:
    """Resolve the actual groups per stage before any candidate rows are available."""
    layers = list(inputs.get("screening", {}).get("layers", DEFAULT_SCREENING_LAYERS))
    # The two unconditional equation checks follow the opening state assessment.
    index = 1 if layers[:1] == ["state"] else 0
    layers[index:index] = ["conservation", "consistency"]
    groups = {layer: _stage_judgments(layer) for layer in layers}
    if "thermochemistry" in groups:
        point = Conditions.from_document(inputs.get("conditions", {}))
        if point.thermal_temperature_K is None:
            requested = standard_thermal_quantities(
                point, DataSelection.from_document(inputs.get("data_selection", {}))
            )
            groups["thermochemistry"] = ("thermochemistry", *requested)
    return groups


def saved_reaction_judgments(payload: dict) -> set[str]:
    return set().union(*enabled_stage_judgments(payload.get("input", {})).values())


def judgment_propositions(group: str) -> set[str]:
    if group == "energy_relation":
        return {name for name, _ in (*_ENERGY_RELATIONS.values(), _DEFAULT_ENERGY_RELATION)}
    return {_REACTION_PROPOSITIONS[group]}


def reaction_proposition_stage(proposition: str) -> tuple[str, str] | None:
    """Identify the owner of a valid predicate even when this case omits it."""
    for stage in (*SCREENING_LAYERS, "conservation", "consistency"):
        for group in _stage_judgments(stage):
            if proposition in judgment_propositions(group):
                return stage, group
    return None


def reaction_verdict_options(inputs: dict) -> dict[str, dict[str, str | None]]:
    """Map selectable reaction predicates to their direct availability quantity, if any."""
    return {
        stage: {
            proposition: JUDGMENT_QUANTITIES.get(group)
            for group in groups
            for proposition in sorted(judgment_propositions(group))
        }
        for stage, groups in enabled_stage_judgments(inputs).items()
    }
