"""Public reaction propositions and the screening stages that evaluate them."""

from collections.abc import Iterable

from reactgen.case import DEFAULT_SCREENING_LAYERS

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
        "penning_energy_requirement",
        "Declared excitation, ionization and specified collision-energy budget; "
        "probabilities and occurrence are undetermined.",
    ),
    "attachment": (
        "ground_anion_electron_binding",
        "Electron binding of the corresponding ground anion; stabilization, "
        "rate and occurrence are undetermined.",
    ),
    **dict.fromkeys(CHARGE_DEFECT_PROCESSES, _CHARGE_DEFECT),
}

_REACTION_PROPOSITIONS = {
    "conservation": "element_charge_conservation",
    "consistency": "equation_consistency",
    "state": "participant_state_support",
    "identity": "participant_state_identity",
    "electron_binding": "participant_ground_anion_electron_binding",
    "energy": "collision_energy_necessary_condition",
    "energy_comparison": "collision_energy_condition_across_compared_evidence",
    "kinetics": "rate_coefficient_availability",
    "reaction_evidence": "channel_evidence_support",
}


def energy_relation(process: str) -> tuple[str, str]:
    return _ENERGY_RELATIONS.get(process, _DEFAULT_ENERGY_RELATION)


def reaction_proposition(judgment: str, process: str) -> str:
    if judgment == "thermochemistry":
        return energy_relation(process)[0]
    return _REACTION_PROPOSITIONS[judgment]


def reaction_judgments(layers: Iterable[str]) -> set[str]:
    """Return supported judgment groups, including the conditional energy comparison."""
    groups = {"consistency", "conservation", *layers}
    if "state" in groups:
        groups.update(("identity", "electron_binding"))
    if "energy" in groups:
        groups.add("energy_comparison")
    return groups


def saved_reaction_judgments(payload: dict) -> set[str]:
    layers = payload.get("input", {}).get("screening", {}).get("layers", DEFAULT_SCREENING_LAYERS)
    return reaction_judgments(layers)


def selectable_propositions(payload: dict) -> set[str]:
    """A valid predicate can have no applicable reaction rows in the selected chemistry."""
    groups = saved_reaction_judgments(payload)
    names = {_REACTION_PROPOSITIONS[key] for key in groups if key != "thermochemistry"}
    if "thermochemistry" in groups:
        names.update(name for name, _ in (*_ENERGY_RELATIONS.values(), _DEFAULT_ENERGY_RELATION))
    return names
