"""Physical settings shared by configured runs and local analysis."""

import re

from reactgen import yamlio
from reactgen.case import (
    DEFAULT_SCREENING_LAYERS,
    Case,
    Conditions,
    Limits,
    Screening,
    checked_layer,
)
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.selection import DataSelection

ENVIRONMENT_FIELDS = {
    "gas_temperature_K",
    "electron_temperature_eV",
    "reduced_field_Td",
    "ion_temperature_K",
    "surface_temperature_K",
}


def quantity_target(value: object, case: Case) -> str:
    """Bind a state ID or the equation of one explicitly declared reaction."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError("requirement target must be a nonempty string")
    target = value
    if "->" in target:
        parsed = parse_equation(target)
        matches = [
            row.candidate.id
            for row in case.reactions
            if parsed is not None and row.candidate.equation_key == parsed[0]
        ]
        if len(matches) != 1:
            raise ValueError(
                "a reaction requirement must identify one case.explicit_reactions entry"
            )
        return matches[0]
    state = parse_state_id(target)
    if state is None and not re.fullmatch(r"rxn_[0-9a-f]{12}", target):
        raise ValueError("requirement target must identify a physical state or canonical reaction")
    return state.id if state is not None else target


def parse_analysis_case(
    physical_input: object,
    exploration_input: object,
    stages: list[tuple[str, dict]],
    selection: dict,
) -> Case:
    """Bind the public case, exploration and assessment sections to the physical analysis."""
    physical = dict(
        yamlio.mapping(
            physical_input,
            "case",
            {
                "name",
                "gases",
                "supplies",
                "structures",
                "surfaces",
                "explicit_reactions",
                "environment",
                "thermochemical_reference",
            },
        )
    )
    environment = dict(
        yamlio.mapping(
            physical.pop("environment", {}),
            "case.environment",
            ENVIRONMENT_FIELDS,
        )
    )
    reference = yamlio.mapping(
        physical.pop("thermochemical_reference", {}),
        "case.thermochemical_reference",
        {"temperature_K", "standard_pressure_Pa"},
    )
    locations = {key: f"case.environment.{key}" for key in environment}
    for name, value in reference.items():
        environment["thermochemistry_" + name] = value
        locations["thermochemistry_" + name] = f"case.thermochemical_reference.{name}"
    exploration = dict(
        yamlio.mapping(exploration_input, "exploration", {"families", "processes", "limits"})
    )
    limits = Limits.from_document(exploration.pop("limits", {}), "exploration.limits")
    names, incident, incident_locations = _assessments(stages)
    return Case.from_sections(
        physical,
        Conditions.from_document(environment | incident, locations=locations | incident_locations),
        limits,
        Screening.from_document({**exploration, "layers": names}, "exploration"),
        DataSelection.from_document(selection),
        reactions_field="explicit_reactions",
        label="case",
    )


def assessment_stages(data: dict) -> list[tuple[str, dict]]:
    """Resolve the execution order once, retaining the source of each stage's settings."""
    stages: list[tuple[str, dict]] = []
    subject = "assessments"
    declared = data.get("assessments", {"append": []})
    if isinstance(declared, dict):
        settings = yamlio.mapping(declared, subject, {"configure", "append"})
        if not settings:
            raise ValueError("assessments: specify configure or append, or an ordered list")
        edits = yamlio.mapping(
            settings.get("configure", {}), "assessments.configure", set(DEFAULT_SCREENING_LAYERS)
        )
        for layer in DEFAULT_SCREENING_LAYERS:
            label = f"assessments.configure.{layer}"
            options = edits.get(layer, {})
            if not isinstance(options, dict) or "layer" in options:
                raise ValueError(f"{label}: supply settings for {layer} without repeating layer")
            stages.append((label, {"layer": layer} | options))
        declared = settings.get("append", [])
        subject = "assessments.append"
    if not isinstance(declared, list):
        raise ValueError(f"{subject} must be an ordered list")
    names = [spec["layer"] for _, spec in stages]
    for index, spec in enumerate(declared):
        label = f"{subject}[{index}]"
        if not isinstance(spec, dict):
            raise ValueError(f"{label} must be a mapping")
        if subject == "assessments.append" and spec.get("layer") in DEFAULT_SCREENING_LAYERS:
            raise ValueError(
                f"{label}.layer: {spec['layer']} is already enabled. "
                f"Edit its settings under assessments.configure.{spec['layer']}."
            )
        layer = checked_layer(spec.get("layer"), names, f"{label}.layer")
        names.append(layer)
        stages.append((label, spec))
    return stages


def _assessments(stages: list[tuple[str, dict]]) -> tuple[list[str], dict, dict[str, str]]:
    names: list[str] = []
    conditions: dict = {}
    locations: dict[str, str] = {}
    for label, entry in stages:
        spec = yamlio.mapping(entry, label, {"layer", "pairs", "single", "thermal"})
        layer = spec["layer"]
        modes = spec.keys() - {"layer"}
        if layer == "collision":
            conditions = _incident_conditions(spec, modes, label)
            mode = next(iter(modes))
            locations = (
                {"collision_pairs": f"{label}.pairs"}
                if mode == "pairs"
                else {key: f"{label}.{mode}.{key}" for key in conditions}
            )
        elif modes:
            raise ValueError(f"{label}: incident conditions belong to the collision assessment")
        names.append(layer)
    return names, conditions, locations


def _incident_conditions(spec: dict, modes: set[str], label: str) -> dict:
    if len(modes) != 1:
        raise ValueError(f"{label}: collision requires exactly one of pairs, single or thermal")
    mode = next(iter(modes))
    if mode == "pairs":
        if not spec[mode]:
            raise ValueError(f"{label}.pairs must identify at least one incident pair")
        return {"collision_pairs": spec[mode]}
    allowed = {"projectile_state", "target_state"}
    if mode == "thermal":
        allowed.update(("distribution_model", "projectile_temperature_K", "target_temperature_K"))
    else:
        allowed.update(
            (
                "collision_energy_eV",
                "collision_energy_frame",
                "target_at_rest",
                "electron_energy_eV",
                "ion_energy_eV",
            )
        )
    fields = yamlio.mapping(spec[mode], f"{label}.{mode}", allowed)
    required = (
        {"distribution_model"}
        if mode == "thermal"
        else {"electron_energy_eV", "ion_energy_eV", "collision_energy_eV"}
    )
    supplied = {name for name in required if fields.get(name) is not None}
    if len(supplied) != 1:
        raise ValueError(f"{label}.{mode} requires exactly one incident energy or distribution")
    if supplied <= {"electron_energy_eV", "ion_energy_eV"} and fields.get(
        "collision_energy_frame"
    ) not in (None, "lab"):
        raise ValueError(f"{label}.{mode}: projectile energies are laboratory-frame inputs")
    return dict(fields)


def analysis_configuration(case: Case) -> dict:
    """Write the public analysis configuration for a Python Case.

    Collision conditions in this format are owned by the optional collision
    assessment. A caller requesting numerical point data alone can instead
    supply those conditions on its individual quantity request.
    """
    physical = case.document()
    conditions = physical.pop("conditions")
    limits = physical.pop("limits")
    screening = physical.pop("screening", {})
    layers = screening.pop("layers", list(DEFAULT_SCREENING_LAYERS))
    selection = physical.pop("data_selection", {})
    if any(
        policy.judge_by is not None
        for group in (
            case.data_selection.quantities.values(),
            *(policies.values() for policies in case.data_selection.targets.values()),
            (policy for _, policy in case.data_selection.requests),
        )
        for policy in group
    ):
        raise ValueError(
            "use the original workflow configuration to reproduce assessment methods; "
            "the physical case records scientific selection but not the producer inputs"
        )
    for key in ("surfaces", "supplies", "structures"):
        if not physical[key]:
            del physical[key]
    if "reactions" in physical:
        physical["explicit_reactions"] = physical.pop("reactions")
    environment = {
        key: conditions.pop(key) for key in sorted(ENVIRONMENT_FIELDS & conditions.keys())
    }
    if environment:
        physical["environment"] = environment
    thermal = {
        key.removeprefix("thermochemistry_"): conditions.pop(key)
        for key in tuple(conditions)
        if key.startswith("thermochemistry_")
    }
    if thermal:
        physical["thermochemical_reference"] = thermal
    stages = [{"layer": name} for name in layers]
    _write_collision(stages, conditions)
    result = {
        "case": physical,
        "exploration": {**screening, "limits": limits},
        "assessments": stages,
    }
    if selection:
        result["data"] = {"selection": selection}
    return result


def _write_collision(stages: list[dict], conditions: dict) -> None:
    collision = next((stage for stage in stages if stage["layer"] == "collision"), None)
    if conditions:
        if collision is None:
            raise ValueError(
                "select the collision assessment to write case-wide incident conditions"
            )
        if "collision_pairs" in conditions:
            if len(conditions) != 1:
                raise ValueError(
                    "collision pairs cannot be combined with single or thermal incident conditions"
                )
            collision["pairs"] = conditions["collision_pairs"]
        elif "distribution_model" in conditions:
            collision["thermal"] = conditions
        else:
            collision["single"] = conditions
        _incident_conditions(collision, collision.keys() - {"layer"}, "collision")
    elif collision is not None:
        raise ValueError("collision assessment requires explicit incident conditions")
