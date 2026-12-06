"""Shared physical state inputs and operation defaults for configured calculations."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

from reactgen import yamlio


def merge_calculation_inputs(base: dict, override: dict) -> dict:
    """Override whole scientific fields; method and basis are individually selectable."""
    result = base | override
    for name in ("model", "electronic_model"):
        if isinstance(base.get(name), dict) and isinstance(override.get(name), dict):
            result[name] = base[name] | override[name]
    return result


@dataclass(frozen=True)
class SharedCalculations:
    states: dict = field(default_factory=dict)
    operations: dict = field(default_factory=dict)

    @classmethod
    def read(
        cls,
        value: object,
        read_document: Callable[[object], object],
        bind_inputs: Callable[[str, object], dict],
    ) -> SharedCalculations:
        if value == {}:
            return cls()
        from reactgen_compute import operations, prepare, resolver, thermal_jobs

        fields = yamlio.mapping(value, "calculations", {"states", *operations.PRODUCERS})
        if "states" in fields:
            states = prepare.declared_states({"states": read_document(fields["states"])})
            if not states:
                raise ValueError("calculations.states must declare at least one physical state")
            thermal_jobs.validate_inputs({"states": states})
        else:
            states = {}
        defaults = {}
        for name, values in fields.items():
            if name == "states":
                continue
            row = yamlio.mapping(values, f"calculations.{name}", {"inputs", "resources"})
            inputs = bind_inputs(name, row.get("inputs", {}))
            resources = yamlio.mapping(
                row.get("resources", {}), "resources", {"threads", "memory", "timeout_s"}
            )
            if not (inputs or resources) or "states" in inputs:
                raise ValueError(
                    f"calculations.{name}: specify operation settings; "
                    "declare states in calculations.states"
                )
            resolver.validate_settings(name, inputs, resources)
            defaults[name] = ({"inputs": inputs} if inputs else {}) | (
                {"resources": resources} if resources else {}
            )
        return cls(states, defaults)

    def check_usage(self, active: set[str]) -> None:
        if unused := self.operations.keys() - active:
            raise ValueError("calculations: no enabled operation uses " + ", ".join(sorted(unused)))
        if self.states and not active.intersection(
            {"thermal", "endpoints", "barrier", "electronic"}
        ):
            raise ValueError("calculations.states: no enabled calculation consumes state inputs")

    def apply(self, operation: str, inputs: dict, resources: dict) -> tuple[dict, dict]:
        defaults = self.operations.get(operation, {})
        inputs = merge_calculation_inputs(defaults.get("inputs", {}), inputs)
        if self.states:
            from reactgen_compute.resolver import bind_shared_states

            inputs = bind_shared_states(operation, inputs, self.states)
        return inputs, defaults.get("resources", {}) | resources

    def document(self) -> dict:
        return ({"states": self.states} if self.states else {}) | self.operations
