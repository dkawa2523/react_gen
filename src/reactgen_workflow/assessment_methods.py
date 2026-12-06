"""Quantity-specific assessment methods and the source policy they select."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

from reactgen import yamlio
from reactgen.case import Case
from reactgen.case_input import quantity_target
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.records import source_selection_identity
from reactgen.selection import DataSelection, QuantitySelection, validate_request
from reactgen.structure import physical_state_id
from reactgen_workflow.calculation_settings import merge_calculation_inputs


@dataclass(frozen=True)
class AssessmentMethod:
    """Which physical quantity a stage investigates, and how it will be judged."""

    layer: str
    quantity: str
    target: str | None
    related_state: str | None
    judge_by: str
    reference_enabled: bool
    reference_provider: str | None
    calculation_provider: str | None
    reference_providers: tuple[str, ...] | None

    def matches(self, request: DataRequest, aliases: Mapping[str, str] | None = None) -> bool:
        """Match a stage's consumed quantity, including an eligible native definition.

        The stage may cite atomic IE or an adiabatic molecular IE for the same
        charge pair. Its owner checks the scientific applicability of that
        source. A paired method computes and judges the requested baseline pair.
        """
        if self.quantity != request.quantity or (
            self.quantity == "state_energy_difference_eV"
            and request.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
        ):
            return False
        aliases = aliases or {}
        for specified, actual in (
            (self.target, request.target),
            (self.related_state, request.related_state),
        ):
            if specified is not None:
                resolved = aliases.get(specified, specified)
                if actual is None or physical_state_id(resolved) != physical_state_id(
                    _normalized_target(actual)
                ):
                    return False
        return True


def split_assessment_methods(
    stages: list[tuple[str, dict]],
) -> tuple[list[tuple[str, dict]], list[tuple[str, str, dict]]]:
    """Separate workflow operations from the physical settings used by both entry points."""
    physical = []
    entries: list[tuple[str, str, dict]] = []
    for where_stage, stage in stages:
        if "methods" not in stage:
            physical.append((where_stage, stage))
            continue
        layer = stage["layer"]
        label = f"{where_stage}.methods"
        if layer not in _METHOD_OPERATIONS:
            raise ValueError(f"{label} applies to thermochemistry or energy")
        rules = stage["methods"]
        if not isinstance(rules, list) or not rules:
            raise ValueError(f"{label} must be a nonempty list of quantity rules")
        for num, rule in enumerate(rules):
            where = f"{label}[{num}]"
            fields = yamlio.mapping(
                rule,
                where,
                {"quantity", "target", "related_state", "reference", "calculation", "judge_by"},
            )
            quantities = fields.get("quantity")
            if not isinstance(quantities, list):
                quantities = [quantities]
            names = [_text(q, f"{where}.quantity") for q in quantities]
            if not names or len(names) != len(set(names)):
                raise ValueError(f"{where}.quantity must name distinct quantities")
            entries.extend((where, layer, fields | {"quantity": name}) for name in names)
        physical.append(
            (where_stage, {name: item for name, item in stage.items() if name != "methods"})
        )
    return physical, entries


_METHOD_OPERATIONS = {
    "thermochemistry": {
        "delta_h_standard_eV": {"thermal"},
        "delta_g_eV": {"thermal"},
        "enthalpy_formation_eV": {"endpoints"},
    },
    "energy": {
        "state_energy_difference_eV": {"endpoints"},
        "ionization_energy_eV": {"endpoints"},
        "electron_affinity_eV": {"endpoints"},
        "excitation_energy_eV": {"electronic", "levels"},
    },
}


def effective_method_entries(
    entries: list[tuple[str, str, dict]],
    case: Case,
    bind_inputs: Callable[[str, object], dict],
) -> list[tuple[str, str, dict]]:
    """Resolve more-specific choices before compiling either the proof or its operation."""
    declarations: dict[tuple, tuple[str, dict]] = {}
    for label, layer, row in entries:
        try:
            if row["quantity"] not in _METHOD_OPERATIONS[layer]:
                raise ValueError(f"{layer} methods support {', '.join(_METHOD_OPERATIONS[layer])}")
            target = quantity_target(row["target"], case) if "target" in row else None
            related = _related_state(row, target)
        except ValueError as exc:
            raise ValueError(f"{label}: {exc}") from exc
        key = (layer, row["quantity"], target, related)
        if key in declarations:
            raise ValueError(f"{label}: overlapping method rules for the same target and quantity")
        scope = {
            name: value
            for name, value in (("target", target), ("related_state", related))
            if value is not None
        }
        declarations[key] = (label, row | scope)
    resolved: dict[tuple, dict] = {}
    for key in sorted(declarations, key=lambda item: (item[2] is not None, item[3] is not None)):
        layer, quantity, target, related = key
        parent = resolved.get((layer, quantity, None, None), {})
        if related:
            parent = resolved.get((layer, quantity, target, None), parent)
        label, row = declarations[key]
        try:
            resolved[key] = _inherit_method(layer, parent, row, bind_inputs)
        except ValueError as exc:
            raise ValueError(f"{label}: {exc}") from exc
    return [(label, key[0], resolved[key]) for key, (label, _) in declarations.items()]


def _inherit_method(
    layer: str, parent: dict, row: dict, bind_inputs: Callable[[str, object], dict]
) -> dict:
    result = parent | row
    for route in ("reference", "calculation"):
        if route in row and row[route] is None:
            if route not in parent:
                raise ValueError(f"{route} can only disable an inherited method")
            del result[route]
    if "calculation" not in result or "calculation" not in row:
        return result
    settings = yamlio.mapping(
        row["calculation"], "calculation", {"operation", "inputs", "resources"}
    )
    base = parent.get("calculation", {})
    op = _text(settings.get("operation", base.get("operation")), "calculation.operation")
    if op not in _METHOD_OPERATIONS[layer][row["quantity"]]:
        raise ValueError(f"calculation.operation {op!r} does not produce {row['quantity']}")
    inherited = base if op == base.get("operation") else {}
    result["calculation"] = {
        "operation": op,
        "inputs": merge_calculation_inputs(
            inherited.get("inputs", {}), bind_inputs(op, settings.get("inputs", {}))
        ),
        "resources": inherited.get("resources", {})
        | yamlio.mapping(
            settings.get("resources", {}), "resources", {"threads", "memory", "timeout_s"}
        ),
    }
    return result


def _related_state(row: dict, target: str | None) -> str | None:
    if "related_state" not in row:
        return None
    state = parse_state_id(_text(row["related_state"], "related_state"))
    if (
        target is None
        or state is None
        or row.get("quantity")
        not in {"ionization_energy_eV", "electron_affinity_eV", "excitation_energy_eV"}
    ):
        raise ValueError(
            "related_state requires a target state and a charge or excitation quantity"
        )
    return state.id


def method_spec(
    layer: str, row: dict, index: int, sources: Mapping[str, str]
) -> tuple[AssessmentMethod, dict]:
    quantity = row["quantity"]
    target = row.get("target")
    related = row.get("related_state")
    if target is not None:
        validate_request(DataRequest(target, quantity, related))
    acquisition, origins = (
        _reference_settings(row["reference"], sources) if "reference" in row else (None, None)
    )
    calculation = row.get("calculation", {})
    # The manifest holds the layer and quantity. Keep the job directory short enough
    # for copied parent reports and their full content hashes on Windows.
    prefix = f"method_{index + 1}"
    return (
        AssessmentMethod(
            layer,
            quantity,
            target,
            related,
            _judge_by(row),
            "reference" in row,
            acquisition,
            prefix + "_calc" if calculation else None,
            origins,
        ),
        calculation,
    )


def _reference_settings(
    value: object, sources: Mapping[str, str]
) -> tuple[str | None, tuple[str, ...] | None]:
    fields = yamlio.mapping(value, "reference", {"acquire", "local", "providers"})
    if set(fields) == {"acquire"}:
        name = _text(fields["acquire"], "reference.acquire")
        if name not in sources:
            raise ValueError(
                f"reference.acquire: {name!r} must name an enabled acquisition in data.operations"
            )
        from acquire.sources import record_provider

        return name, (record_provider(sources[name]),)
    if fields.get("local") is not True or set(fields) - {"local", "providers"}:
        raise ValueError(
            "reference: use local: true with optional providers, or acquire: OPERATION_ID"
        )
    if "providers" not in fields:
        return None, None
    names = fields["providers"]
    if not isinstance(names, list) or not names:
        raise ValueError("reference.providers must list one or more scientific data providers")
    origins = []
    for name in names:
        provider = _text(name, "reference.providers entry").strip()
        canonical, _ = source_selection_identity(provider, None)
        origins.append(canonical or provider)
    if len(set(origins)) != len(origins):
        raise ValueError("reference.providers must name distinct scientific data providers")
    return None, tuple(origins)


def _judge_by(row: dict) -> str:
    routes = {route for route in ("reference", "calculation") if route in row}
    if not routes:
        raise ValueError("specify reference, calculation, or both")
    default = "either" if len(routes) == 2 else next(iter(routes))
    judge_by = row.get("judge_by", default)
    allowed = routes | {default}
    if not isinstance(judge_by, str) or judge_by not in allowed:
        raise ValueError(f"judge_by must name a configured method ({', '.join(sorted(allowed))})")
    return judge_by


def validate_method_source(source_name: str | None, inputs: dict, method: AssessmentMethod) -> None:
    from acquire.sources import capabilities, supports
    from acquire.targets import input_target

    source = _text(source_name, "acquisition source")
    capability = capabilities(source)
    if capability is None or method.quantity not in capability.quantities:
        raise ValueError(
            f"{source} does not supply {method.quantity}; "
            "use qualified local records or an applicable source"
        )
    if method.target and not supports(
        source, DataRequest(method.target, method.quantity, method.related_state), inputs
    ):
        raise ValueError(f"{source} does not supply {method.quantity} for {method.target}")
    if (
        method.target
        and "species" in inputs
        and physical_state_id(method.target)
        not in {physical_state_id(input_target(entry)) for entry in inputs["species"]}
    ):
        raise ValueError(
            f"data.operations.{method.reference_provider}.inputs.species "
            f"must include {method.target}"
        )


def winning_method(
    methods: Sequence[AssessmentMethod],
    request: DataRequest,
    aliases: Mapping[str, str] | None = None,
) -> AssessmentMethod | None:
    matches = [method for method in methods if method.matches(request, aliases)]
    if not matches:
        return None
    best = max((m.target is not None, m.related_state is not None) for m in matches)
    winners = [m for m in matches if (m.target is not None, m.related_state is not None) == best]
    if len(winners) != 1:
        raise ValueError(
            f"assessment method rules identify the same quantity: {request.document()}"
        )
    return winners[0]


def method_selection(
    selection: DataSelection, methods: tuple[AssessmentMethod, ...]
) -> DataSelection:
    general = dict(selection.quantities)
    targets = {target: dict(values) for target, values in selection.targets.items()}
    requests = list(selection.requests)
    for rule in methods:
        q = rule.quantity
        policy = QuantitySelection(
            judge_by=rule.judge_by,
            enabled_methods=tuple(
                name
                for name, enabled in (
                    ("reference", rule.reference_enabled),
                    ("calculation", rule.calculation_provider),
                )
                if enabled
            ),
            calculation_records=() if rule.calculation_provider else None,
            reference_providers=rule.reference_providers,
        )
        if rule.target is not None and rule.related_state is not None:
            requests.append((DataRequest(rule.target, q, rule.related_state), policy))
        else:
            scoped = general if rule.target is None else targets.setdefault(rule.target, {})
            scoped[q] = scoped[q].combined_with(policy) if q in scoped else policy
    return DataSelection(general, targets, tuple(requests))


def _normalized_target(target: str) -> str:
    state = parse_state_id(target)
    return state.id if state is not None else target


def _text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value


def declared_selection(selection: DataSelection) -> DataSelection:
    """Only separately declared source policies belong to the public data.selection field."""
    targets = {
        target: {q: source for q, p in policies.items() if (source := p.source_policy) is not None}
        for target, policies in selection.targets.items()
    }
    return DataSelection(
        {
            q: source
            for q, p in selection.quantities.items()
            if (source := p.source_policy) is not None
        },
        {target: policies for target, policies in targets.items() if policies},
        tuple(
            (req, source)
            for req, policy in selection.requests
            if (source := policy.source_policy) is not None
        ),
    )
