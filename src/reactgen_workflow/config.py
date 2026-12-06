"""Scientific requirements and ordered data providers, without an execution graph."""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from pathlib import Path

from reactgen import yamlio
from reactgen.case import Case
from reactgen.case_input import (
    analysis_configuration,
    assessment_stages,
    parse_analysis_case,
    quantity_target,
)
from reactgen.data_requests import (
    DataRequest,
    condition_fields,
    normalize_request,
)
from reactgen.propositions import JUDGMENT_QUANTITIES, judgment_propositions
from reactgen.reaction_selection import (
    VERDICTS,
    EquationSelector,
    delivery_selection,
    reaction_scope_fields,
    validate_verdict_selection,
)
from reactgen.selection import REACTION_QUANTITIES, STATE_QUANTITIES, validate_request
from reactgen_workflow.assessment_methods import (
    AssessmentMethod,
    declared_selection,
    effective_method_entries,
    method_selection,
    method_spec,
    split_assessment_methods,
    validate_method_source,
)
from reactgen_workflow.calculation_settings import SharedCalculations


@dataclass(frozen=True)
class ReactionQuantity:
    quantity: str
    family: str | None = None
    process: str | None = None

    def document(self) -> dict[str, str]:
        fields = {"quantity": self.quantity}
        if self.family is not None:
            fields["family"] = self.family
        if self.process is not None:
            fields["process"] = self.process
        return fields


@dataclass(frozen=True)
class Requirements:
    states: tuple[str, ...]
    reactions: tuple[ReactionQuantity, ...]
    targets: dict[str, DataRequest]
    equations: dict[str, EquationSelector]

    def named_target(self, name: str) -> dict:
        request = self.targets[name].document()
        if name in self.equations:
            request.update(self.equations[name].options())
        return request


@dataclass(frozen=True)
class Provider:
    id: str
    operation: str
    enabled: bool
    when: str
    source: str | None
    inputs: dict
    resources: dict
    scopes: tuple[str, ...]
    method: AssessmentMethod | None = None


@dataclass(frozen=True)
class Config:
    path: Path
    raw: bytes
    input_files: dict[Path, bytes]
    case: Case
    evidence: tuple[Path, ...]
    requirements: Requirements
    providers: tuple[Provider, ...]
    persist: Path | None
    output: Path
    selection: dict
    views: tuple[dict, ...]
    methods: tuple[AssessmentMethod, ...] = ()
    calculations: SharedCalculations = field(default_factory=SharedCalculations)

    def analysis_settings(self) -> dict:
        """Return the public stage configuration with its actual input and model choices."""
        physical_case = (
            replace(self.case, data_selection=declared_selection(self.case.data_selection))
            if self.methods
            else self.case
        )
        settings = analysis_configuration(physical_case)
        methods_by_stage: dict[str, list[dict]] = {}
        route_providers = {op.id: op for op in self.providers if op.method is not None}
        for method in self.methods:
            rule: dict = {"quantity": method.quantity, "judge_by": method.judge_by}
            if method.target:
                rule["target"] = method.target
            if method.related_state:
                rule["related_state"] = method.related_state
            if method.reference_enabled and method.reference_provider is None:
                rule["reference"] = {"local": True}
                if method.reference_providers is not None:
                    rule["reference"]["providers"] = list(method.reference_providers)
            if method.reference_provider:
                rule["reference"] = {"acquire": method.reference_provider}
            if method.calculation_provider:
                op = route_providers[method.calculation_provider]
                rule["calculation"] = {
                    "operation": op.operation.removeprefix("compute."),
                    **({"inputs": shown} if (shown := self.display_inputs(op)) else {}),
                    **({"resources": op.resources} if op.resources else {}),
                }
            methods_by_stage.setdefault(method.layer, []).append(rule)
        for stage in settings["assessments"]:
            if stage["layer"] in methods_by_stage:
                stage["methods"] = methods_by_stage[stage["layer"]]
        return settings

    def display_inputs(self, provider: Provider) -> dict:
        if self.calculations.states and provider.operation.startswith("compute."):
            return {name: value for name, value in provider.inputs.items() if name != "states"}
        return provider.inputs

    def operation_plan(self) -> list[dict]:
        """Show configured input routes and their triggers without reading evidence."""
        declared = [p for p in self.providers if p.method is None]
        catalog = {}
        if any(p.source for p in declared):
            from acquire.sources import DEFAULT_CATALOG, source_catalog

            catalog = {
                r["source_id"]: r
                for r in source_catalog(DEFAULT_CATALOG)["sources"]
                if r.get("access")
            }
        plan = []
        for p in declared:
            row: dict = {"id": p.id, "operation": p.operation, "enabled": p.enabled}
            if p.source:
                origin = catalog[p.source]
                route = origin["access"]
                if p.enabled and route == "saved_html_or_explicit_public_query":
                    route = "saved_html" if "page" in p.inputs else "explicit_public_query"
                row.update(source=p.source, access=route)
                if "record_provider" in origin:
                    row["record_provider"] = origin["record_provider"]
            if p.scopes:
                row.update({"for": list(p.scopes), "when": p.when})
            methods = [
                {"layer": rule.layer, "quantity": rule.quantity}
                | ({"target": rule.target} if rule.target else {})
                | ({"related_state": rule.related_state} if rule.related_state else {})
                for rule in self.methods
                if rule.reference_provider == p.id
            ]
            if methods:
                row["always_for_methods"] = methods
            if inputs := self.display_inputs(p):
                row["inputs"] = inputs
            if p.resources:
                row["resources"] = p.resources
            plan.append(row)
        return plan

    def source_inventory(self) -> dict:
        """Inspect declared scientific origins in the actual initial evidence, offline."""
        from reactgen.evidence import EvidenceCatalog
        from reactgen.records import source_selection_identity

        origins = EvidenceCatalog.load_paths(self.evidence).provider_origins()
        available = {source_selection_identity(p, c)[0] or p for p, c in origins}
        selection = declared_selection(self.case.data_selection)
        policies = (
            *selection.quantities.values(),
            *(p for scoped in selection.targets.values() for p in scoped.values()),
            *(p for _, p in selection.requests),
        )
        missing = {name for policy in policies for name in policy.unobserved_providers(origins)} | {
            name
            for method in self.methods
            if not method.reference_provider
            for name in (method.reference_providers or ())
            if name not in available
        }
        return {
            "initial_providers": sorted(available),
            "unobserved_provider_filters": sorted(missing),
        }

    @classmethod
    def load(cls, path: Path, *, out: Path | None = None) -> Config:
        path = path.resolve()
        raw, data, sources = _read_configuration(path)
        files: dict[Path, bytes] = {}
        calculations = SharedCalculations.read(
            data.get("calculations", {}),
            lambda value: _document(value, path.parent, files),
            lambda op, value: _inputs(value, path.parent, files, "compute." + op, None),
        )
        case, evidence, entries = _physical_inputs(path, data, sources, files, configured_run=True)
        delivery = dict(
            yamlio.mapping(
                data.get("delivery", {}),
                "delivery",
                {"quantities", "family", "process", "level_resolution", "verdicts"},
            )
        )
        requirements = _requirements(delivery.pop("quantities", {}), case)
        providers = _providers(
            sources.get("operations", []), path.parent, files, case, calculations
        )
        methods, operations = _method_operations(
            entries, case, path.parent, files, calculations, providers
        )
        assigned = {method.reference_provider for method in methods}
        for provider in providers:
            if not provider.scopes and provider.id not in assigned:
                raise ValueError(
                    f"data.operations.{provider.id}: specify for or use this acquisition "
                    "in methods.reference.acquire"
                )
        calculations.check_usage(
            {
                p.operation.removeprefix("compute.")
                for p in (*providers, *operations)
                if p.enabled and p.operation.startswith("compute.")
            }
        )
        if methods:
            _check_operation_ids(providers, operations)
            case = replace(case, data_selection=method_selection(case.data_selection, methods))
        persist = sources.get("persist")
        registry = (
            (path.parent / _text(persist, "persist")).resolve() if persist is not None else None
        )
        output = yamlio.mapping(data.get("output", {}), "output", {"directory", "views"})
        directory = path.parent / _text(output.get("directory", "result"), "output.directory")
        config = cls(
            path,
            raw,
            files,
            case,
            evidence,
            requirements,
            providers + operations,
            registry,
            (out if out is not None else directory).resolve(),
            _selection(delivery),
            _views(output.get("views", []), case),
            methods,
            calculations,
        )
        if not config.case.independent_only and (
            missing := {"state", "energy"} - set(case.screening.layers)
        ):
            raise ValueError(
                "assessments: basic reaction delivery requires assessment(s): "
                + ", ".join(sorted(missing))
                + ". Use assessments.append to extend the default layers."
            )
        if config.selection.get("verdicts"):
            try:
                selected = delivery_selection(
                    config.selection, independent_only=config.case.independent_only
                )
                validate_verdict_selection(case.document(), selected["verdicts"])
            except ValueError as error:
                raise ValueError(f"delivery.verdicts: {error}") from error
        return config


def _read_configuration(path: Path) -> tuple[bytes, dict, dict]:
    raw = path.read_bytes()
    data = yamlio.mapping(
        yamlio.load(raw),
        "config",
        {"case", "exploration", "assessments", "calculations", "data", "delivery", "output"},
    )
    sources = yamlio.mapping(
        data.get("data", {}), "data", {"initial", "operations", "selection", "persist"}
    )
    return raw, data, sources


def _physical_inputs(
    path: Path, data: dict, sources: dict, files: dict[Path, bytes], *, configured_run: bool = False
) -> tuple[Case, tuple[Path, ...], list[tuple[str, str, dict]]]:
    physical = _document(data.get("case", {}), path.parent, files)
    exploration = data.get("exploration", {})
    stages = data
    # A named quantity request can start from its subject alone. A run with
    # actual supplies or an explicit candidate still follows normal exploration.
    if (
        configured_run
        and isinstance(physical, dict)
        and not any(physical.get(key) for key in ("gases", "supplies", "explicit_reactions"))
    ):
        delivery = data.get("delivery")
        requested = delivery.get("quantities") if isinstance(delivery, dict) else None
        if isinstance(requested, dict) and requested.get("targets"):
            if isinstance(exploration, dict) and not {"families", "processes"}.intersection(
                exploration
            ):
                exploration = exploration | {"families": []}
            if "assessments" not in data:
                stages = data | {"assessments": []}
    physical_stages, methods = split_assessment_methods(assessment_stages(stages))
    case = parse_analysis_case(
        physical,
        exploration,
        physical_stages,
        sources.get("selection", {}),
    )
    if declared_selection(case.data_selection) != case.data_selection:
        raise ValueError(
            "data.selection: declare judgment methods under assessments; "
            "calculation record references are bound by the run"
        )
    evidence = tuple(
        (path.parent / name).resolve()
        for name in _strings(sources.get("initial", []), "data.initial")
    )
    for source in evidence:
        if not source.exists():
            raise ValueError(f"data.initial: path does not exist: {source}")
    return case, evidence, methods


def load_analysis_inputs(path: Path) -> tuple[Case, tuple[Path, ...]]:
    """Read only the physical analysis and local evidence for direct analysis."""
    path = path.resolve()
    _, data, sources = _read_configuration(path)
    if data.get("calculations", {}) != {}:
        raise ValueError("calculations: use run --config for configured calculations")
    if sources.get("operations", []) != []:
        raise ValueError(
            "data.operations: use run --config for configured acquisition or calculation"
        )
    case, evidence, entries = _physical_inputs(path, data, sources, {})
    if not entries:
        return case, evidence
    for label, _, rule in entries:
        ref = rule.get("reference")
        if "calculation" in rule or (isinstance(ref, dict) and "acquire" in ref):
            raise ValueError(f"{label}: use run --config for configured acquisition or calculation")
    methods, _ = _method_operations(entries, case, path.parent, {}, SharedCalculations(), ())
    return replace(case, data_selection=method_selection(case.data_selection, methods)), evidence


def _text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value


def _strings(value: object, name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise ValueError(f"{name} must be a list")
    return tuple(dict.fromkeys(_text(item, f"{name}[{i}]") for i, item in enumerate(value)))


def _quantities(value: object, name: str, supported: frozenset[str]) -> tuple[str, ...]:
    quantities = _strings(value, name)
    if unknown := set(quantities) - supported:
        raise ValueError(f"{name}: unsupported quantities: {', '.join(sorted(unknown))}")
    return quantities


def _reaction_quantities(value: object) -> tuple[ReactionQuantity, ...]:
    label = "delivery.quantities.per_reaction"
    if not isinstance(value, list):
        raise ValueError(f"{label} must be a list")
    rules = []
    for index, item in enumerate(value):
        location = f"{label}[{index}]"
        rule = ReactionQuantity(item) if isinstance(item, str) else _scoped_quantity(item, location)
        if rule.quantity not in REACTION_QUANTITIES:
            for group, quantity in JUDGMENT_QUANTITIES.items():
                if rule.quantity in judgment_propositions(group):
                    raise ValueError(
                        f"{location}: {rule.quantity!r} is a reaction proposition for "
                        f"delivery.verdicts. Request {quantity!r} here for its value."
                    )
            raise ValueError(
                f"{location}: unsupported reaction quantity {rule.quantity!r}. "
                "Use delivery.verdicts for reaction propositions."
            )
        rules.append(rule)
    return tuple(dict.fromkeys(rules))


def _scoped_quantity(item: object, location: str) -> ReactionQuantity:
    fields = yamlio.mapping(item, location, {"quantity", "family", "process"})
    quantity = _text(fields.get("quantity"), f"{location}.quantity")
    if not {"family", "process"}.intersection(fields):
        raise ValueError(
            f"{location} needs a family or process; use a quantity name for all reactions"
        )
    scope = reaction_scope_fields(fields, location)
    return ReactionQuantity(quantity, scope.get("family"), scope.get("process"))


def _requirements(value: object, case: Case) -> Requirements:
    data = yamlio.mapping(value, "delivery.quantities", {"per_state", "per_reaction", "targets"})
    targets = data.get("targets", {})
    if not isinstance(targets, dict):
        raise ValueError("delivery.quantities.targets must be a mapping")
    requests = {}
    equations = {}
    for name, row in targets.items():
        _text(name, "delivery.quantities.targets key")
        label = f"delivery.quantities.targets.{name}"
        item = yamlio.mapping(
            row,
            label,
            {
                "target",
                "quantity",
                "definition",
                "related_state",
                "reference",
                "conditions",
                "family",
                "process",
                "roles",
            },
        )
        try:
            target = _text(item.get("target"), "target")
            if "->" in target:
                scope = reaction_scope_fields(item, label)
                equations[name] = EquationSelector.from_scope(target, item | scope, label)
            else:
                if {"family", "process", "roles"}.intersection(item):
                    raise ValueError("family, process and roles qualify a reaction equation")
                target = quantity_target(target, case)
            request = DataRequest(
                target,
                _text(item.get("quantity"), "quantity"),
                item.get("related_state"),
                item.get("definition"),
                conditions=item.get("conditions", {}),
                reference=item.get("reference", {}),
            )
            validate_request(request, subject="reaction" if name in equations else None)
            request = normalize_request(request)
        except ValueError as error:
            raise ValueError(f"{label}: {error}") from error
        if fields := set(request.conditions) - condition_fields(request.quantity):
            raise ValueError(
                f"{label}.conditions: {request.quantity} "
                "does not consume the requested conditions: " + ", ".join(sorted(fields))
            )
        requests[name] = request
    return Requirements(
        _quantities(data.get("per_state", []), "delivery.quantities.per_state", STATE_QUANTITIES),
        _reaction_quantities(data.get("per_reaction", [])),
        requests,
        equations,
    )


def _method_operations(
    entries: list[tuple[str, str, dict]],
    case: Case,
    base: Path,
    files: dict[Path, bytes],
    calculations: SharedCalculations,
    declared: tuple[Provider, ...],
) -> tuple[tuple[AssessmentMethod, ...], tuple[Provider, ...]]:
    methods: list[AssessmentMethod] = []
    providers: list[Provider] = []
    acquisitions = {p.id: p for p in declared if p.enabled and p.source is not None}
    sources = {p.id: p.source for p in acquisitions.values() if p.source is not None}
    rows = effective_method_entries(
        entries, case, lambda op, value: _inputs(value, base, files, "compute." + op, None)
    )
    for index, (label, layer, row) in enumerate(rows):
        try:
            method, calculation = method_spec(layer, row, index, sources)
            methods.append(method)
            if method.reference_provider:
                p = acquisitions[method.reference_provider]
                validate_method_source(p.source, p.inputs, method)
            if method.calculation_provider:
                operation = "compute." + calculation["operation"]
                p = _provider(
                    calculation | {"when": "always"},
                    method.calculation_provider,
                    operation,
                    base,
                    files,
                    (layer,),
                    calculations,
                )
                providers.append(replace(p, method=method))
        except ValueError as exc:
            raise ValueError(f"{label}: {exc}") from exc
    return tuple(methods), tuple(providers)


def _check_operation_ids(declared: tuple[Provider, ...], methods: tuple[Provider, ...]) -> None:
    duplicates = {provider.id for provider in declared} & {provider.id for provider in methods}
    if duplicates:
        raise ValueError(
            "data.operations IDs conflict with configured assessment operations: "
            + ", ".join(sorted(duplicates))
        )


def _document(value: object, base: Path, files: dict[Path, bytes]) -> object:
    if isinstance(value, str):
        path = (base / value).resolve()
        if path not in files:
            files[path] = path.read_bytes()
        return yamlio.load(files[path])
    return value


def _providers(
    value: object,
    base: Path,
    files: dict[Path, bytes],
    case: Case,
    calculations: SharedCalculations,
) -> tuple[Provider, ...]:
    if not isinstance(value, list):
        raise ValueError("data.operations must be a list in resolution order")
    result: list[Provider] = []
    names = set()
    for index, row in enumerate(value):
        label = f"data.operations[{index}]"
        data = yamlio.mapping(
            row,
            label,
            {"id", "for", "operation", "enabled", "when", "source", "inputs", "resources"},
        )
        name = _text(data.get("id"), f"{label}.id")
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]*", name) or name in names:
            raise ValueError(f"{label}.id must be unique and contain letters, numbers, _ or -")
        names.add(name)
        operation = _text(data.get("operation"), f"{label}.operation")
        if operation != "acquire":
            from reactgen_compute.operations import PRODUCERS

            prefix, _, producer = operation.partition(".")
            if prefix != "compute" or producer not in PRODUCERS:
                raise ValueError(f"{label}.operation: unsupported operation {operation}")
        method_only = operation == "acquire" and "for" not in data
        if method_only and "when" in data:
            raise ValueError(
                f"{label}.when applies to a for scope; a method-linked acquisition "
                "always runs for its matched requests"
            )
        scopes = () if method_only else _strings(data.get("for"), f"{label}.for")
        allowed = {"delivery"} | (
            set(case.screening.layers) & {"state", "energy", "thermochemistry", "collision"}
        )
        if not (scopes or method_only) or set(scopes) - allowed:
            raise ValueError(f"{label}.for must select enabled physical assessments or delivery")
        try:
            provider = _provider(data, name, operation, base, files, scopes, calculations)
        except ValueError as error:
            raise ValueError(f"{label} ({name}): {error}") from error
        _check_duplicate_acquisition(provider, result, label)
        result.append(provider)
    return tuple(result)


def _check_duplicate_acquisition(provider: Provider, previous: list[Provider], label: str) -> None:
    if not provider.enabled or provider.operation != "acquire":
        return
    for other in previous:
        if (
            other.enabled
            and other.operation == "acquire"
            and other.source == provider.source
            and other.inputs == provider.inputs
            and other.when == provider.when
        ):
            raise ValueError(
                f"{label} ({provider.id}): duplicates acquisition {other.id}; "
                "combine the for scopes and refer to the same operation ID in methods"
            )


def _provider(
    data: dict,
    name: str,
    operation: str,
    base: Path,
    files: dict[Path, bytes],
    scopes: tuple[str, ...],
    calculations: SharedCalculations,
) -> Provider:
    enabled, when = data.get("enabled", True), data.get("when", "missing")
    if not isinstance(enabled, bool) or when not in ("missing", "always"):
        raise ValueError("enabled must be boolean and when must be missing or always")
    source = data.get("source")
    if operation == "acquire":
        from acquire.sources import capabilities

        source = _text(source, "source")
        capability = capabilities(source)
        if capability is None:
            raise ValueError(
                f"no executable source adapter: {source}; use an explicit evidence snapshot"
            )
        if enabled and capability.bulk:
            raise ValueError(
                f"{source} is a bulk import; use acquire and add its snapshot to data.initial"
            )
    elif source is not None:
        raise ValueError("source applies only to acquisition")
    inputs = _inputs(data.get("inputs", {}), base, files, operation, source) if enabled else {}
    resources = yamlio.mapping(
        data.get("resources", {}), "resources", {"threads", "memory", "timeout_s"}
    )
    if operation == "acquire" and resources:
        raise ValueError("acquisition does not accept computation resources")
    if enabled and operation.startswith("compute."):
        from reactgen_compute.resolver import validate_settings

        producer = operation.removeprefix("compute.")
        inputs, resources = calculations.apply(producer, inputs, resources)
        validate_settings(producer, inputs, resources)
    return Provider(name, operation, enabled, when, source, inputs, resources, scopes)


def _inputs(
    value: object, base: Path, files: dict[Path, bytes], operation: str, source: str | None
) -> dict:
    if isinstance(value, str):
        path = (base / value).resolve()
        value = _document(value, base, files)
        base = path.parent
    if not isinstance(value, dict):
        raise ValueError("provider inputs must be a mapping or YAML file")
    if {"quantities", "requests"} & value.keys():
        raise ValueError(
            "provider inputs contain calculation targets; "
            "declare the quantity in delivery.quantities"
        )
    if operation == "acquire":
        from acquire.operation import bind_inputs as bind_acquisition_inputs

        if "species" in value:
            from acquire.targets import listed

            value = value | {"species": listed(_document(value["species"], base, files))}
        return bind_acquisition_inputs(source or "", value, base)
    from reactgen_compute.resolver import bind_inputs as bind_calculation_inputs

    return bind_calculation_inputs(operation.removeprefix("compute."), value, base)


def _selection(data: dict) -> dict:
    data.update(reaction_scope_fields(data, "delivery"))
    if "level_resolution" in data:
        _text(data["level_resolution"], "delivery.level_resolution")
    if data.get("level_resolution") not in (None, "group", "resolved"):
        raise ValueError("delivery.level_resolution must be group or resolved")
    verdicts = data.get("verdicts", {})
    if not isinstance(verdicts, dict):
        raise ValueError("delivery.verdicts must be a mapping")
    for name, verdict in verdicts.items():
        _text(name, "delivery.verdicts key")
        if verdict not in VERDICTS:
            raise ValueError(f"delivery.verdicts.{name}: expected one of {', '.join(VERDICTS)}")
    return data


def _views(value: object, case: Case) -> tuple[dict, ...]:
    if not isinstance(value, list):
        raise ValueError("output.views must be a list")
    from reactgen.view_request import view_request

    result = []
    for index, row in enumerate(value):
        label = f"output.views[{index}]"
        if not isinstance(row, dict) or not isinstance(row.get("kind"), str):
            raise ValueError(f"{label}.kind must identify a view")
        kind = row["kind"]
        options = {k: v for k, v in row.items() if k != "kind"}
        try:
            options = view_request(kind, options, case.document(), has_delivery=True)
        except ValueError as error:
            raise ValueError(f"{label}: {error}") from error
        request = {"kind": kind, **options}
        if request not in result:
            result.append(request)
    return tuple(result)
