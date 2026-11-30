"""Scientific requirements and ordered data providers, without an execution graph."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from reactgen import yamlio
from reactgen.case import Case
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.quantities import REACTION_QUANTITIES, STATE_QUANTITIES, validate_request
from reactgen.reaction_selection import VERDICTS, selection_family, selection_process
from reactgen_compute.operations import OPERATIONS as COMPUTE_OPERATIONS

OPERATIONS = frozenset({"acquire", *(f"compute.{name}" for name in COMPUTE_OPERATIONS)})


@dataclass(frozen=True)
class Requirements:
    states: tuple[str, ...]
    reactions: tuple[str, ...]
    targets: dict[str, DataRequest]


@dataclass(frozen=True)
class Provider:
    id: str
    operation: str
    enabled: bool
    when: str
    source: str | None
    inputs: dict
    resources: dict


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

    @classmethod
    def load(cls, path: Path, *, out: Path | None = None) -> Config:
        path = path.resolve()
        raw = path.read_bytes()
        files: dict[Path, bytes] = {}
        data = yamlio.mapping(
            yamlio.load(raw),
            "config",
            {
                "case",
                "evidence",
                "requirements",
                "providers",
                "persist",
                "output",
            },
        )
        case = Case.from_document(_document(data.get("case"), path.parent, files))
        if "requirements" not in data:
            raise ValueError(
                "declare requirements for states/reactions/targets; "
                "use {} explicitly for a candidate-only set"
            )
        requirements = _requirements(data["requirements"], case)
        evidence = tuple(
            (path.parent / name).resolve()
            for name in _strings(data.get("evidence", []), "evidence")
        )
        providers = _providers(data.get("providers", []), path.parent, files)
        persist = data.get("persist")
        registry = (
            (path.parent / _text(persist, "persist")).resolve() if persist is not None else None
        )
        output = yamlio.mapping(
            data.get("output", {}), "output", {"directory", "selection", "views"}
        )
        directory = (
            out.resolve()
            if out
            else (
                path.parent / _text(output.get("directory", "result"), "output.directory")
            ).resolve()
        )
        return cls(
            path,
            raw,
            files,
            case,
            evidence,
            requirements,
            providers,
            registry,
            directory,
            _selection(output.get("selection", {})),
            _views(output.get("views", [])),
        )


def _text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value


def _strings(value: object, name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise ValueError(f"{name} must be a list")
    return tuple(dict.fromkeys(_text(item, name) for item in value))


def _quantities(value: object, name: str, supported: frozenset[str]) -> tuple[str, ...]:
    quantities = _strings(value, name)
    if unknown := set(quantities) - supported:
        raise ValueError(f"{name}: unsupported quantities: {', '.join(sorted(unknown))}")
    return quantities


def _requirements(value: object, case: Case) -> Requirements:
    data = yamlio.mapping(value, "requirements", {"states", "reactions", "targets"})
    targets = data.get("targets", {})
    if not isinstance(targets, dict):
        raise ValueError("requirements.targets must be a mapping")
    requests = {}
    for name, row in targets.items():
        _text(name, "requirement name")
        item = yamlio.mapping(
            row,
            f"requirements.targets.{name}",
            {"target", "quantity", "definition", "related_state", "reference"},
        )
        request = DataRequest(
            _target(item.get("target"), case),
            _text(item.get("quantity"), "quantity"),
            item.get("related_state"),
            item.get("definition"),
            reference=item.get("reference", {}),
        )
        validate_request(request)
        requests[name] = request
    return Requirements(
        _quantities(data.get("states", []), "requirements.states", STATE_QUANTITIES),
        _quantities(data.get("reactions", []), "requirements.reactions", REACTION_QUANTITIES),
        requests,
    )


def _target(value: object, case: Case) -> str:
    target = _text(value, "requirement target")
    if "->" in target:
        parsed = parse_equation(target)
        matches = [
            row.candidate.id
            for row in case.reactions
            if parsed is not None and row.candidate.equation_key == parsed[0]
        ]
        if len(matches) != 1:
            raise ValueError("a reaction requirement must identify one case.reactions entry")
        return matches[0]
    state = parse_state_id(target)
    if state is None and not re.fullmatch(r"rxn_[0-9a-f]{12}", target):
        raise ValueError("requirement target must identify a physical state or canonical reaction")
    return state.id if state is not None else target


def _document(value: object, base: Path, files: dict[Path, bytes]) -> object:
    if isinstance(value, str):
        path = (base / value).resolve()
        files[path] = path.read_bytes()
        return yamlio.load(files[path])
    return value


def _providers(value: object, base: Path, files: dict[Path, bytes]) -> tuple[Provider, ...]:
    if not isinstance(value, list):
        raise ValueError("providers must be a list in resolution order")
    result = []
    names = set()
    for row in value:
        data = yamlio.mapping(
            row, "provider", {"id", "operation", "enabled", "when", "source", "inputs", "resources"}
        )
        name = _text(data.get("id"), "provider.id")
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]*", name) or name in names:
            raise ValueError("provider id must be unique and contain letters, numbers, _ or -")
        names.add(name)
        operation = _text(data.get("operation"), "provider.operation")
        if operation not in OPERATIONS:
            raise ValueError(f"unsupported provider operation: {operation}")
        result.append(_provider(data, name, operation, base, files))
    return tuple(result)


def _provider(
    data: dict, name: str, operation: str, base: Path, files: dict[Path, bytes]
) -> Provider:
    enabled, when = data.get("enabled", True), data.get("when", "missing")
    if not isinstance(enabled, bool) or when not in ("missing", "always"):
        raise ValueError("provider enabled must be boolean; when must be missing or always")
    source = data.get("source")
    if operation == "acquire":
        from acquire.sources import capabilities

        source = _text(source, "provider.source")
        capability = capabilities(source)
        if capability is None:
            raise ValueError(
                f"no executable source adapter: {source}; use an explicit evidence snapshot"
            )
        if enabled and capability.bulk:
            raise ValueError(
                f"{source} is a bulk import; use acquire and add its snapshot to evidence"
            )
    elif source is not None:
        raise ValueError("source applies only to acquisition")
    inputs = _inputs(data.get("inputs", {}), base, files, operation, source) if enabled else {}
    resources = yamlio.mapping(
        data.get("resources", {}), "resources", {"threads", "memory", "timeout_s"}
    )
    if operation == "acquire" and resources:
        raise ValueError("acquisition does not accept computation resources")
    return Provider(name, operation, enabled, when, source, inputs, resources)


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
            "provider inputs contain calculation targets; declare requirements once instead"
        )
    if operation == "acquire":
        from acquire.operation import bind_inputs as bind_acquisition_inputs

        return bind_acquisition_inputs(source or "", value, base)
    from reactgen_compute.resolver import bind_inputs as bind_calculation_inputs

    return bind_calculation_inputs(operation.removeprefix("compute."), value, base)


def _selection(value: object) -> dict:
    data = dict(
        yamlio.mapping(
            value, "output.selection", {"family", "process", "verdicts", "level_resolution"}
        )
    )
    for key in ("family", "process", "level_resolution"):
        if key in data:
            _text(data[key], key)
    if "family" in data:
        data["family"] = selection_family(data["family"])
    if "process" in data:
        data["process"] = selection_process(data["process"])
    if data.get("level_resolution") not in (None, "group", "resolved"):
        raise ValueError("level_resolution must be group or resolved")
    verdicts = data.get("verdicts", {})
    if not isinstance(verdicts, dict):
        raise ValueError("selection.verdicts must be a mapping")
    for name, verdict in verdicts.items():
        _text(name, "judgment")
        if verdict not in VERDICTS:
            raise ValueError("unknown selection verdict")
    return data


def _views(value: object) -> tuple[dict, ...]:
    if not isinstance(value, list):
        raise ValueError("output.views must be a list")
    result = []
    for row in value:
        data = yamlio.mapping(row, "view", {"kind", "target", "seeds", "checked", "via"})
        if data.get("kind") not in ("network", "pathway", "dnt"):
            raise ValueError("view kind must be network, pathway or dnt")
        for key in ("target", "via"):
            if key in data:
                _text(data[key], key)
        _strings(data.get("seeds", []), "view.seeds")
        if not isinstance(data.get("checked", False), bool):
            raise ValueError("view.checked must be boolean")
        if data["kind"] == "dnt" and set(data) != {"kind"}:
            raise ValueError("DNT does not use pathway options")
        result.append(data)
    return tuple(result)
