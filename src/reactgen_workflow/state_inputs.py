"""Bind calculation prerequisites to the same state assignments used in the analysis."""

from __future__ import annotations

from collections.abc import Iterable

from acquire.sources import capabilities, supports
from acquire.targets import input_target, listed
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.electronic_terms import ASSIGNMENT, term_key
from reactgen.pipeline import AnalysisResult
from reactgen.structure import physical_state_id
from reactgen_compute import prepare, resolver
from reactgen_workflow.config import Provider


def source_assignments(provider: Provider, analysis: AnalysisResult) -> Iterable[DataRequest]:
    """Ground spectra investigated when a state-assessment source is enabled."""
    if provider.operation != "acquire" or provider.source is None:
        return
    capability = capabilities(provider.source)
    if capability is None or ASSIGNMENT not in capability.quantities:
        return
    targets = set(analysis.candidates.states)
    if provider.source == "asd" and "assign" in provider.inputs:
        from acquire.asd import level_assignments

        targets = set(level_assignments(provider.inputs["assign"]))
    if "species" in provider.inputs:
        written = {input_target(entry) for entry in listed(provider.inputs["species"])}
        targets &= {analysis.target_aliases.get(target, target) for target in written}
    for target in sorted(targets):
        request = DataRequest(target, ASSIGNMENT)
        if supports(provider.source, request, provider.inputs):
            yield request


def _targets(
    provider: Provider, request: DataRequest, inputs: dict, analysis: AnalysisResult
) -> set[str]:
    return resolver.assignment_targets(
        provider.operation.removeprefix("compute."), request, inputs, analysis.candidates.reactions
    )


def dependencies(
    provider: Provider, request: DataRequest, analysis: AnalysisResult
) -> Iterable[DataRequest]:
    if not provider.operation.startswith("compute."):
        return
    # The analysis owns the declaration-to-physical-state binding.
    states = {
        physical_state_id(analysis.target_aliases.get(key, key)): value
        for key, value in prepare.state_documents(provider.inputs).items()
    }
    for target in sorted(
        _targets(provider, request, provider.inputs | {"states": states}, analysis)
    ):
        definition = states.get(physical_state_id(target), {})
        if (
            isinstance(definition, dict)
            and not {"electronic_state", "multiplicity"} <= definition.keys()
        ):
            yield DataRequest(target, ASSIGNMENT)


def retain_assignments(targets: set[str], analysis: AnalysisResult) -> None:
    for target in sorted(targets):
        analysis.query(DataRequest(target, ASSIGNMENT))


def used_targets(job: PreparedJob) -> Iterable[str]:
    """Keep the actual source-backed input states across the final evidence refresh."""
    if job.operation.startswith("compute."):
        science = job.payload.get("endpoint_job") or job.payload.get("job", {})
        for state, definition in science.get("states", {}).items():
            if definition.get("electronic_state_records"):
                yield state


def _explicit_conflict(
    value: dict, term: str, mult: int | None, *, ground: bool, atomic: bool
) -> str | None:
    if mult is not None and "multiplicity" in value and value["multiplicity"] != mult:
        return f"explicit multiplicity conflicts with assigned term {term}"
    provided = value.get("electronic_state")
    if provided is None:
        return None
    if not isinstance(provided, str) or not provided.strip():
        raise ValueError("electronic_state must be nonempty text")
    label = provided.strip().removesuffix(" scalar term")
    if ground:
        label = label.removeprefix("ground ")
    label = term_key(label, atomic=atomic)
    if ground and label != "X" and not term.startswith("X"):
        label = label.removeprefix("X")
    named = {"singlet": 1, "doublet": 2, "triplet": 3, "quartet": 4}
    if (
        label == term
        or label + "°" == term
        or (ground and label in {"ground", "X"})
        or named.get(label, -1) == mult
    ):
        return None
    return f"identify the relationship of {provided!r} to {term}"


def _binding(target: str, declared: dict, analysis: AnalysisResult) -> tuple[dict, str, str]:
    state = parse_state_id(target)
    if state is None:
        raise ValueError(f"calculation target is not a state: {target}")
    result = analysis.query(DataRequest(target, ASSIGNMENT)).document()
    atomic = sum(state.composition.values()) == 1
    value = dict(declared)
    if "electronic_state_records" in value:
        raise ValueError("electronic_state_records are supplied by the selected state evidence")
    if result["status"] in {"conflict", "identity_unresolved"}:
        return value, "identity_unresolved", result["reason"]
    if result["status"] == "available":
        term = result["electronic_state"]
        mult = result.get("multiplicity")
        problem = _explicit_conflict(
            value, term, mult, ground=state.state.kind == "ground", atomic=atomic
        )
        if problem:
            return value, "identity_unresolved", problem
        value["electronic_state"] = term
        if mult is not None:
            value.setdefault("multiplicity", mult)
        elif "multiplicity" not in value:
            return (
                value,
                "not_supported",
                f"term {term} does not determine a total-spin multiplicity",
            )
        value["electronic_state_records"] = result["selected_record_refs"]
    elif not {"electronic_state", "multiplicity"} <= value.keys():
        return (
            value,
            "needs_input",
            result.get("reason", "supply an electronic state and multiplicity"),
        )
    if (
        atomic
        and state.structure is None
        and not {"geometry", "atoms", "units", "initial_geometry"} & value.keys()
    ):
        value.update(atoms=list(state.composition), geometry=[[0, 0, 0]], units="bohr")
    return value, "", ""


def bind(
    provider: Provider, requests: tuple[DataRequest, ...], inputs: dict, analysis: AnalysisResult
) -> tuple[dict, tuple[DataRequest, ...], tuple[DataAttempt, ...]]:
    states = prepare.state_documents(inputs)
    active, blocked = [], []
    resolved: dict[str, tuple[dict, str, str]] = {}
    for request in requests:
        issues = []
        for target in sorted(_targets(provider, request, inputs, analysis)):
            key = physical_state_id(target)
            declared = states.get(key, {})
            if not isinstance(declared, dict):
                raise ValueError(f"{target} must supply a state input mapping")
            if key not in resolved:
                resolved[key] = _binding(target, declared, analysis)
            value, status, reason = resolved[key]
            if status:
                issues.append((status, f"{target}: {reason}"))
            else:
                states[key] = value
        if issues:
            blocked.append(
                DataAttempt(
                    request, issues[0][0], "; ".join(r for _, r in issues), provider.operation
                )
            )
        else:
            active.append(request)
    return inputs | ({"states": states} if resolved else {}), tuple(active), tuple(blocked)
