"""Project a saved workflow decision into a movable set of model inputs."""

from __future__ import annotations

import re
import tempfile
from collections import Counter
from collections.abc import Iterator
from copy import deepcopy
from dataclasses import asdict
from functools import lru_cache
from hashlib import sha256
from math import isclose
from pathlib import Path

from jsonschema import Draft202012Validator

from reactgen import export, yamlio
from reactgen.calculation_originals import archived_document, finite_number
from reactgen.case import Conditions, RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    STANDARD_THERMOCHEMISTRY_PAIR,
    DataRequest,
    bind_request_conditions,
    bound_request,
)
from reactgen.electronic_terms import ASSIGNMENT, assignment_target, selected_assignment
from reactgen.evidence import bound_reaction_dataset_records
from reactgen.model import (
    ReactionCandidate,
    StateCandidate,
    Term,
    reaction_equation,
    reaction_id,
    side_key,
    stoichiometric_difference,
)
from reactgen.output import require_empty_output
from reactgen.qualification import quantity_source_axes
from reactgen.reaction_selection import (
    matches_reaction_scope,
    requested_reaction_scope,
    scoped_reactions,
)
from reactgen.record_index import record_quantity, saved_source_records
from reactgen.records import (
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_state_record,
    normalized_thermo,
)
from reactgen.registry import molecular_identity_state, read_molecular_identity
from reactgen.result_data import finite_values, validate_unmatched_quantity_scopes
from reactgen.scientific_assets import ScientificAsset, ScientificAssetFile, verified_asset
from reactgen.selection import QuantitySelection
from reactgen.structure import physical_state_key, saved_structure_alias_matches, state_reference_id
from reactgen.thermal_pair import (
    PAIR_COMPONENT_OPERATIONS,
    nasa_pair_energy_reference,
    pair_component_requests,
    rrho_common_basis,
)
from reactgen.thermo import (
    nasa_covers_point,
    standard_reaction_point,
    standard_thermal_point_RT,
    valid_thermo,
)
from reactgen.units import table_axis_unit

FORMAT = "reactgen-delivery/5"


def _selected_inputs(payload: dict) -> tuple[list[dict], dict[str, dict]]:
    """Resolve delivered branches and fulfilled goals owned by those branches or independently."""
    reactions = scoped_reactions(payload, "delivered")
    targets = {row["id"] for row in reactions} | {
        term["species"]
        for row in reactions
        for side in ("reactants", "products")
        for term in row[side]
    }
    decision = payload["delivery"]
    independent = set(decision["independent_keys"])
    values = {}
    for key in decision["required_keys"]:
        result = payload["quantity_results"][key]
        if result["status"] == "available" and (key in independent or result["target"] in targets):
            values[key] = result
            if result["quantity"] == STANDARD_THERMOCHEMISTRY_PAIR:
                for term in result["inputs"]:
                    component = term["request_key"]
                    values[component] = payload["quantity_results"][component]
    return reactions, values


_CURVE_SOURCE_FIELDS = "unit observable channel_scope validity uncertainty"
_CURVE_REPRESENTATION = "form independent_variable parameters parameter_units"
_NASA7_FIELDS = "low high t_min t_mid t_max phase standard_pressure_Pa"


def _fields(row: dict, names: str) -> dict:
    return {key: row[key] for key in names.split() if row.get(key) is not None}


def _attribution(record: dict) -> dict:
    source = _fields(
        record.get("provenance", {}),
        "provider collection release record_id citation url source_id source_type",
    )
    declaration = record.get("source_declaration")
    stated = {}
    if isinstance(declaration, dict):
        for name, entry in (
            ("record", declaration),
            ("source", declaration.get("source")),
            ("snapshot", declaration.get("snapshot_source")),
        ):
            if isinstance(entry, dict) and (
                terms := _fields(entry, "license licence notice attribution copyright")
            ):
                stated[name] = terms
    return {
        "source": source,
        **_fields(record, "status tier method review_scope"),
        "declared_terms": stated,
    }


def _assessments(row: dict) -> dict:
    return {
        name: _fields(claim, "proposition verdict scope basis message")
        | {
            key: claim[key]
            for key in ("method_verdicts", "method_comparisons", "selected_method")
            if key in claim
        }
        for name, claim in row.get("assessments", {}).items()
    }


def _reaction_input(row: dict) -> dict:
    return _fields(
        row,
        "id equation reactants products family process third_body surface stabilization "
        "transformation",
    ) | {"assessments": _assessments(row)}


def _state_inputs(payload: dict, state_ids: set[str]) -> list[dict]:
    by_id = {row["id"]: row for row in payload["states"]}
    states = {}
    pending = list(state_ids)
    while pending:
        target = pending.pop()
        if target in states:
            continue
        row = by_id.get(target)
        if row is None:
            # An explicit off-graph request retains the identity it actually named.
            candidate = parse_state_id(target)
            if candidate is None:
                raise ValueError(f"delivery refers to an unknown state: {target}")
            row = asdict(candidate)
            row["members"] = list(candidate.members)
        item = _fields(
            row, "id composition charge state phase structure members identity_scope state_axes"
        )
        item["assessments"] = _assessments(row)
        if ref := row.get("complete_membership_record"):
            record = next(
                record for record in row["evidence"]["records"] if record.get("record_ref") == ref
            )
            item["complete_membership_record"] = ref
            item["membership_source"] = _attribution(record) | {"record_id": record["record_id"]}
        states[target] = item
        pending.extend(row.get("members", ()))
    return [states[target] for target in sorted(states)]


def _table_asset(dataset: dict, files: dict[str, ScientificAssetFile]) -> dict:
    asset = dataset.get("asset") or {}
    digest = asset.get("sha256")
    if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest):
        raise ValueError(f"selected table has no observed SHA-256: {dataset['id']}")
    if asset.get("declared_sha256") not in (None, digest) or not asset.get("local_path"):
        raise ValueError(f"selected table has no matching source asset: {dataset['id']}")
    files.setdefault(digest, ScientificAssetFile(Path(asset["local_path"]), digest))
    return {"path": f"assets/{digest}.csv", "sha256": digest}


def _source_quantity(
    record: dict, name: str, target: str | None, graph_bindings: dict
) -> dict | None:
    if name == ASSIGNMENT:
        declaration = _fields(record, "configuration term j parity")
    else:
        if (prop := record_quantity(record, name)) is None:
            return None
        declaration = _attribution(prop) | _fields(
            prop,
            "unit uncertainty qualifier definition related_state formation_reference "
            "reaction_conditions",
        )
        if name == "thermochemical_model" and target is not None:
            declaration.update(_fields(prop, _NASA7_FIELDS))
    if name in {ASSIGNMENT, "thermochemical_model"} and target is not None:
        declared = record["candidate"]["id"]
        if declared != target:
            binding = {"declared": declared, "matched": target}
            if raw := record.get("molecular_identity"):
                binding["molecular_identity"] = raw
            _, explicit = _declared_structure(declared, binding)
            if decision := graph_bindings.get(explicit.id):
                binding["graph_decision"] = {explicit.id: decision}
            declaration["binding"] = binding
    return declaration


def _portable_quantity(
    value: dict,
    by_id: dict,
    records: dict,
    outcomes: dict,
    graph_bindings: dict,
    files: dict[str, ScientificAssetFile],
) -> dict:
    item = _fields(
        value,
        "request status value unit conditions selection_policy selected_record_refs "
        "selected_method numerical_use estimated observable scope operation uncertainty "
        "identified_target smiles "
        "electronic_state multiplicity j",
    )
    if model := value.get("model"):
        item["model"] = _fields(model, _NASA7_FIELDS)
    sources: dict[str, dict] = {}
    for used in _used_quantities(value, outcomes):
        _include_record_sources(sources, used, records, graph_bindings)
        if identifier := used.get("dataset_id"):
            dataset = _selected_dataset(used, by_id, graph_bindings)
            sources[identifier] = _attribution(dataset) | _fields(
                dataset, f"kind reaction_order {_CURVE_SOURCE_FIELDS}"
            )
            if used is value and used["quantity"] == "cross_section":
                item["curve"], declaration = _curve_input(dataset, files)
                sources[identifier].update(declaration)
    if set(sources) != set(value["selected_record_refs"]):
        raise ValueError(f"selected scientific sources do not resolve for {value['request']}")
    item["sources"] = sources
    if value["quantity"] == STANDARD_THERMOCHEMISTRY_PAIR:
        item["thermal_basis"] = value["thermal_basis"]
        item["components"] = {term["role"]: term["request_key"] for term in value["inputs"]}
        _include_pair_sources(item, records, graph_bindings)
    return item


def _include_record_sources(sources: dict, used: dict, records: dict, graph_bindings: dict) -> None:
    for ref in used["selected_record_refs"]:
        record = records.get(ref)
        if record is None:
            continue
        entry = sources.setdefault(
            ref,
            _attribution(record)
            | {
                "record_id": record.get("record_id") or record["id"],
                "target": record.get("candidate", {}).get("id") or record["id"],
                "quantities": {},
            },
        )
        names = {
            term["quantity"]
            for term in used.get("inputs", ())
            if term.get("record_ref") == ref and "quantity" in term
        }
        for name in sorted(names | {used["quantity"]}):
            target = used["target"] if name == used["quantity"] else None
            declaration = _source_quantity(record, name, target, graph_bindings.get(ref, {}))
            if declaration is not None:
                entry["quantities"][name] = declaration


def _include_pair_sources(item: dict, records: dict, graph_bindings: dict) -> None:
    basis = item["thermal_basis"]
    if basis["model"] == "gas_ideal_rrho":
        for ref, source in item["sources"].items():
            source["thermal_report_sha256"] = records[ref]["source_declaration"]["report"]["sha256"]
        return
    for state in basis["states"]:
        for ref in state["record_refs"]:
            entry = _source_quantity(
                records[ref], "thermochemical_model", state["target"], graph_bindings.get(ref, {})
            )
            if entry is None:
                raise ValueError("thermochemistry pair lacks its selected NASA7 model")
            original = records[ref]["thermo"]["source_declaration"]
            entry["thermodynamic_reference"] = original["thermodynamic_reference"]
            item["sources"][ref]["quantities"]["thermochemical_model"] = entry


def _curve_input(dataset: dict, files: dict[str, ScientificAssetFile]) -> tuple[dict, dict]:
    declaration = _fields(dataset, _CURVE_REPRESENTATION)
    # Keep mutable curve parameters independent of the source declaration in YAML.
    curve = deepcopy(_fields(dataset, f"id {_CURVE_SOURCE_FIELDS}") | declaration)
    if dataset["form"] == "table":
        curve["axis_unit"] = _declared_axis_unit(dataset)
        curve["asset"] = _table_asset(dataset, files)
        declaration["table_sha256"] = curve["asset"]["sha256"]
    return curve, declaration


def _declared_axis_unit(record: dict) -> str | None:
    return table_axis_unit(record["parameter_units"], (record.get("validity") or {}).get("unit"))


def _used_quantities(value: dict, outcomes: dict) -> Iterator[dict]:
    """Walk only the input requests bound to the chosen calculation."""
    pending = [value]
    visited = set()
    while pending:
        used = pending.pop()
        key = DataRequest(**used["request"]).key
        if key not in visited:
            visited.add(key)
            yield used
            pending.extend(
                outcomes[term["request_key"]]
                for term in used.get("inputs", ())
                if "request_key" in term
            )


def _selected_dataset(value: dict, by_id: dict, graph_bindings: dict) -> dict:
    identifier = value["dataset_id"]
    reaction = by_id[value["target"]]
    # Native requests can restrict a reused ID to one kind and observable.
    definition = value["request"].get("definition")
    for row in bound_reaction_dataset_records(reaction, graph_bindings).get(identifier, ()):
        if row["kind"] == value["kind"] and definition in (None, row["observable"]):
            return row
    raise ValueError(
        f"selected numerical source does not resolve for {value['target']}: {identifier}"
    )


def write_delivery(run: Path, destination: Path) -> dict:
    """Publish the selected inputs atomically after verifying every copied table."""
    require_empty_output(destination)
    artifact = export.read_artifact(run)
    payload, report = artifact.payload, artifact.run
    if (
        report is None
        or "delivery" not in payload
        or report.get("status") not in {"complete", "incomplete"}
    ):
        raise ValueError("export requires a finished workflow run directory or run.yaml")
    decision = payload["delivery"]
    scientific = decision["completion"] | {
        "generation": payload["metadata"]["generation"]["complete"]
    }
    partial_publication = report["status"] == "incomplete" and bool(report.get("error"))
    completion = report.get("completion")
    if not isinstance(completion, dict) or (
        not all(isinstance(v, bool) for v in completion.values())
        or set(completion) != scientific.keys() | {"forced_providers", "persistence"}
        or any(completion.get(k) is not v for k, v in scientific.items())
        or (
            not partial_publication and (report["status"] == "complete") != all(completion.values())
        )
    ):
        raise ValueError("source run completion contradicts its canonical delivery")
    reactions, fulfilled = _selected_inputs(payload)
    by_id = {row["id"]: row for row in payload["reactions"]}
    records = (
        {calculation_record_reference(row): row for row in saved_source_records(payload)}
        if any(
            ref.startswith("record-ref:")
            for value in fulfilled.values()
            for ref in value["selected_record_refs"]
        )
        else {}
    )
    files: dict[str, ScientificAssetFile] = {}
    quantities = {}
    for key, value in fulfilled.items():
        quantities[key] = _portable_quantity(
            value,
            by_id,
            records,
            payload["quantity_results"],
            payload["metadata"]["molecular_source_bindings"],
            files,
        )
    selected_ids = set(decision["reaction_ids"])
    independent = set(decision["independent_keys"])
    other = {
        fulfilled[key]["target"]
        for key in independent & fulfilled.keys()
        if fulfilled[key]["target"] in by_id and fulfilled[key]["target"] not in selected_ids
    }
    state_ids = set(payload["metadata"]["supply_state_ids"]) | {
        term["species"]
        for row in [*reactions, *(by_id[i] for i in other)]
        for side in ("reactants", "products")
        for term in row[side]
    }
    for value in fulfilled.values():
        state_ids.update(
            identifier
            for name in ("target", "related_state")
            if (identifier := value["request"].get(name)) and identifier not in by_id
        )
        if identified := value.get("identified_target"):
            state_ids.add(identified)
    scope_issues = [
        row
        for row in decision["excluded"]
        if row["reason"] == "no_reactions_matching_quantity_scope"
    ]
    package = {
        "format": FORMAT,
        "source_run": {
            "status": report["status"],
            "output_publication": "incomplete" if partial_publication else "complete",
            "result_sha256": artifact.sha256,
            "completion": completion,
            "coverage": dict(Counter(row["disposition"] for row in decision["coverage"])),
            **({"reaction_scope": scope} if (scope := requested_reaction_scope(payload)) else {}),
            "exclusion_reasons": dict(
                Counter(row["reason"] for row in decision["excluded"] if "reason" in row)
            ),
            **({"scope_issues": scope_issues} if scope_issues else {}),
            **(
                {"unresolved_targets": targets}
                if (
                    targets := [
                        row
                        for row in decision["excluded"]
                        if row["reason"] == "unresolved_quantity_target"
                    ]
                )
                else {}
            ),
            "generation": _fields(payload["metadata"]["generation"], "complete stop_reason"),
            "selection_pending": decision["selection_pending"],
            "unavailable_requests": [
                _fields(payload["quantity_results"][key], "request status reason")
                for key in decision["required_keys"]
                if payload["quantity_results"][key]["status"] != "available"
            ],
        },
        "conditions": payload["input"]["conditions"],
        "representation": decision["representation"],
        "supply_state_ids": payload["metadata"]["supply_state_ids"],
        "states": _state_inputs(payload, state_ids),
        "reactions": [_reaction_input(row) for row in reactions],
        "independent_reaction_targets": [_reaction_input(by_id[i]) for i in sorted(other)],
        "quantities": quantities,
    }
    thermal_reports = {
        digest: payload["calculation_reports"][digest]
        for value in quantities.values()
        if (basis := value.get("thermal_basis")) and basis["model"] == "gas_ideal_rrho"
        for digest in basis["report_sha256_by_role"].values()
    }
    if thermal_reports:
        package["thermal_reports"] = thermal_reports
    _validate_delivery(package)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as staging:
        ready = Path(staging) / "delivery"
        ready.mkdir()
        for key, original in files.items():
            asset = ready / "assets" / f"{key}.csv"
            asset.parent.mkdir(exist_ok=True)
            with asset.open("xb") as stream:
                original.write_to(stream)
        (ready / "delivery.yaml").write_text(
            yamlio.dump(package, sort_keys=False, allow_unicode=True), encoding="utf-8"
        )
        if destination.exists():
            destination.rmdir()
        ready.rename(destination)
    return package


def read_delivery(directory: Path) -> dict:
    """Read a portable delivery and verify its referenced tables without the source run."""
    payload = yamlio.load((directory / "delivery.yaml").read_bytes())
    _validate_delivery(payload)
    checked: dict[Path, str] = {}
    for value in payload["quantities"].values():
        if (curve := value.get("curve")) and curve["form"] == "table":
            asset = curve["asset"]
            verified_asset(
                ScientificAsset(asset["path"], asset["sha256"]),
                directory,
                checked,
                kind="delivery",
                read_content=False,
            )
    return payload


@lru_cache(maxsize=1)
def _validator() -> Draft202012Validator:
    return Draft202012Validator(
        yamlio.load(Path(__file__).with_name("delivery.schema.yaml").read_bytes())
    )


def _validate_delivery(payload: dict) -> None:
    error = next(_validator().iter_errors(payload), None)
    if error is not None:
        location = ".".join(map(str, error.absolute_path)) or "delivery"
        raise ValueError(f"invalid model input {location}: {error.message}")
    finite_values(payload)
    state_ids = {row["id"] for row in payload["states"]}
    reactions = payload["reactions"] + payload["independent_reaction_targets"]
    reaction_ids = {row["id"] for row in reactions}
    if len(state_ids) != len(payload["states"]) or len(reaction_ids) != len(reactions):
        raise ValueError("duplicate model input targets")
    participants = {
        term["species"]
        for row in reactions
        for side in ("reactants", "products")
        for term in row[side]
    }
    members = {target for state in payload["states"] for target in state.get("members", ())}
    if (participants | members | set(payload["supply_state_ids"])) - state_ids:
        raise ValueError("model inputs refer to missing states")
    for reaction in reactions:
        for claim in reaction["assessments"].values():
            _validate_method_verdict(claim)
    run = payload["source_run"]
    _validate_source_scope(run, payload["reactions"])
    complete = run["output_publication"] == "complete" and all(run["completion"].values())
    if complete != (run["status"] == "complete") or run["coverage"].get("delivered", 0) != len(
        payload["reactions"]
    ):
        raise ValueError("source run status or coverage contradicts delivery")
    for key, value in payload["quantities"].items():
        _validate_quantity_reference(key, value, state_ids, reaction_ids)
    _validate_thermal_pairs(payload, {row["id"]: row for row in reactions})


def _validate_source_scope(run: dict, reactions: list[dict]) -> None:
    if (scope := run.get("reaction_scope")) and (
        scope["matched_count"] != sum(run["coverage"].values())
        or scope["matched_count"] > scope["candidate_count"]
        or any(
            not matches_reaction_scope(row, scope.get("family"), scope.get("process"))
            for row in reactions
        )
    ):
        raise ValueError(
            "source run reaction scope contradicts its coverage or delivered reactions"
        )
    scope_issues = run.get("scope_issues", [])
    if len(scope_issues) != run["exclusion_reasons"].get(
        "no_reactions_matching_quantity_scope", 0
    ) or (scope_issues and run["completion"]["delivery"]):
        raise ValueError("source run quantity scope issues contradict delivery")
    validate_unmatched_quantity_scopes(scope_issues, reactions)
    target_issues = run.get("unresolved_targets", [])
    if len(target_issues) != run["exclusion_reasons"].get("unresolved_quantity_target", 0) or (
        target_issues and (run["completion"]["requirements"] or run["completion"]["delivery"])
    ):
        raise ValueError("source run unresolved reaction targets contradict delivery")


def _validate_thermal_pairs(payload: dict, reactions: dict[str, dict]) -> None:
    reports = payload.get("thermal_reports", {})
    used_reports = set()
    for value in payload["quantities"].values():
        if value["request"]["quantity"] != STANDARD_THERMOCHEMISTRY_PAIR:
            continue
        request = DataRequest(**value["request"])
        if request.target not in reactions:
            raise ValueError("the thermochemistry pair has no corresponding reaction")
        reaction = reactions[request.target]
        left = tuple(Term(**term) for term in reaction["reactants"])
        right = tuple(Term(**term) for term in reaction["products"])
        identity = reaction_id(
            (
                reaction["family"],
                reaction["process"],
                reaction.get("third_body"),
                reaction.get("surface"),
                reaction.get("stabilization"),
                side_key(left),
                side_key(right),
            )
        )
        equation = reaction_equation(
            left, right, reaction.get("third_body"), reaction.get("surface")
        )
        if identity != request.target or equation != reaction["equation"]:
            raise ValueError("thermochemistry pair reaction differs from its requested channel")
        components = _pair_components(value, request, payload["quantities"])
        if value["thermal_basis"]["model"] == "NASA7":
            _validate_pair_nasa(value, components, stoichiometric_difference(left, right))
        else:
            channel = RequestedReaction(
                reaction["equation"], reaction["process"], reaction.get("stabilization")
            ).candidate
            if channel.id != identity:
                raise ValueError("thermochemistry pair equation differs from its requested channel")
            used_reports.update(_validate_pair_rrho(value, components, channel, reports))
    if used_reports != reports.keys():
        raise ValueError("model delivery contains unreferenced thermal reports")


def _validate_pair_rrho(
    value: dict, components: tuple[dict, dict], channel: ReactionCandidate, reports: dict
) -> set[str]:
    basis, point = value["thermal_basis"], value["conditions"]
    originals = {}
    for role, component in zip(("enthalpy", "gibbs"), components, strict=True):
        digest = basis["report_sha256_by_role"][role]
        original = reports.get(digest)
        if original is None or sha256(original.encode("utf-8")).hexdigest() != digest:
            raise ValueError("thermochemistry pair lacks its original RRHO report")
        report = archived_document(original)
        if len(component["sources"]) != 1:
            raise ValueError("the RRHO component needs one checked source record")
        source = value["sources"][next(iter(component["sources"]))]
        if (
            source.get("thermal_report_sha256") != digest
            or source["source"].get("provider") != "psi4_calculation"
            or source["source"].get("collection") != "gas_phase_rrho"
            or any(report.get(key) != number for key, number in point.items())
        ):
            raise ValueError("thermochemistry pair disagrees with its RRHO origin or point")
        originals[role] = (digest, report)
    aliases = basis.get("state_aliases", {})
    if any(
        state_reference_id(source, {}) != state_reference_id(target, {})
        and not saved_structure_alias_matches(source, target)
        for source, target in aliases.items()
    ):
        raise ValueError("thermochemistry pair has an inconsistent state alias")
    if rrho_common_basis(originals, channel, aliases) != basis:
        raise ValueError("thermochemistry pair disagrees with its RRHO origin or point")
    _verify_pair_values(
        components,
        (
            originals["enthalpy"][1].get("delta_h_standard_eV"),
            originals["gibbs"][1].get("delta_g_standard_eV"),
        ),
    )
    return set(basis["report_sha256_by_role"].values())


def _pair_components(value: dict, request: DataRequest, quantities: dict) -> tuple[dict, dict]:
    point = value["conditions"]
    requested = bind_request_conditions(request, Conditions())
    if requested.gas_temperature_K not in (None, point["temperature_K"]) or (
        requested.thermochemistry_standard_pressure_Pa not in (None, point["standard_pressure_Pa"])
    ):
        raise ValueError("thermochemistry pair point contradicts its request")
    actual: list[dict] = []
    for role, child, operation in zip(
        ("enthalpy", "gibbs"),
        pair_component_requests(request),
        PAIR_COMPONENT_OPERATIONS[value["thermal_basis"]["model"]],
        strict=True,
    ):
        key = value["components"][role]
        if key != child.key or key not in quantities or quantities[key].get("unit") != "eV":
            raise ValueError("thermochemistry pair lacks its exact scalar component")
        component = quantities[key]
        condition = component.get("conditions", {})
        expected_point = (
            point
            if role == "gibbs"
            else {
                "delta_h_standard_temperature_K": point["temperature_K"],
                "delta_h_standard_reference_pressure_Pa": point["standard_pressure_Pa"],
            }
        )
        if condition != expected_point:
            raise ValueError("thermochemistry pair has inconsistent component reference conditions")
        if component.get("operation") != operation:
            raise ValueError("thermochemistry pair component operation disagrees with its model")
        actual.append(component)
    if set(value["selected_record_refs"]) != set(actual[0]["sources"]) | set(actual[1]["sources"]):
        raise ValueError(
            "thermochemistry pair sources disagree with its selected component sources"
        )
    for component in actual:
        _check_component_sources(value["sources"], component["sources"])
    return actual[0], actual[1]


def _check_component_sources(pair: dict, component: dict) -> None:
    """The richer model proof must preserve every attribution of the selected component."""
    for ref, source in component.items():
        entry = pair[ref]
        if any(entry.get(k) != v for k, v in source.items() if k != "quantities") or any(
            entry.get("quantities", {}).get(name, {}).get(k) != v
            for name, declaration in source.get("quantities", {}).items()
            for k, v in declaration.items()
        ):
            raise ValueError("thermochemistry pair disagrees with the selected component source")


def _verify_pair_values(
    components: tuple[dict, dict], actual: tuple[float | None, float | None]
) -> None:
    if any(
        not finite_number(number) or not isclose(row["value"], number, rel_tol=1e-12, abs_tol=1e-12)
        for row, number in zip(components, actual, strict=True)
    ):
        raise ValueError("thermochemistry pair value disagrees with its thermal model")


def _validate_method_verdict(claim: dict) -> None:
    """Retain the basis of a decidable predicate independently of selected point values."""
    if "method_verdicts" in claim:
        method = claim.get("selected_method")
        selected = [] if method is None else [claim["method_verdicts"].get(method)]
    elif "method_comparisons" in claim:
        selected = [row["verdict"] for row in claim["method_comparisons"] if row["selected"]]
    else:
        return
    expected = [claim["verdict"]] if claim["verdict"] in {"pass", "fail"} else []
    if selected != expected:
        raise ValueError("model input assessment contradicts the selected method verdict")


def _validate_quantity_reference(key: str, value: dict, state_ids: set, reaction_ids: set) -> None:
    request = DataRequest(**value["request"])
    if request.key != key or request.target not in state_ids | reaction_ids:
        raise ValueError("invalid model input quantity request or target")
    if set(value["selected_record_refs"]) != value["sources"].keys():
        raise ValueError("model input is missing its selected source")
    _validate_selected_method(value)
    if request.related_state and request.related_state not in state_ids:
        raise ValueError("model input is missing its related state")
    if request.quantity == ASSIGNMENT:
        _validate_electronic_assignment(request, value)
    if request.quantity == "thermochemical_model":
        _validate_nasa_delivery(request, value, state_ids)
    if curve := value.get("curve"):
        _validate_curve(request, curve, value["sources"])


def _validate_selected_method(value: dict) -> None:
    """Keep portable model values tied to the method and original selected in the run."""
    selection = value["selection_policy"]
    method = value.get("selected_method")
    if "judge_by" not in selection and method is None:
        return
    policy = QuantitySelection.from_document(selection)
    if method not in policy.enabled_methods or policy.judge_by not in {method, "either"}:
        raise ValueError("model input method disagrees with its judgment policy")
    pins = set(policy.calculation_records or ())
    produced = set()
    for ref, record in value["sources"].items():
        # Individual properties can have their own sources within one record.
        for name, entry in (record.get("quantities") or {"": record}).items():
            origin = entry.get("source", {})
            source = origin if origin.get("provider") else record["source"]
            if source.get("provider") == "psi4_calculation":
                produced.add(ref)
            elif method == "reference":
                provider, collection = source.get("provider"), source.get("collection")
                if not policy.accepts_reference_source(provider, collection):
                    raise ValueError("model input reference does not match the selected database")
                rules = policy.reference_selection
                # A reaction derived from NASA7 has a calculated model contribution.
                source_method = (
                    "calculated"
                    if name == "thermochemical_model"
                    else entry.get("method", "unknown")
                )
                if rules and (
                    rules.record not in {None, ref, record.get("record_id")}
                    or not rules.allows(source_method, provider, collection)
                ):
                    raise ValueError("model input reference does not match its source selection")
    if produced != pins.intersection(value["sources"]) or bool(produced) != (
        method == "calculation"
    ):
        raise ValueError("model input method contradicts the selected calculation records")


def _validate_curve(request: DataRequest, curve: dict, sources: dict) -> None:
    source = sources.get(curve["id"], {})
    fields = f"{_CURVE_SOURCE_FIELDS} {_CURVE_REPRESENTATION}"
    if (
        request.quantity != "cross_section"
        or source.get("kind") != "cross_section"
        or _fields(source, fields) != _fields(curve, fields)
    ):
        raise ValueError("model input curve contradicts its selected source")
    if curve["form"] == "table":
        if curve["axis_unit"] != _declared_axis_unit(source):
            raise ValueError("model input curve axis unit contradicts its selected source")
        digest = curve["asset"]["sha256"]
        if digest != source.get("table_sha256") or curve["asset"]["path"] != f"assets/{digest}.csv":
            raise ValueError("invalid delivery table reference")


def _declared_structure(identifier: str, binding: dict) -> tuple[StateCandidate, StateCandidate]:
    declared = parse_state_id(identifier)
    if declared is None:
        raise ValueError("model input has no source state")
    identity = read_molecular_identity(binding.get("molecular_identity"))
    if identity is None:
        return declared, declared
    explicit = molecular_identity_state(declared, identity, verify_graph=False)
    if explicit is None:
        raise ValueError("model input has no declared molecular structure")
    return declared, explicit


def _source_state(source: dict, entry: dict, state: StateCandidate) -> StateCandidate:
    identifier = source.get("target", "")
    binding = entry.get("binding")
    if identifier == state.id and binding is None:
        return state
    if (
        not isinstance(binding, dict)
        or binding.get("declared") != identifier
        or binding.get("matched") != state.id
    ):
        raise ValueError("model input contradicts its source state binding")
    declared, explicit = _declared_structure(identifier, binding)
    decision = binding.get("graph_decision")
    if decision is not None and decision != {explicit.id: {"status": "bound", "target": state.id}}:
        raise ValueError("model input contradicts its recorded graph decision")
    if physical_state_key(explicit, {}) != physical_state_key(
        state, {}
    ) and not saved_structure_alias_matches(
        explicit.id, state.id, allow_unverified=decision is not None
    ):
        raise ValueError("model input contradicts its source molecular structure")
    return declared


def _delivered_assignment_record(source: dict, state: StateCandidate) -> StateRecord:
    entry = source["quantities"][ASSIGNMENT]
    declared = _source_state(source, entry, state)
    record = normalized_state_record(
        {**source, "term": entry["term"], "J": entry.get("j"), "parity": entry.get("parity")},
        declared,
        preserved_record_id=True,
    )
    if not record.reviewed_for(ASSIGNMENT):
        raise ValueError("electronic term delivery needs a reviewed assignment")
    return record


def _validate_electronic_assignment(request: DataRequest, value: dict) -> None:
    state = parse_state_id(request.target)
    if (
        state is None
        or not assignment_target(state)
        or request != DataRequest(state.id, ASSIGNMENT)
    ):
        raise ValueError("electronic term delivery requires an identified individual gas state")
    selection = QuantitySelection.from_document(value["selection_policy"])
    records = []
    for ref, source in value["sources"].items():
        record = _delivered_assignment_record(source, state)
        if selection.record not in (None, ref, record.record_id) or not selection.allows(
            record.method, record.provenance.provider, record.provenance.collection
        ):
            raise ValueError("electronic term delivery contradicts its source selection")
        records.append(record)
    if _fields(value, "electronic_state multiplicity j") != selected_assignment(records, state):
        raise ValueError("electronic term delivery contradicts the selected state assignments")


def _validate_nasa_delivery(request: DataRequest, value: dict, state_ids: set) -> None:
    state = parse_state_id(request.target)
    point = Conditions.from_document(value.get("conditions", {}))
    expected = bound_request(
        DataRequest(request.target, request.quantity, definition=request.definition), point
    )
    if (
        request.target not in state_ids
        or state is None
        or state.phase != "gas"
        or state.identity_scope != "state"
        or state.state.scope == "hypothesis"
        or request.definition not in {None, "NASA7"}
        or request != expected
    ):
        raise ValueError("NASA7 delivery conditions contradict its requested state or reference")
    model = Thermo(**value["model"])
    temperature = point.gas_temperature_K
    if not valid_thermo(model) or not nasa_covers_point(
        model, temperature, point.thermochemistry_standard_pressure_Pa
    ):
        raise ValueError(
            "NASA7 model does not cover the requested temperature or standard pressure"
        )
    if temperature is not None and any(
        standard_thermal_point_RT(model, temperature, gibbs=g) is None for g in (False, True)
    ):
        raise ValueError("NASA7 model has no finite thermal contribution at the requested point")
    _validate_nasa_source(request, value, state)


def _validate_nasa_source(request: DataRequest, value: dict, state: StateCandidate) -> None:
    if len(value["sources"]) != 1:
        raise ValueError("NASA7 model needs one selected source declaration")
    ((ref, source),) = value["sources"].items()
    entry = source.get("quantities", {}).get(request.quantity, {})
    if _fields(entry, _NASA7_FIELDS) != value["model"]:
        raise ValueError("NASA7 model contradicts its selected source coefficients or reference")
    original = _reviewed_nasa_model(source, state)
    policy = QuantitySelection.from_document(value["selection_policy"])
    if policy.record not in {None, ref, source.get("record_id")} or not policy.allows(
        *quantity_source_axes(original)
    ):
        raise ValueError("NASA7 delivery contradicts its source selection")


def _reviewed_nasa_model(source: dict, state: StateCandidate) -> Thermo:
    entry = source.get("quantities", {}).get("thermochemical_model", {})
    _source_state(source, entry, state)
    original = normalized_thermo(
        _fields(entry, _NASA7_FIELDS)
        | _fields(entry, "status tier method review_scope source")
        | {"source_declaration": _fields(entry, "thermodynamic_reference")}
    )
    if (
        source.get("status") in {"rejected", "conflicting"}
        or original is None
        or not original.reviewed_for("thermochemical_model")
    ):
        raise ValueError("NASA7 delivery needs a reviewed thermal model")
    return original


def _validate_pair_nasa(
    value: dict, components: tuple[dict, dict], coefficients: dict[str, float]
) -> None:
    states = value["thermal_basis"]["states"]
    if (
        len(states) != len(coefficients)
        or {row["target"]: row["coefficient"] for row in states} != coefficients
        or {ref for state in states for ref in state["record_refs"]} != value["sources"].keys()
    ):
        raise ValueError("thermochemistry pair state inventory contradicts its NASA7 basis")
    temperature = value["conditions"]["temperature_K"]
    selected_models = {}
    for row in states:
        refs = set(row["record_refs"])
        if any(not refs.intersection(component["sources"]) for component in components):
            raise ValueError("thermochemistry pair is missing a constituent state model")
        candidate = parse_state_id(row["target"])
        if candidate is None:
            raise ValueError("invalid thermochemistry pair NASA7 target")
        selected_models[row["target"]] = [
            _reviewed_nasa_model(value["sources"][ref], candidate) for ref in sorted(refs)
        ]
    reference = nasa_pair_energy_reference(selected_models, value["conditions"])
    if reference != value["thermal_basis"]["energy_reference"]:
        raise ValueError("thermochemistry pair uses a different NASA7 energy reference")
    models = {target: fits[0] for target, fits in selected_models.items()}
    _verify_pair_values(
        components,
        (
            standard_reaction_point(coefficients, models, temperature, gibbs=False),
            standard_reaction_point(coefficients, models, temperature, gibbs=True),
        ),
    )
