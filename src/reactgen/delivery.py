"""Project a saved workflow decision into a movable set of model inputs."""

from __future__ import annotations

import re
import tempfile
from collections import Counter
from collections.abc import Iterator
from dataclasses import asdict
from functools import lru_cache
from pathlib import Path

from jsonschema import Draft202012Validator

from reactgen import export, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.output import require_empty_output
from reactgen.reaction_selection import scoped_reactions
from reactgen.record_index import reaction_dataset_records, record_quantity, saved_source_records
from reactgen.records import calculation_record_reference
from reactgen.result_data import finite_values
from reactgen.scientific_assets import ScientificAsset, ScientificAssetFile, verified_asset

FORMAT = "reactgen-delivery/1"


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
    return reactions, values


_CURVE_SOURCE_FIELDS = "unit observable channel_scope validity uncertainty"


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


def _portable_quantity(
    value: dict, by_id: dict, records: dict, outcomes: dict, files: dict[str, ScientificAssetFile]
) -> dict:
    item = _fields(
        value,
        "request status value unit conditions selection_policy selected_record_refs "
        "numerical_use estimated observable scope operation uncertainty identified_target smiles",
    )
    if model := value.get("model"):
        item["model"] = _fields(model, "low high t_min t_mid t_max phase standard_pressure_Pa")
    sources: dict[str, dict] = {}
    for used in _used_quantities(value, outcomes):
        terms = used.get("inputs", ())
        for ref in used["selected_record_refs"]:
            if record := records.get(ref):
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
                    for term in terms
                    if term.get("record_ref") == ref and "quantity" in term
                }
                for name in sorted(names | {used["quantity"]}):
                    if (prop := record_quantity(record, name)) is not None:
                        entry["quantities"][name] = _attribution(prop) | _fields(
                            prop,
                            "unit uncertainty qualifier definition related_state "
                            "formation_reference reaction_conditions",
                        )
        if identifier := used.get("dataset_id"):
            dataset = _selected_dataset(used, by_id)
            sources[identifier] = _attribution(dataset) | _fields(
                dataset, f"kind reaction_order {_CURVE_SOURCE_FIELDS}"
            )
            if used is value and used["quantity"] == "cross_section":
                item["curve"] = _curve_input(dataset, files)
    if set(sources) != set(value["selected_record_refs"]):
        raise ValueError(f"selected scientific sources do not resolve for {value['request']}")
    item["sources"] = sources
    return item


def _curve_input(dataset: dict, files: dict[str, ScientificAssetFile]) -> dict:
    curve = _fields(
        dataset,
        f"id form independent_variable parameters parameter_units {_CURVE_SOURCE_FIELDS}",
    )
    if dataset["form"] == "table":
        curve["axis_unit"] = dataset["parameter_units"].get("x") or (
            dataset.get("validity") or {}
        ).get("unit")
        curve["asset"] = _table_asset(dataset, files)
    return curve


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


def _selected_dataset(value: dict, by_id: dict) -> dict:
    identifier = value["dataset_id"]
    reaction = by_id[value["target"]]
    # Native requests can restrict a reused ID to one kind and observable.
    definition = value["request"].get("definition")
    for row in reaction_dataset_records(reaction).get(identifier, ()):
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
            value, by_id, records, payload["quantity_results"], files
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
    package = {
        "format": FORMAT,
        "source_run": {
            "status": report["status"],
            "output_publication": "incomplete" if partial_publication else "complete",
            "result_sha256": artifact.sha256,
            "completion": completion,
            "coverage": dict(Counter(row["disposition"] for row in decision["coverage"])),
            "exclusion_reasons": dict(
                Counter(row["reason"] for row in decision["excluded"] if "reason" in row)
            ),
            "generation": _fields(payload["metadata"]["generation"], "complete stop_reason"),
            "selection_pending": decision["selection_pending"],
            "unavailable_requests": [
                _fields(payload["quantity_results"][key], "request status")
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
    run = payload["source_run"]
    complete = run["output_publication"] == "complete" and all(run["completion"].values())
    if complete != (run["status"] == "complete") or run["coverage"].get("delivered", 0) != len(
        payload["reactions"]
    ):
        raise ValueError("source run status or coverage contradicts delivery")
    for key, value in payload["quantities"].items():
        _validate_quantity_reference(key, value, state_ids, reaction_ids)


def _validate_quantity_reference(key: str, value: dict, state_ids: set, reaction_ids: set) -> None:
    request = DataRequest(**value["request"])
    if request.key != key or request.target not in state_ids | reaction_ids:
        raise ValueError("invalid model input quantity request or target")
    if set(value["selected_record_refs"]) != value["sources"].keys():
        raise ValueError("model input is missing its selected source")
    if request.related_state and request.related_state not in state_ids:
        raise ValueError("model input is missing its related state")
    if curve := value.get("curve"):
        source = value["sources"].get(curve["id"], {})
        if (
            request.quantity != "cross_section"
            or source.get("kind") != "cross_section"
            or _fields(source, _CURVE_SOURCE_FIELDS) != _fields(curve, _CURVE_SOURCE_FIELDS)
        ):
            raise ValueError("model input curve contradicts its selected source")
        if (
            curve["form"] == "table"
            and curve["asset"]["path"] != f"assets/{curve['asset']['sha256']}.csv"
        ):
            raise ValueError("invalid delivery table reference")
