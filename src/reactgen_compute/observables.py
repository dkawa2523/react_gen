"""Publish reaction calculation reports and their unreviewed scalar records."""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from hashlib import sha256
from pathlib import Path

from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_equation
from reactgen.scientific_assets import ScientificAssetFile
from reactgen_compute.archive import calculation_files, publish_calculation


def write_result(
    path: Path,
    report: dict,
    *,
    collection: str,
    quantities: Iterable[tuple[str, dict]],
    calculation: dict,
    input_copy: tuple[str, bytes] | None = None,
    target: RequestedReaction | None = None,
    state_properties: Mapping[str, dict] | None = None,
    original_files: list[dict[str, str]] | None = None,
    copies: Mapping[str, bytes | ScientificAssetFile] | None = None,
) -> Path:
    """Publish the snapshot last, after its own original report and input exist."""
    quantities = tuple(quantities)
    if (
        quantities
        and target is not None
        and not any(_target_fields(equation, target) for equation, _ in quantities)
    ):
        raise ValueError("reaction calculation outputs do not cover the declared target")
    if input_copy is not None:
        name, data = input_copy
        report = report | {"input": {"path": name, "sha256": sha256(data).hexdigest()}}
    report_data = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    source = {"provider": "psi4_calculation", "collection": collection}
    declaration = {
        "report": {"path": path.name, "sha256": sha256(report_data).hexdigest()},
        "calculation": calculation,
    }
    if "input" in report:
        declaration["input"] = report["input"]
    common: dict = {"method": "calculated", "tier": "imported", "status": "imported"}
    record_base = common | {
        "source_declaration": declaration,
        "calculation_assets": calculation_files(
            declaration["report"], declaration.get("input"), original_files
        ),
    }
    records = [
        record_base
        | _target_fields(equation, target)
        | {
            "reaction": equation,
            "channel_scope": "energy_relation",
            "review_scope": list(values),
            "energy_properties": {
                key: common | {"unit": "eV", "review_scope": [key]} | quantity
                for key, quantity in values.items()
            },
        }
        for equation, values in quantities
    ]
    for state, values in sorted((state_properties or {}).items()):
        records.append(
            record_base
            | {
                "species": state,
                "phase": "gas",
                "review_scope": list(values),
                "properties": {
                    key: common | {"review_scope": [key]} | value for key, value in values.items()
                },
            }
        )
    content = dict(copies or {})
    if input_copy is not None:
        content[input_copy[0]] = input_copy[1]
    content[path.name] = report_data
    publish_calculation(path.parent, content, source, records)
    return path


def _target_fields(equation: str, target: RequestedReaction | None) -> dict:
    if target is None:
        return {}
    parsed = parse_equation(equation)
    if parsed is None or parsed[0] != target.candidate.equation_key:
        return {}
    return {"type": target.process} | (
        {"stabilization": target.stabilization} if target.stabilization is not None else {}
    )
