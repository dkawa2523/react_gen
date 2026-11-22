"""Raw calculation references and the endpoint archive read boundary."""

from __future__ import annotations

import json
from collections.abc import Collection
from dataclasses import replace
from hashlib import file_digest, sha256
from pathlib import Path
from typing import Literal

from reactgen import yamlio
from reactgen.calculation_originals import check_endpoint_energy, finite_number
from reactgen.data_requests import DataAttempt, DataResult
from reactgen.records import source_information
from reactgen.scientific_assets import ScientificAsset, calculation_assets, verified_asset

EndpointStage = Literal["requested", "baseline"]


def sha256_file(path: Path) -> str:
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def asset_reference(path: Path, output: Path) -> dict[str, str]:
    return {
        "path": path.relative_to(output).as_posix(),
        "sha256": sha256_file(path),
    }


def calculation_files(*parts: dict | list[dict] | None) -> list[dict[str, str]]:
    """Keep file paths and digests, omitting metadata from the original declaration."""
    files = {}
    for part in parts:
        if part is None:
            continue
        for item in part if isinstance(part, list) else [part]:
            files[item["path"]] = item["sha256"]
    return [{"path": path, "sha256": digest} for path, digest in files.items()]


def endpoint_files(endpoint: dict) -> list[dict[str, str]]:
    refinement = endpoint.get("electronic_refinement") or {}
    return calculation_files(endpoint.get("output"), refinement.get("output"))


def archived_endpoint_files(
    path: Path, digest: str, archive: dict
) -> tuple[list[dict[str, str]], dict[str, bytes]]:
    """Retain the parent report and only the original files this reduction uses."""
    references = calculation_files(
        {"path": path.name, "sha256": digest},
        archive["input"],
        *(endpoint_files(state) for state in archive["states"].values()),
    )
    copies = {}
    contents: dict[str, bytes] = {}
    checked: dict[Path, str] = {}
    for item in references:
        _, content = verified_asset(
            ScientificAsset(item["path"], item["sha256"]), path.parent, checked
        )
        relocated = (Path("parent") / digest / item["path"]).as_posix()
        if content is not None:
            contents[item["sha256"]] = content
        copies[relocated] = contents[item["sha256"]]
        item["path"] = relocated
    return references, copies


def publish_new_files(directory: Path, files: dict[str, bytes]) -> None:
    """Write new members in order and clean up only those created by this attempt."""
    directory.mkdir(parents=True, exist_ok=True)
    created_files: list[Path] = []
    created_dirs: list[Path] = []
    try:
        for name, content in files.items():
            path = directory / name
            parents = []
            parent = path.parent
            while not parent.exists():
                parents.append(parent)
                parent = parent.parent
            for parent in reversed(parents):
                parent.mkdir()
                created_dirs.append(parent)
            with path.open("xb") as stream:
                created_files.append(path)
                stream.write(content)
    except OSError:
        for path in reversed(created_files):
            path.unlink()
        for parent in reversed(created_dirs):
            parent.rmdir()
        raise


def archive_input(directory: Path, raw: bytes, *, path: str = "job.yaml") -> dict[str, str]:
    """Start a calculation in a new or empty directory and retain its exact input."""
    if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
        raise ValueError(f"calculation output directory must be new or empty: {directory}")
    publish_new_files(directory, {path: raw})
    return {"path": path, "sha256": sha256(raw).hexdigest()}


def publish_calculation(
    directory: Path, files: dict[str, bytes], source: dict, records: list[dict]
) -> None:
    """Publish original files before the reference-only records that depend on them."""
    content = dict(files)
    if records:
        snapshot = {
            "snapshot_version": 1,
            "kind": "calculated",
            "candidate_scope": "reference_only",
            "source": source,
            "records": records,
        }
        content["snapshot.yaml"] = yamlio.dump(
            snapshot, sort_keys=False, allow_unicode=True
        ).encode()
    publish_new_files(directory, content)


def read_endpoint_report(
    path: Path,
    *,
    required_states: Collection[str] | None = None,
    stage: EndpointStage = "requested",
) -> tuple[dict, str]:
    """Verify the stages and endpoints used by the requested quantity."""
    path = path / "report.json" if path.is_dir() else path
    raw = path.read_bytes()
    report = json.loads(raw)
    if not isinstance(report, dict) or report.get("version") != 1:
        raise ValueError("not a supported 0 K endpoint report")
    states = report.get("states")
    if not isinstance(states, dict):
        raise ValueError("endpoint report must contain the states mapping")
    checked: dict[Path, str] = {}
    _verify_asset(path.parent, report.get("input"), checked)
    if required_states is not None:
        states = {key: states[key] for key in sorted(required_states) if key in states}
    report["states"] = states
    has_refinement = "electronic_model" in report
    needs_refinement = stage == "requested" and has_refinement
    for key, state in states.items():
        if not isinstance(state, dict):
            raise ValueError("endpoint state report must be a mapping")
        if stage == "baseline" and has_refinement:
            states[key] = state = _baseline_state(key, state)
        _verify_endpoint(path.parent, key, state, needs_refinement, checked)
    return report, sha256(raw).hexdigest()


def _verify_endpoint(
    directory: Path, key: str, state: dict, needs_refinement: bool, checked: dict[Path, str]
) -> None:
    status = state.get("status")
    if status not in ("computed", "unavailable"):
        raise ValueError(f"{key}: invalid archived endpoint status")
    completed = status == "computed"
    if completed or "output" in state:
        _verify_asset(directory, state.get("output"), checked)
    refined = state.get("electronic_refinement")
    if isinstance(refined, dict) and "output" in refined:
        _verify_asset(directory, refined["output"], checked)
    if not completed:
        return
    if needs_refinement and (
        not isinstance(refined, dict)
        or "output" not in refined
        or not finite_number(refined.get("stationary_energy_hartree"))
    ):
        raise ValueError(f"{key}: incomplete electronic refinement provenance")
    check_endpoint_energy(key, state)


def _baseline_state(key: str, state: dict) -> dict:
    baseline = state.get("baseline")
    if baseline is None and state.get("status") == "unavailable":
        return state
    if not isinstance(baseline, dict) or baseline.get("status") != "computed":
        raise ValueError(f"{key}: a declared baseline endpoint is required")
    shared = {
        name: state[name]
        for name in (
            "atoms",
            "charge",
            "electronic_state",
            "mass_numbers",
            "multiplicity",
            "spin_squared_tolerance",
        )
        if name in state
    }
    return baseline | shared | {"output": state.get("output")}


def _verify_asset(directory: Path, entry: object, checked: dict[Path, str]) -> None:
    if not isinstance(entry, dict):
        raise ValueError("endpoint archive references a missing input or log")
    (asset,) = calculation_assets(
        {"calculation_assets": [{"path": entry.get("path"), "sha256": entry.get("sha256")}]}
    )
    verified_asset(asset, directory, checked)


def collect_results(
    out: Path, results: list[DataResult], attempts: tuple[DataAttempt, ...]
) -> DataResult:
    artifacts = {"input": out / "request.yaml"}
    records = []
    checked: dict[Path, str] = {}
    for index, result in enumerate(results, 1):
        for name, artifact in result.artifacts.items():
            artifacts[f"calculation-{index}.{name}"] = artifact
            if name in {"job", "endpoint_report"}:
                artifacts[name] = artifact
        snapshot = result.artifacts.get("snapshot")
        if snapshot is None:
            continue
        document = yamlio.load(snapshot.read_bytes())
        for original in document["records"]:
            source = original.get("source", document.get("source", {}))
            _, declaration = source_information(original, document.get("source", {}))
            references = []
            for asset in calculation_assets(original):
                path, _ = verified_asset(asset, snapshot.parent, checked)
                references.append(
                    replace(
                        asset,
                        path=path.relative_to(out).as_posix(),
                        original_path=asset.original_path or asset.path,
                    ).payload()
                )
            records.append(
                original
                | {
                    "source": source,
                    "source_declaration": declaration,
                    "calculation_assets": references,
                }
            )
    if records:
        path = out / "snapshot.yaml"
        publish_new_files(
            out,
            {
                path.name: yamlio.dump(
                    {
                        "snapshot_version": 1,
                        "kind": "calculated",
                        "candidate_scope": "reference_only",
                        "records": records,
                    },
                    sort_keys=False,
                    allow_unicode=True,
                ).encode()
            },
        )
        artifacts["snapshot"] = path
    return DataResult(
        artifacts,
        tuple(attempts),
        "failed" if any(result.status == "failed" for result in results) else "completed",
    )
