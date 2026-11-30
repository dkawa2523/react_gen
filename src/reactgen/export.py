"""Canonical current-format results and CSV views of the same conclusions."""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from reactgen import RUN_MANIFEST_VERSION, result_data, yamlio
from reactgen.dnt import dnt_inputs, dnt_tables
from reactgen.output import require_empty_output
from reactgen.pathway import (
    analyze_pathways,
)
from reactgen.pipeline import AnalysisResult
from reactgen.reaction_tables import (
    judgment_tables,
    reaction_observable_table,
    reaction_table,
    state_judgment_stem,
    state_judgment_tables,
    state_table,
)
from reactgen.result_validation import validate_result

PUBLIC_FILES = ("result.yaml", "states.csv", "reactions.csv")
REACTION_OBSERVABLES_FILE = "reaction_quantities.csv"


class PartialOutputError(OSError):
    """The canonical result was committed but one or more CSV views were not."""


@dataclass(frozen=True)
class SavedResult:
    path: Path
    payload: dict
    sha256: str
    run: dict | None


def document(result: AnalysisResult) -> dict:
    """Project validated analysis values and check their saved references."""
    payload, views = _document_views(result)
    _validated_views(payload, views)
    return payload


def _document_views(result: AnalysisResult) -> tuple[dict, dict[str, str]]:
    output = result_data.analysis_view(result)
    states, reactions = output["states"], output["reactions"]
    output["summary"] = result_data.summary(output)
    output["scientific_records"] = result_data.scientific_records(result)
    if reports := result_data.calculation_reports(result):
        output["calculation_reports"] = reports
    output["pathways"] = analyze_pathways(
        states,
        reactions,
        seeds=result.metadata["supply_state_ids"],
        conditions=result.input["conditions"],
    )
    views = csv_views(output)
    output["helper_views"] = {name: _hash(content) for name, content in views.items()}
    return output, views


def write(outdir: Path, result: AnalysisResult) -> dict:
    """Publish one analysis to a new or empty result directory."""
    require_empty_output(outdir)
    payload, views = _document_views(result)
    return _publish(outdir, payload, views)


def _publish(outdir: Path, payload: dict, views: dict[str, str]) -> dict:
    """Validate the staged result before commit; CSV failure leaves it readable."""
    require_empty_output(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    files = {
        "result.yaml": yamlio.dump(payload, sort_keys=False, allow_unicode=True),
        **views,
    }
    temporary: dict[str, Path] = {}
    committed = False
    try:
        for name, content in files.items():
            destination = outdir / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                newline="",
                dir=destination.parent,
                prefix=f".{destination.name}.",
                suffix=".tmp",
                delete=False,
            ) as stream:
                temporary[name] = Path(stream.name)
                stream.write(content)
                stream.flush()
                os.fsync(stream.fileno())
        # Validate the bytes that will become the sole scientific source.
        saved = _load_document(temporary["result.yaml"])
        if saved != payload:
            raise ValueError("staged result differs from the canonical document")
        _validated_views(saved, views)
        temporary["result.yaml"].replace(outdir / "result.yaml")
        committed = True
        for name in views:
            temporary[name].replace(outdir / name)
    except OSError as error:
        if committed:
            raise PartialOutputError(f"result.yaml saved; CSV views incomplete: {error}") from error
        raise
    finally:
        for path in temporary.values():
            path.unlink(missing_ok=True)
    return saved


def _result_location(path: Path) -> tuple[Path, str | None, dict | None]:
    path = Path(path)
    if path.is_dir():
        candidates = [
            candidate for name in ("result.yaml", "run.yaml") if (candidate := path / name).exists()
        ]
        if len(candidates) != 1:
            raise ValueError(
                f"result directory must contain exactly one result.yaml or run.yaml: {path}"
            )
        path = candidates[0]
    if path.name != "run.yaml":
        return path, None, None
    return _run_result_location(path)


def _run_result_location(manifest: Path) -> tuple[Path, str, dict]:
    report = _load_document(manifest)
    if not isinstance(report, dict) or report.get("format") != RUN_MANIFEST_VERSION:
        raise ValueError(f"unsupported run manifest: {manifest}")
    artifacts = report.get("artifacts")
    artifact = artifacts.get("result") if isinstance(artifacts, dict) else None
    if not isinstance(artifact, dict):
        raise ValueError(f"run manifest has no canonical result artifact: {manifest}")
    name, digest = artifact.get("path"), artifact.get("sha256")
    if (
        not isinstance(name, str)
        or not name
        or Path(name).is_absolute()
        or not isinstance(digest, str)
        or re.fullmatch(r"[0-9a-f]{64}", digest) is None
    ):
        raise ValueError(f"invalid canonical result artifact in run manifest: {manifest}")
    root = manifest.parent.resolve()
    canonical = (root / name).resolve()
    if not canonical.is_relative_to(root) or canonical == manifest.resolve():
        raise ValueError(f"canonical result artifact must stay inside its run directory: {name}")
    return canonical, digest, report


def _result_bytes(canonical: Path, digest: str | None) -> tuple[bytes, str]:
    raw = canonical.read_bytes()
    observed = hashlib.sha256(raw).hexdigest()
    if digest is not None and observed != digest:
        raise ValueError(f"canonical result artifact checksum mismatch: {canonical}")
    return raw, observed


def _load_document(path: Path) -> Any:
    return yamlio.load(path.read_text(encoding="utf-8"))


def read(path: Path, *, verify_views: bool = False) -> dict:
    return read_artifact(path, verify_views=verify_views).payload


def read_artifact(path: Path, *, verify_views: bool = False) -> SavedResult:
    """Read the result, its verified byte digest, and any explicit run context.

    A standalone result does not search its parents for an operation manifest.
    The run's artifact boundary and checksum apply to the same bytes parsed here.
    """
    canonical, digest, report = _result_location(path)
    raw, observed = _result_bytes(canonical, digest)
    payload = yamlio.load(raw)
    validate(payload)
    if verify_views and (stale := stale_views(payload, canonical.parent)):
        raise ValueError(
            f"stale or missing CSV views: {', '.join(stale)}; "
            f'regenerate with rgen view "{canonical}" --kind csv --scope candidates'
        )
    return SavedResult(canonical, payload, observed, report)


def stale_views(payload: dict, directory: Path) -> tuple[str, ...]:
    return tuple(
        name
        for name, expected in payload["helper_views"].items()
        if not (directory / name).is_file()
        or hashlib.sha256((directory / name).read_bytes()).hexdigest() != expected
    )


def rebuild_views(payload: dict, directory: Path) -> None:
    """Validate a current result and regenerate its tables; reading is separate."""
    views = _validated_views(payload)
    write_tables(directory, views)


def write_dnt(
    directory: Path,
    payload: dict,
    *,
    reactions: list[dict] | None = None,
    selection: str = "",
    scope: str = "candidates",
) -> tuple[list[Path], int]:
    """Publish DNT inputs and their tables from the same selected saved reactions."""
    inputs = dnt_inputs(payload, reactions=reactions, selection=selection, scope=scope)
    tables = {
        "dnt_inputs.yaml": yamlio.dump(inputs, sort_keys=False, allow_unicode=True),
        **dnt_tables(payload, inputs),
    }
    write_tables(directory, tables)
    return [directory / name for name in tables], len(inputs["pairs"])


def write_tables(directory: Path, tables: dict[str, str]) -> None:
    for name, content in tables.items():
        destination = directory / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                newline="",
                dir=destination.parent,
                prefix=f".{destination.name}.",
                suffix=".tmp",
                delete=False,
            ) as stream:
                temporary = Path(stream.name)
                stream.write(content)
            temporary.replace(destination)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)


def csv_views(payload: dict) -> dict[str, str]:
    """Derive only the tables defined by the saved helper format."""
    views = {
        "states.csv": state_table(payload),
        "reactions.csv": reaction_table(payload),
        **{f"judgments/{name}.csv": content for name, content in judgment_tables(payload).items()},
        **{
            f"judgments/{state_judgment_stem(name)}.csv": content
            for name, content in state_judgment_tables(payload).items()
        },
    }
    if quantities := reaction_observable_table(payload):
        views[REACTION_OBSERVABLES_FILE] = quantities
    return views


def validate(payload: Any) -> None:
    _validated_views(payload)


def _validated_views(payload: Any, views: dict[str, str] | None = None) -> dict[str, str]:
    validate_result(payload)
    views = csv_views(payload) if views is None else views
    if payload["helper_views"] != {name: _hash(content) for name, content in views.items()}:
        raise ValueError("helper view hashes do not match canonical content")
    return views


def _hash(content: str) -> str:
    return hashlib.sha256(content.encode("utf-8")).hexdigest()
