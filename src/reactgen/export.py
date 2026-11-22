"""Canonical schema-5 results and disposable CSV views of the same conclusions."""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
from pathlib import Path
from typing import Any

from reactgen import result_data, yamlio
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
JUDGMENT_PATH = re.compile(r"judgments/[a-z][a-z0-9_-]*[.]csv")
REACTION_OBSERVABLES_FILE = "reaction_quantities.csv"


class PartialOutputError(OSError):
    """The canonical result was committed but one or more CSV views were not."""


def document(result: AnalysisResult) -> dict:
    """Project validated analysis values and check their saved references."""
    payload, views = _document_views(result)
    _validated_views(payload, views)
    return payload


def _document_views(result: AnalysisResult) -> tuple[dict, dict[str, str]]:
    output = result_data.analysis_view(result)
    states, reactions = output["states"], output["reactions"]
    output["summary"] = result_data.summary(states, reactions)
    output["scientific_records"] = result_data.scientific_records(result)
    if reports := result_data.calculation_reports(result):
        output["calculation_reports"] = reports
    output["pathways"] = analyze_pathways(
        states,
        reactions,
        seeds=result.metadata.get("supply_state_ids"),
        conditions=result.input.get("conditions", {}),
    )
    views = csv_views(output)
    output["helper_views"] = {name: _hash(content) for name, content in views.items()}
    return output, views


def write(outdir: Path, result: AnalysisResult) -> dict:
    """Commit the validated canonical document and return its decoded content."""
    if outdir.exists() and not outdir.is_dir():
        raise OSError(f"output is not a directory: {outdir}")
    payload, views = _document_views(result)
    return _publish(outdir, payload, views)


def _publish(outdir: Path, payload: dict, views: dict[str, str]) -> dict:
    """Validate the staged result before commit; CSV failure leaves it readable."""
    outdir.mkdir(parents=True, exist_ok=True)
    superseded = _superseded_tables(outdir, views)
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
        for path in superseded:
            path.unlink(missing_ok=True)
    except OSError as error:
        if committed:
            raise PartialOutputError(f"result.yaml saved; CSV views incomplete: {error}") from error
        raise
    finally:
        for path in temporary.values():
            path.unlink(missing_ok=True)
    return saved


def _superseded_tables(directory: Path, views: dict[str, str]) -> tuple[Path, ...]:
    """Remove only unchanged tables owned by the current output's manifest."""
    previous = directory / "result.yaml"
    if not previous.is_file():
        return ()
    document = _load_document(previous)
    manifest = document.get("helper_views") if isinstance(document, dict) else None
    if not isinstance(manifest, dict):
        raise ValueError("existing output has no helper table manifest")
    return tuple(
        path
        for name, digest in manifest.items()
        if isinstance(name, str)
        and (JUDGMENT_PATH.fullmatch(name) or name == REACTION_OBSERVABLES_FILE)
        and name not in views
        and (path := directory / name).is_file()
        and hashlib.sha256(path.read_bytes()).hexdigest() == digest
    )


def _result_path(path: Path) -> Path:
    return path / "result.yaml" if path.is_dir() else path


def _load_document(path: Path) -> Any:
    return yamlio.load(path.read_text(encoding="utf-8"))


def read(path: Path, *, verify_views: bool = False) -> dict:
    canonical = _result_path(path)
    payload = _load_document(canonical)
    validate(payload)
    if verify_views and (stale := stale_views(payload, canonical.parent)):
        raise ValueError(
            f"stale or missing CSV views: {', '.join(stale)}; regenerate with rgen view --kind csv"
        )
    return payload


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
    superseded = _superseded_tables(directory, views)
    write_tables(directory, views)
    for path in superseded:
        path.unlink(missing_ok=True)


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
