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
from reactgen.case import SCREENING_LAYERS
from reactgen.dnt import dnt_inputs, dnt_tables
from reactgen.output import require_empty_output
from reactgen.pathway import analyze_pathways
from reactgen.pipeline import AnalysisResult
from reactgen.propositions import reaction_judgments, saved_reaction_judgments
from reactgen.reaction_selection import scoped_reactions, view_scope
from reactgen.reaction_tables import (
    family_tables,
    judgment_tables,
    reaction_observable_table,
    reaction_table,
    selection_table,
    state_judgment_stem,
    state_judgment_tables,
    state_table,
)
from reactgen.result_validation import validate_result
from reactgen.view_request import filter_label, filter_reactions, query_name

PUBLIC_FILES = ("result.yaml", "states.csv", "reactions.csv")
REACTION_OBSERVABLES_FILE = "reaction_quantities.csv"


class PartialOutputError(OSError):
    """The canonical result was committed but publication did not finish."""


@dataclass(frozen=True)
class SavedResult:
    path: Path
    payload: dict
    sha256: str
    run: dict | None


def document(result: AnalysisResult) -> dict:
    """Project validated analysis values and check their saved references."""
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
    )
    validate_result(output)
    return output


def write(outdir: Path, result: AnalysisResult) -> dict:
    """Publish one analysis to a new or empty result directory."""
    require_empty_output(outdir)
    payload = document(result)
    outdir.mkdir(parents=True, exist_ok=True)
    views = csv_views(payload)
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
        raise ValueError(
            f"unsupported run manifest: {manifest}. Expected format {RUN_MANIFEST_VERSION}. "
            "Regenerate the result from its input and evidence "
            "with rgen run --config FILE --out NEW_DIRECTORY."
        )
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
    validate_result(payload)
    if verify_views and (stale := stale_views(payload, canonical.parent)):
        raise ValueError(
            f"stale or missing CSV views in {canonical.parent}: {', '.join(stale)}; "
            f'regenerate with rgen view "{canonical}" --kind csv --scope candidates '
            "(use --out DIR if the directory contains tables from another result)"
        )
    return SavedResult(canonical, payload, observed, report)


def _candidate_tables_at(payload: dict, directory: Path) -> tuple[dict[str, str], set[str]]:
    tables = csv_views(payload)
    groups = reaction_judgments(SCREENING_LAYERS)
    stems = groups | {
        state_judgment_stem(group)
        for group in ("consistency", "identity", "state", "electron_binding", "thermochemistry")
    }
    existing = {
        f"judgments/{p.name}" for p in (directory / "judgments").glob("*.csv") if p.stem in stems
    }
    if (directory / REACTION_OBSERVABLES_FILE).exists():
        existing.add(REACTION_OBSERVABLES_FILE)
    # A user can explicitly request a header-only table for an enabled judgment.
    if optional := existing - tables.keys():
        enabled = saved_reaction_judgments(payload)
        for name in optional:
            group = Path(name).stem
            if group in enabled:
                tables[name] = judgment_tables(payload, judgment=group)[group]
    return tables, existing - tables.keys()


def stale_views(payload: dict, directory: Path) -> tuple[str, ...]:
    tables, extra = _candidate_tables_at(payload, directory)
    changed = {
        name
        for name, expected in tables.items()
        if not (directory / name).is_file()
        or (directory / name).read_bytes() != expected.encode("utf-8")
    }
    return tuple(sorted(extra | changed))


def write_candidate_tables(directory: Path, payload: dict) -> None:
    """Publish candidate tables from a validated result without mixing different stages."""
    tables, extra = _candidate_tables_at(payload, directory)
    if extra:
        raise ValueError(
            f"output contains tables outside this result: {', '.join(sorted(extra))}; "
            "choose a separate output directory"
        )
    write_tables(directory, tables)


def publish_dnt(
    payload: dict,
    request: dict,
    result_directory: Path,
    run_directory: Path | None,
    *,
    out: Path | None = None,
) -> tuple[list[Path], int]:
    """Place independent DNT selections beside their candidate result or run delivery."""
    scope = view_scope(request.get("scope"), has_delivery="delivery" in payload)
    base = result_directory
    if scope == "delivered":
        base = (run_directory or result_directory) / "delivered"
    filters = {key: value for key, value in request.items() if key != "scope"}
    if filters:
        base /= "filtered" if scope == "delivered" else "selection"
    return write_dnt(
        out or base / query_name("dnt", filters),
        payload,
        reactions=filter_reactions(payload, filters, scope) if filters else None,
        selection=filter_label(filters),
        scope=scope,
    )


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


def write_selection_tables(directory: Path, payload: dict) -> None:
    """Publish the selection and delivered-reaction indexes from the saved decision."""
    write_tables(
        directory,
        {
            "selection.csv": selection_table(payload),
            "delivered/reactions.csv": reaction_table(
                payload, reactions=scoped_reactions(payload, "delivered")
            ),
        },
    )


def write_family_tables(directory: Path, payload: dict) -> None:
    """Rebuild the complete family report from an analysis or run result."""
    write_tables(directory, family_tables(payload))


def csv_views(payload: dict) -> dict[str, str]:
    """Project the canonical scientific result into the candidate CSV tables."""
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
