"""Public figure output for a saved canonical result."""

from __future__ import annotations

from pathlib import Path

from reactgen.figures.model import figure_model
from reactgen.figures.publish import FigureOutput, publish_report, publish_single
from reactgen.view_request import KINDS, query_name, view_request


def _destination(root: Path, kind: str, request: dict) -> Path:
    figures = root / "figures"
    if kind == "report":
        return figures / "queries" / query_name(kind, request) if request else figures
    return figures / "queries"


def view(
    document: dict,
    root: Path,
    kind: str,
    *,
    source_hash: str,
    out: Path | None = None,
    **options: object,
) -> FigureOutput:
    """Publish a view with the digest of its saved result and an optional directory override."""
    if kind not in KINDS:
        raise ValueError(f"unknown figure kind: {kind!r}")
    query = view_request(kind, options, document["input"], has_delivery="delivery" in document)
    return publish_view(document, root, kind, query, source_hash, out)


def publish_view(
    document: dict, root: Path, kind: str, request: dict, source_hash: str, out: Path | None = None
) -> FigureOutput:
    """Render a bound figure request shared by the configured and saved-result entry points."""
    destination = out if out is not None else _destination(root, kind, request)
    model = figure_model(document, kind, request)
    model["source"] = source_hash
    if kind == "report":
        return publish_report(destination, model)
    return publish_single(destination, kind, model, request)
