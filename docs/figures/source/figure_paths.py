"""Locations shared by the figure scripts: every figure lives in its numbered folder."""

from pathlib import Path

FIGURES = Path(__file__).resolve().parents[1]
ROOT = FIGURES.parents[1]


def fixed_metadata(extension, **fields):
    """File metadata without timestamps, so that re-rendering gives identical files."""
    stamp = {"svg": {"Date": None}, "pdf": {"CreationDate": None}}.get(extension, {})
    return {**stamp, **fields}


def figure_path(stem, extension, output=None):
    """docs/figures/<stem>/<stem>.<extension>, or <output>/<stem>.<extension> when given."""
    folder = Path(output) if output else FIGURES / stem
    folder.mkdir(parents=True, exist_ok=True)
    return folder / f"{stem}.{extension}"
