"""Publish one standalone figure or an integrity-checked offline report."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from reactgen.figures import render
from reactgen.view_request import FIGURES, query_name


@dataclass(frozen=True)
class FigureOutput:
    path: Path | None
    omissions: dict[str, str]


def _digest(value: object) -> str:
    return hashlib.sha256(
        json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def hash_file(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _renderer_version() -> str:
    root = Path(__file__).parent
    files = sorted(p for p in (root / "web").iterdir() if p.is_file())
    return _digest({p.name: hash_file(p) for p in [Path(render.__file__), *files]})


def _reuse(destination: Path, signature: str) -> FigureOutput:
    message = f"existing report is different or incomplete; choose a new --out: {destination}"
    manifest = destination / "assets" / "publication.json"
    if not manifest.is_file() or manifest.is_symlink():
        raise ValueError(message)
    try:
        record = json.loads(manifest.read_bytes())
    except (ValueError, UnicodeError) as error:
        raise ValueError(message) from error
    if not isinstance(record, dict) or record.get("signature") != signature:
        raise ValueError(message)
    if record.pop("checksum", None) != _digest(record):
        raise ValueError(message)
    entries = record.get("files")
    if not isinstance(entries, dict) or "index.html" not in entries:
        raise ValueError(message)
    for name, digest in entries.items():
        file = destination / name
        if (
            Path(name).is_absolute()
            or not file.resolve().is_relative_to(destination.resolve())
            or not file.is_file()
        ):
            raise ValueError(message)
        if hash_file(file) != digest:
            raise ValueError(message)
    return FigureOutput(destination / "index.html", record["omissions"])


def _report_artifacts(directory: Path, model: dict) -> dict[str, str]:
    initial = model["initial"]
    figures = render.render_figures(
        model, initial["ids"], initial, [k for k in FIGURES if k != "screening-outcomes"]
    )
    figures.update(
        render.render_figures(
            model, list(model["rows"]), {"scope": "candidates"}, ["screening-outcomes"]
        )
    )
    missing = {}
    for kind, result in figures.items():
        if result["svg"] is None:
            missing[kind] = result["reason"]
        else:
            (directory / f"{kind}.svg").write_text(result["svg"], encoding="utf-8", newline="\n")
    render.write_report_files(directory, model)
    return missing


def _publish_stage(stage: Path, destination: Path) -> None:
    if not destination.exists():
        stage.rename(destination)
        return
    # The user can request a single figure before requesting the standard report.
    # Install only our new files. index.html becomes visible after all its assets.
    guard = destination / ".publishing"
    guard.mkdir()
    installed = []
    try:
        if any(p.name not in {"queries", guard.name} for p in destination.iterdir()):
            raise FileExistsError(f"figure output already exists: {destination}")
        for child in sorted(stage.iterdir(), key=lambda p: p.name == "index.html"):
            target = destination / child.name
            child.rename(target)
            installed.append(target)
    except OSError:
        for file in reversed(installed):
            file.rename(stage / file.name)
        raise
    finally:
        guard.rmdir()


def _publish_directory(
    destination: Path,
    signature: str,
    source: str,
    build_artifacts: Callable[[Path], dict[str, str]],
) -> FigureOutput:
    if destination.is_dir() and any(p.name != "queries" for p in destination.iterdir()):
        return _reuse(destination, signature)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".figures-") as temporary:
        stage = Path(temporary) / "report"
        stage.mkdir()
        missing = build_artifacts(stage)
        assets = {
            p.relative_to(stage).as_posix(): hash_file(p)
            for p in sorted(stage.rglob("*"))
            if p.is_file()
        }
        record = {"signature": signature, "source": source, "files": assets, "omissions": missing}
        record["checksum"] = _digest(record)
        (stage / "assets").mkdir(exist_ok=True)
        (stage / "assets" / "publication.json").write_text(
            json.dumps(record, indent=2), encoding="utf-8"
        )
        try:
            _publish_stage(stage, destination)
        except FileExistsError:
            if destination.is_dir():
                return _reuse(destination, signature)
            raise
    return FigureOutput(destination / "index.html", missing)


def publish_report(destination: Path, model: dict) -> FigureOutput:
    signature = _digest([_renderer_version(), model])
    return _publish_directory(
        destination, signature, model["source"], lambda stage: _report_artifacts(stage, model)
    )


def publish_single(destination: Path, kind: str, model: dict, options: dict) -> FigureOutput:
    initial = model["initial"]
    result = render.render_figures(model, initial["ids"], initial, [kind], export_sheets=True)[kind]
    fmt = options.get("format", "svg")
    name = query_name(kind, {k: v for k, v in options.items() if k != "format"})
    if "sheets" in result:
        return _publish_directory(
            destination / f"{name}-{fmt}",
            _digest([_renderer_version(), model, fmt]),
            model["source"],
            lambda stage: render.write_sheets(stage, result["sheets"], fmt),
        )
    if result["svg"] is None:
        return FigureOutput(None, {kind: result["reason"]})
    content = render.svg_png(result["svg"]) if fmt == "png" else result["svg"].encode("utf-8")
    destination.mkdir(parents=True, exist_ok=True)
    file = destination / f"{name}.{fmt}"
    if name == kind and fmt == "svg" and (destination / "assets/publication.json").is_file():
        if file.is_file() and file.read_bytes() == content:
            return FigureOutput(file, {})
        raise ValueError(f"{file} belongs to a published report; choose a separate --out directory")
    temp = None
    try:
        with tempfile.NamedTemporaryFile(dir=destination, delete=False) as stream:
            temp = Path(stream.name)
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        temp.replace(file)
    finally:
        if temp:
            temp.unlink(missing_ok=True)
    return FigureOutput(file, {})
