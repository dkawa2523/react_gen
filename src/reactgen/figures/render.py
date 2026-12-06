"""Run the offline figure renderer. The Node runtime is used only for requested figures."""

from __future__ import annotations

import json
import shutil
import subprocess
from html import escape
from pathlib import Path

from reactgen.view_request import ViewSelectionError

WEB = Path(__file__).with_name("web")


def render_figures(
    model: dict, ids: list[str], options: dict, kinds: list[str], *, export_sheets: bool = False
) -> dict:
    """Render all requested kinds for one selection in one JS process."""
    node = shutil.which("node")
    if node is None:
        raise OSError("Figure export requires Node.js 18 or later. Install Node.js and retry.")
    request = {
        "model": model,
        "ids": ids,
        "options": options,
        "kinds": kinds,
        "exportSheets": export_sheets,
    }
    process = subprocess.run(  # noqa: S603 -- fixed host and executable, JSON on stdin
        [node, str(WEB / "host.cjs")],
        input=json.dumps(request, ensure_ascii=False, allow_nan=False),
        capture_output=True,
        encoding="utf-8",
        check=False,
    )
    if process.returncode == 2:
        raise ViewSelectionError(process.stderr.strip())
    if process.returncode:
        raise OSError(f"Cannot render figures: {process.stderr.strip()}")
    return json.loads(process.stdout)


def svg_png(svg: str) -> bytes:
    """Rasterize the same standalone SVG supplied to the browser."""
    try:
        from resvg_py import svg_to_bytes
    except ModuleNotFoundError as error:
        if error.name != "resvg_py":
            raise
        raise OSError("PNG export requires pip install 'plasma-reactgen[figures-png]'") from error
    return svg_to_bytes(svg_string=svg, zoom=2.0)


def write_report_files(directory: Path, model: dict) -> None:
    """Write a portable report inside the publisher's staging directory."""
    assets = directory / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(WEB / "index.html", directory / "index.html")
    for source in sorted(WEB.iterdir()):
        if source.suffix in {".js", ".css", ".txt"}:
            shutil.copyfile(source, assets / source.name)
    data = json.dumps(model, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    (assets / "data.js").write_text("globalThis.figureModel=" + data + ";\n", encoding="utf-8")


def write_sheets(stage: Path, sheets: list[dict], fmt: str) -> dict:
    """Write every reaction sheet and its linked index in a staged publication."""
    entries = []
    total = sum(sheet["count"] for sheet in sheets)
    for index, sheet in enumerate(sheets, 1):
        filename = f"sheet-{index:04d}.{fmt}"
        graphic = sheet["svg"]
        content = svg_png(graphic) if fmt == "png" else graphic.encode()
        (stage / filename).write_bytes(content)
        entries.append(
            f'<tr><td><a href="{filename}">Sheet {index}</a></td>'
            f"<td>{sheet['depth']}</td><td>{escape(sheet['family'])}</td>"
            f"<td>{sheet['count']}</td></tr>"
        )
    (stage / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        "<title>Species-reaction network</title><style>"
        "body{max-width:55rem;margin:3rem auto;font:1rem/1.5 system-ui;padding:0 1rem}"
        "table{text-align:left;border-collapse:collapse;width:100%}"
        "td,th{padding:.3rem .6rem;border-bottom:1px solid #cbd2d6}</style>"
        f"<h1>Species-reaction network</h1><p>{total} channels · {len(sheets)} sheets</p>"
        "<table><thead><tr><th>Figure</th><th>Search depth</th><th>Collision family</th>"
        "<th>Channels</th></tr></thead><tbody>" + "".join(entries) + "</tbody></table></html>",
        encoding="utf-8",
    )
    return {}
