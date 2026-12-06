"""Exercise the exported report and channel figures using saved selections."""

import json
import re
import shutil
import struct
import subprocess
from html import unescape
from pathlib import Path

import pytest

from reactgen import export
from reactgen.case import Case, Limits, Screening
from reactgen.evidence import EvidenceCatalog
from reactgen.figures.model import figure_model
from reactgen.figures.render import render_figures, svg_png, write_report_files
from reactgen.pipeline import analyze


def model(depth: int = 1, screening: Screening | None = None) -> dict:
    case = Case(
        "figures", ("Ar",), limits=Limits(max_depth=depth), screening=screening or Screening()
    )
    doc = export.document(analyze(case, EvidenceCatalog()))
    return figure_model(doc, "report", {}) | {"source": "saved-result-digest"}


def metadata(svg: str) -> dict:
    tag = re.search(r'<metadata id="reactgen-selection">([^<]*)</metadata>', svg)
    assert tag
    return json.loads(unescape(tag[1]))


@pytest.mark.skipif(shutil.which("node") is None, reason="optional Node figure renderer")
def test_scientific_figures_keep_the_requested_ids_when_values_are_sparse():
    data = model()
    ids = data["initial"]["ids"]
    chosen = [next(iter(data["science"]["endpoints"])), next(iter(data["science"]["missing"]))]
    results = render_figures(
        data,
        chosen,
        {"scope": "candidates"},
        ["state-network", "energy-profile", "screening-outcomes"],
    )
    assert set(chosen) < set(ids)
    for result in results.values():
        evidence = metadata(result["svg"])
        assert evidence["reaction_ids"] == chosen
        assert evidence["selected"] == result["total"] == 2
        assert evidence["source"] == data["source"]
    energy = results["energy-profile"]
    assert energy["mapped"] == 1
    assert sum(energy["omissions"].values()) == 1
    missing = render_figures(data, chosen[1:], {}, ["energy-profile"])["energy-profile"]
    assert not missing["svg"]
    assert missing["reason"]
    assert missing["mapped"] == 0
    with pytest.raises(ValueError, match="Unknown saved terminal reaction"):
        render_figures(
            data, ids, {"target": "Ar+@ground", "terminal_reaction": "absent"}, ["state-network"]
        )


@pytest.mark.skipif(shutil.which("node") is None, reason="optional Node figure renderer")
def test_paged_network_contains_every_selected_reaction_exactly_once(tmp_path: Path):
    from reactgen.figures.publish import publish_single

    data = model(depth=2)
    selected = data["initial"]["ids"][:53]
    data["initial"]["ids"] = selected
    out = publish_single(tmp_path, "reaction-network", data, {})
    assert out.path is not None
    assert out.path.name == "index.html"
    links = re.findall(r'<a href="([^"]+\.svg)">', out.path.read_text(encoding="utf-8"))
    assert len(links) > 1
    all_ids = []
    for i, url in enumerate(links, 1):
        fig = metadata((out.path.parent / url).read_text(encoding="utf-8"))
        assert fig["selected"] == len(selected)
        assert fig["shown"] < len(selected)
        assert fig["selection"]["sheet"] == i
        assert fig["selection"]["sheets"] == len(links)
        all_ids.extend(fig["reaction_ids"])
    assert sorted(all_ids) == sorted(selected)


@pytest.mark.skipif(shutil.which("node") is None, reason="optional Node figure renderer")
def test_network_png_rasterizes_the_graphviz_viewport():
    pytest.importorskip("resvg_py")
    data = model()
    svg = render_figures(data, data["initial"]["ids"], {}, ["state-network"])["state-network"][
        "svg"
    ]
    viewport = re.search(r'<svg width="([\d.]+)" height="([\d.]+)"', svg)
    assert viewport
    png = svg_png(svg)
    assert png.startswith(b"\x89PNG\r\n\x1a\n")
    width, height = struct.unpack(">II", png[16:24])
    assert (width, height) == pytest.approx([2 * float(x) for x in viewport.groups()], abs=2)


def test_offline_page_changes_population_and_reports_empty_selection(tmp_path: Path):
    chromium = shutil.which("chromium") or shutil.which("google-chrome")
    windows_chrome = Path("C:/Program Files/Google/Chrome/Application/chrome.exe")
    if not chromium and windows_chrome.is_file():
        chromium = str(windows_chrome)
    if not chromium:
        pytest.skip("optional headless Chromium")
    data = model(screening=Screening(layers=()))
    write_report_files(tmp_path, data)
    page = tmp_path / "index.html"
    # Run the public controls in an actual file:// page. The quantitative chart is
    # rendered synchronously from the local assets and does not need a server.
    checks = """<script>
    addEventListener("load", async () => {
      const el = id => document.getElementById(id);
      const evidence = () => document.querySelector("#outcomes-plot metadata");
      const count = () => JSON.parse(evidence().textContent).shown;
      const settle = () => new Promise(resolve => setTimeout(resolve, 20));
      await settle(); const baseline = count();
      const firstVerdict = el("rows").rows[0].cells[3].textContent;
      el("population").value = "selection"; el("population").dispatchEvent(new Event("change"));
      el("search").value = "no-such-channel"; el("search").dispatchEvent(new Event("input"));
      await settle();
      const empty = !el("outcomes-plot").querySelector("svg") && el("outcomes-plot-svg").hidden;
      el("reset").click(); await settle();
      const verification = document.createElement("output");
      verification.id = "verified";
      verification.textContent = JSON.stringify([baseline,empty,count(),firstVerdict]);
      document.body.append(verification);
    });</script>"""
    page.write_text(
        page.read_text(encoding="utf-8").replace("</body>", checks + "</body>"), encoding="utf-8"
    )
    proc = subprocess.run(  # noqa: S603 -- local Chromium with test-owned profile and URI
        [
            str(chromium),
            "--headless",
            "--no-sandbox",
            "--disable-gpu",
            "--disable-extensions",
            "--no-first-run",
            "--user-data-dir=" + str(tmp_path / "chrome"),
            "--dump-dom",
            "--virtual-time-budget=2500",
            page.as_uri() + "#outcomes",
        ],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=30,
    )
    result = re.search(r'<output id="verified">([^<]+)</output>', proc.stdout)
    assert result
    assert json.loads(result[1]) == [len(data["rows"]), True, len(data["rows"]), "成立"]
