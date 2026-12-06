"""A catalog chooses an unambiguous acquisition source, without approving it."""

import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import pytest

from acquire import download
from acquire.cli import main
from reactgen import yamlio


@pytest.mark.parametrize(
    "document",
    [
        [],
        {"sources": "not-a-list"},
        {"sources": ["not-a-mapping"]},
        {"sources": [{"source_id": 1}]},
        {"sources": [{"source_id": "one", "file": 1}]},
        {"sources": [{"source_id": "one"}, {"source_id": "one"}]},
        {"sources": [{"source_id": "one", "executable": True}]},
        {"schema_version": 1, "sources": []},
    ],
)
def test_invalid_catalog_is_rejected_before_external_access(tmp_path, monkeypatch, document):
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(yamlio.dump(document), encoding="utf-8")

    def forbidden(*args):
        raise AssertionError("invalid catalog must not access the network")

    monkeypatch.setattr(download, "fetch", forbidden)
    assert main(["fetch", "one", "--catalog", str(catalog), "--out", str(tmp_path / "out")]) == 2
    assert not (tmp_path / "out").exists()


def test_sources_reads_the_installed_catalog_without_network(tmp_path, monkeypatch, capsys) -> None:
    def forbidden(*args):
        raise AssertionError("source inventory must be local")

    monkeypatch.setattr(download, "fetch", forbidden)
    monkeypatch.chdir(tmp_path)
    assert main(["sources"]) == 0
    document = yamlio.load(capsys.readouterr().out)
    assert document["schema_version"] == 3
    assert any(entry["source_id"] == "asd" for entry in document["sources"])
    assert main(["sources", "--for", "Ar", "electronic_state_assignment"]) == 0
    assert [row["source_id"] for row in yamlio.load(capsys.readouterr().out)["sources"]] == ["asd"]
    assert main(["sources", "--for", "N2", "electronic_state_assignment"]) == 0
    assert yamlio.load(capsys.readouterr().out)["sources"] == []


def test_capabilities_do_not_load_adapters_and_load_only_the_selected_source(tmp_path):
    code = """
import sys
from acquire import operation
from acquire.sources import SOURCES, capabilities, load_adapter
modules = {f'acquire.{name}' for name in SOURCES}
assert not (modules & sys.modules.keys())
assert capabilities('atoms') is not None
assert load_adapter('atoms').__name__ == 'acquire.atoms'
assert modules & sys.modules.keys() == {'acquire.atoms'}
"""
    subprocess.run(  # noqa: S603
        [sys.executable, "-B", "-c", code],
        cwd=tmp_path,
        env=os.environ | {"PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")},
        check=True,
    )


@pytest.mark.parametrize(
    "url",
    [
        "https://example.invalid/acquisition.yaml",
        "https://example.invalid/snapshot.yaml",
        "https://example.invalid/attempts.yaml",
        "https://example.invalid/download?file=thermo.csv",
    ],
)
def test_download_names_cannot_overwrite_public_outputs_or_use_url_query(
    tmp_path, monkeypatch, url
):
    body = b"x,y\n1,2\n"
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(
        yamlio.dump({"sources": [{"source_id": "original", "file": url, "format": "csv"}]}),
        encoding="utf-8",
    )
    monkeypatch.setattr(download, "fetch", lambda *_: download.Fetched(url, body))
    output = tmp_path / "download"
    assert main(["fetch", "original", "--catalog", str(catalog), "--out", str(output)]) == 0
    manifest = yamlio.load((output / "acquisition.yaml").read_bytes())
    original = output / manifest["file"]
    assert original.name == "original.bin"
    assert original.read_bytes() == body
    assert manifest["sha256"] == sha256(original.read_bytes()).hexdigest()
    assert manifest["requested_url"] == url
