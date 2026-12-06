"""Acquisition declarations survive conversion and scientific-record storage."""

import hashlib
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from pathlib import Path
from threading import Event

import pytest
import yaml

from acquire import download, snapshot
from acquire.cli import main
from reactgen import adopt, export, ingest
from reactgen.case import Case, Screening
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import state_record_payload
from reactgen.registry import Registry
from reactgen.scientific_assets import (
    ScientificAsset,
    ScientificAssetCopy,
    scientific_assets,
    sha256_file,
    verified_asset,
    write_asset_content,
)

NASA = """phase: gas
species:
- name: Ar
  composition: {Ar: 1}
  thermo:
    model: NASA7
    temperature-ranges: [200, 1000]
    data: [[2.5, 0, 0, 0, 0, 0, 0]]
"""


def write_yaml(path: Path, document: dict | list) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(document, sort_keys=False), encoding="utf-8")
    return path


def captured_input(path: Path) -> dict:
    data = snapshot.input_acquisition(path)
    return {"input_data": data, "raw_pages": snapshot.acquisition_pages(path, data[1])}


def manifest_for(raw: Path) -> dict:
    return {
        "file": raw.name,
        "source_id": "download-route",
        "provider": "declared-upstream",
        "collection": "declared-collection",
        "release": "declared-release",
        "requested_url": "https://example.invalid/request",
        "final_url": "https://example.invalid/final",
        "retrieved_at": "2026-10-12T01:02:03+00:00",
        "sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
        "raw_path": "original-storage/location",
    }


def registry(tmp_path: Path) -> Path:
    root = tmp_path / "registry"
    write_yaml(
        root / "species" / "Ar.yaml",
        {"id": "Ar", "composition": {"Ar": 1}, "phase": "gas"},
    )
    for family, projectile in (("electron", "e"), ("neutral", "Ar")):
        products = [{"species": "Ar", "n": 2}]
        if projectile == "e":
            products = [{"species": "e"}, {"species": "Ar"}]
        write_yaml(
            root / "reactions" / family / "pair.yaml",
            {
                "pair": {"family": family, "projectile": projectile, "target": "Ar"},
                "channels": [
                    {
                        "id": f"{family}-elastic",
                        "type": "elastic",
                        "reactants": [{"species": projectile}, {"species": "Ar"}],
                        "products": products,
                    }
                ],
            },
        )
    return root


def source_with_manifest_asset(tmp_path: Path) -> tuple[Path, bytes]:
    raw = tmp_path / "input.tsv"
    raw.write_bytes(b"source bytes")
    source = snapshot.write(
        tmp_path / "run",
        "state_property",
        {},
        [{"species": "Ar", "phase": "gas", "property": "mass_amu", "value": 40, "unit": "amu"}],
        **captured_input(raw),
    )
    manifest = write_yaml(source.parent / "manifest.yaml", manifest_for(raw)).read_bytes()
    document = yaml.safe_load(source.read_bytes())
    acquisition = document["source"]["acquisition"]
    assert "source_manifest" not in acquisition
    acquisition["manifest_asset"] = {
        "path": "manifest.yaml",
        "sha256": hashlib.sha256(manifest).hexdigest(),
    }
    write_yaml(source, document)
    return source, manifest


def test_raw_originals_are_verified_and_copied_without_whole_file_reads(tmp_path, monkeypatch):
    source, destination = tmp_path / "source", tmp_path / "destination"
    source.mkdir()
    originals = []
    for name in ("first.log", "second.log"):
        path = source / name
        with path.open("wb") as stream:
            for _ in range(8):
                stream.write(name.encode() * (128 * 1024))
        originals.append(ScientificAsset(name, sha256_file(path)))
    read_bytes = Path.read_bytes

    def bounded_read(path):
        if path in {source / asset.path for asset in originals}:
            pytest.fail("hashing or copying a raw original must stream it")
        return read_bytes(path)

    monkeypatch.setattr(Path, "read_bytes", bounded_read)
    for asset in originals:
        path, content = verified_asset(asset, source, {}, read_content=False)
        assert path == source / asset.path
        assert content is None
    copier = ScientificAssetCopy(source, destination)
    record = copier.portable({"calculation_assets": [asset.payload() for asset in originals]})
    for target, content in copier.files_for([record]).items():
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("wb") as stream:
            write_asset_content(stream, content)
    assert {sha256_file(destination / asset["path"]) for asset in record["calculation_assets"]} == {
        asset.sha256 for asset in originals
    }


def test_changed_original_during_adoption_cannot_publish_records(tmp_path, monkeypatch):
    source, _ = source_with_manifest_asset(tmp_path)
    document = yaml.safe_load(source.read_bytes())
    raw = source.parent / document["source"]["acquisition"]["raw_path"]
    root = registry(tmp_path)
    before = {path: path.read_bytes() for path in root.rglob("*") if path.is_file()}
    files_for = ScientificAssetCopy.files_for

    def change_before_copy(copier, records):
        result = files_for(copier, records)
        raw.write_bytes(b"changed after preparation")
        return result

    monkeypatch.setattr(ScientificAssetCopy, "files_for", change_before_copy)
    with pytest.raises(ValueError, match="checksum mismatch while copying"):
        adopt.adopt(source, root)
    assert {path: path.read_bytes() for path in root.rglob("*") if path.is_file()} == before
    assert not list(root.parent.glob(".adopt-*"))


def test_adoption_rejects_a_second_writer_and_allows_explicit_retry(tmp_path, monkeypatch):
    root = registry(tmp_path)
    sources = [
        write_yaml(
            tmp_path / f"source-{index}.yaml",
            {
                "state_records": {
                    "Ar@ground": [
                        {
                            "record_id": f"source-{index}",
                            "phase": "gas",
                            "properties": {"mass_amu": {"value": value, "unit": "amu"}},
                        }
                    ]
                }
            },
        )
        for index, value in enumerate((39.9, 40.0))
    ]
    prepared, release = Event(), Event()
    commit = adopt._commit_changes

    def pause_commit(root, changes):
        prepared.set()
        assert release.wait(10)
        commit(root, changes)

    monkeypatch.setattr(adopt, "_commit_changes", pause_commit)
    with ThreadPoolExecutor(max_workers=1) as pool:
        first = pool.submit(adopt.adopt, sources[0], root)
        assert prepared.wait(10)
        try:
            with pytest.raises(BlockingIOError, match="active writer"):
                adopt.adopt(sources[1], root)
        finally:
            release.set()
        assert first.result(timeout=10).values == 1
    assert adopt.adopt(sources[1], root).values == 1
    records = Registry.load(root).species["Ar"].records
    assert {record.properties["mass_amu"].value for record in records} == {39.9, 40.0}


def assert_originals_preserved(original: dict, stored: dict, root: Path, raw: bytes) -> None:
    """Only verified local storage references change; upstream declarations do not."""
    rebased = deepcopy(stored)
    acquisition = rebased["snapshot_source"]["acquisition"]
    before = original["snapshot_source"]["acquisition"]
    assert (root / acquisition["raw_path"]).read_bytes() == raw
    assert acquisition.pop("original_raw_path") == before["raw_path"]
    acquisition["raw_path"] = before["raw_path"]
    reference = acquisition.pop("manifest_asset")
    manifest = (root / reference["path"]).read_bytes()
    assert hashlib.sha256(manifest).hexdigest() == reference["sha256"]
    assert yaml.safe_load(manifest) == before["source_manifest"]
    if "manifest_asset" in before:
        acquisition["manifest_asset"] = before["manifest_asset"]
    assert rebased == original


@pytest.mark.parametrize("kind", ["cross_section", "rate_coefficient"])
def test_fetch_conversion_and_all_numeric_storage_routes_preserve_acquisition(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, kind: str
) -> None:
    payload = b"energy,value\n0,1e-20\n1,2e-20\n"
    checksum = hashlib.sha256(payload).hexdigest()
    source = {
        "source_id": "download-route",
        "provider": "declared-upstream",
        "collection": "declared-collection",
        "release": "declared-release",
        "file": "https://example.invalid/input.txt",
        "format": "csv",
    }
    catalog = write_yaml(tmp_path / "catalog.yaml", {"sources": [source]})
    monkeypatch.setattr(
        download,
        "fetch",
        lambda url, expect: download.Fetched("https://example.invalid/final.txt", payload),
    )
    fetched = tmp_path / "fetched"
    assert main(["fetch", "download-route", "--catalog", str(catalog), "--out", str(fetched)]) == 0
    manifest = yaml.safe_load((fetched / "acquisition.yaml").read_text(encoding="utf-8"))
    assert {name: manifest[name] for name in ("provider", "collection", "release")} == {
        name: source[name] for name in ("provider", "collection", "release")
    }
    work = tmp_path / "converted"
    input_path = fetched / manifest["file"]
    if kind == "cross_section":
        work.mkdir()
        asset = "curve.csv"
        (work / asset).write_text(
            "energy_eV,cross_section_m2\n0,1e-20\n1,2e-20\n", encoding="utf-8"
        )
        record = {
            "reaction": "e + Ar -> e + Ar",
            "type": "elastic",
            "form": "table",
            "unit": "m2",
            "independent_variable": "electron_energy",
            "observable": "momentum_transfer",
            "asset": asset,
        }
    else:
        record = {
            "reaction": "Ar + Ar -> 2 Ar",
            "type": "elastic",
            "form": "constant",
            "unit": "m3/s",
            "parameters": {"value": 1e-15},
        }
    snapshot.write(
        work,
        kind,
        {
            "provider": "declared-upstream",
            "collection": "declared-collection",
            "release": "declared-release",
        },
        [record],
        **captured_input(input_path),
    )
    document = yaml.safe_load((work / "snapshot.yaml").read_text(encoding="utf-8"))
    acquisition = document["acquisition"]
    assert acquisition["source_manifest"] == manifest
    assert acquisition["raw_path"] == f"raw/{checksum}/{input_path.name}"
    assert (work / acquisition["raw_path"]).read_bytes() == payload
    assert document["source"]["acquisition"] == acquisition

    direct = EvidenceCatalog.load_paths((work / "snapshot.yaml",)).reaction_records[0].datasets[0]
    assert direct.source_declaration["snapshot_source"]["acquisition"] == acquisition
    assert direct.tier == "imported"
    assert direct.provenance.collection == "declared-collection"
    assert direct.provenance.release == "declared-release"
    root = registry(tmp_path)
    export.write(
        tmp_path / "result", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(work / "snapshot.yaml", tmp_path / "result", overlay.parent).accepted == 1
    placed = next(iter(EvidenceCatalog.load_paths((overlay,)).overlay_datasets.values()))[0]
    assert_originals_preserved(
        direct.source_declaration, placed.source_declaration, overlay.parent, payload
    )
    assert adopt.adopt(overlay, root).values == 2
    saved = next(
        dataset
        for channels in Registry.load(root).channels.values()
        for channel in channels
        for dataset in channel.datasets
    )
    assert_originals_preserved(direct.source_declaration, saved.source_declaration, root, payload)
    assert saved.provenance == direct.provenance
    assert saved.tier == "imported"
    assert adopt.adopt(overlay, root).values == 0
    work.rename(tmp_path / "moved-source")
    fetched.rename(tmp_path / "moved-download")
    assert_originals_preserved(direct.source_declaration, saved.source_declaration, root, payload)


def test_state_declaration_and_original_manifest_paths_survive_adoption(tmp_path: Path) -> None:
    raw = tmp_path / "input.tsv"
    raw.write_text("original property declaration", encoding="utf-8")
    manifest = manifest_for(raw)
    write_yaml(raw.with_name("acquisition.yaml"), manifest)
    source = snapshot.write(
        tmp_path / "converted",
        "state_property",
        {"citation": "synthetic fixture"},
        [{"species": "Ar", "phase": "gas", "property": "mass_amu", "value": 40, "unit": "amu"}],
        **captured_input(raw),
    )
    direct = EvidenceCatalog.load_paths((source,)).state_records[0]
    acquisition = direct.source_declaration["snapshot_source"]["acquisition"]
    assert acquisition["source_manifest"] == manifest
    assert acquisition["raw_path"] == f"raw/{manifest['sha256']}/input.tsv"
    assert acquisition["source_manifest"]["raw_path"] == "original-storage/location"
    assert direct.provenance.provider == "declared-upstream"
    root = registry(tmp_path)
    export.write(
        tmp_path / "result", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, tmp_path / "result", overlay.parent).accepted == 1
    assert adopt.adopt(overlay, root).values == 1
    saved = Registry.load(root).species["Ar"].records[0]
    assert_originals_preserved(
        direct.source_declaration, saved.source_declaration, root, b"original property declaration"
    )
    assert saved.provenance == direct.provenance
    assert saved.existence == "unknown"


@pytest.mark.parametrize("via_ingest", [False, True])
def test_upstream_nasa_hash_is_preserved_without_becoming_a_local_asset(
    tmp_path, monkeypatch, via_ingest
):
    original = next(
        record
        for record in Registry.load(Path(__file__).resolve().parents[1] / "registry")
        .species["Ar"]
        .records
        if record.record_id == "NASA_TM4513_Cantera_3.2.0:Ar"
    )
    acquisition = original.source_declaration["acquisition"]
    assert "sha256" in acquisition
    assert "raw_path" not in acquisition
    source = write_yaml(
        tmp_path / "source" / "snapshot.yaml",
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "records": [
                state_record_payload(original) | {"record_id": original.provenance.record_id}
            ],
        },
    )
    source_bytes = source.read_bytes()
    incoming = EvidenceCatalog.load_paths((source,)).state_records[0]
    root = registry(tmp_path)
    destination = source
    if via_ingest:
        export.write(
            tmp_path / "result",
            analyze(
                Case("argon", ("Ar",), screening=Screening(families=(), layers=())),
                EvidenceCatalog.load_paths((root,)),
            ),
        )
    open_file = Path.open

    def checked_open(path, *args, **kwargs):
        assert path.name != acquisition["file"], "upstream metadata is not a local original"
        return open_file(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", checked_open)
    if via_ingest:
        destination = tmp_path / "staging" / "overlay.yaml"
        report = ingest.ingest(source, tmp_path / "result", destination.parent)
        assert report.accepted == 1
        assert not report.review
    assert adopt.adopt(destination, root).values == 1
    saved = Registry.load(root).species["Ar"].records[0]
    assert state_record_payload(saved) == state_record_payload(incoming)
    assert saved.source_declaration == original.source_declaration
    assert source.read_bytes() == source_bytes
    assert not (root / "assets").exists()
    assert not (destination.parent / "assets").exists()


@pytest.mark.parametrize("via_ingest", [False, True])
def test_explicit_manifest_asset_survives_without_inline_metadata(tmp_path, via_ingest):
    source, manifest = source_with_manifest_asset(tmp_path)
    root = registry(tmp_path)
    destination = source
    if via_ingest:
        export.write(
            tmp_path / "result",
            analyze(
                Case("argon", ("Ar",), screening=Screening(families=(), layers=())),
                EvidenceCatalog.load_paths((root,)),
            ),
        )
        destination = tmp_path / "staging" / "overlay.yaml"
        assert ingest.ingest(source, tmp_path / "result", destination.parent).accepted == 1
    assert adopt.adopt(destination, root).values == 1
    acquisition = (
        Registry.load(root)
        .species["Ar"]
        .records[0]
        .source_declaration["snapshot_source"]["acquisition"]
    )
    assert "source_manifest" not in acquisition
    reference = acquisition["manifest_asset"]
    assert (root / reference["path"]).read_bytes() == manifest
    assert reference["sha256"] == hashlib.sha256(manifest).hexdigest()
    assert (root / acquisition["raw_path"]).read_bytes() == b"source bytes"


@pytest.mark.parametrize("damage", ["bytes", "empty", "null"])
def test_invalid_manifest_asset_is_rejected_without_inline_metadata(tmp_path, damage):
    source, _ = source_with_manifest_asset(tmp_path)
    document = yaml.safe_load(source.read_bytes())
    acquisition = document["source"]["acquisition"]
    if damage == "bytes":
        (source.parent / acquisition["manifest_asset"]["path"]).write_bytes(b"changed manifest")
    else:
        acquisition["manifest_asset"] = {} if damage == "empty" else None
        write_yaml(source, document)
    root = registry(tmp_path)
    before = {path: path.read_bytes() for path in root.rglob("*") if path.is_file()}
    with pytest.raises(ValueError, match="acquisition manifest"):
        adopt.adopt(source, root)
    export.write(
        tmp_path / "result",
        analyze(
            Case("argon", ("Ar",), screening=Screening(families=(), layers=())),
            EvidenceCatalog.load_paths((root,)),
        ),
    )
    overlay = tmp_path / "staging" / "overlay.yaml"
    report = ingest.ingest(source, tmp_path / "result", overlay.parent)
    assert report.accepted == 0
    assert len(report.review) == 1
    assert "acquisition manifest" in report.review[0]["reason"]
    assert not (overlay.parent / "assets").exists()
    assert {path: path.read_bytes() for path in root.rglob("*") if path.is_file()} == before
    if damage != "bytes":
        declaration = {"source_declaration": document["source"]}
        with pytest.raises(ValueError, match="acquisition manifest"):
            scientific_assets(declaration)
        with pytest.raises(ValueError, match="acquisition manifest"):
            ScientificAssetCopy(source.parent, root).files_for([declaration])


def test_fetch_does_not_infer_provider_from_source_id(tmp_path: Path, monkeypatch) -> None:
    payload = b"x,y\n1,2\n"
    source = {
        "source_id": "arbitrary-source",
        "file": "https://example.invalid/data",
        "format": "csv",
    }
    catalog = write_yaml(tmp_path / "catalog.yaml", {"sources": [source]})
    monkeypatch.setattr(
        download,
        "fetch",
        lambda url, expect: download.Fetched(url, payload),
    )
    out = tmp_path / "out"
    assert main(["fetch", "arbitrary-source", "--catalog", str(catalog), "--out", str(out)]) == 0
    manifest = yaml.safe_load((out / "acquisition.yaml").read_text(encoding="utf-8"))
    assert not {"provider", "collection", "release"}.intersection(manifest)


def test_unrelated_file_manifest_is_not_adopted(tmp_path: Path) -> None:
    raw = tmp_path / "input.txt"
    raw.write_text("raw bytes", encoding="utf-8")
    manifest = manifest_for(raw) | {"file": "different.txt", "sha256": "0" * 64}
    write_yaml(raw.with_name("acquisition.yaml"), manifest)
    path = snapshot.write(tmp_path / "out", "state_property", {}, [], **captured_input(raw))
    document = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert "source_manifest" not in document["acquisition"]
    assert "provider" not in document["source"]
    before = {
        item.relative_to(path.parent): item.read_bytes()
        for item in path.parent.rglob("*")
        if item.is_file()
    }
    changed = snapshot.raw_input("another.txt", b"new source bytes")
    with pytest.raises(ValueError, match="snapshot"):
        snapshot.write(path.parent, "state_property", {}, [], input_data=changed)
    assert {
        item.relative_to(path.parent): item.read_bytes()
        for item in path.parent.rglob("*")
        if item.is_file()
    } == before


@pytest.mark.parametrize(
    "invalid",
    [
        [],
        {"file": "input.txt"},
        {"file": "input.txt", "sha256": "short"},
        {"file": "input.txt", "sha256": "0" * 64},
        {
            "status": "failed",
            "file": "input.txt",
            "sha256": hashlib.sha256(b"raw bytes").hexdigest(),
        },
    ],
)
def test_malformed_manifest_fails_before_snapshot_writes(tmp_path: Path, invalid) -> None:
    raw = tmp_path / "input.txt"
    raw.write_text("raw bytes", encoding="utf-8")
    write_yaml(raw.with_name("acquisition.yaml"), invalid)
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="manifest"):
        snapshot.write(out, "state_property", {}, [], **captured_input(raw))
    assert not out.exists()


def test_acquisition_rejects_reused_output_before_fetching(tmp_path: Path, monkeypatch) -> None:
    raw = tmp_path / "input.txt"
    raw.write_text(NASA, encoding="utf-8")
    write_yaml(raw.with_name("acquisition.yaml"), manifest_for(raw))
    out = tmp_path / "out"
    (out / "assets").mkdir(parents=True)
    (out / "assets" / "Ar_elastic_0.csv").write_bytes(b"existing asset")
    (out / "snapshot.yaml").write_bytes(b"existing snapshot")
    before = {path.relative_to(out): path.read_bytes() for path in out.rglob("*") if path.is_file()}
    monkeypatch.setattr(download, "fetch", lambda *_args, **_kwargs: pytest.fail("reused output"))
    species = write_yaml(tmp_path / "species.yaml", ["Ar"])
    assert main(["nasa", str(species), "--file", str(raw), "--out", str(out)]) == 2
    after = {path.relative_to(out): path.read_bytes() for path in out.rglob("*") if path.is_file()}
    assert after == before


def test_duplicate_manifest_declarations_fail_before_writes(tmp_path: Path) -> None:
    raw = tmp_path / "input.txt"
    raw.write_text("raw bytes", encoding="utf-8")
    raw.with_name("acquisition.yaml").write_text(
        f"file: input.txt\nfile: other.txt\nsha256: {'0' * 64}\n", encoding="utf-8"
    )
    out = tmp_path / "out"
    with pytest.raises(yaml.YAMLError, match="duplicate key"):
        snapshot.write(out, "state_property", {}, [], **captured_input(raw))
    assert not out.exists()


def test_thermodynamic_import_preserves_the_same_captured_bytes(tmp_path, monkeypatch) -> None:
    raw = tmp_path / "source.txt"
    original = NASA.encode()
    raw.write_bytes(original)
    capture = snapshot.input_acquisition

    def capture_before_change(path):
        captured = capture(path)
        path.write_bytes(original.replace(b"2.5", b"3.5"))
        return captured

    monkeypatch.setattr(snapshot, "input_acquisition", capture_before_change)
    out = tmp_path / "out"
    species = tmp_path / "analysis" / "result.yaml"
    export.write(species.parent, analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths(())))
    assert main(["nasa", str(species), "--file", str(raw), "--out", str(out)]) == 0
    document = yaml.safe_load((out / "snapshot.yaml").read_text(encoding="utf-8"))
    acquisition = document["acquisition"]
    assert acquisition["sha256"] == hashlib.sha256(original).hexdigest()
    assert (out / acquisition["raw_path"]).read_bytes() == original
    assert document["records"][0]["thermo"]["low"][0] == 2.5


def test_direct_adoption_keeps_raw_and_original_manifest_bytes_after_relocation(tmp_path):
    raw = tmp_path / "input.tsv"
    raw.write_bytes(b"original source table\n")
    manifest = manifest_for(raw)
    sidecar = write_yaml(raw.with_name("acquisition.yaml"), manifest)
    original_manifest = sidecar.read_bytes()
    source = snapshot.write(
        tmp_path / "run",
        "state_property",
        {"provider": "fixture"},
        [{"species": "Ar", "phase": "gas", "property": "mass_amu", "value": 40, "unit": "amu"}],
        **captured_input(raw),
    )
    incoming = EvidenceCatalog.load_paths((source,)).state_records[0]
    root = registry(tmp_path)
    before = {path: path.read_bytes() for path in root.rglob("*") if path.is_file()}
    assert adopt.adopt(source, root, dry_run=True).values == 1
    assert {path: path.read_bytes() for path in root.rglob("*") if path.is_file()} == before
    assert adopt.adopt(source, root).values == 1
    assert adopt.adopt(source, root).values == 0
    source.parent.rename(tmp_path / "moved-run")
    saved = Registry.load(root).species["Ar"].records[0]
    assert_originals_preserved(
        incoming.source_declaration, saved.source_declaration, root, raw.read_bytes()
    )
    acquisition = saved.source_declaration["snapshot_source"]["acquisition"]
    assert (root / acquisition["manifest_asset"]["path"]).read_bytes() == original_manifest
    assert saved.status == "imported"
    assert saved.existence == "unknown"


@pytest.mark.parametrize(
    "damage",
    [
        "missing",
        "checksum",
        "outside",
        "manifest",
        "raw_path_field",
        "checksum_field",
        "manifest_content",
        "manifest_path",
        "manifest_checksum",
        "empty_manifest",
        "null_manifest",
    ],
)
def test_invalid_acquisition_originals_prevent_any_registry_write(tmp_path, damage):
    raw = tmp_path / "input.tsv"
    raw.write_bytes(b"source bytes")
    write_yaml(raw.with_name("acquisition.yaml"), manifest_for(raw))
    source = snapshot.write(
        tmp_path / "run",
        "state_property",
        {},
        [{"species": "Ar", "phase": "gas", "property": "mass_amu", "value": 40, "unit": "amu"}],
        **captured_input(raw),
    )
    document = yaml.safe_load(source.read_bytes())
    acquisition = document["source"]["acquisition"]
    if damage == "outside":
        acquisition["raw_path"] = "../input.tsv"
        write_yaml(source, document)
    elif damage in {"raw_path_field", "checksum_field"}:
        acquisition.pop("raw_path" if damage == "raw_path_field" else "sha256")
        write_yaml(source, document)
    elif damage == "manifest_content":
        acquisition["source_manifest"]["release"] = "different release"
        write_yaml(source, document)
    elif damage in {"manifest_path", "manifest_checksum"}:
        acquisition["manifest_asset"].pop("path" if damage == "manifest_path" else "sha256")
        write_yaml(source, document)
    elif damage in {"empty_manifest", "null_manifest"}:
        acquisition["manifest_asset"] = {} if damage == "empty_manifest" else None
        write_yaml(source, document)
    else:
        reference = (
            acquisition["manifest_asset"]["path"]
            if damage == "manifest"
            else acquisition["raw_path"]
        )
        path = source.parent / reference
        if damage == "missing":
            path.unlink()
        else:
            path.write_bytes(b"changed original")
    root = registry(tmp_path)
    before = {path: path.read_bytes() for path in root.rglob("*") if path.is_file()}
    with pytest.raises(ValueError, match="acquisition"):
        adopt.adopt(source, root)
    assert {path: path.read_bytes() for path in root.rglob("*") if path.is_file()} == before


@pytest.mark.parametrize("retained_role", ["input_name", "original_raw_path", "manifest_asset"])
def test_relocated_original_cannot_become_metadata_by_dropping_its_raw_path(
    tmp_path, retained_role
):
    raw = tmp_path / "input.tsv"
    raw.write_bytes(b"source bytes")
    write_yaml(raw.with_name("acquisition.yaml"), manifest_for(raw))
    source = snapshot.write(
        tmp_path / "run",
        "state_property",
        {},
        [{"species": "Ar", "phase": "gas", "property": "mass_amu", "value": 40, "unit": "amu"}],
        **captured_input(raw),
    )
    root = registry(tmp_path)
    export.write(
        tmp_path / "result",
        analyze(
            Case("argon", ("Ar",), screening=Screening(families=(), layers=())),
            EvidenceCatalog.load_paths((root,)),
        ),
    )
    overlay = tmp_path / "staging" / "overlay.yaml"
    assert ingest.ingest(source, tmp_path / "result", overlay.parent).accepted == 1
    document = yaml.safe_load(overlay.read_bytes())
    declaration = document["state_records"]["Ar@ground"][0]["source_declaration"]
    acquisition = declaration["snapshot_source"]["acquisition"]
    acquisition.pop("raw_path")
    for role in {"input_name", "original_raw_path", "manifest_asset"} - {retained_role}:
        acquisition.pop(role)
    write_yaml(overlay, document)
    before = {path: path.read_bytes() for path in root.rglob("*") if path.is_file()}
    with pytest.raises(ValueError, match="acquisition raw asset path"):
        adopt.adopt(overlay, root)
    assert {path: path.read_bytes() for path in root.rglob("*") if path.is_file()} == before


def test_one_wrong_original_checksum_does_not_hide_another_valid_record(tmp_path):
    root = registry(tmp_path)
    export.write(
        tmp_path / "result", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    work = tmp_path / "source"
    work.mkdir()
    content = b"source table with independent records"
    (work / "table.txt").write_bytes(content)
    records = [
        {
            "species": "Ar",
            "phase": "gas",
            "record_id": identifier,
            "property": "mass_amu",
            "value": 40,
            "unit": "amu",
            "source_declaration": {"acquisition": {"raw_path": "table.txt", "sha256": digest}},
        }
        for identifier, digest in (
            ("invalid", "0" * 64),
            ("valid", hashlib.sha256(content).hexdigest()),
        )
    ]
    source = write_yaml(
        work / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "state_property", "records": records},
    )
    overlay = tmp_path / "staging" / "overlay.yaml"
    report = ingest.ingest(source, tmp_path / "result", overlay.parent)
    assert report.accepted == 1
    assert len(report.review) == 1
    saved = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    acquisition = saved.source_declaration["acquisition"]
    assert (overlay.parent / acquisition["raw_path"]).read_bytes() == content
