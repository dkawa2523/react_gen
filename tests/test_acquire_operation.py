"""Configured acquisition reports production separately from failed searches."""

import hashlib
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from acquire import atoms, chemicals, cli, download, operation, pubchem
from acquire.sources import capabilities, supports
from reactgen import yamlio
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog


def test_shared_cccbdb_live_page_has_one_complete_acquisition(tmp_path, monkeypatch):
    adapter = "cccbdb"
    from acquire import cccbdb, http

    body = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_bytes()
    response = http.Response(
        cccbdb.LIST_URL,
        body,
        (http.Attempt(1, cccbdb.LIST_URL, 200, "ok", "", "2026-11-22T00:00:00Z", body=body),),
    )
    monkeypatch.setattr(http, "get", lambda *_args, **_kwargs: response)
    result = operation.run(adapter, {"species": ["Ar@ground"]}, tmp_path / adapter)
    assert any(attempt.status == "produced" for attempt in result.attempts)
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    acquisition = document["acquisition"]
    assert document["source"]["acquisition"] == acquisition
    assert (result.artifacts["snapshot"].parent / acquisition["raw_path"]).read_bytes() == body
    assert acquisition["http_attempts"][0]["status"] == 200


def test_source_attempts_are_saved_when_no_record_is_found(tmp_path):
    source = tmp_path / "empty.yaml"
    source.write_text("phase: gas\nspecies: []\n", encoding="utf-8")
    result = operation.run(
        "nasa",
        {"species": ["Ar"], "file": source},
        tmp_path / "out",
        (DataRequest("Ar@ground", "thermochemical_model"),),
    )
    assert result.attempts[0].status == "not_found"
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []
    saved = yamlio.load(result.artifacts["attempts"].read_bytes())["attempts"]
    assert saved == [result.attempts[0].document()]


@pytest.mark.parametrize(
    ("identity", "status"),
    [
        (
            pubchem.Identity("Ar", error="no PubChem entry (HTTP 404)", attempt_status="not_found"),
            "not_found",
        ),
        (
            pubchem.Identity(
                "Ar",
                error="identity request failed: HTTPError: HTTP Error 429",
                attempt_status="failed",
            ),
            "failed",
        ),
        (
            pubchem.Identity(
                "Ar",
                matches=2,
                error="ambiguous PubChem identity: 2 matches",
                attempt_status="identity_unresolved",
            ),
            "identity_unresolved",
        ),
    ],
)
def test_absence_transport_failure_and_ambiguous_identity_are_distinct(
    tmp_path, monkeypatch, identity, status
):
    monkeypatch.setattr(pubchem, "fetch", lambda _: [identity])
    result = operation.run(
        "pubchem", {"species": ["Ar"]}, tmp_path, (DataRequest("Ar@ground", "mass_amu"),)
    )
    assert result.attempts[0].status == status
    assert result.artifacts["identity"].is_file()
    assert result.artifacts["snapshot"].parent == tmp_path


def test_unsupported_quantity_does_not_query_the_source(tmp_path, monkeypatch):
    def unexpected(_):
        raise AssertionError("unsupported quantity must not start acquisition")

    monkeypatch.setattr(atoms, "fetch", unexpected)
    result = operation.run(
        "atoms", {"species": ["Ar"]}, tmp_path, (DataRequest("Ar@ground", "delta_g_eV"),)
    )
    assert result.attempts[0].status == "not_supported"


def test_atomic_request_uses_canonical_target_without_approving_the_source(tmp_path, monkeypatch):
    received = []

    def acquire(symbols):
        assert symbols == ["Ar"]
        received.append(symbols)
        return [atoms.Atom("Ar", ionization_eV=15.76)]

    monkeypatch.setattr(atoms, "fetch", acquire)
    result = operation.run(
        "atoms", {}, tmp_path, (DataRequest("Ar@ground", "ionization_energy_eV"),)
    )
    assert result.attempts[0].status == "produced"
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert record.properties["ionization_energy_eV"].tier == "imported"
    assert record.properties["ionization_energy_eV"].definition == "atomic"
    standalone = tmp_path / "standalone"
    assert cli.main(["atoms", "Ar", "--out", str(standalone)]) == 0
    assert EvidenceCatalog.load_paths((standalone / "snapshot.yaml",)).state_records == (record,)
    before = result.artifacts["snapshot"].read_bytes()
    calls = len(received)
    with pytest.raises(ValueError, match="new or empty"):
        operation.run("atoms", {}, tmp_path, (DataRequest("Ar@ground", "ionization_energy_eV"),))
    assert len(received) == calls
    assert result.artifacts["snapshot"].read_bytes() == before


def test_inline_species_and_species_file_share_the_same_acquisition(tmp_path, monkeypatch):
    monkeypatch.setattr(atoms, "fetch", lambda _: [atoms.Atom("F", affinity_eV=3.4)])
    species = tmp_path / "species.yaml"
    species.write_text("states: [{id: F}]\n", encoding="utf-8")
    first = operation.run("atoms", {"species": ["F"]}, tmp_path / "inline")
    second = operation.run("atoms", {"species": species}, tmp_path / "file")
    assert first.attempts == second.attempts
    assert first.artifacts["snapshot"].read_bytes() == second.artifacts["snapshot"].read_bytes()


def test_unknown_adapter_is_an_input_error_without_acquisition_artifacts(tmp_path: Path):
    with pytest.raises(ValueError, match="no executable source adapter"):
        operation.run("unimplemented", {}, tmp_path, (DataRequest("Ar@ground", "mass_amu"),))
    assert list(tmp_path.iterdir()) == []


def test_download_artifact_can_be_converted_without_claiming_scientific_production(
    tmp_path, monkeypatch
):
    body = (
        b"phase: gas\nspecies:\n- name: Ar\n  composition: {Ar: 1}\n"
        b"  thermo: {model: NASA7, temperature-ranges: [200, 1000], "
        b"data: [[2.5, 0, 0, 0, 0, 0, 0]]}\n"
    )
    url = "https://example.invalid/RATE.txt"
    catalog = tmp_path / "sources.yaml"
    catalog.write_text(
        yamlio.dump({"sources": [{"source_id": "rates", "file": url, "format": "yaml"}]}),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *_: download.Fetched(url, body, hashlib.sha256(body).hexdigest()),
    )
    result = operation.run(
        "fetch",
        {"source_id": "rates", "catalog": catalog},
        tmp_path / "download",
        (DataRequest("Ar@ground", "mass_amu"),),
    )
    assert result.artifacts["file"].read_bytes() == body
    assert result.artifacts["acquisition"].is_file()
    assert [(item.quantity, item.status) for item in result.attempts] == [
        ("source_file", "produced"),
        ("mass_amu", "not_supported"),
    ]
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []
    converted = operation.run(
        "nasa", {"file": result.artifacts["file"], "species": ["Ar"]}, tmp_path / "convert"
    )
    assert any(item.status == "produced" for item in converted.attempts)
    document = yamlio.load(converted.artifacts["snapshot"].read_bytes())
    assert document["acquisition"]["source_manifest"]["requested_url"] == url


@pytest.mark.parametrize("status", ["not_found", "failed", "not_supported"])
def test_download_failures_retain_outcomes_without_a_file(tmp_path, monkeypatch, status):
    entry = {"source_id": "manual"}
    if status != "not_supported":
        entry["file"] = "https://example.invalid/missing.txt"
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(yamlio.dump({"sources": [entry]}), encoding="utf-8")
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *_: download.Fetched(entry["file"], error="unavailable", attempt_status=status),
    )
    result = operation.run(
        "fetch", {"source_id": "manual", "catalog": catalog}, tmp_path / "download"
    )
    assert [(item.quantity, item.status) for item in result.attempts] == [("source_file", status)]
    assert "file" not in result.artifacts
    saved = yamlio.load(result.artifacts["attempts"].read_bytes())["attempts"]
    assert saved == [result.attempts[0].document()]


def test_download_original_is_retained_by_explicit_thermodynamic_import(tmp_path, monkeypatch):
    body = (
        b"phase: gas\nspecies:\n- name: Ar\n  composition: {Ar: 1}\n"
        b"  thermo: {model: NASA7, temperature-ranges: [200, 1000], "
        b"data: [[2.5, 0, 0, 0, 0, 0, 0]]}\n"
    )
    url = "https://example.invalid/rates.txt"
    rights = {"status": "check_original", "notice": "synthetic source notice"}
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(
        yamlio.dump(
            {"sources": [{"source_id": "release", "file": url, "format": "yaml", "rights": rights}]}
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *_: download.Fetched(url, body, hashlib.sha256(body).hexdigest()),
    )
    downloaded = operation.run(
        "fetch", {"catalog": catalog, "source_id": "release"}, tmp_path / "download"
    )
    result = operation.run(
        "nasa",
        {"file": downloaded.artifacts["file"], "species": ["Ar"]},
        tmp_path / "provider",
    )
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert document["records"]
    assert any(
        item.quantity == "thermochemical_model" and item.status == "produced"
        for item in result.attempts
    )
    assert (
        result.artifacts["snapshot"].parent / document["acquisition"]["raw_path"]
    ).read_bytes() == body
    assert document["acquisition"]["source_manifest"]["rights"] == rights
    assert downloaded.artifacts["file"].read_bytes() == body


def test_chemkin_requires_the_local_original_before_publication(tmp_path):
    output = tmp_path / "snapshot"
    with pytest.raises(ValueError, match="explicit local source file"):
        operation.run("chemkin", {}, output)
    assert not output.exists()


def test_source_capabilities_separate_acquisition_from_supported_quantity_evaluation():
    thermo = capabilities("chemicals")
    assert "enthalpy_formation_eV" in thermo.queryable
    assert "entropy_J_mol_K" in thermo.raw_only
    assert supports("atoms", DataRequest("Ar@ground", "ionization_energy_eV", definition="atomic"))
    assert not supports(
        "atoms", DataRequest("Ar@ground", "ionization_energy_eV", definition="vertical")
    )
    assert not supports("atoms", DataRequest("Ar@ground;phase=solid", "ionization_energy_eV"))
    assert not supports("atoms", DataRequest("N2@ground", "ionization_energy_eV"))
    assert supports("pubchem", DataRequest("Ar@ground", "mass_amu"))
    assert capabilities("atct") is None
    assert not supports("atct", DataRequest("Ar@ground", "enthalpy_formation_eV"))


def test_chemicals_batches_requested_quantities_for_each_target(tmp_path, monkeypatch):
    received = []

    def values(names, compositions, *, quantities):
        received.append((names, quantities))
        return [
            chemicals.Chemical(
                name,
                cas=f"fixture-{name}",
                dipole_D=0,
                enthalpy_eV=1,
                enthalpy_method="fixture",
                identity={"composition": compositions[name]},
            )
            for name in names
        ]

    monkeypatch.setattr(chemicals, "fetch", values)
    requests = tuple(
        DataRequest(target, quantity)
        for target in ("Ar@ground", "F@ground")
        for quantity in ("dipole_moment_D", "enthalpy_formation_eV")
    )
    result = operation.run("chemicals", {}, tmp_path, requests)
    assert received == [(["Ar", "F"], frozenset({"dipole_moment_D", "enthalpy_formation_eV"}))]
    assert all(attempt.status == "produced" for attempt in result.attempts)
    records = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records
    for record in records:
        expected = "molecular" if "dipole_moment_D" in record.properties else "thermo"
        assert record.provenance.provider == "chemicals"
        assert record.provenance.source_type == expected


def test_package_requests_do_not_import_other_targets_quantities(tmp_path, monkeypatch):
    requested = []

    def values(names, compositions, *, quantities):
        requested.extend((name, quantities) for name in names)
        return [
            chemicals.Chemical(
                name,
                dipole_D=0,
                enthalpy_eV=1,
                identity={"composition": compositions[name]},
            )
            for name in names
        ]

    monkeypatch.setattr(chemicals, "fetch", values)
    result = operation.run(
        "chemicals",
        {},
        tmp_path,
        (
            DataRequest("Ar@ground", "dipole_moment_D"),
            DataRequest("F@ground", "enthalpy_formation_eV"),
        ),
    )
    assert requested == [
        ("Ar", frozenset({"dipole_moment_D"})),
        ("F", frozenset({"enthalpy_formation_eV"})),
    ]
    records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    assert {(row["species"], row["property"]) for row in records} == {
        ("Ar@ground", "dipole_moment_D"),
        ("F@ground", "enthalpy_formation_eV"),
    }
    assert all(attempt.status == "produced" for attempt in result.attempts)


def test_package_tables_share_identity_without_sharing_their_quantity_reference(
    tmp_path, monkeypatch
):
    searches = []

    def cas_from_any(name):
        searches.append(name)
        return "fixture-argon"

    monkeypatch.setitem(
        sys.modules,
        "chemicals",
        SimpleNamespace(
            __version__="fixture",
            dipole=SimpleNamespace(dipole_moment=lambda **kwargs: 0),
            lennard_jones=None,
            Hfg_methods=lambda cas: ["ATCT_G"],
            Hfg=lambda cas, method: 96485.33212,
            S0g_methods=lambda cas: (_ for _ in ()).throw(AssertionError("unrequested entropy")),
            S0g=None,
        ),
    )
    monkeypatch.setitem(
        sys.modules,
        "chemicals.identifiers",
        SimpleNamespace(
            CAS_from_any=cas_from_any,
            search_chemical=lambda cas: SimpleNamespace(formula="Ar"),
        ),
    )
    result = operation.run(
        "chemicals",
        {"citation": "synthetic tables"},
        tmp_path,
        (
            DataRequest("Ar@ground", "dipole_moment_D"),
            DataRequest("Ar@ground", "enthalpy_formation_eV"),
        ),
    )
    assert searches == ["Ar"]
    assert {attempt.status for attempt in result.attempts} == {"produced"}
    records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    by_quantity = {record["property"]: record for record in records}
    assert by_quantity["dipole_moment_D"]["value"] == 0
    assert "collection" not in by_quantity["dipole_moment_D"]["source"]
    enthalpy = by_quantity["enthalpy_formation_eV"]
    assert enthalpy["value"] == pytest.approx(1)
    assert enthalpy["source"]["collection"] == "ATCT_G"
    assert enthalpy["formation_reference"] == {
        "temperature_K": 298.15,
        "basis": "standard_elements",
    }


def test_package_projection_for_a_new_quantity_is_a_distinct_operation():
    first = DataRequest("Ar@ground", "dipole_moment_D")
    second = DataRequest(
        "Ar@ground",
        "enthalpy_formation_eV",
        reference={"temperature_K": 0, "basis": "standard_elements"},
    )
    jobs, blocked = operation.prepare_jobs("chemicals", (first,), {})
    later, pending = operation.prepare_jobs("chemicals", (second,), {})
    assert not blocked
    assert not pending
    # chemicals uses different tables for these requests; reusing the first
    # operation cannot supply the later output, even for the same particle.
    assert jobs[0].key != later[0].key
    combined, _ = operation.prepare_jobs("chemicals", (first, second), {})
    reordered, _ = operation.prepare_jobs("chemicals", (second, first), {})
    assert combined[0].key == reordered[0].key


@pytest.mark.parametrize("changed", ["page", "manifest", "added_manifest", "http_original"])
def test_prepared_local_source_rejects_changed_consumed_inputs(tmp_path, changed):
    page = tmp_path / "page.html"
    body = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_bytes()
    page.write_bytes(body)
    original = tmp_path / "upstream.bin"
    original.write_bytes(b"original HTTP response")
    manifest = {
        "file": page.name,
        "sha256": hashlib.sha256(body).hexdigest(),
        "collection": "synthetic source",
        "http_attempts": [
            {
                "acquisition": {
                    "raw_path": original.name,
                    "sha256": hashlib.sha256(original.read_bytes()).hexdigest(),
                }
            }
        ],
    }
    sidecar = tmp_path / "acquisition.yaml"
    if changed != "added_manifest":
        sidecar.write_text(yamlio.dump(manifest), encoding="utf-8")
    requests = (DataRequest("Ar@ground", "polarizability_A3"),)
    jobs, blocked = operation.prepare_jobs("cccbdb", requests, {"page": str(page)})
    assert not blocked
    if changed == "page":
        page.write_bytes(body.replace(b"9.25", b"9.75"))
        manifest["sha256"] = hashlib.sha256(page.read_bytes()).hexdigest()
    elif changed == "http_original":
        original.write_bytes(b"different HTTP response")
        manifest["http_attempts"][0]["acquisition"]["sha256"] = hashlib.sha256(
            original.read_bytes()
        ).hexdigest()
    else:
        manifest["collection"] = "changed collection"
    sidecar.write_text(yamlio.dump(manifest), encoding="utf-8")
    later, _ = operation.prepare_jobs("cccbdb", requests, {"page": str(page)})
    assert jobs[0].key != later[0].key
    assert jobs[0].input_keys != later[0].input_keys
    with pytest.raises(ValueError, match="prepared acquisition inputs changed"):
        operation.execute_job(jobs[0], tmp_path / "output")
    assert not (tmp_path / "output" / "snapshot.yaml").exists()


def test_prepared_local_source_consumes_the_verified_copy(tmp_path, monkeypatch):
    from acquire import cccbdb

    page = tmp_path / "page.html"
    body = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_bytes()
    page.write_bytes(body)
    jobs, _ = operation.prepare_jobs(
        "cccbdb", (DataRequest("Ar@ground", "polarizability_A3"),), {"page": str(page)}
    )
    acquire = cccbdb.acquire

    def mutate_original_then_acquire(inputs, requests, out):
        page.write_bytes(body.replace(b"9.25", b"9.75"))
        return acquire(inputs, requests, out)

    monkeypatch.setattr(cccbdb, "acquire", mutate_original_then_acquire)
    result = operation.execute_job(jobs[0], tmp_path / "output")
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert record.properties["polarizability_A3"].value == 9.25
    saved = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert (
        result.artifacts["snapshot"].parent / saved["acquisition"]["raw_path"]
    ).read_bytes() == body


def test_prepared_source_preserves_matching_manifest_and_http_originals(tmp_path):
    page = tmp_path / "page.html"
    body = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_bytes()
    page.write_bytes(body)
    upstream = tmp_path / "http" / "response.bin"
    upstream.parent.mkdir()
    upstream.write_bytes(b"upstream original")
    manifest = {
        "file": page.name,
        "sha256": hashlib.sha256(body).hexdigest(),
        "collection": "synthetic collection",
        "http_attempts": [
            {
                "acquisition": {
                    "raw_path": "http/response.bin",
                    "sha256": hashlib.sha256(upstream.read_bytes()).hexdigest(),
                }
            }
        ],
    }
    (tmp_path / "acquisition.yaml").write_text(yamlio.dump(manifest), encoding="utf-8")
    jobs, _ = operation.prepare_jobs(
        "cccbdb", (DataRequest("Ar@ground", "polarizability_A3"),), {"page": str(page)}
    )
    result = operation.execute_job(jobs[0], tmp_path / "output")
    saved = yamlio.load(result.artifacts["snapshot"].read_bytes())
    acquisition = saved["acquisition"]
    assert acquisition["source_manifest"] == manifest
    reference = acquisition["http_attempts"][0]["acquisition"]
    assert (
        result.artifacts["snapshot"].parent / reference["raw_path"]
    ).read_bytes() == upstream.read_bytes()


def test_prepared_species_file_owns_only_the_requested_entry(tmp_path):
    species = tmp_path / "species.yaml"
    species.write_text("states: [{id: Ar}, {id: F}]\n", encoding="utf-8")
    requests = (DataRequest("Ar@ground", "ionization_energy_eV"),)
    jobs, _ = operation.prepare_jobs("atoms", requests, {"species": species})
    species.write_text("states: [{id: Ar}, {id: He}]\n", encoding="utf-8")
    later, _ = operation.prepare_jobs("atoms", requests, {"species": species})
    assert jobs[0].key == later[0].key
