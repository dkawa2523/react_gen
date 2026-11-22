"""Configured acquisition reports production separately from failed searches."""

import hashlib
from pathlib import Path

import pytest

from acquire import atoms, download, molecular, nasa, operation, pubchem, thermo
from acquire.sources import capabilities, supports
from reactgen import yamlio
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog


def test_source_attempts_are_saved_when_no_record_is_found(tmp_path, monkeypatch):
    monkeypatch.setattr(
        nasa,
        "fetch",
        lambda _: [nasa.Polynomial("Ar", error="no bundled fit", attempt_status="not_found")],
    )
    result = operation.run(
        "cantera",
        {"species": [{"id": "Ar"}]},
        tmp_path,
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


def test_unsupported_quantity_does_not_query_the_source(tmp_path, monkeypatch):
    def unexpected(_):
        raise AssertionError("unsupported quantity must not start acquisition")

    monkeypatch.setattr(atoms, "fetch", unexpected)
    result = operation.run(
        "mendeleev", {"symbols": ["Ar"]}, tmp_path, (DataRequest("Ar@ground", "delta_g_eV"),)
    )
    assert result.attempts[0].status == "not_supported"


def test_atomic_request_uses_canonical_target_without_approving_the_source(tmp_path, monkeypatch):
    def acquire(symbols):
        assert symbols == ["Ar"]
        return [atoms.Atom("Ar", ionization_eV=15.76)]

    monkeypatch.setattr(atoms, "fetch", acquire)
    result = operation.run(
        "mendeleev", {}, tmp_path, (DataRequest("Ar@ground", "ionization_energy_eV"),)
    )
    assert result.attempts[0].status == "produced"
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert record.properties["ionization_energy_eV"].tier == "imported"
    assert record.properties["ionization_energy_eV"].definition == "atomic"


def test_inline_species_and_species_file_share_the_same_acquisition(tmp_path, monkeypatch):
    monkeypatch.setattr(atoms, "fetch", lambda _: [atoms.Atom("F", affinity_eV=3.4)])
    species = tmp_path / "species.yaml"
    species.write_text("states: [{id: F}]\n", encoding="utf-8")
    first = operation.run("atoms", {"species": ["F"]}, tmp_path / "inline")
    second = operation.run("atoms", {"species": species}, tmp_path / "file")
    assert first.attempts == second.attempts
    assert first.artifacts["snapshot"].read_bytes() == second.artifacts["snapshot"].read_bytes()


def test_unknown_source_is_a_saved_unsupported_attempt(tmp_path: Path):
    result = operation.run("unimplemented", {}, tmp_path, (DataRequest("Ar@ground", "mass_amu"),))
    assert result.attempts[0].status == "not_supported"
    assert result.artifacts["attempts"].is_file()


def test_download_artifact_can_be_converted_without_claiming_scientific_production(
    tmp_path, monkeypatch
):
    body = b"1:CE:Ar+:O2:Ar:O2+:::1:1.00e-11:0.00:0.00:10:41000:M:A:2012\n"
    url = "https://example.invalid/RATE.txt"
    catalog = tmp_path / "sources.yaml"
    catalog.write_text(
        yamlio.dump({"sources": [{"source_id": "rates", "file": url, "format": "umist"}]}),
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
    converted = operation.run("umist", {"file": result.artifacts["file"]}, tmp_path / "convert")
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


def test_file_provider_downloads_and_converts_with_one_call(tmp_path, monkeypatch):
    body = b"1:CE:Ar+:O2:Ar:O2+:::1:1.00e-11:0.00:0.00:10:41000:M:A:2012\n"
    url = "https://example.invalid/rates.txt"
    rights = {"status": "check_original", "notice": "synthetic source notice"}
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(
        yamlio.dump(
            {
                "sources": [
                    {"source_id": "release", "file": url, "format": "umist", "rights": rights}
                ]
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *_: download.Fetched(url, body, hashlib.sha256(body).hexdigest()),
    )
    result = operation.run(
        "umist", {"catalog": catalog, "source_id": "release"}, tmp_path / "provider"
    )
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert document["records"]
    assert any(
        item.quantity == "rate_coefficient" and item.status == "produced"
        for item in result.attempts
    )
    assert (
        result.artifacts["snapshot"].parent / document["acquisition"]["raw_path"]
    ).read_bytes() == body
    assert document["acquisition"]["source_manifest"]["rights"] == rights
    assert result.artifacts["file"].read_bytes() == body


@pytest.mark.parametrize("status", ["not_found", "failed", "not_supported"])
def test_file_provider_retains_failed_download_for_the_scientific_request(
    tmp_path, monkeypatch, status
):
    entry = {"source_id": "release"}
    if status != "not_supported":
        entry["file"] = "https://example.invalid/rates.txt"
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(yamlio.dump({"sources": [entry]}), encoding="utf-8")
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *_: download.Fetched(entry["file"], error="unavailable", attempt_status=status),
    )
    result = operation.run(
        "umist",
        {"catalog": catalog, "source_id": "release"},
        tmp_path / "provider",
        (DataRequest("rxn_0123456789ab", "rate_coefficient"),),
    )
    assert result.attempts[0].quantity == "rate_coefficient"
    assert result.attempts[0].status == status
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []


def test_source_capabilities_separate_acquisition_from_supported_quantity_evaluation():
    thermo = capabilities("chemicals")
    assert "enthalpy_formation_eV" in thermo.queryable
    assert "entropy_J_mol_K" in thermo.raw_only
    assert supports(
        "mendeleev", DataRequest("Ar@ground", "ionization_energy_eV", definition="atomic")
    )
    assert not supports(
        "mendeleev", DataRequest("Ar@ground", "ionization_energy_eV", definition="vertical")
    )
    assert not supports("mendeleev", DataRequest("Ar@ground;phase=solid", "ionization_energy_eV"))
    assert not supports("mendeleev", DataRequest("N2@ground", "ionization_energy_eV"))
    assert supports("PubChem", DataRequest("Ar@ground", "mass_amu"))
    assert capabilities("atct") is None
    assert not supports("atct", DataRequest("Ar@ground", "enthalpy_formation_eV"))


def test_chemicals_batches_species_and_quantity_groups_without_an_adapter_setting(
    tmp_path, monkeypatch
):
    received = []

    def molecular_values(names, compositions):
        received.append(("molecular", names))
        return [
            molecular.Molecule(name, dipole_D=0, identity={"composition": compositions[name]})
            for name in names
        ]

    def thermal_values(names, compositions):
        received.append(("thermo", names))
        return [
            thermo.Thermo(
                name,
                cas=f"fixture-{name}",
                enthalpy_eV=1,
                enthalpy_method="fixture",
                identity={"composition": compositions[name]},
            )
            for name in names
        ]

    monkeypatch.setattr(molecular, "fetch", molecular_values)
    monkeypatch.setattr(thermo, "fetch", thermal_values)
    requests = tuple(
        DataRequest(target, quantity)
        for target in ("Ar@ground", "F@ground")
        for quantity in ("dipole_moment_D", "enthalpy_formation_eV")
    )
    result = operation.run("chemicals", {}, tmp_path, requests)
    assert received == [("molecular", ["Ar", "F"]), ("thermo", ["Ar", "F"])]
    assert all(attempt.status == "produced" for attempt in result.attempts)
    records = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records
    for record in records:
        expected = "molecular" if "dipole_moment_D" in record.properties else "thermo"
        assert record.provenance.provider == "chemicals"
        assert record.provenance.source_type == expected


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
