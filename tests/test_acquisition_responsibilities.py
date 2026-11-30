"""Acquisition identifies declarations; it does not supply missing physics or approval."""

from __future__ import annotations

import builtins
import json
import math
import sys
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from urllib.error import HTTPError

import pytest
import yaml

from acquire import (
    atoms,
    cccbdb,
    chemicals,
    cli,
    download,
    http,
    nasa,
    operation,
    pubchem,
    targets,
)
from reactgen import naming, yamlio
from reactgen.evidence import EvidenceCatalog, snapshot_state
from reactgen.records import normalized_properties
from reactgen.registry import Registry


def write(path: Path, document: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("adapter", "package"),
    [
        (atoms, "mendeleev"),
        (chemicals, "chemicals"),
    ],
)
@pytest.mark.parametrize("failure", ["absent", "missing_dependency", "implementation"])
def test_optional_package_absence_preserves_other_import_failures(
    monkeypatch, adapter, package, failure
):
    original_import = builtins.__import__
    if failure == "implementation":
        error = ImportError("installed dependency has an internal import mismatch")
    else:
        name = package if failure == "absent" else "missing_transitive_dependency"
        error = ModuleNotFoundError(f"No module named {name!r}", name=name)

    def import_package(name, *args, **kwargs):
        if name == package:
            raise error
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_package)
    if failure == "absent":
        assert adapter.available() is False
    else:
        with pytest.raises(type(error)) as caught:
            adapter.available()
        assert caught.value is error


@pytest.mark.parametrize("formula", ["Ar_junk", "CF3+", "CH3(CH2)2OH", "Ar0", "Xx", "D", "T"])
def test_plain_formula_never_partially_interprets_another_identity(formula):
    assert naming.parse_formula(formula) == {}


def test_plain_formula_adds_repeated_elements():
    assert naming.parse_formula("CH3OH") == {"C": 1, "H": 4, "O": 1}


@pytest.mark.parametrize("properties", [[], {"mass_amu": 40}, {1: {}}])
def test_property_mapping_rejects_malformed_declarations(properties):
    with pytest.raises(ValueError, match="properties must be a mapping"):
        normalized_properties(properties)


def test_property_loaders_do_not_discard_malformed_declarations(tmp_path):
    properties = {"mass_amu": 40}
    overlay = write(
        tmp_path / "overlay.yaml",
        {"state_records": {"Ar@ground": [{"phase": "gas", "properties": properties}]}},
    )
    with pytest.raises(ValueError, match="properties must be a mapping"):
        EvidenceCatalog.load_paths((overlay,))
    root = tmp_path / "registry"
    write(
        root / "species" / "Ar.yaml",
        {
            "id": "Ar",
            "composition": {"Ar": 1},
            "phase": "gas",
            "records": [{"properties": properties}],
        },
    )
    with pytest.raises(ValueError, match="properties must be a mapping"):
        Registry.load(root)
    with pytest.raises(ValueError, match="properties must be a mapping"):
        snapshot_state({"species": "Ar", "phase": "gas", "properties": properties}, {})


def test_an_invalid_overlay_state_record_target_is_rejected(tmp_path):
    path = write(tmp_path / "overlay.yaml", {"state_records": {"not a physical target": [{}]}})
    with pytest.raises(ValueError, match="invalid target"):
        EvidenceCatalog.load_paths((path,))


@pytest.mark.parametrize("record", [{"species": "foreign alias"}, {"reaction": "foreign -> alias"}])
def test_direct_snapshot_loading_names_unidentified_targets_and_the_matching_operation(
    tmp_path, record
):
    path = write(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "scientific_record", "records": [record]},
    )
    with pytest.raises(ValueError, match="unidentified .* target; use ingest"):
        EvidenceCatalog.load_paths((path,))


@pytest.mark.parametrize(
    "declaration",
    [
        {"composition": {"O": 1}},
        {"composition": {"O": True}},
        {"charge": True},
        {"state": {"kind": "electronic"}},
        {"phase": "solid"},
        {"structure": "another molecule"},
    ],
)
def test_snapshot_and_acquisition_apply_the_same_physical_identity_rules(declaration):
    target = "O2@ground;phase=gas;structure=oxygen"
    with pytest.raises(ValueError, match="contradicts"):
        snapshot_state({"species": target, **declaration}, {})
    with pytest.raises(ValueError, match="contradicts"):
        targets.requests([{"id": target, **declaration}])


def test_ground_property_lookup_cannot_relabel_an_isomer(tmp_path, monkeypatch):
    identity = {"molecularFormula": "C2H6O", "name": "dimethyl ether", "cas": "115-10-6"}
    result = chemicals.Chemical("lookup", enthalpy_eV=-1.9, dipole_D=1.3, identity=identity)
    monkeypatch.setattr(
        chemicals, "fetch", lambda names, *args, **kwargs: [replace(result, species=names[0])]
    )
    request = write(
        tmp_path / "species.yaml", [{"id": "C2H6O", "structure": "ethanol", "query": "lookup"}]
    )
    out = tmp_path / "out"
    assert cli.main(["chemicals", str(request), "--out", str(out)]) == 2
    assert not out.exists()


def test_formula_lookup_retains_source_structure_instead_of_identifying_every_isomer():
    identity = {
        "molecularFormula": "C2H6O",
        "name": "dimethyl ether",
        "inChI": "InChI=1S/C2H6O/c1-3-2/h1-2H3",
        "cas": "115-10-6",
    }
    request = targets.requests(["C2H6O"])[0][0]
    record = targets.records_for(
        request, [{"property": "enthalpy_formation_eV", "value": -1.9}], identity=identity
    )[0]
    assert record["structure"] == identity["inChI"]
    assert record["species"] != request.target.id
    assert record["source_identity"] == identity
    source = snapshot_state(record, {})
    assert source.candidate.structure == identity["inChI"]


def test_matched_explicit_source_graph_retains_the_requested_physical_target():
    identity = {
        "molecularFormula": "C2H6O",
        "smiles": "CCO",
        "inChI": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
        "cas": "64-17-5",
    }
    request = targets.requests([{"id": "C2H6O", "structure": "smiles:CCO"}])[0][0]
    record = targets.records_for(
        request,
        [{"property": "mass_amu", "value": 46.07, "source_declaration": {"native_id": "original"}}],
        identity=identity,
    )[0]
    assert record["species"] == request.target.id
    assert record["structure"] == request.target.structure
    assert record["source_identity"] == identity
    assert record["source_declaration"]["native_id"] == "original"


@pytest.mark.parametrize(
    "declared", ["ethanol", "ConnectivitySMILES=CCO", "InChIKey=source-key", "CAS=source-cas"]
)
def test_alias_match_does_not_remove_explicit_source_nuclides(declared):
    identity = {
        "molecularFormula": "C2H6O",
        "name": "ethanol",
        "smiles": "[13CH3]CO",
        "connectivity_smiles": "CCO",
        "inchikey": "source-key",
        "cas": "source-cas",
        "inChI": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i1+1",
    }
    request = targets.requests([{"id": "C2H6O", "structure": declared}])[0][0]
    assert targets.source_structure(identity, request) == identity["inChI"]


def test_full_smiles_match_does_not_remove_nuclides_declared_only_by_source_inchi():
    identity = {
        "molecularFormula": "C2H6O",
        "smiles": "CCO",
        "inChI": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i1+1",
    }
    request = targets.requests([{"id": "C2H6O", "structure": "smiles:CCO"}])[0][0]
    assert targets.source_structure(identity, request) == identity["inChI"]


def test_source_metadata_cannot_be_replaced_by_requested_identity():
    request = targets.requests([{"id": "C2H6O", "structure": "ethanol"}])[0][0]
    with pytest.raises(ValueError, match="composition"):
        targets.records_for(request, [{"property": "mass_amu", "value": 46}])
    identity = {"molecularFormula": "C2H6O", "name": "ethanol"}
    with pytest.raises(ValueError, match="contradicts its independent identity"):
        targets.records_for(request, [{"structure": "dimethyl ether"}], identity=identity)


def test_machine_structure_identifiers_remain_case_sensitive():
    identity = {"molecularFormula": "C2H6O", "inChI": "InChI=1S/C2H6O/c1-3-2/h1-2H3"}
    request = targets.requests([{"id": "C2H6O", "structure": identity["inChI"].lower()}])[0][0]
    with pytest.raises(ValueError, match="source structure"):
        targets.source_structure(identity, request)


@pytest.mark.parametrize("registered_mass", [None, 46, 100])
def test_pubchem_formula_agreement_does_not_confirm_an_explicit_isomer(registered_mass):
    entry = {"id": "C2H6O", "structure": "ethanol", "query": "dimethyl ether"}
    if registered_mass is not None:
        entry["mass_amu"] = registered_mass
    request = targets.requests([entry])[0][0]
    identity = pubchem.Identity(
        "dimethyl ether",
        cid=8254,
        formula="C2H6O",
        mass_amu=46,
        inchikey="LCGLNKUTAGEVQW-UHFFFAOYSA-N",
        synonyms=["dimethyl ether"],
    )
    summary, records = pubchem.identity_result(entry, request, identity)
    assert summary["verdict"] == "unresolved"
    assert "source structure" in summary["error"]
    assert not records


@pytest.mark.parametrize(
    ("source_fields", "full_smiles", "connectivity"),
    [
        (
            {"SMILES": "C[C@H](F)O", "ConnectivitySMILES": "CC(F)O"},
            "C[C@H](F)O",
            "CC(F)O",
        ),
        (
            {"IsomericSMILES": "C[C@H](F)O", "CanonicalSMILES": "CC(F)O"},
            "C[C@H](F)O",
            "CC(F)O",
        ),
        ({"CanonicalSMILES": "CC(F)O"}, None, "CC(F)O"),
    ],
)
def test_pubchem_full_and_connectivity_smiles_keep_their_identity_scope(
    monkeypatch, source_fields, full_smiles, connectivity
):
    payload = {"CID": 1, "MolecularFormula": "C2H5FO", "MolecularWeight": "64.06"}
    monkeypatch.setattr(
        pubchem,
        "_get",
        lambda url, *_history: pubchem.PropertyResponse(
            url, b"{}", {"PropertyTable": {"Properties": [payload | source_fields]}}
        ),
    )
    monkeypatch.setattr(pubchem, "_synonyms", lambda cid, **_kwargs: [])
    identity = pubchem._one("source query")
    assert identity.smiles == full_smiles
    assert identity.connectivity_smiles == connectivity
    entry = {"id": "C2H5FO", "structure": "SMILES=C[C@H](F)O"}
    request = targets.requests([entry])[0][0]
    summary, records = pubchem.identity_result(entry, request, identity)
    assert summary["verdict"] == ("fills_gap" if full_smiles else "unresolved")
    assert bool(records) == bool(full_smiles)
    if records:
        source = records[0]["source_identity"]
        assert source["smiles"] == full_smiles
        assert source["connectivity_smiles"] == connectivity
    opposite = {"id": "C2H5FO", "structure": "SMILES=C[C@@H](F)O"}
    request = targets.requests([opposite])[0][0]
    assert pubchem.identity_result(opposite, request, identity)[0]["verdict"] == "unresolved"


def test_cccbdb_cli_keeps_multiple_requested_structures_of_the_same_formula(tmp_path, monkeypatch):
    listed = [
        cccbdb.Listed("C2H6O", "ethanol", 5.2),
        cccbdb.Listed("C2H6O", "dimethyl ether", 5.1),
    ]
    monkeypatch.setattr(cccbdb, "parse", lambda body: listed)
    monkeypatch.setattr(
        download,
        "fetch",
        lambda *args, **kwargs: download.Fetched(cccbdb.LIST_URL, b"fixture HTML"),
    )
    request = write(
        tmp_path / "request.yaml",
        {
            "states": [
                {"id": "C2H6O@ground;structure=ethanol"},
                {"id": "C2H6O@ground;structure=dimethyl%20ether"},
            ]
        },
    )
    out = tmp_path / "out"
    assert cli.main(["cccbdb", str(request), "--out", str(out)]) == 0
    records = yamlio.load((out / "snapshot.yaml").read_text(encoding="utf-8"))["records"]
    assert {record["structure"] for record in records} == {"ethanol", "dimethyl ether"}
    assert len(records) == 2


def test_cccbdb_composition_mapping_cannot_override_the_output_target():
    with pytest.raises(ValueError, match="composition contradicts"):
        cccbdb.records([cccbdb.Listed("Ar", "argon", 1.6)], {(("Ar", 1),): "F"}, "source")


def test_ground_adapter_cli_excludes_other_phases_and_states_before_lookup(tmp_path, monkeypatch):
    def empty_lookup(names, *args, **kwargs):
        assert names == []
        return []

    monkeypatch.setattr(chemicals, "fetch", empty_lookup)
    requested = write(
        tmp_path / "states.yaml",
        {
            "states": [
                {"id": "O2@ground;phase=solid", "composition": {"O": 2}, "phase": "solid"},
                {"id": "O2@electronic", "composition": {"O": 2}},
            ]
        },
    )
    out = tmp_path / "out"
    assert cli.main(["chemicals", str(requested), "--out", str(out)]) in {0, 1}
    assert yamlio.load((out / "snapshot.yaml").read_text(encoding="utf-8"))["records"] == []


def test_chemicals_cli_emits_the_requested_target_and_preserves_the_query(tmp_path, monkeypatch):
    def found(names, composition, *, quantities):
        assert names == ["molecular oxygen"]
        assert composition == {"molecular oxygen": {"O": 2}}
        return [
            chemicals.Chemical(
                names[0],
                enthalpy_eV=0.0,
                identity={"molecularFormula": "O2", "name": "molecular oxygen"},
            )
        ]

    monkeypatch.setattr(chemicals, "fetch", found)
    request = write(
        tmp_path / "request.yaml",
        {"states": [{"id": "O2@ground", "phase": "gas", "query": "molecular oxygen"}]},
    )
    out = tmp_path / "out"
    assert cli.main(["chemicals", str(request), "--out", str(out)]) == 0
    saved = yamlio.load((out / "snapshot.yaml").read_text(encoding="utf-8"))["records"][0]
    assert saved["species"] == "O2@ground"
    assert saved["value"] == 0
    assert saved["source_declaration"]["acquisition"]["request"]["query"] == "molecular oxygen"
    assert saved["phase"] == "gas"


@pytest.mark.parametrize("value", [None, 0.0, 1.3, True, float("nan"), float("inf")])
def test_package_value_absence_and_invalid_numbers_are_distinct(monkeypatch, value):
    monkeypatch.setitem(
        sys.modules,
        "chemicals",
        SimpleNamespace(
            __version__="test",
            dipole=SimpleNamespace(dipole_moment=lambda **kwargs: value),
            lennard_jones=None,
        ),
    )
    monkeypatch.setitem(
        sys.modules,
        "chemicals.identifiers",
        SimpleNamespace(
            CAS_from_any=lambda name: "7782-44-7",
            search_chemical=lambda cas: SimpleNamespace(formula="O2"),
        ),
    )
    if isinstance(value, bool) or (value is not None and not math.isfinite(value)):
        with pytest.raises(ValueError, match="finite number"):
            chemicals.fetch(["O2"], quantities=frozenset({"dipole_moment_D"}))
    else:
        (found,) = chemicals.fetch(["O2"], quantities=frozenset({"dipole_moment_D"}))
        assert found.dipole_D == value
        assert found.known is (value is not None)


def test_dependency_identity_failure_is_not_an_unknown_molecule(monkeypatch):
    def broken(name):
        raise RuntimeError("identity implementation failure")

    monkeypatch.setitem(sys.modules, "chemicals", SimpleNamespace())
    monkeypatch.setitem(
        sys.modules,
        "chemicals.identifiers",
        SimpleNamespace(CAS_from_any=broken, search_chemical=None),
    )
    with pytest.raises(RuntimeError, match="identity implementation"):
        chemicals._one("O2", None, chemicals.QUANTITIES)


def test_direct_package_lookup_preserves_the_physical_scope():
    found = chemicals._one("O2@ground;phase=solid", None, chemicals.QUANTITIES)
    assert not found.known
    assert "neutral gas ground-state" in found.error


def test_a_broken_nasa_source_file_is_not_a_missing_species(tmp_path):
    with pytest.raises(FileNotFoundError):
        operation.run(
            "nasa", {"file": tmp_path / "missing.yaml", "species": ["Ar"]}, tmp_path / "missing"
        )
    path = tmp_path / "bad.yaml"
    path.write_text("species: [broken", encoding="utf-8")
    with pytest.raises(yaml.YAMLError):
        operation.run("nasa", {"file": path, "species": ["Ar"]}, tmp_path / "broken")
    assert not (tmp_path / "broken" / "snapshot.yaml").exists()


def test_nasa_canonical_identity_is_checked_before_fit_lookup():
    result = nasa._one({"id": "Ar@ground;phase=solid", "composition": {"Ar": 1}}, {})
    assert not result.known
    assert "gas-phase" in result.error
    with pytest.raises(ValueError, match="composition contradicts"):
        nasa._one({"id": "Ar", "composition": {"Ar": 1.5}}, {})
    result = nasa._one({"id": "O@1d2", "composition": {"O": 1}}, {})
    assert not result.known
    assert "independent evidence" in result.error


@pytest.mark.parametrize("code", [404, 500, 429])
def test_pubchem_404_is_absence_but_service_errors_are_failures(monkeypatch, code):
    def failed(request, **kwargs):
        raise HTTPError(request.full_url, code, "test response", {}, None)

    monkeypatch.setattr(http, "urlopen", failed)
    identity = pubchem._one("Ar")
    assert identity.cid is None
    assert ("no PubChem entry" in identity.error) is (code == 404)
    assert ("request failed" in identity.error) is (code != 404)


@pytest.mark.parametrize("body", [b"not JSON", json.dumps([]).encode()])
def test_pubchem_bad_response_is_not_an_absent_identity(monkeypatch, body):
    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return None

        def read(self):
            return body

        def geturl(self):
            return pubchem.BASE + "/fixture"

        def getcode(self):
            return 200

    monkeypatch.setattr(http, "urlopen", lambda *args, **kwargs: Response())
    identity = pubchem._one("Ar")
    assert "request failed" in identity.error
    assert "no PubChem entry" not in identity.error


def test_optional_synonym_failure_does_not_erase_known_identity_or_mass(monkeypatch):
    monkeypatch.setattr(
        pubchem,
        "_get",
        lambda url, *_history: pubchem.PropertyResponse(
            url,
            b"{}",
            {"PropertyTable": {"Properties": [{"CID": 1, "MolecularWeight": "40"}]}},
        ),
    )

    def failed(cid, **kwargs):
        raise ValueError("synonyms unavailable")

    monkeypatch.setattr(pubchem, "_synonyms", failed)
    identity = pubchem._one("Ar")
    assert identity.resolved
    assert identity.mass_amu == 40
    assert pubchem.compare(identity) == "fills_gap"
    assert "synonyms request failed" in identity.error


def test_pubchem_cli_preserves_alias_queries_without_creating_an_unidentified_property(
    tmp_path, monkeypatch
):
    def fetch(names):
        assert names == ["argon"]
        return [pubchem.Identity("argon", cid=1, formula="Ar", mass_amu=40)]

    monkeypatch.setattr(pubchem, "fetch", fetch)
    path = write(
        tmp_path / "request.yaml",
        {"states": [{"id": "Ar@ground", "query": "argon"}, "argon", "Ar@electronic"]},
    )
    out = tmp_path / "out"
    assert cli.main(["pubchem", str(path), "--out", str(out)]) == 0
    records = yamlio.load((out / "snapshot.yaml").read_text(encoding="utf-8"))["records"]
    assert len(records) == 1
    assert records[0]["species"] == "Ar@ground"
    assert records[0]["phase"] == "gas"
    assert records[0]["source_declaration"]["acquisition"]["request"]["query"] == "argon"
    report = yamlio.load((out / "identity.yaml").read_text(encoding="utf-8"))["identity"]
    assert {entry["verdict"] for entry in report} == {
        "fills_gap",
        "identity_only",
        "not_applicable",
    }


@pytest.mark.parametrize("query", ["ethanol", None])
def test_pubchem_stages_verified_structure_with_existing_mass_and_archives_original(
    tmp_path, monkeypatch, query
):
    pytest.importorskip("rdkit.Chem")
    if query:
        url = f"{pubchem.BASE}/name/ethanol/property/{pubchem.PROPERTIES}/JSON"
    else:
        url = f"{pubchem.BASE}/fastidentity/smiles/property/{pubchem.PROPERTIES}/JSON?smiles=CCO"
    document = {
        "PropertyTable": {
            "Properties": [
                {
                    "CID": 702,
                    "MolecularFormula": "C2H6O",
                    "MolecularWeight": "46.07",
                    "SMILES": "OCC",
                }
            ]
        }
    }
    raw = json.dumps(document, indent=2).encode()

    def get(request_url, *_history):
        assert request_url == url
        return pubchem.PropertyResponse(url, raw, document)

    monkeypatch.setattr(pubchem, "_get", get)
    monkeypatch.setattr(pubchem, "_synonyms", lambda cid, **_kwargs: [])
    request = write(
        tmp_path / "request.yaml",
        [{"id": "C2H6O", "query": query, "structure": "smiles:CCO", "mass_amu": 46.07}],
    )
    out = tmp_path / "out"
    assert cli.main(["pubchem", str(request), "--out", str(out)]) == 0
    archived = yamlio.load((out / "snapshot.yaml").read_text(encoding="utf-8"))
    record = next(
        row for row in archived["records"] if "structure_identity" in row.get("review_scope", [])
    )
    mass = next(row for row in archived["records"] if row.get("property") == "mass_amu")
    assert mass["value"] == 46.07
    assert mass["status"] == "imported"
    assert record["review_scope"] == ["structure_identity"]
    assert record["candidate_scope"] == "reference_only"
    assert "property" not in record
    assert record["structure"].startswith("smiles:")
    assert record["source_identity"]["smiles"] == "OCC"
    acquisition = record["source_declaration"]["acquisition"]
    assert (out / acquisition["raw_path"]).read_bytes() == raw
    assert acquisition["source_manifest"]["requested_url"] == url


@pytest.mark.parametrize("source_smiles", ["COC", "[13CH3]CO", "O[CH2+][CH3]"])
def test_pubchem_does_not_stage_same_formula_with_different_structure(source_smiles):
    pytest.importorskip("rdkit.Chem")
    entry = {"id": "C2H6O", "structure": "smiles:CCO", "query": "explicit source"}
    request = targets.requests([entry])[0][0]
    identity = pubchem.Identity(
        "explicit source", cid=42, formula="C2H6O", mass_amu=46.07, smiles=source_smiles
    )
    summary, records = pubchem.identity_result(entry, request, identity)
    assert summary["verdict"] == "unresolved"
    assert not records


def test_pubchem_ambiguous_query_preserves_alternatives_without_selecting(monkeypatch):
    hits = [{"CID": 1, "SMILES": "CCO"}, {"CID": 2, "SMILES": "COC"}]
    document = {"PropertyTable": {"Properties": hits}}

    def lookup(url, *_history):
        assert url.startswith(f"{pubchem.BASE}/fastformula/C2H6O/property/")
        return pubchem.PropertyResponse(url, b"{}", document)

    monkeypatch.setattr(pubchem, "_get", lookup)
    identity = pubchem._one("C2H6O")
    entry = {"id": "C2H6O"}
    request = targets.requests([entry])[0][0]
    summary, records = pubchem.identity_result(entry, request, identity)
    assert summary["verdict"] == "unresolved"
    assert summary["alternatives"] == hits
    assert not records


def test_atomic_cli_reports_a_nominal_sign_without_repeating_the_binding_judgment(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.setattr(atoms, "available", lambda: True)
    monkeypatch.setattr(atoms, "fetch", lambda names: [atoms.Atom("F", affinity_eV=1)])
    assert cli.main(["atoms", "F", "--out", str(tmp_path)]) == 0
    output = capsys.readouterr().out
    assert "nominal EA > 0" in output
    assert "binds an electron" not in output


def test_nonfinite_atomic_ea_has_no_nominal_sign():
    assert atoms.Atom("F", affinity_eV=float("nan")).nominal_ea_positive is None
