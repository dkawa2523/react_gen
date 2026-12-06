"""Thermodynamic originals retain their physical scope without runtime data packages."""

import builtins
from hashlib import sha256

import pytest

from acquire import cli, operation
from reactgen import export, ingest, yamlio
from reactgen.case import Case, Screening
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.structure import physical_state_key


def nasa_original(tmp_path, *, phase="gas", pressure=100000):
    path = tmp_path / "original.yaml"
    document = {
        "species": [
            {
                "name": name,
                "composition": composition,
                "thermo": {
                    "model": "NASA7",
                    "temperature-ranges": [200, 1000],
                    "data": [[cp, 0, 0, 0, 0, 0, 0]],
                },
            }
            for name, composition, cp in [("AR", {"Ar": 1}, 2.5), ("AR+", {"Ar": 1, "E": -1}, 3)]
        ]
    }
    if phase is not None:
        document["phase"] = phase
    if pressure is not None:
        document["reference-pressure"] = pressure
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


def test_explicit_nasa_original_preserves_charge_phase_pressure_and_source_bytes(tmp_path):
    original = nasa_original(tmp_path)
    result = operation.run(
        "nasa", {"file": original, "species": ["Ar", "Ar+"]}, tmp_path / "import"
    )
    assert all(item.status == "produced" for item in result.attempts)
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert document["acquisition"]["sha256"] == sha256(original.read_bytes()).hexdigest()
    records = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records
    assert {record.candidate.charge for record in records} == {0, 1}
    assert all(record.thermo.phase == "gas" for record in records)
    assert all(record.thermo.standard_pressure_Pa == 100000 for record in records)
    assert all(record.candidate_scope == "reference_only" for record in records)
    assert len({record.thermo.low for record in records}) == 2


@pytest.mark.parametrize("phase", [None, "solid"])
def test_nasa_unknown_or_other_source_phase_is_not_assigned_to_a_gas(tmp_path, phase):
    original = nasa_original(tmp_path, phase=phase)
    result = operation.run("nasa", {"file": original, "species": ["Ar"]}, tmp_path / "import")
    assert result.attempts[0].status == (
        "identity_unresolved" if phase is None else "not_supported"
    )
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []


def test_nasa_filename_does_not_supply_a_standard_pressure(tmp_path):
    original = nasa_original(tmp_path, phase=None, pressure=None)
    renamed = original.with_name("nasa_gas.yaml")
    original.rename(renamed)
    result = operation.run(
        "nasa",
        {"file": renamed, "species": ["Ar"], "source_phase": "gas"},
        tmp_path / "import",
    )
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert record.thermo.standard_pressure_Pa is None
    assert record.candidate.phase == "gas"


def test_other_phase_fit_does_not_compete_with_identified_gas_fit(tmp_path):
    original = nasa_original(tmp_path)
    document = yamlio.load(original.read_bytes())
    document["species"].append(document["species"][0] | {"phase": "solid"})
    original.write_text(yamlio.dump(document), encoding="utf-8")
    result = operation.run("nasa", {"file": original, "species": ["Ar"]}, tmp_path / "import")
    assert result.attempts[0].status == "produced"
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert record.candidate.phase == record.thermo.phase == "gas"


def test_nasa_source_pressure_is_explicit_and_cannot_contradict_the_original(tmp_path):
    original = nasa_original(tmp_path)
    with pytest.raises(ValueError, match="contradicts"):
        operation.run(
            "nasa",
            {"file": original, "species": ["Ar"], "standard_pressure_Pa": 101325},
            tmp_path / "import",
        )
    assert not (tmp_path / "import" / "snapshot.yaml").exists()


def test_nasa_pressure_overflow_is_invalid_input_instead_of_a_finite_source_quantity(tmp_path):
    original = nasa_original(tmp_path, pressure="1e308 bar")
    with pytest.raises(ValueError, match="positive pressure"):
        operation.run("nasa", {"file": original, "species": ["Ar"]}, tmp_path / "import")
    assert not (tmp_path / "import" / "snapshot.yaml").exists()


def test_nasa_cli_reads_an_explicit_file_without_a_cantera_dependency(tmp_path, monkeypatch):
    original_import = builtins.__import__

    def without_cantera(name, *args, **kwargs):
        if name.split(".")[0] == "cantera":
            raise AssertionError("a thermodynamic file import must not load Cantera")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", without_cantera)
    original = nasa_original(tmp_path)
    species = tmp_path / "species.yaml"
    species.write_text("- Ar\n", encoding="utf-8")
    assert (
        cli.main(["nasa", str(species), "--file", str(original), "--out", str(tmp_path / "out")])
        == 0
    )


def source_species(tmp_path, target, name, **fields):
    """A source identity is independent of the target used to request its fit."""
    original = nasa_original(tmp_path)
    state = parse_state_id(target)
    assert state is not None
    document = yamlio.load(original.read_bytes())
    composition = dict(state.composition)
    if state.charge:
        composition["E"] = -state.charge
    document["species"] = [
        document["species"][0] | {"name": name, "composition": composition} | fields
    ]
    original.write_text(yamlio.dump(document), encoding="utf-8")
    return original


@pytest.mark.parametrize(
    ("target", "name", "fields"),
    [
        ("Ar", "Ar@4s;kind=electronic", {}),
        ("O", "O(1D)", {}),
        ("H2", "H2@J1;kind=rotational", {}),
        ("N2", "native-excited", {"state": {"kind": "electronic", "label": "A"}}),
    ],
)
def test_nasa_source_internal_state_is_not_replaced_by_the_ground_request(
    tmp_path, target, name, fields
):
    original = source_species(tmp_path, target, name, **fields)
    content = original.read_bytes()
    result = operation.run("nasa", {"file": original, "species": [target]}, tmp_path / "import")
    assert [(item.status, item.request.quantity) for item in result.attempts] == [
        ("not_supported", "thermochemical_model")
    ]
    snapshot = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert snapshot["records"] == []
    assert original.read_bytes() == content
    assert (
        result.artifacts["snapshot"].parent / snapshot["acquisition"]["raw_path"]
    ).read_bytes() == content

    baseline = analyze(
        Case("ground", (target,), screening=Screening(families=(), layers=())), EvidenceCatalog()
    )
    export.write(tmp_path / "baseline", baseline)
    saved = (tmp_path / "baseline" / "result.yaml").read_bytes()
    report = ingest.ingest(
        result.artifacts["snapshot"], tmp_path / "baseline", tmp_path / "matching"
    )
    assert report.accepted == 0
    assert yamlio.load((tmp_path / "matching" / "overlay.yaml").read_bytes()) == {}
    assert (tmp_path / "baseline" / "result.yaml").read_bytes() == saved


@pytest.mark.parametrize(("target", "name"), [("Ar", "AR"), ("Ar+", "Ar(+)"), ("N2", "N2@ground")])
def test_nasa_verified_formula_and_charge_aliases_keep_the_original_identity(
    tmp_path, target, name
):
    original = source_species(tmp_path, target, name)
    result = operation.run("nasa", {"file": original, "species": [target]}, tmp_path / "import")
    assert result.attempts[0].status == "produced"
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    expected = parse_state_id(target)
    assert expected is not None
    assert record.candidate.key == expected.key
    assert record.source_declaration["source_entry"]["name"] == name
    assert record.source_declaration["acquisition"]["request"]["query"] is None
    assert record.status == record.thermo.status == "imported"
    assert record.candidate_scope == "reference_only"


@pytest.mark.parametrize(
    ("target", "name", "fields"),
    [
        ("Ar+", "Ar", {}),
        ("Ne", "Ar", {}),
        ("Ar", "Ar", {"charge": 1}),
        ("Ar", "Ar", {"state": {"kind": "electronic"}}),
        ("Ar", "Ar@4s;kind=electronic", {"state": {"kind": "ground"}}),
        ("Ar", "Ar@ground;phase=solid", {}),
    ],
)
def test_nasa_contradictory_original_identity_cannot_supply_the_requested_fit(
    tmp_path, target, name, fields
):
    original = source_species(tmp_path, target, name, **fields)
    content = original.read_bytes()
    result = operation.run("nasa", {"file": original, "species": [target]}, tmp_path / "import")
    assert result.attempts[0].status == "failed"
    assert result.status == "failed"
    snapshot = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert snapshot["records"] == []
    assert (
        result.artifacts["snapshot"].parent / snapshot["acquisition"]["raw_path"]
    ).read_bytes() == content
    assert original.read_bytes() == content


@pytest.mark.parametrize(
    "fields",
    [
        {"name": "Ar@ground;unsupported=value"},
        {"state": {"kind": True}},
        {"charge": True},
    ],
)
def test_nasa_malformed_original_identity_is_an_input_error(tmp_path, fields):
    original = source_species(
        tmp_path,
        "Ar",
        fields.get("name", "AR"),
        **{key: value for key, value in fields.items() if key != "name"},
    )
    with pytest.raises(ValueError, match="NASA"):
        operation.run("nasa", {"file": original, "species": ["Ar"]}, tmp_path / "import")
    assert not (tmp_path / "import" / "snapshot.yaml").exists()


def test_nasa_other_states_and_query_order_do_not_choose_a_different_ground_fit(tmp_path):
    original = source_species(tmp_path, "Ar", "AR")
    document = yamlio.load(original.read_bytes())
    ground = document["species"][0]
    excited = ground | {"name": "Ar@4s;kind=electronic"}
    for index, entries in enumerate(([excited, ground], [ground, excited])):
        document["species"] = entries
        original.write_text(yamlio.dump(document), encoding="utf-8")
        result = operation.run(
            "nasa", {"file": original, "species": ["Ar"]}, tmp_path / f"import-{index}"
        )
        record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
        assert record.candidate.id == "Ar@ground"
        assert record.source_declaration["source_entry"]["name"] == "AR"
    for index, (query, status) in enumerate(
        ((excited["name"], "not_supported"), ("missing", "not_found"))
    ):
        result = operation.run(
            "nasa",
            {"file": original, "species": [{"id": "Ar", "query": query}]},
            tmp_path / f"query-{index}",
        )
        assert result.attempts[0].status == status
        assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []
    for index, entries in enumerate(
        ([ground, ground | {"name": "Ar@ground"}], [ground | {"name": "Ar@ground"}, ground])
    ):
        document["species"] = entries
        original.write_text(yamlio.dump(document), encoding="utf-8")
        result = operation.run(
            "nasa", {"file": original, "species": ["Ar"]}, tmp_path / f"ambiguous-{index}"
        )
        assert result.attempts[0].status == "identity_unresolved"
        assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []


def test_nasa_conflicting_source_entry_does_not_remove_an_independent_ground_fit(tmp_path):
    original = source_species(tmp_path, "Ar", "AR")
    document = yamlio.load(original.read_bytes())
    ground = document["species"][0]
    contradictory = ground | {"name": "Ar@4s;kind=electronic", "state": {"kind": "ground"}}
    for index, entries in enumerate(([contradictory, ground], [ground, contradictory])):
        document["species"] = entries
        original.write_text(yamlio.dump(document), encoding="utf-8")
        result = operation.run(
            "nasa", {"file": original, "species": ["Ar"]}, tmp_path / f"import-{index}"
        )
        assert result.attempts[0].status == "produced"
        record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
        assert record.candidate.id == "Ar@ground"
        assert record.source_declaration["source_entry"]["name"] == "AR"
        issues = record.source_declaration["acquisition"]["source_identity_issues"]
        assert len(issues) == 1
        assert issues[0]["source_entry"]["name"] == contradictory["name"]
        assert issues[0]["reason"]
        assert record.status == record.thermo.status == "imported"


def test_nasa_nonmatching_internal_state_does_not_need_a_structure_engine(tmp_path, monkeypatch):
    from acquire import nasa

    original = source_species(tmp_path, "H2", "H2@J1;kind=rotational;structure=smiles:[1H][1H]")

    def unnecessary(*_args):
        pytest.fail("the known nonmatching internal state does not need graph comparison")

    monkeypatch.setattr(nasa, "bind_structure", unnecessary)
    result = operation.run("nasa", {"file": original, "species": ["H2"]}, tmp_path / "import")
    assert result.attempts[0].status == "not_supported"
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []


@pytest.mark.parametrize("query", [True, [], "", 5])
def test_nasa_query_must_be_a_native_name_instead_of_an_unchecked_input(tmp_path, query):
    original = source_species(tmp_path, "Ar", "AR")
    with pytest.raises(ValueError, match="query"):
        operation.run(
            "nasa",
            {"file": original, "species": [{"id": "Ar", "query": query}]},
            tmp_path / "import",
        )
    assert not (tmp_path / "import" / "snapshot.yaml").exists()


def test_nasa_explicit_graph_aliases_are_verified_and_preserved_through_ingestion(tmp_path):
    pytest.importorskip("rdkit.Chem")
    target = "C2H6O@ground;structure=smiles:OCC"
    original = source_species(
        tmp_path, target, "C2H6O@ground;structure=smiles:CCO", structure="smiles:OCC"
    )
    result = operation.run("nasa", {"file": original, "species": [target]}, tmp_path / "import")
    assert result.attempts[0].status == "produced"
    record = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records[0]
    assert physical_state_key(record.candidate) == physical_state_key(parse_state_id(target))
    assert record.source_declaration["source_entry"]["structure"] == "smiles:OCC"
    baseline = analyze(
        Case(
            "graph",
            ("C2H6O",),
            structures={"C2H6O": "OCC"},
            screening=Screening(families=(), layers=()),
        ),
        EvidenceCatalog(),
    )
    export.write(tmp_path / "baseline", baseline)
    report = ingest.ingest(
        result.artifacts["snapshot"], tmp_path / "baseline", tmp_path / "matching"
    )
    assert report.accepted == 1
    restored = EvidenceCatalog.load_paths((tmp_path / "matching" / "overlay.yaml",)).state_records[
        0
    ]
    assert physical_state_key(restored.candidate) == physical_state_key(record.candidate)
    assert restored.status == restored.thermo.status == "imported"
    assert restored.candidate_scope == "reference_only"


def test_nasa_nuclide_mismatch_and_unverifiable_identity_are_different_outcomes(
    tmp_path, monkeypatch
):
    pytest.importorskip("rdkit.Chem")
    from acquire import nasa
    from reactgen.structure import StructureUnavailable

    original = source_species(tmp_path, "H2", "H2@ground;structure=smiles:[1H][1H]")
    precise = operation.run("nasa", {"file": original, "species": ["H2"]}, tmp_path / "precise")
    identified = EvidenceCatalog.load_paths((precise.artifacts["snapshot"],)).state_records[0]
    assert physical_state_key(identified.candidate) == physical_state_key(
        parse_state_id("H2@ground;structure=smiles:[1H][1H]")
    )
    assert precise.attempts[0].identified_target == identified.candidate.id
    result = operation.run(
        "nasa",
        {"file": original, "species": ["H2@ground;structure=smiles:[2H][2H]"]},
        tmp_path / "different",
    )
    assert result.attempts[0].status == "not_supported"
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []

    def unavailable(*_args):
        raise StructureUnavailable("graph identity cannot be checked")

    monkeypatch.setattr(nasa, "bind_structure", unavailable)
    pending = operation.run("nasa", {"file": original, "species": ["H2"]}, tmp_path / "pending")
    assert pending.attempts[0].status == "identity_unresolved"
    assert yamlio.load(pending.artifacts["snapshot"].read_bytes())["records"] == []


def test_nasa_conflicting_source_nuclides_are_not_repaired_by_the_requested_target(tmp_path):
    pytest.importorskip("rdkit.Chem")
    original = source_species(
        tmp_path, "H2", "H2@ground;structure=smiles:[1H][1H]", structure="smiles:[2H][2H]"
    )
    result = operation.run("nasa", {"file": original, "species": ["H2"]}, tmp_path / "import")
    assert result.attempts[0].status == "failed"
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []
