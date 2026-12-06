"""State identity follows source science; acquisition context survives separately."""

import importlib.util
import json
from copy import deepcopy
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

import pytest

from reactgen import adopt, export, ingest, structure, yamlio
from reactgen.case import Case, Limits, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, scientific_states_equivalent
from reactgen.pipeline import analyze
from reactgen.record_codec import scientific_record_payload
from reactgen.records import (
    Property,
    SourceRef,
    StateRecord,
    calculation_record_reference,
    normalized_dataset,
    normalized_state_record,
    parse_reaction_record,
    scientific_record_key,
    scientific_state_content,
    state_record_content,
    state_record_payload,
)
from reactgen.registry import Registry
from reactgen.result_validation import validate_result

SOURCE = {"provider": "laboratory", "collection": "levels", "release": "v1"}


def _graph_snapshot(path: Path, written: str, *, acquisition: str = "original") -> Path:
    state = parse_state_id(written)
    assert state is not None
    return _write(
        path,
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "source": SOURCE | {"acquisition": {"retrieved_at": acquisition}},
            "records": [
                {
                    "record_id": "same-graph-measurement",
                    "species": state.id,
                    "phase": state.phase,
                    "structure": state.structure,
                    "properties": {
                        "mass_amu": {
                            "value": 46.07,
                            "unit": "amu",
                            "tier": "reviewed",
                            "review_scope": ["mass_amu"],
                        }
                    },
                    "source_declaration": {"original": "one independent molecular measurement"},
                }
            ],
        },
    )


def test_equivalent_graph_spellings_across_baselines_reuse_the_matched_target(tmp_path):
    pytest.importorskip("rdkit.Chem")
    source = _graph_snapshot(tmp_path / "source.yaml", "C2H6O@ground;structure=smiles:CCO")
    case = tmp_path / "matching"
    for graph in ("OCC", "CCO"):
        baseline = Case(
            "ethanol",
            ("C2H6O",),
            structures={"C2H6O@ground": graph},
            screening=Screening(families=(), layers=()),
        )
        export.write(tmp_path / graph, analyze(baseline, EvidenceCatalog()))

    assert ingest.ingest(source, tmp_path / "OCC", case).accepted == 1
    old_overlay = (case / "overlay.yaml").read_bytes()
    original = yamlio.load((case / "review_queue.yaml").read_bytes())
    report = ingest.ingest(source, tmp_path / "CCO", case)
    assert report.accepted == 1
    assert report.pending_total == 0
    assert (case / "overlay.yaml").read_bytes() == old_overlay
    current = yamlio.load((case / "review_queue.yaml").read_bytes())
    assert current["matches"].keys() == original["matches"].keys()
    assert (
        next(iter(current["matches"].values()))["target"]
        == next(iter(original["matches"].values()))["target"]
    )


@pytest.mark.parametrize("reverse", [False, True])
def test_verified_graph_aliases_share_direct_and_ingested_adoption(tmp_path, reverse):
    pytest.importorskip("rdkit.Chem")
    source = _graph_snapshot(tmp_path / "source.yaml", "C2H6O@ground;structure=smiles:CCO")
    original = EvidenceCatalog.load_paths((source,)).state_records[0]
    case = Case(
        "same source through a case graph",
        ("C2H6O",),
        structures={"C2H6O@ground": "OCC"},
        screening=Screening(families=(), layers=()),
    )
    bundle = tmp_path / "result"
    export.write(bundle, analyze(case, EvidenceCatalog()))
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, bundle, overlay.parent).accepted == 1
    ingested = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    assert original.record_id == ingested.record_id
    assert original.source_declaration == ingested.source_declaration
    assert scientific_states_equivalent(original, ingested)
    assert scientific_state_content(original)["species"] == original.candidate.id
    assert scientific_state_content(ingested)["species"] == ingested.candidate.id
    root = tmp_path / "registry"
    root.mkdir()
    first, second = (overlay, source) if reverse else (source, overlay)
    assert adopt.adopt(first, root).values == 1
    repeated = adopt.adopt(second, root)
    assert (repeated.values, repeated.held, repeated.unplaced) == (0, 1, [])
    assert len(list((root / "species").glob("*.yaml"))) == 1
    retained = next(
        item
        for item in EvidenceCatalog.load_paths((root,)).state_records
        if item.record_id == original.record_id
    )
    assert retained.source_declaration == original.source_declaration
    analysis = analyze(case, EvidenceCatalog.load_paths((root,)))
    value = analysis.query(DataRequest("C2H6O", "mass_amu"))
    assert (value.status, value.document()["value"]) == ("available", 46.07)
    export.write(tmp_path / "reread", analysis)
    assert (
        export.read(tmp_path / "reread", verify_views=True)["quantity_results"][value.request.key]
        == value.document()
    )


def test_equivalent_graph_reacquisition_keeps_original_targets_in_one_container(tmp_path):
    pytest.importorskip("rdkit.Chem")
    sources = tuple(
        _graph_snapshot(
            tmp_path / f"{index}.yaml",
            f"C2H6O@ground;structure=smiles:{smiles}",
            acquisition=str(index),
        )
        for index, smiles in enumerate(("CCO", "OCC"))
    )
    originals = EvidenceCatalog.load_paths(sources).state_records
    assert len({item.record_id for item in originals}) == 1
    root = tmp_path / "registry"
    root.mkdir()
    for source in sources:
        assert adopt.adopt(source, root).values == 1
    assert len(list((root / "species").glob("*.yaml"))) == 1
    Registry.load(root)
    retained = [
        item
        for item in EvidenceCatalog.load_paths((root,)).state_records
        if item.record_id == originals[0].record_id
    ]
    assert {item.candidate.id for item in retained} == {item.candidate.id for item in originals}
    assert all(
        any(item.source_declaration == original.source_declaration for original in originals)
        for item in retained
    )


@pytest.mark.parametrize(
    ("first", "second"),
    [
        ("C2H6O@ground;structure=smiles:CCO", "C2H6O@ground;structure=smiles:COC"),
        ("C2H6O@ground;structure=smiles:CCO", "C2H6O@ground;structure=smiles:[13CH3]CO"),
        (
            "C2H4ClF@ground;structure=smiles:C[C@H](F)Cl",
            "C2H4ClF@ground;structure=smiles:C[C@@H](F)Cl",
        ),
        ("SiH2@a3b1;structure=smiles:[SiH2]", "SiH2@b1b1;structure=smiles:[SiH2]"),
        ("C2H6O@ground;structure=source:first", "C2H6O@ground;structure=source:second"),
    ],
    ids=("isomer", "isotope", "stereochemistry", "internal-label", "unverified-structure"),
)
def test_graph_comparison_does_not_hide_same_source_target_conflicts(tmp_path, first, second):
    pytest.importorskip("rdkit.Chem")
    sources = tuple(
        _graph_snapshot(tmp_path / f"{index}.yaml", written)
        for index, written in enumerate((first, second))
    )
    records = tuple(EvidenceCatalog.load_paths((source,)).state_records[0] for source in sources)
    assert records[0].record_id == records[1].record_id
    assert scientific_state_content(records[0]) != scientific_state_content(records[1])
    root = tmp_path / "registry"
    root.mkdir()
    adopt.adopt(sources[0], root)
    before = {
        path.relative_to(root): path.read_bytes() for path in root.rglob("*") if path.is_file()
    }
    with pytest.raises(ValueError, match="different content"):
        adopt.adopt(sources[1], root)
    assert {
        path.relative_to(root): path.read_bytes() for path in root.rglob("*") if path.is_file()
    } == before


def _record(identity: str = "source") -> dict:
    record = {
        "species": "Ar@ground",
        "phase": "gas",
        "existence": "confirmed",
        "status": "reviewed",
        "review_scope": ["state_existence"],
        "method": "measured",
        "properties": {
            "ionization_energy_eV": {
                "value": 15.76,
                "unit": "eV",
                "tier": "reviewed",
                "review_scope": ["ionization_energy_eV"],
            }
        },
        "source_declaration": {"native_condition": {"pressure_Pa": 10}},
    }
    if identity == "source":
        record["source"] = {"record_id": "native-1"}
    elif identity == "top":
        record["record_id"] = "native-1"
    return record


def _normalized(record: dict, source: dict | None = None, *, preserved: bool = False):
    candidate = parse_state_id(record["species"])
    assert candidate is not None
    return normalized_state_record(
        record, candidate, source or SOURCE, preserved_record_id=preserved
    )


def _write(path: Path, body: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(body), encoding="utf-8")
    return path


def _snapshot(path: Path, record: dict, index: int) -> Path:
    raw_path = path.parent / f"directory-{index}" / "raw.txt"
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    raw_bytes = yamlio.dump(record).encode("utf-8")
    raw_path.write_bytes(raw_bytes)
    return _write(
        path,
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "source": SOURCE
            | {
                "acquisition": {
                    "retrieved_at": f"2026-10-{index:02d}T00:00:00Z",
                    "requested_url": f"https://example.invalid/request/{index}",
                    "raw_path": raw_path.relative_to(path.parent).as_posix(),
                    "sha256": sha256(raw_bytes).hexdigest(),
                }
            },
            "records": [record],
        },
    )


@pytest.mark.parametrize("identity", ["source", "top", "anonymous"])
def test_state_reacquisition_shares_identity_without_losing_declarations(identity) -> None:
    first = _normalized(
        _record(identity), SOURCE | {"acquisition": {"retrieved_at": "first", "path": "a"}}
    )
    second = _normalized(
        _record(identity), SOURCE | {"acquisition": {"retrieved_at": "second", "path": "b"}}
    )
    before = deepcopy(first.source_declaration)
    assert first.record_id == second.record_id
    assert scientific_state_content(first) == scientific_state_content(second)
    assert first.source_declaration != second.source_declaration
    assert first.source_declaration == before


@pytest.mark.parametrize("identity", ["source", "top"])
@pytest.mark.parametrize("change", ["value", "method", "tier", "condition", "target"])
def test_native_state_id_detects_scientific_changes(identity, change) -> None:
    original = _record(identity)
    changed = deepcopy(original)
    if change == "value":
        changed["properties"]["ionization_energy_eV"]["value"] = 16
    elif change == "method":
        changed["method"] = "calculated"
    elif change == "tier":
        changed["status"] = "imported"
    elif change == "condition":
        changed["source_declaration"]["native_condition"]["pressure_Pa"] = 20
    else:
        changed["species"] = "Ne@ground"
    first, second = _normalized(original), _normalized(changed)
    assert first.record_id == second.record_id
    assert scientific_record_key(state_record_payload(first)) == scientific_record_key(
        state_record_payload(second)
    )
    assert scientific_state_content(first) != scientific_state_content(second)


@pytest.mark.parametrize("field", ["provider", "collection", "release", "source_id"])
def test_native_record_namespace_keeps_distinct_source_records(field) -> None:
    first = _normalized(_record())
    second = _normalized(_record(), SOURCE | {field: "different"})
    assert first.record_id != second.record_id
    assert scientific_record_key(state_record_payload(first)) != scientific_record_key(
        state_record_payload(second)
    )


@pytest.mark.parametrize("field", ["method", "conditions"])
def test_anonymous_state_identity_includes_scientific_header_context(field) -> None:
    record = _record("anonymous")
    record.pop("method")
    first_context = SOURCE | {"method": "measured", "conditions": {"pressure_Pa": 10}}
    second_context = deepcopy(first_context)
    second_context[field] = "calculated" if field == "method" else {"pressure_Pa": 20}
    first, second = _normalized(record, first_context), _normalized(record, second_context)
    assert first.record_id != second.record_id
    assert scientific_state_content(first) != scientific_state_content(second)


def test_saved_canonical_state_id_and_native_namespace_are_preserved() -> None:
    original = _record("top")
    original.pop("source_declaration")
    fresh = _normalized(original)
    saved = state_record_payload(fresh)
    restored = _normalized(saved, {}, preserved=True)
    assert scientific_record_key(state_record_payload(restored)) == scientific_record_key(saved)
    assert scientific_state_content(restored) == scientific_state_content(fresh)
    assert _normalized(saved, {}, preserved=True).record_id == fresh.record_id


def test_saved_anonymous_id_is_not_regenerated() -> None:
    saved = state_record_payload(_normalized(_record("anonymous")))
    saved["record_id"] = "local-state:explicit-content-id"
    restored = _normalized(saved, {}, preserved=True)
    assert restored.record_id == saved["record_id"]


def test_conflicting_native_identity_declarations_are_rejected() -> None:
    record = _record("top") | {"source": {"record_id": "another"}}
    with pytest.raises(ValueError, match="contradicts"):
        _normalized(record)


@pytest.mark.parametrize("kind", ["state", "numeric", "reaction"])
def test_null_top_native_id_falls_back_to_source_and_blank_id_remains_invalid(kind) -> None:
    if kind == "state":
        entry = _record()

        def identifier(record):
            return _normalized(record).record_id

        changed = deepcopy(entry)
        changed["properties"]["ionization_energy_eV"]["value"] = 16
    else:
        entry = {
            "reaction": "Ar + Ar -> Ar + Ar",
            "type": "elastic",
            "source": {"record_id": "native-1"},
            "status": "reviewed",
        }
        if kind == "numeric":
            entry.update(form="constant", unit="m3/s", parameters={"value": 1e-15})

            def identifier(record):
                return normalized_dataset(record, default_source=SOURCE).id

            changed = deepcopy(entry)
            changed["parameters"]["value"] = 2e-15
        else:

            def identifier(record):
                normalized = parse_reaction_record(record, SOURCE, datasets=())
                assert normalized is not None
                return normalized.id

            changed = entry | {"energy_properties": {"threshold_eV": {"value": 1, "unit": "eV"}}}
    expected = identifier(entry)
    assert identifier(entry | {"record_id": None}) == expected
    assert identifier(changed | {"record_id": None}) == expected
    with pytest.raises(ValueError, match="nonempty text"):
        identifier(entry | {"record_id": ""})


@pytest.mark.parametrize("identity", ["source", "top", "anonymous"])
def test_reacquisition_roundtrip_keeps_all_originals_and_rejects_scientific_change(
    tmp_path, identity
) -> None:
    root = tmp_path / "registry"
    _write(
        root / "species" / "Ar.yaml",
        {"id": "Ar", "composition": {"Ar": 1}, "phase": "gas", "state": {"kind": "ground"}},
    )
    export.write(
        tmp_path / "bundle",
        analyze(
            Case("argon", ("Ar",), limits=Limits(max_depth=1)), EvidenceCatalog.load_paths((root,))
        ),
    )
    paths = (
        _snapshot(tmp_path / "first.yaml", _record(identity), 1),
        _snapshot(tmp_path / "second.yaml", _record(identity), 2),
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    for path in (*paths, paths[1]):
        report = ingest.ingest(path, tmp_path / "bundle", overlay.parent)
        assert report.accepted == 1
        assert not report.review
    records = EvidenceCatalog.load_paths((overlay,)).state_records
    assert len(records) == 2
    assert len({record.record_id for record in records}) == 1
    assert adopt.adopt(overlay, root).values == 2
    assert adopt.adopt(overlay, root).values == 0
    saved = [
        record
        for record in EvidenceCatalog.load_paths((root,)).state_records
        if record.candidate.id == "Ar@ground"
    ]
    assert len(saved) == 2
    assert {
        record.source_declaration["snapshot_source"]["acquisition"]["retrieved_at"]
        for record in saved
    } == {"2026-10-01T00:00:00Z", "2026-10-02T00:00:00Z"}
    assert {asdict(record.provenance)["provider"] for record in saved} == {"laboratory"}
    for record in saved:
        acquisition = record.source_declaration["snapshot_source"]["acquisition"]
        raw_bytes = (root / acquisition["raw_path"]).read_bytes()
        assert sha256(raw_bytes).hexdigest() == acquisition["sha256"]
        assert acquisition["original_raw_path"] in {"directory-1/raw.txt", "directory-2/raw.txt"}

    invalid_overlay = deepcopy(yamlio.load(overlay.read_text(encoding="utf-8")))
    invalid_overlay["state_records"]["Ar@ground"][0]["properties"]["ionization_energy_eV"][
        "value"
    ] = 16
    invalid_path = _write(overlay.with_name("invalid-overlay.yaml"), invalid_overlay)
    registry_before = (root / "species" / "Ar.yaml").read_bytes()
    with pytest.raises(ValueError, match="different content"):
        adopt.adopt(invalid_path, root)
    assert (root / "species" / "Ar.yaml").read_bytes() == registry_before

    changed = _record(identity)
    changed["properties"]["ionization_energy_eV"]["value"] = 16
    bad = _snapshot(tmp_path / "changed.yaml", changed, 3)
    before = overlay.read_bytes()
    incoming = ingest.ingest(bad, tmp_path / "bundle", overlay.parent)
    if identity == "anonymous":
        assert incoming.accepted == 1
        assert len(EvidenceCatalog.load_paths((overlay,)).state_records) == 3
    else:
        assert incoming.accepted == 0
        assert (
            incoming.review[0]["original_record"]["properties"]["ionization_energy_eV"]["value"]
            == 16
        )
        assert overlay.read_bytes() == before


def test_adoption_preserves_an_explicit_canonical_id_for_new_acquisition(tmp_path) -> None:
    root = tmp_path / "registry"
    first = _snapshot(tmp_path / "first.yaml", _record(), 1)
    original = EvidenceCatalog.load_paths((first,)).state_records[0]
    saved = state_record_payload(original)
    saved["record_id"] = "local-measured-state"
    species_path = _write(
        root / "species" / "Ar.yaml",
        {
            "id": "Ar",
            "composition": {"Ar": 1},
            "phase": "gas",
            "state": {"kind": "ground"},
            "records": [saved],
        },
    )
    export.write(
        tmp_path / "bundle",
        analyze(
            Case("argon", ("Ar",), limits=Limits(max_depth=1)), EvidenceCatalog.load_paths((root,))
        ),
    )
    second = _snapshot(tmp_path / "second.yaml", _record(), 2)
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(second, tmp_path / "bundle", overlay.parent).accepted == 1
    assert adopt.adopt(overlay, root).values == 1
    records = yamlio.load(species_path.read_text(encoding="utf-8"))["records"]
    assert len(records) == 2
    assert {record["record_id"] for record in records} == {"local-measured-state"}
    assert (
        len(
            {
                record["source_declaration"]["snapshot_source"]["acquisition"]["retrieved_at"]
                for record in records
            }
        )
        == 2
    )


@pytest.mark.parametrize("native_id", [False, True])
def test_state_declaration_content_and_reference_do_not_load_a_graph_engine(monkeypatch, native_id):
    declaration = {
        "species": "C2H6O@ground;structure=smiles:OCC",
        "phase": "gas",
        "structure": "smiles:OCC",
        "review_scope": ["structure_identity"],
        "source": {"citation": "declared molecular target"},
    }
    if native_id:
        declaration["record_id"] = "one-source-record"
    first = _normalized(declaration)
    before = (
        first.record_id,
        state_record_content(first),
        scientific_state_content(first),
        calculation_record_reference(first),
    )
    assert before[1]["species"] == first.candidate.id
    assert before[1]["structure"] == "smiles:OCC"

    def broken():
        raise ImportError("unexpected internal RDKit import mismatch")

    monkeypatch.setattr(structure, "_chem", broken)
    second = _normalized(declaration)
    assert (
        second.record_id,
        state_record_content(second),
        scientific_state_content(second),
        calculation_record_reference(second),
    ) == before


def test_declared_graph_content_and_verified_target_equivalence_are_separate(monkeypatch):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    records = tuple(
        _normalized(
            {
                "species": f"C2H6O@ground;structure=smiles:{smiles}",
                "structure": f"smiles:{smiles}",
                "record_id": "one-source-record",
                "source_declaration": {"original": "same molecular measurement"},
            }
        )
        for smiles in ("CCO", "OCC")
    )
    first, second = records
    assert scientific_state_content(first) != scientific_state_content(second)
    assert scientific_states_equivalent(first, second)

    def unavailable():
        raise structure.StructureUnavailable("graph engine is unavailable")

    monkeypatch.setattr(structure, "_chem", unavailable)
    assert not scientific_states_equivalent(first, second)

    def broken():
        raise ImportError("unexpected internal RDKit import mismatch")

    monkeypatch.setattr(structure, "_chem", broken)
    with pytest.raises(ImportError, match="internal RDKit import"):
        scientific_states_equivalent(first, second)


@pytest.mark.parametrize(
    "declared", ["F2@ground;structure=smiles:CCO", "F2+@ground;structure=smiles:FF"]
)
def test_graph_target_conflicts_do_not_supply_values_or_block_independent_values(
    tmp_path, declared
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    state = parse_state_id(declared)
    nominal = parse_state_id(declared.split(";", 1)[0])
    bad = StateRecord(
        "conflicting graph",
        state,
        properties={"mass_amu": Property(38, "amu", tier="reviewed", review_scope=("mass_amu",))},
        review_scope=("structure_identity",),
        provenance=SourceRef(citation="declared graph measurement"),
        candidate_scope="reference_only",
    )
    good = tuple(
        StateRecord(
            name,
            target,
            properties={
                "mass_amu": Property(mass, "amu", tier="reviewed", review_scope=("mass_amu",))
            },
        )
        for name, target, mass in (
            ("independent fluorine", nominal, 38),
            ("argon", parse_state_id("Ar"), 40),
        )
    )
    catalog = EvidenceCatalog(state_records=(bad, *good))
    result = analyze(
        Case("independent source values", ("Ar",), screening=Screening(layers=(), families=())),
        catalog,
    )
    rejected = result.query(DataRequest(state.id, "mass_amu")).document()
    assert rejected["status"] == "not_applicable"
    assert rejected["reason"]
    assert rejected["requirements"] == []
    assert rejected.get("value") is None
    assert rejected["selected_record_refs"] == []
    assert calculation_record_reference(bad) in rejected["record_refs"]
    for record, expected in zip(good, (38, 40), strict=True):
        outcome = result.query(DataRequest(record.candidate.id, "mass_amu")).document()
        assert (outcome["status"], outcome["value"]) == ("available", expected)
        assert outcome["selected_record_refs"] == [calculation_record_reference(record)]
    saved = export.write(tmp_path / "saved", result)
    retained = next(
        record
        for record in saved["scientific_records"].values()
        if calculation_record_reference(record) == calculation_record_reference(bad)
    )
    assert retained["candidate"]["id"] == state.id
    assert retained["properties"]["mass_amu"]["value"] == 38
    assert export.read(tmp_path / "saved", verify_views=True) == saved


def test_graph_quantity_reports_native_validation_failure_without_requesting_new_science(
    monkeypatch,
):
    state = parse_state_id("F2@ground;structure=smiles:FF")
    record = StateRecord(
        "declared molecular measurement",
        state,
        properties={"mass_amu": Property(38, "amu", tier="reviewed", review_scope=("mass_amu",))},
        review_scope=("structure_identity",),
        provenance=SourceRef(citation="specified graph"),
        candidate_scope="reference_only",
    )
    case = Case("atomic use", ("Ar",), screening=Screening(layers=(), families=()))

    def unavailable():
        raise structure.StructureUnavailable("binary dependency rejected by OS")

    monkeypatch.setattr(structure, "_chem", unavailable)
    catalog = EvidenceCatalog(state_records=(record,))
    result = analyze(case, catalog)
    request = DataRequest(state.id, "mass_amu")
    outcome = result.query(request).document()
    assert outcome["status"] == "identity_unresolved"
    assert outcome["selected_record_refs"] == []
    assert calculation_record_reference(record) in outcome["record_refs"]
    assert {item["responsibility"] for item in outcome["requirements"]} == {"external_models"}
    assert {item["quantity"] for item in outcome["requirements"]} == {"structure_validation"}

    def broken():
        raise ImportError("unexpected internal RDKit import mismatch")

    monkeypatch.setattr(structure, "_chem", broken)
    independent = analyze(case, EvidenceCatalog(state_records=(record,)))
    with pytest.raises(ImportError, match="internal RDKit import"):
        independent.query(request)


@pytest.mark.parametrize("reverse", [False, True])
def test_other_internal_state_does_not_validate_its_graph_for_a_ground_state_value(
    tmp_path, monkeypatch, reverse
):
    ground = StateRecord(
        "ground state measurement",
        parse_state_id("HF"),
        properties={"mass_amu": Property(20, "amu", tier="reviewed", review_scope=("mass_amu",))},
    )
    other = StateRecord(
        "different internal state",
        parse_state_id("HF@a3Sigma;structure=smiles:F"),
        review_scope=("structure_identity",),
        provenance=SourceRef(citation="unrelated declared molecular state"),
        candidate_scope="reference_only",
    )

    def broken():
        raise ImportError("an unrelated internal state's graph was interpreted")

    monkeypatch.setattr(structure, "_chem", broken)
    records = (other, ground) if reverse else (ground, other)
    result = analyze(
        Case("atomic use", ("Ar",), screening=Screening(layers=(), families=())),
        EvidenceCatalog(state_records=records),
    )
    request = DataRequest(ground.candidate.id, "mass_amu")
    outcome = result.query(request).document()
    assert (outcome["status"], outcome["value"]) == ("available", 20)
    assert outcome["selected_record_refs"] == [calculation_record_reference(ground)]
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize("same_physical", [False, True])
def test_saved_scientific_state_id_uses_preserved_physical_correspondence(
    monkeypatch, same_physical
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    records = tuple(
        StateRecord(
            "independent molecular measurement",
            parse_state_id(f"C2H6O@ground;structure=smiles:{smiles}"),
            record_id=f"measurement-{0 if same_physical else index}",
            provenance=SourceRef(
                provider="laboratory", record_id=f"measurement-{0 if same_physical else index}"
            ),
            properties={
                "mass_amu": Property(46.07, "amu", tier="reviewed", review_scope=("mass_amu",))
            },
        )
        for index, smiles in enumerate(("CCO", "OCC" if same_physical else "COC"))
    )
    result = analyze(
        Case("independent source targets", ("Ar",), screening=Screening(families=(), layers=())),
        EvidenceCatalog(state_records=records),
    )
    for record in records:
        assert result.query(DataRequest(record.candidate.id, "mass_amu")).status == "available"
    saved = export.document(result)
    saved["scientific_records"] = {
        f"archived-{index}": raw for index, raw in enumerate(saved["scientific_records"].values())
    }
    validate_result(saved)
    reassigned = replace(
        records[1], record_id=records[0].record_id, provenance=records[0].provenance
    )
    changed = json.loads(
        json.dumps(saved)
        .replace(
            json.dumps(calculation_record_reference(records[1])),
            json.dumps(calculation_record_reference(reassigned)),
        )
        .replace(json.dumps("measurement-1"), json.dumps("measurement-0"))
    )

    def unavailable():
        raise structure.StructureUnavailable("graph engine is unavailable for archive IO")

    monkeypatch.setattr(structure, "_chem", unavailable)
    validate_result(saved)
    if same_physical:
        validate_result(changed)
    else:
        with pytest.raises(ValueError, match="record ID.*different physical targets"):
            validate_result(changed)


def test_saved_unused_scientific_id_conflict_does_not_interpret_unrelated_graphs(monkeypatch):
    records = tuple(
        StateRecord(
            "unused source target",
            parse_state_id(f"C2H6O@ground;structure=smiles:{smiles}"),
            record_id="unused observation",
            candidate_scope="reference_only",
            properties={"mass_amu": Property(46.07, "amu")},
        )
        for smiles in ("CCO", "COC")
    )

    def broken():
        raise ImportError("an unused molecular source was interpreted")

    monkeypatch.setattr(structure, "_chem", broken)
    result = analyze(
        Case("independent atom", ("Ar",), screening=Screening(families=(), layers=())),
        EvidenceCatalog(state_records=records),
    )
    saved = export.document(result)
    saved["scientific_records"] = {
        f"unused-{index}": scientific_record_payload(record)
        | {"calculation_target": record.candidate.id}
        for index, record in enumerate(records)
    }
    assert len(saved["scientific_records"]) == 2
    validate_result(saved)
