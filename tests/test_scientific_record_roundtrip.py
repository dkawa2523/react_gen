"""Independent scientific declarations survive each explicit input/persistence route."""

from dataclasses import asdict
from pathlib import Path

import pytest

from reactgen import adopt, export, ingest, yamlio
from reactgen.case import Case
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import (
    dataset_payload,
    normalized_dataset,
    normalized_property,
    normalized_thermo,
)
from reactgen.registry import Registry, registry_reaction_candidate


def write(path: Path, document: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


def registry(tmp_path: Path) -> Path:
    root = tmp_path / "registry"
    write(
        root / "species" / "Ar.yaml",
        {
            "id": "Ar",
            "composition": {"Ar": 1},
            "phase": "gas",
            "state": {"kind": "ground"},
        },
    )
    return root


def declaration(record_id: str, provider: str, value: float) -> dict:
    return {
        "species": "Ar@ground",
        "record_id": record_id,
        "phase": "gas",
        "properties": {
            "enthalpy_formation_eV": {
                "value": value,
                "unit": "eV",
                "source": "original table",
                "method": "evaluated",
                "tier": "imported",
                "formation_reference": {"temperature_K": 298.15},
            }
        },
        "thermo": {
            "low": [1, 0, 0, 0, 0, value, 1],
            "high": [1, 0, 0, 0, 0, value, 1],
            "t_min": 200,
            "t_mid": 1000,
            "t_max": 2000,
            "phase": "gas",
            "standard_pressure_Pa": 100000,
            "source": "original NASA fit",
            "method": "calculated",
            "tier": "imported",
        },
        "source": {
            "provider": provider,
            "collection": "collection",
            "release": "v1",
            "record_id": record_id,
            "url": "https://example.invalid/record",
            "citation": "synthetic source",
            "query_url": "original query",
            "native_notes": {"marker": "[interpolated]"},
        },
        "source_levels": [{"level": "1", "annotation": "[]"}],
        "source_response": "original bytes represented as text",
        "status": "imported",
        "review_scope": [],
    }


def test_property_model_and_raw_source_survive_snapshot_ingest_adopt(tmp_path) -> None:
    root = registry(tmp_path)
    source = write(
        tmp_path / "snapshot.yaml",
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "source": {"provider": "transport", "download": {"hash": "raw-hash"}},
            "records": [declaration("a", "original", 2.0)],
        },
    )
    direct = EvidenceCatalog.load_paths((source,)).state_records[0]
    export.write(
        tmp_path / "bundle", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, tmp_path / "bundle", overlay.parent).accepted == 1
    via_ingest = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    assert via_ingest.provenance == direct.provenance
    assert via_ingest.source_declaration == direct.source_declaration
    assert via_ingest.properties == direct.properties
    assert via_ingest.thermo == direct.thermo
    assert via_ingest.record_id == direct.record_id
    assert direct.provenance.record_id == "a"
    assert direct.record_id.startswith("source-state:")
    assert via_ingest.id == "Ar@ground"
    assert via_ingest.existence == "unknown"
    assert direct.source_declaration["source_levels"][0]["annotation"] == "[]"
    assert direct.source_declaration["source"]["native_notes"] == {"marker": "[interpolated]"}
    assert direct.source_declaration["snapshot_source"]["download"]["hash"] == "raw-hash"

    assert adopt.adopt(overlay, root).values == 1
    saved = next(
        item
        for item in EvidenceCatalog.load_paths((root,)).state_records
        if item.record_id == direct.record_id
    )
    assert saved.provenance == direct.provenance
    assert saved.source_declaration == direct.source_declaration
    assert saved.properties == direct.properties
    assert saved.thermo == direct.thermo
    assert saved.existence == "unknown"
    assert adopt.adopt(overlay, root).values == 0


def test_two_sources_and_models_are_retained_without_permanent_selection(tmp_path) -> None:
    root = registry(tmp_path)
    overlay = write(
        tmp_path / "overlay.yaml",
        {"state_records": {"Ar@ground": [declaration("a", "one", 1), declaration("b", "two", 2)]}},
    )
    assert adopt.adopt(overlay, root).values == 2
    catalog = EvidenceCatalog.load_paths((root,))
    candidate = parse_state_id("Ar@ground")
    assert candidate is not None
    evidence = catalog.state(candidate)
    assert evidence.match == "exact"
    independent = [record for record in evidence.records if record.record_id is not None]
    assert {record.record_id for record in independent} == {"a", "b"}
    assert {record.provenance.provider for record in independent} == {"one", "two"}
    assert {record.properties["enthalpy_formation_eV"].value for record in independent} == {1, 2}
    assert len({record.thermo.low for record in independent}) == 2
    persisted = yamlio.load((root / "species" / "Ar.yaml").read_text(encoding="utf-8"))
    assert "thermo" not in persisted
    assert "properties" not in persisted


def test_reaction_numeric_method_and_original_claims_survive_all_routes(tmp_path) -> None:
    root = registry(tmp_path)
    write(
        root / "reactions" / "neutral" / "pair.yaml",
        {
            "pair": {"family": "neutral", "projectile": "Ar", "target": "Ar"},
            "channels": [
                {
                    "reactants": [{"species": "Ar"}, {"species": "Ar"}],
                    "id": "elastic",
                    "type": "elastic",
                    "products": [{"species": "Ar", "n": 2}],
                }
            ],
        },
    )
    acquired = {
        "id": "native-numerical-row",
        "reaction": "Ar + Ar -> Ar + Ar",
        "type": "elastic",
        "form": "constant",
        "unit": "m3/s",
        "parameters": {"value": 1e-16},
        "reaction_order": 2,
        "energy_properties": {"threshold_eV": {"value": 0.0, "unit": "eV"}},
        "notes": "original process qualification",
        "review_scope": ["rate_coefficient"],
        "source": {
            "provider": "original",
            "collection": "rates",
            "record_id": "1",
            "method": "measured",
            "query_url": "exact original query",
        },
    }
    acquired["source_declaration"] = dict(acquired)
    acquired.pop("notes")
    source = write(
        tmp_path / "source.yaml",
        {
            "snapshot_version": 3,
            "kind": "rate_coefficient",
            "source": {"release": "v1"},
            "records": [acquired],
        },
    )
    direct = EvidenceCatalog.load_paths((source,)).reaction_records[0].datasets[0]
    assert direct.kind == "rate_coefficient"
    export.write(
        tmp_path / "bundle", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, tmp_path / "bundle", overlay.parent).accepted == 1
    loaded = Registry.load(root)
    channel = loaded.channels[("neutral", "Ar", "Ar")][0]
    candidate = registry_reaction_candidate(channel, loaded.species)
    assert candidate is not None
    placed = EvidenceCatalog.load_paths((overlay,)).overlay_datasets[candidate.id][0]
    assert placed == direct
    assert placed.method == "measured"
    assert placed.tier == "imported"
    assert placed.review_scope == ("rate_coefficient",)
    assert placed.source_declaration["energy_properties"]["threshold_eV"]["value"] == 0.0
    assert placed.source_declaration["notes"] == acquired["source_declaration"]["notes"]
    # The independent reaction declaration and numerical record are both persisted.
    assert adopt.adopt(overlay, root).values == 2
    saved = Registry.load(root).channels[("neutral", "Ar", "Ar")][0].datasets[0]
    assert saved == direct
    assert adopt.adopt(overlay, root).values == 0


def test_state_record_id_conflict_queues_the_entire_incoming_declaration(tmp_path) -> None:
    root = registry(tmp_path)
    export.write(
        tmp_path / "bundle", analyze(Case("argon", ("Ar",)), EvidenceCatalog.load_paths((root,)))
    )
    initial = declaration("same-native-row", "one", 1)
    source = write(
        tmp_path / "source.yaml",
        {"snapshot_version": 3, "kind": "state_property", "records": [initial]},
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, tmp_path / "bundle", overlay.parent).accepted == 1
    before = overlay.read_bytes()
    replacement = declaration("same-native-row", "one", 2)
    write(source, {"snapshot_version": 3, "kind": "state_property", "records": [replacement]})
    report = ingest.ingest(source, tmp_path / "bundle", overlay.parent)
    assert report.accepted == 0
    assert report.review[0]["original_record"] == replacement
    assert overlay.read_bytes() == before


def test_native_state_ids_in_different_provider_namespaces_both_survive(tmp_path) -> None:
    root = registry(tmp_path)
    overlay = write(
        tmp_path / "overlay.yaml",
        {
            "state_records": {
                "Ar@ground": [declaration("row", "one", 1), declaration("row", "two", 2)]
            },
        },
    )
    assert adopt.adopt(overlay, root).values == 2
    assert len(Registry.load(root).species["Ar"].records) == 2


def test_record_state_kind_cannot_override_its_target_at_direct_or_array_inputs(tmp_path) -> None:
    contradicted = declaration("row", "one", 1) | {"state": {"kind": "electronic"}}
    snapshot = write(
        tmp_path / "source.yaml",
        {"snapshot_version": 3, "kind": "state_property", "records": [contradicted]},
    )
    overlay = write(tmp_path / "overlay.yaml", {"state_records": {"Ar@ground": [contradicted]}})
    for load in (
        lambda: EvidenceCatalog.load_paths((snapshot,)),
        lambda: EvidenceCatalog.load_paths((overlay,)),
    ):
        with pytest.raises(ValueError, match="physical target"):
            load()


def test_source_citation_text_does_not_infer_provider_or_review() -> None:
    value = normalized_property({"value": 1, "unit": "eV", "source": "famous database"})
    assert value.source == value.provenance.citation == "famous database"
    assert value.provenance.provider is None
    assert value.method == "unknown"
    assert value.tier == "imported"
    assert value.source_declaration["source"] == "famous database"
    assert normalized_property(asdict(value)) == value


@pytest.mark.parametrize("source_type", ["famous", "estimated_fit", "derived_model"])
def test_source_names_and_method_never_upgrade_a_numeric_qualification(source_type) -> None:
    result = normalized_dataset(
        {
            "form": "constant",
            "parameters": {"value": 1},
            "source": {"source_type": source_type, "method": "estimated"},
        }
    )
    assert result.tier == "imported"
    assert result.method == "estimated"
    assert result.review_scope == ()


@pytest.mark.parametrize("kind", ["property", "thermo", "dataset"])
def test_explicit_raw_source_is_not_reinterpreted_as_approval(kind) -> None:
    raw = {"method": "measured", "unknown_fields": {"original": [1, 2]}}
    entry = {"source": "display", "source_declaration": raw, "method": "calculated"}
    if kind == "property":
        result = normalized_property(entry | {"value": 1, "unit": "eV"})
    elif kind == "thermo":
        result = normalized_thermo(
            entry
            | {
                "low": [1] * 7,
                "high": [1] * 7,
                "t_min": 200,
                "t_mid": 1000,
                "t_max": 2000,
            }
        )
    else:
        result = normalized_dataset(entry | {"form": "constant", "parameters": {"value": 1}})
    assert result is not None
    assert result.source_declaration == raw
    assert result.method == "calculated"
    assert result.tier == "imported"
    assert result.provenance.provider is None
    raw["unknown_fields"]["original"].append(3)
    assert result.source_declaration["unknown_fields"]["original"] == [1, 2]


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("snapshot_version", 1),
        ("snapshot_version", 2),
        ("snapshot_version", "2"),
        ("snapshot_version", None),
        ("snapshot_version", True),
        ("source", []),
    ],
)
def test_malformed_snapshot_context_fails_before_any_ingest_write(tmp_path, field, value) -> None:
    source = write(
        tmp_path / "source.yaml",
        {"snapshot_version": 3, "kind": "state_property", "records": [], field: value},
    )
    with pytest.raises(ValueError, match=field):
        EvidenceCatalog.load_paths((source,))
    with pytest.raises(ValueError, match=field):
        ingest.ingest(source, tmp_path / "unused-bundle", tmp_path / "matching")
    assert not (tmp_path / "matching" / "overlay.yaml").exists()


def test_scientific_model_inputs_and_raw_annotations_have_distinct_boundaries():
    annotation = {"original_fit": [1, 2], "unreported_error": "not specified"}
    with pytest.raises(ValueError, match="unsupported property fields"):
        normalized_property({"value": 1, "unit": "eV", "original_fit": [1, 2]})
    prop = normalized_property({"value": 1, "unit": "eV", "source_declaration": annotation})
    assert prop.source_declaration == annotation
    with pytest.raises(ValueError, match="unsupported dataset parameters"):
        normalized_dataset({"form": "constant", "parameters": {"value": 1, "unused_fit": 2}})
    with pytest.raises(ValueError, match="unsupported dataset fields"):
        normalized_dataset({"form": "constant", "parameters": {"value": 1}, "unused_fit": 2})
    dataset = normalized_dataset(
        {
            "form": "constant",
            "parameters": {"value": 1},
            "uncertainty": {"relative": 0.4},
            "source_declaration": annotation,
        }
    )
    assert dataset.uncertainty.relative == 0.4
    assert normalized_dataset(dataset_payload(dataset)) == dataset
