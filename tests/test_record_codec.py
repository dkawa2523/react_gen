"""Canonical records retain scientific meaning without external normalization."""

import math
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import pytest

from reactgen import export
from reactgen.case import Case, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.record_codec import saved_scientific_record, scientific_record_payload
from reactgen.records import (
    AssetReference,
    MolecularIdentity,
    NumericDataset,
    Property,
    ReactionObservable,
    ReactionPathReference,
    ReactionRecord,
    SourceRef,
    StandardReactionConditions,
    StateRecord,
    Thermo,
    Uncertainty,
    Validity,
)
from reactgen.result_validation import validate_result
from reactgen.scientific_assets import ScientificAsset


def _mass_document(target="He"):
    helium = parse_state_id(target)
    assert helium is not None
    source = StateRecord(
        helium.id,
        helium,
        record_id="helium mass",
        properties={
            "mass_amu": Property(
                4.0026, "amu", tier="reviewed", status="reviewed", review_scope=("mass_amu",)
            )
        },
    )
    result = analyze(
        Case("foreign quantity", ("Ar",), screening=Screening(families=(), layers=())),
        EvidenceCatalog(state_records=(source,)),
    )
    result.query(DataRequest(target, "mass_amu"))
    document = export.document(result)
    validate_result(document)
    return document


@pytest.mark.parametrize(
    "damage",
    [
        "members",
        "source_declaration",
        "candidate_scope",
        "property_declaration",
        "uncertainty",
        "properties",
    ],
)
def test_public_saved_validation_rejects_incomplete_or_malformed_typed_records(damage):
    document = _mass_document()
    saved = next(iter(document["scientific_records"].values()))
    if damage in {"members", "source_declaration", "candidate_scope"}:
        saved.pop(damage)
    elif damage == "property_declaration":
        saved["properties"]["mass_amu"].pop("source_declaration")
    elif damage == "uncertainty":
        saved["properties"]["mass_amu"]["uncertainty"] = []
    else:
        saved["properties"] = []
    expected = "source_declaration" if damage == "property_declaration" else damage
    with pytest.raises(ValueError, match=expected):
        validate_result(document)


@pytest.mark.parametrize(
    ("asset", "field"),
    [
        ({"path": 3, "sha256": {}}, "path|sha256"),
        ({"path": "outside.log", "sha256": "bad"}, "sha256"),
        ({"path": " \t", "sha256": "a" * 64}, "path"),
        ({"path": "outside.log", "sha256": "A" * 64}, "sha256"),
        ({"path": "outside.log", "sha256": "a" * 64 + "\n"}, "sha256"),
        ({"path": "outside.log", "sha256": "a" * 64, "original_path": ""}, "original_path"),
    ],
)
def test_public_saved_validation_rejects_malformed_calculation_asset_references(asset, field):
    document = _mass_document()
    saved = next(iter(document["scientific_records"].values()))
    saved["calculation_assets"] = [asset]
    with pytest.raises(ValueError, match=field):
        validate_result(document)


@pytest.mark.parametrize("identifier", [None, "not-a-physical-state", "He@ground"])
def test_evidence_record_identity_is_checked_before_using_source_records(identifier):
    document = _mass_document("Ar")
    state = next(item for item in document["states"] if item["id"] == "Ar@ground")
    state["evidence"]["records"][0]["candidate"]["id"] = identifier
    with pytest.raises(ValueError, match="candidate.id|state identity"):
        validate_result(document)


@pytest.mark.parametrize("original", [None, "source/report.log"])
def test_saved_bound_calculation_asset_references_survive_public_read(tmp_path, original):
    from reactgen import yamlio

    raw = tmp_path / "original.log"
    raw.write_bytes(b"synthetic original")
    document = _mass_document()
    saved = next(iter(document["scientific_records"].values()))
    saved["calculation_assets"] = [
        {
            "path": str(raw.resolve()),
            "sha256": sha256(raw.read_bytes()).hexdigest(),
            "original_path": original,
        }
    ]
    validate_result(document)
    result = tmp_path / "result"
    export.write_candidate_tables(result, document)
    (result / "result.yaml").write_text(yamlio.dump(document), encoding="utf-8")
    assert export.read(result, verify_views=True) == document


def test_state_record_retains_numeric_representation_source_absence_and_identity():
    candidate = parse_state_id("Ar")
    assert candidate is not None
    candidate = replace(candidate, depth=3, origin="attested", introduced_by=("source entry",))
    provenance = SourceRef(provider="synthetic")
    prop = Property(40, "amu", provenance=provenance, uncertainty=Uncertainty(absolute=1))
    fit = Thermo(
        (1, 0.0, 0, 0, 0, 0, 0), (1.0, 0, 0, 0, 0, 0, 0), 200, 1000.0, 6000, provenance=provenance
    )
    record = StateRecord(
        "source argon",
        candidate,
        record_id="synthetic state",
        properties={
            "mass_amu": prop,
            "ionization_energy_eV": Property(
                15.0, "eV", definition="atomic", related_state="Ar+@ground"
            ),
        },
        thermo=fit,
        origin="registry",
        j="3/2",
        molecular_identity=MolecularIdentity(
            "[Ar]", SourceRef(citation="Synthetic identity", url="https://example.invalid/argon")
        ),
    )
    assert prop.source == fit.source == "synthetic"
    assert prop.source_declaration is fit.source_declaration is None
    payload = scientific_record_payload(record)
    restored = saved_scientific_record(payload)
    assert isinstance(restored, StateRecord)
    assert restored.id == "source argon"
    assert restored.candidate == candidate
    assert restored.j == "3/2"
    assert restored.molecular_identity == record.molecular_identity
    assert type(restored.properties["mass_amu"].value) is int
    assert restored.properties["mass_amu"].source_declaration is None
    assert restored.properties["mass_amu"].provenance.citation is None
    assert restored.properties["ionization_energy_eV"].related_state == "Ar+@ground"
    assert restored.thermo is not None
    assert type(restored.thermo.low[0]) is int
    assert type(restored.thermo.low[1]) is float
    assert restored.thermo.source_declaration is None
    assert scientific_record_payload(restored) == payload


@pytest.mark.parametrize("path", [False, True])
def test_reaction_observable_retains_the_actual_reference_and_coefficient_types(path):
    hydrogen, atom = parse_state_id("H2"), parse_state_id("H")
    assert hydrogen is not None
    assert atom is not None
    quantity = "electronic_barrier_eV" if path else "delta_g_standard_eV"
    reference = (
        ReactionPathReference("synthetic path", "reverse")
        if path
        else StandardReactionConditions(300, 100000.0)
    )
    prop = ReactionObservable(
        1,
        "eV",
        definition="separated_reactants" if path else "standard_reaction_gibbs_energy",
        reaction_conditions=reference,
    )
    record = ReactionRecord(
        "synthetic reaction",
        (None, None, ((hydrogen.id, 1),), ((atom.id, 2.0),)),
        "neutral",
        "dissociation",
        (hydrogen, atom),
        energy_properties={quantity: prop},
        channel_scope="energy_relation",
        candidate_scope="reference_only",
    )
    payload = scientific_record_payload(record)
    restored = saved_scientific_record(payload)
    assert isinstance(restored, ReactionRecord)
    observable = restored.energy_properties[quantity]
    assert isinstance(observable, ReactionObservable)
    assert observable.reaction_conditions == reference
    assert type(observable.value) is int
    assert type(restored.equation_key[2][0][1]) is int
    assert type(restored.equation_key[3][0][1]) is float
    assert scientific_record_payload(restored) == payload


def test_record_codec_preserves_invalid_numbers_and_asset_observations_without_io(monkeypatch):
    argon = parse_state_id("Ar")
    assert argon is not None
    dataset = NumericDataset(
        "synthetic table",
        "cross_section",
        "table",
        unit="m2",
        asset=AssetReference("table.csv", Path("missing/table.csv"), "a" * 64, "b" * 64),
        validity=Validity("collision_energy", minimum=float("nan"), maximum=1),
        source_declaration={"annotation": "nan"},
    )
    record = ReactionRecord(
        "synthetic elastic",
        (None, None, ((argon.id, 2),), ((argon.id, 2),)),
        "neutral",
        "elastic",
        (argon,),
        datasets=(dataset,),
        calculation_assets=(ScientificAsset("missing/report.json", "c" * 64),),
    )
    payload = scientific_record_payload(record)
    assert payload["datasets"][0]["validity"]["minimum"] == "nan"
    monkeypatch.setattr(Path, "read_bytes", lambda *_: pytest.fail("codec must not read assets"))
    restored = saved_scientific_record(payload)
    assert isinstance(restored, ReactionRecord)
    restored_data = restored.datasets[0]
    assert restored_data.validity is not None
    assert math.isnan(restored_data.validity.minimum)
    assert restored_data.source_declaration == {"annotation": "nan"}
    assert restored_data.asset == dataset.asset
    assert restored_data.asset.local_path == dataset.asset.local_path
    assert restored.calculation_assets == record.calculation_assets
    assert scientific_record_payload(restored) == payload
