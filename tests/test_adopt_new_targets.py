"""New storage containers retain physical targets and never approve or nominate them."""

from hashlib import sha256

import pytest

from reactgen import adopt, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog, reaction_record_candidate
from reactgen.records import (
    parse_reaction_record,
    reaction_record_payload,
    scientific_datasets_equivalent,
    scientific_reaction_content,
)
from reactgen.registry import Registry, registry_state_candidate


def write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


@pytest.mark.parametrize(
    "written",
    [
        "O2@ground;phase=liquid;structure=oxygen",
        "CO@a1pi;structure=smiles:[12C-]#[16O+]",
        "CO@v1=1;structure=smiles:[12C-]#[16O+]",
    ],
)
def test_new_state_retains_phase_structure_and_original_science_without_nomination(
    tmp_path, written
):
    state = parse_state_id(written)
    target = state.id
    declaration = {
        "species": target,
        "record_id": "source-state",
        "candidate_scope": "reference_only",
        "phase": state.phase,
        "structure": state.structure,
        "status": "imported",
        "properties": {"mass_amu": {"value": 31.998, "unit": "amu"}},
        "source": {"provider": "fixture", "citation": "original table"},
        "source_declaration": {"original": "independent scientific record"},
    }
    overlay = write(tmp_path / "overlay.yaml", {"state_records": {target: [declaration]}})
    root = tmp_path / "registry"
    root.mkdir()
    report = adopt.adopt(overlay, root)
    assert report.values == 1
    assert report.unplaced == []
    registry = Registry.load(root)
    species = next(item for item in registry.species.values() if item.id != "e")
    assert registry_state_candidate(species).key == parse_state_id(target).key
    assert species.candidate_scope == "reference_only"
    catalog = EvidenceCatalog.load_paths((root,))
    stored = next(record for record in catalog.state_records if record.record_id == "source-state")
    assert stored.source_declaration == declaration["source_declaration"]
    assert stored.status == "imported"
    assert target not in {state.id for state in catalog.declared_states(nomination_only=True)}
    assert adopt.adopt(overlay, root).values == 0


@pytest.mark.parametrize("equation", ["F2 -> 2 F", "2 F -> F2", "0.5 F2 -> F"])
def test_new_channel_keeps_declared_stoichiometry_and_source_scope(tmp_path, equation):
    declaration = {
        "reaction": equation,
        "type": "reactive_scattering",
        "status": "imported",
        "candidate_scope": "reference_only",
        "source": {"provider": "fixture"},
        "source_declaration": {"equation_in_source": equation},
    }
    record = parse_reaction_record(declaration, datasets=())
    candidate = reaction_record_candidate(record)
    overlay = write(
        tmp_path / "overlay.yaml",
        {"reaction_records": {candidate.id: [reaction_record_payload(record)]}},
    )
    root = tmp_path / "registry"
    root.mkdir()
    report = adopt.adopt(overlay, root)
    assert report.values == 1
    assert report.unplaced == []
    catalog = EvidenceCatalog.load_paths((root,))
    original = next(item for item in catalog.reaction_records if item.id == record.id)
    assert scientific_reaction_content(original) == scientific_reaction_content(record)
    assert original.equation_key == record.equation_key
    assert original.candidate_scope == "reference_only"
    assert catalog.attested_candidates() == []
    assert adopt.adopt(overlay, root).values == 0


def test_new_targets_are_not_written_on_a_later_record_collision(tmp_path):
    root = tmp_path / "registry"
    root.mkdir()
    declaration = {
        "species": "Ar@ground",
        "phase": "gas",
        "record_id": "same",
        "properties": {"mass_amu": {"value": 40, "unit": "amu"}},
    }
    overlay = write(tmp_path / "overlay.yaml", {"state_records": {"Ar@ground": [declaration]}})
    adopt.adopt(overlay, root)
    before = {
        path.relative_to(root): path.read_bytes() for path in root.rglob("*") if path.is_file()
    }
    changed = declaration | {"properties": {"mass_amu": {"value": 41, "unit": "amu"}}}
    write(
        overlay,
        {
            "state_records": {
                "Ar@ground": [changed],
                "Ne@ground": [
                    {
                        "species": "Ne@ground",
                        "phase": "gas",
                        "record_id": "new",
                        "properties": {"mass_amu": {"value": 20, "unit": "amu"}},
                    }
                ],
            }
        },
    )
    with pytest.raises(ValueError, match="different content"):
        adopt.adopt(overlay, root)
    assert {
        path.relative_to(root): path.read_bytes() for path in root.rglob("*") if path.is_file()
    } == before


@pytest.mark.parametrize("asset_error", [None, "changed", "absolute"])
def test_snapshot_direct_adoption_preserves_state_channel_dataset_and_scope(tmp_path, asset_error):
    original = tmp_path / "original.out"
    content = b"retained original calculation output"
    original.write_bytes(content)
    asset = {
        "path": str(original) if asset_error == "absolute" else original.name,
        "sha256": sha256(content).hexdigest(),
    }
    if asset_error == "changed":
        original.write_bytes(b"changed after declaration")
    source = write(
        tmp_path / "snapshot.yaml",
        {
            "snapshot_version": 3,
            "candidate_scope": "reference_only",
            "kind": "rate_coefficient",
            "source": {"provider": "fixture", "citation": "source table"},
            "records": [
                {
                    "species": "Ne",
                    "phase": "gas",
                    "property": "mass_amu",
                    "value": 20.18,
                    "unit": "amu",
                    "calculation_assets": [asset],
                },
                {
                    "reaction": "e + Ne -> 2 e + Ne+",
                    "type": "ionization",
                    "status": "imported",
                    "form": "constant",
                    "parameters": {"value": 1e-15},
                    "unit": "m3/s",
                    "reaction_order": 2,
                    "calculation_assets": [asset],
                },
            ],
        },
    )
    incoming = EvidenceCatalog.load_paths((source,))
    reaction = incoming.reaction_records[0]
    root = tmp_path / "registry"
    root.mkdir()
    if asset_error:
        with pytest.raises(ValueError, match="checksum mismatch|outside its evidence"):
            adopt.adopt(source, root)
        assert list(root.iterdir()) == []
        return
    assert adopt.adopt(source, root, dry_run=True).values == 3
    assert list(root.iterdir()) == []
    report = adopt.adopt(source, root)
    assert report.values == 3
    assert report.unplaced == []
    catalog = EvidenceCatalog.load_paths((root,))
    stored = next(record for record in catalog.reaction_records if record.id == reaction.id)
    assert scientific_reaction_content(stored) == scientific_reaction_content(reaction)
    datasets = [dataset for record in catalog.reaction_records for dataset in record.datasets]
    assert len(datasets) == 1
    assert scientific_datasets_equivalent(datasets[0], reaction.datasets[0])
    assert catalog.attested_candidates() == []
    for record in (*catalog.state_records, *catalog.reaction_records):
        if record.calculation_assets:
            assert record.calculation_asset_error is None
            assert len(record.calculation_assets) == 1
            retained = record.calculation_assets[0]
            assert retained.sha256 == sha256(content).hexdigest()
            assert (root / retained.path).read_bytes() == content
    assert len(list((root / "assets" / "calculations").iterdir())) == 1
    assert adopt.adopt(source, root).values == 0


def test_empty_scientific_snapshot_does_not_create_registry_files(tmp_path):
    root = tmp_path / "registry"
    root.mkdir()
    source = write(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "scientific_record", "records": []},
    )
    with pytest.raises(ValueError, match="no scientific records"):
        adopt.adopt(source, root)
    assert list(root.iterdir()) == []
