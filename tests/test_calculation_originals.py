"""Original calculation files remain traceable after relocation and adoption."""

from hashlib import sha256
from pathlib import Path
from shutil import copytree

import pytest

from reactgen import adopt, export, ingest, yamlio
from reactgen.case import Case, Limits
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import calculation_record_reference


def test_calculation_original_survives_ingest_and_adoption(tmp_path):
    registry = tmp_path / "registry"
    copytree(Path(__file__).parent / "fixtures" / "mini", registry)
    work = tmp_path / "run"
    work.mkdir()
    raw = b"original calculation output\n"
    original = work / "engine.out"
    original.write_bytes(raw)
    archive_ref = {"path": original.name, "sha256": sha256(raw).hexdigest()}
    definition = {"output": archive_ref, "model": "fixture"}
    snapshot = work / "snapshot.yaml"
    snapshot.write_text(
        yamlio.dump(
            {
                "snapshot_version": 3,
                "kind": "calculated",
                "candidate_scope": "reference_only",
                "records": [
                    {
                        "species": "Ar",
                        "phase": "gas",
                        "properties": {"mass_amu": {"value": 40, "unit": "amu"}},
                        "method": "calculated",
                        "source_declaration": definition,
                        "calculation_assets": [archive_ref],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    incoming = EvidenceCatalog.load_paths((snapshot,)).state_records[0]
    case = Case("originals", ("Ar",), limits=Limits(max_atoms=1, max_depth=1))
    bundle = tmp_path / "initial"
    export.write(bundle, analyze(case, EvidenceCatalog.load_paths((registry,))))
    overlay = tmp_path / "staging" / "overlay.yaml"
    assert ingest.ingest(snapshot, bundle, overlay.parent).accepted == 1
    work.rename(tmp_path / "moved")
    staged = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    assert calculation_record_reference(staged) == calculation_record_reference(incoming)
    staged_asset = Path(staged.calculation_assets[0].path)
    assert staged_asset.read_bytes() == raw
    assert adopt.adopt(overlay, registry).values == 1
    catalog = EvidenceCatalog.load_paths((registry,))
    loaded = next(record for record in catalog.state_records if record.calculation_assets)
    assert calculation_record_reference(loaded) == calculation_record_reference(staged)
    adopted_asset = Path(loaded.calculation_assets[0].path)
    assert adopted_asset.read_bytes() == raw
    before = export.write(tmp_path / "analyzed", analyze(case, catalog))
    adopted_asset.unlink()
    assert export.read(tmp_path / "analyzed", verify_views=True) == before
    changed = EvidenceCatalog.load_paths((registry,))
    assert changed.fingerprint != catalog.fingerprint
    damaged = next(record for record in changed.state_records if record.calculation_assets)
    assert damaged.calculation_asset_error is not None
    assert "cannot be read" in damaged.calculation_asset_error
    assert damaged.tier == "imported"
    assert (
        analyze(case, changed).candidates.reactions == analyze(case, catalog).candidates.reactions
    )
    staged_asset.write_bytes(b"modified output")
    with pytest.raises(ValueError, match="checksum mismatch"):
        adopt.adopt(overlay, registry)
    assert not adopted_asset.exists()
