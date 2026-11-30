"""Loading independent state declarations must preserve their scientific scope."""

from pathlib import Path

import pytest

from reactgen import derive, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog, snapshot_state
from reactgen.records import StateRecord
from reactgen.registry import Registry, registry_state_candidate
from reactgen.state_support import assess_state_support


def write(path: Path, document: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


@pytest.mark.parametrize("existence", ["unbound", "transient"])
def test_existence_does_not_encode_electron_binding_or_lifetime(existence: str) -> None:
    candidate = parse_state_id("F@ground")
    assert candidate is not None
    with pytest.raises(ValueError, match="existence"):
        StateRecord("invalid existence", candidate, existence=existence)
    original = StateRecord(
        "original declaration",
        candidate,
        source_declaration={"existence": existence},
    )
    assert original.source_declaration["existence"] == existence


def test_overlay_does_not_replace_a_competing_registry_existence_declaration(tmp_path) -> None:
    root = tmp_path / "registry"
    write(
        root / "species" / "F.yaml",
        {
            "id": "F",
            "composition": {"F": 1},
            "phase": "gas",
            "records": [
                {
                    "existence": "unknown",
                    "existence_source": "unresolved existence review",
                    "status": "conflicting",
                    "phase": "gas",
                    "source": {"source_id": "registry:F"},
                    "review_scope": ["state_existence"],
                }
            ],
        },
    )
    overlay = write(
        tmp_path / "overlay.yaml",
        {
            "state_records": {
                "F@ground": [
                    {
                        "existence": "confirmed",
                        "existence_source": "synthetic positive",
                        "status": "reviewed",
                        "phase": "gas",
                        "review_scope": ["state_existence"],
                    }
                ]
            }
        },
    )
    candidate = parse_state_id("F@ground")
    assert candidate is not None
    for catalog in (
        EvidenceCatalog.load_paths((root, overlay)),
        EvidenceCatalog.load_paths((root, overlay)),
        EvidenceCatalog.load_paths((overlay, root)),
    ):
        evidence = catalog.state(candidate)
        assert evidence.match == "exact"
        assert (
            assess_state_support(
                candidate,
                {candidate.id: candidate},
                {candidate.id: evidence},
            )["state"].verdict
            == "unknown"
        )
        assert {record.existence for record in evidence.records} == {"confirmed", "unknown"}
        assert {record.status for record in evidence.records} == {"reviewed", "conflicting"}


def test_overlay_state_attributes_and_independent_energy_quality_are_preserved(tmp_path) -> None:
    overlay = write(
        tmp_path / "overlay.yaml",
        {
            "state_records": {
                "Ar@ground": [
                    {
                        "phase": "gas",
                        "existence": "confirmed",
                        "existence_source": "synthetic identity",
                        "status": "reviewed",
                        "source": {"citation": "individual state source"},
                        "configuration": "synthetic configuration",
                        "term": "synthetic term",
                        "J": "0",
                        "parity": "even",
                        "degeneracy": 1,
                        "lifetime_s": 10,
                        "properties": {
                            "excitation_energy_eV": {
                                "value": 0,
                                "unit": "eV",
                                "source": "independent energy source",
                                "tier": "imported",
                                "review_scope": ["excitation_energy_eV"],
                            }
                        },
                        "review_scope": ["state_existence"],
                    }
                ]
            }
        },
    )
    record = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    assert record.configuration == "synthetic configuration"
    assert (record.term, record.j, record.parity, record.degeneracy, record.lifetime_s) == (
        "synthetic term",
        "0",
        "even",
        1,
        10,
    )
    assert record.source["citation"] == "individual state source"
    assert record.properties["excitation_energy_eV"].tier == "imported"
    assert record.properties["excitation_energy_eV"].source == "independent energy source"


@pytest.mark.parametrize("value", [True, "not numeric"])
def test_snapshot_numeric_state_attributes_are_format_checked(value) -> None:
    with pytest.raises(ValueError, match="numeric"):
        snapshot_state({"species": "Ar", "phase": "gas", "lifetime_s": value}, {})


@pytest.mark.parametrize("value", [True, "not numeric"])
def test_registry_numeric_state_attributes_are_format_checked(tmp_path, value) -> None:
    root = tmp_path / "registry"
    write(
        root / "species" / "Ar.yaml",
        {
            "id": "Ar",
            "composition": {"Ar": 1},
            "records": [
                {"lifetime_s": value, "status": "draft", "source": {"source_id": "registry:Ar"}}
            ],
        },
    )
    with pytest.raises(ValueError, match="numeric"):
        Registry.load(root)


def test_derived_overlay_uses_the_full_state_identity(tmp_path) -> None:
    root = tmp_path / "registry"
    write(
        root / "species" / "Ar.yaml",
        {
            "id": "Ar",
            "composition": {"Ar": 1},
            "phase": "gas",
            "records": [
                {
                    "status": "draft",
                    "phase": "gas",
                    "properties": {
                        "mass_amu": {
                            "value": 40,
                            "unit": "amu",
                            "tier": "reviewed",
                            "review_scope": ["mass_amu"],
                        }
                    },
                    "source": {"source_id": "registry:Ar"},
                }
            ],
        },
    )
    write(
        root / "species" / "level.yaml",
        {
            "id": "Ar_4s",
            "composition": {"Ar": 1},
            "phase": "gas",
            "state": {"kind": "electronic", "scope": "group", "label": "4s"},
            "records": [
                {"status": "draft", "phase": "gas", "source": {"source_id": "registry:Ar_4s"}}
            ],
        },
    )
    registry = Registry.load(root)
    expected = registry_state_candidate(registry.species["Ar_4s"])
    derived = derive.overlay(registry)
    assert expected.id in derived["state_records"]
    assert "Ar_4s" not in derived["state_records"]
    overlay = write(tmp_path / "derived.yaml", derived)
    assert EvidenceCatalog.load_paths((overlay,)).state(expected).match == "exact"
