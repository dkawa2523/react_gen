"""The runtime options select the generated set and the actual assessments."""

from __future__ import annotations

import csv
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from reactgen import assessment, export, needs, quantities, yamlio
from reactgen.case import Case, RequestedReaction, Screening
from reactgen.cli import main
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze

_REGISTRY = Path(__file__).resolve().parents[1] / "registry"
_AR_IONIZATION = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")


def _argon_input() -> dict:
    return {
        "gases": ["Ar"],
        "supplies": ["e"],
        "conditions": {
            "collision_pairs": [
                {
                    "projectile_state": "e",
                    "target_state": "Ar",
                    "collision_energy_eV": 17,
                    "collision_energy_frame": "com",
                }
            ]
        },
        "limits": {"max_atoms": 1, "max_depth": 1, "max_reactions": 12},
        "screening": {"processes": ["electron:ionization"]},
    }


def test_analysis_without_kinetics_reuses_physics_and_exports_the_selected_scope(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    case = Case.from_document(_argon_input())
    evidence = EvidenceCatalog.load(_REGISTRY)
    full = export.document(analyze(case, evidence))
    screening = replace(
        case.screening, layers=("state", "energy", "reaction_evidence", "thermochemistry")
    )
    request = replace(case, screening=screening)
    input_file = tmp_path / "case.yaml"
    input_file.write_text(yamlio.dump(request.document()), encoding="utf-8")
    result = tmp_path / "result"
    with patch.object(
        assessment, "kinetics_assessment", side_effect=AssertionError("kinetics called")
    ):
        assert main(
            [
                "analyze",
                "--input",
                str(input_file),
                "--evidence",
                str(_REGISTRY),
                "--out",
                str(result),
            ]
        ) in (0, 1)
    report = capsys.readouterr()
    assert "Not run: kinetics" in report.out
    saved = export.read(result, verify_views=True)
    assert Case.from_document(saved["input"]).screening == screening
    assert saved["pathways"] == full["pathways"]
    assert saved["metadata"]["evidence_snapshot_hash"] == full["metadata"]["evidence_snapshot_hash"]
    assert "judgments/kinetics.csv" not in saved["helper_views"]
    assert "kinetics" not in saved["summary"]["judgments"]["reactions"]
    assert "kinetics" not in yamlio.dump(needs.build(saved, detail=True))
    assert {_AR_IONIZATION.candidate.id} <= {row["id"] for row in saved["reactions"]}
    for row, previous in zip(saved["reactions"], full["reactions"], strict=True):
        assert (row["id"], row["family"], row["process"]) == (
            previous["id"],
            "electron",
            "ionization",
        )
        assert "data_use" not in row
        assert row["assessments"] == {
            key: value for key, value in previous["assessments"].items() if key != "kinetics"
        }
        assert row["thermochemical_calculations"] == previous["thermochemical_calculations"]
    assert main(["view", str(result), "--kind", "csv", "--require", "energy=pass"]) == 0
    csv_path = Path(capsys.readouterr().out.strip())
    with csv_path.open(encoding="utf-8", newline="") as stream:
        assert _AR_IONIZATION.candidate.id in {row["id"] for row in csv.DictReader(stream)}


def test_optional_order_is_executed_and_required_checks_survive_disabled_layers(
    tmp_path: Path,
) -> None:
    base = Case.from_document(_argon_input())
    catalog = EvidenceCatalog()
    events: list[tuple[str, str]] = []

    def observed(layer, operation):
        def observe(reaction, *args, **kwargs):
            events.append((reaction.id, layer))
            return operation(reaction, *args, **kwargs)

        return observe

    resolve = quantities.resolve

    def observed_quantity(request, *args, **kwargs):
        if request.quantity == "rate_coefficient":
            events.append((request.target, "kinetics"))
        return resolve(request, *args, **kwargs)

    with (
        patch.object(
            assessment,
            "assess_reaction_evidence",
            observed("evidence", assessment.assess_reaction_evidence),
        ),
        patch.object(quantities, "resolve", observed_quantity),
    ):
        for layers in (("reaction_evidence", "kinetics"), ("kinetics", "reaction_evidence")):
            events.clear()
            case = replace(base, screening=replace(base.screening, layers=layers))
            result = analyze(case, catalog)
            for identifier in result.candidates.reactions:
                actual = tuple(layer for key, layer in events if key == identifier)
                expected = tuple(
                    "evidence" if name == "reaction_evidence" else name for name in layers
                )
                assert actual == expected
    empty = replace(base, screening=replace(base.screening, layers=()))
    saved = export.write(tmp_path, analyze(empty, catalog))
    assert export.read(tmp_path, verify_views=True) == saved
    assert _AR_IONIZATION.candidate.id in saved["pathways"]["conditioned"]["reaction_layers"]
    assert all(
        set(row["assessments"]) == {"conservation", "consistency"} for row in saved["reactions"]
    )
    assert all(set(row["assessments"]) == {"consistency"} for row in saved["states"])
    assert main(["view", str(tmp_path), "--kind", "network", "--checked"]) == 2
    assert main(["view", str(tmp_path), "--kind", "network"]) == 0


def test_screening_configuration_checks_dependencies_and_explicit_equation_scope() -> None:
    with pytest.raises(ValueError, match="requires state before energy"):
        Screening(layers=("energy", "state"))
    with pytest.raises(ValueError, match="requires state before energy"):
        Screening(layers=("energy",))
    with pytest.raises(ValueError, match="must not repeat"):
        Screening(layers=("state", "state"))
    with pytest.raises(ValueError, match="unsupported screening family"):
        Screening(processes=("electorn:elastic",))
    case = Case.from_document(_argon_input())
    elastic = RequestedReaction("e + Ar -> e + Ar", "elastic")
    with pytest.raises(ValueError, match="outside the selected reaction scope"):
        analyze(replace(case, reactions=(elastic,)), EvidenceCatalog())
