"""The runtime options select the generated set and the actual assessments."""

from __future__ import annotations

import csv
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest
from quantity_helpers import saved_quantities

from reactgen import assessment, export, needs, quantities, yamlio
from reactgen.case import Case, RequestedReaction, Screening
from reactgen.chemistry import candidate_state
from reactgen.cli import main
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import Property, StateRecord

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


def _ionization_records() -> EvidenceCatalog:
    """Synthetic identified endpoints exercise dependencies, without an accuracy claim."""
    parent, ion = (candidate_state({"Ar": 1}, charge) for charge in (0, 1))
    return EvidenceCatalog(
        state_records=tuple(
            StateRecord(
                state.id,
                state,
                existence="confirmed",
                existence_source="synthetic state identity",
                status="reviewed",
                tier="reviewed",
                review_scope=("state_existence",),
                properties={
                    "ionization_energy_eV": Property(
                        15,
                        "eV",
                        tier="reviewed",
                        review_scope=("ionization_energy_eV",),
                        definition="adiabatic",
                        related_state=ion.id,
                    )
                }
                if state == parent
                else {},
            )
            for state in (parent, ion)
        )
    )


def test_selected_process_without_generator_or_declared_channel_is_explained(tmp_path):
    document = _argon_input()
    document["screening"] = {"families": ["electron"], "processes": ["ionizatoin"], "layers": []}
    result = analyze(Case.from_document(document), EvidenceCatalog())
    assert not result.candidates.reactions
    assert not result.candidates.complete
    assert any(
        gap["target"] == "ionizatoin" and gap["operation"] == "selected_process"
        for gap in result.candidates.generation_gaps
    )
    export.write(tmp_path, result)
    assert not export.read(tmp_path)["metadata"]["generation"]["complete"]


def test_source_defined_process_and_empty_supported_search_remain_valid():
    document = _argon_input()
    document["screening"] = {
        "families": ["electron"],
        "processes": ["custom_measurement"],
        "layers": [],
    }
    document["reactions"] = [{"equation": "e + Ar -> e + Ar", "process": "custom_measurement"}]
    declared = analyze(Case.from_document(document), EvidenceCatalog())
    assert declared.candidates.complete
    assert {reaction.process for reaction in declared.candidates.reactions.values()} == {
        "custom_measurement"
    }
    document.pop("reactions")
    document["screening"]["processes"] = ["recombination"]
    empty = analyze(Case.from_document(document), EvidenceCatalog())
    assert not empty.candidates.reactions
    assert empty.candidates.complete
    assert not empty.candidates.generation_gaps


@pytest.mark.parametrize(
    ("families", "processes"),
    [([], ["elastic"]), (["electron"], ["neutral:elastic"]), (["electron"], [])],
)
def test_explicitly_empty_scope_intersection_is_complete(families, processes):
    document = _argon_input()
    document["screening"] = {"families": families, "processes": processes, "layers": []}
    result = analyze(Case.from_document(document), EvidenceCatalog())
    assert not result.candidates.reactions
    assert result.candidates.complete
    assert not result.candidates.generation_gaps


def test_analysis_without_kinetics_reuses_physics_and_exports_the_selected_scope(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    case = replace(
        Case.from_document(_argon_input()),
        screening=Screening(
            processes=("electron:ionization",),
            layers=("state", "thermochemistry", "kinetics", "energy", "reaction_evidence"),
        ),
    )
    evidence = EvidenceCatalog.load_paths((_REGISTRY,))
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
    assert "Not run:" not in report.out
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
        assert "rate_coefficient" not in saved_quantities(saved, row["id"])
        assert row["assessments"] == {
            key: value for key, value in previous["assessments"].items() if key != "kinetics"
        }
        assert saved_quantities(saved, row["id"]) == {
            name: result
            for name, result in saved_quantities(full, previous["id"]).items()
            if name != "rate_coefficient"
        }
    assert (
        main(
            [
                "view",
                str(result),
                "--kind",
                "csv",
                "--require",
                "collision_energy_necessary_condition=pass",
            ]
        )
        == 0
    )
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
    with pytest.raises(ValueError, match="must not repeat"):
        Screening(layers=("state", "state"))
    with pytest.raises(ValueError, match="unsupported screening family"):
        Screening(processes=("electorn:elastic",))
    case = Case.from_document(_argon_input())
    elastic = RequestedReaction("e + Ar -> e + Ar", "elastic")
    with pytest.raises(ValueError, match="outside the selected reaction scope"):
        analyze(replace(case, reactions=(elastic,)), EvidenceCatalog())


@pytest.mark.parametrize(
    "layers",
    [
        ("energy", "state", "thermochemistry"),
        ("thermochemistry", "energy", "state"),
        ("energy",),
    ],
)
def test_collision_prerequisites_do_not_depend_on_public_stage_order(layers) -> None:
    case = Case.from_document(_argon_input())
    catalog = _ionization_records()
    reference = analyze(case, catalog)
    assert all(
        claims["energy"].verdict == "pass"
        for claims in reference.evaluation.reaction_assessments.values()
    )
    reordered = analyze(replace(case, screening=replace(case.screening, layers=layers)), catalog)
    assert reordered.candidates.reactions.keys() == reference.candidates.reactions.keys()
    retained = {"conservation", "consistency", "energy", "energy_comparison", *layers}
    if "state" in layers:
        retained.update(("identity", "electron_binding"))
    for identifier, claims in reordered.evaluation.reaction_assessments.items():
        assert claims == {
            name: claim
            for name, claim in reference.evaluation.reaction_assessments[identifier].items()
            if name in retained
        }
    assert {key: value.document() for key, value in reordered.quantity_results.items()} == {
        key: value.document() for key, value in reference.quantity_results.items()
    }
    if "state" not in layers:
        assert all(
            "state" not in claims for claims in reordered.evaluation.state_assessments.values()
        )


def test_public_selection_requires_the_saved_proposition_not_its_stage_slot() -> None:
    document = export.document(analyze(Case.from_document(_argon_input()), _ionization_records()))
    selected = selected_reactions(
        document, verdicts={"collision_energy_necessary_condition": "pass"}
    )
    assert selected
    assert all(
        row["assessments"]["energy"]["proposition"] == "collision_energy_necessary_condition"
        and row["assessments"]["energy"]["verdict"] == "pass"
        for row in selected
    )
    with pytest.raises(ValueError, match="not saved"):
        selected_reactions(document, verdicts={"energy": "pass"})


@pytest.mark.parametrize("layers", [(), ("state",)])
def test_representation_refutation_is_retained_with_or_without_state_stage(
    layers, tmp_path: Path
) -> None:
    impossible = candidate_state({"Ar": 1}, 19)
    case = Case(
        "representation refutation",
        ("Ar",),
        supplies=(impossible.id,),
        screening=Screening(layers=layers, families=()),
    )
    saved = export.write(tmp_path / "saved", analyze(case, EvidenceCatalog()))
    restored = export.read(tmp_path / "saved")
    assert restored == saved
    state = next(row for row in saved["states"] if row["id"] == impossible.id)
    assert state["assessments"]["consistency"]["verdict"] == "fail"
    assert saved["pathways"]["conditioned"]["excluded_seeds"][impossible.id] == [
        {
            "state": impossible.id,
            "assessment": "consistency",
            "proposition": "state_representation_consistency",
        }
    ]
    if "state" in layers:
        assert state["assessments"]["state"]["verdict"] == "unknown"
        assert state["assessments"]["identity"]["dependencies"] == [[impossible.id, "consistency"]]


def test_neutral_relaxation_scope_survives_analysis_save_and_public_selection(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rotational = "CO@J1;kind=rotational;scope=level"
    requests = (
        RequestedReaction("CO + Ar -> CO + Ar", "elastic"),
        RequestedReaction("CO@v1 + Ar -> CO + Ar", "v_t_relaxation"),
        RequestedReaction(f"{rotational} + Ar -> CO + Ar", "r_t_relaxation"),
    )
    input_file = tmp_path / "case.yaml"
    input_file.write_text(
        yamlio.dump(
            {
                "gases": ["CO", "Ar"],
                "supplies": ["CO@v1", rotational],
                "reactions": [request.document() for request in requests],
                "screening": {"processes": ["neutral:energy_relaxation"], "layers": []},
                "limits": {"max_atoms": 2, "max_depth": 1},
            }
        ),
        encoding="utf-8",
    )
    result = tmp_path / "result"
    assert main(["analyze", "--input", str(input_file), "--out", str(result)]) in (0, 1)
    capsys.readouterr()
    saved = export.read(result, verify_views=True)
    selected = selected_reactions(saved, family="neutral", process="energy_relaxation")
    selected_ids = {row["id"] for row in selected}
    expected_ids = {request.candidate.id for request in requests}
    assert expected_ids <= selected_ids
    assert {row["process"] for row in selected} == {
        "elastic",
        "v_t_relaxation",
        "r_t_relaxation",
    }
    assert selected_ids == {row["id"] for row in saved["reactions"]}
    assert (
        main(
            [
                "view",
                str(result),
                "--kind",
                "csv",
                "--family",
                "neutral",
                "--process",
                "energy_relaxation",
            ]
        )
        == 0
    )
    csv_path = Path(capsys.readouterr().out.strip())
    with csv_path.open(encoding="utf-8", newline="") as stream:
        assert {row["id"] for row in csv.DictReader(stream)} == selected_ids
