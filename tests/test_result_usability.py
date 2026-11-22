"""Saved summaries explain responsibilities without changing scientific conclusions."""

from __future__ import annotations

import csv
import json
import re
from copy import deepcopy
from dataclasses import asdict
from io import StringIO
from pathlib import Path

import pytest
from PIL import Image

from reactgen import export, needs, quantities, yamlio
from reactgen.case import Case, CollisionPair, Conditions, Limits, RequestedReaction, Screening
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import Requirement
from reactgen.pipeline import analyze
from reactgen.records import (
    NumericDataset,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    Thermo,
)


def saved() -> dict:
    case = Case("analysis", ("Ar",), limits=Limits(max_atoms=1, max_depth=1))
    catalog = EvidenceCatalog.load(None)
    result = analyze(case, catalog)
    document = export.document(result)
    return document


def test_cli_assesses_requested_equations_without_supplying_or_expanding_their_states(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    input_path = tmp_path / "case.yaml"
    input_path.write_text(
        "gases: [Ar]\nsupplies: [e]\nlimits: {max_atoms: 1, max_depth: 1}\n"
        "reactions:\n"
        "- {equation: 'e + Ar -> Ar+ + 2 e', process: ionization}\n"
        "- {equation: 'e + Ar+ -> Ar^2+ + 2 e', process: ionization}\n"
        "- {equation: 'e + Ne^2+ -> Ne^3+ + 2 e', process: ionization}\n"
        "- {equation: 'e + Ar -> Ar+ + e', process: ionization}\n",
        encoding="utf-8",
    )
    directory = tmp_path / "result"
    assert main(["analyze", "--input", str(input_path), "--out", str(directory)]) == 1
    assert "Requested reactions: 4" in capsys.readouterr().out
    document = export.read(directory, verify_views=True)
    requested = Case.load(input_path).reactions
    reactions = {item["id"]: item for item in document["reactions"]}
    requested_ids = {item.candidate.id for item in requested}
    baseline_ids = {item["id"] for item in saved()["reactions"]}
    assert set(reactions) == requested_ids | baseline_ids
    assert document["pathways"]["seeds"] == ["Ar@ground", "e"]
    reached = document["pathways"]["conditioned"]["state_layers"]
    assert "Ar^2+@ground" in reached
    assert "Ne^3+@ground" not in reached
    admitted = [reactions[identifier] for identifier in requested_ids - baseline_ids]
    assert all(item["origin"] == "requested" for item in admitted)
    assert all(
        item["assessments"]["reaction_evidence"]["verdict"] == "unknown" for item in admitted
    )
    assert any(item["assessments"]["conservation"]["verdict"] == "fail" for item in admitted)


def test_grouped_needs_are_bounded_deterministic_and_keep_every_saved_finding() -> None:
    document = saved()
    before = deepcopy(document)
    compact = needs.build(document)
    full = needs.build(document, detail=True)
    assert "details" not in compact
    assert compact == {
        name: value for name, value in full.items() if name not in {"details", "work_details"}
    }
    assert sum(group["count"] for group in compact["needs"]) == len(full["details"])
    assert compact["summary"]["findings"] == len(full["details"])
    assert all(len(group["target_examples"]) <= 3 for group in compact["needs"])
    assert all("@" not in item["target"] for item in full["details"])
    assert document == before
    document["states"].reverse()
    document["reactions"].reverse()
    assert needs.build(document, detail=True) == full


def test_csv_keeps_formation_reference_separate_from_the_input_gas_temperature() -> None:
    document = saved()
    document["input"]["conditions"]["gas_temperature_K"] = 700
    reaction = document["reactions"][0]
    reaction["thermochemical_calculations"]["delta_h_eV"] = {
        "status": "computed",
        "value": 1,
        "conditions": {
            "delta_h_reference_temperature_K": 298.15,
            "delta_h_standard_pressure_Pa": 100000,
        },
    }
    tables = export.csv_views(document)
    row = next(
        row
        for row in csv.DictReader(StringIO(tables["judgments/thermochemistry.csv"]))
        if row["id"] == reaction["id"]
    )
    assert row["delta_h_eV"] == "1"
    assert row["delta_h_reference_temperature_K"] == "298.15"
    assert row["delta_h_standard_pressure_Pa"] == "100000"
    assert "delta_h_eV" not in next(csv.DictReader(StringIO(tables["reactions.csv"])))


def test_source_information_models_and_scalar_inputs_are_different_work() -> None:
    document = saved()
    reaction = document["reactions"][0]
    reaction["data_use"]["status"] = "needs_input"
    use = reaction["data_use"]
    use["requirements"] = [
        asdict(item)
        for item in (
            Requirement(role, reaction["id"], quantity, use["reason"])
            for role, quantity in (
                ("user_inputs", "conditions.gas_temperature_K"),
                ("source_information", "dataset_applicability_conditions"),
                ("external_models", "electron_energy_distribution"),
                ("source_selection", "data_selection"),
                ("unsupported_inputs", "unknown_quantity"),
                ("transforms", "eedf_integration"),
            )
        )
    ]
    details = [
        row
        for row in needs.build(document, detail=True)["details"]
        if row["id"] == reaction["id"] and row["judgment"] == "data_use"
    ]
    tasks = {row["responsibility"]: row["requirements"] for row in details}
    assert tasks == {
        "user_inputs": ["conditions.gas_temperature_K"],
        "source_information": ["dataset_applicability_conditions"],
        "source_selection": ["data_selection"],
        "external_models": ["electron_energy_distribution"],
        "unsupported_inputs": ["unknown_quantity"],
        "transforms": ["eedf_integration"],
    }
    tables = export.csv_views(document)
    row = next(
        row
        for row in csv.DictReader(StringIO(tables["judgments/kinetics.csv"]))
        if row["id"] == reaction["id"]
    )
    steps = row["next_steps"].split(" | ")
    for responsibility, quantity_names in tasks.items():
        for quantity in quantity_names:
            assert any(quantity in step and responsibility in step for step in steps)


def test_failure_is_not_reported_as_a_missing_fact_or_source_repair() -> None:
    document = saved()
    reaction = document["reactions"][0]
    judgment = reaction["assessments"]["thermochemistry"]
    judgment.update(verdict="fail", proposition="synthetic_energy_relation", message="inconsistent")
    group = next(
        row
        for row in needs.build(document)["needs"]
        if row["proposition"] == "synthetic_energy_relation"
    )
    assert group["status"] == "fail"
    assert group["responsibility"] == "failed_proposition"
    assert "repair" not in group["responsibility"]


def test_work_summary_respects_collision_pair_applicability() -> None:
    document = export.document(
        analyze(
            Case(
                "scoped",
                ("Ar", "F"),
                Conditions(collision_energy_eV=3, collision_energy_frame="com", target_state="Ar"),
                limits=Limits(max_atoms=1, max_depth=1),
                supplies=("e",),
            ),
            EvidenceCatalog.load(None),
        )
    )
    outside = next(
        row
        for row in document["reactions"]
        if row["assessments"]["energy"]["verdict"] == "not_applicable"
        and "collision_energy_margin_eV" in row["thermochemical_calculations"]
    )
    details = needs.build(document, detail=True)["details"]
    assert not any(
        row["id"] == outside["id"] and row["judgment"] == "calculation:collision_energy_margin_eV"
        for row in details
    )


def test_dataset_exclusions_and_reference_only_data_remain_inspectable() -> None:
    document = saved()
    reaction = document["reactions"][0]
    reaction["data_use"]["datasets"] = [
        {
            "dataset_id": "curve",
            "status": "reference_only",
            "reason": "no table",
            "scope": "native curve",
            "requirements": [
                {
                    "responsibility": "source_information",
                    "target": "curve",
                    "quantity": "numerical_representation",
                    "reason": "no table",
                }
            ],
        },
        {
            "dataset_id": "cold",
            "status": "out_of_range",
            "reason": "wrong temperature",
            "scope": "native point",
            "requirements": [],
        },
        {
            "dataset_id": "broken",
            "status": "invalid",
            "reason": "wrong unit",
            "scope": "native point",
            "requirements": [
                {
                    "responsibility": "source_review",
                    "target": "broken",
                    "quantity": "numerical_record",
                    "reason": "wrong unit",
                }
            ],
        },
    ]
    rows = {
        row["id"]: row
        for row in needs.build(document, detail=True)["details"]
        if row["subject"] == "dataset"
    }
    assert rows["curve"]["responsibility"] == "source_information"
    assert rows["curve"]["requirements"] == ["numerical_representation"]
    assert rows["cold"]["responsibility"] == "excluded_data"
    assert rows["broken"]["responsibility"] == "source_review"
    assert all(row["reaction_id"] == reaction["id"] for row in rows.values())


def test_csv_exposes_each_named_proposition_and_exact_saved_explanation() -> None:
    document = saved()
    assert document["metadata"]["helper_view_format"] == 12
    tables = export.csv_views(document)
    for subject in ("states", "reactions"):
        for name in document["summary"]["judgments"][subject]:
            if subject == "reactions":
                stem = name
            else:
                stem = "state-support" if name == "state" else f"state-{name}"
            rows = {
                row["id"]: row for row in csv.DictReader(StringIO(tables[f"judgments/{stem}.csv"]))
            }
            claims = {
                item["id"]: item["assessments"][name]
                for item in document[subject]
                if name in item["assessments"]
            }
            assert rows.keys() == claims.keys()
            for identifier, claim in claims.items():
                row = rows[identifier]
                assert row["proposition"] == claim["proposition"]
                assert row["reason"] == claim["message"]
                assert row["scope"] == claim["scope"]


def test_csv_extracts_one_saved_judgment_without_replacing_full_views(
    tmp_path: Path, capsys
) -> None:
    case = Case(
        "ground argon at zero relative energy",
        ("Ar",),
        conditions=Conditions(collision_energy_eV=0, collision_energy_frame="com"),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    document = export.write(tmp_path, analyze(case, EvidenceCatalog.load(registry)))
    expected = {
        reaction["id"]: reaction
        for reaction in document["reactions"]
        if reaction["assessments"]["energy"]["verdict"] == "fail"
    }
    assert any(reaction["process"] == "ionization" for reaction in expected.values())
    assert any(
        reaction["assessments"]["energy"]["verdict"] == "pass" for reaction in document["reactions"]
    )
    arguments = ["view", str(tmp_path), "--kind", "csv", "--out", str(tmp_path)]
    assert main([*arguments, "--judgment", "energy", "--verdict", "fail"]) == 0
    with (tmp_path / "energy.filtered.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {row["id"] for row in rows} == expected.keys()
    for row in rows:
        reaction = expected[row["id"]]
        claim = reaction["assessments"]["energy"]
        assert row["verdict"] == "fail"
        assert (row["family"], row["process"]) == (reaction["family"], reaction["process"])
        assert (row["proposition"], row["scope"], row["reason"]) == (
            claim["proposition"],
            claim["scope"],
            claim["message"],
        )
    assert export.read(tmp_path, verify_views=True) == document
    assert (
        main(
            [
                *arguments,
                "--process",
                "ionization",
                "--require",
                "conservation=pass",
                "--require",
                "energy=fail",
            ]
        )
        == 0
    )
    with (tmp_path / "reactions.filtered.csv").open(encoding="utf-8", newline="") as stream:
        filtered = {row["id"] for row in csv.DictReader(stream)}
    assert filtered == {
        identifier
        for identifier, reaction in expected.items()
        if reaction["process"] == "ionization"
        and reaction["assessments"]["conservation"]["verdict"] == "pass"
    }
    assert filtered
    assert export.read(tmp_path, verify_views=True) == document
    assert main([*arguments, "--judgment", "unknown_key"]) == 2
    assert "available judgments:" in capsys.readouterr().err


def test_reaction_selection_is_shared_by_the_table_and_pathway(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    excitation = RequestedReaction("e + Ar -> e + Ar@1s5", "excitation")
    ionization = RequestedReaction("e + Ar@1s5 -> 2 e + Ar+", "ionization")
    case = Case(
        "Argon stepwise ionization",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1, expand_unresolved_states=False),
        conditions=Conditions(
            collision_pairs=(
                CollisionPair("e", "Ar", 12, "com"),
                CollisionPair("e", "Ar@1s5", 5, "com"),
            )
        ),
        reactions=(excitation, ionization),
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load(registry).state_records)
    document = export.write(tmp_path, analyze(case, catalog))
    target = "Ar+@ground"
    downstream = ionization.candidate.id
    query = ["view", str(tmp_path)]
    pathway = [*query, "--kind", "pathway", "--target", target]
    family = ["--family", "electron"]
    conservation = ["--require", "conservation=pass"]
    energy = ["--require", "energy=pass"]
    constraints = [*family, *conservation, *energy]

    assert main([*pathway, *constraints]) == 0
    full_path = Path(capsys.readouterr().out.strip())
    with Image.open(full_path) as image:
        full = json.loads(image.info["reactgen.pathway_query"])
    assert set(full["reaction_ids"]) == {excitation.candidate.id, downstream}
    assert main([*pathway, *energy, *family, *conservation]) == 0
    assert Path(capsys.readouterr().out.strip()) == full_path

    subset = [*constraints, "--process", "ionization"]
    assert main([*query, "--kind", "csv", *subset]) == 0
    rows = list(
        csv.DictReader(StringIO(Path(capsys.readouterr().out.strip()).read_text(encoding="utf-8")))
    )
    selected_ids = {row["id"] for row in rows}
    assert downstream in selected_ids
    assert excitation.candidate.id not in selected_ids
    assert main([*query, "--kind", "network", "--target", target, *subset]) == 0
    html = Path(capsys.readouterr().out.strip()).read_text(encoding="utf-8")
    embedded = re.search(r'<script id="network-data" type="application/json">(.*?)</script>', html)
    assert embedded is not None
    payload = json.loads(embedded.group(1))
    assert {item["id"] for item in payload["reactions"]} == selected_ids
    assert target not in payload["pathways"]["conditioned"]["state_layers"]

    assert main([*pathway, *subset]) == 0
    filtered_path = Path(capsys.readouterr().out.strip())
    assert filtered_path != full_path
    with Image.open(filtered_path) as image:
        filtered = json.loads(image.info["reactgen.pathway_query"])
    assert filtered["selection"] == payload["reaction_selection"]
    assert filtered["reaction_ids"] == []
    assert filtered["blocked_direct_producers"][downstream]["unreachable_reactants"] == ["Ar@1s5"]
    assert (
        main(
            [
                *query,
                "--kind",
                "pathway",
                "--target",
                "Ar@1s5",
                *subset,
                "--via",
                excitation.candidate.id,
            ]
        )
        == 2
    )
    assert "does not match the reaction selection" in capsys.readouterr().err
    assert export.read(tmp_path, verify_views=True) == document


def test_reaction_selection_can_require_thermal_values_without_a_thermal_verdict(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    channel = RequestedReaction("H2 + O -> H + OH", "reactive_scattering")
    case = Case(
        "Neutral thermal reaction",
        ("H2", "O"),
        conditions=Conditions(gas_temperature_K=500),
        limits=Limits(max_atoms=2, max_depth=1),
        reactions=(channel,),
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load(registry).state_records)
    analysis = analyze(case, catalog)
    candidate = next(
        item for item in analysis.candidates.reactions.values() if item.origin == "requested"
    )
    for quantity in ("delta_h_eV", "delta_g_eV"):
        quantities.assess(
            DataRequest(candidate.id, quantity),
            candidates=analysis.candidates,
            evaluation=analysis.evaluation,
            catalog=catalog,
            conditions=case.conditions,
        )
    document = export.write(tmp_path, analysis)
    (reaction,) = [item for item in document["reactions"] if item["origin"] == "requested"]
    channel_id = reaction["id"]
    assert reaction["assessments"]["thermochemistry"]["verdict"] == "not_applicable"
    assert reaction["assessments"]["kinetics"]["verdict"] == "unknown"
    assert (
        main(
            [
                "view",
                str(tmp_path),
                "--kind",
                "pathway",
                "--target",
                "HO@ground",
                "--via",
                channel_id,
                "--require",
                "thermochemistry=not_applicable",
                "--require-computed",
                "delta_h_eV",
                "--require-computed",
                "delta_g_eV",
            ]
        )
        == 0
    )
    with Image.open(Path(capsys.readouterr().out.strip())) as image:
        trace = json.loads(image.info["reactgen.pathway_query"])
    assert trace["reaction_ids"] == [channel_id]


def test_needs_cli_detail_is_an_explicit_optional_view(tmp_path: Path, capsys) -> None:
    export.write(tmp_path, analyze(Case("analysis", ("Ar",)), EvidenceCatalog.load(None)))
    assert main(["needs", str(tmp_path)]) == 0
    compact = yamlio.load(capsys.readouterr().out)
    assert "details" not in compact
    assert main(["needs", str(tmp_path), "--detail"]) == 0
    detailed = yamlio.load(capsys.readouterr().out)
    assert len(detailed["details"]) == compact["summary"]["findings"]


def test_needs_keeps_gibbs_review_work_when_standard_enthalpy_is_available(tmp_path):
    request = RequestedReaction("H + F2 -> HF + F", "net_group_transfer")
    model = Thermo(
        (3.5, 0, 0, 0, 0, 0, 0),
        (3.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        tier="imported",
        phase="gas",
        standard_pressure_Pa=100000,
    )
    enthalpy = ReactionRecord(
        "available standard enthalpy",
        request.candidate.equation_key,
        request.candidate.family,
        request.process,
        request.states,
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        energy_properties={
            "delta_h_standard_eV": ReactionObservable(
                -0.5,
                "eV",
                tier="reviewed",
                definition="standard_reaction_enthalpy",
                review_scope=("delta_h_standard_eV",),
                reaction_conditions=StandardReactionConditions(450, 100000),
            )
        },
    )
    catalog = EvidenceCatalog(
        state_records=tuple(StateRecord(state.id, state, thermo=model) for state in request.states),
        reaction_records=(enthalpy,),
    )
    case = Case(
        "independent Gibbs work",
        ("F2",),
        Conditions(gas_temperature_K=450, thermochemistry_standard_pressure_Pa=100000),
        supplies=("H",),
        limits=Limits(max_depth=1, max_atoms=2),
        reactions=(request,),
    )
    analysis = analyze(case, catalog)
    for quantity in ("delta_h_standard_eV", "delta_g_eV"):
        quantities.assess(
            DataRequest(request.candidate.id, quantity),
            candidates=analysis.candidates,
            evaluation=analysis.evaluation,
            catalog=catalog,
            conditions=case.conditions,
        )
    saved = export.write(tmp_path, analysis)
    channel = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    report = needs.build(saved, detail=True, reactions=[channel])
    assert channel["thermochemical_calculations"]["delta_h_standard_eV"]["status"] == "computed"
    assert all(row["judgment"] != "calculation:delta_h_standard_eV" for row in report["details"])
    (finding,) = [row for row in report["details"] if row["judgment"] == "calculation:delta_g_eV"]
    assert finding["responsibility"] == "source_review"
    saved_work = channel["thermochemical_calculations"]["delta_g_eV"]
    assert finding["reason"] == saved_work["reason"]
    assert finding["requirements"] == sorted(
        {item["quantity"] for item in saved_work["requirements"]}
    )
    assert finding["prerequisites"] == saved_work["requirements"]
    assert channel["thermochemical_calculations"]["delta_g_eV"]["status"] == "unavailable"


def test_needs_excludes_inapplicable_quantities_but_keeps_dataset_findings(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    request = RequestedReaction("e + Ar -> e + He", "elastic")
    dataset = NumericDataset(
        "invalid rate",
        "rate_coefficient",
        "constant",
        unit="m/s",
        observable="reaction_rate",
        parameters={"value": 1.0},
    )
    source = ReactionRecord(
        "unbalanced declaration",
        request.candidate.equation_key,
        "electron",
        "elastic",
        request.states,
        datasets=(dataset,),
        candidate_scope="reference_only",
    )
    case = Case(
        "needs",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("thermochemistry", "kinetics")),
        reactions=(request,),
    )
    export.write(tmp_path, analyze(case, EvidenceCatalog(reaction_records=(source,))))

    assert main(["needs", str(tmp_path), "--require", "conservation=fail", "--detail"]) == 0
    report = yamlio.load(capsys.readouterr().out)
    reaction_findings = {
        row["judgment"] for row in report["details"] if row["subject"] == "reaction"
    }
    assert reaction_findings == {"conservation", "consistency"}
    (dataset_finding,) = [row for row in report["details"] if row["subject"] == "dataset"]
    assert dataset_finding["id"] == dataset.id
    assert dataset_finding["responsibility"] == "source_review"
    assert dataset_finding["requirements"] == ["unit"]
    assert report["coverage"]["coefficient_use"]["by_label"] == {"not_applicable": 1}
    assert report["coverage"]["thermochemical_calculations"] == {}
