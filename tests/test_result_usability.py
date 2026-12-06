"""Saved summaries explain responsibilities without changing scientific conclusions."""

from __future__ import annotations

import csv
import json
from copy import deepcopy
from dataclasses import asdict, replace
from io import StringIO
from pathlib import Path
from xml.etree import ElementTree

import pytest
from quantity_helpers import saved_quantities

from reactgen import export, needs, outcomes, yamlio
from reactgen.case import (
    DEFAULT_SCREENING_LAYERS,
    Case,
    CollisionPair,
    Conditions,
    Limits,
    RequestedReaction,
    Screening,
)
from reactgen.chemistry import parse_state_id
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import Requirement
from reactgen.pipeline import analyze
from reactgen.quantities import QuantityResult
from reactgen.records import (
    NumericDataset,
    ReactionObservable,
    ReactionRecord,
    StandardReactionConditions,
    StateRecord,
    Thermo,
)


def saved(conditions: Conditions | None = None, *, kinetics: bool = False) -> dict:
    case = Case(
        "analysis",
        ("Ar",),
        conditions or Conditions(),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=(*DEFAULT_SCREENING_LAYERS, "rate_coefficient"))
        if kinetics
        else Screening(),
    )
    catalog = EvidenceCatalog.load_paths(())
    result = analyze(case, catalog)
    document = export.document(result)
    return document


def test_normal_reaction_list_shows_physical_judgments_without_unrequested_kinetics() -> None:
    document = saved()
    views = export.csv_views(document)
    columns = csv.DictReader(StringIO(views["reactions.csv"])).fieldnames
    assert columns is not None
    assert {"state_verdict", "thermochemistry_verdict", "energy_verdict"} <= set(columns)
    assert "rate_coefficient_verdict" not in columns
    assert "reaction_evidence_verdict" in columns
    assert "judgments/rate_coefficient.csv" not in views
    assert "judgments/reaction_evidence.csv" in views
    assert all(
        item["judgment"] not in {"rate_coefficient", "collision", "cross_section"}
        for item in needs.build(document, detail=True)["details"]
    )


def test_candidate_csv_export_rejects_leftover_stage_before_replacing_any_tables(
    tmp_path: Path,
) -> None:
    output = tmp_path / "tables"
    current = saved()
    result = tmp_path / "result.yaml"
    command = ["view", str(result), "--kind", "csv", "--out", str(output)]
    result.write_text(yamlio.dump(saved(kinetics=True)), encoding="utf-8")
    assert main(command) == 0
    original = (output / "reactions.csv").read_bytes()
    result.write_text(yamlio.dump(current), encoding="utf-8")
    assert main(command) == 2
    assert "judgments/rate_coefficient.csv" in export.stale_views(current, output)
    assert (output / "reactions.csv").read_bytes() == original


def test_saved_queries_accept_readable_complete_ids_without_merging_other_states(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    written = "N2@v=1,J=2;kind=rotational"
    state = parse_state_id(written)
    assert state is not None
    assert state.id != written
    result = analyze(
        Case(
            "readable saved targets",
            ("Ar",),
            supplies=(written,),
            screening=Screening(families=(), layers=()),
        ),
        EvidenceCatalog(),
    )
    directory = tmp_path / "result"
    export.write(directory, result)
    before = (directory / "result.yaml").read_bytes()
    assert main(["records", str(directory), "--target", written]) == 0
    assert yamlio.load(capsys.readouterr().out)["target"] == state.id
    assert main(["needs", str(directory), "--target", written]) == 0
    assert (
        yamlio.load(capsys.readouterr().out)["selection_scope"]["target_pathway"]["state"]
        == state.id
    )
    for kind in ("report", "state-network"):
        assert (
            main(["view", str(directory), "--kind", kind, "--seed", written, "--target", written])
            == 0
        )
        capsys.readouterr()
    assert main(["records", str(directory), "--target", "N2@v=1,J=3;kind=rotational"]) == 2
    assert "absent" in capsys.readouterr().err
    assert (directory / "result.yaml").read_bytes() == before


def test_cli_assesses_requested_equations_without_supplying_or_expanding_their_states(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    input_path = tmp_path / "case.yaml"
    input_path.write_text(
        "case:\n  gases: [Ar]\n  supplies: [e]\n  explicit_reactions:\n"
        "    - {equation: 'e + Ar -> Ar+ + 2 e', process: ionization}\n"
        "    - {equation: 'e + Ar+ -> Ar^2+ + 2 e', process: ionization}\n"
        "    - {equation: 'e + Ne^2+ -> Ne^3+ + 2 e', process: ionization}\n"
        "    - {equation: 'e + Ar -> Ar+ + e', process: ionization}\n"
        "exploration: {limits: {max_atoms: 1, max_depth: 1}}\n"
        "assessments: [{layer: state}, {layer: thermochemistry}, {layer: energy}, "
        "{layer: reaction_evidence}]\n",
        encoding="utf-8",
    )
    directory = tmp_path / "result"
    assert main(["analyze", "--input", str(input_path), "--out", str(directory)]) == 1
    assert "Requested reactions: 4" in capsys.readouterr().out
    document = export.read(directory, verify_views=True)
    from reactgen_workflow.config import load_analysis_inputs

    case, _ = load_analysis_inputs(input_path)
    reactions = {item["id"]: item for item in document["reactions"]}
    requested_ids = {item.candidate.id for item in case.reactions}
    baseline = analyze(replace(case, reactions=()), EvidenceCatalog())
    baseline_ids = set(baseline.candidates.reactions)
    assert set(reactions) == requested_ids | baseline_ids
    assert document["pathways"]["seeds"] == ["Ar@ground", "e"]
    pathway = document["pathways"]["candidate"]
    first = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization").candidate.id
    assert requested_ids.intersection(pathway["reaction_layers"]) == {first}
    assert pathway["reaction_layers"][first] == pathway["state_layers"]["Ar+@ground"] == 1
    assert all(reactions[rid]["depth"] == 0 for rid in requested_ids - {first})
    assert {"Ar^2+@ground", "Ne^2+@ground", "Ne^3+@ground"}.isdisjoint(pathway["state_layers"])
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
    document = saved(Conditions(gas_temperature_K=700))
    reaction = document["reactions"][0]
    request = DataRequest(reaction["id"], "delta_h_eV")
    document["quantity_results"][request.key] = QuantityResult(
        request,
        {
            "status": "computed",
            "value": 1,
            "unit": "eV",
            "reason": "formation difference at the source reference",
            "conditions": {
                "delta_h_reference_temperature_K": 298.15,
                "delta_h_standard_pressure_Pa": 100000,
            },
        },
    ).document()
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
    document = saved(kinetics=True)
    reaction = document["reactions"][0]
    use = saved_quantities(document, reaction["id"])["rate_coefficient"]
    use["status"] = "needs_input"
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
    outcomes.add_labels(document)
    details = [
        row
        for row in needs.build(document, detail=True)["details"]
        if row.get("request", {}).get("target") == reaction["id"]
        and row["judgment"] == "rate_coefficient"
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
        for row in csv.DictReader(StringIO(tables["judgments/rate_coefficient.csv"]))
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
                screening=Screening(layers=(*DEFAULT_SCREENING_LAYERS, "collision")),
            ),
            EvidenceCatalog.load_paths(()),
        )
    )
    outside = next(
        row
        for row in document["reactions"]
        if row["assessments"]["collision"]["verdict"] == "not_applicable"
        and "collision_energy_margin_eV" in saved_quantities(document, row["id"])
    )
    details = needs.build(document, detail=True)["details"]
    assert not any(
        row.get("request", {}).get("target") == outside["id"]
        and row["judgment"] == "collision_energy_margin_eV"
        for row in details
    )


def test_dataset_exclusions_and_reference_only_data_remain_inspectable() -> None:
    document = saved(kinetics=True)
    reaction = document["reactions"][0]
    saved_quantities(document, reaction["id"])["rate_coefficient"]["datasets"] = [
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
    outcomes.add_labels(document)
    rows = {
        row["dataset_id"]: row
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
        screening=Screening(layers=(*DEFAULT_SCREENING_LAYERS, "collision")),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    document = export.write(tmp_path, analyze(case, EvidenceCatalog.load_paths((registry,))))
    expected = {
        reaction["id"]: reaction
        for reaction in document["reactions"]
        if reaction["assessments"]["collision"]["verdict"] == "fail"
    }
    assert any(reaction["process"] == "ionization" for reaction in expected.values())
    assert any(
        reaction["assessments"]["collision"]["verdict"] == "pass"
        for reaction in document["reactions"]
    )
    arguments = ["view", str(tmp_path), "--kind", "csv", "--out", str(tmp_path)]
    assert main([*arguments, "--judgment", "collision", "--verdict", "fail"]) == 0
    with (tmp_path / "collision.filtered.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {row["id"] for row in rows} == expected.keys()
    for row in rows:
        reaction = expected[row["id"]]
        claim = reaction["assessments"]["collision"]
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
                "element_charge_conservation=pass",
                "--require",
                "collision_energy_necessary_condition=fail",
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


def _selection_metadata(path: Path) -> dict:
    svg = ElementTree.parse(path).getroot()  # noqa: S314 - generated SVG
    return json.loads(svg.find("{http://www.w3.org/2000/svg}metadata").text)


def test_reaction_selection_is_shared_by_the_table_and_pathway(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    excitation = RequestedReaction("e + Ar -> e + Ar@1s5", "excitation")
    ionization = RequestedReaction("e + Ar@1s5 -> 2 e + Ar+", "ionization")
    case = Case(
        "Argon stepwise ionization",
        ("Ar",),
        supplies=("e",),
        screening=Screening(layers=(*DEFAULT_SCREENING_LAYERS, "collision")),
        limits=Limits(max_atoms=1, max_depth=3, expand_unresolved_states=False),
        conditions=Conditions(
            collision_pairs=(
                CollisionPair("e", "Ar", 12, "com"),
                CollisionPair("e", "Ar@1s5", 5, "com"),
            )
        ),
        reactions=(excitation, ionization),
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load_paths((registry,)).state_records)
    document = export.write(tmp_path, analyze(case, catalog))
    target = "Ar+@ground"
    downstream = ionization.candidate.id
    query = ["view", str(tmp_path)]
    pathway = [*query, "--kind", "state-network", "--target", target]
    family = ["--family", "electron"]
    conservation = ["--require", "element_charge_conservation=pass"]
    energy = ["--require", "collision_energy_necessary_condition=pass"]
    constraints = [*family, *conservation, *energy]

    assert main([*pathway, *constraints]) == 0
    full_path = Path(capsys.readouterr().out.strip())
    full = _selection_metadata(full_path)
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
    assert main([*query, "--kind", "report", "--target", target, *subset]) == 0
    report = Path(capsys.readouterr().out.strip()).parent
    asset = (report / "assets/data.js").read_text(encoding="utf-8")
    initial = json.loads(asset.removeprefix("globalThis.figureModel=").strip().removesuffix(";"))[
        "initial"
    ]
    assert set(initial["ids"]) == selected_ids
    assert not (report / "state-network.svg").exists()
    assert main([*pathway, *subset]) == 0
    captured = capsys.readouterr()
    assert not captured.out.strip()
    publication = json.loads((report / "assets/publication.json").read_bytes())
    assert publication["omissions"]["state-network"] in captured.err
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
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load_paths((registry,)).state_records)
    analysis = analyze(case, catalog)
    candidate = next(
        item for item in analysis.candidates.reactions.values() if item.origin == "requested"
    )
    for quantity in ("delta_h_eV", "delta_g_eV"):
        analysis.query(DataRequest(candidate.id, quantity)).document()
    document = export.write(tmp_path, analysis)
    (reaction,) = [item for item in document["reactions"] if item["origin"] == "requested"]
    channel_id = reaction["id"]
    assert reaction["assessments"]["thermochemistry"]["verdict"] == "pass"
    assert reaction["assessments"]["energy_relation"]["verdict"] == "not_applicable"
    assert "rate_coefficient" not in reaction["assessments"]
    assert "rate_coefficient" not in saved_quantities(document, channel_id)
    assert (
        main(
            [
                "view",
                str(tmp_path),
                "--kind",
                "state-network",
                "--target",
                "HO@ground",
                "--terminal-reaction",
                channel_id,
                "--require",
                "reaction_energy_relation=not_applicable",
                "--require-available",
                "delta_h_eV",
                "--require-available",
                "delta_g_eV",
            ]
        )
        == 0
    )
    trace = _selection_metadata(Path(capsys.readouterr().out.strip()))
    assert trace["reaction_ids"] == [channel_id]


def test_needs_cli_detail_is_an_explicit_optional_view(tmp_path: Path, capsys) -> None:
    export.write(tmp_path, analyze(Case("analysis", ("Ar",)), EvidenceCatalog.load_paths(())))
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
        analysis.query(DataRequest(request.candidate.id, quantity)).document()
    saved = export.write(tmp_path, analysis)
    channel = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    report = needs.build(saved, detail=True, reactions=[channel])
    assert saved_quantities(saved, channel["id"])["delta_h_standard_eV"]["status"] == "available"
    assert all(row["judgment"] != "delta_h_standard_eV" for row in report["details"])
    (finding,) = [row for row in report["details"] if row["judgment"] == "delta_g_eV"]
    assert finding["responsibility"] == "source_review"
    saved_work = saved_quantities(saved, channel["id"])["delta_g_eV"]
    assert finding["reason"] == saved_work["reason"]
    assert finding["requirements"] == sorted(
        {item["quantity"] for item in saved_work["requirements"]}
    )
    assert finding["prerequisites"] == saved_work["requirements"]
    assert saved_quantities(saved, channel["id"])["delta_g_eV"]["status"] == "unavailable"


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
        screening=Screening(layers=("thermochemistry", "rate_coefficient")),
        reactions=(request,),
    )
    export.write(tmp_path, analyze(case, EvidenceCatalog(reaction_records=(source,))))

    assert (
        main(["needs", str(tmp_path), "--require", "element_charge_conservation=fail", "--detail"])
        == 0
    )
    report = yamlio.load(capsys.readouterr().out)
    reaction_findings = {
        row["judgment"] for row in report["details"] if row["subject"] == "reaction"
    }
    assert reaction_findings == {"conservation", "consistency"}
    (dataset_finding,) = [row for row in report["details"] if row["subject"] == "dataset"]
    assert dataset_finding["dataset_id"] == dataset.id
    assert dataset_finding["responsibility"] == "source_review"
    assert dataset_finding["requirements"] == ["unit"]
    assert report["coverage"]["quantities"]["rate_coefficient"]["by_label"] == {"not_applicable": 1}
