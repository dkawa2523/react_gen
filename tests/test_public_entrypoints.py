"""Public result locations, selection boundaries and concise saved-report output."""

from __future__ import annotations

import json
from copy import deepcopy
from csv import DictReader
from pathlib import Path
from shutil import copytree
from xml.etree import ElementTree

import pytest

from reactgen import export, needs, yamlio
from reactgen.case import Case, Limits, Screening
from reactgen.chemistry import candidate_state
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import Property, StateRecord, normalized_dataset
from reactgen_workflow.config import Config
from reactgen_workflow.runner import run


def _config(
    tmp_path: Path,
    *,
    requirements: dict | None = None,
    selection: dict | None = None,
    views: list[dict] | None = None,
) -> Config:
    path = tmp_path / "config.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"], "supplies": ["e"]},
                "exploration": {
                    "families": ["electron"],
                    "processes": ["elastic"],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "assessments": [{"layer": "state"}, {"layer": "energy"}],
                "output": {"directory": "out", "views": views or []},
                "delivery": {"quantities": requirements or {}} | (selection or {}),
            }
        ),
        encoding="utf-8",
    )
    return Config.load(path)


@pytest.fixture
def published_run(tmp_path: Path) -> Path:
    return run(_config(tmp_path)).directory


def test_run_manifest_and_analysis_locations_resolve_the_same_result(published_run, capsys):
    assert set(yamlio.load((published_run / "run.yaml").read_bytes())["artifacts"]) == {"result"}
    expected = export.read(published_run / "candidates" / "result.yaml", verify_views=True)
    with (published_run / "delivered/reactions.csv").open(encoding="utf-8", newline="") as stream:
        assert {row["id"] for row in DictReader(stream)} == set(
            expected["delivery"]["reaction_ids"]
        )
    for location in (
        published_run,
        published_run / "run.yaml",
        published_run / "candidates",
        published_run / "candidates" / "result.yaml",
    ):
        assert export.read(location, verify_views=True) == expected
        assert main(["needs", str(location)]) == 0
        assert yamlio.load(capsys.readouterr().out)["input"] == expected["input"]
    family_index = published_run / "families/summary.csv"
    assert family_index.is_file()
    family_index.unlink()
    (published_run / "selection.csv").unlink()
    assert main(["view", str(published_run), "--kind", "csv"]) == 0
    capsys.readouterr()
    assert (published_run / "selection.csv").is_file()
    assert not family_index.exists()
    assert main(["view", str(published_run), "--kind", "families"]) == 0
    capsys.readouterr()
    assert family_index.is_file()
    assert not (published_run / "reactions.csv").exists()
    assert main(["view", str(published_run / "run.yaml"), "--kind", "report"]) == 0
    assert Path(capsys.readouterr().out.strip()).parent == published_run / "figures"


def test_relocated_run_uses_relative_manifest_artifact(published_run, tmp_path):
    moved = tmp_path / "relocated"
    copytree(published_run, moved)
    # The artifact is resolved relative to the copied manifest.
    (moved / "candidates").rename(moved / "analysis-records")
    manifest = moved / "run.yaml"
    report = yamlio.load(manifest.read_bytes())
    report["artifacts"]["result"]["path"] = "analysis-records/result.yaml"
    manifest.write_text(yamlio.dump(report), encoding="utf-8")
    assert export.read(moved) == export.read(published_run)


def test_configured_views_of_different_targets_keep_separate_files(tmp_path, capsys):
    views = [
        {"kind": "report", "target": "Ar"},
        {"kind": "report"},
        {"kind": "report", "target": "e"},
    ]
    directory = run(_config(tmp_path, views=views)).directory
    graphs = directory / "figures"
    originals = {path: path.read_bytes() for path in graphs.rglob("index.html")}
    assert len(originals) == 3
    assert graphs / "index.html" in originals
    for target in ("Ar", "e"):
        assert main(["view", str(directory), "--kind", "report", "--target", target]) == 0
        path = Path(capsys.readouterr().out.strip())
        assert path != graphs / "index.html"
        assert path.read_bytes() == originals[path]
    # Refuse to reuse a changed report, even when its entry page is intact.
    asset = graphs / "assets" / "data.js"
    asset.write_text("// edited locally", encoding="utf-8")
    assert main(["view", str(directory), "--kind", "report"]) == 2
    assert asset.read_text(encoding="utf-8") == "// edited locally"


def test_default_reports_follow_the_request_and_saved_delivery(tmp_path, capsys):
    config = _config(
        tmp_path,
        requirements={"per_reaction": ["rate_coefficient"]},
        selection={"process": "elastic"},
        views=[{"kind": "report"}, {"kind": "dnt"}],
    )
    raw = yamlio.load(config.raw)
    raw["exploration"]["processes"].append("ionization")
    raw["data"] = {"initial": [str(Path(__file__).resolve().parents[1] / "registry")]}
    config.path.write_text(yamlio.dump(raw), encoding="utf-8")
    directory = run(Config.load(config.path)).directory
    root = directory / "candidates"
    canonical = root / "result.yaml"
    payload = export.read(canonical)
    all_ids = {row["id"] for row in payload["reactions"]}
    requested = {row["target"] for row in payload["delivery"]["coverage"]}
    assert set() < requested < all_ids
    assert not payload["delivery"]["reaction_ids"]
    index = directory / "selection.csv"
    with index.open(encoding="utf-8", newline="") as stream:
        decisions = {row["id"]: row for row in DictReader(stream)}
    assert decisions.keys() == all_ids
    family_dir = directory / "families"
    with (family_dir / "electron.csv").open(encoding="utf-8", newline="") as stream:
        family_rows = {row["id"]: row for row in DictReader(stream)}
    assert family_rows.keys() == all_ids
    for key, row in family_rows.items():
        assert {column: row[column] for column in decisions[key]} == decisions[key]
    with (family_dir / "summary.csv").open(encoding="utf-8", newline="") as stream:
        totals = {row["family"]: row for row in DictReader(stream)}
    assert int(totals["electron"]["pending"]) == len(requested)
    assert int(totals["electron"]["outside_requested_scope"]) == len(all_ids - requested)
    assert totals["ion"]["in_search_scope"] == "False"
    assert totals["ion"]["candidates"] == "0"
    assert "collision_pass" not in totals["electron"]
    assert int(totals["electron"]["energy_pass"]) == sum(
        row["assessments"]["energy"]["verdict"] == "pass" for row in payload["reactions"]
    )
    rebuilt = tmp_path / "family-export"
    assert main(["view", str(canonical), "--kind", "families", "--out", str(rebuilt)]) == 0
    capsys.readouterr()
    assert {p.name: p.read_bytes() for p in rebuilt.iterdir()} == {
        p.name: p.read_bytes() for p in family_dir.iterdir()
    }
    for target in requested:
        assert decisions[target]["disposition"] == "pending"
        assert decisions[target]["reason"] == "required_quantities_unavailable"
        assert decisions[target]["unavailable_quantities"] == "rate_coefficient"
    assert {decisions[target]["disposition"] for target in all_ids - requested} == {
        "outside_requested_scope"
    }
    original_index = index.read_bytes()
    index.unlink()
    for location in (canonical, directory):
        assert main(["needs", str(location), "--detail"]) == 0
        report = yamlio.load(capsys.readouterr().out)
        assert report["selection_scope"]["scope"] == "requested"
        assert report["selection_scope"]["reactions"] == len(requested)
        assert {row["target"] for row in report["delivery"]["pending"]} == requested
        assert main(["view", str(location), "--kind", "csv"]) == 0
        selected = Path(capsys.readouterr().out.strip())
        assert (
            selected == (directory if location == directory else root) / "delivered/reactions.csv"
        )
        with selected.open(encoding="utf-8", newline="") as stream:
            assert list(DictReader(stream)) == []
    assert main(["needs", str(canonical), "--scope", "delivered"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == 0
    assert main(["needs", str(canonical), "--scope", "candidates"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == len(all_ids)
    assert main(["view", str(canonical), "--kind", "report"]) == 0
    regenerated = Path(capsys.readouterr().out.strip())
    assert regenerated.read_bytes() == (directory / "figures/index.html").read_bytes()
    assert main(["view", str(canonical), "--kind", "dnt"]) == 0
    capsys.readouterr()
    regenerated = root / "delivered/dnt/dnt_inputs.yaml"
    assert regenerated.read_bytes() == (directory / "delivered/dnt/dnt_inputs.yaml").read_bytes()
    assert yamlio.load(regenerated.read_bytes())["analysis"]["reaction_scope"] == "delivered"
    original = regenerated.read_bytes()
    assert main(["view", str(canonical), "--kind", "dnt", "--family", "ion"]) == 0
    filtered = Path(capsys.readouterr().out.split(" (", 1)[0])
    assert filtered.is_relative_to(root / "delivered/filtered")
    assert yamlio.load(filtered.read_bytes())["analysis"]["reaction_selection"] == "family=ion"
    assert regenerated.read_bytes() == original
    table = root / "reactions.csv"
    assert index.read_bytes() == original_index
    with table.open(encoding="utf-8", newline="") as stream:
        assert {row["id"] for row in DictReader(stream)} == all_ids
    table.write_text("stale", encoding="utf-8")
    with pytest.raises(ValueError, match="--scope candidates"):
        export.read(directory, verify_views=True)
    assert main(["view", str(directory), "--kind", "csv", "--scope", "candidates"]) == 0
    assert export.read(directory, verify_views=True) == payload


def test_analyze_uses_a_new_result_directory_and_keeps_previous_graphs(tmp_path, capsys):
    def case(gas):
        path = tmp_path / f"{gas}.yaml"
        path.write_text(
            yamlio.dump(
                {
                    "case": {"gases": [gas], "supplies": ["e"]},
                    "exploration": {
                        "families": ["electron"],
                        "processes": ["elastic"],
                        "limits": {"max_atoms": 1, "max_depth": 1},
                    },
                    "assessments": [],
                }
            ),
            encoding="utf-8",
        )
        return path

    argon, helium = case("Ar"), case("He")
    first, second = tmp_path / "argon", tmp_path / "helium"
    assert main(["analyze", "--input", str(argon), "--out", str(first)]) == 0
    with (first / "families/electron.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(DictReader(stream))
    assert rows
    assert all(row["family"] == "electron" and row["depth"] == "1" for row in rows)
    assert "disposition" not in rows[0]
    assert {name for name in rows[0] if name.endswith("_verdict")} == {
        "conservation_verdict",
        "consistency_verdict",
    }
    assert main(["view", str(first), "--kind", "report"]) == 0
    capsys.readouterr()
    original = {
        path.relative_to(first): path.read_bytes() for path in first.rglob("*") if path.is_file()
    }
    assert main(["analyze", "--input", str(helium), "--out", str(first)]) == 2
    assert "new or empty" in capsys.readouterr().err
    assert {
        path.relative_to(first): path.read_bytes() for path in first.rglob("*") if path.is_file()
    } == original
    assert main(["analyze", "--input", str(helium), "--out", str(second)]) == 0
    assert export.read(first, verify_views=True)["input"]["gases"] == ["Ar"]
    assert export.read(second, verify_views=True)["input"]["gases"] == ["He"]


@pytest.mark.parametrize(
    "field",
    [
        ("pathways",),
        ("metadata", "supply_state_ids"),
        ("metadata", "generation", "complete"),
        ("states", 0, "evidence", "related_records"),
        ("reactions", 0, "evidence", "related_records"),
    ],
)
def test_current_result_rejects_missing_saved_context(published_run, capsys, field):
    canonical = published_run / "candidates" / "result.yaml"
    payload = export.read(canonical)
    subject = payload
    for key in field[:-1]:
        subject = subject[key]
    del subject[field[-1]]
    canonical.write_text(yamlio.dump(payload), encoding="utf-8")
    with pytest.raises(ValueError, match="required property"):
        export.read(canonical)
    assert main(["needs", str(canonical), "--target", "Ar@ground"]) == 2
    assert "required property" in capsys.readouterr().err


def test_view_uses_the_same_result_bytes_as_the_manifest_hash(published_run, monkeypatch):
    canonical = published_run / "candidates" / "result.yaml"
    expected = export.read(canonical)
    replacement = deepcopy(expected)
    replacement["metadata"]["generator_version"] = "different-file"
    raw_replacement = yamlio.dump(replacement).encode("utf-8")
    original = Path.read_bytes

    def replace_after_read(path):
        raw = original(path)
        if path == canonical:
            canonical.write_bytes(raw_replacement)
        return raw

    monkeypatch.setattr(Path, "read_bytes", replace_after_read)
    assert main(["view", str(published_run), "--kind", "csv"]) == 0
    with pytest.raises(ValueError, match="checksum mismatch"):
        export.read(published_run)


@pytest.mark.parametrize(
    "change", ["checksum", "missing", "outside", "ambiguous", "format", "unpublished"]
)
def test_run_locator_rejects_broken_or_ambiguous_artifacts(published_run, tmp_path, change):
    manifest = published_run / "run.yaml"
    report = yamlio.load(manifest.read_bytes())
    if change == "checksum":
        report["artifacts"]["result"]["sha256"] = "0" * 64
    elif change == "missing":
        report["artifacts"]["result"]["path"] = "missing.yaml"
    elif change == "outside":
        other = tmp_path / "outside.yaml"
        other.write_bytes((published_run / "candidates" / "result.yaml").read_bytes())
        report["artifacts"]["result"]["path"] = "../outside.yaml"
    elif change == "ambiguous":
        (published_run / "result.yaml").write_bytes(
            (published_run / "candidates" / "result.yaml").read_bytes()
        )
    elif change == "format":
        report["format"] = 999
    else:
        report.pop("artifacts")
    manifest.write_text(yamlio.dump(report), encoding="utf-8")
    with pytest.raises((OSError, ValueError)):
        export.read(published_run)


def test_public_selection_uses_collision_families_and_unknown_families_fail(tmp_path, capsys):
    config = _config(tmp_path, selection={"process": "electron:elastic"})
    assert config.selection == {"family": "electron", "process": "elastic"}
    directory = run(config).directory
    payload = export.read(directory)
    assert len(selected_reactions(payload, family="electron")) == 1
    assert main(["needs", str(directory), "--process", "electron:elastic"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == 1
    assert main(["needs", str(directory), "--family", "electorn"]) == 2
    assert "unsupported reaction selection family" in capsys.readouterr().err
    with pytest.raises(ValueError, match="unsupported reaction selection family"):
        _config(tmp_path / "invalid", selection={"family": "electorn"})
    with pytest.raises(ValueError, match="delivery.process conflicts with delivery.family"):
        _config(tmp_path / "conflict", selection={"family": "ion", "process": "electron:elastic"})
    custom = _config(tmp_path / "custom", selection={"process": "source.measurement/v2"})
    assert custom.selection["process"] == "source.measurement/v2"


def test_configured_figure_keeps_the_literal_process_of_a_qualified_selector(tmp_path):
    written = "electron:electron:line1"
    config = _config(
        tmp_path,
        selection={"process": written},
        views=[{"kind": "reaction-network", "scope": "candidates", "process": written}],
    )
    data = yamlio.load(config.raw)
    data["case"]["explicit_reactions"] = [
        {"equation": "e + Ar -> e + Ar", "process": "electron:line1"}
    ]
    del data["exploration"]["processes"]
    config.path.write_text(yamlio.dump(data), encoding="utf-8")
    result = run(Config.load(config.path))
    saved = export.read(result.directory)
    (branch,) = [row for row in saved["reactions"] if row["process"] == "electron:line1"]
    assert [row["target"] for row in saved["delivery"]["coverage"]] == [branch["id"]]
    (figure,) = result.report["figures"]
    # The SVG is generated by this run from the test input.
    tree = ElementTree.parse(result.directory / figure["path"])  # noqa: S314
    metadata = json.loads(tree.findtext("{http://www.w3.org/2000/svg}metadata"))
    assert metadata["reaction_ids"] == [branch["id"]]
    assert metadata["selection"]["process"] == branch["process"]


@pytest.mark.parametrize(
    "proposition", ["energy", "typo_proposition", "collision_energy_necessary_condition"]
)
def test_view_and_workflow_reject_unsaved_propositions(tmp_path, proposition):
    config = _config(tmp_path)
    payload = export.document(analyze(config.case, EvidenceCatalog()))
    with pytest.raises(ValueError, match="not saved"):
        _config(tmp_path, selection={"verdicts": {proposition: "pass"}})
    with pytest.raises(ValueError, match="not saved"):
        selected_reactions(payload, verdicts={proposition: "pass"})
    with pytest.raises(ValueError, match=r"output.views\[0\].*not saved"):
        _config(tmp_path, views=[{"kind": "state-network", "require": {proposition: "pass"}}])


@pytest.mark.parametrize(
    "view",
    [
        {"kind": "report", "require_available": ["invalid_amount"]},
        {"kind": "report", "via_state": "Ar", "target": "Ar"},
        {"kind": "state-network", "start_state": "Ar", "via_state": "Ar@ground", "target": "e"},
        {"kind": "energy-profile", "target": "Ar", "terminal_reaction": "Ar"},
        {"kind": "state-network", "level_resolution": "resolved"},
        {"kind": "dnt", "level_resolution": "group", "scope": "delivered"},
    ],
)
def test_invalid_configured_views_stop_before_any_run_output(tmp_path, view):
    with pytest.raises(ValueError, match=r"output.views\[0\]"):
        _config(tmp_path, views=[view])
    assert main(["check", "--config", str(tmp_path / "config.yaml")]) == 2
    assert main(["run", "--config", str(tmp_path / "config.yaml")]) == 2
    assert not (tmp_path / "out").exists()


def test_configured_dnt_filters_are_distinct_and_match_saved_queries(tmp_path, capsys):
    views = [{"kind": "dnt", "family": "electron"}, {"kind": "dnt", "family": "ion"}]
    config = _config(tmp_path, views=[*views, {**views[0], "scope": "delivered", "require": {}}])
    assert len(config.views) == 2
    result = run(config)
    assert len({row["path"] for row in result.report["dnt"]}) == 2
    for row in result.report["dnt"]:
        family = row["selection"]["family"]
        published = result.directory / row["path"]
        initial = published.read_bytes()
        assert yamlio.load(initial)["analysis"]["reaction_selection"] == "family=" + family
        assert main(["view", str(result.directory), "--kind", "dnt", "--family", family]) == 0
        replayed = Path(capsys.readouterr().out.split(" (", 1)[0])
        assert replayed == published
        assert replayed.read_bytes() == initial


@pytest.mark.parametrize("empty", [True, False])
def test_empty_delivery_filter_distinguishes_generated_and_matched_reactions(tmp_path, empty):
    from reactgen.delivery import read_delivery

    config = _config(tmp_path, selection={"process": "custom_unseen_process"})
    if empty:
        inputs = yamlio.load(config.path.read_bytes())
        inputs["exploration"]["processes"] = []
        config.path.write_text(yamlio.dump(inputs), encoding="utf8")
        config = Config.load(config.path)
    result = run(config)
    payload = export.read(result.directory)
    assert len(payload["reactions"]) == int(not empty)
    counts = {
        "process": "custom_unseen_process",
        "candidate_count": int(not empty),
        "matched_count": 0,
    }
    assert needs.build(payload)["delivery"]["reaction_scope"] == counts
    assert main(["export", str(result.directory), "--out", str(tmp_path / "package")]) == 0
    assert read_delivery(tmp_path / "package")["source_run"]["reaction_scope"] == counts


def test_text_needs_keeps_delivery_only_incompleteness_under_filters(tmp_path, capsys):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "data": {
                    "selection": {"targets": {"He@ground": {"mass_amu": {"record": "not-present"}}}}
                },
                "output": {"directory": "out"},
                "delivery": {"quantities": {}},
            }
        ),
        encoding="utf-8",
    )
    config = Config.load(path)
    result = run(config)
    assert not result.complete
    canonical = result.directory / "candidates" / "result.yaml"
    original = canonical.read_bytes()
    for filters in ([], ["--data-missing"], ["--family", "electron"], ["--detail"]):
        args = ["needs", str(result.directory), *filters]
        assert main(args) == 0
        report = yamlio.load(capsys.readouterr().out)
        assert report["delivery"]["completion"]["selection"] is False
        assert main([*args, "--format", "text"]) == 0
        text = capsys.readouterr().out
        assert "Delivery: incomplete" in text
        assert "selection=incomplete" in text
        assert report["summary"]["known_prerequisites"] == 0
        assert "He@ground" in text
        assert "selection_target_not_generated" in text
        assert "data.selection" in text
    assert canonical.read_bytes() == original


def test_text_needs_shows_completed_delivery_and_exploration(tmp_path, capsys):
    config = _config(tmp_path)
    raw = yamlio.load(config.raw)
    raw["data"] = {"initial": [str(Path(__file__).resolve().parents[1] / "registry")]}
    config.path.write_text(yamlio.dump(raw), encoding="utf-8")
    delivered = run(Config.load(config.path)).directory
    assert main(["needs", str(delivered), "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "Candidate exploration completed within the configured scope" in text
    assert "Delivery: complete" in text
    assert "selection=complete" in text
    assert "1 reactions delivered" in text


def test_text_needs_keeps_population_issue_and_saved_next_action(tmp_path, capsys):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"], "supplies": ["e"]},
                "exploration": {
                    "families": ["electron"],
                    "processes": ["excitation"],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "assessments": [{"layer": "state"}, {"layer": "energy"}],
                "data": {"initial": [str(Path(__file__).resolve().parents[1] / "registry")]},
                "output": {"directory": "out"},
                "delivery": {"quantities": {"per_state": ["mass_amu"]}},
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    assert not result.complete
    assert main(["needs", str(result.directory)]) == 0
    report = yamlio.load(capsys.readouterr().out)
    representation = report["delivery"]["representation"]
    assert representation["status"] == "unresolved"
    assert main(["needs", str(result.directory), "--data-missing", "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert report["generation"]["complete"]
    assert "Candidate exploration completed within the configured scope" in text
    assert "Population representation: unresolved" in text
    for issue in representation["issues"]:
        assert issue["reason"] in text
        assert issue["next_action"] in text


def test_text_needs_shows_saved_exploration_limit(tmp_path, capsys):
    root = Path(__file__).resolve().parents[1]
    case = tmp_path / "case.yaml"
    case.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"], "supplies": ["e"]},
                "exploration": {"limits": {"max_atoms": 1, "max_depth": 1}},
            }
        ),
        encoding="utf-8",
    )
    result = tmp_path / "result"
    assert (
        main(
            [
                "analyze",
                "--input",
                str(case),
                "--evidence",
                str(root / "registry"),
                "--out",
                str(result),
            ]
        )
        == 1
    )
    capsys.readouterr()
    assert main(["needs", str(result), "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "Partial candidate exploration" in text
    assert "max_depth=1" in text


def test_scoped_needs_excludes_unrelated_requested_quantities_and_retains_dependencies():
    case = Case(
        "quantity scope",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(families=("electron",), processes=("elastic", "ionization"), layers=()),
    )
    payload = export.document(analyze(case, EvidenceCatalog()))
    elastic = selected_reactions(payload, process="elastic")
    ion = selected_reactions(payload, process="ionization")[0]
    selected = DataRequest(elastic[0]["id"], "threshold_eV", definition="channel_threshold")
    unrelated = DataRequest(ion["id"], "threshold_eV", definition="channel_threshold")
    dependency = DataRequest("He@ground", "mass_amu")

    def unavailable(request):
        return {
            **request.document(),
            "request": request.document(),
            "status": "unavailable",
            "label": "data_missing",
            "blocking_causes": ["data_missing"],
            "reason": "source required",
            "requirements": [
                {
                    "responsibility": "source_information",
                    "target": request.target,
                    "quantity": request.quantity,
                    "reason": "source required",
                    "data_request": request.document(),
                }
            ],
        }

    payload["quantity_results"] = {
        request.key: unavailable(request) for request in (selected, unrelated, dependency)
    }
    payload["quantity_results"][selected.key]["dependency_requests"] = [dependency.document()]
    for with_delivery in (False, True):
        sample = deepcopy(payload)
        if with_delivery:
            sample["delivery"] = {
                "selection": {},
                "required_keys": [selected.key, unrelated.key],
                "independent_keys": [],
                "completion": {},
                "representation": {},
                "reaction_ids": [],
                "selection_pending": [],
                "coverage": [],
                "excluded": [],
            }
        report = needs.build(sample, reactions=elastic, detail=True)
        targets = {
            item["request"]["target"] for item in report["details"] if item["subject"] == "quantity"
        }
        assert targets == {selected.target, dependency.target}
        assert unrelated.target not in targets
        whole = needs.build(sample, scope="candidates", detail=True)
        assert any(
            item.get("request", {}).get("target") == unrelated.target for item in whole["details"]
        )


def test_run_needs_keeps_independent_foreign_quantity(tmp_path, capsys):
    config = _config(
        tmp_path, requirements={"targets": {"foreign": {"target": "He", "quantity": "mass_amu"}}}
    )
    result = run(config)
    assert main(["needs", str(result.directory), "--detail"]) == 0
    saved = yamlio.load(capsys.readouterr().out)
    assert any(item.get("request", {}).get("target") == "He@ground" for item in saved["details"])


def test_run_preparation_uses_complete_requests_and_selected_quantity_scope(tmp_path):
    result = run(
        _config(
            tmp_path,
            requirements={
                "targets": {
                    "foreign": {
                        "target": "F",
                        "quantity": "ionization_energy_eV",
                        "related_state": "F+",
                    }
                }
            },
        )
    )
    payload = export.read(result.directory)
    request = next(
        record["request"]
        for record in payload["quantity_results"].values()
        if record["quantity"] == "ionization_energy_eV" and record["target"] == "F@ground"
    )
    alternatives = [
        request | {"definition": "atomic"},
        request | {"related_state": "F+@other"},
        request | {"conditions": {"gas_temperature_K": 500.0}},
        request | {"reference": {"temperature_K": 500.0}},
    ]
    attempts = [
        {"request": row, "status": "needs_input", "reason": "specify the calculation model"}
        for row in [request, *alternatives]
    ]
    preparation = [
        {
            "id": "calc",
            "operation": "compute.endpoints",
            "when": "missing",
            "status": "blocked",
            "attempts": attempts,
        }
    ]
    original = deepcopy(preparation)
    manifest = result.report | {"preparation": preparation}
    report = needs.build(payload, run=manifest)
    assert report["run"]["preparation"][0]["attempts"] == attempts[:1]
    scoped = needs.build(
        payload,
        run=manifest,
        reactions=payload["reactions"],
    )
    assert scoped["run"]["preparation"] == []
    missing = needs.build(payload, run=manifest, data_missing_only=True)
    assert missing["run"] == report["run"]
    report["run"]["preparation"][0]["attempts"][0]["reason"] = "changed returned document"
    assert preparation == original


def test_needs_and_records_text_project_the_same_structured_reports(tmp_path, capsys, monkeypatch):
    state = candidate_state({"Ar": 1}, 0)
    source = StateRecord(
        "argon-ground",
        state,
        properties={
            "excitation_energy_eV": Property(
                0.0,
                "eV",
                tier="reviewed",
                review_scope=("excitation_energy_eV",),
            )
        },
    )
    case = Case(
        "text",
        ("Ar",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(families=(), layers=()),
    )
    directory = tmp_path / "result"
    export.write(directory, analyze(case, EvidenceCatalog((source,))))
    original = (directory / "result.yaml").read_bytes()
    from reactgen import cli

    for command, options, formatter_name in (
        ("needs", [], "needs_text"),
        ("records", ["--target", state.id, "--quantity", "excitation_energy_eV"], "records_text"),
    ):
        assert main([command, str(directory), *options]) == 0
        yaml_report = yamlio.load(capsys.readouterr().out)
        assert main([command, str(directory), *options, "--format", "yaml"]) == 0
        assert yamlio.load(capsys.readouterr().out) == yaml_report
        formatter = getattr(cli, formatter_name)
        received = []

        def observed(report, _received=received, _formatter=formatter, **kwargs):
            _received.append(report)
            return _formatter(report, **kwargs)

        with monkeypatch.context() as patch:
            patch.setattr(cli, formatter_name, observed)
            assert main([command, str(directory), *options, "--format", "text"]) == 0
        text = capsys.readouterr().out
        assert received == [yaml_report]
        assert ("Needs:" if command == "needs" else "Records:") in text
        if command == "records":
            assert "0.0 eV" in text
    assert (directory / "result.yaml").read_bytes() == original


@pytest.mark.parametrize(
    "quantity",
    [
        "delta_g_eV",
        "state_energy_difference_eV",
        "collision_energy_margin_eV",
    ],
)
def test_records_exposes_canonical_complete_quantity_requests(tmp_path, capsys, quantity):
    analysis = analyze(_config(tmp_path).case, EvidenceCatalog())
    (reaction,) = analysis.candidates.reactions.values()
    expected = analysis.query(DataRequest(reaction.id, quantity)).document()
    directory = tmp_path / "result"
    export.write(directory, analysis)
    original = (directory / "result.yaml").read_bytes()
    assert main(["records", str(directory), "--target", reaction.id, "--quantity", quantity]) == 0
    report = yamlio.load(capsys.readouterr().out)
    assert report["quantity"] == quantity
    assert expected in report["quantity_results"]
    assert all(row["quantity"] == quantity for row in report["quantity_results"])
    assert len({DataRequest(**row["request"]).key for row in report["quantity_results"]}) == len(
        report["quantity_results"]
    )
    assert (directory / "result.yaml").read_bytes() == original


def test_records_text_distinguishes_complete_requests_at_other_points(tmp_path, capsys):
    case = _config(tmp_path).case
    (reaction,) = analyze(case, EvidenceCatalog()).candidates.reactions.values()
    dataset = normalized_dataset(
        {
            "id": "rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "unit": "m3/s",
            "observable": "reaction_rate",
            "parameters": {"value": 1e-15},
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 300,
                "maximum": 500,
                "unit": "K",
            },
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
        }
    )
    analysis = analyze(case, EvidenceCatalog(overlay_datasets={reaction.id: (dataset,)}))
    for temperature, definition in ((300, None), (500, None), (500, "reaction_rate")):
        result = analysis.query(
            DataRequest(
                reaction.id,
                "rate_coefficient",
                definition=definition,
                conditions={"gas_temperature_K": temperature},
            )
        )
        assert result.status == "available"
    directory = tmp_path / "result"
    export.write(directory, analysis)
    options = ["records", str(directory), "--target", reaction.id, "--quantity", "rate_coefficient"]
    assert main(options) == 0
    report = yamlio.load(capsys.readouterr().out)
    assert main([*options, "--format", "text"]) == 0
    blocks = capsys.readouterr().out.split("rate_coefficient: available; 1e-15 m3/s")[1:]
    assert len(blocks) == 3
    for result, block in zip(report["quantity_results"], blocks, strict=True):
        request = result["request"]
        assert f"conditions: {request['conditions']}" in block
        if "definition" in request:
            assert f"definition: {request['definition']}" in block


@pytest.mark.parametrize("partial", [False, True])
@pytest.mark.parametrize("command", ["analyze", "run"])
def test_cli_distinguishes_unsaved_and_saved_partial_results(
    tmp_path, monkeypatch, partial, command
):
    config = _config(tmp_path)
    destination = tmp_path / "analysis"
    original = export.write

    def fail(directory, analysis):
        if partial:
            original(directory, analysis)
            raise export.PartialOutputError("canonical result saved; CSV incomplete")
        raise OSError("canonical result could not be committed")

    monkeypatch.setattr(export, "write", fail)
    arguments = (
        ["analyze", "--input", str(config.path)]
        if command == "analyze"
        else ["run", "--config", str(config.path)]
    )
    assert main([*arguments, "--out", str(destination)]) == (1 if partial else 2)
    canonical = (
        destination / "result.yaml"
        if command == "analyze"
        else destination / "candidates" / "result.yaml"
    )
    assert canonical.exists() == partial
    if partial:
        assert export.read(destination) == export.read(canonical)


def test_run_auxiliary_io_failure_keeps_readable_canonical_result(tmp_path, monkeypatch, capsys):
    config = _config(tmp_path, views=[{"kind": "report"}])
    from reactgen_workflow import runner

    def fail_view(*args, **kwargs):
        raise OSError("requested view cannot be written")

    monkeypatch.setattr(runner, "publish_view", fail_view)

    assert main(["run", "--config", str(config.path)]) == 1
    assert str(config.output / "candidates" / "result.yaml") in capsys.readouterr().err
    manifest = yamlio.load((config.output / "run.yaml").read_bytes())
    assert manifest["status"] == "incomplete"
    assert export.read(config.output) == export.read(config.output / "candidates")


def test_unavailable_view_target_preserves_delivery_and_other_requested_outputs(tmp_path, capsys):
    from reactgen.delivery import read_delivery

    example = Path(__file__).resolve().parents[1] / "cases/elastic"
    config = yamlio.load((example / "config.yaml").read_bytes())
    config["data"]["initial"] = [str(example / "argon_state.yaml")]
    config["output"] = {
        "directory": "run",
        "views": [{"kind": "state-network", "target": "Ne"}, {"kind": "dnt"}],
    }
    path = tmp_path / "input.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    assert main(["check", "--config", str(path)]) == 0
    assert main(["run", "--config", str(path)]) == 1
    run_dir = tmp_path / "run"
    captured = capsys.readouterr()
    assert "unknown target" in captured.err
    assert "rgen export" in captured.out
    manifest = yamlio.load((run_dir / "run.yaml").read_bytes())
    assert manifest["status"] == "incomplete"
    assert all(manifest["completion"].values())
    assert (run_dir / manifest["dnt"][0]["path"]).is_file()
    assert main(["needs", str(run_dir), "--format", "text"]) == 0
    assert manifest["error"] in capsys.readouterr().out
    assert (
        main(["view", str(run_dir), "--kind", "report", "--target", "Ar", "--via-state", "Ar"]) == 2
    )
    assert "via_state" in capsys.readouterr().err
    assert main(["export", str(run_dir), "--out", str(tmp_path / "delivery")]) == 1
    handoff = read_delivery(tmp_path / "delivery")
    assert handoff["source_run"]["output_publication"] == "incomplete"
    assert {row["id"] for row in handoff["reactions"]} == set(
        export.read(run_dir)["delivery"]["reaction_ids"]
    )
    assert {q["value"] for q in handoff["quantities"].values()} == {0}


def test_run_publication_protocol_failure_remains_an_execution_error(tmp_path, monkeypatch):
    config = _config(tmp_path, views=[{"kind": "report"}])
    from reactgen_workflow import runner

    def invalid_view(*args, **kwargs):
        raise ValueError("invalid view protocol")

    monkeypatch.setattr(runner, "publish_view", invalid_view)
    assert main(["run", "--config", str(config.path)]) == 2
    manifest = yamlio.load((config.output / "run.yaml").read_bytes())
    assert manifest["status"] == "failed"
    assert export.read(config.output)


def test_run_manifest_publication_failure_preserves_partial_error(tmp_path, monkeypatch, capsys):
    config = _config(tmp_path)
    from reactgen_workflow import runner

    original = runner._save

    def fail_manifest(path, document):
        if path.name == "run.yaml":
            raise OSError("manifest cannot be written")
        return original(path, document)

    monkeypatch.setattr(runner, "_save", fail_manifest)
    assert main(["run", "--config", str(config.path)]) == 1
    error = capsys.readouterr().err
    assert str(config.output / "candidates" / "result.yaml") in error
    assert "cannot publish run manifest" in error
    assert not (config.output / "run.yaml").exists()
    assert export.read(config.output / "candidates")
