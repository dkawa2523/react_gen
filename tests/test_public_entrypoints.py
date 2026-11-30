"""Public result locations, selection boundaries and concise saved-report output."""

from __future__ import annotations

from copy import deepcopy
from csv import DictReader
from pathlib import Path
from shutil import copytree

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
                "case": {
                    "gases": ["Ar"],
                    "supplies": ["e"],
                    "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "requirements": requirements or {},
                "output": {
                    "directory": "out",
                    "selection": selection or {},
                    "views": views or [],
                },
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
    expected = export.read(published_run / "result" / "result.yaml", verify_views=True)
    for location in (
        published_run,
        published_run / "run.yaml",
        published_run / "result",
        published_run / "result" / "result.yaml",
    ):
        assert export.read(location, verify_views=True) == expected
        assert main(["needs", str(location)]) == 0
        assert yamlio.load(capsys.readouterr().out)["input"] == expected["input"]
    assert main(["view", str(published_run), "--kind", "csv"]) == 0
    capsys.readouterr()
    assert not (published_run / "reactions.csv").exists()
    assert main(["view", str(published_run / "run.yaml"), "--kind", "network"]) == 0
    assert Path(capsys.readouterr().out.strip()).parent == published_run / "result" / "graphs"


def test_relocated_run_uses_relative_manifest_artifact(published_run, tmp_path):
    moved = tmp_path / "relocated"
    copytree(published_run, moved)
    assert export.read(moved) == export.read(published_run)


def test_default_reports_follow_the_request_and_saved_delivery(tmp_path, capsys):
    config = _config(
        tmp_path,
        requirements={"reactions": ["rate_coefficient"]},
        selection={"process": "elastic"},
        views=[{"kind": "network"}, {"kind": "dnt"}],
    )
    raw = yamlio.load(config.raw)
    raw["case"]["screening"]["processes"].append("ionization")
    config.path.write_text(yamlio.dump(raw), encoding="utf-8")
    directory = run(Config.load(config.path)).directory
    root = directory / "result"
    canonical = root / "result.yaml"
    payload = export.read(canonical)
    all_ids = {row["id"] for row in payload["reactions"]}
    requested = {row["target"] for row in payload["delivery"]["coverage"]}
    assert set() < requested < all_ids
    assert not payload["delivery"]["reaction_ids"]
    for location in (canonical, directory):
        assert main(["needs", str(location), "--detail"]) == 0
        report = yamlio.load(capsys.readouterr().out)
        assert report["selection_scope"]["scope"] == "requested"
        assert report["selection_scope"]["reactions"] == len(requested)
        assert {row["target"] for row in report["delivery"]["pending"]} == requested
        assert main(["view", str(location), "--kind", "csv"]) == 0
        selected = Path(capsys.readouterr().out.strip())
        assert selected == root / "selection/delivered/reactions.delivered.csv"
        with selected.open(encoding="utf-8", newline="") as stream:
            assert list(DictReader(stream)) == []
    assert main(["needs", str(canonical), "--scope", "delivered"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == 0
    assert main(["needs", str(canonical), "--scope", "candidates"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == len(all_ids)
    assert main(["view", str(canonical), "--kind", "network"]) == 0
    regenerated = Path(capsys.readouterr().out.strip())
    assert regenerated.read_bytes() == (directory / "views/1/network.html").read_bytes()
    assert main(["view", str(canonical), "--kind", "dnt"]) == 0
    capsys.readouterr()
    regenerated = root / "selection/delivered/dnt/dnt_inputs.yaml"
    assert regenerated.read_bytes() == (directory / "views/2/dnt_inputs.yaml").read_bytes()
    assert yamlio.load(regenerated.read_bytes())["analysis"]["reaction_scope"] == "delivered"
    original = regenerated.read_bytes()
    assert main(["view", str(canonical), "--kind", "dnt", "--family", "ion"]) == 0
    capsys.readouterr()
    filtered = root / "selection/delivered/filtered/dnt/dnt_inputs.yaml"
    assert yamlio.load(filtered.read_bytes())["analysis"]["reaction_selection"] == "family=ion"
    assert regenerated.read_bytes() == original
    table = root / "reactions.csv"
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
                    "gases": [gas],
                    "supplies": ["e"],
                    "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
                    "limits": {"max_atoms": 1, "max_depth": 1},
                }
            ),
            encoding="utf-8",
        )
        return path

    argon, helium = case("Ar"), case("He")
    first, second = tmp_path / "argon", tmp_path / "helium"
    assert main(["analyze", "--input", str(argon), "--out", str(first)]) == 0
    assert main(["view", str(first), "--kind", "network"]) == 0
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
    canonical = published_run / "result" / "result.yaml"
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
    canonical = published_run / "result" / "result.yaml"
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
        other.write_bytes((published_run / "result" / "result.yaml").read_bytes())
        report["artifacts"]["result"]["path"] = "../outside.yaml"
    elif change == "ambiguous":
        (published_run / "result.yaml").write_bytes(
            (published_run / "result" / "result.yaml").read_bytes()
        )
    elif change == "format":
        report["format"] = 999
    else:
        report.pop("artifacts")
    manifest.write_text(yamlio.dump(report), encoding="utf-8")
    with pytest.raises((OSError, ValueError)):
        export.read(published_run)


def test_public_selection_uses_collision_families_and_unknown_families_fail(tmp_path, capsys):
    config = _config(tmp_path, selection={"family": "electron", "process": "elastic"})
    assert config.selection["family"] == "electron"
    directory = run(config).directory
    payload = export.read(directory)
    assert len(selected_reactions(payload, family="electron")) == 1
    assert main(["needs", str(directory), "--family", "electron"]) == 0
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == 1
    assert main(["needs", str(directory), "--family", "electorn"]) == 2
    assert "unsupported reaction selection family" in capsys.readouterr().err
    with pytest.raises(ValueError, match="unsupported reaction selection family"):
        _config(tmp_path / "invalid", selection={"family": "electorn"})
    custom = _config(tmp_path / "custom", selection={"process": "source_specific_process"})
    assert custom.selection["process"] == "source_specific_process"


@pytest.mark.parametrize(
    "proposition", ["energy", "typo_proposition", "collision_energy_necessary_condition"]
)
def test_view_and_workflow_reject_unsaved_propositions(tmp_path, proposition):
    config = _config(tmp_path, selection={"verdicts": {proposition: "pass"}})
    payload = export.document(analyze(config.case, EvidenceCatalog()))
    with pytest.raises(ValueError, match="not saved"):
        run(config)
    with pytest.raises(ValueError, match="not saved"):
        selected_reactions(payload, verdicts={proposition: "pass"})


def test_text_needs_keeps_delivery_only_incompleteness_under_filters(tmp_path, capsys):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["Ar"],
                    "screening": {"families": [], "layers": []},
                    "data_selection": {
                        "targets": {"He@ground": {"mass_amu": {"record": "not-present"}}}
                    },
                },
                "requirements": {},
                "output": {"directory": "out"},
            }
        ),
        encoding="utf-8",
    )
    config = Config.load(path)
    result = run(config)
    assert not result.complete
    canonical = result.directory / "result" / "result.yaml"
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
        assert "check the data_selection target" in text
    assert canonical.read_bytes() == original


def test_text_needs_shows_completed_delivery_and_exploration(published_run, capsys):
    assert main(["needs", str(published_run), "--format", "text"]) == 0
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
                "case": {
                    "gases": ["Ar"],
                    "supplies": ["e"],
                    "screening": {
                        "families": ["electron"],
                        "processes": ["excitation"],
                        "layers": [],
                    },
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "evidence": [str(Path(__file__).resolve().parents[1] / "registry")],
                "requirements": {"states": ["mass_amu"]},
                "output": {"directory": "out"},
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
    result = tmp_path / "result"
    assert (
        main(
            [
                "analyze",
                "--input",
                str(root / "cases/ar/case.yaml"),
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
    request = next(iter(payload["quantity_results"].values()))["request"]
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
    report = needs.build(payload, preparation=preparation)
    assert report["run"]["preparation"][0]["attempts"] == attempts[:1]
    scoped = needs.build(
        payload,
        preparation=preparation,
        reactions=payload["reactions"],
    )
    assert scoped["run"]["preparation"] == []
    missing = needs.build(payload, preparation=preparation, data_missing_only=True)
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
    assert report["quantity_results"] == [expected]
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
    path = tmp_path / "case.yaml"
    path.write_text(yamlio.dump(config.case.document()), encoding="utf-8")
    destination = tmp_path / "analysis"
    original = export.write

    def fail(directory, analysis):
        if partial:
            original(directory, analysis)
            raise export.PartialOutputError("canonical result saved; CSV incomplete")
        raise OSError("canonical result could not be committed")

    monkeypatch.setattr(export, "write", fail)
    arguments = (
        ["analyze", "--input", str(path)]
        if command == "analyze"
        else ["run", "--config", str(config.path)]
    )
    assert main([*arguments, "--out", str(destination)]) == (1 if partial else 2)
    canonical = (
        destination / "result.yaml"
        if command == "analyze"
        else destination / "result" / "result.yaml"
    )
    assert canonical.exists() == partial
    if partial:
        assert export.read(destination) == export.read(canonical)


def test_run_auxiliary_io_failure_keeps_readable_canonical_result(tmp_path, monkeypatch, capsys):
    config = _config(tmp_path, views=[{"kind": "network"}])
    from reactgen_workflow import runner

    def fail_view(*args, **kwargs):
        raise OSError("requested view cannot be written")

    monkeypatch.setattr(runner, "view", fail_view)

    assert main(["run", "--config", str(config.path)]) == 1
    assert str(config.output / "result" / "result.yaml") in capsys.readouterr().err
    manifest = yamlio.load((config.output / "run.yaml").read_bytes())
    assert manifest["status"] == "incomplete"
    assert export.read(config.output) == export.read(config.output / "result")


def test_run_publication_protocol_failure_remains_an_execution_error(tmp_path, monkeypatch):
    config = _config(tmp_path, views=[{"kind": "network"}])
    from reactgen_workflow import runner

    def invalid_view(*args, **kwargs):
        raise ValueError("invalid view protocol")

    monkeypatch.setattr(runner, "view", invalid_view)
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
    assert str(config.output / "result" / "result.yaml") in error
    assert "cannot publish run manifest" in error
    assert not (config.output / "run.yaml").exists()
    assert export.read(config.output / "result")
