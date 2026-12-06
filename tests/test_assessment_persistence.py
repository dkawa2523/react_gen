"""Saved meaning, dependencies and concrete work stay consistent across views."""

from __future__ import annotations

import csv
from copy import deepcopy
from io import StringIO
from pathlib import Path

import pytest
from quantity_helpers import saved_quantities

from reactgen import export, needs, yamlio
from reactgen.case import Case, Limits
from reactgen.chemistry import candidate_state
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import StateRecord
from reactgen.result_validation import validate_result


def saved() -> dict:
    case = Case("analysis", ("Ar",), limits=Limits(max_atoms=1, max_depth=1))
    return export.document(analyze(case, EvidenceCatalog.load_paths(())))


def test_binding_and_existence_have_distinct_owners_and_applicable_populations(
    tmp_path: Path,
) -> None:
    anion = candidate_state({"Ar": 1}, -1)
    occurrence = StateRecord(
        anion.id,
        anion,
        existence="confirmed",
        existence_source="test occurrence evidence",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    analysis = analyze(
        Case(
            "independent claims", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)
        ),
        EvidenceCatalog(state_records=(occurrence,)),
    )
    document = export.document(analysis)
    target = next(state for state in document["states"] if state["id"] == anion.id)
    assert target["assessments"]["state"]["proposition"] == "state_existence_support"
    assert target["assessments"]["state"]["verdict"] == "pass"
    assert target["assessments"]["electron_binding"]["verdict"] == "unknown"
    assert sum(document["summary"]["judgments"]["states"]["electron_binding"].values()) == 1
    population = document["summary"]["coverage"]["judgments"]["states"]["electron_binding"]
    assert population["total"] == 1
    path = tmp_path / "result.yaml"
    path.write_text(yamlio.dump(document), encoding="utf-8")
    assert export.read(path) == document


def test_individual_scope_requirements_and_dependencies_roundtrip(tmp_path: Path) -> None:
    document = saved()
    views = export.csv_views(document)
    by_judgment = {
        name: {row["id"]: row for row in csv.DictReader(StringIO(views[f"judgments/{name}.csv"]))}
        for name in document["summary"]["judgments"]["reactions"]
    }
    for reaction in document["reactions"]:
        for name, judgment in reaction["assessments"].items():
            row = by_judgment[name][reaction["id"]]
            assert row["scope"] == judgment["scope"]
            assert row["depends_on"] == " | ".join(
                f"{target} / {dependency}" for target, dependency in judgment["dependencies"]
            )
            source = (
                saved_quantities(document, reaction["id"])["rate_coefficient"]
                if name == "rate_coefficient"
                else judgment
            )
            steps = row["next_steps"].split(" | ") if row["next_steps"] else []
            assert len(steps) == len(source["requirements"])
            for step, requirement in zip(steps, source["requirements"], strict=True):
                assert all(
                    value in step for value in requirement.values() if isinstance(value, str)
                )
    path = tmp_path / "result.yaml"
    path.write_text(yamlio.dump(document), encoding="utf-8")
    export.write_candidate_tables(tmp_path, document)
    assert export.read(path, verify_views=True) == document


@pytest.mark.parametrize("field", ["scope", "requirements", "dependencies"])
def test_verified_csv_reflects_saved_scope_requirements_and_dependencies(
    tmp_path: Path, field: str
) -> None:
    document = saved()
    export.write_candidate_tables(tmp_path, document)
    judgment = document["reactions"][0]["assessments"]["thermochemistry"]
    changes = {
        "scope": "a different declared model",
        "requirements": [
            {
                "responsibility": "source_information",
                "target": "Ar@ground",
                "quantity": "ionization_energy_eV",
                "reason": "missing evidence",
            }
        ],
        "dependencies": [["Ar@ground", "state"]],
    }
    judgment[field] = changes[field]
    (tmp_path / "result.yaml").write_text(yamlio.dump(document), encoding="utf-8")
    with pytest.raises(
        ValueError, match="stale or missing CSV|outcome label|projection duplicates"
    ):
        export.read(tmp_path, verify_views=True)


def test_dependencies_and_user_input_names_are_validated_without_reassessment() -> None:
    document = saved()
    judgment = document["reactions"][0]["assessments"]["state"]
    judgment["dependencies"] = [["unrecorded@ground", "state"]]
    with pytest.raises(ValueError, match="dependency is absent"):
        validate_result(document)
    judgment["dependencies"] = []
    judgment["requirements"] = [
        {
            "responsibility": "user_inputs",
            "target": "Ar@ground",
            "quantity": "unaccepted_input",
            "reason": "not a case input",
        }
    ]
    with pytest.raises(ValueError, match="not an accepted input"):
        validate_result(document)


def test_shared_prerequisite_is_one_work_item_with_each_saved_dependent() -> None:
    document = saved()
    for candidate in (*document["states"], *document["reactions"]):
        for judgment in candidate["assessments"].values():
            judgment.update(verdict="pass", requirements=[], dependencies=[])
    state = next(item for item in document["states"] if item["id"] == "Ar@ground")
    state["assessments"]["state"].update(
        verdict="unknown",
        requirements=[
            {
                "responsibility": "source_information",
                "target": state["id"],
                "quantity": "state_existence_support",
                "reason": "a reviewed state assertion is needed",
            }
        ],
    )
    for reaction in document["reactions"][:2]:
        reaction["assessments"]["state"].update(
            verdict="unknown",
            dependencies=[[state["id"], "state"]],
        )
    work = needs.build(document, detail=True)
    task = next(
        item for item in work["work_details"] if item["quantity"] == "state_existence_support"
    )
    assert len(task["affected"]) == 3
    assert work["summary"]["derived_findings"] == 2
    state_tasks = [
        item for item in work["work_details"] if item["quantity"] == "state_existence_support"
    ]
    assert len(state_tasks) == 1
    before = deepcopy(work)
    document["reactions"].reverse()
    document["states"].reverse()
    assert needs.build(document, detail=True) == before
