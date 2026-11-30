"""A proved level group gives an interval, never a substituted level energy."""

from __future__ import annotations

from csv import DictReader
from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import calculation_payloads, saved_quantities

from reactgen import export, yamlio
from reactgen.case import Case
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER
from reactgen.pipeline import analyze
from reactgen.quantities import resolve
from reactgen.records import normalized_state_record

_GROUP = "O@3P;scope=group"
_REGISTRY = Path(__file__).resolve().parents[1] / "registry"


@pytest.mark.parametrize(
    ("members", "tier", "scope"),
    [
        (["O@ground"], "imported", []),
        (["O@1D2"], "imported", []),
        (["O@ground"], "reviewed", ["state_existence"]),
        (["O@ground"], "imported", ["state_membership_complete"]),
    ],
)
def test_partial_or_unqualified_membership_preserves_the_reviewed_range(members, tier, scope):
    records = EvidenceCatalog.load_paths((_REGISTRY,)).state_records
    complete = next(record for record in records if record.candidate.id == _GROUP)
    expected = EvidenceCatalog(state_records=records).complete_group(complete.candidate)
    added = normalized_state_record(
        {
            "record_id": "additional_membership",
            "members": members,
            "status": tier,
            "tier": tier,
            "review_scope": scope,
            "candidate_scope": "reference_only",
        },
        complete.candidate,
    )
    for offered in ((*records, added), (added, *reversed(records))):
        catalog = EvidenceCatalog(state_records=offered)
        assert catalog.complete_group(complete.candidate) == expected
        assert catalog.with_members(complete.candidate).members == expected[0]
        assert added in catalog.state(complete.candidate).records


def test_additional_partial_membership_keeps_the_saved_interval(tmp_path):
    records = EvidenceCatalog.load_paths((_REGISTRY,)).state_records
    complete = next(record for record in records if record.candidate.id == _GROUP)
    added = normalized_state_record(
        {
            "record_id": "partial_membership",
            "members": ["O@ground"],
            "status": "imported",
            "candidate_scope": "reference_only",
        },
        complete.candidate,
    )
    case = _excitation(2.0)
    identifier = case.reactions[0].candidate.id
    baseline = analyze(case, EvidenceCatalog(state_records=records))
    result = analyze(case, EvidenceCatalog(state_records=(*records, added)))
    assert (
        result.evaluation.reaction_assessments[identifier]
        == (baseline.evaluation.reaction_assessments[identifier])
    )
    assert calculation_payloads(result.evaluation, identifier) == (
        calculation_payloads(baseline.evaluation, identifier)
    )
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    row = next(row for row in saved["reactions"] if row["id"] == identifier)
    assert row["assessments"]["energy"]["verdict"] == "pass"
    group = next(row for row in saved["states"] if row["id"] == _GROUP)
    assert set(group["members"]) == {"O@ground", "O@3P1", "O@3P0"}
    assert any(record["record_id"] == added.record_id for record in group["evidence"]["records"])


def test_requested_group_interval_keeps_related_component_sources_with_stages_off(tmp_path):
    case = _excitation(1.95)
    case = replace(case, screening=replace(case.screening, layers=()))
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load_paths((_REGISTRY,)).state_records)
    result = analyze(case, catalog)
    identifier = case.reactions[0].candidate.id
    for quantity in (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER, "collision_energy_margin_eV"):
        resolve(
            DataRequest(identifier, quantity),
            candidates=result.candidates,
            evaluation=result.evaluation,
            catalog=catalog,
            conditions=case.conditions,
        ).document()
    document = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == document
    row = next(row for row in document["reactions"] if row["id"] == identifier)
    assert "energy" not in row["assessments"]
    calculations = saved_quantities(document, row["id"])
    assert calculations[GROUP_ENERGY_LOWER]["value"] == pytest.approx(1.93922, abs=0.00001)
    assert calculations[GROUP_ENERGY_UPPER]["value"] == pytest.approx(1.96736, abs=0.00001)
    assert calculations["collision_energy_margin_eV"]["value"] is None
    targets = {
        term["target"]
        for quantity in (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER)
        for term in calculations[quantity]["inputs"]
        if term.get("quantity") == "excitation_energy_eV"
    }
    assert {"O@3P0", "O@3P1"} <= targets


def _excitation(energy: float, projectile: str = "e") -> Case:
    family = "electron" if projectile == "e" else "ion"
    return Case.from_document(
        {
            "gases": ["Ar"],
            "supplies": [projectile, _GROUP],
            "screening": {
                "processes": [f"{family}:level_transfer", f"{family}:elastic"],
                "layers": ["state", "energy"],
            },
            "conditions": {
                "collision_pairs": [
                    {
                        "projectile_state": projectile,
                        "target_state": _GROUP,
                        "collision_energy_eV": energy,
                        "collision_energy_frame": "com",
                    }
                ]
            },
            "reactions": [
                {
                    "equation": f"{projectile} + {_GROUP} -> {projectile} + O@1D2",
                    "process": "level_transfer",
                }
            ],
            "limits": {"max_atoms": 1, "max_depth": 1},
        }
    )


def test_complete_group_changes_only_the_bounded_proposition(tmp_path, capsys):
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load_paths((_REGISTRY,)).state_records)
    for energy, verdict in ((1.90, "fail"), (1.95, "unknown"), (2.00, "pass")):
        case = _excitation(energy)
        result = analyze(case, catalog)
        identifier = case.reactions[0].candidate.id
        assert result.evaluation.reaction_assessments[identifier]["energy"].verdict == verdict
        quantities = calculation_payloads(result.evaluation, identifier)
        assert quantities[GROUP_ENERGY_LOWER].value == pytest.approx(1.93922, abs=0.00001)
        assert quantities[GROUP_ENERGY_UPPER].value == pytest.approx(1.96736, abs=0.00001)
        assert (
            result.query(DataRequest(identifier, "state_energy_difference_eV")).payload.value
            is None
        )
        assert quantities["collision_energy_margin_eV"].value is None
        directory = tmp_path / str(energy)
        saved = export.write(directory, result)
        assert export.read(directory, verify_views=True) == saved
        reachable = saved["pathways"]["conditioned"]["reaction_layers"]
        assert (identifier in reachable) == (verdict != "fail")
    assert (
        main(
            [
                "needs",
                str(directory),
                "--process",
                "level_transfer",
                "--require-available",
                GROUP_ENERGY_LOWER,
                "--detail",
            ]
        )
        == 0
    )
    report = yamlio.load(capsys.readouterr().out)
    bounded = {
        row["id"]
        for row in saved["reactions"]
        if saved_quantities(saved, row["id"]).get(GROUP_ENERGY_LOWER, {}).get("status")
        == "available"
    }
    assert identifier in bounded
    assert len(bounded) < len(saved["reactions"])
    assert report["selection_scope"]["reactions"] == len(bounded)
    assert report["coverage"]["targets"]["reactions"]["total"] == len(bounded)

    partial = EvidenceCatalog(
        state_records=tuple(
            replace(record, review_scope=("state_existence",))
            if record.candidate.id == _GROUP
            else record
            for record in catalog.state_records
        )
    )
    result = analyze(case, partial)
    assert result.evaluation.reaction_assessments[identifier]["energy"].verdict == "unknown"
    assert GROUP_ENERGY_LOWER not in calculation_payloads(result.evaluation, identifier)


@pytest.mark.parametrize("reverse_order", [False, True])
def test_group_range_keeps_nearby_estimates_on_opposite_sides_of_the_boundary(reverse_order):
    records = EvidenceCatalog.load_paths((_REGISTRY,)).state_records
    upper = next(record for record in records if record.candidate.id == "O@1D2")
    values = (1.96736419995, 1.96736420005)
    if reverse_order:
        values = values[::-1]
    offered = tuple(
        replace(
            upper,
            record_id=source,
            properties={
                "excitation_energy_eV": replace(
                    upper.properties["excitation_energy_eV"], value=value
                )
            },
        )
        for source, value in zip(("a", "z"), values, strict=True)
    )
    catalog = EvidenceCatalog(
        state_records=(*[record for record in records if record != upper], *offered)
    )
    case = _excitation(1.9673642)
    result = analyze(case, catalog)
    identifier = case.reactions[0].candidate.id
    assessment = result.evaluation.reaction_assessments[identifier]["energy"]
    assert assessment.verdict == "unknown"
    assert {need.responsibility for need in assessment.requirements} == {"source_selection"}
    calculations = calculation_payloads(result.evaluation, identifier)
    assert calculations[GROUP_ENERGY_UPPER].value == max(values)
    ground_points = {
        term["member_delta_e_eV"]
        for term in calculations[GROUP_ENERGY_UPPER].inputs
        if term.get("member") == "O@ground"
    }
    assert ground_points == set(values)


def test_dnt_projects_the_selected_group_bounds_and_saved_reason(tmp_path):
    case = _excitation(1.95, "Ar+")
    catalog = EvidenceCatalog(state_records=EvidenceCatalog.load_paths((_REGISTRY,)).state_records)
    saved = export.write(tmp_path, analyze(case, catalog))
    identifier = case.reactions[0].candidate.id
    channel = next(row for row in saved["reactions"] if row["id"] == identifier)
    claim = channel["assessments"]["energy"]
    assert claim["verdict"] == "unknown"

    assert main(["view", str(tmp_path), "--kind", "dnt"]) == 0
    filters = [
        "--family",
        "ion",
        "--process",
        "level_transfer",
        "--require",
        "collision_energy_necessary_condition=unknown",
        "--require-available",
        GROUP_ENERGY_LOWER,
    ]
    for kind in ("csv", "dnt"):
        assert main(["view", str(tmp_path), "--kind", kind, *filters]) == 0
    unfiltered = yamlio.load((tmp_path / "dnt" / "dnt_inputs.yaml").read_text(encoding="utf-8"))
    selection = tmp_path / "selection"
    dnt = selection / "dnt"
    filtered = yamlio.load((dnt / "dnt_inputs.yaml").read_text(encoding="utf-8"))
    with (selection / "reactions.filtered.csv").open(encoding="utf-8", newline="") as stream:
        expected = {row["id"] for row in DictReader(stream)}
    projected = {row["reaction_id"]: row for pair in filtered["pairs"] for row in pair["channels"]}
    assert set(projected) == expected
    assert len(projected) < sum(len(pair["channels"]) for pair in unfiltered["pairs"])
    assert "reaction_selection" not in unfiltered["analysis"]
    assert (
        "collision_energy_necessary_condition=unknown" in filtered["analysis"]["reaction_selection"]
    )
    row = projected[identifier]
    assert row["judgment_reasons"]["energy"] == claim["message"]
    assert row["endpoint_difference"]["value"] is None
    with (dnt / "dnt_channels.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = {item["reaction_id"]: item for item in DictReader(stream)}
    assert set(rows) == expected
    assert rows[identifier]["energy_reason"] == claim["message"]
    for key in (GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER):
        bound = saved_quantities(saved, channel["id"])[key]
        assert row["endpoint_difference"][key] == bound
        assert float(rows[identifier][key]) == bound["value"]
    assert export.read(tmp_path, verify_views=True) == saved
