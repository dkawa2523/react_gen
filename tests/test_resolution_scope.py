"""Required data and delivered reachability keep the same physical reaction scope."""

from copy import deepcopy
from pathlib import Path

import pytest

from acquire.snapshot import write as write_snapshot
from reactgen import export, yamlio
from reactgen.case import RequestedReaction
from reactgen.reaction_selection import model_representation
from reactgen_workflow import runner
from reactgen_workflow.config import Config

_GROUP = "O@3p;kind=electronic;resolution=lumped"
_REGISTRY = Path(__file__).resolve().parents[1] / "registry"


def configured(path, case, *, requirements, evidence=(), providers=(), selection=None):
    path.write_text(
        yamlio.dump(
            {
                "case": case,
                "requirements": requirements,
                "evidence": list(map(str, evidence)),
                "providers": list(providers),
                "output": {"directory": "out", "selection": selection or {}},
            }
        ),
        encoding="utf-8",
    )
    return Config.load(path)


def rate(equation, process):
    return {
        "reaction": equation,
        "type": process,
        "kind": "rate_coefficient",
        "channel_scope": "product_resolved",
        "observable": "reaction_rate",
        "form": "constant",
        "parameters": {"value": 1e-15},
        "unit": "m3/s",
        "reaction_order": 2,
        "independent_variable": "gas_temperature",
        "validity": {"quantity": "gas_temperature", "minimum": 300, "maximum": 1000, "unit": "K"},
        "method": "evaluated",
        "status": "reviewed",
        "evidence_tier": "reviewed",
        "review_scope": ["rate_coefficient"],
    }


def test_refuted_reaction_cannot_return_to_delivery_outside_the_requirement_scope(tmp_path):
    invalid = RequestedReaction("e + Ar -> e + He", "elastic")
    request = configured(
        tmp_path / "config.yaml",
        {
            "gases": ["Ar"],
            "supplies": ["e"],
            "reactions": [invalid.document()],
            "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
            "limits": {"max_atoms": 1, "max_depth": 1},
        },
        requirements={"reactions": ["rate_coefficient"]},
    )
    result = runner.run(request)
    saved = export.read(result.directory / "result", verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == invalid.candidate.id)
    assert row["assessments"]["conservation"]["verdict"] == "fail"
    assert invalid.candidate.id not in result.report["selection"]["reaction_ids"]
    assert not any(
        outcome["target"] == invalid.candidate.id
        for outcome in result.report["requirements"].values()
    )
    assert not result.complete


def test_bulk_records_are_explicit_evidence_and_not_an_implicit_provider(tmp_path):
    introduced = RequestedReaction("Ar+ + He -> Ar + He+@2p", "charge_exchange")
    source = write_snapshot(
        tmp_path / "imported",
        "rate_coefficient",
        {"provider": "rate table"},
        [rate(introduced.equation, introduced.process)],
    )
    case = {
        "gases": ["He"],
        "supplies": ["Ar+"],
        "conditions": {"gas_temperature_K": 300},
        "screening": {
            "families": ["ion"],
            "processes": ["charge_exchange"],
            "layers": ["kinetics"],
        },
        "limits": {"max_atoms": 1, "max_depth": 1},
    }
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            case,
            requirements={"reactions": ["rate_coefficient"]},
            evidence=[source],
        )
    )
    assert result.report["providers"] == []
    value = next(
        outcome
        for outcome in result.report["requirements"].values()
        if outcome["target"] == introduced.candidate.id
    )
    assert value["status"] == "available"
    assert introduced.candidate.id in result.report["selection"]["reaction_ids"]
    with pytest.raises(ValueError, match="bulk.*evidence"):
        configured(
            tmp_path / "old.yaml",
            case,
            requirements={},
            providers=[
                {
                    "id": "table",
                    "operation": "acquire",
                    "source": "umist",
                    "when": "always",
                    "inputs": {"file": "rate22.rates"},
                }
            ],
        )


def test_selection_of_a_disabled_layer_remains_not_run_and_incomplete(tmp_path):
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            {
                "gases": ["Ar"],
                "supplies": ["e"],
                "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
                "limits": {"max_atoms": 1, "max_depth": 1},
            },
            requirements={},
            selection={"verdicts": {"kinetics": "pass"}},
        )
    )
    assert result.report["status"] == "incomplete"
    assert result.report["selection"]["reaction_ids"] == []
    assert any(
        row["judgment"] == "kinetics" and row["actual"] == "not_run"
        for row in result.report["selection_pending"]
    )
    saved = export.read(result.directory / "result", verify_views=True)
    assert saved["reactions"]
    assert all("kinetics" not in row["assessments"] for row in saved["reactions"])


def test_empty_candidate_set_does_not_hide_an_unexecuted_selection(tmp_path):
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            {"gases": ["Ar"], "screening": {"families": [], "layers": []}},
            requirements={},
            selection={"verdicts": {"energy": "pass"}},
        )
    )
    assert not result.complete
    assert not result.report["completion"]["selection"]
    assert result.report["excluded_from_delivery"] == [
        {"reason": "judgments_not_run", "judgments": ["energy"]}
    ]


def test_removing_a_rate_deficient_producer_also_removes_its_downstream_reaction(tmp_path):
    upstream = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    downstream = RequestedReaction("Ar+ + He -> Ar + He+", "charge_exchange")
    source = write_snapshot(
        tmp_path / "source",
        "rate_coefficient",
        {"provider": "fixture"},
        [rate(downstream.equation, downstream.process)],
    )
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            {
                "gases": ["Ar", "He"],
                "supplies": ["e"],
                "reactions": [upstream.document(), downstream.document()],
                "conditions": {"gas_temperature_K": 300},
                "screening": {
                    "families": ["electron", "ion"],
                    "processes": ["ionization", "charge_exchange"],
                    "layers": ["kinetics"],
                },
                "limits": {"max_atoms": 1, "max_depth": 2},
            },
            requirements={"reactions": ["rate_coefficient"]},
            evidence=[source],
        )
    )
    saved = export.read(result.directory / "result", verify_views=True)
    assert downstream.candidate.id in saved["pathways"]["conditioned"]["reaction_layers"]
    outcomes = {row["target"]: row for row in result.report["requirements"].values()}
    assert outcomes[upstream.candidate.id]["status"] != "available"
    assert outcomes[downstream.candidate.id]["status"] == "available"
    assert downstream.candidate.id not in result.report["selection"]["reaction_ids"]
    assert {
        "target": downstream.candidate.id,
        "reason": "reactants_unreachable_in_delivered_set",
    } in result.report["excluded_from_delivery"]


@pytest.mark.parametrize(
    ("aggregate_feed", "resolution"), [(True, "resolved"), (False, "resolved"), (False, None)]
)
def test_requested_model_keeps_population_obligations(tmp_path, aggregate_feed, resolution):
    """Member coverage cannot redistribute a feed or remove an aggregate continuation."""
    members = ("O@ground", "O@3p1", "O@3p0")
    if aggregate_feed:
        transitions = [(initial, "O@1d2") for initial in (_GROUP, *members)]
        supplies = ["Ar+", _GROUP]
    else:
        transitions = [("O@1d2", final) for final in (_GROUP, *members)]
        transitions.append((_GROUP, "O@1s"))
        supplies = ["Ar+", "O@1d2"]
    reactions = [
        RequestedReaction(f"Ar+ + {initial} -> Ar+ + {final}", "level_transfer")
        for initial, final in transitions
    ]
    declarations = [
        rate(reaction.equation, reaction.process)
        | {
            "review_scope": ["rate_coefficient", "channel_assertion"],
            "transformation": {
                "kind": "level_transition",
                "initial": initial,
                "final": final,
                "collider": "Ar+@ground",
            },
        }
        for reaction, (initial, final) in zip(reactions, transitions, strict=True)
    ]
    source = write_snapshot(
        tmp_path / "source", "rate_coefficient", {"provider": "population fixture"}, declarations
    )
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            {
                "gases": ["Ar"],
                "supplies": supplies,
                "reactions": [reaction.document() for reaction in reactions],
                "conditions": {
                    "gas_temperature_K": 300,
                    "collision_energy_eV": 6,
                    "collision_energy_frame": "com",
                },
                "screening": {
                    "families": ["ion"],
                    "processes": ["level_transfer"],
                    "layers": ["state", "energy", "kinetics"],
                },
                "limits": {"max_atoms": 1, "max_depth": 1},
            },
            requirements={"reactions": ["rate_coefficient"]},
            evidence=[_REGISTRY, source],
            selection={"level_resolution": resolution} if resolution else {},
        )
    )
    saved = export.read(result.directory / "result", verify_views=True)
    wanted = {reaction.candidate.id for reaction in reactions}
    rows = {row["id"]: row for row in saved["reactions"] if row["id"] in wanted}
    assert rows.keys() == wanted
    assert all(row["data_use"]["status"] == "coefficient" for row in rows.values())
    assert all(
        row["assessments"][name]["verdict"] == "pass"
        for row in rows.values()
        for name in ("conservation", "consistency", "state", "energy")
    )
    representation = result.report["delivery"]["representation"]
    assert representation["status"] == "unresolved"
    assert all(issue["next_action"].strip() for issue in representation["issues"])
    assert not result.complete
    assert saved["delivery"] == result.report["delivery"]
    if resolution is None:
        assert any(
            issue["reason"] == "population_representation_not_selected"
            for issue in representation["issues"]
        )
        assert not wanted.intersection(result.report["selection"]["reaction_ids"])
    elif aggregate_feed:
        assert any(
            issue["reason"] == "supplied_population_representation_incompatible"
            and issue["states"] == [_GROUP]
            for issue in representation["issues"]
        )
        assert not wanted.intersection(result.report["selection"]["reaction_ids"])
    else:
        continuation = reactions[-1].candidate.id
        assert any(
            issue.get("target") == continuation
            and issue["reason"] == "aggregate_channel_has_no_complete_resolved_representation"
            for issue in representation["issues"]
        )
        assert continuation in representation["alternative_reaction_ids"]
        assert continuation not in result.report["selection"]["reaction_ids"]


@pytest.mark.parametrize("placement", ["same_reaction", "separate_reactions", "overlapping_groups"])
def test_group_model_does_not_mix_overlapping_populations(placement):
    """A source group and its known members are overlapping model populations."""
    second_group = "O@source_term;kind=electronic;resolution=lumped"
    memberships = {
        _GROUP: ("O@ground", "O@3p1", "O@3p0"),
        second_group: ("O@3p1", "O@3p0"),
    }
    identifiers = ("O@1d2", "O@1s", "O@ground", "O@3p1", "O@3p0", *memberships)
    states = [
        {
            "id": identifier,
            "composition": {"O": 1},
            "charge": 0,
            "phase": "gas",
            "state": {"resolution": "lumped" if identifier in memberships else "resolved"},
            "members": memberships.get(identifier, ()),
            "classes": ["feed"] if identifier in {"O@1d2", "O@1s"} else [],
        }
        for identifier in identifiers
    ]
    states.append(
        {
            "id": "Ar+@ground",
            "composition": {"Ar": 1},
            "charge": 1,
            "phase": "gas",
            "state": {"resolution": "resolved"},
            "classes": ["feed"],
        }
    )

    def reaction(identifier, reactants, products):
        if len(reactants) == 1:
            reactants = (*reactants, "Ar+@ground")
            products = (*products, "Ar+@ground")
        return {
            "id": identifier,
            "family": "ion" if "Ar+@ground" in reactants else "neutral",
            "process": "level_transfer",
            "reactants": [{"species": target, "n": 1.0} for target in reactants],
            "products": [{"species": target, "n": 1.0} for target in products],
        }

    if placement == "same_reaction":
        reactions = [reaction("mixed", ("O@1d2", "O@1s"), (_GROUP, "O@ground"))]
        expected = "component_channel_requires_population_resolution"
    else:
        other = second_group if placement == "overlapping_groups" else "O@ground"
        reactions = [
            reaction("aggregate", ("O@1d2",), (_GROUP,)),
            reaction("other", ("O@1s",), (other,)),
        ]
        expected = (
            "overlapping_aggregate_populations"
            if placement == "overlapping_groups"
            else "component_channel_requires_population_resolution"
        )
    payload = {"states": states, "reactions": reactions}
    original = deepcopy(payload)
    decision = model_representation(payload, reactions, "group", require_population_choice=True)
    assert decision["status"] == "unresolved"
    assert any(issue["reason"] == expected for issue in decision["issues"])
    assert all(issue["next_action"].strip() for issue in decision["issues"])
    assert any(row["disposition"] == "alternative" for row in decision["excluded"].values())
    assert payload == original
