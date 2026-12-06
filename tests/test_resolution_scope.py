"""Required data and delivered reachability keep the same physical reaction scope."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from shutil import copyfile

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import state_support

from acquire.snapshot import write as write_snapshot
from reactgen import export, yamlio
from reactgen.case import Case, RequestedReaction
from reactgen.case_input import analysis_configuration
from reactgen.cli import main
from reactgen.reaction_selection import model_representation
from reactgen_workflow import runner
from reactgen_workflow.config import Config

_GROUP = "O@3P;scope=group"
_REGISTRY = Path(__file__).resolve().parents[1] / "registry"


def configured(path, case, *, requirements, evidence=(), providers=(), selection=None):
    document = analysis_configuration(Case.from_document(case))
    document.setdefault("data", {}).update(
        initial=list(map(str, evidence)),
        operations=[{"for": ["delivery"]} | op for op in providers],
    )
    document["delivery"] = {"quantities": requirements} | (selection or {})
    document["output"] = {"directory": "out"}
    path.write_text(yamlio.dump(document), encoding="utf-8")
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
        "tier": "reviewed",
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
            "screening": {
                "families": ["electron"],
                "processes": ["elastic"],
                "layers": ["state", "energy"],
            },
            "limits": {"max_atoms": 1, "max_depth": 1},
        },
        requirements={"per_reaction": ["rate_coefficient"]},
    )
    result = runner.run(request)
    saved = export.read(result.directory / "candidates", verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == invalid.candidate.id)
    assert row["assessments"]["conservation"]["verdict"] == "fail"
    assert invalid.candidate.id not in export.read(result.directory)["delivery"]["reaction_ids"]
    assert not any(
        outcome["target"] == invalid.candidate.id
        for outcome in required_run_quantities(result).values()
    )
    assert not result.complete


def test_bulk_records_are_explicit_evidence_and_not_an_implicit_provider(tmp_path):
    introduced = RequestedReaction("Ar+ + He -> Ar + He+@2p", "charge_exchange")
    source = write_snapshot(
        tmp_path / "imported",
        "rate_coefficient",
        {"provider": "rate table"},
        [rate(introduced.equation, introduced.process) | {"candidate_scope": "nominate"}],
    )
    case = {
        "gases": ["He"],
        "supplies": ["Ar+"],
        "conditions": {"gas_temperature_K": 300},
        "screening": {
            "families": ["ion"],
            "processes": ["charge_exchange"],
            "layers": ["state", "energy", "rate_coefficient"],
        },
        "limits": {"max_atoms": 1, "max_depth": 1},
    }
    result = runner.run(
        configured(
            tmp_path / "config.yaml",
            case,
            requirements={"per_reaction": ["rate_coefficient"]},
            evidence=[source, state_support(tmp_path / "states", "He", "Ar+", "Ar", "He+@2p")],
        )
    )
    assert result.report["providers"] == []
    value = next(
        outcome
        for outcome in required_run_quantities(result).values()
        if outcome["target"] == introduced.candidate.id
    )
    assert value["status"] == "available"
    assert introduced.candidate.id in export.read(result.directory)["delivery"]["reaction_ids"]
    with pytest.raises(ValueError, match="bulk.*data.initial"):
        configured(
            tmp_path / "old.yaml",
            case,
            requirements={},
            providers=[
                {
                    "id": "table",
                    "operation": "acquire",
                    "source": "chemkin",
                    "when": "always",
                    "inputs": {"file": "thermo.dat"},
                }
            ],
        )


def test_selection_of_a_disabled_layer_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="rate_coefficient_availability.*not saved"):
        configured(
            tmp_path / "config.yaml",
            {
                "gases": ["Ar"],
                "supplies": ["e"],
                "screening": {
                    "families": ["electron"],
                    "processes": ["elastic"],
                    "layers": ["state", "energy"],
                },
                "limits": {"max_atoms": 1, "max_depth": 1},
            },
            requirements={},
            selection={"verdicts": {"rate_coefficient_availability": "pass"}},
        )


def test_empty_candidate_set_does_not_hide_an_invalid_proposition_selection(tmp_path):
    with pytest.raises(ValueError, match="collision_energy_necessary_condition.*not saved"):
        configured(
            tmp_path / "config.yaml",
            {"gases": ["Ar"], "screening": {"families": [], "layers": []}},
            requirements={},
            selection={"verdicts": {"collision_energy_necessary_condition": "pass"}},
        )


@pytest.mark.parametrize(
    "rule",
    [
        {"quantity": "mass_amu", "family": "electron"},
        {"quantity": "cross_section"},
        {"quantity": "cross_section", "family": "ion", "process": "electron:ionization"},
        {"quantity": "cross_section", "process": "ion:"},
    ],
)
def test_invalid_quantity_selector_identifies_the_written_entry_on_empty_chemistry(
    tmp_path, capsys, rule
):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["H"]},
                "exploration": {"families": []},
                "delivery": {"quantities": {"per_reaction": ["cross_section", rule]}},
            }
        ),
        encoding="utf-8",
    )
    assert main(["check", "--config", str(path)]) == 2
    assert "delivery.quantities.per_reaction[1]" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("requirements", "status"), [({}, 0), ({"per_reaction": ["rate_coefficient"]}, 1)]
)
def test_valid_predicates_on_empty_chemistry_publish_a_delivery_decision(
    tmp_path, capsys, requirements, status
):
    config = configured(
        tmp_path / "config.yaml",
        {
            "gases": ["Ar"],
            "screening": {"families": [], "layers": ["state", "energy", "thermochemistry"]},
        },
        requirements=requirements,
        selection={
            "verdicts": {
                "element_charge_conservation": "pass",
                "ionization_threshold_lower_bound": "pass",
                "intrinsic_energy_balance": "pass",
            }
        },
    )
    assert main(["run", "--config", str(config.path)]) == status
    capsys.readouterr()
    document = export.read(config.output, verify_views=True)
    assert document["reactions"] == document["delivery"]["reaction_ids"] == []
    assert main(["needs", str(config.output), "--format", "text"]) == 0
    assert ("no_reactions_in_requested_scope" in capsys.readouterr().out) == bool(requirements)
    assert main(["view", str(config.output), "--kind", "csv", "--judgment", "conservation"]) == 0
    assert len(Path(capsys.readouterr().out.strip()).read_text(encoding="utf-8").splitlines()) == 1


@pytest.mark.parametrize("electron_only", [False, True])
def test_removing_a_rate_deficient_producer_also_removes_its_downstream_reaction(
    tmp_path, electron_only
):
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
                    "layers": ["state", "energy", "rate_coefficient"],
                },
                "limits": {"max_atoms": 1, "max_depth": 2},
            },
            requirements={
                "per_reaction": [
                    {"family": "electron", "quantity": "rate_coefficient"}
                    if electron_only
                    else "rate_coefficient"
                ]
            },
            evidence=[source, state_support(tmp_path / "states", "He", "He+", "Ar", "Ar+")],
        )
    )
    saved = export.read(result.directory / "candidates", verify_views=True)
    assert downstream.candidate.id in saved["pathways"]["candidate"]["reaction_layers"]
    outcomes = {row["target"]: row for row in required_run_quantities(result).values()}
    assert outcomes[upstream.candidate.id]["status"] != "available"
    if electron_only:
        assert downstream.candidate.id not in outcomes
    else:
        assert outcomes[downstream.candidate.id]["status"] == "available"
    assert downstream.candidate.id not in export.read(result.directory)["delivery"]["reaction_ids"]
    assert {
        "target": downstream.candidate.id,
        "reason": "reactants_unreachable_in_delivered_set",
    } in export.read(result.directory)["delivery"]["excluded"]


def test_scoped_goals_do_not_use_unidentified_population_alternatives(tmp_path):
    rule = {"quantity": "state_energy_difference_eV", "process": "excitation"}
    config = configured(
        tmp_path / "config.yaml",
        {
            "gases": ["Ar"],
            "supplies": ["e"],
            "screening": {"families": ["electron"], "processes": ["excitation"]},
            "limits": {"max_atoms": 1, "max_depth": 1},
        },
        requirements={"per_reaction": ["rate_coefficient", rule]},
    )
    result = runner.run(config)
    saved = export.read(result.directory)
    decision = saved["delivery"]
    assert {row["process"] for row in saved["reactions"]} == {"excitation"}
    assert {row["reason"] for row in decision["coverage"]} == {"population_extent_undefined"}
    assert [item for item in decision["excluded"] if "target" not in item] == [
        {"reason": "no_reactions_matching_quantity_scope", **rule}
    ]
    assert not decision["required_keys"]
    assert not decision["completion"]["delivery"]


@pytest.mark.parametrize(
    ("aggregate_feed", "resolution"), [(True, "resolved"), (False, "resolved"), (False, None)]
)
def test_requested_model_keeps_population_obligations(tmp_path, aggregate_feed, resolution):
    """Member coverage cannot redistribute a feed or remove an aggregate continuation."""
    members = ("O@ground", "O@3P1", "O@3P0")
    if aggregate_feed:
        transitions = [(initial, "O@1D2") for initial in (_GROUP, *members)]
        supplies = ["Ar+", _GROUP]
    else:
        transitions = [("O@1D2", final) for final in (_GROUP, *members)]
        transitions.append((_GROUP, "O@1S"))
        supplies = ["Ar+", "O@1D2"]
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
    # Use the actual reviewed atomic states for the specified oxygen multiplet.
    # Other catalog groups are independent populations with their own obligations.
    registry = tmp_path / "multiplet"
    species = registry / "species"
    species.mkdir(parents=True)
    for name in ("Ar", "Ar_p", "O", "O_3P", "O_3P0", "O_3P1", "O_1D", "O_1S"):
        copyfile(_REGISTRY / "species" / f"{name}.yaml", species / f"{name}.yaml")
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
                    "layers": ["state", "energy", "collision", "rate_coefficient"],
                },
                "limits": {"max_atoms": 1, "max_depth": 2},
            },
            requirements={"per_reaction": ["rate_coefficient"]},
            evidence=[registry, source],
            selection={"level_resolution": resolution} if resolution else {},
        )
    )
    saved = export.read(result.directory / "candidates", verify_views=True)
    aliases = saved["metadata"]["reaction_aliases"]
    wanted = {aliases.get(reaction.candidate.id, reaction.candidate.id) for reaction in reactions}
    rows = {row["id"]: row for row in saved["reactions"] if row["id"] in wanted}
    assert rows.keys() == wanted
    from quantity_helpers import saved_quantities

    assert all(
        saved_quantities(saved, row["id"])["rate_coefficient"]["status"] == "available"
        for row in rows.values()
    )
    assert all(
        row["assessments"][name]["verdict"] == "pass"
        for row in rows.values()
        for name in ("conservation", "consistency", "state", "energy")
    )
    representation = export.read(result.directory)["delivery"]["representation"]
    assert representation["status"] == "unresolved"
    assert all(issue["next_action"].strip() for issue in representation["issues"])
    assert not result.complete
    assert saved["delivery"] == export.read(result.directory)["delivery"]
    if resolution is None:
        assert any(
            issue["reason"] == "population_representation_not_selected"
            for issue in representation["issues"]
        )
        assert not wanted.intersection(export.read(result.directory)["delivery"]["reaction_ids"])
    elif aggregate_feed:
        assert any(
            issue["reason"] == "supplied_population_representation_incompatible"
            and issue["states"] == [_GROUP]
            for issue in representation["issues"]
        )
        assert not wanted.intersection(export.read(result.directory)["delivery"]["reaction_ids"])
    else:
        continuation = aliases.get(reactions[-1].candidate.id, reactions[-1].candidate.id)
        assert any(
            issue.get("target") == continuation
            and issue["reason"] == "aggregate_channel_has_no_complete_resolved_representation"
            for issue in representation["issues"]
        )
        assert continuation in representation["alternative_reaction_ids"]
        assert continuation not in export.read(result.directory)["delivery"]["reaction_ids"]


@pytest.mark.parametrize("placement", ["same_reaction", "separate_reactions", "overlapping_groups"])
def test_group_model_does_not_mix_overlapping_populations(placement):
    """A source group and its known members are overlapping model populations."""
    second_group = "O@source_term;scope=group"
    memberships = {
        _GROUP: ("O@ground", "O@3P1", "O@3P0"),
        second_group: ("O@3P1", "O@3P0"),
    }
    identifiers = ("O@1D2", "O@1S", "O@ground", "O@3P1", "O@3P0", *memberships)
    states = [
        {
            "id": identifier,
            "composition": {"O": 1},
            "charge": 0,
            "phase": "gas",
            "state": {"scope": "group" if identifier in memberships else "level"},
            "members": memberships.get(identifier, ()),
            "classes": ["feed"] if identifier in {"O@1D2", "O@1S"} else [],
        }
        for identifier in identifiers
    ]
    states.append(
        {
            "id": "Ar+@ground",
            "composition": {"Ar": 1},
            "charge": 1,
            "phase": "gas",
            "state": {"scope": "level"},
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
        reactions = [reaction("mixed", ("O@1D2", "O@1S"), (_GROUP, "O@ground"))]
        expected = "component_channel_requires_population_resolution"
    else:
        other = second_group if placement == "overlapping_groups" else "O@ground"
        reactions = [
            reaction("aggregate", ("O@1D2",), (_GROUP,)),
            reaction("other", ("O@1S",), (other,)),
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


def test_explicit_branch_is_visible_but_cannot_bypass_the_exploration_limit(tmp_path):
    ionize = RequestedReaction("e + Ar -> 2 e + Ar+", "ionization")
    elastic = RequestedReaction("e + Ar -> e + Ar", "elastic")
    for limit in (1, 30):
        config = configured(
            tmp_path / f"scope-{limit}.yaml",
            {
                "gases": ["Ar"],
                "supplies": ["e"],
                "reactions": [ionize.document(), elastic.document()],
                "screening": {"families": ["electron"], "processes": ["elastic", "ionization"]},
                "limits": {"max_atoms": 1, "max_depth": 1, "max_reactions": limit},
            },
            requirements={},
            evidence=[_REGISTRY],
        )
        run = runner.run(replace(config, output=tmp_path / str(limit)))
        saved = export.read(run.directory)
        by_id = {r["id"]: r for r in saved["reactions"]}
        for requested in (elastic, ionize):
            rid = requested.candidate.id
            assert rid in by_id
            discovered = by_id[rid]["depth"] > 0
            assert (rid in saved["delivery"]["reaction_ids"]) == discovered
            assert (rid in saved["pathways"]["candidate"]["reaction_layers"]) == discovered
        if limit == 1:
            assert any(
                row.get("reason") == "inspection_only" for row in saved["delivery"]["coverage"]
            )
        else:
            assert {elastic.candidate.id, ionize.candidate.id} <= set(
                saved["delivery"]["reaction_ids"]
            )
