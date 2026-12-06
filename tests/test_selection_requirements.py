"""Output judgments supply only their saved, queryable data prerequisites."""

from dataclasses import replace

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import operation_result, state_support

from acquire.snapshot import write as write_snapshot
from reactgen import export, yamlio
from reactgen.case import RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen_workflow import runner, work
from reactgen_workflow.config import Config


def test_enthalpy_selection_resolves_the_assessed_point_without_a_delivery_quantity(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["H2"],
                    "explicit_reactions": [{"equation": "H2 -> 2 H", "process": "dissociation"}],
                    "environment": {"gas_temperature_K": 310},
                    "thermochemical_reference": {"temperature_K": 500, "standard_pressure_Pa": 1e5},
                },
                "exploration": {"families": ["neutral"], "processes": ["dissociation"]},
                "data": {
                    "initial": [str(state_support(tmp_path / "states", "H2", "H"))],
                    "operations": [
                        {"id": "rrho", "for": ["delivery"], "operation": "compute.thermal"}
                    ],
                },
                "delivery": {"verdicts": {"standard_reaction_enthalpy_availability": "pass"}},
            }
        ),
        encoding="utf-8",
    )
    config = Config.load(config_path)
    catalog = EvidenceCatalog.load_paths(config.evidence)
    selected = work.evaluate(config, catalog)
    reaction = config.case.reactions[0].candidate
    requests = list(selected.operation_requests["rrho"].values())
    assert [r.quantity for r in requests if r.target == reaction.id] == ["delta_h_standard_eV"]
    enthalpy = next(r for r in requests if r.target == reaction.id)
    assert enthalpy.conditions == {
        "gas_temperature_K": 500,
        "thermochemistry_standard_pressure_Pa": 1e5,
    }
    assert not selected.delivery.required_keys
    assert not work.evaluate(replace(config, selection={}), catalog).operation_requests["rrho"]


def _config(tmp_path, reaction, judgment, *, evidence=(), collision=True):
    propositions = {
        "energy": {"collision_energy_necessary_condition": "pass"},
        "state": {
            "participant_state_support": "pass",
            "participant_ground_anion_electron_binding": "pass",
        },
    }[judgment]
    assessments = [{"layer": "state"}, {"layer": "energy"}]
    if judgment == "energy":
        evidence = (*evidence, state_support(tmp_path / "states", "H", "H+"))
        point = {"projectile_state": "e", "target_state": "H", "collision_energy_eV": 20}
        if collision:
            point["collision_energy_frame"] = "com"
        assessments.append({"layer": "collision", "single": point})
    document = {
        "case": {"gases": ["H"], "supplies": ["e"], "explicit_reactions": [reaction.document()]},
        "exploration": {
            "families": ["electron"],
            "processes": [reaction.process],
            "limits": {"max_atoms": 1, "max_depth": 1},
        },
        "assessments": assessments,
        "data": {
            "initial": list(map(str, evidence)),
            "operations": [
                {
                    "id": "atomic_data",
                    "for": ["delivery"],
                    "operation": "acquire",
                    "source": "atoms",
                }
            ],
        },
        "delivery": {"verdicts": propositions},
        "output": {"directory": "out"},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return Config.load(path)


def _quantity(out, name, partner, *, reviewed=True):
    return write_snapshot(
        out,
        "state_property",
        {"provider": "fixture"},
        [
            {
                "species": "H@ground",
                "phase": "gas",
                "property": name,
                "value": 13.6 if name == "ionization_energy_eV" else 0.7,
                "unit": "eV",
                "definition": "atomic",
                "related_state": partner,
                "method": "evaluated",
                "status": "reviewed" if reviewed else "imported",
                "tier": "reviewed" if reviewed else "imported",
                "review_scope": [name] if reviewed else [],
                "candidate_scope": "reference_only",
            }
        ],
    )


def test_energy_selection_supplies_saved_ionization_dependency_without_explicit_quantities(
    tmp_path, monkeypatch
):
    reaction = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    calls = []

    def acquire(job, out):
        calls.extend(job.requests)
        return operation_result(
            job, {"snapshot": _quantity(out, "ionization_energy_eV", "H+@ground")}
        )

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(_config(tmp_path, reaction, "energy"))
    assert [(request.target, request.quantity, request.related_state) for request in calls] == [
        ("H@ground", "ionization_energy_eV", "H+@ground")
    ]
    assert calls[0].conditions == {}
    assert reaction.candidate.id in export.read(result.directory)["delivery"]["reaction_ids"]
    saved = export.read(result.directory / "candidates", verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == reaction.candidate.id)
    assert row["assessments"]["collision"]["verdict"] == "pass"
    assert export.read(result.directory)["delivery"]["selection_pending"] == []
    assert (
        required_run_quantities(result) == {}
    )  # This quantity supports the judgment, not an extra delivery goal.


@pytest.mark.parametrize("scope", ["energy", "thermochemistry"])
def test_energy_provider_compares_the_actual_known_or_missing_pair_without_incident_input(
    tmp_path, scope
):
    channel = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    base = _config(tmp_path, channel, "energy")
    document = yamlio.load(base.raw)
    document["assessments"] = [{"layer": name} for name in ("state", "thermochemistry", "energy")]
    document.pop("delivery")
    document["data"]["operations"] = [
        {
            "id": "atomic_data",
            "for": [scope],
            "when": "always",
            "operation": "acquire",
            "source": "atoms",
        }
    ]
    base.path.write_text(yamlio.dump(document), encoding="utf-8")
    config = Config.load(base.path)
    known = _quantity(tmp_path / "reviewed", "ionization_energy_eV", "H+@ground")
    (operation,) = config.providers
    for additional in ((), (known,)):
        catalog = EvidenceCatalog.load_paths((*config.evidence, *additional))
        run = work.evaluate(config, catalog)
        requests = work.needed(run, operation)
        pairs = {
            (r.target, r.related_state) for r in requests if r.quantity == "ionization_energy_eV"
        }
        assert pairs == ({("H@ground", "H+@ground")} if scope == "energy" else set())
        assert all(r.quantity != "collision_energy_margin_eV" for r in requests)


@pytest.mark.parametrize(
    ("existence", "reviewed", "selected"),
    [(True, True, True), (True, False, False), (False, True, False)],
)
def test_state_selection_follows_binding_claim_without_relabeling_existence_or_review(
    tmp_path, monkeypatch, existence, reviewed, selected
):
    reaction = RequestedReaction("e + H -> H-", "attachment", stabilization="radiative")
    evidence = []
    if existence:
        evidence.append(
            write_snapshot(
                tmp_path / "known",
                "state_property",
                {"provider": "observations"},
                [
                    {
                        "species": species,
                        "phase": "gas",
                        "existence": "confirmed",
                        "existence_source": "independent declaration",
                        "status": "reviewed",
                        "tier": "reviewed",
                        "review_scope": ["state_existence"],
                    }
                    for species in ("H@ground", "H-@ground")
                ],
            )
        )
    calls = []

    def acquire(job, out):
        calls.extend(job.requests)
        return operation_result(
            job,
            {"snapshot": _quantity(out, "electron_affinity_eV", "H-@ground", reviewed=reviewed)},
        )

    monkeypatch.setattr(runner, "acquire_job", acquire)
    result = runner.run(_config(tmp_path, reaction, "state", evidence=evidence))
    assert [(request.target, request.quantity, request.related_state) for request in calls] == [
        ("H@ground", "electron_affinity_eV", "H-@ground")
    ]
    assert (
        reaction.candidate.id in export.read(result.directory)["delivery"]["reaction_ids"]
    ) == selected
    assert (
        any(
            item["target"] == reaction.candidate.id
            for item in export.read(result.directory)["delivery"]["selection_pending"]
        )
        != selected
    )
    saved = export.read(result.directory / "candidates")
    anion = next(row for row in saved["states"] if row["id"] == "H-@ground")
    assert anion["assessments"]["state"]["proposition"] == "state_existence_support"
    assert (anion["assessments"]["state"]["verdict"] == "pass") == existence
    assert (
        anion["assessments"]["electron_binding"]["proposition"] == "ground_anion_electron_binding"
    )
    assert (anion["assessments"]["electron_binding"]["verdict"] == "pass") == reviewed
    if not existence:
        neutral = next(row for row in saved["states"] if row["id"] == "H@ground")
        assert neutral["assessments"]["state"]["verdict"] == "unknown"
    if not reviewed:
        assert result.report["status"] == "incomplete"


def test_unknown_user_condition_does_not_trigger_an_unrelated_data_provider(tmp_path, monkeypatch):
    reaction = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    local = _quantity(tmp_path / "local", "ionization_energy_eV", "H+@ground")
    config = _config(tmp_path, reaction, "energy", evidence=[local], collision=False)
    current = work.evaluate(config, EvidenceCatalog.load_paths(config.evidence))
    assert current.delivery.selection_pending
    assert {
        row["responsibility"]
        for item in current.delivery.selection_pending
        for row in item["requirements"]
    } == {"user_inputs"}
    monkeypatch.setattr(
        runner,
        "acquire_job",
        lambda *_args: pytest.fail("a physical condition is not atomic source data"),
    )
    result = runner.run(config)
    assert result.report["providers"] == []
    assert not result.complete
