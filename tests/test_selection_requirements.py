"""Output judgments supply only their saved, queryable data prerequisites."""

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import operation_result

from acquire.snapshot import write as write_snapshot
from reactgen import export, yamlio
from reactgen.case import RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen_workflow import runner, work
from reactgen_workflow.config import Config


def _config(tmp_path, reaction, judgment, *, evidence=(), collision=True):
    propositions = {
        "energy": {"collision_energy_necessary_condition": "pass"},
        "state": {
            "participant_state_support": "pass",
            "participant_ground_anion_electron_binding": "pass",
        },
    }[judgment]
    document = {
        "case": {
            "gases": ["H"],
            "supplies": ["e"],
            "reactions": [reaction.document()],
            "screening": {
                "families": ["electron"],
                "processes": [reaction.process],
                "layers": ["state", "energy"] if judgment == "energy" else [judgment],
            },
            "limits": {"max_atoms": 1, "max_depth": 1},
        },
        "requirements": {},
        "evidence": list(map(str, evidence)),
        "providers": [
            {"id": "atomic_data", "operation": "acquire", "source": "atoms", "inputs": {}}
        ],
        "output": {"directory": "out", "selection": {"verdicts": propositions}},
    }
    if collision:
        document["case"]["conditions"] = {
            "collision_energy_eV": 20,
            "collision_energy_frame": "com",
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
    saved = export.read(result.directory / "result", verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == reaction.candidate.id)
    assert row["assessments"]["energy"]["verdict"] == "pass"
    assert export.read(result.directory)["delivery"]["selection_pending"] == []
    assert (
        required_run_quantities(result) == {}
    )  # This quantity supports the judgment, not an extra delivery goal.


@pytest.mark.parametrize(
    ("existence", "reviewed", "selected"),
    [(True, True, True), (True, False, False), (False, True, False)],
)
def test_state_selection_follows_binding_claim_without_relabeling_existence_or_review(
    tmp_path, monkeypatch, existence, reviewed, selected
):
    reaction = RequestedReaction("e + H -> H-", "attachment")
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
    assert bool(export.read(result.directory)["delivery"]["selection_pending"]) != selected
    saved = export.read(result.directory / "result")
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
    assert current.requests == {}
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
