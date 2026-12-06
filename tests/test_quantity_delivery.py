"""Explicit quantity targets keep source policy and originals outside the reaction scope."""

from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest
from quantity_helpers import required_run_quantities

from acquire.snapshot import write
from reactgen import delivery, export, needs, yamlio
from reactgen.calculation_checks import check_calculation
from reactgen.calculation_originals import archived_document
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.cli import main
from reactgen.evidence import _checked_endpoint_record
from reactgen.records import calculation_record_reference, normalized_state_record
from reactgen.result_validation import validate_result
from reactgen_workflow.config import Config
from reactgen_workflow.runner import run
from reactgen_workflow.work import evaluate


@pytest.mark.parametrize(
    "change",
    ["reaction_ids", "coverage", "requirements", "selection", "missing_selection", "scope"],
)
def test_saved_delivery_ids_coverage_and_completion_describe_one_decision(tmp_path, change):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"], "supplies": ["e"]},
                "data": {"initial": [str(Path("registry").resolve())]},
                "exploration": {
                    "families": ["electron"],
                    "processes": ["elastic"],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "assessments": [{"layer": "state"}, {"layer": "energy"}],
                "output": {"directory": "out"},
                "delivery": {"quantities": {}},
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    assert result.complete
    original = export.read(result.directory / "candidates", verify_views=True)
    assert original["delivery"]["reaction_ids"]
    changed = deepcopy(original)
    delivery = changed["delivery"]
    if change == "reaction_ids":
        delivery["reaction_ids"] = []
    elif change == "coverage":
        delivery["coverage"][0]["disposition"] = "excluded"
    elif change == "missing_selection":
        del delivery["selection"]
    elif change == "scope":
        delivery["selection"]["family"] = "ion"
    else:
        delivery["completion"][change] = False
    with pytest.raises(ValueError, match="delivery"):
        validate_result(changed)


def test_unbound_selection_target_remains_a_saved_delivery_completion_reason(tmp_path, capsys):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "data": {"selection": {"targets": {"He": {"mass_amu": {"providers": ["local"]}}}}},
                "output": {"directory": "out"},
                "delivery": {"quantities": {}},
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    saved = export.read(result.directory / "candidates", verify_views=True)
    assert not result.complete
    assert saved["delivery"]["selection_pending"] == [
        {"target": "He@ground", "reason": "selection_target_not_generated"}
    ]
    assert not saved["delivery"]["completion"]["selection"]
    for options in (
        {},
        {"detail": True},
        {"detail": True, "data_missing_only": True},
        {"detail": True, "reactions": []},
    ):
        backlog = needs.build(saved, **options)
        assert backlog["delivery"]["selection_pending"] == saved["delivery"]["selection_pending"]
        assert not backlog["delivery"]["completion"]["selection"]
        assert backlog["work"] == []
        assert backlog["data_completion"] == []
    assert main(["needs", str(result.directory / "candidates"), "--data-missing", "--detail"]) == 0
    displayed = yamlio.load(capsys.readouterr().out)
    assert displayed["delivery"]["selection_pending"] == saved["delivery"]["selection_pending"]
    saved["delivery"]["selection_pending"] = []
    with pytest.raises(ValueError, match="source policies|delivery completion"):
        validate_result(saved)


def _config(tmp_path, evidence, *, target="He", quantity="mass_amu", policy=None, related=None):
    request = {"target": target, "quantity": quantity}
    if related:
        request["related_state"] = related
    data = {"initial": [str(evidence)]}
    if policy:
        data["selection"] = {"targets": {target: {quantity: policy}}}
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "data": data,
                "delivery": {"quantities": {"targets": {"point": request}}},
                "output": {"directory": "out"},
            }
        ),
        encoding="utf-8",
    )
    return Config.load(path)


def _quantity_record(canonical, reference):
    return next(
        record
        for record in canonical.get("scientific_records", {}).values()
        if calculation_record_reference(record) == reference
    )


@pytest.mark.parametrize("allowed", [False, True])
def test_explicit_foreign_quantity_keeps_policy_and_source_reference(tmp_path, allowed):
    source = write(
        tmp_path / "local",
        "state_property",
        {"provider": "local"},
        [
            {
                "species": "He",
                "phase": "gas",
                "candidate_scope": "reference_only",
                "property": "mass_amu",
                "value": 4.0,
                "unit": "amu",
                "method": "evaluated",
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["mass_amu"],
            }
        ],
    )
    provider = "local" if allowed else "forbidden"
    result = run(_config(tmp_path, source, policy={"mode": "only", "providers": [provider]}))
    assert result.complete == allowed
    assert export.read(result.directory)["delivery"]["selection_pending"] == []
    canonical = export.read(result.directory / "candidates")
    assert "He@ground" not in {row["id"] for row in canonical["states"]}
    assert canonical["metadata"]["supply_state_ids"] == ["Ar@ground"]
    assert "He@ground" not in canonical["metadata"].get("calculation_reference_state_ids", ())
    assert canonical["input"]["data_selection"]["targets"]["He@ground"]["mass_amu"] == {
        "mode": "only",
        "providers": [provider],
    }
    destination = tmp_path / "delivery"
    delivery.write_delivery(result.directory, destination)
    data = delivery.read_delivery(destination)
    if not allowed:
        assert data["quantities"] == {}
        assert data["source_run"]["unavailable_requests"][0]["request"]["target"] == "He@ground"
        return
    (value,) = data["quantities"].values()
    assert value["selection_policy"]["providers"] == [provider]
    (ref,) = value["selected_record_refs"]
    declaration = _quantity_record(canonical, ref)
    assert calculation_record_reference(declaration) == ref
    candidate = parse_state_id(declaration["candidate"]["id"])
    assert candidate is not None
    reread = normalized_state_record(declaration, candidate, preserved_record_id=True)
    assert calculation_record_reference(reread) == ref
    assert reread.properties["mass_amu"].provenance.provider == "local"


def test_candidate_quantity_reuses_canonical_source_without_duplication(tmp_path):
    source = write(
        tmp_path / "local",
        "state_property",
        {"provider": "local"},
        [
            {
                "species": "Ar",
                "phase": "gas",
                "property": "mass_amu",
                "value": 40.0,
                "unit": "amu",
                "method": "evaluated",
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["mass_amu"],
            }
        ],
    )
    result = run(_config(tmp_path, source, target="Ar"))
    assert result.complete
    canonical = export.read(result.directory / "candidates")
    (value,) = required_run_quantities(result).values()
    (ref,) = value["selected_record_refs"]
    assert any(
        calculation_record_reference(record) == ref
        for record in canonical["states"][0]["evidence"]["records"]
    )
    assert all(
        calculation_record_reference(record) != ref
        for record in canonical["scientific_records"].values()
    )


def test_independent_reaction_quantity_does_not_require_a_delivered_population(tmp_path):
    reaction = RequestedReaction("e + Ar -> e + Ar", "elastic")
    source = write(
        tmp_path / "local",
        "rate_coefficient",
        {"provider": "local"},
        [
            {
                "reaction": reaction.equation,
                "type": reaction.process,
                "kind": "rate_coefficient",
                "channel_scope": "product_resolved",
                "observable": "reaction_rate",
                "form": "constant",
                "parameters": {"value": 1e-15},
                "unit": "m3/s",
                "reaction_order": 2,
                "independent_variable": "gas_temperature",
                "validity": {
                    "quantity": "gas_temperature",
                    "minimum": 300,
                    "maximum": 1000,
                    "unit": "K",
                },
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["rate_coefficient"],
            }
        ],
    )
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["Ar"],
                    "environment": {"gas_temperature_K": 300},
                    "explicit_reactions": [reaction.document()],
                },
                "exploration": {
                    "families": ["electron"],
                    "processes": ["elastic"],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "assessments": [{"layer": "state"}, {"layer": "energy"}],
                "data": {"initial": [str(source)]},
                "output": {"directory": "out"},
                "delivery": {
                    "quantities": {
                        "targets": {
                            "coefficient": {
                                "target": reaction.candidate.id,
                                "quantity": "rate_coefficient",
                            }
                        }
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    assert result.complete
    assert export.read(result.directory)["delivery"]["reaction_ids"] == []
    (value,) = required_run_quantities(result).values()
    assert value["status"] == "available"
    assert value["value"] == 1e-15
    saved = export.read(result.directory / "candidates")
    assert "e" not in saved["metadata"]["supply_state_ids"]
    assert "rate_coefficient" not in saved["reactions"][0]["assessments"]


def test_equivalent_related_state_requests_share_one_physical_goal(tmp_path):
    from reactgen.evidence import EvidenceCatalog

    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "delivery": {
                    "quantities": {
                        "targets": {
                            name: {
                                "target": "Ar",
                                "quantity": "ionization_energy_eV",
                                "related_state": partner,
                            }
                            for name, partner in (("short", "Ar+"), ("canonical", "Ar+@ground"))
                        }
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    current = evaluate(Config.load(path), EvidenceCatalog())
    (key,) = current.delivery.required_keys
    assert current.analysis.quantity_results[key].request.related_state == "Ar+@ground"


def test_foreign_checked_quantity_preserves_original_report_without_promoting_review(
    tmp_path, monkeypatch
):
    from reactgen_compute import endpoints
    from reactgen_compute.psi4 import StationaryPoint

    class Backend:
        engine = SimpleNamespace(__version__="quantity-delivery-test")

        def __init__(self, *args, **kwargs):
            pass

        def options(self, geometry):
            return {}

        def minimum(self, geometry, log: Path):
            log.write_text("native endpoint output", encoding="utf-8")
            return StationaryPoint(
                -2.0 + 0.5 * geometry.charge,
                (),
                ((0.0, 0.0, 0.0),),
                (4.0,),
                0.75 if geometry.charge else 0.0,
            )

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    job = tmp_path / "job.yaml"
    job.write_text(
        yamlio.dump(
            {
                "model": {"method": "hf", "basis": "test"},
                "states": {
                    state: {
                        "atoms": ["He"],
                        "geometry": [[0, 0, 0]],
                        "units": "bohr",
                        "electronic_state": "specified ground term",
                        "multiplicity": multiplicity,
                    }
                    for state, multiplicity in (("He", 1), ("He+", 2))
                },
                "quantities": [
                    {"quantity": "ionization_energy_eV", "state": "He", "related_state": "He+"}
                ],
            }
        ),
        encoding="utf-8",
    )
    computed = tmp_path / "computed"
    assert endpoints.run_job(job, computed) == 0
    result = run(
        _config(
            tmp_path,
            computed / "snapshot.yaml",
            quantity="ionization_energy_eV",
            related="He+",
            policy={"use": "checked_calculation"},
        )
    )
    assert result.complete
    computed.rename(tmp_path / "moved-originals")
    canonical = export.read(result.directory / "candidates")
    destination = tmp_path / "delivery"
    delivery.write_delivery(result.directory, destination)
    data = delivery.read_delivery(destination)
    (value,) = data["quantities"].values()
    assert value["numerical_use"] == "checked_calculation"
    (ref,) = value["selected_record_refs"]
    declaration = _quantity_record(canonical, ref)
    assert declaration["status"] == declaration["tier"] == "imported"
    assert "checked_quantities" not in declaration
    candidate = parse_state_id(declaration["candidate"]["id"])
    assert candidate is not None
    reread = normalized_state_record(declaration, candidate, preserved_record_id=True)
    assert calculation_record_reference(reread) == ref
    reports = {}
    for digest, original in canonical["calculation_reports"].items():
        assert sha256(original.encode("utf-8")).hexdigest() == digest
        reports[digest] = archived_document(original)
    reconstructed = _checked_endpoint_record(reread, reports)
    assert check_calculation(reconstructed, reports).quantities == frozenset(
        {"ionization_energy_eV"}
    )
