"""Physical applicability conditions retain their original values and scope."""

from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import saved_quantities

from reactgen import export, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence
from reactgen.model import ReactionCandidate, Term
from reactgen.numeric import data_use
from reactgen.pipeline import analyze
from reactgen.records import (
    Validity,
    dataset_payload,
    normalized_dataset,
)
from reactgen.registry import Registry
from reactgen.selection import DataSelection, QuantitySelection

REACTION = ReactionCandidate(
    "elastic",
    (Term("Ar@ground", 2),),
    (Term("Ar@ground", 2),),
    "neutral",
    "elastic",
    "test",
    "test",
    0,
)


def document(**validity_fields: object) -> dict:
    return {
        "id": "rate",
        "kind": "rate_coefficient",
        "form": "constant",
        "unit": "m3/s",
        "observable": "reaction_rate",
        "independent_variable": "gas_temperature",
        "parameters": {"value": 1e-15},
        "status": "reviewed",
        "validity": {
            "quantity": "gas_temperature",
            "minimum": 300,
            "maximum": 500,
            "unit": "K",
        }
        | validity_fields,
        "review_scope": ["rate_coefficient"],
    }


def test_physical_conditions_preserve_values_and_block_automatic_applicability() -> None:
    original = {"electron_regime": "thermal", "pressure": {"value": 1000, "unit": "Pa"}}
    raw = document(unresolved_conditions=original)
    record = normalized_dataset(raw)
    original["pressure"]["value"] = 9999
    assert record.validity is not None
    assert record.validity.unresolved_conditions["pressure"] == {"value": 1000, "unit": "Pa"}
    use = data_use(
        REACTION, ReactionEvidence(overlay_datasets=(record,)), Conditions(gas_temperature_K=350)
    )
    assert use.status == "unavailable"
    assert use.value is None
    assert use.datasets[0].value == 1e-15
    assert use.datasets[0].status == "unavailable"
    assert {item.quantity for item in use.requirements} == {
        "dataset_applicability.electron_regime",
        "dataset_applicability.pressure",
    }
    assert {item.responsibility for item in use.requirements} == {"external_models"}
    assert not any(item.responsibility == "user_inputs" for item in use.requirements)
    restored = normalized_dataset(dataset_payload(record))
    assert restored == record


@pytest.mark.parametrize("conditions", [None, "thermal", [], {"": "thermal"}, {3: "thermal"}])
def test_typed_conditions_validate_mapping_and_names(conditions: object) -> None:
    with pytest.raises(ValueError, match="validity.unresolved_conditions must be a mapping"):
        Validity("gas_temperature", 300, 500, "K", conditions)  # type: ignore[arg-type]


def test_operating_pressure_as_primary_range_is_valid_but_not_evaluated() -> None:
    pressure = normalized_dataset(
        document(
            quantity="pressure",
            minimum=50,
            maximum=100,
            unit="mTorr",
        )
        | {"id": "pressure range"}
    )
    invalid = normalized_dataset(document(quantity="pressure", unit="K") | {"id": "bad unit"})
    available = normalized_dataset(document())
    use = data_use(
        REACTION,
        ReactionEvidence(overlay_datasets=(pressure, invalid, available)),
        Conditions(gas_temperature_K=350),
    )
    assessments = {item.dataset_id: item for item in use.datasets}
    assert use.status == "coefficient"
    assert use.dataset_id == available.id
    assert assessments[pressure.id].status == "unavailable"
    assert {
        (item.responsibility, item.quantity) for item in assessments[pressure.id].requirements
    } == {
        ("external_models", "dataset_applicability.pressure"),
    }
    assert assessments[invalid.id].status == "invalid"


@pytest.mark.parametrize("same_scope", [False, True])
def test_value_comparison_requires_the_same_explicit_physical_scope(same_scope: bool) -> None:
    first = normalized_dataset(document(unresolved_conditions={"electron_regime": "thermal"}))
    second = replace(
        normalized_dataset(
            document(
                unresolved_conditions={"electron_regime": "thermal" if same_scope else "nonthermal"}
            )
        ),
        id="another-rate",
        parameters={"value": 3e-15},
    )
    for offered in ((first, second), (second, first)):
        use = data_use(
            REACTION, ReactionEvidence(overlay_datasets=offered), Conditions(gas_temperature_K=350)
        )
        assert use.status == ("conflict" if same_scope else "unavailable")
        models = [item for item in use.requirements if item.responsibility == "external_models"]
        assert len(models) == 2
        assert [item.value for item in use.datasets] == [3e-15, 1e-15]
        assert {item.status for item in use.datasets} == {"unavailable"}
        assert use.disagreements == (("another-rate", "rate") if same_scope else ())


@pytest.mark.parametrize("mode", ["only", "prefer"])
def test_source_selection_resolves_known_scope_conflict_without_applying_the_value(mode) -> None:
    first = normalized_dataset(document(unresolved_conditions={"electron_regime": "thermal"}))
    second = replace(first, id="another-rate", parameters={"value": 3e-15})
    use = data_use(
        REACTION,
        ReactionEvidence(overlay_datasets=(first, second)),
        Conditions(gas_temperature_K=350),
        DataSelection({"rate_coefficient": QuantitySelection(mode=mode, record=first.id)}),
    )
    assert use.status == "unavailable"
    assert use.value is use.dataset_id is None
    assert {(item.target, item.responsibility, item.quantity) for item in use.requirements} == {
        (first.id, "external_models", "dataset_applicability.electron_regime")
    }
    assert use.disagreements == ("another-rate", "rate")


def test_known_scope_conflict_survives_result_storage_without_becoming_applicable(tmp_path) -> None:
    first = normalized_dataset(document(unresolved_conditions={"electron_regime": "thermal"}))
    second = replace(first, id="another-rate", parameters={"value": 3e-15})
    reaction = RequestedReaction("Ar + Ar -> Ar + Ar", "elastic")
    catalog = EvidenceCatalog(overlay_datasets={reaction.candidate.id: (first, second)})
    case = Case(
        "known source conflict",
        ("Ar",),
        Conditions(gas_temperature_K=350),
        screening=Screening(
            families=("neutral",), processes=("elastic",), layers=("rate_coefficient",)
        ),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    export.write(tmp_path / "saved", analyze(case, catalog))
    restored = export.read(tmp_path / "saved", verify_views=True)
    held = next(row for row in restored["reactions"] if row["id"] == reaction.candidate.id)
    use = saved_quantities(restored, held["id"])["rate_coefficient"]
    assert use["status"] == "conflict"
    assert use["dataset_id"] is use["value"] is None
    assert set(use["disagreements"]) == {"rate", "another-rate"}
    assert {row["status"] for row in use["datasets"]} == {"unavailable"}
    assert {row["value"] for row in use["datasets"]} == {1e-15, 3e-15}
    assert ("source_review", "numerical_disagreement") in {
        (row["responsibility"], row["quantity"]) for row in use["requirements"]
    }


def test_registry_physical_conditions_are_preserved() -> None:
    registry = Registry.load(Path(__file__).parents[1] / "registry")
    records = [
        dataset for group in registry.channels.values() for row in group for dataset in row.datasets
    ]
    conditions = [
        dataset
        for dataset in records
        if dataset.validity is not None and dataset.validity.unresolved_conditions
    ]
    physical = next(
        dataset
        for dataset in conditions
        if "electron_regime" in dataset.validity.unresolved_conditions
    )
    assert physical.validity is not None
    assert physical.validity.unresolved_conditions == {"electron_regime": "thermal"}
    assert all(normalized_dataset(dataset_payload(dataset)) == dataset for dataset in conditions)


def test_physical_scope_survives_saved_result_roundtrip(tmp_path: Path) -> None:
    snapshot = tmp_path / "snapshot.yaml"
    record = document(unresolved_conditions={"electron_regime": "thermal"})
    record.update({"reaction": "Ar + Ar -> Ar + Ar", "type": "elastic"})
    snapshot.write_text(
        yamlio.dump({"snapshot_version": 3, "kind": "rate_coefficient", "records": [record]}),
        encoding="utf-8",
    )
    case = Case(
        "argon",
        ("Ar",),
        Conditions(gas_temperature_K=350),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry", snapshot))
    result = analyze(case, catalog)
    target = next(
        item
        for item in result.candidates.reactions.values()
        if item.equation_key == REACTION.equation_key
    )
    result.query(DataRequest(target.id, "rate_coefficient"))
    export.write(tmp_path / "saved", result)
    restored = export.read(tmp_path / "saved", verify_views=True)
    target = next(row for row in restored["reactions"] if row["id"] == target.id)
    assert saved_quantities(restored, target["id"])["rate_coefficient"]["status"] == "unavailable"
    assert {
        (item["responsibility"], item["quantity"])
        for item in saved_quantities(restored, target["id"])["rate_coefficient"]["requirements"]
    } == {("external_models", "dataset_applicability.electron_regime")}
    assert saved_quantities(restored, target["id"])["rate_coefficient"]["value"] is None
    native = next(
        item
        for item in saved_quantities(restored, target["id"])["rate_coefficient"]["datasets"]
        if item["dataset_id"] == "rate"
    )
    assert native["status"] == "unavailable"
    assert native["value"] == 1e-15
    offered = target["evidence"]["overlay_datasets"] + [
        dataset for row in target["evidence"]["records"] for dataset in row["datasets"]
    ]
    selected = next(row for row in offered if row["id"] == "rate")
    assert selected["validity"]["unresolved_conditions"] == {"electron_regime": "thermal"}
    raw_conditions = selected["source_declaration"]["validity"]["unresolved_conditions"]
    assert raw_conditions == record["validity"]["unresolved_conditions"]
