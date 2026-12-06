"""The public request, selected number, and retained disagreement describe one use."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest
import yaml
from quantity_helpers import saved_quantities

from reactgen import export
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, parse_state_id
from reactgen.cli import main
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import (
    FormationReference,
    NumericDataset,
    Property,
    ReactionRecord,
    SourceRef,
    StateRecord,
    Validity,
)
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import bind_structure


def selected_result(equal_values: bool = False, mode: str = "prefer"):
    base = Case(
        "sample",
        ("Ar",),
        supplies=("e",),
        screening=Screening(layers=("rate_coefficient", "reaction_evidence")),
        conditions=Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    generated = analyze(base, EvidenceCatalog())
    target = next(
        reaction
        for reaction in generated.candidates.reactions.values()
        if reaction.process == "ionization"
    )
    first = NumericDataset(
        "lab-a-rate",
        "rate_coefficient",
        "constant",
        unit="m3/s",
        observable="reaction_rate",
        parameters={"value": 1e-16},
        tier="reviewed",
        review_scope=("rate_coefficient",),
        validity=Validity("gas_temperature", 200, 400, "K"),
        provenance=SourceRef(provider="lab_a"),
        method="measured",
    )
    second = replace(
        first,
        id="lab-b-rate",
        parameters={"value": 1e-16 if equal_values else 2e-16},
        provenance=SourceRef(provider="lab_b"),
    )
    request = DataSelection.from_document(
        {
            "quantities": {
                "rate_coefficient": {
                    "mode": mode,
                    "providers": ["lab_a"] if mode == "only" else ["lab_a", "lab_b"],
                }
            }
        }
    )
    result = analyze(
        replace(base, data_selection=request),
        EvidenceCatalog(overlay_datasets={target.id: (first, second)}),
    )
    return target.id, result


def test_cli_api_shape_and_saved_number_share_the_selection(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    target, result = selected_result()
    export.write(tmp_path, result)
    document = export.read(tmp_path, verify_views=True)
    request = document["input"]["data_selection"]
    assert Case.from_document(document["input"]).data_selection.document() == request
    reaction = next(item for item in document["reactions"] if item["id"] == target)
    use = saved_quantities(document, target)["rate_coefficient"]
    assert use["dataset_id"] == "lab-a-rate"
    assert use["value"] == pytest.approx(1e-16)
    quantity = next(
        item
        for item in document["quantity_results"].values()
        if item["target"] == target and item["quantity"] == "rate_coefficient"
    )
    assert quantity["selection_policy"] == request["quantities"]["rate_coefficient"]
    assert use["disagreements"] == ["lab-b-rate"]
    assert reaction["assessments"]["reaction_evidence"]["verdict"] == "unknown"
    assert reaction["assessments"]["rate_coefficient"]["verdict"] == "pass"
    assert "source_declaration" in reaction["evidence"]["overlay_datasets"][0]
    assert (
        main(["records", str(tmp_path), "--target", target, "--quantity", "rate_coefficient"]) == 0
    )
    listed = yaml.safe_load(capsys.readouterr().out)
    (listed_use,) = listed["quantity_results"]
    assert listed_use["status"] == "available"
    assert listed_use["dataset_id"] == "lab-a-rate"
    assert listed_use["value"] == pytest.approx(1e-16)
    by_id = {record["id"]: record for record in listed["records"]}
    assert by_id["lab-a-rate"]["provenance"]["provider"] == "lab_a"
    native = {item["dataset_id"]: item for item in listed_use["datasets"]}
    assert native["lab-a-rate"]["status"] == "valid"
    assert native["lab-b-rate"]["status"] == "valid"


def test_saved_disagreement_must_refer_to_a_dataset() -> None:
    target, result = selected_result()
    document = export.document(result)
    next(item for item in document["reactions"] if item["id"] == target)
    saved_quantities(document, target)["rate_coefficient"]["disagreements"] = ["not-a-dataset"]
    with pytest.raises(ValueError, match="disagreement"):
        validate_result(document)


@pytest.mark.parametrize("reverse_records", [False, True])
def test_reference_and_total_internal_differences_keep_independent_exact_policies(
    tmp_path, reverse_records
):
    term = parse_state_id("N2(A)")
    level = parse_state_id("N2(B, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    requested = RequestedReaction(f"e + {term.id} -> e + {level.id}", "level_transfer")
    target = requested.candidate.id
    reference = DataRequest(target, "state_energy_difference_eV")
    internal = replace(reference, definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
    explicit_reference = replace(reference, definition="products_minus_reactants")
    records = tuple(
        ReactionRecord(
            identifier,
            requested.candidate.equation_key,
            requested.candidate.family,
            requested.process,
            requested.states,
            channel_scope="energy_relation",
            energy_properties={
                "delta_e_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition=definition,
                    formation_reference=FormationReference(0),
                    review_scope=("delta_e_eV",),
                )
            },
        )
        for identifier, value, definition in (
            ("origin-a", 1.0, "products_minus_reactants"),
            ("origin-b", 1.5, "products_minus_reactants"),
            ("internal-a", 0.2, TOTAL_INTERNAL_STATE_DIFFERENCE),
            ("internal-b", 0.3, TOTAL_INTERNAL_STATE_DIFFERENCE),
        )
    )
    selection = DataSelection(
        targets={target: {reference.quantity: QuantitySelection(record="origin-b")}},
        requests=(
            (reference, QuantitySelection(record="origin-a")),
            (internal, QuantitySelection(record="internal-b")),
            (explicit_reference, QuantitySelection(record="origin-b")),
        ),
    )
    result = analyze(
        Case(
            "independent energy definitions",
            ("N2",),
            supplies=("e", term.id),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=0.5, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            data_selection=selection,
            screening=Screening(
                families=("electron",), processes=("level_transfer",), layers=("energy",)
            ),
        ),
        EvidenceCatalog(reaction_records=tuple(reversed(records)) if reverse_records else records),
    )
    for request, value, record in (
        (reference, 1.0, "origin-a"),
        (internal, 0.3, "internal-b"),
        (explicit_reference, 1.5, "origin-b"),
    ):
        outcome = result.query(request).document()
        assert outcome["value"] == pytest.approx(value)
        assert outcome["selection_policy"]["record"] == record
        assert {item["record_id"] for item in outcome["inputs"]} == {record}
    fallback = DataSelection(
        targets={target: {reference.quantity: QuantitySelection(record="internal-a")}},
        requests=((reference, QuantitySelection(record="origin-a")),),
    )
    alternate = result.query(internal, fallback).document()
    assert alternate["value"] == pytest.approx(0.2)
    assert alternate["selection_policy"]["record"] == "internal-a"
    assert result.query(internal).document()["value"] == pytest.approx(0.3)
    assert result.evaluation.reaction_assessments[target]["energy"].verdict == "pass"
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    assert Case.from_document(saved["input"]).data_selection == selection
    forged = deepcopy(saved)
    forged["quantity_results"][internal.key]["selection_policy"] = {
        "mode": "prefer",
        "record": "origin-a",
    }
    with pytest.raises(ValueError, match="policy|selection"):
        validate_result(forged)


def test_exact_property_policy_uses_the_bound_query_point_without_changing_the_case(tmp_path):
    state = parse_state_id("Ar")
    request = DataRequest("Ar", "enthalpy_formation_eV")
    hotter = replace(request, conditions={"gas_temperature_K": 600})
    records = tuple(
        StateRecord(
            identifier,
            state,
            record_id=identifier,
            properties={
                request.quantity: Property(
                    value,
                    "eV",
                    tier="reviewed",
                    review_scope=(request.quantity,),
                    formation_reference=FormationReference(
                        temperature, "standard_elements", standard_pressure_Pa=100000
                    ),
                )
            },
        )
        for identifier, value, temperature in (("base", 1.0, 300), ("hotter", 2.0, 600))
    )
    result = analyze(
        Case(
            "point policy",
            ("Ar",),
            limits=Limits(max_depth=1, max_atoms=1),
            conditions=Conditions(gas_temperature_K=300),
            screening=Screening(layers=()),
            data_selection=DataSelection(
                requests=(
                    (request, QuantitySelection(record="base")),
                    (hotter, QuantitySelection(record="hotter")),
                )
            ),
        ),
        EvidenceCatalog(state_records=records),
    )
    for query, record, value in ((request, "base", 1.0), (hotter, "hotter", 2.0)):
        outcome = result.query(query).document()
        assert outcome["value"] == pytest.approx(value)
        assert outcome["selection_policy"]["record"] == record
        assert outcome["target"] == state.id
    assert result.input["conditions"] == {"gas_temperature_K": 300.0}
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize("reverse_records", [False, True])
@pytest.mark.parametrize(
    ("quantity", "equation", "process", "source", "related", "definition", "named"),
    [
        ("electron_affinity_eV", "e + H- -> 2 e + H", "detachment", "H", "H-", "atomic", True),
        ("electron_affinity_eV", "e + H- -> 2 e + H", "detachment", "H", "H-", "atomic", False),
        ("ionization_energy_eV", "e + He -> 2 e + He+", "ionization", "He", "He+", "atomic", True),
        ("ionization_energy_eV", "e + He -> 2 e + He+", "ionization", "He", "He+", "atomic", False),
        (
            "excitation_energy_eV",
            "e + Ne -> e + Ne@upper;scope=level",
            "excitation",
            "Ne@upper;scope=level",
            "Ne",
            "level_energy_above_ground",
            True,
        ),
    ],
)
def test_known_pair_policy_governs_physical_consumers_and_retains_the_pair(
    tmp_path, quantity, equation, process, source, related, definition, named, reverse_records
):
    source, related = parse_state_id(source), parse_state_id(related)
    paired = DataRequest(source.id, quantity, related_state=related.id)
    fallback = -0.5 if quantity == "electron_affinity_eV" else 3.0
    records = tuple(
        StateRecord(
            identifier,
            source,
            record_id=identifier,
            properties={
                quantity: Property(
                    value,
                    "eV",
                    tier="reviewed",
                    review_scope=(quantity,),
                    definition=definition,
                    related_state=related.id if named else None,
                    formation_reference=FormationReference(0),
                )
            },
        )
        for identifier, value in (("chosen", 0.5), ("fallback", fallback))
    )
    request = RequestedReaction(equation, process)
    result = analyze(
        Case(
            "known pair consumers",
            (
                "H"
                if quantity == "electron_affinity_eV"
                else "He"
                if quantity == "ionization_energy_eV"
                else "Ne",
            ),
            supplies=("e", "H-") if quantity == "electron_affinity_eV" else ("e",),
            reactions=(request,),
            limits=Limits(max_depth=1, max_atoms=1),
            conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
            screening=Screening(
                families=("electron",), processes=(process,), layers=("state", "energy")
            ),
            data_selection=DataSelection(
                targets={source.id: {quantity: QuantitySelection(record="fallback")}},
                requests=((paired, QuantitySelection(record="chosen")),),
            ),
        ),
        EvidenceCatalog(state_records=tuple(reversed(records)) if reverse_records else records),
    )
    assert result.query(paired).document()["value"] == 0.5
    bare = result.query(DataRequest(source.id, quantity)).document()
    assert bare["value"] == fallback
    actual = result.query(
        DataRequest(
            request.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    assert actual["value"] == pytest.approx(0.5)
    assert {item["record_id"] for item in actual["inputs"]} == {"chosen"}
    assert {item["related_state"] for item in actual["inputs"]} == {related.id}
    assert result.evaluation.reaction_assessments[request.candidate.id]["energy"].verdict == "pass"
    if quantity == "electron_affinity_eV":
        binding = result.evaluation.state_assessments[related.id]["electron_binding"]
        assert binding.verdict == "pass"
        assert {item.record_id for item in binding.record_inputs} == {"chosen"}
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    if quantity == "electron_affinity_eV":
        forged = deepcopy(saved)
        row = next(item for item in forged["states"] if item["id"] == related.id)
        binding = row["assessments"]["electron_binding"]
        binding["record_inputs"][0]["record_id"] = "fallback"
        binding["record_inputs"][0]["record_ref"] = bare["selected_record_refs"][0]
        binding["basis"] = ["fallback"]
        with pytest.raises(ValueError, match="policy|selection|qualification"):
            validate_result(forged)


@pytest.mark.parametrize("selected_value", [0.5, -0.5])
@pytest.mark.parametrize("reverse_records", [False, True])
@pytest.mark.parametrize(
    ("source_kind", "active_kind"),
    [("ground", "rovibronic"), ("rovibronic", "ground"), ("rovibronic", "rovibronic")],
)
def test_ground_role_sources_keep_actual_point_request_coordinates(
    tmp_path, selected_value, reverse_records, source_kind, active_kind
):
    pytest.importorskip("rdkit.Chem")

    def point(charge, kind):
        label = "X, v=0, J=" + ("0" if charge == 0 else "1/2") + ", e, +, hundb:Fi=1, hundb:N=0"
        return bind_structure(
            candidate_state({"C": 1, "O": 1}, charge, kind, label=label, scope="level"),
            "[C-]#[O+]" if charge == 0 else "[C-]=O",
        )

    declared, declared_anion = (point(charge, source_kind) for charge in (0, -1))
    neutral, anion = (point(charge, active_kind) for charge in (0, -1))
    paired = DataRequest(neutral.id, "electron_affinity_eV", related_state=anion.id)
    records = tuple(
        StateRecord(
            identifier,
            declared,
            record_id=identifier,
            properties={
                "electron_affinity_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    review_scope=("electron_affinity_eV",),
                    definition="adiabatic",
                    related_state=declared_anion.id,
                )
            },
        )
        for identifier, value in (("chosen", selected_value), ("fallback", -selected_value))
    )
    catalog = EvidenceCatalog(
        state_records=tuple(reversed(records)) if reverse_records else records
    )
    fingerprint = catalog.fingerprint
    request = RequestedReaction(f"e + {anion.id} -> 2 e + {neutral.id}", "detachment")
    result = analyze(
        Case(
            "source role and active point",
            ("He",),
            supplies=("e", neutral.id, anion.id),
            reactions=(request,),
            limits=Limits(max_depth=1, max_atoms=2),
            conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
            screening=Screening(
                families=("electron",), processes=("detachment",), layers=("state", "energy")
            ),
            data_selection=DataSelection(
                quantities={"electron_affinity_eV": QuantitySelection(record="fallback")},
                requests=((paired, QuantitySelection(record="chosen")),),
            ),
        ),
        catalog,
    )
    actual = result.query(
        DataRequest(
            request.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    if source_kind == active_kind:
        # A native EA declaration and the ground-only endpoint model have
        # different prerequisites. A quantity query must not invent a role.
        result.query(paired)
        assert actual["status"] != "available"
        assert "electron_binding" not in result.evaluation.state_assessments[anion.id]
        assert not any(
            item["request"]["target"] == declared.id
            for item in result.evaluation.reaction_context.charge_pairs.values()
        )
    else:
        assert result.query(paired).document()["value"] == selected_value
        assert (
            result.query(DataRequest(neutral.id, paired.quantity)).document()["value"]
            == -selected_value
        )
        binding = result.evaluation.state_assessments[anion.id]["electron_binding"]
        assert binding.verdict == ("pass" if selected_value > 0 else "fail")
        assert {(item.target, item.record_id) for item in binding.record_inputs} == {
            (neutral.id, "chosen")
        }
        if selected_value > 0:
            assert actual["value"] == 0.5
            assert {
                (item["target"], item["related_state"], item["record_id"])
                for item in actual["inputs"]
            } == {(neutral.id, anion.id, "chosen")}
        assert not {declared.id, declared_anion.id} & result.candidates.states.keys()
    if selected_value > 0 and source_kind != active_kind:
        assert (
            result.evaluation.reaction_assessments[request.candidate.id]["energy"].verdict == "pass"
        )
    else:
        assert actual["status"] != "available"
        assert (
            result.evaluation.reaction_assessments[request.candidate.id]["energy"].verdict != "pass"
        )
    assert catalog.fingerprint == fingerprint
    assert {record.candidate.id for record in catalog.state_records} == {declared.id}
    assert {
        record.properties[paired.quantity].related_state for record in catalog.state_records
    } == {declared_anion.id}
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved


def test_duplicate_dataset_identity_conflict_can_be_saved(tmp_path: Path) -> None:
    target, result = selected_result()
    offered = result.evaluation.reaction_evidence[target].overlay_datasets
    same_id = (offered[0], replace(offered[1], id=offered[0].id))
    result = analyze(
        Case(
            "sample",
            ("Ar",),
            supplies=("e",),
            screening=Screening(layers=("rate_coefficient", "reaction_evidence")),
            conditions=Conditions(gas_temperature_K=300),
            limits=Limits(max_atoms=1, max_depth=1),
        ),
        EvidenceCatalog(overlay_datasets={target: same_id}),
    )
    export.write(tmp_path, result)
    document = export.read(tmp_path, verify_views=True)
    item = next(reaction for reaction in document["reactions"] if reaction["id"] == target)
    assert saved_quantities(document, target)["rate_coefficient"]["status"] == "conflict"
    assert saved_quantities(document, target)["rate_coefficient"]["disagreements"] == ["lab-a-rate"]
    assert item["assessments"]["reaction_evidence"]["basis"] == ["lab-a-rate"]


@pytest.mark.parametrize("mode", ["prefer", "only"])
def test_saved_equal_value_does_not_bypass_the_source_request(mode: str) -> None:
    target, result = selected_result(equal_values=True, mode=mode)
    document = export.document(result)
    next(item for item in document["reactions"] if item["id"] == target)
    saved_quantities(document, target)["rate_coefficient"]["dataset_id"] = "lab-b-rate"
    with pytest.raises(ValueError, match="restrictions|priority"):
        validate_result(document)


def test_saved_kind_must_describe_the_selected_scientific_record() -> None:
    target, result = selected_result()
    result = analyze(
        Case("sample", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)),
        EvidenceCatalog(
            overlay_datasets={
                target: result.evaluation.reaction_evidence[target].overlay_datasets[:1]
            }
        ),
    )
    result.query(DataRequest(target, "rate_coefficient"))
    document = export.document(result)
    next(item for item in document["reactions"] if item["id"] == target)
    assert saved_quantities(document, target)["rate_coefficient"]["status"] == "needs_input"
    saved_quantities(document, target)["rate_coefficient"]["kind"] = "sticking_coefficient"
    with pytest.raises(ValueError, match="quantity contradicts"):
        validate_result(document)


def test_unsupported_native_quantity_keeps_its_declaration_without_a_rate_claim(tmp_path) -> None:
    target, previous = selected_result()
    source = previous.evaluation.reaction_evidence[target].overlay_datasets[0]
    unsupported = replace(source, kind="unsupported_quantity", observable="unsupported")
    result = analyze(
        Case(
            "sample",
            ("Ar",),
            supplies=("e",),
            conditions=Conditions(gas_temperature_K=300),
            limits=Limits(max_atoms=1, max_depth=1),
        ),
        EvidenceCatalog(overlay_datasets={target: (unsupported,)}),
    )
    result.query(DataRequest(target, "rate_coefficient"))
    export.write(tmp_path, result)
    document = export.read(tmp_path, verify_views=True)
    reaction = next(item for item in document["reactions"] if item["id"] == target)
    native = saved_quantities(document, target)["rate_coefficient"]["datasets"][0]
    assert native["status"] == "invalid"
    assert native["kind"] == "unsupported_quantity"
    assert native["scope"].startswith("Unsupported native numerical quantity")
    assert saved_quantities(document, target)["rate_coefficient"]["status"] == "unavailable"
    assert reaction["evidence"]["overlay_datasets"][0]["kind"] == "unsupported_quantity"
