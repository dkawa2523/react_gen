"""Read/write boundary checks for saved numerical results and derived claims."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from reactgen import export, needs, outcomes, result_data
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import NumericDataset, Validity
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection
from reactgen.structure import StructureUnavailable, structure_key


@pytest.fixture(scope="module")
def saved_curve() -> dict:
    case = Case(
        "curve",
        ("Ar",),
        Conditions(electron_energy_eV=100),
        screening=Screening(layers=("state", "rate_coefficient")),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
    )
    generated = analyze(case, EvidenceCatalog())
    target = next(
        item
        for item in generated.candidates.reactions.values()
        if item.process == "elastic"
        and item.family == "electron"
        and any(term.species == "Ar@ground" for term in item.reactants)
    )
    curve = NumericDataset(
        "elastic-curve",
        "cross_section",
        "constant",
        unit="m2",
        independent_variable="electron_energy",
        observable="elastic",
        parameters={"value": 1e-20},
        tier="reviewed",
        validity=Validity("electron_energy", 1, 10, "eV"),
        review_scope=("cross_section",),
    )
    return export.document(analyze(case, EvidenceCatalog(overlay_datasets={target.id: (curve,)})))


@pytest.fixture
def curve_result(saved_curve: dict) -> dict:
    return deepcopy(saved_curve)


def curve_quantity(document: dict) -> dict:
    return next(
        item
        for item in document["quantity_results"].values()
        if item["quantity"] == "rate_coefficient" and item.get("dataset_id")
    )


def curve_reaction(document: dict) -> dict:
    target = curve_quantity(document)["target"]
    return next(item for item in document["reactions"] if item["id"] == target)


@pytest.mark.parametrize(
    "change",
    [
        "reversed",
        "wrong_point",
        "wrong_operator",
        "wrong_verdict",
        "missing",
        "other_claim",
        "spurious_work",
        "message",
    ],
)
def test_intrinsic_constraint_matches_saved_endpoints_and_exit(change: str) -> None:
    case = Case(
        "elastic entrance",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(families=("electron",), processes=("elastic",), layers=("energy",)),
    )
    document = export.document(analyze(case, EvidenceCatalog()))
    (reaction,) = document["reactions"]
    claim = reaction["assessments"]["energy"]
    constraint = claim["energy_constraint"]
    # An unchanged electron/atom pair has exactly zero internal-energy change.
    assert constraint == {"operator": ">=", "endpoint_lower_eV": 0, "endpoint_upper_eV": 0}
    if change == "reversed":
        constraint.update(endpoint_lower_eV=999, endpoint_upper_eV=-100)
    elif change == "wrong_point":
        constraint.update(endpoint_lower_eV=1, endpoint_upper_eV=1)
    elif change == "wrong_operator":
        constraint.update(operator="=")
    elif change == "wrong_verdict":
        claim["verdict"] = "fail"
    elif change == "missing":
        del claim["energy_constraint"]
    elif change == "spurious_work":
        claim["requirements"].append(
            {
                "responsibility": "source_information",
                "target": reaction["id"],
                "quantity": "excitation_energy_eV",
                "reason": "supply an excitation energy",
            }
        )
    elif change == "message":
        claim["message"] = "The elastic event requires 900000 eV."
    else:
        reaction["assessments"]["conservation"]["energy_constraint"] = dict(constraint)
    document["summary"] = result_data.summary(document)
    with pytest.raises(ValueError, match="energy (constraint|verdict)"):
        validate_result(document)


@pytest.mark.parametrize("depth", [0, 1])
def test_unreachable_requested_equation_cannot_be_a_mechanical_discovery(depth: int) -> None:
    requested = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "isolated electron reaction",
        ("Ar",),
        reactions=(requested,),
        screening=Screening(families=("electron",), processes=("elastic",), layers=()),
    )
    saved = export.document(analyze(case, EvidenceCatalog()))
    (branch,) = saved["reactions"]
    assert branch["depth"] == 0
    branch.update(depth=depth, origin="mechanical", generation_rule="bounded.elastic")
    saved["summary"] = result_data.summary(saved)
    with pytest.raises(ValueError, match="discovery depth"):
        validate_result(saved)


def test_unexpanded_requested_producer_cannot_support_discovery_depth() -> None:
    producer = RequestedReaction("2 Ar -> e + Ar+ + Ar", "collision_ionization")
    consumer = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "point inspection after reaching the species limit",
        ("Ar",),
        reactions=(producer, consumer),
        limits=Limits(max_atoms=1, max_species=1, max_depth=2),
        screening=Screening(processes=("collision_ionization", "elastic"), layers=()),
    )
    saved = export.document(analyze(case, EvidenceCatalog()))
    rows = {row["id"]: row for row in saved["reactions"]}
    consumer_id = consumer.candidate.id
    assert rows[producer.candidate.id]["depth"] == rows[consumer_id]["depth"] == 0
    pathway = saved["pathways"]["candidate"]
    assert pathway["state_layers"] == {"Ar@ground": 0}
    assert {producer.candidate.id, consumer_id}.isdisjoint(pathway["reaction_layers"])

    # With room for Ar+ and e, the producer can supply the consumer's electron.
    expanded = export.document(
        analyze(replace(case, limits=replace(case.limits, max_species=3)), EvidenceCatalog())
    )["pathways"]["candidate"]
    assert expanded["reaction_layers"][producer.candidate.id] == expanded["state_layers"]["e"] == 1
    assert expanded["reaction_layers"][consumer_id] == 2

    rows[consumer_id]["depth"] = 2
    with pytest.raises(ValueError, match="reaction discovery depths"):
        validate_result(saved)


def test_native_curve_and_coefficient_work_are_separate_and_roundtrip(
    tmp_path: Path, curve_result: dict
) -> None:
    document = curve_result
    reaction = curve_reaction(document)
    native = curve_quantity(document)["datasets"][0]
    assert native["status"] == "valid"
    assert native["kind"] == "cross_section"
    assert native["observable"] == "elastic"
    assert native["value"] is None
    assert native["requirements"] == []
    work = curve_quantity(document)["requirements"]
    assert {item["responsibility"] for item in work} == {"external_models", "transforms"}
    assert reaction["assessments"]["rate_coefficient"]["verdict"] == "unknown"
    export.write_candidate_tables(tmp_path, document)
    from reactgen import yamlio

    (tmp_path / "result.yaml").write_text(yamlio.dump(document), encoding="utf-8")
    assert export.read(tmp_path, verify_views=True) == document


@pytest.mark.parametrize("field", ["requirements", "scope"])
def test_current_numerical_fields_cannot_drop_saved_responsibility(
    field: str, curve_result: dict
) -> None:
    document = curve_result
    use = curve_quantity(document)
    if field == "requirements":
        del use[field]
    else:
        use[field] = ""
    with pytest.raises(ValueError, match=field):
        validate_result(document)


def test_coefficient_claim_cannot_contradict_or_duplicate_quantity_work(
    curve_result: dict,
) -> None:
    document = curve_result
    claim = curve_reaction(document)["assessments"]["rate_coefficient"]
    claim["verdict"] = "pass"
    with pytest.raises(ValueError, match="coefficient proposition"):
        validate_result(document)
    claim["verdict"] = "unknown"
    claim["requirements"] = [
        {
            "responsibility": "source_information",
            "target": "elastic-curve",
            "quantity": "unrelated",
            "reason": "duplicate work",
        }
    ]
    with pytest.raises(ValueError, match="duplicates numerical work"):
        validate_result(document)


def test_participant_projection_uses_exact_saved_state_claims(curve_result: dict) -> None:
    document = curve_result
    claim = curve_reaction(document)["assessments"]["state"]
    claim["dependencies"] = []
    with pytest.raises(ValueError, match="participant projection"):
        validate_result(document)


def test_saved_mapped_supply_must_describe_its_recorded_graph(monkeypatch) -> None:
    state = parse_state_id("C2H6O@ground;structure=smiles:CCO")
    assert state is not None
    try:
        structure_key(state)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    case = Case(
        "mapped ethanol",
        ("C2H6O",),
        structures={"C2H6O": "OCC"},
        limits=Limits(max_atoms=9, max_depth=1, max_species=20, max_reactions=20),
    )
    result = export.document(analyze(case, EvidenceCatalog()))
    mapped = result["input"]["structures"]
    (target,) = mapped
    mapped[target] = "COC"
    with pytest.raises(ValueError, match="saved supply does not correspond"):
        validate_result(result)
    mapped[target] = "CCO"
    validate_result(result)

    def unavailable():
        raise StructureUnavailable("test environment lacks RDKit")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    mapped[target] = "OCC"
    validate_result(result)
    mapped[target] = "COC"
    with pytest.raises(ValueError, match="saved supply does not correspond"):
        validate_result(result)


def test_saved_work_is_used_without_parsing_explanatory_messages(
    curve_result: dict,
) -> None:
    document = curve_result
    before = needs.build(document, detail=True)
    altered = deepcopy(document)
    use = curve_quantity(altered)
    use["reason"] = "not a source of scientific work categories"
    after = needs.build(altered, detail=True)
    target = use["dataset_id"]
    expected = [item for item in before["work_details"] if item["target"] == target]
    actual = [item for item in after["work_details"] if item["target"] == target]
    assert actual == expected


def test_source_priority_cannot_change_the_quantity_or_override_coefficient_purpose() -> None:
    case = Case(
        "scope",
        ("Ar",),
        screening=Screening(layers=("rate_coefficient",)),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
        data_selection=DataSelection.from_document(
            {"quantities": {"cross_section": {"methods": ["measured"]}}}
        ),
    )
    generated = analyze(case, EvidenceCatalog())
    target = next(
        item
        for item in generated.candidates.reactions.values()
        if item.family == "electron" and item.process == "elastic"
    )
    from dataclasses import replace

    curve = NumericDataset(
        "elastic",
        "cross_section",
        "constant",
        unit="m2",
        independent_variable="electron_energy",
        observable="elastic",
        parameters={"value": 1e-20},
        tier="reviewed",
        validity=Validity("electron_energy", 1, 10, "eV"),
        review_scope=("cross_section",),
    )
    transport = replace(curve, id="transport", observable="momentum_transfer", method="measured")
    document = export.document(
        analyze(case, EvidenceCatalog(overlay_datasets={target.id: (curve, transport)}))
    )
    use = curve_quantity(document)
    assert use["dataset_id"] == "elastic"
    assert {item["status"] for item in use["datasets"]} == {"valid"}
    validate_result(document)


@pytest.mark.parametrize("field", ["kind", "observable"])
def test_saved_native_labels_cannot_change_the_offered_scientific_quantity(
    field: str, curve_result: dict
) -> None:
    document = curve_result
    curve_quantity(document)["datasets"][0][field] = "different_quantity"
    with pytest.raises(ValueError, match="native quantity labels"):
        validate_result(document)


def test_native_curve_cannot_store_an_implicit_scalar_sample(curve_result: dict) -> None:
    document = curve_result
    curve_quantity(document)["datasets"][0]["value"] = 1e-20
    with pytest.raises(ValueError, match="not a scalar point query"):
        validate_result(document)


def test_valid_native_quantity_cannot_include_coefficient_conversion_work(
    curve_result: dict,
) -> None:
    document = curve_result
    native = curve_quantity(document)["datasets"][0]
    native["requirements"] = [
        {
            "responsibility": "transforms",
            "target": native["dataset_id"],
            "quantity": "eedf_integration",
            "reason": "wrong responsibility",
        }
    ]
    with pytest.raises(ValueError, match="native quantity"):
        validate_result(document)


def rate_result(*values: float) -> dict:
    case = Case(
        "rates",
        ("Ar",),
        Conditions(gas_temperature_K=300),
        screening=Screening(layers=("rate_coefficient",)),
        limits=Limits(max_atoms=1, max_depth=1),
        supplies=("e",),
    )
    generated = analyze(case, EvidenceCatalog())
    target = next(
        item
        for item in generated.candidates.reactions.values()
        if item.family == "electron" and item.process == "ionization"
    )
    records = tuple(
        NumericDataset(
            f"rate-{index}",
            "rate_coefficient",
            "constant",
            unit="m3/s",
            observable="reaction_rate",
            parameters={"value": value},
            tier="reviewed",
            validity=Validity("gas_temperature", 200, 400, "K"),
            review_scope=("rate_coefficient",),
        )
        for index, value in enumerate(values)
    )
    return export.document(analyze(case, EvidenceCatalog(overlay_datasets={target.id: records})))


def test_unselected_native_values_still_obey_the_quantity_domain() -> None:
    document = rate_result(1e-16, 2e-16)
    use = next(
        item
        for item in document["quantity_results"].values()
        if item["quantity"] == "rate_coefficient" and item["status"] == "conflict"
    )
    use["datasets"][0]["value"] = -1
    with pytest.raises(ValueError, match="native quantity value"):
        validate_result(document)


def test_usable_coefficient_cannot_have_unresolved_typed_prerequisites() -> None:
    document = rate_result(1e-16)
    use = curve_quantity(document)
    use["requirements"] = [
        {
            "responsibility": "source_review",
            "target": use["dataset_id"],
            "quantity": "numerical_record",
            "reason": "still unresolved",
        }
    ]
    with pytest.raises(ValueError, match="coefficient has unresolved|status contradicts"):
        validate_result(document)


@pytest.mark.parametrize("change", ["drop_competitor", "hide_conflict", "alter_competitor"])
def test_saved_coefficient_cannot_hide_eligible_conflicting_source(change: str) -> None:
    document = rate_result(1e-16, 2e-16)
    use = next(
        item
        for item in document["quantity_results"].values()
        if item["quantity"] == "rate_coefficient" and item["status"] == "conflict"
    )
    first, second = use["datasets"]
    use.update(
        status="available",
        dataset_id=first["dataset_id"],
        kind="rate_coefficient",
        value=first["value"],
        unit=first["unit"],
        requirements=[],
        disagreements=[],
        selected_record_refs=[first["dataset_id"]],
    )
    if change == "drop_competitor":
        use["datasets"] = [first]
    elif change == "alter_competitor":
        second["value"] = first["value"]
    use.update(outcomes.numerical_outcome(use))
    reaction = next(row for row in document["reactions"] if row["id"] == use["target"])
    reaction["assessments"]["rate_coefficient"]["verdict"] = "pass"
    outcomes.add_labels(document)
    document["summary"] = result_data.summary(document)
    with pytest.raises(ValueError, match="dataset evaluations|native scalar|complete native"):
        validate_result(document)


@pytest.mark.parametrize("change", ["nonzero", "different_endpoints"])
def test_source_free_identity_still_requires_exact_physical_cancellation(change: str) -> None:
    analysis = analyze(
        Case("identity", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)),
        EvidenceCatalog(),
    )
    process = "elastic" if change == "nonzero" else "ionization"
    target = next(
        row.id for row in analysis.candidates.reactions.values() if row.process == process
    )
    analysis.query(DataRequest(target, "state_energy_difference_eV"))
    document = export.document(analysis)
    quantity = document["quantity_results"][DataRequest(target, "state_energy_difference_eV").key]
    quantity.update(
        status="available",
        value=900 if change == "nonzero" else 0,
        unit="eV",
        conditions={},
        inputs=[],
        operation="identical_state_cancellation",
        requirements=[],
        selected_record_refs=[],
        dependency_requests=[],
    )
    quantity.update(outcomes.numerical_outcome(quantity))
    document["summary"] = result_data.summary(document)
    with pytest.raises(ValueError, match="calculated quantity"):
        validate_result(document)
