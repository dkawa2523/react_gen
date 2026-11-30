"""Read/write boundary checks for saved numerical results and derived claims."""

from copy import deepcopy
from pathlib import Path

import pytest

from reactgen import export, needs, outcomes, result_data
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import NumericDataset, Validity
from reactgen.selection import DataSelection
from reactgen.structure import StructureUnavailable, structure_key


@pytest.fixture(scope="module")
def saved_curve() -> dict:
    case = Case(
        "curve",
        ("Ar",),
        Conditions(electron_energy_eV=100),
        screening=Screening(layers=("state", "kinetics")),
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


def rehash(document: dict) -> None:
    from hashlib import sha256

    document["helper_views"] = {
        name: sha256(value.encode()).hexdigest()
        for name, value in export.csv_views(document).items()
    }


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
    rehash(saved)
    with pytest.raises(ValueError, match="discovery depth"):
        export.validate(saved)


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
    assert saved["pathways"]["candidate"]["reaction_layers"][consumer_id] == 2
    rows[consumer_id]["depth"] = 2
    rehash(saved)
    with pytest.raises(ValueError, match="reaction discovery depths"):
        export.validate(saved)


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
    assert reaction["assessments"]["kinetics"]["verdict"] == "unknown"
    export.rebuild_views(document, tmp_path)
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
    rehash(document)
    with pytest.raises(ValueError, match=field):
        export.validate(document)


def test_coefficient_claim_cannot_contradict_or_duplicate_quantity_work(
    curve_result: dict,
) -> None:
    document = curve_result
    claim = curve_reaction(document)["assessments"]["kinetics"]
    claim["verdict"] = "pass"
    rehash(document)
    with pytest.raises(ValueError, match="coefficient proposition"):
        export.validate(document)
    claim["verdict"] = "unknown"
    claim["requirements"] = [
        {
            "responsibility": "source_information",
            "target": "elastic-curve",
            "quantity": "unrelated",
            "reason": "duplicate work",
        }
    ]
    rehash(document)
    with pytest.raises(ValueError, match="duplicates numerical work"):
        export.validate(document)


def test_participant_projection_uses_exact_saved_state_claims(curve_result: dict) -> None:
    document = curve_result
    claim = curve_reaction(document)["assessments"]["state"]
    claim["dependencies"] = []
    rehash(document)
    with pytest.raises(ValueError, match="participant projection"):
        export.validate(document)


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
        export.validate(result)
    mapped[target] = "CCO"
    export.validate(result)

    def unavailable():
        raise StructureUnavailable("test environment lacks RDKit")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    mapped[target] = "OCC"
    export.validate(result)
    mapped[target] = "COC"
    with pytest.raises(ValueError, match="saved supply does not correspond"):
        export.validate(result)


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
        screening=Screening(layers=("kinetics",)),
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
    export.validate(document)


@pytest.mark.parametrize("field", ["kind", "observable"])
def test_saved_native_labels_cannot_change_the_offered_scientific_quantity(
    field: str, curve_result: dict
) -> None:
    document = curve_result
    curve_quantity(document)["datasets"][0][field] = "different_quantity"
    rehash(document)
    with pytest.raises(ValueError, match="native quantity labels"):
        export.validate(document)


def test_native_curve_cannot_store_an_implicit_scalar_sample(curve_result: dict) -> None:
    document = curve_result
    curve_quantity(document)["datasets"][0]["value"] = 1e-20
    rehash(document)
    with pytest.raises(ValueError, match="not a scalar point query"):
        export.validate(document)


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
    rehash(document)
    with pytest.raises(ValueError, match="native quantity"):
        export.validate(document)


def rate_result(*values: float) -> dict:
    case = Case(
        "rates",
        ("Ar",),
        Conditions(gas_temperature_K=300),
        screening=Screening(layers=("kinetics",)),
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
    rehash(document)
    with pytest.raises(ValueError, match="native quantity value"):
        export.validate(document)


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
    rehash(document)
    with pytest.raises(ValueError, match="coefficient has unresolved|status contradicts"):
        export.validate(document)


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
    reaction["assessments"]["kinetics"]["verdict"] = "pass"
    outcomes.add_labels(document)
    document["summary"] = result_data.summary(document)
    rehash(document)
    with pytest.raises(ValueError, match="dataset evaluations|native scalar|complete native"):
        export.validate(document)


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
    rehash(document)
    with pytest.raises(ValueError, match="calculated quantity"):
        export.validate(document)
