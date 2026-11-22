"""Quantity requests reuse qualification, reference conditions and explicit source choice."""

from dataclasses import replace

import pytest

from reactgen import export
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state
from reactgen.data_requests import DataRequest, normalize_request
from reactgen.dnt import dnt_inputs
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.quantities import CALCULATED_QUANTITIES, assess, condition_fields
from reactgen.records import (
    FormationReference,
    Property,
    ReactionObservable,
    ReactionPathReference,
    ReactionRecord,
    SourceRef,
    StateRecord,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.selection import DataSelection, QuantitySelection


@pytest.mark.parametrize(
    ("written", "requested"),
    [("ATcT", "atct"), ("NASA_JPL", "jpl"), ("PubChem", "pubchem")],
)
def test_source_aliases_select_without_rewriting_identifiers(written, requested):
    source = SourceRef(provider=written, record_id="native-id")
    policy = QuantitySelection(mode="only", providers=(requested,))
    assert policy.allows("evaluated", source.provider, source.collection)
    assert policy.rank("evaluated", source.provider, source.collection) == (0,)
    assert source == SourceRef(provider=written, record_id="native-id")


def test_generic_nist_requires_a_declared_database_collection():
    policy = QuantitySelection(mode="only", providers=("nist_webbook",))
    assert not policy.allows("evaluated", "NIST", None)
    assert not policy.allows("evaluated", "NIST", "Handbook of Basic Atomic Spectroscopic Data")
    assert policy.allows("evaluated", "NIST", "SRD69")
    assert not policy.allows("evaluated", "NIST", "SRD78")
    generic = QuantitySelection(mode="only", providers=("NIST",))
    assert not generic.allows("evaluated", "nist_webbook", "SRD69")
    explicit = replace(generic, collections=("srd69",))
    assert explicit.allows("evaluated", "nist_webbook", "SRD69")
    both = replace(generic, collections=("SRD78", "SRD69"))
    assert both.allows("evaluated", "nist_webbook", "SRD69")
    assert both.allows("evaluated", "nist_asd", "SRD78")
    assert both.rank("evaluated", "nist_webbook", "SRD69") == (0, 1)


@pytest.mark.parametrize(
    ("quantity", "unit"),
    [("polarizability_A3", "A3"), ("dipole_moment_D", "D"), ("collision_radius_A", "A")],
)
def test_collision_source_choice_reaches_saved_results_and_dnt(quantity, unit):
    state = candidate_state({"Ar": 1}, 0)
    records = tuple(
        StateRecord(
            state.id,
            state,
            record_id=identifier,
            properties={
                quantity: Property(
                    value,
                    unit,
                    tier="reviewed",
                    provenance=SourceRef(provider=provider),
                    review_scope=(quantity,),
                )
            },
        )
        for identifier, value, provider in (("first", 1.0, "PubChem"), ("other", 2.0, "other"))
    )
    catalog = EvidenceCatalog(state_records=records)
    policy = DataSelection(quantities={quantity: QuantitySelection(providers=("pubchem",))})
    case = Case(
        "pair",
        ("Ar",),
        supplies=("Ar+",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=(), families=("ion",), processes=("elastic",)),
        data_selection=policy,
    )
    saved = export.document(analyze(case, catalog))
    export.validate(saved)
    pair = dnt_inputs(saved)["pairs"][0]
    assert pair["target"][quantity]["value"] == 1.0
    override = DataSelection(
        quantities=policy.quantities,
        targets={state.id: {quantity: QuantitySelection(record="other")}},
    )
    changed = export.document(analyze(replace(case, data_selection=override), catalog))
    assert dnt_inputs(changed)["pairs"][0]["target"][quantity]["value"] == 2.0
    assert catalog.state_records == records


def _query(case, records, request):
    records = tuple(records)
    catalog = EvidenceCatalog(
        state_records=tuple(record for record in records if isinstance(record, StateRecord)),
        reaction_records=tuple(record for record in records if isinstance(record, ReactionRecord)),
    )
    result = analyze(case, catalog)
    return assess(
        request,
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=case.conditions,
        selection=case.data_selection,
    )


def _reaction_quantity_record(request, quantity, identifier, value, provider, **options):
    source = SourceRef(provider=provider, collection=options.pop("collection", "table"))
    fields = {
        "value": value,
        "unit": "eV",
        "tier": "reviewed",
        "review_scope": (quantity,),
        "method": options.pop("method", "measured"),
        "provenance": source,
    }
    if quantity == "threshold_eV":
        prop = Property(**fields, definition="channel_threshold")
        context = {}
    else:
        prop = ReactionObservable(
            **fields,
            definition="separated_reactants",
            reaction_conditions=ReactionPathReference(options.pop("path", "path"), "forward"),
        )
        context = {"channel_scope": "energy_relation", "candidate_scope": "reference_only"}
    return ReactionRecord(
        identifier,
        request.candidate.equation_key,
        request.candidate.family,
        request.process,
        request.states,
        energy_properties={quantity: replace(prop, **options)},
        provenance=source,
        **context,
    )


def _reaction_quantity_case(request, quantity, policy=None):
    return Case(
        "reaction quantity",
        ("H2",),
        reactions=(request,),
        screening=Screening(layers=()),
        limits=Limits(max_atoms=2, max_depth=1),
        data_selection=DataSelection(
            targets={request.candidate.id: {quantity: policy}} if policy else {}
        ),
    )


@pytest.mark.parametrize(
    "quantity", ["threshold_eV", "electronic_barrier_eV", "zero_point_corrected_barrier_eV"]
)
@pytest.mark.parametrize("axis", ["providers", "methods", "collections", "record"])
def test_reaction_quantity_sources_use_the_common_selection_policy(quantity, axis):
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    first = _reaction_quantity_record(reaction, quantity, "first", 1, "external")
    other = _reaction_quantity_record(
        reaction, quantity, "other", 2, "ATcT", method="calculated", collection="other-table"
    )
    request = DataRequest(reaction.candidate.id, quantity)
    base = _reaction_quantity_case(reaction, quantity)
    assert _query(base, (first, other), request)["status"] == "conflict"
    chosen = {
        "providers": ("atct",),
        "methods": ("calculated",),
        "collections": ("other-table",),
        "record": calculation_record_reference(other),
    }[axis]
    for mode in ("prefer", "only"):
        case = _reaction_quantity_case(
            reaction, quantity, QuantitySelection(mode, **{axis: chosen})
        )
        forward = _query(case, (first, other), request)
        assert forward == _query(case, (other, first), request)
        assert forward["value"] == 2
        assert forward["selected_record_refs"] == [calculation_record_reference(other)]
        assert set(forward["record_refs"]) == {
            calculation_record_reference(first),
            calculation_record_reference(other),
        }
        assert forward["conditions"] == (
            {} if quantity == "threshold_eV" else {"path_id": "path", "direction": "forward"}
        )


@pytest.mark.parametrize(
    "quantity", ["threshold_eV", "electronic_barrier_eV", "zero_point_corrected_barrier_eV"]
)
def test_source_preference_cannot_promote_an_unqualified_reaction_quantity(quantity):
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    first = _reaction_quantity_record(reaction, quantity, "first", 1, "external")
    preferred = _reaction_quantity_record(reaction, quantity, "preferred", 2, "preferred")
    request = DataRequest(reaction.candidate.id, quantity)
    policy = QuantitySelection(providers=("preferred",))
    case = _reaction_quantity_case(reaction, quantity, policy)
    for invalid in ({"tier": "imported"}, {"status": "rejected"}, {"qualifier": "limit"}):
        rejected = replace(
            preferred,
            energy_properties={quantity: replace(preferred.energy_properties[quantity], **invalid)},
        )
        assert _query(case, (first, rejected), request)["value"] == 1
        fixed = _reaction_quantity_case(
            reaction, quantity, QuantitySelection(record=calculation_record_reference(rejected))
        )
        assert _query(fixed, (first, rejected), request)["status"] != "available"
    absent = _reaction_quantity_case(
        reaction, quantity, QuantitySelection(mode="only", providers=("not-loaded",))
    )
    missing = _query(absent, (first,), request)
    assert missing["status"] == "unavailable"
    assert {item["responsibility"] for item in missing["requirements"]} == {"source_selection"}
    wrong_definition = replace(request, definition="unimplemented-definition")
    assert _query(case, (first, preferred), wrong_definition)["status"] != "available"


@pytest.mark.parametrize(
    "quantity", ["threshold_eV", "electronic_barrier_eV", "zero_point_corrected_barrier_eV"]
)
def test_reaction_record_reference_is_unambiguous_when_native_identifiers_collide(quantity):
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    first = _reaction_quantity_record(reaction, quantity, "shared", 1, "first")
    other = _reaction_quantity_record(reaction, quantity, "shared", 2, "other")
    request = DataRequest(reaction.candidate.id, quantity)
    native = _reaction_quantity_case(reaction, quantity, QuantitySelection(record="shared"))
    assert _query(native, (first, other), request)["status"] == "conflict"
    exact = _reaction_quantity_case(
        reaction, quantity, QuantitySelection(record=calculation_record_reference(first))
    )
    # A native ID equal to another record's scientific reference cannot shadow it.
    shadow = replace(other, id=calculation_record_reference(first))
    assert _query(exact, (shadow, first), request)["value"] == 1
    assert _query(exact, (first, shadow), request)["value"] == 1
    wrong = _reaction_quantity_record(
        reaction,
        "electronic_barrier_eV" if quantity == "threshold_eV" else "threshold_eV",
        "wrong-quantity",
        1,
        "other",
    )
    fixed = _reaction_quantity_case(reaction, quantity, QuantitySelection(record=wrong.id))
    with pytest.raises(ValueError, match="another quantity"):
        _query(fixed, (first, wrong), request)
    contrary = _reaction_quantity_case(
        reaction,
        quantity,
        QuantitySelection(mode="only", record="shared", providers=("not-loaded",)),
    )
    with pytest.raises(ValueError, match="contradicts only"):
        _query(contrary, (first,), request)


def test_barrier_path_reference_is_preserved_and_never_silently_combined():
    reaction = RequestedReaction("H2 -> 2 H", "dissociation")
    quantity = "electronic_barrier_eV"
    first = _reaction_quantity_record(reaction, quantity, "first", 1, "first", path="path-a")
    other = _reaction_quantity_record(reaction, quantity, "other", 1, "other", path="path-b")
    request = DataRequest(reaction.candidate.id, quantity)
    base = _reaction_quantity_case(reaction, quantity)
    assert _query(base, (first, other), request)["status"] == "conflict"
    equivalent = replace(
        other,
        energy_properties={
            quantity: replace(
                other.energy_properties[quantity],
                reaction_conditions=first.energy_properties[quantity].reaction_conditions,
            )
        },
    )
    assert _query(base, (first, equivalent), request) == _query(base, (equivalent, first), request)
    selected = _reaction_quantity_case(
        reaction, quantity, QuantitySelection(record=calculation_record_reference(other))
    )
    outcome = _query(selected, (first, other), request)
    assert outcome["conditions"] == {"path_id": "path-b", "direction": "forward"}
    unrelated = _reaction_quantity_record(reaction, "threshold_eV", "auxiliary", 8, "other")
    assert _query(selected, (unrelated, first, other), request) == outcome


def test_threshold_selection_controls_the_saved_energy_relation_without_reviewing_the_channel(
    tmp_path,
):
    reaction = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    quantity = "threshold_eV"
    first = _reaction_quantity_record(reaction, quantity, "shared", 13.6, "first")
    other = _reaction_quantity_record(reaction, quantity, "shared", 1, "other")
    state = candidate_state({"H": 1}, 0)
    atom = StateRecord(
        state.id,
        state,
        properties={
            "ionization_energy_eV": Property(
                13.6,
                "eV",
                tier="reviewed",
                definition="atomic",
                related_state="H+@ground",
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    catalog = EvidenceCatalog(state_records=(atom,), reaction_records=(first, other))
    case = Case(
        "ionization declarations",
        ("H",),
        supplies=("e",),
        reactions=(reaction,),
        screening=Screening(layers=("thermochemistry", "reaction_evidence")),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    before = analyze(case, catalog)
    target = reaction.candidate.id
    assert before.evaluation.reaction_assessments[target]["thermochemistry"].verdict == "unknown"
    policy = DataSelection(
        targets={target: {quantity: QuantitySelection(record=calculation_record_reference(first))}}
    )
    selected = analyze(replace(case, data_selection=policy), catalog)
    claim = selected.evaluation.reaction_assessments[target]["thermochemistry"]
    assert claim.verdict == "pass"
    assert [(item.quantity, item.record_ref) for item in claim.record_inputs] == [
        (quantity, calculation_record_reference(first))
    ]
    assert (
        selected.evaluation.reaction_assessments[target]["reaction_evidence"]
        == (before.evaluation.reaction_assessments[target]["reaction_evidence"])
    )
    export.write(tmp_path, selected)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["input"]["data_selection"] == policy.document()
    row = next(item for item in saved["reactions"] if item["id"] == target)
    assert row["assessments"]["thermochemistry"]["record_inputs"][0]["record_ref"] == (
        calculation_record_reference(first)
    )
    assert catalog.reaction_records == (first, other)


def test_state_query_rejects_unreviewed_or_wrong_charge_partner():
    state = candidate_state({"Ar": 1}, 0)
    prop = Property(
        15.76,
        "eV",
        tier="reviewed",
        definition="atomic",
        related_state="Ar+@ground",
        review_scope=("ionization_energy_eV",),
    )
    record = StateRecord(state.id, state, properties={"ionization_energy_eV": prop})
    case = Case(
        "state", ("Ar",), limits=Limits(max_atoms=1, max_depth=1), screening=Screening(layers=())
    )
    request = DataRequest(state.id, "ionization_energy_eV", related_state="Ar+@ground")
    assert _query(case, (record,), request)["status"] == "available"
    assert (
        _query(case, (record,), replace(request, related_state="He+@ground"))["status"]
        != "available"
    )
    imported = replace(record, properties={"ionization_energy_eV": replace(prop, tier="imported")})
    assert _query(case, (imported,), request)["status"] != "available"
    assert _query(case, (record,), replace(request, definition="vertical"))["status"] != "available"


def test_state_query_uses_effective_case_reference_before_source_preference():
    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        properties={
            "enthalpy_formation_eV": Property(
                0.0,
                "eV",
                tier="reviewed",
                formation_reference=FormationReference(298.15, "standard_elements", 100000),
                review_scope=("enthalpy_formation_eV",),
            )
        },
    )
    case = Case(
        "reference",
        ("Ar",),
        conditions=Conditions(gas_temperature_K=350),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=()),
    )
    request = DataRequest(state.id, "enthalpy_formation_eV")
    assert _query(case, (record,), request)["status"] != "available"
    valid = replace(case, conditions=Conditions(gas_temperature_K=298.15))
    assert _query(valid, (record,), request)["status"] == "available"


def test_requested_coefficient_is_independent_of_optional_proposition_stages():
    request = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "off",
        ("Ar",),
        supplies=("e",),
        reactions=(request,),
        screening=Screening(layers=()),
        conditions=Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    quantity = DataRequest(request.candidate.id, "rate_coefficient")
    missing = _query(case, (), quantity)
    assert missing["status"] == "unavailable"
    assert {work["responsibility"] for work in missing["requirements"]} == {"source_information"}
    dataset = normalized_dataset(
        {
            "id": "known_rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "unit": "m3/s",
            "observable": "reaction_rate",
            "parameters": {"value": 1e-15},
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 200,
                "maximum": 1000,
                "unit": "K",
            },
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
        }
    )
    catalog = EvidenceCatalog(overlay_datasets={request.candidate.id: (dataset,)})
    result = analyze(case, catalog)
    outcome = assess(
        quantity,
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=case.conditions,
    )
    assert outcome["status"] == "available"
    assert outcome["value"] == 1e-15
    assert result.quantity_results is result.evaluation.quantity_results
    assert result.quantity_results[DataRequest(**outcome["request"]).key].document() == outcome
    assert set(result.evaluation.reaction_assessments[request.candidate.id]) == {
        "conservation",
        "consistency",
    }
    assert (
        _query(case, (), replace(quantity, quantity="unsupported_quantity"))["status"]
        == "not_supported"
    )


@pytest.mark.parametrize(
    ("scenario", "status", "responsibilities"),
    [
        ("missing", "unavailable", {"source_information"}),
        ("conflict", "conflict", {"source_review"}),
        ("needs_input", "needs_input", {"user_inputs"}),
        ("curve", "needs_transform", {"external_models", "transforms"}),
        ("unreviewed", "unavailable", {"source_review"}),
        ("available", "available", set()),
        ("unconserved", "not_applicable", set()),
    ],
)
def test_coefficient_definition_preserves_scientific_outcome_and_native_assessments(
    scenario, status, responsibilities
):
    reaction = RequestedReaction(
        "e + Ar -> e + He" if scenario == "unconserved" else "e + Ar -> e + Ar", "elastic"
    )
    rate = normalized_dataset(
        {
            "id": "reviewed_rate",
            "kind": "rate_coefficient",
            "form": "constant",
            "unit": "m3/s",
            "observable": "reaction_rate",
            "parameters": {"value": 1e-15},
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 200,
                "maximum": 1000,
                "unit": "K",
            },
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
        }
    )
    unreviewed = replace(rate, id="unreviewed_rate", status="imported", tier="imported")
    offered = {
        "missing": (),
        "conflict": (rate, replace(rate, id="conflicting_rate", parameters={"value": 2e-15})),
        "unreviewed": (unreviewed,),
        "available": (rate, unreviewed),
    }.get(scenario, (rate,))
    definition = "reaction_rate"
    if scenario == "curve":
        definition = "elastic"
        offered = (
            normalized_dataset(
                {
                    "id": "elastic_curve",
                    "kind": "cross_section",
                    "form": "constant",
                    "unit": "m2",
                    "observable": definition,
                    "independent_variable": "electron_energy",
                    "parameters": {"value": 1e-20},
                    "validity": {
                        "quantity": "electron_energy",
                        "minimum": 0,
                        "maximum": 100,
                        "unit": "eV",
                    },
                    "status": "reviewed",
                    "review_scope": ["cross_section"],
                }
            ),
        )
    case = Case(
        "coefficient definition",
        ("Ar",),
        supplies=("e",),
        reactions=(reaction,),
        screening=Screening(layers=()),
        conditions=Conditions() if scenario == "needs_input" else Conditions(gas_temperature_K=300),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog(overlay_datasets={reaction.candidate.id: offered})
    result = analyze(case, catalog)
    original_sources = catalog.overlay_datasets
    common = {
        "candidates": result.candidates,
        "evaluation": result.evaluation,
        "catalog": catalog,
        "conditions": case.conditions,
    }
    request = DataRequest(reaction.candidate.id, "rate_coefficient")
    baseline = assess(request, **common)
    projection = result.evaluation.data_use[reaction.candidate.id]
    explicit = assess(replace(request, definition=definition), **common)
    assert explicit["status"] == status
    assert {item["responsibility"] for item in explicit["requirements"]} == responsibilities
    assert explicit == baseline | {
        "definition": definition,
        "request": baseline["request"] | {"definition": definition},
    }
    assert {item["dataset_id"] for item in explicit["datasets"]} == {
        dataset.id for dataset in offered
    }
    assert result.evaluation.data_use[reaction.candidate.id] is projection
    assert catalog.overlay_datasets == original_sources
    if scenario == "available":
        assert explicit["value"] == 1e-15
        assert {item["status"] for item in explicit["datasets"]} == {"valid", "unreviewed"}
        unmatched = assess(replace(request, definition="elastic"), **common)
        assert unmatched["status"] == "unavailable"
        assert unmatched["datasets"] == []
        assert {item["responsibility"] for item in unmatched["requirements"]} == {
            "source_information"
        }
        assert result.evaluation.data_use[reaction.candidate.id] is projection


def test_native_transport_curve_query_is_independent_of_coefficient_conversion():
    reaction = RequestedReaction("e + Ar -> e + Ar", "elastic")
    curve = normalized_dataset(
        {
            "id": "transport",
            "kind": "cross_section",
            "form": "constant",
            "unit": "m2",
            "observable": "momentum_transfer",
            "independent_variable": "electron_energy",
            "parameters": {"value": 1e-20},
            "status": "reviewed",
            "validity": {"quantity": "electron_energy", "minimum": 0, "maximum": 100, "unit": "eV"},
            "review_scope": ["cross_section"],
        }
    )
    case = Case(
        "native",
        ("Ar",),
        supplies=("e",),
        reactions=(reaction,),
        screening=Screening(layers=()),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog(overlay_datasets={reaction.candidate.id: (curve,)})
    result = analyze(case, catalog)
    common = {
        "candidates": result.candidates,
        "evaluation": result.evaluation,
        "catalog": catalog,
        "conditions": case.conditions,
    }
    native = assess(
        DataRequest(reaction.candidate.id, "cross_section", definition="momentum_transfer"),
        **common,
    )
    assert native["status"] == "available"
    assert native["record_refs"] == ["transport"]
    coefficient = assess(DataRequest(reaction.candidate.id, "rate_coefficient"), **common)
    assert coefficient["status"] == "unavailable"
    assert {work["quantity"] for work in coefficient["requirements"]} == {
        "reaction_collision_cross_section"
    }
    assert (
        assess(DataRequest(reaction.candidate.id, "cross_section", definition="elastic"), **common)[
            "status"
        ]
        != "available"
    )


def test_pending_source_targets_defer_only_unknown_identities():
    policy = DataSelection(
        targets={"rxn_000000000000": {"rate_coefficient": QuantitySelection(record="future")}}
    )
    with pytest.raises(ValueError, match="not an analyzed candidate"):
        policy.validate_targets(("Ar@ground",), ())
    policy.validate_targets(("Ar@ground",), (), allow_unresolved=True)
    wrong_domain = DataSelection(
        targets={"Ar@ground": {"rate_coefficient": QuantitySelection(record="future")}}
    )
    with pytest.raises(ValueError, match="unsupported quantities"):
        wrong_domain.validate_targets(("Ar@ground",), (), allow_unresolved=True)


def test_request_distinguishes_a_pending_reaction_from_an_invalid_target():
    case = Case(
        "pending",
        ("Ar",),
        screening=Screening(layers=(), families=()),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    assert (
        _query(case, (), DataRequest("rxn_000000000000", "rate_coefficient"))["status"]
        == "not_generated"
    )
    with pytest.raises(ValueError, match="not a known reaction or state"):
        _query(case, (), DataRequest("not-a-target", "rate_coefficient"))


def test_native_negative_affinity_is_not_confused_with_a_bound_endpoint():
    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        properties={
            "electron_affinity_eV": Property(
                -0.2,
                "eV",
                tier="reviewed",
                definition="atomic",
                qualifier="unbound",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    case = Case(
        "affinity",
        ("Ar",),
        screening=Screening(layers=(), families=()),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    result = _query(case, (record,), DataRequest(state.id, "electron_affinity_eV"))
    assert result["status"] == "available"
    assert result["value"] == -0.2


def test_request_normalization_and_missing_record_keep_their_responsibilities():
    request = normalize_request(
        DataRequest(
            "rxn_000000000000", "delta_g_standard_eV", conditions={"gas_temperature_K": "350"}
        )
    )
    assert request.quantity == "delta_g_eV"
    assert request.conditions == {"gas_temperature_K": 350.0}
    assert condition_fields("delta_g_standard_eV") == condition_fields("delta_g_eV")
    assert "state_energy_difference_eV" in CALCULATED_QUANTITIES
    case = Case(
        "missing",
        ("Ar",),
        screening=Screening(layers=(), families=()),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    missing = _query(case, (), DataRequest("Ar@ground", "mass_amu"))
    assert missing["status"] == "unavailable"
    assert [item["responsibility"] for item in missing["requirements"]] == ["source_information"]
    irrelevant = _query(
        case, (), DataRequest("Ar@ground", "mass_amu", conditions={"gas_temperature_K": 350})
    )
    assert irrelevant["status"] == "not_supported"


@pytest.mark.parametrize("operating_temperature", [300, 900])
def test_explicit_formation_reference_is_independent_of_operating_temperature(
    operating_temperature,
):
    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        properties={
            "enthalpy_formation_eV": Property(
                0.0,
                "eV",
                tier="reviewed",
                formation_reference=FormationReference(0, "standard_elements"),
                review_scope=("enthalpy_formation_eV",),
            )
        },
    )
    case = Case(
        "reference",
        ("Ar",),
        conditions=Conditions(gas_temperature_K=operating_temperature),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=()),
    )
    request = DataRequest(
        state.id,
        "enthalpy_formation_eV",
        reference={"temperature_K": 0, "basis": "standard_elements"},
    )
    result = _query(case, (record,), request)
    assert result["status"] == "available"
    assert result["value"] == 0
    assert result["conditions"]["temperature_K"] == 0
    assert (
        _query(case, (record,), replace(request, reference={"temperature_K": 298.15}))["status"]
        != "available"
    )


def test_an_unconsumed_reference_cannot_make_a_property_query_appear_specific():
    state = candidate_state({"Ar": 1}, 0)
    case = Case("reference", ("Ar",), screening=Screening(layers=()))
    result = _query(
        case,
        (),
        DataRequest(state.id, "mass_amu", reference={"temperature_K": 0}),
    )
    assert result["status"] == "not_supported"


def test_quantity_prerequisite_preserves_the_requested_pair_and_reference():
    from reactgen.quantities import data_prerequisites

    state = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        state.id,
        state,
        properties={
            "ionization_energy_eV": Property(
                15.76,
                "eV",
                tier="imported",
                definition="atomic",
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    case = Case("pair", ("Ar",), screening=Screening(layers=()))
    request = DataRequest(
        state.id,
        "ionization_energy_eV",
        related_state="Ar+@ground",
        definition="atomic",
        reference={"temperature_K": 0},
    )
    result = _query(case, (record,), request)
    assert result["status"] != "available"
    assert data_prerequisites(result) == (request,)
