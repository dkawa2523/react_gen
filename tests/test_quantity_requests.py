"""Quantity requests reuse qualification, reference conditions and explicit source choice."""

from dataclasses import replace

import pytest
from quantity_helpers import quantity_payload

from reactgen import export, needs, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.case_input import analysis_configuration
from reactgen.chemistry import candidate_state
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataRequest,
    condition_fields,
    normalize_request,
)
from reactgen.dnt import dnt_inputs
from reactgen.evidence import EvidenceCatalog
from reactgen.numeric import INTERNAL_ENERGY_TRANSFER
from reactgen.pipeline import analyze
from reactgen.records import (
    FormationReference,
    MolecularIdentity,
    Property,
    ReactionObservable,
    ReactionPathReference,
    ReactionRecord,
    SourceRef,
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.result_validation import validate_result
from reactgen.selection import CALCULATED_QUANTITIES, DataSelection, QuantitySelection
from reactgen.structure import bind_structure
from reactgen_workflow import work
from reactgen_workflow.config import Config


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
    validate_result(saved)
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
    return result.query(request).document()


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
        screening=Screening(layers=("energy", "reaction_evidence")),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    before = analyze(case, catalog)
    target = reaction.candidate.id
    assert before.evaluation.reaction_assessments[target]["energy_relation"].verdict == "unknown"
    policy = DataSelection(
        targets={target: {quantity: QuantitySelection(record=calculation_record_reference(first))}}
    )
    selected = analyze(replace(case, data_selection=policy), catalog)
    claim = selected.evaluation.reaction_assessments[target]["energy_relation"]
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
    assert row["assessments"]["energy_relation"]["record_inputs"][0]["record_ref"] == (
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


def _affinity_record(base, acid, quantity, value=8.0, *, identifier="affinity", **options):
    prop = Property(
        value,
        "eV",
        tier=options.pop("tier", "reviewed"),
        review_scope=(quantity,),
        related_state=acid.id,
        formation_reference=options.pop(
            "reference", FormationReference(298.15, standard_pressure_Pa=100000)
        ),
        **options,
    )
    return StateRecord(base.id, base, record_id=identifier, properties={quantity: prop})


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_pair_keeps_missing_review_conflict_and_selection_scoped(quantity):
    base = candidate_state({"N": 1, "H": 3}, 0)
    acid = candidate_state({"N": 1, "H": 4}, 1)
    case = Case("affinity", ("NH3",), screening=Screening(layers=(), families=()))
    request = DataRequest(base.id, quantity, related_state=acid.id)
    first = _affinity_record(base, acid, quantity)
    missing = _query(case, (), request)
    imported = replace(
        first, properties={quantity: replace(first.properties[quantity], tier="imported")}
    )
    unreviewed = _query(case, (imported,), request)
    for result, responsibility in ((missing, "source_information"), (unreviewed, "source_review")):
        assert result["status"] == "unavailable"
        assert {item["responsibility"] for item in result["requirements"]} == {responsibility}
        assert all(
            DataRequest(**item["data_request"]) == request for item in result["requirements"]
        )
    assert _query(case, (first,), request)["value"] == 8
    other = _affinity_record(base, acid, quantity, 9, identifier="other")
    assert _query(case, (first, other), request)["status"] == "conflict"
    selected = replace(
        case,
        data_selection=DataSelection(
            targets={base.id: {quantity: QuantitySelection(record="other")}}
        ),
    )
    result = _query(selected, (first, other), request)
    assert (result["status"], result["value"]) == ("available", 9)
    assert result["selected_record_refs"] == [calculation_record_reference(other)]


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_pair_references_follow_the_consumed_quantity(quantity):
    base = candidate_state({"N": 1, "H": 3}, 0)
    acid = candidate_state({"N": 1, "H": 4}, 1)
    case = Case("reference", ("NH3",), screening=Screening(layers=(), families=()))
    request = DataRequest(base.id, quantity, related_state=acid.id)
    first = _affinity_record(base, acid, quantity)
    auxiliary = _affinity_record(
        base, acid, quantity, identifier="auxiliary", reference=FormationReference(298.15)
    )
    result = _query(case, (first, auxiliary), request)
    assert (result["status"], result["value"]) == ("available", 8)
    alone = _query(case, (auxiliary,), request)
    assert alone["status"] == ("available" if quantity == "proton_affinity_eV" else "unavailable")
    hot = _affinity_record(
        base,
        acid,
        quantity,
        9,
        identifier="hot",
        reference=FormationReference(350, standard_pressure_Pa=200000),
    )
    assert _query(case, (first, hot), request)["status"] == "conflict"
    explicit = replace(
        request,
        reference={"temperature_K": 298.15}
        | ({"standard_pressure_Pa": 100000} if quantity == "gas_basicity_eV" else {}),
    )
    thermal_point = replace(
        case,
        conditions=Conditions(
            gas_temperature_K=350,
            thermochemistry_temperature_K=298.15,
            thermochemistry_standard_pressure_Pa=100000,
        ),
    )
    selected = _query(thermal_point, (first, hot), request)
    assert selected["value"] == 8
    assert selected["request"]["conditions"]["gas_temperature_K"] == 298.15
    operating_hot = replace(case, conditions=Conditions(gas_temperature_K=350))
    assert _query(operating_hot, (first, hot), explicit)["value"] == 8
    if quantity == "proton_affinity_eV":
        with_pressure = replace(
            case, conditions=Conditions(thermochemistry_standard_pressure_Pa=100000)
        )
        assert _query(with_pressure, (auxiliary,), explicit)["value"] == 8
        assert "thermochemistry_standard_pressure_Pa" not in _query(
            with_pressure, (first,), request
        )["request"].get("conditions", {})
    wrong_point = replace(request, reference={"temperature_K": 400})
    missing = _query(case, (first, hot), wrong_point)
    assert missing["status"] == "unavailable"
    assert all(
        DataRequest(**item["data_request"]) == wrong_point for item in missing["requirements"]
    )


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_pair_scope_is_independent_of_record_presence(quantity):
    base = candidate_state({"N": 1, "H": 3}, 0)
    acid = candidate_state({"N": 1, "H": 4}, 1)
    case = Case("scope", ("NH3",), screening=Screening(layers=(), families=()))
    valid = _affinity_record(base, acid, quantity)
    for wrong in (
        candidate_state(acid.composition, 0),
        candidate_state({"N": 1, "H": 5}, 1),
        replace(acid, id=acid.id + ";phase=liquid", phase="liquid"),
    ):
        request = DataRequest(base.id, quantity, related_state=wrong.id)
        assert _query(case, (), request)["status"] == "not_applicable"
        assert _query(case, (valid,), request)["status"] == "not_applicable"
    unknown = replace(acid, id=acid.id + ";phase=unknown", phase="unknown")
    assert (
        _query(case, (), DataRequest(base.id, quantity, related_state=unknown.id))["status"]
        == "identity_unresolved"
    )


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_pair_does_not_use_another_structure_or_isotope(quantity):
    pytest.importorskip("rdkit.Chem")
    base = bind_structure(candidate_state({"C": 2, "H": 6, "O": 1}, 0), "CCO")
    acid = bind_structure(candidate_state({"C": 2, "H": 7, "O": 1}, 1), "CC[OH2+]")
    other_acid = bind_structure(candidate_state(acid.composition, 1), "C[OH+]C")
    case = Case(
        "structures",
        ("C2H6O",),
        structures={"C2H6O": "CCO"},
        screening=Screening(layers=(), families=()),
    )
    request = DataRequest(base.id, quantity, related_state=acid.id)
    unrelated = _affinity_record(base, other_acid, quantity)
    missing = _query(case, (), request)
    with_other = _query(case, (unrelated,), request)
    assert missing["status"] == with_other["status"] == "unavailable"
    assert {
        (item["responsibility"], DataRequest(**item["data_request"]).key)
        for item in missing["requirements"]
    } == {
        (item["responsibility"], DataRequest(**item["data_request"]).key)
        for item in with_other["requirements"]
    }
    matching = _affinity_record(base, acid, quantity, identifier="matching")
    assert _query(case, (unrelated, matching), request)["value"] == 8
    alias = candidate_state(acid.composition, 1, structure="smiles:[OH2+]CC")
    alias_record = replace(
        matching,
        properties={quantity: replace(matching.properties[quantity], related_state=alias.id)},
    )
    assert _query(case, (alias_record,), request)["value"] == 8
    assert (
        _query(case, (unrelated, matching), replace(request, related_state=None))["status"]
        == "conflict"
    )
    labelled_base = bind_structure(candidate_state({"N": 1, "H": 3}, 0), "[15NH3]")
    labelled_acid = bind_structure(candidate_state({"N": 1, "H": 4}, 1), "[15NH4+]")
    wrong_isotope = bind_structure(candidate_state(labelled_acid.composition, 1), "[14NH4+]")
    labelled_case = Case(
        "isotope",
        ("NH3",),
        structures={"NH3": "[15NH3]"},
        screening=Screening(layers=(), families=()),
    )
    record = _affinity_record(labelled_base, labelled_acid, quantity)
    assert (
        _query(
            labelled_case,
            (record,),
            DataRequest(labelled_base.id, quantity, related_state=labelled_acid.id),
        )["status"]
        == "available"
    )
    assert (
        _query(
            labelled_case,
            (),
            DataRequest(labelled_base.id, quantity, related_state=wrong_isotope.id),
        )["status"]
        == "not_applicable"
    )
    hydrogen_labelled = bind_structure(
        candidate_state(labelled_acid.composition, 1), "[15NH3+]([2H])"
    )
    isotope_record = _affinity_record(labelled_base, hydrogen_labelled, quantity)
    nominal_request = DataRequest(labelled_base.id, quantity, related_state=labelled_acid.id)
    assert _query(labelled_case, (isotope_record,), nominal_request)["status"] == "unavailable"


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_pair_alias_roundtrip_keeps_saved_identity_without_graph_engine(
    tmp_path, monkeypatch, quantity
):
    pytest.importorskip("rdkit.Chem")
    from reactgen import structure

    base = bind_structure(candidate_state({"C": 2, "H": 6, "O": 1}, 0), "CCO")
    acid = bind_structure(candidate_state({"C": 2, "H": 7, "O": 1}, 1), "CC[OH2+]")
    alias = candidate_state(acid.composition, 1, structure="smiles:[OH2+]CC")
    records = tuple(
        _affinity_record(base, endpoint, quantity, identifier=name)
        for name, endpoint in (("canonical", acid), ("alias", alias))
    )
    case = Case(
        "alias",
        ("C2H6O",),
        structures={"C2H6O": "CCO"},
        screening=Screening(layers=(), families=()),
    )
    analysis = analyze(case, EvidenceCatalog(records))
    result = analysis.query(DataRequest(base.id, quantity, related_state=acid.id)).document()
    assert (result["status"], result["value"]) == ("available", 8)
    export.write(tmp_path, analysis)

    def unavailable():
        raise structure.StructureUnavailable("graph engine is not installed")

    monkeypatch.setattr(structure, "_chem", unavailable)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][DataRequest(**result["request"]).key] == result


@pytest.mark.parametrize("quantity", ["proton_affinity_eV", "gas_basicity_eV"])
def test_affinity_query_preserves_independent_nominal_acid_identity(
    tmp_path, monkeypatch, quantity
):
    pytest.importorskip("rdkit.Chem")
    from reactgen import structure

    base = bind_structure(candidate_state({"N": 1, "H": 3}, 0), "N")
    nominal = candidate_state({"N": 1, "H": 4}, 1)
    acid = bind_structure(nominal, "[NH4+]")
    identity = StateRecord(
        "acid identity",
        nominal,
        origin="registry",
        candidate_scope="nominate",
        existence="confirmed",
        existence_source="state-resolved assignment",
        tier="reviewed",
        review_scope=("state_existence",),
        molecular_identity=MolecularIdentity(
            "[NH4+]",
            SourceRef(citation="molecular identity", url="https://example.invalid/identity"),
        ),
    )
    affinity = _affinity_record(base, nominal, quantity)
    case = Case(
        "nominal acid",
        ("NH3",),
        structures={"NH3": "N"},
        screening=Screening(layers=(), families=()),
    )
    request = DataRequest(base.id, quantity, related_state=acid.id)
    for stopped in (
        replace(identity, tier="imported"),
        replace(identity, candidate_scope="reference_only"),
    ):
        analysis = analyze(case, EvidenceCatalog((affinity, stopped)))
        assert analysis.query(request).status == "unavailable"
    analysis = analyze(case, EvidenceCatalog((affinity, identity)))
    mass = analysis.query(DataRequest(base.id, "mass_amu")).document()
    assert calculation_record_reference(identity) not in mass["record_refs"]
    before = export.document(analysis)
    assert not any(
        record.get("id") == identity.id for record in before.get("scientific_records", {}).values()
    )
    state_ids = set(analysis.candidates.states)
    outcome = analysis.query(request).document()
    assert (outcome["status"], outcome["value"]) == ("available", 8)
    assert set(analysis.candidates.states) == state_ids
    assert calculation_record_reference(identity) in outcome["record_refs"]
    assert outcome["selected_record_refs"] == [calculation_record_reference(affinity)]
    export.write(tmp_path, analysis)

    def unavailable():
        raise structure.StructureUnavailable("graph engine is not installed")

    monkeypatch.setattr(structure, "_chem", unavailable)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][DataRequest(**outcome["request"]).key] == outcome
    assert {row["id"] for row in saved["states"]} == state_ids


@pytest.mark.parametrize(
    ("output", "quantity", "expected"),
    [
        ("proton_transfer_delta_h_eV", "proton_affinity_eV", -4),
        ("proton_transfer_delta_g_eV", "gas_basicity_eV", -3),
    ],
)
def test_affinity_dependencies_remain_queryable_and_needed_until_qualified(
    tmp_path, output, quantity, expected
):
    channel = RequestedReaction("H3+ + NH3 -> H2 + NH4+", "net_group_transfer")
    case = Case(
        "transfer",
        ("H2", "NH3"),
        supplies=("H3+",),
        reactions=(channel,),
        screening=Screening(
            layers=("state", "energy"), families=("ion",), processes=("net_group_transfer",)
        ),
        limits=Limits(max_atoms=5, max_depth=1),
    )
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        yamlio.dump(
            analysis_configuration(case)
            | {
                "delivery": {
                    "quantities": {
                        "targets": {
                            "transfer": {"target": channel.candidate.id, "quantity": output}
                        }
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    config = Config.load(config_path)
    records = tuple(
        _affinity_record(base, acid, quantity, value, identifier=base.id)
        for base, acid, value in (
            (
                candidate_state({"H": 2}, 0),
                candidate_state({"H": 3}, 1),
                4 if quantity == "proton_affinity_eV" else 3,
            ),
            (
                candidate_state({"N": 1, "H": 3}, 0),
                candidate_state({"N": 1, "H": 4}, 1),
                8 if quantity == "proton_affinity_eV" else 6,
            ),
        )
    )
    requested = DataRequest(channel.candidate.id, output)
    dependencies = None
    for supplied in (
        (),
        tuple(
            replace(
                record, properties={quantity: replace(record.properties[quantity], tier="imported")}
            )
            for record in records
        ),
        records[:1],
    ):
        pending = work.evaluate(config, EvidenceCatalog(supplied))
        result = pending.analysis.query(requested).document()
        assert result["status"] == "unavailable"
        current = [DataRequest(**item["data_request"]) for item in result["requirements"]]
        for request in current:
            key = pending.analysis.bind_request(request).key
            assert pending.analysis.quantity_results[key].status != "available"
        if not supplied:
            dependencies = current
        elif supplied == records[:1]:
            for request in current:
                assert request.reference["temperature_K"] == 298.15
                if quantity == "gas_basicity_eV":
                    assert request.reference["standard_pressure_Pa"] == 100000
    analysis = analyze(case, EvidenceCatalog(records))
    parent = analysis.query(requested).document()
    assert (parent["status"], parent["value"]) == ("available", expected)
    assert dependencies is not None
    children = [analysis.query(request).document() for request in dependencies]
    assert all(item["status"] == "available" for item in children)
    export.write(tmp_path / "saved", analysis)
    saved = export.read(tmp_path / "saved", verify_views=True)
    assert all(
        saved["quantity_results"][DataRequest(**item["request"]).key] == item for item in children
    )
    assert not [
        item
        for item in needs.build(saved, detail=True)["work_details"]
        if item["quantity"] == quantity
    ]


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
    outcome = result.query(quantity).document()
    assert outcome["status"] == "available"
    assert outcome["value"] == 1e-15
    assert result.quantity_results == result.evaluation.quantity_results
    assert result.quantity_results[DataRequest(**outcome["request"]).key].document() == outcome
    assert set(result.evaluation.reaction_assessments[request.candidate.id]) == {
        "conservation",
        "consistency",
    }
    with pytest.raises(ValueError, match="unsupported quantity"):
        _query(case, (), replace(quantity, quantity="unsupported_quantity"))


def test_reference_and_total_internal_differences_are_distinct_complete_requests():
    channel = RequestedReaction("e + H2 -> e + 2 H", "dissociation")
    source = ReactionRecord(
        "zero-kelvin reference difference",
        channel.candidate.equation_key,
        channel.candidate.family,
        channel.process,
        channel.states,
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": Property(
                2.0,
                "eV",
                tier="reviewed",
                definition="products_minus_reactants",
                formation_reference=FormationReference(0),
                review_scope=("delta_e_eV",),
            )
        },
    )
    case = _reaction_quantity_case(channel, "state_energy_difference_eV")
    result = analyze(case, EvidenceCatalog(reaction_records=(source,)))
    reference = DataRequest(channel.candidate.id, "state_energy_difference_eV")
    total = replace(reference, definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
    assert total.key != reference.key
    assert DataRequest(**total.document()) == total
    assert result.query(reference).document()["value"] == 2.0
    internal = result.query(total).document()
    assert internal["status"] not in {"available", "not_supported"}
    assert internal["request"]["definition"] == TOTAL_INTERNAL_STATE_DIFFERENCE
    assert {reference.key, total.key} <= result.quantity_results.keys()
    wrong_quantity = result.query(
        DataRequest(channel.candidate.id, "delta_g_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE)
    ).document()
    assert wrong_quantity["status"] == "not_supported"
    assert wrong_quantity["label"] == "model_unsupported"


def test_derived_transfer_depends_on_total_internal_difference_and_plain_event_rate():
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case = Case(
        "energy-transfer input definitions",
        ("N2", "Ar"),
        reactions=(channel,),
        supplies=("N2@v1=1",),
        screening=Screening(families=("neutral",), processes=("v_t_relaxation",), layers=()),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    result = analyze(case, EvidenceCatalog())
    reference = result.query(DataRequest(channel.candidate.id, "state_energy_difference_eV"))
    transfer = result.query(
        DataRequest(
            channel.candidate.id,
            "energy_transfer_coefficient",
            definition=INTERNAL_ENERGY_TRANSFER,
        )
    )
    dependencies = {request.quantity: request for request in transfer.dependencies}
    endpoint = dependencies["state_energy_difference_eV"]
    assert endpoint.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
    assert endpoint.key != reference.request.key
    assert dependencies["rate_coefficient"].definition is None
    assert result.quantity_results[endpoint.key].request == endpoint
    for requirement in transfer.document()["requirements"]:
        required = requirement.get("data_request")
        if required and required["quantity"] == "state_energy_difference_eV":
            assert DataRequest(**required).definition == TOTAL_INTERNAL_STATE_DIFFERENCE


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
    request = DataRequest(reaction.candidate.id, "rate_coefficient")
    baseline = result.query(request).document()
    projection = quantity_payload(result.evaluation, reaction.candidate.id, "rate_coefficient")
    explicit = result.query(replace(request, definition=definition)).document()
    assert explicit["status"] == status
    assert {item["responsibility"] for item in explicit["requirements"]} == responsibilities
    assert explicit == baseline | {
        "definition": definition,
        "request": baseline["request"] | {"definition": definition},
    }
    assert {item["dataset_id"] for item in explicit["datasets"]} == {
        dataset.id for dataset in offered
    }
    assert (
        quantity_payload(result.evaluation, reaction.candidate.id, "rate_coefficient") is projection
    )
    assert catalog.overlay_datasets == original_sources
    if scenario == "available":
        assert explicit["value"] == 1e-15
        assert {item["status"] for item in explicit["datasets"]} == {"valid", "unreviewed"}
        unmatched = result.query(replace(request, definition="elastic")).document()
        assert unmatched["status"] == "unavailable"
        assert unmatched["datasets"] == []
        assert {item["responsibility"] for item in unmatched["requirements"]} == {
            "source_information"
        }
        assert (
            quantity_payload(result.evaluation, reaction.candidate.id, "rate_coefficient")
            is projection
        )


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
    native = result.query(
        DataRequest(reaction.candidate.id, "cross_section", definition="momentum_transfer"),
    ).document()
    assert native["status"] == "available"
    assert native["record_refs"] == ["transport"]
    coefficient = result.query(DataRequest(reaction.candidate.id, "rate_coefficient")).document()
    assert coefficient["status"] == "unavailable"
    assert {work["quantity"] for work in coefficient["requirements"]} == {
        "reaction_collision_cross_section"
    }
    assert (
        result.query(
            DataRequest(reaction.candidate.id, "cross_section", definition="elastic")
        ).document()["status"]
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


@pytest.mark.parametrize(
    ("target", "quantity"),
    [
        ("Ar@ground", "rate_coefficient"),
        ("Ar@ground", "state_energy_difference_eV"),
        ("Ar@ground", "threshold_eV"),
        ("rxn_000000000000", "mass_amu"),
        ("rxn_000000000000", "excitation_energy_eV"),
    ],
)
def test_wrong_quantity_target_is_invalid_before_missing_record_or_reaction(target, quantity):
    case = Case("request boundary", ("Ar",), screening=Screening(layers=(), families=()))
    with pytest.raises(ValueError, match="does not apply to a (state|reaction) target"):
        _query(case, (), DataRequest(target, quantity))


def test_binding_refutation_does_not_remove_independent_automatic_properties():
    parent = candidate_state({"Ar": 1}, 0)
    state = candidate_state({"Ar": 1}, -1)
    affinity = StateRecord(
        "synthetic electron nonbinding assertion",
        parent,
        properties={
            "electron_affinity_eV": Property(
                -0.2,
                "eV",
                definition="atomic",
                related_state=state.id,
                tier="reviewed",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    record = StateRecord(
        "independent mass of represented endpoint",
        state,
        properties={
            "mass_amu": Property(
                40.0,
                "amu",
                tier="reviewed",
                review_scope=("mass_amu",),
            )
        },
    )
    catalog = EvidenceCatalog(state_records=(affinity, record))
    request = DataRequest(state.id, "mass_amu")
    saved = []
    for layers in (("state",), ()):
        result = analyze(
            Case(
                "independent property",
                ("Ar",),
                supplies=(state.id,),
                screening=Screening(layers=layers, families=()),
            ),
            catalog,
        )
        assert request.key in result.quantity_results
        assert result.quantity_results[request.key].status == "available"
        assert result.quantity_results[request.key].document()["value"] == 40.0
        if layers:
            assert (
                result.evaluation.state_assessments[state.id]["electron_binding"].verdict == "fail"
            )
        saved.append(export.document(result)["quantity_results"])
    assert saved[0] == saved[1]


@pytest.mark.parametrize("scope", ["term", "group"])
def test_declared_thermal_model_lookup_does_not_assume_ground_population(scope):
    state = candidate_state({"N": 2}, 0, "electronic", label="A", scope=scope)
    model = Thermo(
        (3.5, 0, 0, 0, 0, 0, 0),
        (3.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        phase="gas",
        standard_pressure_Pa=100000,
        tier="reviewed",
        review_scope=("thermochemical_model",),
    )
    record = StateRecord("declared population model", state, thermo=model)
    case = Case("source model", ("N2",), screening=Screening(layers=(), families=()))
    outcome = _query(case, (record,), DataRequest(state.id, "thermochemical_model"))
    assert outcome["status"] == "available"
    assert outcome["model"]["low"] == list(model.low)


@pytest.mark.parametrize(
    "options",
    [
        {"scope": "hypothesis"},
        {"kind": "unspecified", "scope": "hypothesis", "identity_scope": "composition"},
        {"phase": "unknown"},
    ],
)
def test_thermal_model_query_requires_an_identified_target_before_missing_record(options):
    state = candidate_state({"N": 2}, 0, **options)
    case = Case("model identity", ("N2",), screening=Screening(layers=(), families=()))
    outcome = _query(case, (), DataRequest(state.id, "thermochemical_model"))
    assert outcome["status"] == "identity_unresolved"
    assert {item["responsibility"] for item in outcome["requirements"]} == {"identity"}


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
        DataRequest("rxn_000000000000", "delta_g_eV", conditions={"gas_temperature_K": "350"})
    )
    assert request.quantity == "delta_g_eV"
    assert request.conditions == {"gas_temperature_K": 350.0}
    assert condition_fields("delta_g_eV") == {
        "gas_temperature_K",
        "thermochemistry_standard_pressure_Pa",
    }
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


@pytest.mark.parametrize(
    "quantity",
    [
        "thermochemical_model",
        "enthalpy_formation_eV",
        "gas_basicity_eV",
        "proton_affinity_eV",
        "rrho_gibbs_increment_eV",
        "delta_h_standard_eV",
        "delta_g_eV",
        "equilibrium_constant_number_density",
    ],
)
def test_thermal_request_coordinates_agree_across_reference_and_conditions(quantity):
    target = "Ar@ground"
    coordinates = [("temperature_K", "gas_temperature_K", 500)]
    if quantity != "proton_affinity_eV":
        coordinates.append(("standard_pressure_Pa", "thermochemistry_standard_pressure_Pa", 100000))
    for name, field, value in coordinates:
        reference = {name: value}
        normalize_request(
            DataRequest(target, quantity, reference=reference, conditions={field: str(value)})
        )
        with pytest.raises(ValueError, match=rf"reference\.{name} and conditions\.{field}"):
            DataRequest(target, quantity, reference=reference, conditions={field: value * 2})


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
