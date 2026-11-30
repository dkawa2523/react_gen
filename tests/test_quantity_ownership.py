"""Requested quantities own numerical use independently of optional propositions."""

from copy import deepcopy
from dataclasses import asdict, replace

import pytest
from quantity_helpers import calculation_payloads, quantity_payload, saved_quantities

from reactgen import export, quantities, yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataAttempt,
    DataRequest,
    baseline_quantity_index,
    bound_request,
)
from reactgen.evidence import EvidenceCatalog, StateEvidence
from reactgen.model import QuantityCalculation, Requirement
from reactgen.pipeline import analyze
from reactgen.quantities import QuantityResult, resolve
from reactgen.records import (
    FormationReference,
    Property,
    ReactionRecord,
    StateRecord,
    Thermo,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.result_data import validate_quantity_results
from reactgen.selection import DataSelection, QuantitySelection
from reactgen_workflow import work
from reactgen_workflow.config import Config


def test_request_owns_nested_coordinates_and_keeps_dataclass_projections_plain():
    coordinates = {
        "collision_pairs": [
            {
                "projectile_state": "Ar",
                "target_state": "He",
                "collision_energy_eV": 3,
                "collision_energy_frame": "com",
            }
        ]
    }
    reference = {"temperature_K": 0}
    request = DataRequest("Ar", "mass_amu", conditions=coordinates, reference=reference)
    before, key = request.document(), request.key
    coordinates["collision_pairs"][0]["collision_energy_eV"] = 99
    reference["temperature_K"] = 300
    assert request.document() == before
    assert request.key == key
    with pytest.raises(TypeError):
        request.conditions["collision_pairs"][0]["collision_energy_eV"] = 5
    with pytest.raises(AttributeError):
        request.conditions["collision_pairs"].append({})
    with pytest.raises(TypeError):
        request.reference["temperature_K"] = 500
    work_item = Requirement("source_information", "Ar", "mass_amu", data_request=request)
    for projection in (
        asdict(work_item)["data_request"],
        DataAttempt(request, "produced").document()["request"],
    ):
        assert type(projection["conditions"]) is dict
        assert type(projection["conditions"]["collision_pairs"]) is list
        assert yamlio.load(yamlio.dump(projection)) == projection
        projection["conditions"]["collision_pairs"][0]["collision_energy_eV"] = 100
    assert request.document() == before


def test_state_evidence_reuses_owned_bindings_without_exposing_external_changes():
    bindings = {"source": {"Ar": {"state": "Ar@ground"}}}
    pairs = {"Ar@ground": {"ion": "Ar+@ground"}}
    first = StateEvidence("none", (), source_bindings=bindings, charge_pairs=pairs)
    bindings["source"]["Ar"]["state"] = "He@ground"
    pairs["Ar@ground"]["ion"] = "He+@ground"
    second = replace(first, target="Ar@ground")
    assert second.source_bindings is first.source_bindings
    assert second.charge_pairs is first.charge_pairs
    assert second.source_bindings["source"]["Ar"]["state"] == "Ar@ground"
    assert second.charge_pairs["Ar@ground"]["ion"] == "Ar+@ground"
    with pytest.raises(TypeError):
        second.source_bindings["source"]["Ar"]["state"] = "He@ground"


def test_query_uses_retained_context_and_does_not_expose_writable_calculation_inputs(tmp_path):
    channel, result, _ = _ionization(())
    saved_input = deepcopy(result.input)
    result.input["conditions"]["collision_energy_eV"] = 99
    request = DataRequest(channel.candidate.id, "collision_energy_margin_eV")
    owned = result.query(request)
    assert owned.payload.value == 2
    assert owned.request.conditions["collision_energy_eV"] == 17
    key = owned.request.key
    assert deepcopy(owned) is owned
    with pytest.raises(TypeError):
        owned.request.conditions["collision_energy_eV"] = 99
    with pytest.raises(TypeError):
        owned.payload.inputs[0]["coefficient"] = 0
    assert result.query(request) is owned
    assert result.quantity_results[key] is owned
    other = result.query(replace(request, conditions={"collision_energy_eV": 19}))
    assert other.payload.value == 4
    assert owned.payload.value == 2
    result.input = saved_input
    export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True)["quantity_results"][key] == owned.document()


@pytest.mark.parametrize("reverse", [False, True])
def test_calculation_selects_exact_request_when_two_inputs_have_the_same_quantity(
    monkeypatch, reverse
):
    """The shared plumbing must not select an alternative's same-named input."""
    records = tuple(
        StateRecord(
            gas,
            parse_state_id(gas),
            properties={
                "mass_amu": Property(mass, "amu", tier="reviewed", review_scope=("mass_amu",))
            },
        )
        for gas, mass in (("Ar", 40), ("He", 4))
    )
    result = analyze(
        Case("request provenance", ("Ar", "He"), screening=Screening(layers=(), families=())),
        EvidenceCatalog(state_records=records),
    )
    argon, helium = (DataRequest(f"{gas}@ground", "mass_amu") for gas in ("Ar", "He"))
    requested = replace(argon, definition="producer_dependency_probe")
    original = quantities._assess

    def assess(request, **context):
        if request != requested:
            return original(request, **context)
        # Substitute only the producer so the test exercises generic dependency
        # selection, rather than introducing a new physical model to test it.
        return QuantityCalculation(
            "computed",
            4,
            "amu",
            "selected producer input",
            inputs=({"request_key": helium.key, "coefficient": 1.0, "role": "selected"},),
            alternatives=(
                {"inputs": [{"request_key": argon.key, "coefficient": 1.0, "role": "alternative"}]},
            ),
            dependencies=(helium, argon) if reverse else (argon, helium),
        )

    monkeypatch.setattr(quantities, "_assess", assess)
    outcome = result.query(requested).document()
    selected = result.query(helium).document()["selected_record_refs"]
    assert outcome["selected_record_refs"] == selected
    assert set(outcome["record_refs"]) == {
        calculation_record_reference(record) for record in records
    }
    saved = {key: value.document() for key, value in result.quantity_results.items()}
    validate_quantity_results({"quantity_results": saved})
    changed = deepcopy(saved)
    changed[requested.key]["inputs"][0]["request_key"] = argon.key
    changed[requested.key]["alternatives"] = []
    with pytest.raises(ValueError, match="dependencies contradict"):
        validate_quantity_results({"quantity_results": changed})
    changed = deepcopy(saved)
    changed[requested.key]["selected_record_refs"] = result.query(argon).document()[
        "selected_record_refs"
    ]
    with pytest.raises(ValueError, match="selected sources contradict"):
        validate_quantity_results({"quantity_results": changed})


def test_saved_calculation_does_not_accept_the_replaced_quantity_name_reference():
    _, result, _ = _ionization(())
    result.query(DataRequest(next(iter(result.candidates.reactions)), "collision_energy_margin_eV"))
    saved = export.document(result)
    margin = next(
        item
        for item in saved["quantity_results"].values()
        if item["quantity"] == "collision_energy_margin_eV"
    )
    margin["inputs"][0] = {"calculation": "state_energy_difference_eV", "coefficient": -1.0}
    with pytest.raises(ValueError, match="inputs"):
        export.validate(saved)


def test_query_binds_short_targets_and_keeps_alternate_policy_transient(tmp_path):
    records = tuple(
        replace(
            _state(
                "Ar", mass_amu=Property(value, "amu", tier="reviewed", review_scope=("mass_amu",))
            ),
            record_id=name,
        )
        for name, value in (("first", 40), ("second", 41))
    )
    primary = DataSelection(quantities={"mass_amu": QuantitySelection(record="first")})
    result = analyze(
        Case("query", ("He",), screening=Screening(layers=(), families=()), data_selection=primary),
        EvidenceCatalog(state_records=records),
    )
    request = DataRequest("Ar", "mass_amu")
    alternate = DataSelection(targets={"Ar": {"mass_amu": QuantitySelection(record="second")}})
    transient = result.query(request, alternate)
    assert transient.request.target == "Ar@ground"
    assert transient.payload["value"] == 41
    assert transient.request.key not in result.quantity_results
    owned = result.query(request)
    assert owned.payload["value"] == 40
    with pytest.raises(TypeError):
        owned.payload["value"] = 99
    with pytest.raises(TypeError):
        owned.payload["records"][0]["value"] = 99
    with pytest.raises(TypeError):
        owned.selection_policy["record"] = "second"
    assert result.query(request) is owned
    assert result.query(request, alternate).payload["value"] == 41
    assert result.query(request) is owned
    export.write(tmp_path, result)
    assert (
        export.read(tmp_path, verify_views=True)["quantity_results"][owned.request.key]
        == owned.document()
    )


def test_reaction_quantity_requests_share_inputs_across_reactions_and_points(monkeypatch):
    channels = tuple(
        RequestedReaction(f"e + {gas} -> e + {gas}", "elastic") for gas in ("Ar", "He", "Ne", "Kr")
    )
    case = Case(
        "shared scientific inputs",
        ("Ar", "He", "Ne", "Kr"),
        supplies=("e",),
        reactions=channels,
        conditions=Conditions(collision_energy_eV=3, collision_energy_frame="com"),
        screening=Screening(layers=(), families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog()
    result = analyze(case, catalog)
    lookups = []
    original = EvidenceCatalog.state

    def state_lookup(self, state):
        lookups.append(state.id)
        return original(self, state)

    monkeypatch.setattr(EvidenceCatalog, "state", state_lookup)
    for channel in channels:
        endpoint = _ask(
            result, catalog, DataRequest(channel.candidate.id, "state_energy_difference_eV")
        )
        assert (endpoint["status"], endpoint["value"]) == ("available", 0)
        for energy in (3, 5):
            margin = _ask(
                result,
                catalog,
                DataRequest(
                    channel.candidate.id,
                    "collision_energy_margin_eV",
                    conditions={"collision_energy_eV": energy, "collision_energy_frame": "com"},
                ),
            )
            assert (margin["status"], margin["value"]) == ("available", energy)
        baseline = calculation_payloads(result.evaluation, channel.candidate.id)
        assert baseline["collision_energy_margin_eV"].value == 3
    # Preparing another reaction or another physical point must not re-read the
    # entire candidate catalog; point-dependent arithmetic remains independent.
    assert len(lookups) <= len(result.candidates.states)
    export.validate(export.document(result))


def _ask(result, catalog, request):
    return resolve(
        request,
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=Conditions.from_document(result.input["conditions"]),
    ).document()


def _state(name, **properties):
    candidate = parse_state_id(name)
    assert candidate is not None
    return StateRecord(
        candidate.id,
        candidate,
        properties=properties,
        existence="confirmed",
        tier="reviewed",
        status="reviewed",
        review_scope=("state_existence",),
    )


@pytest.mark.parametrize("cached", [False, True])
def test_caller_policy_mutation_cannot_change_cached_or_new_quantity_requests(tmp_path, cached):
    records = tuple(
        replace(
            _state(
                "Ar", mass_amu=Property(value, "amu", tier="reviewed", review_scope=("mass_amu",))
            ),
            record_id=name,
            candidate_scope="reference_only",
        )
        for name, value in (("first", 40), ("second", 41))
    )
    catalog = EvidenceCatalog(state_records=records)
    policies = {"mass_amu": QuantitySelection(record="first")}
    case = Case(
        "owned source policy",
        ("He",),
        screening=Screening(layers=(), families=()),
        data_selection=DataSelection(quantities=policies),
    )
    result = analyze(case, catalog)
    request = DataRequest("Ar@ground", "mass_amu")
    assert request.key not in result.quantity_results
    if cached:
        assert _ask(result, catalog, request)["value"] == 40

    policies["mass_amu"] = QuantitySelection(record="second")
    outcome = _ask(result, catalog, request)
    assert outcome["value"] == 40
    assert outcome["selection_policy"]["record"] == "first"
    assert result.evaluation.data_selection == case.data_selection
    assert result.input["data_selection"] == case.data_selection.document()
    assert "Ar@ground" not in result.candidates.states

    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][request.key] == outcome
    replayed = analyze(Case.from_document(saved["input"]), catalog)
    assert _ask(replayed, catalog, request) == outcome


def _ionization(layers):
    channel = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    case = Case(
        "quantity owner",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        conditions=Conditions(
            collision_energy_eV=17,
            collision_energy_frame="com",
            projectile_state="e",
            target_state="Ar@ground",
        ),
        screening=Screening(layers=layers, families=("electron",), processes=("ionization",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog(
        state_records=(
            _state(
                "Ar@ground",
                ionization_energy_eV=Property(
                    15,
                    "eV",
                    tier="reviewed",
                    definition="atomic",
                    related_state="Ar+@ground",
                    review_scope=("ionization_energy_eV",),
                ),
            ),
            _state("Ar+@ground"),
        )
    )
    return channel, analyze(case, catalog), catalog


def test_requested_endpoint_uses_same_physics_with_energy_proposition_off_or_on():
    outcomes = []
    for layers in ((), ("state", "energy")):
        channel, result, catalog = _ionization(layers)
        request = DataRequest(channel.candidate.id, "state_energy_difference_eV")
        outcome = _ask(result, catalog, request)
        outcomes.append(outcome)
        assert outcome["status"] == "available"
        assert outcome["value"] == 15
        assert result.quantity_results[request.key].document() == outcome
        owned = result.quantity_results[request.key]
        assert owned.payload is quantity_payload(
            result.evaluation, channel.candidate.id, "state_energy_difference_eV"
        )
        projected = owned.document()
        projected["value"] = -1
        assert owned.payload.value == 15
        assert ("energy" in result.evaluation.reaction_assessments[channel.candidate.id]) == bool(
            layers
        )
        assert outcome["selected_record_refs"]
    assert outcomes[0] == outcomes[1]


def test_equivalent_zero_kelvin_references_share_native_and_reaction_use(tmp_path):
    channel, initial, catalog = _ionization(("state", "energy"))
    neutral = next(record for record in catalog.state_records if record.candidate.charge == 0)
    implicit = replace(neutral, id="implicit", record_id="implicit")
    explicit = replace(
        neutral,
        id="explicit",
        record_id="explicit",
        properties={
            "ionization_energy_eV": replace(
                neutral.properties["ionization_energy_eV"],
                formation_reference=FormationReference(temperature_K=0),
            )
        },
    )
    others = tuple(record for record in catalog.state_records if record != neutral)
    for index, offers in enumerate(((implicit, explicit), (explicit, implicit))):
        catalog = EvidenceCatalog(state_records=(*others, *offers))
        result = analyze(Case.from_document(initial.input), catalog)
        native = _ask(
            result,
            catalog,
            DataRequest("Ar@ground", "ionization_energy_eV", related_state="Ar+@ground"),
        )
        endpoint = _ask(
            result, catalog, DataRequest(channel.candidate.id, "state_energy_difference_eV")
        )
        assert (native["status"], native["value"]) == ("available", 15)
        assert endpoint["value"] == native["value"]
        assert (
            result.evaluation.reaction_assessments[channel.candidate.id]["energy"].verdict == "pass"
        )
        saved = export.write(tmp_path / str(index), result)
        assert export.read(tmp_path / str(index), verify_views=True) == saved


def test_distinct_requested_collision_points_do_not_overwrite_saved_default_projection():
    channel, result, catalog = _ionization(())
    default = _ask(result, catalog, DataRequest(channel.candidate.id, "collision_energy_margin_eV"))
    other = _ask(
        result,
        catalog,
        DataRequest(
            channel.candidate.id,
            "collision_energy_margin_eV",
            conditions={"collision_energy_eV": 14},
        ),
    )
    assert (default["status"], default["value"]) == ("available", 2)
    assert (other["status"], other["value"]) == ("available", -1)
    assert default["request"]["conditions"]["collision_energy_eV"] == 17
    assert other["request"]["conditions"]["collision_energy_eV"] == 14
    projection = calculation_payloads(result.evaluation, channel.candidate.id)
    assert projection["collision_energy_margin_eV"].value == 2
    assert "energy" not in result.evaluation.reaction_assessments[channel.candidate.id]


@pytest.mark.parametrize("layers", [(), ("kinetics",)])
def test_caller_point_override_uses_original_evaluation_context_for_projections(tmp_path, layers):
    channel = RequestedReaction("e + Ar -> e + Ar", "elastic")
    dataset = normalized_dataset(
        {
            "id": "temperature_rate",
            "kind": "rate_coefficient",
            "form": "arrhenius",
            "parameters": {"A": 1e-15, "b": 1, "Ea": 0},
            "parameter_units": {"Ea": "eV"},
            "reference_temperature_K": 300,
            "unit": "m3/s",
            "reaction_order": 2,
            "observable": "reaction_rate",
            "independent_variable": "gas_temperature",
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 300,
                "maximum": 1000,
                "unit": "K",
            },
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
        }
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: (dataset,)})
    case = Case(
        "original point",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        conditions=Conditions(gas_temperature_K=300),
        screening=Screening(layers=layers, families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    result = analyze(case, catalog)
    original = quantity_payload(
        result.evaluation, channel.candidate.id, "rate_coefficient", default=None
    )
    claims = dict(result.evaluation.reaction_assessments[channel.candidate.id])
    outcome = resolve(
        DataRequest(channel.candidate.id, "rate_coefficient"),
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=Conditions(gas_temperature_K=600),
    ).document()
    # The declared law is k=A(T/300); the requested point therefore gives 2A.
    assert outcome["status"] == "available"
    assert outcome["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)
    assert outcome["request"]["conditions"] == {"gas_temperature_K": 600}
    assert result.evaluation.conditions == case.conditions
    assert (
        quantity_payload(result.evaluation, channel.candidate.id, "rate_coefficient", default=None)
        is original
    )
    assert result.evaluation.reaction_assessments[channel.candidate.id] == claims
    if original is not None:
        assert original.value == pytest.approx(1e-15, rel=1e-12, abs=0)
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    request_key = DataRequest(**outcome["request"]).key
    assert saved["quantity_results"][request_key]["value"] == outcome["value"]
    assert saved["input"]["conditions"]["gas_temperature_K"] == 300
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    assert ("kinetics" in row["assessments"]) == bool(layers)
    if layers:
        assert saved_quantities(saved, row["id"])["rate_coefficient"]["value"] == pytest.approx(
            1e-15, rel=1e-12, abs=0
        )
    else:
        assert "rate_coefficient" not in saved_quantities(saved, row["id"])


def test_alternate_source_policy_query_cannot_replace_a_completed_delivery_goal(tmp_path):
    channel = RequestedReaction("e + Ar -> e + Ar", "elastic")
    datasets = tuple(
        normalized_dataset(
            {
                "id": name,
                "kind": "rate_coefficient",
                "form": "constant",
                "unit": "m3/s",
                "observable": "reaction_rate",
                "parameters": {"value": value},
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
        for name, value in (("first", 1e-15), ("second", 2e-15))
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: datasets})
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["Ar"],
                    "supplies": ["e"],
                    "conditions": {"gas_temperature_K": 300},
                    "reactions": [{"equation": channel.equation, "process": channel.process}],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                    "screening": {
                        "layers": ["kinetics"],
                        "families": ["electron"],
                        "processes": ["elastic"],
                    },
                    "data_selection": {"quantities": {"rate_coefficient": {"record": "first"}}},
                },
                "requirements": {"reactions": ["rate_coefficient"]},
                "output": {"directory": "result"},
            }
        ),
        encoding="utf-8",
    )
    current = work.evaluate(Config.load(path), catalog)
    assert all(current.delivery.completion.values())
    request = next(
        request for request in current.goals.values() if request.target == channel.candidate.id
    )
    assert request.key in current.delivery.required_keys
    original = current.analysis.quantity_results[request.key].document()
    saved = export.document(current.analysis)
    delivery = deepcopy(current.analysis.delivery)
    alternate = DataSelection.from_document(
        {
            "quantities": {"rate_coefficient": {"record": "second"}},
        }
    )
    queried = resolve(
        request,
        candidates=current.analysis.candidates,
        evaluation=current.analysis.evaluation,
        catalog=catalog,
        conditions=current.analysis.evaluation.conditions,
        selection=alternate,
    ).document()
    assert (queried["status"], queried["value"]) == ("available", 2e-15)
    assert queried["selection_policy"]["record"] == "second"
    assert current.analysis.quantity_results[request.key].document() == original
    assert original["value"] == 1e-15
    assert current.analysis.delivery == delivery
    assert current.delivery.document() == delivery
    assert export.document(current.analysis) == saved


@pytest.mark.parametrize("layers", [(), ("kinetics",)])
@pytest.mark.parametrize("cached", [False, True])
def test_quantity_request_rejects_changed_evidence_before_reusing_saved_values(layers, cached):
    channel = RequestedReaction("e + Ar -> e + Ar", "elastic")

    def catalog(value):
        dataset = normalized_dataset(
            {
                "id": "rate",
                "kind": "rate_coefficient",
                "form": "constant",
                "unit": "m3/s",
                "observable": "reaction_rate",
                "parameters": {"value": value},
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
        return EvidenceCatalog(overlay_datasets={channel.candidate.id: (dataset,)})

    case = Case(
        "evidence snapshot",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        conditions=Conditions(gas_temperature_K=300),
        screening=Screening(layers=layers, families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    first, changed = catalog(1e-15), catalog(2e-15)
    same_content = replace(first)
    assert first.fingerprint == same_content.fingerprint
    assert first.fingerprint != changed.fingerprint
    result = analyze(case, first)
    request = DataRequest(channel.candidate.id, "rate_coefficient")
    if cached:
        assert _ask(result, first, request)["value"] == 1e-15
    original = export.document(result)
    with pytest.raises(ValueError, match="evidence catalog.*analyze again"):
        _ask(result, changed, request)
    with pytest.raises(ValueError, match="evidence catalog.*analyze again"):
        _ask(result, same_content, request)
    assert export.document(result) == original
    assert _ask(analyze(case, same_content), same_content, request)["value"] == 1e-15
    assert _ask(analyze(case, changed), changed, request)["value"] == 2e-15


def test_thermal_proposition_does_not_request_unrelated_gibbs_or_equilibrium_inputs():
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    case = Case(
        "thermal identity",
        ("Ar", "He"),
        reactions=(channel,),
        screening=Screening(
            layers=("thermochemistry",), families=("neutral",), processes=("elastic",)
        ),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog()
    result = analyze(case, catalog)
    assert not calculation_payloads(result.evaluation, channel.candidate.id)
    gibbs = _ask(result, catalog, DataRequest(channel.candidate.id, "delta_g_eV"))
    assert (gibbs["status"], gibbs["value"]) == ("available", 0)
    assert gibbs["requirements"] == []
    assert set(calculation_payloads(result.evaluation, channel.candidate.id)) == {"delta_g_eV"}
    equilibrium = _ask(
        result,
        catalog,
        DataRequest(
            channel.candidate.id,
            "equilibrium_constant_number_density",
        ),
    )
    assert (equilibrium["status"], equilibrium["value"]) == ("available", 1)


@pytest.mark.parametrize("temperature", [300, 600])
def test_equilibrium_only_request_saves_its_actual_gibbs_dependency(tmp_path, temperature):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    case = Case(
        "equilibrium dependency",
        ("Ar", "He"),
        reactions=(channel,),
        conditions=Conditions(gas_temperature_K=300),
        screening=Screening(layers=(), families=("neutral",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog()
    result = analyze(case, catalog)
    outcome = _ask(
        result,
        catalog,
        DataRequest(
            channel.candidate.id,
            "equilibrium_constant_number_density",
            conditions={"gas_temperature_K": temperature},
        ),
    )
    assert (outcome["status"], outcome["value"]) == ("available", 1)
    (dependency,) = outcome["dependency_requests"]
    assert dependency == {
        "target": channel.candidate.id,
        "quantity": "delta_g_eV",
        "conditions": {"gas_temperature_K": temperature},
    }
    key = DataRequest(**dependency).key
    assert result.quantity_results[key].document()["value"] == 0
    projected = calculation_payloads(result.evaluation, channel.candidate.id)
    assert set(projected) == (
        {"delta_g_eV", "equilibrium_constant_number_density"} if temperature == 300 else set()
    )
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][key]["value"] == 0
    assert len(saved["quantity_results"]) == 2
    outcome_key = DataRequest(**outcome["request"]).key
    missing_dependency = deepcopy(saved)
    missing_dependency["quantity_results"][outcome_key].pop("dependency_requests")
    with pytest.raises(ValueError, match="quantity calculation dependenc"):
        export.validate(missing_dependency)
    absent_point = deepcopy(saved)
    absent_point["quantity_results"][outcome_key]["dependency_requests"][0]["conditions"][
        "gas_temperature_K"
    ] = temperature + 1
    with pytest.raises(ValueError, match="quantity calculation"):
        export.validate(absent_point)


def test_unrepresentable_equilibrium_only_request_preserves_finite_gibbs_dependency(tmp_path):
    channel = RequestedReaction("F2 -> 2 F", "dissociation")
    model = Thermo(
        (3.5, 0, 0, 0, 0, 0, 0),
        (3.5, 0, 0, 0, 0, 0, 0),
        200,
        1000,
        6000,
        tier="reviewed",
        phase="gas",
        standard_pressure_Pa=100000,
        review_scope=("thermochemical_model",),
    )
    atom, dimer = _state("F@ground"), _state("F2@ground")
    extreme = (3.5, 0, 0, 0, 0, 1e10, 0)
    catalog = EvidenceCatalog(
        state_records=(
            replace(atom, thermo=replace(model, low=extreme, high=extreme)),
            replace(
                dimer, thermo=replace(model, low=(7, 0, 0, 0, 0, 0, 0), high=(7, 0, 0, 0, 0, 0, 0))
            ),
        )
    )
    case = Case(
        "equilibrium numerical limit",
        ("F2",),
        reactions=(channel,),
        conditions=Conditions(gas_temperature_K=300),
        screening=Screening(layers=(), families=("neutral",), processes=("dissociation",)),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    result = analyze(case, catalog)
    outcome = _ask(
        result,
        catalog,
        DataRequest(
            channel.candidate.id,
            "equilibrium_constant_number_density",
        ),
    )
    assert outcome["status"] == "unavailable"
    assert outcome["value"] is None
    assert outcome["requirements"][0]["quantity"].endswith("numerical_range")
    (dependency,) = outcome["dependency_requests"]
    gibbs = result.quantity_results[DataRequest(**dependency).key].document()
    assert gibbs["status"] == "available"
    assert gibbs["value"] > 0
    export.write(tmp_path, result)
    assert (
        export.read(tmp_path)["quantity_results"][DataRequest(**dependency).key]["value"]
        == gibbs["value"]
    )


def test_energy_margin_only_request_saves_endpoint_dependency_with_energy_proposition_off(tmp_path):
    channel, result, catalog = _ionization(())
    outcome = _ask(result, catalog, DataRequest(channel.candidate.id, "collision_energy_margin_eV"))
    assert (outcome["status"], outcome["value"]) == ("available", 2)
    (dependency,) = outcome["dependency_requests"]
    assert dependency == {
        "target": channel.candidate.id,
        "quantity": "state_energy_difference_eV",
        "definition": TOTAL_INTERNAL_STATE_DIFFERENCE,
    }
    key = DataRequest(**dependency).key
    assert result.quantity_results[key].document()["value"] == 15
    assert {
        item.request.key
        for item in result.quantity_results.values()
        if item.request.target == channel.candidate.id
    } == {
        key,
        DataRequest(**outcome["request"]).key,
    }
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][key]["value"] == 15
    row = next(row for row in saved["reactions"] if row["id"] == channel.candidate.id)
    assert "energy" not in row["assessments"]


def test_requested_formation_difference_uses_common_reference_without_thermal_stage():
    channel = RequestedReaction("H2 -> 2 H", "dissociation")
    case = Case(
        "formation difference",
        ("H2",),
        reactions=(channel,),
        screening=Screening(layers=(), families=("neutral",), processes=("dissociation",)),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    reference = FormationReference(0, "standard_elements", 100000)
    records = tuple(
        _state(
            name,
            enthalpy_formation_eV=Property(
                value,
                "eV",
                tier="reviewed",
                formation_reference=reference,
                review_scope=("enthalpy_formation_eV",),
            ),
        )
        for name, value in (("H2@ground", 0), ("H@ground", 2))
    )
    outcomes = []
    for declarations in (records, tuple(reversed(records))):
        catalog = EvidenceCatalog(state_records=declarations)
        result = analyze(case, catalog)
        outcome = _ask(result, catalog, DataRequest(channel.candidate.id, "delta_h_eV"))
        outcomes.append(outcome)
        assert (outcome["status"], outcome["value"]) == ("available", 4)
        assert outcome["conditions"]["delta_h_reference_temperature_K"] == 0
        assert len(outcome["selected_record_refs"]) == 2
        assert set(calculation_payloads(result.evaluation, channel.candidate.id)) == {"delta_h_eV"}
    assert outcomes[0] == outcomes[1]


def test_native_curve_conflict_retains_sources_without_coefficient_conversion_work():
    channel = RequestedReaction("e + Ar -> e + Ar", "elastic")
    case = Case(
        "native conflict",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        screening=Screening(layers=(), families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    curves = tuple(
        normalized_dataset(
            {
                "id": name,
                "kind": "cross_section",
                "form": "constant",
                "unit": "m2",
                "observable": "momentum_transfer",
                "independent_variable": "electron_energy",
                "parameters": {"value": value},
                "status": "reviewed",
                "validity": {
                    "quantity": "electron_energy",
                    "minimum": 0,
                    "maximum": 100,
                    "unit": "eV",
                },
                "review_scope": ["cross_section"],
            }
        )
        for name, value in (("first", 1e-20), ("other", 2e-20))
    )
    catalog = EvidenceCatalog(overlay_datasets={channel.candidate.id: curves})
    result = analyze(case, catalog)
    outcome = _ask(
        result,
        catalog,
        DataRequest(
            channel.candidate.id,
            "cross_section",
            definition="momentum_transfer",
        ),
    )
    assert outcome["status"] == "conflict"
    assert outcome["record_refs"] == ["first", "other"]
    assert outcome["selected_record_refs"] == []
    assert {item["responsibility"] for item in outcome["requirements"]} == {"source_review"}
    assert not any(
        item["responsibility"] in {"external_models", "transforms"}
        for item in outcome["requirements"]
    )


@pytest.mark.parametrize(
    "quantity", ["state_energy_difference_eV", "delta_g_eV", "rate_coefficient"]
)
def test_quantity_request_preserves_equation_refutation_with_optional_claims_off(quantity):
    channel = RequestedReaction("e + Ar -> e + He", "elastic")
    case = Case(
        "unbalanced quantity",
        ("Ar",),
        supplies=("e",),
        reactions=(channel,),
        screening=Screening(layers=(), families=("electron",), processes=("elastic",)),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    catalog = EvidenceCatalog()
    result = analyze(case, catalog)
    outcome = _ask(result, catalog, DataRequest(channel.candidate.id, quantity))
    assert outcome["status"] == "not_applicable"
    assert outcome.get("value") is None
    assert outcome["requirements"] == []
    assert set(result.evaluation.reaction_assessments[channel.candidate.id]) == {
        "conservation",
        "consistency",
    }


def test_foreign_conflicting_quantity_keeps_selection_work_and_both_originals():
    state = _state("He@ground").candidate
    records = tuple(
        StateRecord(
            state.id,
            state,
            record_id=name,
            candidate_scope="reference_only",
            properties={
                "ionization_energy_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="atomic",
                    related_state="He+@ground",
                    review_scope=("ionization_energy_eV",),
                )
            },
        )
        for name, value in (("first", 24), ("other", 26))
    )
    catalog = EvidenceCatalog(state_records=records)
    case = Case("foreign quantity", ("Ar",), screening=Screening(layers=(), families=()))
    result = analyze(case, catalog)
    request = DataRequest("He@ground", "ionization_energy_eV", related_state="He+@ground")
    outcome = _ask(result, catalog, request)
    assert outcome["status"] == "conflict"
    assert {item["responsibility"] for item in outcome["requirements"]} == {"source_selection"}
    assert set(outcome["record_refs"]) == {
        calculation_record_reference(record) for record in records
    }
    assert outcome["selected_record_refs"] == []
    assert {
        calculation_record_reference(record): record
        for record in result.evaluation.referenced_state_records[state.id]
    } == {calculation_record_reference(record): record for record in records}
    assert state.id not in result.candidates.states
    assert result.metadata["supply_state_ids"] == ["Ar@ground"]


@pytest.mark.parametrize("source_kind", ["state_dependency", "direct_reaction"])
def test_unreviewed_endpoint_source_is_retained_without_a_selected_calculation(source_kind):
    channel, previous, qualified_catalog = _ionization(())
    records = tuple(qualified_catalog.state_records)
    neutral = next(record for record in records if "ionization_energy_eV" in record.properties)
    if source_kind == "state_dependency":
        source = replace(
            neutral,
            properties={
                "ionization_energy_eV": replace(
                    neutral.properties["ionization_energy_eV"],
                    tier="imported",
                )
            },
        )
        catalog = EvidenceCatalog(
            state_records=tuple(
                source if record.candidate.id == neutral.candidate.id else record
                for record in records
            )
        )
    else:
        source = ReactionRecord(
            "unreviewed direct endpoint",
            channel.candidate.equation_key,
            channel.candidate.family,
            channel.process,
            tuple(previous.candidates.states.values()),
            energy_properties={
                "delta_e_eV": Property(
                    15,
                    "eV",
                    definition="products_minus_reactants",
                    tier="imported",
                    review_scope=("delta_e_eV",),
                )
            },
            channel_scope="energy_relation",
            candidate_scope="reference_only",
        )
        catalog = EvidenceCatalog(
            state_records=tuple(replace(record, properties={}) for record in records),
            reaction_records=(source,),
        )
    result = analyze(Case.from_document(previous.input), catalog)
    outcome = _ask(result, catalog, DataRequest(channel.candidate.id, "state_energy_difference_eV"))
    assert outcome["status"] != "available"
    assert outcome["selected_record_refs"] == []
    assert calculation_record_reference(source) in outcome["record_refs"]
    assert any(work["responsibility"] == "source_review" for work in outcome["requirements"])


@pytest.mark.parametrize("present", [False, True])
def test_missing_and_unreviewed_point_quantity_have_distinct_next_work(present):
    record = _state(
        "Ar@ground",
        **({"mass_amu": Property(40, "amu", review_scope=("mass_amu",))} if present else {}),
    )
    catalog = EvidenceCatalog(state_records=(record,))
    case = Case("point work", ("Ar",), screening=Screening(layers=(), families=()))
    result = analyze(case, catalog)
    request = DataRequest("Ar@ground", "mass_amu")
    outcome = _ask(result, catalog, request)
    assert outcome["status"] == "unavailable"
    assert {item["responsibility"] for item in outcome["requirements"]} == {
        "source_review" if present else "source_information"
    }
    assert bool(outcome["record_refs"]) == present
    if present:
        qualified = replace(
            record,
            properties={
                "mass_amu": Property(40, "amu", tier="reviewed", review_scope=("mass_amu",))
            },
        )
        other = EvidenceCatalog(state_records=(qualified,))
        usable = _ask(analyze(case, other), other, request)
        assert (usable["status"], usable["value"]) == ("available", 40)


def test_baseline_index_keeps_explicit_scopes_and_other_points_in_the_full_map():
    conditions = Conditions(gas_temperature_K=300)
    baseline = bound_request(DataRequest("reaction", "rate_coefficient"), conditions)
    requests = (
        baseline,
        replace(baseline, conditions={"gas_temperature_K": 600}),
        replace(baseline, definition="state_resolved"),
        replace(baseline, related_state="Ar@ground"),
        replace(baseline, reference={"temperature_K": 300}),
    )
    full = {
        request.key: QuantityResult(request, {"status": "available", "value": index}).document()
        for index, request in enumerate(requests)
    }
    indexed = baseline_quantity_index(full, conditions.document())
    assert set(indexed) == {"reaction"}
    assert set(indexed["reaction"]) == {"rate_coefficient"}
    assert indexed["reaction"]["rate_coefficient"] is full[baseline.key]
    assert indexed["reaction"]["rate_coefficient"]["value"] == 0
    assert len(full) == 5
