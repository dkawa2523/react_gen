"""Energy exchange is a separate physical quantity from reaction-event counts."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from reactgen import delivery, export, quantities, yamlio
from reactgen.case import (
    TWO_MAXWELLIANS_COMMON_BULK_VELOCITY,
    Case,
    Conditions,
    Limits,
    RequestedReaction,
    Screening,
)
from reactgen.case_input import analysis_configuration
from reactgen.cli import main
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.numeric import (
    INTERNAL_ENERGY_TRANSFER,
    TARGET_ENERGY_TRANSFER,
)
from reactgen.pipeline import analyze
from reactgen.records import (
    FormationReference,
    Property,
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    normalized_dataset,
)
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.units import JOULE_PER_EV
from reactgen_workflow.config import Config
from reactgen_workflow.runner import run


def _dataset(
    *,
    name="energy",
    value=2e-9,
    kind="energy_transfer_coefficient",
    definition=INTERNAL_ENERGY_TRANSFER,
    axis="gas_temperature",
    scope=None,
    **changes,
):
    data = {
        "id": name,
        "kind": kind,
        "form": "constant",
        "parameters": {"value": value},
        "unit": "eV*cm3/s" if kind == "energy_transfer_coefficient" else "cm3/s",
        "observable": definition if kind == "energy_transfer_coefficient" else "reaction_rate",
        "status": "reviewed",
        "review_scope": [kind],
        "reaction_order": 2,
        "validity": {
            "quantity": axis,
            "minimum": 0,
            "maximum": 1000,
            "unit": "eV" if axis == "collision_energy" else "K",
            "unresolved_conditions": scope or {},
        },
    }
    data.update(changes)
    return normalized_dataset(data)


def _analysis(
    channel,
    datasets,
    *,
    conditions=None,
    endpoint=None,
    state_records=(),
    policy=None,
    layers=("rate_coefficient",),
):
    case = Case(
        "energy exchange",
        ("Ar", "He"),
        reactions=(channel,),
        supplies=tuple(state.id for state in channel.states if state.state.kind != "ground"),
        conditions=conditions or Conditions(gas_temperature_K=300),
        screening=Screening(families=("neutral",), processes=(channel.process,), layers=layers),
        data_selection=DataSelection(quantities={"energy_transfer_coefficient": policy})
        if policy
        else DataSelection(),
        limits=Limits(max_depth=1, max_atoms=4),
    )
    catalog = EvidenceCatalog(
        overlay_datasets={channel.candidate.id: tuple(datasets)},
        reaction_records=(endpoint,) if endpoint is not None else (),
        state_records=state_records,
    )
    return case, catalog, analyze(case, catalog)


def _request(channel, result, definition):
    return result.query(
        DataRequest(channel.candidate.id, "energy_transfer_coefficient", definition=definition)
    ).document()


def _endpoint(channel, value=-0.2, *, reference=True, definition=TOTAL_INTERNAL_STATE_DIFFERENCE):
    # This fixture declares the full internal change for the binary event.
    # A products-minus-reactants 0 K origin is a separate, weaker quantity.
    return ReactionRecord(
        "complete endpoint",
        channel.candidate.equation_key,
        channel.candidate.family,
        channel.process,
        channel.states,
        energy_properties={
            "delta_e_eV": Property(
                value,
                "eV",
                tier="reviewed",
                status="reviewed",
                definition=definition,
                review_scope=("delta_e_eV",),
                formation_reference=FormationReference(temperature_K=0, basis="standard_elements")
                if reference
                else None,
            )
        },
        candidate_scope="reference_only",
    )


@pytest.mark.parametrize("cached_rate", [False, True])
def test_derived_transfer_reuses_canonical_dependency_results(monkeypatch, cached_rate):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9)],
        endpoint=_endpoint(channel),
        layers=(),
    )
    if cached_rate:
        result.query(DataRequest(channel.candidate.id, "rate_coefficient"))
    held = dict(result.quantity_results)
    calls = []
    assess = quantities._assess

    def counted(request, **kwargs):
        calls.append(request.quantity)
        return assess(request, **kwargs)

    monkeypatch.setattr(quantities, "_assess", counted)
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(0.2 * 3e-15, rel=1e-12, abs=0)
    assert calls.count("rate_coefficient") == (0 if cached_rate else 1)
    endpoint_cached = any(
        item.request.quantity == "state_energy_difference_eV"
        and item.request.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
        for item in held.values()
    )
    assert calls.count("state_energy_difference_eV") == (0 if endpoint_cached else 1)
    assert all(result.quantity_results[key] is item for key, item in held.items())


def test_export_derived_transfer_cites_its_rate_and_endpoint_without_delivering_separate_goals(
    tmp_path, monkeypatch
):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    table = tmp_path / "rates.csv"
    table.write_text("200,2e-9\n400,4e-9\n", encoding="utf-8")
    rate = normalized_dataset(
        {
            "id": "selected rate",
            "kind": "rate_coefficient",
            "form": "table",
            "asset": {"path": table.name},
            "independent_variable": "gas_temperature",
            "parameter_units": {"x": "K"},
            "validity": {
                "quantity": "gas_temperature",
                "minimum": 200,
                "maximum": 400,
                "unit": "K",
            },
            "unit": "cm3/s",
            "observable": "reaction_rate",
            "reaction_order": 2,
            "status": "reviewed",
            "review_scope": ["rate_coefficient"],
        },
        base=tmp_path,
    )
    case, catalog, _ = _analysis(
        channel,
        [rate],
        endpoint=_endpoint(channel),
        layers=("state", "energy"),
    )
    monkeypatch.setattr(EvidenceCatalog, "load_paths", lambda *args: catalog)
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            analysis_configuration(case)
            | {
                "output": {"directory": "run"},
                "delivery": {
                    "quantities": {
                        "targets": {
                            "exchange": {
                                "target": channel.candidate.id,
                                "quantity": "energy_transfer_coefficient",
                                "definition": INTERNAL_ENERGY_TRANSFER,
                            }
                        }
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    table.unlink()
    dest = tmp_path / "package"
    delivery.write_delivery(result.directory, dest)
    (value,) = delivery.read_delivery(dest)["quantities"].values()
    assert value["value"] == pytest.approx(0.2 * 3e-15, rel=1e-12, abs=0)
    assert value["sources"]["selected rate"]["kind"] == "rate_coefficient"
    assert any(
        source.get("quantities", {}).get("delta_e_eV") for source in value["sources"].values()
    )
    assert not (dest / "assets").exists()


@pytest.mark.parametrize(
    ("gap", "rate", "status"),
    [(0, 3e-9, "not_applicable"), (-0.2, 0, "available"), (-1e-310, 1e-10, "unavailable")],
)
def test_internal_transfer_zero_limits_and_numerical_underflow(tmp_path, gap, rate, status):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=rate)],
        endpoint=_endpoint(channel, gap),
        layers=(),
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == status
    if status == "available":
        assert transfer["value"] == 0
    elif status == "unavailable":
        assert transfer["value"] is None
        assert any(
            item["quantity"] == "numerical_evaluation_range" for item in transfer["requirements"]
        )
    else:
        assert "decrease" in transfer["reason"]
        assert transfer.get("value") is None
        endpoint = result.query(
            DataRequest(
                channel.candidate.id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            )
        )
        assert endpoint.status == "available"
        assert endpoint.document()["value"] == 0
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


def test_equal_energy_mixed_level_transfer_has_a_zero_limit_without_declared_direction(tmp_path):
    channel = RequestedReaction(
        "N2@v=1,J=1;kind=rovibronic + Ar -> N2@v=0,J=0;kind=rotational + Ar", "level_transfer"
    )
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9)],
        endpoint=_endpoint(channel, 0),
        layers=(),
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == 0
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize(
    "layers", [(), ("state", "energy", "rate_coefficient"), ("rate_coefficient", "state", "energy")]
)
def test_transfer_direction_uses_query_policy_without_mutating_baseline_claim(tmp_path, layers):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    zero = replace(_endpoint(channel, 0), id="zero endpoint")
    releasing = replace(_endpoint(channel, -0.2), id="releasing endpoint")
    argon = next(state for state in channel.states if state.id == "Ar@ground")
    mass = StateRecord(
        "argon mass",
        argon,
        properties={
            "mass_amu": Property(
                39.948, "amu", tier="reviewed", status="reviewed", review_scope=("mass_amu",)
            )
        },
    )
    case, catalog, _ = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9)],
        endpoint=zero,
        state_records=(mass,),
        layers=layers,
    )
    catalog = EvidenceCatalog.combine((catalog, EvidenceCatalog(reaction_records=(releasing,))))
    baseline_policy = DataSelection(
        quantities={"state_energy_difference_eV": QuantitySelection(record=zero.id)}
    )
    alternate_policy = DataSelection(
        quantities={"state_energy_difference_eV": QuantitySelection(record=releasing.id)}
    )
    case = replace(case, data_selection=baseline_policy)
    analysis = analyze(case, catalog)
    baseline = analysis.evaluation.reaction_assessments[channel.candidate.id]["consistency"]
    assert baseline.verdict == "fail"
    retained = dict(analysis.quantity_results)
    request = DataRequest(
        channel.candidate.id, "energy_transfer_coefficient", definition=INTERNAL_ENERGY_TRANSFER
    )
    alternate = analysis.query(request, alternate_policy)
    assert alternate.status == "available"
    assert alternate.document()["value"] == pytest.approx(0.2 * 3e-15, rel=1e-12, abs=0)
    assert dict(analysis.quantity_results) == retained
    assert analysis.evaluation.reaction_assessments[channel.candidate.id]["consistency"] is baseline
    assert analysis.query(request).status == "not_applicable"
    assert analysis.query(DataRequest("Ar", "mass_amu")).status == "available"
    saved = export.write(tmp_path / "saved", analysis)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


def test_direct_transfer_does_not_supply_a_reaction_rate_and_survives_roundtrip(tmp_path):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case, catalog, result = _analysis(channel, [_dataset()])
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)
    assert transfer["unit"] == "eV*m3/s"
    assert (
        result.evaluation.reaction_assessments[channel.candidate.id]["rate_coefficient"].verdict
        != "pass"
    )
    export.write(tmp_path / "out", result)
    saved = export.read(tmp_path / "out", verify_views=True)
    assert transfer in saved["quantity_results"].values()


def test_directional_elastic_transfer_uses_matching_beam_roles_and_frame(tmp_path):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    scope = {
        "energy_frame": "lab",
        "projectile_state": "Ar@ground",
        "target_state": "He@ground",
        "target_at_rest": True,
    }
    data = _dataset(definition=TARGET_ENERGY_TRANSFER, axis="collision_energy", scope=scope)
    conditions = Conditions(
        collision_energy_eV=10,
        collision_energy_frame="lab",
        projectile_state="Ar",
        target_state="He",
        target_at_rest=True,
    )
    case, catalog, result = _analysis(channel, [data], conditions=conditions)
    transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)
    reversed_conditions = replace(conditions, projectile_state="He", target_state="Ar")
    case, catalog, result = _analysis(channel, [data], conditions=reversed_conditions)
    assert _request(channel, result, TARGET_ENERGY_TRANSFER)["status"] != "available"
    thermal_data = _dataset(
        definition=TARGET_ENERGY_TRANSFER, axis="projectile_temperature", scope=_thermal_scope()
    )
    for record, point in ((data, _thermal_conditions()), (thermal_data, conditions)):
        _, _, result = _analysis(channel, [record], conditions=point)
        opposite = _request(channel, result, TARGET_ENERGY_TRANSFER)
        assert opposite["status"] == "out_of_range"
        assert not any(item["responsibility"] == "user_inputs" for item in opposite["requirements"])


@pytest.mark.parametrize(
    "change", ["missing_roles", "thermal", "negative", "bad_unit", "unreviewed"]
)
def test_elastic_transfer_requires_its_own_qualified_directional_quantity(change):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    scope = {
        "energy_frame": "lab",
        "projectile_state": "Ar@ground",
        "target_state": "He@ground",
        "target_at_rest": True,
    }
    data = _dataset(definition=TARGET_ENERGY_TRANSFER, axis="collision_energy", scope=scope)
    if change == "missing_roles":
        data = replace(
            data, validity=replace(data.validity, unresolved_conditions={"energy_frame": "lab"})
        )
    elif change == "thermal":
        data = _dataset(definition=TARGET_ENERGY_TRANSFER)
    elif change == "negative":
        data = replace(data, parameters={"value": -1})
    elif change == "bad_unit":
        data = replace(data, unit="cm3/s")
    else:
        data = replace(data, status="imported", tier="imported")
    case, catalog, result = _analysis(
        channel,
        [data],
        conditions=Conditions(
            collision_energy_eV=10,
            collision_energy_frame="lab",
            projectile_state="Ar",
            target_state="He",
            target_at_rest=True,
        ),
    )
    assert _request(channel, result, TARGET_ENERGY_TRANSFER)["status"] != "available"


@pytest.mark.parametrize(
    ("process", "level", "final"),
    [
        ("v_t_relaxation", "v1=1", "ground"),
        ("r_t_relaxation", "v=0,J=2;kind=rotational", "v=0,J=0;kind=rotational"),
        ("level_transfer", "v1=1", "ground"),
        ("quenching", "v1=1", "ground"),
        ("level_transfer", "v=0,J=2;kind=rotational", "v=0,J=0;kind=rotational"),
        ("quenching", "v=0,J=2;kind=rotational", "v=0,J=0;kind=rotational"),
    ],
)
def test_relaxation_derives_transfer_from_complete_endpoint_and_direct_binary_rate(
    tmp_path, process, level, final
):
    channel = RequestedReaction(f"N2@{level} + Ar -> N2@{final} + Ar", process)
    rate = _dataset(kind="rate_coefficient", value=3e-9)
    case, catalog, result = _analysis(channel, [rate], endpoint=_endpoint(channel))
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available", transfer
    assert transfer["value"] == pytest.approx(0.2 * 3e-15, rel=1e-12, abs=0)
    assert {request["quantity"] for request in transfer["dependency_requests"]} == {
        "state_energy_difference_eV",
        "rate_coefficient",
    }
    export.write(tmp_path / "out", result)
    saved = export.read(tmp_path / "out", verify_views=True)
    assert transfer in saved["quantity_results"].values()
    changed = deepcopy(saved)
    row = next(
        item
        for item in changed["quantity_results"].values()
        if item["quantity"] == "energy_transfer_coefficient"
    )
    row["value"] *= 2
    with pytest.raises(ValueError, match="energy-transfer"):
        validate_result(changed)


@pytest.mark.parametrize(
    "change", ["missing_endpoint", "missing_rate", "reference_only", "no_model", "upward"]
)
def test_relaxation_does_not_fill_missing_or_incompatible_energy_inputs(change):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    endpoint = (
        None
        if change == "missing_endpoint"
        else _endpoint(
            channel,
            0.2 if change == "upward" else -0.2,
            definition="products_minus_reactants"
            if change == "reference_only"
            else TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    )
    datasets = [] if change == "missing_rate" else [_dataset(kind="rate_coefficient")]
    case, catalog, result = _analysis(channel, datasets, endpoint=endpoint)
    definition = None if change == "no_model" else INTERNAL_ENERGY_TRANSFER
    transfer = _request(channel, result, definition)
    assert transfer["status"] != "available"
    assert transfer.get("value") is None


def test_mode_only_gap_does_not_supply_the_complete_internal_event_energy():
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    excited = next(state for state in channel.states if state.state.manifold == "vibrational")
    mode = StateRecord(
        "mode",
        excited,
        properties={
            "excitation_energy_eV": Property(
                0.2,
                "eV",
                tier="reviewed",
                status="reviewed",
                definition="harmonic_fundamental",
                related_state="N2@ground",
                review_scope=("excitation_energy_eV",),
            )
        },
    )
    case, catalog, result = _analysis(
        channel, [_dataset(kind="rate_coefficient")], state_records=(mode,)
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] != "available"
    assert any(
        item["quantity"] == "state_energy_difference_eV"
        and item.get("definition") == TOTAL_INTERNAL_STATE_DIFFERENCE
        for item in transfer["dependency_requests"]
    )
    endpoint = result.query(
        DataRequest(channel.candidate.id, "state_energy_difference_eV")
    ).document()
    assert endpoint["status"] == "available"
    assert endpoint["value"] == -0.2


def test_complete_event_difference_needs_no_absolute_formation_reference(tmp_path):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9)],
        endpoint=_endpoint(channel, reference=False),
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(6e-16, rel=1e-12, abs=0)
    assert result.query(DataRequest(channel.candidate.id, "state_energy_difference_eV")).status != (
        "available"
    )
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize("excluded_source", [False, True])
def test_complete_level_route_uses_every_contributing_source_for_transfer_policy(
    tmp_path, excluded_source
):
    channel = RequestedReaction(
        "N2@v=2,J=1 + Ar -> N2@v=1,J=1 + Ar",
        "level_transfer",
    )
    levels = [state for state in channel.states if state.state.kind != "ground"]
    records = []
    for index, upper in enumerate(sorted(levels, key=lambda state: state.state.label)):
        records.append(
            StateRecord(
                "complete-level:" + upper.id,
                upper,
                properties={
                    "excitation_energy_eV": Property(
                        (index + 1) / 2,
                        "eV",
                        definition="level_energy_above_ground",
                        related_state="N2@v=0,J=0;kind=ground",
                        tier="reviewed",
                        review_scope=("excitation_energy_eV",),
                        method="calculated" if excluded_source and index else "measured",
                    )
                },
            )
        )
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9, method="measured")],
        state_records=tuple(records),
        policy=QuantitySelection(mode="only", methods=("measured",)),
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == ("unavailable" if excluded_source else "available")
    if not excluded_source:
        assert transfer["value"] == pytest.approx(1.5e-15, rel=1e-12, abs=0)
        assert {calculation_record_reference(record) for record in records} <= set(
            transfer["selected_record_refs"]
        )
    saved = export.write(tmp_path / "saved", result)
    assert export.read(tmp_path / "saved", verify_views=True) == saved


@pytest.mark.parametrize("process", ["v_t_relaxation", "level_transfer"])
def test_total_internal_transfer_does_not_require_a_pure_vibrational_axis(tmp_path, process):
    channel = RequestedReaction(
        "N2@v=1,J=1;kind=rovibronic + Ar -> N2@v=0,J=0;kind=rotational + Ar", process
    )
    case, catalog, result = _analysis(
        channel,
        [_dataset(kind="rate_coefficient", value=3e-9)],
        endpoint=_endpoint(channel),
        layers=("state", "energy", "rate_coefficient"),
    )
    # Both v and J change. This is not proved as a pure V-T event, but the
    # complete same-particle internal gap still determines total translation
    # under the separately requested isolated nonradiative event model.
    assert result.evaluation.reaction_assessments[channel.candidate.id]["consistency"].verdict == (
        "unknown" if process == "v_t_relaxation" else "pass"
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(0.2 * 3e-15, rel=1e-12, abs=0)
    export.write(tmp_path / "out", result)
    saved = export.read(tmp_path / "out", verify_views=True)
    assert transfer in saved["quantity_results"].values()


def test_total_internal_transfer_requires_the_same_particles_and_internal_roles():
    channel = RequestedReaction("N2 + Ar -> N + NAr", "level_transfer")
    case, catalog, result = _analysis(
        channel, [_dataset(kind="rate_coefficient")], endpoint=_endpoint(channel)
    )
    assert (
        result.evaluation.reaction_assessments[channel.candidate.id]["conservation"].verdict
        == "pass"
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] != "available"
    assert transfer.get("value") is None


@pytest.mark.parametrize("form", ["constant", "arrhenius", "table"])
def test_signed_internal_transfer_models_keep_energy_dimensions_and_roundtrip(tmp_path, form):
    channel = RequestedReaction(
        "N2@v=0,J=1;kind=rotational + Ar -> N2@v=0,J=2;kind=rotational + Ar", "level_transfer"
    )
    changes = {}
    if form == "arrhenius":
        changes = {
            "form": form,
            "parameters": {"A": -2e-9, "b": 1, "Ea": 0},
            "parameter_units": {"A": "eV*cm3/s", "Ea": "eV"},
            "reference_temperature_K": 300,
            "independent_variable": "gas_temperature",
        }
    elif form == "table":
        table = tmp_path / "transfer.csv"
        table.write_text(
            "temperature_K,energy_transfer_eV_cm3_s\n200,-1e-9\n400,-3e-9\n", encoding="utf-8"
        )
        changes = {
            "form": form,
            "parameters": {},
            "asset": {"path": str(table)},
            "independent_variable": "gas_temperature",
            "parameter_units": {"x": "K"},
        }
    case, catalog, result = _analysis(channel, [_dataset(value=-2e-9, **changes)])
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available", transfer
    assert transfer["value"] == pytest.approx(-2e-15, rel=1e-12, abs=0)
    assert transfer["unit"] == "eV*m3/s"
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


@pytest.mark.parametrize("definition", [None, INTERNAL_ENERGY_TRANSFER])
def test_direct_quantity_is_independent_of_unreviewed_other_definitions(definition):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    unrelated = _dataset(
        name="auxiliary",
        definition=TARGET_ENERGY_TRANSFER,
        value=9e-9,
        status="imported",
        tier="imported",
    )
    for datasets in ([_dataset()], [_dataset(), unrelated], [unrelated, _dataset()]):
        case, catalog, result = _analysis(channel, datasets)
        transfer = _request(channel, result, definition)
        assert transfer["status"] == "available"
        assert transfer["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)


def test_direct_conflict_is_not_replaced_by_a_derived_energy_transfer():
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    case, catalog, result = _analysis(
        channel,
        [
            _dataset(),
            _dataset(name="conflicting", value=9e-9),
            _dataset(name="rate", kind="rate_coefficient"),
        ],
        endpoint=_endpoint(channel),
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "conflict"
    assert transfer["value"] is None


@pytest.mark.parametrize("process", ["v_t_relaxation", "level_transfer", "quenching"])
def test_relaxation_direction_does_not_depend_on_the_source_process_name(process):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", process)
    case, catalog, result = _analysis(channel, [_dataset(value=-2e-9)])
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] != "available"
    assert transfer.get("value") is None


def _thermal_scope():
    return {
        "projectile_state": "Ar@ground",
        "target_state": "He@ground",
        "target_temperature_K": 300,
        "distribution_model": TWO_MAXWELLIANS_COMMON_BULK_VELOCITY,
    }


def _thermal_conditions(**changes):
    values = {
        "projectile_state": "Ar",
        "target_state": "He",
        "projectile_temperature_K": 600,
        "target_temperature_K": 300,
        "distribution_model": TWO_MAXWELLIANS_COMMON_BULK_VELOCITY,
    }
    values.update(changes)
    return Conditions.from_document(values)


def test_thermal_collision_input_reports_scope_without_losing_intrinsic_energy(tmp_path, capsys):
    registry = Path(__file__).resolve().parents[1] / "registry"
    thermal = {"distribution_model": "two_maxwellian"}
    config = {
        "case": {"gases": ["Ar"], "supplies": ["e"]},
        "exploration": {
            "families": ["electron"],
            "processes": ["ionization"],
            "limits": {"max_depth": 1, "max_atoms": 1},
        },
        "data": {"initial": [str(registry)]},
        "assessments": {"append": [{"layer": "collision", "thermal": thermal}]},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    assert main(["check", "--config", str(path)]) == 2
    error = capsys.readouterr().err
    assert "assessments.append[0].thermal.distribution_model" in error
    assert TWO_MAXWELLIANS_COMMON_BULK_VELOCITY in error

    thermal["distribution_model"] = TWO_MAXWELLIANS_COMMON_BULK_VELOCITY
    path.write_text(yamlio.dump(config), encoding="utf-8")
    out = tmp_path / "result"
    assert main(["analyze", "--input", str(path), "--out", str(out)]) in (0, 1)
    saved = export.read(out, verify_views=True)
    ordinary_ion = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization").candidate.id
    reaction = next(row for row in saved["reactions"] if row["id"] == ordinary_ion)
    intrinsic = reaction["assessments"]["energy"]
    assert intrinsic["verdict"] == "pass"
    assert intrinsic["energy_constraint"]["endpoint_lower_eV"] == pytest.approx(15.7596119)
    conditional = reaction["assessments"]["collision"]
    assert conditional["verdict"] == "not_applicable"
    assert not conditional.get("requirements")
    (margin,) = (
        row
        for row in saved["quantity_results"].values()
        if row["request"]["target"] == ordinary_ion
        and row["request"]["quantity"] == "collision_energy_margin_eV"
    )
    assert margin["request"]["conditions"] == thermal
    assert margin["status"] == "not_applicable"
    assert not margin["requirements"]
    assert "distribution" in margin["reason"]


@pytest.mark.parametrize(
    ("temperature", "value", "available"),
    [
        (600, 2e-9, True),
        (100, -2e-9, True),
        (300, 0, True),
        (600, -2e-9, False),
        (100, 2e-9, False),
        (300, 2e-9, False),
    ],
)
def test_two_thermal_populations_keep_signed_direction_and_equal_temperature_limit(
    tmp_path, temperature, value, available
):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    source = _dataset(
        value=value,
        definition=TARGET_ENERGY_TRANSFER,
        axis="projectile_temperature",
        scope=_thermal_scope(),
    )
    case, catalog, result = _analysis(
        channel, [source], conditions=_thermal_conditions(projectile_temperature_K=temperature)
    )
    transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
    assert (transfer["status"] == "available") == available
    if available:
        assert transfer["value"] == pytest.approx(value * 1e-6, rel=1e-12, abs=0)
        assert (
            transfer["request"]["conditions"]["distribution_model"]
            == TWO_MAXWELLIANS_COMMON_BULK_VELOCITY
        )
        assert transfer["request"]["conditions"]["projectile_temperature_K"] == temperature
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


@pytest.mark.parametrize(
    ("change", "responsibility"),
    [
        ("missing_primary", "user_inputs"),
        ("missing_secondary", "user_inputs"),
        ("missing_input_model", "user_inputs"),
        ("missing_source_model", "source_information"),
        ("unknown_source_model", "external_models"),
        ("missing_source_secondary", "source_information"),
    ],
)
def test_thermal_transfer_separates_missing_input_source_and_unsupported_models(
    change, responsibility
):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    scope = _thermal_scope()
    input_changes = {}
    if change == "missing_primary":
        input_changes = {"projectile_temperature_K": None, "gas_temperature_K": 600}
    elif change == "missing_secondary":
        input_changes = {"target_temperature_K": None}
    elif change == "missing_input_model":
        input_changes = {"distribution_model": None}
    elif change == "missing_source_secondary":
        del scope["target_temperature_K"]
    else:
        scope["distribution_model"] = (
            None if change == "missing_source_model" else "drifting_populations"
        )
    source = _dataset(definition=TARGET_ENERGY_TRANSFER, axis="projectile_temperature", scope=scope)
    case, catalog, result = _analysis(
        channel, [source], conditions=_thermal_conditions(**input_changes)
    )
    transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
    assert transfer["status"] != "available"
    assert any(item["responsibility"] == responsibility for item in transfer["requirements"])
    if change == "missing_primary":
        assert any(
            item["quantity"] == "conditions.projectile_temperature_K"
            for item in transfer["requirements"]
        )


def test_thermal_transfer_does_not_swap_roles_or_interpolate_secondary_temperature(tmp_path):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    source = _dataset(
        definition=TARGET_ENERGY_TRANSFER, axis="projectile_temperature", scope=_thermal_scope()
    )
    for changes in (
        {"target_temperature_K": 400},
        {
            "projectile_state": "He",
            "target_state": "Ar",
            "projectile_temperature_K": 300,
            "target_temperature_K": 600,
        },
    ):
        case, catalog, result = _analysis(
            channel, [source], conditions=_thermal_conditions(**changes)
        )
        transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
        assert transfer["status"] == "out_of_range"
    reverse_scope = _thermal_scope() | {
        "projectile_state": "He",
        "target_state": "Ar",
        "target_temperature_K": 600,
    }
    source = _dataset(
        value=-2e-9,
        definition=TARGET_ENERGY_TRANSFER,
        axis="projectile_temperature",
        scope=reverse_scope,
    )
    case, catalog, result = _analysis(channel, [source], conditions=_thermal_conditions(**changes))
    transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(-2e-15, rel=1e-12, abs=0)
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


@pytest.mark.parametrize("form", ["table", "arrhenius"])
def test_thermal_primary_temperature_uses_existing_scalar_models(tmp_path, form):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    changes = {"independent_variable": "projectile_temperature"}
    if form == "arrhenius":
        changes.update(
            parameters={"A": 2e-9, "b": 1, "Ea": 0},
            parameter_units={"A": "eV*cm3/s", "Ea": "eV"},
            reference_temperature_K=600,
        )
    else:
        table = tmp_path / "thermal.csv"
        table.write_text(
            "temperature_K,energy_transfer_eV_cm3_s\n300,0\n900,4e-9\n", encoding="utf-8"
        )
        changes.update(parameters={}, asset={"path": str(table)}, parameter_units={"x": "K"})
    source = _dataset(
        form=form,
        definition=TARGET_ENERGY_TRANSFER,
        axis="projectile_temperature",
        scope=_thermal_scope(),
        **changes,
    )
    case, catalog, result = _analysis(channel, [source], conditions=_thermal_conditions())
    transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)
    export.write(tmp_path / "out", result)
    saved = export.read(tmp_path / "out", verify_views=True)
    forged = deepcopy(saved)
    row = next(
        item
        for item in forged["quantity_results"].values()
        if item["quantity"] == "energy_transfer_coefficient"
    )
    row["value"] = -row["value"]
    with pytest.raises(ValueError, match="quantity|energy-transfer"):
        validate_result(forged)


def test_thermal_conditions_reject_ambiguous_beam_and_pair_combinations():
    with pytest.raises(ValueError, match="distribution_model"):
        _thermal_conditions(distribution_model="drifting_populations")
    with pytest.raises(ValueError, match="cannot be combined"):
        _thermal_conditions(collision_energy_eV=10)
    with pytest.raises(ValueError, match="cannot be combined"):
        _thermal_conditions(
            collision_pairs=[
                {
                    "projectile_state": "Ar",
                    "target_state": "He",
                    "collision_energy_eV": 10,
                    "collision_energy_frame": "lab",
                    "target_at_rest": True,
                }
            ]
        )


@pytest.mark.parametrize(
    ("unit", "different"),
    [
        ("eV*cm3/s", True),
        ("J*m3/s", True),
        ("J*m3/s", False),
    ],
)
def test_thermal_scope_aliases_compare_conflicts_in_common_units_without_mutation(unit, different):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    first = _dataset(
        name="first",
        definition=TARGET_ENERGY_TRANSFER,
        axis="projectile_temperature",
        scope=_thermal_scope(),
    )
    second_scope = _thermal_scope() | {"projectile_state": "Ar", "target_state": "He"}
    magnitude = 9 if different else 2
    second = _dataset(
        name="second",
        definition=TARGET_ENERGY_TRANSFER,
        axis="projectile_temperature",
        scope=second_scope,
        unit=unit,
        value=magnitude * (1e-15 * JOULE_PER_EV if unit == "J*m3/s" else 1e-9),
    )
    originals = deepcopy(
        (first.validity.unresolved_conditions, second.validity.unresolved_conditions)
    )
    for records in ((first, second), (second, first)):
        case, catalog, result = _analysis(channel, records, conditions=_thermal_conditions())
        transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
        assert transfer["status"] == ("conflict" if different else "available")
        if not different:
            assert transfer["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)
    assert (
        first.validity.unresolved_conditions,
        second.validity.unresolved_conditions,
    ) == originals


@pytest.mark.parametrize("kind", ["energy_transfer_coefficient", "rate_coefficient"])
def test_beam_scope_frame_and_role_aliases_share_the_same_conflict_rule(kind):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    scope = {"projectile_state": "Ar@ground", "target_state": "He@ground", "energy_frame": "lab"}
    if kind == "energy_transfer_coefficient":
        scope["target_at_rest"] = True
    first = _dataset(
        name="first",
        kind=kind,
        definition=TARGET_ENERGY_TRANSFER,
        axis="collision_energy",
        scope=scope,
    )
    second = _dataset(
        name="second",
        value=9e-9,
        kind=kind,
        definition=TARGET_ENERGY_TRANSFER,
        axis="collision_energy",
        scope=scope | {"projectile_state": "Ar", "target_state": "He", "energy_frame": "target"},
    )
    conditions = Conditions(
        collision_energy_eV=10,
        collision_energy_frame="lab",
        projectile_state="Ar",
        target_state="He",
        target_at_rest=True,
    )
    for records in ((first, second), (second, first)):
        case, catalog, result = _analysis(channel, records, conditions=conditions)
        transfer = result.query(DataRequest(channel.candidate.id, kind)).document()
        assert transfer["status"] == "conflict"


@pytest.mark.parametrize(
    "condition", ["target_temperature_K", "distribution_model", "unknown_auxiliary"]
)
def test_different_secondary_or_unknown_scopes_are_not_unified_by_role_aliases(condition):
    channel = RequestedReaction("Ar + He -> Ar + He", "elastic")
    first_scope = _thermal_scope()
    second_scope = _thermal_scope() | {"projectile_state": "Ar", "target_state": "He"}
    if condition == "target_temperature_K":
        second_scope[condition] = 400
    elif condition == "distribution_model":
        second_scope[condition] = "different_distribution"
    else:
        first_scope[condition], second_scope[condition] = "first condition", "second condition"
    records = tuple(
        _dataset(
            name=name,
            value=value,
            definition=TARGET_ENERGY_TRANSFER,
            axis="projectile_temperature",
            scope=scope,
        )
        for name, value, scope in (("first", 2e-9, first_scope), ("second", 9e-9, second_scope))
    )
    for offered in (records, tuple(reversed(records))):
        case, catalog, result = _analysis(channel, offered, conditions=_thermal_conditions())
        transfer = _request(channel, result, TARGET_ENERGY_TRANSFER)
        assert transfer["status"] == (
            "unavailable" if condition == "unknown_auxiliary" else "available"
        )
        if condition != "unknown_auxiliary":
            assert transfer["value"] == pytest.approx(2e-15, rel=1e-12, abs=0)


def _complete_transfer_comparison(policy=None, *, direct_value=2e-9, extra=()):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    endpoint = _endpoint(channel)
    endpoint = replace(
        endpoint,
        energy_properties={
            "delta_e_eV": replace(endpoint.energy_properties["delta_e_eV"], method="calculated")
        },
    )
    direct = _dataset(name="native", value=direct_value, method="measured")
    rate = _dataset(name="rate", kind="rate_coefficient", value=3e-9, method="calculated")
    case, catalog, result = _analysis(
        channel, [direct, rate, *extra], endpoint=endpoint, policy=policy
    )
    return channel, case, catalog, result


@pytest.mark.parametrize(
    ("mode", "method", "expected"),
    [
        ("prefer", "calculated", 6e-16),
        ("prefer", "measured", 2e-15),
        ("only", "calculated", 6e-16),
        ("only", "measured", 2e-15),
        ("prefer", None, None),
    ],
)
def test_transfer_native_and_closed_event_sources_share_the_quantity_policy(
    tmp_path, mode, method, expected
):
    policy = QuantitySelection(mode=mode, methods=(method,)) if method else None
    channel, case, catalog, result = _complete_transfer_comparison(policy)
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == ("conflict" if expected is None else "available")
    if expected is not None:
        assert transfer["value"] == pytest.approx(expected, rel=1e-12, abs=0)
        assert ("native" in transfer["selected_record_refs"]) == (method == "measured")
    if mode == "prefer":
        assert transfer["operation"] == "energy_transfer_source_selection"
        assert transfer["alternatives"]
        assert "differ" in transfer["reason"]
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


@pytest.mark.parametrize("change", ["alternative_value", "alternative_missing", "policy"])
def test_saved_transfer_source_selection_checks_values_policy_and_alternatives(tmp_path, change):
    policy = QuantitySelection(methods=("calculated",))
    channel, case, catalog, result = _complete_transfer_comparison(policy)
    _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    export.write(tmp_path / "out", result)
    forged = export.read(tmp_path / "out", verify_views=True)
    row = next(
        item
        for item in forged["quantity_results"].values()
        if item["quantity"] == "energy_transfer_coefficient"
    )
    if change == "alternative_value":
        row["alternatives"][0]["value"] *= 2
    elif change == "alternative_missing":
        row["alternatives"] = []
    else:
        forged["input"]["data_selection"]["quantities"]["energy_transfer_coefficient"][
            "methods"
        ] = ["measured"]
        row["selection_policy"]["methods"] = ["measured"]
    with pytest.raises(ValueError, match="quantity|energy-transfer"):
        validate_result(forged)


def test_equal_transfer_sources_agree_without_an_absolute_energy_tolerance(tmp_path):
    channel, case, catalog, result = _complete_transfer_comparison(direct_value=0.6e-9)
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(6e-16, rel=1e-12, abs=0)
    assert transfer["selected_record_refs"] == ["native"]
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


def test_preferred_calculated_transfer_can_supersede_lower_direct_conflicts(tmp_path):
    contradictory = _dataset(name="other native", value=9e-9, method="measured")
    channel, case, catalog, result = _complete_transfer_comparison(
        QuantitySelection(methods=("calculated",)), extra=(contradictory,)
    )
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["value"] == pytest.approx(6e-16, rel=1e-12, abs=0)
    assert transfer["alternatives"][0]["status"] == "conflict"
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)


@pytest.mark.parametrize("fixed", [False, True])
def test_available_native_transfer_keeps_incomplete_lower_models_out_of_its_needs(tmp_path, fixed):
    channel = RequestedReaction("N2@v1=1 + Ar -> N2 + Ar", "v_t_relaxation")
    policy = (
        QuantitySelection(record="native") if fixed else QuantitySelection(methods=("calculated",))
    )
    case, catalog, result = _analysis(
        channel, [_dataset(name="native", method="measured")], policy=policy, layers=()
    )
    before = set(result.evaluation.quantity_results)
    transfer = _request(channel, result, INTERNAL_ENERGY_TRANSFER)
    assert transfer["status"] == "available"
    assert transfer["selected_record_refs"] == ["native"]
    assert transfer["requirements"] == []
    assert "dependency_requests" not in transfer
    added = set(result.evaluation.quantity_results) - before
    assert {result.evaluation.quantity_results[key].request.quantity for key in added} == {
        "energy_transfer_coefficient"
    }
    export.write(tmp_path / "out", result)
    export.read(tmp_path / "out", verify_views=True)
