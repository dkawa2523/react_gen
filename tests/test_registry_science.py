"""Source-based regressions for reviewed energy and kinetics declarations."""

from __future__ import annotations

from math import exp
from pathlib import Path

import pytest
from quantity_helpers import consistency_claim, quantity_payload, saved_quantities

from reactgen import export
from reactgen.assessment import assess_reaction_evidence
from reactgen.case import Case, Conditions, Limits, Screening
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog, ReactionEvidence
from reactgen.model import CandidateSet
from reactgen.numeric import DataUse, data_use
from reactgen.pipeline import analyze
from reactgen.records import RegistryReaction, dataset_payload, normalized_dataset
from reactgen.registry import Registry, registry_reaction_candidate, registry_state_candidate
from reactgen.structure import physical_equation_key

ROOT = Path(__file__).resolve().parents[1] / "registry"
JPL_CHANNELS = (
    "O1D_O2_quenching_O2_b1Sigma_O3P_term",
    "O1D_O2_quenching_O2_a1Delta_O3P_term",
)
TOTAL_PROCESS_CHANNELS = (
    "e_O2p_dissociative_recombination",
    "Arp_O2_charge_transfer",
    "O2a_O2_self_quenching",
)


@pytest.fixture(scope="module")
def registry() -> Registry:
    return Registry.load(ROOT)


@pytest.fixture(scope="module")
def catalog() -> EvidenceCatalog:
    return EvidenceCatalog.load_paths((ROOT,))


def _channel(registry: Registry, channel_id: str) -> RegistryReaction:
    return next(
        channel
        for channels in registry.channels.values()
        for channel in channels
        if channel.id == channel_id
    )


def _use(registry: Registry, channel_id: str, conditions: Conditions) -> DataUse:
    channel = _channel(registry, channel_id)
    candidate = registry_reaction_candidate(channel, registry.species)
    assert candidate is not None
    return data_use(
        candidate, ReactionEvidence(overlay_datasets=tuple(channel.datasets)), conditions
    )


def test_ground_oxygen_dissociation_and_ionization_use_distinct_endpoint_energies(
    catalog: EvidenceCatalog,
) -> None:
    case = Case(
        "oxygen screening",
        ("O2",),
        Conditions(
            collision_energy_eV=6,
            collision_energy_frame="com",
            projectile_state="e",
            target_state="O2@ground",
        ),
        limits=Limits(max_atoms=2, max_depth=1),
        supplies=("e",),
    )
    analysis = analyze(case, catalog)
    result = analysis.evaluation
    # Wang et al. (2024) D0 in cm^-1, and the NIST SRD69 adiabatic IE in eV.
    for channel_id, endpoint in (
        ("e_O2_dissociation_O_O", 41269.19 * 1.239841984e-4),
        ("e_O2_ionization", 12.0697),
    ):
        (candidate_id,) = (
            identifier
            for identifier, evidence in result.reaction_evidence.items()
            if any(record.id == channel_id for record in evidence.exact_records)
        )
        reference = quantity_payload(result, candidate_id, "state_energy_difference_eV")
        assert reference.value == pytest.approx(endpoint)
        assert result.reaction_assessments[candidate_id]["energy"].verdict == "unknown"
        margin = quantity_payload(result, candidate_id, "collision_energy_margin_eV")
        assert margin.value is None
        actual = analysis.query(
            DataRequest(
                candidate_id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            )
        ).document()
        assert actual["value"] is None


def test_fluorocarbon_oxidation_uses_four_same_reference_ground_energies(
    registry: Registry, catalog: EvidenceCatalog
) -> None:
    case = Case(
        "fluorocarbon oxidation",
        ("CF3",),
        Conditions(
            collision_energy_eV=0.1,
            collision_energy_frame="com",
            projectile_state="CF3@ground",
            target_state="O@ground",
        ),
        limits=Limits(max_atoms=4, max_depth=1, max_reactions=100),
        supplies=("O",),
    )
    result = analyze(case, catalog)
    branch = registry_reaction_candidate(_channel(registry, "CF3_O_to_CF2O_F"), registry.species)
    assert branch is not None
    assessment = result.evaluation.reaction_assessments[branch.id]["energy"]
    difference = quantity_payload(result.evaluation, branch.id, "state_energy_difference_eV")
    # ATcT v1.228 ΔfH°(0 K), kJ/mol for COF2, F, CF3 and O.
    assert difference.value == pytest.approx((-603.33 + 77.284 + 465.11 - 246.843) / 96.48533212)
    assert {term["target"] for term in difference.inputs} == {
        "CF3@ground",
        "O@ground",
        "COF2@ground",
        "F@ground",
    }
    assert all(term["provider"] == "ATcT" for term in difference.inputs)
    assert not difference.alternatives
    assert assessment.verdict == "unknown"
    actual = result.query(
        DataRequest(
            branch.id, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        )
    ).document()
    assert actual["value"] is None
    assert any(
        need["quantity"] == "collision_internal_state_domain" for need in actual["requirements"]
    )
    for state in ("CF3@ground", "COF2@ground"):
        claims = result.evaluation.state_assessments[state]
        assert claims["identity"].verdict == "unknown"
        assert {need.quantity for need in claims["identity"].requirements} == {"structure_identity"}
        assert claims["state"].verdict == "unknown"
        assert claims["state"].dependencies == ((state, "identity"),)


@pytest.mark.parametrize("temperature", [100.0, 298.0, 400.0])
def test_jpl_nominal_channel_sum_and_dimensions_match_the_evaluated_total(
    registry: Registry,
    temperature: float,
) -> None:
    # NASA/JPL 25-1 Table 1A / Note A3: 3.3e-11 exp(55/T) cm3/s,
    # term-summed yields 0.8 and 0.2; recommended range 100--400 K.
    values = [
        _use(registry, channel_id, Conditions(gas_temperature_K=temperature))
        for channel_id in JPL_CHANNELS
    ]
    assert all(value.status == "coefficient" for value in values)
    assert all(value.unit == "m3/s" for value in values)
    first, second = values[0].value, values[1].value
    assert first is not None
    assert second is not None
    total = 3.3e-11 * 1e-6 * exp(55 / temperature)
    assert first + second == pytest.approx(total, rel=1e-12, abs=0)
    assert first / total == pytest.approx(0.8)
    assert second / total == pytest.approx(0.2)
    if temperature == 298:
        # Table k(298 K) is reported separately and rounded from the fit.
        assert total == pytest.approx(3.95e-17, rel=0.01, abs=0)


@pytest.mark.parametrize("temperature", [99.0, 401.0])
def test_jpl_channels_do_not_extrapolate_beyond_the_evaluated_data_range(
    registry: Registry,
    temperature: float,
) -> None:
    for channel_id in JPL_CHANNELS:
        result = _use(registry, channel_id, Conditions(gas_temperature_K=temperature))
        assert result.status == "unavailable"
        assert result.datasets[0].status == "out_of_range"
        assert result.value is None


def test_jpl_term_channel_uses_the_same_candidate_as_the_declared_level_transfer(
    registry: Registry, catalog: EvidenceCatalog
) -> None:
    source = registry_reaction_candidate(_channel(registry, JPL_CHANNELS[0]), registry.species)
    assert source is not None
    case = Case(
        "oxygen transfer",
        ("O2",),
        Conditions(gas_temperature_K=298),
        limits=Limits(max_atoms=2, max_depth=1),
        supplies=("O@1D2", "e"),
    )
    result = analyze(case, catalog)
    equation = physical_equation_key(
        source.equation_key, result.metadata.get("verified_state_aliases", {})
    )
    same_equation = [
        reaction
        for reaction in result.candidates.reactions.values()
        if reaction.equation_key == equation
    ]
    assert [item.process for item in same_equation] == ["level_transfer"]
    result.query(DataRequest(same_equation[0].id, "rate_coefficient"))
    use = quantity_payload(result.evaluation, same_equation[0].id, "rate_coefficient")
    assert use.status == "coefficient"


def test_jpl_quenching_term_retains_one_channel_for_overlapping_process_scopes(
    registry: Registry, catalog: EvidenceCatalog
) -> None:
    source = registry_reaction_candidate(
        _channel(registry, "O1D_N2_quenching_O3P_term"), registry.species
    )
    assert source is not None
    case = Case(
        "oxygen quenching",
        ("N2",),
        Conditions(gas_temperature_K=298),
        limits=Limits(max_atoms=2, max_depth=1),
        supplies=("O@1D2",),
        screening=Screening(processes=("neutral:quenching", "neutral:level_transfer")),
    )
    result = analyze(case, catalog)
    (reaction,) = (
        item
        for item in result.candidates.reactions.values()
        if item.equation_key == source.equation_key
    )
    assert reaction.id == source.id
    assert "process_classification" not in reaction.transformation
    result.query(DataRequest(reaction.id, "rate_coefficient"))
    assert (
        quantity_payload(result.evaluation, reaction.id, "rate_coefficient").status == "coefficient"
    )


def test_jpl_rate_needs_gas_temperature_not_electron_temperature(registry: Registry) -> None:
    result = _use(registry, JPL_CHANNELS[0], Conditions(electron_temperature_eV=1))
    assert result.status == "needs_input"
    assert {
        item.quantity for item in result.requirements if item.responsibility == "user_inputs"
    } == {"conditions.gas_temperature_K"}
    assert result.value is None


def test_source_branching_declarations_survive_without_invented_combined_errors(
    registry: Registry,
) -> None:
    first, second = (_channel(registry, channel_id).datasets[0] for channel_id in JPL_CHANNELS)
    assert (
        first.source_declaration["parameters"]["branching_fraction"]
        + second.source_declaration["parameters"]["branching_fraction"]
        == 1
    )
    assert first.source_declaration["parameters"]["branching_fraction_uncertainty"] == 0.2
    assert second.source_declaration["parameters"]["branching_fraction_minimum"] == 0
    assert second.source_declaration["parameters"]["branching_fraction_maximum"] == 0.4
    for dataset in (first, second):
        assert dataset.tier == "derived"
        assert dataset.parameters["A"] == pytest.approx(
            dataset.source_declaration["parameters"]["source_total_A"]
            * 1e-6
            * dataset.source_declaration["parameters"]["branching_fraction"],
            rel=1e-12,
            abs=0,
        )
        assert dataset.source_declaration["parameter_units"]["source_total_A"] == "cm3/s"
        assert dataset.parameters["b"] == 0
        assert dataset.parameters["Ea"] == -55
        assert dataset.parameter_units["Ea"] == "K"
        assert dataset.reaction_order == 2
        assert dataset.uncertainty is not None
        assert dataset.uncertainty.bounds(dataset.parameters["A"]) is None
        assert normalized_dataset(dataset_payload(dataset)) == dataset


def test_self_quenching_preserves_the_reported_absolute_error_and_original_units(
    registry: Registry,
) -> None:
    # Wildt et al. 1988, DOI 10.1016/0301-0104(88)80027-2, primary abstract.
    dataset = _channel(registry, "O2a_O2_self_quenching").datasets[0]
    assert dataset.parameters["value"] == pytest.approx(
        dataset.source_declaration["parameters"]["source_value"] * 1e-6, rel=1e-12, abs=0
    )
    assert dataset.uncertainty is not None
    assert dataset.uncertainty.absolute == pytest.approx(
        dataset.source_declaration["parameters"]["source_uncertainty"] * 1e-6, rel=1e-12, abs=0
    )
    assert dataset.uncertainty.bounds(dataset.parameters["value"]) == pytest.approx(
        (1.3e-24, 1.7e-24), rel=1e-12, abs=0
    )
    assert "cm3/s" in (
        dataset.source_declaration["parameters"].get("source_unit"),
        dataset.source_declaration.get("parameter_units", {}).get("source_value"),
    )
    assert dataset.source_declaration["parameter_units"]["source_uncertainty"] == "cm3/s"
    assert normalized_dataset(dataset_payload(dataset)) == dataset


@pytest.mark.parametrize(
    "conditions",
    [Conditions(), Conditions(gas_temperature_K=700)],
)
def test_unknown_product_scope_precedes_missing_measurement_temperature(
    registry: Registry,
    conditions: Conditions,
) -> None:
    result = _use(registry, "O2a_O2_self_quenching", conditions)
    assert result.status == "unavailable"
    assert not any(item.responsibility == "user_inputs" for item in result.requirements)
    assert result.value is None
    assert result.datasets[0].status == "invalid"
    assert {(item.responsibility, item.quantity) for item in result.datasets[0].requirements} == {
        ("source_review", "channel_scope")
    }
    dataset = _channel(registry, "O2a_O2_self_quenching").datasets[0]
    assert dataset.validity is not None
    assert dataset.validity.minimum is None
    assert dataset.validity.maximum is None
    assert "not verified" in dataset.source["applicability_review"]


@pytest.mark.parametrize("channel_id", TOTAL_PROCESS_CHANNELS)
def test_primary_abstract_total_rates_do_not_attest_exact_state_products(
    registry: Registry, catalog: EvidenceCatalog, channel_id: str
) -> None:
    # Gaucherel/Rowe 1977 abstracts report species-level products; Wildt 1988
    # obtains a-state self-quenching from fluorescence decay, not product
    # state-resolved detection. These boundaries remain after user inputs.
    channel = _channel(registry, channel_id)
    candidate = registry_reaction_candidate(channel, registry.species)
    assert candidate is not None
    states = {state.id: state for state in map(registry_state_candidate, registry.species.values())}
    assert consistency_claim(candidate, CandidateSet(states=states)).verdict == "pass"
    evidence = catalog.reaction(candidate)
    assert assess_reaction_evidence(candidate, evidence).verdict == "unknown"
    assert channel.status == "needs_review"
    dataset = channel.datasets[0]
    assert dataset.status == "literature_supported"
    assert dataset.channel_scope == "total_process"
    assert dataset.reaction_order == 2
    assert dataset.observable == "reaction_rate"
    result = data_use(candidate, evidence, Conditions(gas_temperature_K=700))
    assert result.status == "unavailable"
    assert result.dataset_id is None
    assert result.value is None
    assert result.datasets[0].status == "invalid"
    assert {(item.responsibility, item.quantity) for item in result.datasets[0].requirements} == {
        ("source_review", "channel_scope")
    }


def test_total_rate_declarations_survive_canonical_result_roundtrip(
    registry: Registry, catalog: EvidenceCatalog, tmp_path: Path
) -> None:
    # Preserve the two primary-abstract cm3/s declarations and Wildt's error;
    # unknown source applicability is not supplied by a 700 K analysis case.
    original_values = {
        "e_O2p_dissociative_recombination": 8.2e-9,
        "Arp_O2_charge_transfer": 6.3e-11,
        "O2a_O2_self_quenching": 1.5e-18,
    }
    case = Case(
        "source scope",
        ("Ar", "O2"),
        Conditions(gas_temperature_K=700),
        # Supply the exact entrances here to test the record roundtrip directly.
        supplies=("e", "Ar+", "O2+", "O2@a1Delta_g"),
        limits=Limits(max_depth=1, max_atoms=2, max_reactions=300),
        screening=Screening(
            layers=("state", "thermochemistry", "energy", "reaction_evidence", "rate_coefficient")
        ),
    )
    result = analyze(case, catalog)
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    for channel_id, source_value in original_values.items():
        channel = _channel(registry, channel_id)
        dataset = channel.datasets[0]
        assert dataset.source_declaration["parameters"]["source_value"] == pytest.approx(
            source_value, rel=1e-12, abs=0
        )
        assert "cm3/s" in (
            dataset.source_declaration["parameters"].get("source_unit"),
            dataset.source_declaration.get("parameter_units", {}).get("source_value"),
        )
        assert dataset.parameters["value"] == pytest.approx(source_value * 1e-6, rel=1e-12, abs=0)
        assert dataset.unit == "m3/s"
        assert (
            "sciencedirect.com/science/article/abs/pii/" in dataset.source["primary_abstract_url"]
        )
        assert dataset.source["measurement"]
        assert dataset.source["applicability_review"]
        assert normalized_dataset(dataset_payload(dataset)) == dataset
        (reaction,) = (
            item
            for item in saved["reactions"]
            if any(record["id"] == channel_id for record in item["evidence"]["records"])
        )
        declaration = next(
            item
            for record in reaction["evidence"]["records"]
            for item in record["datasets"]
            if item["id"] == dataset.id
        )
        assert normalized_dataset(declaration) == dataset
        assert reaction["assessments"]["reaction_evidence"]["verdict"] == "unknown"
        assert (
            saved_quantities(saved, reaction["id"])["rate_coefficient"]["status"] == "unavailable"
        )
        assert saved_quantities(saved, reaction["id"])["rate_coefficient"]["value"] is None
