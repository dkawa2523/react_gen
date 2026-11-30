"""A real source curve remains distinct from an EEDF-averaged rate coefficient."""

from pathlib import Path

import pytest

from reactgen import export
from reactgen.case import Case, Conditions, Limits
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.numeric import assess_dataset, data_use, table_points
from reactgen.pipeline import analyze
from reactgen.presentation import numerical_records, registered_records
from reactgen.registry import Registry, registry_reaction_candidate

ROOT = Path(__file__).resolve().parents[1] / "registry"


def test_hydrogen_source_curve_keeps_its_quantity_domain_and_conversion_boundary() -> None:
    registry = Registry.load(ROOT)
    channel = registry.channels[("electron", "e", "H")][0]
    reaction = registry_reaction_candidate(channel, registry.species)
    assert reaction is not None
    catalog = EvidenceCatalog.load_paths((ROOT,))
    evidence = catalog.reaction(reaction)
    dataset = evidence.datasets[0]
    native = assess_dataset(dataset, reaction, evidence, Conditions())
    assert native.status == "valid"
    assert native.value is None
    assert native.kind == "cross_section"
    assert dataset.method == "calculated"
    assert dataset.provenance.record_id == "D108105"
    assert dataset.source_declaration["metadata"]["data_from_fit"] is True
    assert dataset.source_declaration["metadata"]["fit"]["fit_unc_perc"] == 1.3
    assert dataset.uncertainty is None
    assert dataset.validity is not None
    assert dataset.validity.minimum == 13.601
    # Native curve availability does not perform a scalar query at the user's
    # electron energy; its stored applicability remains part of the curve.
    assert dataset.validity.maximum == 100000
    assert (
        assess_dataset(dataset, reaction, evidence, Conditions(electron_energy_eV=40)).status
        == "valid"
    )

    # Janev and Smith, IAEA-APID-4 (1993), section 1.2.1, printed p.28:
    # original recommendation 5.88e-17 cm2 at 40 eV. The supplied table is
    # sampled from a fit, whose declared maximum deviation is 4.4%.
    points = table_points(dataset)
    assert points is not None
    left = max(point for point in points if point[0] <= 40)
    right = min(point for point in points if point[0] > 40)
    sigma = left[1] + (right[1] - left[1]) * (40 - left[0]) / (right[0] - left[0])
    assert sigma == pytest.approx(5.88e-21, rel=0.044)

    use = data_use(reaction, evidence, Conditions(electron_energy_eV=40))
    assert use.value is None
    assert use.status == "needs_transform"
    assert {(item.responsibility, item.quantity) for item in use.requirements} == {
        ("external_models", "electron_energy_distribution"),
        ("transforms", "eedf_integration"),
    }

    case = Case(
        "hydrogen",
        ("H",),
        supplies=("e",),
        conditions=Conditions(electron_energy_eV=40),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    analysis = analyze(case, catalog)
    result = export.document(analysis)
    (saved_reaction,) = [
        row
        for row in result["reactions"]
        if any(record["id"] == dataset.id for record in numerical_records(row))
    ]
    analysis.query(DataRequest(saved_reaction["id"], "cross_section"))
    analysis.query(DataRequest(saved_reaction["id"], "rate_coefficient"))
    result = export.document(analysis)
    shown = registered_records(result, saved_reaction["id"], "cross_section")
    listed = next(record for record in shown["records"] if record["id"] == dataset.id)
    assert listed["kind"] == "cross_section"
    (native_result,) = shown["quantity_results"]
    assert native_result["status"] == "available"
    assert native_result["dataset_id"] == dataset.id
    assert native_result["value"] is None
    coefficient = registered_records(result, saved_reaction["id"], "rate_coefficient")
    (coefficient_result,) = coefficient["quantity_results"]
    assert coefficient_result["status"] == "needs_transform"
    assert coefficient_result["value"] is None
    (native_evaluation,) = coefficient_result["datasets"]
    assert native_evaluation["dataset_id"] == dataset.id
    assert native_evaluation["status"] == "valid"
    assert native_evaluation["value"] is None
    assert {
        (item["responsibility"], item["quantity"]) for item in coefficient_result["requirements"]
    } == {
        ("external_models", "electron_energy_distribution"),
        ("transforms", "eedf_integration"),
    }
