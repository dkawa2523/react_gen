"""Small endpoint cycles, distinct from measured channel probabilities.

The synthetic energies below test thermochemical identities, not the numerical
properties of the named species. Definitions/signs follow NIST ion chemistry:
https://webbook.nist.gov/chemistry/ion/ .
"""

import importlib.util
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from quantity_helpers import (
    calculation_payloads,
    consistency_claim,
    quantity_payload,
    saved_quantities,
)

from reactgen import needs
from reactgen.assessment import evaluate
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, electron_state, parse_state_id
from reactgen.cli import main
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.energy import EnergyDifference, _comparable_combinations
from reactgen.evidence import EvidenceCatalog
from reactgen.export import document, read, write
from reactgen.model import CandidateSet, ReactionCandidate, Term
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.quantities import resolve as resolve_quantity
from reactgen.records import (
    FormationReference,
    Property,
    ReactionRecord,
    SourceRef,
    StateRecord,
    Uncertainty,
    calculation_record_reference,
)
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import bind_structure, named_adiabatic_structure_matches, physical_state_id
from reactgen.units import energy_eV
from reactgen_compute import endpoints
from reactgen_compute.psi4 import StationaryPoint


def _reaction(name, left, right, family="electron", process="dissociation", **kwargs):
    return ReactionCandidate(
        name,
        tuple(Term(x) for x in left),
        tuple(Term(x) for x in right),
        family,
        process,
        "test",
        "test",
        0,
        **kwargs,
    )


def _evaluate(reaction, states, records=(), relations=(), energy=3, *, quantities=(), layers=None):
    states = {s.id: s for s in states}
    states["e"] = electron_state()
    candidates = CandidateSet(states, {reaction.id: reaction})
    catalog = EvidenceCatalog(tuple(records), tuple(relations))
    conditions = Conditions(collision_energy_eV=energy, collision_energy_frame="com")
    result = evaluate(
        candidates,
        catalog,
        conditions,
        layers=(*Screening().layers, "collision") if layers is None else layers,
    )
    # These endpoint tests explicitly ask for the reference difference as well
    # as physical screening; an unused missing reference is no longer automatic.
    for quantity in ("state_energy_difference_eV", *quantities):
        resolve_quantity(
            DataRequest(reaction.id, quantity),
            evaluation=result,
            conditions=conditions,
        ).document()
    return result


def _prop(value, **kwargs):
    return Property(value, "eV", tier="reviewed", **kwargs)


def _total_difference(evaluation, target):
    request = DataRequest(
        target, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
    )
    return evaluation.quantity_results[request.key].payload


@pytest.mark.parametrize("extra_value", [1.0, 3.0])
@pytest.mark.parametrize("full_id", ["a-full", "z-full"])
@pytest.mark.parametrize("reverse", [False, True])
def test_level_reference_routes_keep_a_complete_endpoint_when_other_references_are_added(
    tmp_path, extra_value, full_id, reverse
):
    pytest.importorskip("rdkit.Chem")
    structure = "smiles:[1H][1H]"
    upper = candidate_state(
        {"H": 2}, 0, "vibrational", label="v=1,J=0", scope="level", structure=structure
    )
    lower = candidate_state({"H": 2}, 0, "ground", label="v=0,J=0", structure=structure)
    bare = candidate_state({"H": 2}, 0, structure=structure)
    request = RequestedReaction(f"e + {lower.id} -> e + {upper.id}", "excitation")
    case = Case(
        "explicit level reference",
        ("H2",),
        supplies=("e", lower.id),
        reactions=(request,),
        screening=Screening(
            families=("electron",),
            processes=("excitation",),
            layers=(*Screening().layers, "collision"),
        ),
        conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
        limits=Limits(max_atoms=2, max_depth=1),
    )

    def declaration(identifier, reference, value):
        return StateRecord(
            identifier,
            upper,
            record_id=identifier,
            properties={
                "excitation_energy_eV": _prop(
                    value,
                    definition="level_energy_above_ground",
                    related_state=reference.id,
                    review_scope=("excitation_energy_eV",),
                )
            },
        )

    complete = declaration(full_id, lower, 1)
    other_id = "z-bare" if full_id == "a-full" else "a-bare"
    unrelated = declaration(other_id, bare, extra_value)
    records = (unrelated, complete) if reverse else (complete, unrelated)
    for selected in ((complete,), records):
        result = analyze(case, EvidenceCatalog(state_records=selected))
        quantity = result.query(DataRequest(request.candidate.id, "state_energy_difference_eV"))
        payload = quantity.document()
        assert payload["status"] == "available"
        assert payload["value"] == 1
        assert not payload["requirements"]
        assert {item["record_id"] for item in payload["inputs"] if "record_id" in item} == {full_id}
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
    state = next(item for item in saved["states"] if item["id"] == upper.id)
    assert len(state["evidence"]["records"]) == 2
    conflict = declaration("same-reference-conflict", lower, 2)
    result = analyze(case, EvidenceCatalog(state_records=(*records, conflict)))
    quantity = result.query(DataRequest(request.candidate.id, "state_energy_difference_eV"))
    assert quantity.document()["status"] != "available"
    assert quantity.document()["value"] is None


def test_catalog_reference_is_available_outside_bounded_candidate_search(tmp_path):
    catalog = EvidenceCatalog.load_paths((Path(__file__).resolve().parents[1] / "registry",))
    requested = RequestedReaction("e + Ar@1s5 -> Ar+ + 2 e", "ionization")
    target = requested.candidate.id
    case = Case(
        "Ar I 1s5 ionization",
        ("He",),
        supplies=("e", "Ar@1s5"),
        reactions=(requested,),
        limits=Limits(max_depth=1, max_atoms=1, max_species=3),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    small = analyze(case, catalog)
    large = analyze(replace(case, limits=replace(case.limits, max_species=30)), catalog)
    assert "Ar@ground" not in small.candidates.states
    assert "Ar@ground" in large.candidates.states
    assert "Ar@ground" not in small.metadata["supply_state_ids"]
    difference = "state_energy_difference_eV"
    calculation = quantity_payload(small.evaluation, target, difference)
    assert calculation == quantity_payload(large.evaluation, target, difference)
    # Registry Ar I ground IE minus the NIST ASD 1s5 excitation energy.
    assert calculation.value == pytest.approx(15.7596119 - 11.548355079770634)

    saved = write(tmp_path / "baseline", small)
    restored = read(tmp_path / "baseline" / "result.yaml", verify_views=True)
    assert restored == saved
    ground_term = next(term for term in calculation.inputs if term["target"] == "Ar@ground")
    record_id = ground_term["record_id"]
    record = restored["scientific_records"][record_id]
    assert record["calculation_target"] == record["candidate"]["id"] == "Ar@ground"
    assert any(
        item["record_id"] == record_id and item["record_target"] == "Ar@ground"
        for item in registered_records(restored, target, difference)["records"]
    )
    listing = registered_records(restored, "Ar@ground", "ionization_energy_eV")
    assert listing["target_scope"] == "calculation_reference"
    assert listing["records"][0]["record_ref"] == ground_term["record_ref"]
    targeted = DataSelection(
        targets={
            "Ar@ground": {
                "ionization_energy_eV": QuantitySelection(record=ground_term["record_ref"])
            }
        }
    )
    reselected = analyze(replace(case, data_selection=targeted), catalog)
    assert quantity_payload(reselected.evaluation, target, difference) == calculation
    write(tmp_path / "selected", reselected)
    assert (
        read(tmp_path / "selected", verify_views=True)["input"]["data_selection"]
        == targeted.document()
    )

    excluded = replace(
        targeted,
        targets={"Ar@ground": {"ionization_energy_eV": QuantitySelection(record="absent")}},
    )
    uncomputed = analyze(replace(case, data_selection=excluded), catalog)
    assert quantity_payload(uncomputed.evaluation, target, difference).status == "unavailable"
    write(tmp_path / "excluded", uncomputed)
    saved_exclusion = read(tmp_path / "excluded", verify_views=True)
    assert registered_records(saved_exclusion, "Ar@ground", "ionization_energy_eV")["records"]
    unrelated = DataSelection(targets={"Ar@ground": {"mass_amu": QuantitySelection()}})
    with pytest.raises(ValueError, match="unsupported quantities for this target: mass_amu"):
        analyze(replace(case, data_selection=unrelated), catalog)
    record["calculation_target"] = "He@ground"
    with pytest.raises(ValueError, match="calculation state record contradicts its target"):
        validate_result(restored)

    selection = DataSelection({"ionization_energy_eV": QuantitySelection(record="absent")})
    restricted = analyze(replace(case, data_selection=selection), catalog).evaluation
    assert quantity_payload(restricted, target, difference).status == "unavailable"
    assert "Ar@ground" not in restricted.referenced_state_records


def test_saved_reference_role_is_stable_when_one_declaration_arrives_in_both_roles(tmp_path):
    request = RequestedReaction("e + Ar@1s5 -> Ar+ + 2 e", "ionization")
    case = Case(
        "duplicate reference declaration",
        ("He",),
        supplies=("e", "Ar@1s5"),
        reactions=(request,),
        limits=Limits(max_depth=1, max_atoms=1, max_species=3),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    ground = {
        "species": "Ar",
        "phase": "gas",
        "property": "ionization_energy_eV",
        "value": 15.76,
        "unit": "eV",
        "tier": "reviewed",
        "definition": "atomic",
        "review_scope": ["ionization_energy_eV"],
    }
    level = ground | {
        "species": "Ar@1s5",
        "property": "excitation_energy_eV",
        "value": 11.55,
        "definition": None,
        "related_state": "Ar@ground",
        "review_scope": ["excitation_energy_eV"],
    }
    paths = tuple(tmp_path / f"{name}.yaml" for name in ("a", "b"))
    records = []
    for sources in (
        (
            {
                "candidate_scope": "nominate",
                "records": [ground, level],
                "snapshot_version": 3,
                "kind": "scientific_records",
            },
            {
                "candidate_scope": "reference_only",
                "records": [ground],
                "snapshot_version": 3,
                "kind": "scientific_records",
            },
        ),
        (
            {
                "candidate_scope": "reference_only",
                "records": [ground],
                "snapshot_version": 3,
                "kind": "scientific_records",
            },
            {
                "candidate_scope": "nominate",
                "records": [ground, level],
                "snapshot_version": 3,
                "kind": "scientific_records",
            },
        ),
    ):
        for path, source in zip(paths, sources, strict=True):
            path.write_text(yaml.safe_dump(source), encoding="utf-8")
        result = analyze(case, EvidenceCatalog.load_paths(paths))
        assert "Ar@ground" not in result.candidates.states
        difference = quantity_payload(
            result.evaluation, request.candidate.id, "state_energy_difference_eV"
        )
        assert difference.value == pytest.approx(15.76 - 11.55)
        (saved,) = document(result)["scientific_records"].values()
        assert saved["candidate_scope"] == "nominate"
        records.append(saved)
    assert records[0] == records[1]


def test_pending_endpoint_relation_is_saved_as_review_work_until_qualified(tmp_path):
    request = RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    target = request.candidate.id
    case = Case(
        "F2 calculated endpoint",
        ("F2",),
        supplies=("e",),
        reactions=(request,),
        conditions=Conditions(collision_energy_eV=3, collision_energy_frame="com"),
        limits=Limits(max_atoms=2, max_depth=1),
        screening=Screening(
            layers=("state", "thermochemistry", "energy", "reaction_evidence", "collision")
        ),
    )
    energy = {
        "value": 3.75,
        "unit": "eV",
        "definition": "products_minus_reactants",
        "formation_reference": {"temperature_K": 0},
        "method": "calculated",
        "tier": "imported",
        "status": "imported",
        "review_scope": ["delta_e_eV"],
    }

    def record(identifier, **changes):
        return {
            "id": identifier,
            "reaction": "F2 -> 2 F",
            "type": "dissociation",
            "channel_scope": "energy_relation",
            "energy_properties": {"delta_e_eV": energy | changes},
        }

    def catalog(*records):
        path = tmp_path / "sources.yaml"
        path.write_text(
            yaml.safe_dump(
                {
                    "candidate_scope": "reference_only",
                    "records": list(records),
                    "snapshot_version": 3,
                    "kind": "scientific_records",
                }
            ),
            encoding="utf-8",
        )
        return EvidenceCatalog.load_paths((path,))

    def difference(result):
        return quantity_payload(result.evaluation, target, "state_energy_difference_eV")

    baseline = analyze(case, EvidenceCatalog())
    assert difference(baseline).requirements[0].responsibility == "source_information"
    imported = record("calculation")
    pending = analyze(case, catalog(imported))
    assert pending.candidates == baseline.candidates
    assert pending.metadata["generation"] == baseline.metadata["generation"]
    assert difference(pending).value is None
    (review,) = set(difference(pending).requirements)
    assert review.responsibility == "source_review"

    write(tmp_path / "result", pending)
    saved = read(tmp_path / "result", verify_views=True)
    (shown,) = registered_records(saved, target, "state_energy_difference_eV")["records"]
    assert shown["record_ref"] == review.target
    assert shown["energy_role"] == "declaration"
    assert not shown["energy_uses"]
    original = shown["energy_properties"]["delta_e_eV"]
    assert {name: original[name] for name in ("value", "method", "tier", "status")} == {
        name: energy[name] for name in ("value", "method", "tier", "status")
    }
    assert original["formation_reference"]["temperature_K"] == 0
    tasks = needs.build(saved, detail=True)["work_details"]
    assert any(
        row["target"] == review.target and row["responsibility"] == "source_review" for row in tasks
    )

    qualified = record("independent-review", value=3.5, tier="reviewed", status="reviewed")
    both = catalog(imported, qualified)
    result = analyze(case, both)
    assert result.candidates == baseline.candidates
    assert difference(result).value == 3.5
    assert not difference(result).requirements
    assert result.evaluation.reaction_assessments[target]["collision"].verdict == "unknown"
    assert result.evaluation.reaction_assessments[target]["reaction_evidence"].verdict == "unknown"
    for selector in (shown["record_ref"], shown["id"]):
        selected = DataSelection(
            targets={target: {"state_energy_difference_eV": QuantitySelection(record=selector)}}
        )
        chosen = analyze(replace(case, data_selection=selected), both)
        assert difference(chosen).value is None
        assert {req.target for req in difference(chosen).requirements} == {review.target}

    for inadmissible in (
        record("thermal", formation_reference={"temperature_K": 298.15}),
        record("limit", qualifier="upper limit"),
        record("wrong-target") | {"reaction": "Cl2 -> 2 Cl"},
    ):
        unavailable = analyze(case, catalog(inadmissible))
        assert difference(unavailable) == difference(baseline)


@pytest.mark.parametrize("cause", ["missing", "unreviewed", "excluded", "competing"])
def test_charge_step_work_keeps_the_actual_pair_through_review_and_selection(tmp_path, cause):
    atom = candidate_state({"H": 1}, 0)
    ion = candidate_state(atom.composition, 1)
    request = RequestedReaction("e + H -> H+ + 2 e", "ionization")
    quantity = "ionization_energy_eV"
    point = Property(
        13.6,
        "eV",
        tier="imported" if cause == "unreviewed" else "reviewed",
        definition="adiabatic",
        provenance=SourceRef(provider="offered"),
        review_scope=(quantity,),
    )
    records = (
        ()
        if cause == "missing"
        else (StateRecord(atom.id, atom, record_id="first", properties={quantity: point}),)
    )
    if cause == "competing":
        records = (
            *records,
            StateRecord(
                atom.id, atom, record_id="second", properties={quantity: replace(point, value=14.4)}
            ),
        )
    selection = (
        DataSelection(
            quantities={quantity: QuantitySelection(mode="only", providers=("accepted",))}
        )
        if cause == "excluded"
        else DataSelection()
    )
    case = Case(
        "charge-step work",
        ("H",),
        supplies=("e",),
        reactions=(request,),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(
            processes=("electron:ionization",),
            layers=("state", "thermochemistry", "energy", "collision"),
        ),
        conditions=Conditions(collision_energy_eV=14, collision_energy_frame="com"),
        data_selection=selection,
    )
    directory = tmp_path / cause
    analysis = analyze(case, EvidenceCatalog(records))
    analysis.query(DataRequest(request.candidate.id, "state_energy_difference_eV"))
    write(directory, analysis)
    saved = read(directory, verify_views=True)
    reaction = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    needs_for_pair = [
        requirement
        for result in (
            reaction["assessments"]["collision"],
            reaction["assessments"]["energy_relation"],
            saved_quantities(saved, reaction["id"])["state_energy_difference_eV"],
        )
        for requirement in result["requirements"]
        if requirement["target"] == atom.id and requirement["quantity"].startswith(quantity)
    ]
    responsibility = {
        "missing": "source_information",
        "unreviewed": "source_review",
        "excluded": "source_selection",
        "competing": "source_selection",
    }[cause]
    assert needs_for_pair
    assert {item["related_state"] for item in needs_for_pair} == {ion.id}
    expected_responsibilities = {responsibility}
    if cause == "competing":
        # The declared thermochemical relation requests conflict review while
        # numerical endpoint alternatives request an explicit source selection.
        expected_responsibilities.add("source_review")
    assert {item["responsibility"] for item in needs_for_pair} == expected_responsibilities
    work = needs.build(saved, detail=True, reactions=[reaction])["work_details"]
    assert any(
        item["responsibility"] == responsibility
        and item["target"] == atom.id
        and item["quantity"] == quantity
        and item["related_state"] == ion.id
        for item in work
    )


def test_saved_calculation_uses_exact_declaration_when_sources_reuse_ids(tmp_path, capsys):
    ground = candidate_state({"Ar": 1}, 0)
    upper = candidate_state(ground.composition, 0, "electronic", label="upper")
    shared_id = "shared-portable-id"
    records = [
        StateRecord(
            upper.id,
            upper,
            properties={
                "excitation_energy_eV": _prop(
                    1, related_state=ground.id, review_scope=("excitation_energy_eV",)
                )
            },
        )
    ]
    for provider, ionization, mass in (("A", 15, 39), ("B", 16, 40)):
        for state, quantity, prop in (
            (
                ground,
                "ionization_energy_eV",
                _prop(ionization, definition="atomic", review_scope=("ionization_energy_eV",)),
            ),
            (upper, "mass_amu", Property(mass, "u", tier="reviewed", review_scope=("mass_amu",))),
        ):
            source = SourceRef(provider=provider, record_id=quantity)
            records.append(
                StateRecord(
                    state.id,
                    state,
                    record_id=shared_id,
                    properties={quantity: replace(prop, provenance=source)},
                    provenance=source,
                )
            )
    request = RequestedReaction("e + Ar@upper -> Ar+ + 2 e", "ionization")
    case = Case(
        "reused declaration IDs",
        ("He",),
        Conditions(electron_energy_eV=15.5, target_at_rest=True),
        supplies=("e", "Ar@upper"),
        limits=Limits(max_depth=1, max_atoms=1, max_species=3),
        reactions=(request,),
        data_selection=DataSelection(
            {
                "ionization_energy_eV": QuantitySelection(providers=("A", "B")),
                "mass_amu": QuantitySelection(providers=("A", "B")),
            }
        ),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    catalog = EvidenceCatalog(tuple(records))
    analysis = analyze(case, catalog)
    assert ground.id not in analysis.candidates.states
    saved = write(tmp_path, analysis)
    assert read(tmp_path, verify_views=True) == saved
    target = request.candidate.id
    reaction = next(item for item in saved["reactions"] if item["id"] == target)
    calculations = saved_quantities(saved, reaction["id"])
    difference = calculations["state_energy_difference_eV"]
    assert difference["value"] == 14
    assert {item["value"] for item in difference["alternatives"]} == {15}
    assert (
        len(
            [
                item
                for item in saved["scientific_records"].values()
                if item.get("calculation_target") == ground.id and item["record_id"] == shared_id
            ]
        )
        == 2
    )

    def listed(quantity):
        assert main(["records", str(tmp_path), "--target", target, "--quantity", quantity]) == 0
        return [
            item
            for item in yaml.safe_load(capsys.readouterr().out)["records"]
            if item.get("record_id") == shared_id
        ]

    sources = listed("state_energy_difference_eV")
    assert {
        (item["properties"]["ionization_energy_eV"]["value"], item["energy_uses"][0]["status"])
        for item in sources
    } == {(15, "selected"), (16, "alternative")}
    mass = listed("mass_amu")
    assert len(mass) == 1
    assert mass[0]["properties"]["mass_amu"]["value"] == 39
    assert mass[0]["provenance"]["provider"] == "A"

    alternate = next(item for item in sources if item["provenance"]["provider"] == "B")
    explicit = DataSelection(
        {
            "ionization_energy_eV": QuantitySelection(record=alternate["record_ref"]),
            "mass_amu": QuantitySelection(record=mass[0]["record_ref"]),
        }
    )
    reselected = analyze(
        replace(case, data_selection=explicit), EvidenceCatalog(tuple(reversed(records)))
    )
    assert quantity_payload(reselected.evaluation, target, "state_energy_difference_eV").value == 15
    mismatched = deepcopy(saved)
    reaction = next(item for item in mismatched["reactions"] if item["id"] == target)
    inputs = saved_quantities(mismatched, reaction["id"])["state_energy_difference_eV"]["inputs"]
    next(term for term in inputs if term.get("record_id") == shared_id)["record_ref"] = alternate[
        "record_ref"
    ]
    with pytest.raises(
        ValueError,
        match="absent scientific record|selected sources",
    ):
        validate_result(mismatched)


def test_calculation_reference_does_not_borrow_a_different_phase():
    ground = candidate_state({"Ar": 1}, 0)
    excited = candidate_state(ground.composition, 0, "electronic", label="upper")
    ion = candidate_state(ground.composition, 1)
    solid = candidate_state(ground.composition, 0, phase="solid")
    reaction = _reaction("ionize", ["e", excited.id], ["e", "e", ion.id], process="ionization")
    records = (
        StateRecord(
            excited.id,
            excited,
            properties={
                "excitation_energy_eV": _prop(
                    1, related_state=ground.id, review_scope=("excitation_energy_eV",)
                )
            },
        ),
        StateRecord(
            solid.id,
            solid,
            properties={
                "ionization_energy_eV": _prop(
                    8, definition="atomic", review_scope=("ionization_energy_eV",)
                )
            },
        ),
    )
    result = _evaluate(reaction, (excited, ion), records)
    difference = quantity_payload(result, reaction.id, "state_energy_difference_eV")
    assert difference.status == "unavailable"
    assert not result.referenced_state_records


def test_anion_binding_uses_and_preserves_a_catalog_only_neutral_reference(tmp_path):
    ground = candidate_state({"Ar": 1}, 0)
    # Synthetic reviewed EA tests a binding exclusion, independent of real Ar data.
    accepted = SourceRef(provider="accepted", citation="shared citation")
    excluded = SourceRef(provider="excluded", citation="shared citation")
    affinity = StateRecord(
        ground.id,
        ground,
        properties={
            "electron_affinity_eV": _prop(
                -1, definition="atomic", provenance=accepted, review_scope=("electron_affinity_eV",)
            )
        },
        record_id="reused-affinity-id",
        provenance=accepted,
    )
    other = replace(
        affinity,
        provenance=excluded,
        properties={
            "electron_affinity_eV": _prop(
                1, definition="atomic", provenance=excluded, review_scope=("electron_affinity_eV",)
            )
        },
    )
    catalog = EvidenceCatalog((affinity, other))
    case = Case(
        "anion binding reference",
        ("He",),
        supplies=("e", "Ar-"),
        limits=Limits(max_depth=1, max_atoms=1, max_species=3),
        data_selection=DataSelection(
            {"electron_affinity_eV": QuantitySelection(mode="only", providers=("accepted",))}
        ),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    small = analyze(case, catalog)
    large = analyze(replace(case, limits=replace(case.limits, max_species=30)), catalog)
    assert ground.id not in small.candidates.states
    assert ground.id in large.candidates.states
    anion = "Ar-@ground"
    binding = small.evaluation.state_assessments[anion]["electron_binding"]
    assert binding == large.evaluation.state_assessments[anion]["electron_binding"]
    assert binding.verdict == "fail"
    assert small.evaluation.state_assessments[anion]["state"].verdict == "unknown"
    assert "reused-affinity-id" in binding.basis

    saved = write(tmp_path, small)
    assert read(tmp_path / "result.yaml", verify_views=True) == saved
    assert set(saved["scientific_records"]) == {"reused-affinity-id"}
    reference = saved["scientific_records"]["reused-affinity-id"]
    assert reference["calculation_target"] == ground.id
    assert reference["properties"]["electron_affinity_eV"]["value"] == -1
    (displayed,) = registered_records(saved, anion, "electron_affinity_eV")["records"]
    assert displayed["record_ref"] == binding.record_inputs[0].record_ref
    assert displayed["assessment_uses"][0]["target"] == ground.id
    claim = next(state for state in saved["states"] if state["id"] == anion)["assessments"][
        "electron_binding"
    ]
    claim["record_inputs"][0]["record_ref"] = "record-ref:" + "0" * 64
    with pytest.raises(ValueError, match="assessment refers to an absent scientific record"):
        validate_result(saved)


def test_ionization_requirements_and_sensitivity_of_qualified_charge_step_values():
    neutral = candidate_state({"Ar": 1}, 0)
    ion = candidate_state(neutral.composition, 1)
    reaction = _reaction("ionize", ["e", neutral.id], ["e", "e", ion.id], process="ionization")
    records = tuple(
        StateRecord(
            neutral.id,
            neutral,
            properties={
                "ionization_energy_eV": _prop(
                    value, definition="atomic", review_scope=("ionization_energy_eV",)
                )
            },
            record_id=f"IE-{value}",
        )
        for value in (8, 10)
    )
    unreviewed = replace(
        records[0],
        properties={
            "ionization_energy_eV": Property(8, "eV", review_scope=("ionization_energy_eV",))
        },
    )
    for data, responsibility in (
        ((), "source_information"),
        ((unreviewed,), "source_review"),
    ):
        result = _evaluate(reaction, (neutral, ion), records=data)
        difference = quantity_payload(result, reaction.id, "state_energy_difference_eV")
        assert difference.value is None
        (requirement,) = difference.requirements
        assert (requirement.responsibility, requirement.target, requirement.quantity) == (
            responsibility,
            neutral.id,
            "ionization_energy_eV",
        )
        if responsibility != "source_review":
            assert ion.id in requirement.reason
        assert "products-minus-reactants" in requirement.reason

    for collision_energy, verdict in ((6, "fail"), (9, "unknown"), (12, "pass")):
        result = _evaluate(reaction, (neutral, ion), records=records, energy=collision_energy)
        calculations = calculation_payloads(result, reaction.id)
        difference = calculations["state_energy_difference_eV"]
        assert difference.value is None
        assert {alternative["value"] for alternative in difference.alternatives} == {8, 10}
        assert {term["record_id"] for term in difference.inputs} == {"IE-8", "IE-10"}
        (requirement,) = difference.requirements
        assert (requirement.responsibility, requirement.target, requirement.quantity) == (
            "source_selection",
            neutral.id,
            "ionization_energy_eV",
        )
        assert calculations["collision_energy_margin_eV"].value is None
        assert result.reaction_assessments[reaction.id]["collision"].verdict == verdict


@pytest.mark.parametrize(("energy", "verdict"), [(27.0, "fail"), (28.0, "pass")])
def test_positive_charge_step_uses_only_the_uncancelled_adjacent_ionization_energy(energy, verdict):
    first = candidate_state({"Ar": 1}, 1)
    second = candidate_state(first.composition, 2)
    reaction = _reaction("step", ["e", first.id], ["e", "e", second.id], process="ionization")
    record = StateRecord(
        first.id,
        first,
        properties={
            "ionization_energy_eV": _prop(
                27.62967, related_state=second.id, review_scope=("ionization_energy_eV",)
            )
        },
    )
    result = _evaluate(reaction, (first, second), records=(record,), energy=energy)
    delta = quantity_payload(result, reaction.id, "state_energy_difference_eV")
    assert delta.value == 27.62967
    (source,) = delta.inputs
    assert (source["target"], source["related_state"], source["coefficient"]) == (
        first.id,
        second.id,
        1,
    )
    assert result.reaction_assessments[reaction.id]["collision"].verdict == verdict

    wrong = replace(
        record,
        properties={
            "ionization_energy_eV": _prop(
                15.7596119, related_state=first.id, review_scope=("ionization_energy_eV",)
            )
        },
    )
    unsupported = _evaluate(reaction, (first, second), records=(wrong,), energy=energy)
    assert unsupported.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    missing = quantity_payload(unsupported, reaction.id, "state_energy_difference_eV")
    (requirement,) = missing.requirements
    assert (requirement.responsibility, requirement.target, requirement.quantity) == (
        "identity",
        first.id,
        "ionization_energy_eV.relation",
    )

    nonpositive = replace(
        record,
        properties={
            "ionization_energy_eV": _prop(
                0, related_state=second.id, review_scope=("ionization_energy_eV",)
            )
        },
    )
    invalid = _evaluate(reaction, (first, second), records=(nonpositive,), energy=energy)
    assert invalid.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    assert any(
        item.responsibility == "source_review" and item.quantity == "ionization_energy_eV.value"
        for item in invalid.reaction_assessments[reaction.id]["energy_relation"].requirements
    )


def test_ion_charge_exchange_uses_signed_positive_stages_and_cancels_lower_references():
    ar_plus = candidate_state({"Ar": 1}, 1)
    ar_double = candidate_state(ar_plus.composition, 2)
    ne = candidate_state({"Ne": 1}, 0)
    ne_plus = candidate_state(ne.composition, 1)
    reaction = _reaction(
        "exchange", [ar_double.id, ne.id], [ar_plus.id, ne_plus.id], "ion", "charge_exchange"
    )
    records = (
        StateRecord(
            ar_plus.id,
            ar_plus,
            properties={"ionization_energy_eV": _prop(27, review_scope=("ionization_energy_eV",))},
        ),
        StateRecord(
            ne.id,
            ne,
            properties={"ionization_energy_eV": _prop(20, review_scope=("ionization_energy_eV",))},
        ),
    )
    states = (ar_plus, ar_double, ne, ne_plus)
    incomplete = _evaluate(reaction, states, energy=0)
    judgment = incomplete.reaction_assessments[reaction.id]["collision"]
    assert judgment.verdict == "unknown"
    assert {
        item.target for item in judgment.requirements if item.quantity == "ionization_energy_eV"
    } == {ar_plus.id, ne.id}

    result = _evaluate(reaction, states, records=records, energy=0)
    delta = quantity_payload(result, reaction.id, "state_energy_difference_eV")
    assert delta.value == -7
    assert {item["target"]: item["coefficient"] for item in delta.inputs} == {
        ar_plus.id: -1,
        ne.id: 1,
    }
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "pass"


def test_charge_exchange_reuses_qualified_formation_endpoints_without_a_staged_ie():
    parent, ion = (candidate_state({"N": 1, "F": 3}, charge) for charge in (0, 1))
    ar, ar_ion = (candidate_state({"Ar": 1}, charge) for charge in (0, 1))
    reference = FormationReference(0, "standard_elements", 100000)
    formation_quantity = "enthalpy_formation_eV"
    formation = tuple(
        StateRecord(
            state.id,
            state,
            record_id="formation:" + state.id,
            properties={
                formation_quantity: _prop(
                    value, formation_reference=reference, review_scope=(formation_quantity,)
                )
            },
        )
        for state, value in ((parent, -1), (ion, 11))
    )
    ar_ie = StateRecord(
        ar.id,
        ar,
        properties={"ionization_energy_eV": _prop(15.75, review_scope=("ionization_energy_eV",))},
    )
    exchange = _reaction(
        "exchange", [ar_ion.id, parent.id], [ar.id, ion.id], "ion", "charge_exchange"
    )
    ionization = _reaction("electron", ["e", parent.id], [ion.id, "e", "e"], process="ionization")
    states = (parent, ion, ar, ar_ion)
    for recorded in (formation, tuple(reversed(formation))):
        electron = _evaluate(ionization, states, records=recorded, energy=13)
        result = _evaluate(exchange, tuple(reversed(states)), records=(*recorded, ar_ie), energy=0)
        quantity = "state_energy_difference_eV"
        electronic_delta = quantity_payload(electron, ionization.id, quantity)
        ionic_delta = quantity_payload(result, exchange.id, quantity)
        assert electronic_delta.value == 12
        assert ionic_delta.value == electronic_delta.value - 15.75
        assert result.reaction_assessments[exchange.id]["collision"].verdict == "unknown"
        assert {term["record_ref"] for term in electronic_delta.inputs} <= {
            term["record_ref"] for term in ionic_delta.inputs
        }
        assert not ionic_delta.alternatives

    all_formations = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                formation_quantity: _prop(
                    value, formation_reference=reference, review_scope=(formation_quantity,)
                )
            },
        )
        for state, value in ((ar, 0), (ar_ion, 15.75))
    )
    duplicate_route = _evaluate(exchange, states, records=(*formation, *all_formations), energy=0)
    assert quantity_payload(duplicate_route, exchange.id, quantity).value == -3.75
    assert "collision_comparison" not in duplicate_route.reaction_assessments[exchange.id]

    # A genuinely independent charge-step measurement remains a counterexample.
    independent = StateRecord(
        parent.id,
        parent,
        record_id="independent-ie",
        properties={
            "ionization_energy_eV": _prop(
                18, definition="adiabatic", review_scope=("ionization_energy_eV",)
            )
        },
    )
    result = _evaluate(exchange, states, records=(*formation, ar_ie, independent), energy=0)
    assert result.reaction_assessments[exchange.id]["collision"].verdict == "unknown"
    other_formation = replace(
        formation[1],
        record_id="other-formation",
        properties={
            formation_quantity: _prop(
                17, formation_reference=reference, review_scope=(formation_quantity,)
            )
        },
    )
    selected = evaluate(
        CandidateSet({state.id: state for state in states}, {exchange.id: exchange}),
        EvidenceCatalog((*formation, ar_ie, other_formation)),
        Conditions(collision_energy_eV=0, collision_energy_frame="com"),
        DataSelection(
            targets={
                ion.id: {
                    formation_quantity: QuantitySelection(record=formation[1].record_id),
                }
            }
        ),
        layers=(*Screening().layers, "collision"),
    )
    assert selected.reaction_assessments[exchange.id]["collision"].verdict == "unknown"
    assert quantity_payload(selected, exchange.id, quantity).value == -3.75

    for change in (
        {"tier": "imported"},
        {"formation_reference": FormationReference(298.15, "standard_elements", 100000)},
        {"formation_reference": FormationReference(0, "standard_elements", 101325)},
    ):
        incompatible = replace(
            formation[1],
            properties={
                formation_quantity: replace(formation[1].properties[formation_quantity], **change)
            },
        )
        unavailable = _evaluate(
            exchange, states, records=(formation[0], incompatible, ar_ie), energy=0
        )
        assert (
            quantity_payload(unavailable, exchange.id, "state_energy_difference_eV").value is None
        )
        assert unavailable.reaction_assessments[exchange.id]["collision"].verdict == "unknown"


@pytest.mark.parametrize(
    "representation",
    [
        "atom",
        "molecule",
        "assigned_ground",
        "assigned_source_ground",
        "assigned_R",
        "source_other_term",
        "source_other_charge",
        "source_other_structure",
        "source_other_isomer",
        "source_incomplete",
    ],
)
def test_ground_ionization_order_applies_to_direct_and_derived_endpoint_differences(representation):
    assigned = representation not in {"atom", "molecule"}
    declarations = ()
    if assigned:
        label = "X, v=0, J=0, e, +, hundb:Fi=1, hundb:N=0"
        kind = "ground" if representation == "assigned_ground" else "rovibronic"
        isomer = representation == "source_other_isomer"
        composition = {"C": 2, "H": 6, "O": 1} if isomer else {"F": 2}
        neutral, ion = (
            candidate_state(
                composition,
                charge,
                kind,
                label=label,
                scope="level",
                structure=("smiles:CCO" if charge == 0 else "smiles:CC[OH+]") if isomer else None,
            )
            for charge in (0, 1)
        )
        if representation == "assigned_source_ground" or representation.startswith("source_"):
            if representation in {"source_other_structure", "source_other_isomer"}:
                pytest.importorskip("rdkit.Chem")
            declared_label = (
                label.replace("X,", "a,")
                if representation == "source_other_term"
                else "X, v=0, J=0"
                if representation == "source_incomplete"
                else label
            )
            declarations = tuple(
                StateRecord(
                    f"ground-role:{charge}",
                    candidate_state(
                        composition,
                        charge + (2 if representation == "source_other_charge" else 0),
                        "ground",
                        label=declared_label,
                        scope="level",
                        structure=("smiles:COC" if charge == 0 else "smiles:C[O+]C")
                        if isomer
                        else (
                            ("smiles:FF" if charge == 0 else "smiles:[F+]F")
                            if representation == "source_other_structure"
                            else None
                        ),
                    ),
                    candidate_scope="reference_only",
                )
                for charge in (0, 1)
            )
    elif representation == "molecule":
        pytest.importorskip("rdkit.Chem")
        neutral = candidate_state({"N": 2}, 0, structure="smiles:N#N")
        ion = candidate_state(neutral.composition, 1, structure="smiles:[N+]#N")
    else:
        neutral = candidate_state({"H": 1}, 0)
        ion = candidate_state(neutral.composition, 1)
    reaction = _reaction("ionize", ["e", neutral.id], ["e", "e", ion.id], process="ionization")
    invalid = ReactionRecord(
        "inverted-ionization",
        reaction.equation_key,
        "electron",
        "ionization",
        (neutral, ion),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                -1, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    reference = FormationReference(0, "standard_elements", 100000)
    formation = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "enthalpy_formation_eV": _prop(
                    value, formation_reference=reference, review_scope=("enthalpy_formation_eV",)
                )
            },
        )
        for state, value in ((neutral, 0), (ion, -1))
    )
    unsupported = _evaluate(
        reaction,
        (neutral, ion),
        records=(*formation, *declarations),
        relations=(invalid,),
        energy=2 if assigned else 1,
    )
    delta = quantity_payload(unsupported, reaction.id, "state_energy_difference_eV")
    ground_role = representation in {
        "atom",
        "molecule",
        "assigned_ground",
        "assigned_source_ground",
    }
    if not ground_role:
        assert delta.value == -1
        assert not delta.requirements
        assert unsupported.reaction_assessments[reaction.id]["collision"].verdict != "fail"
        return
    assert delta.value is None
    assert unsupported.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    assert {
        item.target for item in delta.requirements if item.responsibility == "source_review"
    } == {invalid.id, neutral.id, ion.id}
    reference_request = DataRequest(reaction.id, "state_energy_difference_eV")
    assert (
        calculation_record_reference(invalid)
        in unsupported.quantity_results[reference_request.key].record_refs
    )
    if assigned:
        assert all(
            record.candidate.id not in unsupported.reaction_context.candidates.states
            for record in declarations
        )
        return

    independent = StateRecord(
        neutral.id,
        neutral,
        properties={
            "ionization_energy_eV": _prop(
                15,
                definition="adiabatic",
                related_state=ion.id,
                review_scope=("ionization_energy_eV",),
            )
        },
        record_id="ground-ionization",
    )
    supported = _evaluate(
        reaction, (neutral, ion), records=(*formation, independent), relations=(invalid,), energy=1
    )
    delta = quantity_payload(supported, reaction.id, "state_energy_difference_eV")
    assert delta.value == 15
    assert not delta.alternatives
    assert supported.reaction_assessments[reaction.id]["collision"].verdict == (
        "unknown" if representation == "molecule" else "fail"
    )


@pytest.mark.parametrize("admissible_record", ["named", "anonymous", "unreviewed", "vertical"])
def test_detachment_can_use_a_named_adiabatic_affinity_across_different_lewis_bond_orders(
    admissible_record, tmp_path
):
    pytest.importorskip("rdkit.Chem")
    neutral = candidate_state({"O": 2}, 0, structure="smiles:O=O")
    anion = candidate_state(neutral.composition, -1, structure="smiles:[O-][O]")
    other_neutral_graph = candidate_state(neutral.composition, 0, structure="smiles:[O][O]")
    # Ground-state 0-0 transition in the gas-phase photoelectron study:
    # https://doi.org/10.1021/jp0357323
    prop = Property(
        0.448,
        "eV",
        tier="imported" if admissible_record == "unreviewed" else "reviewed",
        definition="vertical" if admissible_record == "vertical" else "adiabatic",
        related_state=None if admissible_record == "anonymous" else anion.id,
        source="Ervin et al. O2 photoelectron spectrum",
        uncertainty=Uncertainty(absolute=0.006),
        review_scope=("electron_affinity_eV",),
    )
    evidence = EvidenceCatalog(
        (StateRecord(neutral.id, neutral, properties={"electron_affinity_eV": prop}),)
    )
    requested = RequestedReaction(f"e + {anion.id} -> 2 e + {neutral.id}", "detachment")
    case = Case(
        "paired ground detachment",
        ("He",),
        supplies=("e", anion.id, other_neutral_graph.id),
        reactions=(requested,),
        limits=Limits(max_depth=1, max_atoms=2, max_species=6),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    result = analyze(case, evidence)
    found = next(
        r
        for r in result.candidates.reactions.values()
        if r.process == "detachment" and neutral.id in {term.species for term in r.products}
    )
    delta = quantity_payload(result.evaluation, found.id, "state_energy_difference_eV")
    energy = result.evaluation.reaction_assessments[found.id]["collision"]
    actual_anion = next(term.species for term in found.reactants if term.species != "e")
    binding = result.evaluation.state_assessments[actual_anion]["electron_binding"]
    if admissible_record == "named":
        assert energy.verdict == "unknown"
        assert binding.verdict == "pass"
        assert delta.value == pytest.approx(0.448)
        assert "collision_comparison" not in result.evaluation.reaction_assessments[found.id]
        assert _total_difference(result.evaluation, found.id).value is None
        assert delta.inputs[0]["related_state"] == physical_state_id(anion.id)
        assert delta.inputs[0]["coefficient"] == 1
        saved = write(tmp_path, result)
        assert read(tmp_path / "result.yaml", verify_views=True) == saved
    else:
        assert energy.verdict == binding.verdict == "unknown"
        assert delta.value is None


@pytest.mark.parametrize(
    ("named", "same_endpoint", "extra_endpoint"),
    [(True, False, True), (True, True, False), (False, True, False), (False, True, True)],
    ids=["different-named", "same-named", "same-anonymous", "ambiguous-anonymous"],
)
def test_affinity_qualifier_only_blocks_its_ground_endpoint(named, same_endpoint, extra_endpoint):
    if named:
        pytest.importorskip("rdkit.Chem")
    neutral = candidate_state(
        {"O": 2} if named else {"Ar": 1}, 0, structure="smiles:O=O" if named else None
    )
    anion = candidate_state(neutral.composition, -1, structure="smiles:[O-][O]" if named else None)
    other = candidate_state(
        neutral.composition, -1, label="other named endpoint", structure=anion.structure
    )
    definition = "adiabatic" if named else "atomic"
    known = _prop(
        0.448,
        definition=definition,
        related_state=anion.id if named else None,
        review_scope=("electron_affinity_eV",),
    )
    nonbinding = Property(
        None,
        "eV",
        tier="reviewed",
        definition=definition,
        qualifier="unbound",
        related_state=anion.id if same_endpoint else other.id,
        review_scope=("electron_affinity_eV",),
    )
    records = tuple(
        StateRecord(str(i), neutral, properties={"electron_affinity_eV": prop})
        for i, prop in enumerate((known, nonbinding))
    )
    case = Case(
        "scoped detachment",
        ("He",),
        supplies=("e", anion.id, other.id) if extra_endpoint else ("e", anion.id),
        reactions=(RequestedReaction(f"e + {anion.id} -> 2 e + {neutral.id}", "detachment"),),
        limits=Limits(max_depth=1, max_atoms=2),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
        screening=Screening(
            processes=("electron:detachment",), layers=("state", "energy", "collision")
        ),
    )
    result = analyze(case, EvidenceCatalog(records))
    anion_key = physical_state_id(anion.id)
    neutral_key = physical_state_id(neutral.id)
    reaction, anion_id = next(
        (item, term.species)
        for item in result.candidates.reactions.values()
        for term in item.reactants
        if physical_state_id(term.species) == anion_key
        and any(physical_state_id(t.species) == neutral_key for t in item.products)
    )
    delta = quantity_payload(result.evaluation, reaction.id, "state_energy_difference_eV")
    energy = result.evaluation.reaction_assessments[reaction.id]["collision"]
    binding = result.evaluation.state_assessments[anion_id]["electron_binding"]
    if same_endpoint:
        assert delta.value is None
        assert energy.verdict == "unknown"
        # Without an unambiguous ordinary pair the anonymous EA cannot contradict
        # the endpoint's named nonbinding evidence.
        assert binding.verdict == ("fail" if extra_endpoint else "unknown")
    else:
        assert delta.value == pytest.approx(0.448)
        assert energy.verdict == ("unknown" if named else "pass")
        assert binding.verdict == "pass"
        assert physical_state_id(delta.inputs[0]["related_state"]) == anion_key


@pytest.mark.parametrize(
    ("formula", "charge", "neutral_graph", "ion_graph"),
    [
        ({"O": 2}, -1, "[16O]=[18O]", "[16O-][16O]"),
        ({"F": 2, "C": 2, "H": 2}, 1, "F/C=C/F", r"F/C=C\[F+]"),
    ],
    ids=["different-nuclides", "opposite-stereo"],
)
def test_named_adiabatic_pair_preserves_identity(formula, charge, neutral_graph, ion_graph):
    pytest.importorskip("rdkit.Chem")
    neutral = candidate_state(formula, 0, structure=f"smiles:{neutral_graph}")
    ion = candidate_state(formula, charge, structure=f"smiles:{ion_graph}")
    assert not named_adiabatic_structure_matches(neutral, ion)


def test_charge_cycle_closes_on_the_named_reaction_endpoints(tmp_path):
    pytest.importorskip("rdkit.Chem")
    neutral = candidate_state({"O": 2}, 0, structure="smiles:O=O")
    anion = candidate_state(neutral.composition, -1, structure="smiles:[O-][O]")
    other = candidate_state(neutral.composition, 0, structure="smiles:[O][O]")
    ar, ion = (candidate_state({"Ar": 1}, charge) for charge in (0, 1))
    oxygen_source = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": _prop(
                0.448,
                definition="adiabatic",
                related_state=anion.id,
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    ar_source = StateRecord(
        ar.id,
        ar,
        properties={
            "ionization_energy_eV": _prop(
                15.7596, definition="atomic", review_scope=("ionization_energy_eV",)
            )
        },
    )
    other_source = replace(
        oxygen_source,
        id=other.id,
        candidate=other,
        properties={
            "electron_affinity_eV": _prop(
                0.6,
                definition="adiabatic",
                related_state=anion.id,
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    request = RequestedReaction(
        f"{ion.id} + {anion.id} -> {ar.id} + {neutral.id}", "mutual_neutralization"
    )
    feeds = (ion.id, anion.id)
    case = Case(
        "exact charge cycle",
        ("He",),
        supplies=feeds,
        reactions=(request,),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(
            processes=("ion:mutual_neutralization",), layers=("state", "energy", "collision")
        ),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
    )
    for index, (supplies, records) in enumerate(
        (
            (feeds, (ar_source, oxygen_source)),
            ((*feeds, other.id), (ar_source, oxygen_source)),
            ((other.id, *reversed(feeds)), (other_source, oxygen_source, ar_source)),
        )
    ):
        directory = tmp_path / str(index)
        write(directory, analyze(replace(case, supplies=supplies), EvidenceCatalog(records)))
        saved = read(directory, verify_views=True)
        row = next(
            branch
            for branch in saved["reactions"]
            if branch["process"] == "mutual_neutralization"
            and {term["species"] for term in branch["products"]} == {ar.id, neutral.id}
        )
        difference = saved_quantities(saved, row["id"])["state_energy_difference_eV"]
        assert row["assessments"]["collision"]["verdict"] == "unknown"
        assert difference["value"] == pytest.approx(0.448 - 15.7596)
        assert {term["target"] for term in difference["inputs"]} == {neutral.id, ar.id}
        assert not difference.get("alternatives")

    missing_analysis = analyze(
        replace(case, supplies=(*feeds, other.id)), EvidenceCatalog((ar_source,))
    )
    missing = document(missing_analysis)
    row = next(
        branch
        for branch in missing["reactions"]
        if branch["process"] == "mutual_neutralization"
        and {term["species"] for term in branch["products"]} == {ar.id, neutral.id}
    )
    tasks = missing_analysis.query(DataRequest(row["id"], "state_energy_difference_eV")).document()[
        "requirements"
    ]
    assert [
        (task["target"], task["related_state"])
        for task in tasks
        if task["quantity"] == "electron_affinity_eV"
    ] == [
        (
            neutral.id,
            next(term["species"] for term in row["reactants"] if term["species"] != ion.id),
        )
    ]


def test_dissociative_attachment_uses_specific_d0_and_fragment_ea_without_absolute_hf():
    f2 = candidate_state({"F": 2}, 0)
    f = candidate_state({"F": 1}, 0)
    fm = candidate_state({"F": 1}, -1)
    cut = _reaction("cut", [f2.id], [f.id, f.id], "neutral")
    d0 = ReactionRecord(
        "D0",
        cut.equation_key,
        "neutral",
        "dissociation",
        (f2, f),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                2, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    # A dissociation energy relation is usable in a cycle without asserting an
    # uninduced molecular dissociation event in the candidate network.
    source = EvidenceCatalog(reaction_records=(d0,))
    assert not source.attested_candidates(())
    atom = StateRecord(
        f.id,
        f,
        properties={
            "electron_affinity_eV": _prop(
                3, definition="atomic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    parent = StateRecord(
        f2.id,
        f2,
        properties={
            "electron_affinity_eV": _prop(
                -1, definition="adiabatic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    reaction = _reaction("DEA", ["e", f2.id], [fm.id, f.id], process="dissociative_attachment")
    result = _evaluate(
        reaction,
        (f2, f, fm),
        (atom, parent),
        (d0,),
        energy=0,
        layers=("state", "thermochemistry", "energy", "reaction_evidence", "collision"),
    )
    calculations = calculation_payloads(result, reaction.id)
    delta = calculations["state_energy_difference_eV"]
    assert delta.value == -1
    assert {item["quantity"] for item in delta.inputs} == {"delta_e_eV", "electron_affinity_eV"}
    assert any(
        item["target"] == f.id
        for item in delta.inputs
        if item["quantity"] == "electron_affinity_eV"
    )
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    assert result.reaction_assessments[reaction.id]["reaction_evidence"].verdict == "unknown"
    assert "D0" in result.calculation_sources


def test_charged_fragment_transfer_can_use_association_written_endpoint_relations():
    donor = candidate_state({"B": 1, "F": 4}, -1)
    base = candidate_state({"B": 1, "F": 3}, 0)
    acceptor = candidate_state({"Si": 1, "F": 4}, 0)
    adduct = candidate_state({"Si": 1, "F": 5}, -1)
    fluoride = candidate_state({"F": 1}, -1)
    records = []
    for identifier, left, right, value in (
        ("donor_association", base, donor, -4),
        ("acceptor_association", acceptor, adduct, -6),
    ):
        association = _reaction(
            identifier, [left.id, fluoride.id], [right.id], "ion", "net_association"
        )
        records.append(
            ReactionRecord(
                identifier,
                association.equation_key,
                "ion",
                "net_association",
                (left, fluoride, right),
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        value,
                        definition="products_minus_reactants",
                        formation_reference=FormationReference(0),
                        review_scope=("delta_e_eV",),
                    )
                },
            )
        )
    transfer = _reaction(
        "transfer", [donor.id, acceptor.id], [base.id, adduct.id], "ion", "net_group_transfer"
    )
    result = _evaluate(transfer, (donor, base, acceptor, adduct), relations=records, energy=0)
    delta = quantity_payload(result, transfer.id, "state_energy_difference_eV")
    assert delta.value == -2
    assert delta.operation == "two_dissociation_transfer_cycle"
    assert {term["record_id"]: term["coefficient"] for term in delta.inputs} == {
        "donor_association": -1,
        "acceptor_association": 1,
    }
    assert result.reaction_assessments[transfer.id]["collision"].verdict == "unknown"

    finite_temperature = replace(
        records[0],
        energy_properties={
            "delta_e_eV": replace(
                records[0].energy_properties["delta_e_eV"],
                formation_reference=FormationReference(298.15),
            )
        },
    )
    result = _evaluate(
        transfer, (donor, base, acceptor, adduct), relations=(finite_temperature, records[1])
    )
    assert quantity_payload(result, transfer.id, "state_energy_difference_eV").value is None


@pytest.mark.parametrize(
    ("parent_name", "parent_smiles", "fragment_name", "fragment_smiles", "atom", "count"),
    [
        ("NH2", "[NH2]", "NH", "[NH]", "N", 2),
        ("NH3", "N", "NH2", "[NH2]", "N", 3),
        ("CH4", "C", "CH3", "[CH3]", "C", 4),
    ],
)
@pytest.mark.parametrize("reverse_sources", [False, True])
def test_two_dissociation_cycle_accepts_finite_multifragment_relations(
    parent_name, parent_smiles, fragment_name, fragment_smiles, atom, count, reverse_sources
):
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(parse_state_id(parent_name), parent_smiles)
    fragment = bind_structure(parse_state_id(fragment_name), fragment_smiles)
    records = []
    for state, hydrogens in ((parent, count), (fragment, count - 1)):
        left, right = state.id, f"{atom} + {hydrogens} H"
        if reverse_sources:
            left, right = right, left
        request = RequestedReaction(
            f"{left} -> {right}", "net_association" if reverse_sources else "dissociation"
        )
        records.append(
            ReactionRecord(
                state.id,
                request.candidate.equation_key,
                request.candidate.family,
                request.process,
                request.states,
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        -hydrogens if reverse_sources else hydrogens,
                        definition="products_minus_reactants",
                        formation_reference=FormationReference(0),
                        review_scope=("delta_e_eV",),
                    )
                },
            )
        )
    requested = RequestedReaction(f"e + {parent.id} -> e + {fragment.id} + H", "dissociation")
    result = analyze(
        Case(
            "finite two-cut endpoint cycle",
            ("He",),
            supplies=("e", parent.id),
            reactions=(requested,),
            limits=Limits(max_depth=1, max_atoms=count + 1),
            screening=Screening(families=("electron",), processes=("dissociation",), layers=()),
        ),
        EvidenceCatalog(reaction_records=tuple(records)),
    )
    difference = result.query(
        DataRequest(requested.candidate.id, "state_energy_difference_eV")
    ).document()
    assert difference["status"] == "available"
    assert difference["value"] == pytest.approx(1.0)
    assert difference["operation"] == "two_dissociation_transfer_cycle"
    sign = -1 if reverse_sources else 1
    assert {item["record_id"]: item["coefficient"] for item in difference["inputs"]} == {
        parent.id: sign,
        fragment.id: -sign,
    }


@pytest.mark.parametrize("mismatch", ["finite_temperature", "uncancelled_fragment"])
def test_multifragment_cycle_requires_qualified_zero_k_and_exact_cancellation(mismatch):
    pytest.importorskip("rdkit.Chem")
    parent = bind_structure(parse_state_id("NH3"), "N")
    fragment = bind_structure(parse_state_id("NH2"), "[NH2]")
    records = []
    for state, hydrogens in ((parent, 3), (fragment, 2)):
        products = f"N + {hydrogens} H"
        if state == fragment and mismatch == "uncancelled_fragment":
            products = "N + H2"
        request = RequestedReaction(f"{state.id} -> {products}", "dissociation")
        records.append(
            ReactionRecord(
                state.id,
                request.candidate.equation_key,
                request.candidate.family,
                request.process,
                request.states,
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        hydrogens,
                        definition="products_minus_reactants",
                        formation_reference=FormationReference(
                            298.15 if state == parent and mismatch == "finite_temperature" else 0
                        ),
                        review_scope=("delta_e_eV",),
                    )
                },
            )
        )
    requested = RequestedReaction(f"e + {parent.id} -> e + {fragment.id} + H", "dissociation")
    result = analyze(
        Case(
            "incomplete endpoint cycle",
            ("He",),
            supplies=("e", parent.id),
            reactions=(requested,),
            limits=Limits(max_depth=1, max_atoms=4),
            screening=Screening(families=("electron",), processes=("dissociation",), layers=()),
        ),
        EvidenceCatalog(reaction_records=tuple(records)),
    )
    difference = result.query(
        DataRequest(requested.candidate.id, "state_energy_difference_eV")
    ).document()
    assert difference["status"] == "unavailable"
    assert difference["value"] is None
    assert any(
        item["responsibility"] == "source_information" for item in difference["requirements"]
    )


@pytest.mark.parametrize(
    ("parent_pressure", "fragment_pressure"),
    [(None, None), (100000, 100000), (100000, None), (100000, 101325)],
)
def test_zero_k_endpoint_difference_keeps_one_common_formation_reference(
    tmp_path: Path, parent_pressure: float | None, fragment_pressure: float | None
) -> None:
    f2, f = candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0)
    records = tuple(
        StateRecord(
            s.id,
            s,
            record_id="hf:" + s.id,
            properties={
                "enthalpy_formation_eV": _prop(
                    v,
                    formation_reference=FormationReference(0, "standard_elements", pressure),
                    review_scope=("enthalpy_formation_eV",),
                )
            },
        )
        for s, v, pressure in ((f2, 0, parent_pressure), (f, 2, fragment_pressure))
    )
    if parent_pressure == fragment_pressure == 100000:
        records = (
            *records,
            replace(
                records[1],
                record_id="other-reference",
                properties={
                    "enthalpy_formation_eV": _prop(
                        2,
                        formation_reference=FormationReference(0, "standard_elements"),
                        review_scope=("enthalpy_formation_eV",),
                    )
                },
            ),
        )
    request = RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    case = Case.from_document(
        {
            "gases": ["F2"],
            "supplies": ["e"],
            "conditions": {"collision_energy_eV": 5, "collision_energy_frame": "com"},
            "screening": {
                "processes": ["electron:dissociation"],
                "layers": ["state", "energy", "collision"],
            },
            "reactions": [{"equation": request.equation, "process": request.process}],
            "limits": {"max_atoms": 2, "max_depth": 1},
        }
    )
    analysis = analyze(case, EvidenceCatalog(state_records=records))
    analysis.query(DataRequest(request.candidate.id, "state_energy_difference_eV"))
    write(tmp_path, analysis)
    saved = read(tmp_path, verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    delta = saved_quantities(saved, row["id"])["state_energy_difference_eV"]
    if parent_pressure != fragment_pressure:
        assert row["assessments"]["collision"]["verdict"] == "unknown"
        assert delta["value"] is None
        assert {item["quantity"] for item in delta["requirements"]} == {
            "enthalpy_formation_eV.formation_reference"
        }
        return
    assert row["assessments"]["collision"]["verdict"] == "unknown"
    assert delta["value"] == 4
    assert delta["conditions"] == {"reference_temperature_K": 0}
    assert {item["record_id"]: item["coefficient"] for item in delta["inputs"]} == {
        "hf:" + f2.id: -1,
        "hf:" + f.id: 2,
    }
    assert all(
        term["record_id"] != "other-reference"
        for alternative in delta["alternatives"]
        for term in alternative["inputs"]
    )


def test_collective_formation_value_does_not_identify_one_collision_state():
    collective = candidate_state(
        {"F": 2}, 0, "unspecified", scope="hypothesis", identity_scope="composition"
    )
    atom = candidate_state({"F": 1}, 0)
    reference = FormationReference(0, "standard_elements", 100000)
    records = tuple(
        StateRecord(
            s.id,
            s,
            properties={
                "enthalpy_formation_eV": _prop(
                    v, formation_reference=reference, review_scope=("enthalpy_formation_eV",)
                )
            },
        )
        for s, v in ((collective, 0), (atom, 2))
    )
    reaction = _reaction("collective", ["e", collective.id], ["e", atom.id, atom.id])
    result = _evaluate(reaction, (collective, atom), records, energy=20, quantities=("delta_h_eV",))
    calculated = calculation_payloads(result, reaction.id)
    assert calculated["delta_h_eV"].value is None
    assert any(need.responsibility == "identity" for need in calculated["delta_h_eV"].requirements)
    raw = result.state_evidence[collective.id].records[0].properties["enthalpy_formation_eV"]
    assert raw.value == 0
    context = result.reaction_context
    assert context is not None
    independent = resolve_quantity(
        DataRequest(
            atom.id,
            "enthalpy_formation_eV",
            reference={
                "temperature_K": 0,
                "basis": "standard_elements",
                "standard_pressure_Pa": 100000,
            },
        ),
        evaluation=result,
        conditions=Conditions(),
    )
    assert independent.status == "available"
    assert independent.document()["value"] == 2
    assert calculated["state_energy_difference_eV"].value is None
    assert {
        need.responsibility for need in calculated["state_energy_difference_eV"].requirements
    } >= {"identity"}


def test_explicit_group_quantity_keeps_its_definition_and_reference_without_member_energies():
    ground = candidate_state({"O": 1}, 0)
    group = replace(
        candidate_state({"O": 1}, 0, "electronic", label="3P", scope="group"),
        members=(ground.id,),
    )
    reference = FormationReference(300, "standard_elements", 100000)
    record = StateRecord(
        "declared thermal group quantity",
        group,
        members=(ground.id,),
        properties={
            "enthalpy_formation_eV": _prop(
                4,
                definition="source_defined_group_thermal_value",
                formation_reference=reference,
                review_scope=("enthalpy_formation_eV",),
            )
        },
    )
    candidates = CandidateSet(states={state.id: state for state in (ground, group)})
    catalog = EvidenceCatalog(state_records=(record,))
    evaluation = evaluate(candidates, catalog, Conditions(), layers=())
    outcome = resolve_quantity(
        DataRequest(
            group.id,
            "enthalpy_formation_eV",
            definition="source_defined_group_thermal_value",
            reference={
                "temperature_K": 300,
                "basis": "standard_elements",
                "standard_pressure_Pa": 100000,
            },
        ),
        evaluation=evaluation,
        conditions=Conditions(),
    ).document()
    assert outcome["status"] == "available"
    assert outcome["value"] == 4
    assert outcome["request"]["definition"] == "source_defined_group_thermal_value"
    assert outcome["request"]["reference"]["temperature_K"] == 300
    assert catalog.complete_group(group) is None


def test_complete_formation_conflict_cannot_erase_a_direct_reaction_counterexample():
    f2, f = candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0)
    reaction = _reaction("split", ["e", f2.id], ["e", f.id, f.id])
    direct = ReactionRecord(
        "direct",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (f2, f),
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        energy_properties={
            "delta_e_eV": _prop(
                4, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    reference = FormationReference(0, "standard_elements", 100000)

    def formation(state, name, value):
        return StateRecord(
            state.id,
            state,
            record_id=name,
            properties={
                "enthalpy_formation_eV": _prop(
                    value, formation_reference=reference, review_scope=("enthalpy_formation_eV",)
                )
            },
        )

    parent, other_parent = formation(f2, "parent", 0), formation(f2, "other-parent", 1)
    low, high = formation(f, "low", 2), formation(f, "high", 3)
    cases = (
        ((low, high), set()),  # An incomplete parallel route cannot block the direct value.
        ((parent, high), {4, 6}),
        ((parent, high, low), {4, 6}),
        ((parent, other_parent, high, low), {4}),  # No pairing for the sums.
    )
    for records, alternatives in cases:
        result = _evaluate(reaction, (f2, f), records, (direct,), energy=5)
        claim = result.reaction_assessments[reaction.id]["collision"]
        calculation = quantity_payload(result, reaction.id, "state_energy_difference_eV")
        assert claim.verdict == "unknown"
        assert {alternative["value"] for alternative in calculation.alternatives} == alternatives
        if len(records) == 4:
            assert {(need.responsibility, need.target) for need in calculation.requirements} == {
                ("source_selection", f.id),
                ("source_selection", f2.id),
            }
        assert "collision_comparison" not in result.reaction_assessments[reaction.id]
        assert quantity_payload(result, reaction.id, "collision_energy_margin_eV").value is None


def test_complete_linked_formation_estimates_exclude_hybrid_calculation_stages(
    tmp_path, monkeypatch
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    parent_state, fragment_state = (
        candidate_state({"H": 2, "O": 2}, 0, structure="smiles:OO"),
        candidate_state({"H": 1, "O": 1}, 0),
    )
    reaction = _reaction(
        "split", ["e", parent_state.id], ["e", fragment_state.id, fragment_state.id]
    )
    quantity = "enthalpy_formation_eV"
    reference = FormationReference(0, "standard_elements", 100000)

    class Backend:
        engine = SimpleNamespace(__version__="stage-correlation-fixture")

        def __init__(self, *args, **kwargs):
            pass

        def options(self, geometry):
            return {}

        def minimum(self, geometry, log):
            log.write_text("synthetic stationary result", encoding="utf-8")
            size = len(geometry.atoms)
            modes = (100.0,) * 6 if size == 4 else (1000.0,) if size == 2 else ()
            atom_energy = sum(-0.5 if atom == "H" else -75 for atom in geometry.atoms)
            formation = 2.0 if size == 2 else 0.0
            energy = atom_energy + (formation - sum(modes) * energy_eV(0.5, "cm-1")) / energy_eV(
                1, "Hartree"
            )
            spin = (geometry.multiplicity - 1) / 2
            return StationaryPoint(
                energy,
                modes,
                geometry.coordinates,
                tuple(1.0 if atom == "H" else 16.0 for atom in geometry.atoms),
                spin * (spin + 1),
            )

        def refine(self, geometry, minimum, log):
            log.write_text("synthetic fixed-geometry result", encoding="utf-8")
            correction = 1.0 / energy_eV(1, "Hartree") if len(geometry.atoms) > 1 else 0.0
            return replace(minimum, energy_hartree=minimum.energy_hartree + correction)

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    atomic_refs = [
        {
            "state": element,
            "value": 0,
            "unit": "eV",
            "tier": "reviewed",
            "review_scope": [quantity],
            "formation_reference": {
                "temperature_K": 0,
                "basis": "standard_elements",
                "standard_pressure_Pa": 100000,
            },
            "provenance": {"provider": "test_reference", "citation": "synthetic 0 K reference"},
        }
        for element in ("H", "O")
    ]
    job = tmp_path / "job.yaml"
    job.write_text(
        yaml.safe_dump(
            {
                "model": {"method": "hf", "basis": "baseline"},
                "electronic_model": {"method": "hf", "basis": "refined"},
                "states": {
                    "H": {
                        "atoms": ["H"],
                        "geometry": [[0, 0, 0]],
                        "multiplicity": 2,
                        "units": "bohr",
                        "electronic_state": "ground",
                    },
                    "O": {
                        "atoms": ["O"],
                        "geometry": [[0, 0, 0]],
                        "multiplicity": 3,
                        "units": "bohr",
                        "electronic_state": "ground",
                    },
                    fragment_state.id: {
                        "atoms": ["O", "H"],
                        "geometry": [[0, 0, 0], [0, 0, 2]],
                        "multiplicity": 2,
                        "units": "bohr",
                        "electronic_state": "ground",
                    },
                    parent_state.id: {
                        "atoms": ["H", "O", "O", "H"],
                        "geometry": [[-1, 1, 0], [0, 0, 0], [2.6, 0, 0], [3.6, 0, 1]],
                        "multiplicity": 1,
                        "units": "bohr",
                        "electronic_state": "ground",
                    },
                },
                "quantities": [
                    {"quantity": quantity, "state": state.id, "atomic_references": atomic_refs}
                    for state in (parent_state, fragment_state)
                ],
            }
        ),
        encoding="utf-8",
    )
    assert endpoints.run_job(job, tmp_path / "computed") == 0
    # Both stages retain complete producer originals. The fake backend chooses
    # 0/2 and 1/3 eV formations to isolate stage correlation, not chemical accuracy.
    catalog = EvidenceCatalog.load_paths((tmp_path / "computed" / "snapshot.yaml",))
    linked = {
        (record.candidate.id, record.source_declaration["calculation_stage"]): replace(
            record,
            properties={
                quantity: replace(
                    record.properties[quantity], tier="reviewed", review_scope=(quantity,)
                )
            },
        )
        for record in catalog.state_records
    }

    def formation(state, stage, value):
        if stage != "unlinked":
            record = linked[state.id, stage]
            assert record.properties[quantity].value == pytest.approx(value)
            return record
        return StateRecord(
            state.id,
            state,
            record_id=f"{state.id}:{stage}",
            properties={
                quantity: _prop(
                    value,
                    formation_reference=reference,
                    review_scope=(quantity,),
                    method="evaluated",
                )
            },
        )

    parent, fragment = (
        formation(parent_state, "baseline", 0),
        formation(fragment_state, "baseline", 2),
    )
    refined_parent, refined_fragment = (
        formation(parent_state, "refined", 1),
        formation(fragment_state, "refined", 3),
    )
    four = (parent, fragment, refined_parent, refined_fragment)
    for records, energy in (
        (four, 4.5),
        (tuple(reversed(four)), 5.5),
        ((*four, formation(fragment_state, "unlinked", 4)), 5.5),
    ):
        result = _evaluate(reaction, (parent_state, fragment_state), records=records, energy=energy)
        assessed = result.reaction_assessments[reaction.id]
        assert assessed["collision"].verdict == "unknown"
        assert "collision_comparison" not in assessed
        difference = quantity_payload(result, reaction.id, "state_energy_difference_eV")
        assert sorted(offer["value"] for offer in difference.alternatives) == pytest.approx([4, 5])
        for offer in difference.alternatives:
            assert len({term["calculation_stage"] for term in offer["inputs"]}) == 1

    mixed = _evaluate(
        reaction, (parent_state, fragment_state), records=(parent, refined_fragment), energy=7
    )
    assessed = mixed.reaction_assessments[reaction.id]
    assert assessed["collision"].verdict == "unknown"
    assert {
        need.responsibility
        for need in quantity_payload(mixed, reaction.id, "state_energy_difference_eV").requirements
    } == {"source_selection"}
    assert "collision_comparison" not in assessed

    selected = evaluate(
        CandidateSet(
            {s.id: s for s in (parent_state, fragment_state, electron_state())},
            {reaction.id: reaction},
        ),
        EvidenceCatalog(four),
        Conditions(collision_energy_eV=4.5, collision_energy_frame="com"),
        DataSelection(
            targets={
                parent_state.id: {
                    quantity: QuantitySelection(record=calculation_record_reference(parent))
                }
            }
        ),
        layers=(*Screening().layers, "collision"),
    )
    assessed = selected.reaction_assessments[reaction.id]
    assert assessed["collision"].verdict == "unknown"
    assert "collision_comparison" not in assessed
    difference = quantity_payload(selected, reaction.id, "state_energy_difference_eV")
    assert difference.value == pytest.approx(4)
    assert [offer["value"] for offer in difference.alternatives] == pytest.approx([5])


def test_equal_independent_value_can_complete_a_case_regardless_of_offer_order():
    def estimate(target, value, stage=None, report="a"):
        term = {"record_ref": target, "target": target, "quantity": "test"}
        if stage is not None:
            term |= {"calculation_report_sha256": report * 64, "calculation_stage": stage}
        return EnergyDifference(value, "test", (term,))

    varying = [estimate("varying", 1), estimate("varying", 2)]
    equal = [estimate("fixed", 3, "baseline"), estimate("fixed", 3)]
    required = [estimate("required", 4, "refined")]
    first = [estimate("first", 3, "baseline"), estimate("first", 3, "baseline", "b")]
    second = [estimate("second", 4, "refined"), estimate("second", 4, "baseline", "b")]
    third = [estimate("third", 5, "refined"), estimate("third", 5, "refined", "b")]
    for groups, sums in (
        ([varying, equal, required], {8, 9}),
        ([required, equal[::-1], varying], {8, 9}),
        ([varying, first, second, third], {13, 14}),
        ([third[::-1], second, first[::-1], varying], {13, 14}),
    ):
        needs = []
        cases = list(_comparable_combinations(groups, needs))
        assert {sum(item.value for item in case) for case in cases} == sums
        assert not needs


@pytest.mark.parametrize(
    ("stabilization", "incoming", "nominal", "interval_result"),
    [
        (None, 2, "fail", "no applicable"),
        (None, 3.9, "fail", "opposite"),
        (None, 4.1, "pass", "opposite"),
        (None, 5, "pass", "all applicable"),
        (None, 6, "pass", "all applicable"),
        ("radiative", 5, "pass", "opposite"),
    ],
)
def test_direct_uncertainty_margin_leaves_nominal_verdict_unchanged(
    stabilization, incoming, nominal, interval_result
):
    f2, f = candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0)
    reaction = (
        _reaction("split", ["e", f2.id], ["e", f.id, f.id])
        if stabilization is None
        else _reaction(
            "join", [f.id, f.id], [f2.id], "neutral", "association", stabilization=stabilization
        )
    )
    direct = ReactionRecord(
        "direct",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (f2, f),
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        stabilization=stabilization,
        energy_properties={
            "delta_e_eV": _prop(
                4,
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                uncertainty=Uncertainty(absolute=1),
                review_scope=("delta_e_eV",),
            )
        },
    )
    result = _evaluate(reaction, (f2, f), relations=(direct,), energy=incoming)
    assert result.reaction_assessments[reaction.id]["collision"].verdict == nominal
    comparison = result.reaction_assessments[reaction.id]["collision_comparison"]
    assert comparison.verdict == ("unknown" if interval_result == "opposite" else nominal)
    assert [item.responsibility for item in comparison.requirements] == (
        ["source_review"] if comparison.verdict == "unknown" else []
    )
    calculations = calculation_payloads(result, reaction.id)
    lower = calculations["collision_energy_margin_declared_lower_eV"]
    upper = calculations["collision_energy_margin_declared_upper_eV"]
    assert lower.value == pytest.approx(incoming - 5)
    assert upper.value == pytest.approx(incoming - 3)
    assert lower.inputs[0]["record_id"] == upper.inputs[0]["record_id"] == direct.id
    assert interval_result in lower.reason == upper.reason


def test_disjoint_declared_intervals_retain_each_source(tmp_path):
    request = RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    states = (candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0))
    records = tuple(
        ReactionRecord(
            name,
            request.candidate.equation_key,
            request.candidate.family,
            request.candidate.process,
            states,
            channel_scope="energy_relation",
            candidate_scope="reference_only",
            energy_properties={
                "delta_e_eV": _prop(
                    value,
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                    uncertainty=Uncertainty(absolute=0.5),
                    review_scope=("delta_e_eV",),
                )
            },
        )
        for name, value in (("low", 3.5), ("high", 6.5))
    )
    case = Case(
        "disjoint declared support",
        ("F2",),
        supplies=("e",),
        reactions=(request,),
        conditions=Conditions(collision_energy_eV=5, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    saved = write(tmp_path, analyze(case, EvidenceCatalog(reaction_records=records)))
    row = next(item for item in saved["reactions"] if item["id"] == request.candidate.id)
    intrinsic = row["assessments"]["energy"]["energy_constraint"]
    assert (intrinsic["endpoint_lower_eV"], intrinsic["endpoint_upper_eV"]) == (3.0, 7.0)
    selected = replace(
        case,
        data_selection=DataSelection(
            targets={row["id"]: {"state_energy_difference_eV": QuantitySelection(record="low")}}
        ),
    )
    selected_result = write(
        tmp_path / "low", analyze(selected, EvidenceCatalog(reaction_records=records))
    )
    selected_row = next(item for item in selected_result["reactions"] if item["id"] == row["id"])
    intrinsic = selected_row["assessments"]["energy"]["energy_constraint"]
    assert (intrinsic["endpoint_lower_eV"], intrinsic["endpoint_upper_eV"]) == (3.0, 4.0)
    claim = row["assessments"]["collision_comparison"]
    assert claim["verdict"] == "unknown"
    assert "applicable declared intervals give different energy outcomes" in claim["message"]
    assert claim["requirements"] == row["assessments"]["collision"]["requirements"]
    tasks = needs.build(saved, detail=True, reactions=[row])["work_details"]
    selection = next(
        task
        for task in tasks
        if task["responsibility"] == "source_selection"
        and {item["judgment"] for item in task["affected"]} >= {"collision", "collision_comparison"}
    )
    assert {item["judgment"] for item in selection["affected"]} >= {
        "collision",
        "collision_comparison",
    }
    quantities = saved_quantities(saved, row["id"])
    for side, expected in (("lower", {"low": 1, "high": -2}), ("upper", {"low": 2, "high": -1})):
        bound = quantities[f"collision_energy_margin_declared_{side}_eV"]
        assert {
            term["record_id"]: offer["value"]
            for offer in [bound, *bound["alternatives"]]
            for term in offer["inputs"]
            if "record_ref" in term
        } == expected


def test_comparison_review_is_separate_from_missing_endpoint_data(tmp_path):
    request = RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    reaction = request.candidate
    source = ReactionRecord(
        "one-interval",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0)),
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        energy_properties={
            "delta_e_eV": _prop(
                4,
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                uncertainty=Uncertainty(absolute=1),
                review_scope=("delta_e_eV",),
            )
        },
    )
    case = Case(
        "review decision boundary",
        ("F2",),
        supplies=("e",),
        reactions=(request,),
        conditions=Conditions(collision_energy_eV=4.1, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    write(tmp_path, analyze(case, EvidenceCatalog(reaction_records=(source,))))
    saved = read(tmp_path, verify_views=True)
    row = next(item for item in saved["reactions"] if item["id"] == reaction.id)
    assert row["assessments"]["collision"]["verdict"] == "pass"
    comparison = row["assessments"]["collision_comparison"]
    assert (comparison["verdict"], comparison["label"]) == ("unknown", "review_required")
    tasks = needs.build(saved, detail=True, reactions=[row])["work_details"]
    (review,) = [task for task in tasks if task["quantity"] == "collision_comparison"]
    assert review["target"] == reaction.id
    missing = needs.build(saved, detail=True, data_missing_only=True, reactions=[row])
    assert all(
        item["judgment"] != "collision_comparison"
        for task in missing["work_details"]
        for item in task["affected"]
    )


def test_lab_self_collision_cancels_equal_mass_and_com_pair_scope_precedes_missing_data():
    ar = candidate_state({"Ar": 1}, 0)
    elastic = _reaction("self", [ar.id, ar.id], [ar.id, ar.id], "neutral", "elastic")
    result = evaluate(
        CandidateSet({ar.id: ar}, {elastic.id: elastic}),
        EvidenceCatalog(),
        Conditions(
            collision_energy_eV=10,
            collision_energy_frame="lab",
            target_at_rest=True,
            projectile_state=ar.id,
            target_state=ar.id,
        ),
        DataSelection(
            quantities={
                "state_energy_difference_eV": QuantitySelection(
                    mode="only", providers=("selected",)
                )
            }
        ),
        layers=(*Screening().layers, "collision"),
    )
    calculations = calculation_payloads(result, elastic.id)
    assert calculations["state_energy_difference_eV"].value == 0
    margin = calculations["collision_energy_margin_eV"]
    assert margin.value == 5
    assert margin.inputs[1]["operation"] == "equal_represented_mass_cancellation"
    h2, h = candidate_state({"H": 2}, 0), candidate_state({"H": 1}, 0)
    other = _reaction(
        "other", [ar.id, h2.id], [ar.id, h.id, h.id], "neutral", "collision_induced_dissociation"
    )
    result = evaluate(
        CandidateSet({s.id: s for s in (ar, h2, h)}, {other.id: other}),
        EvidenceCatalog(),
        Conditions(
            collision_energy_eV=10,
            collision_energy_frame="com",
            projectile_state=ar.id,
            target_state=ar.id,
        ),
        layers=(*Screening().layers, "collision"),
    )
    assert result.reaction_assessments[other.id]["collision"].verdict == "not_applicable"
    assert result.reaction_assessments[other.id]["collision"].requirements == ()


def test_single_level_gap_uses_the_selected_equivalent_event_difference():
    ground = candidate_state({"Ar": 1}, 0)
    excited = candidate_state(ground.composition, 0, "electronic", label="upper")
    reaction = _reaction("excite", ["e", ground.id], ["e", excited.id], process="excitation")
    records = tuple(
        ReactionRecord(
            name,
            reaction.equation_key,
            "electron",
            "excitation",
            (ground, excited),
            channel_scope="energy_relation",
            energy_properties={
                "delta_e_eV": _prop(
                    value, definition="products_minus_reactants", review_scope=("delta_e_eV",)
                )
            },
        )
        for name, value in (("selected", 2), ("other", 3))
    )
    result = evaluate(
        CandidateSet(
            {state.id: state for state in (ground, excited, electron_state())},
            {reaction.id: reaction},
        ),
        EvidenceCatalog(reaction_records=records),
        Conditions(),
        DataSelection(
            quantities={"state_energy_difference_eV": QuantitySelection(record="selected")}
        ),
        layers=(*Screening().layers, "collision"),
    )
    calculations = calculation_payloads(result, reaction.id)
    event = calculations["state_energy_difference_eV"]
    gap = calculations["level_gap_1_eV"]
    assert gap.value == event.value == 2
    assert gap.inputs == (
        {"operation": "level_state_pair", "initial": ground.id, "final": excited.id},
        {
            "request_key": DataRequest(
                reaction.id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            ).key,
            "coefficient": 1.0,
        },
    )
    assert event.inputs[0]["record_id"] == "selected"
    assert any(item["value"] == 3 for item in event.alternatives)


def test_an_inverted_ground_level_order_cannot_support_excitation():
    ground = candidate_state({"Ar": 1}, 0)
    upper = candidate_state(ground.composition, 0, "electronic", label="upper")
    excitation = _reaction("excitation", ["e", ground.id], ["e", upper.id], process="excitation")
    declaration = ReactionRecord(
        "negative-gap",
        excitation.equation_key,
        excitation.family,
        excitation.process,
        (ground, upper),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                -2, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    result = _evaluate(excitation, (ground, upper), relations=(declaration,), energy=0)
    assert quantity_payload(result, excitation.id, "state_energy_difference_eV").value is None
    assert result.reaction_assessments[excitation.id]["collision"].verdict == "unknown"
    difference = quantity_payload(result, excitation.id, "state_energy_difference_eV")
    assert any(
        item.target == declaration.id and item.responsibility == "source_review"
        for item in difference.requirements
    )
    assert result.calculation_sources[declaration.id] == declaration


def test_penning_interval_and_endpoint_use_the_same_scoped_relative_energy():
    donor = candidate_state({"Ar": 1}, 0, "electronic", label="upper")
    relaxed = candidate_state(donor.composition, 0)
    target = candidate_state({"Ne": 1}, 0)
    ion = candidate_state(target.composition, 1)
    reaction = _reaction(
        "penning",
        [donor.id, target.id],
        [relaxed.id, ion.id, "e"],
        family="neutral",
        process="penning_ionization",
    )
    candidates = CandidateSet(
        {state.id: state for state in (donor, relaxed, target, ion, electron_state())},
        {reaction.id: reaction},
    )
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                donor.id,
                donor,
                properties={
                    "excitation_energy_eV": _prop(4, review_scope=("excitation_energy_eV",)),
                    "mass_amu": Property(40, "u", tier="reviewed", review_scope=("mass_amu",)),
                },
            ),
            StateRecord(
                target.id,
                target,
                properties={
                    "ionization_energy_eV": _prop(
                        10, definition="atomic", review_scope=("ionization_energy_eV",)
                    ),
                    "mass_amu": Property(20, "u", tier="reviewed", review_scope=("mass_amu",)),
                },
            ),
        )
    )
    laboratory = Conditions(
        collision_energy_eV=10,
        collision_energy_frame="lab",
        target_at_rest=True,
        projectile_state=donor.id,
        target_state=target.id,
    )
    explicit = evaluate(candidates, catalog, laboratory, layers=(*Screening().layers, "collision"))
    verdicts = explicit.reaction_assessments[reaction.id]
    assert verdicts["penning_collision"].verdict == verdicts["collision"].verdict == "fail"
    margin = quantity_payload(explicit, reaction.id, "collision_energy_margin_eV")
    assert margin.value == pytest.approx(10 / 3 - 6)
    unframed = evaluate(
        candidates,
        catalog,
        replace(laboratory, collision_energy_frame=None),
        layers=(*Screening().layers, "collision"),
    )
    assert unframed.reaction_assessments[reaction.id]["penning_collision"].verdict == "unknown"
    assert unframed.reaction_assessments[reaction.id]["collision"].verdict == "unknown"


@pytest.mark.parametrize(
    ("scope", "qualified", "expected"),
    [
        ("other_pair", False, "not_applicable"),
        ("other_pair", True, "not_applicable"),
        ("matched_pair", False, "unknown"),
        ("matched_pair", True, "pass"),
        ("distribution", True, "not_applicable"),
    ],
)
def test_penning_budget_scope_is_independent_of_available_data(
    tmp_path: Path, scope: str, qualified: bool, expected: str
) -> None:
    requested = RequestedReaction("Ar@upper + He -> Ar + He+ + e", "penning_ionization")
    donor = next(state for state in requested.states if state.id == "Ar@upper")
    target = next(state for state in requested.states if state.id == "He@ground")
    projectile, stationary = ("e", "Ar") if scope == "other_pair" else (donor.id, target.id)
    roles = {"projectile_state": projectile, "target_state": stationary}
    conditions = (
        roles | {"distribution_model": "two_maxwellians_common_bulk_velocity"}
        if scope == "distribution"
        else {
            "collision_pairs": [
                roles | {"collision_energy_eV": 15, "collision_energy_frame": "com"}
            ]
        }
    )
    case = Case.from_document(
        {
            "gases": ["Ar", "He"],
            "supplies": ["e", donor.id],
            "screening": {
                "processes": ["electron:elastic", "neutral:penning_ionization"],
                "layers": ["state", "energy", "thermochemistry", "collision"],
            },
            "conditions": conditions,
            "reactions": [{"equation": requested.equation, "process": requested.process}],
            "limits": {"max_atoms": 1, "max_depth": 1},
        }
    )
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                donor.id,
                donor,
                properties={
                    "excitation_energy_eV": _prop(4, review_scope=("excitation_energy_eV",))
                },
            ),
            StateRecord(
                target.id,
                target,
                properties={
                    "ionization_energy_eV": _prop(
                        10, definition="atomic", review_scope=("ionization_energy_eV",)
                    )
                }
                if qualified
                else {},
            ),
        )
    )
    analysis = analyze(case, catalog)
    analysis.query(DataRequest(requested.candidate.id, "state_energy_difference_eV"))
    write(tmp_path, analysis)
    saved = read(tmp_path, verify_views=True)
    row = next(row for row in saved["reactions"] if row["id"] == requested.candidate.id)
    for key in ("collision", "penning_collision"):
        assert row["assessments"][key]["verdict"] == expected
    thermo = row["assessments"]["penning_collision"]
    assert {item["quantity"] for item in thermo["requirements"]} == (
        {"ionization_energy_eV"} if expected == "unknown" else set()
    )
    assert saved_quantities(saved, row["id"])["state_energy_difference_eV"]["value"] == (
        6 if qualified else None
    )


@pytest.mark.parametrize(
    ("equation", "process"),
    [
        ("0.5 Ar@excited + 1.5 Ar -> Ar+ + Ar + e", "penning_ionization"),
        ("0.5 Ar@excited + 1.5 Ar -> Ar+ + Ar + e", "collision_ionization"),
        ("e + N2 -> e + 0.5 N + 1.5 N@excited", "dissociation"),
    ],
)
def test_single_collision_requires_whole_particles(equation, process):
    request = RequestedReaction(equation, process)
    reaction = request.candidate
    result = _evaluate(reaction, request.states)
    judgments = result.reaction_assessments[reaction.id]
    assert judgments["conservation"].verdict == "pass"
    assert judgments["consistency"].verdict == "fail"
    assert "level_gap_1_eV" not in calculation_payloads(result, reaction.id)


def test_exact_reverse_relation_can_be_selected_and_traced_after_save(tmp_path):
    ground = candidate_state({"Ar": 1}, 0)
    upper = candidate_state(ground.composition, 0, "electronic", label="upper")
    declarations = []
    for name, initial, final, value in (
        ("forward-source", ground, upper, 6),
        ("reverse-source", upper, ground, -4),
    ):
        channel = _reaction(name, [initial.id], [final.id], "neutral", "level_transfer")
        declarations.append(
            ReactionRecord(
                name,
                channel.equation_key,
                channel.family,
                channel.process,
                (initial, final),
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        value,
                        definition="products_minus_reactants",
                        provenance=SourceRef(provider=name),
                        review_scope=("delta_e_eV",),
                    ),
                },
            )
        )
    catalog = EvidenceCatalog(
        state_records=(StateRecord(upper.id, upper, candidate_scope="nominate"),),
        reaction_records=tuple(declarations),
    )
    case = Case(
        "reverse-written state gap",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_depth=1, max_atoms=1),
        conditions=Conditions(collision_energy_eV=5, collision_energy_frame="com"),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    baseline = document(analyze(case, catalog))
    excitation = next(
        row
        for row in baseline["reactions"]
        if row["process"] == "excitation" and upper.id in {t["species"] for t in row["products"]}
    )
    target = excitation["id"]
    assert excitation["assessments"]["collision"]["verdict"] == "unknown"
    reverse = "reverse-source"
    for index, policy in enumerate(
        (QuantitySelection(record=reverse), QuantitySelection(providers=(reverse,)))
    ):
        picked = replace(
            case,
            data_selection=DataSelection(targets={target: {"state_energy_difference_eV": policy}}),
        )
        write(tmp_path / str(index), analyze(picked, catalog))
        saved = read(tmp_path / str(index), verify_views=True)
        row = next(row for row in saved["reactions"] if row["id"] == target)
        gap = saved_quantities(saved, row["id"])["state_energy_difference_eV"]
        assert gap["value"] == 4
        assert row["assessments"]["collision"]["verdict"] == "pass"
        assert {offer["value"] for offer in gap["alternatives"]} == {6}
        selected = next(
            row
            for row in registered_records(saved, target, "state_energy_difference_eV")["records"]
            if row["id"] == reverse
        )
        assert selected["energy_properties"]["delta_e_eV"]["value"] == -4
        assert selected["energy_role"] == "direct"
        assert selected["energy_uses"]
        assert {(use["operation"], use["coefficient"]) for use in selected["energy_uses"]} == {
            ("reversed_state_relation", -1)
        }

    incompatible = QuantitySelection(mode="only", record=reverse, providers=("forward-source",))
    picked = replace(
        case,
        data_selection=DataSelection(
            targets={target: {"state_energy_difference_eV": incompatible}}
        ),
    )
    with pytest.raises(ValueError, match="contradicts only restrictions"):
        analyze(picked, catalog)


def test_saved_stepwise_ionization_lists_state_inputs_of_the_endpoint_difference():
    neutral = candidate_state({"Ar": 1}, 0)
    excited = candidate_state(neutral.composition, 0, "electronic", label="upper")
    records = (
        StateRecord(
            neutral.id,
            neutral,
            record_id="ground-source",
            properties={
                "ionization_energy_eV": _prop(
                    10, definition="atomic", review_scope=("ionization_energy_eV",)
                ),
                "mass_amu": Property(40, "amu", tier="reviewed", review_scope=("mass_amu",)),
            },
        ),
        StateRecord(
            excited.id,
            excited,
            record_id="level-source",
            properties={
                "excitation_energy_eV": _prop(
                    4, related_state=neutral.id, review_scope=("excitation_energy_eV",)
                )
            },
        ),
    )
    case = Case(
        "stepwise ionization",
        ("Ar",),
        supplies=("e", excited.id),
        limits=Limits(max_depth=1),
        conditions=Conditions(collision_energy_eV=8, collision_energy_frame="com"),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    saved = document(analyze(case, EvidenceCatalog(state_records=records)))
    reaction = next(
        item
        for item in saved["reactions"]
        if item["process"] == "ionization"
        and {term["species"] for term in item["reactants"]} == {"e", excited.id}
    )
    assert saved_quantities(saved, reaction["id"])["state_energy_difference_eV"]["value"] == 6
    listed = registered_records(saved, reaction["id"], "state_energy_difference_eV")["records"]
    assert all(item["energy_role"] == "derived" for item in listed)
    assert {
        item["record_id"]: (item["record_target"], set(item["properties"])) for item in listed
    } == {
        "ground-source": (neutral.id, {"ionization_energy_eV"}),
        "level-source": (excited.id, {"excitation_energy_eV"}),
    }
    assert {item["record_id"]: item["energy_uses"][0]["coefficient"] for item in listed} == {
        "ground-source": 1,
        "level-source": -1,
    }


def test_electronic_level_definition_and_source_preference_are_shared_across_processes():
    upper = "Ar@upper"
    stepwise = RequestedReaction(f"e + {upper} -> Ar+ + 2 e", "ionization")
    penning = RequestedReaction(f"{upper} + Ne -> Ar + Ne+ + e", "penning_ionization")
    case = Case(
        "level evidence",
        ("Ar", "Ne"),
        supplies=("e", upper),
        reactions=(stepwise, penning),
        conditions=Conditions(collision_energy_eV=8, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    excited = next(state for state in stepwise.states if state.id == "Ar@upper")
    ionization = tuple(
        StateRecord(
            state.id,
            state,
            properties={"ionization_energy_eV": _prop(10, review_scope=("ionization_energy_eV",))},
        )
        for state in (candidate_state({"Ar": 1}, 0), candidate_state({"Ne": 1}, 0))
    )

    def with_levels(*levels, case=case):
        records = tuple(
            StateRecord(excited.id, excited, properties={"excitation_energy_eV": level})
            for level in levels
        )
        return analyze(case, EvidenceCatalog(state_records=(*records, *ionization))).evaluation

    observed = _prop(
        4,
        definition="level_energy_above_ground",
        provenance=SourceRef(provider="spectroscopy"),
        review_scope=("excitation_energy_eV",),
    )
    modeled = _prop(
        1, provenance=SourceRef(provider="model"), review_scope=("excitation_energy_eV",)
    )
    for wrong, requirement in (
        (replace(observed, definition="vertical"), "excitation_energy_eV.definition"),
        (replace(observed, definition="harmonic_fundamental"), "excitation_energy_eV.definition"),
        (
            replace(observed, formation_reference=FormationReference(temperature_K=298.15)),
            "excitation_energy_eV.formation_reference.temperature_K",
        ),
    ):
        invalid = with_levels(wrong)
        for reaction in (stepwise, penning):
            evidence = invalid.reaction_assessments[reaction.candidate.id]
            assert evidence["collision"].verdict == "unknown"
            assert any(item.quantity == requirement for item in evidence["collision"].requirements)
        assert (
            invalid.reaction_assessments[penning.candidate.id]["energy_relation"].verdict
            == "unknown"
        )
        assert (
            with_levels(observed, wrong).reaction_assessments
            == with_levels(observed).reaction_assessments
        )

    selection = DataSelection(
        targets={
            excited.id: {
                "excitation_energy_eV": QuantitySelection(
                    mode="prefer", providers=("spectroscopy",)
                )
            }
        }
    )
    preferred = with_levels(observed, modeled, case=replace(case, data_selection=selection))
    penning_claims = preferred.reaction_assessments[penning.candidate.id]
    assert penning_claims["energy_relation"].verdict == "fail"
    assert penning_claims["penning_collision"].verdict == "pass"
    for reaction in (stepwise, penning):
        rid = reaction.candidate.id
        assert quantity_payload(preferred, rid, "state_energy_difference_eV").value == 6
        assert preferred.reaction_assessments[rid]["collision"].verdict == "pass"


def test_close_spectroscopic_levels_cancel_before_energy_conversion():
    ground = candidate_state({"O": 2}, 0)
    lower, upper = (
        candidate_state(ground.composition, 0, "electronic", label=label, scope="level")
        for label in ("aJ2", "aJ3")
    )
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "excitation_energy_eV": Property(
                    value,
                    unit,
                    tier="reviewed",
                    related_state=ground.id,
                    definition="level_energy_above_ground",
                    review_scope=("excitation_energy_eV",),
                )
            },
        )
        for state, value, unit in (
            (lower, 7892.007997, "cm^-1"),
            (upper, 7900.524023, "cm-1"),
        )
    )
    collision = _reaction("rovibronic gap", ["e", lower.id], ["e", upper.id], process="excitation")
    # Two actual SWYT levels have a nominal difference of 8.516026 cm^-1.
    expected = energy_eV(8.516026, "cm^-1")
    result = _evaluate(collision, (ground, lower, upper), records, energy=expected)
    values = calculation_payloads(result, collision.id)
    assert values["collision_energy_margin_eV"].value == 0.0
    assert result.reaction_assessments[collision.id]["collision"].verdict == "pass"


def test_two_level_changes_keep_signed_gaps_independent_of_event_total():
    ground = candidate_state({"Ar": 1}, 1)
    lower, upper = (
        candidate_state(ground.composition, 1, "electronic", label=label, scope="level")
        for label in ("lower", "upper")
    )
    rotor = candidate_state({"H": 2}, 0)
    j1 = candidate_state(rotor.composition, 0, "rotational", label="J1", scope="level")
    states = (ground, lower, upper, rotor, j1)
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "excitation_energy_eV": _prop(
                    value, related_state=reference.id, review_scope=("excitation_energy_eV",)
                )
            },
        )
        for state, value, reference in ((lower, 2, ground), (upper, 5, ground), (j1, 1, rotor))
    )
    reaction = _reaction(
        "transfer",
        [upper.id, rotor.id],
        [lower.id, j1.id],
        "ion",
        "level_transfer",
        transformation={
            "kind": "two_level_transition",
            "initial": [upper.id, rotor.id],
            "final": [lower.id, j1.id],
        },
    )
    result = _evaluate(reaction, states, records)
    calculations = calculation_payloads(result, reaction.id)
    # Ar+'s fixed levels have a common reference without its neutral IE.
    # H2's reference offset does not identify a full initial rovibrational state.
    assert calculations["state_energy_difference_eV"].value == -2
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    assert calculations["level_gap_1_eV"].value == -3
    assert calculations["level_gap_2_eV"].value is None
    assert calculations["level_gap_1_eV"].inputs[0] == {
        "operation": "level_state_pair",
        "initial": upper.id,
        "final": lower.id,
    }
    assert [term["coefficient"] for term in calculations["level_gap_1_eV"].inputs[1:]] == [-1, 1]

    with_collider = replace(reaction, third_body="M")
    partial = _evaluate(with_collider, states, records)
    assert partial.reaction_assessments[reaction.id]["consistency"].verdict == "unknown"
    assert partial.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    partial_calculations = calculation_payloads(partial, reaction.id)
    for quantity in ("level_gap_1_eV", "level_gap_2_eV"):
        assert partial_calculations[quantity] == calculations[quantity]

    # The chosen direct event value does not tell us which participant gained
    # energy. Remove one of the ion offsets while retaining the rotor's gap.
    direct = ReactionRecord(
        "event-total",
        reaction.equation_key,
        "ion",
        "level_transfer",
        states,
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                4, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    selected = evaluate(
        CandidateSet({state.id: state for state in states}, {reaction.id: reaction}),
        EvidenceCatalog(records[1:], (direct,)),
        Conditions(collision_energy_eV=3, collision_energy_frame="com"),
        DataSelection(
            quantities={"state_energy_difference_eV": QuantitySelection(record=direct.id)}
        ),
        layers=(*Screening().layers, "collision"),
    )
    calculations = calculation_payloads(selected, reaction.id)
    assert calculations["state_energy_difference_eV"].value == 4
    assert calculations["level_gap_1_eV"].value is None
    assert calculations["level_gap_2_eV"].value is None


def test_collision_ionization_distinguishes_unique_and_ambiguous_collider_gaps():
    ground = candidate_state({"Ar": 1}, 0)
    upper = candidate_state(ground.composition, 0, "electronic", label="upper")
    ion = candidate_state(ground.composition, 1)
    gap = _reaction("argon-gap", [upper.id], [ground.id], "neutral", "level_transfer")
    relation = ReactionRecord(
        gap.id,
        gap.equation_key,
        gap.family,
        gap.process,
        (ground, upper),
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                -10, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    reaction = _reaction(
        "ionization",
        [ground.id, upper.id],
        [ground.id, ion.id, "e"],
        "neutral",
        "collision_ionization",
    )
    transfers_energy = {
        "kind": "collision_ionization",
        "parent": ground.id,
        "product": ion.id,
        "collider": upper.id,
        "collider_product": ground.id,
    }
    holds_level = {
        "kind": "collision_ionization",
        "parent": upper.id,
        "product": ion.id,
        "collider": ground.id,
    }
    possibilities = (
        ({}, None),
        (transfers_energy, -10),
        (holds_level, None),
        ({"kind": "alternatives", "alternatives": [transfers_energy, holds_level]}, None),
    )
    for transformation, expected in possibilities:
        evaluated = _evaluate(
            replace(reaction, transformation=transformation),
            (ground, upper, ion),
            relations=(relation,),
        )
        assert evaluated.reaction_assessments[reaction.id]["consistency"].verdict == "pass"
        local_gap = calculation_payloads(evaluated, reaction.id).get("level_gap_1_eV")
        if expected is None:
            assert local_gap is None
        else:
            assert local_gap is not None
            assert local_gap.value == expected


@pytest.mark.parametrize("with_mapping", [True, False])
def test_dissociative_quench_combines_a_direct_level_gap_and_d0(tmp_path, with_mapping):
    ground = candidate_state({"Ar": 1}, 0)
    excited = candidate_state(ground.composition, 0, "electronic", label="upper")
    h2, h = candidate_state({"H": 2}, 0), candidate_state({"H": 1}, 0)
    states = (ground, excited, h2, h)
    gap = _reaction("argon-gap", [excited.id], [ground.id], "neutral", "level_transfer")
    cut = _reaction("hydrogen-d0", [h2.id], [h.id, h.id], "neutral")
    relations = tuple(
        ReactionRecord(
            item.id,
            item.equation_key,
            item.family,
            item.process,
            endpoints,
            channel_scope="energy_relation",
            energy_properties={
                "delta_e_eV": _prop(
                    value, definition="products_minus_reactants", review_scope=("delta_e_eV",)
                )
            },
        )
        for item, value, endpoints in ((gap, -10, (ground, excited)), (cut, 4, (h2, h)))
    )
    case = Case(
        "quench",
        ("H2",),
        limits=Limits(max_depth=1),
        supplies=(excited.id,),
        conditions=Conditions(collision_energy_eV=0, collision_energy_frame="com"),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    analysis = analyze(case, EvidenceCatalog(reaction_records=relations))
    saved = document(analysis)
    row = next(
        item
        for item in saved["reactions"]
        if item["process"] == "dissociation_with_level_transfer"
        and {term["species"] for term in item["reactants"]} == {h2.id, excited.id}
        and {term["species"] for term in item["products"]} == {ground.id, h.id}
    )
    if not with_mapping:
        # Assess the same explicit final states with no generator role metadata.
        original = analysis.candidates.reactions[row["id"]]
        explicit = replace(original, transformation={}, origin="requested")
        evaluation = evaluate(
            CandidateSet(analysis.candidates.states, {explicit.id: explicit}),
            EvidenceCatalog(reaction_records=relations),
            case.conditions,
            layers=(*Screening().layers, "collision"),
        )
        assert evaluation.reaction_assessments[explicit.id]["consistency"].verdict == "pass"
        assert calculation_payloads(evaluation, explicit.id) == (
            calculation_payloads(analysis.evaluation, explicit.id)
        )
        return

    calculations = saved_quantities(saved, row["id"])
    assert calculations["level_gap_1_eV"]["value"] == -10
    event = calculations["state_energy_difference_eV"]
    assert event["value"] == -6
    assert event["inputs"][0] == {
        "request_key": DataRequest(row["id"], "level_gap_1_eV").key,
        "coefficient": 1.0,
    }
    assert event["inputs"][1]["record_id"] == cut.id
    assert row["assessments"]["collision"]["verdict"] == "unknown"
    listed = registered_records(saved, row["id"], "state_energy_difference_eV")["records"]
    assert {item["id"]: item["energy_role"] for item in listed} == {
        gap.id: "derived",
        cut.id: "derived",
    }
    assert all(item["energy_uses"][0]["status"] == "selected" for item in listed)
    event["inputs"][1]["quantity"] = "mass_amu"
    with pytest.raises(
        ValueError,
        match="calculated quantity|selected sources",
    ):
        validate_result(saved)

    measured_difference = ReactionRecord(
        "direct-quench",
        analysis.candidates.reactions[row["id"]].equation_key,
        "neutral",
        "dissociation_with_level_transfer",
        states,
        energy_properties={
            "delta_e_eV": _prop(
                -6, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    rerun = document(
        analyze(case, EvidenceCatalog(reaction_records=(*relations, measured_difference)))
    )
    by_id = {
        item["id"]: item
        for item in registered_records(rerun, row["id"], "state_energy_difference_eV")["records"]
    }
    assert by_id[measured_difference.id]["energy_role"] == "direct"
    assert by_id[measured_difference.id]["energy_properties"]["delta_e_eV"]["value"] == -6
    assert by_id[cut.id]["energy_uses"][0]["status"] == "alternative"

    conflicting_d0 = replace(
        relations[1],
        id="other-d0",
        energy_properties={
            "delta_e_eV": _prop(
                5, definition="products_minus_reactants", review_scope=("delta_e_eV",)
            )
        },
    )
    reaction = analysis.candidates.reactions[row["id"]]
    # A false alternate mapping cannot erase the level pair of a valid one.
    valid = reaction.transformation
    wrong = {**valid, "collider_product": excited.id}
    reaction = replace(
        reaction, transformation={"kind": "alternatives", "alternatives": [wrong, valid]}
    )
    conflict = _evaluate(reaction, states, relations=(*relations, conflicting_d0), energy=0)
    calculations = calculation_payloads(conflict, reaction.id)
    assert calculations["level_gap_1_eV"].value == -10
    event = calculations["state_energy_difference_eV"]
    assert event.value is None
    assert {item["value"] for item in event.alternatives} == {-6, -5}


def test_vertical_ie_does_not_replace_adiabatic_state_difference():
    neutral = candidate_state({"H": 2}, 0)
    ion = candidate_state({"H": 2}, 1)
    reaction = _reaction("ionize", ["e", neutral.id], ["e", "e", ion.id], process="ionization")
    record = StateRecord(
        neutral.id,
        neutral,
        properties={
            "ionization_energy_eV": _prop(
                12, definition="vertical", review_scope=("ionization_energy_eV",)
            )
        },
    )
    result = _evaluate(reaction, (neutral, ion), (record,), energy=11)
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"

    adiabatic = replace(
        record,
        properties={
            "ionization_energy_eV": _prop(
                10, definition="adiabatic", review_scope=("ionization_energy_eV",)
            )
        },
    )
    result = _evaluate(reaction, (neutral, ion), (adiabatic,), energy=11)
    assert quantity_payload(result, reaction.id, "state_energy_difference_eV").value == 10
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    wrong_pair = replace(
        adiabatic,
        properties={
            "ionization_energy_eV": _prop(
                10,
                definition="adiabatic",
                related_state="He+@ground",
                review_scope=("ionization_energy_eV",),
            )
        },
    )
    result = _evaluate(reaction, (neutral, ion), (wrong_pair,), energy=11)
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"


@pytest.mark.parametrize("name_alternative", [False, True])
def test_preferred_input_is_used_and_unselected_complete_value_remains_visible(name_alternative):
    neutral, ion = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 1}, 1)
    reaction = _reaction("IE", ["e", neutral.id], ["e", "e", ion.id], process="ionization")
    records = tuple(
        StateRecord(
            neutral.id,
            neutral,
            properties={
                "ionization_energy_eV": _prop(
                    value,
                    definition="atomic",
                    method=method,
                    related_state=ion.id if name_alternative and method == "calculated" else None,
                    review_scope=("ionization_energy_eV",),
                )
            },
        )
        for value, method in ((10, "measured"), (12, "calculated"))
    )
    result = evaluate(
        CandidateSet({s.id: s for s in (neutral, ion, electron_state())}, {reaction.id: reaction}),
        EvidenceCatalog(records),
        Conditions(collision_energy_eV=11, collision_energy_frame="com"),
        DataSelection(
            quantities={
                "ionization_energy_eV": QuantitySelection(methods=("measured", "calculated"))
            }
        ),
        layers=(*Screening().layers, "collision"),
    )
    difference = quantity_payload(result, reaction.id, "state_energy_difference_eV")
    assert difference.value == 10
    assert difference.inputs[0]["method"] == "measured"
    assert any(item["value"] == 12 for item in difference.alternatives)
    assert "collision_comparison" not in result.reaction_assessments[reaction.id]


@pytest.mark.parametrize("scale", [0.5, 2.0])
def test_scaled_net_equation_is_not_compared_to_one_collision_energy(scale):
    neutral, ion = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 1}, 1)
    reaction = _reaction("scaled", ["e", neutral.id], ["e", "e", ion.id], process="ionization")
    reaction = replace(
        reaction,
        reactants=tuple(Term(t.species, t.n * scale) for t in reaction.reactants),
        products=tuple(Term(t.species, t.n * scale) for t in reaction.products),
    )
    record = StateRecord(
        neutral.id,
        neutral,
        properties={
            "ionization_energy_eV": _prop(
                10, definition="atomic", review_scope=("ionization_energy_eV",)
            )
        },
    )
    result = _evaluate(reaction, (neutral, ion), (record,), energy=15)
    assert quantity_payload(result, reaction.id, "state_energy_difference_eV").value == 10 * scale
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"


def test_direct_reaction_value_does_not_hide_a_complete_transfer_cycle():
    rh, r = candidate_state({"Si": 1, "H": 4}, 0), candidate_state({"Si": 1, "H": 3}, 0)
    h, x, xh = (
        candidate_state({"H": 1}, 0),
        candidate_state({"F": 1}, 0),
        candidate_state({"F": 1, "H": 1}, 0),
    )
    reaction = _reaction("transfer", [rh.id, x.id], [r.id, xh.id], "neutral", "net_group_transfer")
    raw = [
        (reaction, 0),
        (_reaction("cut1", [rh.id], [r.id, h.id], "neutral"), 10),
        (_reaction("cut2", [xh.id], [x.id, h.id], "neutral"), 1),
    ]
    states = (rh, r, h, x, xh)
    relations = tuple(
        ReactionRecord(
            rr.id,
            rr.equation_key,
            "neutral",
            rr.process,
            states,
            energy_properties={
                "delta_e_eV": _prop(
                    v, definition="products_minus_reactants", review_scope=("delta_e_eV",)
                )
            },
        )
        for rr, v in raw
    )
    result = _evaluate(reaction, states, relations=relations, energy=20)
    delta = quantity_payload(result, reaction.id, "state_energy_difference_eV")
    assert delta.value is None
    assert {entry["value"] for entry in delta.alternatives} == {0, 9}
    margin = quantity_payload(result, reaction.id, "collision_energy_margin_eV")
    assert margin.value is None
    assert not margin.alternatives
    assert margin.requirements
    unmatched_preference = QuantitySelection(providers=("absent",))
    for policy in (
        QuantitySelection(),
        unmatched_preference,
        QuantitySelection(judge_by="reference", reference_selection=unmatched_preference),
    ):
        unresolved = evaluate(
            CandidateSet({s.id: s for s in states}, {reaction.id: reaction}),
            EvidenceCatalog(reaction_records=relations),
            Conditions(collision_energy_eV=20, collision_energy_frame="com"),
            DataSelection(quantities={"state_energy_difference_eV": policy}),
            layers=(*Screening().layers, "collision"),
        )
        assert quantity_payload(unresolved, reaction.id, "state_energy_difference_eV").value is None
        assert unresolved.reaction_assessments[reaction.id]["collision"].verdict == "unknown"
    selected = evaluate(
        CandidateSet({s.id: s for s in states}, {reaction.id: reaction}),
        EvidenceCatalog(reaction_records=relations),
        Conditions(collision_energy_eV=20, collision_energy_frame="com"),
        DataSelection(
            quantities={"state_energy_difference_eV": QuantitySelection(record="transfer")}
        ),
        layers=(*Screening().layers, "collision"),
    )
    delta = quantity_payload(selected, reaction.id, "state_energy_difference_eV")
    assert delta.value == 0
    assert any(entry["value"] == 9 for entry in delta.alternatives)

    direct = tuple(
        replace(
            relations[0],
            id=provider,
            energy_properties={
                "delta_e_eV": _prop(
                    value,
                    definition="products_minus_reactants",
                    provenance=SourceRef(provider=provider),
                    review_scope=("delta_e_eV",),
                ),
            },
        )
        for provider, value in (("first", 0), ("second", 9))
    )
    for providers in (("first", "second"), ("second", "first")):
        allowed = evaluate(
            CandidateSet({s.id: s for s in states}, {reaction.id: reaction}),
            EvidenceCatalog(reaction_records=direct),
            Conditions(collision_energy_eV=20, collision_energy_frame="com"),
            DataSelection(
                quantities={
                    "state_energy_difference_eV": QuantitySelection(
                        mode="only", providers=providers
                    )
                }
            ),
            layers=(*Screening().layers, "collision"),
        )
        comparison = quantity_payload(allowed, reaction.id, "state_energy_difference_eV")
        assert comparison.value is None
        assert {entry["value"] for entry in comparison.alternatives} == {0, 9}


@pytest.mark.parametrize(
    ("incoming", "verdict", "margins"),
    [(3.0, "fail", {-2.0, -1.0}), (4.5, "unknown", {-0.5, 0.5}), (6.0, "pass", {1.0, 2.0})],
)
def test_endpoint_alternatives_decide_collision_without_a_point_value(
    tmp_path: Path, incoming: float, verdict: str, margins: set[float]
):
    request = RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    states = (candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0))
    sources = (
        ("model-a", 4.0, "calculated"),
        ("model-b", 5.0, "calculated"),
        ("experimental", 8.0, "measured"),
    )
    records = tuple(
        ReactionRecord(
            source,
            request.candidate.equation_key,
            request.candidate.family,
            request.candidate.process,
            states,
            channel_scope="energy_relation",
            candidate_scope="reference_only",
            energy_properties={
                "delta_e_eV": _prop(
                    value,
                    definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                    method=method,
                    provenance=SourceRef(provider=source),
                    review_scope=("delta_e_eV",),
                ),
            },
        )
        for source, value, method in sources
    )
    case = Case(
        "compare admissible calculations",
        ("F2",),
        Conditions(collision_energy_eV=incoming, collision_energy_frame="com"),
        supplies=("e",),
        limits=Limits(max_depth=1, max_atoms=2),
        reactions=(request,),
        data_selection=DataSelection(
            quantities={
                "state_energy_difference_eV": QuantitySelection(
                    mode="only", providers=("model-a", "model-b")
                )
            }
        ),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    catalog = EvidenceCatalog(reaction_records=records)
    analysis = analyze(case, catalog)
    reordered = analyze(
        replace(
            case, screening=replace(case.screening, layers=tuple(reversed(case.screening.layers)))
        ),
        catalog,
    )
    assert reordered.evaluation.reaction_assessments == analysis.evaluation.reaction_assessments
    assert {key: value.document() for key, value in reordered.quantity_results.items()} == {
        key: value.document() for key, value in analysis.quantity_results.items()
    }
    written = write(tmp_path, analysis)
    saved = read(tmp_path, verify_views=True)
    assert saved == written
    reaction = next(item for item in saved["reactions"] if item["id"] == request.candidate.id)
    energy = reaction["assessments"]["collision"]
    assert energy["verdict"] == verdict
    assert reaction["assessments"]["collision_comparison"]["verdict"] == verdict
    assert bool(energy["requirements"]) == (verdict == "unknown")
    if verdict == "unknown":
        assert energy["requirements"][0]["responsibility"] == "source_selection"
    assert f"[{min(margins):g}, {max(margins):g}] eV" in energy["message"]
    calculations = saved_quantities(saved, reaction["id"])
    difference = saved["quantity_results"][
        DataRequest(
            reaction["id"], "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
        ).key
    ]
    margin = calculations["collision_energy_margin_eV"]
    assert difference["value"] is None
    assert margin["value"] is None
    assert {entry["value"] for entry in difference["alternatives"]} == {4.0, 5.0, 8.0}
    assert {entry["value"] for entry in margin["alternatives"]} == margins
    assert {term["record_id"] for entry in margin["alternatives"] for term in entry["inputs"]} == {
        "model-a",
        "model-b",
    }
    offers = registered_records(saved, reaction["id"], "state_energy_difference_eV", detail=True)[
        "records"
    ]
    assert {record["id"] for record in offers} == {"model-a", "model-b", "experimental"}


@pytest.mark.parametrize(
    ("values", "energy", "verdict"),
    [
        ((4.0 - 5e-10, 4.0 + 5e-10), 4.0, "unknown"),
        ((4.0 - 5e-10, 4.0 + 5e-10), 6.0, "pass"),
        ((4.0, 4.000000000000001), 4.0, "pass"),  # Adjacent floating-point energies.
    ],
)
def test_nearby_endpoint_estimates_cannot_choose_collision_side_by_source_id(
    values: tuple[float, float], energy: float, verdict: str
):
    f2, f = candidate_state({"F": 2}, 0), candidate_state({"F": 1}, 0)
    reaction = _reaction("split", ["e", f2.id], ["e", f.id, f.id])
    for ordered in (values, values[::-1]):
        relations = tuple(
            ReactionRecord(
                name,
                reaction.equation_key,
                reaction.family,
                reaction.process,
                (f2, f),
                energy_properties={
                    "delta_e_eV": _prop(
                        value,
                        definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
                        review_scope=("delta_e_eV",),
                    )
                },
            )
            for name, value in zip(("model-a", "model-b"), ordered, strict=True)
        )
        result = _evaluate(reaction, (f2, f), relations=relations, energy=energy)
        assert result.reaction_assessments[reaction.id]["collision"].verdict == verdict
        calculations = calculation_payloads(result, reaction.id)
        assert _total_difference(result, reaction.id).value in values
        margin = calculations["collision_energy_margin_eV"]
        if verdict == "unknown":
            assert margin.value is None
            assert {entry["inputs"][0]["record_id"] for entry in margin.alternatives} == {
                "model-a",
                "model-b",
            }
        else:
            assert margin.value is not None


@pytest.mark.parametrize(("energy", "verdict"), [(1.5, "fail"), (2.0, "unknown")])
def test_fixed_single_product_compares_exact_balance_for_each_estimate(energy, verdict):
    h, f, hf = (
        candidate_state({"H": 1}, 0),
        candidate_state({"F": 1}, 0),
        candidate_state({"H": 1, "F": 1}, 0),
    )
    reaction = _reaction(
        "capture",
        [h.id, f.id],
        [hf.id],
        "neutral",
        "association",
        stabilization="isolated",
    )
    relations = tuple(
        ReactionRecord(
            f"method-{value}",
            reaction.equation_key,
            reaction.family,
            reaction.process,
            (h, f, hf),
            stabilization="isolated",
            energy_properties={
                "delta_e_eV": _prop(
                    value, definition=TOTAL_INTERNAL_STATE_DIFFERENCE, review_scope=("delta_e_eV",)
                )
            },
        )
        for value in (1.0, 2.0)
    )
    result = _evaluate(reaction, (h, f, hf), relations=relations, energy=energy)
    assert result.reaction_assessments[reaction.id]["collision"].verdict == verdict


def test_collision_mass_keeps_selection_review_and_missing_responsibilities():
    neutral = candidate_state({"Ar": 1}, 0)
    source = StateRecord(
        neutral.id,
        neutral,
        properties={
            "ionization_energy_eV": _prop(
                15, definition="atomic", review_scope=("ionization_energy_eV",)
            ),
        },
    )
    known = replace(
        source,
        properties=source.properties
        | {
            "mass_amu": Property(40, "u", tier="reviewed", review_scope=("mass_amu",)),
        },
    )
    unreviewed = replace(
        known,
        properties=known.properties
        | {
            "mass_amu": Property(40, "u", review_scope=("mass_amu",)),
        },
    )
    request = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    case = Case(
        "lab Ar",
        ("Ar",),
        Conditions(electron_energy_eV=17, target_at_rest=True),
        supplies=("e",),
        reactions=(request,),
        limits=Limits(max_depth=1, max_atoms=1),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    restriction = DataSelection(
        targets={neutral.id: {"mass_amu": QuantitySelection(record="absent")}}
    )
    for record, selection, responsibility in (
        (source, DataSelection(), "source_information"),
        (unreviewed, DataSelection(), "source_review"),
        (known, restriction, "source_selection"),
        (known, DataSelection(), None),
    ):
        result = analyze(replace(case, data_selection=selection), EvidenceCatalog((record,)))
        margin = quantity_payload(
            result.evaluation, request.candidate.id, "collision_energy_margin_eV"
        )
        if responsibility is None:
            assert margin.status == "computed"
        else:
            assert margin.status == "unavailable"
            assert [
                (item.target, item.quantity, item.responsibility) for item in margin.requirements
            ] == [
                (neutral.id, "mass_amu", responsibility),
            ]


def test_pa_and_gb_are_separate_finite_temperature_outputs_not_collision_inputs():
    h2, h3 = candidate_state({"H": 2}, 0), candidate_state({"H": 3}, 1)
    nh3, nh4 = candidate_state({"N": 1, "H": 3}, 0), candidate_state({"N": 1, "H": 4}, 1)
    reference = FormationReference(298.15, standard_pressure_Pa=100000)
    records = tuple(
        StateRecord(
            base.id,
            base,
            properties={
                "proton_affinity_eV": _prop(
                    pa,
                    related_state=adduct.id,
                    formation_reference=reference,
                    review_scope=("proton_affinity_eV",),
                ),
                "gas_basicity_eV": _prop(
                    gb,
                    related_state=adduct.id,
                    formation_reference=reference,
                    review_scope=("gas_basicity_eV",),
                ),
            },
        )
        for base, adduct, pa, gb in ((h2, h3, 4.0, 3.0), (nh3, nh4, 8.0, 6.0))
    )
    reaction = _reaction("PT", [h3.id, nh3.id], [h2.id, nh4.id], "ion", "net_group_transfer")
    requested = ("proton_transfer_delta_h_eV", "proton_transfer_delta_g_eV")
    result = _evaluate(reaction, (h2, h3, nh3, nh4), records, energy=0, quantities=requested)
    calculations = calculation_payloads(result, reaction.id)
    assert calculations["proton_transfer_delta_h_eV"].value == -4
    assert calculations["proton_transfer_delta_g_eV"].value == -3
    assert calculations["state_energy_difference_eV"].value is None
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"

    missing_pressure = tuple(
        replace(
            record,
            properties={
                **record.properties,
                "gas_basicity_eV": replace(
                    record.properties["gas_basicity_eV"],
                    formation_reference=FormationReference(298.15),
                ),
            },
        )
        for record in records
    )
    result = _evaluate(
        reaction, (h2, h3, nh3, nh4), missing_pressure, energy=0, quantities=requested
    )
    assert quantity_payload(result, reaction.id, "proton_transfer_delta_h_eV").value == -4
    gb = quantity_payload(result, reaction.id, "proton_transfer_delta_g_eV")
    assert gb.value is None
    assert gb.requirements[0].quantity.endswith("standard_pressure_Pa")

    partial = _evaluate(
        reaction,
        (h2, h3, nh3, nh4),
        records[:1],
        energy=0,
        quantities=("proton_transfer_delta_h_eV",),
    )
    pa = quantity_payload(partial, reaction.id, "proton_transfer_delta_h_eV")
    assert pa.status == "unavailable"
    (missing,) = pa.requirements
    assert (missing.responsibility, missing.target, missing.quantity) == (
        "source_information",
        nh3.id,
        "proton_affinity_eV",
    )
    assert nh4.id in missing.reason


def test_missing_affinities_remain_actionable_after_public_save_and_projection(tmp_path):
    request = RequestedReaction("H3+ + NH3 -> H2 + NH4+", "net_group_transfer")
    case = Case(
        "missing conjugate-pair quantities",
        ("H2", "NH3"),
        supplies=("H3+",),
        reactions=(request,),
        screening=Screening(
            families=("ion",),
            processes=("net_group_transfer",),
            layers=(*Screening().layers, "collision"),
        ),
        limits=Limits(max_atoms=5, max_depth=1),
    )
    analysis = analyze(case, EvidenceCatalog())
    expected_pairs = {"H2@ground": "H3+@ground", "H3N@ground": "H4N+@ground"}
    for output, quantity in (
        ("proton_transfer_delta_h_eV", "proton_affinity_eV"),
        ("proton_transfer_delta_g_eV", "gas_basicity_eV"),
    ):
        result = analysis.query(DataRequest(request.candidate.id, output)).document()
        assert result["status"] == "unavailable"
        assert {
            item["target"]: item["related_state"] for item in result["requirements"]
        } == expected_pairs
        assert all(
            DataRequest(**item["data_request"])
            == DataRequest(item["target"], quantity, related_state=item["related_state"])
            for item in result["requirements"]
        )

    write(tmp_path, analysis)
    saved = read(tmp_path, verify_views=True)
    reaction = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    assert reaction["assessments"]["conservation"]["verdict"] == "pass"
    assert reaction["assessments"]["consistency"]["verdict"] == "pass"
    work = needs.build(saved, detail=True)["work_details"]
    assert {
        (item["target"], item["quantity"], item.get("related_state"))
        for item in work
        if item["quantity"] in {"proton_affinity_eV", "gas_basicity_eV"}
    } == {
        (base, quantity, acid)
        for base, acid in expected_pairs.items()
        for quantity in ("proton_affinity_eV", "gas_basicity_eV")
    }


def test_proton_transfer_preserves_conflicting_records_and_independent_conditions():
    h2, h3 = candidate_state({"H": 2}, 0), candidate_state({"H": 3}, 1)
    nh3, nh4 = candidate_state({"N": 1, "H": 3}, 0), candidate_state({"N": 1, "H": 4}, 1)
    records = tuple(
        StateRecord(
            base.id,
            base,
            record_id=record_id,
            properties={
                "proton_affinity_eV": _prop(
                    pa,
                    related_state=adduct.id,
                    formation_reference=FormationReference(298.15),
                    review_scope=("proton_affinity_eV",),
                ),
                "gas_basicity_eV": _prop(
                    gb,
                    related_state=adduct.id,
                    formation_reference=FormationReference(310, standard_pressure_Pa=100000),
                    review_scope=("gas_basicity_eV",),
                ),
            },
        )
        for base, adduct, record_id, pa, gb in (
            (h2, h3, "hydrogen", 4, 3),
            (nh3, nh4, "ammonia-first", 8, 6),
            (nh3, nh4, "ammonia-second", 9, 6),
        )
    )
    case = Case(
        "finite-temperature transfer",
        ("H2", "NH3"),
        supplies=(h3.id,),
        limits=Limits(max_depth=1, max_atoms=5),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    catalog = EvidenceCatalog(
        state_records=(
            *records,
            *(
                StateRecord(state.id, state, candidate_scope="nominate")
                for state in (h2, h3, nh3, nh4)
            ),
        )
    )

    def transfer(request):
        analysis = analyze(request, catalog)
        target = next(
            channel.id
            for channel in analysis.candidates.reactions.values()
            if channel.process == "net_group_transfer"
            and {term.species for term in channel.reactants} == {h3.id, nh3.id}
            and {term.species for term in channel.products} == {h2.id, nh4.id}
        )
        for quantity in (
            "proton_transfer_delta_h_eV",
            "proton_transfer_delta_g_eV",
            "state_energy_difference_eV",
        ):
            analysis.query(
                DataRequest(target, quantity), selection=request.data_selection
            ).document()
        payload = document(analysis)
        row = next(
            row
            for row in payload["reactions"]
            if row["process"] == "net_group_transfer"
            and {term["species"] for term in row["reactants"]} == {h3.id, nh3.id}
            and {term["species"] for term in row["products"]} == {h2.id, nh4.id}
        )
        return payload, row

    saved, row = transfer(case)
    result = saved_quantities(saved, row["id"])
    pa = result["proton_transfer_delta_h_eV"]
    assert pa["status"] == "unavailable"
    assert pa["requirements"][0]["responsibility"] == "source_selection"
    assert {item["value"] for item in pa["alternatives"]} == {-4, -5}
    assert all(
        [term["coefficient"] for term in item["inputs"]] == [1, -1] for item in pa["alternatives"]
    )
    assert result["proton_transfer_delta_g_eV"]["value"] == -3
    assert result["state_energy_difference_eV"]["value"] is None
    pa_sources = registered_records(saved, row["id"], "proton_affinity_eV")["records"]
    assert {item["record_id"] for item in pa_sources} == {
        "hydrogen",
        "ammonia-first",
        "ammonia-second",
    }
    assert all(set(item["properties"]) == {"proton_affinity_eV"} for item in pa_sources)
    assert all(use["status"] == "alternative" for item in pa_sources for use in item["energy_uses"])

    selection = DataSelection(
        targets={nh3.id: {"proton_affinity_eV": QuantitySelection(record="ammonia-first")}}
    )
    saved, row = transfer(replace(case, data_selection=selection))
    result = saved_quantities(saved, row["id"])
    pa = result["proton_transfer_delta_h_eV"]
    assert pa["value"] == -4
    assert [item["value"] for item in pa["alternatives"]] == [-5]
    assert pa["conditions"]["proton_transfer_delta_h_reference_temperature_K"] == 298.15
    assert (
        result["proton_transfer_delta_g_eV"]["conditions"][
            "proton_transfer_delta_g_reference_temperature_K"
        ]
        == 310
    )
    assert (
        result["proton_transfer_delta_g_eV"]["conditions"][
            "proton_transfer_delta_g_standard_pressure_Pa"
        ]
        == 100000
    )
    assert row["assessments"]["collision"]["verdict"] == "unknown"


@pytest.mark.parametrize(
    ("stabilization", "verdict", "work"),
    [
        ("isolated", "fail", None),
        ("radiative", "pass", None),
        ("unspecified", "unknown", ("source_information", "capture_energy_exchange")),
        ("collisional", "unknown", ("external_models", "collision_stabilization_model")),
    ],
)
def test_capture_distinguishes_declared_exchange_from_an_unsupported_model(
    stabilization, verdict, work
):
    fluorine, anion = candidate_state({"F": 1}, 0), candidate_state({"F": 1}, -1)
    record = StateRecord(
        fluorine.id,
        fluorine,
        properties={
            "electron_affinity_eV": _prop(
                3, definition="atomic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    reaction = _reaction(
        "capture",
        ["e", fluorine.id],
        [anion.id],
        process="attachment",
        stabilization=stabilization,
    )
    result = _evaluate(reaction, (fluorine, anion), (record,), energy=5)
    calculations = calculation_payloads(result, reaction.id)
    assert calculations["state_energy_difference_eV"].value == -3
    margin = calculations["collision_energy_margin_eV"]
    energy = result.reaction_assessments[reaction.id]["collision"]
    assert energy.verdict == verdict
    if work is None:
        assert margin.value == 8
        assert not energy.requirements
    else:
        assert margin.status == "unavailable"
        (requirement,) = energy.requirements
        assert (requirement.responsibility, requirement.quantity) == work
        assert margin.requirements == energy.requirements


def test_nonbinding_or_zero_ea_does_not_create_a_ground_anion_energy_anchor():
    neutral, anion = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 1}, -1)
    reaction = _reaction(
        "capture", ["e", neutral.id], [anion.id], process="attachment", stabilization="isolated"
    )
    positive = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": _prop(
                1, definition="atomic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    unbound = replace(
        positive,
        properties={
            "electron_affinity_eV": Property(
                None,
                "eV",
                tier="reviewed",
                definition="atomic",
                qualifier="unbound",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    for records in (
        (positive, unbound),
        (
            replace(
                positive,
                properties={
                    "electron_affinity_eV": _prop(
                        0, definition="atomic", review_scope=("electron_affinity_eV",)
                    )
                },
            ),
        ),
    ):
        result = _evaluate(reaction, (neutral, anion), records, energy=0)
        assert quantity_payload(result, reaction.id, "state_energy_difference_eV").value is None
        assert result.reaction_assessments[reaction.id]["collision"].verdict == "unknown"


@pytest.mark.parametrize("route", ["formation", "direct"])
@pytest.mark.parametrize(("stabilization", "allowed_input"), [("isolated", 0), ("radiative", 1)])
def test_formal_energy_does_not_establish_a_bound_capture_endpoint(
    route, stabilization, allowed_input
):
    neutral, anion = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 1}, -1)
    capture = _reaction(
        "formal_capture",
        ["e", neutral.id],
        [anion.id],
        process="attachment",
        stabilization=stabilization,
    )
    reference = FormationReference(0, "standard_elements")
    formation = (
        tuple(
            StateRecord(
                state.id,
                state,
                properties={
                    "enthalpy_formation_eV": _prop(
                        0, formation_reference=reference, review_scope=("enthalpy_formation_eV",)
                    )
                },
            )
            for state in (neutral, anion)
        )
        if route == "formation"
        else ()
    )
    direct = (
        (
            ReactionRecord(
                "formal_energy",
                capture.equation_key,
                capture.family,
                capture.process,
                (neutral, anion),
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        0, definition="products_minus_reactants", review_scope=("delta_e_eV",)
                    )
                },
            ),
        )
        if route == "direct"
        else ()
    )
    negative_ea = StateRecord(
        neutral.id,
        neutral,
        record_id="negative_ea",
        properties={
            "electron_affinity_eV": _prop(
                -1, definition="atomic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    qualitative_nonbinding = replace(
        negative_ea,
        record_id="electron_nonbinding",
        properties={
            "electron_affinity_eV": _prop(
                None,
                qualifier="unbound",
                definition="atomic",
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    confirmed_state = StateRecord(
        anion.id,
        anion,
        existence="confirmed",
        existence_source="observed identity, independent of electron binding",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    for assertions in (
        (negative_ea,),
        (qualitative_nonbinding,),
        (negative_ea, confirmed_state),
        (),
    ):
        result = _evaluate(
            capture, (neutral, anion), (*formation, *assertions), direct, energy=allowed_input
        )
        calculations = calculation_payloads(result, capture.id)
        assert calculations["state_energy_difference_eV"].value == 0
        assert calculations["collision_energy_margin_eV"].value == allowed_input
        energy = result.reaction_assessments[capture.id]["collision"]
        assert energy.verdict == "unknown"
        assert energy.dependencies
        claims = result.state_assessments[anion.id]
        assert claims["state"].proposition == "state_existence_support"
        assert claims["electron_binding"].verdict != "pass"
        assert all(key in result.state_assessments[state] for state, key in energy.dependencies)
        if assertions:
            assert {need.responsibility for need in energy.requirements} == {"external_models"}
    # A decisive energy mismatch remains a failure, irrespective of missing binding.
    result = _evaluate(capture, (neutral, anion), formation, direct, energy=1 - allowed_input)
    assert (
        quantity_payload(result, capture.id, "collision_energy_margin_eV").value
        == 1 - allowed_input
    )
    assert result.reaction_assessments[capture.id]["collision"].verdict == "fail"


def test_bound_endpoint_applicability_is_not_a_global_existence_gate():
    neutral, anion = candidate_state({"Ar": 1}, 0), candidate_state({"Ar": 1}, -1)
    detachment = _reaction("formal_detachment", ["e", anion.id], ["e", "e", neutral.id])
    reference = FormationReference(0, "standard_elements")
    formation = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "enthalpy_formation_eV": _prop(
                    value, formation_reference=reference, review_scope=("enthalpy_formation_eV",)
                )
            },
        )
        for state, value in ((neutral, 1), (anion, 0))
    )
    lifetime = StateRecord(anion.id, anion, lifetime_s=1e-9, review_scope=("state_existence",))
    for assertions in ((), (lifetime,)):
        result = _evaluate(detachment, (neutral, anion), (*formation, *assertions), energy=2)
        assert result.reaction_assessments[detachment.id]["collision"].verdict == "pass"
    negative_ea = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": _prop(
                -1, definition="atomic", review_scope=("electron_affinity_eV",)
            )
        },
    )
    result = _evaluate(detachment, (neutral, anion), (*formation, negative_ea), energy=2)
    assert quantity_payload(result, detachment.id, "state_energy_difference_eV").value == 1
    assert quantity_payload(result, detachment.id, "collision_energy_margin_eV").value == 1
    assert result.reaction_assessments[detachment.id]["collision"].verdict == "unknown"
    # A canceled spectator does not demand its binding to decide energy identity.
    elastic = _reaction("identity", ["e", anion.id], ["e", anion.id], process="elastic")
    result = _evaluate(elastic, (neutral, anion), (negative_ea,), energy=2)
    assert result.reaction_assessments[elastic.id]["collision"].verdict == "pass"


def test_detachment_and_cid_do_not_pass_from_particle_counts_alone():
    fm, f, fp = (candidate_state({"F": 1}, q) for q in (-1, 0, 1))
    ar = candidate_state({"Ar": 1}, 0)
    arp = candidate_state({"Ar": 1}, 1)
    candidates = CandidateSet({s.id: s for s in (fm, f, fp, ar, arp, electron_state())}, {})
    wrong = _reaction(
        "wrong", [fm.id, ar.id], [fm.id, "e", arp.id], "ion", "collisional_detachment"
    )
    # The anion is unchanged; another particle loses an electron. Even a
    # separately balanced variant must not acquire the detachment label.
    assert consistency_claim(wrong, candidates).verdict == "fail"
    single = _reaction("elastic", [ar.id], [ar.id], "neutral", "elastic")
    assert consistency_claim(single, candidates).verdict == "fail"


@pytest.mark.parametrize(("unit", "value"), [("cm-1", 1000.0), ("Hz", 299792458.0 * 100000.0)])
def test_energy_units_keep_wavenumber_and_frequency_distinct(unit, value):
    from reactgen.units import energy_eV

    assert energy_eV(value, unit) == pytest.approx(0.12398419843320026)


@pytest.mark.parametrize("source_quantity", ["excitation_energy_eV", "enthalpy_formation_eV"])
def test_term_reference_origin_is_retained_without_becoming_an_actual_level_gap(
    tmp_path, source_quantity
):
    base = parse_state_id("N2")
    term = parse_state_id("N2(A)")
    component = parse_state_id("N2(A, v=1, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    upper = parse_state_id("N2(B, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                source_quantity: _prop(
                    value,
                    definition=(
                        "adiabatic_0k_term_gap" if state == term else "level_energy_above_ground"
                    )
                    if source_quantity == "excitation_energy_eV"
                    else None,
                    related_state=base.id if source_quantity == "excitation_energy_eV" else None,
                    formation_reference=FormationReference(0, "standard_elements"),
                    review_scope=(source_quantity,),
                )
            },
        )
        for state, value in ((term, 1.0), (component, 1.75), (upper, 2.0))
    )
    for initial, expected_reference, expected_actual, verdict in (
        (term, 1.0, None, "unknown"),
        (component, 0.25, 0.25, "pass"),
    ):
        requested = RequestedReaction(f"e + {initial.id} -> e + {upper.id}", "level_transfer")
        result = analyze(
            Case(
                "reference origin and actual level energy",
                ("N2",),
                supplies=("e", initial.id),
                reactions=(requested,),
                conditions=Conditions(collision_energy_eV=0.5, collision_energy_frame="com"),
                limits=Limits(max_depth=1, max_atoms=2),
                screening=Screening(
                    families=("electron",),
                    processes=("level_transfer",),
                    layers=("energy", "collision"),
                ),
            ),
            EvidenceCatalog(state_records=records),
        )
        reference = result.query(DataRequest(requested.candidate.id, "state_energy_difference_eV"))
        actual = result.query(
            DataRequest(
                requested.candidate.id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            )
        )
        assert reference.document()["value"] == pytest.approx(expected_reference)
        assert actual.document()["value"] == (
            None if expected_actual is None else pytest.approx(expected_actual)
        )
        assert (
            result.evaluation.reaction_assessments[requested.candidate.id]["collision"].verdict
            == verdict
        )
        saved = write(tmp_path / initial.state.scope, result)
        assert read(tmp_path / initial.state.scope, verify_views=True) == saved
        margin_request = DataRequest(
            requested.candidate.id,
            "collision_energy_margin_eV",
            conditions={"collision_energy_eV": 0.5, "collision_energy_frame": "com"},
        )
        margin = result.query(margin_request).document()
        assert {
            row["definition"]
            for row in margin["dependency_requests"]
            if row["quantity"] == "state_energy_difference_eV"
        } == {TOTAL_INTERNAL_STATE_DIFFERENCE}


@pytest.mark.parametrize("include_origin", [False, True])
@pytest.mark.parametrize("reverse_records", [False, True])
def test_explicit_full_term_event_is_independent_of_reference_origins_and_input_order(
    tmp_path, include_origin, reverse_records
):
    base, term = parse_state_id("N2"), parse_state_id("N2(A)")
    upper = parse_state_id("N2(B, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    requested = RequestedReaction(f"e + {term.id} -> e + {upper.id}", "level_transfer")
    full = ReactionRecord(
        "complete event difference",
        requested.candidate.equation_key,
        requested.candidate.family,
        requested.process,
        requested.states,
        channel_scope="energy_relation",
        energy_properties={
            "delta_e_eV": _prop(
                0.25, definition=TOTAL_INTERNAL_STATE_DIFFERENCE, review_scope=("delta_e_eV",)
            )
        },
    )
    states = []
    if include_origin:
        for state, value, definition in (
            (term, 1, "adiabatic_0k_term_gap"),
            (upper, 2, "level_energy_above_ground"),
        ):
            states.append(
                StateRecord(
                    state.id,
                    state,
                    properties={
                        "excitation_energy_eV": _prop(
                            value,
                            definition=definition,
                            related_state=base.id,
                            formation_reference=FormationReference(0),
                            review_scope=("excitation_energy_eV",),
                        )
                    },
                )
            )
    if reverse_records:
        unrelated = parse_state_id("N2(C)")
        states.append(
            StateRecord(
                unrelated.id,
                unrelated,
                properties={
                    "excitation_energy_eV": _prop(
                        9,
                        definition="adiabatic_0k_term_gap",
                        related_state=base.id,
                        formation_reference=FormationReference(0),
                        review_scope=("excitation_energy_eV",),
                    )
                },
            )
        )
        states.reverse()
    result = analyze(
        Case(
            "independent full event declaration",
            ("N2",),
            supplies=("e", term.id),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=0.5, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            screening=Screening(
                families=("electron",),
                processes=("level_transfer",),
                layers=("energy", "collision"),
            ),
        ),
        EvidenceCatalog(state_records=tuple(states), reaction_records=(full,)),
    )
    actual = result.query(
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    )
    assert actual.document()["value"] == 0.25
    assert not actual.document()["alternatives"]
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["collision"].verdict
        == "pass"
    )
    reference_request = DataRequest(requested.candidate.id, "state_energy_difference_eV")
    before_reference_query = document(result)
    row = next(
        item for item in before_reference_query["reactions"] if item["id"] == requested.candidate.id
    )
    unrequested_work = needs.build(before_reference_query, detail=True, reactions=[row])
    assert not any(
        affected["id"] == reference_request.key
        for task in unrequested_work["data_completion"]
        for affected in task["affected"]
    )
    reference = result.query(reference_request)
    assert reference.document()["value"] == (1.0 if include_origin else None)
    saved = write(tmp_path / "result", result)
    assert read(tmp_path / "result", verify_views=True) == saved
    saved_actual = saved["quantity_results"][actual.request.key]
    assert saved_actual["request"]["definition"] == TOTAL_INTERNAL_STATE_DIFFERENCE
    assert saved["quantity_results"][reference.request.key]["request"].get("definition") is None


@pytest.mark.parametrize("both_internal", [False, True])
def test_two_term_internal_changes_do_not_become_a_reference_origin_cycle(both_internal):
    n2, n2_upper = parse_state_id("N2"), parse_state_id("N2(A)")
    co, co_upper = parse_state_id("CO"), parse_state_id("CO(B)")
    records = []
    for initial, final, value, definition in (
        (n2_upper, n2, -0.2, TOTAL_INTERNAL_STATE_DIFFERENCE),
        (
            co_upper,
            co,
            -0.3,
            TOTAL_INTERNAL_STATE_DIFFERENCE if both_internal else "products_minus_reactants",
        ),
    ):
        source = RequestedReaction(f"{initial.id} -> {final.id}", "level_transfer")
        records.append(
            ReactionRecord(
                initial.id,
                source.candidate.equation_key,
                source.candidate.family,
                source.process,
                source.states,
                channel_scope="energy_relation",
                energy_properties={
                    "delta_e_eV": _prop(
                        value,
                        definition=definition,
                        formation_reference=FormationReference(0),
                        review_scope=("delta_e_eV",),
                    )
                },
            )
        )
    requested = RequestedReaction(
        f"{n2_upper.id} + {co_upper.id} -> {n2.id} + {co.id}", "level_transfer"
    )
    result = analyze(
        Case(
            "two internal changes",
            ("N2", "CO"),
            supplies=(n2_upper.id, co_upper.id),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=0.5, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            screening=Screening(
                families=("neutral",), processes=("level_transfer",), layers=("energy", "collision")
            ),
        ),
        EvidenceCatalog(reaction_records=tuple(records)),
    )
    reference = result.query(DataRequest(requested.candidate.id, "state_energy_difference_eV"))
    internal = result.query(
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    )
    assert reference.document()["value"] is None
    assert internal.document()["value"] == (pytest.approx(-0.5) if both_internal else None)
    assert result.evaluation.reaction_assessments[requested.candidate.id]["collision"].verdict == (
        "pass" if both_internal else "unknown"
    )


@pytest.mark.parametrize("exhaustive", [False, True])
def test_term_members_bound_actual_energy_only_with_reviewed_exhaustive_membership(exhaustive):
    from reactgen.model import GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER

    base, term = parse_state_id("N2"), parse_state_id("N2(A)")
    members = tuple(
        parse_state_id(f"N2(A, v={v}, J=1, e, +, hundb:Fi=1, hundb:N=1)") for v in (0, 1)
    )
    upper = parse_state_id("N2(B, v=0, J=1, e, +, hundb:Fi=1, hundb:N=1)")
    records = [
        StateRecord(
            "membership",
            term,
            members=tuple(s.id for s in members),
            tier="reviewed",
            review_scope=("state_membership_complete",) if exhaustive else (),
        )
    ]
    for state, value in ((term, 1.0), (members[0], 1.5), (members[1], 1.75), (upper, 2.0)):
        records.append(
            StateRecord(
                state.id,
                state,
                properties={
                    "excitation_energy_eV": _prop(
                        value,
                        definition="adiabatic_0k_term_gap"
                        if state == term
                        else "level_energy_above_ground",
                        related_state=base.id,
                        formation_reference=FormationReference(0),
                        review_scope=("excitation_energy_eV",),
                    )
                },
            )
        )
    requested = RequestedReaction(f"e + {term.id} -> e + {upper.id}", "level_transfer")
    result = analyze(
        Case(
            "term membership bounds",
            ("N2",),
            supplies=("e", term.id),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=0.6, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            screening=Screening(
                families=("electron",),
                processes=("level_transfer",),
                layers=("energy", "collision"),
            ),
        ),
        EvidenceCatalog(state_records=tuple(records)),
    )
    assert result.evaluation.reaction_assessments[requested.candidate.id]["collision"].verdict == (
        "pass" if exhaustive else "unknown"
    )
    reference = result.query(DataRequest(requested.candidate.id, "state_energy_difference_eV"))
    assert reference.document()["value"] == 1.0
    for quantity, expected in ((GROUP_ENERGY_LOWER, 0.25), (GROUP_ENERGY_UPPER, 0.5)):
        bound = result.query(DataRequest(requested.candidate.id, quantity)).document()
        if exhaustive:
            assert bound["status"] == "available"
            assert bound["value"] == pytest.approx(expected)
        else:
            assert bound["status"] != "available"


@pytest.mark.parametrize("reverse", [False, True])
def test_atomic_reference_names_with_optional_graphs_keep_all_sources(tmp_path, reverse):
    pytest.importorskip("rdkit.Chem")
    ground = candidate_state({"Ar": 1}, 0)
    graph = candidate_state({"Ar": 1}, 0, structure="smiles:[Ar]")
    upper = candidate_state({"Ar": 1}, 0, "electronic", label="3P1")
    isotope_ground = candidate_state({"Ar": 1}, 0, structure="smiles:[40Ar]")
    isotope_upper = candidate_state(
        {"Ar": 1}, 0, "electronic", label="3P1", structure="smiles:[40Ar]"
    )
    records = tuple(
        StateRecord(
            identifier,
            state,
            record_id=identifier,
            candidate_scope="reference_only",
            properties={
                "excitation_energy_eV": _prop(
                    value,
                    definition="level_energy_above_ground",
                    related_state=reference.id,
                    review_scope=("excitation_energy_eV",),
                )
            },
        )
        for identifier, state, reference, value in (
            ("bare-reference", upper, ground, 1),
            ("graph-reference", upper, graph, 1),
            ("specified-isotope", isotope_upper, isotope_ground, 7),
        )
    )
    requested = RequestedReaction(f"e + {ground.id} -> e + {upper.id}", "excitation")
    case = Case(
        "atomic reference spellings",
        ("Ar",),
        supplies=("e",),
        reactions=(requested,),
        screening=Screening(
            families=("electron",), processes=("excitation",), layers=("energy", "collision")
        ),
        conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    offered = tuple(reversed(records)) if reverse else records
    result = analyze(case, EvidenceCatalog(state_records=offered))
    for reference in (ground, graph):
        source = result.query(
            DataRequest(upper.id, "excitation_energy_eV", related_state=reference.id)
        ).document()
        assert (source["status"], source["value"]) == ("available", 1)
    point = result.query(
        DataRequest(requested.candidate.id, "state_energy_difference_eV")
    ).document()
    assert (point["status"], point["value"]) == ("available", 1)
    assert calculation_record_reference(records[-1]) not in point["selected_record_refs"]
    assert isotope_upper.id not in result.candidates.states
    assert (
        result.evaluation.reaction_assessments[requested.candidate.id]["collision"].verdict
        == "pass"
    )
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
    state = next(row for row in saved["states"] if row["id"] == upper.id)
    declared = {
        record["record_id"]: record["properties"]["excitation_energy_eV"]
        for record in state["evidence"]["records"]
    }
    assert set(declared) == {"bare-reference", "graph-reference"}
    assert {prop["related_state"] for prop in declared.values()} == {ground.id, graph.id}
    assert {prop["value"] for prop in declared.values()} == {1}


@pytest.mark.parametrize("layers", [("collision",), ("state", "collision"), ("collision", "state")])
@pytest.mark.parametrize("mode", ["unassigned_transfer", "elastic", "fixed_point"])
def test_equal_state_domain_names_need_internal_preservation_for_actual_zero(
    tmp_path, layers, mode
):
    state = parse_state_id(
        "CO(X1Sigma+, v=0, J=0, e, +, hundb:Fi=1, hundb:N=0)" if mode == "fixed_point" else "CO"
    )
    process = "elastic" if mode == "elastic" else "level_transfer"
    requested = RequestedReaction(f"e + {state.id} -> e + {state.id}", process)
    result = analyze(
        Case(
            "same domain is not an internal-state correlation",
            ("CO",),
            supplies=("e", state.id),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            screening=Screening(families=("electron",), processes=(process,), layers=layers),
        ),
        EvidenceCatalog(),
    )
    reference = result.query(DataRequest(requested.candidate.id, "state_energy_difference_eV"))
    actual = result.query(
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    margin = result.query(
        DataRequest(
            requested.candidate.id,
            "collision_energy_margin_eV",
            conditions={"collision_energy_eV": 1, "collision_energy_frame": "com"},
        )
    ).document()
    assert (reference.document()["status"], reference.document()["value"]) == ("available", 0)
    claim = result.evaluation.reaction_assessments[requested.candidate.id]["collision"]
    if mode == "unassigned_transfer":
        assert actual["value"] is None
        assert margin["value"] is None
        assert claim.verdict == "unknown"
        assert {(need.responsibility, need.quantity) for need in claim.requirements} == {
            ("external_models", "internal_state_preservation")
        }
    else:
        assert (actual["status"], actual["value"]) == ("available", 0)
        assert (margin["status"], margin["value"]) == ("available", 1)
        assert claim.verdict == "pass"
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize("holds_collider", [False, True])
def test_changing_event_needs_a_role_to_cancel_its_coarse_internal_spectator(holds_collider):
    helium, ion, collider = (parse_state_id(name) for name in ("He", "He+", "CO"))
    reaction = _reaction(
        "ionization with an unassigned molecular spectator",
        (helium.id, collider.id),
        (ion.id, collider.id, "e"),
        "neutral",
        "collision_ionization",
        transformation={
            "kind": "collision_ionization",
            "parent": helium.id,
            "product": ion.id,
            "collider": collider.id,
            "collider_product": collider.id,
        }
        if holds_collider
        else {},
    )
    record = StateRecord(
        "synthetic ionization",
        helium,
        properties={"ionization_energy_eV": _prop(1, review_scope=("ionization_energy_eV",))},
    )
    result = _evaluate(
        reaction, (helium, ion, collider), (record,), energy=2, layers=("energy", "collision")
    )
    assert quantity_payload(result, reaction.id, "state_energy_difference_eV").value == 1
    actual = _total_difference(result, reaction.id)
    claim = result.reaction_assessments[reaction.id]["collision"]
    if holds_collider:
        assert actual.value == 1
        assert claim.verdict == "pass"
    else:
        assert actual.value is None
        assert claim.verdict == "unknown"
        assert {need.target for need in claim.requirements} == {collider.id}


def test_elastic_holding_preserves_both_identical_coarse_participants():
    molecule = parse_state_id("CO")
    reaction = _reaction(
        "identical coarse elastic partners",
        (molecule.id, molecule.id),
        (molecule.id, molecule.id),
        "neutral",
        "elastic",
    )
    result = _evaluate(reaction, (molecule,), energy=1, layers=("energy", "collision"))
    assert _total_difference(result, reaction.id).value == 0
    assert result.reaction_assessments[reaction.id]["collision"].verdict == "pass"


@pytest.mark.parametrize("layers", [("collision",), ("state", "collision"), ("collision", "state")])
def test_known_particle_gap_is_independent_of_an_unproved_coarse_collider(tmp_path, layers):
    ground, lower, upper, collider = (
        parse_state_id(name) for name in ("Ne", "Ne@lower", "Ne@upper", "H2")
    )
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "excitation_energy_eV": _prop(
                    value,
                    definition="level_energy_above_ground",
                    related_state=ground.id,
                    review_scope=("excitation_energy_eV",),
                )
            },
        )
        for state, value in ((lower, 1), (upper, 2))
    )
    requested = RequestedReaction(
        f"{upper.id} + {collider.id} -> {lower.id} + {collider.id}", "quenching"
    )
    result = analyze(
        Case(
            "particle gap without an event's spectator correlation",
            ("Ne", "H2"),
            supplies=(upper.id,),
            reactions=(requested,),
            conditions=Conditions(collision_energy_eV=2, collision_energy_frame="com"),
            limits=Limits(max_depth=1, max_atoms=2),
            screening=Screening(families=("neutral",), processes=("quenching",), layers=layers),
        ),
        EvidenceCatalog(state_records=records),
    )
    gap = result.query(DataRequest(requested.candidate.id, "level_gap_1_eV")).document()
    assert (gap["status"], gap["value"]) == ("available", -1)
    reference = result.query(
        DataRequest(requested.candidate.id, "state_energy_difference_eV")
    ).document()
    assert (reference["status"], reference["value"]) == ("available", -1)
    actual = result.query(
        DataRequest(
            requested.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    assert actual["value"] is None
    claims = result.evaluation.reaction_assessments[requested.candidate.id]
    assert claims["consistency"].verdict == "pass"
    assert claims["collision"].verdict == "unknown"
    assert {(need.target, need.responsibility) for need in claims["collision"].requirements} == {
        (collider.id, "external_models")
    }
    assert not any(
        dependency["quantity"] == "state_energy_difference_eV"
        for dependency in gap.get("dependency_requests", ())
    )
    saved = write(tmp_path, result)
    assert read(tmp_path, verify_views=True) == saved
