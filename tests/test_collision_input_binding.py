"""Collision energy must be scoped to the represented event and beam roles."""

from dataclasses import replace
from pathlib import Path

import pytest
from quantity_helpers import saved_quantities

from reactgen.case import Case, CollisionPair, Conditions, Limits, Screening
from reactgen.chemistry import candidate_state
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.export import document, read, write
from reactgen.model import ReactionCandidate, Term
from reactgen.pipeline import AnalysisResult, analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import (
    Property,
    ReactionRecord,
    StateRecord,
    normalized_dataset,
    parse_reaction_record,
)

_F = candidate_state({"F": 1}, 0)
_AR_ION = candidate_state({"Ar": 1}, 1)
_CATALOG = EvidenceCatalog(
    state_records=(
        StateRecord(
            "fluorine test declaration",
            _F,
            properties={
                "mass_amu": Property(19, "u", tier="reviewed", review_scope=("mass_amu",)),
                "ionization_energy_eV": Property(
                    10,
                    "eV",
                    tier="reviewed",
                    definition="atomic",
                    review_scope=("ionization_energy_eV",),
                ),
            },
        ),
        StateRecord(
            "argon test declaration",
            _AR_ION,
            properties={"mass_amu": Property(40, "u", tier="reviewed", review_scope=("mass_amu",))},
        ),
    )
)


def test_collision_inputs_do_not_change_bounded_or_complete_exploration():
    case = Case.from_document(
        {
            "gases": ["He", "Ne"],
            "screening": {"families": ["neutral"], "processes": ["elastic"], "layers": []},
            "conditions": {
                "collision_energy_eV": 1,
                "collision_energy_frame": "com",
                "projectile_state": "Ne",
                "target_state": "Ne",
            },
            "limits": {"max_atoms": 1, "max_depth": 1, "max_candidate_trials": 1},
        }
    )
    bounded = analyze(case, EvidenceCatalog()).candidates
    assert not bounded.complete
    assert bounded.reactions
    ordinary_bounded = analyze(replace(case, conditions=Conditions()), EvidenceCatalog()).candidates
    assert ordinary_bounded.reactions == bounded.reactions
    assert ordinary_bounded.unexpanded == bounded.unexpanded
    full_case = replace(case, limits=replace(case.limits, max_candidate_trials=100))
    focused = analyze(full_case, EvidenceCatalog()).candidates
    ordinary = analyze(replace(full_case, conditions=Conditions()), EvidenceCatalog()).candidates
    reordered = analyze(replace(full_case, gases=("Ne", "He")), EvidenceCatalog()).candidates
    assert focused.complete
    assert ordinary.complete
    assert reordered.complete
    assert focused.reactions.keys() == ordinary.reactions.keys() == reordered.reactions.keys()


def _analyze(conditions: Conditions) -> AnalysisResult:
    return analyze(
        Case(
            "beam roles",
            ("F",),
            conditions,
            supplies=("e", "Ar+"),
            limits=Limits(max_depth=1),
            screening=Screening(layers=(*Screening().layers, "collision")),
        ),
        _CATALOG,
    )


def _channel(saved: dict, partner: str, process: str) -> dict:
    return next(
        row
        for row in saved["reactions"]
        if row["process"] == process
        and {term["species"] for term in row["reactants"]} == {_F.id, partner}
    )


def test_pair_conditions_follow_two_stages_and_keep_other_pairs_out_of_scope(
    tmp_path: Path,
) -> None:
    case = Case.from_document(
        {
            "screening": {"layers": [*Screening().layers, "collision"]},
            "gases": ["Ar"],
            "supplies": ["e"],
            "limits": {"max_atoms": 1, "max_depth": 2},
            "conditions": {
                "electron_energy_eV": 50,
                "collision_pairs": [
                    {
                        "projectile_state": "e",
                        "target_state": "Ar+",
                        "collision_energy_eV": 28,
                        "collision_energy_frame": "com",
                    },
                    {
                        "projectile_state": "e",
                        "target_state": "Ar",
                        "collision_energy_eV": 17,
                        "collision_energy_frame": "com",
                    },
                    {
                        "projectile_state": "Ar",
                        "target_state": "Ar",
                        "target_at_rest": True,
                        "collision_energy_eV": 20,
                        "collision_energy_frame": "lab",
                    },
                ],
            },
            "reactions": [{"equation": "e + Ar+ -> Ar^2+ + 2 e", "process": "ionization"}],
        }
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).resolve().parents[1] / "registry",))
    write(tmp_path, analyze(case, catalog))
    saved = read(tmp_path, verify_views=True)
    rows = {reaction["id"]: reaction for reaction in saved["reactions"]}
    second_id = case.reactions[0].candidate.id
    conditioned = saved["pathways"]["candidate"]
    assert conditioned["state_layers"]["Ar^2+@ground"] == 2
    (first_id,) = [
        rid
        for rid in conditioned["producer_ids"]["Ar+@ground"]
        if rows[rid]["process"] == "ionization" and conditioned["reaction_layers"][rid] == 1
    ]
    assert second_id in conditioned["producer_ids"]["Ar^2+@ground"]
    for identifier, target, threshold, available in (
        (first_id, "Ar@ground", 15.7596119, 17),
        (second_id, "Ar+@ground", 27.62967, 28),
    ):
        reaction = rows[identifier]
        assert reaction["assessments"]["collision"]["verdict"] == "pass"
        margin = saved_quantities(saved, reaction["id"])["collision_energy_margin_eV"]
        assert margin["value"] == pytest.approx(available - threshold)
        term = next(item for item in margin["inputs"] if "input" in item)
        index = int(term["input"].split("[")[1].split("]")[0])
        pair = saved["input"]["conditions"]["collision_pairs"][index]
        assert pair["target_state"] == term["target_state"] == target
        assert pair["collision_energy_eV"] == term["energy_eV"] == available

    lumped_states = {
        state["id"] for state in saved["states"] if state["state"]["scope"] == "hypothesis"
    }
    unresolved = next(
        row
        for row in rows.values()
        if row["process"] == "excitation"
        and {term["species"] for term in row["reactants"]} == {"e", "Ar@ground"}
        and any(term["species"] in lumped_states for term in row["products"])
    )
    assert unresolved["assessments"]["collision"]["verdict"] == "unknown"
    margin = saved_quantities(saved, unresolved["id"])["collision_energy_margin_eV"]
    assert margin["value"] is None
    assert margin["conditions"]["relative_collision_energy_eV"] == 17
    (entrance,) = (item for item in margin["inputs"] if "input" in item)
    assert (entrance["projectile_state"], entrance["target_state"], entrance["energy_eV"]) == (
        "e",
        "Ar@ground",
        17,
    )

    elastic = next(
        row
        for row in rows.values()
        if row["process"] == "elastic" and row["reactants"] == [{"species": "Ar@ground", "n": 2.0}]
    )
    assert saved_quantities(saved, elastic["id"])["collision_energy_margin_eV"]["value"] == 10
    outside = [
        row
        for row in rows.values()
        if row["process"] == "elastic"
        and "Ar-@ground" in {term["species"] for term in row["reactants"]}
    ]
    assert outside
    assert all(row["assessments"]["collision"]["verdict"] == "not_applicable" for row in outside)
    assert all(
        not any(
            "input" in item
            for item in saved_quantities(saved, row["id"])["collision_energy_margin_eV"]["inputs"]
        )
        for row in outside
    )

    pairs = tuple(
        replace(pair, collision_energy_eV=27) if pair.target_state == "Ar+@ground" else pair
        for pair in reversed(case.conditions.collision_pairs)
    )
    lower = document(
        analyze(replace(case, conditions=replace(case.conditions, collision_pairs=pairs)), catalog)
    )
    verdicts = {
        item["id"]: item["assessments"]["collision"]["verdict"] for item in lower["reactions"]
    }
    assert verdicts[first_id] == "pass"
    assert verdicts[second_id] == "fail"
    assert second_id in lower["pathways"]["candidate"]["reaction_layers"]


def test_pair_conditions_reject_two_energies_for_the_same_unordered_pair() -> None:
    first = {
        "projectile_state": "Ar",
        "target_state": "F",
        "collision_energy_eV": 1,
        "collision_energy_frame": "com",
    }
    second = first | {"projectile_state": "F", "target_state": "Ar", "collision_energy_eV": 2}
    with pytest.raises(ValueError, match="one collision condition per pair"):
        Case.from_document(
            {
                "screening": {"layers": [*Screening().layers, "collision"]},
                "gases": ["Ar"],
                "conditions": {"collision_pairs": [first, second]},
            }
        )


def test_unresolved_isotopes_do_not_make_an_unselected_collision_applicable(tmp_path: Path) -> None:
    labelled = "O2@ground;structure=smiles:[18O]=[18O]"
    case = Case.from_document(
        {
            "gases": ["Ar"],
            "supplies": ["e", labelled],
            "screening": {
                "layers": ["state", "energy", "collision"],
                "processes": ["electron:dissociation"],
            },
            "limits": {"max_atoms": 2, "max_depth": 1},
            "conditions": {
                "collision_pairs": [
                    {
                        "projectile_state": "e",
                        "target_state": "Ar",
                        "collision_energy_eV": 20,
                        "collision_energy_frame": "com",
                    }
                ]
            },
            "reactions": [{"equation": f"e + {labelled} -> e + 2 O", "process": "dissociation"}],
        }
    )
    (pair,) = case.conditions.collision_pairs
    selected = replace(
        case,
        conditions=replace(
            case.conditions, collision_pairs=(replace(pair, target_state=labelled),)
        ),
    )
    catalog = EvidenceCatalog()
    reaction_id = case.reactions[0].candidate.id
    for run_case, expected in ((case, "not_applicable"), (selected, "unknown")):
        path = tmp_path / expected
        analysis = analyze(run_case, catalog)
        analysis.query(DataRequest(reaction_id, "state_energy_difference_eV"))
        write(path, analysis)
        saved = read(path, verify_views=True)
        reaction = next(row for row in saved["reactions"] if row["id"] == reaction_id)
        assert reaction["assessments"]["conservation"]["verdict"] == "unknown"
        assert reaction["assessments"]["collision"]["verdict"] == expected
        unknown = selected_reactions(
            saved, verdicts={"collision_energy_necessary_condition": "unknown"}
        )
        assert (reaction_id in {row["id"] for row in unknown}) == (expected == "unknown")
        endpoint = saved_quantities(saved, reaction["id"])["state_energy_difference_eV"]
        assert endpoint["value"] is None
        assert {need["quantity"] for need in endpoint["requirements"]} == {"isotopic_composition"}


@pytest.mark.parametrize(
    ("conditions", "quantity"),
    [
        (
            Conditions(electron_energy_eV=20, target_state="e", target_at_rest=True),
            "target_state",
        ),
        (Conditions(electron_energy_eV=20, target_at_rest=False), "target_at_rest"),
    ],
)
def test_invalid_supplied_electron_energy_cannot_pass_even_elastic(
    conditions: Conditions, quantity: str
) -> None:
    saved = document(_analyze(conditions))
    for process in ("elastic", "ionization"):
        row = _channel(saved, "e", process)
        energy = row["assessments"]["collision"]
        assert energy["verdict"] == "unknown"
        assert {(item["responsibility"], item["quantity"]) for item in energy["requirements"]} == {
            ("user_inputs", quantity)
        }
        margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]
        assert margin["value"] is None
        assert margin["conditions"] == {}
        (incident,) = (item for item in margin["inputs"] if "input" in item)
        assert incident["input"] == "conditions.electron_energy_eV"
        assert incident["energy_eV"] == 20
        outcome = next(
            result
            for result in saved["quantity_results"].values()
            if result["target"] == row["id"] and result["quantity"] == "collision_energy_margin_eV"
        )
        assert outcome["dependency_requests"] == [
            {
                "target": row["id"],
                "quantity": "state_energy_difference_eV",
                "definition": TOTAL_INTERNAL_STATE_DIFFERENCE,
            }
        ]

    absent = _channel(document(_analyze(Conditions())), "e", "elastic")
    assert absent["assessments"]["collision"]["verdict"] == "pass"


def test_saved_electron_conversion_uses_actual_condition_key_and_roles(tmp_path: Path) -> None:
    write(tmp_path, _analyze(Conditions(electron_energy_eV=20, target_at_rest=True)))
    saved = read(tmp_path, verify_views=True)
    row = _channel(saved, "e", "ionization")
    assert row["assessments"]["collision"]["verdict"] == "pass"
    margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]
    assert margin["value"] == pytest.approx(20 * 19 / (19 + 0.00054858) - 10)
    term = next(item for item in margin["inputs"] if "input" in item)
    assert term["input"] == "conditions.electron_energy_eV"
    assert (term["projectile_state"], term["target_state"]) == ("e", _F.id)
    assert term["requested_projectile_state"] is None
    assert saved["input"]["conditions"]["electron_energy_eV"] == 20


def test_ion_beam_energy_applies_only_to_an_incident_ion() -> None:
    conditions = Conditions(
        ion_energy_eV=20, projectile_state="Ar+", target_state="F", target_at_rest=True
    )
    saved = document(_analyze(conditions))
    row = _channel(saved, _AR_ION.id, "elastic")
    margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]
    assert margin["value"] == pytest.approx(20 * 19 / 59)
    assert margin["inputs"][-1]["input"] == "conditions.ion_energy_eV"

    for projectile in ("F", "e"):
        with pytest.raises(ValueError, match="projectile_state"):
            Conditions(ion_energy_eV=20, projectile_state=projectile, target_state="Ar+")

    explicit = Conditions(
        collision_energy_eV=20,
        collision_energy_frame="lab",
        ion_energy_eV=20,
        projectile_state="F",
        target_state="Ar+",
        target_at_rest=True,
    )
    saved = document(_analyze(explicit))
    row = _channel(saved, _AR_ION.id, "elastic")
    margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]
    assert margin["value"] == pytest.approx(20 * 40 / 59)
    assert margin["inputs"][-1]["input"] == "conditions.collision_energy_eV"


@pytest.mark.parametrize(
    ("phase", "target", "verdict"),
    [
        ("solid", "F", "not_applicable"),
        ("unknown", "F", "unknown"),
        ("unknown", "Ar", "not_applicable"),
    ],
)
def test_external_channel_requires_gas_participant_phases(
    phase: str, target: str, verdict: str
) -> None:
    gas = candidate_state({"Ar": 1}, 0)
    product = candidate_state({"Ar": 1}, 0, phase=phase)
    reaction = ReactionCandidate(
        "phase-change",
        (Term(gas.id), Term(_F.id)),
        (Term(product.id), Term(_F.id)),
        "neutral",
        "phase_change",
        "external",
        "test",
        0,
    )
    source = ReactionRecord(
        "external phase-change test declaration",
        reaction.equation_key,
        reaction.family,
        reaction.process,
        (gas, product, _F),
        candidate_scope="nominate",
    )
    incoming = reaction.products
    elastic = ReactionCandidate(
        "phase-elastic", incoming, incoming, "neutral", "elastic", "external", "test", 0
    )
    collision = ReactionRecord(
        "external elastic test declaration",
        elastic.equation_key,
        elastic.family,
        elastic.process,
        (product, _F),
        candidate_scope="nominate",
    )
    case = Case(
        "phase-change",
        ("Ar", "F"),
        Conditions(
            collision_pairs=(
                CollisionPair(gas.id, target, collision_energy_eV=1, collision_energy_frame="com"),
            )
        ),
        limits=Limits(max_depth=2),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    saved = document(analyze(case, EvidenceCatalog(reaction_records=(source, collision))))
    row = next(row for row in saved["reactions"] if row["process"] == reaction.process)
    assessments = row["assessments"]
    assert assessments["conservation"]["verdict"] == "pass"
    assert assessments["collision"]["verdict"] == verdict
    assert "collision_energy_margin_eV" not in saved_quantities(saved, row["id"])
    if phase == "solid":
        assert assessments["consistency"]["verdict"] == "fail"
        assert assessments["collision"]["requirements"] == []
        assert row["depth"] == 0
        assert not any(
            term["species"] == product.id
            for branch in saved["reactions"]
            for term in branch["reactants"]
        )
    else:
        assert _channel(saved, product.id, elastic.process)["depth"] == 2
        if target == "F":
            assert {
                (item["responsibility"], item["target"], item["quantity"])
                for item in assessments["collision"]["requirements"]
            } == {("identity", product.id, "phase")}
        else:
            assert assessments["collision"]["requirements"] == []


@pytest.mark.parametrize("source_frame", ["com", "lab"])
def test_energy_dependent_coefficient_uses_bound_pair_and_frame(source_frame: str) -> None:
    record = parse_reaction_record(
        {
            "id": "scoped fluorine coefficient",
            "reaction": "e + F -> e + F",
            "type": "elastic",
            "status": "reviewed",
        },
        datasets=(
            normalized_dataset(
                {
                    "id": "beam rate",
                    "kind": "rate_coefficient",
                    "form": "constant",
                    "unit": "m3/s",
                    "observable": "reaction_rate",
                    "parameters": {"value": 3e-16},
                    "status": "reviewed",
                    "validity": {
                        "quantity": "collision_energy",
                        "unit": "eV",
                        "minimum": 4.99995 if source_frame == "com" else 5.0001,
                        "maximum": 5.00005 if source_frame == "com" else 5.0002,
                        "unresolved_conditions": {"energy_frame": source_frame},
                    },
                    "review_scope": ["rate_coefficient"],
                }
            ),
        ),
    )
    catalog = EvidenceCatalog(state_records=_CATALOG.state_records, reaction_records=(record,))
    case = Case.from_document(
        {
            "gases": ["Ar", "F"],
            "supplies": ["e"],
            "screening": {"layers": ["state", "energy", "rate_coefficient", "collision"]},
            "limits": {"max_atoms": 1, "max_depth": 1},
            "conditions": {
                "projectile_state": "e",
                "target_state": "Ar",
                "collision_energy_eV": 5,
                "collision_energy_frame": "com",
            },
        }
    )
    saved = document(analyze(case, catalog))
    unmatched = _channel(saved, "e", "elastic")
    assert unmatched["assessments"]["collision"]["verdict"] == "not_applicable"
    assert unmatched["assessments"]["rate_coefficient"]["verdict"] == "unknown"
    assert saved_quantities(saved, unmatched["id"])["rate_coefficient"]["status"] != "available"

    scoped = Case.from_document(
        case.document()
        | {
            "conditions": {
                "collision_pairs": [
                    {
                        "projectile_state": "e",
                        "target_state": "F",
                        "collision_energy_eV": 5,
                        "collision_energy_frame": "com",
                    },
                ]
            },
        }
    )
    saved = document(analyze(scoped, catalog))
    matched = _channel(saved, "e", "elastic")
    assert matched["assessments"]["collision"]["verdict"] == "pass"
    assert matched["assessments"]["rate_coefficient"]["verdict"] == "pass"
    assert saved_quantities(saved, matched["id"])["rate_coefficient"]["value"] == 3e-16
    assert source_frame in saved_quantities(saved, matched["id"])["rate_coefficient"]["reason"]
