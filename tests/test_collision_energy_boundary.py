"""Keep reference thresholds separate from complete-level collision boundaries."""

from pathlib import Path

import pytest
from quantity_helpers import saved_quantities

from reactgen import export
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import FormationReference, Property, StateRecord
from reactgen.units import energy_eV


@pytest.mark.parametrize("stabilization", [None, "isolated", "radiative"])
@pytest.mark.parametrize("offset", [-1e-14, 0.0, 1e-14])
def test_reference_threshold_does_not_fix_unassigned_molecular_internal_energy(
    tmp_path: Path, stabilization: str | None, offset: float
) -> None:
    # The declared 0 K origins differ by 0.3 eV. Neither equality to that
    # reference threshold nor an offset assigns the molecule's missing v/J.
    reference = FormationReference(0, "standard_elements", 100000)
    capture = stabilization is not None
    molecule_hf, atom_hf = (0.4, 0.05) if capture else (0.1, 0.2)
    records = tuple(
        StateRecord(
            state.id,
            state,
            properties={
                "enthalpy_formation_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    formation_reference=reference,
                    review_scope=("enthalpy_formation_eV",),
                )
            },
        )
        for state, value in (
            (candidate_state({"F": 2}, 0), molecule_hf),
            (candidate_state({"F": 1}, 0), atom_hf),
        )
    )
    reaction = (
        RequestedReaction("2 F -> F2", "association", stabilization)
        if capture
        else RequestedReaction("e + F2 -> e + 2 F", "dissociation")
    )
    case = Case(
        "near threshold",
        ("F",) if capture else ("F2",),
        supplies=() if capture else ("e",),
        conditions=Conditions(
            collision_energy_eV=0.3 + offset,
            collision_energy_frame="com",
            projectile_state="F" if capture else "e",
            target_state="F" if capture else "F2",
        ),
        reactions=(reaction,),
        limits=Limits(max_atoms=2, max_depth=1),
        screening=Screening(layers=(*Screening().layers, "collision")),
    )
    path = tmp_path / "saved"
    result = analyze(case, EvidenceCatalog(state_records=records))
    reference_gap = result.query(
        DataRequest(reaction.candidate.id, "state_energy_difference_eV")
    ).document()
    internal_gap = result.query(
        DataRequest(
            reaction.candidate.id,
            "state_energy_difference_eV",
            definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
        )
    ).document()
    assert reference_gap["status"] == "available"
    assert reference_gap["value"] == pytest.approx(0.3, abs=1e-15)
    assert internal_gap["status"] == "unavailable"
    assert internal_gap["value"] is None
    export.write(path, result)
    saved = export.read(path, verify_views=True)
    reaction_id = reaction.candidate.id
    row = next(item for item in saved["reactions"] if item["id"] == reaction_id)
    margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]
    assert margin["status"] == "unavailable"
    assert margin["value"] is None
    assert row["assessments"]["collision"]["proposition"] == "collision_energy_necessary_condition"
    assert row["assessments"]["collision"]["verdict"] == "unknown"
    assert reaction_id not in saved["pathways"]["candidate"]["excluded"]


@pytest.mark.parametrize("offset", [-1e-14, 0.0, 1e-14])
def test_saved_complete_level_threshold_distinguishes_roundoff_from_a_real_offset(tmp_path, offset):
    # Reuse the two actual SWYT source levels from the endpoint regression.
    # Their common origin cancels before the 8.516026 cm-1 difference is
    # converted to eV; no v/J or thermal population is supplied by this test.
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
        for state, value, unit in ((lower, 7892.007997, "cm^-1"), (upper, 7900.524023, "cm-1"))
    )
    gap = energy_eV(8.516026, "cm^-1")
    assert gap is not None
    reaction = RequestedReaction(f"e + {lower.id} -> e + {upper.id}", "excitation")
    result = analyze(
        Case(
            "resolved spectroscopic threshold",
            ("O2",),
            supplies=(lower.id,),
            reactions=(reaction,),
            conditions=Conditions(
                collision_energy_eV=gap + offset,
                collision_energy_frame="com",
                projectile_state="e",
                target_state=lower.id,
            ),
            screening=Screening(
                families=("electron",), processes=("excitation",), layers=("energy", "collision")
            ),
            limits=Limits(max_atoms=2, max_depth=1),
        ),
        EvidenceCatalog(state_records=records),
    )
    path = tmp_path / "complete-levels"
    saved = export.write(path, result)
    assert export.read(path, verify_views=True) == saved
    row = next(row for row in saved["reactions"] if row["id"] == reaction.candidate.id)
    margin = saved_quantities(saved, row["id"])["collision_energy_margin_eV"]["value"]
    if offset == 0:
        assert margin == 0.0
    else:
        assert margin * offset > 0
    assert row["assessments"]["collision"]["verdict"] == ("pass" if offset >= 0 else "fail")
