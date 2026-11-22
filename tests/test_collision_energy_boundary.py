"""Nominal collision threshold equality across saved scientific outputs."""

from pathlib import Path

import pytest

from reactgen import export
from reactgen.case import Case, Conditions, Limits, RequestedReaction
from reactgen.chemistry import candidate_state
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import FormationReference, Property, StateRecord


@pytest.mark.parametrize("stabilization", [None, "isolated", "radiative"])
@pytest.mark.parametrize("offset", [-1e-14, 0.0, 1e-14])
def test_saved_collision_verdict_treats_only_roundoff_as_equality(
    tmp_path: Path, stabilization: str | None, offset: float
) -> None:
    # Independently declared decimal values give a nominal difference of 0.3
    # eV in each event. Binary floating-point arithmetic can produce the
    # next representable value above 0.3 eV.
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
    )
    path = tmp_path / "saved"
    export.write(path, analyze(case, EvidenceCatalog(state_records=records)))
    saved = export.read(path, verify_views=True)
    reaction_id = reaction.candidate.id
    row = next(item for item in saved["reactions"] if item["id"] == reaction_id)
    margin = row["thermochemical_calculations"]["collision_energy_margin_eV"]["value"]
    if offset == 0:
        assert margin == 0.0
    else:
        assert margin * offset > 0
    expected_pass = {
        "isolated": offset == 0,
        "radiative": offset > 0,
        None: offset >= 0,
    }[stabilization]
    assert row["assessments"]["energy"]["verdict"] == ("pass" if expected_pass else "fail")
    assert (reaction_id not in saved["pathways"]["conditioned"]["excluded"]) == expected_pass
