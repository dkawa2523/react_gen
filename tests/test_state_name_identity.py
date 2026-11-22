"""External spelling normalization preserves scientifically meaningful signs."""

import pytest

from reactgen.assessment import assess_state
from reactgen.case import Case
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.model import CandidateSet
from reactgen.records import RegistryState, Species, StateRecord
from reactgen.registry import registry_state_candidate


@pytest.mark.parametrize(
    ("formula", "composition"),
    [("RbCl", {"Rb": 1, "Cl": 1}), ("La2O3", {"La": 2, "O": 3}), ("UF6", {"U": 1, "F": 6})],
)
def test_formula_identity_does_not_depend_on_a_scientific_data_whitelist(formula, composition):
    state = parse_state_id(formula)
    assert state is not None
    assert state.composition == composition
    assert EvidenceCatalog().state(state).records == ()


@pytest.mark.parametrize(("symbol", "z"), [("Sc", 21), ("Rb", 37), ("U", 92), ("Og", 118)])
def test_new_element_symbols_share_the_nuclear_charge_boundary(symbol, z):
    from reactgen.model import has_negative_electron_count

    bare = parse_state_id(f"{symbol}^{z}+")
    impossible = parse_state_id(f"{symbol}^{z + 1}+")
    assert bare is not None
    assert impossible is not None
    assert not has_negative_electron_count(bare)
    assert has_negative_electron_count(impossible)


def test_new_element_reaction_uses_declared_data_without_assuming_other_properties(tmp_path):
    from reactgen import export
    from reactgen.data_requests import DataRequest
    from reactgen.pipeline import analyze
    from reactgen.quantities import assess
    from reactgen.records import Property

    case = Case.from_document(
        {
            "gases": ["Rb"],
            "supplies": ["e"],
            "conditions": {"collision_energy_eV": 10, "collision_energy_frame": "com"},
            "limits": {"max_atoms": 1, "max_depth": 1},
            "screening": {"families": ["electron"], "processes": ["ionization"]},
        }
    )
    neutral = parse_state_id("Rb")
    assert neutral is not None
    # Synthetic source declaration tests the common record route, not Rb's measured IE.
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                "new-element-fixture",
                neutral,
                properties={
                    "ionization_energy_eV": Property(
                        4.0,
                        "eV",
                        tier="reviewed",
                        definition="atomic",
                        related_state="Rb+@ground",
                        review_scope=("ionization_energy_eV",),
                    )
                },
            ),
        )
    )
    result = analyze(case, catalog)
    mass = assess(
        DataRequest("Rb", "mass_amu"),
        candidates=result.candidates,
        evaluation=result.evaluation,
        catalog=catalog,
        conditions=case.conditions,
        selection=case.data_selection,
    )
    assert mass["status"] == "unavailable"
    saved = export.write(tmp_path, result)
    reaction = next(row for row in saved["reactions"] if row["process"] == "ionization")
    assert reaction["assessments"]["conservation"]["verdict"] == "pass"
    assert reaction["assessments"]["energy"]["verdict"] == "pass"
    assert reaction["thermochemical_calculations"]["state_energy_difference_eV"]["value"] == 4.0
    target = next(row for row in saved["states"] if row["id"] == neutral.id)
    assert target["assessments"]["state"]["verdict"] == "unknown"
    assert export.read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize(
    ("ascii_sign", "glyphs"),
    [("-", "\u2212\u207b\u208b\uff0d\ufe63"), ("+", "\u207a\u208a\uff0b\ufe62")],
)
def test_term_sign_typography_identifies_the_same_state(ascii_sign, glyphs):
    expected = parse_state_id(f"O2(3Sigma_g{ascii_sign})")
    assert expected is not None
    for sign in glyphs:
        assert parse_state_id(f"O2(3Sigma_g{sign})") == expected
    source = Species(
        "source_term",
        {"O": 2},
        0,
        frozenset(),
        state=RegistryState(kind="electronic", resolution="resolved", label=f"3Sigma_g{glyphs[0]}"),
        phase="gas",
    )
    assert registry_state_candidate(source).key == expected.key


def test_a_reflection_sign_cannot_attest_an_incomplete_or_different_term():
    negative = parse_state_id("O2(3Sigma_g-)")
    incomplete = parse_state_id("O2(3Sigma_g)")
    positive = parse_state_id("O2(3Sigma_g+)")
    assert negative is not None
    assert incomplete is not None
    assert positive is not None
    assert len({state.id for state in (negative, incomplete, positive)}) == 3
    case = Case(
        "term identities",
        ("O2",),
        supplies=tuple(state.id for state in (negative, incomplete, positive)),
    )
    assert len(case.supplies) == 3
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                "negative reflection",
                negative,
                existence="confirmed",
                existence_source="source identifies negative reflection symmetry",
                tier="reviewed",
                review_scope=("state_existence",),
            ),
        )
    )
    for target in (incomplete, positive):
        evidence = catalog.state(target)
        assert evidence.match != "exact"
        assert (
            assess_state(target, evidence, CandidateSet(states={target.id: target})).verdict
            == "unknown"
        )
    assert catalog.state(negative).match == "exact"


@pytest.mark.parametrize("sign", ["\u2013", "\u2014", "±", "∓"])
def test_unknown_signs_are_retained_without_assuming_an_equivalence(sign):
    state = parse_state_id(f"O2(3Sigma_g{sign})")
    assert state is not None
    assert state.state.label.endswith(sign)
    assert state.id not in {parse_state_id(f"O2(3Sigma_g{known})").id for known in ("", "-", "+")}
