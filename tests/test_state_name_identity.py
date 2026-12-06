"""External spelling normalization preserves scientifically meaningful signs."""

import pytest
from quantity_helpers import saved_quantities

from reactgen.case import Case
from reactgen.chemistry import parse_state_id
from reactgen.evidence import EvidenceCatalog
from reactgen.records import RegistryState, Species, StateRecord
from reactgen.registry import registry_state_candidate
from reactgen.state_support import assess_state_support


def test_supply_state_has_one_internal_state_declaration():
    for name in ("Ar(1s5)", "Ar@1s5"):
        assert Case.from_document({"gases": ["He"], "supplies": [name]}).supplies == ("Ar@1s5",)
    for invalid in ("Ar(1s5)@ground", "Ar*@ground", "Ar@"):
        with pytest.raises(ValueError, match="supplies"):
            Case.from_document({"gases": ["He"], "supplies": [invalid]})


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
    mass = result.query(DataRequest("Rb", "mass_amu"), selection=case.data_selection).document()
    assert mass["status"] == "unavailable"
    saved = export.write(tmp_path, result)
    reaction = next(row for row in saved["reactions"] if row["process"] == "ionization")
    assert reaction["assessments"]["conservation"]["verdict"] == "pass"
    assert reaction["assessments"]["energy"]["verdict"] == "pass"
    assert saved_quantities(saved, reaction["id"])["state_energy_difference_eV"]["value"] == 4.0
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
        state=RegistryState(kind="electronic", label=f"3Sigma_g{glyphs[0]}"),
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
            assess_state_support(target, {target.id: target}, {target.id: evidence})[
                "state"
            ].verdict
            == "unknown"
        )
    assert catalog.state(negative).match == "exact"


@pytest.mark.parametrize("sign", ["\u2013", "\u2014", "±", "∓"])
def test_unknown_signs_are_retained_without_assuming_an_equivalence(sign):
    state = parse_state_id(f"O2(3Sigma_g{sign})")
    assert state is not None
    assert state.state.label.endswith(sign)
    assert state.id not in {parse_state_id(f"O2(3Sigma_g{known})").id for known in ("", "-", "+")}


@pytest.mark.parametrize(
    ("written", "canonical"),
    [
        ("Ar_p*", "Ar+@electronic"),
        ("Ar+*", "Ar+@electronic"),
        ("Ar*(+)", "Ar+@electronic"),
        ("SF5_m*", "SF5-@electronic"),
        ("Ar_p(4s)", "Ar+@4s"),
        ("Ar(4s)_p", "Ar+@4s"),
    ],
)
def test_excitation_suffix_preserves_the_declared_particle_charge(written, canonical):
    assert parse_state_id(written) == parse_state_id(canonical)


def test_case_preserves_an_excited_ion_supply_through_saved_results(tmp_path):
    from reactgen import export
    from reactgen.pipeline import analyze

    case = Case.from_document(
        {
            "gases": ["He"],
            "supplies": ["Ar_p*"],
            "screening": {"families": [], "layers": []},
        }
    )
    assert case.supplies == ("Ar+@electronic",)
    saved = export.write(tmp_path, analyze(case, EvidenceCatalog()))
    assert export.read(tmp_path, verify_views=True) == saved
    supplied = next(state for state in saved["states"] if state["id"] == case.supplies[0])
    assert supplied["charge"] == 1
    assert supplied["state"]["kind"] == "electronic"


@pytest.mark.parametrize("label", ["v=0,J=1", "v=0, J=1", "v=00,  J=2/2"])
def test_complete_external_quantum_syntax_uses_the_shared_assignment(label):
    expected = parse_state_id("CO@v%3D0%2C%20J%3D1")
    assert parse_state_id(f"CO({label})") == expected
    source = Species(
        "source-level",
        {"C": 1, "O": 1},
        0,
        frozenset(),
        state=RegistryState(kind="electronic", label=label),
        phase="gas",
    )
    assert registry_state_candidate(source).key == expected.key


def test_opaque_and_canonical_labels_are_not_reinterpreted_as_external_syntax():
    for label in ("A 3Sigma_g+", "a 3Sigma_g+", "v=1,j=0"):
        assert parse_state_id(f"N2({label})").state.label == label
    assert parse_state_id("CO@v%3D0%2CJ%3D1").state.label == "v=0,J=1"


def test_case_keeps_case_sensitive_electronic_states_and_their_sources(tmp_path):
    from reactgen import export
    from reactgen.pipeline import analyze

    # NIST's N2 diatomic table distinguishes A(3Sigma_u+) and a(1Pi_g).
    # https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379&Mask=1000
    # A source's letter is retained; case folding is not an identification.
    upper, lower = parse_state_id("N2(A)"), parse_state_id("N2(a)")
    assert upper.id == "N2@A"
    assert lower.id == "N2@a"
    assert upper.key != lower.key
    case = Case.from_document(
        {
            "gases": ["N2"],
            "supplies": ["N2(A)", "N2(a)"],
            "screening": {"families": [], "layers": ["state"]},
        }
    )
    catalog = EvidenceCatalog(
        state_records=(
            StateRecord(
                "source-A",
                upper,
                existence="confirmed",
                existence_source="independent state assignment",
                tier="reviewed",
                review_scope=("state_existence",),
            ),
        )
    )
    result = analyze(case, catalog)
    assert catalog.state(upper).match == "exact"
    assert catalog.state(lower).match == "none"
    assert set(case.supplies) == {upper.id, lower.id}
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    states = {row["id"]: row for row in saved["states"]}
    assert states[upper.id]["assessments"]["state"]["verdict"] == "pass"
    assert states[lower.id]["assessments"]["state"]["verdict"] == "unknown"


@pytest.mark.parametrize("parentheses", [False, True])
@pytest.mark.parametrize(
    ("initial_label", "final_label", "process", "expected"),
    [
        ("v=0, J=1", "v=0, J=0", "r_t_relaxation", "pass"),
        ("v=0, J=1", "v=0, J=0", "v_t_relaxation", "fail"),
        ("v=1, J=1", "v=0, J=0", "r_t_relaxation", "unknown"),
        ("v=1, J=1", "v=0, J=0", "v_t_relaxation", "unknown"),
        ("v=1, J=0", None, "v_t_relaxation", "unknown"),
        ("v1=1", None, "v_t_relaxation", "pass"),
        ("v=1,j=1", "v=0,j=0", "v_t_relaxation", "unknown"),
    ],
)
def test_public_relaxation_preserves_quantum_axes_and_saved_verdict(
    tmp_path, parentheses, initial_label, final_label, process, expected
):
    from reactgen import export
    from reactgen.pipeline import analyze
    from reactgen.records import FormationReference, Property

    def spelling(label):
        return f"CO({label})" if parentheses else f"CO@{label}"

    initial = spelling(initial_label)
    final = spelling(final_label) if final_label is not None else "CO"
    reference = FormationReference(0, "standard_elements", 100000)
    records = tuple(
        StateRecord(
            f"endpoint-{index}",
            parse_state_id(name),
            properties={
                "enthalpy_formation_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    review_scope=("enthalpy_formation_eV",),
                    formation_reference=reference,
                )
            },
        )
        for index, (name, value) in enumerate(((initial, 0.001), (final, 0.0)))
    )
    case = Case.from_document(
        {
            "gases": ["CO", "He"],
            "supplies": [initial],
            "reactions": [{"equation": f"{initial} + He -> {final} + He", "process": process}],
            "screening": {
                "families": ["neutral"],
                "processes": [process],
                "layers": ["state", "energy"],
            },
            "limits": {"max_depth": 1, "max_atoms": 3},
        }
    )
    result = analyze(case, EvidenceCatalog(state_records=records))
    reaction = case.reactions[0].candidate
    assert result.evaluation.reaction_assessments[reaction.id]["consistency"].verdict == expected
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    row = next(row for row in saved["reactions"] if row["id"] == reaction.id)
    assert row["assessments"]["consistency"]["verdict"] == expected


@pytest.mark.parametrize("kind", ["rovibronic", "vibrational", "rotational"])
@pytest.mark.parametrize("process", ["v_t_relaxation", "r_t_relaxation"])
def test_state_kind_cannot_supply_ground_quantum_numbers(tmp_path, kind, process):
    from reactgen import export
    from reactgen.pipeline import analyze

    initial = f"CO@v%3D1%2CJ%3D1;kind={kind}"
    case = Case.from_document(
        {
            "gases": ["CO", "He"],
            "supplies": [initial],
            "reactions": [{"equation": f"{initial} + He -> CO + He", "process": process}],
            "screening": {"families": ["neutral"], "processes": [process], "layers": []},
            "limits": {"max_depth": 1, "max_atoms": 3},
        }
    )
    result = analyze(case, EvidenceCatalog())
    reaction = case.reactions[0].candidate
    claim = result.evaluation.reaction_assessments[reaction.id]["consistency"]
    assert claim.verdict == "unknown"
    assert any(item.quantity == "relaxation_axis_correspondence" for item in claim.requirements)
    saved = export.write(tmp_path, result)
    assert export.read(tmp_path, verify_views=True) == saved
    row = next(row for row in saved["reactions"] if row["id"] == reaction.id)
    assert row["assessments"]["consistency"]["verdict"] == "unknown"
