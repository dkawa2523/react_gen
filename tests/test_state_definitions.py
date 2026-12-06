"""Model identities do not depend on the presence or quantity of scientific records."""

from dataclasses import FrozenInstanceError, replace

import pytest

from reactgen import export, yamlio
from reactgen.case import Case, Limits, Screening
from reactgen.chemistry import candidate_state
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import MolecularIdentity, Property, SourceRef, StateRecord


def registry_definition(root, *, scope="nominate", records=()):
    directory = root / "species"
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "Ar_level.yaml").write_text(
        yamlio.dump(
            {
                "id": "Ar_level",
                "composition": {"Ar": 1},
                "phase": "gas",
                "state": {"kind": "electronic", "label": "model_level", "scope": "level"},
                "candidate_scope": scope,
                "records": list(records),
            }
        ),
        encoding="utf-8",
    )
    return root


def atomic_case():
    return Case(
        "explicit state definition",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
    )


def test_registry_identity_nominates_without_any_scientific_record(tmp_path):
    root = tmp_path / "registry"
    results = []
    for records in ((), ({},)):
        registry_definition(root, records=records)
        catalog = EvidenceCatalog.load_paths((root,))
        assert catalog.state_definitions == EvidenceCatalog.load_paths((root,)).state_definitions
        assert len([r for r in catalog.state_records if r.candidate.id == "Ar@model_level"]) == len(
            records
        )
        analysis = analyze(atomic_case(), catalog)
        assert "Ar@model_level" in analysis.candidates.states
        assert analysis.evaluation.state_assessments["Ar@model_level"]["state"].verdict == "unknown"
        assert "Ar@model_level" not in analysis.metadata["supply_state_ids"]
        results.append(analysis.candidates)
    assert results[0].states == results[1].states
    assert results[0].reactions == results[1].reactions
    export.write(tmp_path / "saved", analysis)
    assert export.read(tmp_path / "saved", verify_views=True)["states"]


@pytest.mark.parametrize(
    "records", [(), ({},), ({"properties": {"mass_amu": {"value": 40, "unit": "u"}}},)]
)
def test_reference_container_and_unscoped_properties_do_not_nominate(tmp_path, records):
    root = registry_definition(tmp_path / "registry", scope="reference_only", records=records)
    catalog = EvidenceCatalog.load_paths((root,))
    assert "Ar@model_level" not in {state.id for state in catalog.state_definitions}
    assert all(
        record.candidate_scope == "reference_only"
        for record in catalog.state_records
        if record.candidate.id == "Ar@model_level"
    )
    analysis = analyze(atomic_case(), catalog)
    assert "Ar@model_level" not in analysis.candidates.states


def test_reference_container_preserves_an_explicit_record_nomination(tmp_path):
    root = registry_definition(
        tmp_path / "registry", scope="reference_only", records=({"candidate_scope": "nominate"},)
    )
    catalog = EvidenceCatalog.load_paths((root,))
    assert "Ar@model_level" not in {state.id for state in catalog.state_definitions}
    assert "Ar@model_level" in analyze(atomic_case(), catalog).candidates.states


def test_definition_inputs_and_views_are_owned_and_order_independent():
    first = candidate_state({"Ar": 1}, 0, "electronic", label="first")
    second = candidate_state({"Ar": 1}, 0, "electronic", label="second")
    catalog = EvidenceCatalog(state_definitions=(first, second))
    reverse = EvidenceCatalog(state_definitions=(second, first))
    assert catalog.fingerprint == reverse.fingerprint
    assert catalog.declared_states(nomination_only=True) == reverse.declared_states(
        nomination_only=True
    )
    original = catalog.fingerprint
    first.composition["Ar"] = 2
    view = catalog.state_definitions
    view[0].composition["Ar"] = 3
    assert all(state.composition == {"Ar": 1} for state in catalog.state_definitions)
    assert catalog.fingerprint == original
    assert EvidenceCatalog().fingerprint != original
    with pytest.raises(FrozenInstanceError):
        catalog.state_definitions = ()


@pytest.mark.parametrize(
    ("quantity", "charge"), [("ionization_energy_eV", 1), ("electron_affinity_eV", -1)]
)
def test_reference_properties_cannot_nominate_related_states_of_a_definition(quantity, charge):
    nominal = candidate_state({"Ar": 1}, 0)
    related = candidate_state({"Ar": 1}, charge, "electronic", label="data_only_level")
    record = StateRecord(
        nominal.id,
        nominal,
        properties={quantity: Property(2.0, "eV", related_state=related.id)},
    )
    catalog = EvidenceCatalog(state_records=(record,), state_definitions=(nominal,))
    assert related.id in {state.id for state in catalog.declared_states()}
    assert related.id not in {state.id for state in catalog.declared_states(nomination_only=True)}
    baseline = analyze(atomic_case(), EvidenceCatalog(state_definitions=(nominal,)))
    result = analyze(atomic_case(), catalog)
    assert result.candidates.states == baseline.candidates.states
    assert result.candidates.reactions == baseline.candidates.reactions
    explicit = EvidenceCatalog(
        state_definitions=(nominal,), state_records=(replace(record, candidate_scope="nominate"),)
    )
    assert related.id in {state.id for state in explicit.declared_states(nomination_only=True)}


@pytest.mark.parametrize("reviewed", [False, True])
def test_reference_identity_cannot_expand_a_definition_to_a_supplied_isotope(reviewed):
    pytest.importorskip("rdkit.Chem")
    nominal = candidate_state({"C": 1, "F": 4}, 0, "electronic", label="model_level")
    record = StateRecord(
        nominal.id,
        nominal,
        origin="registry",
        molecular_identity=MolecularIdentity(
            "F[13C](F)(F)F",
            SourceRef(citation="synthetic isotope identity", url="https://example.invalid"),
        ),
        existence="confirmed" if reviewed else "unknown",
        existence_source="synthetic isotopologue identification" if reviewed else None,
        status="reviewed" if reviewed else "imported",
        tier="reviewed" if reviewed else "imported",
        review_scope=("state_existence",) if reviewed else (),
    )
    case = Case(
        "explicit isotope supply",
        ("CF4",),
        supplies=("e",),
        structures={"CF4@ground": "F[13C](F)(F)F"},
        screening=Screening(families=("electron",), processes=("excitation",)),
        limits=Limits(max_atoms=5, max_depth=1),
    )
    baseline = analyze(case, EvidenceCatalog(state_definitions=(nominal,)))
    catalog = EvidenceCatalog(state_definitions=(nominal,), state_records=(record,))
    result = analyze(case, catalog)
    assert result.candidates.states == baseline.candidates.states
    assert result.candidates.reactions == baseline.candidates.reactions
    explicit = analyze(
        case,
        EvidenceCatalog(
            state_definitions=(nominal,),
            state_records=(replace(record, candidate_scope="nominate"),),
        ),
    )
    assert any(
        state.id not in baseline.candidates.states
        and state.state == nominal.state
        and "13C" in (state.structure or "")
        for state in explicit.candidates.states.values()
    )


def test_multiple_registries_share_definitions_without_losing_their_declarations(tmp_path):
    roots = []
    for name, classes in (("one", ["metastable"]), ("two", ["radiative"])):
        root = registry_definition(tmp_path / name)
        path = root / "species" / "Ar_level.yaml"
        content = yamlio.load(path.read_bytes())
        content["classes"] = classes
        path.write_text(yamlio.dump(content), encoding="utf-8")
        roots.append(root)
    catalog = EvidenceCatalog.load_paths(tuple(roots))
    reverse = EvidenceCatalog.load_paths(tuple(reversed(roots)))
    (level,) = catalog.state_definitions
    assert level.id == "Ar@model_level"
    assert level.classes == frozenset({"metastable", "radiative"})
    assert reverse.state_definitions == catalog.state_definitions
    assert reverse.fingerprint == catalog.fingerprint
    export.write(tmp_path / "saved", analyze(atomic_case(), catalog))
    restored = export.read(tmp_path / "saved", verify_views=True)
    saved = restored["metadata"]["model_state_definitions"]
    assert [state["id"] for state in saved] == ["Ar@model_level"]
    assert "e" in restored["metadata"]["supply_state_ids"]


def test_a_definition_cannot_change_the_physical_identity_encoded_in_its_id():
    nominal = candidate_state({"Ar": 1}, 0)
    with pytest.raises(ValueError, match="physical identity"):
        EvidenceCatalog(state_definitions=(replace(nominal, charge=1),))


def test_qualified_alias_records_can_bind_an_independent_definition(tmp_path):
    pytest.importorskip("rdkit.Chem")
    nominal = candidate_state({"C": 1, "F": 4}, 0)
    record = StateRecord(
        nominal.id,
        nominal,
        origin="registry",
        existence="confirmed",
        existence_source="synthetic structural identification",
        status="reviewed",
        tier="reviewed",
        review_scope=("state_existence",),
        molecular_identity=MolecularIdentity(
            "FC(F)(F)F", SourceRef(citation="synthetic identity", url="https://example.invalid")
        ),
        properties={"mass_amu": Property(88.0, "u", tier="reviewed", review_scope=("mass_amu",))},
    )
    assert record.candidate_scope == "reference_only"
    assert not EvidenceCatalog(state_records=(record,)).verified_state_aliases((nominal.id,))
    catalog = EvidenceCatalog(state_records=(record,), state_definitions=(nominal,))
    alias = catalog.verified_state_aliases((nominal.id,))[nominal.id]
    assert alias.composition == nominal.composition
    assert alias.structure is not None
    assert catalog.state_records[0].candidate_scope == "reference_only"
    analysis = analyze(
        Case(
            "defined molecular identity",
            ("CF4",),
            supplies=("e",),
            screening=Screening(families=("electron",), processes=("elastic",)),
            limits=Limits(max_atoms=5, max_depth=1),
        ),
        catalog,
    )
    mass = analysis.query(DataRequest(alias.id, "mass_amu")).document()
    assert mass["status"] == "available"
    assert mass["value"] == 88.0
    export.write(tmp_path, analysis)
    restored = export.read(tmp_path, verify_views=True)
    assert restored["metadata"]["verified_state_aliases"][nominal.id] == alias.id
    assert any(
        source["candidate_scope"] == "reference_only"
        for state in restored["states"]
        if state["id"] == alias.id
        for source in state["evidence"]["records"]
    )
