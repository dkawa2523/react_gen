"""Graph and calculation callers preserve dependency causes and implementation errors."""

import importlib.util
import re
import subprocess
import sys
from dataclasses import replace
from types import SimpleNamespace

import pytest

from reactgen import export, rdkit_support, structure, yamlio
from reactgen.case import Case, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog, reaction_record_candidate
from reactgen.pipeline import analyze
from reactgen.records import MolecularIdentity, Property, ReactionRecord, SourceRef, StateRecord
from reactgen.structure import StructureUnavailable, bind_structure, same_nuclear_system
from reactgen_compute import endpoints, seeds, states
from reactgen_compute.psi4 import BOHR_ANGSTROM, BackendError, Geometry, StationaryPoint


@pytest.fixture
def broken_rdkit(monkeypatch):
    rdkit_support._load_module.cache_clear()

    def install(error):
        rdkit_support._load_module.cache_clear()

        def fail(_name):
            raise error

        monkeypatch.setattr(rdkit_support, "import_module", fail)

    yield install
    rdkit_support._load_module.cache_clear()


@pytest.mark.parametrize("route", ["graph", "geometry", "embedding"])
@pytest.mark.parametrize(
    "failure", ["missing", "native", "native_os", "implementation", "other_os"]
)
def test_dependency_failure_is_not_a_scientific_result_or_an_unknown_import_error(
    monkeypatch, broken_rdkit, route, failure
):
    state = parse_state_id("F2")
    if failure == "missing":
        error = ModuleNotFoundError("No module named 'rdkit'", name="rdkit")
    elif failure == "native":
        error = ImportError("DLL load failed: application control policy rejected graph.dll")
    elif failure == "native_os":
        error = OSError("application control policy rejected graph.dll")
        error.winerror = 577
    elif failure == "other_os":
        error = OSError("unexpected filesystem operation failed")
    else:
        error = ImportError("unexpected internal import mismatch")
    broken_rdkit(error)
    expected = (
        type(error)
        if failure in {"implementation", "other_os"}
        else (StructureUnavailable if route == "graph" else BackendError)
    )
    # Hold graph identification fixed to exercise embedding's own optional
    # module boundary, without requiring RDKit in base CI.
    monkeypatch.setattr(seeds, "structure_key", lambda _state: "FF")
    with pytest.raises(expected, match=re.escape(str(error))):
        _use_feature(route, state)


def _use_feature(route, state):
    if route == "graph":
        return bind_structure(state, "[F][F]")
    if route == "geometry":
        geometry = Geometry.from_document(
            {
                "atoms": ["F", "F"],
                "geometry": [[0, 0, 0], [1.4, 0, 0]],
                "units": "angstrom",
                "multiplicity": 1,
            },
            charge=0,
            name=state.id,
        )
        return states.match_geometry(state, geometry, geometry.coordinates, units=geometry.units)
    return seeds.initial_geometry(
        "F2@ground;structure=smiles%3AFF",
        {
            "initial_geometry": {"method": "etkdgv3", "seed": 42},
            "multiplicity": 1,
            "electronic_state": "declared singlet",
        },
    )


def test_identical_stereo_declarations_do_not_claim_a_new_graph_validation(broken_rdkit):
    state = candidate_state({"C": 2, "H": 5, "O": 1, "F": 1}, 0, structure="smiles:C[C@H](O)F")
    broken_rdkit(ImportError("graph implementation fault"))
    assert same_nuclear_system(state, state)
    with pytest.raises(ImportError, match="graph implementation fault"):
        bind_structure(state, "C[C@H](O)F")


@pytest.mark.parametrize("feed", ["Ar", "F2"])
def test_using_a_mass_does_not_identify_an_unrequested_energy_endpoint(tmp_path, monkeypatch, feed):
    record = StateRecord(
        "independent molecular quantities",
        parse_state_id("F2"),
        properties={
            "mass_amu": Property(38, "amu", tier="reviewed", review_scope=("mass_amu",)),
            "ionization_energy_eV": Property(
                15,
                "eV",
                tier="reviewed",
                review_scope=("ionization_energy_eV",),
                definition="adiabatic",
                related_state="F2+@ground;structure=smiles:FF",
            ),
        },
    )

    def fail_graph():
        raise ImportError("unrequested energy endpoint implementation fault")

    monkeypatch.setattr(structure, "_chem", fail_graph)
    analysis = analyze(
        Case("independent mass", (feed,), screening=Screening(families=(), layers=())),
        EvidenceCatalog(state_records=(record,)),
    )
    mass = analysis.query(DataRequest("F2", "mass_amu")).document()
    assert (mass["status"], mass["value"]) == ("available", 38)
    saved = export.write(tmp_path, analysis)
    assert saved["metadata"]["charge_pair_correspondences"] == {}
    assert export.read(tmp_path, verify_views=True) == saved
    # A fresh reader must also replay only the mass request, without acquiring
    # a graph dependency from another property retained in the same original.
    subprocess.run(  # noqa: S603 - fixed interpreter and test-owned script/path
        [
            sys.executable,
            "-c",
            """
import sys
from pathlib import Path
from reactgen import export, structure
def fail_graph():
    raise ImportError('unrequested energy endpoint implementation fault')
structure._chem = fail_graph
saved = export.read(Path(sys.argv[1]), verify_views=True)
assert saved['metadata']['charge_pair_correspondences'] == {}
assert 'rdkit' not in sys.modules
assert any(row['quantity'] == 'mass_amu' and row['value'] == 38
           for row in saved['quantity_results'].values())
""",
            str(tmp_path),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    with pytest.raises(ImportError, match="energy endpoint implementation fault"):
        analysis.query(DataRequest("F2", "ionization_energy_eV"))


@pytest.mark.parametrize("reverse", [False, True])
def test_charge_step_endpoint_use_does_not_depend_on_mass_query_order(tmp_path, reverse):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    endpoint = parse_state_id("F2+@ground;structure=smiles:[F][F+]").id
    record = StateRecord(
        "independent molecular quantities",
        parse_state_id("F2"),
        properties={
            "mass_amu": Property(38, "amu", tier="reviewed", review_scope=("mass_amu",)),
            "ionization_energy_eV": Property(
                15,
                "eV",
                tier="reviewed",
                review_scope=("ionization_energy_eV",),
                definition="adiabatic",
                related_state=endpoint,
            ),
        },
    )
    analysis = analyze(
        Case("independent quantities", ("F2",), screening=Screening(families=(), layers=())),
        EvidenceCatalog(state_records=(record,)),
    )
    requests = (DataRequest("F2", "mass_amu"), DataRequest("F2", "ionization_energy_eV"))
    results = {}
    for index, request in enumerate(reversed(requests) if reverse else requests):
        results[request.quantity] = analysis.query(request).document()
        saved = export.write(tmp_path / str(index), analysis)
        assert export.read(tmp_path / str(index), verify_views=True) == saved
    assert (results["mass_amu"]["status"], results["mass_amu"]["value"]) == ("available", 38)
    assert (
        results["ionization_energy_eV"]["status"],
        results["ionization_energy_eV"]["value"],
    ) == ("available", 15)
    pair = DataRequest("F2@ground", "ionization_energy_eV", related_state=endpoint)
    assert saved["metadata"]["charge_pair_correspondences"][pair.key] == {
        "request": pair.document(),
        "correspondence": "named",
    }


@pytest.mark.parametrize("kind", ["state", "reaction"])
@pytest.mark.parametrize("same_physical", [False, True])
def test_source_id_graph_consistency_is_checked_when_its_target_is_used(
    monkeypatch, broken_rdkit, kind, same_physical
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    original_import = rdkit_support.import_module
    graphs = ("CCO", "OCC" if same_physical else "COC")
    states_ = tuple(
        candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="smiles:" + graph)
        for graph in graphs
    )
    if kind == "state":
        records = tuple(
            StateRecord("same source ID", state, record_id="shared scientific observation")
            for state in states_
        )
        catalog = EvidenceCatalog(state_records=records)
    else:
        records = tuple(
            replace(
                _relation(f"e + {state.id} -> e + {state.id}", "elastic", 0), id="same source ID"
            )
            for state in states_
        )
        catalog = EvidenceCatalog(reaction_records=records)
    broken_rdkit(ImportError("unrelated graph implementation fault"))
    # Cloning also traverses declaration intake, without qualifying these graphs.
    clone = EvidenceCatalog.combine((catalog,))
    analyze(Case("unrelated atom", ("Ar",), screening=Screening(families=(), layers=())), clone)
    monkeypatch.setattr(rdkit_support, "import_module", original_import)
    rdkit_support._load_module.cache_clear()
    operation = (
        (lambda: clone.state(states_[0]))
        if kind == "state"
        else (lambda: clone.reaction(reaction_record_candidate(records[0])))
    )
    if same_physical:
        assert len(operation().records) == 2
    else:
        with pytest.raises(ValueError, match="record ID.*different physical targets"):
            operation()


def test_backend_provenance_is_local_to_the_analysis_and_survives_cached_graphs(tmp_path):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")
    case = Case.from_document(
        {
            "name": "graph",
            "gases": ["F2"],
            "supplies": ["e"],
            "structures": {"F2": "[F][F]"},
            "screening": {"families": ["electron"], "processes": ["dissociation"], "layers": []},
            "limits": {"max_atoms": 2, "max_depth": 1},
        }
    )
    catalog = EvidenceCatalog.load_paths(())
    first = analyze(case, catalog)
    second = analyze(case, catalog)
    expected = {"rdkit": rdkit_support.rdkit_version()}
    assert first.metadata["backends"] == second.metadata["backends"] == expected
    assert first.metadata["generation"]["gaps"] == []
    export.write(tmp_path / "saved", second)
    assert export.read(tmp_path / "saved", verify_views=True)["metadata"]["backends"] == expected
    atomic = analyze(Case("atomic", ("Ar",)), catalog)
    assert "backends" not in atomic.metadata


def _relation(equation, process, value, **metadata):
    channel = RequestedReaction(equation, process)
    return ReactionRecord(
        equation,
        channel.candidate.equation_key,
        channel.candidate.family,
        channel.process,
        channel.states,
        channel_scope="energy_relation",
        candidate_scope="reference_only",
        energy_properties={
            "delta_e_eV": Property(
                value,
                "eV",
                definition="products_minus_reactants",
                tier="reviewed",
                review_scope=("delta_e_eV",),
            )
        },
        **metadata,
    )


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "form", ["registry_identity", "explicit_graph", "explicit_graph_duplicate", "explicit_group"]
)
def test_unrelated_graph_records_do_not_require_a_graph_engine_for_atomic_use(
    tmp_path, broken_rdkit, reverse, form
):
    broken_rdkit(ImportError("unrelated graph implementation fault"))
    argon = parse_state_id("Ar")
    neutral = StateRecord(
        argon.id,
        argon,
        properties={"mass_amu": Property(40, "amu", tier="reviewed", review_scope=("mass_amu",))},
    )
    source = SourceRef(citation="specified molecular graph", url="https://example.com/identity")
    explicit = candidate_state({"F": 2}, 0, structure="smiles:FF")
    if form == "registry_identity":
        declared = parse_state_id("F2")
        extra = {"molecular_identity": MolecularIdentity("FF", source)}
    elif form == "explicit_group":
        declared = candidate_state(
            {"F": 2}, 0, "electronic", label="manifold", scope="group", structure="smiles:FF"
        )
        extra = {"members": (explicit.id,)}
    else:
        declared = explicit
        extra = {}
    molecular = StateRecord(
        "F2",
        declared,
        origin="registry",
        tier="reviewed",
        existence="confirmed",
        existence_source="independent observation",
        review_scope=("state_existence",),
        **extra,
    )
    # Ar is an exact spectator. Its appearance must not connect this independent
    # F2 energy system to an Ar quantity or trigger molecular graph inference.
    parent = "F2" if form == "registry_identity" else explicit.id
    relation_scope = (
        {"molecular_identities": {"F2@ground": MolecularIdentity("FF", source)}}
        if form == "registry_identity"
        else {}
    )
    unrelated = _relation(
        f"Ar + {parent} -> Ar + 2 F",
        "collision_induced_dissociation",
        2,
        origin="registry",
        **relation_scope,
    )
    case = Case(
        "argon",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(families=("electron",), processes=("ionization",), layers=()),
    )
    baseline = analyze(case, EvidenceCatalog(state_records=(neutral,)))
    records = (neutral, molecular) if reverse else (molecular, neutral)
    if form == "explicit_graph_duplicate":
        records = (*records, molecular)
    catalog = EvidenceCatalog(state_records=records, reaction_records=(unrelated,))
    result = analyze(case, catalog)
    assert result.candidates.reactions.keys() == baseline.candidates.reactions.keys()
    assert "backends" not in result.metadata
    request = DataRequest("Ar@ground", "mass_amu")
    assert (
        result.query(request).document()["value"]
        == baseline.query(request).document()["value"]
        == 40
    )
    assert sorted(catalog.state_records, key=lambda record: record.id) == [neutral, molecular]
    assert catalog.reaction_records[0].molecular_identities == unrelated.molecular_identities
    export.write(tmp_path, result)
    saved = export.read(tmp_path, verify_views=True)
    assert saved["quantity_results"][request.key]["value"] == 40
    with pytest.raises(ImportError, match="unrelated graph implementation fault"):
        result.query(DataRequest(molecular.candidate.id, "mass_amu"))


def test_energy_scope_retains_a_valid_two_dissociation_transfer_cycle():
    channel = RequestedReaction("H2O + F -> OH + HF", "net_group_transfer")
    catalog = EvidenceCatalog(
        reaction_records=(
            _relation("H2O -> H + OH", "dissociation", 5),
            _relation("HF -> H + F", "dissociation", 6),
        )
    )
    case = Case(
        "fragment cycle",
        ("H2O",),
        supplies=("F",),
        reactions=(channel,),
        limits=Limits(max_atoms=3, max_depth=1),
        screening=Screening(families=("neutral",), processes=("net_group_transfer",), layers=()),
    )
    result = analyze(case, catalog)
    outcome = result.query(
        DataRequest(channel.candidate.id, "state_energy_difference_eV")
    ).document()
    assert outcome["status"] == "available"
    assert outcome["value"] == pytest.approx(-1)


@pytest.mark.parametrize("aliased", [False, True])
def test_unused_molecular_calculation_does_not_interpret_graphs_during_atomic_use(
    tmp_path, monkeypatch, broken_rdkit, aliased
):
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("optional RDKit is not installed")

    class Backend:
        engine = SimpleNamespace(__version__="boundary-fixture")

        def __init__(self, *args, **kwargs):
            pass

        def options(self, geometry):
            return {}

        def minimum(self, geometry, log):
            log.write_text("retained boundary fixture output", encoding="utf-8")
            size = len(geometry.atoms)
            spin = (geometry.multiplicity - 1) / 2
            return StationaryPoint(
                -2.0 if size == 2 else -0.9,
                (900.0,) if size == 2 else (),
                tuple(
                    tuple(value / BOHR_ANGSTROM for value in point)
                    for point in geometry.coordinates
                ),
                (19.0,) * size,
                spin * (spin + 1),
            )

    monkeypatch.setattr(endpoints, "Psi4", Backend)
    parent = "F2@ground;structure=smiles:FF"
    job = {
        "model": {"method": "hf", "basis": "fixture"},
        "states": {
            parent: {
                "atoms": ["F", "F"],
                "geometry": [[0, 0, 0], [1.4, 0, 0]],
                "units": "angstrom",
                "multiplicity": 1,
                "electronic_state": "declared singlet",
            },
            "F": {
                "atoms": ["F"],
                "geometry": [[0, 0, 0]],
                "units": "angstrom",
                "multiplicity": 2,
                "electronic_state": "declared doublet",
            },
        },
        "quantities": [
            {"quantity": "delta_e_eV", "reaction": f"{parent} -> 2 F", "process": "dissociation"}
        ],
    }
    job_file = tmp_path / "job.yaml"
    job_file.write_text(yamlio.dump(job), encoding="utf-8")
    output = tmp_path / "calculation"
    assert endpoints.run_job(job_file, output) == 0
    snapshot = output / "snapshot.yaml"
    if aliased:
        document = yamlio.load(snapshot.read_bytes())
        for record in document["records"]:
            if "reaction" in record:
                record["reaction"] = record["reaction"].replace(
                    "smiles%3AFF", "smiles%3A%5BF%5D%5BF%5D"
                )
        snapshot.write_text(yamlio.dump(document), encoding="utf-8")
    source = EvidenceCatalog.load_paths((snapshot,))
    raw = source.reaction_records[0]
    assert (
        "delta_e_eV"
        in source.reaction(reaction_record_candidate(raw)).records[0].checked_quantities
    )
    assert raw.checked_quantities == frozenset()

    broken_rdkit(ImportError("unrelated graph implementation fault"))
    catalog = EvidenceCatalog.load_paths((snapshot,))
    case = Case(
        "atomic use",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(families=("electron",), processes=("elastic",), layers=()),
    )
    result = analyze(case, catalog)
    reaction = next(iter(result.candidates.reactions.values()))
    request = DataRequest(reaction.id, "state_energy_difference_eV")
    assert result.query(request).document()["value"] == 0
    assert "backends" not in result.metadata
    export.write(tmp_path / "atomic", result)
    assert (
        export.read(tmp_path / "atomic", verify_views=True)["quantity_results"][request.key][
            "value"
        ]
        == 0
    )
    with pytest.raises(ImportError, match="unrelated graph implementation fault"):
        catalog.reaction(reaction_record_candidate(raw))
