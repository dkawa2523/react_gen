"""Choosing a raw graph as an input neither approves it nor asserts a state."""

from copy import deepcopy
from dataclasses import replace
from types import SimpleNamespace

import pytest
from quantity_helpers import required_run_quantities
from workflow_fakes import operation_result

from acquire.snapshot import write as write_snapshot
from reactgen import case as case_module
from reactgen import export, structure_inputs, yamlio
from reactgen.case import Case, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import SourceRef, StateRecord, calculation_record_reference
from reactgen.result_validation import validate_result
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import (
    StructureReference,
    StructureUnavailable,
    physical_state_id,
    structure_key,
)
from reactgen_compute import resolver, seeds, states
from reactgen_workflow import runner, work
from reactgen_workflow.config import Config

TARGET = parse_state_id("H6C2O@ground").id
UPPER = parse_state_id("H6C2O@upper").id


@pytest.fixture
def graph_boundary(monkeypatch):
    # Only these fixture graphs are already independently identified. This fake
    # boundary tests routing/selection; optional tests below exercise real RDKit.
    identities = {
        "CCO": {"C": 2, "H": 6, "O": 1},
        "COC": {"C": 2, "H": 6, "O": 1},
        "[13CH3]CO": {"C": 2, "H": 6, "O": 1},
    }
    # Selection returns a physical ID while the source keeps its spelling.
    # The fixture accepts only the registered graphs and their independently
    # normalized aliases, including explicit-H SMILES when RDKit is available.
    aliases = {}
    for graph, composition in identities.items():
        identifier = physical_state_id(state_id(composition, 0, structure="smiles:" + graph))
        canonical = parse_state_id(identifier).structure.removeprefix("smiles:")
        aliases[graph] = aliases[canonical] = (canonical, composition)

    def key(state):
        if not state.structure:
            return None
        graph = state.structure.removeprefix("smiles:")
        if graph not in aliases:
            raise StructureUnavailable("fixture graph is not independently identified")
        canonical, composition = aliases[graph]
        if state.composition != composition or state.charge != 0:
            raise ValueError("fixture graph inventory contradicts the target")
        return canonical

    def bind(state, graph):
        target = replace(state, structure="smiles:" + graph)
        target = replace(target, structure="smiles:" + key(target))
        return replace(
            target,
            id=state_id(
                state.composition,
                state.charge,
                state.state.kind,
                state.state.label,
                scope=state.state.scope,
                lifetime_class=state.state.lifetime_class,
                identity_scope=state.identity_scope,
                phase=state.phase,
                structure=target.structure,
            ),
        )

    monkeypatch.setattr(structure_inputs, "structure_key", key)
    monkeypatch.setattr(structure_inputs, "bind_structure", bind)
    return bind


def _record(identifier, graph, provider="fixture"):
    candidate = parse_state_id("H6C2O@ground;structure=smiles%3A" + graph)
    return StateRecord(
        identifier,
        candidate,
        source={"provider": provider},
        record_id=identifier,
        provenance=SourceRef(provider=provider),
        candidate_scope="reference_only",
    )


def test_imported_graph_can_be_explicit_input_without_changing_its_qualification(graph_boundary):
    original = _record("raw-ethanol", "CCO")
    catalog = EvidenceCatalog(state_records=(original,))
    request = DataRequest(TARGET, "structure_identity")
    result = structure_inputs.structure_input(request, catalog, DataSelection())
    assert result["status"] == "available"
    assert result["identified_target"] == physical_state_id(original.candidate.id)
    assert result["record_refs"] == [calculation_record_reference(original)]
    assert catalog.state_records == (original,)
    assert original.tier == original.status == "imported"
    assert not original.reviewed_for("structure_identity")
    assert not original.reviewed_for("state_existence")
    assert catalog.declared_states(nomination_only=True) == ()


@pytest.mark.parametrize("reverse", [False, True])
def test_competing_graphs_remain_unresolved_without_an_explicit_source_choice(
    graph_boundary, reverse
):
    records = (_record("alcohol", "CCO", "alcohol_source"), _record("ether", "COC", "ether_source"))
    catalog = EvidenceCatalog(state_records=records[::-1] if reverse else records)
    request = DataRequest(TARGET, "structure_identity")
    ambiguous = structure_inputs.structure_input(request, catalog, DataSelection())
    assert ambiguous["status"] == "identity_unresolved"
    assert len(ambiguous["alternative_state_ids"]) == 2
    policy = DataSelection(
        targets={
            request.target: {
                "structure_identity": QuantitySelection(
                    providers=("ether_source", "alcohol_source")
                )
            }
        }
    )
    chosen = structure_inputs.structure_input(request, catalog, policy)
    assert chosen["status"] == "available"
    assert chosen["identified_target"] == physical_state_id(records[1].candidate.id)
    assert chosen["record_refs"] == [calculation_record_reference(records[1])]
    both = ("ether_source", "alcohol_source")
    allowed = DataSelection(
        targets={
            request.target: {
                "structure_identity": QuantitySelection(
                    mode="only", providers=both[::-1] if reverse else both
                )
            }
        }
    )
    assert structure_inputs.structure_input(request, catalog, allowed) == ambiguous
    by_record = DataSelection(
        targets={request.target: {"structure_identity": QuantitySelection(record="alcohol")}}
    )
    assert structure_inputs.structure_input(request, catalog, by_record)[
        "identified_target"
    ] == physical_state_id(records[0].candidate.id)
    by_record_ref = DataSelection(
        targets={
            request.target: {
                "structure_identity": QuantitySelection(
                    record=calculation_record_reference(records[0])
                )
            }
        }
    )
    assert structure_inputs.structure_input(request, catalog, by_record_ref)[
        "identified_target"
    ] == physical_state_id(records[0].candidate.id)


def test_an_unspecified_nuclear_inventory_cannot_acquire_a_labelled_isotope(graph_boundary):
    labelled = _record("labelled-carbon", "[13CH3]CO")
    catalog = EvidenceCatalog(state_records=(labelled,))
    generic = structure_inputs.structure_input(
        DataRequest(TARGET, "structure_identity"), catalog, DataSelection()
    )
    assert generic["status"] != "available"
    specific = structure_inputs.structure_input(
        DataRequest(labelled.candidate.id, "structure_identity"), catalog, DataSelection()
    )
    assert specific["status"] == "available"
    assert specific["identified_target"] == physical_state_id(labelled.candidate.id)


def test_missing_graph_validation_cannot_be_a_successful_source_resolution(monkeypatch):
    def unavailable(_state):
        raise StructureUnavailable("explicit graph validator is unavailable")

    monkeypatch.setattr(structure_inputs, "structure_key", unavailable)
    outcome = structure_inputs.structure_input(
        DataRequest(TARGET, "structure_identity"),
        EvidenceCatalog(state_records=(_record("raw", "CCO"),)),
        DataSelection(),
    )
    assert outcome["status"] == "not_supported"
    assert "validator" in outcome["reason"]
    assert outcome["record_refs"] == []


def test_case_accepts_a_source_structure_for_an_explicit_product_and_preserves_the_request():
    reaction = RequestedReaction("e + C2H6O -> e + C2H6O@upper", "excitation")
    case = Case(
        "explicit product",
        ("C2H6O",),
        supplies=("e",),
        reactions=(reaction,),
        structures={UPPER: {"from": "evidence"}},
        screening=Screening(families=("electron",), processes=("excitation",), layers=()),
    )
    assert isinstance(case.structures[UPPER], StructureReference)
    assert Case.from_document(case.document()).document() == case.document()
    assert case.document()["structures"][UPPER] == {"from": "evidence"}
    with pytest.raises(ValueError, match="explicit reaction state"):
        replace(case, structures={"H6C2O@other": {"from": "evidence"}})


def test_calculation_binding_retains_the_selected_raw_structure_reference_without_mutating_inputs():
    nominal = TARGET
    identified = physical_state_id(_record("raw", "CCO").candidate.id)
    reference = calculation_record_reference(_record("raw", "CCO"))
    current = SimpleNamespace(
        analysis=SimpleNamespace(
            target_aliases={nominal: identified},
            structure_resolutions={
                nominal: {
                    "status": "available",
                    "identified_target": identified,
                    "record_refs": [reference],
                }
            },
        )
    )
    inputs = {
        "states": {
            "C2H6O": {
                "initial_geometry": {"method": "etkdgv3", "seed": 42},
                "multiplicity": 1,
                "electronic_state": "declared singlet",
            }
        }
    }
    original = deepcopy(inputs)
    bound = runner._calculation_inputs(inputs, current)
    assert inputs == original
    assert set(bound["states"]) == {identified}
    assert bound["states"][identified]["initial_geometry"]["structure_record"] == reference
    duplicate = inputs | {"states": inputs["states"] | {identified: inputs["states"]["C2H6O"]}}
    with pytest.raises(ValueError, match="duplicate calculation state"):
        runner._calculation_inputs(duplicate, current)


def test_two_path_inputs_cannot_silently_collapse_after_a_structure_alias():
    current = SimpleNamespace(
        analysis=SimpleNamespace(
            target_aliases={"rxn_old_a": "rxn_effective", "rxn_old_b": "rxn_effective"},
            structure_resolutions={},
        )
    )
    inputs = {
        "paths": {
            "rxn_old_a": {"saddle": "first physical input"},
            "rxn_old_b": {"saddle": "different physical input"},
        }
    }
    with pytest.raises(ValueError, match="duplicate.*path"):
        runner._calculation_inputs(inputs, current)


def test_real_graph_source_binds_the_explicit_product_without_asserting_existence():
    source = _record("product-graph", "CCO")
    source = replace(source, candidate=parse_state_id("H6C2O@upper;structure=smiles%3ACCO"))
    try:
        structure_key(source.candidate)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    reaction = RequestedReaction("e + C2H6O -> e + C2H6O@upper", "excitation")
    case = Case(
        "declared product graph",
        ("C2H6O",),
        supplies=("e",),
        reactions=(reaction,),
        structures={UPPER: {"from": "evidence"}},
        screening=Screening(families=("electron",), processes=("excitation",), layers=("state",)),
        limits=Limits(max_depth=1, max_atoms=9),
    )
    result = analyze(case, EvidenceCatalog(state_records=(source,)))
    identified = result.target_aliases[UPPER]
    assert identified == physical_state_id(source.candidate.id)
    assert identified in result.candidates.states
    assert result.metadata["input_structure_bindings"][identified]["record_refs"] == [
        calculation_record_reference(source)
    ]
    assert result.evaluation.state_assessments[identified]["state"].verdict == "unknown"


def test_source_product_binding_survives_case_normalization_and_saved_references(graph_boundary):
    source = replace(
        _record("product-graph", "CCO"),
        candidate=parse_state_id("H6C2O@upper;structure=smiles%3ACCO"),
    )
    case = Case(
        "explicit product routing",
        ("C2H6O",),
        supplies=("e",),
        reactions=(RequestedReaction("e + C2H6O -> e + C2H6O@upper", "excitation"),),
        structures={UPPER: {"from": "evidence"}},
        screening=Screening(families=("electron",), processes=("excitation",), layers=("state",)),
        limits=Limits(max_depth=1, max_atoms=9),
    )
    result = analyze(case, EvidenceCatalog(state_records=(source,)))
    identified = physical_state_id(source.candidate.id)
    assert result.target_aliases[UPPER] == identified
    assert identified in result.candidates.states
    assert "feed" not in result.candidates.states[identified].classes
    assert result.metadata["input_structure_bindings"][identified]["record_refs"] == [
        calculation_record_reference(source)
    ]
    assert result.evaluation.state_assessments[identified]["state"].verdict == "unknown"
    payload = export.document(result)
    validate_result(payload)


def test_unresolved_source_input_cannot_fall_back_to_an_existing_verified_alias(
    tmp_path, monkeypatch, graph_boundary
):
    records = (_record("alcohol", "CCO"), _record("ether", "COC"))
    catalog = EvidenceCatalog(state_records=records)
    # A pre-existing alias is a separate scientific input. It must not resolve
    # an explicitly requested, competing set of raw source structures.
    monkeypatch.setattr(
        EvidenceCatalog,
        "verified_state_aliases",
        lambda _self, _targets=None: {TARGET: records[0].candidate},
    )
    config_file = tmp_path / "config.yaml"
    config_file.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["C2H6O"], "structures": {TARGET: {"from": "evidence"}}},
                "exploration": {"families": []},
                "assessments": [],
                "data": {"operations": []},
                "output": {"directory": "out"},
                "delivery": {"quantities": {}},
            }
        ),
        encoding="utf-8",
    )
    current = work.evaluate(Config.load(config_file), catalog)
    assert current.analysis.input["structures"][TARGET] == {"from": "evidence"}
    assert current.analysis.metadata["supply_state_ids"] == [TARGET]
    assert current.analysis.structure_resolutions[TARGET]["status"] == "identity_unresolved"
    assert current.analysis.target_aliases.get(TARGET, TARGET) == TARGET
    (key,) = current.delivery.required_keys
    result = current.analysis.quantity_results[key]
    assert result.request.target == TARGET
    outcome = result.document()
    assert outcome["status"] == "identity_unresolved"
    assert set(outcome["record_refs"]) == {
        calculation_record_reference(record) for record in records
    }
    validate_result(export.document(current.analysis))


def test_global_structure_source_selection_survives_saving_without_policy_contradictions(
    graph_boundary,
):
    chosen = _record("selected-original", "CCO", "selected_source")
    other = _record("other-original", "COC", "other_source")
    case = Case(
        "source policy",
        ("C2H6O",),
        structures={TARGET: {"from": "evidence"}},
        data_selection=DataSelection(
            quantities={
                "structure_identity": QuantitySelection(mode="only", providers=("selected_source",))
            }
        ),
        screening=Screening(families=(), layers=()),
    )
    result = analyze(case, EvidenceCatalog(state_records=(chosen, other)))
    payload = export.document(result)
    assert payload["metadata"]["input_structure_bindings"][TARGET]["record_refs"] == [
        calculation_record_reference(chosen)
    ]
    validate_result(payload)
    inconsistent = deepcopy(payload)
    inconsistent["input"]["data_selection"]["quantities"]["structure_identity"]["providers"] = [
        "different_source"
    ]
    with pytest.raises(ValueError, match="structure|selection"):
        validate_result(inconsistent)


def test_source_resolution_prepares_calculation_only_after_the_graph_is_available(
    tmp_path, monkeypatch, graph_boundary
):
    # Known fixture graphs cross the input boundary without requiring the
    # optional native validator. This test exercises resolution, not embedding.
    monkeypatch.setattr(
        case_module,
        "input_structure",
        lambda state, mapped: (graph_boundary(state, mapped), None) if mapped else (state, None),
    )
    original_target = _record("source-graph", "CCO").candidate.id
    identified = physical_state_id(original_target)
    acquired, calculated = [], []

    def acquire(job, out):
        acquired.append(job)
        snapshot = write_snapshot(
            out,
            "state_property",
            {"provider": "fixture", "citation": "fixture identity declaration"},
            [
                {
                    "species": original_target,
                    "phase": "gas",
                    "candidate_scope": "reference_only",
                    "review_scope": ["structure_identity"],
                }
            ],
        )
        return operation_result(job, {"snapshot": snapshot}, identified_target=identified)

    def prepare_calculation(operation, requests, inputs, resources, **kwargs):
        # This fixture owns only the producer boundary: raw graph validation and
        # scientific calculation acceptance have separate tests.
        if not parse_state_id(requests[0].target).structure:
            return (), tuple(
                DataAttempt(request, "needs_input", "SMILES pending") for request in requests
            )
        return (
            PreparedJob(
                "compute." + operation,
                {"target": requests[0].target},
                tuple(requests),
                tuple(request.key for request in requests),
            ),
        ), ()

    def calculate(job, out):
        requests = job.requests
        calculated.append(tuple(requests))
        snapshot = write_snapshot(
            out,
            "state_property",
            {"provider": "fixture quantity"},
            [
                {
                    "species": request.target,
                    "phase": "gas",
                    "candidate_scope": "reference_only",
                    "property": request.quantity,
                    "value": 10.0,
                    "unit": "eV",
                    "definition": "adiabatic",
                    "method": "evaluated",
                    "status": "reviewed",
                    "tier": "reviewed",
                    "review_scope": [request.quantity],
                }
                for request in requests
            ],
        )
        return operation_result(job, {"snapshot": snapshot})

    monkeypatch.setattr(runner, "acquire_job", acquire)
    monkeypatch.setattr(runner, "prepare_calculation", prepare_calculation)
    monkeypatch.setattr(runner, "calculate_job", calculate)
    config_file = tmp_path / "config.yaml"
    config_file.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["C2H6O"], "structures": {TARGET: {"from": "evidence"}}},
                "exploration": {"families": []},
                "assessments": [],
                "data": {
                    "operations": [
                        {
                            "id": "calc",
                            "operation": "compute.endpoints",
                            "when": "always",
                            "for": ["delivery"],
                        },
                        {
                            "id": "source",
                            "operation": "acquire",
                            "source": "pubchem",
                            "when": "always",
                            "for": ["delivery"],
                        },
                    ]
                },
                "output": {"directory": "out"},
                "delivery": {
                    "quantities": {
                        "targets": {"IE": {"target": TARGET, "quantity": "ionization_energy_eV"}}
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    result = runner.run(Config.load(config_file))
    assert result.complete
    assert all(
        value == "available"
        for value in (outcome["status"] for outcome in required_run_quantities(result).values())
    )
    assert [[request.target for request in call] for call in calculated] == [[identified]]
    # The refined target needs a new scientific projection; HTTP-session tests
    # separately check that its original response is reused without a new GET.
    assert [job.requests[0].target for job in acquired] == [TARGET, identified]
    assert all(row["status"] == "completed" for row in result.report["providers"])
    assert [row["id"] for row in result.report["providers"]].count("calc") == 1


def test_out_of_scope_structure_policy_is_queried_without_a_second_analysis(
    tmp_path, monkeypatch, graph_boundary
):
    document = {
        "case": {"gases": ["Ar"]},
        "exploration": {"families": []},
        "assessments": [],
        "data": {
            "operations": [],
            "selection": {
                "targets": {
                    TARGET: {
                        "structure_identity": {"providers": ["ether_source", "alcohol_source"]}
                    }
                }
            },
        },
        "output": {"directory": "out"},
        "delivery": {
            "quantities": {
                "targets": {
                    "future_structure": {"target": TARGET, "quantity": "structure_identity"}
                }
            }
        },
    }
    config_file = tmp_path / "config.yaml"
    config_file.write_text(yamlio.dump(document), encoding="utf-8")
    config = Config.load(config_file)
    records = (_record("alcohol", "CCO", "alcohol_source"), _record("ether", "COC", "ether_source"))
    catalog = EvidenceCatalog(state_records=records)
    real_analyze, calls = work.analyze, []

    def counted(*args, **kwargs):
        calls.append(1)
        return real_analyze(*args, **kwargs)

    monkeypatch.setattr(work, "analyze", counted)
    result = work.evaluate(config, catalog)
    assert calls == [1]
    assert TARGET not in result.analysis.candidates.states
    assert result.delivery.selection_pending == []
    (outcome,) = (value.document() for value in result.analysis.quantity_results.values())
    assert outcome["status"] == "available"
    assert outcome["identified_target"] == physical_state_id(records[1].candidate.id)
    assert outcome["record_refs"] == [calculation_record_reference(records[1])]
    assert catalog.state_records == records


def test_a_known_bad_original_is_not_accepted_as_a_raw_structure_input(graph_boundary):
    record = replace(
        _record("damaged-original", "CCO"), calculation_asset_error="original sha256 mismatch"
    )
    outcome = structure_inputs.structure_input(
        DataRequest(TARGET, "structure_identity"),
        EvidenceCatalog(state_records=(record,)),
        DataSelection(),
    )
    assert outcome["status"] != "available"
    assert outcome["record_refs"] == []


def test_embedding_provenance_keeps_the_source_reference_through_input_validation(monkeypatch):
    # This exercises provenance transport only; it does not claim that a fake
    # embedding establishes a graph, an electronic state or a stationary point.
    identifier = state_id({"H": 2, "O": 1}, 0, "ground", structure="smiles:O")
    reference = "record-ref:" + "a" * 64
    atoms = [
        SimpleNamespace(GetSymbol=lambda symbol=symbol: symbol, GetIsotope=lambda: 0)
        for symbol in ("O", "H", "H")
    ]
    coordinates = [[0.0, 0.0, 0.0], [0.9, 0.0, 0.0], [-0.3, 0.8, 0.0]]
    molecule = SimpleNamespace(
        GetAtoms=lambda: atoms,
        GetConformer=lambda: SimpleNamespace(
            GetPositions=lambda: SimpleNamespace(tolist=lambda: coordinates)
        ),
    )

    def graph_key(state):
        assert state.id == identifier
        return "O"

    def embed(target, smiles, seed):
        assert (target, smiles, seed) == (identifier, "O", 42)
        return molecule

    monkeypatch.setattr(seeds, "structure_key", graph_key)
    monkeypatch.setattr(seeds, "_embed", embed)
    monkeypatch.setattr(seeds, "rdkit_version", lambda: "fixture")
    inputs = {
        "initial_geometry": {"method": "etkdgv3", "seed": 42, "structure_record": reference},
        "multiplicity": 1,
        "electronic_state": "requester assigned singlet",
    }
    generated = seeds.initial_geometry(identifier, inputs)
    assert generated["geometry"] == coordinates
    assert generated["geometry_source"]["structure_record"] == reference
    assert states._geometry_source(generated["geometry_source"]) == generated["geometry_source"]
    assert generated["multiplicity"] == inputs["multiplicity"]
    assert generated["electronic_state"] == inputs["electronic_state"]


def test_a_pending_source_graph_is_missing_input_before_any_engine_call(tmp_path):
    seed = {
        "initial_geometry": {"method": "etkdgv3", "seed": 42},
        "multiplicity": 1,
        "electronic_state": "requester assigned singlet",
    }
    inputs = {
        "model": {"method": "hf", "basis": "cc-pvdz"},
        "states": {
            "H2O": seed,
            "H2O+": seed | {"multiplicity": 2, "electronic_state": "requester assigned doublet"},
        },
    }
    request = DataRequest("H2O@ground", "ionization_energy_eV", "H2O+@ground")
    result = resolver.resolve("endpoints", (request,), inputs, tmp_path / "pending")
    assert [(attempt.request.target, attempt.status) for attempt in result.attempts] == [
        (request.target, "needs_input")
    ]
    assert "SMILES" in result.attempts[0].reason
    assert set(result.artifacts) == {"input"}


@pytest.mark.parametrize(
    "declaration", [{"method": "unsupported", "seed": 42}, {"method": "etkdgv3", "seed": 0}]
)
def test_invalid_seed_syntax_is_not_hidden_by_a_pending_source_graph(tmp_path, declaration):
    state = {
        "initial_geometry": declaration,
        "multiplicity": 1,
        "electronic_state": "requester assigned singlet",
    }
    inputs = {
        "model": {"method": "hf", "basis": "cc-pvdz"},
        "states": {"H2O": state, "H2O+": state | {"multiplicity": 2}},
    }
    request = DataRequest("H2O@ground", "ionization_energy_eV", "H2O+@ground")
    with pytest.raises(ValueError, match="etkdgv3 and a positive"):
        resolver.resolve("endpoints", (request,), inputs, tmp_path / "invalid")
