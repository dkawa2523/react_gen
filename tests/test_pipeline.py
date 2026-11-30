"""Current canonical analysis, persistence and saved scientific views."""

from __future__ import annotations

import hashlib
from copy import deepcopy
from csv import DictReader
from dataclasses import replace
from pathlib import Path

import pytest
import yaml
from quantity_helpers import saved_quantities

from reactgen import export, ingest, needs, result_data
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.dnt import dnt_inputs
from reactgen.evidence import EvidenceCatalog
from reactgen.pathway import analyze_pathways, checked_pathway_query
from reactgen.pipeline import analyze
from reactgen.presentation import registered_records
from reactgen.reaction_selection import selected_reactions
from reactgen.records import Property, ReactionRecord, StateRecord, normalized_dataset
from reactgen.result_data import analysis_view, selection_view

FIXTURE = Path(__file__).parent / "fixtures" / "mini"


def result(*, screening: Screening | None = None):
    case = Case(
        "analysis",
        ("Ar",),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=screening or Screening(),
    )
    catalog = EvidenceCatalog.load_paths(())
    analysis = analyze(case, catalog)
    return analysis


def dump(path: Path, value: dict) -> None:
    path.write_text(yaml.safe_dump(value), encoding="utf-8")


def test_normal_analysis_does_not_request_optional_kinetic_or_channel_support() -> None:
    case = Case("physical candidates", ("Ar",), limits=Limits(max_atoms=1, max_depth=1))
    result = analyze(case, EvidenceCatalog())
    saved = export.document(result)
    assert not any(
        row["request"]["quantity"] == "rate_coefficient"
        for row in saved["quantity_results"].values()
    )
    assert all(
        not {"kinetics", "reaction_evidence"} & row["assessments"].keys()
        for row in saved["reactions"]
    )

    explicit = analyze(
        replace(
            case,
            screening=Screening(layers=("state", "kinetics", "reaction_evidence")),
        ),
        EvidenceCatalog(),
    )
    assert all(
        {"kinetics", "reaction_evidence"} <= row.keys()
        for row in explicit.evaluation.reaction_assessments.values()
    )


def test_live_selection_uses_the_saved_scientific_projection_without_building_views(
    monkeypatch,
) -> None:
    analysis = result()
    saved = export.document(analysis)

    def unexpected_output_work(*args, **kwargs):
        raise AssertionError("live selection must not build CSV or load the public schema")

    monkeypatch.setattr(export, "csv_views", unexpected_output_work)
    monkeypatch.setattr(result_data, "_state_document", unexpected_output_work)
    monkeypatch.setattr(result_data, "_reaction_evidence_payload", unexpected_output_work)
    live = selection_view(analysis)
    assert set(live) == {"input", "metadata", "states", "reactions"}
    assert live["input"] == saved["input"]
    assert [
        row["id"] for row in selected_reactions(live, verdicts={"equation_consistency": "pass"})
    ] == [row["id"] for row in selected_reactions(saved, verdicts={"equation_consistency": "pass"})]


def test_live_selection_rejects_a_missing_scientific_result_before_using_it() -> None:
    analysis = result()
    analysis.evaluation.state_assessments.pop(next(iter(analysis.candidates.states)))
    with pytest.raises(ValueError, match="same candidates and evidence"):
        analysis_view(analysis)


def test_property_qualification_does_not_change_candidate_scope() -> None:
    case = Case(
        "test",
        ("Ar", "F2"),
        limits=Limits(max_atoms=2, max_depth=3, max_reactions=1500),
    )
    original = EvidenceCatalog.load_paths((FIXTURE,))
    changed = replace(
        original,
        state_records=tuple(
            replace(record, status="rejected") for record in original.state_records
        ),
    )
    first = analyze(case, original)
    second = analyze(case, changed)

    def mechanical(analysis):
        return {
            item.key
            for item in analysis.candidates.reactions.values()
            if item.origin == "mechanical"
        }

    assert mechanical(first) == mechanical(second)
    assert first.metadata["supply_state_ids"] == second.metadata["supply_state_ids"]


@pytest.mark.parametrize(
    "kind", ["state", "energy_relation", "product_resolved", "rate_coefficient"]
)
def test_snapshot_values_require_explicit_candidate_nomination(tmp_path: Path, kind: str) -> None:
    target = "Ar@reference_level"
    proposal = RequestedReaction(f"e + Ar -> e + {target}", "excitation")
    record = (
        {
            "species": target,
            "phase": "gas",
            "property": "excitation_energy_eV",
            "value": 2.0,
            "unit": "eV",
        }
        if kind == "state"
        else {
            "reaction": proposal.equation,
            "type": proposal.process,
            "channel_scope": "product_resolved" if kind == "rate_coefficient" else kind,
        }
    )
    if kind == "rate_coefficient":
        record.update(
            kind="rate_coefficient", form="constant", parameters={"value": 1e-15}, unit="m3/s"
        )
    case = Case("reference role", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1))
    baseline = analyze(case, EvidenceCatalog())
    source = tmp_path / "snapshot.yaml"
    snapshot_kind = "state_property" if kind == "state" else "reaction"
    dump(source, {"snapshot_version": 3, "kind": snapshot_kind, "records": [record]})
    catalog = EvidenceCatalog.load_paths((source,))
    assert target in {state.id for state in catalog.declared_states()}
    result = analyze(case, catalog)
    assert result.candidates.states == baseline.candidates.states
    assert result.candidates.reactions == baseline.candidates.reactions
    assert result.metadata["generation"] == baseline.metadata["generation"]

    dump(
        source,
        {
            "snapshot_version": 3,
            "kind": snapshot_kind,
            "candidate_scope": "nominate",
            "records": [record],
        },
    )
    nominated = analyze(case, EvidenceCatalog.load_paths((source,)))
    assert target in nominated.candidates.states
    assert set(nominated.candidates.reactions) > set(baseline.candidates.reactions)
    assert nominated.metadata["supply_state_ids"] == baseline.metadata["supply_state_ids"]


@pytest.mark.parametrize("kind", ["state", "reaction"])
def test_python_scientific_records_require_explicit_candidate_nomination(kind: str) -> None:
    target = "Ar@python_level"
    state = parse_state_id(target)
    assert state is not None
    proposal = RequestedReaction(f"e + Ar -> e + {target}", "excitation")
    record = (
        StateRecord(target, state, properties={"excitation_energy_eV": Property(2.0, "eV")})
        if kind == "state"
        else ReactionRecord(
            "level-channel-data",
            proposal.candidate.equation_key,
            "electron",
            "excitation",
            proposal.states,
            datasets=(
                normalized_dataset(
                    {
                        "kind": "rate_coefficient",
                        "form": "constant",
                        "parameters": {"value": 1e-15},
                        "unit": "m3/s",
                    }
                ),
            ),
        )
    )

    def catalog(source):
        return (
            EvidenceCatalog(state_records=(source,))
            if isinstance(source, StateRecord)
            else EvidenceCatalog(reaction_records=(source,))
        )

    case = Case(
        "Python reference", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)
    )
    baseline = analyze(case, EvidenceCatalog())
    referenced = analyze(case, catalog(record))
    assert record.candidate_scope == "reference_only"
    assert referenced.candidates.states == baseline.candidates.states
    assert referenced.candidates.reactions == baseline.candidates.reactions
    nominated = analyze(case, catalog(replace(record, candidate_scope="nominate")))
    assert target in nominated.candidates.states
    assert proposal.candidate.id in nominated.candidates.reactions
    assert nominated.metadata["supply_state_ids"] == baseline.metadata["supply_state_ids"]


def test_overlay_values_and_channel_claims_do_not_implicitly_nominate(tmp_path: Path) -> None:
    target = "Ar@overlay_level"
    proposal = RequestedReaction(f"e + Ar -> e + {target}", "excitation")
    state = {
        "record_id": "level-property",
        "phase": "gas",
        "property": "excitation_energy_eV",
        "value": 2.0,
        "unit": "eV",
    }
    channel = {"id": "channel-claim", "reaction": proposal.equation, "type": proposal.process}
    rate = {
        "id": "rate",
        "kind": "rate_coefficient",
        "form": "constant",
        "parameters": {"value": 1e-15},
        "unit": "m3/s",
    }
    overlay = {
        "state_records": {target: [state]},
        "reaction_records": {proposal.candidate.id: [channel]},
        "datasets": {proposal.candidate.id: [rate]},
    }
    source = tmp_path / "overlay.yaml"
    dump(source, overlay)
    case = Case(
        "overlay reference", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)
    )
    baseline = analyze(case, EvidenceCatalog())
    catalog = EvidenceCatalog.load_paths((source,))
    assert catalog.state_records[0].candidate_scope == "reference_only"
    assert catalog.reaction_records[0].candidate_scope == "reference_only"
    referenced = analyze(case, catalog)
    assert referenced.candidates.states == baseline.candidates.states
    assert referenced.candidates.reactions == baseline.candidates.reactions

    state["candidate_scope"] = channel["candidate_scope"] = "nominate"
    dump(source, overlay)
    nominated = analyze(case, EvidenceCatalog.load_paths((source,)))
    assert target in nominated.candidates.states
    assert proposal.candidate.id in nominated.candidates.reactions
    assert nominated.metadata["supply_state_ids"] == baseline.metadata["supply_state_ids"]


def test_reaction_quantities_are_inspectable_without_changing_the_reaction_judgments(
    tmp_path: Path,
    capsys,
) -> None:
    request = RequestedReaction("H + Cl2 -> HCl + Cl", "net_group_transfer")
    case = Case(
        "candidate quantities",
        ("H", "Cl2"),
        reactions=(request,),
        limits=Limits(max_atoms=3, max_depth=1),
    )
    snapshot = tmp_path / "snapshot.yaml"
    rows = [
        {
            "reaction": request.equation,
            "type": request.process if temperature == 298.15 else "attested",
            "channel_scope": "energy_relation",
            "energy_properties": {
                "delta_h_standard_eV": {
                    "value": value,
                    "unit": "eV",
                    "definition": "standard_reaction_enthalpy",
                    **({"qualifier": "upper limit"} if temperature == 500 else {}),
                    "reaction_conditions": {
                        "temperature_K": temperature,
                        "standard_pressure_Pa": 100000,
                    },
                    "tier": "imported",
                },
            },
        }
        for value, temperature in ((-1.96, 298.15), (-1.98, 500))
    ]
    dump(
        snapshot,
        {
            "snapshot_version": 3,
            "kind": "reaction",
            "candidate_scope": "reference_only",
            "records": rows,
        },
    )
    baseline = analyze(case, EvidenceCatalog())
    analysis = analyze(case, EvidenceCatalog.load_paths((snapshot,)))
    out = tmp_path / "out"
    export.write(out, analysis)
    document = export.read(out, verify_views=True)
    rid = request.candidate.id
    saved = next(item for item in document["reactions"] if item["id"] == rid)
    baseline_document = export.document(baseline)
    original = next(item for item in baseline_document["reactions"] if item["id"] == rid)
    assert saved["assessments"] == original["assessments"]
    assert saved_quantities(document, rid) == saved_quantities(baseline_document, rid)
    assert set(analysis.candidates.reactions) == set(baseline.candidates.reactions)
    assert document["pathways"] == baseline_document["pathways"]

    offers = registered_records(document, rid, "delta_h_standard_eV", detail=True)["records"]
    assert len(offers) == 2
    assert {row["energy_role"] for row in offers} == {"declaration"}
    exact = next(record for record in offers if record["target_match"] == "exact")
    related = next(record for record in offers if record["target_match"] == "related")
    assert exact["process"] == request.process
    assert related["process"] == "attested"
    assert related["energy_properties"]["delta_h_standard_eV"]["qualifier"] == "upper limit"
    assert saved["evidence"]["related_records"][0]["id"] == related["id"]
    assert registered_records(document, rid, "state_energy_difference_eV")["records"] == []
    with (out / "reaction_quantities.csv").open(encoding="utf-8", newline="") as stream:
        projected = [row for row in DictReader(stream) if row["id"] == rid]
    assert {(row["value"], float(row["temperature_K"])) for row in projected} == {
        ("-1.96", 298.15),
    }
    assert {row["record_ref"] for row in projected} == {exact["record_ref"]}
    assert main(["records", str(out), "--target", rid, "--quantity", "delta_h_standard_eV"]) == 0
    cli_records = yaml.safe_load(capsys.readouterr().out)["records"]
    assert {row["process"]: row["target_match"] for row in cli_records} == {
        request.process: "exact",
        "attested": "related",
    }
    assert main(["view", str(out), "--kind", "network"]) == 0
    html = (out / "graphs" / "network.html").read_text(encoding="utf-8")
    assert exact["record_ref"] in html
    assert related["record_ref"] not in html

    for field, value in (("process", "attested"), ("stabilization", "radiative")):
        forged = deepcopy(document)
        altered = next(row for row in forged["reactions"] if row["id"] == rid)
        altered["evidence"]["observable_records"][0][field] = value
        forged["helper_views"] = {
            name: hashlib.sha256(content.encode()).hexdigest()
            for name, content in export.csv_views(forged).items()
        }
        with pytest.raises(ValueError, match="observable record contradicts its physical target"):
            export.validate(forged)

    record = saved["evidence"]["observable_records"][0]
    third_body, surface, left, right = record["equation_key"]
    record["equation_key"] = [third_body, surface, right, left]
    document["helper_views"] = {
        name: hashlib.sha256(content.encode()).hexdigest()
        for name, content in export.csv_views(document).items()
    }
    tampered = tmp_path / "tampered.yaml"
    dump(tampered, document)
    with pytest.raises(ValueError, match="contradicts its physical target"):
        export.read(tampered)

    baseline_out = tmp_path / "baseline"
    export.write(baseline_out, baseline)
    assert not (baseline_out / "reaction_quantities.csv").exists()
    export.read(baseline_out, verify_views=True)


def test_source_states_reenter_generation_without_becoming_particle_supplies() -> None:
    ground, excited, electron = (parse_state_id(name) for name in ("Ar", "Ar@source_level", "e"))
    assert ground is not None
    assert excited is not None
    assert electron is not None
    declared = replace(excited, classes=frozenset({"feed"}))
    source = ReactionRecord(
        "source-excitation",
        (
            None,
            None,
            ((ground.id, 1.0), (electron.id, 1.0)),
            ((excited.id, 1.0), (electron.id, 1.0)),
        ),
        "electron",
        "excitation",
        (ground, declared, electron),
        candidate_scope="nominate",
    )
    contradiction = RequestedReaction("e + Ar -> e + Ne", "excitation")
    refuted = ReactionRecord(
        "refuted inventory",
        contradiction.candidate.equation_key,
        "electron",
        "excitation",
        contradiction.states,
        candidate_scope="nominate",
    )
    catalog = EvidenceCatalog(reaction_records=(source, refuted))
    result = analyze(
        Case("source expansion", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=3)),
        catalog,
    )
    assert excited.id in result.candidates.states
    assert excited.id not in result.metadata["supply_state_ids"]
    assert "feed" not in result.candidates.states[excited.id].classes
    assert "feed" in catalog.reaction_records[0].states[1].classes
    assert any(
        reaction.origin == "mechanical"
        and excited.id in {term.species for term in reaction.reactants}
        for reaction in result.candidates.reactions.values()
    )
    assert "Ne@ground" in result.candidates.states
    assert all(
        term.species != "Ne@ground"
        for reaction in result.candidates.reactions.values()
        for term in reaction.reactants
    )
    assert (
        result.evaluation.reaction_assessments[contradiction.candidate.id]["conservation"].verdict
        == "fail"
    )


def test_rejected_source_is_preserved_only_when_its_channel_is_independently_proposed(
    tmp_path: Path,
) -> None:
    proposed = RequestedReaction("e + Ar+ -> Ar^2+ + 2 e", "ionization")
    source = tmp_path / "source.yaml"
    dump(
        source,
        {
            "kind": "reaction",
            "snapshot_version": 3,
            "records": [
                {
                    "reaction": proposed.equation,
                    "type": proposed.process,
                    "channel_scope": "product_resolved",
                    "status": "rejected",
                }
            ],
        },
    )
    catalog = EvidenceCatalog.load_paths((source,))
    case = Case(
        "rejected proposal",
        ("Ar",),
        supplies=("e", "Ar+"),
        limits=Limits(max_atoms=1, max_depth=1),
        screening=Screening(layers=("state", "energy", "reaction_evidence")),
    )
    candidates = analyze(case, catalog).candidates
    assert proposed.candidate.id not in candidates.reactions
    assert "Ar^2+@ground" not in candidates.states

    saved = export.document(analyze(replace(case, reactions=(proposed,)), catalog))
    reaction = next(item for item in saved["reactions"] if item["id"] == proposed.candidate.id)
    assert reaction["origin"] == "requested"
    assert [record["status"] for record in reaction["evidence"]["records"]] == ["rejected"]
    assert reaction["assessments"]["reaction_evidence"]["verdict"] == "unknown"


def test_qualified_source_transform_and_checked_route_do_not_depend_on_snapshot_order(
    tmp_path: Path,
) -> None:
    channel = RequestedReaction("Ar@upper + Ne -> Ar@lower + Ne", "quenching")
    transform = {
        "kind": "level_transition",
        "initial": "Ar@upper",
        "final": "Ar@lower",
        "collider": "Ne@ground",
    }
    good = {
        "id": "good",
        "reaction": channel.equation,
        "type": channel.process,
        "status": "reviewed",
        "review_scope": ["channel_assertion"],
        "transformation": transform,
        "energy_properties": {
            "delta_e_eV": {
                "value": -1,
                "unit": "eV",
                "definition": "products_minus_reactants",
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["delta_e_eV"],
            }
        },
    }
    bad = good | {
        "id": "bad",
        "status": "rejected",
        "transformation": transform | {"initial": "Ar@ground"},
    }
    unrelated = good | {
        "id": "only energy",
        "review_scope": ["delta_e_eV"],
        "transformation": transform | {"initial": "Ar@ground"},
    }
    case = Case(
        "source transformation",
        ("Ne",),
        supplies=("Ar@upper",),
        conditions=Conditions(collision_energy_eV=5, collision_energy_frame="com"),
        limits=Limits(max_atoms=1, max_depth=1),
    )
    source = tmp_path / "source.yaml"
    for records in ([good, bad, unrelated], [unrelated, bad, good]):
        dump(
            source,
            {
                "snapshot_version": 3,
                "kind": "reaction",
                "candidate_scope": "nominate",
                "records": records,
            },
        )
        saved = export.document(analyze(case, EvidenceCatalog.load_paths((source,))))
        reaction = next(item for item in saved["reactions"] if item["id"] == channel.candidate.id)
        assert reaction["transformation"] == transform
        assert reaction["assessments"]["consistency"]["verdict"] == "pass"
        assert {record["status"] for record in reaction["evidence"]["records"]} == {
            "reviewed",
            "rejected",
        }
        assert {
            record["transformation"]["initial"] for record in reaction["evidence"]["records"]
        } == {"Ar@upper", "Ar@ground"}
        checked = checked_pathway_query(saved["states"], saved["reactions"], saved["pathways"])
        assert channel.candidate.id in checked["checked"]["reaction_layers"]


def test_deeper_source_chain_cannot_preempt_a_shallower_mechanical_expansion() -> None:
    ground, first, second, electron = (
        parse_state_id(name) for name in ("Ar", "Ar@first", "Ar@second", "e")
    )
    assert all(state is not None for state in (ground, first, second, electron))
    records = tuple(
        ReactionRecord(
            f"source-{parent.id}",
            (
                None,
                None,
                ((parent.id, 1.0), (electron.id, 1.0)),
                ((target.id, 1.0), (electron.id, 1.0)),
            ),
            "electron",
            "excitation",
            (parent, target, electron),
            candidate_scope="nominate",
        )
        for parent, target in ((ground, first), (first, second))
    )
    result = analyze(
        Case("depth", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=2)),
        EvidenceCatalog(reaction_records=records),
    ).candidates
    assert result.states[second.id].depth == 1
    assert any(
        row.process == "elastic" and {term.species for term in row.reactants} == {second.id, "e"}
        for row in result.reactions.values()
    )


@pytest.mark.parametrize(
    ("depth", "energy", "verdict"), [(2, 0, "fail"), (2, 20, "pass"), (1, 20, "pass")]
)
def test_requested_intermediate_extends_bounded_discovery_without_becoming_feed(
    depth: int, energy: float, verdict: str
) -> None:
    request = RequestedReaction("e + Ar+ -> Ar^2+ + 2 e", "ionization")
    downstream = RequestedReaction("e + Ar^2+ -> Ar^3+ + 2 e", "ionization")
    disconnected = RequestedReaction("e + Ne^2+ -> Ne^3+ + 2 e", "ionization")
    unbalanced = RequestedReaction("e + Ar+ -> Xe^2+ + 2 e", "ionization")
    catalog = EvidenceCatalog(
        reaction_records=(
            ReactionRecord(
                "synthetic endpoint difference",
                request.candidate.equation_key,
                "electron",
                "ionization",
                request.states,
                channel_scope="energy_relation",
                candidate_scope="reference_only",
                energy_properties={
                    "delta_e_eV": Property(
                        12.0,
                        "eV",
                        tier="reviewed",
                        definition="products_minus_reactants",
                        review_scope=("delta_e_eV",),
                    )
                },
            ),
            ReactionRecord(
                "downstream channel",
                downstream.candidate.equation_key,
                "electron",
                "ionization",
                downstream.states,
                candidate_scope="nominate",
            ),
        )
    )
    analysis = analyze(
        Case(
            "nominated intermediate",
            ("Ar",),
            conditions=Conditions(
                collision_energy_eV=energy,
                collision_energy_frame="com",
                projectile_state="e",
                target_state="Ar+",
            ),
            limits=Limits(max_atoms=1, max_depth=depth),
            supplies=("e", "Ar+"),
            reactions=(request, disconnected, unbalanced),
        ),
        catalog,
    )
    saved = export.document(analysis)
    reactions = analysis.candidates.reactions
    assert saved["pathways"]["seeds"] == ["Ar+@ground", "Ar@ground", "e"]
    assert reactions[request.candidate.id].origin == "requested"
    assert (
        analysis.evaluation.reaction_assessments[request.candidate.id]["energy"].verdict == verdict
    )
    assert reactions[disconnected.candidate.id].depth == 0
    assert reactions[unbalanced.candidate.id].depth == 0
    assert not any(
        {"Ne^3+@ground", "Xe^2+@ground"}.intersection(term.species for term in row.reactants)
        for row in reactions.values()
    )
    assert (downstream.candidate.id in reactions) == (depth == 2)
    if depth == 2:
        assert reactions[downstream.candidate.id].origin == "attested_only"
        assert any(
            row.origin == "mechanical"
            and row.process == "elastic"
            and {term.species for term in row.reactants} == {"e", "Ar^2+@ground"}
            for row in reactions.values()
        )
    assert saved["metadata"]["generation"]["completion"]["attested"] == (depth == 2)
    assert ("Ar^3+@ground" in saved["pathways"]["candidate"]["state_layers"]) == (depth == 2)
    assert ("Ar^3+@ground" in saved["pathways"]["conditioned"]["state_layers"]) == (
        depth == 2 and verdict == "pass"
    )


@pytest.mark.parametrize("origin", ["requested", "attested_only"])
def test_process_refutation_does_not_consume_discovery_capacity(origin: str) -> None:
    request = RequestedReaction("Ar + Ar -> Ar2^2+ + 2 e", "elastic")
    case = Case(
        "discovery",
        ("Ar",),
        limits=Limits(
            max_depth=2,
            max_atoms=2,
            max_reactions=30,
            max_candidate_trials=2000,
            expand_unresolved_states=False,
        ),
    )
    baseline = export.document(analyze(case, EvidenceCatalog()))

    def run(declaration: RequestedReaction) -> dict:
        if origin == "requested":
            return export.document(
                analyze(replace(case, reactions=(declaration,)), EvidenceCatalog())
            )
        candidate = declaration.candidate
        record = ReactionRecord(
            "declared channel",
            candidate.equation_key,
            candidate.family,
            candidate.process,
            declaration.states,
            candidate_scope="nominate",
        )
        return export.document(analyze(case, EvidenceCatalog(reaction_records=(record,))))

    saved = run(request)
    rejected = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    assert rejected["assessments"]["conservation"]["verdict"] == "pass"
    assert rejected["assessments"]["consistency"]["verdict"] == "fail"
    assert rejected["depth"] == 0
    conditioned = saved["pathways"]["conditioned"]
    expected = baseline["pathways"]["conditioned"]
    for field in ("state_layers", "reaction_layers", "producer_ids", "primary_producer"):
        assert conditioned[field] == expected[field]
    assert conditioned["excluded"][request.candidate.id] == [
        {"assessment": "consistency", "proposition": "equation_consistency"}
    ]
    assert {row["id"] for row in saved["reactions"]} == {
        row["id"] for row in baseline["reactions"]
    } | {request.candidate.id}

    unmodeled = replace(request, process="unspecified_test_process")
    saved = run(unmodeled)
    unresolved = next(row for row in saved["reactions"] if row["id"] == unmodeled.candidate.id)
    assert unresolved["assessments"]["consistency"]["verdict"] == "unknown"
    assert unresolved["depth"] == 1
    assert "Ar2^2+@ground" in saved["pathways"]["conditioned"]["state_layers"]


def test_no_evidence_retains_candidates_and_scopes_conclusions() -> None:
    analysis = result()
    assert analysis.evaluation.state_assessments["Ar@ground"]["state"].verdict == "unknown"
    document = export.document(analysis)
    assert len(document["reactions"]) == len(analysis.candidates.reactions)
    assert set(document["metadata"]["generation"]["completion"]) == {"mechanical", "attested"}
    binding_states = [
        state for state in document["states"] if "electron_binding" in state["assessments"]
    ]
    assert all(
        state["charge"] == -1 and state["state"]["kind"] == "ground" for state in binding_states
    )
    if binding_states:
        assert sum(document["summary"]["judgments"]["states"]["electron_binding"].values()) == len(
            binding_states
        )
        binding_coverage = document["summary"]["coverage"]["judgments"]["states"][
            "electron_binding"
        ]
        assert binding_coverage["total"] == len(binding_states)


def test_published_tables_are_deterministic_and_share_the_same_conclusions(tmp_path: Path) -> None:
    analysis = result()
    first, second = tmp_path / "first", tmp_path / "second"
    committed = export.write(first, analysis)
    export.write(second, analysis)
    files = {"result.yaml", *committed["helper_views"]}
    assert {
        path.relative_to(first).as_posix() for path in first.rglob("*") if path.is_file()
    } == files
    for name in files:
        assert (first / name).read_bytes() == (second / name).read_bytes()
    document = export.read(first, verify_views=True)
    assert committed == document
    assert document["input"]["gases"] == ["Ar"]
    assert document["summary"]["reaction_count"] == len(document["reactions"])


@pytest.mark.parametrize("change", ["hash", "content", "missing", "extra"])
def test_saved_result_rejects_view_hashes_detached_from_canonical_content(
    tmp_path: Path, change: str
) -> None:
    export.write(tmp_path, result())
    document = export.read(tmp_path, verify_views=True)
    if change == "hash":
        expected = document["helper_views"]["states.csv"]
        document["helper_views"]["states.csv"] = ("0" if expected[0] != "0" else "1") + expected[1:]
    elif change == "content":
        document["states"][0]["assessments"]["state"]["message"] = "Changed canonical reason"
    elif change == "missing":
        del document["helper_views"]["states.csv"]
    else:
        document["helper_views"]["extra.csv"] = "0" * 64
    dump(tmp_path / "result.yaml", document)

    for verify_views in (False, True):
        with pytest.raises(ValueError, match="helper_views|helper view hashes"):
            export.read(tmp_path, verify_views=verify_views)


@pytest.mark.parametrize("location", ["selected", "alternative"])
def test_saved_result_rejects_cyclic_calculation_inputs(location: str) -> None:
    document = export.document(result())
    reaction = next(row for row in document["reactions"] if row["process"] == "elastic")
    calculations = saved_quantities(document, reaction["id"])
    name = "state_energy_difference_eV"
    calculation = calculations[name]
    inputs = [{"request_key": DataRequest(**calculation["request"]).key, "coefficient": 1.0}]
    if location == "selected":
        calculation["inputs"] = inputs
    else:
        calculation["alternatives"] = [
            {"value": 0.0, "unit": "eV", "operation": "test", "inputs": inputs, "conditions": {}}
        ]
    calculation["dependency_requests"] = [calculation["request"]]
    document["helper_views"] = {
        name: hashlib.sha256(content.encode("utf-8")).hexdigest()
        for name, content in export.csv_views(document).items()
    }
    with pytest.raises(ValueError, match="cyclic"):
        export.validate(document)


@pytest.mark.parametrize(
    "change", ["id", "charge", "phase", "reference", "verdict", "extra", "summary", "input"]
)
def test_saved_result_rejects_identity_and_schema_contradictions(change: str) -> None:
    document = export.document(result())
    if change == "id":
        document["states"][0]["id"] = "bad"
    elif change == "charge":
        document["states"][0]["charge"] += 1
    elif change == "phase":
        document["states"][0]["phase"] = "solid"
    elif change == "reference":
        document["reactions"][0]["reactants"][0]["species"] = "missing"
    elif change == "verdict":
        document["reactions"][0]["assessments"]["conservation"]["verdict"] = "ready"
    elif change == "extra":
        document["unexpected"] = True
    elif change == "input":
        document["input"]["gases"] = ["CF4"]
    else:
        document["summary"]["reaction_count"] += 1
    with pytest.raises(ValueError, match=".+"):
        export.validate(document)


def test_default_screening_cannot_lose_an_executed_proposition():
    case = Case(
        "default stage coverage",
        ("Ar",),
        supplies=("e",),
        limits=Limits(max_atoms=1, max_depth=1),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
    )
    saved = export.document(analyze(case, EvidenceCatalog()))
    assert "screening" not in saved["input"]
    reaction = next(row for row in saved["reactions"] if row["process"] == "elastic")
    assert reaction["assessments"].pop("energy")["verdict"] == "pass"
    saved["summary"] = result_data.summary(saved)
    saved["pathways"] = analyze_pathways(
        saved["states"], saved["reactions"], conditions=saved["input"]["conditions"]
    )
    saved["helper_views"] = {
        name: hashlib.sha256(content.encode()).hexdigest()
        for name, content in export.csv_views(saved).items()
    }
    with pytest.raises(ValueError, match="assessments contradict input.screening"):
        export.validate(saved)


def test_failed_canonical_publish_preserves_inputs_and_leaves_no_result(
    tmp_path: Path, monkeypatch
) -> None:
    source = tmp_path / "source.txt"
    source.write_text("retained scientific input", encoding="utf-8")
    destination = tmp_path / "result"
    original = Path.replace

    def replace(path, target):
        if Path(target).name == "result.yaml":
            raise OSError("injected commit failure")
        return original(path, target)

    monkeypatch.setattr(Path, "replace", replace)
    with pytest.raises(OSError, match="commit failure"):
        export.write(
            destination,
            analyze(
                Case("changed", ("Ar",), limits=Limits(max_atoms=1, max_depth=1)),
                EvidenceCatalog.load_paths(()),
            ),
        )
    assert not (destination / "result.yaml").exists()
    assert source.read_text(encoding="utf-8") == "retained scientific input"
    assert not list(destination.rglob("*.tmp"))


def test_failed_csv_replace_leaves_canonical_readable_and_repairable(
    tmp_path: Path, monkeypatch
) -> None:
    original = Path.replace

    def replace(path, target):
        if Path(target).name == "states.csv":
            raise OSError("injected view failure")
        return original(path, target)

    monkeypatch.setattr(Path, "replace", replace)
    # The canonical result is committed before the first helper publication fails.
    updated = analyze(
        Case(
            "changed",
            ("Ar", "F2"),
            limits=Limits(max_atoms=2, max_depth=1, max_reactions=200),
        ),
        EvidenceCatalog.load_paths(()),
    )
    with pytest.raises(export.PartialOutputError, match="result.yaml saved"):
        export.write(tmp_path, updated)
    document = export.read(tmp_path)
    assert document["input"]["gases"] == ["Ar", "F2"]
    with pytest.raises(ValueError, match="stale"):
        export.read(tmp_path, verify_views=True)
    monkeypatch.setattr(Path, "replace", original)
    export.rebuild_views(export.read(tmp_path), tmp_path)
    export.read(tmp_path, verify_views=True)


@pytest.mark.parametrize(
    "document",
    [
        {"gases": "Ar"},
        {"gases": []},
        {"gases": ["Ar"], "surfaces": "SiO2"},
        {"gases": ["Ar"], "conditions": {"pressure_Pa": 1}},
        {"gases": ["Ar"], "conditions": {"gas_temperature_K": True}},
        {"gases": ["Ar"], "conditions": {"gas_temperature_K": float("nan")}},
        {"gases": ["Ar"], "conditions": {"electron_temperature_eV": 0}},
        {"gases": ["Ar"], "limits": {"max_depth": 1.5}},
        {"gases": ["Ar"], "limits": {"max_species": True}},
        {"gases": ["Ar"], "scenario": "etch"},
    ],
)
def test_input_boundary_rejects_unusable_or_ambiguous_fields(document: dict) -> None:
    with pytest.raises(ValueError, match=".+"):
        Case.from_document(document)


def test_input_normalization_and_supported_quantity_values() -> None:
    case = Case.from_document(
        {"gases": ["AR", "Ar", "F2"], "conditions": {"gas_temperature_K": "3.0e2"}}
    )
    assert case.gases == ("Ar", "F2")
    assert case.conditions.value_of("gas_temperature") == 300
    assert Conditions(ion_energy_eV=2).value_of("ion_energy") == 2


def test_formula_and_file_cli_share_one_result(tmp_path: Path) -> None:
    input_path = tmp_path / "input.yaml"
    dump(input_path, {"gases": ["Ar"]})
    first, second = tmp_path / "first", tmp_path / "second"
    assert main(["analyze", "Ar", "--out", str(first)]) == 0
    assert main(["analyze", "--input", str(input_path), "--out", str(second)]) == 0
    assert (first / "result.yaml").read_bytes() == (second / "result.yaml").read_bytes()
    assert main(["analyze", "Ar", "--input", str(input_path), "--out", str(second)]) == 2
    assert main(["analyze", "--out", str(second)]) == 2


def test_explicit_missing_evidence_is_an_error(tmp_path: Path) -> None:
    out = tmp_path / "result"
    assert main(["analyze", "Ar", "--evidence", str(tmp_path / "missing"), "--out", str(out)]) == 2
    assert not out.exists()


def test_partial_generation_is_saved_with_explicit_scopes(tmp_path: Path) -> None:
    input_path = tmp_path / "input.yaml"
    dump(input_path, {"gases": ["SF6"], "limits": {"max_depth": 1}})
    assert main(["analyze", "--input", str(input_path), "--out", str(tmp_path / "out")]) == 1
    generation = export.read(tmp_path / "out")["metadata"]["generation"]
    assert generation["complete"] is False
    assert generation["completion"]["mechanical"] is False
    assert generation["stop_reason"] == "max_depth=1"


def test_needs_keeps_repair_work_even_if_another_judgment_failed() -> None:
    document = export.document(
        result(screening=Screening(layers=("state", "kinetics", "reaction_evidence")))
    )
    item = document["reactions"][0]
    item["assessments"]["kinetics"] = {"verdict": "fail", "message": "invalid dataset", "basis": []}
    item["assessments"]["reaction_evidence"] = {
        "verdict": "unknown",
        "message": "missing channel proof",
        "basis": [],
    }
    backlog = needs.build(document, detail=True)["details"]
    assert any(
        row["id"] == item["id"] and row["responsibility"] == "failed_proposition" for row in backlog
    )
    assert any(
        row["id"] == item["id"] and row["judgment"] == "reaction_evidence" for row in backlog
    )


def test_saved_views_and_needs_never_reanalyze(tmp_path: Path, monkeypatch) -> None:
    export.write(tmp_path / "out", result())

    def forbidden(*args):
        raise AssertionError("saved views must not analyze")

    monkeypatch.setattr("reactgen.cli.analyze", forbidden)
    assert main(["needs", str(tmp_path / "out")]) == 0
    assert (
        main(["view", str(tmp_path / "out"), "--kind", "csv", "--out", str(tmp_path / "tables")])
        == 0
    )
    assert main(["view", str(tmp_path / "out"), "--kind", "dnt"]) == 0
    dnt = tmp_path / "out/dnt"
    assert yaml.safe_load((dnt / "dnt_inputs.yaml").read_text(encoding="utf-8"))["pairs"] == []
    for filename in ("dnt_pairs.csv", "dnt_channels.csv"):
        with (dnt / filename).open(encoding="utf-8-sig", newline="") as stream:
            reader = DictReader(stream)
            assert "target_state" in (reader.fieldnames or [])
            assert list(reader) == []


def test_dnt_handoff_retains_missing_dipole_and_independent_energy_values(tmp_path: Path) -> None:
    result_path = tmp_path / "result"
    catalog = EvidenceCatalog.load_paths((FIXTURE,))
    case = Case(
        "ion collision",
        ("Ar", "F2"),
        limits=Limits(max_atoms=2, max_depth=1),
        supplies=("e", "Ar+"),
    )
    saved = export.write(result_path, analyze(case, catalog))
    dnt = tmp_path / "dnt"
    assert main(["view", str(result_path), "--kind", "dnt", "--out", str(dnt)]) == 0
    payload = yaml.safe_load((dnt / "dnt_inputs.yaml").read_text(encoding="utf-8"))
    pairs = {pair["target"]["state"]: pair for pair in payload["pairs"]}
    assert set(pairs) == {"Ar@ground", "F2@ground"}
    assert all(pair["projectile"]["state"] == "Ar+@ground" for pair in pairs.values())
    assert pairs["Ar@ground"]["neutral_dipole_model_hint"] == "dnt_plus"
    assert pairs["F2@ground"]["neutral_dipole_model_hint"] is None
    assert pairs["F2@ground"]["target"]["dipole_moment_D"]["status"] == "not_evaluated"

    elastic = next(row for row in pairs["Ar@ground"]["channels"] if row["process"] == "elastic")
    assert elastic["endpoint_difference"]["value"] == 0.0

    with (dnt / "dnt_pairs.csv").open(encoding="utf-8-sig", newline="") as stream:
        pair_rows = {row["target_state"]: row for row in DictReader(stream)}
    assert set(pair_rows) == set(pairs)
    assert float(pair_rows["Ar@ground"]["neutral_dipole_moment_D"]) == 0.0
    assert pair_rows["F2@ground"]["neutral_dipole_moment_D"] == ""
    assert pair_rows["F2@ground"]["neutral_dipole_moment_D_status"] == "not_evaluated"
    with (dnt / "dnt_channels.csv").open(encoding="utf-8-sig", newline="") as stream:
        channel_rows = {row["reaction_id"]: row for row in DictReader(stream)}
    assert set(channel_rows) == {
        row["reaction_id"] for pair in pairs.values() for row in pair["channels"]
    }
    row = channel_rows[elastic["reaction_id"]]
    assert row["equation"] == "Ar+ + Ar → Ar+ + Ar"
    assert float(row["state_energy_difference_eV"]) == 0.0
    assert row["energy_verdict"] == elastic["judgments"]["energy"]
    assert export.read(result_path, verify_views=True) == saved


@pytest.mark.parametrize("optional_layers", [True, False])
def test_impossible_charge_state_is_preserved_but_cannot_support_conditioned_paths(
    tmp_path, optional_layers
):
    case = Case.from_document(
        {
            "gases": ["H"],
            "supplies": ["e", "H+", "H^2+"],
            "limits": {"max_depth": 1},
            "reactions": [
                {"equation": "e + H+ -> 2 e + H^2+", "process": "ionization"},
                {"equation": "H^2+ + H -> H^2+ + H", "process": "elastic"},
            ],
            **({} if optional_layers else {"screening": {"layers": []}}),
        }
    )
    saved = export.write(tmp_path, analyze(case, EvidenceCatalog()))
    endpoint = next(state for state in saved["states"] if state["charge"] == 2)
    assert endpoint["assessments"]["consistency"]["verdict"] == "fail"
    if optional_layers:
        assert endpoint["assessments"]["identity"]["verdict"] == "fail"
        assert endpoint["assessments"]["state"]["verdict"] == "unknown"
    branch = next(
        reaction
        for reaction in saved["reactions"]
        if reaction["process"] == "ionization"
        and any(item["species"] == endpoint["id"] for item in reaction["products"])
    )
    assert branch["assessments"]["conservation"]["verdict"] == "pass"
    assert branch["assessments"]["consistency"]["verdict"] == "fail"
    assert branch["id"] in saved["pathways"]["conditioned"]["excluded"]
    assert endpoint["id"] not in saved["pathways"]["conditioned"]["state_layers"]
    assert endpoint["id"] in saved["pathways"]["conditioned"]["excluded_seeds"]
    assert all(state["id"] != endpoint["id"] for state in dnt_inputs(saved)["states"])
    assert export.read(tmp_path, verify_views=True) == saved


def test_dnt_excludes_participant_with_separate_saved_binding_refutation(tmp_path: Path) -> None:
    neutral, anion = parse_state_id("Ar"), parse_state_id("Ar-")
    assert neutral is not None
    assert anion is not None
    # Synthetic independent claims keep observation and ground-state binding distinct.
    neutral_record = StateRecord(
        neutral.id,
        neutral,
        existence="confirmed",
        existence_source="fixture",
        tier="reviewed",
        properties={
            "electron_affinity_eV": Property(
                -1,
                "eV",
                tier="reviewed",
                definition="atomic",
                review_scope=("electron_affinity_eV",),
            )
        },
        review_scope=("state_existence",),
    )
    anion_record = StateRecord(
        anion.id,
        anion,
        existence="confirmed",
        existence_source="fixture",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    case = Case.from_document(
        {
            "gases": ["Ar"],
            "supplies": ["Ar-", "Ar+"],
            "screening": {"families": ["ion"], "processes": ["elastic"]},
            "limits": {"max_depth": 1},
        }
    )
    catalog = EvidenceCatalog(state_records=(neutral_record, anion_record))
    saved = export.write(tmp_path, analyze(case, catalog))
    reaction = next(
        row
        for row in saved["reactions"]
        if {term["species"] for term in row["reactants"]} == {neutral.id, anion.id}
    )
    assert reaction["assessments"]["state"]["verdict"] == "pass"
    assert saved["pathways"]["conditioned"]["excluded"][reaction["id"]] == [
        {
            "state": anion.id,
            "assessment": "electron_binding",
            "proposition": "ground_anion_electron_binding",
        }
    ]
    assert main(["view", str(tmp_path), "--kind", "dnt"]) == 0
    dnt = tmp_path / "dnt"
    payload = yaml.safe_load((dnt / "dnt_inputs.yaml").read_text(encoding="utf-8"))
    assert {pair["projectile"]["state"] for pair in payload["pairs"]} == {"Ar+@ground"}
    with (dnt / "dnt_channels.csv").open(encoding="utf-8-sig", newline="") as stream:
        assert {row["projectile_state"] for row in DictReader(stream)} == {"Ar+@ground"}


@pytest.mark.parametrize(
    ("included", "expected", "status"),
    [
        (("reviewed", "imported", "rejected", "conflicting", "other_scope"), 39.9, "available"),
        (("imported", "rejected", "conflicting", "other_scope"), None, "not_evaluated"),
        (("unreviewed_nomination",), None, "not_evaluated"),
        (("reviewed", "independent", "imported"), None, "conflict"),
    ],
)
def test_dnt_pair_requires_qualified_properties_and_retains_declarations(
    included: tuple[str, ...], expected: float | None, status: str
) -> None:
    neutral, ion = parse_state_id("Ar"), parse_state_id("Ar+")
    assert neutral is not None
    assert ion is not None
    mass = Property(
        39.9, "amu", source="reference source", tier="reviewed", review_scope=("mass_amu",)
    )
    primary = StateRecord(neutral.id, neutral, properties={"mass_amu": mass}, record_id="reviewed")
    charged = StateRecord(
        ion.id, ion, properties={"mass_amu": replace(mass, value=39.8995)}, record_id="ion"
    )
    imported = replace(
        primary,
        record_id="imported",
        candidate_scope="reference_only",
        properties={"mass_amu": replace(mass, value=40.2, tier="imported", method="calculated")},
    )
    independent = replace(
        primary, record_id="independent", properties={"mass_amu": replace(mass, value=41.0)}
    )
    records = {
        "reviewed": primary,
        "imported": imported,
        "unreviewed_nomination": replace(
            imported, record_id="unreviewed_nomination", candidate_scope="nominate"
        ),
        "independent": independent,
        "rejected": replace(independent, record_id="rejected", status="rejected"),
        "conflicting": replace(independent, record_id="conflicting", status="conflicting"),
        "other_scope": replace(
            independent,
            record_id="other_scope",
            properties={"mass_amu": replace(mass, value=42.0, review_scope=("polarizability_A3",))},
        ),
    }
    case = Case("ion pair", ("Ar",), supplies=("Ar+",), limits=Limits(max_atoms=1, max_depth=1))
    saved = export.document(
        analyze(case, EvidenceCatalog(state_records=(charged, *(records[key] for key in included))))
    )
    pair = next(
        item for item in dnt_inputs(saved)["pairs"] if item["target"]["state"] == neutral.id
    )
    selected = pair["target"]["mass_amu"]
    assert selected["value"] == expected
    assert selected["status"] == status
    assert {item["record_id"]: item["record_status"] for item in selected["declarations"]} == {
        key: records[key].status for key in included
    }
    if expected is None:
        assert pair["reduced_mass_amu"] is None
    else:
        assert pair["reduced_mass_amu"] == pytest.approx(39.8995 * expected / (39.8995 + expected))


def test_ingest_checks_declared_equation_even_with_explicit_id(tmp_path: Path) -> None:
    analysis = result()
    export.write(tmp_path / "out", analysis)
    elastic = next(
        item for item in analysis.candidates.reactions.values() if item.process == "elastic"
    )
    snapshot = tmp_path / "snapshot.yaml"
    dump(
        snapshot,
        {
            "snapshot_version": 3,
            "kind": "rate_coefficient",
            "records": [
                {
                    "reaction_id": elastic.id,
                    "reaction": "e + Ar -> 2 e + Ar+",
                    "type": "ionization",
                    "value": 1,
                    "form": "constant",
                    "unit": "m3/s",
                },
                {
                    "species": "Ar@ground",
                    "phase": "solid",
                    "property": "mass_amu",
                    "value": 40,
                    "unit": "u",
                },
            ],
        },
    )
    report = ingest.ingest(snapshot, tmp_path / "out", tmp_path / "matching")
    assert report.accepted == 0
    assert [item["reason"] for item in report.review] == [
        "reaction ID contradicts declared channel",
        "physical identity mismatch",
    ]


def test_invalid_source_number_remains_repairable_without_blocking_other_results(
    tmp_path: Path,
) -> None:
    snapshot = tmp_path / "source.yaml"
    dump(
        snapshot,
        {
            "snapshot_version": 3,
            "kind": "rate_coefficient",
            "records": [
                {
                    "reaction": "e + Ar -> e + Ar",
                    "family": "electron",
                    "type": "elastic",
                    "form": "constant",
                    "parameters": {"value": float("nan")},
                    "unit": "m3/s",
                    "status": "reviewed",
                    "source": {"citation": "test declaration"},
                    "validity": {
                        "quantity": "gas_temperature",
                        "minimum": 100,
                        "maximum": 1000,
                        "unit": "K",
                    },
                }
            ],
        },
    )
    analysis = analyze(
        Case(
            "test",
            ("Ar",),
            Conditions(gas_temperature_K=300),
            supplies=("e",),
            screening=Screening(layers=("state", "thermochemistry", "energy", "kinetics")),
        ),
        EvidenceCatalog.load_paths((snapshot,)),
    )
    export.write(tmp_path / "out", analysis)
    document = export.read(tmp_path / "out")
    elastic = next(item for item in document["reactions"] if item["process"] == "elastic")
    assert saved_quantities(document, elastic["id"])["rate_coefficient"]["status"] == "unavailable"
    assert (
        saved_quantities(document, elastic["id"])["rate_coefficient"]["datasets"][0]["status"]
        == "invalid"
    )
    assert elastic["evidence"]["records"][0]["datasets"][0]["parameters"]["value"] == "nan"
    assert document["summary"]["reaction_count"] > 0


def test_needs_retains_invalid_dataset_when_an_alternative_is_selected() -> None:
    document = export.document(
        result(screening=Screening(layers=("state", "thermochemistry", "energy", "kinetics")))
    )
    candidate = document["reactions"][0]
    saved_quantities(document, candidate["id"])["rate_coefficient"].update(
        status="available",
        datasets=[
            {
                "dataset_id": "broken",
                "status": "invalid",
                "reason": "wrong units",
                "scope": "native representation",
                "requirements": [
                    {
                        "responsibility": "source_review",
                        "target": "broken",
                        "quantity": "numerical_representation",
                        "reason": "wrong units",
                    }
                ],
            }
        ],
    )
    assert any(
        item["subject"] == "dataset" and item["dataset_id"] == "broken"
        for item in needs.build(document, detail=True)["details"]
    )


def test_ingest_does_not_promote_unspecified_phase_to_gas(tmp_path: Path) -> None:
    export.write(tmp_path / "out", result())
    snapshot = tmp_path / "source.yaml"
    dump(
        snapshot,
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "records": [
                {"species": "Ar", "property": "enthalpy_formation_eV", "value": 1, "unit": "eV"}
            ],
        },
    )
    report = ingest.ingest(snapshot, tmp_path / "out", tmp_path / "matching")
    assert report.accepted == 0
    assert report.review[0]["reason"] == "physical phase unspecified"


def state_snapshot_record() -> dict:
    return {
        "species": "Ar@ground",
        "phase": "gas",
        "status": "reviewed",
        "existence": "confirmed",
        "existence_source": "explicit state identification",
        "properties": {
            "mass_amu": {"value": 40, "unit": "u", "tier": "imported"},
            "excitation_energy_eV": {"value": 0, "unit": "eV", "tier": "imported"},
        },
        "tier": "imported",
        "thermo": {
            "low": [2.5, 0, 0, 0, 0, 0, 0],
            "high": [2.5, 0, 0, 0, 0, 0, 0],
            "t_min": 300,
            "t_mid": 1000,
            "t_max": 5000,
            "phase": "gas",
            "standard_pressure_Pa": 101325,
            "source": "independent fit declaration",
            "tier": "reviewed",
            "review_scope": ["thermochemical_model"],
        },
        "configuration": "declared configuration",
        "term": "declared term",
        "J": "0",
        "parity": "even",
        "degeneracy": 1,
        "lifetime_s": 2,
        "members": [],
        "review_scope": ["state_existence"],
    }


def test_ingest_retains_all_state_payloads_and_their_independent_qualifications(
    tmp_path: Path,
) -> None:
    export.write(tmp_path / "out", result())
    record = state_snapshot_record()
    source = {"citation": "snapshot source", "license": "declared license"}
    dump(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "state_property", "source": source, "records": [record]},
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    report = ingest.ingest(tmp_path / "snapshot.yaml", tmp_path / "out", overlay.parent)
    assert report.accepted == 1
    assert not report.review
    held = yaml.safe_load(overlay.read_text(encoding="utf-8"))
    identity = held["state_records"]["Ar@ground"][0]
    for name in (
        "existence",
        "existence_source",
        "configuration",
        "term",
        "J",
        "parity",
        "degeneracy",
        "lifetime_s",
        "members",
    ):
        assert identity[name] == record[name]
    assert identity["source"] == source
    assert identity["status"] == "reviewed"
    assert identity["properties"]["mass_amu"]["tier"] == "imported"
    assert identity["properties"]["excitation_energy_eV"]["tier"] == "imported"
    assert identity["properties"]["excitation_energy_eV"]["value"] == 0
    assert held["state_records"]["Ar@ground"][0]["thermo"]["tier"] == "reviewed"
    candidate = parse_state_id("Ar@ground")
    assert candidate is not None
    direct = EvidenceCatalog.load_paths((tmp_path / "snapshot.yaml",)).state(candidate).preferred
    placed = EvidenceCatalog.load_paths((overlay,)).state(candidate).preferred
    assert direct is not None
    assert placed is not None
    for name in (
        "existence",
        "existence_source",
        "configuration",
        "term",
        "j",
        "parity",
        "degeneracy",
        "lifetime_s",
        "members",
        "properties",
        "thermo",
    ):
        assert getattr(placed, name) == getattr(direct, name)
    assert all(placed.source[key] == value for key, value in direct.source.items())


def test_ingest_keeps_independent_state_declarations_without_partial_merging(
    tmp_path: Path,
) -> None:
    export.write(tmp_path / "out", result())
    record = state_snapshot_record()
    previous = {
        "state_records": {
            "Ar@ground": [
                {
                    "record_id": "independent-source",
                    "term": "different declared term",
                    "properties": {"mass_amu": {"value": 99, "unit": "u"}},
                    "thermo": {**record["thermo"], "source": "different source"},
                }
            ]
        }
    }
    source = {"citation": "snapshot source"}
    dump(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "state_property", "source": source, "records": [record]},
    )
    dump(tmp_path / "empty.yaml", {"snapshot_version": 3, "kind": "state_property", "records": []})
    ingest.ingest(tmp_path / "empty.yaml", tmp_path / "out", tmp_path / "matching")
    dump(tmp_path / "matching" / "overlay.yaml", previous)
    report = ingest.ingest(tmp_path / "snapshot.yaml", tmp_path / "out", tmp_path / "matching")
    assert report.accepted == 1
    assert report.review == []
    placed = yaml.safe_load((tmp_path / "matching" / "overlay.yaml").read_text(encoding="utf-8"))
    first, independent = placed["state_records"]["Ar@ground"]
    assert first["record_id"] == "independent-source"
    assert first["term"] == "different declared term"
    assert first["properties"]["mass_amu"]["value"] == 99
    assert first["thermo"]["source"] == "different source"
    assert independent["term"] == record["term"]
    assert independent["properties"]["mass_amu"]["value"] == 40
    assert independent["thermo"]["source"] == record["thermo"]["source"]
    assert independent["source_declaration"]["snapshot_source"] == source
    assert independent["source_declaration"]["existence"] == record["existence"]


def test_ingest_rejects_state_declarations_that_contradict_the_matched_identity(
    tmp_path: Path,
) -> None:
    export.write(tmp_path / "out", result())
    record = {**state_snapshot_record(), "state": {"kind": "electronic"}}
    dump(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "state_property", "records": [record]},
    )
    report = ingest.ingest(tmp_path / "snapshot.yaml", tmp_path / "out", tmp_path / "matching")
    assert report.accepted == 0
    assert report.review[0]["reason"] == "physical state declaration mismatch"
    assert report.review[0]["original_record"] == record
    assert (
        yaml.safe_load((tmp_path / "matching" / "overlay.yaml").read_text(encoding="utf-8")) == {}
    )


@pytest.mark.parametrize(
    ("identify_target", "derived_nominal_mass", "expected"),
    [(True, True, None), (False, False, None), (True, False, 4.028)],
)
def test_isotopic_mass_is_qualified_against_the_bound_target(
    identify_target, derived_nominal_mass, expected
) -> None:
    from reactgen.records import MolecularIdentity, SourceRef
    from reactgen.structure import StructureUnavailable, bind_structure

    nominal = parse_state_id("H2")
    assert nominal is not None
    try:
        bind_structure(nominal, "[2H][2H]")
    except StructureUnavailable as error:
        pytest.skip(str(error))

    if derived_nominal_mass:
        mass = Property(
            2.016,
            "amu",
            tier="derived",
            review_scope=("mass_amu",),
            source_declaration={
                "operation": "composition_mass_approximation",
                "composition": {"H": 2},
            },
        )
    else:
        mass = Property(
            4.028, "amu", tier="reviewed", source="Synthetic D2 mass", review_scope=("mass_amu",)
        )
    record = StateRecord(
        nominal.id,
        nominal,
        origin="registry",
        molecular_identity=MolecularIdentity(
            "[2H][2H]", SourceRef(citation="Synthetic D2 identity", url="https://example.com")
        ),
        properties={"mass_amu": mass},
    )
    case = Case(
        "isotopic collision mass",
        ("Ar", "H2"),
        supplies=("Ar+",),
        structures={"H2": "[2H][2H]"} if identify_target else {},
        limits=Limits(max_atoms=2, max_depth=1),
    )
    saved = export.document(analyze(case, EvidenceCatalog(state_records=(record,))))
    supplied_target = next(
        species for species in saved["metadata"]["supply_state_ids"] if species.startswith("H2@")
    )
    pair = next(
        pair for pair in dnt_inputs(saved)["pairs"] if pair["target"]["state"] == supplied_target
    )
    use = pair["target"]["mass_amu"]
    assert use["value"] == expected
    assert use["declarations"][0]["value"] == mass.value


def test_read_validation_checks_collision_property_qualification_and_units() -> None:
    argon = parse_state_id("Ar")
    assert argon is not None
    record = StateRecord(
        argon.id,
        argon,
        properties={
            "mass_amu": Property(39.9, "amu", tier="reviewed", review_scope=("mass_amu",)),
            "polarizability_A3": Property(1.64, "A3", tier="imported"),
        },
    )
    case = Case("property projection", ("Ar",), supplies=("Ar+",), limits=Limits(max_depth=1))
    saved = export.document(analyze(case, EvidenceCatalog(state_records=(record,))))
    export.validate(saved)
    for field in ("records", "selected_record_refs"):
        forged = deepcopy(saved)
        saved_quantities(forged, argon.id)["mass_amu"][field] = []
        with pytest.raises(ValueError, match="source"):
            export.validate(forged)
    properties = saved_quantities(saved, argon.id)
    assert "polarizability_A3" not in properties
    mass = properties["mass_amu"]
    mass["unit"] = "D"
    with pytest.raises(ValueError, match="quantity unit"):
        export.validate(saved)

    mass["unit"] = "amu"
    request = DataRequest(argon.id, "polarizability_A3")
    saved["quantity_results"][request.key] = mass | {
        "quantity": request.quantity,
        "request": request.document(),
        "unit": "A3",
        "value": 1.64,
    }
    with pytest.raises(ValueError, match="not qualified"):
        export.validate(saved)
