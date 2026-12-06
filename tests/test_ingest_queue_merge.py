"""Multiple sources preserve unresolved inputs independently of scientific review."""

from __future__ import annotations

import shutil
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from threading import Event

import pytest
import yaml

from reactgen import adopt, export, ingest
from reactgen.case import Case, Limits, Screening
from reactgen.chemistry import declared_state_target
from reactgen.cli import main
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import channel_energy_offer, reaction_observable_offer
from reactgen.structure import physical_state_id

REGISTRY = Path(__file__).parent / "fixtures" / "mini"


def write(path: Path, payload: dict) -> Path:
    path.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
    return path


def bundle(path: Path, *gases: str) -> Path:
    # Queue matching needs the supplied atomic targets, not cluster growth or closure.
    case = Case("queue", gases, limits=Limits(max_atoms=1, max_depth=1))
    export.write(path, analyze(case, EvidenceCatalog.load_paths((REGISTRY,))))
    return path


def source(path: Path, species: str, *, provider: str = "lab") -> Path:
    return write(
        path,
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "source": {"provider": provider},
            "records": [
                {
                    "species": species,
                    "phase": "gas",
                    "property": "mass_amu",
                    "value": 40,
                    "unit": "amu",
                    "source": {"record_id": "one"},
                }
            ],
        },
    )


def read(path: Path) -> dict:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def test_reference_scope_survives_ingest_and_explicit_registry_adoption(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree(REGISTRY, registry)
    original = EvidenceCatalog.load_paths((registry,))
    case = Case(
        "reference scope", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1)
    )
    result = tmp_path / "result"
    analysis = analyze(case, original)
    export.write(result, analysis)
    unmarked = source(tmp_path / "unmarked.yaml", "Ar")
    record = read(unmarked)["records"][0]
    document = {
        "snapshot_version": 3,
        "kind": "state_property",
        "source": {"provider": "lab"},
        "records": [
            record,
            {
                "id": "level-difference",
                "reaction": "e + Ar -> Ar+ + 2 e",
                "type": "ionization",
                "channel_scope": "energy_relation",
                "energy_properties": {
                    "delta_e_eV": {
                        "value": 15.76,
                        "unit": "eV",
                        "definition": "products_minus_reactants",
                    }
                },
            },
        ],
    }
    marked = write(tmp_path / "marked.yaml", document | {"candidate_scope": "reference_only"})
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(marked, result, overlay.parent).accepted == 2
    for catalog in (EvidenceCatalog.load_paths((marked,)), EvidenceCatalog.load_paths((overlay,))):
        assert all(record.candidate_scope == "reference_only" for record in catalog.state_records)
        assert catalog.reaction_records[0].candidate_scope == "reference_only"
        assert (
            catalog.state_records[0].record_id
            == EvidenceCatalog.load_paths((unmarked,)).state_records[0].record_id
        )

    assert adopt.adopt(overlay, registry).values == 2
    reloaded = EvidenceCatalog.load_paths((registry,))
    assert any(record.candidate_scope == "reference_only" for record in reloaded.state_records)
    assert any(record.candidate_scope == "reference_only" for record in reloaded.reaction_records)
    observed = analyze(case, reloaded)
    assert observed.candidates.reactions == analysis.candidates.reactions
    assert observed.metadata["generation"] == analysis.metadata["generation"]
    saved = export.document(observed)
    argon = next(state for state in saved["states"] if state["id"] == "Ar@ground")
    assert {record.get("candidate_scope") for record in argon["evidence"]["records"]} == {
        "reference_only",
    }
    assert "Ar@ground" in {state["id"] for state in saved["metadata"]["model_state_definitions"]}


def test_structure_records_follow_exact_variants_without_assigning_existence(tmp_path):
    pytest.importorskip("rdkit.Chem", exc_type=ImportError)
    registry = tmp_path / "registry"
    shutil.copytree(REGISTRY, registry)
    write(
        registry / "species" / "C2H6O.yaml",
        {
            "id": "C2H6O",
            "phase": "gas",
            "composition": {"C": 2, "H": 6, "O": 1},
            "records": [{"properties": {"mass_amu": {"value": 46, "unit": "amu"}}}],
        },
    )
    case = Case.from_document(
        {
            "gases": ["C2H6O2"],
            "supplies": ["e"],
            "limits": {"max_depth": 1, "max_atoms": 10},
            "screening": {"processes": ["dissociation"]},
        }
    )
    original = analyze(case, EvidenceCatalog.load_paths((registry,)))
    result = tmp_path / "result"
    export.write(result, original)
    declarations = [
        {
            "species": "C2H6O",
            "phase": "gas",
            "structure": f"smiles:{structure}",
            "review_scope": ["structure_identity"],
            "source": {"provider": "fixture", "record_id": name},
        }
        for name, structure in (
            ("ethanol", "CCO"),
            ("dimethyl ether", "COC"),
            ("ethanol carbon isotope", "[13CH3]CO"),
        )
    ]
    wrong_charge = declarations[0] | {
        "structure": "smiles:C[O+]C",
        "source": {"provider": "fixture", "record_id": "wrong charge"},
    }
    snapshot = write(
        tmp_path / "structures.yaml",
        {
            "snapshot_version": 3,
            "kind": "state_property",
            "records": [*declarations, wrong_charge],
        },
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    report = ingest.ingest(snapshot, result, overlay.parent)
    assert report.accepted == len(declarations)
    assert report.review[0]["reason"] == "SMILES composition or charge contradicts its input state"
    staged = EvidenceCatalog.load_paths((registry, overlay))
    assert analyze(case, staged).candidates.reactions == original.candidates.reactions

    observed = []
    for item in declarations:
        state = declared_state_target(item["species"], item)
        assert state is not None
        (selected,) = [record for record in staged.state(state).records if record.asserts_structure]
        assert not selected.properties
        assert selected.provenance.record_id == item["source"]["record_id"]
        observed.append(physical_state_id(state.id))

    pending = read(overlay)
    for item in (record for records in pending["state_records"].values() for record in records):
        if item["provenance"]["record_id"] == "ethanol carbon isotope":
            continue
        item.update(candidate_scope="nominate", tier="reviewed", status="reviewed")
    write(overlay, pending)
    assert adopt.adopt(overlay, registry).values == len(declarations)
    reread = EvidenceCatalog.load_paths((registry,))
    nominated = {
        physical_state_id(state.id) for state in reread.declared_states(nomination_only=True)
    }
    assert set(observed[:2]) <= nominated
    assert observed[2] not in nominated
    analysis = analyze(case, reread)
    compared = export.write(tmp_path / "compared", analysis)
    assert compared == export.read(tmp_path / "compared", verify_views=True)
    assert all(state in analysis.candidates.states for state in observed[:2])
    assert all(
        analysis.evaluation.state_assessments[state]["state"].verdict == "unknown"
        for state in observed[:2]
    )
    assert any(
        state.identity_scope == "composition"
        and state.state.kind == "unspecified"
        and state.state.scope == "hypothesis"
        and state.composition == {"C": 2, "H": 6, "O": 1}
        for state in analysis.candidates.states.values()
    )


def test_directional_reaction_properties_survive_ingest_and_adoption(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree(REGISTRY, registry)
    case = Case(
        "material ion reaction",
        ("F2",),
        supplies=("Ar+",),
        limits=Limits(max_atoms=2, max_depth=1),
    )
    original = EvidenceCatalog.load_paths((registry,))
    baseline = analyze(case, original)
    result = tmp_path / "result"
    export.write(result, baseline)
    equation = "Ar+ + F2 -> Ar + F2+"
    target = next(
        reaction
        for reaction in baseline.candidates.reactions.values()
        if reaction.process == "charge_exchange" and "F2+@ground" in reaction.equation
    )

    def record(quantity, definition, conditions, value, tier):
        return {
            "reaction": equation,
            "channel_scope": "energy_relation",
            "review_scope": [quantity],
            "energy_properties": {
                quantity: {
                    "definition": definition,
                    "reaction_conditions": conditions,
                    "value": value,
                    "unit": "eV",
                    "tier": tier,
                    "review_scope": [quantity],
                }
            },
        }

    temperature = "delta_h_standard_eV"
    barrier = "zero_point_corrected_barrier_eV"
    records = [
        record(
            temperature,
            "standard_reaction_enthalpy",
            {"temperature_K": kelvin, "standard_pressure_Pa": 100000},
            value,
            tier,
        )
        for kelvin, value, tier in ((300, -0.2, "reviewed"), (500, -0.3, "imported"))
    ] + [
        record(
            barrier,
            "separated_reactants",
            {"path_id": path, "direction": "forward"},
            value,
            "reviewed",
        )
        for path, value in (("path-a", 0.5), ("path-b", -0.1))
    ]
    source = write(
        tmp_path / "calculation.yaml",
        {
            "snapshot_version": 3,
            "kind": "reaction_energy",
            "candidate_scope": "reference_only",
            "source": {"provider": "test_calculation"},
            "records": records,
        },
    )
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(source, result, overlay.parent).accepted == len(records)
    assert adopt.adopt(overlay, registry).values == len(records)

    raw_catalog = EvidenceCatalog.load_paths((source,))
    adopted_catalog = EvidenceCatalog.load_paths((registry,))
    raw = raw_catalog.reaction(target)
    adopted = adopted_catalog.reaction(target)
    assert not raw.observable_records
    assert not any(record.is_observable for record in adopted.related_records)
    for found, process in (
        (raw.related_records, "attested"),
        (adopted.observable_records, target.process),
    ):
        assert len({record.id for record in found}) == len(records)
        assert {record.process for record in found} == {process}
        assert {record.provenance.provider for record in found} == {"test_calculation"}
        assert {record.source_declaration["reaction"] for record in found} == {equation}
        assert sorted(
            record.energy_properties[temperature].value
            for record in found
            if temperature in record.energy_properties
        ) == [-0.3, -0.2]
        assert sorted(
            record.energy_properties[barrier].value
            for record in found
            if barrier in record.energy_properties
        ) == [-0.1, 0.5]
        assert [
            property_value.value
            for record in found
            if (property_value := reaction_observable_offer(record, temperature)) is not None
        ] == [-0.2]
        assert all(not record.reviewed_for("channel_assertion") for record in found)
        assert all(channel_energy_offer(record, "delta_e_eV") is None for record in found)
    reversed_target = replace(target, reactants=target.products, products=target.reactants)
    for catalog in (raw_catalog, adopted_catalog):
        reversed_evidence = catalog.reaction(reversed_target)
        assert not reversed_evidence.observable_records
        assert not any(record.is_observable for record in reversed_evidence.related_records)
    assert not raw_catalog.state_records

    observed = analyze(case, EvidenceCatalog.load_paths((registry, source)))
    assert observed.candidates == baseline.candidates
    assert observed.evaluation.reaction_assessments == baseline.evaluation.reaction_assessments

    invalid = read(source)
    invalid["records"][0]["reaction"] = "Ar+ + F2 -> Ar + F+"
    with pytest.raises(ValueError, match="conserved material gas equation"):
        EvidenceCatalog.load_paths((write(tmp_path / "unbalanced.yaml", invalid),))


def test_different_source_ingest_does_not_erase_previous_unresolved_input(tmp_path):
    result = bundle(tmp_path / "result", "Ar")
    overlay = tmp_path / "matching" / "overlay.yaml"
    first = source(tmp_path / "one.yaml", "Xe", provider="one")
    second = source(tmp_path / "two.yaml", "Ne", provider="two")
    for item in (first, second, first):
        report = ingest.ingest(item, result, overlay.parent)
        assert report.accepted == 0
    queue = read(tmp_path / "matching" / "review_queue.yaml")["review"]
    assert len(queue) == 2
    assert {entry["source"]["provider"] for entry in queue} == {"one", "two"}
    assert {entry["original_record"]["species"] for entry in queue} == {"Xe", "Ne"}
    assert all(entry["kind"] == "state_property" for entry in queue)
    assert report.pending_total == 2
    assert len(report.review) == 1


def test_same_input_later_matched_removes_only_its_unresolved_entry(tmp_path, capsys):
    result = bundle(tmp_path / "result", "Ar")
    overlay = tmp_path / "matching" / "overlay.yaml"
    first = source(tmp_path / "one.yaml", "Xe", provider="one")
    second = source(tmp_path / "two.yaml", "Ne", provider="two")
    ingest.ingest(first, result, overlay.parent)
    ingest.ingest(second, result, overlay.parent)
    queue_path = overlay.parent / "review_queue.yaml"
    original_queue = queue_path.read_bytes()
    baseline = sha256((result / "result.yaml").read_bytes()).hexdigest()
    assert {item["result_sha256"] for item in read(queue_path)["review"]} == {baseline}
    result = bundle(tmp_path / "new-result", "Ar", "Xe")
    alternative = tmp_path / "another-case"
    assert main(["ingest", str(first), "--result", str(result), "--out", str(alternative)]) == 0
    assert str(alternative / "overlay.yaml") in capsys.readouterr().out
    assert not read(alternative / "review_queue.yaml")["review"]
    assert queue_path.read_bytes() == original_queue

    moved = first.rename(tmp_path / "renamed.yaml")
    assert ingest.ingest(moved, result, overlay.parent).accepted == 1
    assert ingest.ingest(moved, result, overlay.parent).accepted == 1
    document = read(queue_path)
    queue = document["review"]
    assert len(queue) == 1
    assert queue[0]["source"]["provider"] == "two"
    assert queue[0]["result_sha256"] == baseline
    expected = {
        "record": 0,
        "snapshot": str(moved.resolve()),
        "snapshot_sha256": sha256(moved.read_bytes()).hexdigest(),
        "result_sha256": sha256((result / "result.yaml").read_bytes()).hexdigest(),
        "target": "Xe@ground",
    }
    assert list(document["matches"].values()) == [expected]
    assert len(read(overlay)["state_records"]["Xe@ground"]) == 1


def test_concurrent_case_writer_retries_without_losing_pending_records(tmp_path, monkeypatch):
    result = bundle(tmp_path / "result", "Ar")
    first = source(tmp_path / "one.yaml", "Xe")
    second = source(tmp_path / "two.yaml", "Ne")
    case = tmp_path / "matching"
    prepared, release = Event(), Event()
    write_outputs = ingest._write_outputs

    def pause_commit(payloads, assets):
        prepared.set()
        assert release.wait(20)
        write_outputs(payloads, assets)

    monkeypatch.setattr(ingest, "_write_outputs", pause_commit)
    with ThreadPoolExecutor(max_workers=1) as pool:
        worker = pool.submit(ingest.ingest, first, result, case)
        try:
            assert prepared.wait(20)
            with pytest.raises(BlockingIOError, match="active writer"):
                ingest.ingest(second, result, case)
        finally:
            release.set()
        assert worker.result(timeout=20).pending_total == 1
    assert ingest.ingest(second, result, case).pending_total == 2
    assert {item["wrote"] for item in read(case / "review_queue.yaml")["review"]} == {"Xe", "Ne"}


def test_changed_process_for_the_same_equation_requires_review_before_reassignment(tmp_path):
    equation = "Ar+ + Ar -> Ar + Ar+"
    offered = write(
        tmp_path / "enthalpy.yaml",
        {
            "snapshot_version": 3,
            "kind": "reaction_energy",
            "records": [
                {
                    "reaction": equation,
                    "channel_scope": "energy_relation",
                    "energy_properties": {
                        "delta_h_standard_eV": {
                            "value": 0,
                            "unit": "eV",
                            "definition": "standard_reaction_enthalpy",
                            "reaction_conditions": {
                                "temperature_K": 300,
                                "standard_pressure_Pa": 100000,
                            },
                        }
                    },
                }
            ],
        },
    )
    catalog = EvidenceCatalog.load_paths((REGISTRY,))
    for process in ("elastic", "resonant_charge_exchange"):
        case = Case(
            "argon",
            ("Ar",),
            supplies=("Ar+",),
            limits=Limits(max_atoms=1, max_depth=1),
            screening=Screening(processes=(process,), layers=()),
        )
        export.write(tmp_path / process, analyze(case, catalog))

    destination = tmp_path / "matching"
    assert ingest.ingest(offered, tmp_path / "elastic", destination).accepted == 1
    prior = (destination / "overlay.yaml").read_bytes()
    queue = destination / "review_queue.yaml"
    prior_matches = read(queue)["matches"]
    report = ingest.ingest(offered, tmp_path / "resonant_charge_exchange", destination)
    assert report.accepted == 0
    assert report.pending_total == 1
    previous, proposed = report.review[0]["candidates"]
    assert previous == next(iter(prior_matches.values()))["target"]
    assert previous != proposed
    assert read(queue)["matches"] == prior_matches
    assert (destination / "overlay.yaml").read_bytes() == prior
    assert ingest.ingest(offered, tmp_path / "elastic", destination).pending_total == 0


def test_state_ingest_uses_the_complete_source_declaration_for_identity(tmp_path):
    pytest.importorskip("rdkit")
    case = Case(
        "isotopic hydrogen",
        ("H2",),
        limits=Limits(max_atoms=2, max_depth=1),
        structures={"H2": "[1H][1H]"},
    )
    offered = source(tmp_path / "source.yaml", "H2")
    document = read(offered)
    document["records"][0].update({"structure": "smiles:[1H][1H]", "value": 2.01565})
    write(offered, document)
    direct = EvidenceCatalog.load_paths((offered,)).state_records[0]
    result = tmp_path / "result"
    export.write(result, analyze(case, EvidenceCatalog()))
    overlay = tmp_path / "matching" / "overlay.yaml"
    report = ingest.ingest(offered, result, overlay.parent)
    assert report.accepted == 1
    placed = EvidenceCatalog.load_paths((overlay,)).state_records[0]
    assert placed.candidate.key == direct.candidate.key
    assert placed.record_id == direct.record_id


def test_free_electron_mass_matches_without_redeclaring_intrinsic_axes(tmp_path):
    offered = source(tmp_path / "electron.yaml", "e")
    document = read(offered)
    row = document["records"][0]
    del row["phase"]
    row["value"] = 5.4858e-4
    write(offered, document)
    case = Case("electron", ("Ar",), supplies=("e",), limits=Limits(max_atoms=1, max_depth=1))
    result = tmp_path / "result"
    export.write(result, analyze(case, EvidenceCatalog()))
    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(offered, result, overlay.parent).accepted == 1
    root = tmp_path / "registry"
    (root / "species").mkdir(parents=True)
    assert EvidenceCatalog.load_paths((root,)).state_records == ()
    assert adopt.adopt(overlay, root).values == 1
    for path in (offered, overlay, root):
        (record,) = EvidenceCatalog.load_paths((path,)).state_records
        particle = record.candidate
        assert (particle.id, particle.charge, particle.composition, particle.phase) == (
            "e",
            -1,
            {},
            "gas",
        )
        assert record.value("mass_amu") == row["value"]
    assert adopt.adopt(overlay, root).values == 0


@pytest.mark.parametrize(
    "contradiction",
    [{"charge": 0}, {"composition": {"Ar": 1}}, {"phase": "solid"}, {"structure": "smiles:[H]"}],
)
def test_electron_source_and_registry_record_reject_conflicting_axes(tmp_path, contradiction):
    offered = source(tmp_path / "electron.yaml", "e")
    document = read(offered)
    row = document["records"][0] | contradiction
    write(offered, document | {"records": [row]})
    root = tmp_path / "registry"
    (root / "species").mkdir(parents=True)
    write(root / "species" / "e.yaml", {"id": "e", "records": [row]})
    for path in (offered, root):
        with pytest.raises(ValueError, match="contradict|different state target"):
            EvidenceCatalog.load_paths((path,))


def test_reordered_rows_do_not_duplicate_unresolved_work(tmp_path):
    result = bundle(tmp_path / "result", "Ar")
    overlay = tmp_path / "matching" / "overlay.yaml"
    one = source(tmp_path / "source.yaml", "Xe")
    document = read(one)
    document["records"][0]["source"] = document["source"]
    document["records"].append(document["records"][0] | {"species": "Ne"})
    write(one, document)
    ingest.ingest(one, result, overlay.parent)
    for row in document["records"]:
        row["source"] = dict(row["source"])
    write(
        one,
        document | {"records": list(reversed(document["records"]))},
    )
    ingest.ingest(one, result, overlay.parent)
    assert len(read(tmp_path / "matching" / "review_queue.yaml")["review"]) == 2


@pytest.mark.parametrize("field", ["original_record", "kind", "source", "snapshot"])
def test_corrupt_queue_does_not_get_overwritten_or_change_overlay(tmp_path, field):
    result = bundle(tmp_path / "result", "Ar")
    overlay = tmp_path / "matching" / "overlay.yaml"
    one = source(tmp_path / "source.yaml", "Xe")
    ingest.ingest(one, result, overlay.parent)
    queue = overlay.parent / "review_queue.yaml"
    queue_document = read(queue)
    queue_document["review"][0][field] = None
    write(queue, queue_document)
    original = queue.read_bytes()
    original_overlay = overlay.read_bytes()
    with pytest.raises(ValueError, match=field):
        ingest.ingest(one, result, overlay.parent)
    assert overlay.read_bytes() == original_overlay
    assert queue.read_bytes() == original


def test_overlay_and_queue_restore_when_second_replace_fails(tmp_path, monkeypatch):
    overlay = write(tmp_path / "overlay.yaml", {"before": "overlay"})
    queue = write(tmp_path / "review_queue.yaml", {"before": "queue"})
    originals = {path: path.read_bytes() for path in (overlay, queue)}
    replace = Path.replace
    failed = False

    def fail_once(path, target):
        nonlocal failed
        if target == queue and not failed:
            failed = True
            raise OSError("injected queue replacement failure")
        return replace(path, target)

    monkeypatch.setattr(Path, "replace", fail_once)
    with pytest.raises(OSError, match="injected queue"):
        ingest._write_outputs({overlay: {"after": "overlay"}, queue: {"after": "queue"}})
    assert {path: path.read_bytes() for path in originals} == originals
    assert not list(tmp_path.glob(".*.tmp"))
    assert not list(tmp_path.glob(".*.backup"))


def test_failed_first_save_removes_new_asset_directories_and_allows_retry(tmp_path, monkeypatch):
    case = tmp_path / "matching"
    queue = case / "review_queue.yaml"
    contents = {case / "overlay.yaml": {}, queue: {"queue_version": 2, "matches": {}, "review": []}}
    assets = {case / "assets" / "original" / "report": b"original"}
    replace = Path.replace

    def fail_publication(path, target):
        if target == queue:
            raise OSError("queue publication failed")
        return replace(path, target)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "replace", fail_publication)
        with pytest.raises(OSError, match="queue publication"):
            ingest._write_outputs(contents, assets)
    assert not case.exists()
    supplied = source(tmp_path / "source.yaml", "Ar")
    assert ingest.ingest(supplied, bundle(tmp_path / "result", "Ar"), case).accepted == 1


def test_failed_restore_preserves_named_recovery_backup(tmp_path, monkeypatch):
    overlay = write(tmp_path / "overlay.yaml", {"before": "overlay"})
    queue = write(tmp_path / "review_queue.yaml", {"before": "queue"})
    original = overlay.read_bytes()
    replace = Path.replace

    def fail(path, target):
        if target == queue or path.suffix == ".restore":
            raise OSError("injected failure")
        return replace(path, target)

    monkeypatch.setattr(Path, "replace", fail)
    with pytest.raises(OSError, match="rollback was incomplete; recovery files:"):
        ingest._write_outputs({overlay: {"after": "overlay"}, queue: {"after": "queue"}})
    backups = list(tmp_path.glob(".overlay.yaml.*.backup"))
    assert len(backups) == 1
    assert backups[0].read_bytes() == original
