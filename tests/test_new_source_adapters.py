"""Source conversion keeps identity, quantity and raw declarations independent."""

from __future__ import annotations

import bz2
import hashlib
import json
from dataclasses import replace

import pytest
import yaml

from acquire import download, exomol, nasa, targets, webbook
from acquire.cli import main
from reactgen.assessment import assess_state_thermochemistry
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import baseline_quantity_index
from reactgen.evidence import EvidenceCatalog, snapshot_state
from reactgen.export import read, write
from reactgen.pipeline import analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import state_record_id


def page(formula: str = "CO2", cas: str = "124-38-9") -> str:
    identity = {"@type": "MolecularEntity", "name": "Carbon dioxide", "molecularFormula": formula}
    return f"""<html><script type="application/ld+json">{json.dumps(identity)}</script>
<strong>CAS Registry Number:</strong> {cas}
<table aria-label="One dimensional data">
<tr><th>Quantity</th><th>Value</th><th>Units</th><th>Method</th><th>Reference</th><th>Comment</th></tr>
<tr><td>Δ<sub>f</sub>H°<sub>gas</sub></td><td>-393.51 &plusmn; 0.13</td>
<td>kJ/mol</td><td>Review</td><td><a href="#ref-1">review</a></td><td>standard</td></tr>
<tr><td>IE (evaluated)</td><td>13.777 &plusmn; 0.001</td>
<td>eV</td><td>N/A</td><td>N/A</td><td>L</td></tr>
</table>
<table aria-label="Ionization energy determinations">
<tr><td>14.1</td><td>PE</td><td>source</td><td>Vertical value</td></tr>
</table>
<table aria-label="Appearance energy determinations">
<tr><td>O+</td><td>19</td><td>CO</td><td>EI</td><td>source</td><td>fragment</td></tr>
</table></html>"""


def request(formula="CO2", query="C124389"):
    return targets.requests([{"id": formula, "query": query}])[0][0]


def test_webbook_retains_alternative_values_and_definitions():
    parsed = webbook.parse(page())
    records = webbook.records(parsed, request(), webbook.url("124-38-9"))
    assert len(records) == 3
    assert records[0]["value"] == pytest.approx(-393510 / 96485.33212)
    assert records[0]["uncertainty"]["absolute"] == pytest.approx(130 / 96485.33212)
    assert records[0]["formation_reference"]["temperature_K"] is None
    assert records[0]["source_declaration"]["method"] == "Review"
    assert records[0]["source_declaration"]["links"] == ["#ref-1"]
    assert records[2]["definition"] == "vertical"
    assert records[2]["qualifier"] == "source_state_unconfirmed"
    assert all("record_id" not in record["source"] for record in records)
    assert len({state_record_id(record) for record in records}) == 3
    assert all(
        record["source_declaration"]["native_quantity_record_id"] is None for record in records
    )
    formation = snapshot_state(records[0], {})
    vertical = snapshot_state(records[2], {})
    assert formation is not None
    assert vertical is not None
    assert formation.properties["enthalpy_formation_eV"].tier == "imported"
    assert vertical.properties["ionization_energy_eV"].definition == "vertical"


def test_webbook_identity_is_not_a_formula_match_only():
    with pytest.raises(ValueError, match="composition differs"):
        webbook.records(webbook.parse(page("CO")), request(), webbook.url("C124389"))
    with pytest.raises(ValueError, match="explicit source query"):
        webbook.records(webbook.parse(page(cas="111-11-1")), request(), webbook.url("C124389"))
    with pytest.raises(ValueError, match="identify one species"):
        webbook.parse("<html>several matching species</html>")
    with pytest.raises(ValueError, match="explicit CAS"):
        webbook.url("CO2")


def test_webbook_does_not_transfer_an_isomer_to_a_different_requested_structure():
    parsed = webbook.parse(page("C2H6O", "115-10-6"))
    parsed.identity.update({"name": "Dimethyl ether", "inChI": "InChI=1S/C2H6O/c1-3-2/h1-2H3"})
    wrong = targets.requests([{"id": "C2H6O", "structure": "ethanol", "query": "C115106"}])[0][0]
    with pytest.raises(ValueError, match="source structure differs"):
        webbook.records(parsed, wrong, webbook.url("C115106"))
    formula_only = request("C2H6O", "C115106")
    records = webbook.records(parsed, formula_only, webbook.url("C115106"))
    assert records[0]["structure"] == parsed.identity["inChI"]
    matched = targets.requests(
        [{"id": "C2H6O", "structure": "Dimethyl ether", "query": "C115106"}]
    )[0][0]
    assert (
        webbook.records(parsed, matched, webbook.url("C115106"))[0]["structure"]
        == parsed.identity["inChI"]
    )


def test_diatomic_isotope_identity_is_kept_separate_from_unqualified_formula():
    parsed = webbook.parse(page("N2", "7727-37-9"))
    parsed.identity.update({"name": "Nitrogen", "inChI": "InChI=1S/N2/c1-2/i1+1,2+1"})
    record = webbook.records(parsed, request("N2", "C7727379"), webbook.url("C7727379"))[0]
    assert record["structure"] == parsed.identity["inChI"]


@pytest.mark.parametrize("bad", ["not a value", "-393 ± -0.1", "-393 kcal/mol"])
def test_webbook_numeric_layout_errors_are_not_missing_data(bad):
    with pytest.raises(ValueError, match="WebBook"):
        webbook.parse(page().replace("-393.51 &plusmn; 0.13", bad))


def test_saved_webbook_conversion_keeps_original_bytes(tmp_path):
    species = tmp_path / "species.yaml"
    species.write_text("- id: CO2\n  query: 124-38-9\n", encoding="utf-8")
    raw = tmp_path / "source.html"
    raw.write_text(page(), encoding="utf-8")
    out = tmp_path / "converted"
    assert main(["webbook", str(species), "--page", str(raw), "--out", str(out)]) == 0
    document = yaml.safe_load((out / "snapshot.yaml").read_text(encoding="utf-8"))
    for record in document["records"]:
        acquisition = record["source_declaration"]["acquisition"]
        assert acquisition["request"]["query"] == "124-38-9"
        assert acquisition["request"]["target"] == "CO2@ground"
        assert acquisition["sha256"] == hashlib.sha256(raw.read_bytes()).hexdigest()
        assert (out / acquisition["raw_path"]).read_bytes() == raw.read_bytes()
        assert record["status"] == "imported"


def test_webbook_partial_acquisition_uses_a_new_output_and_preserves_prior_results(
    tmp_path, monkeypatch
):
    species = tmp_path / "species.yaml"
    species.write_text("- id: CO2\n  query: 124-38-9\n", encoding="utf-8")
    raw = tmp_path / "source.html"
    raw.write_bytes(page().encode())
    out = tmp_path / "converted"
    assert main(["webbook", str(species), "--page", str(raw), "--out", str(out)]) == 0
    before = {path.relative_to(out): path.read_bytes() for path in out.rglob("*") if path.is_file()}

    species.write_text(
        "- id: CO2\n  query: 124-38-9\n- id: N2\n  query: C7727379\n", encoding="utf-8"
    )
    changed = page().replace("-393.51", "-393.45").encode()
    responses = iter(
        [
            download.Fetched("https://example.invalid/CO2", changed),
            download.Fetched("https://example.invalid/N2", error="503"),
        ]
    )
    monkeypatch.setattr(download, "fetch", lambda *_args, **_kwargs: next(responses))
    partial = tmp_path / "partial-acquisition"
    assert main(["webbook", str(species), "--out", str(partial)]) == 1
    after = {path.relative_to(out): path.read_bytes() for path in out.rglob("*") if path.is_file()}
    assert after == before
    document = yaml.safe_load((partial / "snapshot.yaml").read_bytes())
    assert document["records"]
    assert "503" in (partial / "attempts.yaml").read_text(encoding="utf-8")


def test_nasa_compilation_pressure_is_distinct_from_software_default():
    key = ((("Ar", 1),), 0)
    row = {
        "name": "Ar",
        "source_reference_pressure_Pa": 100000,
        "source_phase": "gas",
        "composition": {"Ar": 1},
        "thermo": {
            "model": "NASA7",
            "temperature-ranges": [200, 1000],
            "data": [[1, 2, 3, 4, 5, 6, 7]],
        },
    }
    item = {"id": "Ar", "composition": {"Ar": 1}, "charge": 0}
    result = nasa._one(item, {key: [row]})
    assert result.standard_pressure_Pa == 100000
    assert result.source_declaration["declared_reference_pressure"] is None
    assert result.source_declaration["compilation_reference_pressure"] == 100000
    explicit = row | {"thermo": row["thermo"] | {"reference-pressure": "1 atm"}}
    assert nasa._one(item, {key: [explicit]}).standard_pressure_Pa == 101325
    other = row | {"source_reference_pressure_Pa": None}
    assert nasa._one(item, {key: [other]}).standard_pressure_Pa is None


def test_nasa_canonical_structure_and_source_selector_identify_the_same_target():
    key = ((("C", 1), ("H", 4)), 0)
    row = {
        "name": "CH4",
        "source_phase": "gas",
        "thermo": {
            "model": "NASA7",
            "temperature-ranges": [200, 1000],
            "data": [[1, 2, 3, 4, 5, 6, 7]],
        },
    }
    result = nasa._one({"id": "CH4@ground;structure=CH4"}, {key: [row]})
    assert result.known
    record = nasa.records([result], "source")[0]
    assert record["structure"] == "CH4"
    assert snapshot_state(record, {}).candidate.structure == "CH4"
    wrong = nasa._one({"id": "CH4@ground;structure=another", "query": "CH4"}, {key: [row]})
    assert not wrong.known
    assert "source structure" in wrong.error


def test_unique_nasa_entry_keeps_its_source_structure_for_formula_only_requests():
    key = ((("C", 1), ("H", 2), ("O", 1)), 0)
    row = {
        "name": "formaldehyde",
        "source_phase": "gas",
        "thermo": {
            "model": "NASA7",
            "temperature-ranges": [200, 1000],
            "data": [[1, 2, 3, 4, 5, 6, 7]],
        },
    }
    result = nasa._one({"id": "CH2O"}, {key: [row]})
    record = snapshot_state(nasa.records([result], "source")[0], {})
    catalog = EvidenceCatalog(state_records=(record,))
    evidence = catalog.state(targets.requests(["CH2O"])[0][0].target)
    assert evidence.match == "compatible"
    assert evidence.records[0].candidate.structure == "formaldehyde"
    judgment = assess_state_thermochemistry(targets.requests(["CH2O"])[0][0].target, evidence)
    assert judgment.verdict == "unknown"
    assert any(item.responsibility == "identity" for item in judgment.requirements)


@pytest.fixture
def diatomic_files(tmp_path):
    pytest.importorskip("rdkit.Chem")
    ground = parse_state_id("H2@ground;structure=smiles:[1H][1H]")
    assert ground is not None
    definition = tmp_path / "1H2__demo.def.json"
    states = tmp_path / "1H2__demo.states.bz2"
    definition.write_text(
        json.dumps(
            {
                "isotopologue": {
                    "iso_formula": "(1H)2",
                    "iso_slug": "1H2",
                    "inchi": "InChI=1S/H2/h1H",
                },
                "dataset": {
                    "name": "demo",
                    "version": 20250101,
                    "states": {
                        "number_of_states": 4,
                        "quantum_case_label": "dcs",
                        "hyperfine_resolved_dataset": False,
                        "states_file_fields": [
                            {"name": name} for name in ("ID", "E", "gtot", "J", "v")
                        ],
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    # Selection follows the declared ID, independently of energy and row order.
    states.write_bytes(bz2.compress(b"3 50.0 3 1 0\n2 100.0 1 0 1\n1 0.0 1 0 0\n"))
    return definition, states, ground.id


def test_exomol_selected_level_requires_review_and_keeps_exact_ground(diatomic_files, tmp_path):
    definition, states, ground = diatomic_files
    out = tmp_path / "snapshot"
    assert (
        main(
            [
                "exomol",
                str(definition),
                str(states),
                "--ground",
                ground,
                "--ground-row",
                "1",
                "--rows",
                "2",
                "--out",
                str(out),
            ]
        )
        == 0
    )
    snapshot = out / "snapshot.yaml"
    payload = yaml.safe_load(snapshot.read_text(encoding="utf-8"))
    (row,) = payload["records"]
    declaration = row["source_declaration"]
    reference = parse_state_id(row["related_state"])
    original = parse_state_id(ground)
    assert reference.state.kind == "ground"
    assert reference.state.label == "v=0, J=0"
    assert reference.key[:2] == original.key[:2]
    assert reference.phase == original.phase
    assert reference.structure == original.structure
    assert declaration["ground"]["state"] == reference.id
    assert declaration["ground"]["requested_state"] == ground
    assert declaration["ground"]["quantum_assignment"] == {"v": 0, "J": "0"}
    assert row["status"] == "imported"
    assert declaration["states_file"]["declared_rows"] == 4
    assert declaration["states_file"]["parsed_rows"] == 3
    assert declaration["states_file"]["sha256"] == hashlib.sha256(states.read_bytes()).hexdigest()
    case = Case(
        "ExoMol",
        ("H2",),
        Conditions(collision_energy_eV=0.03, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
        supplies=("e", reference.id),
        structures={"H2": "[1H][1H]"},
    )
    catalog = EvidenceCatalog.load_paths((snapshot,))
    analysis = analyze(case, catalog)
    reaction = next(
        r
        for r in analysis.candidates.reactions.values()
        if r.process == "excitation"
        and any(term.species == reference.id for term in r.reactants)
        and any(term.species == row["species"] for term in r.products)
    )
    assert analysis.evaluation.reaction_assessments[reaction.id]["energy"].verdict == "unknown"
    row.update(status="reviewed", tier="reviewed", review_scope=["excitation_energy_eV"])
    snapshot.write_text(yaml.safe_dump(payload), encoding="utf-8")
    result = tmp_path / "result"
    write(result, analyze(case, EvidenceCatalog.load_paths((snapshot,))))
    document = read(result, verify_views=True)
    saved = next(r for r in document["reactions"] if r["id"] == reaction.id)
    assert saved["assessments"]["energy"]["verdict"] == "pass"
    quantities = baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    )
    assert quantities[reaction.id]["state_energy_difference_eV"]["value"] == pytest.approx(
        0.01239842
    )


def test_exomol_refuses_wrong_isotope_or_reference(diatomic_files):
    definition, states, ground = diatomic_files
    with pytest.raises(ValueError, match="isotope inventory"):
        exomol.records(definition, states, "H2@ground;structure=smiles:[2H][2H]", 1, [2])
    with pytest.raises(ValueError, match="specified ground row"):
        exomol.records(definition, states, ground, 3, [2])


def test_exomol_checks_an_explicit_ground_assignment_without_overwriting_it(diatomic_files):
    definition, states, ground = diatomic_files
    _, bare_records = exomol.records(definition, states, ground, 1, [2])
    reference = bare_records[0]["related_state"]
    _, explicit_records = exomol.records(definition, states, reference, 1, [2])
    assert explicit_records[0]["related_state"] == reference
    assert explicit_records[0]["source_declaration"]["ground"]["requested_state"] == reference
    original = parse_state_id(ground)
    for label in ("v=1, J=0", "v=0, J=1", "unidentified reference"):
        conflicting = state_id(
            original.composition,
            original.charge,
            "ground",
            label,
            scope="level",
            phase=original.phase,
            structure=original.structure,
        )
        with pytest.raises(ValueError, match="ground quantum assignment"):
            exomol.records(definition, states, conflicting, 1, [2])


def test_exomol_open_shell_uses_full_electronic_assignment_and_reference(tmp_path):
    pytest.importorskip("rdkit.Chem")
    definition = tmp_path / "14N-16O__demo.def.json"
    states = tmp_path / "14N-16O__demo.states"
    columns = (
        "ID",
        "E",
        "gtot",
        "J",
        "unc",
        "+/-",
        "e/f",
        "ElecState",
        "v",
        "hunda:Lambda",
        "hunda:Sigma",
        "hunda:Omega",
        "Auxiliary:SourceType",
    )
    definition.write_text(
        json.dumps(
            {
                "isotopologue": {
                    "iso_formula": "(14N)(16O)",
                    "iso_slug": "14N-16O",
                    "inchi": "InChI=1S/NO/c1-2",
                },
                "dataset": {
                    "name": "demo",
                    "version": 20250101,
                    "states": {
                        "number_of_states": 3,
                        "quantum_case_label": "dos",
                        "hyperfine_resolved_dataset": False,
                        "states_file_fields": [{"name": name} for name in columns],
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    raw = (
        "1 0.0 6 0.5 0.01 + e X(2Pi) 0 1 -0.5 0.5 Ma\n"
        "2 99.0 12 1.5 NaN + f X(2Pi) 0 1 0.5 1.5 Ca\n"
        "3 40000.0 6 0.5 0.2 + e A(2Sigma+) 0 0 0.5 0.5 Ma\n"
    )
    states.write_text(raw, encoding="utf-8")
    ground = "NO@ground;structure=smiles:[14N]=[16O]"
    out = tmp_path / "snapshot"
    assert (
        main(
            [
                "exomol",
                str(definition),
                str(states),
                "--ground",
                ground,
                "--ground-row",
                "1",
                "--rows",
                "2",
                "3",
                "--out",
                str(out),
            ]
        )
        == 0
    )
    source = out / "snapshot.yaml"
    payload = yaml.safe_load(source.read_bytes())
    low, high = payload["records"]
    assert low["method"] == "calculated"
    assert "uncertainty" not in low
    assert high["method"] == "evaluated"
    assert high["uncertainty"] == {"absolute": 0.2, "unit": "cm^-1"}
    declared = high["source_declaration"]
    assert declared["ground"]["quantum_assignment"]["J"] == "1/2"
    assert declared["ground"]["state"] == high["related_state"]
    assert declared["ground"]["requested_state"] == ground
    assert parse_state_id(high["related_state"]).state.kind == "ground"
    assert "J=1/2" in parse_state_id(high["related_state"]).state.label
    assert declared["quantum_assignment"]["hunda:Omega"] == "1/2"
    assert "A(2Sigma+)" in parse_state_id(high["species"]).state.label
    assert high["candidate_scope"] == "reference_only"

    case = Case(
        "open-shell spectroscopy",
        ("NO",),
        Conditions(collision_energy_eV=5, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
        supplies=("e",),
        screening=Screening(layers=("state", "thermochemistry", "energy", "reaction_evidence")),
        structures={"NO": "[14N]=[16O]"},
    )
    catalog = EvidenceCatalog.load_paths((source,))
    assert high["species"] not in analyze(case, catalog).candidates.states
    request = RequestedReaction(
        f"e + {high['related_state']} -> e + {high['species']}", "excitation"
    )
    case = replace(case, reactions=(request,))
    target = request.candidate.id
    pending = analyze(case, catalog).evaluation.reaction_assessments[target]
    high.update(status="reviewed", tier="reviewed")
    source.write_text(yaml.safe_dump(payload), encoding="utf-8")
    result = tmp_path / "result"
    write(result, analyze(case, EvidenceCatalog.load_paths((source,))))
    document = read(result, verify_views=True)
    saved = next(item for item in document["reactions"] if item["id"] == target)
    assert pending["energy"].verdict == "unknown"
    assert saved["assessments"]["energy"]["verdict"] == "pass"
    assert saved["assessments"]["reaction_evidence"]["verdict"] == "unknown"
    quantities = baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    )
    assert quantities[target]["state_energy_difference_eV"]["value"] == pytest.approx(4.959368)

    states.write_text(raw.rsplit("\n", 2)[0] + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="row count"):
        exomol.records(definition, states, ground, 1, [2])


@pytest.fixture
def diatomic_electronic_spectrum(tmp_path):
    """A DOS table can contain pure rotation/vibration within its X electronic term."""
    pytest.importorskip("rdkit.Chem")
    definition = tmp_path / "12C-16O__demo.def.json"
    states = tmp_path / "12C-16O__demo.states"
    columns = (
        "ID",
        "E",
        "gtot",
        "J",
        "+/-",
        "e/f",
        "ElecState",
        "v",
        "hunda:Lambda",
        "hunda:Sigma",
        "hunda:Omega",
    )
    definition.write_text(
        json.dumps(
            {
                "isotopologue": {
                    "iso_formula": "(12C)(16O)",
                    "iso_slug": "12C-16O",
                    "inchi": "InChI=1S/CO/c1-2",
                },
                "dataset": {
                    "name": "demo",
                    "version": 20250101,
                    "states": {
                        "number_of_states": 6,
                        "quantum_case_label": "dos",
                        "hyperfine_resolved_dataset": False,
                        "states_file_fields": [{"name": name} for name in columns],
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    # Illustrative energy points; the regression concerns the physical quantum
    # axes and signed differences, not the accuracy of a measured CO spectrum.
    states.write_text(
        "1 0.0 1 0 + e X(1Sigma+) 0 0 0 0\n"
        "2 2143.0 1 0 + e X(1Sigma+) 1 0 0 0\n"
        "3 3.8 3 1 - e X(1Sigma+) 0 0 0 0\n"
        "4 2146.8 3 1 - e X(1Sigma+) 1 0 0 0\n"
        "5 4280.0 3 1 - e X(1Sigma+) 2 0 0 0\n"
        "6 65000.0 3 1 - e A(1Pi) 0 1 0 1\n",
        encoding="utf-8",
    )
    ground = "CO@ground;structure=smiles:[12C-]#[16O+]"
    out = tmp_path / "spectrum"
    assert (
        main(
            [
                "exomol",
                str(definition),
                str(states),
                "--ground",
                ground,
                "--ground-row",
                "1",
                "--rows",
                "2",
                "3",
                "4",
                "5",
                "6",
                "--out",
                str(out),
            ]
        )
        == 0
    )
    snapshot = out / "snapshot.yaml"
    payload = yaml.safe_load(snapshot.read_bytes())
    rows = {row["source_declaration"]["row_id"]: row for row in payload["records"]}
    for row in rows.values():
        row.update(status="reviewed", tier="reviewed")
    snapshot.write_text(yaml.safe_dump(payload), encoding="utf-8")
    return rows, rows[2]["related_state"], EvidenceCatalog.load_paths((snapshot,))


@pytest.mark.parametrize(
    ("upper", "lower", "process", "verdict", "gap_cm"),
    [
        (2, 1, "v_t_relaxation", "pass", -2143.0),
        (5, 4, "v_t_relaxation", "pass", 2146.8 - 4280.0),
        (4, 2, "r_t_relaxation", "pass", 2143.0 - 2146.8),
        (4, 1, "v_t_relaxation", "unknown", -2146.8),
        (4, 1, "r_t_relaxation", "unknown", -2146.8),
        (2, 3, "v_t_relaxation", "unknown", 3.8 - 2143.0),
        (6, 1, "v_t_relaxation", "fail", -65000.0),
        (6, 1, "r_t_relaxation", "fail", -65000.0),
    ],
)
def test_exomol_relaxation_uses_transition_axes_through_saved_selection(
    diatomic_electronic_spectrum, tmp_path, upper, lower, process, verdict, gap_cm
):
    rows, ground, catalog = diatomic_electronic_spectrum
    initial = rows[upper]["species"]
    final = ground if lower == 1 else rows[lower]["species"]
    request = RequestedReaction(f"{initial} + Ar -> {final} + Ar", process)
    case = Case(
        "resolved diatomic relaxation",
        ("CO", "Ar"),
        Conditions(collision_energy_eV=0, collision_energy_frame="com"),
        supplies=(initial,),
        structures={"CO": "[12C-]#[16O+]"},
        reactions=(request,),
        screening=Screening(
            families=("neutral",), processes=(process,), layers=("state", "energy")
        ),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    analysis = analyze(case, catalog)
    target = request.candidate.id
    claims = analysis.evaluation.reaction_assessments[target]
    assert claims["conservation"].verdict == "pass"
    assert claims["consistency"].verdict == verdict
    output = tmp_path / "result"
    write(output, analysis)
    saved = read(output, verify_views=True)
    values = baseline_quantity_index(saved["quantity_results"], saved["input"]["conditions"])
    assert values[target]["state_energy_difference_eV"]["value"] == pytest.approx(
        gap_cm * 1.2398419843320026e-4, abs=1e-14
    )
    selected = selected_reactions(
        saved,
        process=process,
        verdicts={"equation_consistency": "pass"},
        available=("state_energy_difference_eV",),
    )
    assert (target in {reaction["id"] for reaction in selected}) == (verdict == "pass")
    if verdict == "unknown":
        assert any(
            need.quantity == "relaxation_axis_correspondence"
            for need in claims["consistency"].requirements
        )


def test_exomol_true_electronic_excitation_keeps_its_term_and_energy(
    diatomic_electronic_spectrum,
):
    rows, ground, catalog = diatomic_electronic_spectrum
    excited = rows[6]["species"]
    assert parse_state_id(excited).state.kind == "rovibronic"
    request = RequestedReaction(f"e + {ground} -> e + {excited}", "excitation")
    case = Case(
        "electronic excitation",
        ("CO",),
        supplies=("e",),
        structures={"CO": "[12C-]#[16O+]"},
        reactions=(request,),
        screening=Screening(
            families=("electron",), processes=("excitation",), layers=("state", "energy")
        ),
        conditions=Conditions(collision_energy_eV=10, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    analysis = analyze(case, catalog)
    claims = analysis.evaluation.reaction_assessments[request.candidate.id]
    assert claims["consistency"].verdict == "pass"
    assert claims["energy"].verdict == "pass"


@pytest.mark.parametrize("process", ["v_t_relaxation", "r_t_relaxation"])
def test_exomol_known_reference_does_not_fill_a_different_bare_ground_endpoint(
    diatomic_electronic_spectrum, tmp_path, process
):
    rows, reference, catalog = diatomic_electronic_spectrum
    initial = rows[2]["species"]
    bare = rows[2]["source_declaration"]["ground"]["requested_state"]
    assert bare != reference
    request = RequestedReaction(f"{initial} + Ar -> {bare} + Ar", process)
    case = Case(
        "unspecified ground quantum numbers",
        ("CO", "Ar"),
        supplies=(initial,),
        reactions=(request,),
        screening=Screening(families=("neutral",), processes=(process,), layers=()),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    output = tmp_path / "result"
    write(output, analyze(case, catalog))
    saved = read(output, verify_views=True)
    reaction = next(row for row in saved["reactions"] if row["id"] == request.candidate.id)
    claim = reaction["assessments"]["consistency"]
    assert claim["verdict"] == "unknown"
    assert any(
        item["quantity"] == "relaxation_axis_correspondence" for item in claim["requirements"]
    )
