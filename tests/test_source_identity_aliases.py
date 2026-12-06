"""Lookup aliases retain acquisition context without changing scientific subjects."""

import json
import subprocess
import sys
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from acquire import targets
from reactgen import adopt, export, ingest, yamlio
from reactgen.case import Case, CollisionPair, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state, parse_state_id
from reactgen.data_requests import (
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataRequest,
    baseline_quantity_index,
)
from reactgen.evidence import EvidenceCatalog, reaction_record_candidate, snapshot_state
from reactgen.pipeline import analyze
from reactgen.reaction_selection import selected_reactions
from reactgen.records import (
    FormationReference,
    MolecularIdentity,
    Property,
    ReactionRecord,
    SourceRef,
    StateRecord,
    calculation_record_reference,
    scientific_state_content,
    state_record_payload,
)
from reactgen.result_validation import validate_result
from reactgen.structure import (
    StructureUnavailable,
    physical_state_id,
    physical_state_key,
    structure_key,
)
from reactgen.transformations import transformation_witnesses

ETHANOL = {
    "molecularFormula": "C2H6O",
    "name": "ethanol",
    "other_names": ["ethyl alcohol"],
    "cas": "64-17-5",
    "inChI": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
}


def assert_reference_energy_does_not_fix_term_populations(payload, channel):
    """Origin energies survive identity binding without fixing unassigned v/J states."""
    assert channel["assessments"]["energy"]["verdict"] == "unknown"
    quantities = baseline_quantity_index(
        payload["quantity_results"], payload["input"]["conditions"]
    )
    assert quantities[channel["id"]]["state_energy_difference_eV"]["status"] == "available"
    assert any(
        row["target"] == channel["id"]
        and row["request"].get("definition") == TOTAL_INTERNAL_STATE_DIFFERENCE
        and row["status"] != "available"
        for row in payload["quantity_results"].values()
    )


def test_an_edited_graph_does_not_choose_an_electronic_state_from_a_property_or_an_alias():
    graph = "smiles:[H][H]"
    inventory = {"H": 2}
    hypothesis = candidate_state(
        inventory, 0, "unspecified", structure=graph, identity_scope="composition"
    )
    ground = candidate_state(inventory, 0, structure=graph)
    other = candidate_state(inventory, 0, "electronic", label="upper", structure=graph)
    try:
        structure_key(hypothesis)
    except StructureUnavailable as error:
        pytest.skip(str(error))

    def observed(state, scope="nominate"):
        return StateRecord(
            state.id,
            state,
            existence="confirmed",
            existence_source="state-resolved measurement",
            tier="reviewed",
            review_scope=("state_existence",),
            candidate_scope=scope,
        )

    nominal = observed(candidate_state(inventory, 0))
    formation = StateRecord(
        ground.id, ground, properties={"excitation_energy_eV": Property(0.0, "eV")}
    )
    catalog = EvidenceCatalog(state_records=(nominal, formation))
    assert catalog.identified_graph_state(hypothesis) is None

    catalog = EvidenceCatalog(state_records=(observed(ground),))
    assert catalog.identified_graph_state(hypothesis) == ground
    labelled = candidate_state(
        inventory, 0, "unspecified", structure="smiles:[2H][2H]", identity_scope="composition"
    )
    assert catalog.identified_graph_state(labelled) is None

    records = (observed(ground), observed(other, "reference_only"))
    assert EvidenceCatalog(state_records=records).identified_graph_state(hypothesis) is None


def test_graph_abstraction_uses_independent_ground_states_and_round_trips(tmp_path):
    hydrogen = candidate_state({"H": 1}, 0, structure="smiles:[H]")
    try:
        structure_key(hydrogen)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    case = Case(
        "hydrogen abstraction",
        ("H", "SiH4"),
        supplies=(hydrogen.id,),
        structures={"SiH4": "[SiH4]"},
        screening=Screening(layers=("state", "energy"), processes=("neutral:radical_abstraction",)),
        limits=Limits(max_depth=1, max_atoms=5),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",))
    result = analyze(case, catalog)
    (channel,) = result.candidates.reactions.values()
    products = [result.candidates.states[term.species] for term in channel.products]
    assert {state.id.split("@", 1)[0] for state in products} == {"H2", "SiH3"}
    assert all(state.structure and state.state.kind == "ground" for state in products)

    output = tmp_path / "abstraction"
    export.write(output, result)
    document = export.read(output, verify_views=True)
    assert [
        identifier
        for identifier in document["metadata"]["supply_state_ids"]
        if identifier.split("@", 1)[0] == "H"
    ] == [physical_state_id(hydrogen.id)]
    (saved,) = document["reactions"]
    quantities = baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    )
    difference = quantities[saved["id"]]["state_energy_difference_eV"]
    # The four state-scoped ATcT formation enthalpies use the same 0 K reference.
    assert difference["value"] == pytest.approx(-0.56013, abs=1e-5)
    assert difference["conditions"]["reference_temperature_K"] == 0.0
    assert {term["target"] for term in difference["inputs"]} == {
        term.species for term in (*channel.reactants, *channel.products)
    }


def test_scoped_graph_abstraction_refines_the_same_neutral_inventory_branch(tmp_path):
    try:
        structure_key(candidate_state({"H": 1}, 0, structure="smiles:[H]"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",))

    def evaluate(*processes):
        case = Case(
            "atom-mapped hydrogen transfer",
            ("H", "SiH4"),
            screening=Screening(layers=("state", "energy"), processes=processes),
            limits=Limits(max_depth=1, max_atoms=5),
        )
        return analyze(case, catalog)

    graph = evaluate("neutral:radical_abstraction")
    (specific,) = graph.candidates.reactions.values()
    net = evaluate("neutral:net_group_transfer")
    (inventory,) = [
        reaction
        for reaction in net.candidates.reactions.values()
        if reaction.equation_key == specific.equation_key
    ]
    assert any(
        witness["kind"] == "group_transfer"
        for witness in transformation_witnesses(inventory.transformation)
    )

    both = evaluate("neutral:net_group_transfer", "neutral:radical_abstraction")
    (merged,) = [
        reaction
        for reaction in both.candidates.reactions.values()
        if reaction.equation_key == specific.equation_key
    ]
    assert merged.id == specific.id
    assert {item["kind"] for item in merged.transformation["alternatives"]} == {
        "group_transfer",
        "graph_edit",
    }
    assert any(
        state.identity_scope == "composition"
        for reaction in both.candidates.reactions.values()
        if reaction.process == "net_group_transfer"
        for term in reaction.products
        if (state := both.candidates.states[term.species]).composition == {"H": 3, "Si": 1}
    )
    claims = both.evaluation.reaction_assessments[merged.id]
    assert all(claims[name].verdict == "pass" for name in ("consistency", "state"))
    # A shared 0 K reference does not fix the v/J populations of molecular
    # electronic terms. Event identity remains established without promoting
    # that origin difference to the full internal-energy condition.
    assert claims["energy"].verdict == "unknown"
    assert both.query(DataRequest(merged.id, "state_energy_difference_eV")).status == "available"
    assert (
        both.query(
            DataRequest(
                merged.id, "state_energy_difference_eV", definition=TOTAL_INTERNAL_STATE_DIFFERENCE
            )
        ).status
        != "available"
    )
    export.write(tmp_path, both)
    saved = export.read(tmp_path, verify_views=True)
    assert merged.id in {
        item["id"] for item in selected_reactions(saved, process="net_group_transfer")
    }
    # A verified scoped H-transfer is the same event even when requested through
    # its broader inventory description; selection does not create another ID.
    assert inventory.id == merged.id


def test_silane_graph_and_inventory_use_the_same_endpoints_in_downstream_channels(tmp_path):
    try:
        structure_key(candidate_state({"Si": 1, "H": 4}, 0, structure="smiles:[SiH4]"))
    except StructureUnavailable as error:
        pytest.skip(str(error))

    case = Case(
        "silane dissociation and atomic hydrogen ionization",
        ("SiH4",),
        supplies=("e",),
        structures={"SiH4": "[SiH4]"},
        conditions=Conditions(
            collision_pairs=(
                CollisionPair("e", "SiH4", 5, "com"),
                CollisionPair("e", "H", 20, "com"),
            )
        ),
        screening=Screening(
            layers=("state", "energy", "reaction_evidence"),
            processes=("electron:dissociation", "electron:ionization"),
        ),
        limits=Limits(max_depth=2, max_atoms=5, max_reactions=400),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",))
    result = analyze(case, catalog)
    output = tmp_path / "silane"
    export.write(output, result)
    saved = export.read(output, verify_views=True)
    states = {state["id"]: state for state in saved["states"]}
    target_by_energy = {
        pair["collision_energy_eV"]: pair["target_state"]
        for pair in saved["input"]["conditions"]["collision_pairs"]
    }
    silane = target_by_energy[5]

    def is_silyl_dissociation(row):
        inputs = {term["species"] for term in row["reactants"]}
        products = [states[term["species"]] for term in row["products"] if term["species"] != "e"]
        return (
            row["process"] == "dissociation"
            and inputs == {"e", silane}
            and len(products) == 2
            and {state["id"].split("@", 1)[0] for state in products} == {"H", "SiH3"}
            and all(state["state"]["kind"] == "ground" for state in products)
        )

    (dissociation,) = [row for row in saved["reactions"] if is_silyl_dissociation(row)]
    quantities = baseline_quantity_index(saved["quantity_results"], saved["input"]["conditions"])
    difference = quantities[dissociation["id"]]["state_energy_difference_eV"]
    assert difference["value"] == pytest.approx(3.91794, abs=1e-5)
    assert dissociation["assessments"]["energy"]["verdict"] == "unknown"
    # The stated formation enthalpies fix the 0 K origin difference, while
    # molecular v/J populations of the actual collision remain unspecified.
    assert any(
        row["target"] == dissociation["id"]
        and row["request"].get("definition") == TOTAL_INTERNAL_STATE_DIFFERENCE
        and row["status"] != "available"
        for row in saved["quantity_results"].values()
    )
    transformation = dissociation["transformation"]
    assert any(
        witness["kind"] == "graph_edit"
        for witness in transformation.get("alternatives", (transformation,))
    )
    hydrogen = target_by_energy[20]
    assert hydrogen in {term["species"] for term in dissociation["products"]}

    source_id = "e_H_ionization_IAEA_APID4"
    (ionization,) = [
        row
        for row in saved["reactions"]
        if any(record["id"] == source_id for record in row["evidence"]["records"])
    ]
    assert {term["species"] for term in ionization["reactants"]} == {"e", hydrogen}
    assert saved["pathways"]["candidate"]["reaction_layers"][ionization["id"]] == 2
    assert ionization["assessments"]["reaction_evidence"]["verdict"] == "pass"
    (record,) = [
        record for record in ionization["evidence"]["records"] if record["id"] == source_id
    ]
    raw = next(record for record in catalog.reaction_records if record.id == source_id)
    assert record["datasets"][0]["reaction_target"] == reaction_record_candidate(raw).id


def test_competing_isomers_leave_the_nominal_feed_unassigned():
    nominal = candidate_state({"C": 2, "H": 6, "O": 1}, 0)
    smiles = ("CCO", "COC", "[13CH3]CO")
    explicit = tuple(
        candidate_state(nominal.composition, 0, structure=f"smiles:{graph}") for graph in smiles
    )
    try:
        structure_key(explicit[0])
    except StructureUnavailable as error:
        pytest.skip(str(error))
    records = tuple(
        StateRecord(
            graph,
            nominal,
            existence="confirmed",
            existence_source="isomer-resolved measurement",
            tier="reviewed",
            review_scope=("state_existence",),
            origin="registry",
            molecular_identity=MolecularIdentity(
                graph, SourceRef(citation=f"isomer {graph}", url="https://example.org/isomers")
            ),
        )
        for graph in smiles[:2]
    )
    case = Case(
        "ambiguous nominal name",
        ("C2H6O",),
        supplies=tuple(state.id for state in explicit),
        screening=Screening(layers=(), processes=()),
    )
    expected = sorted([nominal.id, *(physical_state_id(state.id) for state in explicit)])
    for offered in (records, records[::-1]):
        analysis = analyze(case, EvidenceCatalog(state_records=offered))
        assert analysis.metadata["supply_state_ids"] == expected


@pytest.mark.parametrize("bind_ions", [False, True])
def test_named_charge_endpoint_data_survives_registry_alias_binding(tmp_path, bind_ions):
    try:
        structure_key(candidate_state({"Si": 1, "H": 2}, 0, structure="smiles:[SiH2]"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    # Coudert et al. report the adiabatic X → X+ ionization energy, and the
    # reviewed electron affinity independently names the ground anion.
    labelled_anion = candidate_state({"Si": 1, "H": 2}, -1, structure="smiles:[29SiH2-]")
    case = Case(
        "silylene charge endpoints",
        ("SiH2",),
        supplies=("e", "SiH2-", labelled_anion.id),
        conditions=Conditions(collision_pairs=(CollisionPair("e", "SiH2", 10, "com"),)),
        screening=Screening(layers=("state", "energy"), processes=("electron:ionization",)),
        limits=Limits(max_depth=1, max_atoms=3),
    )
    catalog = EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",))
    if bind_ions:
        source = SourceRef(citation="Test structure declaration", url="https://example.org/ions")
        graphs = {"SiH2+@ground": "[SiH2+]", "SiH2-@ground": "[SiH2-]"}
        catalog = EvidenceCatalog(
            reaction_records=catalog.reaction_records,
            state_definitions=catalog.state_definitions,
            materials=catalog.materials,
            overlay_datasets=catalog.overlay_datasets,
            input_files=catalog.input_files,
            state_records=tuple(
                replace(record, molecular_identity=MolecularIdentity(graph, source))
                if (graph := graphs.get(record.candidate.id)) is not None
                else record
                for record in catalog.state_records
            ),
        )
    export.write(tmp_path, analyze(case, catalog))
    saved = export.read(tmp_path, verify_views=True)
    aliases = saved["metadata"]["verified_state_aliases"]
    neutral = aliases["SiH2@ground"]
    ions = ("SiH2+@ground", "SiH2-@ground")
    assert all((ion in aliases) is bind_ions for ion in ions)
    cation, anion = (aliases.get(ion, ion) for ion in ions)
    states = {row["id"]: row for row in saved["states"]}
    assert states[anion]["assessments"]["electron_binding"]["verdict"] == "pass"
    isotope = states[physical_state_id(labelled_anion.id)]
    assert isotope["assessments"]["electron_binding"]["verdict"] == "unknown"
    (ionization,) = [
        row
        for row in saved["reactions"]
        if row["process"] == "ionization"
        and {term["species"] for term in row["reactants"]} == {"e", neutral}
        and {term["species"] for term in row["products"]} == {"e", cation}
    ]
    quantities = baseline_quantity_index(saved["quantity_results"], saved["input"]["conditions"])
    energy = quantities[ionization["id"]]["state_energy_difference_eV"]
    assert energy["value"] == pytest.approx(9.16)
    assert_reference_energy_does_not_fix_term_populations(saved, ionization)
    assert any(term.get("related_state") == cation for term in energy["inputs"])
    assert any(
        record["properties"].get("ionization_energy_eV", {}).get("related_state") == "SiH2+@ground"
        for record in states[neutral]["evidence"]["records"]
    )


def write(path: Path, document: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yamlio.dump(document), encoding="utf-8")
    return path


def mapped(identity, formula, alias, *, structure=None):
    entry = {"id": formula, "query": alias}
    if structure is not None:
        entry["structure"] = structure
    request = targets.requests([entry])[0][0]
    raw = {
        "species": alias,
        "property": "mass_amu",
        "value": 46.07,
        "unit": "amu",
        "source": {"provider": "independent_lab", "record_id": "mass-measurement"},
    }
    original = deepcopy(raw)
    result = targets.records_for(request, [raw], identity=identity)[0]
    assert raw == original
    assert result["source_declaration"]["acquisition"]["request"]["query"] == alias
    return result


@pytest.mark.parametrize("reverse", [False, True])
def test_requested_names_resolve_to_one_independent_source_structure(tmp_path, reverse):
    offered = [
        mapped(ETHANOL, "C2H6O", "ethanol", structure="ethanol"),
        mapped(ETHANOL, "C2H6O", "ethyl alcohol", structure="ethyl alcohol"),
        mapped(ETHANOL, "C2H6O", "64-17-5", structure="CAS=64-17-5"),
    ]
    if reverse:
        offered.reverse()
    assert {record["structure"] for record in offered} == {ETHANOL["inChI"]}
    paths = tuple(
        write(
            tmp_path / f"snapshot-{i}.yaml",
            {"snapshot_version": 3, "kind": "scientific_records", "records": [record]},
        )
        for i, record in enumerate(offered)
    )
    catalog = EvidenceCatalog.load_paths(paths)
    assert len({record.record_id for record in catalog.state_records}) == 1
    assert len({record.candidate.key for record in catalog.state_records}) == 1
    assert all(
        scientific_state_content(record) == scientific_state_content(catalog.state_records[0])
        for record in catalog.state_records
    )
    assert len(catalog.state_records) == len(offered)
    assert (
        catalog.state_records[0].source_declaration != catalog.state_records[1].source_declaration
    )
    root = tmp_path / "registry"
    write(
        root / "species" / "ethanol.yaml",
        {
            "id": "ethanol",
            "composition": {"C": 2, "H": 6, "O": 1},
            "phase": "gas",
            "structure": ETHANOL["inChI"],
        },
    )
    for i, record in enumerate(catalog.state_records):
        overlay = write(
            tmp_path / f"overlay-{i}.yaml",
            {"state_records": {record.candidate.id: [state_record_payload(record)]}},
        )
        assert adopt.adopt(overlay, root).written
        assert not adopt.adopt(overlay, root).written
    saved = EvidenceCatalog.load_paths((root,))
    retained = [
        record
        for record in saved.state_records
        if record.provenance.record_id == "mass-measurement"
    ]
    assert len(retained) == len(offered)


def test_lookup_aliases_round_trip_through_ingest_and_adopt_without_scientific_conflict(tmp_path):
    identity = {"molecularFormula": "O2", "name": "oxygen", "other_names": ["molecular oxygen"]}
    offered = [mapped(identity, "O2", alias) for alias in ("oxygen", "molecular oxygen")]
    bundle, overlay = tmp_path / "result", tmp_path / "matching" / "overlay.yaml"
    case = Case(
        "oxygen", ("O2",), limits=Limits(max_depth=1, max_atoms=2, max_species=20, max_reactions=30)
    )
    export.write(bundle, analyze(case, EvidenceCatalog()))
    for i, record in enumerate(offered):
        source = write(
            tmp_path / f"snapshot-{i}.yaml",
            {"snapshot_version": 3, "kind": "scientific_records", "records": [record]},
        )
        assert ingest.ingest(source, bundle, overlay.parent).accepted == 1
    catalog = EvidenceCatalog.load_paths((overlay,))
    assert len(catalog.state_records) == 2
    assert len({record.record_id for record in catalog.state_records}) == 1
    assert scientific_state_content(catalog.state_records[0]) == scientific_state_content(
        catalog.state_records[1]
    )
    root = tmp_path / "registry"
    write(root / "species" / "O2.yaml", {"id": "O2", "composition": {"O": 2}, "phase": "gas"})
    assert adopt.adopt(overlay, root).written
    assert not adopt.adopt(overlay, root).written


def test_source_specific_property_remains_related_to_an_unidentified_formula(tmp_path):
    entry = targets.requests(["C2H6O"])[0][0]
    record = targets.records_for(
        entry,
        [
            {
                "property": "enthalpy_formation_eV",
                "value": -2.43,
                "unit": "eV",
                "status": "reviewed",
                "review_scope": ["enthalpy_formation_eV"],
                "formation_reference": {
                    "temperature_K": 298.15,
                    "basis": "standard_elements",
                    "standard_pressure_Pa": 1e5,
                },
                "source": {"provider": "independent_lab", "record_id": "enthalpy-measurement"},
            }
        ],
        identity=ETHANOL,
    )[0]
    path = write(
        tmp_path / "snapshot.yaml",
        {"snapshot_version": 3, "kind": "scientific_records", "records": [record]},
    )
    catalog = EvidenceCatalog.load_paths((path,))
    source = snapshot_state(record, {})
    assert source is not None
    assert source.properties["enthalpy_formation_eV"].reviewed_for("enthalpy_formation_eV")
    # Identity/source matching uses the supplied target; exhaustive fragment growth is unrelated.
    case = Case(
        "unidentified connectivity",
        ("C2H6O",),
        limits=Limits(max_depth=1, max_atoms=9, max_species=20, max_reactions=30),
    )
    result = analyze(case, catalog)
    state = next(
        state
        for state in result.candidates.states.values()
        if state.composition == {"C": 2, "H": 6, "O": 1}
        and state.charge == 0
        and state.state.kind == "ground"
    )
    assert result.evaluation.state_evidence[state.id].match == "compatible"
    assessment = result.evaluation.state_assessments[state.id]["thermochemistry"]
    assert assessment.verdict == "unknown"
    assert any(work.responsibility == "identity" for work in assessment.requirements)
    bundle, overlay = tmp_path / "result", tmp_path / "matching" / "overlay.yaml"
    export.write(bundle, result)
    report = ingest.ingest(path, bundle, overlay.parent)
    assert report.accepted == 0
    assert report.review[0]["reason"] == "no match"


def test_verified_smiles_aliases_bind_reaction_and_state_evidence(tmp_path, monkeypatch):
    pytest.importorskip("rdkit.Chem")
    declaration = "e + N2@ground;structure=smiles:[N]#[N] -> e + 2 N"
    snapshot = write(
        tmp_path / "source.yaml",
        {
            "snapshot_version": 3,
            "kind": "scientific_records",
            "records": [
                {
                    "species": "N2@ground;structure=smiles%3A%5BN%5D%23%5BN%5D",
                    "phase": "gas",
                    "property": "mass_amu",
                    "value": 28,
                    "unit": "amu",
                    "status": "reviewed",
                    "review_scope": ["mass_amu"],
                },
                {
                    "reaction": declaration,
                    "type": "dissociation",
                    "candidate_scope": "nominate",
                    "status": "reviewed",
                    "kind": "rate_coefficient",
                    "form": "constant",
                    "parameters": {"value": 1e-14},
                    "unit": "m3/s",
                    "reaction_order": 2,
                    "independent_variable": "electron_temperature",
                    "validity": {
                        "quantity": "electron_temperature",
                        "unit": "eV",
                        "minimum": 1,
                        "maximum": 5,
                    },
                    "review_scope": ["channel_assertion", "rate_coefficient"],
                    "energy_properties": {
                        "delta_e_eV": {
                            "value": 10,
                            "unit": "eV",
                            "definition": "products_minus_reactants",
                            "tier": "reviewed",
                            "status": "reviewed",
                            "review_scope": ["delta_e_eV"],
                        }
                    },
                },
            ],
        },
    )
    case = Case(
        "explicit nitrogen",
        ("N2",),
        supplies=("e",),
        structures={"N2": "N#N"},
        conditions=Conditions(
            collision_energy_eV=12, collision_energy_frame="com", electron_temperature_eV=3
        ),
        limits=Limits(max_depth=1, max_atoms=2),
        screening=Screening(
            layers=("state", "thermochemistry", "energy", "rate_coefficient", "reaction_evidence")
        ),
    )
    output = tmp_path / "result"
    export.write(output, analyze(case, EvidenceCatalog.load_paths((snapshot,))))
    saved = export.read(output, verify_views=True)
    # Electronic and vibrational levels share the nuclear graph; the source
    # mass belongs to the declared ground state, not the first graph match.
    ground_id = physical_state_id(candidate_state({"N": 2}, 0, structure="smiles:N#N").id)
    state = next(state for state in saved["states"] if state["id"] == ground_id)
    channel = next(
        channel
        for channel in saved["reactions"]
        if channel["process"] == "dissociation" and channel["evidence"].get("structure_aliases")
    )
    assert state["evidence"]["match"] == "exact"
    assert any(
        record["candidate"]["structure"] == "smiles:[N]#[N]"
        and record["properties"].get("mass_amu", {}).get("value") == 28
        for record in state["evidence"]["records"]
    )
    assert channel["assessments"]["reaction_evidence"]["verdict"] == "pass"
    assert_reference_energy_does_not_fix_term_populations(saved, channel)
    quantities = baseline_quantity_index(saved["quantity_results"], saved["input"]["conditions"])
    assert quantities[channel["id"]]["state_energy_difference_eV"]["value"] == 10
    assert channel["evidence"]["records"][0]["source_declaration"]["reaction"] == declaration
    assert channel["origin"] == "attested_only"
    rate = quantities[channel["id"]]["rate_coefficient"]
    assert rate["status"] == "available"
    assert rate["value"] == 1e-14

    overlay = tmp_path / "matching" / "overlay.yaml"
    assert ingest.ingest(snapshot, output, overlay.parent).accepted == 2
    roundtrip = export.document(analyze(case, EvidenceCatalog.load_paths((overlay,))))
    matched = next(item for item in roundtrip["reactions"] if item["id"] == channel["id"])
    assert matched["assessments"]["reaction_evidence"]["verdict"] == "pass"
    assert_reference_energy_does_not_fix_term_populations(roundtrip, matched)
    assert matched["evidence"]["records"][0]["source_declaration"]["reaction"] == declaration
    assert matched["evidence"]["overlay_datasets"][0]["reaction_target"] == channel["id"]
    assert (
        matched["evidence"]["overlay_datasets"][0]["source_declaration"]["reaction"] == declaration
    )
    combined = tmp_path / "combined"
    export.write(combined, analyze(case, EvidenceCatalog.load_paths((snapshot, overlay))))
    result = export.read(combined, verify_views=True)
    merged = next(item for item in result["reactions"] if item["id"] == channel["id"])
    assert merged["assessments"]["reaction_evidence"]["verdict"] == "pass"
    assert_reference_energy_does_not_fix_term_populations(result, merged)
    quantities = baseline_quantity_index(result["quantity_results"], result["input"]["conditions"])
    assert {
        key: quantities[merged["id"]]["rate_coefficient"][key]
        for key in ("status", "value", "unit")
    } == {key: rate[key] for key in ("status", "value", "unit")}
    assert len(merged["evidence"]["records"]) == 2

    def unavailable():
        raise StructureUnavailable("test environment lacks RDKit")

    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert export.read(output, verify_views=True) == saved


def test_structure_comparison_keeps_isotopes_isomers_and_levels_distinct():
    pytest.importorskip("rdkit.Chem")
    nitrogen = candidate_state({"N": 2}, 0, structure="smiles:N#N")
    isotope = candidate_state({"N": 2}, 0, structure="smiles:[15N]#[15N]")
    excited = candidate_state({"N": 2}, 0, kind="electronic", structure="smiles:[N]#[N]")
    ethanol = candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="smiles:CCO")
    ether = candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="smiles:COC")
    assert len({physical_state_key(item) for item in (nitrogen, isotope, excited)}) == 3
    assert physical_state_key(ethanol) != physical_state_key(ether)


def test_input_graph_aliases_share_supply_and_conditions_without_inventing_products(tmp_path):
    first, alternate, ether = (
        candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure=f"smiles:{smiles}")
        for smiles in ("CCO", "OCC", "COC")
    )
    try:
        structure_key(first)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    ethanol, alias, isomer = physical_state_id(first.id), alternate.id, ether.id
    case = Case(
        "verified supply aliases",
        ("He",),
        supplies=("e", alias, isomer, first.id),
        conditions=Conditions(collision_pairs=(CollisionPair("e", alias, 3, "com"),)),
        reactions=(RequestedReaction(f"e + {alias} -> e + C2H6O", "elastic"),),
        limits=Limits(max_depth=1, max_atoms=9, max_reactions=40),
    )
    output = tmp_path / "result"
    export.write(output, analyze(case, EvidenceCatalog()))
    saved = export.read(output, verify_views=True)
    assert saved["metadata"]["supply_state_ids"] == sorted(
        {"He@ground", "e", ethanol, physical_state_id(isomer)}
    )
    # Two spellings of ethanol consume one place, while the ether is independent.
    # Those identities are only available after resolving the graphs.
    bounded = replace(case, limits=replace(case.limits, max_species=4))
    assert (
        analyze(bounded, EvidenceCatalog()).metadata["supply_state_ids"]
        == saved["metadata"]["supply_state_ids"]
    )
    too_small = replace(case, limits=replace(case.limits, max_species=3))
    with pytest.raises(ValueError, match="max_species.*at least 4"):
        analyze(too_small, EvidenceCatalog())
    assert alias in saved["input"]["supplies"]
    assert saved["metadata"]["input_structure_bindings"][alias] == {
        "smiles": "OCC",
        "state": ethanol,
    }
    assert saved["input"]["conditions"]["collision_pairs"][0]["target_state"] == ethanol
    requested = next(row for row in saved["reactions"] if row["origin"] == "requested")
    assert {term["species"] for term in requested["products"]} == {
        candidate_state(first.composition, 0).id,
        "e",
    }
    assert requested["assessments"]["consistency"]["verdict"] == "fail"


@pytest.mark.parametrize("verify_graph", [False, True], ids=["binding", "rdkit"])
def test_registry_molecular_identity_is_local_and_preserves_dissociation_source(
    tmp_path, monkeypatch, verify_graph
):
    if verify_graph:
        try:
            from reactgen.structure import structure_key

            structure_key(candidate_state({"O": 2}, 0, structure="smiles:O=O"))
        except StructureUnavailable as error:
            pytest.skip(str(error))
    else:
        # This branch exercises the actual evidence and archive layers when
        # optional graph verification is unavailable on the test host.
        monkeypatch.setattr(
            "reactgen.structure._canonical_smiles_structure",
            lambda _composition, _charge, structure: structure,
        )
    declaration = "e + O2 -> e + 2 O"
    external = write(
        tmp_path / "external.yaml",
        {
            "snapshot_version": 3,
            "kind": "scientific_records",
            "records": [
                {
                    "id": "independent-formula-state",
                    "species": "O2",
                    "phase": "gas",
                    "property": "mass_amu",
                    "value": 35,
                    "unit": "amu",
                    "status": "reviewed",
                },
                {
                    "id": "independent-formula-channel",
                    "reaction": declaration,
                    "type": "dissociation",
                    "status": "reviewed",
                },
            ],
        },
    )
    registry = Path(__file__).resolve().parents[1] / "registry"
    catalog = EvidenceCatalog.load_paths((registry, external))
    case = Case(
        "molecular oxygen",
        ("O2",),
        supplies=("e",),
        structures={"O2": "O=O"},
        conditions=Conditions(collision_energy_eV=6, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    output = tmp_path / "result"
    export.write(output, analyze(case, catalog))
    saved = export.read(output, verify_views=True)
    oxygen = next(
        item
        for item in saved["states"]
        if item["structure"] == "smiles:O=O" and item["state"]["kind"] == "ground"
    )
    assert oxygen["evidence"]["match"] == "exact"
    state_records = oxygen["evidence"]["records"]
    assert {record["candidate"]["id"] for record in state_records} == {"O2@ground"}
    assert {record["molecular_identity"]["source"]["record_id"] for record in state_records} == {
        "C7782447",
        "O2",
    }
    assert any(
        item["properties"].get("mass_amu", {}).get("value") == 35
        for item in oxygen["evidence"]["related_records"]
    )
    channel = next(
        item
        for item in saved["reactions"]
        if any(record["id"] == "e_O2_dissociation_O_O" for record in item["evidence"]["records"])
        and any(term["species"] == oxygen["id"] for term in item["reactants"])
    )
    (channel_record,) = channel["evidence"]["records"]
    assert channel_record["equation_key"][2] == [["O2@ground", 1.0], ["e", 1.0]]
    assert channel_record["molecular_identities"]["O2@ground"]["smiles"] == "O=O"
    assert_reference_energy_does_not_fix_term_populations(saved, channel)
    quantities = baseline_quantity_index(saved["quantity_results"], saved["input"]["conditions"])
    difference = quantities[channel["id"]]["state_energy_difference_eV"]
    assert difference["value"] == pytest.approx(5.1167, abs=2e-4)
    assert any(term.get("record_id") == channel_record["id"] for term in difference["inputs"])
    raw_record = next(
        record for record in catalog.reaction_records if record.id == channel_record["id"]
    )
    assert channel_record["source_declaration"] == raw_record.source_declaration

    fluorine = catalog.state(candidate_state({"F": 2}, 0, structure="smiles:FF"))
    assert fluorine.match == "exact"
    assert fluorine.records[0].candidate.id == "F2@ground"
    assert fluorine.records[0].molecular_identity.source.record_id == "C7782414"
    formation = next(record for record in fluorine.records if record.provenance.provider == "ATcT")
    assert formation.record_id == "ATcT_1.228:7782-41-4*0"
    assert formation.molecular_identity.source.record_id == "7782-41-4*0"
    assert formation.thermo is None

    isotope = candidate_state({"O": 2}, 0, structure="smiles:[18O]=[18O]")
    assert catalog.state(isotope).match != "exact"
    assert all(record.molecular_identity is None for record in catalog.state(isotope).records)
    modified = deepcopy(saved)
    bound = next(item for item in modified["reactions"] if item["id"] == channel["id"])
    bound["evidence"]["records"][0].pop("molecular_identities")
    with pytest.raises(ValueError, match="reaction record contradicts its physical target"):
        validate_result(modified)

    def unavailable(*_args):
        raise StructureUnavailable("test environment lacks RDKit")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert catalog.state(candidate_state({"O": 2}, 0, structure="smiles:O=O")).match != "exact"
    assert export.read(output, verify_views=True) == saved


def test_complete_smiles_does_not_drop_an_explicit_diatomic_isotope_without_inchi():
    identity = {"molecularFormula": "O2", "smiles": "[18O][18O]"}
    record = mapped(identity, "O2", "oxygen-18", structure="SMILES=[18O][18O]")
    assert record["structure"] == "SMILES=[18O][18O]"
    assert record["species"] != targets.requests(["O2"])[0][0].target.id


def _molecular_comparison_result(*, identify=True, isotope_supply=False):
    nominal = parse_state_id("C2H6O")
    try:
        structure_key(replace(nominal, structure="smiles:CCO"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    requested = RequestedReaction("e + C2H6O -> e + CH4 + CO + H2", "dissociation")
    candidate = requested.candidate
    states = tuple(
        {
            term.species: parse_state_id(term.species)
            for term in (*candidate.reactants, *candidate.products)
        }.values()
    )
    source = SourceRef(
        citation="synthetic graph-scoped endpoint fixture", url="https://example.invalid/source"
    )
    records = tuple(
        ReactionRecord(
            name,
            candidate.equation_key,
            candidate.family,
            candidate.process,
            states,
            origin="registry",
            channel_scope="energy_relation",
            candidate_scope="reference_only",
            molecular_identities={nominal.id: MolecularIdentity(smiles, source)},
            energy_properties={
                "delta_e_eV": Property(
                    value,
                    "eV",
                    tier="reviewed",
                    definition="products_minus_reactants",
                    review_scope=("delta_e_eV",),
                )
            },
        )
        for name, smiles, value in (
            ("ethanol-first", "CCO", 5),
            ("ethanol-comparison", "OCC", 6),
            ("dimethyl-ether", "COC", 99),
        )
    )
    case = Case(
        "saved record-specific molecular comparisons",
        ("C2H6O",),
        supplies=("e", "H6C2O@ground;structure=smiles%3A%5B13CH3%5DCO")
        if isotope_supply
        else ("e",),
        structures={"C2H6O": "CCO"} if identify else {},
        reactions=(requested,),
        conditions=Conditions(collision_energy_eV=7, collision_energy_frame="com"),
        screening=Screening(families=("electron",), processes=("dissociation",), layers=()),
        limits=Limits(max_depth=1, max_atoms=9, max_species=20, max_reactions=10),
    )
    analysis = analyze(case, EvidenceCatalog(reaction_records=records))
    reaction = next(
        row for row in analysis.candidates.reactions.values() if row.origin == "requested"
    )
    outcome = analysis.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()
    assert outcome["status"] == "unavailable"
    assert {offer["value"] for offer in outcome["alternatives"]} == ({5, 6} if identify else set())
    return analysis, records


def test_saved_reaction_bindings_keep_alternative_smiles_and_exclude_another_isomer(
    tmp_path, monkeypatch
):
    analysis, records = _molecular_comparison_result()
    saved = export.write(tmp_path, analysis)
    bindings = saved["metadata"]["molecular_source_bindings"]
    runtime_bindings = analysis.evaluation.reaction_context.source_bindings
    bound = []
    for record in records:
        identity = next(iter(record.molecular_identities.values()))
        nominal = next(name for name in record.molecular_identities)
        declared = parse_state_id(nominal + ";structure=smiles:" + identity.smiles).id
        ref = calculation_record_reference(record)
        decision = runtime_bindings[ref]
        assert set(decision) == {declared}
        if record.id == "dimethyl-ether":
            assert decision[declared] == {"status": "unbound"}
            # The unrelated isomer never entered the archived comparison set.
            assert ref not in bindings
        else:
            assert decision[declared]["status"] == "bound"
            assert bindings[ref] == decision
            bound.append(decision[declared]["target"])
    assert bound[0] == bound[1]
    first_ref = calculation_record_reference(records[0])
    source_id = next(iter(bindings[first_ref]))
    with pytest.raises(TypeError):
        runtime_bindings[first_ref][source_id] = None
    with pytest.raises(TypeError):
        runtime_bindings[first_ref][source_id]["target"] = "changed"
    projection = deepcopy(saved)
    projection["metadata"]["molecular_source_bindings"][first_ref][source_id] = None
    assert export.document(analysis) == saved

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert export.read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize("damage", ["record", "identity", "different_record", "different_target"])
def test_saved_reaction_binding_cannot_omit_comparisons_or_borrow_an_isomer_proof(
    tmp_path, monkeypatch, damage
):
    analysis, records = _molecular_comparison_result()
    saved = export.write(tmp_path, analysis)
    bindings = saved["metadata"]["molecular_source_bindings"]
    comparison = calculation_record_reference(records[1])
    if damage == "record":
        del bindings[comparison]
    elif damage == "identity":
        bindings[comparison].clear()
    elif damage == "different_record":
        isomer = next(
            iter(
                analysis.evaluation.reaction_context.source_bindings[
                    calculation_record_reference(records[2])
                ]
            )
        )
        bindings[comparison] = {isomer: next(iter(bindings[comparison].values()))}
    else:
        source = next(iter(bindings[comparison]))
        bindings[comparison][source] = {
            "status": "bound",
            "target": parse_state_id("H6C2O@ground;structure=smiles%3ACOC").id,
        }

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    with pytest.raises(ValueError, match="molecular source binding"):
        validate_result(saved)


def test_saved_reaction_binding_rechecks_negative_decisions_with_graph_support(tmp_path):
    analysis, records = _molecular_comparison_result()
    saved = export.write(tmp_path, analysis)
    decision = saved["metadata"]["molecular_source_bindings"][
        calculation_record_reference(records[1])
    ]
    decision[next(iter(decision))] = {"status": "unbound"}
    with pytest.raises(ValueError, match="molecular source binding omits an applicable"):
        validate_result(saved)


def test_saved_reaction_bindings_keep_explicit_unmatched_source_decisions(tmp_path, monkeypatch):
    analysis, records = _molecular_comparison_result(identify=False)
    saved = export.write(tmp_path, analysis)
    bindings = saved["metadata"]["molecular_source_bindings"]
    assert set(bindings) == {calculation_record_reference(record) for record in records}
    assert all(list(decision.values()) == [{"status": "unbound"}] for decision in bindings.values())

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert export.read(tmp_path, verify_views=True) == saved


def test_saved_reaction_binding_preserves_explicit_nuclides_without_graph_support(
    tmp_path, monkeypatch
):
    analysis, records = _molecular_comparison_result(isotope_supply=True)
    saved = export.write(tmp_path, analysis)
    isotope = next(row["id"] for row in saved["states"] if "13C" in (row["structure"] or ""))
    decision = saved["metadata"]["molecular_source_bindings"][
        calculation_record_reference(records[1])
    ]
    decision[next(iter(decision))] = {"status": "bound", "target": isotope}

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    with pytest.raises(ValueError, match="molecular source binding contradicts its physical"):
        validate_result(saved)


def _state_molecular_result(identity_kind, *, compare=False, foreign=False):
    nominal = parse_state_id("C2H6O")
    try:
        structure_key(replace(nominal, structure="smiles:CCO"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    source = SourceRef(
        citation="synthetic isomer-resolved formation fixture", url="https://example.invalid/source"
    )
    offered = [("ethanol", "OCC", -2.4), ("dimethyl-ether", "COC", -1.9)]
    if compare:
        offered.append(("ethanol-comparison", "CCO", -2.2))
    records = []
    for name, smiles, value in offered:
        candidate = (
            nominal
            if identity_kind == "registry"
            else parse_state_id(nominal.id + ";structure=smiles:" + smiles)
        )
        records.append(
            StateRecord(
                candidate.id,
                candidate,
                record_id=name,
                origin="registry" if identity_kind == "registry" else "snapshot",
                candidate_scope="reference_only",
                molecular_identity=MolecularIdentity(smiles, source)
                if identity_kind == "registry"
                else None,
                properties={
                    "enthalpy_formation_eV": Property(
                        value,
                        "eV",
                        tier="reviewed",
                        method="evaluated",
                        review_scope=("enthalpy_formation_eV",),
                        formation_reference=FormationReference(0, "standard_elements", 100000),
                    )
                },
            )
        )
    case = Case(
        "saved molecular state source scope",
        ("Ar",) if foreign else ("C2H6O",),
        structures={} if foreign else {"C2H6O": "CCO"},
        screening=Screening(families=(), layers=()),
        limits=Limits(max_atoms=9, max_depth=1),
    )
    analysis = analyze(case, EvidenceCatalog(state_records=tuple(records)))
    target = (
        parse_state_id(nominal.id + ";structure=smiles:CCO").id
        if foreign
        else analysis.metadata["supply_state_ids"][0]
    )
    outcome = analysis.query(
        DataRequest(
            target,
            "enthalpy_formation_eV",
            reference={
                "temperature_K": 0,
                "basis": "standard_elements",
                "standard_pressure_Pa": 100000,
            },
        )
    ).document()
    assert outcome["status"] == ("conflict" if compare else "available")
    if not compare:
        assert outcome["value"] == -2.4
    return analysis, records


@pytest.mark.parametrize("identity_kind", ["registry", "explicit"])
@pytest.mark.parametrize("compare", [False, True])
def test_saved_molecular_state_bindings_preserve_isomer_scope_and_comparison_without_graph_engine(
    tmp_path, monkeypatch, identity_kind, compare
):
    analysis, records = _state_molecular_result(identity_kind, compare=compare)
    saved = export.write(tmp_path, analysis)
    bindings = saved["metadata"]["molecular_source_bindings"]
    for record in records:
        decision = bindings[calculation_record_reference(record)]
        assert len(decision) == 1
        assert (next(iter(decision.values()))["status"] == "unbound") == (
            record.record_id == "dimethyl-ether"
        )

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert export.read(tmp_path, verify_views=True) == saved


@pytest.mark.parametrize("identity_kind", ["registry", "explicit"])
def test_saved_molecular_state_binding_cannot_drop_a_comparison_source(
    tmp_path, monkeypatch, identity_kind
):
    analysis, records = _state_molecular_result(identity_kind, compare=True)
    saved = export.write(tmp_path, analysis)
    bindings = saved["metadata"]["molecular_source_bindings"]
    del bindings[calculation_record_reference(records[-1])]

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    with pytest.raises(ValueError, match="molecular (source bindings|state identity)"):
        validate_result(saved)


@pytest.mark.parametrize("identity_kind", ["registry", "explicit"])
def test_saved_molecular_state_binding_covers_foreign_quantity_without_adding_candidates(
    tmp_path, monkeypatch, identity_kind
):
    analysis, records = _state_molecular_result(identity_kind, foreign=True)
    saved = export.write(tmp_path, analysis)
    assert all(row["composition"] != {"C": 2, "H": 6, "O": 1} for row in saved["states"])
    bindings = saved["metadata"]["molecular_source_bindings"]
    assert (
        next(iter(bindings[calculation_record_reference(records[0])].values()))["status"] == "bound"
    )

    def unavailable(*_args):
        raise StructureUnavailable("saved replay without a graph engine")

    monkeypatch.setattr("reactgen.registry.structure_key", unavailable)
    monkeypatch.setattr("reactgen.structure._chem", unavailable)
    assert export.read(tmp_path, verify_views=True) == saved


def _without_optional_graph(script, *arguments):
    # A fresh interpreter starts without RDKit; no warmed graph/alias cache can
    # make this behave like a graph-enabled producer or reader.
    bootstrap = """
import sys
class MissingOptionalGraph:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.', 1)[0] in {'rdkit', 'psi4'}:
            raise ModuleNotFoundError(fullname, name=fullname)
        return None
sys.meta_path.insert(0, MissingOptionalGraph())
"""
    result = subprocess.run(  # noqa: S603 - fixed interpreter and test-owned scripts/paths
        [sys.executable, "-c", bootstrap + script, *map(str, arguments)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads(result.stdout)


def test_oxygen_reference_and_incomplete_collision_interval_survive_cold_reader(tmp_path):
    try:
        structure_key(candidate_state({"O": 2}, 0, structure="smiles:O=O"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    catalog = EvidenceCatalog.load_paths((Path(__file__).resolve().parents[1] / "registry",))
    case = Case(
        "cold oxygen charge-reference replay",
        ("O2",),
        supplies=("e",),
        structures={"O2": "O=O"},
        conditions=Conditions(collision_energy_eV=6, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    saved = export.write(tmp_path, analyze(case, catalog))
    dissociation = {row["id"] for row in saved["reactions"] if row["process"] == "dissociation"}
    assert any(
        result["target"] in dissociation
        and result["quantity"] == "state_energy_difference_eV"
        and result["request"].get("definition") != TOTAL_INTERNAL_STATE_DIFFERENCE
        and result["status"] == "available"
        for result in saved["quantity_results"].values()
    )
    assert any(
        result["target"] in dissociation
        and result["quantity"] == "state_energy_difference_eV"
        and result["request"].get("definition") == TOTAL_INTERNAL_STATE_DIFFERENCE
        and result["status"] != "available"
        for result in saved["quantity_results"].values()
    )
    before = (tmp_path / "result.yaml").read_bytes()
    report = _without_optional_graph(
        """
import json
from pathlib import Path
from reactgen import export
saved = export.read(Path(sys.argv[1]), verify_views=True)
print(json.dumps({'quantities': len(saved['quantity_results'])}))
""",
        tmp_path,
    )
    assert report["quantities"] == len(saved["quantity_results"])
    assert (tmp_path / "result.yaml").read_bytes() == before


@pytest.mark.parametrize(
    ("source_smiles", "status", "binding_status"),
    [("CCO", "available", "bound"), ("OCC", "identity_unresolved", "unresolved")],
)
def test_graph_unavailability_is_retained_when_reader_gains_graph_support(
    tmp_path, source_smiles, status, binding_status
):
    try:
        structure_key(candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="smiles:CCO"))
    except StructureUnavailable as error:
        pytest.skip(str(error))
    report = _without_optional_graph(
        """
import json
from pathlib import Path
from reactgen import export
from reactgen.case import Case, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.records import FormationReference, Property, StateRecord
source = parse_state_id('C2H6O@ground;structure=smiles:' + sys.argv[2])
record = StateRecord(source.id, source, candidate_scope='reference_only', properties={
    'enthalpy_formation_eV': Property(-2.4, 'eV', tier='reviewed',
        review_scope=('enthalpy_formation_eV',),
        formation_reference=FormationReference(0, 'standard_elements', 100000))})
analysis = analyze(Case('graph unavailable producer', ('Ar',),
    screening=Screening(families=(), layers=())), EvidenceCatalog(state_records=(record,)))
quantity = analysis.query(DataRequest('C2H6O@ground;structure=smiles:CCO',
    'enthalpy_formation_eV', reference={'temperature_K': 0, 'basis': 'standard_elements',
    'standard_pressure_Pa': 100000})).document()
saved = export.write(Path(sys.argv[1]), analysis)
decision = next(iter(next(iter(saved['metadata']['molecular_source_bindings'].values())).values()))
assert export.read(Path(sys.argv[1]), verify_views=True) == saved
print(json.dumps({'status': quantity['status'], 'decision': decision,
    'requirements': quantity['requirements']}))
""",
        tmp_path,
        source_smiles,
    )
    assert report["status"] == status
    assert report["decision"]["status"] == binding_status
    if binding_status == "unresolved":
        assert report["decision"]["reason"] == "graph_unavailable"
        assert {item["responsibility"] for item in report["requirements"]} == {"external_models"}
    before = (tmp_path / "result.yaml").read_bytes()
    saved = export.read(tmp_path, verify_views=True)
    assert {
        result["status"]
        for result in saved["quantity_results"].values()
        if result["quantity"] == "enthalpy_formation_eV"
    } == {status}
    assert (tmp_path / "result.yaml").read_bytes() == before


def _explicit_charge_pair_result():
    neutral = parse_state_id("O2@ground;structure=smiles%3AO%3DO")
    anion = parse_state_id("O2-@ground;structure=smiles%3A%5BO-%5D%5BO%5D")
    try:
        structure_key(neutral)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    requested = RequestedReaction(f"e + {anion.id} -> 2 e + {neutral.id}", "detachment")
    record = StateRecord(
        neutral.id,
        neutral,
        properties={
            "electron_affinity_eV": Property(
                0.448,
                "eV",
                tier="reviewed",
                definition="adiabatic",
                related_state=anion.id,
                review_scope=("electron_affinity_eV",),
            )
        },
    )
    case = Case(
        "named charge relation across explicit Lewis graphs",
        ("O2",),
        supplies=("e", anion.id),
        structures={"O2": "O=O"},
        reactions=(requested,),
        conditions=Conditions(collision_energy_eV=1, collision_energy_frame="com"),
        screening=Screening(families=("electron",), processes=("detachment",), layers=()),
        limits=Limits(max_depth=1, max_atoms=2),
    )
    analysis = analyze(case, EvidenceCatalog(state_records=(record,)))
    reaction = next(
        row
        for row in analysis.candidates.reactions.values()
        if neutral.id in {term.species for term in row.products}
    )
    value = analysis.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()
    assert (value["status"], value["value"]) == ("available", 0.448)
    endpoint = next(term.species for term in reaction.reactants if term.species != "e")
    pair = DataRequest(neutral.id, "electron_affinity_eV", related_state=endpoint)
    return analysis, pair


def test_saved_named_charge_pair_with_explicit_graphs_survives_a_cold_reader(tmp_path):
    analysis, request = _explicit_charge_pair_result()
    saved = export.write(tmp_path, analysis)
    assert saved["metadata"]["charge_pair_correspondences"][request.key] == {
        "request": request.document(),
        "correspondence": "named",
    }
    _without_optional_graph(
        """
import json
from pathlib import Path
from reactgen import export
saved = export.read(Path(sys.argv[1]), verify_views=True)
print(json.dumps({'read': True}))
""",
        tmp_path,
    )


@pytest.mark.parametrize("damage", ["missing", "request", "classification", "unresolved"])
def test_saved_charge_pair_cannot_change_scope_or_support_an_unconfirmed_calculation(
    tmp_path, damage
):
    analysis, request = _explicit_charge_pair_result()
    saved = export.write(tmp_path, analysis)
    pairs = saved["metadata"]["charge_pair_correspondences"]
    if damage == "missing":
        del pairs[request.key]
    elif damage == "request":
        pairs[request.key]["request"]["quantity"] = "ionization_energy_eV"
    else:
        pairs[request.key]["correspondence"] = (
            "ordinary" if damage == "classification" else "unresolved"
        )
    with pytest.raises(ValueError, match="charge pair correspondence|calculated quantity"):
        validate_result(saved)
