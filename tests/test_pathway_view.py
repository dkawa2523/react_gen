"""Target-centred pathway topology and rendering."""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from io import StringIO
from pathlib import Path

import pytest

from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import candidate_state
from reactgen.cli import main
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.export import csv_views, document, write
from reactgen.figures.model import figure_model
from reactgen.figures.render import WEB, render_figures
from reactgen.pathway import (
    analyze_pathways,
    minimum_support_reactions,
    reaction_reachability,
)
from reactgen.pipeline import analyze
from reactgen.records import Property, StateRecord
from reactgen.result_validation import validate_result
from reactgen.yamlio import load


def _state(state_id: str, *, feed: bool = False) -> dict:
    return {
        "id": state_id,
        "composition": {state_id: 1},
        "charge": 0,
        "state": {"kind": "ground", "scope": "level", "label": "", "lifetime_class": "unspecified"},
        "identity_scope": "state",
        "classes": ["feed"] if feed else [],
        "depth": 99,
        "origin": "mechanical",
    }


def _reaction(
    reaction_id: str,
    reactants: tuple[str, ...],
    products: tuple[str, ...],
    *,
    depth: int,
) -> dict:
    return {
        "id": reaction_id,
        "reactants": [{"species": state_id, "n": 1.0} for state_id in reactants],
        "products": [{"species": state_id, "n": 1.0} for state_id in products],
        "family": "neutral",
        "process": "test_reaction",
        "origin": "mechanical",
        "generation_rule": "test",
        "depth": depth,
        "third_body": None,
        "surface": None,
        "assessments": {
            layer: {"verdict": "pass", "proposition": layer, "basis": [], "message": ""}
            for layer in (
                "consistency",
                "state",
                "thermochemistry",
                "reaction_evidence",
                "rate_coefficient",
            )
        },
    }


def _figure_model(seeds, reactions, *, states=None):
    subjects = set(seeds) | {
        term["species"]
        for row in reactions
        for side in ("reactants", "products")
        for term in row[side]
    }
    if states is None:
        states = [_state(s, feed=s in seeds) for s in sorted(subjects)]
    states = [{"phase": "gas", "structure": None} | s for s in states]
    saved = {
        "input": {"gases": ["Test"], "limits": {}, "conditions": {}},
        "quantity_results": {},
        "scientific_records": {},
        "states": states,
        "reactions": reactions,
        "metadata": {"supply_state_ids": seeds, "generation": {"complete": True, "unexpanded": []}},
        "pathways": analyze_pathways(states, reactions, seeds=seeds),
    }
    return figure_model(saved, "report", {})


def _routes(model, requests):
    script = """
require('./paths.js');
const {model, requests} = JSON.parse(require('node:fs').readFileSync(0, 'utf8'));
const all = Object.keys(model.rows);
const results = requests.map(({options, ids}) => queryPath(model, ids ?? all, options));
process.stdout.write(JSON.stringify(results));
"""
    executable = shutil.which("node")
    assert executable, "The graph export tests require Node.js."
    completed = subprocess.run(  # noqa: S603 -- fixed executable and script, JSON stdin
        [executable, "-e", script],
        input=json.dumps({"model": model, "requests": requests}),
        cwd=WEB,
        capture_output=True,
        encoding="utf-8",
        check=True,
    )
    return json.loads(completed.stdout)


def test_route_filters_preserve_all_minimum_branches_and_independent_support():
    paths = [
        _reaction("direct", ("A",), ("T",), depth=1),
        _reaction("first", ("A",), ("I",), depth=1),
        _reaction("parallel", ("A",), ("I",), depth=1),
        _reaction("cosupply", ("B",), ("C",), depth=1),
        _reaction("finish", ("I", "C"), ("T",), depth=2),
        _reaction("feedback", ("T",), ("C",), depth=2),
        _reaction("spectator", ("C", "I"), ("I", "Q"), depth=2),
        _reaction("inspect", ("I",), ("Z",), depth=0),
    ]
    model = _figure_model(["A", "B"], paths)
    via = {"start_state": "A", "via_state": "I", "target": "T", "terminal_reaction": "finish"}
    mixed = [r for r in paths if r["depth"] > 0 and r["id"] != "direct"]
    direct, complete, filtered, spectator, inspect, supplied, ordinary = _routes(
        model,
        [
            {"options": {"target": "T"}},
            {"options": via},
            {
                "options": via | {"seeds": ["A", "B", "T"]},
                "ids": [r["id"] for r in paths if r["id"] != "cosupply"],
            },
            {
                "options": {"start_state": "I", "target": "Q"},
                "ids": ["first", "cosupply", "spectator"],
            },
            {"options": {"target": "Z"}},
            {"options": {"target": "A", "start_state": "A"}},
            {"options": {"target": "T"}, "ids": [r["id"] for r in mixed]},
        ],
    )
    assert direct["ids"] == ["direct"]
    assert direct["depth"] == 1
    assert complete["steps"] == {"first": 1, "parallel": 1, "cosupply": 1, "finish": 2}
    assert complete["supportIds"] == ["cosupply"]
    assert filtered["status"] == "unreachable"
    assert filtered["effectiveSeeds"] == ["A", "B"]
    assert filtered["blocked"]["finish"]["missing"] == ["C"]
    assert spectator["status"] == "unreachable"
    assert inspect["status"] == "unreachable"
    assert inspect["blocked"]["inspect"]["inspectionOnly"]
    assert supplied["status"] == "supplied"
    assert supplied["depth"] == 0
    # Independent Python AND-index used by the public 'needs' command.
    states = [_state(s, feed=s in {"A", "B"}) for s in model["path"]["states"]]
    analysis = analyze_pathways(states, mixed)
    expected = {"first", "parallel", "cosupply", "finish"}
    assert minimum_support_reactions(mixed, analysis, "T") == expected
    assert set(ordinary["ids"]) == expected
    assert ordinary["depth"] == analysis["candidate"]["state_layers"]["T"] == 2


def test_required_via_in_a_return_path_retains_each_reaction_occurrence():
    reactions = [
        _reaction("init", ("A",), ("I",), depth=1),
        _reaction("cross", ("I",), ("J",), depth=2),
        _reaction("via", ("J",), ("V",), depth=3),
        _reaction("return", ("V",), ("I",), depth=4),
        _reaction("end", ("J",), ("T",), depth=3),
    ]
    model = _figure_model(["A"], reactions)
    options = {"start_state": "A", "via_state": "V", "target": "T"}
    [route] = _routes(model, [{"options": options}])
    assert route["depth"] == 6
    assert route["occurrences"] == {"cross": [2, 5]}
    svg = render_figures(model, list(model["rows"]), options, ["reaction-network"])[
        "reaction-network"
    ]["svg"]
    root = ET.fromstring(svg)  # noqa: S314 -- generated by this fixture
    nodes = root.findall(".//{*}g[@class='node']")
    assert sum(node.get("id", "").endswith("--cross") for node in nodes) == 2

    # An explicitly supported starting state can return through the nominated conversion.
    closed = {"start_state": "I", "target": "I"}
    terminal = {"terminal_reaction": "return"}
    by_via, by_terminal, supported_start, no_feed, implicit_start, independent_terminal = _routes(
        model,
        [
            {"options": closed | {"via_state": "V", "seeds": ["I"]}},
            {"options": closed | terminal | {"seeds": ["I"]}},
            {"options": closed | terminal},
            {"options": closed | terminal, "ids": ["cross", "via", "return"]},
            {"options": {"target": "I", "seeds": ["I"]} | terminal},
            {"options": {"target": "I", "seeds": ["V"]} | terminal},
        ],
    )
    for result in (by_via, by_terminal):
        assert result["steps"] == {"cross": 1, "via": 2, "return": 3}
        assert result["effectiveSeeds"] == ["I"]
    assert supported_start["steps"] == {"init": 1, "cross": 2, "via": 3, "return": 4}
    assert supported_start["supportIds"] == ["init"]
    assert no_feed["status"] == implicit_start["status"] == "unreachable"
    assert independent_terminal["steps"] == {"return": 1}


def test_graphviz_projects_all_channel_ids_and_preserves_complete_stoichiometry():
    excitation = _reaction("excite", ("A", "e"), ("I", "e"), depth=1)
    ionization = _reaction("ionize", ("I", "e"), ("T", "e", "e"), depth=2)
    ambiguous = _reaction("paired", ("A", "B"), ("Q", "Z"), depth=1)
    ionization["third_body"] = "M"
    model = _figure_model(["A", "B", "e"], [excitation, ionization, ambiguous])
    ids = list(model["rows"])
    graphics = render_figures(model, ids, {}, ["reaction-network", "state-network"])
    for kind, figure in graphics.items():
        root = ET.fromstring(figure["svg"])  # noqa: S314 -- generated from an in-process fixture
        groups = {n.get("id"): n for n in root.iter() if n.get("id", "").startswith("channel--")}
        assert {rid for key in groups for rid in key.split("--")[2:]} == set(ids)
        words = [n.text for n in root.iter() if n.tag.endswith("}text")]
        if kind == "reaction-network":
            assert "2" in words
            assert "[third body]" in words
            assert all(model["rows"][rid]["number"] in words for rid in ids)
        else:
            assert any(word and "view only" in word for word in words)
    missing, untraced, supported = _routes(
        model,
        [
            {"options": {"target": "T", "seeds": ["A", "B"]}},
            {"options": {"target": "Q", "start_state": "A"}},
            {"options": {"target": "Q"}},
        ],
    )
    assert "e" in missing["blocked"]["ionize"]["missing"]
    assert {"condition": "third_body_supply_and_energy_exchange"} in model["path"]["unresolved"][
        "ionize"
    ]
    assert untraced["status"] == "unreachable"
    assert supported["ids"] == ["paired"]
    with pytest.raises(ValueError, match="does not produce"):
        render_figures(
            model, ids, {"target": "I", "terminal_reaction": "ionize"}, ["state-network"]
        )


def test_targeted_needs_computes_support_inside_filtered_paths(tmp_path, capsys):
    precursor = RequestedReaction("e + Ar -> Ar+ + 2 e", "ionization")
    terminal = RequestedReaction("e + Ar+ -> Ar^2+ + 2 e", "ionization")
    unrelated = RequestedReaction("e + Ne -> Ne+ + 2 e", "ionization")
    ar = candidate_state({"Ar": 1}, 0)
    record = StateRecord(
        ar.id,
        ar,
        properties={
            "ionization_energy_eV": Property(
                15.76, "eV", tier="reviewed", review_scope=("ionization_energy_eV",)
            )
        },
    )
    input_yaml = tmp_path / "case.yaml"
    input_yaml.write_text(
        """case:
  gases: [Ar, Ne]
  supplies: [e]
  explicit_reactions:
    - {equation: 'e + Ar -> Ar+ + 2 e', process: ionization}
    - {equation: 'e + Ar+ -> Ar^2+ + 2 e', process: ionization}
    - {equation: 'e + Ne -> Ne+ + 2 e', process: ionization}
exploration: {processes: ['electron:ionization'], limits: {max_atoms: 1, max_depth: 2}}
assessments:
  - {layer: state}
  - {layer: energy}
  - layer: collision
    pairs:
      - {projectile_state: e, target_state: Ar, collision_energy_eV: 20,
         collision_energy_frame: com}
      - {projectile_state: e, target_state: Ar+, collision_energy_eV: 30,
         collision_energy_frame: com}
      - {projectile_state: e, target_state: Ne, collision_energy_eV: 25,
         collision_energy_frame: com}
""",
        encoding="utf-8",
    )
    directory = tmp_path / "result"
    from reactgen_workflow.config import load_analysis_inputs

    saved = write(
        directory,
        analyze(load_analysis_inputs(input_yaml)[0], EvidenceCatalog((record,))),
    )
    results = {
        reaction["id"]: reaction["assessments"]["collision"] for reaction in saved["reactions"]
    }
    assert results[precursor.candidate.id]["verdict"] == "pass"
    assert results[terminal.candidate.id]["verdict"] == "unknown"
    assert results[unrelated.candidate.id]["verdict"] == "unknown"
    assert (
        main(
            [
                "needs",
                str(directory),
                "--target",
                "Ar^2+@ground",
                "--require",
                "collision_energy_necessary_condition=unknown",
                "--detail",
            ]
        )
        == 0
    )
    scoped = load(capsys.readouterr().out)
    assert scoped["selection_scope"]["target_pathway"] == {
        "state": "Ar^2+@ground",
        "reachable": False,
        "minimum_support_reactions": 0,
    }
    assert scoped["selection_scope"]["reactions"] == 0
    assert not scoped["details"]
    assert main(["needs", str(directory), "--target", "Ar^2+@ground", "--detail"]) == 0
    full = load(capsys.readouterr().out)
    assert full["selection_scope"]["target_pathway"]["minimum_support_reactions"] == 2
    assert any(row["id"] == terminal.candidate.id for row in full["details"])
    assert not any(row["id"] == unrelated.candidate.id for row in full["details"])


def test_pathway_uses_all_reactants_and_minimum_steps_not_generation_depth() -> None:
    states = [
        _state("A", feed=True),
        _state("B", feed=True),
        _state("X"),
        _state("Y"),
        _state("Z"),
        _state("Q"),
    ]
    reactions = [
        _reaction("via_1", ("A",), ("X",), depth=5),
        _reaction("via_2", ("X", "B"), ("Y",), depth=5),
        _reaction("direct", ("A",), ("Y",), depth=99),
        _reaction("blocked", ("X", "Z"), ("Q",), depth=5),
        _reaction("identity", ("A",), ("A",), depth=5),
    ]

    reachability = reaction_reachability(states, reactions)

    assert reachability.state_layers["X"] == 1
    assert reachability.state_layers["Y"] == 1
    assert "Q" not in reachability.state_layers
    assert "identity" in reachability.reaction_layers
    assert minimum_support_reactions(reactions, analyze_pathways(states, reactions), "Y") == {
        "direct"
    }


@pytest.mark.parametrize("scale", [1.0, 1e-20, 1e-200])
def test_positive_production_is_reachable_independently_of_equation_scale(scale):
    states = [_state("A", feed=True), _state("B")]
    reaction = _reaction("production", ("A",), ("B",), depth=5)
    for side in ("reactants", "products"):
        reaction[side][0]["n"] = scale
    reachability = reaction_reachability(states, [reaction])
    assert reachability.state_layers == {"A": 0, "B": 1}
    assert minimum_support_reactions([reaction], analyze_pathways(states, [reaction]), "B") == {
        "production"
    }


def test_pathway_does_not_assume_electron_supply() -> None:
    states = [_state("A", feed=True), _state("e"), _state("X")]
    reactions = [_reaction("electron_channel", ("A", "e"), ("X", "e"), depth=5)]
    default = reaction_reachability(states, reactions)
    assert default.state_layers["A"] == 0
    assert "X" not in default.state_layers
    supplied = reaction_reachability(states, reactions, seeds=("A", "e"))
    assert supplied.state_layers["X"] == 1
    with pytest.raises(ValueError, match="unknown pathway seed"):
        reaction_reachability(states, reactions, seeds=("missing",))

    # A saved electron producer creates a real intermediate. An unchanged
    # electron at the consumer's exit is still a separate terminal occurrence.
    states.append(_state("A+"))
    reactions.append(_reaction("produce_e", ("A",), ("A+", "e"), depth=5))
    analysis = analyze_pathways(states, reactions)
    assert minimum_support_reactions(reactions, analysis, "X") == {"produce_e", "electron_channel"}


def test_coproduct_state_claim_is_separate_from_edge_checks() -> None:
    source, target, coproduct = (_state("A", feed=True), _state("T"), _state("Y"))
    coproduct["state"].update(kind="unspecified", scope="hypothesis")
    coproduct["identity_scope"] = "composition"
    coproduct["assessments"] = {
        "state": {"verdict": "fail", "proposition": "state_existence_support"},
        "electron_binding": {"verdict": "unknown", "proposition": "ground_anion_electron_binding"},
    }
    states = [source, target, coproduct]
    reaction = _reaction("direct", ("A",), ("T", "Y"), depth=5)
    for name, proposition in (
        ("conservation", "element_charge_conservation"),
        ("energy", "collision_energy_necessary_condition"),
    ):
        reaction["assessments"][name] = {"verdict": "pass", "proposition": proposition}
    reactions = [reaction]
    result = analyze_pathways(states, reactions)
    refuted_coproduct = {
        "state": "Y",
        "assessment": "state",
        "proposition": "state_existence_support",
    }
    assert result["candidate"]["excluded"]["direct"] == [refuted_coproduct]
    assert "T" not in result["candidate"]["state_layers"]


def test_conservation_rejection_and_unidentified_junction_are_separate() -> None:
    start = _state("A", feed=True)
    intermediate = _state("unspecified")
    intermediate["composition"] = {"C": 2, "H": 6, "O": 1}
    intermediate["state"].update(kind="unspecified", scope="hypothesis")
    intermediate["identity_scope"] = "composition"
    states = [start, intermediate, _state("C"), _state("bad")]
    first = _reaction("first", ("A",), ("unspecified",), depth=5)
    second = _reaction("second", ("unspecified",), ("C",), depth=5)
    invalid = _reaction("invalid", ("A",), ("bad",), depth=5)
    invalid["assessments"]["conservation"] = {
        "verdict": "fail",
        "proposition": "element_charge_conservation",
    }
    analysis = analyze_pathways(states, [invalid, first, second])
    assert "bad" not in analysis["candidate"]["state_layers"]
    assert "C" in analysis["candidate"]["state_layers"]


def test_filter_recomputes_depth_from_all_remaining_precursors() -> None:
    reactions = [
        _reaction("shortcut", ("A",), ("C",), depth=1),
        _reaction("step_one", ("A",), ("B",), depth=1),
        _reaction("step_two", ("B",), ("C",), depth=2),
    ]
    model = _figure_model(["A"], reactions)
    ordinary, selected = _routes(
        model,
        [
            {"options": {"target": "C"}},
            {"ids": ["step_one", "step_two"], "options": {"target": "C"}},
        ],
    )
    assert ordinary["depth"] == 1
    assert selected["depth"] == 2
    assert set(selected["ids"]) == {"step_one", "step_two"}


@pytest.mark.parametrize("refutation", [None, "ground_anion_electron_binding"])
def test_candidate_query_uses_saved_claims_for_an_unchanged_collider(
    refutation: str | None,
) -> None:
    # Exact elastic cancellation fixes the total energy without assuming an
    # unspecified molecular v/J population. The physical path still needs
    # the unchanged incident ion, independently of its net energy coefficient.
    collider = candidate_state({"Ar": 1}, -1)
    parent = candidate_state({"F": 2}, 0)
    records = []
    if refutation is not None:
        records.append(
            StateRecord(
                "synthetic existence assertion",
                collider,
                existence="confirmed",
                existence_source="fixture",
                tier="reviewed",
                review_scope=("state_existence",),
            )
        )
    if refutation == "ground_anion_electron_binding":
        records.append(
            StateRecord(
                "synthetic independent binding claim",
                candidate_state({"Ar": 1}, 0),
                properties={
                    "electron_affinity_eV": Property(
                        -1,
                        "eV",
                        tier="reviewed",
                        definition="atomic",
                        review_scope=("electron_affinity_eV",),
                    )
                },
            )
        )
    case = Case(
        "unchanged collider",
        ("F2",),
        supplies=(collider.id,),
        conditions=Conditions(collision_energy_eV=3, collision_energy_frame="com"),
        limits=Limits(max_depth=1),
    )
    saved = document(analyze(case, EvidenceCatalog(state_records=tuple(records))))
    validate_result(saved)
    reaction = next(
        row
        for row in saved["reactions"]
        if row["process"] == "elastic"
        and {term["species"] for term in row["reactants"]} == {collider.id, parent.id}
    )
    reaction_id = reaction["id"]
    assert reaction["assessments"]["conservation"]["verdict"] == "pass"
    assert reaction["assessments"]["energy"]["verdict"] == "pass"
    assert (
        saved["quantity_results"][
            DataRequest(
                reaction_id,
                "state_energy_difference_eV",
                definition=TOTAL_INTERNAL_STATE_DIFFERENCE,
            ).key
        ]["value"]
        == 0
    )
    candidate = saved["pathways"]["candidate"]
    model = figure_model(saved, "report", {})
    [route] = _routes(model, [{"options": {"seeds": model["path"]["seeds"]}}])
    claims = next(state["assessments"] for state in saved["states"] if state["id"] == collider.id)
    name = "electron_binding" if refutation == "ground_anion_electron_binding" else "state"
    claim = claims[name]
    ref = {"state": collider.id, "assessment": name, "proposition": claim["proposition"]}
    assert parent.id in route["effectiveSeeds"]
    if refutation is None:
        assert reaction_id in candidate["reaction_layers"]
        assert claim["verdict"] == "unknown"
        assert reaction_id in route["ids"]
        assert reaction_id in route["unresolvedIds"]
        assert ref in model["path"]["stateClaims"][collider.id]
        assert collider.id in route["effectiveSeeds"]
    else:
        assert claim["proposition"] == refutation
        assert claim["verdict"] == "fail"
        assert reaction_id not in candidate["reaction_layers"]
        assert candidate["excluded"][reaction_id] == [ref]
        assert candidate["excluded_seeds"][collider.id] == [ref]
        assert reaction_id not in route["ids"]
        assert model["path"]["excluded"][reaction_id] == [ref]
        assert collider.id not in route["effectiveSeeds"]
        assert route["excludedSeeds"][collider.id] == [ref]


@pytest.mark.parametrize("corruption", ["wrong_producer", "seedless_layer", "missing_reactant"])
def test_saved_pathway_index_must_match_its_edges_and_supply(corruption: str) -> None:
    case = Case(
        "index",
        ("Ar",),
        limits=Limits(max_atoms=1, max_depth=2),
        screening=Screening(processes=("neutral:collision_ionization", "electron:elastic")),
    )
    saved = document(analyze(case, EvidenceCatalog()))
    mode = saved["pathways"]["candidate"]
    seeds = set(saved["pathways"]["seeds"])
    target = next(state for state in mode["producer_ids"] if state not in seeds)
    if corruption == "wrong_producer":
        wrong = next(
            reaction["id"]
            for reaction in saved["reactions"]
            if all(term["species"] != target for term in reaction["products"])
        )
        mode["producer_ids"][target] = [wrong]
    elif corruption == "seedless_layer":
        mode["state_layers"][target] = 0
    else:
        required = next(
            term["species"]
            for reaction in saved["reactions"]
            if reaction["id"] in mode["reaction_layers"]
            for term in reaction["reactants"]
            if term["species"] not in seeds
        )
        mode["state_layers"].pop(required)
    with pytest.raises(ValueError, match="saved pathway index"):
        validate_result(saved)


def test_csv_and_graph_use_the_same_saved_result() -> None:
    saved = document(
        analyze(
            Case("view-test", ("Ar",), limits=Limits(max_depth=1)), EvidenceCatalog.load_paths(())
        )
    )
    before = json.dumps(saved, sort_keys=True)
    plot = figure_model(saved, "report", {})
    assert "max_depth=1" in plot["exploration"]
    assert plot["path"]["seeds"] == ["Ar@ground"]
    tables = csv_views(saved)
    state_rows = list(csv.DictReader(StringIO(tables["states.csv"])))
    reaction_rows = list(csv.DictReader(StringIO(tables["reactions.csv"])))
    assert {row["id"]: row["state"] for row in state_rows} == plot["path"]["states"]
    assert {row["id"]: row["equation"] for row in reaction_rows} == {
        rid: edge["equation"] for rid, edge in plot["rows"].items()
    }
    assert all("@" not in row["equation"] for row in reaction_rows)
    assert all("@" in reaction["equation"] for reaction in saved["reactions"])
    assert list(state_rows[0])[-1] == list(reaction_rows[0])[-1] == "id"
    state_judgments = csv.DictReader(StringIO(tables["judgments/state-support.csv"]))
    assert {row["id"]: row["verdict"] for row in state_judgments} == {
        state["id"]: state["assessments"]["state"]["verdict"] for state in saved["states"]
    }
    empty_tables = csv_views(
        {
            "metadata": saved["metadata"],
            "states": [],
            "reactions": [],
            "input": {"conditions": {}},
            "quantity_results": {},
        }
    )
    for filename in ("states.csv", "reactions.csv"):
        assert (
            csv.DictReader(StringIO(empty_tables[filename])).fieldnames
            == csv.DictReader(StringIO(tables[filename])).fieldnames
        )
    assert json.dumps(saved, sort_keys=True) == before


def test_pathway_records_the_limits_of_unexpanded_requested_branches() -> None:
    ionization = RequestedReaction("e + Ar+ -> Ar^2+ + 2 e", "ionization")
    saved = document(
        analyze(
            Case(
                "bounded",
                ("Ar",),
                supplies=("e",),
                reactions=(ionization,),
                limits=Limits(max_depth=1, max_atoms=1, max_reactions=2),
            ),
            EvidenceCatalog.load_paths((Path(__file__).parents[1] / "registry",)),
        )
    )
    generation = saved["metadata"]["generation"]
    assert generation["stop_reason"] == "max_reactions=2"
    requested = ionization.candidate.id
    skipped = {"depth": 2, "reason": "max_reactions=2"}
    plot = figure_model(saved, "report", {})
    assert plot["path"]["unexpanded"][requested] == skipped
    assert "max_reactions=2" in plot["exploration"]
    assert plot["rows"][requested]["depth"] == 0


def test_pathway_excludes_only_intrinsic_refutations() -> None:
    states = [_state("A", feed=True), _state("B"), _state("C")]
    direct = _reaction("direct", ("A",), ("C",), depth=1)
    first = _reaction("first", ("A",), ("B",), depth=1)
    second = _reaction("second", ("B",), ("C",), depth=2)
    direct["assessments"]["collision"] = {
        "verdict": "fail",
        "proposition": "collision_energy_necessary_condition",
    }
    first["assessments"]["consistency"].update(
        verdict="unknown", proposition="equation_consistency"
    )
    second["assessments"]["thermochemistry"]["verdict"] = "unknown"
    reactions = [second, direct, first]
    analysis = analyze_pathways(states, reactions)
    assert minimum_support_reactions(reactions, analysis, "C") == {"direct"}
    assert set(analysis["candidate"]["unresolved"]) == {"first"}
    direct["assessments"]["energy"] = {"verdict": "fail", "proposition": "intrinsic_energy_balance"}
    intrinsic = analyze_pathways(states, reactions)
    assert minimum_support_reactions(reactions, intrinsic, "C") == {"first", "second"}
    assert intrinsic["candidate"]["excluded"]["direct"] == [
        {"assessment": "energy", "proposition": "intrinsic_energy_balance"}
    ]
    first["assessments"]["consistency"]["verdict"] = "fail"
    assert "C" not in analyze_pathways(states, reactions)["candidate"]["state_layers"]


@pytest.mark.parametrize(
    ("structure", "can_identify"),
    [("local:unknown", False), ("source:fixture:CF4", False), ("smiles:FC(F)(F)F", True)],
)
def test_opaque_supply_identity_is_reported_separately_from_candidate_reachability(
    structure: str, can_identify: bool
) -> None:
    if structure.startswith("smiles:"):
        pytest.importorskip("rdkit.Chem")
    collider = candidate_state({"C": 1, "F": 4}, 0, structure=structure)
    case = Case("opaque", ("Ar",), supplies=(collider.id,), limits=Limits(max_depth=1))
    proof = StateRecord(
        "reviewed exact identity",
        collider,
        existence="confirmed",
        existence_source="fixture",
        tier="reviewed",
        review_scope=("state_existence",),
    )
    for records in ((), (proof,)):
        saved = document(analyze(case, EvidenceCatalog(state_records=records)))
        validate_result(saved)
        state = next(row for row in saved["states"] if row["id"] == collider.id)
        assert (state["assessments"]["identity"]["verdict"] == "pass") is can_identify
        assert collider.id in saved["pathways"]["candidate"]["state_layers"]
