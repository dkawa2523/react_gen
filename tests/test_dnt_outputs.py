"""The exported reaction set keeps physical comparisons and a chosen level resolution."""

from csv import DictReader
from dataclasses import replace
from pathlib import Path
from xml.etree import ElementTree

from quantity_helpers import saved_quantities

from reactgen import export, yamlio
from reactgen.case import Case
from reactgen.chemistry import candidate_state
from reactgen.cli import main
from reactgen.data_requests import DataRequest
from reactgen.dnt import dnt_inputs, dnt_tables
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze
from reactgen.reaction_selection import reaction_level_relations, selected_reactions
from reactgen.reaction_tables import reaction_table
from reactgen.records import FormationReference, Property, ReactionRecord, SourceRef, Uncertainty

_REGISTRY = Path(__file__).resolve().parents[1] / "registry"
_GROUP = "O@3P;scope=group"
_SVG = "{http://www.w3.org/2000/svg}"


def test_dnt_and_svg_retain_competing_collision_margins(tmp_path):
    case = Case.from_document(
        {
            "gases": ["He"],
            "supplies": ["Ar+"],
            "limits": {"max_atoms": 1, "max_depth": 1},
            "conditions": {"collision_energy_eV": 4.5, "collision_energy_frame": "com"},
            "screening": {"processes": ["ion:charge_exchange"], "layers": ["state", "energy"]},
            "reactions": [{"equation": "Ar+ + He -> Ar + He+", "process": "charge_exchange"}],
        }
    )
    request = case.reactions[0].candidate
    states = tuple(candidate_state({atom: 1}, q) for atom in ("He", "Ar") for q in (0, 1))
    records = tuple(
        ReactionRecord(
            source,
            request.equation_key,
            request.family,
            request.process,
            states,
            channel_scope="energy_relation",
            candidate_scope="reference_only",
            energy_properties={
                "delta_e_eV": Property(
                    value,
                    "eV",
                    definition="products_minus_reactants",
                    tier="reviewed",
                    review_scope=("delta_e_eV",),
                    formation_reference=FormationReference(0, "standard_elements"),
                    provenance=SourceRef(provider=source),
                    uncertainty=Uncertainty(absolute=1) if source == "model_a" else None,
                ),
            },
        )
        for source, value in (("model_a", 4.0), ("model_b", 5.0))
    )
    analysis = analyze(case, EvidenceCatalog(reaction_records=records))
    analysis.query(DataRequest(request.id, "state_energy_difference_eV"))
    saved = export.write(tmp_path, analysis)
    assert main(["view", str(tmp_path), "--kind", "dnt"]) == 0
    assert main(["view", str(tmp_path), "--kind", "energy"]) == 0
    dnt = yamlio.load((tmp_path / "dnt/dnt_inputs.yaml").read_text(encoding="utf-8"))
    channel = next(
        row for pair in dnt["pairs"] for row in pair["channels"] if row["reaction_id"] == request.id
    )
    original = next(row for row in saved["reactions"] if row["id"] == request.id)
    assert channel["judgments"]["energy"] == "unknown"
    assert channel["judgments"]["energy_comparison"] == "unknown"
    for key, field in (
        ("state_energy_difference_eV", "endpoint_difference"),
        ("collision_energy_margin_eV", "collision_energy_margin"),
    ):
        assert (
            channel[field]["alternatives"]
            == saved_quantities(saved, original["id"])[key]["alternatives"]
        )
    offers = channel["collision_energy_margin"]["alternatives"]
    assert {
        offer["value"]: dnt["energy_records"][offer["inputs"][0]["record_ref"]]["id"]
        for offer in offers
    } == {-0.5: "model_b", 0.5: "model_a"}

    (svg,) = (tmp_path / "graphs").glob("energy-*.svg")
    figure = ElementTree.parse(svg).getroot()  # noqa: S314 - generated SVG.
    zero = float(figure.find(f"{_SVG}line[@class='zero']").attrib["x1"])
    points = [
        mark
        for mark in figure.iter(f"{_SVG}g")
        if mark.get("class") == "residual" and request.id in mark.find(f"{_SVG}title").text
    ]
    positions = [float(mark.find(f"{_SVG}rect").attrib["x"]) + 4 for mark in points]
    assert len(positions) == 2
    assert min(positions) < zero < max(positions)
    assert "Ar+ + He → Ar + He+" in svg.read_text(encoding="utf-8")
    (interval,) = [
        mark for mark in figure.iter(f"{_SVG}path") if mark.get("class") == "declared-range"
    ]
    assert interval.find(f"{_SVG}title").text == "Source-declared COM residual: -0.5 to +1.5 eV"

    one_record = tmp_path / "one"
    export.write(one_record, analyze(case, EvidenceCatalog(reaction_records=records[:1])))
    restored = export.read(one_record, verify_views=True)
    selected = selected_reactions(
        restored,
        verdicts={
            "collision_energy_necessary_condition": "pass",
            "collision_energy_condition_across_compared_evidence": "unknown",
        },
    )
    assert {row["id"] for row in selected} == {request.id}
    assert not selected_reactions(
        restored,
        verdicts={
            "collision_energy_necessary_condition": "pass",
            "collision_energy_condition_across_compared_evidence": "pass",
        },
    )
    filters = (
        "--require",
        "collision_energy_necessary_condition=pass",
        "--require",
        "collision_energy_condition_across_compared_evidence=unknown",
    )
    for kind in ("dnt", "csv", "pathway"):
        assert main(["view", str(one_record), "--kind", kind, *filters]) == 0
    with (one_record / "selection/reactions.filtered.csv").open(encoding="utf-8") as source:
        assert {row["id"] for row in DictReader(source)} == {request.id}
    projected = yamlio.load((one_record / "selection/dnt/dnt_inputs.yaml").read_text("utf-8"))
    assert {
        branch["reaction_id"] for pair in projected["pairs"] for branch in pair["channels"]
    } == {request.id}


def test_dnt_and_reaction_list_select_the_same_nonoverlapping_level_resolution(tmp_path, capsys):
    equation = "Ar+ + O@1D2 -> "
    case = Case.from_document(
        {
            "gases": ["Ar"],
            "supplies": ["Ar+", "O@1D2"],
            "limits": {"max_atoms": 1, "max_depth": 1},
            "screening": {"processes": ["ion:level_transfer"], "layers": ["state", "energy"]},
            "conditions": {"collision_energy_eV": 1.0, "collision_energy_frame": "com"},
            "reactions": [
                {"equation": equation + exit_terms, "process": "level_transfer"}
                for exit_terms in ("Ar+ + " + _GROUP, "Ar+ + O", "Ar+@2P1/2 + O")
            ],
        }
    )
    catalog = replace(EvidenceCatalog.load_paths((_REGISTRY,)), reaction_records=())
    saved = export.write(tmp_path, analyze(case, catalog))
    group_state = next(row for row in saved["states"] if row["id"] == _GROUP)
    assert group_state["complete_membership_record"] in {
        record.get("record_ref") for record in group_state["evidence"]["records"]
    }

    def exit_channel(*products):
        return next(
            row
            for row in saved["reactions"]
            if {term["species"] for term in row["reactants"]} == {"Ar+@ground", "O@1D2"}
            and {term["species"] for term in row["products"]} == set(products)
        )

    channels = (
        exit_channel("Ar+@ground", _GROUP),
        exit_channel("Ar+@ground", "O@ground"),
        exit_channel("Ar+@2P1%2F2", "O@ground"),
    )
    group, member, different_exit = (row["id"] for row in channels)

    def read_dnt(directory):
        archive = yamlio.load((directory / "dnt_inputs.yaml").read_text(encoding="utf-8"))
        return {row["reaction_id"]: row for pair in archive["pairs"] for row in pair["channels"]}

    assert main(["view", str(tmp_path), "--kind", "dnt"]) == 0
    candidates = read_dnt(tmp_path / "dnt")
    assert member in candidates[group]["overlapping_reaction_ids"]
    assert group in candidates[member]["overlapping_reaction_ids"]
    assert different_exit not in candidates[group]["overlapping_reaction_ids"]

    for resolution, included, excluded in (("resolved", member, group), ("group", group, member)):
        options = [
            "--family",
            "ion",
            "--process",
            "level_transfer",
            "--level-resolution",
            resolution,
        ]
        for kind in ("dnt", "csv"):
            assert main(["view", str(tmp_path), "--kind", kind, *options]) == 0
        selected = read_dnt(tmp_path / "selection/dnt")
        csv_path = tmp_path / "selection/reactions.filtered.csv"
        with csv_path.open(encoding="utf-8", newline="") as stream:
            ids = {row["id"] for row in DictReader(stream)}
        assert {included} <= ids & selected.keys()
        assert excluded not in ids | selected.keys()
        assert not any(row.get("overlapping_reaction_ids") for row in selected.values())

    capsys.readouterr()
    assert main(["needs", str(tmp_path), "--target", _GROUP, "--level-resolution", "resolved"]) == 0
    selection = yamlio.load(capsys.readouterr().out)["selection_scope"]
    support = selection["target_pathway"]
    assert not support["reachable"]
    assert selection["reactions"] == support["minimum_support_reactions"] == 0
    assert main(["needs", str(tmp_path), "--target", _GROUP, "--level-resolution", "group"]) == 0
    aggregate = yamlio.load(capsys.readouterr().out)["selection_scope"]
    assert aggregate["target_pathway"]["reachable"]
    assert aggregate["reactions"] == aggregate["target_pathway"]["minimum_support_reactions"] > 0

    # A supplied target has no supporting reactions. Filter names still belong
    # to the full saved result, so valid names return an empty report.
    assert (
        main(
            [
                "needs",
                str(tmp_path),
                "--target",
                "Ar@ground",
                "--require",
                "collision_energy_necessary_condition=pass",
                "--require-available",
                "state_energy_difference_eV",
            ]
        )
        == 0
    )
    assert yamlio.load(capsys.readouterr().out)["selection_scope"]["reactions"] == 0

    comparison = saved | {"reactions": list(channels)}
    partial = selected_reactions(comparison, level_resolution="resolved")
    assert {row["id"] for row in partial} == {group, different_exit}
    partial_dnt = dnt_inputs(comparison, reactions=partial)
    row = next(
        row
        for pair in partial_dnt["pairs"]
        for row in pair["channels"]
        if row["reaction_id"] == group
    )
    (coverage,) = row["level_resolution"]
    assert coverage["withheld_reaction_ids"] == [member]
    assert coverage["group_members"] == {_GROUP: group_state["members"]}
    for table in (
        reaction_table(comparison, reactions=partial),
        dnt_tables(comparison, partial_dnt)["dnt_channels.csv"],
    ):
        (fallback,) = [
            fields for fields in DictReader(table.splitlines()) if fields["level_resolution_reason"]
        ]
        assert fallback["level_resolution_reason"] == "resolved_combinations_missing"
        assert fallback["level_resolution_coverage"] == "1 / 3"
    assert all("level_resolution" not in reaction for reaction in comparison["reactions"])

    uncertain_member = channels[1] | {"transformation": {}}
    uncertain = comparison | {"reactions": [channels[0], uncertain_member]}
    uncertain_dnt = dnt_inputs(uncertain)
    uncertain_channels = {
        row["reaction_id"]: row for pair in uncertain_dnt["pairs"] for row in pair["channels"]
    }
    assert uncertain_channels[group]["unverified_overlap_reaction_ids"] == [member]
    assert uncertain_channels[member]["unverified_overlap_reaction_ids"] == [group]
    assert all("overlapping_reaction_ids" not in row for row in uncertain_channels.values())
    table = dnt_tables(uncertain, uncertain_dnt)["dnt_channels.csv"]
    assert {row["unverified_overlap_reaction_ids"] for row in DictReader(table.splitlines())} == {
        group,
        member,
    }


def test_repeated_group_products_require_every_integer_member_combination():
    def state(identifier, *, atoms=1, members=()):
        return {
            "id": identifier,
            "composition": {"O": atoms},
            "charge": 0,
            "phase": "gas",
            "state": {"scope": "group" if members else "level"},
            "members": members,
            "assessments": {},
        }

    def reaction(identifier, *fragments, parent="parent"):
        return {
            "id": identifier,
            "family": "neutral",
            "process": "dissociation",
            "reactants": [{"species": "parent", "n": 1}, {"species": "collider", "n": 1}],
            "products": [{"species": state, "n": 1} for state in (*fragments, "collider")],
            "assessments": {name: {"verdict": "pass"} for name in ("consistency", "conservation")},
            "transformation": {"parent": parent, "fragments": list(fragments)},
        }

    closed_group = state("group", members=("a", "b")) | {
        "complete_membership_record": "archive-ref"
    }
    states = [
        state("parent", atoms=2),
        state("collider", atoms=3),
        state("a"),
        state("b"),
        closed_group,
    ]
    group = reaction("group-channel", "group", "group")
    only_a = reaction("aa", "a", "a")
    split = reaction("ab", "b", "a")
    only_b = reaction("bb", "b", "b")
    unresolved_role = only_b | {"transformation": {}}
    mismatch = reaction("mismatch", "b", "b", parent="collider")
    payload = {"states": states, "reactions": [group, only_a, split, unresolved_role, mismatch]}
    assert reaction_level_relations(payload, payload["reactions"]) == {
        "group-channel": {"aa": True, "ab": True, "bb": False}
    }
    selected = selected_reactions(payload, level_resolution="resolved")
    assert [row["id"] for row in selected] == ["group-channel", "bb", "mismatch"]
    (partial,) = selected[0]["level_resolution"]
    assert partial["represented_combinations"] == 2
    assert partial["required_combinations"] == 3
    assert partial["unverified_role_reaction_ids"] == ["bb"]
    selected_group = selected_reactions(payload, level_resolution="group")
    assert [row["id"] for row in selected_group] == ["group-channel", "bb", "mismatch"]
    assert selected_group[0]["level_resolution"][0]["reason"] == "reaction_roles_unverified"

    payload["reactions"] = [group, only_a, split, only_b]
    assert selected_reactions(payload, level_resolution="resolved") == [only_a, split, only_b]
    fractional = split | {
        "products": [
            {"species": "a", "n": 1.5},
            {"species": "b", "n": 0.5},
            {"species": "collider", "n": 1},
        ]
    }
    payload["reactions"] = [group, only_a, fractional, only_b]
    retained, unverified = selected_reactions(payload, level_resolution="resolved")
    assert unverified == fractional
    assert retained["level_resolution"][0]["represented_combinations"] == 2
    rejected = group | {"assessments": group["assessments"] | {"energy": {"verdict": "fail"}}}
    payload["reactions"] = [rejected, split]
    for resolution in ("group", "resolved"):
        (surviving_member,) = selected_reactions(payload, level_resolution=resolution)
        assert surviving_member["id"] == "ab"
        assert surviving_member["level_resolution"][0]["reason"] == "group_excluded"

    payload["reactions"] = [group, only_a, split, only_b]
    del closed_group["complete_membership_record"]
    (retained,) = selected_reactions(payload, level_resolution="resolved")
    assert retained["level_resolution"][0]["reason"] == "membership_closure_unverified"
    assert retained["level_resolution"][0]["required_combinations"] is None


def test_level_overlap_uses_the_same_particle_allocation_for_equation_and_roles():
    states = [
        {
            "id": identifier,
            "composition": {"O": atoms},
            "charge": 0,
            "phase": "gas",
            "state": {"scope": "group" if members else "level"},
            "members": members,
        }
        for identifier, atoms, members in (
            ("G", 1, ["A", "B"]),
            ("A", 1, []),
            ("B", 1, []),
            ("X", 2, []),
        )
    ]

    def channel(identifier, left, parent):
        return {
            "id": identifier,
            "family": "neutral",
            "process": "association",
            "reactants": [{"species": state, "n": 1} for state in left],
            "products": [{"species": "X", "n": 1}],
            "assessments": {name: {"verdict": "pass"} for name in ("conservation", "consistency")},
            "transformation": {"parent": parent},
        }

    group = channel("group", ["A", "G"], "G")
    mismatched = channel("mismatched", ["B", "A"], "A")
    matching = channel("matching", ["B", "A"], "B")
    payload = {"states": states, "reactions": [group, mismatched, matching]}
    assert reaction_level_relations(payload, payload["reactions"]) == {"group": {"matching": True}}
    for rows in (payload["reactions"], list(reversed(payload["reactions"]))):
        selected = selected_reactions(payload | {"reactions": rows}, level_resolution="group")
        assert {row["id"] for row in selected} == {"group", "mismatched"}
