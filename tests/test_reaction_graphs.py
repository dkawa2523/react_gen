"""The scientific figures use defined endpoints and retain the assessed population."""

from xml.etree import ElementTree

from reactgen.case import Conditions
from reactgen.data_requests import TOTAL_INTERNAL_STATE_DIFFERENCE, DataRequest, bound_request
from reactgen.figures.render import render_figures
from reactgen.figures.science import science_data
from reactgen.quantities import QuantityResult
from reactgen.reaction_tables import state_labels
from reactgen.records import calculation_record_reference


def _level(sid, label="", charge=0):
    return {
        "id": sid,
        "phase": "gas",
        "structure": None,
        "identity_scope": "state",
        "composition": {"Ne": 1} if sid != "e" else {},
        "charge": charge,
        "state": {"kind": "electronic" if label else "ground", "label": label, "scope": "level"},
        "assessments": {"identity": {"verdict": "pass"}, "state": {"verdict": "pass"}},
        "evidence": {
            "match": "exact",
            "records": [
                {
                    "record_id": sid,
                    "j": "1",
                    "review_scope": ["state_existence"],
                    "existence": "confirmed",
                    "status": "reviewed",
                }
            ],
        },
    }


def _terms(*species):
    return [{"species": s, "n": species.count(s)} for s in dict.fromkeys(species)]


def test_saved_level_offsets_require_full_internal_definition_and_bound_level():
    # Synthetic 3 eV level and 8 eV continuum, independent of the Ar example.
    ground, excited, ion, autoionizing = "Ne@ground", "Ne@lower", "Ne+@ground", "Ne@upper"
    doc = {
        "states": [
            _level("e", charge=-1),
            _level(ground),
            _level(excited, "lower"),
            _level(ion, charge=1),
            _level(autoionizing, "upper"),
        ],
        "input": {"conditions": {}},
        "reactions": [],
        "quantity_results": {},
    }
    record = doc["states"][2]["evidence"]["records"][0]
    record.update(
        candidate={"id": excited},
        properties={"excitation_energy_eV": {"related_state": ground, "value": 3, "unit": "eV"}},
    )
    ref = calculation_record_reference(record)
    paired = DataRequest(excited, "excitation_energy_eV", related_state=ground)
    doc["quantity_results"][paired.key] = QuantityResult(
        paired,
        {"status": "qualified", "value": 3, "unit": "eV"},
        record_refs=(ref,),
        selected_record_refs=(ref,),
    ).document()
    for state in doc["states"][1:]:
        assignment = DataRequest(state["id"], "electronic_state_assignment")
        level_record = {
            "record_id": state["id"] + "-assignment",
            "term": "3P",
            "j": "1",
            "status": "reviewed",
            "review_scope": ["electronic_state_assignment"],
        }
        state["evidence"]["records"].append(level_record)
        ref = calculation_record_reference(level_record)
        doc["quantity_results"][assignment.key] = QuantityResult(
            assignment,
            {"status": "available", "electronic_state": "3P", "j": 1},
            record_refs=(ref,),
            selected_record_refs=(ref,),
        ).document()
    # A record reviewed solely for existence has no say in the selected level assignment.
    doc["states"][2]["evidence"]["records"].append(
        {"record_id": "other source", "j": "2", "review_scope": ["state_existence"]}
    )
    for rid, product, gap, term, definition in (
        ("excitation", excited, 3, None, TOTAL_INTERNAL_STATE_DIFFERENCE),
        (
            "ionization",
            ion,
            8,
            ("ionization_energy_eV", ground, ion),
            TOTAL_INTERNAL_STATE_DIFFERENCE,
        ),
        (
            "autoionization",
            autoionizing,
            9,
            ("excitation_energy_eV", autoionizing, ground),
            TOTAL_INTERNAL_STATE_DIFFERENCE,
        ),
        ("reference-only", excited, 3, None, None),
        ("inconsistent", excited, 6, None, TOTAL_INTERNAL_STATE_DIFFERENCE),
    ):
        doc["reactions"].append(
            {
                "id": rid,
                "family": "electron",
                "reactants": _terms("e", ground),
                "products": _terms(product, "e", "e") if product == ion else _terms(product, "e"),
            }
        )
        req = bound_request(
            DataRequest(rid, "state_energy_difference_eV", definition=definition), Conditions()
        )
        inputs = (
            [{"quantity": term[0], "target": term[1], "related_state": term[2], "value_eV": gap}]
            if term
            else []
        )
        doc["quantity_results"][req.key] = QuantityResult(
            req, {"status": "computed", "unit": "eV", "value": gap, "inputs": inputs}
        ).document()
    plotted = science_data(doc, state_labels(doc), "report")
    assert set(plotted["endpoints"]) == {"excitation", "autoionization", "ionization"}
    assert (
        plotted["endpoints"]["excitation"]["left"],
        plotted["endpoints"]["excitation"]["right"],
    ) == (0, 3)
    assert plotted["transitions"] == {
        "excitation": [ground, excited],
        "reference-only": [ground, excited],
    }
    assert "Conflicting" in plotted["level_missing"]["inconsistent"]
    assert "bound interval" in plotted["level_missing"]["autoionization"]
    assert plotted["levels"][excited][:2] == [1, 3]
    assert plotted["missing"]["inconsistent"] != plotted["missing"]["reference-only"]
    del doc["quantity_results"][DataRequest(excited, "electronic_state_assignment").key]
    assert not science_data(doc, state_labels(doc), "level-diagram")["transitions"]


def test_route_uses_one_inventory_and_outcomes_distinguish_missing_records():
    # A+B -> I; I+C -> P. With C = 5 eV, the aligned intermediate is
    # I + C = 9 eV, not the isolated I at 4 eV.
    ids = ["r1", "r2"]
    states = {s: s for s in "ABICP"}
    path = {
        "states": states,
        "seeds": ["A", "B", "C"],
        "excluded": {},
        "refutedSeeds": {},
        "unresolved": {},
        "stateClaims": {},
        "unexpanded": {},
    }
    edges = {
        "r1": {
            "depth": 1,
            "left": [["A", 1], ["B", 1]],
            "right": [["I", 1]],
            "consumes": ["A", "B"],
            "produces": ["I"],
        },
        "r2": {
            "depth": 2,
            "left": [["I", 1], ["C", 1]],
            "right": [["P", 1]],
            "consumes": ["I", "C"],
            "produces": ["P"],
        },
    }
    model = {
        "name": "Test",
        "path": path,
        "layers": ["conservation", "energy", "collision", "collision_comparison"],
        "rows": {
            rid: {
                **edges[rid],
                "family": "neutral",
                "equation": rid,
                "assessments": {
                    "conservation": {"verdict": "pass"},
                    "energy": {"verdict": "pass"},
                    "collision": {"verdict": "fail" if i == 0 else "not_applicable"},
                }
                | ({"collision_comparison": {"verdict": "unknown"}} if i == 0 else {}),
            }
            for i, rid in enumerate(ids)
        },
        "science": {
            "entrance": {"r1": "A + B", "r2": "I + C"},
            "endpoints": {
                "r1": {"left": 3, "right": 4, "a": "A + B", "b": "I", "basis": "0 K"},
                "r2": {"left": 9, "right": 6, "a": "I + C", "b": "P", "basis": "0 K"},
            },
            "state_energies": {"0 K": {"A": 1, "B": 2, "I": 4, "C": 5, "P": 6}},
        },
    }
    figures = render_figures(
        model, ids, {"target": "P", "scope": "candidates"}, ["energy-profile", "screening-outcomes"]
    )
    profile = figures["energy-profile"]
    root = ElementTree.fromstring(profile["svg"])  # noqa: S314 -- locally generated SVG.
    labels = {e.text for e in root.iter("{http://www.w3.org/2000/svg}text")}
    assert profile["mapped"] == profile["total"] == 2
    assert {"A + B + C", "C + I", "9", "+1 eV", "\N{MINUS SIGN}3 eV"} <= labels
    assert {e.attrib["data-rids"] for e in root.iter() if "data-rids" in e.attrib} == set(ids)
    outcomes = figures["screening-outcomes"]["svg"]
    assert "1 recorded" in outcomes
    assert "Not recorded" in outcomes
    assert "Not applicable" in outcomes
    assert "n = 2 channels" in outcomes
    assert "Incident energy by entrance pair  ·  n = 1" in outcomes
    assert "<title>Fail · 1 channel</title>" in outcomes
    model["layers"] = ["conservation", "energy"]
    for row in model["rows"].values():
        row["assessments"].pop("collision")
        row["assessments"].pop("collision_comparison", None)
    intrinsic = render_figures(model, ids, {}, ["screening-outcomes"])["screening-outcomes"]["svg"]
    assert "Allowed COM energies" in intrinsic
    assert "by entrance pair" not in intrinsic
    model["rows"]["r2"]["stabilization"] = "unspecified"
    segmented = render_figures(model, ids, {"target": "P"}, ["energy-profile"])["energy-profile"][
        "svg"
    ]
    assert "Channel endpoints, step 2" in segmented
    assert "A + B + C" not in segmented
