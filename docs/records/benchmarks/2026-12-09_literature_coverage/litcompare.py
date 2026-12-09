"""Loose literature coverage: does a saved output contain each literature reaction?

Usage: python litcompare.py CHANNELS.json OUT.json NAME=RUN_DIR [NAME=RUN_DIR ...]

Matching rules for this benchmark:
- Reactants: the same species (composition, charge, count) in their ground states, as in
  the literature rows. An excited reactant makes another event (de-excitation, stepwise
  ionization) and is not counted.
- Products: the same species inventory and the same kind of event. Collision family labels
  (electron / ion / neutral) are ignored.
- "included": the same species on both sides and the canonical process of the event.
- "same_meaning": the same event written differently: another process label for the same
  role change, another state resolution (a generic excited group instead of a spectral level,
  an excited instead of a ground product), or molecular F2 instead of two F atoms.
Counts, state names and notation of the literature are not reproduced.

Runs whose name contains "cf4" are compared with all 14 rows; other runs with the Ar rows.
Wrong reference rows (negative controls) and reversed term order are checked on each run.
"""

import copy
import csv
import json
import re
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from urllib.parse import unquote

from reactgen import export

EXCITATION_PROCESSES = {
    "excitation",
    "ion_induced_excitation",
    "level_transfer",
    "charge_exchange",
    "neutral_induced_excitation",
}
QUANTITIES = ("state_energy_difference_eV", "delta_h_eV", "delta_h_standard_eV", "delta_g_eV")
LAYERS = ("conservation", "consistency", "state", "thermochemistry", "energy")


def composition(formula):
    if formula == "e":
        return ()
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    return tuple(sorted((element, int(count or 1)) for element, count in parts))


def ref_inventory(terms):
    result = Counter()
    for term in terms:
        result[composition(term["formula"]), term["charge"]] += Fraction(str(term["count"]))
    return result


def inventory(terms, states):
    result = Counter()
    for term in terms:
        state = states[term["species"]]
        key = tuple(sorted(state["composition"].items())), state["charge"]
        result[key] += Fraction(str(term["n"]))
    return result


def kind(state):
    if state["id"] == "e":
        return "electron"
    if state.get("identity_scope") == "composition":
        return "hypothesis"
    if state["state"]["kind"] == "ground":
        return "ground"
    if state.get("state_axes", {}).get("excitation") == "electronic":
        return "electronic"
    return state["state"]["kind"]


def alternate_inventory(ref):
    alternate = ref.get("alternate_neutral_products")
    if not alternate:
        return None
    kept = [t for t in ref["products"] if t["formula"] != "F" or t["charge"] != 0]
    return ref_inventory(kept + alternate)


class Candidate:
    """Product species and state classes of one saved reaction."""

    def __init__(self, ref, reaction, states):
        self.process = reaction["process"]
        self.products = inventory(reaction["products"], states)
        self.same_species = self.products == ref_inventory(ref["products"])
        terms = [(states[t["species"]], t["n"]) for t in reaction["products"]]
        self.excited = [s for s, _ in terms if kind(s) == "electronic"]
        self.excited_count = sum(n for s, n in terms if kind(s) == "electronic")
        self.hypotheses = [s for s, _ in terms if kind(s) == "hypothesis"]


def elastic(ref, got):
    if got.same_species and got.process == "elastic" and not (got.excited or got.hypotheses):
        return "included", "elastic, ground states"
    return None


def resonant_exchange(ref, got):
    if not got.same_species or got.excited or got.hypotheses:
        return None
    if got.process == "resonant_charge_exchange":
        return "included", "resonant charge exchange"
    if got.process == "charge_exchange":
        return "same_meaning", "charge_exchange label for the symmetric exchange"
    return None


def excitation(ref, got):
    # One particle is excited and every other product keeps its ground state.
    if not got.same_species or got.hypotheses or got.excited_count != 1:
        return None
    (target,) = got.excited
    if target["composition"] != {"Ar": 1} or target["charge"] != ref["excited_charge"]:
        return None
    if got.process not in EXCITATION_PROCESSES:
        return None
    label = unquote(target["id"])
    line = ref["optical_identifier"]
    return "same_meaning", f"{got.process}: {label} (generic group, line {line})"


def ionization(ref, got):
    if not got.same_species or got.process != "collision_ionization" or got.hypotheses:
        return None
    if got.excited:
        return "same_meaning", "ionization into " + ", ".join(unquote(s["id"]) for s in got.excited)
    return "included", "collision ionization, ground states"


def dissociative_transfer(ref, got):
    if got.process != "dissociative_charge_transfer":
        return None
    notes = ["product ion as formula hypothesis" if got.hypotheses else "identified products"]
    if got.excited:
        # An excited coproduct is another state resolution of the same event.
        notes.append("excited " + ", ".join(unquote(s["id"]) for s in got.excited))
    if got.same_species:
        level = "same_meaning" if got.excited else "included"
        return level, "; ".join(["atomic-F coproducts", *notes])
    if got.products == alternate_inventory(ref):
        return "same_meaning", "; ".join(["molecular F2 coproduct", *notes])
    return None


EVENTS = {
    "elastic": elastic,
    "resonant_charge_exchange": resonant_exchange,
    "electronic_excitation": excitation,
    "collision_ionization": ionization,
    "dissociative_charge_transfer": dissociative_transfer,
}


def classify(ref, reaction, states):
    """Return (level, note) when the saved reaction represents the literature reaction."""
    if inventory(reaction["reactants"], states) != ref_inventory(ref["reactants"]):
        return None
    # The literature reactants are ground states. An excited reactant turns the event into
    # de-excitation or stepwise ionization, which is a different reaction.
    if any(kind(states[t["species"]]) not in {"ground", "electron"} for t in reaction["reactants"]):
        return None
    return EVENTS[ref["transformation"]](ref, Candidate(ref, reaction, states))


def selection_rows(run):
    path = Path(run) / "selection.csv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return {row["id"]: row for row in csv.DictReader(stream)}


def quantity_index(document):
    """Undefined-definition quantity results of the reaction quantities, by target."""
    index = {}
    for value in document["quantity_results"].values():
        if value.get("quantity") in QUANTITIES and not value.get("definition"):
            index.setdefault(value.get("target"), []).append(value)
    return index


def quantity_view(index, reaction_id):
    found = {}
    for value in index.get(reaction_id, []):
        sources = {
            f"{item['provider']}/{item.get('method')}"
            for item in value.get("inputs", [])
            if item.get("provider")
        }
        found[value["quantity"]] = {
            "status": value.get("status"),
            "value": value.get("value"),
            "operation": value.get("operation"),
            "sources": sorted(sources),
            "label": value.get("label"),
        }
    return found


def reaction_view(reaction, index, selection):
    assessments = reaction["assessments"]
    energy = assessments.get("energy", {})
    row = selection.get(reaction["id"], {})
    return {
        "id": reaction["id"],
        "equation": unquote(reaction["equation"]),
        "family": reaction["family"],
        "process": reaction["process"],
        "verdicts": {k: assessments[k]["verdict"] for k in LAYERS if k in assessments},
        "energy_endpoint_eV": (energy.get("energy_constraint") or {}).get("endpoint_lower_eV"),
        "energy_message": energy.get("message", ""),
        "quantities": quantity_view(index, reaction["id"]),
        "disposition": row.get("disposition", ""),
        "unmet": row.get("unmet_assessments", ""),
    }


def compare_rows(document, refs, selection):
    states = {s["id"]: s for s in document["states"]}
    index = quantity_index(document)
    rows = []
    for ref in refs:
        matches = []
        for reaction in document["reactions"]:
            got = classify(ref, reaction, states)
            if got:
                view = reaction_view(reaction, index, selection)
                matches.append({"level": got[0], "note": got[1], **view})
        matches.sort(key=lambda m: (m["level"] != "included", m["id"]))
        best = matches[0]["level"] if matches else "absent"
        rows.append({"reference": ref["id"], "best": best, "matches": matches})
    return rows


def negative_controls(document, refs, selection):
    """Wrong rows must stay absent; reversed term order must give the same matches."""
    by_id = {r["id"]: r for r in refs}
    wrong = []
    if "ARI-06" in by_id:
        row = copy.deepcopy(by_id["ARI-06"])
        row["id"] = "double ionization"
        row["products"] = [
            {"formula": "Ar", "charge": 2, "count": 1, "state_scope": "ground"},
            {"formula": "Ar", "charge": 0, "count": 1, "state_scope": "ground"},
            {"formula": "e", "charge": -1, "count": 2, "state_scope": "free_electron"},
        ]
        wrong.append(row)
    if "ARN-02" in by_id:
        row = copy.deepcopy(by_id["ARN-02"])
        row["id"] = "ion excitation in a neutral collision"
        row["excited_charge"] = 1
        wrong.append(row)
    if "CF4-01" in by_id:
        row = copy.deepcopy(by_id["CF4-01"])
        row["id"] = "CF3 anion instead of cation"
        row["products"][1]["charge"] = -1
        row["products"][0]["charge"] = 2
        wrong.append(row)
    checks = {
        r["reference"]: r["best"] == "absent" for r in compare_rows(document, wrong, selection)
    }
    original = {r["reference"]: r for r in compare_rows(document, refs, selection)}
    reversed_refs = []
    for ref in refs:
        row = copy.deepcopy(ref)
        row["reactants"].reverse()
        row["products"].reverse()
        reversed_refs.append(row)
    for row in compare_rows(document, reversed_refs, selection):
        base = original[row["reference"]]
        same_ids = [m["id"] for m in row["matches"]] == [m["id"] for m in base["matches"]]
        checks[row["reference"] + " reversed order"] = same_ids and row["best"] == base["best"]
    return checks


def compare_case(run, refs):
    document = export.read(run)
    selection = selection_rows(run)
    generation = document["metadata"]["generation"]
    reactions = document["reactions"]
    summary = {
        "states": len(document["states"]),
        "reactions": len(reactions),
        "families": dict(Counter(r["family"] for r in reactions)),
        "complete": generation["complete"],
        "stop": generation["stop_reason"],
        "delivered": len(document["delivery"]["reaction_ids"]),
        "verdicts": {
            layer: dict(Counter(r["assessments"][layer]["verdict"] for r in reactions))
            for layer in ("state", "thermochemistry", "energy")
        },
    }
    rows = compare_rows(document, refs, selection)
    controls = negative_controls(document, refs, selection)
    states = {s["id"]: s for s in document["states"]}
    by_id = {r["id"]: r for r in reactions}
    controls["all matches start from ground-state reactants"] = all(
        kind(states[t["species"]]) in {"ground", "electron"}
        for row in rows
        for match in row["matches"]
        for t in by_id[match["id"]]["reactants"]
    )
    return summary, rows, controls


def main():
    reference_file, out = Path(sys.argv[1]), Path(sys.argv[2])
    cases = dict(arg.split("=", 1) for arg in sys.argv[3:])
    rows = json.loads(reference_file.read_text(encoding="utf-8"))["reference_channels"]
    result = {}
    for name, run in cases.items():
        # Ar-only outputs cannot contain the CF4 rows.
        scope = rows if "cf4" in name else [r for r in rows if r["input_case"] == "literature_ar"]
        summary, compared, controls = compare_case(run, scope)
        result[name] = {"run": run, "summary": summary, "rows": compared, "controls": controls}
        print(name, summary)
        for row in compared:
            print(" ", row["reference"], row["best"], len(row["matches"]))
        print("  controls passed:", sum(controls.values()), "/", len(controls))
    out.write_text(json.dumps(result, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
