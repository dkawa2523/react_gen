"""Independent comparison of a saved reaction list with the literature reference rows."""

import re
from collections import Counter
from fractions import Fraction


def composition(formula):
    if formula == "e":
        return ()
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if "".join(element + count for element, count in parts) != formula:
        raise ValueError(f"unsupported reference formula {formula}")
    return tuple(sorted((element, int(count or 1)) for element, count in parts))


def side_inventory(terms, states=None):
    result = Counter()
    for term in terms:
        if states is None:
            key = composition(term["formula"]), term["charge"]
            count = term["count"]
        else:
            state = states[term["species"]]
            key = tuple(sorted(state["composition"].items())), state["charge"]
            count = term["n"]
        result[key] += Fraction(str(count))
    return result


def conserved(terms, states=None):
    atoms = Counter()
    charge = Fraction(0)
    for (elements, q), count in side_inventory(terms, states).items():
        charge += count * q
        for element, n in elements:
            atoms[element] += count * n
    return atoms, charge


def variants(transform):
    return transform.get("alternatives", [transform])


def ground_scope_matches(reference_terms, actual_terms, states):
    """Require the explicitly represented ground participants, without guessing levels."""
    required = Counter()
    represented = Counter()
    for term in reference_terms:
        if term["state_scope"] in {"ground", "free_electron"}:
            required[(composition(term["formula"]), term["charge"])] += Fraction(str(term["count"]))
    for term in actual_terms:
        state = states[term["species"]]
        if state["phase"] != "gas":
            return False
        if state["id"] == "e" or (
            state["state"]["kind"] == "ground"
            and not re.search(r"\[\d+[A-Z]", state["structure"] or "")
        ):
            represented[(tuple(sorted(state["composition"].items())), state["charge"])] += Fraction(
                str(term["n"])
            )
    return all(represented[key] >= count for key, count in required.items())


def ionization_roles(reaction, states, incident_ion):
    for transform in variants(reaction["transformation"]):
        if transform.get("kind") != "collision_ionization":
            continue
        names = [transform.get(key) for key in ("parent", "product", "collider")]
        if any(name not in states for name in names):
            continue
        parent, product, collider = [states[name] for name in names]
        if parent["composition"] == product["composition"] == collider["composition"] == {
            "Ar": 1
        } and (parent["charge"], product["charge"], collider["charge"]) == (
            0,
            1,
            int(incident_ion),
        ):
            return True
    return False


def charge_swap(reaction, states):
    for transform in variants(reaction["transformation"]):
        if transform.get("kind") != "charge_transfer":
            continue
        incoming = transform.get("partners", ())
        outgoing = transform.get("partner_products", ())
        if len(incoming) != 2 or len(outgoing) != 2:
            continue
        pairs = [(states[a], states[b]) for a, b in zip(incoming, outgoing, strict=True)]
        if (
            {a["id"] for a, _ in pairs} == {t["species"] for t in reaction["reactants"]}
            and {b["id"] for _, b in pairs} == {t["species"] for t in reaction["products"]}
            and all(a["composition"] == b["composition"] for a, b in pairs)
            and sorted((a["charge"], b["charge"]) for a, b in pairs) == [(0, 1), (1, 0)]
        ):
            return True
    return False


def excited_products(reaction, states, charge):
    return [
        states[t["species"]]
        for t in reaction["products"]
        if states[t["species"]]["composition"] == {"Ar": 1}
        and states[t["species"]]["charge"] == charge
        and states[t["species"]]["state"]["kind"] not in {"ground", "composition"}
        and states[t["species"]]["state_axes"]["excitation"] == "electronic"
    ]


def net_products(reaction):
    balance = Counter()
    for side, sign in (("products", 1), ("reactants", -1)):
        for term in reaction[side]:
            balance[term["species"]] += sign * Fraction(str(term["n"]))
    return [state for state, count in balance.items() if count > 0]


def check_discovery_depth(states, reactions, supplies):
    """Reconstruct production layers from positive net products and declared feeds."""
    expected = dict.fromkeys(supplies, 0)
    reactions_by_layer = {}
    for reaction in reactions:
        reactions_by_layer.setdefault(reaction["depth"], []).append(reaction)
    for layer, rows in sorted(reactions_by_layer.items()):
        produced = set()
        for reaction in rows:
            depths = [expected[term["species"]] for term in reaction["reactants"]]
            if 1 + max(depths, default=0) != layer:
                raise ValueError(f"Incorrect discovery layer: {reaction['id']}")
            produced.update(net_products(reaction))
        for state in produced:
            expected.setdefault(state, layer)
    if set(expected) != set(states):
        raise ValueError(
            f"States outside the discovery layers: {sorted(set(states) - set(expected))}"
        )
    for state, depth in expected.items():
        if states[state]["depth"] != depth:
            raise ValueError(f"Incorrect first discovery depth: {state}")


def products_match(reference, reaction, states):
    """Determine which claim the independent evidence lets us compare."""
    process = reference["transformation"]
    if process == "dissociative_charge_transfer":
        return "Formula hypothesis"
    if process == "electronic_excitation":
        excitation = reaction["process"] in {
            "level_transfer",
            "excitation",
            "ion_induced_excitation",
        }
        if excitation and excited_products(reaction, states, reference["excited_charge"]):
            return "Excitation category"
        return None

    participants = (*reaction["reactants"], *reaction["products"])
    if any(states[t["species"]]["identity_scope"] != "state" for t in participants):
        return None
    if process == "elastic":
        matches = reaction["process"] == process and any(
            t.get("kind") == "internal_identity" for t in variants(reaction["transformation"])
        )
    elif process == "resonant_charge_exchange":
        matches = charge_swap(reaction, states)
    elif process == "collision_ionization":
        incident_ion = any(term["charge"] > 0 for term in reference["reactants"])
        matches = reaction["process"] == process and ionization_roles(
            reaction, states, incident_ion
        )
    else:
        raise ValueError(f"Unknown reference transformation: {process}")
    return "Identified roles" if matches else None


def entrance_matches(reference, terms, states):
    return side_inventory(terms, states) == side_inventory(reference["reactants"]) and (
        ground_scope_matches(reference["reactants"], terms, states)
    )


def unmatched_status(reference, states, unexpanded, signatures):
    if signatures:
        return "Ion signature only"
    for event in unexpanded:
        ids = event.get("participants", ())
        if ids and all(s in states for s in ids):
            terms = [{"species": s, "n": 1} for s in ids]
            if entrance_matches(reference, terms, states):
                return "Exploration limited"
    return "Absent in explored set"


def reference_products(reference):
    """Check the reference inventories, including Fisher's optional molecular F coproducts."""
    if conserved(reference["reactants"]) != conserved(reference["products"]):
        raise ValueError(f"Unbalanced reference: {reference['id']}")
    alternate = reference.get("alternate_neutral_products")
    if alternate:
        alternate = [
            t for t in reference["products"] if t["formula"] != "F" or t["charge"] != 0
        ] + alternate
        if conserved(alternate) != conserved(reference["reactants"]):
            raise ValueError(f"Unbalanced alternate coproducts: {reference['id']}")
    return side_inventory(reference["products"]), alternate


def compare(reference, document):
    states = {state["id"]: state for state in document["states"]}
    expected, alternate = reference_products(reference)
    observed = reference.get("observed_ion")
    ion = (tuple(sorted(observed["composition"].items())), observed["charge"]) if observed else None
    matches = []
    signatures = []
    alternative_inventories = []
    alternative_states = []
    status = None
    for reaction in document["reactions"]:
        if not entrance_matches(reference, reaction["reactants"], states):
            continue
        actual = side_inventory(reaction["products"], states)
        if ion and actual[ion] == 1:
            signatures.append(reaction["id"])
        if alternate and actual == side_inventory(alternate):
            alternative_inventories.append(reaction["id"])
            if ground_scope_matches(alternate, reaction["products"], states):
                alternative_states.append(reaction["id"])
        if actual != expected or not ground_scope_matches(
            reference["products"], reaction["products"], states
        ):
            continue
        agreement = products_match(reference, reaction, states)
        if agreement is not None:
            status = agreement
            matches.append(reaction["id"])
    if status is None:
        status = unmatched_status(
            reference, states, document["metadata"]["generation"]["unexpanded"], signatures
        )
    result = {
        "reference": reference["id"],
        "comparison": status,
        "reaction_ids": matches,
    }
    if observed:
        result["ion_signature_ids"] = signatures
        result["alternate_neutral_formula_ids"] = alternative_inventories
        result["alternate_neutral_ground_scope_ids"] = alternative_states
    return result


def compare_non_detections(controls, entrance, document):
    """Count candidate product-ion signatures for the stated beam experiment."""
    states = {s["id"]: s for s in document["states"]}
    ions = {}
    for label in controls["reported_final_ions"]:
        if not label.endswith("+"):
            raise ValueError(f"Unsupported control ion charge: {label}")
        ions[label] = composition(label[:-1]), 1
    matches = {label: [] for label in ions}
    for reaction in document["reactions"]:
        if not entrance_matches(entrance, reaction["reactants"], states):
            continue
        products = side_inventory(reaction["products"], states)
        for label, signature in ions.items():
            if products[signature] > 0:
                matches[label].append(reaction["id"])
    return matches
