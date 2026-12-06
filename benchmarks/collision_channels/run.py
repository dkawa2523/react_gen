"""Run the gas controls and compare explicit collision pairs with the literature."""

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter
from hashlib import file_digest, sha256
from operator import itemgetter
from pathlib import Path
from time import perf_counter
from xml.etree import ElementTree

from compare import (
    check_discovery_depth,
    compare,
    compare_non_detections,
    conserved,
    entrance_matches,
)

import reactgen
from reactgen import export, yamlio
from reactgen.chemistry import parse_state_id

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SVG = "{http://www.w3.org/2000/svg}"
ENERGY_ASSESSMENTS = {"energy": "Allowed COM energies", "collision": "Incident energy"}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def cli(*arguments):
    return subprocess.run(  # noqa: S603 -- project CLI with a fixed Python executable
        [sys.executable, "-X", "utf8", "-m", "reactgen.cli", *map(str, arguments)],
        cwd=ROOT,
        capture_output=True,
        encoding="utf-8",
        check=False,
    )


def energy_verdict_counts(reactions):
    """Count the intrinsic energy condition and its separate incident-energy test."""
    return {
        layer: dict(Counter(r["assessments"][layer]["verdict"] for r in reactions))
        for layer in ENERGY_ASSESSMENTS
    }


def input_state(written):
    state = parse_state_id(written)
    if state is None:
        raise ValueError(f"Unidentified state in benchmark input: {written}")
    return state.id


def check_feeds(case, document, states, reference_rows):
    """Verify feeds, ordered collision partners and conditions against the copied input."""
    config = yamlio.load(case.read_bytes())
    declared = config["case"]
    seeds = {input_state(s) for s in (*declared["gases"], *declared.get("supplies", []))}
    if seeds != set(document["metadata"]["supply_state_ids"]):
        raise ValueError(f"{case.name}: saved feeds differ from the benchmark input")
    if not reference_rows and any(states[key]["charge"] for key in seeds):
        raise ValueError(f"{case.name}: the neutral-gas control has a charged feed")
    pairs = document["input"]["conditions"]["collision_pairs"]
    (collision,) = (stage for stage in config["assessments"] if stage["layer"] == "collision")
    expected = [
        pair | {role: input_state(pair[role]) for role in ("projectile_state", "target_state")}
        for pair in collision["pairs"]
    ]
    roles = itemgetter("projectile_state", "target_state")
    if sorted(expected, key=roles) != sorted(pairs, key=roles):
        raise ValueError(f"{case.name}: saved collision roles or conditions differ from input")
    entrances = [
        [{"species": key, "n": 1} for key in (pair["projectile_state"], pair["target_state"])]
        for pair in pairs
        if {pair["projectile_state"], pair["target_state"]} <= seeds
    ]
    for ref in reference_rows:
        if not any(entrance_matches(ref, terms, states) for terms in entrances):
            raise ValueError(f"{case.name}: no supplied collision pair for {ref['id']}")
    return seeds


def run_case(case, output, reference_rows, non_detections):
    name = case.stem
    input_sha = digest(case)
    location = output / "results" / name
    started = perf_counter()
    result = cli("analyze", "--input", case, "--out", location)
    seconds = perf_counter() - started
    if result.returncode not in {0, 1} or result.stderr:
        raise ValueError(f"{name}: analysis failed ({result.returncode}): {result.stderr}")
    if digest(case) != input_sha:
        raise ValueError(f"{case}: benchmark input changed during analysis")
    document = export.read(location, verify_views=True)
    generation = document["metadata"]["generation"]
    if result.returncode != int(not generation["complete"]):
        raise ValueError(f"{name}: exit status disagrees with exploration completeness")
    inputs = document["input"]
    if inputs.get("structures") or inputs.get("reactions") or document["scientific_records"]:
        raise ValueError(f"{name}: expected a gas control without reference reactions or evidence")
    states = {state["id"]: state for state in document["states"]}
    seeds = check_feeds(case, document, states, reference_rows)
    reactions = document["reactions"]
    check_discovery_depth(states, reactions, seeds)
    for reaction in reactions:
        if conserved(reaction["reactants"], states) != conserved(reaction["products"], states):
            raise ValueError(f"{name}: element or charge imbalance for {reaction['id']}")
    row = {
        "states": len(states),
        "reactions": len(reactions),
        "families": dict(Counter(r["family"] for r in reactions)),
        "verdict_counts": energy_verdict_counts(reactions),
        "stop": generation["stop_reason"],
        "complete": generation["complete"],
        "supplied_states": sorted(seeds),
        "collision_pairs": inputs.get("conditions", {}).get("collision_pairs", []),
        "input_sha256": input_sha,
        "result_sha256": digest(location / "result.yaml"),
        "seconds": round(seconds, 2),
    }
    row["comparisons"] = [compare(ref, document) for ref in reference_rows]
    for ref in reference_rows:
        if ref["id"] == non_detections["entrance_reference"]:
            row["non_detection_controls"] = compare_non_detections(non_detections, ref, document)
    print(f"{name}: {len(states)} states, {len(reactions)} reactions, {seconds:.1f} s", flush=True)
    return row


def saved_view(output, case, kind, *options):
    destination = output / "views" / (case + "-" + kind)
    directory = output / "results" / case
    result = cli(
        "view", directory, "--scope", "candidates", "--kind", kind, *options, "--out", destination
    )
    if result.returncode or result.stderr:
        raise ValueError(f"{case} {kind}: {result.stderr}")
    return destination


def svg_selection(directory, expected, source_sha):
    (path,) = directory.glob("*.svg")
    root = ElementTree.parse(path).getroot()  # noqa: S314 -- local generated output
    meta = json.loads(root.find(SVG + "metadata").text)
    ids = meta["reaction_ids"]
    if meta["source"] != source_sha or len(ids) != len(expected) or set(ids) != expected:
        raise ValueError(f"{path}: plotted channels disagree with the source selection")
    return path, root, meta


def selected_route(output, case, channel, document, source_sha):
    reaction = next(r for r in document["reactions"] if r["id"] == channel)
    states = {s["id"]: s for s in document["states"]}
    (target,) = (t["species"] for t in reaction["products"] if states[t["species"]]["charge"] == 1)
    directory = saved_view(
        output, case, "reaction-network", "--target", target, "--terminal-reaction", channel
    )
    pathway, root, meta = svg_selection(directory, {channel}, source_sha)
    if meta["route_status"] != "found" or meta["steps"] != {channel: 1}:
        raise ValueError(f"{pathway}: expected a direct reaction of the supplied collision pair")
    if not any(channel in g.get("id", "").split("--") for g in root.iter(SVG + "g")):
        raise ValueError(f"{pathway}: selected channel is absent from drawn Graphviz elements")
    return pathway.relative_to(output).as_posix()


def reference_views(output, cases):
    ar = "literature_ar"
    cf4 = "literature_ar_cf4"
    ar_doc = export.read(output / "results" / ar)
    ions = [r for r in ar_doc["reactions"] if r["family"] == "ion"]
    directory = saved_view(output, ar, "screening-outcomes", "--family", "ion")
    screening, root, _ = svg_selection(
        directory, {r["id"] for r in ions}, cases[ar]["result_sha256"]
    )
    counts = energy_verdict_counts(ions)
    marks = {t.text for t in root.iter(SVG + "title")}
    labels = {
        "pass": "Pass",
        "fail": "Fail",
        "unknown": "Unresolved",
        "not_applicable": "Not applicable",
    }
    for layer, title in ENERGY_ASSESSMENTS.items():
        for value, count in counts[layer].items():
            if f"{title} · {labels[value]}: {count} / {len(ions)}" not in marks:
                raise ValueError(f"{screening}: {layer} verdict count is missing for {value}")
    reference = next(row for row in cases[cf4]["comparisons"] if row["reference"] == "CF4-01")
    doc = export.read(output / "results" / cf4)
    supplied = set(doc["metadata"]["supply_state_ids"])
    matches = set(reference["reaction_ids"])
    direct = sorted(
        r["id"]
        for r in doc["reactions"]
        if r["id"] in matches
        and r["process"] == "dissociative_charge_transfer"
        and all(t["species"] in supplied for t in r["reactants"])
    )
    route = None
    if direct:
        # One explicitly labelled example; the full relation is in the comparison table.
        route = selected_route(output, cf4, direct[0], doc, cases[cf4]["result_sha256"])
    directory = saved_view(output, cf4, "dnt", "--process", "dissociative_charge_transfer")
    channels_file = directory / "dnt_channels.csv"
    with channels_file.open(encoding="utf-8-sig", newline="") as stream:
        channels = list(csv.DictReader(stream))
    ids = {r["reaction_id"] for r in channels}
    # This single-collision reference supplies only ground Ar+ and CF4. Every
    # unrejected dissociative transfer for that binary gas pair belongs in its DNT table.
    eligible = {
        r["id"]
        for r in doc["reactions"]
        if r["process"] == "dissociative_charge_transfer"
        and {(t["species"], t["n"]) for t in r["reactants"]} == {(s, 1) for s in supplied}
        and r["assessments"]["state"]["verdict"] != "fail"
    }
    if ids != eligible or len(ids) != len(channels):
        raise ValueError(
            f"{channels_file}: DNT reactions do not match the selected collision process"
        )
    for case in (ar, cf4):
        if digest(output / "results" / case / "result.yaml") != cases[case]["result_sha256"]:
            raise ValueError(f"{case}: rendering changed the source result")
    return {
        "screening": screening.relative_to(output).as_posix(),
        "verdict_counts": counts,
        "reference_network": route,
        "direct_cf4_01": direct,
        "dnt": channels_file.relative_to(output).as_posix(),
        "dnt_channels": len(channels),
    }


def case_tables(results, views):
    lines = [
        "# Collision-channel benchmark",
        "",
        "| Input | Supplied states | States | Channels | Electron | Ion | Neutral | Exploration |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for name, row in results.items():
        family = row["families"]
        supplied = ", ".join(row["supplied_states"])
        coverage = "Complete" if row["complete"] else "Partial"
        lines.append(
            f"| [{name}](inputs/{name}.yaml) | {supplied} | {row['states']} | {row['reactions']} | "
            f"{family.get('electron', 0)} | {family.get('ion', 0)} | "
            f"{family.get('neutral', 0)} | {coverage} ({row['stop']}) |"
        )
    lines.extend(
        [
            "",
            "## Ar ion channels",
            "",
            "| Assessment | Pass | Fail | Unresolved | Not applicable |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for layer, label in ENERGY_ASSESSMENTS.items():
        counts = views["verdict_counts"][layer]
        lines.append(
            f"| {label} | {counts.get('pass', 0)} | {counts.get('fail', 0)} | "
            f"{counts.get('unknown', 0)} | {counts.get('not_applicable', 0)} |"
        )
    return lines


def write_report(output, results, views, references):
    lines = case_tables(results, views)
    lines.extend(
        [
            "",
            "## Literature comparisons",
            "",
            "[Reference channels and experimental conditions](inputs/channels.json)",
            "",
            "| Reference | Comparison | Matching candidates | Source energy (eV) |",
            "| --- | --- | ---: | --- |",
        ]
    )
    reference_rows = {r["id"]: r for r in references["reference_channels"]}
    optical_ids = set()
    optical_rows = 0
    for row in results.values():
        for match in row["comparisons"]:
            count = len(match["reaction_ids"])
            reference = reference_rows[match["reference"]]
            if "optical_identifier" in reference:
                optical_rows += 1
                optical_ids.update(match["reaction_ids"])
            energy = ""
            if "diagnostic_cm_threshold_eV" in reference:
                energy = f"{reference['diagnostic_cm_threshold_eV']} (CM threshold)"
            if "thermochemical_delta_e_eV" in reference:
                energy = f"{reference['thermochemical_delta_e_eV']} (atomic-F thermochemical)"
            lines.append(f"| {match['reference']} | {match['comparison']} | {count} | {energy} |")
    lines.extend(
        [
            "",
            "Phelps lists center-of-mass collision thresholds. Fisher's thermochemical energies "
            "refer to the specified atomic-F products. The reference quantities and the specified "
            "beam energies describe different physical conditions.",
            "",
            "| Reference | Measured ion signature | Atomic-F path | "
            "Molecular-F alternative (formula / ground-state scope) |",
            "| --- | ---: | ---: | ---: |",
        ]
    )
    cf4 = results["literature_ar_cf4"]
    for match in cf4["comparisons"]:
        alternate = (
            f"{len(match['alternate_neutral_formula_ids'])} / "
            f"{len(match['alternate_neutral_ground_scope_ids'])}"
            if reference_rows[match["reference"]].get("alternate_neutral_products")
            else "—"
        )
        lines.append(
            f"| {match['reference']} | {len(match['ion_signature_ids'])} | "
            f"{len(match['reaction_ids'])} | {alternate} |"
        )
    lines.extend(
        [
            "",
            "| Product ion undetected in Fisher's experiment | Generated candidate signatures |",
            "| --- | ---: |",
        ]
    )
    for label, matches in cf4["non_detection_controls"].items():
        lines.append(f"| {label} | {len(matches)} |")
    lines.extend(
        [
            "",
            references["not_detected_controls"]["interpretation"],
            references["sources"]["F"]["beam_scope"],
        ]
    )
    lines.extend(
        [
            "",
            f"The {optical_rows} optical reference rows correspond to {len(optical_ids)} distinct "
            "generic excitation candidates. Spectral endpoint identity remains unresolved. "
            "CF product-ion matches with atomic-F coproducts are formula hypotheses. "
            "The experiment measured the ion. The neutral final states remain unresolved.",
            "",
            f"[Ar ion collision screening]({views['screening']})",
            (
                f"[CF4-01 example, {views['direct_cf4_01'][0]}]({views['reference_network']})"
                if views["reference_network"]
                else "CF4-01: no directly supplied matching channel"
            ),
            f"[DNT channels ({views['dnt_channels']})]({views['dnt']})",
            "",
            "Balances, discovery depths and plotted IDs were checked against the inputs, "
            "reference and saved reaction lists. Each comparison uses the listed supplies "
            "and exploration limits. This benchmark measures channel-list coverage.",
            "",
        ]
    )
    for source in references["sources"].values():
        lines.append(f"- [{source['citation']}]({source['url']})")
    (output / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    output = parser.parse_args().out.resolve()
    output.mkdir(parents=True)
    inputs = output / "inputs"
    inputs.mkdir()
    source = inputs / "channels.json"
    raw_reference = (HERE / source.name).read_bytes()
    source.write_bytes(raw_reference)
    reference_sha = sha256(raw_reference).hexdigest()
    references = json.loads(raw_reference)
    cases = []
    for original in sorted((HERE / "inputs").glob("*.yaml")):
        case = inputs / original.name
        case.write_bytes(original.read_bytes())
        cases.append(case)
    reference_rows = {case.stem: [] for case in cases}
    for ref in references["reference_channels"]:
        name = ref["input_case"]
        if name not in reference_rows:
            raise ValueError(f"{source.name}: {ref['id']} names a missing input: {name}.yaml")
        reference_rows[name].append(ref)
    results = {
        p.stem: run_case(p, output, reference_rows[p.stem], references["not_detected_controls"])
        for p in cases
    }
    views = reference_views(output, results)
    if digest(source) != reference_sha:
        raise ValueError(f"{source}: saved reference differs from the data used for comparison")
    report = {
        "reactgen_version": reactgen.__version__,
        "result_schema": reactgen.RESULT_SCHEMA_VERSION,
        "python": sys.version,
        "reference_sha256": reference_sha,
        "cases": results,
        "views": views,
    }
    (output / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    write_report(output, results, views, references)
    print(output / "report.md")


if __name__ == "__main__":
    main()
