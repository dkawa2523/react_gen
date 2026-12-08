"""Draw Figure 10: the Ar example from a completed cases/ar/assessment_flow.yaml run.

    python docs/figures/source/argon_channels.py RUN_DIRECTORY [--out DIRECTORY]

Requires plasma-reactgen, Matplotlib, and Node.js with the project's bundled Graphviz.
"""

import argparse
import json
import shutil
import subprocess
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from figure_paths import figure_path
from matplotlib.patches import PathPatch, Polygon, Rectangle
from matplotlib.path import Path as Curve

from reactgen.export import read_artifact
from reactgen.figures import __file__ as figures_module

INK, BLUE, TEAL, ORANGE = "#212B34", "#27649A", "#00796B", "#AB571C"
MUTED, RULE = "#46545F", "#A7B2B8"
NAMES = {"Ar@ground": "Ar", "e": "e⁻", "Ar+@ground": "Ar⁺", "Ar+@2P1%2F2": "Ar⁺*"}
STATE_ORDER = tuple(NAMES)


def participant_label(side):
    terms = sorted(side, key=lambda entry: STATE_ORDER.index(entry["species"]))
    return " + ".join(
        (f"{entry['n']:g} " if entry["n"] != 1 else "") + NAMES[entry["species"]] for entry in terms
    )


def layout(edges, node_width, stack, target):
    # Graphviz routes complete reactant/product multisets; identical sides share a node.
    labels = list(dict.fromkeys(label for pair in edges for label in pair))
    ids = {label: f"n{i}" for i, label in enumerate(labels)}
    lines = [
        "digraph { rankdir=LR; ranksep=.27; nodesep=.17; ordering=out;",
        f'node [shape=box,fixedsize=true,label="",width={node_width},height=.24];',
        "edge [arrowsize=.60];",
    ]
    if stack:
        lines.append("{rank=same; " + ";".join(ids.values()) + "}")
    for left, right in edges:
        lines.append(f"{ids[left]}:e -> {ids[right]}:{'e' if left == right else 'w'};")
    graph = "\n".join([*lines, "}"])
    viz_file = Path(figures_module).with_name("web") / "viz.js"
    js = (
        "const fs=require('node:fs');"
        "require(process.argv[1]).instance().then(v=>"
        "process.stdout.write(v.renderString(fs.readFileSync(0,'utf8'),{format:'json'})));"
    )
    node = shutil.which("node")
    if node is None:
        raise RuntimeError("Install Node.js to render the bundled Graphviz layouts.")
    doc = json.loads(
        subprocess.run(  # noqa: S603 -- fixed script, DOT passed only on stdin
            [node, "-e", js, str(viz_file)],
            input=graph,
            capture_output=True,
            text=True,
            check=True,
            encoding="utf-8",
        ).stdout
    )
    x, y, width, height = target
    _, _, xmax, ymax = map(float, doc["bb"].split(","))
    scale = min(width / xmax, height / ymax)
    y += (height - ymax * scale) / 2

    def point(xy):
        return (x + xy[0] * scale, y + (ymax - xy[1]) * scale)

    return labels, doc, scale, point


def draw_channels(ax, edges, box_width, stack, area, color):
    labels, graph, scale, point = layout(edges, box_width, stack, area)
    for edge in graph["edges"]:
        knots = next(op["points"] for op in edge["_draw_"] if op["op"] == "b")
        ax.add_patch(
            PathPatch(
                Curve(list(map(point, knots)), [Curve.MOVETO] + [Curve.CURVE4] * (len(knots) - 1)),
                fill=False,
                edgecolor=color,
                linewidth=1.15,
            )
        )
        head = next(op["points"] for op in edge["_hdraw_"] if op["op"] == "P")
        ax.add_patch(Polygon(list(map(point, head)), color=color, lw=0.3))
    for node in graph["objects"]:
        if "pos" not in node:  # subgraph used to align independent elastic channels
            continue
        cx, cy = point(tuple(map(float, node["pos"].split(","))))
        width, height = (72 * scale * float(node[key]) for key in ("width", "height"))
        ax.add_patch(
            Rectangle(
                (cx - width / 2, cy - height / 2),
                width,
                height,
                facecolor="white",
                edgecolor=INK,
                linewidth=0.7,
            )
        )
        ax.text(cx, cy, labels[int(node["name"][1:])], ha="center", va="center", fontsize=8.2)


def reaction_groups(data):
    reactions = data["reactions"]
    if (
        set(data["metadata"]["supply_state_ids"]) != {"Ar@ground", "e"}
        or set(data["delivery"]["reaction_ids"]) != {row["id"] for row in reactions}
        or not data["metadata"]["generation"]["complete"]
    ):
        raise ValueError("The published example depicts a complete, fully delivered Ar/e run.")
    grouped = {"electron": [], "neutral": [], "ion_atomic": [], "ion_ionic": []}
    for row in reactions:
        family, process, depth = row["family"], row["process"], row["depth"]
        left, right = (participant_label(row[key]) for key in ("reactants", "products"))
        if (family, process, depth) == ("electron", "ionization", 1):
            grouped["electron"].append((left, right))
        elif (family, process, depth) == ("neutral", "elastic", 1) and left == right:
            grouped["neutral"].append((left, right))
        elif (family, process, depth) == ("ion", "elastic", 2) and left == right:
            with_atom = any(term["species"] == "Ar@ground" for term in row["reactants"])
            grouped["ion_atomic" if with_atom else "ion_ionic"].append((left, right))
        else:
            raise ValueError(f"Channel outside the published panel's scope: {row['id']}")
    return grouped


def ionization_energies(data, run):
    (requirement,) = [
        data["quantity_results"][key]
        for key in data["delivery"]["independent_keys"]
        if data["quantity_results"][key]["request"]
        == {
            "target": "Ar@ground",
            "related_state": "Ar+@ground",
            "quantity": "ionization_energy_eV",
        }
    ]
    methods = requirement["method_results"]
    (provider,) = [p for p in run["providers"] if p["operation"] == "compute.endpoints"]
    model = provider["job"]["payload"]["job"]["model"]
    (reference,) = methods["reference"]["selected_record_refs"]
    (record,) = [
        rec
        for state in data["states"]
        for rec in state["evidence"]["records"]
        if rec.get("record_ref") == reference
    ]
    citation = record["properties"]["ionization_energy_eV"]["source"]
    if (
        not citation.startswith("NIST ASD")
        or requirement["selected_method"] != "reference"
        or any(
            methods[key]["unit"] != "eV" or methods[key]["status"] != "available"
            for key in ("reference", "calculation")
        )
    ):
        raise ValueError(
            "The panel requires a selected ASD reference and a qualified endpoint calculation."
        )
    basis = model["basis"].replace("pvdz", "pVDZ")
    return (
        f"{model['method'].upper()}/{basis}",
        [float(methods[method]["value"]) for method in ("reference", "calculation")],
    )


def draw(run_directory, output):
    artifact = read_artifact(run_directory)
    if not artifact.run or artifact.run["status"] != "complete":
        raise ValueError("Pass the completed example run directory, including its run.yaml.")
    grouped = reaction_groups(artifact.payload)
    method_title, values = ionization_energies(artifact.payload, artifact.run)
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-argon",
            "pdf.fonttype": 42,
            "axes.unicode_minus": False,
        }
    )
    width, height = 175, 110
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0), frameon=False)
    ax.set_axis_off()

    def label(x, y, value, size=9, **style):
        ax.text(x, y, value, va="center", fontsize=size, **style)

    def panel(y, letter, title):
        label(2.0, y, letter, 12, weight="bold")
        label(9.0, y, title, 11.2, weight="bold")

    panel(5, "a", "Argon reaction channels")
    for left, right, depth in [(9, 84, 1), (91, 172, 2)]:
        label(left, 14, f"Depth {depth}", 9.5, weight="bold")
        ax.plot([left, right], [17.5] * 2, color=RULE, lw=0.6)
    label(9, 23, "Electron-impact ionization", color=BLUE)
    label(9, 47, "Neutral elastic scattering", color=TEAL)
    label(91, 23, "Elastic ion collisions", color=ORANGE)
    draw_channels(ax, sorted(grouped["electron"]), 0.98, False, (9, 26.5, 73, 17.5), BLUE)
    draw_channels(ax, grouped["neutral"], 0.90, False, (9, 51, 37, 7.5), TEAL)
    draw_channels(ax, sorted(grouped["ion_atomic"]), 0.95, True, (91, 29, 34, 22), ORANGE)
    draw_channels(ax, sorted(grouped["ion_ionic"]), 0.99, True, (133, 29, 36, 33.5), ORANGE)
    label(9, 65, "Ar⁺ = Ar⁺(²P°₃/₂)      Ar⁺* = Ar⁺(²P°₁/₂)", 8, color=MUTED)
    panel(76, "b", "Ground-state Ar ionization energy")

    # This is a point comparison; an offset energy scale does not encode a bar length.
    px0, px1 = 69.5, 168.0
    step = 0.5
    lo = step * (int(min(values) / step) - 1)
    hi = step * (int(max(values) / step) + 1)

    def x_pos(value):
        return px0 + (value - lo) / (hi - lo) * (px1 - px0)

    for i in range(round((hi - lo) / step) + 1):
        value = lo + step * i
        x = x_pos(value)
        ax.plot([x, x], [81, 100.3], color="#D8DEE0", lw=0.55)
        label(x, 103, f"{value:.1f}", 8, ha="center")
    for y, method, color, marker, value in zip(
        [84, 94],
        ["NIST ASD (selected)", method_title],
        [TEAL, BLUE],
        ["o", "D"],
        values,
        strict=True,
    ):
        label(9, y, method, 8.5)
        ax.plot(x_pos(value), y, marker=marker, markersize=6, color=color, zorder=3)
        align_left = x_pos(value) < px1 - 20
        label(
            x_pos(value) + (3 if align_left else -3),
            y,
            f"{value:.3f}",
            8.2,
            ha="left" if align_left else "right",
            color=color,
            weight="bold",
        )
    ax.plot([px0, px1], [99, 99], color=INK, lw=0.65)
    label((px0 + px1) / 2, 108, "Ionization energy (eV)", 8.5, ha="center")
    for ext in ("svg", "pdf", "png"):
        metadata = (
            {"Date": None} if ext == "svg" else {"CreationDate": None} if ext == "pdf" else None
        )
        fig.savefig(figure_path("10_argon_channels", ext, output), dpi=600, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--out", type=Path, help="write here instead of 10_argon_channels/")
    args = parser.parse_args()
    draw(args.run_directory, args.out)
