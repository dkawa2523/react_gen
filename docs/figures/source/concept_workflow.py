"""Draw Figure 1 (hydrogen examples) and Figure 2 (system workflow) at publication width.

python docs/figures/source/concept_workflow.py [--figure concept|workflow|both]
"""

import argparse
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from figure_paths import ROOT, figure_path
from matplotlib.patches import FancyArrowPatch, Rectangle

INK, GRAY, LIGHT = "#20282B", "#4B5559", "#ACB5B6"
BLUE, TEAL = "#245B80", "#13716A"


def run_examples(work):
    cli = [sys.executable, "-m", "reactgen.cli"]

    def run(*args):
        subprocess.run([*cli, *args], check=True)  # noqa: S603 - fixed project CLI arguments

    for case in ("h_mixed", "h2_thermochemistry"):
        run("run", "--config", ROOT / f"cases/{case}/config.yaml", "--out", work / case)
        run("export", work / case, "--out", work / f"delivery_{case}")


def paper(height):
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.4,
            "text.color": INK,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "hydrogen-schemes",
            "mathtext.fontset": "dejavusans",
        }
    )
    fig = plt.figure(figsize=(175 / 25.4, height / 25.4))
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 175), ylim=(height, 0))
    ax.set_axis_off()
    return fig, ax


def txt(ax, x, y, value, size=8.5, *, bold=False, color=INK, ha="left"):
    return ax.text(
        x,
        y,
        value,
        fontsize=size,
        va="center",
        ha=ha,
        color=color,
        fontweight="bold" if bold else "normal",
        linespacing=1.32,
    )


def line(ax, x1, y1, x2, y2, color=LIGHT, lw=0.6, **kwargs):
    ax.plot([x1, x2], [y1, y2], color=color, lw=lw, solid_capstyle="butt", **kwargs)


def arr(ax, x1, y1, x2, y2, color=INK):
    ax.add_patch(
        FancyArrowPatch(
            (x1, y1),
            (x2, y2),
            arrowstyle="-|>",
            mutation_scale=8,
            linewidth=0.85,
            color=color,
            shrinkA=0,
            shrinkB=0,
        )
    )


def save(fig, output, stem):
    for ext in ("svg", "pdf", "png"):
        metadata = (
            {"Date": None} if ext == "svg" else {"CreationDate": None} if ext == "pdf" else None
        )
        path = figure_path(stem, ext, output)
        fig.savefig(path, dpi=600, metadata=metadata, facecolor="white")
    plt.close(fig)


def quantity(data, name):
    (matched,) = [q for q in data["quantities"].values() if q["request"]["quantity"] == name]
    if matched["status"] != "available":
        raise ValueError(f"{name} was not available")
    return matched


def abstract(work, output):
    from reactgen.delivery import read_delivery
    from reactgen.units import AVOGADRO, JOULE_PER_EV

    plasma = work / "delivery_h_mixed"
    mixed = read_delivery(plasma)
    thermal = read_delivery(work / "delivery_h2_thermochemistry")
    families = Counter((r["family"], r["process"]) for r in mixed["reactions"])
    if families != {
        ("electron", "ionization"): 1,
        ("ion", "elastic"): 2,
        ("neutral", "elastic"): 1,
    }:
        raise ValueError("The illustrated hydrogen selection has changed")
    sigma = quantity(mixed, "cross_section")["curve"]
    if sigma["id"] != "iaea_collisiondb:D108105:cross_section" or sigma["unit"] != "m2":
        raise ValueError("Expected the D108105 cross-section table in SI units")
    with (plasma / sigma["asset"]["path"]).open(encoding="utf-8", newline="") as stream:
        rows = [
            (float(r["energy_eV"]), float(r["cross_section_m2"])) for r in csv.DictReader(stream)
        ]
    points = [min(rows, key=lambda row: abs(row[0] - energy)) for energy in (20, 100, 1000)]
    h = quantity(thermal, "delta_h_standard_eV")
    if (
        h["unit"] != "eV"
        or h["conditions"]["delta_h_standard_temperature_K"] != 500
        or (h["conditions"]["delta_h_standard_reference_pressure_Pa"] != 100000)
    ):
        raise ValueError("Expected standard reaction enthalpy at 500 K and 1 bar")
    enthalpy = h["value"] * JOULE_PER_EV * AVOGADRO / 1000
    fig, ax = paper(102)
    for x, end, title in (
        (4, 32, "Feed"),
        (39, 108, "Reaction channels"),
        (116, 171, "Qualified model data"),
    ):
        txt(ax, x, 5, title, 10, bold=True)
        line(ax, x, 9, end, 9, INK, 0.8)

    txt(ax, 4, 17, "a", 11, bold=True)
    txt(ax, 10, 17, "Atomic gas", 8.4, bold=True)
    txt(ax, 5, 29, "H(1s)", 13)
    txt(ax, 5, 36, "+ e⁻", 12)
    arr(ax, 26, 31, 37, 31)
    txt(ax, 40, 18, "Electron-impact ionization", 8.5, color=BLUE)
    txt(ax, 40, 28, "e⁻ + H   →   H⁺ + 2 e⁻", 12.8)
    txt(ax, 40, 39, "Elastic scattering", 8.5, color=GRAY)
    for x, width, pair in ((48, 16, "H + H"), (71.5, 17, "H⁺ + H"), (97, 20, "H⁺ + H⁺")):
        txt(ax, x, 46.5, pair, 9, ha="center")
        ax.add_patch(Rectangle((x - width / 2, 43), width, 7, fill=False, lw=0.65, edgecolor=GRAY))
        ax.add_patch(
            FancyArrowPatch(
                (x - 3, 50),
                (x + 3, 50),
                connectionstyle="arc3,rad=1.05",
                arrowstyle="-|>",
                mutation_scale=6.8,
                linewidth=0.75,
                shrinkA=0,
                shrinkB=0,
                color=GRAY,
            )
        )
    arr(ax, 98, 28, 112, 28, color=BLUE)
    txt(ax, 116, 17, "Ionization cross section", 9, bold=True)
    txt(ax, 120, 25, "E (eV)", 8.3)
    txt(ax, 146, 25, "\N{GREEK SMALL LETTER SIGMA} (10⁻²¹ m²)", 8.3, ha="center")
    line(ax, 116, 29, 170, 29, GRAY)
    for i, (e, s) in enumerate(points):
        txt(ax, 130, 34 + i * 5.5, f"{e:g}", 8.3, ha="right")
        txt(ax, 160, 34 + i * 5.5, f"{s * 1e21:.3g}", 8.3, ha="right")
    txt(ax, 116, 52, "CollisionDB D108105", 8, color=BLUE)
    line(ax, 4, 58.5, 171, 58.5)

    txt(ax, 4, 66, "b", 11, bold=True)
    txt(ax, 10, 66, "Molecular gas", 8.4, bold=True)
    txt(ax, 4, 81, "H", 13)
    line(ax, 9, 81, 16, 81, INK, 1.2)
    txt(ax, 17, 81, "H", 13)
    arr(ax, 26, 81, 37, 81)
    txt(ax, 40, 68.5, "Specified net dissociation", 8.5, color=TEAL)
    txt(ax, 40, 81, "H₂(g)   →   2 H(g)", 12.8)
    txt(ax, 40, 92, "T = 500 K,   p° = 1 bar", 9)
    arr(ax, 98, 81, 112, 81, color=TEAL)
    txt(ax, 116, 66, "Standard reaction enthalpy", 9, bold=True)
    line(ax, 117, 94, 129, 94, INK, 1.25)
    line(ax, 153, 75, 169, 75, INK, 1.25)
    line(ax, 129, 94, 151, 94, LIGHT, 0.65, linestyle="--")
    line(ax, 143, 75, 153, 75, LIGHT, 0.65, linestyle="--")
    arr(ax, 144, 94, 144, 75, color=TEAL)
    txt(ax, 117, 98.5, "H₂", 8.3)
    txt(ax, 156, 71.8, "2 H", 8.3)
    txt(ax, 147, 84, f"+{enthalpy:.1f}", 9.4, bold=True, color=TEAL)
    txt(ax, 147, 89, "kJ mol⁻¹", 8.2, color=TEAL)
    save(fig, output, "01_concept")


def workflow(output):
    """Show the run boundary and the transformations inside it at two scales."""
    fig, ax = paper(119)
    green, cloud, edge = "#146759", "#edf5f2", "#516769"
    ink = "#18292c"

    def file_mark(x, y, color):
        # Folded corner denotes a file outside the execution boundary.
        shape = [
            (x, y),
            (x + 4.3, y),
            (x + 6.7, y + 2.4),
            (x + 6.7, y + 8.4),
            (x, y + 8.4),
            (x, y),
            (x + 4.3, y),
        ]
        ax.plot(*zip(*shape, strict=True), color=color, linewidth=0.85)
        ax.plot([x + 4.3, x + 4.3, x + 6.7], [y, y + 2.4, y + 2.4], color=color, lw=0.75)
        for dy in (4.3, 6.2):
            line(ax, x + 1.2, y + dy, x + 5.2, y + dy, color)

    def code(x, y, label, color=GRAY):
        ax.text(x, y, label, va="center", fontfamily="DejaVu Sans Mono", fontsize=8, color=color)

    def optional_arrow(x, y0, y1):
        ax.add_patch(
            FancyArrowPatch(
                (x, y0),
                (x, y1),
                arrowstyle="-|>",
                mutation_scale=8,
                color=BLUE,
                lw=0.9,
                linestyle=(0, (3, 2)),
                shrinkA=0,
                shrinkB=0,
            )
        )

    txt(ax, 3, 5, "a", 11.5, bold=True)
    txt(ax, 10, 5, "Plasma reaction-set construction", 12.5, bold=True)
    line(ax, 3, 10, 172, 10, ink, 0.85)

    file_mark(4, 15, edge)
    txt(ax, 13.5, 17, "Study definition", 9.8, bold=True)
    code(13.5, 23, "config.yaml")
    txt(ax, 4, 31, "Feeds, search limits,\nchecks and delivery criteria", 8.4)
    file_mark(4, 41.5, edge)
    txt(ax, 13.5, 43.4, "Local records", 9.6, bold=True)
    txt(ax, 13.5, 49.2, "Registry or snapshots", 8.4)

    ax.add_patch(Rectangle((53, 20.5), 53, 24, lw=1.15, ec=green, fc=cloud))
    txt(ax, 79.5, 27.3, "plasma-reactgen", 13, ha="center", bold=True, color=green)
    txt(ax, 79.5, 37.5, "Reaction-set assembly (b)", 8.6, ha="center")
    for start, end, height in ((41, 52, 23), (46.3, 52, 43.4)):
        arr(ax, start, height, end, height, ink)
    arr(ax, 106.5, 26, 120, 26, ink)
    code(106.8, 21.7, "rgen run")

    # Opposite paths distinguish requests from the data returned for reassessment.
    optional_arrow(62, 44.7, 54.6)
    optional_arrow(97, 55.2, 44.8)
    txt(ax, 64.5, 50, "Request", 8, color=BLUE)
    txt(ax, 94.4, 50, "Records", 8, ha="right", color=BLUE)
    txt(ax, 79.5, 58.8, "DB lookup or calculation", 9, ha="center", color=BLUE, bold=True)
    txt(ax, 79.5, 64.3, "When configured", 8, ha="center", color=BLUE)

    file_mark(121.6, 15, edge)
    txt(ax, 131.1, 17.2, "Saved analysis", 9.8, bold=True)
    code(131.1, 23, "candidates/result.yaml")
    txt(ax, 122, 31.2, "All candidates and their evidence", 8.3)
    arr(ax, 125, 35, 125, 44, green)
    code(129, 39.4, "rgen export", green)
    file_mark(121.6, 46, green)
    txt(ax, 131.1, 48, "Model inputs", 9.8, color=green, bold=True)
    code(131.1, 54, "delivery.yaml", green)
    txt(ax, 122, 62, "Selected reactions and properties\nfor plasma or thermal-fluid models", 8.1)

    line(ax, 3, 71, 172, 71, ink, 0.8)
    txt(ax, 3, 76.8, "b", 11.5, bold=True)
    txt(ax, 10, 76.8, "Inside the run", 10.6, bold=True)

    # The arrow labels name operations. Labels below the spine name data objects.
    xs = (18, 61, 108, 154)
    for x in xs:
        ax.plot(x, 88.5, marker="o", ms=5, mfc="white", mec=edge, mew=1.15)
    for x0, x1, verb, setting in zip(
        xs[:-1],
        xs[1:],
        ("Enumerate", "Assess all", "Select"),
        ("exploration", "assessments", "delivery"),
        strict=True,
    ):
        arr(ax, x0 + 2.3, 88.5, x1 - 2.3, 88.5, edge)
        txt(ax, (x0 + x1) / 2, 84, verb, 8.7, ha="center", color=green, bold=True)
        ax.text(
            (x0 + x1) / 2,
            92.8,
            setting,
            va="center",
            ha="center",
            fontfamily="DejaVu Sans Mono",
            fontsize=7.9,
            color=GRAY,
        )
    for x, title, details in (
        (xs[0], "Supplied states", "Gas and other\nfeed particles"),
        (xs[1], "Candidates", "Directed equations, states\nand stoichiometry"),
        (xs[2], "Assessed channels", "Verdicts, properties\nand missing evidence"),
        (xs[3], "Reachable set", "All reactants reachable\nwithin the selected set"),
    ):
        txt(ax, x, 100.5, title, 9, ha="center", bold=True)
        txt(ax, x, 110, details, 8.3, ha="center")
    save(fig, output, "02_system_workflow")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", choices=("concept", "workflow", "both"), default="both")
    parser.add_argument("--results", type=Path, help="Reuse the two exported hydrogen deliveries")
    parser.add_argument("--out", type=Path, help="write here instead of the numbered folders")
    args = parser.parse_args()
    if args.figure in ("concept", "both"):
        with TemporaryDirectory() as temp:
            work = args.results or Path(temp)
            if not args.results:
                run_examples(work)
            abstract(work, args.out)
    if args.figure in ("workflow", "both"):
        workflow(args.out)


if __name__ == "__main__":
    main()
