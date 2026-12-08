"""Draw Figure 8: the hydrogen workflow from a fresh public run and its exported dataset.

python docs/figures/source/hydrogen_trace.py
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import yaml

mpl.use("Agg")
import matplotlib.pyplot as plt
from figure_paths import ROOT, figure_path
from matplotlib.ticker import FixedLocator, NullLocator

from reactgen.delivery import read_delivery

CONFIG = ROOT / "cases/h_mixed/config.yaml"
MM = 25.4
WIDTH, HEIGHT = 175, 131
INK, MUTED, RULE = "#19252a", "#43555b", "#b2bfc2"
IONIZATION, PALE = "#0b5b70", "#e7f2f3"


def read_example(run_dir, handoff_dir):
    result = yaml.safe_load((run_dir / "candidates/result.yaml").read_text(encoding="utf-8"))
    handoff = read_delivery(handoff_dir)
    with (run_dir / "selection.csv").open(encoding="utf-8-sig", newline="") as stream:
        selection = {row["id"]: row["disposition"] for row in csv.DictReader(stream)}
    channels = sorted(result["reactions"], key=lambda r: (r["family"], r["id"]))
    delivered = {r["id"] for r in handoff["reactions"]}
    if {key for key, status in selection.items() if status == "delivered"} != delivered:
        raise ValueError("Selection and exported reactions differ.")
    if len(channels) != 4 or set(selection) != {r["id"] for r in channels}:
        raise ValueError("This layout covers the complete four-channel hydrogen example.")
    (target,) = [r for r in channels if (r["family"], r["process"]) == ("electron", "ionization")]
    (hydrogen,) = [s for s in handoff["supply_state_ids"] if s.startswith("H@ground")]
    if set(handoff["supply_state_ids"]) != {hydrogen, "e"}:
        raise ValueError("Expected neutral ground-state atomic hydrogen and electrons as feeds.")
    names = {hydrogen: "H", "H+@ground": "H⁺", "e": "e⁻"}
    points = read_cross_section(handoff, handoff_dir, target["id"])
    return channels, target, delivered, names, result["input"]["limits"]["max_depth"], points


def read_cross_section(handoff, handoff_dir, target_id):
    (sigma,) = [
        q
        for q in handoff["quantities"].values()
        if (q["request"]["quantity"], q["request"]["target"]) == ("cross_section", target_id)
    ]
    curve = sigma["curve"]
    if (
        curve["id"] != "iaea_collisiondb:D108105:cross_section"
        or (curve["axis_unit"], curve["unit"]) != ("eV", "m2")
        or curve["validity"]["unit"] != "eV"
        or sigma["status"] != "available"
    ):
        raise ValueError("Expected the reviewed CollisionDB D108105 table in eV and m².")
    points = []
    with (handoff_dir / curve["asset"]["path"]).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            energy = float(row["energy_eV"])
            if curve["validity"]["minimum"] <= energy <= curve["validity"]["maximum"]:
                points.append((energy, float(row["cross_section_m2"]) * 1e21))

    return points


def verdict(page, x, y, status):
    if status not in ("pass", "unknown"):
        raise ValueError(f"Unexpected example verdict: {status}")
    page.scatter(
        [x],
        [y],
        marker="o",
        s=22,
        linewidths=0.95,
        edgecolors=INK,
        facecolors=INK if status == "pass" else "white",
        zorder=2,
    )


def cross_section_plot(fig, points):
    graph = fig.add_axes((102 / WIDTH, (HEIGHT - 110) / HEIGHT, 65 / WIDTH, 27 / HEIGHT))
    graph.set_xscale("log")
    graph.plot(*zip(*points, strict=True), color=IONIZATION, linewidth=1.4)
    graph.set_xlim(10, 100_000)
    graph.set_ylim(0, 7)
    graph.xaxis.set_major_locator(FixedLocator([10, 100, 1000, 10000, 100000]))
    graph.xaxis.set_minor_locator(NullLocator())
    graph.set_yticks([0, 2, 4, 6])
    graph.tick_params(which="major", width=0.7, length=2.8, pad=2, labelsize=7.7)
    for edge in ("top", "right"):
        graph.spines[edge].set_visible(False)
    for edge in ("bottom", "left"):
        graph.spines[edge].set_linewidth(0.7)
        graph.spines[edge].set_color(INK)
    graph.set_xlabel("Electron energy (eV)", fontsize=8.4, labelpad=2)
    graph.set_ylabel("Ionization cross section\n(10⁻²¹ m²)", fontsize=8.1, labelpad=3)


def draw(run_dir, handoff_dir, output):
    channels, target, delivered, names, depth, points = read_example(run_dir, handoff_dir)

    def equation_side(terms):
        return " + ".join(
            (f"{term['n']:g} " if term["n"] != 1 else "") + names[term["species"]] for term in terms
        )

    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "mathtext.fontset": "dejavusans",
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-h-trace",
        }
    )
    fig = plt.figure(figsize=(WIDTH / MM, HEIGHT / MM))
    page = fig.add_axes((0, 0, 1, 1), xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    page.set_axis_off()

    def label(x, y, s, size=8.5, *, bold=False, color=INK, align="left", mono=False):
        return page.text(
            x,
            y,
            s,
            va="center",
            ha=align,
            color=color,
            fontsize=size,
            fontfamily="DejaVu Sans Mono" if mono else "DejaVu Sans",
            fontweight="bold" if bold else "regular",
            linespacing=1.2,
        )

    def rule(x0, x1, y, color=RULE, weight=0.65):
        page.plot((x0, x1), (y, y), color=color, lw=weight, solid_capstyle="butt")

    label(4, 7, "a", 10.8, bold=True)
    label(11, 7, "Hydrogen reaction set", 12.5, bold=True)
    label(171, 7, "rgen run", 8.1, align="right", color=MUTED, mono=True)
    rule(4, 171, 12, INK, 0.8)
    label(4, 20, "Feed and search", 8.8, bold=True)
    label(4, 31, "H(1s) + e⁻", 13)
    label(4, 41, "Electron ionization\nIon / neutral elastic", 8.3)
    label(4, 52, f"Depth limit  {depth}", 8.3)
    label(4, 58, "Local registry", 8.3)
    page.annotate(
        "",
        xy=(38.4, 40),
        xytext=(32, 40),
        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": 0.9},
    )

    label(40, 20, "All candidate channels", 8.8, bold=True)
    centers = (102, 122, 143)
    claims = ("conservation", "energy", "reaction_evidence")
    for x, title in zip(
        centers, ("Element / charge\nbalance", "Intrinsic\nenergy", "Channel\nsupport"), strict=True
    ):
        label(x, 19.3, title, 8.1, align="center")
    label(169, 20, "Selected", 8.1, align="right", bold=True)
    rule(40, 171, 25, INK)
    for i, r in enumerate(channels):
        y = 30 + 8.0 * i
        highlight = r["id"] == target["id"]
        if highlight:
            page.add_patch(
                plt.Rectangle((39.3, y - 3.65), 132, 7.3, facecolor=PALE, edgecolor="none")
            )
        eq = equation_side(r["reactants"]) + "  →  " + equation_side(r["products"])
        label(40.2, y, eq, 9, color=IONIZATION if highlight else INK, bold=highlight)
        for x, claim in zip(centers, claims, strict=True):
            verdict(page, x, y, r["assessments"][claim]["verdict"])
        label(166.5, y, "Yes" if r["id"] in delivered else "No", 8.4, align="right")
    rule(40, 171, 59)
    label(40, 64.6, "Three assessment results shown", 8.0, color=MUTED)
    verdict(page, 107, 64.6, "pass")
    label(110, 64.6, "Pass", 8.0)
    verdict(page, 125, 64.6, "unknown")
    label(128, 64.6, "Undetermined", 8.0)

    label(4, 74, "b", 10.8, bold=True)
    label(11, 74, "Ionization channel in the model input", 11.6, bold=True)
    label(171, 74, "rgen export", 8.1, align="right", color=MUTED, mono=True)
    rule(4, 171, 79, INK, 0.8)
    eq = equation_side(target["reactants"]) + "  →  " + equation_side(target["products"])
    label(4, 86, eq, 11.7, color=IONIZATION, bold=True)
    label(4, 94.5, "Saved run", 8.5, bold=True)
    label(4, 100, "candidates/result.yaml", 7.9, mono=True)
    label(4, 105.3, "selection.csv", 7.9, mono=True)
    label(4, 112.5, f"Model handoff  ·  {len(delivered)} reactions", 8.5, bold=True)
    label(4, 118.5, "delivery.yaml + assets/*.csv", 7.9, mono=True)
    cross_section_plot(fig, points)
    label(
        4,
        126.5,
        "Janev & Smith (1993), IAEA CollisionDB D108105 · CC BY 4.0 · "
        "tabulated fit converted from cm² to m²",
        7.3,
        color=MUTED,
    )

    for fmt, meta in (("pdf", {"CreationDate": None}), ("svg", {"Date": None}), ("png", None)):
        path = figure_path("08_hydrogen_trace", fmt, output)
        fig.savefig(path, dpi=600, facecolor="white", metadata=meta)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write here instead of 08_hydrogen_trace/")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        run_dir, handoff_dir = Path(temp) / "run", Path(temp) / "handoff"
        cli = [sys.executable, "-m", "reactgen.cli"]
        subprocess.run([*cli, "run", "--config", CONFIG, "--out", run_dir], check=True)  # noqa: S603
        subprocess.run([*cli, "export", run_dir, "--out", handoff_dir], check=True)  # noqa: S603
        draw(run_dir, handoff_dir, args.out)


if __name__ == "__main__":
    main()
