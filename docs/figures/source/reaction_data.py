"""Draw Figure 6: three record-assessment routes for electron-impact ionization of H(1s).

    python docs/figures/source/reaction_data.py

The plotted table is IAEA CollisionDB D108105 (Janev and Smith, IAEA-APID-4,
1993, section 1.2.1, pp. 28-29), CC BY 4.0. The registry converted cm² to
m². Only tabulated samples within the source's validity interval are drawn.
"""

import argparse
import csv
import hashlib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml
from figure_paths import ROOT, figure_path, fixed_metadata
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import NullLocator

REGISTRY = ROOT / "registry"
INK, BLUE, TEAL, RUST, GREY = "#20282B", "#245B80", "#13716A", "#9E4D29", "#546268"


def ionization_table():
    record = yaml.safe_load((REGISTRY / "reactions/electron/e__H.yaml").read_text(encoding="utf-8"))
    channel = next(c for c in record["channels"] if c["id"] == "e_H_ionization_IAEA_APID4")
    data = next(
        d
        for d in channel["data"]["datasets"]
        if d["id"] == "iaea_collisiondb:D108105:cross_section"
    )
    asset = REGISTRY / data["asset"]["path"]
    if (
        data["unit"] != "m2"
        or data["independent_variable"] != "electron_energy"
        or data["validity"]["unit"] != "eV"
    ):
        raise ValueError(
            "The axes require electron energy in eV and ionization cross section in m²"
        )
    if hashlib.sha256(asset.read_bytes()).hexdigest() != data["asset"]["sha256"]:
        raise ValueError("The source table differs from its registry record")
    lo, hi = (data["validity"][k] for k in ("minimum", "maximum"))
    with asset.open(encoding="utf-8", newline="") as stream:
        rows = [
            (float(r["energy_eV"]), float(r["cross_section_m2"])) for r in csv.DictReader(stream)
        ]
    return [(energy, sigma) for energy, sigma in rows if lo <= energy <= hi]


def render(output):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-scheme6",
        }
    )
    width, height = 175, 119
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")

    def txt(x, y, text, size=8.5, **style):
        ax.text(x, y, text, fontsize=size, va="center", linespacing=1.20, **style)

    def arrow(x0, y0, x1, y1, color=INK, dashed=False):
        ax.add_patch(
            FancyArrowPatch(
                (x0, y0),
                (x1, y1),
                arrowstyle="-|>",
                mutation_scale=8,
                lw=0.85,
                linestyle=(0, (3, 2)) if dashed else "solid",
                shrinkA=0,
                shrinkB=0,
                color=color,
            )
        )

    def line(xs, ys, color=INK, dashed=False, lw=0.8):
        ax.plot(
            xs,
            ys,
            color=color,
            lw=lw,
            ls=(0, (3, 2)) if dashed else "solid",
            solid_capstyle="butt",
            dash_capstyle="butt",
        )

    def title(x, y, letter, heading):
        txt(x, y, letter, 11.5, weight="bold")
        txt(x + 6.6, y, heading, 10.5, weight="bold")

    # The top register tests a source assertion independently of its numeric data.
    title(3, 5.3, "a", "Reaction evidence")
    txt(3, 18.2, "e⁻ + H(1s) → H⁺ + 2e⁻", 11.3)
    txt(3, 24.6, "Electron-impact ionization", color=GREY)
    arrow(50.5, 18.2, 57.0, 18.2)
    txt(60, 15.6, "Match the local assertion", weight="bold")
    txt(60, 22.5, "States, stoichiometry, process", color=GREY)
    line([105, 109, 109], [18.2, 18.2, 12.4], color=TEAL)
    arrow(109, 12.4, 114, 12.4, TEAL)
    line([109, 109], [18.2, 25.0], color=GREY, dashed=True)
    arrow(109, 25.0, 114, 25.0, GREY, dashed=True)
    txt(116, 12.4, "Reviewed match", color=TEAL)
    txt(116, 25.0, "Absent or conflicting", color=GREY)
    txt(172.5, 12.4, "Supported", weight="bold", ha="right", color=TEAL)
    txt(172.5, 25.0, "Unresolved", ha="right", color=GREY)
    line([3, 172], [32.5, 32.5], color="#899499", lw=0.6)

    # Plot the actual selected source object beside the decision for its use.
    title(3, 39.2, "b", "Cross section")
    txt(3, 48.7, "Channel records")
    arrow(28, 48.7, 34.5, 48.7)
    txt(37, 48.7, "Check observable, units and range")
    line([54, 54], [52, 55.2])
    line([54, 18], [55.2, 55.2], color=GREY, dashed=True)
    arrow(18, 55.2, 18, 59.4, GREY, dashed=True)
    txt(18, 62.8, "No record", ha="center", color=GREY)
    txt(18, 67.5, "Unresolved", ha="center", color=GREY)
    line([54, 63], [55.2, 55.2], color=TEAL)
    arrow(63, 55.2, 63, 59.4, TEAL)
    txt(63, 62.8, "Qualified table", ha="center", color=TEAL)
    txt(63, 67.5, "Curve available", ha="center", color=TEAL, weight="bold")

    curve = fig.add_axes([17.5 / width, (height - 105.8) / height, 61.6 / width, 32.7 / height])
    energies, sigma = zip(*ionization_table(), strict=True)
    curve.loglog(energies, sigma, color=BLUE, lw=1.4)
    curve.set(xlim=(10, 135000), ylim=(1e-23, 1e-20))
    curve.set_xticks([10, 100, 1000, 10000, 100000], labels=["10¹", "10²", "10³", "10⁴", "10⁵"])
    curve.set_yticks([1e-23, 1e-22, 1e-21, 1e-20], labels=["10⁻²³", "10⁻²²", "10⁻²¹", "10⁻²⁰"])
    curve.xaxis.set_minor_locator(NullLocator())
    curve.yaxis.set_minor_locator(NullLocator())
    curve.set_xlabel("Electron energy (eV)", labelpad=1.6)
    curve.set_ylabel("σ (m²)", labelpad=2)  # noqa: RUF001 - cross-section symbol
    curve.tick_params(axis="both", labelsize=8.0, length=2.3, pad=2)
    curve.spines[["right", "top"]].set_visible(False)
    curve.text(
        0.97,
        0.94,
        "IAEA D108105",
        transform=curve.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        color=BLUE,
    )

    # Only the lower route applies to this example. No rate is fabricated.
    title(91, 39.2, "c", "Rate coefficient")
    txt(94, 48.7, "Which quantity does the local record supply?", weight="bold")
    line([95, 95], [53.0, 60.8])
    arrow(95, 60.8, 100.0, 60.8, GREY, dashed=True)
    txt(102.7, 60.8, "Direct rate law", weight="bold", color=GREY)
    txt(102.7, 67.2, "Check order, units and conditions.", color=GREY)
    txt(102.7, 73.1, "Evaluate k where applicable.", color=GREY)
    line([95, 95], [61.9, 86.6], color=RUST)
    arrow(95, 86.6, 100, 86.6, RUST)
    txt(102.7, 86.6, "Cross section only", color=RUST, weight="bold")
    txt(102.7, 94.1, "k = ∫ σ(E) v(E) f(E) dE", size=10.6)  # noqa: RUF001 - cross section
    txt(102.7, 102.4, "Requires an energy distribution", color=GREY)
    txt(102.7, 107.4, "and a separate integration.", color=GREY)
    txt(102.7, 114.5, "Rate coefficient unresolved", color=RUST, weight="bold")

    credit = (
        "Curve: IAEA CollisionDB D108105, https://db-amdis.org/collisiondb/datasets/108105/, "
        "CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Based on Janev and Smith, "
        "IAEA-APID-4 (1993), section 1.2.1. Sampled fit converted from cm2 to m2 and "
        "displayed over its tabulated range within the stated validity interval."
    )
    for extension in ("svg", "pdf", "png"):
        metadata = fixed_metadata(
            extension, **{"Subject" if extension == "pdf" else "Description": credit}
        )
        path = figure_path("06_reaction_data", extension, output)
        fig.savefig(path, dpi=600, facecolor="white", metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write here instead of 06_reaction_data/")
    render(parser.parse_args().out)
