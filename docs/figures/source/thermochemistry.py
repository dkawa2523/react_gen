"""Draw Figure 11: standard reaction functions from eight exported H2 deliveries.

python docs/figures/source/thermochemistry.py [--deliveries DIR]
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import yaml
from figure_paths import ROOT, figure_path, fixed_metadata

from reactgen.delivery import read_delivery

CASE = ROOT / "cases/h2_thermochemistry/config.yaml"
STEM = "11_thermochemistry"
# JANAF table H-001, H(g), 0.1 MPa, columns ΔfH° and ΔfG° (kJ/mol of H).
# https://janaf.nist.gov/tables/H-001.html
JANAF = {
    500: (219.254, 192.957),
    1000: (222.248, 165.485),
    1500: (224.836, 136.522),
    2000: (226.898, 106.760),
    2500: (228.518, 76.530),
    3000: (229.790, 46.007),
    3500: (230.776, 15.295),
    4000: (231.509, -15.541),
}
EV_TO_KJ_MOL = 1.602176634e-19 * 6.02214076e23 / 1000


def generate_deliveries(work):
    settings = yaml.safe_load(CASE.read_text(encoding="utf-8"))
    settings["data"]["initial"] = [
        str((CASE.parent / p).resolve()) for p in settings["data"]["initial"]
    ]
    settings["delivery"]["quantities"]["per_reaction"] = ["standard_thermochemistry_pair"]
    cli = [sys.executable, "-m", "reactgen.cli"]
    for temperature in JANAF:
        settings["case"]["thermochemical_reference"]["temperature_K"] = temperature
        config = work / f"h2_{temperature}.yaml"
        config.write_text(yaml.safe_dump(settings, sort_keys=False), encoding="utf-8")
        run = work / f"run_{temperature}"
        for args in (
            ["run", "--config", config, "--out", run],
            ["export", run, "--out", work / f"export_{temperature}"],
        ):
            subprocess.run([*cli, *args], check=True)  # noqa: S603 - fixed local CLI, no shell


def reaction_data(work):
    rows = []
    for temperature, atomic_formation in JANAF.items():
        delivery = read_delivery(work / f"export_{temperature}")
        (reaction,) = delivery["reactions"]
        quantities = delivery["quantities"]
        (pair,) = (
            q
            for q in quantities.values()
            if q["request"]["quantity"] == "standard_thermochemistry_pair"
        )
        point = {"temperature_K": temperature, "standard_pressure_Pa": 100000}
        if (
            pair["status"] != "available"
            or pair["conditions"] != point
            or pair["thermal_basis"]["model"] != "NASA7"
            or pair["request"]["target"] != reaction["id"]
        ):
            raise ValueError(f"Expected a selected NASA7 pair at {point}")
        coefficients = {s["target"]: s["coefficient"] for s in pair["thermal_basis"]["states"]}
        states = [s for s in delivery["states"] if s["id"] in coefficients]
        stoichiometry = sorted((coefficients[s["id"]], s["composition"]) for s in states)
        if stoichiometry != [(-1, {"H": 2}), (2, {"H": 1})] or any(
            s["charge"] != 0 or s["phase"] != "gas" or s["state"]["kind"] != "ground"
            for s in states
        ):
            raise ValueError("Expected neutral ground-state H₂(g) → 2 H(g)")
        values = [quantities[pair["components"][k]] for k in ("enthalpy", "gibbs")]
        if any(q["unit"] != "eV" or q["status"] != "available" for q in values):
            raise ValueError("Expected two available components in eV per reaction")
        h, g = [q["value"] * EV_TO_KJ_MOL for q in values]
        ref_h, ref_g = [2 * value for value in atomic_formation]
        rows.append((temperature, h, g, ref_h, ref_g))
    return rows


def draw(rows, out):
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-thermochemistry",
            "pdf.fonttype": 42,
            "text.color": "#212B34",
            "axes.labelcolor": "#212B34",
            "axes.edgecolor": "#212B34",
            "axes.linewidth": 0.7,
            "xtick.color": "#212B34",
            "ytick.color": "#212B34",
            "axes.unicode_minus": True,
        }
    )
    fig, (quantities, diff) = plt.subplots(
        1, 2, figsize=(175 / 25.4, 82 / 25.4), gridspec_kw={"width_ratios": [1.22, 1]}
    )
    fig.subplots_adjust(left=0.102, right=0.98, top=0.82, bottom=0.20, wspace=0.48)
    temps, h, g, jh, jg = zip(*rows, strict=True)
    style = (
        (h, jh, "#27649A", "o", "-", "ΔᵣH°"),
        (g, jg, "#00796B", "s", "--", "ΔᵣG°"),
    )
    for values, reference, color, marker, line, label in style:
        residual = [v - r for v, r in zip(values, reference, strict=True)]
        for ax, y in ((quantities, values), (diff, residual)):
            ax.plot(
                temps,
                y,
                color=color,
                marker=marker,
                ls=line,
                lw=1.3,
                ms=4.0,
                mfc="white" if marker == "s" else color,
                mew=1.0,
                label=label,
            )
    for ax, title, letter in (
        (quantities, "H₂(g) → 2 H(g)", "a"),
        (diff, "Comparison with JANAF", "b"),
    ):
        ax.set_title(title, loc="left", fontsize=10, pad=12)
        ax.text(
            -0.20 if ax is quantities else -0.28,
            1.09,
            letter,
            transform=ax.transAxes,
            weight="bold",
            fontsize=12,
        )
        ax.set_xlabel("Temperature (K)", labelpad=6)
        ax.set_xlim(350, 4160)
        ax.set_xticks((1000, 2000, 3000, 4000))
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3, width=0.7, pad=3)
        ax.axhline(0, lw=0.65, color="#A0A7AD", zorder=0)
    quantities.set_ylabel("Standard reaction quantity (kJ mol⁻¹)")
    quantities.set_ylim(-60, 520)
    quantities.set_yticks([0, 100, 200, 300, 400, 500])
    quantities.text(
        0.98, 1.075, "p° = 1 bar", transform=quantities.transAxes, ha="right", fontsize=8.5
    )
    quantities.legend(loc="lower left", bbox_to_anchor=(0, 0.24), frameon=False, borderaxespad=0.35)
    diff.set_ylabel("Calculated \N{MINUS SIGN} JANAF (kJ mol⁻¹)")
    diff.set_ylim(-0.062, 0.085)
    diff.set_yticks([-0.05, -0.025, 0, 0.025, 0.05, 0.075])
    for ext in ("svg", "pdf", "png"):
        path = figure_path(STEM, ext, out)
        fig.savefig(path, dpi=600, facecolor="white", metadata=fixed_metadata(ext))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--deliveries", type=Path, help="Read existing export_500 … export_4000 directories"
    )
    parser.add_argument("--out", type=Path, help=f"write here instead of {STEM}/")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        work = args.deliveries or Path(temp)
        if not args.deliveries:
            generate_deliveries(work)
        rows = reaction_data(work)
    table_path = figure_path(STEM, "csv", args.out)
    with table_path.open("w", newline="", encoding="utf-8") as stream:
        table = csv.writer(stream)
        table.writerow(
            (
                "temperature_K",
                "delta_h_kJ_mol",
                "delta_g_kJ_mol",
                "JANAF_delta_h_kJ_mol",
                "JANAF_delta_g_kJ_mol",
            )
        )
        table.writerows(rows)
    draw(rows, args.out)


if __name__ == "__main__":
    main()
