"""Draw Figure 9: hydrogen assessment outcomes from two public reactgen runs.

    python docs/figures/source/assessment_results.py [--runs DIR]

Run with the project's Python and Matplotlib installed. By default, build both
results in a temporary directory. --runs reads existing mixed/ and h2/ runs.
"""

import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml
from figure_paths import ROOT, figure_path, fixed_metadata

INK = "#212B34"
TEAL = "#00796B"
GRAY = "#65727A"
RULE = "#B6BFC2"
ORANGE = "#AB571C"

# Rows are individual saved propositions, including the base thermal quantity
# and the separately requested finite-temperature quantities.
ROWS = (
    ("State", "Participant identity", "identity"),
    ("", "Existence support", "state"),
    ("", "Ground-anion binding", "electron_binding"),
    ("Equation*", "Element and charge balance", "conservation"),
    ("", "Equation consistency", "consistency"),
    ("Thermochemistry", "Common-reference ΔH", "thermochemistry"),
    ("", "Standard ΔH°(T)", "standard_enthalpy"),
    ("", "Standard ΔG°(T)", "standard_gibbs"),
    ("Energy", "Intrinsic energy balance", "energy"),
    ("", "Process-specific relation", "energy_relation"),
    ("Reaction evidence", "Channel support", "reaction_evidence"),
    ("Collision", "Incident-energy condition", "collision"),
    ("Cross section", "Cross-section availability", "cross_section"),
    ("Rate coefficient", "Rate-coefficient availability", "rate_coefficient"),
)


def generate_runs(directory):
    mixed_path = ROOT / "cases/h_mixed/config.yaml"
    mixed = yaml.safe_load(mixed_path.read_text(encoding="utf-8"))
    # Make paths independent of the directory used for this temporary input.
    mixed["data"]["initial"] = [
        str((mixed_path.parent / entry).resolve()) for entry in mixed["data"]["initial"]
    ]
    mixed["assessments"]["append"].extend(
        [{"layer": "cross_section"}, {"layer": "rate_coefficient"}]
    )
    configured = directory / "mixed.yaml"
    configured.write_text(yaml.safe_dump(mixed), encoding="utf-8")
    for name, config in (
        ("mixed", configured),
        ("h2", ROOT / "cases/h2_thermochemistry/config.yaml"),
    ):
        subprocess.run(  # noqa: S603 - fixed CLI command, paths passed as separate arguments
            [
                sys.executable,
                "-m",
                "reactgen.cli",
                "run",
                "--config",
                str(config),
                "--out",
                str(directory / name),
            ],
            cwd=ROOT,
            check=True,
        )


def hydrogen_label(state):
    if state["state"]["kind"] == "electron":
        return "e⁻"
    key = (tuple(state["composition"].items()), state["charge"], state["state"]["kind"])
    return {
        ((("H", 1),), 0, "ground"): "H",
        ((("H", 1),), 1, "ground"): "H⁺",
        ((("H", 2),), 0, "ground"): "H₂",
    }[key]


def read_columns(run):
    data = yaml.safe_load((run / "candidates/result.yaml").read_text(encoding="utf-8"))
    species = {s["id"]: hydrogen_label(s) for s in data["states"]}
    columns = []
    for reaction in data["reactions"]:
        labels = []
        for participant in reaction["reactants"]:
            if participant["n"] not in (1, 2):
                raise ValueError("This example requires one or two incoming particles")
            labels.extend([species[participant["species"]]] * int(participant["n"]))
        # Electron comes first, then ion, then neutral. Elastic pairs are ordered
        # by the number of incoming protons, followed by inelastic channels.
        labels.sort(key=("e⁻", "H⁺", "H", "H₂").index)
        columns.append((reaction["process"], labels, reaction["assessments"]))
    columns.sort(key=lambda c: (c[0] != "elastic", c[1].count("H⁺"), c[1]))
    return columns


def mark(ax, x, y, verdict):
    style = {
        "pass": {"marker": "o", "ms": 5.7, "mec": TEAL, "mfc": TEAL, "mew": 0.65},
        "unknown": {"marker": "o", "ms": 5.5, "mec": ORANGE, "mfc": "white", "mew": 1.08},
        "not_applicable": {"marker": "_", "ms": 5.8, "mec": GRAY, "mew": 1.08},
        "not_evaluated": {"marker": ".", "ms": 2.5, "mec": GRAY, "mfc": GRAY, "mew": 0.45},
        "fail": {"marker": "x", "ms": 5.1, "mec": INK, "mew": 1.10},
    }[verdict]
    ax.plot(x, y, ls="none", **style)


def case_columns(directory):
    mixed, h2 = (read_columns(directory / name) for name in ("mixed", "h2"))
    if len(mixed) != 4 or len(h2) != 1:
        raise ValueError("The illustrated cases require four H channels and one H₂ channel")
    return mixed + h2


def render(directory, output):
    columns = case_columns(directory)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7.7,
            "text.color": INK,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-assessments",
            "pdf.fonttype": 42,
        }
    )
    width, height = 175, 121
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.axis("off")
    stage_x, proposition_x = 3.9, 34.3
    xs = [86.7, 105.0, 123.3, 141.6, 162.2]

    def label(x, y, value, **style):
        ax.text(x, y, value, va="center", **style)

    def rule(x1, x2, y, color=RULE, linewidth=0.6, **style):
        ax.plot([x1, x2], [y, y], color=color, lw=linewidth, **style)

    label((xs[0] + xs[3]) / 2, 5.2, "H + e⁻ feed", ha="center", weight="bold", fontsize=9)
    label(xs[4], 5.2, "H₂ feed", ha="center", weight="bold", fontsize=9)
    rule(78.7, 149.6, 8.6, color=INK, linewidth=0.75)
    rule(153.1, 171.2, 8.6, color=INK, linewidth=0.75)
    for x, (process, incoming, _) in zip(xs, columns, strict=True):
        label(x, 13.0, " + ".join(incoming), ha="center", weight="bold")
        label(x, 17.6, process.capitalize(), ha="center", fontsize=7.1)
    label(stage_x, 17.6, "Stage", weight="bold")
    label(proposition_x, 17.6, "Proposition", weight="bold")
    rule(3.5, 171.2, 21.0, color=INK, linewidth=0.85)

    # A heavier boundary separates the three optional stages. Internal lines
    # indicate stage groupings, not an order of elimination.
    centers = [25.1, 30.6, 36.1, 42.6, 48.1, 54.6, 60.1, 65.6, 72.1, 77.6, 84.1, 92.1, 97.7, 103.3]
    for y in (39.35, 51.35, 68.85, 80.85):
        rule(3.5, 171.2, y, linewidth=0.45)
    rule(3.5, 171.2, 88.2, color=INK, linewidth=0.65, ls=(0, (3.5, 2)))
    ax.plot([151.4, 151.4], [21, 107.0], color=RULE, lw=0.55)
    seen = set()
    for (stage, proposition, key), y in zip(ROWS, centers, strict=True):
        label(stage_x, y, stage, weight="bold", fontsize=7.4)
        label(proposition_x, y, proposition, fontsize=7.5)
        for x, (_, _, assessments) in zip(xs, columns, strict=True):
            verdict = assessments[key]["verdict"] if key in assessments else "not_evaluated"
            mark(ax, x, y, verdict)
            seen.add(verdict)
    rule(3.5, 171.2, 107.2, color=INK, linewidth=0.8)
    entries = [
        ("pass", "Satisfied"),
        ("unknown", "Unresolved"),
        ("fail", "Failed"),
        ("not_applicable", "Not applicable"),
        ("not_evaluated", "Not evaluated"),
    ]
    x = 6.5
    for verdict, legend in entries:
        if verdict in seen:
            mark(ax, x, 112.1, verdict)
            label(x + 2.7, 112.1, legend, fontsize=7.2)
            x += {"pass": 22, "unknown": 25, "fail": 20, "not_applicable": 31, "not_evaluated": 31}[
                verdict
            ]
    label(stage_x, 117.3, "* Always checked", fontsize=7.2, color=GRAY)
    rule(34.3, 42.9, 117.3, color=INK, ls=(0, (3.5, 2)))
    label(44.8, 117.3, "Optional stages below dashed line", fontsize=7.2, color=GRAY)
    for extension in ("svg", "pdf", "png"):
        metadata = fixed_metadata(extension)
        path = figure_path("09_assessment_results", extension, output)
        fig.savefig(path, dpi=600, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, help="Read existing mixed/ and h2/ run directories")
    parser.add_argument("--out", type=Path, help="write here instead of 09_assessment_results/")
    args = parser.parse_args()
    if args.runs:
        render(args.runs, args.out)
    else:
        with TemporaryDirectory(prefix="reactgen-fig2-") as work:
            generate_runs(Path(work))
            render(Path(work), args.out)
