"""Draw Figure 3: worked examples of the candidate generator and its depth bookkeeping.

    python docs/figures/source/generation.py [--results DIR]

Run with the project Python, Matplotlib and the project's structure extra. Supply
--results DIR to reuse saved analyze results in DIR/{ar,o2,hd}/result.yaml.
"""

import argparse
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import matplotlib.pyplot as plt
import yaml
from figure_paths import ROOT, figure_path, fixed_metadata
from matplotlib.patches import FancyArrowPatch

INK = "#20282B"
BLUE = "#245B80"
RUST = "#9E4D29"
GRAY = "#48555A"
PALE = "#C3CBCD"
CASES = {
    "ar": {
        "case": {"gases": ["Ar"], "supplies": ["e"]},
        "exploration": {
            "processes": ["electron:ionization", "ion:elastic", "neutral:elastic"],
            "limits": {"max_depth": 3},
        },
    },
    "o2": {
        "case": {"gases": ["O2"], "supplies": ["e"]},
        "exploration": {
            "processes": ["electron:dissociation", "electron:dissociative_ionization"],
            "limits": {"max_depth": 1, "max_atoms": 2},
        },
    },
    "hd": {
        "case": {
            "gases": ["H"],
            "supplies": ["H2@v=0,J=0;kind=ground;structure=smiles:[2H][2H]"],
            "structures": {"H": "[1H]"},
        },
        "exploration": {
            "processes": ["neutral:isotope_exchange"],
            "limits": {"max_depth": 1, "max_atoms": 2},
        },
    },
}


def run_cases(folder):
    for key, config in CASES.items():
        path = folder / f"{key}.yaml"
        path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
        command = [sys.executable, "-m", "reactgen.cli", "analyze", "--input", str(path)]
        if key == "ar":
            command.extend(["--evidence", str(ROOT / "registry")])
        command.extend(["--out", str(folder / key)])
        completed = subprocess.run(command, check=False)  # noqa: S603 - fixed local CLI
        # The isotope example deliberately stops with pending work at the depth limit.
        expected_status = 1 if key == "hd" else 0
        if completed.returncode != expected_status:
            raise RuntimeError(
                f"{key} analyze returned {completed.returncode}, expected {expected_status}"
            )


def example_counts(folder):
    def result(key):
        return yaml.safe_load((folder / key / "result.yaml").read_text(encoding="utf-8"))

    ar, oxygen, hydrogen = (result(key) for key in CASES)
    ions = {s["id"] for s in ar["states"] if s["charge"] == 1}
    if ions != {"Ar+@ground", "Ar+@2P1%2F2"} or not ar["metadata"]["generation"]["complete"]:
        raise ValueError("This scheme requires both resolved argon ion levels and scope closure.")
    electron_counts = {
        r["process"]: next(t["n"] for t in r["products"] if t["species"] == "e")
        for r in oxygen["reactions"]
    }
    if electron_counts != {"dissociation": 1, "dissociative_ionization": 2}:
        raise ValueError("Oxygen example does not match the two illustrated charge partitions.")
    (exchange,) = hydrogen["reactions"]
    edits = exchange["transformation"]
    maps = {tuple(t["edits"][0]["atoms"]) for t in edits["alternatives"]}
    if exchange["process"] != "isotope_exchange" or maps != {(1, 2, 3), (1, 3, 2)}:
        raise ValueError("Expected one channel with both exchange maps retained.")
    if hydrogen["metadata"]["generation"]["stop_reason"] != "max_depth=1":
        raise ValueError("Expected an exchange search bounded at depth one.")
    return Counter(r["depth"] for r in ar["reactions"])


def draw(counts, output):
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "reactgen-candidate-generation",
        }
    )
    width, height = 175, 194
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0), frameon=False)
    ax.set_axis_off()

    def txt(x, y, s, *, size=9, align="left", color=INK, bold=False):
        ax.text(
            x,
            y,
            s,
            ha=align,
            va="center",
            fontsize=size,
            weight="bold" if bold else "normal",
            color=color,
        )

    def line(x1, y1, x2, y2, *, color=INK, lw=0.85):
        ax.plot([x1, x2], [y1, y2], color=color, lw=lw, solid_capstyle="butt")

    def arrow(x1, y1, x2, y2, *, color=INK):
        ax.add_patch(
            FancyArrowPatch(
                (x1, y1),
                (x2, y2),
                arrowstyle="-|>",
                shrinkA=0,
                shrinkB=0,
                lw=0.85,
                mutation_scale=8,
                color=color,
            )
        )

    def fork(x1, junction, x2, y, top, bottom):
        line(x1, y, junction, y)
        line(junction, top, junction, bottom)
        for end in [top, bottom]:
            arrow(junction, end, x2, end)

    def panel(y, letter, title):
        if y > 10:
            line(2, y - 6, 172, y - 6, color=PALE, lw=0.55)
        txt(2.5, y, letter, size=12, bold=True)
        txt(9.5, y, title, size=11.1, bold=True)

    draw_examples(counts, txt, line, arrow, fork, panel)
    for kind in ("pdf", "svg", "png"):
        path = figure_path("03_generation", kind, output)
        fig.savefig(path, dpi=600, facecolor="white", metadata=fixed_metadata(kind))
    plt.close(fig)


def draw_examples(counts, txt, line, arrow, fork, panel):
    panel(5, "a", "Product-state enumeration")
    txt(8, 14, "Target", size=8.5, color=GRAY)
    txt(65, 14, "Product inventory", size=8.5, color=GRAY)
    txt(113, 14, "Ionic levels in source records", size=8.5, color=GRAY)
    txt(8, 25, "Ar (¹S₀)", size=13)
    arrow(32, 25, 61, 25)
    txt(46.5, 19.9, "ionization", size=8.3, align="center")
    txt(46.5, 30, "Δq = +1", size=8.3, align="center")
    txt(65, 25, "Ar, q = +1", size=12.2)
    fork(93, 101, 110, 25, 21.4, 31)
    txt(113, 21.4, "Ar⁺ (²P°₃/₂)", size=11.8, color=BLUE)
    txt(113, 31, "Ar⁺ (²P°₁/₂)", size=11.8, color=BLUE)
    txt(150, 21.4, "ground", size=8.4)
    txt(150, 31, "excited", size=8.4)

    panel(43, "b", "Charge-balanced fragmentation")
    txt(8, 52, "Incident pair", size=8.5, color=GRAY)
    txt(57, 52, "Fragments", size=8.5, color=GRAY)
    txt(100, 52, "Charges", size=8.5, color=GRAY)
    txt(134, 52, "Products", size=8.5, color=GRAY)
    txt(8, 64, "e⁻ + O₂", size=13)
    arrow(33, 64, 53, 64)
    txt(43, 59.3, "split", size=8.3, align="center")
    txt(57, 64, "O   |   O", size=12)
    fork(80, 87, 98, 64, 59, 69)
    for y, charges, products in [(59, "(0, 0)", "e⁻ + 2 O"), (69, "(+1, 0)", "2 e⁻ + O⁺ + O")]:
        txt(100, y, charges, size=10.2)
        arrow(118.5, y, 131, y)
        txt(134, y, products, size=11, color=BLUE)
    txt(8, 75.2, "Free-electron count", size=8.2, bold=True)
    txt(
        45, 75.2, r"$n_{\mathrm{out}}=n_{\mathrm{in}}+(Q_{\mathrm{out}}-Q_{\mathrm{in}})/e$", size=9
    )
    txt(101, 75.2, "Q = total heavy-particle charge", size=8.2)

    panel(87, "c", "Bond editing and channel identity")
    txt(8, 95, "Reactants", size=8.5, color=GRAY)
    txt(74, 95, "Product atom maps", size=8.5, color=GRAY)
    txt(143, 95, "Channel", size=8.5, color=GRAY)

    def atom(x, y, symbol, index):
        txt(x, y, symbol, align="center", size=12.5, color=RUST if symbol == "¹H" else INK)
        txt(x, y + 4.1, str(index), align="center", size=8, color=GRAY)

    atom(12, 109.7, "¹H", 1)
    txt(20, 109.7, "+", align="center", size=11)
    atom(28, 109.7, "²H", 2)
    line(32, 109.7, 40, 109.7)
    atom(44, 109.7, "²H", 3)
    fork(50, 58, 69, 109.7, 102.8, 116.6)
    for y, first, second in [(102.8, 2, 3), (116.6, 3, 2)]:
        atom(76, y, "¹H", 1)
        line(80, y, 88, y, color=RUST)
        atom(92, y, "²H", first)
        txt(101, y, "+", align="center", size=11)
        atom(110, y, "²H", second)
        line(116, y, 124, y)
    line(124, 102.8, 124, 116.6)
    arrow(124, 109.7, 139, 109.7)
    txt(143, 109.7, "HD + D", size=12, color=BLUE)
    txt(8, 126, "1, 2, 3 = atom maps", size=8.2)
    txt(74, 126, "Equivalent D sites", size=8.2)
    txt(123, 126, "Internal states unassigned", size=8.2)

    panel(137, "d", "Depth-ordered worklist")
    txt(171, 137, "Channel depth = 1 + max(reactant depths)", size=8.2, align="right")
    for left, right, title, detail in [
        (4, 46, "Take a reachable pair", "Lowest queued depth"),
        (58, 106, "Apply selected rules", "Propose product states"),
        (118, 171, "Resolve channel identity", "Merge repeat or add branch"),
    ]:
        for y in (143, 156):
            line(left, y, right, y, color=GRAY, lw=0.75)
        for x in (left, right):
            line(x, 143, x, 156, color=GRAY, lw=0.75)
        center = (left + right) / 2
        txt(center, 147, title, size=8.4, bold=True, align="center")
        txt(center, 152, detail, size=8.2, align="center")
    arrow(46, 149.5, 58, 149.5)
    arrow(106, 149.5, 118, 149.5)
    line(144.5, 156, 144.5, 163)
    line(144.5, 163, 119, 163)
    txt(85, 163, "Queue eligible pairs for each new state", size=8.4, align="center")
    line(51, 163, 25, 163)
    arrow(25, 163, 25, 156)
    for x, text, detail in [
        (8, "Depth 0", "Ar and e⁻ supplied"),
        (65, "Depth 1", f"{counts[1]} channels · 2 new ionic levels"),
        (130, "Depth 2", f"{counts[2]} ion elastic channels"),
    ]:
        txt(x, 173.5, text, size=9.6, bold=True)
        txt(x, 179.4, detail, size=8.2)
    arrow(42, 173.5, 61, 173.5)
    arrow(105, 173.5, 125, 173.5)
    txt(8, 189.4, "Empty queue → closure for Ar", size=8.2)
    txt(78, 189.4, "Depth cap → pending pairs retained for H + D₂", size=8.2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--out", type=Path, help="write here instead of 03_generation/")
    args = parser.parse_args()
    if args.results:
        draw(example_counts(args.results), args.out)
    else:
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            run_cases(folder)
            draw(example_counts(folder), args.out)


if __name__ == "__main__":
    main()
