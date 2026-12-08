"""Draw Figure 7: the scientific records created by a configured run and an export.

python docs/figures/source/record_flow.py
"""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from figure_paths import figure_path
from matplotlib.patches import FancyArrowPatch, Polygon

INK, MUTED = "#1D2A31", "#475961"
BLUE, TEAL = "#2B587D", "#155E58"
RULE = "#B8C4C8"


def draw():
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "svg.hashsalt": "reactgen-record-flow",
        }
    )
    width, height = 175, 134
    fig = plt.figure(figsize=(width / 25.4, height / 25.4))
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def text(x, y, label, size=8.3, *, weight="normal", color=INK, mono=False, ha="left"):
        ax.text(
            x,
            y,
            label,
            va="center",
            ha=ha,
            fontsize=size,
            weight=weight,
            color=color,
            family="DejaVu Sans Mono" if mono else "DejaVu Sans",
            linespacing=1.24,
        )

    def rule(x1, x2, y, color=RULE, weight=0.65):
        ax.plot((x1, x2), (y, y), linewidth=weight, color=color, solid_capstyle="butt")

    def route(points, color=INK, *, dashed=False):
        style = (0, (3.3, 2)) if dashed else "solid"
        if len(points) > 2:
            xs, ys = zip(*points[:-1], strict=True)
            ax.plot(xs, ys, linewidth=0.85, color=color, linestyle=style)
        ax.add_patch(
            FancyArrowPatch(
                points[-2],
                points[-1],
                arrowstyle="-|>",
                mutation_scale=7.5,
                color=color,
                linewidth=0.9,
                linestyle=style,
                shrinkA=0,
                shrinkB=0,
            )
        )

    text(4, 6, "Reaction-set data lineage", 14.4, weight="bold")
    text(171, 6.5, "plasma-reactgen", 10, color=MUTED, ha="right")
    rule(4, 171, 12, INK, 0.9)

    text(4, 20, "Study inputs", 10.4, weight="bold")
    text(4, 29, "config.yaml", 9.3, mono=True)
    text(
        4,
        39,
        "Feeds and search limits\nAssessment order and methods\n"
        "Delivery criteria and required data",
    )
    text(4, 54, "Local scientific records", 9.1, weight="bold")
    text(4, 61.8, "Registry or snapshots listed\nin data.initial")
    text(4, 77, "Optional lookup or calculation", 8.9, weight="bold", color=BLUE)
    text(4, 83, "New records for reassessment", color=BLUE)

    # All three sources feed the same analysis. Acquired records are added to the
    # working evidence pool, not written back into the named input files.
    ax.plot([58, 61, 61], [39, 39, 61.8], lw=0.85, color=INK)
    ax.plot([47, 61], [61.8, 61.8], lw=0.85, color=INK)
    route([(52, 82), (65, 82), (65, 51.8)], BLUE, dashed=True)
    route([(61, 51.5), (77, 51.5)])
    text(68.9, 46.8, "rgen run", 7.75, mono=True, ha="center")

    # Folded-paper outline marks the saved scientific result. Its three ruled
    # rows are public YAML keys, not successive screening gates.
    sheet = [(77.6, 18), (164.8, 18), (171, 24.2), (171, 84), (77.6, 84)]
    ax.add_patch(Polygon(sheet, closed=True, fc="#F6F8F8", ec=INK, lw=0.9))
    ax.plot([164.8, 164.8, 171], [18, 24.2, 24.2], lw=0.75, color=INK)
    text(82, 24.2, "Scientific result", 9.1, weight="bold")
    text(82, 31, "candidates/result.yaml", 11.3, mono=True)
    rule(82, 167, 36, INK)
    for y, key, detail in (
        (41.5, "states  /  reactions", "Generated candidates and verdicts from each active layer"),
        (56.9, "quantity_results", "Requested values, conditions, evidence and gaps"),
        (72.4, "delivery", "Decisions after checking criteria and reactant reachability"),
    ):
        text(82, y, key, 9.2, mono=True, color=BLUE)
        text(82, y + 5.8, detail, 8.1)
        if y < 70:
            rule(82, 167, y + 10.5)

    # A saved run can be inspected directly or exported into a separate package.
    ax.plot([122, 122], [84, 90], lw=0.9, color=INK)
    route([(122, 90), (46, 90), (46, 96)])
    route([(122, 90), (143, 90), (143, 96)], TEAL)
    text(148, 92.1, "rgen export", 7.9, mono=True, color=TEAL)
    rule(4, 85, 97, INK, 0.8)
    rule(93, 171, 97, TEAL, 0.8)

    text(4, 103, "Inspect the run", 10.8, weight="bold")
    for y, key, detail in (
        (111.8, "candidates/judgments/*.csv", "Verdicts by layer"),
        (119.2, "selection.csv", "Decision per candidate"),
        (126.6, "delivered/reactions.csv", "Selected equations"),
    ):
        text(4, y, key, 7.8, mono=True)
        text(49, y, detail, 8)
    text(93, 103, "Supply a plasma or thermal-fluid model", 10, weight="bold", color=TEAL)
    text(93, 112, "delivery.yaml", 10, mono=True, color=TEAL)
    text(
        93,
        122,
        "Selected reactions and requested properties\n"
        "Units, conditions, sources and referenced tables",
        8.45,
    )

    for ext, metadata in (("svg", {"Date": None}), ("pdf", {"CreationDate": None}), ("png", {})):
        fig.savefig(figure_path("07_record_flow", ext), dpi=600, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    draw()
