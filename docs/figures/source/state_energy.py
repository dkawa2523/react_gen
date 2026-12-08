"""Draw Figure 4 (state and balance) and Figure 5 (energy) at 175 mm print width.

python docs/figures/source/state_energy.py
"""
# ruff: noqa: RUF001 -- The labels use typographic minus signs and en dashes.

import matplotlib as mpl
import matplotlib.pyplot as plt
from figure_paths import figure_path, fixed_metadata
from matplotlib.patches import FancyArrowPatch

INK = "#20282B"
BLUE = "#245B80"
RUST = "#9E4D29"
TEAL = "#13716A"
MUTED = "#526169"
RULE = "#B3BEC0"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "text.color": INK,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "reactgen-physical-schemes",
        "mathtext.fontset": "dejavusans",
    }
)


def sheet(height):
    fig = plt.figure(figsize=(175 / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 175), ylim=(height, 0))
    ax.axis("off")
    return fig, ax


def label(ax, x, y, s, *, size=8.3, color=INK, bold=False, align="left"):
    ax.text(
        x,
        y,
        s,
        fontsize=size,
        color=color,
        weight="bold" if bold else "normal",
        ha=align,
        va="center",
        linespacing=1.3,
    )


def line(ax, x1, y1, x2, y2, *, color=RULE, width=0.65, style="-"):
    ax.plot(
        [x1, x2], [y1, y2], color=color, lw=width, ls=style, solid_capstyle="butt", clip_on=False
    )


def arrow(ax, x1, y1, x2, y2, *, color=INK):
    ax.add_patch(
        FancyArrowPatch(
            (x1, y1),
            (x2, y2),
            arrowstyle="-|>",
            mutation_scale=7.5,
            linewidth=0.85,
            shrinkA=0,
            shrinkB=0,
            color=color,
        )
    )


def panel(ax, y, letter, title, note):
    label(ax, 4, y, letter, bold=True, size=12.2)
    label(ax, 12, y, title, bold=True, size=10.8)
    label(ax, 171, y, note, color=MUTED, align="right")


def save(fig, stem):
    for ext in ("svg", "pdf", "png"):
        fig.savefig(figure_path(stem, ext), dpi=600, metadata=fixed_metadata(ext))
    plt.close(fig)


def state_and_balance():
    fig, ax = sheet(182)
    ax.set_ylim(144, -38)
    panel(ax, -32, "a", "State identity and evidence", "State layer")
    label(ax, 5, -21, "Match local records", bold=True)
    label(ax, 5, -12, "Available → use record")
    label(ax, 5, -2, "Required field missing")
    line(ax, 40, -2, 44, -2, color=INK)
    line(ax, 44, -12, 44, -2, color=INK)
    arrow(ax, 44, -12, 50, -12)
    arrow(ax, 44, -2, 50, -2)
    label(ax, 53, -21, "Lookup if configured", bold=True)
    label(ax, 53, -12, "NIST ASD · atomic terms and levels")
    label(ax, 53, -1, "PubChem · structure of an identified\nneutral ground-state gas species")
    line(ax, 110, -12, 115, -12)
    line(ax, 110, -2, 115, -2)
    line(ax, 115, -12, 115, -2)
    arrow(ax, 115, -7, 124, -7)
    label(ax, 128, -21, "New record", bold=True)
    label(ax, 128, -7, "Recheck target and\nevidence scope")
    line(ax, 5, 7, 170, 7)
    label(ax, 5, 17, "Participant", bold=True)
    label(ax, 62, 17, "Identity", bold=True)
    label(ax, 121, 17, "Existence", bold=True)
    label(ax, 5, 26, "Ar(1s₅)", size=13)
    arrow(ax, 39, 26, 55, 26)
    label(ax, 62, 26, "Ar I · 4s · J = 2, odd", color=BLUE)
    arrow(ax, 100, 26, 114, 26)
    label(ax, 121, 26, "Supported by Ar I level record", color=TEAL)
    label(ax, 5, 35, "Formula, charge, any structure\nAlways checked")
    label(ax, 62, 35, "Ambiguous isomer or level\n→ unresolved identity")
    label(ax, 121, 35, "No qualifying record\n→ unresolved support")
    line(ax, 5, 44, 170, 44)
    label(ax, 5, 50, "Ground monoanions", bold=True)
    arrow(ax, 39, 50, 47, 50)
    label(ax, 50, 50, "Neutral–anion pair + binding evidence")
    arrow(ax, 107, 50, 117, 50)
    label(ax, 121, 50, "Bound / unbound / unresolved")

    line(ax, 4, 57, 171, 57, color=INK, width=0.8)
    panel(ax, 64, "b", "Conservation", "Always checked")
    label(ax, 5, 74, "Gas-phase excitation", bold=True)
    label(ax, 5, 84, "e⁻ + Ar(¹S₀)  →  e⁻ + Ar(1s₅)", size=10.4)
    arrow(ax, 62, 84, 74, 84)
    label(ax, 79, 74, "Inventory", bold=True)
    label(ax, 112, 74, "In", bold=True, align="center")
    label(ax, 129, 74, "Out", bold=True, align="center")
    line(ax, 79, 78, 134, 78)
    label(ax, 79, 82, "Ar nuclei")
    label(ax, 79, 89, "Charge / e")
    for x in (112, 129):
        label(ax, x, 82, "1", align="center")
        label(ax, x, 89, "−1", align="center")
    arrow(ax, 137, 85, 145, 85)
    label(ax, 148, 85, "Balanced", bold=True, color=TEAL)
    label(ax, 5, 98, "Inventory mismatch → fails", color=RUST)
    label(ax, 79, 98, "Ambiguous isotope balance → unresolved")

    line(ax, 4, 105, 171, 105, color=INK, width=0.8)
    panel(ax, 112, "c", "Equation consistency", "Always checked")
    for y, state in ((123, "Ar(1s₅)"), (136, "Ar(¹S₀)")):
        label(ax, 5, y, state)
        line(ax, 22, y, 45, y, color=INK, width=1.0)
    arrow(ax, 35, 135.5, 35, 123.5, color=BLUE)
    label(ax, 49, 124, "Match the process", bold=True)
    label(ax, 49, 134, "One electron on each side\nSame Ar nucleus and charge")
    arrow(ax, 100, 131, 109, 131)
    label(ax, 113, 124, "Check the level change", bold=True)
    label(ax, 113, 132, "Δε > 0 → direction consistent", color=TEAL)
    label(ax, 113, 139, "Δε ≤ 0 → direction contradicted", color=RUST)
    save(fig, "04_state_balance")


def energies():
    fig, ax = sheet(169)
    ax.set_ylim(161, -8)
    panel(ax, -2, "a", "Thermochemistry", "Gas-phase example")
    label(ax, 5, 9, "H₂(g)  →  2 H(g)", size=12.2)
    label(ax, 62, 9, "Common-reference formation enthalpies")
    arrow(ax, 125, 9, 138, 9)
    label(ax, 142, 9, "Reaction ΔH")
    line(ax, 5, 15, 171, 15)
    label(ax, 5, 21, "Point methods", bold=True)
    label(ax, 5, 29, "Reference  ·  NASA7 functions")
    label(ax, 5, 36, "Calculation  ·  RRHO state points")
    line(ax, 54, 29, 58, 29)
    line(ax, 54, 36, 58, 36)
    line(ax, 58, 29, 58, 36)
    arrow(ax, 58, 32.5, 63, 32.5)
    label(ax, 66, 21, "Evaluate each method", bold=True)
    label(ax, 66, 29, "ΔᵣX° = 2 X°(H) − X°(H₂)")
    label(ax, 66, 36, "X = H, G  at  T, p°")
    arrow(ax, 106, 32.5, 115, 32.5)
    label(ax, 118, 21, "Adopt each quantity", bold=True)
    label(ax, 118, 29, "Reference, calculation or either")
    label(ax, 118, 36, "Keep both method outcomes")
    label(ax, 5, 46, "Paired delivery", bold=True)
    arrow(ax, 32, 46, 38, 46)
    label(ax, 41, 46, "Same states, stoichiometry, T, p°, reference basis and thermal model")
    label(ax, 41, 54, "Incompatible reference or model → individual values only", color=RUST)

    line(ax, 4, 61, 171, 61, color=INK, width=0.8)
    panel(ax, 68, "b", "Intrinsic energy balance", "No incident energy required")
    label(ax, 5, 79, "e⁻ + Ar(¹S₀)  →  e⁻ + Ar(1s₅)", size=10.8)
    label(ax, 83, 78, "Total internal difference", bold=True)
    label(ax, 83, 85, "ΔE = ε(1s₅) − ε(¹S₀) = 11.548 eV")
    label(ax, 5, 90, "Two outgoing particles", bold=True)
    label(ax, 5, 98, r"$E_{\mathrm{cm}}-\Delta E\geq 0$")
    # Energy range in the centre-of-mass frame. Axis continues to infinity.
    left, right, y = 75, 162, 97
    thresh = left + (right - left) * 11.548355079770634 / 20
    line(ax, left, y, thresh, y, color=MUTED, style="--")
    line(ax, thresh, y, right, y, color=TEAL, width=2.0)
    arrow(ax, right - 1, y, right + 2, y, color=TEAL)
    ax.plot(thresh, y, "o", ms=3.6, color=TEAL)
    label(ax, left, 103, "0", align="center")
    label(ax, thresh, 103, "11.548", align="center")
    label(ax, right + 5, 103, r"$E_{\mathrm{cm}}$ (eV)", align="right")
    label(ax, (thresh + right) / 2, 91, "Allowed", align="center", color=TEAL)
    label(ax, 5, 108, "Allowed range exists → satisfied", color=TEAL)
    label(ax, 83, 108, "Missing endpoints or exit model → unresolved")

    line(ax, 4, 115, 171, 115, color=INK, width=0.8)
    panel(ax, 122, "c", "Incident-energy comparison", "Optional collision assessment")
    label(ax, 5, 132, "Match the collision pair", bold=True)
    label(ax, 5, 141, "e⁻ + Ar(¹S₀)")
    arrow(ax, 40, 140, 48, 140)
    label(ax, 51, 132, "Resolve the frame", bold=True)
    label(ax, 51, 141, "Centre of mass")
    arrow(ax, 84, 140, 94, 140)
    label(ax, 97, 132, "Compare with the allowed range", bold=True)
    label(ax, 97, 140, "10 eV  <  11.548 eV", color=RUST)
    label(ax, 97, 147, "14 eV  >  11.548 eV", color=TEAL)
    label(ax, 148, 140, "Fails", bold=True, color=RUST)
    label(ax, 148, 147, "Satisfied", bold=True, color=TEAL)
    label(ax, 5, 156, "Thermal distribution → point comparison inapplicable")
    label(ax, 97, 156, "Missing conversion data → unresolved")
    save(fig, "05_energy")


if __name__ == "__main__":
    state_and_balance()
    energies()
