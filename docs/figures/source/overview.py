"""Draw the plasma-reactgen overview: assessment layers, their evidence and calculations.

Run from the repository root with the project's Python and Matplotlib:

    python docs/figures/source/overview.py

The layer rows, their evidence sources, the Psi4 operations and the schematic
verdict marks come from overview_content.py, which the PowerPoint version also reads.
Every layer records a conclusion for every candidate, and only the selection
step decides what is delivered.
"""

from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import (
    Circle,
    Ellipse,
    FancyArrowPatch,
    FancyBboxPatch,
    Polygon,
    Rectangle,
)
from overview_content import DELIVERED, LAYERS, SUBTITLE

OUT = Path(__file__).resolve().parents[1] / "00_overview"
NAME = OUT.name
W, H = 196.0, 240.0
Z = 6  # icons and labels sit above panels and layer bars

INK = "#1D2B36"
MUTED = "#5E6E79"
FAINT = "#9AA8B1"
RULE = "#CFD7DC"
PANEL = "#F4F6F8"
NAVY = "#1F4E79"
ONLINE = "#1F6FB2"
LIBRARY = "#0F7A6C"
FILE = "#7A4E9C"
COMPUTE = "#5A3FA0"
PASS, FAIL, UNKNOWN, NOT_APPLICABLE = "#1E8A6E", "#C2452D", "#D99A1C", "#B7C2C9"

# Candidate strands (x, mm); content.DELIVERED names those that pass the selection.
STRANDS = (122.0, 127.0, 132.0, 137.0, 142.0)


def _installed(candidates, generic):
    names = {font.name for font in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in names:
            return [name, generic]
    raise SystemExit(f"none of these fonts is installed: {', '.join(candidates)}")


SANS = _installed(("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"), "sans-serif")
MONO = _installed(("Consolas", "Menlo", "DejaVu Sans Mono", "Liberation Mono"), "monospace")

mpl.rcParams.update(
    {
        "font.family": SANS,
        "font.sans-serif": SANS[:1],
        "font.monospace": MONO[:1],
        "font.size": 7.0,
        "text.color": INK,
        "mathtext.fontset": "custom",
        "mathtext.rm": SANS[0],
        "mathtext.it": f"{SANS[0]}:italic",
        "mathtext.bf": f"{SANS[0]}:bold",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "reactgen-overview",
    }
)


# --------------------------------------------------------------------------- primitives


def text(ax, x, y, value, size=7.0, *, bold=False, color=INK, mono=False, **kwargs):
    kwargs.setdefault("ha", "left")
    kwargs.setdefault("va", "center")
    kwargs.setdefault("zorder", Z + 1)
    return ax.text(
        x,
        y,
        value,
        fontsize=size,
        fontweight="bold" if bold else "normal",
        color=color,
        family=MONO if mono else SANS,
        linespacing=1.25,
        **kwargs,
    )


def width_of(ax, value, size, *, mono=False, bold=False):
    """Rendered width of a label in millimetres."""
    probe = text(ax, 0, 0, value, size, mono=mono, bold=bold)
    extent = probe.get_window_extent(renderer=ax.figure.canvas.get_renderer())
    probe.remove()
    return extent.width * W / ax.figure.bbox.width


def line(ax, xs, ys, color=INK, lw=0.8, zorder=Z, **kwargs):
    ax.plot(
        xs,
        ys,
        color=color,
        lw=lw,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=zorder,
        **kwargs,
    )


def rbox(ax, x, y, w, h, *, fc="white", ec=RULE, lw=0.7, dashed=False, r=1.2, z=1):
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle=f"round,pad=0,rounding_size={r}",
            facecolor=fc,
            edgecolor=ec,
            linewidth=lw,
            linestyle=(0, (2.4, 1.6)) if dashed else "solid",
            zorder=z,
        )
    )


def arrow(ax, start, end, *, color=INK, lw=0.8, dashed=False, scale=6.5, z=Z, rad=0.0):
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=scale,
            linewidth=lw,
            color=color,
            linestyle=(0, (2.4, 1.6)) if dashed else "solid",
            shrinkA=0,
            shrinkB=0,
            connectionstyle=f"arc3,rad={rad}",
            zorder=z,
        )
    )


# --------------------------------------------------------------------------- icons
# Each icon fits a square of side s centred on (cx, cy); y grows downward.


def icon_balance(ax, cx, cy, s, color):
    h = s / 2
    line(ax, [cx, cx], [cy - h * 0.75, cy + h * 0.8], color, 0.9)
    line(ax, [cx - h * 0.8, cx + h * 0.8], [cy - h * 0.55, cy - h * 0.55], color, 0.9)
    line(ax, [cx - h * 0.45, cx + h * 0.45], [cy + h * 0.8, cy + h * 0.8], color, 0.9)
    for side in (-1, 1):
        px = cx + side * h * 0.8
        line(
            ax,
            [px, px - h * 0.3, px + h * 0.3, px],
            [cy - h * 0.55, cy, cy, cy - h * 0.55],
            color,
            0.6,
        )
        line(ax, [px - h * 0.32, px + h * 0.32], [cy + 0.05, cy + 0.05], color, 1.1)


def icon_atom(ax, cx, cy, s, color):
    for angle in (0, 60, 120):
        ax.add_patch(
            Ellipse(
                (cx, cy), s * 0.95, s * 0.34, angle=angle, fill=False, ec=color, lw=0.7, zorder=Z
            )
        )
    ax.add_patch(Circle((cx, cy), s * 0.09, color=color, zorder=Z))


def icon_thermometer(ax, cx, cy, s, color):
    h = s / 2
    rbox(
        ax,
        cx - h * 0.18,
        cy - h * 0.85,
        h * 0.36,
        h * 1.3,
        fc="white",
        ec=color,
        lw=0.8,
        r=h * 0.18,
        z=Z,
    )
    ax.add_patch(Circle((cx, cy + h * 0.55), h * 0.32, fc=color, ec=color, lw=0.8, zorder=Z))
    ax.add_patch(
        Rectangle((cx - h * 0.08, cy - h * 0.25), h * 0.16, h * 0.7, color=color, zorder=Z)
    )
    for k in range(3):
        y = cy - h * 0.65 + k * h * 0.28
        line(ax, [cx + h * 0.22, cx + h * 0.42], [y, y], color, 0.5)


def icon_levels(ax, cx, cy, s, color):
    h = s / 2
    for y, width in ((cy + h * 0.75, 1.0), (cy + h * 0.05, 0.8), (cy - h * 0.7, 0.8)):
        line(ax, [cx - h * width, cx + h * 0.2], [y, y], color, 0.9)
    arrow(
        ax,
        (cx + h * 0.55, cy + h * 0.75),
        (cx + h * 0.55, cy - h * 0.72),
        color=color,
        lw=0.8,
        scale=4.5,
    )


def icon_document(ax, cx, cy, s, color):
    h = s / 2
    x0, x1, y0, y1, f = cx - h * 0.65, cx + h * 0.65, cy - h * 0.85, cy + h * 0.85, h * 0.35
    outline = [(x0, y0), (x1 - f, y0), (x1, y0 + f), (x1, y1), (x0, y1)]
    ax.add_patch(Polygon(outline, fc="white", ec=color, lw=0.8, zorder=Z))
    for k in range(2):
        y = cy - h * 0.35 + k * h * 0.3
        line(ax, [x0 + h * 0.25, x1 - h * 0.3], [y, y], color, 0.5)
    line(
        ax,
        [cx - h * 0.3, cx - h * 0.05, cx + h * 0.4],
        [cy + h * 0.35, cy + h * 0.6, cy + h * 0.1],
        PASS,
        1.0,
    )


def icon_collision(ax, cx, cy, s, color):
    h = s / 2
    ax.add_patch(Circle((cx - h * 0.6, cy + h * 0.2), h * 0.26, fc=color, ec="none", zorder=Z))
    ax.add_patch(
        Circle((cx + h * 0.45, cy + h * 0.2), h * 0.42, fc="white", ec=color, lw=0.8, zorder=Z)
    )
    arrow(
        ax, (cx - h * 1.0, cy - h * 0.6), (cx - h * 0.3, cy - h * 0.6), color=color, lw=0.7, scale=4
    )
    for dx, dy in ((0.0, -0.85), (-0.3, -0.62), (0.3, -0.62)):
        line(
            ax, [cx - h * 0.08, cx - h * 0.08 + dx * h], [cy - h * 0.12, cy + dy * h], UNKNOWN, 0.6
        )


def icon_curve(ax, cx, cy, s, color, kind):
    h = s / 2
    x0, y0 = cx - h * 0.85, cy + h * 0.8
    line(ax, [x0, x0, cx + h * 0.9], [cy - h * 0.85, y0, y0], color, 0.6)
    xs = [x0 + h * 1.75 * k / 24 for k in range(25)]
    if kind == "sigma":  # threshold, peak and slow decay of an ionization cross section
        ys = []
        for k in range(25):
            t = k / 24
            v = 0.0 if t < 0.12 else (t - 0.12) * 4.2 * pow(2.718, -(t - 0.12) * 3.2)
            ys.append(y0 - h * 1.45 * min(v, 1.0))
    else:  # Arrhenius-like rise of a rate coefficient with temperature
        ys = [
            y0 - h * 1.5 * (pow(2.718, 3.0 * k / 24) - 1) / (pow(2.718, 3.0) - 1) for k in range(25)
        ]
    line(ax, xs, ys, PASS if kind == "sigma" else ONLINE, 1.0)


def icon_cylinder(ax, cx, cy, s, color, fc="white"):
    w, h, e = s * 0.8, s * 0.9, s * 0.24
    x0, y0 = cx - w / 2, cy - h / 2
    ax.add_patch(Rectangle((x0, y0 + e / 2), w, h - e, fc=fc, ec="none", zorder=Z))
    line(ax, [x0, x0], [y0 + e / 2, y0 + h - e / 2], color, 0.6, zorder=Z + 0.1)
    line(ax, [x0 + w, x0 + w], [y0 + e / 2, y0 + h - e / 2], color, 0.6, zorder=Z + 0.1)
    ax.add_patch(Ellipse((cx, y0 + h - e / 2), w, e, fc=fc, ec=color, lw=0.6, zorder=Z - 0.1))
    ax.add_patch(Ellipse((cx, y0 + e / 2), w, e, fc=fc, ec=color, lw=0.6, zorder=Z + 0.2))


def icon_globe(ax, cx, cy, s, color):
    r = s * 0.42
    ax.add_patch(Circle((cx, cy), r, fc="white", ec=color, lw=0.6, zorder=Z))
    ax.add_patch(Ellipse((cx, cy), r * 0.9, r * 2, fill=False, ec=color, lw=0.5, zorder=Z + 0.1))
    line(ax, [cx - r, cx + r], [cy, cy], color, 0.5, zorder=Z + 0.1)


def icon_book(ax, cx, cy, s, color):
    w, h = s * 0.68, s * 0.84
    ax.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, fc="white", ec=color, lw=0.6, zorder=Z))
    line(ax, [cx - w / 2 + w * 0.25] * 2, [cy - h / 2, cy + h / 2], color, 0.5, zorder=Z + 0.1)


def icon_page(ax, cx, cy, s, color, lw=0.6):
    w, h, f = s * 0.66, s * 0.86, s * 0.24
    x0, y0 = cx - w / 2, cy - h / 2
    outline = [(x0, y0), (x0 + w - f, y0), (x0 + w, y0 + f), (x0 + w, y0 + h), (x0, y0 + h)]
    ax.add_patch(Polygon(outline, fc="white", ec=color, lw=lw, zorder=Z))


def icon_chip(ax, cx, cy, s, color):
    h = s / 2
    rbox(ax, cx - h * 0.62, cy - h * 0.62, h * 1.24, h * 1.24, fc=color, ec=color, r=h * 0.15, z=Z)
    for k in (-0.35, 0.0, 0.35):
        for a, b in ((-0.62, -0.95), (0.62, 0.95)):
            line(ax, [cx + h * a, cx + h * b], [cy + h * k, cy + h * k], color, 0.6, zorder=Z - 0.1)
            line(ax, [cx + h * k, cx + h * k], [cy + h * a, cy + h * b], color, 0.6, zorder=Z - 0.1)
    text(ax, cx, cy + 0.1, "Ψ", s * 1.25, bold=True, color="white", ha="center")


def icon_rerun(ax, cx, cy, r, color):
    """Open circular arrow: run again."""
    angles = np.linspace(np.radians(40), np.radians(330), 40)
    line(ax, cx + r * np.cos(angles), cy - r * np.sin(angles), color, 0.8)
    end = (cx + r * np.cos(angles[-1]), cy - r * np.sin(angles[-1]))
    arrow(
        ax,
        (end[0] - 0.4, end[1] - 0.9),
        (end[0] + 0.5, end[1] + 0.1),
        color=color,
        lw=0.8,
        scale=4.5,
    )


GLYPHS = {"local": icon_cylinder, "online": icon_globe, "library": icon_book, "file": icon_page}
STYLE = {  # text colour, fill, dashed outline (fetched only when configured)
    "local": (NAVY, "#EDF2F7", False),
    "file": (FILE, "#F4EEF8", False),
    "online": (ONLINE, "#E8F2FB", True),
    "library": (LIBRARY, "#E6F4F1", True),
    "input": (INK, "white", False),
}
TAG_SIZE = 6.0


def tag(ax, x_right, y, label, kind):
    """A source tag right-aligned at x_right; returns its left edge."""
    color, fill, dashed = STYLE[kind]
    glyph = kind in GLYPHS
    lead = 4.4 if glyph else 1.8
    width = lead + width_of(ax, label, TAG_SIZE) + 2.3
    x = x_right - width
    rbox(ax, x, y - 2.3, width, 4.6, fc=fill, ec=color, lw=0.6, dashed=dashed, r=2.3, z=Z - 1)
    if glyph:
        GLYPHS[kind](ax, x + 2.5, y, 2.7, color)
    text(ax, x + lead, y + 0.1, label, TAG_SIZE, color=color)
    return x


def chip(ax, x, y, label, note):
    """A Psi4 operation (dashed: run only when configured) and the quantity it supplies."""
    width = width_of(ax, label, 6.4, mono=True) + 3.2
    rbox(ax, x, y - 2.3, width, 4.6, fc="#EFEBF8", ec=COMPUTE, lw=0.6, dashed=True, r=0.9, z=Z - 1)
    text(ax, x + 1.6, y + 0.1, label, 6.4, mono=True, color=COMPUTE)
    end = x + width
    if note:
        text(ax, end + 1.2, y + 0.1, note, 6.2, color=MUTED)
        end += 1.2 + width_of(ax, note, 6.2)
    return end


def verdict(ax, x, y, mark, r=1.75):
    color = {"P": PASS, "F": FAIL, "U": UNKNOWN, "N": NOT_APPLICABLE}[mark]
    ax.add_patch(Circle((x, y), r, fc=color, ec="white", lw=0.6, zorder=Z + 2))
    k = r / 1.75
    if mark == "P":
        line(
            ax,
            [x - 0.85 * k, x - 0.2 * k, x + 0.9 * k],
            [y, y + 0.7 * k, y - 0.7 * k],
            "white",
            0.9,
            zorder=Z + 3,
        )
    elif mark == "F":
        line(ax, [x - 0.7 * k, x + 0.7 * k], [y - 0.7 * k, y + 0.7 * k], "white", 0.9, zorder=Z + 3)
        line(ax, [x - 0.7 * k, x + 0.7 * k], [y + 0.7 * k, y - 0.7 * k], "white", 0.9, zorder=Z + 3)
    elif mark == "U":
        text(ax, x, y + 0.15, "?", 6.4 * k, bold=True, color="white", ha="center", zorder=Z + 3)
    else:
        line(ax, [x - 0.75 * k, x + 0.75 * k], [y, y], "white", 0.9, zorder=Z + 3)


# --------------------------------------------------------------------------- layer rows

ICONS = {
    "balance": icon_balance,
    "state": icon_atom,
    "thermo": icon_thermometer,
    "energy": icon_levels,
    "evidence": icon_document,
    "collision": icon_collision,
    "sigma": icon_curve,
    "rate": icon_curve,
}

STACK_TOP, ROW_H, ROW_GAP = 70.0, 12.4, 2.0
BAR_X0, BAR_X1 = 62.0, 146.5
SOURCE_RIGHT, CALC_LEFT = 56.0, 151.0


def draw_header(ax):
    text(ax, 8.0, 9.0, "plasma-reactgen", 15.0, bold=True)
    text(ax, 8.0, 15.6, SUBTITLE, 8.4, color=MUTED)


def draw_feed_and_generation(ax):
    # Feed: the study definition and the supplied particles.
    rbox(ax, 8.0, 22.0, 50.0, 34.0, fc=PANEL, ec="none", r=2.0)
    text(ax, 11.0, 26.2, "Feed", 8.6, bold=True)
    icon_page(ax, 16.5, 39.0, 15.0, INK, lw=0.8)
    for k in range(3):
        line(ax, [13.8, 19.2], [36.6 + k * 2.4, 36.6 + k * 2.4], FAINT, 0.6, zorder=Z + 0.1)
    text(ax, 16.5, 50.4, "config.yaml", 6.3, mono=True, ha="center")
    ax.add_patch(Circle((30.5, 37.0), 1.5, fc=ONLINE, ec="none", zorder=Z))
    text(ax, 30.5, 41.4, "e$^{-}$", 7.0, ha="center")
    ax.add_patch(Circle((42.0, 36.6), 4.0, fc="#D9E1E7", ec=MUTED, lw=0.6, zorder=Z))
    text(ax, 42.0, 36.7, "Ar", 7.0, bold=True, ha="center")
    text(ax, 37.5, 48.4, "gases and supplies,\nsearch limits", 6.2, color=MUTED, ha="center")
    arrow(ax, (58.6, 39.0), (63.4, 39.0))
    text(ax, 61.0, 35.6, "rgen run", 5.8, mono=True, color=MUTED, ha="center")

    # Candidate generation: states and channels within the search limits.
    rbox(ax, 64.0, 22.0, 82.5, 34.0, fc=PANEL, ec="none", r=2.0)
    text(ax, 67.0, 26.2, "Candidate generation", 8.6, bold=True)
    scope = "states \N{MULTIPLICATION SIGN} processes within depth and atom limits"
    text(ax, 67.0, 30.4, scope, 6.2, color=MUTED)
    nodes = {
        "Ar": (77.0, 44.0, "Ar", False),
        "Ar*": (96.0, 37.5, "Ar*", False),
        "Ar+": (115.0, 44.0, "Ar$^{+}$", False),
        "Ar-": (96.0, 51.0, "Ar$^{-}$", True),
    }
    for x, y, label, hypothetical in nodes.values():
        ax.add_patch(
            Circle(
                (x, y),
                3.4,
                fc="white" if hypothetical else "#DCE6EE",
                ec=MUTED,
                lw=0.6,
                ls=(0, (1.6, 1.0)) if hypothetical else "solid",
                zorder=Z,
            )
        )
        text(ax, x, y + 0.1, label, 6.6, bold=not hypothetical, ha="center")
    edges = (
        ("Ar", "Ar*", "excitation", -0.12, (-1.4, -2.6)),
        ("Ar*", "Ar+", "", -0.12, (0.0, 0.0)),
        ("Ar", "Ar+", "ionization", 0.0, (0.0, 2.1)),
        ("Ar", "Ar-", "attachment", 0.12, (-3.4, 2.4)),
    )
    for a, b, label, rad, (dx, dy) in edges:
        (xa, ya, *_), (xb, yb, *_) = nodes[a], nodes[b]
        dist = ((xb - xa) ** 2 + (yb - ya) ** 2) ** 0.5
        ux, uy = (xb - xa) / dist, (yb - ya) / dist
        start, end = (xa + ux * 3.8, ya + uy * 3.8), (xb - ux * 3.8, yb - uy * 3.8)
        arrow(ax, start, end, color=MUTED, lw=0.6, scale=4.5, rad=rad)
        if label:
            text(ax, (xa + xb) / 2 + dx, (ya + yb) / 2 + dy, label, 5.6, color=MUTED, ha="center")
    # The candidate channels leave the network as a bundle of strands.
    fan_x, fan_y = 132.0, 48.0
    ax.add_patch(Circle((fan_x, fan_y), 1.0, fc=INK, ec="none", zorder=Z))
    line(ax, [118.6, fan_x - 1.0], [44.6, fan_y], MUTED, 0.6)
    for x in STRANDS:
        line(ax, [fan_x, x], [fan_y, 58.5], INK, 0.7, zorder=Z - 0.5)
    text(ax, 135.5, 40.0, "candidate\nchannels", 5.8, color=MUTED)


def draw_column_headers(ax):
    y = 63.6
    icon_cylinder(ax, 10.8, y, 5.4, NAVY, fc="#EDF2F7")
    text(ax, 15.0, y - 1.3, "Records & databases", 8.0, bold=True)
    text(ax, 15.0, y + 2.4, "local Registry · snapshot · online sources", 5.9, color=MUTED)
    text(ax, BAR_X0 + 1.0, y - 1.3, "Assessment layers", 8.0, bold=True)
    text(ax, BAR_X0 + 1.0, y + 2.4, "every layer judges every candidate", 5.9, color=MUTED)
    icon_chip(ax, CALC_LEFT + 1.8, y, 4.6, COMPUTE)
    text(ax, CALC_LEFT + 5.8, y - 1.3, "Calculations", 8.0, bold=True)
    text(ax, CALC_LEFT + 5.8, y + 2.4, "Psi4 · run only when configured", 5.9, color=MUTED)


def draw_layer_bar(ax, top, key, title, duty, marks, mode):
    mid = top + ROW_H / 2
    icon = ICONS[key]
    rbox(
        ax,
        BAR_X0,
        top,
        BAR_X1 - BAR_X0,
        ROW_H,
        fc=PANEL if mode == "always" else "white",
        ec={"default": NAVY, "optional": FAINT, "always": RULE}[mode],
        lw=0.8 if mode == "default" else 0.7,
        dashed=mode == "optional",
        r=1.4,
        z=2,
    )
    if icon is icon_curve:
        icon(ax, BAR_X0 + 5.6, mid, 7.0, MUTED, key)
    else:
        icon(ax, BAR_X0 + 5.6, mid, 7.0, MUTED if mode == "optional" else NAVY)
    text(ax, BAR_X0 + 11.6, mid - 2.2, title, 8.0, bold=True)
    text(ax, BAR_X0 + 11.6, mid + 2.3, duty, 6.5, color=MUTED)
    if mode != "default":
        text(ax, STRANDS[0] - 4.0, mid - 3.9, mode, 5.4, color=MUTED, ha="right", style="italic")
    for x, mark in zip(STRANDS, marks, strict=True):
        verdict(ax, x, mid, mark)


def draw_feeders(ax, mid, sources, calcs):
    """Evidence sources enter a layer from the left, Psi4 operations from the right."""
    offsets = (0.0,) if len(sources) == 1 else (-3.0, 3.0)
    for offset, group in zip(offsets, sources, strict=False):
        x_right = SOURCE_RIGHT
        for label, kind in reversed(group):
            x_right = tag(ax, x_right, mid + offset, label, kind) - 1.2
    if sources:
        arrow(ax, (SOURCE_RIGHT + 0.8, mid), (BAR_X0 - 0.4, mid), color=NAVY, lw=0.7, scale=5)
    else:
        only = "candidate formulas only"
        text(ax, SOURCE_RIGHT, mid, only, 6.0, color=FAINT, ha="right", style="italic")
    offsets = (0.0,) if len(calcs) == 1 else (-3.0, 3.0)
    for offset, group in zip(offsets, calcs, strict=False):
        x = CALC_LEFT
        for label, note in group:
            x = chip(ax, x, mid + offset, label, note) + 1.2
    if calcs:
        start, end = (CALC_LEFT - 0.6, mid), (BAR_X1 + 0.4, mid)
        arrow(ax, start, end, color=COMPUTE, lw=0.7, scale=5, dashed=True)


def draw_layers(ax):
    top = STACK_TOP
    for index, (key, title, duty, marks, mode, sources, calcs) in enumerate(LAYERS):
        top = STACK_TOP + index * (ROW_H + ROW_GAP)
        draw_layer_bar(ax, top, key, title, duty, marks, mode)
        draw_feeders(ax, top + ROW_H / 2, sources, calcs)
    # Candidate strands pass through every layer (hidden inside the bars).
    for x in STRANDS:
        line(ax, [x, x], [58.5, top + ROW_H], INK, 0.7, zorder=1)
    return top + ROW_H


def draw_outputs(ax, stack_bottom):
    top = stack_bottom + 4.0
    # Selection: required verdicts, required quantities and reachability from the feed.
    funnel = [(118.5, top), (145.5, top), (136.0, top + 9.0), (128.0, top + 9.0)]
    ax.add_patch(Polygon(funnel, closed=True, fc="#E7EEF4", ec=NAVY, lw=0.8, zorder=Z))
    for index, x in enumerate(STRANDS):
        if index in DELIVERED:
            line(ax, [x, x], [stack_bottom, top + 0.3], INK, 0.9, zorder=Z - 0.5)
        else:  # held or excluded: stops here, still saved in result/
            line(ax, [x, x], [stack_bottom, stack_bottom + 1.6], FAINT, 0.7, zorder=Z - 0.5)
            ax.add_patch(Circle((x, stack_bottom + 2.0), 0.7, fc=FAINT, ec="none", zorder=Z))
    text(ax, 116.0, top + 2.4, "Select", 8.0, bold=True, ha="right")
    note = "required verdicts and quantities,\nreachable from the feed"
    text(ax, 116.0, top + 6.6, note, 6.0, color=MUTED, ha="right", va="top")

    row_y, row_h = top + 15.0, 22.0
    # Delivered set -> delivery.yaml.
    px, pw = 124.0, 32.0
    arrow(ax, (132.0, top + 9.0), (132.0, row_y - 0.4), color=INK, lw=0.9)
    text(ax, 133.6, top + 12.2, "rgen export", 5.8, mono=True, color=MUTED)
    rbox(ax, px, row_y, pw, row_h, fc="white", ec=PASS, lw=0.9, r=1.4, z=3)
    text(ax, px + 2.0, row_y + 3.6, "delivery.yaml", 6.8, mono=True, bold=True, color=PASS)
    for k in range(3):
        y = row_y + 7.8 + k * 2.4
        line(ax, [px + 2.2, px + 15.0], [y, y], FAINT, 0.6)
    icon_curve(ax, px + 24.6, row_y + 10.0, 9.0, MUTED, "sigma")
    text(ax, px + 2.0, row_y + 18.4, "reactions · values · units · sources", 5.4, color=MUTED)

    # Receiving model, outside the foundation.
    mx, mw = 162.0, 30.0
    arrow(ax, (px + pw + 0.4, row_y + row_h / 2), (mx - 0.4, row_y + row_h / 2), color=INK, lw=0.9)
    rbox(ax, mx, row_y, mw, row_h, fc="white", ec=MUTED, lw=0.7, dashed=True, r=1.6, z=3)
    cx, cy = mx + 8.2, row_y + 11.0
    for k, alpha in enumerate((0.16, 0.26, 0.42)):
        glow = Ellipse(
            (cx, cy), 9.6 - k * 2.6, 5.2 - k * 1.4, fc="#9C6ADE", ec="none", alpha=alpha, zorder=Z
        )
        ax.add_patch(glow)
    rbox(ax, cx - 6.0, cy - 5.6, 12.0, 11.2, fc="none", ec=INK, lw=0.7, r=1.2, z=Z)
    line(ax, [cx - 4.0, cx + 4.0], [cy - 4.1, cy - 4.1], INK, 1.2)
    line(ax, [cx - 4.0, cx + 4.0], [cy + 4.1, cy + 4.1], INK, 1.2)
    text(ax, mx + 16.0, row_y + 9.0, "Plasma /\nfluid model", 6.8, bold=True)
    text(ax, mx + 16.0, row_y + 15.6, "rates, transport", 5.4, color=MUTED)
    text(ax, mx + mw / 2, row_y - 2.0, "your model", 5.6, color=MUTED, ha="center", style="italic")

    # Everything assessed is saved, including candidates that were not delivered.
    rx, rw = 62.0, 52.0
    arrow(ax, (72.0, stack_bottom + 0.4), (72.0, row_y - 0.4), color=MUTED, lw=0.7)
    folder = [
        (rx, row_y + 2.0),
        (rx + 11.0, row_y + 2.0),
        (rx + 13.0, row_y),
        (rx + rw, row_y),
        (rx + rw, row_y + row_h),
        (rx, row_y + row_h),
    ]
    ax.add_patch(Polygon(folder, closed=True, fc=PANEL, ec=MUTED, lw=0.7, zorder=3))
    text(ax, rx + 2.4, row_y + 6.0, "result/", 7.0, mono=True, bold=True)
    saved = "every candidate with verdicts,\nvalues, sources and reasons"
    text(ax, rx + 2.4, row_y + 11.4, saved, 6.0, color=MUTED)
    text(ax, rx + 2.4, row_y + 18.0, "rgen needs · records · view", 5.8, mono=True, color=MUTED)

    # Missing evidence is added by the user and read in the next run.
    icon_rerun(ax, 13.0, row_y + 8.0, 3.2, MUTED)
    text(ax, 19.0, row_y + 6.4, "Missing evidence?", 6.6, bold=True, color=MUTED)
    rerun = "acquire, ingest or adopt records,\nadd them to data.initial, run again"
    text(ax, 19.0, row_y + 12.0, rerun, 5.9, color=MUTED)
    return row_y + row_h


def draw_legend(ax, y):
    ax.plot([8.0, W - 8.0], [y - 4.4, y - 4.4], color=RULE, lw=0.5)
    x = 8.0
    for mark, label in (
        ("P", "pass"),
        ("F", "fail"),
        ("U", "unknown, not a fail"),
        ("N", "not applicable"),
    ):
        verdict(ax, x + 1.8, y, mark)
        text(ax, x + 4.4, y, label, 6.2, color=MUTED)
        x += 7.4 + width_of(ax, label, 6.2)
    x += 2.0
    rbox(ax, x, y - 2.0, 6.0, 4.0, fc="#EDF2F7", ec=NAVY, lw=0.6, r=2.0, z=Z)
    text(ax, x + 7.4, y, "read from data.initial", 6.2, color=MUTED)
    x += 9.4 + width_of(ax, "read from data.initial", 6.2)
    rbox(ax, x, y - 2.0, 6.0, 4.0, fc="#E8F2FB", ec=ONLINE, lw=0.6, dashed=True, r=2.0, z=Z)
    text(ax, x + 7.4, y, "queried or computed when configured", 6.2, color=MUTED)
    text(
        ax,
        W - 8.0,
        y + 4.6,
        "Strands and verdict marks are schematic.",
        5.6,
        color=FAINT,
        ha="right",
    )


def render():
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, W), ylim=(H, 0))
    ax.set_axis_off()
    draw_header(ax)
    draw_feed_and_generation(ax)
    draw_column_headers(ax)
    stack_bottom = draw_layers(ax)
    bottom = draw_outputs(ax, stack_bottom)
    draw_legend(ax, bottom + 9.0)

    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{NAME}.svg", metadata={"Date": None})
    fig.savefig(OUT / f"{NAME}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(OUT / f"{NAME}.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    render()
