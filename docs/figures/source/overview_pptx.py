"""Build the editable PowerPoint version of Figure 0 (plasma-reactgen overview).

Run from the repository root with a Python that has python-pptx and Pillow:

    python docs/figures/source/overview_pptx.py

Slide 1 reproduces the whole figure on a 16:9 slide. Slide 2 enlarges the
assessment layers with their evidence and calculations; slide 3 enlarges the
path from the feed to the receiving model. Labels are text and icons are
groups of native shapes, so every element can be edited in PowerPoint. Layer
content comes from overview_content.py, shared with overview.py.
"""

import re
from pathlib import Path

from lxml import etree
from overview_content import DELIVERED, LAYERS, SUBTITLE
from PIL import ImageFont
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Pt

OUT = Path(__file__).resolve().parents[1] / "00_overview"
SANS, MONO, SYMBOL = "Arial", "Consolas", "Segoe UI Symbol"

INK, MUTED, FAINT, RULE, PANEL = "1D2B36", "5E6E79", "9AA8B1", "CFD7DC", "F4F6F8"
NAVY, ONLINE, LIBRARY, FILE, COMPUTE = "1F4E79", "1F6FB2", "0F7A6C", "7A4E9C", "5A3FA0"
PASS, FAIL, UNKNOWN, NOT_APPLICABLE = "1E8A6E", "C2452D", "D99A1C", "B7C2C9"
WHITE = "FFFFFF"
TAG_STYLE = {  # text and outline colour, fill, dashed outline (queried only when configured)
    "local": (NAVY, "EDF2F7", False),
    "file": (FILE, "F4EEF8", False),
    "online": (ONLINE, "E8F2FB", True),
    "library": (LIBRARY, "E6F4F1", True),
    "input": (INK, WHITE, False),
}
MARKS = {
    "P": (PASS, "\u2713"),
    "F": (FAIL, "\u2715"),
    "U": (UNKNOWN, "?"),
    "N": (NOT_APPLICABLE, "\u2013"),
}

# --------------------------------------------------------------------------- text


def emu(inches):
    return Emu(round(inches * 914400))


MATH_SYMBOLS = {"\\Delta": ("\u0394", ""), "\\sigma": ("\u03c3", "i")}


def _math_runs(part):
    """Runs of one $...$ segment: symbols, italic letters, sub- and superscripts."""
    for piece in re.findall(r"\\[A-Za-z]+|[_^]\{[^}]*\}|.", part):
        if piece.isspace():  # mathtext ignores spaces inside $...$
            continue
        if piece in MATH_SYMBOLS:
            yield MATH_SYMBOLS[piece]
        elif piece[0] in "_^":
            body = piece[2:-1].replace("\\rm", "").strip().replace("-", "\u2212")
            yield body, "sub" if piece[0] == "_" else "sup"
        else:
            yield piece, "i" if piece.isalpha() else ""


def runs_of(label):
    """Split a mathtext label into (text, style) runs; style is '', 'i', 'sup' or 'sub'."""
    runs = []
    for index, part in enumerate(label.split("$")):
        runs.extend(_math_runs(part) if index % 2 else [(part, "")])
    merged = []
    for text, style in runs:
        if text and merged and merged[-1][1] == style:
            merged[-1] = (merged[-1][0] + text, style)
        elif text:
            merged.append((text, style))
    return merged


_FONT_FILES = {
    (SANS, False, False): "arial.ttf",
    (SANS, True, False): "arialbd.ttf",
    (SANS, False, True): "ariali.ttf",
    (SANS, True, True): "arialbi.ttf",
    (MONO, False, False): "consola.ttf",
    (MONO, True, False): "consolab.ttf",
}
_FONTS = {}


def width_of(label, size, *, font=SANS, bold=False):
    """Rendered width (inches) of a one-line label."""
    total = 0.0
    for text, style in runs_of(label):
        key = (font, bold, style == "i" and font == SANS)
        if key not in _FONTS:
            # Pillow searches the system font folders; Arial and Consolas set the layout widths.
            _FONTS[key] = ImageFont.truetype(_FONT_FILES[key], 100)
        scale = 0.66 if style in ("sup", "sub") else 1.0
        total += _FONTS[key].getlength(text) * size * scale / 100 / 72
    return total


def fill_text(
    frame, label, size, *, color=INK, bold=False, italic=False, font=SANS, align="l", space=1.0
):
    """Write a label (lines split by newline, mathtext symbols) into a text frame."""
    alignment = {"l": PP_ALIGN.LEFT, "c": PP_ALIGN.CENTER, "r": PP_ALIGN.RIGHT}[align]
    lines = label.split("\n") if isinstance(label, str) else label
    for number, line_label in enumerate(lines):
        paragraph = frame.paragraphs[0] if number == 0 else frame.add_paragraph()
        paragraph.alignment = alignment
        paragraph.line_spacing = space
        for text, style in runs_of(line_label):
            run = paragraph.add_run()
            run.text = text
            run.font.name = font
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.italic = italic or style == "i"
            run.font.color.rgb = RGBColor.from_string(color)
            if style == "sup":
                run.font._rPr.set("baseline", "30000")
            elif style == "sub":
                run.font._rPr.set("baseline", "-25000")


def frame_setup(frame, *, anchor="m", margins=(0, 0, 0, 0), wrap=False):
    frame.margin_left, frame.margin_top, frame.margin_right, frame.margin_bottom = (
        emu(m) for m in margins
    )
    frame.word_wrap = wrap
    frame.auto_size = MSO_AUTO_SIZE.NONE
    frame.vertical_anchor = {"t": MSO_ANCHOR.TOP, "m": MSO_ANCHOR.MIDDLE, "b": MSO_ANCHOR.BOTTOM}[
        anchor
    ]


def text(shapes, x, y, w, h, label, size, *, anchor="m", name=None, **style):
    box = shapes.add_textbox(emu(x), emu(y), emu(w), emu(h))
    frame_setup(box.text_frame, anchor=anchor)
    fill_text(box.text_frame, label, size, **style)
    if name:
        box.name = name
    return box


# --------------------------------------------------------------------------- shapes


def _line_style(line, color, width, dashed):
    if color is None:
        line.fill.background()
        return
    line.color.rgb = RGBColor.from_string(color)
    line.width = Pt(width)
    if dashed:
        line.dash_style = MSO_LINE_DASH_STYLE.DASH


def _arrowheads(line, end=False, start=False, size="sm"):
    ln = line._get_or_add_ln()
    for flag, tag in ((start, "a:headEnd"), (end, "a:tailEnd")):
        if flag:
            head = etree.SubElement(ln, qn(tag))
            head.set("type", "triangle")
            head.set("w", size)
            head.set("len", size)


def shape(
    shapes,
    kind,
    x,
    y,
    w,
    h,
    *,
    fill=None,
    line=None,
    lw=0.75,
    dashed=False,
    radius=None,
    rotation=0.0,
    alpha=None,
    name=None,
):
    item = shapes.add_shape(kind, emu(x), emu(y), emu(w), emu(h))
    if fill is None:
        item.fill.background()
    else:
        item.fill.solid()
        item.fill.fore_color.rgb = RGBColor.from_string(fill)
        if alpha is not None:
            color = item.fill._xPr.find(qn("a:solidFill")).find(qn("a:srgbClr"))
            etree.SubElement(color, qn("a:alpha")).set("val", str(round(alpha * 100000)))
    _line_style(item.line, line, lw, dashed)
    item.shadow.inherit = False
    if radius is not None:
        item.adjustments[0] = min(0.5, radius / min(w, h))
    if rotation:
        item.rotation = rotation
    if name:
        item.name = name
    return item


def line(
    shapes,
    x1,
    y1,
    x2,
    y2,
    *,
    color=INK,
    lw=0.75,
    dashed=False,
    end=False,
    start=False,
    head="sm",
    name=None,
):
    item = shapes.add_connector(MSO_CONNECTOR.STRAIGHT, emu(x1), emu(y1), emu(x2), emu(y2))
    _line_style(item.line, color, lw, dashed)
    _arrowheads(item.line, end=end, start=start, size=head)
    if name:
        item.name = name
    return item


def poly(
    shapes,
    points,
    *,
    closed=False,
    fill=None,
    color=INK,
    lw=0.75,
    dashed=False,
    end=False,
    name=None,
):
    builder = shapes.build_freeform(emu(points[0][0]), emu(points[0][1]), scale=1.0)
    builder.add_line_segments([(emu(x), emu(y)) for x, y in points[1:]], close=closed)
    item = builder.convert_to_shape()
    if fill is None:
        item.fill.background()
    else:
        item.fill.solid()
        item.fill.fore_color.rgb = RGBColor.from_string(fill)
    _line_style(item.line, color, lw, dashed)
    _arrowheads(item.line, end=end)
    item.shadow.inherit = False
    if name:
        item.name = name
    return item


def label_shape(
    item, label, size, *, color=INK, bold=False, font=SANS, align="c", margins=(0, 0, 0, 0)
):
    frame_setup(item.text_frame, margins=margins)
    fill_text(item.text_frame, label, size, color=color, bold=bold, font=font, align=align)
    return item


def group(shapes, name):
    grp = shapes.add_group_shape()
    grp.name = name
    return grp


# --------------------------------------------------------------------------- icons
# Each icon fits a square of side s centred on (cx, cy), in inches.


def icon_balance(shapes, cx, cy, s, color):
    h = s / 2
    line(shapes, cx, cy - h * 0.75, cx, cy + h * 0.8, color=color, lw=1.0)
    line(shapes, cx - h * 0.8, cy - h * 0.55, cx + h * 0.8, cy - h * 0.55, color=color, lw=1.0)
    line(shapes, cx - h * 0.45, cy + h * 0.8, cx + h * 0.45, cy + h * 0.8, color=color, lw=1.0)
    for side in (-1, 1):
        px = cx + side * h * 0.8
        points = [(px, cy - h * 0.55), (px - h * 0.3, cy), (px + h * 0.3, cy), (px, cy - h * 0.55)]
        poly(shapes, points, color=color, lw=0.6)
        line(shapes, px - h * 0.32, cy + 0.004, px + h * 0.32, cy + 0.004, color=color, lw=1.25)


def icon_atom(shapes, cx, cy, s, color):
    for angle in (0, 60, 120):
        shape(
            shapes,
            MSO_SHAPE.OVAL,
            cx - s * 0.475,
            cy - s * 0.17,
            s * 0.95,
            s * 0.34,
            line=color,
            lw=0.75,
            rotation=angle,
        )
    shape(shapes, MSO_SHAPE.OVAL, cx - s * 0.09, cy - s * 0.09, s * 0.18, s * 0.18, fill=color)


def icon_thermometer(shapes, cx, cy, s, color):
    h = s / 2
    stem = (cx - h * 0.18, cy - h * 0.85, h * 0.36, h * 1.3)
    shape(
        shapes, MSO_SHAPE.ROUNDED_RECTANGLE, *stem, fill=WHITE, line=color, lw=0.85, radius=h * 0.18
    )
    shape(shapes, MSO_SHAPE.RECTANGLE, cx - h * 0.08, cy - h * 0.25, h * 0.16, h * 0.7, fill=color)
    shape(
        shapes,
        MSO_SHAPE.OVAL,
        cx - h * 0.32,
        cy + h * 0.23,
        h * 0.64,
        h * 0.64,
        fill=color,
        line=color,
        lw=0.85,
    )
    for k in range(3):
        y = cy - h * 0.65 + k * h * 0.28
        line(shapes, cx + h * 0.22, y, cx + h * 0.42, y, color=color, lw=0.5)


def icon_levels(shapes, cx, cy, s, color):
    h = s / 2
    for y, width in ((cy + h * 0.75, 1.0), (cy + h * 0.05, 0.8), (cy - h * 0.7, 0.8)):
        line(shapes, cx - h * width, y, cx + h * 0.2, y, color=color, lw=1.0)
    line(
        shapes,
        cx + h * 0.55,
        cy + h * 0.75,
        cx + h * 0.55,
        cy - h * 0.75,
        color=color,
        lw=0.9,
        end=True,
    )


def page_points(x0, y0, w, h, fold):
    return [
        (x0, y0),
        (x0 + w - fold, y0),
        (x0 + w, y0 + fold),
        (x0 + w, y0 + h),
        (x0, y0 + h),
        (x0, y0),
    ]


def icon_document(shapes, cx, cy, s, color):
    h = s / 2
    x0, y0, w, hh = cx - h * 0.65, cy - h * 0.85, h * 1.3, h * 1.7
    poly(
        shapes, page_points(x0, y0, w, hh, h * 0.35), closed=True, fill=WHITE, color=color, lw=0.85
    )
    for k in range(2):
        y = cy - h * 0.35 + k * h * 0.3
        line(shapes, x0 + h * 0.25, y, x0 + w - h * 0.3, y, color=color, lw=0.5)
    tick = [
        (cx - h * 0.3, cy + h * 0.35),
        (cx - h * 0.05, cy + h * 0.6),
        (cx + h * 0.4, cy + h * 0.1),
    ]
    poly(shapes, tick, color=PASS, lw=1.1)


def icon_collision(shapes, cx, cy, s, color):
    h = s / 2
    r1, r2 = h * 0.26, h * 0.42
    shape(shapes, MSO_SHAPE.OVAL, cx - h * 0.6 - r1, cy + h * 0.2 - r1, 2 * r1, 2 * r1, fill=color)
    shape(
        shapes,
        MSO_SHAPE.OVAL,
        cx + h * 0.45 - r2,
        cy + h * 0.2 - r2,
        2 * r2,
        2 * r2,
        fill=WHITE,
        line=color,
        lw=0.85,
    )
    line(
        shapes,
        cx - h * 1.0,
        cy - h * 0.6,
        cx - h * 0.3,
        cy - h * 0.6,
        color=color,
        lw=0.75,
        end=True,
    )
    for dx, dy in ((0.0, -0.85), (-0.3, -0.62), (0.3, -0.62)):
        line(
            shapes,
            cx - h * 0.08,
            cy - h * 0.12,
            cx - h * 0.08 + dx * h,
            cy + dy * h,
            color=UNKNOWN,
            lw=0.6,
        )


def icon_curve(shapes, cx, cy, s, color, kind):
    h = s / 2
    x0, y0 = cx - h * 0.85, cy + h * 0.8
    poly(shapes, [(x0, cy - h * 0.85), (x0, y0), (cx + h * 0.9, y0)], color=color, lw=0.6)
    points = []
    for k in range(25):
        t = k / 24
        if kind == "sigma":  # threshold, peak and slow decay of an ionization cross section
            v = 0.0 if t < 0.12 else min((t - 0.12) * 4.2 * pow(2.718, -(t - 0.12) * 3.2), 1.0)
            y = y0 - h * 1.45 * v
        else:  # Arrhenius-like rise of a rate coefficient with temperature
            y = y0 - h * 1.5 * (pow(2.718, 3.0 * t) - 1) / (pow(2.718, 3.0) - 1)
        points.append((x0 + h * 1.75 * t, y))
    poly(shapes, points, color=PASS if kind == "sigma" else ONLINE, lw=1.1)


def glyph_cylinder(shapes, cx, cy, s, color, fill=WHITE):
    shape(
        shapes,
        MSO_SHAPE.CAN,
        cx - s * 0.36,
        cy - s * 0.45,
        s * 0.72,
        s * 0.9,
        fill=fill,
        line=color,
        lw=0.6,
    )


def glyph_globe(shapes, cx, cy, s, color):
    r = s * 0.42
    shape(shapes, MSO_SHAPE.OVAL, cx - r, cy - r, 2 * r, 2 * r, fill=WHITE, line=color, lw=0.6)
    shape(shapes, MSO_SHAPE.OVAL, cx - r * 0.45, cy - r, r * 0.9, 2 * r, line=color, lw=0.5)
    line(shapes, cx - r, cy, cx + r, cy, color=color, lw=0.5)


def glyph_book(shapes, cx, cy, s, color):
    w, h = s * 0.66, s * 0.84
    shape(shapes, MSO_SHAPE.RECTANGLE, cx - w / 2, cy - h / 2, w, h, fill=WHITE, line=color, lw=0.6)
    line(
        shapes,
        cx - w / 2 + w * 0.25,
        cy - h / 2,
        cx - w / 2 + w * 0.25,
        cy + h / 2,
        color=color,
        lw=0.5,
    )


def glyph_page(shapes, cx, cy, s, color, lw=0.6):
    w, h = s * 0.66, s * 0.86
    poly(
        shapes,
        page_points(cx - w / 2, cy - h / 2, w, h, s * 0.24),
        closed=True,
        fill=WHITE,
        color=color,
        lw=lw,
    )


GLYPHS = {"local": glyph_cylinder, "online": glyph_globe, "library": glyph_book, "file": glyph_page}


def icon_chip(shapes, cx, cy, s, color, size):
    h = s / 2
    for k in (-0.35, 0.0, 0.35):
        for a, b in ((-0.62, -0.95), (0.62, 0.95)):
            line(shapes, cx + h * a, cy + h * k, cx + h * b, cy + h * k, color=color, lw=0.6)
            line(shapes, cx + h * k, cy + h * a, cx + h * k, cy + h * b, color=color, lw=0.6)
    body = shape(
        shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        cx - h * 0.62,
        cy - h * 0.62,
        h * 1.24,
        h * 1.24,
        fill=color,
        radius=h * 0.15,
    )
    label_shape(body, "\u03a8", size, color=WHITE, bold=True)


def icon_rerun(shapes, cx, cy, r, color, lw=0.9):
    import math

    points = []
    for k in range(31):
        angle = math.radians(40 + 290 * k / 30)
        points.append((cx + r * math.cos(angle), cy - r * math.sin(angle)))
    poly(shapes, points, color=color, lw=lw, end=True)


def icon_reactor(shapes, cx, cy, s):
    for k, alpha in enumerate((0.16, 0.26, 0.42)):
        w, h = s * (0.8 - k * 0.21), s * (0.44 - k * 0.12)
        shape(shapes, MSO_SHAPE.OVAL, cx - w / 2, cy - h / 2, w, h, fill="9C6ADE", alpha=alpha)
    shape(
        shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        cx - s * 0.5,
        cy - s * 0.47,
        s,
        s * 0.94,
        line=INK,
        lw=0.75,
        radius=s * 0.1,
    )
    for dy in (-0.34, 0.34):
        line(shapes, cx - s * 0.33, cy + s * dy, cx + s * 0.33, cy + s * dy, color=INK, lw=1.4)


def icon_config(shapes, cx, cy, s):
    w, h = s * 0.66, s * 0.86
    x0, y0 = cx - w / 2, cy - h / 2
    poly(shapes, page_points(x0, y0, w, h, s * 0.22), closed=True, fill=WHITE, color=INK, lw=0.9)
    for k in range(3):
        y = y0 + h * (0.42 + k * 0.16)
        line(shapes, x0 + w * 0.18, y, x0 + w * 0.78, y, color=FAINT, lw=0.6)


LAYER_ICONS = {
    "balance": icon_balance,
    "state": icon_atom,
    "thermo": icon_thermometer,
    "energy": icon_levels,
    "evidence": icon_document,
    "collision": icon_collision,
}


def layer_icon(shapes, key, cx, cy, s, mode):
    grp = group(shapes, f"Icon: {key}")
    if key in ("sigma", "rate"):
        icon_curve(grp.shapes, cx, cy, s, MUTED, key)
    else:
        LAYER_ICONS[key](grp.shapes, cx, cy, s, MUTED if mode == "optional" else NAVY)


# --------------------------------------------------------------------------- components


def verdict(shapes, cx, cy, d, mark, size):
    color, glyph = MARKS[mark]
    item = shape(
        shapes,
        MSO_SHAPE.OVAL,
        cx - d / 2,
        cy - d / 2,
        d,
        d,
        fill=color,
        line=WHITE,
        lw=0.6,
        name=f"Verdict {mark}",
    )
    font = SANS if mark in "UN" else SYMBOL
    label_shape(item, glyph, size, color=WHITE, bold=True, font=font)
    return item


def tag(shapes, x_right, cy, label, kind, h, size):
    """A source tag right-aligned at x_right; returns its left edge."""
    color, fill, dashed = TAG_STYLE[kind]
    lead = h * 1.1 if kind in GLYPHS else h * 0.42
    width = lead + width_of(label, size) + h * 0.5
    x = x_right - width
    grp = group(shapes, f"Source: {runs_text(label)}")
    pill = shape(
        grp.shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        x,
        cy - h / 2,
        width,
        h,
        fill=fill,
        line=color,
        lw=0.6,
        dashed=dashed,
        radius=h / 2,
    )
    label_shape(pill, label, size, color=color, align="l", margins=(lead, 0, 0, 0))
    if kind in GLYPHS:
        GLYPHS[kind](grp.shapes, x + h * 0.55, cy, h * 0.6, color)
    return x


def delivered_label():
    numbers = [str(index + 1) for index in DELIVERED]
    return f"to selection: strands {', '.join(numbers[:-1])} and {numbers[-1]} pass"


def runs_text(label):
    return "".join(text for text, _ in runs_of(label))


def chip(shapes, x, cy, label, note, h, size):
    """A Psi4 operation (dashed: run only when configured) and the quantity it supplies."""
    width = width_of(label, size, font=MONO) + h * 0.7
    item = shape(
        shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        x,
        cy - h / 2,
        width,
        h,
        fill="EFEBF8",
        line=COMPUTE,
        lw=0.6,
        dashed=True,
        radius=h * 0.2,
        name=f"Calculation: {label}",
    )
    label_shape(item, label, size, color=COMPUTE, font=MONO)
    end = x + width
    if note:
        note_w = width_of(note, size) + 0.05
        text(
            shapes,
            end + h * 0.25,
            cy - h / 2,
            note_w,
            h,
            note,
            size,
            color=MUTED,
            name=f"Supplies: {runs_text(note)}",
        )
        end += h * 0.25 + note_w
    return end


class Stack:
    """Geometry of the layer stack on one slide (inches and points)."""

    def __init__(self, **values):
        self.__dict__.update(values)

    def row_top(self, index):
        return self.top + index * self.pitch


def draw_stack(slide, g):
    shapes = slide.shapes
    bottom = g.row_top(len(LAYERS) - 1) + g.row_h
    strands = group(shapes, "Candidate strands")
    for x in g.strands:
        line(strands.shapes, x, g.strand_top, x, bottom, color=INK, lw=0.75)
    for index, (key, title, duty, marks, mode, sources, calcs) in enumerate(LAYERS):
        top = g.row_top(index)
        mid = top + g.row_h / 2
        row = group(shapes, f"Layer: {title}")
        bar = shape(
            row.shapes,
            MSO_SHAPE.ROUNDED_RECTANGLE,
            g.bar_x0,
            top,
            g.bar_x1 - g.bar_x0,
            g.row_h,
            fill=PANEL if mode == "always" else WHITE,
            line={"default": NAVY, "optional": FAINT, "always": RULE}[mode],
            lw=0.9 if mode == "default" else 0.75,
            dashed=mode == "optional",
            radius=g.row_h * 0.16,
            name=f"Layer bar: {title}",
        )
        text_left = g.icon_size * 1.55
        frame_setup(bar.text_frame, margins=(text_left, 0, g.bar_x1 - g.text_right, 0), wrap=True)
        fill_text(bar.text_frame, title, g.title_size, bold=True)
        paragraph = bar.text_frame.add_paragraph()
        for text_run, style in runs_of(duty):
            run = paragraph.add_run()
            run.text = text_run
            run.font.name, run.font.size = SANS, Pt(g.duty_size)
            run.font.italic = style == "i"
            run.font.color.rgb = RGBColor.from_string(MUTED)
            if style in ("sup", "sub"):
                run.font._rPr.set("baseline", "30000" if style == "sup" else "-25000")
        layer_icon(row.shapes, key, g.bar_x0 + g.icon_size * 0.8, mid, g.icon_size, mode)
        if mode != "default":
            text(
                row.shapes,
                g.text_right - 0.8,
                top + 0.01,
                0.78,
                g.mode_size / 60,
                mode,
                g.mode_size,
                color=MUTED,
                italic=True,
                align="r",
                anchor="t",
            )
        for x, mark in zip(g.strands, marks, strict=True):
            verdict(row.shapes, x, mid, g.mark_d, mark, g.mark_size)
        draw_sources(shapes, g, title, mid, sources)
        draw_calculations(shapes, g, title, mid, calcs)
    return bottom


def draw_sources(shapes, g, title, mid, sources):
    if not sources:
        only = "candidate formulas only"
        text(
            shapes,
            g.source_right - 2.5,
            mid - 0.1,
            2.5,
            0.2,
            only,
            g.tag_size,
            color=FAINT,
            italic=True,
            align="r",
        )
        return
    grp = group(shapes, f"Sources for {title}")
    offsets = (0.0,) if len(sources) == 1 else (-g.tag_offset, g.tag_offset)
    for offset, row in zip(offsets, sources, strict=False):
        x_right = g.source_right
        for label, kind in reversed(row):
            x_right = (
                tag(grp.shapes, x_right, mid + offset, label, kind, g.tag_h, g.tag_size) - g.tag_gap
            )
    line(shapes, g.source_right + 0.04, mid, g.bar_x0 - 0.02, mid, color=NAVY, lw=0.75, end=True)


def draw_calculations(shapes, g, title, mid, calcs):
    if not calcs:
        return
    grp = group(shapes, f"Calculations for {title}")
    offsets = (0.0,) if len(calcs) == 1 else (-g.tag_offset, g.tag_offset)
    for offset, row in zip(offsets, calcs, strict=False):
        x = g.calc_left
        for label, note in row:
            x = chip(grp.shapes, x, mid + offset, label, note, g.tag_h, g.tag_size) + g.tag_gap
    line(
        shapes,
        g.calc_left - 0.03,
        mid,
        g.bar_x1 + 0.02,
        mid,
        color=COMPUTE,
        lw=0.75,
        dashed=True,
        end=True,
    )


def column_headers(slide, g, y, title_size, sub_size):
    shapes = slide.shapes
    h1, h2 = title_size / 60, sub_size / 60
    records = group(shapes, "Header: Records & databases")
    glyph_cylinder(
        records.shapes, g.records_x + h1 * 0.5, y + h1 * 0.6, h1 * 1.3, NAVY, fill="EDF2F7"
    )
    text(
        records.shapes,
        g.records_x + h1 * 1.6,
        y,
        3.2,
        h1,
        "Records & databases",
        title_size,
        bold=True,
    )
    sub = "local Registry · snapshot · online sources"
    text(records.shapes, g.records_x + h1 * 1.6, y + h1 * 1.05, 3.2, h2, sub, sub_size, color=MUTED)
    layers = group(shapes, "Header: Assessment layers")
    text(layers.shapes, g.bar_x0 + 0.04, y, 3.2, h1, "Assessment layers", title_size, bold=True)
    sub = "every layer judges every candidate"
    text(layers.shapes, g.bar_x0 + 0.04, y + h1 * 1.05, 3.2, h2, sub, sub_size, color=MUTED)
    calcs = group(shapes, "Header: Calculations")
    icon_chip(
        calcs.shapes, g.calc_left + h1 * 0.55, y + h1 * 0.6, h1 * 1.25, COMPUTE, title_size * 0.6
    )
    text(calcs.shapes, g.calc_left + h1 * 1.6, y, 3.0, h1, "Calculations", title_size, bold=True)
    sub = "Psi4 · run only when configured"
    text(calcs.shapes, g.calc_left + h1 * 1.6, y + h1 * 1.05, 3.0, h2, sub, sub_size, color=MUTED)


def legend(shapes, x, y, size, *, rows, schematic=True, d=None, styles=True, per_row=2):
    """Verdict marks and source styles; rows=1 lays everything on one line."""
    grp = group(shapes, "Legend")
    d = d or size / 45
    h = size / 60
    items = [("P", "pass"), ("F", "fail"), ("U", "unknown, not a fail"), ("N", "not applicable")]
    cx, cy = x, y
    for index, (mark, label) in enumerate(items):
        if rows > 1 and index and index % per_row == 0:
            cx, cy = x, cy + h * 1.5
        verdict(grp.shapes, cx + d / 2, cy, d, mark, size * 0.95)
        text(
            grp.shapes,
            cx + d + 0.05,
            cy - h / 2,
            width_of(label, size) + 0.05,
            h,
            label,
            size,
            color=MUTED,
        )
        cx += d + 0.14 + width_of(label, size) + 0.05
    samples = (
        ("EDF2F7", NAVY, False, "read from data.initial"),
        ("E8F2FB", ONLINE, True, "queried or computed when configured"),
    )
    for fill, color, dashed, label in samples if styles else ():
        if rows > 1:
            cx, cy = x, cy + h * 1.5
        sample_w = h * 1.5
        shape(
            grp.shapes,
            MSO_SHAPE.ROUNDED_RECTANGLE,
            cx,
            cy - h * 0.45,
            sample_w,
            h * 0.9,
            fill=fill,
            line=color,
            lw=0.6,
            dashed=dashed,
            radius=h * 0.45,
        )
        text(
            grp.shapes,
            cx + sample_w + 0.06,
            cy - h / 2,
            width_of(label, size) + 0.05,
            h,
            label,
            size,
            color=MUTED,
        )
        cx += sample_w + 0.2 + width_of(label, size) + 0.05
    if schematic:
        note = "Strands and verdict marks are schematic."
        if rows > 1:
            cx, cy = x, cy + h * 1.45
        text(
            grp.shapes,
            cx,
            cy - h / 2,
            width_of(note, size * 0.9) + 0.05,
            h,
            note,
            size * 0.9,
            color=FAINT,
        )
    return grp


def network(shapes, nodes, r, size, label_size, edge_labels):
    """Ar, Ar*, Ar+ and a hypothetical Ar- with the processes that link them."""
    grp = group(shapes, "Example states and channels")
    for start, end, label, (lx, ly, align) in edge_labels:
        (xa, ya, _), (xb, yb, _) = nodes[start], nodes[end]
        dist = ((xb - xa) ** 2 + (yb - ya) ** 2) ** 0.5
        ux, uy = (xb - xa) / dist, (yb - ya) / dist
        line(
            grp.shapes,
            xa + ux * r * 1.08,
            ya + uy * r * 1.08,
            xb - ux * r * 1.1,
            yb - uy * r * 1.1,
            color=MUTED,
            lw=0.75,
            end=True,
        )
        if label:
            width = width_of(label, label_size) + 0.05
            x = {"l": lx, "c": lx - width / 2, "r": lx - width}[align]
            text(
                grp.shapes,
                x,
                ly - label_size / 140,
                width,
                label_size / 70,
                label,
                label_size,
                color=MUTED,
                align=align,
            )
    for key, (x, y, label) in nodes.items():
        hypothetical = key == "Ar-"
        node = shape(
            grp.shapes,
            MSO_SHAPE.OVAL,
            x - r,
            y - r,
            2 * r,
            2 * r,
            fill=WHITE if hypothetical else "DCE6EE",
            line=MUTED,
            lw=0.75,
            dashed=hypothetical,
            name=f"State {runs_text(label)}",
        )
        label_shape(node, label, size, bold=not hypothetical)
    return grp


def particles(shapes, e_xy, ar_xy, r_e, r_ar, size):
    grp = group(shapes, "Feed particles")
    ex, ey = e_xy
    shape(
        grp.shapes,
        MSO_SHAPE.OVAL,
        ex - r_e,
        ey - r_e,
        2 * r_e,
        2 * r_e,
        fill=ONLINE,
        name="Electron",
    )
    text(grp.shapes, ex - 0.2, ey + r_e * 1.6, 0.4, size / 60, "e$^{-}$", size, align="c")
    ax_, ay = ar_xy
    atom = shape(
        grp.shapes,
        MSO_SHAPE.OVAL,
        ax_ - r_ar,
        ay - r_ar,
        2 * r_ar,
        2 * r_ar,
        fill="D9E1E7",
        line=MUTED,
        lw=0.6,
        name="Argon atom",
    )
    label_shape(atom, "Ar", size, bold=True)


def funnel(shapes, x0, x1, y0, y1, neck):
    mid = (x0 + x1) / 2
    points = [(x0, y0), (x1, y0), (mid + neck / 2, y1), (mid - neck / 2, y1), (x0, y0)]
    return poly(
        shapes, points, closed=True, fill="E7EEF4", color=NAVY, lw=0.9, name="Selection funnel"
    )


def folder(shapes, x, y, w, h, tab):
    points = [
        (x, y + tab * 0.18),
        (x + tab, y + tab * 0.18),
        (x + tab * 1.18, y),
        (x + w, y),
        (x + w, y + h),
        (x, y + h),
        (x, y + tab * 0.18),
    ]
    return poly(
        shapes, points, closed=True, fill=PANEL, color=MUTED, lw=0.75, name="result/ folder"
    )


def panel(shapes, x, y, w, h, name):
    return shape(
        shapes, MSO_SHAPE.ROUNDED_RECTANGLE, x, y, w, h, fill=PANEL, radius=0.12, name=name
    )


def delivery_box(shapes, x, y, w, h, s, caption="reactions · values · units · sources"):
    grp = group(shapes, "delivery.yaml")
    shape(
        grp.shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        x,
        y,
        w,
        h,
        fill=WHITE,
        line=PASS,
        lw=1.0,
        radius=0.08,
    )
    text(
        grp.shapes,
        x + 0.1 * s,
        y + 0.05 * s,
        w - 0.2,
        0.2 * s,
        "delivery.yaml",
        8.5 * s,
        bold=True,
        color=PASS,
        font=MONO,
    )
    lines = caption.count("\n") + 1
    body_top, body_bottom = y + 0.3 * s, y + h - (0.06 + 0.15 * lines) * s
    for k in range(3):
        yy = body_top + (body_bottom - body_top) * (0.25 + k * 0.25)
        line(grp.shapes, x + 0.12 * s, yy, x + w * 0.42, yy, color=FAINT, lw=0.6)
    curve = group(grp.shapes, "Icon: cross-section table")
    size = min(body_bottom - body_top, w * 0.4)
    icon_curve(curve.shapes, x + w * 0.72, (body_top + body_bottom) / 2, size, MUTED, "sigma")
    text(
        grp.shapes,
        x + 0.1 * s,
        body_bottom,
        w - 0.15,
        0.15 * s * lines,
        caption,
        6.6 * s,
        color=MUTED,
        anchor="t",
    )


def model_box(shapes, x, y, w, h, s, *, stacked=False):
    grp = group(shapes, "Receiving model")
    shape(
        grp.shapes,
        MSO_SHAPE.ROUNDED_RECTANGLE,
        x,
        y,
        w,
        h,
        fill=WHITE,
        line=MUTED,
        lw=0.75,
        dashed=True,
        radius=0.1,
    )
    reactor = group(grp.shapes, "Icon: plasma reactor")
    if stacked:  # icon above the label for a narrow box
        icon_reactor(reactor.shapes, x + w / 2, y + h * 0.27, h * 0.36)
        text(
            grp.shapes,
            x + 0.05,
            y + h * 0.5,
            w - 0.1,
            h * 0.3,
            "Plasma /\nfluid model",
            8.5 * s,
            bold=True,
            align="c",
            anchor="t",
        )
        text(
            grp.shapes,
            x + 0.05,
            y + h * 0.82,
            w - 0.1,
            h * 0.12,
            "rates, transport",
            6.6 * s,
            color=MUTED,
            align="c",
        )
    else:
        icon_reactor(reactor.shapes, x + 0.1 * s + h * 0.28, y + h / 2, h * 0.56)
        tx = x + 0.2 * s + h * 0.56
        text(
            grp.shapes,
            tx,
            y + h * 0.18,
            x + w - tx - 0.04,
            h * 0.4,
            "Plasma /\nfluid model",
            8.5 * s,
            bold=True,
            anchor="t",
        )
        text(
            grp.shapes,
            tx,
            y + h * 0.66,
            x + w - tx - 0.04,
            h * 0.18,
            "rates, transport",
            6.6 * s,
            color=MUTED,
        )
    text(
        shapes,
        x,
        y - 0.2 * s,
        w,
        0.16 * s,
        "your model",
        6.6 * s,
        color=MUTED,
        italic=True,
        align="c",
    )


def result_box(shapes, x, y, w, h, s):
    grp = group(shapes, "result/")
    folder(grp.shapes, x, y, w, h, 0.42 * s)
    text(
        grp.shapes,
        x + 0.12 * s,
        y + 0.1 * s,
        w - 0.2,
        0.2 * s,
        "result/",
        9 * s,
        bold=True,
        font=MONO,
    )
    saved = "every candidate with verdicts,\nvalues, sources and reasons"
    text(
        grp.shapes,
        x + 0.12 * s,
        y + 0.3 * s,
        w - 0.2,
        0.32 * s,
        saved,
        7.5 * s,
        color=MUTED,
        anchor="t",
    )
    text(
        grp.shapes,
        x + 0.12 * s,
        y + h - 0.22 * s,
        w - 0.2,
        0.16 * s,
        "rgen needs · records · view",
        7 * s,
        color=MUTED,
        font=MONO,
    )


def missing_note(shapes, x, y, s):
    grp = group(shapes, "Missing evidence")
    icon = group(grp.shapes, "Icon: run again")
    icon_rerun(icon.shapes, x + 0.17 * s, y + 0.22 * s, 0.15 * s, MUTED)
    text(
        grp.shapes,
        x + 0.45 * s,
        y + 0.02 * s,
        2.8 * s,
        0.18 * s,
        "Missing evidence?",
        8.5 * s,
        bold=True,
        color=MUTED,
    )
    body = "acquire, ingest or adopt records,\nadd them to data.initial, run again"
    text(
        grp.shapes,
        x + 0.45 * s,
        y + 0.24 * s,
        2.8 * s,
        0.3 * s,
        body,
        7.5 * s,
        color=MUTED,
        anchor="t",
    )


def set_title(slide, label, x, y, w, h, size, sub=None, sub_size=None):
    title = slide.shapes.title
    title.left, title.top, title.width, title.height = emu(x), emu(y), emu(w), emu(h)
    frame_setup(title.text_frame, anchor="t")
    title.text_frame.text = ""
    fill_text(title.text_frame, label, size, bold=True)
    if sub:
        text(slide.shapes, x, y + h, w, sub_size / 50, sub, sub_size, color=MUTED, name="Subtitle")


# --------------------------------------------------------------------------- slides


def slide_overview(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[5])
    set_title(slide, "plasma-reactgen", 0.4, 0.18, 9.0, 0.44, 24, SUBTITLE, 11)
    shapes = slide.shapes
    g = Stack(
        top=2.47,
        row_h=0.41,
        pitch=0.46,
        bar_x0=3.9,
        bar_x1=9.25,
        text_right=7.62,
        strands=(7.8, 8.08, 8.36, 8.64, 8.92),
        strand_top=2.41,
        icon_size=0.3,
        title_size=10.5,
        duty_size=8,
        mode_size=6.5,
        mark_d=0.2,
        mark_size=8,
        source_right=3.62,
        calc_left=9.45,
        tag_h=0.19,
        tag_size=7.5,
        tag_offset=0.105,
        tag_gap=0.05,
        records_x=0.4,
    )
    # Feed and candidate generation.
    feed = group(shapes, "Feed")
    panel(feed.shapes, 0.4, 0.98, 3.0, 1.02, "Feed panel")
    text(feed.shapes, 0.52, 1.03, 1.0, 0.2, "Feed", 11, bold=True)
    doc = group(feed.shapes, "Icon: config.yaml")
    icon_config(doc.shapes, 0.82, 1.5, 0.48)
    text(feed.shapes, 0.42, 1.78, 0.8, 0.16, "config.yaml", 7.5, font=MONO, align="c")
    particles(feed.shapes, (1.5, 1.42), (2.0, 1.42), 0.055, 0.16, 8)
    text(
        feed.shapes,
        2.3,
        1.3,
        1.05,
        0.34,
        "gases and supplies,\nsearch limits",
        7.5,
        color=MUTED,
        anchor="t",
    )
    line(shapes, 3.43, 1.49, 3.86, 1.49, color=INK, lw=0.9, end=True, head="med")
    text(shapes, 3.4, 1.26, 0.5, 0.16, "rgen run", 7, color=MUTED, font=MONO, align="c")

    generation = group(shapes, "Candidate generation")
    panel(generation.shapes, 3.9, 0.98, 5.35, 1.02, "Candidate generation panel")
    text(generation.shapes, 4.02, 1.03, 2.5, 0.2, "Candidate generation", 11, bold=True)
    scope = "states \u00d7 processes within\ndepth and atom limits"
    text(generation.shapes, 4.02, 1.3, 2.0, 0.34, scope, 7.5, color=MUTED, anchor="t")
    nodes = {
        "Ar": (6.35, 1.62, "Ar"),
        "Ar*": (7.15, 1.3, "Ar*"),
        "Ar+": (7.95, 1.62, "Ar$^{+}$"),
        "Ar-": (7.15, 1.84, "Ar$^{-}$"),
    }
    edges = (
        ("Ar", "Ar*", "excitation", (6.93, 1.3, "r")),
        ("Ar*", "Ar+", "", (0, 0, "l")),
        ("Ar", "Ar+", "ionization", (7.15, 1.535, "c")),
        ("Ar", "Ar-", "attachment", (6.93, 1.87, "r")),
    )
    network(generation.shapes, nodes, 0.14, 7.5, 6.5, edges)
    fan_x, fan_y = 8.36, 1.86
    line(generation.shapes, 8.08, 1.7, fan_x - 0.03, fan_y - 0.02, color=MUTED, lw=0.6)
    shape(
        generation.shapes,
        MSO_SHAPE.OVAL,
        fan_x - 0.03,
        fan_y - 0.03,
        0.06,
        0.06,
        fill=INK,
        name="Candidate bundle",
    )
    for x in g.strands:
        line(generation.shapes, fan_x, fan_y, x, g.strand_top, color=INK, lw=0.75)
    text(
        generation.shapes, 8.5, 1.12, 0.72, 0.3, "candidate\nchannels", 6.5, color=MUTED, anchor="t"
    )

    legend(shapes, 9.5, 1.08, 7.5, rows=3, d=0.16)
    column_headers(slide, g, 2.07, 10, 7)
    bottom = draw_stack(slide, g)
    draw_overview_outputs(shapes, g, bottom)
    slide.notes_slide.notes_text_frame.text = (
        "Full overview. Candidate channels from the feed pass through every assessment layer; "
        "each layer records pass, fail, unknown or not applicable. Evidence enters from the left, "
        "Psi4 operations from the right. Strands and verdict marks are schematic."
    )


def draw_overview_outputs(shapes, g, bottom):
    top = bottom + 0.11
    exits = group(shapes, "Selection")
    for index, x in enumerate(g.strands):
        if index in DELIVERED:
            line(exits.shapes, x, bottom, x, top + 0.01, color=INK, lw=0.9)
        else:
            line(exits.shapes, x, bottom, x, bottom + 0.05, color=FAINT, lw=0.75)
            shape(
                exits.shapes,
                MSO_SHAPE.OVAL,
                x - 0.025,
                bottom + 0.055,
                0.05,
                0.05,
                fill=FAINT,
                name="Held or excluded",
            )
    funnel(exits.shapes, 7.68, 9.04, top, top + 0.32, 0.4)
    text(exits.shapes, 6.3, top - 0.06, 1.25, 0.2, "Select", 10.5, bold=True, align="r")
    note = "required verdicts and quantities,\nreachable from the feed"
    text(exits.shapes, 5.6, top + 0.16, 1.95, 0.3, note, 7.5, color=MUTED, align="r", anchor="t")
    neck_y = top + 0.32
    line(shapes, 8.36, neck_y, 8.36, 6.82, color=INK, lw=0.9)
    line(shapes, 8.36, 6.82, 9.43, 6.82, color=INK, lw=0.9, end=True, head="med")
    text(shapes, 8.45, 6.63, 0.9, 0.15, "rgen export", 7, color=MUTED, font=MONO)
    delivery_box(shapes, 9.45, 6.38, 1.72, 0.86, 1.0)
    line(shapes, 11.17, 6.81, 11.38, 6.81, color=INK, lw=0.9, end=True, head="med")
    model_box(shapes, 11.4, 6.38, 1.53, 0.86, 1.0)
    line(shapes, 4.4, bottom + 0.01, 4.4, 6.3, color=MUTED, lw=0.75, end=True)
    result_box(shapes, 3.9, 6.32, 1.95, 0.9, 1.0)
    missing_note(shapes, 0.4, 6.42, 1.0)


def slide_layers(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[5])
    sub = (
        "Every layer judges every candidate. Local records are always read; "
        "online sources and Psi4 run only when configured."
    )
    set_title(
        slide,
        "Assessment layers, their evidence and calculations",
        0.5,
        0.3,
        12.3,
        0.55,
        26,
        sub,
        12,
    )
    g = Stack(
        top=1.86,
        row_h=0.54,
        pitch=0.6,
        bar_x0=4.3,
        bar_x1=9.05,
        text_right=7.42,
        strands=(7.62, 7.94, 8.26, 8.58, 8.9),
        strand_top=1.8,
        icon_size=0.38,
        title_size=13,
        duty_size=10,
        mode_size=8,
        mark_d=0.25,
        mark_size=10,
        source_right=3.98,
        calc_left=9.35,
        tag_h=0.24,
        tag_size=9.5,
        tag_offset=0.135,
        tag_gap=0.07,
        records_x=0.5,
    )
    column_headers(slide, g, 1.3, 12, 9)
    bottom = draw_stack(slide, g)
    ends = group(slide.shapes, "Strand ends")
    for index, x in enumerate(g.strands):
        if index in DELIVERED:
            line(ends.shapes, x, bottom, x, bottom + 0.2, color=INK, lw=0.9, end=True)
        else:
            line(ends.shapes, x, bottom, x, bottom + 0.06, color=FAINT, lw=0.75)
            shape(
                ends.shapes,
                MSO_SHAPE.OVAL,
                x - 0.03,
                bottom + 0.065,
                0.06,
                0.06,
                fill=FAINT,
                name="Held or excluded",
            )
    text(
        slide.shapes,
        9.15,
        bottom + 0.03,
        3.6,
        0.2,
        delivered_label(),
        9,
        color=MUTED,
    )
    legend(slide.shapes, 0.5, 7.08, 9.5, rows=1, d=0.2)
    slide.notes_slide.notes_text_frame.text = (
        "Each row is one assessment layer in the default order; "
        "dashed rows are optional layers added in assessments. "
        "Left: records the layer reads (solid: data.initial; dashed: queried when configured). "
        "Right: Psi4 operations that can supply the quantity."
    )


def slide_flow(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[5])
    sub = (
        "rgen run builds and judges the candidates; "
        "rgen export hands the selected reactions to your model."
    )
    set_title(slide, "From feed to model", 0.5, 0.3, 12.3, 0.55, 26, sub, 12)
    shapes = slide.shapes
    s = 1.25
    top, height = 1.68, 2.8

    feed = group(shapes, "Feed")
    panel(feed.shapes, 0.5, top, 1.85, height, "Feed panel")
    text(feed.shapes, 0.66, top + 0.12, 1.5, 0.3, "Feed", 15, bold=True)
    doc = group(feed.shapes, "Icon: config.yaml")
    icon_config(doc.shapes, 0.98, top + 1.1, 0.75)
    text(feed.shapes, 0.53, top + 1.55, 0.9, 0.22, "config.yaml", 10, font=MONO, align="c")
    particles(feed.shapes, (1.6, top + 0.98), (1.98, top + 0.98), 0.075, 0.22, 11)
    text(
        feed.shapes,
        0.66,
        top + 2.05,
        1.6,
        0.5,
        "gases and supplies,\nsearch limits",
        10.5,
        color=MUTED,
        anchor="t",
    )

    generation = group(shapes, "Candidate generation")
    panel(generation.shapes, 2.85, top, 3.1, height, "Candidate generation panel")
    text(generation.shapes, 3.01, top + 0.12, 2.8, 0.3, "Candidate generation", 15, bold=True)
    scope = "states \u00d7 processes within\ndepth and atom limits"
    text(generation.shapes, 3.01, top + 0.5, 2.8, 0.45, scope, 10.5, color=MUTED, anchor="t")
    y0 = top + 1.8
    nodes = {
        "Ar": (3.4, y0, "Ar"),
        "Ar*": (4.4, y0 - 0.5, "Ar*"),
        "Ar+": (5.4, y0, "Ar$^{+}$"),
        "Ar-": (4.4, y0 + 0.55, "Ar$^{-}$"),
    }
    edges = (
        ("Ar", "Ar*", "excitation", (4.08, y0 - 0.53, "r")),
        ("Ar*", "Ar+", "", (0, 0, "l")),
        ("Ar", "Ar+", "ionization", (4.4, y0 - 0.11, "c")),
        ("Ar", "Ar-", "attachment", (4.08, y0 + 0.6, "r")),
    )
    network(generation.shapes, nodes, 0.22, 11, 9, edges)

    strands, strand_bottom = draw_compact_layers(shapes, 6.45, top, 3.0, height)
    legend(shapes, 9.9, top + 0.55, 10.5, rows=5, per_row=1, d=0.22, styles=False)

    # Arrows between the panels, labelled on top of the panel edges.
    line(shapes, 2.39, top + 1.25, 2.81, top + 1.25, color=INK, lw=1.0, end=True, head="med")
    text(shapes, 2.25, top + 0.97, 0.7, 0.2, "rgen run", 9, color=MUTED, font=MONO, align="c")
    line(shapes, 5.99, top + 1.25, 6.41, top + 1.25, color=INK, lw=1.0, end=True, head="med")
    text(
        shapes,
        5.85,
        top + 0.78,
        0.7,
        0.4,
        "candidate\nchannels",
        9,
        color=MUTED,
        align="c",
        anchor="b",
    )

    y2 = top + height + 0.42
    exits = group(shapes, "Selection")
    for index, x in enumerate(strands):
        if index in DELIVERED:
            line(exits.shapes, x, strand_bottom, x, y2 + 0.01, color=INK, lw=0.9)
        else:
            line(exits.shapes, x, strand_bottom, x, strand_bottom + 0.07, color=FAINT, lw=0.75)
            shape(
                exits.shapes,
                MSO_SHAPE.OVAL,
                x - 0.03,
                strand_bottom + 0.075,
                0.06,
                0.06,
                fill=FAINT,
                name="Held or excluded",
            )
    centre = sum(strands) / len(strands)
    funnel(exits.shapes, centre - 0.6, centre + 0.6, y2, y2 + 0.48, 0.3)
    text(exits.shapes, 6.9, y2 - 0.02, 1.35, 0.3, "Select", 14, bold=True, align="r")
    note = "required verdicts\nand quantities,\nreachable from\nthe feed"
    text(exits.shapes, 6.75, y2 + 0.32, 1.5, 0.75, note, 10, color=MUTED, align="r", anchor="t")

    neck = y2 + 0.48
    line(shapes, centre, neck, centre, y2 + 0.85, color=INK, lw=1.0)
    line(shapes, centre, y2 + 0.85, 9.83, y2 + 0.85, color=INK, lw=1.0, end=True, head="med")
    text(shapes, centre + 0.08, y2 + 0.62, 0.85, 0.2, "rgen export", 9, color=MUTED, font=MONO)
    delivery_box(
        shapes, 9.85, y2 + 0.15, 1.45, 1.4, s, caption="reactions · values\nunits · sources"
    )
    line(shapes, 11.3, y2 + 0.85, 11.5, y2 + 0.85, color=INK, lw=1.0, end=True, head="med")
    model_box(shapes, 11.52, y2 + 0.15, 1.31, 1.4, s, stacked=True)

    line(shapes, 6.75, top + height + 0.02, 6.75, y2 + 0.85, color=MUTED, lw=0.9)
    line(shapes, 6.75, y2 + 0.85, 6.57, y2 + 0.85, color=MUTED, lw=0.9, end=True, head="med")
    result_box(shapes, 3.3, y2 + 0.15, 3.25, 1.4, s)
    missing_note(shapes, 0.5, y2 + 0.3, s)
    slide.notes_slide.notes_text_frame.text = (
        "The feed and search limits define the candidate channels. "
        "All layers judge every candidate; the selection keeps channels that meet "
        "the required verdicts and quantities and are reachable from the feed. "
        "Everything stays in result/; rgen export writes delivery.yaml for the model."
    )


def draw_compact_layers(shapes, x, top, w, height):
    """Layer names with their verdict marks; returns the strand positions and their lower end."""
    grp = group(shapes, "Assessment layers (compact)")
    panel(grp.shapes, x, top, w, height, "Assessment layers panel")
    text(grp.shapes, x + 0.16, top + 0.12, w - 0.3, 0.3, "Assessment layers", 15, bold=True)
    strands = [x + w - 0.95 + k * 0.19 for k in range(5)]
    pitch, row_h, y0 = 0.27, 0.23, top + 0.55
    bottom = y0 + pitch * 7 + row_h + 0.05
    strand_group = group(grp.shapes, "Candidate strands")
    for sx in strands:
        line(strand_group.shapes, sx, y0 - 0.05, sx, bottom, color=INK, lw=0.6)
    for index, (key, title, _duty, marks, mode, _sources, _calcs) in enumerate(LAYERS):
        y = y0 + index * pitch
        row = group(grp.shapes, f"Layer: {title}")
        bar = shape(
            row.shapes,
            MSO_SHAPE.ROUNDED_RECTANGLE,
            x + 0.12,
            y,
            w - 0.24,
            row_h,
            fill=WHITE,
            line={"default": NAVY, "optional": FAINT, "always": RULE}[mode],
            lw=0.75,
            dashed=mode == "optional",
            radius=0.05,
            name=f"Layer bar: {title}",
        )
        color = INK if mode != "optional" else MUTED
        label_shape(
            bar, title, 10, bold=mode == "default", align="l", color=color, margins=(0.36, 0, 0, 0)
        )
        layer_icon(row.shapes, key, x + 0.28, y + row_h / 2, 0.17, mode)
        for sx, mark in zip(strands, marks, strict=True):
            verdict(row.shapes, sx, y + row_h / 2, 0.15, mark, 6.5)
    return strands, bottom


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = emu(13.333), emu(7.5)
    prs.core_properties.title = "plasma-reactgen overview"
    slide_overview(prs)
    slide_layers(prs)
    slide_flow(prs)
    target = OUT / f"{OUT.name}.pptx"
    prs.save(target)
    print(target)


if __name__ == "__main__":
    build()
