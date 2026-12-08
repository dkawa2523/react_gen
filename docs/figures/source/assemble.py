"""Collect the figure PDFs and their English captions into one review PDF.

    python docs/figures/source/assemble.py --out figures.pdf [--figures 2 4 5]

Each numbered folder supplies <folder>/<folder>.pdf and the "> **Figure N. ...**"
caption of its README.md. Requires pypdf and reportlab.
"""

import argparse
import re
from html import escape
from io import BytesIO
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph
from reportlab.rl_config import TTFSearchPath

FIGURES = Path(__file__).resolve().parents[1]


def caption_fonts(glyphs):
    for names in (("DejaVuSans.ttf", "DejaVuSans-Bold.ttf"), ("segoeui.ttf", "segoeuib.ttf")):
        for root in map(Path, TTFSearchPath):
            if all((root / name).is_file() for name in names):
                faces = [
                    TTFont(family, str(root / name))
                    for family, name in zip(("Caption", "CaptionBold"), names, strict=True)
                ]
                if all(glyphs.issubset(face.face.charToGlyph) for face in faces):
                    for face in faces:
                        pdfmetrics.registerFont(face)
                    return
    raise ValueError("Install DejaVu Sans or Segoe UI regular and bold in ReportLab's font path.")


def figures(numbers):
    """(heading, caption, pdf) for each numbered figure folder, optionally restricted."""
    entries = []
    for folder in sorted(FIGURES.iterdir()):
        match = re.fullmatch(r"(\d{2})_.+", folder.name)
        if not match or (numbers and int(match.group(1)) not in numbers):
            continue
        readme = (folder / "README.md").read_text(encoding="utf-8")
        caption = re.search(r"^> \*\*(Figure \d+\..+?)\*\* (.+)$", readme, re.MULTILINE)
        if caption is None:
            raise ValueError(f"{folder.name}/README.md needs one English figure caption")
        entries.append((*caption.groups(), folder / f"{folder.name}.pdf"))
    if not entries:
        raise ValueError("No figure matched the requested numbers")
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="PDF file to write")
    parser.add_argument("--figures", type=int, nargs="*", help="figure numbers (default: all)")
    args = parser.parse_args()
    captions = figures(set(args.figures or ()))
    writer = PdfWriter()
    writer.add_metadata({"/Title": "plasma-reactgen figures"})
    caption_fonts({ord(c) for heading, body, _ in captions for c in heading + body})
    width, margin = 175 * mm, 11 * mm
    title_style = ParagraphStyle("title", fontName="CaptionBold", fontSize=11, leading=15)
    body_style = ParagraphStyle("body", fontName="Caption", fontSize=9.5, leading=14)
    for heading, body, source in captions:
        (diagram,) = PdfReader(source).pages
        scale = width / float(diagram.mediabox.width)
        height = scale * float(diagram.mediabox.height)
        title = Paragraph(escape(heading), title_style)
        caption = Paragraph(escape(body), body_style)
        _, title_height = title.wrap(width, 100 * mm)
        _, body_height = caption.wrap(width, 100 * mm)
        caption_top = margin + body_height + 2 * mm + title_height
        y = caption_top + 6 * mm
        page_width, page_height = width + 2 * margin, y + height + margin
        layer = BytesIO()
        sheet = Canvas(layer, pagesize=(page_width, page_height), invariant=True)
        sheet.setFillColor(colors.HexColor("#212B34"))
        title.drawOn(sheet, margin, caption_top - title_height)
        caption.drawOn(sheet, margin, margin)
        sheet.save()
        page = writer.add_blank_page(page_width, page_height)
        page.merge_transformed_page(diagram, Transformation().scale(scale).translate(margin, y))
        page.merge_page(PdfReader(layer).pages[0])
        writer.add_outline_item(title=heading, page_number=page)
    writer.write(args.out)


if __name__ == "__main__":
    main()
