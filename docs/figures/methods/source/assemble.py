"""Collect the vector PDFs and English captions from the figure gallery."""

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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument(
        "--schemes", action="store_true", help="Assemble the algorithm scheme gallery"
    )
    choice.add_argument(
        "--workflows", action="store_true", help="Compare the three system workflow figures"
    )
    args = parser.parse_args()
    if args.workflows:
        gallery = FIGURES.parent / "schemes" / "alternatives"
        label, filename = "Layout", "workflow_layouts.pdf"
        book_title = "Three views of plasma reaction-set construction"
        diagrams = {
            "A": gallery.parent / "scheme2_workflow.pdf",
            "B": gallery / "record_flow.pdf",
            "C": gallery / "hydrogen_trace.pdf",
        }
    elif args.schemes:
        gallery = FIGURES.parent / "schemes"
        label, prefix, filename = "Scheme", "scheme", "reaction_schemes.pdf"
        book_title = "Generation and assessment of plasma reaction channels"
    else:
        gallery = FIGURES
        label, prefix, filename = "Figure", "fig", "methods_figures.pdf"
        book_title = "Plasma reaction screening and thermochemical data"
    if not args.workflows:
        diagrams = {}
        for source in gallery.glob(f"{prefix}[0-9]*_*.pdf"):
            number = source.stem.removeprefix(prefix).split("_", 1)[0]
            if number in diagrams:
                raise ValueError(f"Duplicate diagram for {label} {number}")
            diagrams[number] = source
    writer = PdfWriter()
    writer.add_metadata({"/Title": book_title})
    content = (gallery / "README.md").read_text(encoding="utf-8")
    captions = re.findall(rf"^> \*\*({label} ([A-Z]|\d+)\..+?)\*\* (.+)$", content, re.MULTILINE)
    if not captions or sorted(n for _, n, _ in captions) != sorted(diagrams):
        raise ValueError("Each figure needs one English caption in README.md")
    caption_fonts({ord(c) for heading, _, body in captions for c in heading + body})
    width, margin = 175 * mm, 11 * mm
    title_style = ParagraphStyle("title", fontName="CaptionBold", fontSize=11, leading=15)
    body_style = ParagraphStyle("body", fontName="Caption", fontSize=9.5, leading=14)
    for heading, number, body in captions:
        source = diagrams[number]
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
    writer.write(gallery / filename)


if __name__ == "__main__":
    main()
