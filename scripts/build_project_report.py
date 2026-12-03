"""Render the application report from its editable Markdown and committed figures."""

import re
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

import reportlab
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Table, TableStyle


REPORT = Path(__file__).resolve().parents[1] / "report"
PDF = REPORT / "Multan_thermal_sharpening.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 43
WIDTH = PAGE_W - 2*MARGIN - 12  # Platypus frames add six points of padding per side.
INK = colors.HexColor("#17272B")
TEAL = colors.HexColor("#176561")
MUTED = colors.HexColor("#475D61")
RULE = colors.HexColor("#CFDAD8")
LINK = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")


def rich(line):
    """The PDF carries external citations. Repository evidence links live in the source."""
    line = re.sub(r"(?:\s*·?\s*\[[^\]]+\]\(\.\./[^)]+\))+$", "", line)
    line = escape(line)
    line = LINK.sub(lambda m: f'<a href={quoteattr(m[2])} color="#176561">{m[1]}</a>', line)
    line = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", line)
    line = line.replace("^0.625", "<super>0.625</super>")
    line = re.sub(r"`([^`]+)`", r'<font name="Courier" size="9">\1</font>', line)
    return line


def style(name, size, leading, font="ReportSans", color=INK, **kwargs):
    return ParagraphStyle(name, fontName=font, fontSize=size, leading=leading, textColor=color, **kwargs)


def make_table(block):
    raw = [[s.strip() for s in line.strip("|").split("|")] for line in block.splitlines()]
    widths = {
        "Method": [.28, .72], "Registered comparison": [.30, .21, .22, .27],
        "Input and reference grid": [.40, .20, .20, .20], "Check on the exported map": [.70, .30],
        "WorldCover group": [.16, .205, .205, .225, .205],
    }[raw[0][0]]
    rows = []
    dense = raw[0][0] == "WorldCover group"
    for i, row in enumerate([raw[0], *raw[2:]]):
        cells = []
        for j, value in enumerate(row):
            right = j > 0 and raw[1][j].endswith(":")
            cell = style("cell", 8.0 if dense else 9.3, 11 if dense else 13,
                         "ReportSansBold" if i == 0 else "ReportSans", color=TEAL if i == 0 else INK,
                         alignment=TA_RIGHT if right else TA_LEFT)
            cells.append(Paragraph(rich(value), cell))
        rows.append(cells)
    table = Table(rows, colWidths=[WIDTH*v for v in widths], repeatRows=1, spaceBefore=4, spaceAfter=12)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E4EFED")),
        ("LINEBELOW", (0, 0), (-1, -1), .42, RULE),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 5), ("RIGHTPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ]))
    return table


def page_furniture(canvas, doc):
    canvas.saveState()
    canvas.setStrokeColor(RULE)
    canvas.line(MARGIN+6, 41, PAGE_W-MARGIN-6, 41)
    canvas.setFont("ReportSans", 8)
    canvas.setFillColor(MUTED)
    canvas.drawString(MARGIN+6, 26, "Musab Shahid   /   Thermal sharpening in Multan")
    canvas.drawRightString(PAGE_W-MARGIN-6, 26, str(doc.page))
    canvas.restoreState()


def main():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for name, filename in [("ReportSans", "Vera.ttf"), ("ReportSansBold", "VeraBd.ttf")]:
        pdfmetrics.registerFont(TTFont(name, str(fonts / filename)))
    pdfmetrics.registerFontFamily("ReportSans", normal="ReportSans", bold="ReportSansBold")
    body = style("body", 10.5, 15.2, spaceAfter=9)
    caption = style("caption", 8.6, 12, color=MUTED, spaceBefore=5, spaceAfter=10)
    section = style("section", 24, 28, "Times-Bold", spaceAfter=14, keepWithNext=True)
    subhead = style("subhead", 14, 18, "Times-Bold", spaceBefore=5, spaceAfter=5, keepWithNext=True)
    story = []
    for block in (REPORT / "README.md").read_text(encoding="utf-8").strip().split("\n\n"):
        if block == "<!-- page -->":
            story.append(PageBreak())
        elif block.startswith("# "):
            story.append(Paragraph(escape(block[2:]), style("title", 32, 36, "Times-Bold", spaceAfter=9)))
        elif block.startswith("## "):
            story.append(Paragraph(escape(block[3:]), section))
        elif block.startswith("### "):
            story.append(Paragraph(escape(block[4:]), subhead))
        elif block.startswith("|"):
            story.append(make_table(block))
        elif block.startswith("!["):
            path = REPORT / LINK.fullmatch(block[1:])[2]
            w, h = ImageReader(str(path)).getSize()
            height_limit = 170 if path.name == "paired_intervals.png" else 235
            scale = min(WIDTH/w, height_limit/h)
            story.append(Image(str(path), width=w*scale, height=h*scale))
        elif block.startswith("*Figure"):
            story.append(Paragraph(rich(block.strip("*")), caption))
        elif block.startswith("Musab Shahid"):
            story.append(Paragraph(rich(block), style("byline", 9.8, 14, color=TEAL, spaceAfter=17)))
        elif block.startswith("["):
            story.append(Paragraph(rich(block), style("reference", 9, 12, spaceAfter=6)))
        else:
            story.append(Paragraph(rich(block), body))
    doc = SimpleDocTemplate(str(PDF), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN,
                            topMargin=46, bottomMargin=55, title="Sharpening Landsat surface temperature in Multan",
                            author="Musab Shahid", subject="CDE application project report", invariant=1)
    doc.build(story, onFirstPage=page_furniture, onLaterPages=page_furniture)
    print(PDF)


if __name__ == "__main__":
    main()
