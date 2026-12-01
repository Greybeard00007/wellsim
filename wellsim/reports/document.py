"""A small document model for procedures, rendered to Word (.docx) and PDF from ONE source so
the two formats always say the same thing (D5)."""

from __future__ import annotations

import io
from dataclasses import dataclass, field
from typing import Union

__all__ = ["Para", "Bullets", "Steps", "Table", "Image", "Callout", "SignOff", "Section", "Document",
           "to_docx", "to_pdf"]


@dataclass
class Para:
    text: str


@dataclass
class Bullets:
    items: list[str]


@dataclass
class Steps:
    items: list[str]  # numbered; continues across Steps blocks in a section when start is None
    start: int | None = None


@dataclass
class Table:
    header: list[str]
    rows: list[list[str]]
    widths: list[float] | None = None  # relative
    caption: str = ""
    highlight_rows: list[int] = field(default_factory=list)


@dataclass
class Image:
    png: bytes
    caption: str = ""
    width_in: float = 6.0


@dataclass
class Callout:
    kind: str  # "warning" | "note" | "hold"
    text: str


@dataclass
class SignOff:
    roles: list[str]


Block = Union[Para, Bullets, Steps, Table, Image, Callout, SignOff]


@dataclass
class Section:
    heading: str
    blocks: list[Block] = field(default_factory=list)


@dataclass
class Document:
    title: str
    subtitle: str
    meta: list[tuple[str, str]]
    sections: list[Section]
    footer: str = "Prepared with wellsim. Engineering output: review and approve before use."


_ACCENT = (0x1F, 0x3A, 0x5F)
_WARN = (0xB0, 0x3A, 0x2E)
_LIGHT = (0xEE, 0xF2, 0xF7)


# --- Word -----------------------------------------------------------------------------------------

def to_docx(doc: Document) -> bytes:
    """Word output, standard library only (see ``docx_writer``)."""
    from wellsim.reports.docx_writer import render

    return render(doc)


# --- PDF ------------------------------------------------------------------------------------------

def to_pdf(doc: Document) -> bytes:
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_CENTER
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import inch
    from reportlab.platypus import (Image as RLImage, KeepTogether, ListFlowable, ListItem, Paragraph,
                                    SimpleDocTemplate, Spacer, Table as RLTable, TableStyle)
    from xml.sax.saxutils import escape

    accent = colors.Color(*(c / 255 for c in _ACCENT))
    warn = colors.Color(*(c / 255 for c in _WARN))
    light = colors.Color(*(c / 255 for c in _LIGHT))
    ss = getSampleStyleSheet()
    body = ParagraphStyle("body", parent=ss["Normal"], fontName="Helvetica", fontSize=9.5, leading=12.5)
    small = ParagraphStyle("small", parent=body, fontSize=8, leading=10)
    cellst = ParagraphStyle("cell", parent=body, fontSize=8.2, leading=10)
    cellh = ParagraphStyle("cellh", parent=cellst, fontName="Helvetica-Bold", textColor=colors.white)
    h1 = ParagraphStyle("h1", parent=ss["Heading1"], fontName="Helvetica-Bold", fontSize=13, textColor=accent,
                        spaceBefore=12, spaceAfter=6)
    title = ParagraphStyle("t", parent=body, fontName="Helvetica-Bold", fontSize=20, leading=24, textColor=accent)
    sub = ParagraphStyle("s", parent=body, fontSize=12, leading=15, textColor=colors.HexColor("#444444"))
    cap = ParagraphStyle("cap", parent=small, fontName="Helvetica-Oblique", alignment=TA_CENTER)
    width = letter[0] - 1.6 * inch

    def P(t, s=body):
        return Paragraph(escape(t), s)

    story = [P(doc.title, title), Spacer(1, 4), P(doc.subtitle, sub), Spacer(1, 10)]
    mt = RLTable([[P(k, ParagraphStyle("mk", parent=cellst, fontName="Helvetica-Bold")), P(v, cellst)]
                  for k, v in doc.meta], colWidths=[1.9 * inch, width - 1.9 * inch])
    mt.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.4, colors.grey), ("BACKGROUND", (0, 0), (0, -1), light),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]))
    story += [mt, Spacer(1, 12)]
    for i, section in enumerate(doc.sections, 1):
        story.append(P(f"{i}. {section.heading}", h1))
        n_step = 1
        for b in section.blocks:
            if isinstance(b, Para):
                story += [P(b.text), Spacer(1, 5)]
            elif isinstance(b, Bullets):
                story.append(ListFlowable([ListItem(P(it), leftIndent=12) for it in b.items], bulletType="bullet",
                                          start="•", leftIndent=12))
                story.append(Spacer(1, 5))
            elif isinstance(b, Steps):
                n_step = b.start or n_step
                for it in b.items:
                    t = RLTable([[P(f"{n_step}.", ParagraphStyle("n", parent=body, fontName="Helvetica-Bold")),
                                  P(it)]], colWidths=[0.35 * inch, width - 0.35 * inch])
                    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                                           ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
                    story.append(t)
                    n_step += 1
                story.append(Spacer(1, 5))
            elif isinstance(b, Table):
                ws = b.widths or [1.0] * len(b.header)
                tot = sum(ws)
                data = [[P(h, cellh) for h in b.header]] + [[P(v, cellst) for v in r] for r in b.rows]
                t = RLTable(data, colWidths=[width * w / tot for w in ws], repeatRows=1)
                style = [("GRID", (0, 0), (-1, -1), 0.35, colors.grey), ("BACKGROUND", (0, 0), (-1, 0), accent),
                         ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                         ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, light])]
                for r in b.highlight_rows:
                    style.append(("BACKGROUND", (0, r + 1), (-1, r + 1), colors.HexColor("#FBE5D6")))
                t.setStyle(TableStyle(style))
                story.append(t)
                if b.caption:
                    story += [Spacer(1, 2), P(b.caption, cap)]
                story.append(Spacer(1, 8))
            elif isinstance(b, Image):
                from reportlab.lib.utils import ImageReader

                ir = ImageReader(io.BytesIO(b.png))
                iw, ih = ir.getSize()
                w = min(b.width_in * inch, width)
                story.append(KeepTogether([RLImage(io.BytesIO(b.png), width=w, height=w * ih / iw),
                                           P(b.caption, cap) if b.caption else Spacer(1, 1)]))
                story.append(Spacer(1, 8))
            elif isinstance(b, Callout):
                label = {"warning": "WARNING", "hold": "HOLD POINT", "note": "NOTE"}.get(b.kind, b.kind.upper())
                col = warn if b.kind != "note" else accent
                t = RLTable([[Paragraph(f"<b><font color='{col.hexval()}'>{label}:</font></b> {escape(b.text)}", body)]],
                            colWidths=[width])
                t.setStyle(TableStyle([("BOX", (0, 0), (-1, -1), 0.8, col),
                                       ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#FDF1EC") if b.kind != "note"
                                        else light), ("LEFTPADDING", (0, 0), (-1, -1), 6)]))
                story += [t, Spacer(1, 8)]
            elif isinstance(b, SignOff):
                data = [[P(h, cellh) for h in ["Role", "Name", "Signature", "Date"]]] + \
                       [[P(r, cellst), "", "", ""] for r in b.roles]
                t = RLTable(data, colWidths=[width * x for x in (0.3, 0.25, 0.3, 0.15)],
                            rowHeights=[None] + [0.38 * inch] * len(b.roles))
                t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.35, colors.grey),
                                       ("BACKGROUND", (0, 0), (-1, 0), accent), ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]))
                story.append(t)

    def frame(canvas, d):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(colors.HexColor("#666666"))
        canvas.drawString(0.8 * inch, letter[1] - 0.5 * inch, doc.title)
        canvas.drawRightString(letter[0] - 0.8 * inch, letter[1] - 0.5 * inch, doc.meta[0][1] if doc.meta else "")
        canvas.setStrokeColor(accent)
        canvas.line(0.8 * inch, letter[1] - 0.55 * inch, letter[0] - 0.8 * inch, letter[1] - 0.55 * inch)
        canvas.drawString(0.8 * inch, 0.5 * inch, doc.footer)
        canvas.drawRightString(letter[0] - 0.8 * inch, 0.5 * inch, f"Page {d.page}")
        canvas.restoreState()

    out = io.BytesIO()
    SimpleDocTemplate(out, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.8 * inch,
                      bottomMargin=0.8 * inch, title=doc.title).build(story, onFirstPage=frame, onLaterPages=frame)
    return out.getvalue()
