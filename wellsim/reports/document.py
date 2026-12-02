"""A small document model for procedures, rendered to Word (.docx) and PDF from ONE source so
the two formats always say the same thing (D5).

Layout (both formats, the wellsim visual system in ``style.py``): a cover page with the brand band,
the title, the document data, the key figures and the contents; then running header and footer
("Page x of y"), numbered section headings, tables with a navy header, zebra rows, hairline rules and
right-aligned numbers, tinted call-outs with a coloured edge, numbered steps, numbered figures and a
sign-off grid."""

from __future__ import annotations

import io
import re
from dataclasses import dataclass, field
from typing import Union

from wellsim.reports import style as S

__all__ = ["Para", "Bullets", "Steps", "Table", "Image", "ImageRow", "Callout", "SignOff", "Section", "Document",
           "to_docx", "to_pdf", "is_numeric", "meta_value", "status_of", "numeric_columns", "draw_mark"]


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
class ImageRow:
    """Figures side by side (widths in inches, scaled to fit the text width), with one caption."""
    images: list[Image]
    caption: str = ""


@dataclass
class Callout:
    kind: str  # "warning" | "note" | "hold"
    text: str


@dataclass
class SignOff:
    roles: list[str]


Block = Union[Para, Bullets, Steps, Table, Image, ImageRow, Callout, SignOff]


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
    highlights: list[tuple[str, str]] = field(default_factory=list)  # (label, value) key figures on the cover


_NUM = re.compile(r"^[\s(]*[-+]?[\d,]*\.?\d+(\s*[-/]\s*[-+]?[\d,]*\.?\d+)?\s*(%|psi|ppg|ft|bbl|gpm|min|s)?[\s)]*$")


def is_numeric(s: str) -> bool:
    """A table cell that reads as a number (or a number range / unit), so its column is right-aligned."""
    s = s.strip()
    return bool(s) and (s in ("n/a", "-", "none") or bool(_NUM.match(s)))


def numeric_columns(t: Table) -> list[bool]:
    cols = []
    for j in range(len(t.header)):
        vals = [r[j] for r in t.rows if j < len(r) and str(r[j]).strip() not in ("", "n/a", "-")]
        cols.append(bool(vals) and all(is_numeric(str(v)) for v in vals))
    return cols


GOOD_WORDS = {"yes", "ok", "pass", "passes"}
BAD_WORDS = {"no", "fail", "fails", "exceeded"}


def status_of(v: str) -> str | None:
    """'good' / 'bad' for a pass-fail table cell, so both formats can colour it."""
    w = str(v).strip().lower()
    return "good" if w in GOOD_WORDS else "bad" if w in BAD_WORDS else None


def meta_value(doc: Document, key: str, default: str = "") -> str:
    return next((v for k, v in doc.meta if k == key), default)


def _warnings_count(doc: Document) -> int:
    return sum(1 for s in doc.sections for b in s.blocks if isinstance(b, Callout) and b.kind != "note")


# --- Word -----------------------------------------------------------------------------------------

def to_docx(doc: Document) -> bytes:
    """Word output, standard library only (see ``docx_writer``)."""
    from wellsim.reports.docx_writer import render

    return render(doc)


# --- PDF ------------------------------------------------------------------------------------------

def draw_mark(c, x: float, y: float, size: float, bg: str = S.PRIMARY, fg: str = "#FFFFFF") -> None:
    """The wellsim mark: a rounded tile with a well path that builds angle to a bit, drawn as vectors."""
    from reportlab.lib import colors

    c.saveState()
    c.setFillColor(colors.HexColor(bg))
    c.roundRect(x, y, size, size, size * 0.22, stroke=0, fill=1)
    c.setStrokeColor(colors.HexColor(fg))
    c.setLineWidth(size * 0.085)
    c.setLineCap(1)
    s = size
    c.line(x + s * 0.20, y + s * 0.80, x + s * 0.52, y + s * 0.80)  # surface
    p = c.beginPath()
    p.moveTo(x + s * 0.36, y + s * 0.80)
    p.lineTo(x + s * 0.36, y + s * 0.56)
    p.curveTo(x + s * 0.36, y + s * 0.34, x + s * 0.50, y + s * 0.26, x + s * 0.70, y + s * 0.26)
    c.drawPath(p, stroke=1, fill=0)
    c.setFillColor(colors.HexColor(fg))
    c.circle(x + s * 0.74, y + s * 0.26, s * 0.075, stroke=0, fill=1)
    c.restoreState()


def to_pdf(doc: Document) -> bytes:
    from xml.sax.saxutils import escape

    from reportlab.lib import colors
    from reportlab.lib.enums import TA_LEFT, TA_RIGHT
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import inch
    from reportlab.pdfgen import canvas as rl_canvas
    from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Flowable, Frame, Image as RLImage, KeepTogether,
                                    ListFlowable, ListItem, NextPageTemplate, PageBreak, PageTemplate, Paragraph,
                                    Spacer, Table as RLTable, TableStyle)
    from reportlab.platypus.tableofcontents import TableOfContents

    F = S.fonts()
    C = colors.HexColor
    navy, primary, ink, ink2, hair, zebra = C(S.NAVY), C(S.PRIMARY), C(S.INK), C(S.INK2), C(S.HAIRLINE), C(S.ZEBRA)
    PW, PH = letter
    M = 0.75 * inch
    W = PW - 2 * M
    kind = meta_value(doc, "Document", "Engineering document")
    case_name = meta_value(doc, "Well / case", "")

    def st(name, **kw):
        base = dict(fontName=F["regular"], fontSize=9.3, leading=13.6, textColor=ink, alignment=TA_LEFT)
        base.update(kw)
        return ParagraphStyle(name, **base)

    body = st("body", spaceAfter=0)
    cell = st("cell", fontSize=8.1, leading=10.4)
    cell_r = st("cellr", parent=None, fontSize=8.1, leading=10.4, alignment=TA_RIGHT)
    cell_h = st("cellh", fontName=F["semibold"], fontSize=7.6, leading=9.6, textColor=colors.white)
    cell_hr = st("cellhr", fontName=F["semibold"], fontSize=7.6, leading=9.6, textColor=colors.white,
                 alignment=TA_RIGHT)
    cap = st("cap", fontName=F["italic"], fontSize=7.8, leading=10, textColor=ink2)
    label = st("label", fontName=F["semibold"], fontSize=6.8, leading=8.5, textColor=ink2)
    value = st("value", fontSize=9.4, leading=12)
    kpi_v = st("kpiv", fontName=F["semibold"], fontSize=15, leading=18, textColor=navy)
    kpi_l = st("kpil", fontSize=7.4, leading=9.2, textColor=ink2)

    def P(t, s=body):
        return Paragraph(escape(str(t)), s)

    class SectionHeading(Flowable):
        """Numbered chip, heading text and a hairline; registers itself in the contents."""

        def __init__(self, num, text):
            super().__init__()
            self.num, self.text = num, text
            self.height = 30

        def wrap(self, aw, ah):
            self.width = aw
            return aw, self.height

        def draw(self):
            c = self.canv
            c.setFillColor(navy)
            c.roundRect(0, 8, 20, 18, 4, stroke=0, fill=1)
            c.setFillColor(colors.white)
            c.setFont(F["semibold"], 9.5)
            c.drawCentredString(10, 13.6, str(self.num))
            c.setFillColor(navy)
            c.setFont(F["semibold"], 13)
            c.drawString(28, 12.5, self.text)
            c.setStrokeColor(hair)
            c.setLineWidth(0.8)
            c.line(0, 2, self.width, 2)

    class StepNumber(Flowable):
        def __init__(self, n):
            super().__init__()
            self.n = n

        def wrap(self, aw, ah):
            return 18, 14

        def draw(self):
            c = self.canv
            c.setFillColor(primary)
            c.circle(7.5, 6.5, 7.5, stroke=0, fill=1)
            c.setFillColor(colors.white)
            c.setFont(F["semibold"], 7.8 if self.n < 10 else 6.8)
            c.drawCentredString(7.5, 3.8, str(self.n))

    # --- cover ------------------------------------------------------------------------------
    band_h = 3.0 * inch
    story: list = []
    title_st = st("ct", fontName=F["semibold"], fontSize=25, leading=29, textColor=colors.white)
    sub_st = st("cs", fontName=F["light"], fontSize=12.5, leading=16, textColor=C("#C9D8EA"))

    def cover_page(c, d):
        c.saveState()
        c.setFillColor(navy)
        c.rect(0, PH - band_h, PW, band_h, stroke=0, fill=1)
        c.setFillColor(primary)
        c.rect(0, PH - band_h, PW, 4, stroke=0, fill=1)
        draw_mark(c, M, PH - 0.55 * inch - 24, 24)
        c.setFillColor(colors.white)
        c.setFont(F["semibold"], 15)
        c.drawString(M + 32, PH - 0.55 * inch - 17, "wellsim")
        c.setFillColor(C("#9DC8F7"))
        c.setFont(F["semibold"], 8)
        c.drawRightString(PW - M, PH - 0.55 * inch - 15, kind.upper())
        tp = Paragraph(escape(doc.title), title_st)
        _, th = tp.wrap(W, band_h)
        sp = Paragraph(escape(doc.subtitle), sub_st)
        _, sh = sp.wrap(W, band_h)
        y0 = PH - band_h + 0.45 * inch
        sp.drawOn(c, M, y0)
        tp.drawOn(c, M, y0 + sh + 8)
        _footer(c, d, cover=True)
        c.restoreState()

    def _footer(c, d, cover=False):
        c.setStrokeColor(hair)
        c.setLineWidth(0.6)
        c.line(M, 0.62 * inch, PW - M, 0.62 * inch)
        c.setFont(F["regular"], 7)
        c.setFillColor(ink2)
        c.drawString(M, 0.45 * inch, doc.footer)

    def body_page(c, d):
        c.saveState()
        draw_mark(c, M, PH - 0.55 * inch - 11, 11)
        c.setFont(F["semibold"], 8)
        c.setFillColor(navy)
        c.drawString(M + 16, PH - 0.55 * inch - 8.6, "wellsim")
        c.setFont(F["regular"], 8)
        c.setFillColor(ink2)
        c.drawString(M + 16 + c.stringWidth("wellsim", F["semibold"], 8) + 6, PH - 0.55 * inch - 8.6, f"·  {kind}")
        c.drawRightString(PW - M, PH - 0.55 * inch - 8.6, case_name)
        c.setStrokeColor(hair)
        c.setLineWidth(0.6)
        c.line(M, PH - 0.55 * inch - 15, PW - M, PH - 0.55 * inch - 15)
        _footer(c, d)
        c.restoreState()

    # document data grid, 3 per row
    cells = [[P(k.upper(), label), P(v or "—", value)] for k, v in doc.meta]
    rows = []
    for i in range(0, len(cells), 3):
        chunk = cells[i:i + 3]
        chunk += [""] * (3 - len(chunk))
        rows.append(chunk)
    mt = RLTable(rows, colWidths=[W / 3] * 3)
    mt.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                            ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
                            ("LINEBELOW", (0, 0), (-1, -1), 0.6, hair)]))
    story += [Spacer(1, 0.15 * inch), mt, Spacer(1, 0.3 * inch)]
    if doc.highlights:
        story.append(P("KEY FIGURES", label))
        story.append(Spacer(1, 5))
        per = 4 if len(doc.highlights) % 4 == 0 or len(doc.highlights) > 6 else 3
        tiles = [[P(v, kpi_v), Spacer(1, 2), P(lab, kpi_l)] for lab, v in doc.highlights]
        grid = []
        for i in range(0, len(tiles), per):
            chunk = tiles[i:i + per]
            chunk += [""] * (per - len(chunk))
            grid.append(chunk)
        gap = 6
        kt = RLTable(grid, colWidths=[W / per] * per)
        sty = [("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 10),
               ("RIGHTPADDING", (0, 0), (-1, -1), 8), ("TOPPADDING", (0, 0), (-1, -1), 9),
               ("BOTTOMPADDING", (0, 0), (-1, -1), 10)]
        for ri, row in enumerate(grid):
            for ci, cl in enumerate(row):
                if cl != "":
                    sty += [("BACKGROUND", (ci, ri), (ci, ri), zebra), ("LINEBEFORE", (ci, ri), (ci, ri), 2.5, primary),
                            ("LINEAFTER", (ci, ri), (ci, ri), gap, colors.white),
                            ("LINEBELOW", (ci, ri), (ci, ri), gap, colors.white)]
        kt.setStyle(TableStyle(sty))
        story += [kt, Spacer(1, 0.2 * inch)]
    n_warn = _warnings_count(doc)
    if n_warn:
        chip = RLTable([[Paragraph(f"<font name='{F['semibold']}' color='{S.CRITICAL}'>ATTENTION</font>&nbsp;&nbsp;"
                                   f"{n_warn} warning or hold point{'s' if n_warn > 1 else ''} in this document: read "
                                   "them before use.", body)]], colWidths=[W])
        chip.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), C(S.TINT_CRITICAL)),
                                  ("LINEBEFORE", (0, 0), (0, 0), 3, C(S.CRITICAL)), ("LEFTPADDING", (0, 0), (-1, -1), 10),
                                  ("TOPPADDING", (0, 0), (-1, -1), 7), ("BOTTOMPADDING", (0, 0), (-1, -1), 7)]))
        story += [chip, Spacer(1, 0.2 * inch)]
    story.append(P("CONTENTS", label))
    story.append(Spacer(1, 4))
    toc = TableOfContents(dotsMinLevel=0)
    toc.levelStyles = [st("toc1", fontSize=9.6, leading=15, leftIndent=0, firstLineIndent=0)]
    story += [toc, NextPageTemplate("body"), PageBreak()]

    # --- body -------------------------------------------------------------------------------
    fig_n = tab_n = 0
    for i, section in enumerate(doc.sections, 1):
        story += [CondPageBreak(1.3 * inch), SectionHeading(i, section.heading), Spacer(1, 8)]
        n_step = 1
        for b in section.blocks:
            if isinstance(b, Para):
                story += [P(b.text), Spacer(1, 7)]
            elif isinstance(b, Bullets):
                story.append(ListFlowable(
                    [ListItem(P(it), leftIndent=13, value="•") for it in b.items], bulletType="bullet",
                    bulletColor=primary, bulletFontName=F["bold"], bulletFontSize=9, leftIndent=13, spaceAfter=2))
                story.append(Spacer(1, 7))
            elif isinstance(b, Steps):
                n_step = b.start or n_step
                for it in b.items:
                    t = RLTable([[StepNumber(n_step), P(it)]], colWidths=[0.32 * inch, W - 0.32 * inch])
                    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                                           ("TOPPADDING", (0, 0), (-1, -1), 1.5),
                                           ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]))
                    story.append(t)
                    n_step += 1
                story.append(Spacer(1, 5))
            elif isinstance(b, Table):
                ws = b.widths or [1.0] * len(b.header)
                tot = sum(ws)
                num = numeric_columns(b)
                data = [[P(h, cell_hr if num[j] else cell_h) for j, h in enumerate(b.header)]]
                def cellp(v, j):
                    stt = status_of(v)
                    if stt:
                        col = S.GOOD_TEXT if stt == "good" else S.CRITICAL
                        return Paragraph(f"<font name='{F['semibold']}' color='{col}'>{escape(str(v))}</font>", cell)
                    return P(v, cell_r if num[j] else cell)

                data += [[cellp(v, j) for j, v in enumerate(r)] for r in b.rows]
                t = RLTable(data, colWidths=[W * w / tot for w in ws], repeatRows=1)
                sty = [("BACKGROUND", (0, 0), (-1, 0), navy), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                       ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, zebra]),
                       ("LINEBELOW", (0, 1), (-1, -1), 0.5, hair), ("TOPPADDING", (0, 0), (-1, -1), 4.2),
                       ("BOTTOMPADDING", (0, 0), (-1, -1), 4.2), ("LEFTPADDING", (0, 0), (-1, -1), 6),
                       ("RIGHTPADDING", (0, 0), (-1, -1), 6)]
                for r in b.highlight_rows:
                    sty += [("BACKGROUND", (0, r + 1), (-1, r + 1), C(S.TINT_CRITICAL)),
                            ("LINEBEFORE", (0, r + 1), (0, r + 1), 2.5, C(S.CRITICAL))]
                t.setStyle(TableStyle(sty))
                if b.caption:
                    tab_n += 1
                    story += [P(f"Table {tab_n}. {b.caption}", cap), Spacer(1, 3)]
                story += [t, Spacer(1, 10)]
            elif isinstance(b, Image):
                from reportlab.lib.utils import ImageReader

                ir = ImageReader(io.BytesIO(b.png))
                iw, ih = ir.getSize()
                w = min(b.width_in * inch, W)
                fig_n += 1
                story.append(KeepTogether([RLImage(io.BytesIO(b.png), width=w, height=w * ih / iw), Spacer(1, 3),
                                           P(f"Figure {fig_n}. {b.caption}" if b.caption else f"Figure {fig_n}.", cap)]))
                story.append(Spacer(1, 10))
            elif isinstance(b, ImageRow):
                from reportlab.lib.utils import ImageReader

                tot = sum(im.width_in for im in b.images)
                scale = min(1.0, (W - 8 * (len(b.images) - 1)) / (tot * inch))
                ims, cws = [], []
                for im in b.images:
                    iw, ih = ImageReader(io.BytesIO(im.png)).getSize()
                    w = im.width_in * inch * scale
                    ims.append(RLImage(io.BytesIO(im.png), width=w, height=w * ih / iw))
                    cws.append(w + 8)
                fig_n += 1
                row = RLTable([ims], colWidths=cws)
                row.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                                         ("RIGHTPADDING", (0, 0), (-1, -1), 0)]))
                story.append(KeepTogether([row, Spacer(1, 3), P(f"Figure {fig_n}. {b.caption}" if b.caption
                                                                 else f"Figure {fig_n}.", cap)]))
                story.append(Spacer(1, 10))
            elif isinstance(b, Callout):
                lab, edge, tint, txt = {
                    "warning": ("WARNING", S.CRITICAL, S.TINT_CRITICAL, S.CRITICAL),
                    "hold": ("HOLD POINT", S.WARNING, S.TINT_WARNING, "#8A5A00"),
                }.get(b.kind, ("NOTE", S.PRIMARY, S.TINT_NOTE, S.PRIMARY))
                t = RLTable([[Paragraph(f"<font name='{F['semibold']}' color='{txt}' size='7.6'>{lab}</font><br/>"
                                        f"{escape(b.text)}", body)]], colWidths=[W])
                t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), C(tint)),
                                       ("LINEBEFORE", (0, 0), (0, 0), 3, C(edge)), ("LEFTPADDING", (0, 0), (-1, -1), 10),
                                       ("RIGHTPADDING", (0, 0), (-1, -1), 10), ("TOPPADDING", (0, 0), (-1, -1), 7),
                                       ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
                story += [t, Spacer(1, 9)]
            elif isinstance(b, SignOff):
                hdr = ["Role", "Name", "Signature", "Date"]
                data = [[P(h, cell_h) for h in hdr]] + [[P(r, cell), "", "", ""] for r in b.roles]
                t = RLTable(data, colWidths=[W * x for x in (0.3, 0.25, 0.3, 0.15)],
                            rowHeights=[None] + [0.42 * inch] * len(b.roles))
                t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), navy), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                                       ("LINEBELOW", (0, 1), (-1, -1), 0.6, hair),
                                       ("LINEAFTER", (0, 1), (-2, -1), 0.6, hair),
                                       ("BOX", (0, 0), (-1, -1), 0.6, hair), ("LEFTPADDING", (0, 0), (-1, -1), 6)]))
                story.append(KeepTogether([t]))

    class Doc(BaseDocTemplate):
        def afterFlowable(self, fl):
            if isinstance(fl, SectionHeading):
                self.notify("TOCEntry", (0, f"{fl.num}.  {fl.text}", self.page))

    class NumberedCanvas(rl_canvas.Canvas):
        """Defers each page so the footer can say 'Page x of y'."""

        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            self._pages = []

        def showPage(self):
            self._pages.append(dict(self.__dict__))
            self._startPage()

        def save(self):
            n = len(self._pages)
            for st_ in self._pages:
                self.__dict__.update(st_)
                self.setFont(F["regular"], 7)
                self.setFillColor(ink2)
                self.drawRightString(PW - M, 0.45 * inch, f"Page {self._pageNumber} of {n}")
                super().showPage()
            super().save()

    out = io.BytesIO()
    d = Doc(out, pagesize=letter, leftMargin=M, rightMargin=M, topMargin=M, bottomMargin=M, title=doc.title,
            author="wellsim", subject=doc.subtitle)
    cover_frame = Frame(M, 0.85 * inch, W, PH - band_h - 0.85 * inch - 0.1 * inch, id="cover", leftPadding=0,
                        rightPadding=0, topPadding=0, bottomPadding=0)
    body_frame = Frame(M, 0.85 * inch, W, PH - 0.85 * inch - 0.95 * inch, id="body", leftPadding=0, rightPadding=0,
                       topPadding=0, bottomPadding=0)
    d.addPageTemplates([PageTemplate("cover", [cover_frame], onPage=cover_page),
                        PageTemplate("body", [body_frame], onPage=body_page)])
    d.multiBuild(story, canvasmaker=NumberedCanvas)
    return out.getvalue()
