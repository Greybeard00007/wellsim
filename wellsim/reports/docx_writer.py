"""Word (.docx) output with the standard library only.

A .docx is a zip of WordprocessingML (ECMA-376) parts. python-docx needs lxml, whose compiled
DLL this machine's application-control policy blocks, so the document is written straight to
XML here, in the same wellsim layout as the PDF (``style.py``): a cover with the brand block,
document data, key figures and contents; a running header, a "Page X of Y" footer, numbered
section headings, navy-header tables with zebra rows and right-aligned numbers, tinted call-outs
with a coloured edge, numbered steps, numbered figures and a sign-off grid. Nothing outside
zipfile, struct and xml escaping is used.
"""

from __future__ import annotations

import io
import struct
import zipfile
from xml.sax.saxutils import escape

from wellsim.reports import style as S

__all__ = ["render"]

_W = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" ' \
     'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" ' \
     'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" ' \
     'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" ' \
     'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"'


def _hex(c: str) -> str:
    return c.lstrip("#").upper()


NAVY, PRIMARY, INK, INK2 = _hex(S.NAVY), _hex(S.PRIMARY), _hex(S.INK), _hex(S.INK2)
HAIR, ZEBRA, CRIT, GOODT = _hex(S.HAIRLINE), _hex(S.ZEBRA), _hex(S.CRITICAL), _hex(S.GOOD_TEXT)
PAGE_W, MARGIN = 12240, 1080  # twips: letter, 0.75 in margins
TEXT_W = PAGE_W - 2 * MARGIN
FONT, FONT_SB, FONT_L = "Segoe UI", "Segoe UI Semibold", "Segoe UI Light"


def _t(text: str) -> str:
    return f'<w:t xml:space="preserve">{escape(str(text))}</w:t>'


def _run(text: str, bold=False, italic=False, size=None, color=None, font=None, shade=None, caps=False,
         spacing=None) -> str:
    rpr = ""
    if font:
        rpr += f'<w:rFonts w:ascii="{font}" w:hAnsi="{font}" w:cs="{font}"/>'
    if bold:
        rpr += "<w:b/>"
    if italic:
        rpr += "<w:i/>"
    if caps:
        rpr += "<w:caps/>"
    if color:
        rpr += f'<w:color w:val="{color}"/>'
    if spacing:
        rpr += f'<w:spacing w:val="{spacing}"/>'
    if size:
        rpr += f'<w:sz w:val="{int(round(size * 2))}"/>'
    if shade:
        rpr += f'<w:shd w:val="clear" w:color="auto" w:fill="{shade}"/>'
    return f"<w:r>{'<w:rPr>' + rpr + '</w:rPr>' if rpr else ''}{_t(text)}</w:r>"


def _p(runs: str, style=None, ind_left=None, hanging=None, align=None, after=None, before=None, keep=False,
       border_bottom=None, border_top=None, tabs=None, page_break_before=False, line=None) -> str:
    ppr = ""
    if style:
        ppr += f'<w:pStyle w:val="{style}"/>'
    if keep:
        ppr += "<w:keepNext/>"
    if page_break_before:
        ppr += "<w:pageBreakBefore/>"
    if border_bottom or border_top:
        ppr += "<w:pBdr>"
        if border_top:
            ppr += f'<w:top w:val="single" w:sz="4" w:space="6" w:color="{border_top}"/>'
        if border_bottom:
            ppr += f'<w:bottom w:val="single" w:sz="6" w:space="4" w:color="{border_bottom}"/>'
        ppr += "</w:pBdr>"
    if tabs:
        ppr += "<w:tabs>" + "".join(f'<w:tab w:val="{k}" w:pos="{pos}"/>' for k, pos in tabs) + "</w:tabs>"
    if after is not None or before is not None or line is not None:
        ppr += ("<w:spacing" + (f' w:before="{before}"' if before is not None else "")
                + (f' w:after="{after}"' if after is not None else "")
                + (f' w:line="{line}" w:lineRule="auto"' if line is not None else "") + "/>")
    if ind_left is not None:
        ppr += f'<w:ind w:left="{ind_left}"' + (f' w:hanging="{hanging}"' if hanging else "") + "/>"
    if align:
        ppr += f'<w:jc w:val="{align}"/>'
    return f"<w:p>{'<w:pPr>' + ppr + '</w:pPr>' if ppr else ''}{runs}</w:p>"


def _borders(tag: str, spec: dict[str, tuple[int, str]]) -> str:
    out = []
    for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
        if side in spec:
            sz, col = spec[side]
            out.append(f'<w:{side} w:val="single" w:sz="{sz}" w:space="0" w:color="{col}"/>')
        else:
            out.append(f'<w:{side} w:val="nil"/>')
    return f"<w:{tag}>{''.join(out)}</w:{tag}>"


def _cell(content: str, width: int, fill=None, borders: dict | None = None, valign="center", mar=None) -> str:
    tcpr = f'<w:tcW w:w="{width}" w:type="dxa"/>'
    if borders is not None:
        sides = []
        for side in ("top", "left", "bottom", "right"):
            if side in borders:
                sz, col = borders[side]
                sides.append(f'<w:{side} w:val="single" w:sz="{sz}" w:space="0" w:color="{col}"/>')
        tcpr += f"<w:tcBorders>{''.join(sides)}</w:tcBorders>"
    if fill:
        tcpr += f'<w:shd w:val="clear" w:color="auto" w:fill="{fill}"/>'
    if mar:
        t, left, b, r = mar
        tcpr += (f'<w:tcMar><w:top w:w="{t}" w:type="dxa"/><w:left w:w="{left}" w:type="dxa"/>'
                 f'<w:bottom w:w="{b}" w:type="dxa"/><w:right w:w="{r}" w:type="dxa"/></w:tcMar>')
    tcpr += f'<w:vAlign w:val="{valign}"/>'
    return f"<w:tc><w:tcPr>{tcpr}</w:tcPr>{content or _p('')}</w:tc>"


def _table(rows: list[str], widths: list[int], borders: dict | None = None, cell_mar=(70, 110, 70, 110),
           spacing: int = 0) -> str:
    grid = "".join(f'<w:gridCol w:w="{w}"/>' for w in widths)
    t, left, b, r = cell_mar
    tblpr = (f'<w:tblPr><w:tblW w:w="{sum(widths)}" w:type="dxa"/><w:jc w:val="left"/>'
             + (f'<w:tblCellSpacing w:w="{spacing}" w:type="dxa"/>' if spacing else "")
             + _borders("tblBorders", borders or {})
             + '<w:tblLayout w:type="fixed"/><w:tblCellMar>'
             f'<w:top w:w="{t}" w:type="dxa"/><w:left w:w="{left}" w:type="dxa"/><w:bottom w:w="{b}" w:type="dxa"/>'
             f'<w:right w:w="{r}" w:type="dxa"/></w:tblCellMar></w:tblPr>')
    return f"<w:tbl>{tblpr}<w:tblGrid>{grid}</w:tblGrid>{''.join(rows)}</w:tbl>"


def _tr(cells: str, header=False, height=None, cant_split=True) -> str:
    trpr = ""
    if cant_split:
        trpr += "<w:cantSplit/>"
    if header:
        trpr += "<w:tblHeader/>"
    if height:
        trpr += f'<w:trHeight w:val="{height}"/>'
    return f"<w:tr>{'<w:trPr>' + trpr + '</w:trPr>' if trpr else ''}{cells}</w:tr>"


def _png_size(png: bytes) -> tuple[int, int]:
    if png[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("images must be PNG")
    return struct.unpack(">II", png[16:24])


def _image(rid: str, idx: int, png: bytes, width_in: float) -> str:
    w_px, h_px = _png_size(png)
    cx = int(min(width_in, TEXT_W / 1440) * 914400)
    cy = int(cx * h_px / w_px)
    return (f'<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/>'
            f'<wp:docPr id="{idx}" name="Picture {idx}"/><a:graphic><a:graphicData '
            'uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic><pic:nvPicPr>'
            f'<pic:cNvPr id="{idx}" name="image{idx}.png"/><pic:cNvPicPr/></pic:nvPicPr><pic:blipFill>'
            f'<a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr>'
            f'<a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect">'
            '<a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r>')


def _field(instr: str, size=7, color=INK2) -> str:
    rpr = f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}"/><w:color w:val="{color}"/><w:sz w:val="{size * 2}"/></w:rPr>'
    return (f'<w:r>{rpr}<w:fldChar w:fldCharType="begin"/></w:r>'
            f'<w:r>{rpr}<w:instrText xml:space="preserve"> {instr} </w:instrText></w:r>'
            f'<w:r>{rpr}<w:fldChar w:fldCharType="separate"/></w:r><w:r>{rpr}<w:t>1</w:t></w:r>'
            f'<w:r>{rpr}<w:fldChar w:fldCharType="end"/></w:r>')


def render(doc) -> bytes:
    from wellsim.reports.document import (Bullets, Callout, Image, ImageRow, Para, SignOff, Steps, Table, _warnings_count,
                                          meta_value, numeric_columns, status_of)

    body: list[str] = []
    media: list[bytes] = []

    def add_image(png: bytes) -> tuple[str, int]:
        media.append(png)
        return f"rIdImg{len(media)}", len(media)

    kind = meta_value(doc, "Document", "Engineering document")
    case_name = meta_value(doc, "Well / case", "")

    # --- cover --------------------------------------------------------------------------------
    rid, idx = add_image(S.mark_png(192))
    mark = _image(rid, idx, S.mark_png(192), 0.3)
    brand = _p(mark + _run("  wellsim", size=14, color="FFFFFF", font=FONT_SB) + "<w:r><w:tab/></w:r>"
               + _run(kind, size=8, color="9DC8F7", font=FONT_SB, caps=True, spacing=20),
               tabs=[("right", TEXT_W - 2 * 400)], after=900)
    title = _p(_run(doc.title, size=25, color="FFFFFF", font=FONT_SB), after=80, line=240)
    sub = _p(_run(doc.subtitle, size=12.5, color="C9D8EA", font=FONT_L), after=0)
    body.append(_table([_tr(_cell(brand + title + sub, TEXT_W, fill=NAVY, borders={"bottom": (36, PRIMARY)},
                                  mar=(360, 400, 380, 400)))], [TEXT_W], cell_mar=(0, 0, 0, 0)))
    body.append(_p("", after=240))
    cw = TEXT_W // 3
    cells = [_p(_run(k, size=6.8, color=INK2, font=FONT_SB, caps=True, spacing=10), after=20)
             + _p(_run(v or "—", size=9.5, color=INK), after=0) for k, v in doc.meta]
    rows = []
    for i in range(0, len(cells), 3):
        chunk = cells[i:i + 3] + [""] * (3 - len(cells[i:i + 3]))
        rows.append(_tr("".join(_cell(c, cw, borders={"bottom": (4, HAIR)}, valign="top", mar=(90, 0, 120, 60))
                                for c in chunk)))
    body.append(_table(rows, [cw] * 3))
    body.append(_p("", after=200))
    if doc.highlights:
        body.append(_p(_run("Key figures", size=6.8, color=INK2, font=FONT_SB, caps=True, spacing=10), after=80))
        per = 4 if len(doc.highlights) % 4 == 0 or len(doc.highlights) > 6 else 3
        kw = TEXT_W // per
        rows = []
        for i in range(0, len(doc.highlights), per):
            chunk = doc.highlights[i:i + per]
            cs = ""
            for lab, val in chunk:
                cs += _cell(_p(_run(val, size=15, color=NAVY, font=FONT_SB), after=20)
                            + _p(_run(lab, size=7.5, color=INK2), after=0), kw, fill=ZEBRA,
                            borders={"left": (24, PRIMARY)},
                            valign="top", mar=(140, 160, 160, 120))
            cs += "".join(_cell("", kw) for _ in range(per - len(chunk)))
            rows.append(_tr(cs))
        body.append(_table(rows, [kw] * per, cell_mar=(0, 0, 0, 0), spacing=50))
        body.append(_p("", after=160))
    n_warn = _warnings_count(doc)
    if n_warn:
        txt = (_run("Attention   ", size=9, color=CRIT, font=FONT_SB, caps=True)
               + _run(f"{n_warn} warning or hold point{'s' if n_warn > 1 else ''} in this document: read them before "
                      "use.", size=9.5, color=INK))
        body.append(_table([_tr(_cell(_p(txt, after=0), TEXT_W, fill=_hex(S.TINT_CRITICAL),
                                      borders={"left": (30, CRIT)}, mar=(110, 180, 110, 180)))], [TEXT_W],
                           cell_mar=(0, 0, 0, 0)))
        body.append(_p("", after=160))
    body.append(_p(_run("Contents", size=6.8, color=INK2, font=FONT_SB, caps=True, spacing=10), after=80))
    for i, sec in enumerate(doc.sections, 1):
        body.append(_p(_run(f"{i}.", size=9.5, color=PRIMARY, font=FONT_SB) + "<w:r><w:tab/></w:r>"
                       + _run(sec.heading, size=9.5, color=INK), tabs=[("left", 400)], after=60,
                       border_bottom=None))

    # --- body ---------------------------------------------------------------------------------
    fig_n = tab_n = 0
    for i, sec in enumerate(doc.sections, 1):
        head = (_run(f" {i} ", size=11, color="FFFFFF", font=FONT_SB, shade=NAVY) + _run("   ")
                + _run(sec.heading, size=14, color=NAVY, font=FONT_SB))
        body.append(_p(head, keep=True, border_bottom=HAIR, before=120 if i > 1 else 0, after=180,
                       page_break_before=(i == 1)))
        n = 1
        for b in sec.blocks:
            if isinstance(b, Para):
                body.append(_p(_run(b.text), after=140))
            elif isinstance(b, Bullets):
                for it in b.items:
                    body.append(_p(_run("•", color=PRIMARY, font=FONT_SB) + "<w:r><w:tab/></w:r>" + _run(it),
                                   ind_left=300, hanging=300, after=60, tabs=[("left", 300)]))
                body.append(_p("", after=60))
            elif isinstance(b, Steps):
                n = b.start or n
                for it in b.items:
                    body.append(_p(_run(f" {n} ", size=8.5, color="FFFFFF", font=FONT_SB, shade=PRIMARY)
                                   + "<w:r><w:tab/></w:r>" + _run(it), ind_left=480, hanging=480, after=110,
                                   tabs=[("left", 480)]))
                    n += 1
            elif isinstance(b, Table):
                ws = b.widths or [1.0] * len(b.header)
                tot = sum(ws)
                widths = [int(TEXT_W * w / tot) for w in ws]
                num = numeric_columns(b)
                if b.caption:
                    tab_n += 1
                    body.append(_p(_run(f"Table {tab_n}. {b.caption}", italic=True, size=8, color=INK2), keep=True,
                                   after=60))
                rows = [_tr("".join(_cell(_p(_run(h, size=7.8, color="FFFFFF", font=FONT_SB), after=0,
                                             align="right" if num[j] else None), w, NAVY)
                                    for j, (h, w) in enumerate(zip(b.header, widths))), header=True)]
                for ri, r in enumerate(b.rows):
                    hl = ri in b.highlight_rows
                    fill = _hex(S.TINT_CRITICAL) if hl else (ZEBRA if ri % 2 else None)
                    cs = ""
                    for j, (v, w) in enumerate(zip(r, widths)):
                        stt = status_of(v)
                        if stt:
                            run = _run(v, size=8.2, font=FONT_SB, color=GOODT if stt == "good" else CRIT)
                        else:
                            run = _run(v, size=8.2)
                        brd = {"bottom": (4, HAIR)}
                        if hl and j == 0:
                            brd["left"] = (24, CRIT)
                        cs += _cell(_p(run, after=0, align="right" if num[j] else None), w, fill, borders=brd)
                    rows.append(_tr(cs))
                body.append(_table(rows, widths))
                body.append(_p("", after=100))
            elif isinstance(b, Image):
                rid, idx = add_image(b.png)
                fig_n += 1
                body.append(_p(_image(rid, idx, b.png, b.width_in), align="center", keep=True, after=60))
                body.append(_p(_run(f"Figure {fig_n}. {b.caption}" if b.caption else f"Figure {fig_n}.", italic=True,
                                    size=8, color=INK2), after=200))
            elif isinstance(b, ImageRow):
                tot = sum(im.width_in for im in b.images)
                scale = min(1.0, (TEXT_W / 1440 - 0.1 * (len(b.images) - 1)) / tot)
                ws = [int(TEXT_W * im.width_in / tot) for im in b.images]
                cs = ""
                for im, w in zip(b.images, ws):
                    rid, idx = add_image(im.png)
                    cs += _cell(_p(_image(rid, idx, im.png, im.width_in * scale), after=0, align="center"), w,
                                valign="top", mar=(0, 0, 0, 0))
                fig_n += 1
                body.append(_table([_tr(cs)], ws, cell_mar=(0, 0, 0, 0)))
                body.append(_p(_run(f"Figure {fig_n}. {b.caption}" if b.caption else f"Figure {fig_n}.", italic=True,
                                    size=8, color=INK2), after=200, before=60))
            elif isinstance(b, Callout):
                lab, edge, tint, txt = {
                    "warning": ("WARNING", S.CRITICAL, S.TINT_CRITICAL, S.CRITICAL),
                    "hold": ("HOLD POINT", S.WARNING, S.TINT_WARNING, "#8A5A00"),
                }.get(b.kind, ("NOTE", S.PRIMARY, S.TINT_NOTE, S.PRIMARY))
                content = (_p(_run(lab, size=7.6, color=_hex(txt), font=FONT_SB, caps=True, spacing=10), after=40)
                           + _p(_run(b.text), after=0))
                body.append(_table([_tr(_cell(content, TEXT_W, fill=_hex(tint), borders={"left": (30, _hex(edge))},
                                              mar=(130, 200, 140, 200)))], [TEXT_W], cell_mar=(0, 0, 0, 0)))
                body.append(_p("", after=120))
            elif isinstance(b, SignOff):
                widths = [int(TEXT_W * x) for x in (0.3, 0.25, 0.3, 0.15)]
                rows = [_tr("".join(_cell(_p(_run(h, size=7.8, color="FFFFFF", font=FONT_SB), after=0), w, NAVY)
                                    for h, w in zip(["Role", "Name", "Signature", "Date"], widths)), header=True)]
                for role in b.roles:
                    rows.append(_tr(_cell(_p(_run(role, size=8.5), after=0), widths[0])
                                    + "".join(_cell(_p(""), w) for w in widths[1:]), height=620))
                body.append(_table(rows, widths, borders={"top": (4, HAIR), "left": (4, HAIR), "bottom": (4, HAIR),
                                                          "right": (4, HAIR), "insideH": (4, HAIR),
                                                          "insideV": (4, HAIR)}))

    sect = ('<w:sectPr><w:headerReference w:type="default" r:id="rIdHdr"/>'
            '<w:headerReference w:type="first" r:id="rIdHdrFirst"/>'
            '<w:footerReference w:type="default" r:id="rIdFtr"/><w:footerReference w:type="first" r:id="rIdFtr"/>'
            f'<w:pgSz w:w="{PAGE_W}" w:h="15840"/><w:pgMar w:top="1080" w:right="{MARGIN}" w:bottom="1080" '
            f'w:left="{MARGIN}" w:header="560" w:footer="560" w:gutter="0"/><w:titlePg/></w:sectPr>')
    document = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document {_W}><w:body>'
                f'{"".join(body)}{sect}</w:body></w:document>')
    hmark = _image("rIdHdrMark", 900, S.mark_png(96), 0.16)
    header = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:hdr {_W}>'
              + _p(hmark + _run("  wellsim", size=8, color=NAVY, font=FONT_SB) + _run("  ·  " + kind, size=8, color=INK2)
                   + "<w:r><w:tab/></w:r>" + _run(case_name, size=8, color=INK2),
                   tabs=[("right", TEXT_W)], border_bottom=HAIR, after=0) + "</w:hdr>")
    header_first = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:hdr {_W}>' + _p("") + "</w:hdr>")
    footer = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:ftr {_W}>'
              + _p(_run(doc.footer, size=7, color=INK2) + "<w:r><w:tab/></w:r>" + _run("Page ", size=7, color=INK2)
                   + _field("PAGE") + _run(" of ", size=7, color=INK2) + _field("NUMPAGES"),
                   tabs=[("right", TEXT_W)], border_top=HAIR, after=0) + "</w:ftr>")
    styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
              f'<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:cs="{FONT}"/>'
              f'<w:color w:val="{INK}"/><w:sz w:val="19"/></w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>'
              '<w:spacing w:after="120" w:line="276" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>'
              '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>'
              '</w:styles>')
    hdr_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships '
                'xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rIdHdrMark" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" '
                'Target="media/hdrmark.png"/></Relationships>')
    rels = ['<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
            'Target="styles.xml"/>',
            '<Relationship Id="rIdHdr" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" '
            'Target="header1.xml"/>',
            '<Relationship Id="rIdHdrFirst" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
            'header" Target="header2.xml"/>',
            '<Relationship Id="rIdFtr" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" '
            'Target="footer1.xml"/>']
    rels += [f'<Relationship Id="rIdImg{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
             f'image" Target="media/image{i}.png"/>' for i in range(1, len(media) + 1)]
    doc_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships '
                'xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' + "".join(rels) + "</Relationships>")
    ct = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types '
          'xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
          '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
          '<Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/>'
          '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'wordprocessingml.document.main+xml"/><Override PartName="/word/styles.xml" ContentType="application/'
          'vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/><Override PartName="/word/header1.xml" '
          'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.header+xml"/><Override '
          'PartName="/word/header2.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.'
          'header+xml"/><Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-'
          'officedocument.wordprocessingml.footer+xml"/><Override PartName="/docProps/core.xml" '
          'ContentType="application/vnd.openxmlformats-package.core-properties+xml"/></Types>')
    root_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships '
                 'xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" '
                 'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
                 'Target="word/document.xml"/><Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/'
                 '2006/relationships/metadata/core-properties" Target="docProps/core.xml"/></Relationships>')
    core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><cp:coreProperties '
            'xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/"><dc:title>' + escape(doc.title) +
            '</dc:title><dc:subject>' + escape(doc.subtitle) + '</dc:subject><dc:creator>wellsim</dc:creator>'
            '</cp:coreProperties>')
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", ct)
        z.writestr("_rels/.rels", root_rels)
        z.writestr("docProps/core.xml", core)
        z.writestr("word/document.xml", document)
        z.writestr("word/styles.xml", styles)
        z.writestr("word/header1.xml", header)
        z.writestr("word/header2.xml", header_first)
        z.writestr("word/_rels/header1.xml.rels", hdr_rels)
        z.writestr("word/footer1.xml", footer)
        z.writestr("word/_rels/document.xml.rels", doc_rels)
        z.writestr("word/media/hdrmark.png", S.mark_png(96))
        for i, png in enumerate(media, 1):
            z.writestr(f"word/media/image{i}.png", png)
    return out.getvalue()
