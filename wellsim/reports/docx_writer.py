"""Word (.docx) output with the standard library only.

A .docx is a zip of WordprocessingML (ECMA-376) parts. python-docx needs lxml, whose compiled
DLL this machine's application-control policy blocks, so the procedure is written straight
to XML here: headings, paragraphs, bullets, numbered steps, shaded tables, call-outs, images,
a running header and a footer with the page number. Nothing outside zipfile, struct and xml
escaping is used.
"""

from __future__ import annotations

import io
import struct
import zipfile
from xml.sax.saxutils import escape

__all__ = ["render"]

_W = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" ' \
     'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" ' \
     'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" ' \
     'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" ' \
     'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"'
ACCENT = "1F3A5F"
WARN = "B03A2E"
LIGHT = "EEF2F7"
HILITE = "FBE5D6"
WARN_BG = "FDF1EC"
TEXT_W = 9360  # twips of text width: 8.5 in page, 1 in margins (6.5 in)


def _t(text: str) -> str:
    return f'<w:t xml:space="preserve">{escape(text)}</w:t>'


def _run(text: str, bold=False, italic=False, size=None, color=None) -> str:
    rpr = ""
    if bold:
        rpr += "<w:b/>"
    if italic:
        rpr += "<w:i/>"
    if color:
        rpr += f'<w:color w:val="{color}"/>'
    if size:
        rpr += f'<w:sz w:val="{int(size * 2)}"/>'
    return f"<w:r>{'<w:rPr>' + rpr + '</w:rPr>' if rpr else ''}{_t(text)}</w:r>"


def _p(runs: str, style=None, ind_left=None, hanging=None, align=None, after=None, keep=False) -> str:
    ppr = ""
    if style:
        ppr += f'<w:pStyle w:val="{style}"/>'
    if keep:
        ppr += "<w:keepNext/>"
    if after is not None:
        ppr += f'<w:spacing w:after="{after}"/>'
    if ind_left is not None:
        ppr += f'<w:ind w:left="{ind_left}"' + (f' w:hanging="{hanging}"' if hanging else "") + "/>"
    if align:
        ppr += f'<w:jc w:val="{align}"/>'
    return f"<w:p>{'<w:pPr>' + ppr + '</w:pPr>' if ppr else ''}{runs}</w:p>"


def _cell(content: str, width: int, fill=None) -> str:
    tcpr = f'<w:tcW w:w="{width}" w:type="dxa"/>'
    if fill:
        tcpr += f'<w:shd w:val="clear" w:color="auto" w:fill="{fill}"/>'
    tcpr += '<w:vAlign w:val="center"/>'
    return f"<w:tc><w:tcPr>{tcpr}</w:tcPr>{content}</w:tc>"


def _table(rows: list[str], widths: list[int], borders_color="999999") -> str:
    grid = "".join(f'<w:gridCol w:w="{w}"/>' for w in widths)
    b = "".join(f'<w:{s} w:val="single" w:sz="4" w:space="0" w:color="{borders_color}"/>'
                for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
    tblpr = (f'<w:tblPr><w:tblW w:w="{sum(widths)}" w:type="dxa"/><w:jc w:val="center"/><w:tblBorders>{b}</w:tblBorders>'
             '<w:tblLayout w:type="fixed"/><w:tblCellMar><w:left w:w="80" w:type="dxa"/>'
             '<w:right w:w="80" w:type="dxa"/></w:tblCellMar></w:tblPr>')
    return f"<w:tbl>{tblpr}<w:tblGrid>{grid}</w:tblGrid>{''.join(rows)}</w:tbl>"


def _tr(cells: str, header=False, height=None) -> str:
    trpr = ""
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
    cx = int(min(width_in, 6.5) * 914400)
    cy = int(cx * h_px / w_px)
    return (f'<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/>'
            f'<wp:docPr id="{idx}" name="Picture {idx}"/><a:graphic><a:graphicData '
            'uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic><pic:nvPicPr>'
            f'<pic:cNvPr id="{idx}" name="image{idx}.png"/><pic:cNvPicPr/></pic:nvPicPr><pic:blipFill>'
            f'<a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr>'
            f'<a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect">'
            '<a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r>')


def render(doc) -> bytes:
    from wellsim.reports.document import Bullets, Callout, Image, Para, SignOff, Steps, Table

    body: list[str] = []
    media: list[bytes] = []
    body.append(_p(_run(doc.title, bold=True, size=20, color=ACCENT), after=60))
    body.append(_p(_run(doc.subtitle, size=12, color="444444"), after=200))
    mw = [2700, TEXT_W - 2700]
    body.append(_table([_tr(_cell(_p(_run(k, bold=True, size=9.5)), mw[0], LIGHT) + _cell(_p(_run(v, size=9.5)), mw[1]))
                        for k, v in doc.meta], mw))
    body.append(_p(""))
    for i, sec in enumerate(doc.sections, 1):
        body.append(_p(_run(f"{i}. {sec.heading}"), style="Heading1", keep=True))
        n = 1
        for b in sec.blocks:
            if isinstance(b, Para):
                body.append(_p(_run(b.text)))
            elif isinstance(b, Bullets):
                for it in b.items:
                    body.append(_p(_run("•\t") + _run(it), ind_left=360, hanging=360, after=40))
            elif isinstance(b, Steps):
                n = b.start or n
                for it in b.items:
                    body.append(_p(_run(f"{n}.\t", bold=True) + _run(it), ind_left=500, hanging=500, after=80))
                    n += 1
            elif isinstance(b, Table):
                ws = b.widths or [1.0] * len(b.header)
                tot = sum(ws)
                widths = [int(TEXT_W * w / tot) for w in ws]
                rows = [_tr("".join(_cell(_p(_run(h, bold=True, size=8.5, color="FFFFFF")), w, ACCENT)
                                    for h, w in zip(b.header, widths)), header=True)]
                for ri, r in enumerate(b.rows):
                    fill = HILITE if ri in b.highlight_rows else (LIGHT if ri % 2 else None)
                    rows.append(_tr("".join(_cell(_p(_run(v, size=8.5)), w, fill) for v, w in zip(r, widths))))
                body.append(_table(rows, widths))
                body.append(_p(_run(b.caption, italic=True, size=8.5), align="center") if b.caption else _p(""))
            elif isinstance(b, Image):
                media.append(b.png)
                idx = len(media)
                body.append(_p(_image(f"rIdImg{idx}", idx, b.png, b.width_in), align="center"))
                if b.caption:
                    body.append(_p(_run(b.caption, italic=True, size=8.5), align="center"))
            elif isinstance(b, Callout):
                label = {"warning": "WARNING", "hold": "HOLD POINT", "note": "NOTE"}.get(b.kind, b.kind.upper())
                col = WARN if b.kind != "note" else ACCENT
                fill = WARN_BG if b.kind != "note" else LIGHT
                body.append(_table([_tr(_cell(_p(_run(label + ": ", bold=True, color=col) + _run(b.text)), TEXT_W, fill))],
                                   [TEXT_W], borders_color=col))
                body.append(_p(""))
            elif isinstance(b, SignOff):
                widths = [int(TEXT_W * x) for x in (0.3, 0.25, 0.3, 0.15)]
                rows = [_tr("".join(_cell(_p(_run(h, bold=True, size=9, color="FFFFFF")), w, ACCENT)
                                    for h, w in zip(["Role", "Name", "Signature", "Date"], widths)), header=True)]
                for role in b.roles:
                    rows.append(_tr(_cell(_p(_run(role, size=9)), widths[0]) + "".join(_cell(_p(""), w) for w in widths[1:]),
                                    height=560))
                body.append(_table(rows, widths))
    sect = ('<w:sectPr><w:headerReference w:type="default" r:id="rIdHdr"/><w:footerReference w:type="default" '
            'r:id="rIdFtr"/><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1300" w:right="1440" w:bottom="1300" '
            'w:left="1440" w:header="600" w:footer="600" w:gutter="0"/></w:sectPr>')
    document = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document {_W}><w:body>'
                f'{"".join(body)}{sect}</w:body></w:document>')
    header = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:hdr {_W}>'
              + _p(_run(doc.title, size=8.5, color="666666")) + "</w:hdr>")
    page_field = ('<w:r><w:rPr><w:sz w:val="16"/></w:rPr><w:fldChar w:fldCharType="begin"/></w:r>'
                  '<w:r><w:rPr><w:sz w:val="16"/></w:rPr><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
                  '<w:r><w:rPr><w:sz w:val="16"/></w:rPr><w:fldChar w:fldCharType="separate"/></w:r>'
                  '<w:r><w:rPr><w:sz w:val="16"/></w:rPr><w:t>1</w:t></w:r>'
                  '<w:r><w:rPr><w:sz w:val="16"/></w:rPr><w:fldChar w:fldCharType="end"/></w:r>')
    footer = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:ftr {_W}>'
              + _p(_run(doc.footer + "   Page ", size=8, color="666666") + page_field) + "</w:ftr>")
    styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
              '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>'
              '<w:sz w:val="21"/></w:rPr></w:rPrDefault><w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="264" '
              'w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>'
              '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>'
              '<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/>'
              '<w:next w:val="Normal"/><w:pPr><w:keepNext/><w:spacing w:before="280" w:after="120"/><w:outlineLvl w:val="0"/>'
              f'</w:pPr><w:rPr><w:b/><w:color w:val="{ACCENT}"/><w:sz w:val="28"/></w:rPr></w:style></w:styles>')
    rels = ['<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
            'Target="styles.xml"/>',
            '<Relationship Id="rIdHdr" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" '
            'Target="header1.xml"/>',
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
          'PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.'
          'footer+xml"/><Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.'
          'core-properties+xml"/></Types>')
    root_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships '
                 'xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" '
                 'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
                 'Target="word/document.xml"/><Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/'
                 '2006/relationships/metadata/core-properties" Target="docProps/core.xml"/></Relationships>')
    core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><cp:coreProperties '
            'xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/"><dc:title>' + escape(doc.title) +
            '</dc:title><dc:creator>wellsim</dc:creator></cp:coreProperties>')
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", ct)
        z.writestr("_rels/.rels", root_rels)
        z.writestr("docProps/core.xml", core)
        z.writestr("word/document.xml", document)
        z.writestr("word/styles.xml", styles)
        z.writestr("word/header1.xml", header)
        z.writestr("word/footer1.xml", footer)
        z.writestr("word/_rels/document.xml.rels", doc_rels)
        for i, png in enumerate(media, 1):
            z.writestr(f"word/media/image{i}.png", png)
    return out.getvalue()
