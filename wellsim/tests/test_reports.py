"""The report layout (PDF and Word from one document model). COMPUTED: wiring and formatting logic,
not physics."""

import io
import zipfile

from wellsim.reports.document import (Callout, Document, Image, ImageRow, Para, Section, SignOff, Steps, Table,
                                      is_numeric, numeric_columns, status_of, to_docx, to_pdf)
from wellsim.reports.style import mark_png


def _doc():
    png = mark_png(64)
    return Document("Test: case", "Subtitle", [("Well / case", "case"), ("Document", "Test sheet")], [
        Section("One", [Para("text"), Callout("warning", "careful"), Callout("hold", "stop here"),
                        Table(["Bit, ft MD", "Note", "OK"], [["12,000", "deep", "yes"], ["9,000", "shoe", "NO"]],
                              highlight_rows=[1], caption="a table")]),
        Section("Two", [Steps(["a", "b"]), Image(png, "fig"), ImageRow([Image(png), Image(png)], "pair"),
                        SignOff(["Engineer"])]),
    ], highlights=[("Key", "1 psi"), ("Other", "2 ppg"), ("Third", "3 ft")])


def test_numeric_and_status_detection():
    assert is_numeric("12,000") and is_numeric("561-888") and is_numeric("12.75") and is_numeric("-3 psi")  # COMPUTED
    assert not is_numeric("deep") and not is_numeric("pump out 4 to 600 gpm")  # COMPUTED
    t = Table(["a", "b", "c"], [["1", "x", "yes"], ["2,000", "y", "NO"]])
    assert numeric_columns(t) == [True, False, False]  # COMPUTED
    assert status_of("yes") == "good" and status_of("NO") == "bad" and status_of("maybe") is None  # COMPUTED


def test_pdf_has_cover_contents_and_page_count():
    pdf = to_pdf(_doc())
    assert pdf[:4] == b"%PDF"  # COMPUTED
    from pypdf import PdfReader

    r = PdfReader(io.BytesIO(pdf))
    first = r.pages[0].extract_text()
    assert "KEY FIGURES" in first and "CONTENTS" in first and "ATTENTION" in first  # COMPUTED
    n = len(r.pages)
    assert f"Page {n} of {n}" in r.pages[-1].extract_text()  # COMPUTED


def test_docx_has_cover_fields_and_status_colours():
    z = zipfile.ZipFile(io.BytesIO(to_docx(_doc())))
    body = z.read("word/document.xml").decode()
    assert "Key figures" in body and "Contents" in body and "HOLD POINT" in body and "WARNING" in body  # COMPUTED
    assert "NUMPAGES" in z.read("word/footer1.xml").decode()  # COMPUTED
    assert "<w:titlePg/>" in body and "Figure 2. pair" in body  # COMPUTED
    from xml.dom import minidom

    for name in z.namelist():
        if name.endswith((".xml", ".rels")):
            minidom.parseString(z.read(name))  # COMPUTED: well-formed
