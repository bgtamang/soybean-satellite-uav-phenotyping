"""
14_supplementary_tables_docx.py -- Tables S1-S3 as editable Word tables
  Writes results/prediction/supplementary/Supplementary_Tables.docx: each table on its own page, its title and description above, the table as
  a Word table (horizontal rules only, merged header and group cells, Times New Roman, superscripts as superscript text), and
  its notes below; Table S2 is followed by the full references of its sources.
  Inputs (written by 11_tables_s1_s3.R and 12_table_s2.R): the CSV and notes of each table in
  figures/prediction/Supplementary/Table*/.
Run: python code/prediction/14_supplementary_tables_docx.py   (needs python-docx)
"""
import csv
import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[2]          # the repository folder
SUP = ROOT / "figures" / "prediction" / "Supplementary"
MS = ROOT / "results" / "prediction" / "supplementary"
MS.mkdir(parents=True, exist_ok=True)
FONT = "Times New Roman"                                         # as in the paper
SIZE_TITLE, SIZE_BODY, SIZE_NOTE = 11, 9.5, 9

## ---- inputs -------------------------------------------------------------------------------------------------------------------
FOLDER = {"Table S1": "Supplementary/TableS1", "Table S2": "Supplementary/TableS2", "Table S3": "Supplementary/TableS3"}
LEG = {   # title and description of each table, as in the legends of the paper
    "Table S1": ("Imagery at each site.", "Number of acquisition dates, range of days after planting, altitude, bands, pixel size, pixels per plot and outlier pixels removed, for each sensor and site."),
    "Table S2": ("Vegetation indices, their formulas and sources.", "The 12 vegetation indices computed from the four bands common to the satellite and UAV imagery, namely green, red, red edge (RedEdge) and near-infrared (NIR)."),
    "Table S3": ("Hyperparameter search spaces.", "Values searched for each algorithm, and the models each algorithm was used for."),
}


def folder(label):
    return ROOT / "figures" / "prediction" / FOLDER[label]


def rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.reader(f))


def notes(label):
    return [l.strip() for l in open(next(folder(label).glob("*_notes.txt")), encoding="utf-8") if l.strip()]


## ---- text with superscripts -----------------------------------------------------------------------------------------------------
SUP_MAP = {"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7",
           "⁸": "8", "⁹": "9", "⁻": "−"}


def add_text(par, text, size, bold=False, italic=False):
    """Runs of plain and superscript text (Unicode superscript characters become superscript runs of the plain characters)."""
    for sup, chunk in re.findall(r"([⁰¹²³⁴-⁹⁻]+)|([^⁰¹²³⁴-⁹⁻]+)", text):
        r = par.add_run("".join(SUP_MAP[c] for c in sup) if sup else chunk)
        r.font.name = FONT; r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), FONT)
        r.font.size = Pt(size); r.font.bold = bold; r.font.italic = italic; r.font.color.rgb = RGBColor(0, 0, 0)
        if sup:
            r.font.superscript = True


def para(doc_or_cell, text="", size=SIZE_BODY, bold=False, italic=False, space_after=0, align=None):
    p = doc_or_cell.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after); p.paragraph_format.space_before = Pt(0); p.paragraph_format.line_spacing = 1.0
    if align is not None:
        p.alignment = align
    if text:
        add_text(p, text, size, bold, italic)
    return p


## ---- table formatting: horizontal rules only (top, under the header, bottom) ------------------------------------------------------
def borders(el, **sides):
    tcPr = el.get_or_add_tcPr() if hasattr(el, "get_or_add_tcPr") else el
    b = tcPr.find(qn("w:tcBorders"))
    if b is None:
        b = OxmlElement("w:tcBorders"); tcPr.append(b)
    for side, (sz, val) in sides.items():
        e = b.find(qn(f"w:{side}"))
        if e is None:
            e = OxmlElement(f"w:{side}"); b.append(e)
        e.set(qn("w:val"), val); e.set(qn("w:sz"), str(sz)); e.set(qn("w:space"), "0"); e.set(qn("w:color"), "000000")


def new_table(doc, n_rows, widths_in):
    t = doc.add_table(rows=n_rows, cols=len(widths_in)); t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.autofit = False
    tblPr = t._tbl.tblPr
    tb = OxmlElement("w:tblBorders")
    for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{side}"); e.set(qn("w:val"), "nil"); tb.append(e)
    tblPr.append(tb)
    for row in t.rows:
        for j, c in enumerate(row.cells):
            c.width = Inches(widths_in[j])
            c.paragraphs[0].paragraph_format.space_after = Pt(0)
    return t


def fill(cell, text, size=SIZE_BODY, bold=False, align=None):
    p = cell.paragraphs[0]
    for r in list(p.runs):
        r._element.getparent().remove(r._element)
    if align is not None:
        p.alignment = align
    if bold:                                                     # in a bold cell the part in parentheses is regular (label rule)
        for k, part in enumerate(re.split(r"(\([^()]*\))", text)):
            if part:
                add_text(p, part, size, bold=(k % 2 == 0))
    else:
        add_text(p, text, size, bold)
    cell_margins(cell)


def cell_margins(cell, top=25, bottom=25):
    tcPr = cell._tc.get_or_add_tcPr(); m = tcPr.find(qn("w:tcMar"))
    if m is None:
        m = OxmlElement("w:tcMar"); tcPr.append(m)
    for side, v in (("top", top), ("bottom", bottom)):
        e = OxmlElement(f"w:{side}"); e.set(qn("w:w"), str(v)); e.set(qn("w:type"), "dxa"); m.append(e)


def rule(t, row_idx, side, sz=8):
    for tc in t.rows[row_idx]._tr.tc_lst:                     # every physical cell, vertically merged ones included
        borders(tc, **{side: (sz, "single")})


def caption(doc, label):
    title, desc = LEG[label]
    p = para(doc, space_after=6)
    add_text(p, f"{label}. {title}", SIZE_TITLE, bold=True); add_text(p, f" {desc}", SIZE_TITLE)


def notes_block(doc, lines):
    for i, l in enumerate(lines):
        para(doc, l, SIZE_NOTE, space_after=2).paragraph_format.space_before = Pt(6 if i == 0 else 0)


C = 1  # center alignment value (WD_ALIGN_PARAGRAPH.CENTER)
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11); sec.orientation = WD_ORIENT.PORTRAIT
for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
    setattr(sec, side, Inches(1))
st = doc.styles["Normal"]; st.font.name = FONT; st.font.size = Pt(SIZE_BODY)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
first = True


def page(doc):
    global first
    if not first:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    first = False


## ---- Table S1: imagery (two header rows; cells shared by both sites merged) -------------------------------------------------------
page(doc); caption(doc, "Table S1")
R = rows(next(folder("Table S1").glob("*_imagery.csv"))); head, body = R[0], R[1:]
assert head == ["Item", "Satellite, SoyFACE", "Satellite, Energy Farm", "UAV, SoyFACE", "UAV, Energy Farm"], head
t = new_table(doc, 2 + len(body), [1.5, 1.25, 1.25, 1.25, 1.25])
fill(t.cell(0, 0), ""); fill(t.cell(1, 0), "")
a = t.cell(0, 1).merge(t.cell(0, 2)); fill(a, "Pléiades Neo satellite", bold=True, align=C)
b = t.cell(0, 3).merge(t.cell(0, 4)); fill(b, "DJI Mavic 3 Multispectral UAV", bold=True, align=C)
for j, s in enumerate(["SoyFACE", "Energy Farm", "SoyFACE", "Energy Farm"], start=1):
    fill(t.cell(1, j), s, bold=True, align=C)
for i, r in enumerate(body, start=2):
    fill(t.cell(i, 0), r[0], bold=True)
    for g in ((1, 2), (3, 4)):
        if r[g[1]] == "as SoyFACE":
            m = t.cell(i, g[0]).merge(t.cell(i, g[1])); fill(m, r[g[0]], align=C)
        else:
            fill(t.cell(i, g[0]), r[g[0]], align=C); fill(t.cell(i, g[1]), r[g[1]], align=C)
rule(t, 0, "top"); rule(t, 1, "bottom"); rule(t, len(t.rows) - 1, "bottom")
for c in (t.cell(0, 1), t.cell(0, 3)):
    borders(c._tc, bottom=(4, "single"))
notes_block(doc, notes("Table S1"))

## ---- Table S2: vegetation indices, then the full references of their sources ------------------------------------------------------
page(doc); caption(doc, "Table S2")
R = rows(next(folder("Table S2").glob("*_vegetation_indices.csv"))); head, body = R[0], R[1:]
assert head == ["index", "full_name", "formula", "source"], head
t = new_table(doc, 1 + len(body), [0.85, 2.05, 2.25, 1.35])
for j, s in enumerate(["Index", "Full name", "Formula", "Source"]):
    fill(t.cell(0, j), s, bold=True)
for i, r in enumerate(body, start=1):
    for j, v in enumerate(r):
        fill(t.cell(i, j), v)
rule(t, 0, "top"); rule(t, 0, "bottom"); rule(t, len(t.rows) - 1, "bottom")
notes_block(doc, notes("Table S2"))
REF = list(csv.DictReader(open(next(folder("Table S2").glob("*_references.csv")), encoding="utf-8")))
para(doc, "Sources", SIZE_NOTE, bold=True, space_after=2).paragraph_format.space_before = Pt(8)
for r in REF:
    para(doc, r["text"], 8.5, space_after=1)

## ---- Table S3: hyperparameters (algorithm and use merged over their rows) ------------------------------------------------------------
page(doc); caption(doc, "Table S3")
R = rows(next(folder("Table S3").glob("*_hyperparameters.csv"))); head, body = R[0], R[1:]
assert head == ["Algorithm", "Used for", "Hyperparameter", "Values searched"], head
t = new_table(doc, 1 + len(body), [1.45, 1.25, 1.75, 2.05])
for j, s in enumerate(head):
    fill(t.cell(0, j), s, bold=True)
i = 1
while i <= len(body):
    k = i
    while k + 1 <= len(body) and body[k][0] == body[i - 1][0]:
        k += 1
    a = t.cell(i, 0) if k == i else t.cell(i, 0).merge(t.cell(k, 0)); fill(a, body[i - 1][0], bold=True)
    u = t.cell(i, 1) if k == i else t.cell(i, 1).merge(t.cell(k, 1)); fill(u, body[i - 1][1])
    for rr in range(i, k + 1):
        fill(t.cell(rr, 2), body[rr - 1][2]); fill(t.cell(rr, 3), body[rr - 1][3])
    if k < len(body):
        rule(t, k, "bottom", sz=2)
    i = k + 1
rule(t, 0, "top"); rule(t, 0, "bottom"); rule(t, len(t.rows) - 1, "bottom")
notes_block(doc, notes("Table S3"))

## label rule: no bold run in a table cell holds a parenthesis
bad = [r.text for t in doc.tables for row in t.rows for c in row.cells for p in c.paragraphs for r in p.runs if r.bold and ("(" in r.text or ")" in r.text)]
assert not bad, bad
out = MS / "Supplementary_Tables.docx"
doc.core_properties.title = "Supplementary tables"; doc.core_properties.author = ""; doc.core_properties.comments = ""; doc.core_properties.last_modified_by = ""
doc.save(out)
print("Wrote", out)
