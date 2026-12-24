"""R45: convert the submission Markdown to an editable single-column Word file (JHRS: Word, single column; line numbers and double spacing for review).
Supports: # headings (levels 1-4), paragraphs, **bold**, *italic*, ^superscript^, ~subscript~, pipe tables (editable, no shading/vertical rules), '- ' bullets, '1. ' numbered
items (kept as typed text), '---' ignored. Escaped \* is a literal asterisk; '[authors ...]' notes are highlighted yellow.
Title-block superscripts written as Name^a,\* / ^a Affiliation are closed automatically. Usage: python -I r45_md_to_docx.py <input.md> <output.docx> [--plain]  (--plain: single spacing, no line numbers)"""
import sys, os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
src, dst = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); assert not os.path.exists(dst), 'output exists'
PLAIN = '--plain' in sys.argv[3:]; LAND = '--landscape' in sys.argv[3:]
from docx.enum.text import WD_COLOR_INDEX
doc = Document(); sec = doc.sections[0]
sec.page_height, sec.page_width = (Cm(21.0), Cm(29.7)) if LAND else (Cm(29.7), Cm(21.0))
if LAND:
    from docx.enum.section import WD_ORIENT; sec.orientation = WD_ORIENT.LANDSCAPE
for side in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, side, Cm(2.5))
ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous'); ln.set(qn('w:distance'), '284')
if not PLAIN: sec._sectPr.append(ln)
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE if PLAIN else WD_LINE_SPACING.DOUBLE; st.paragraph_format.space_after = Pt(6 if PLAIN else 0)
for lvl, size in ((1, 14), (2, 13), (3, 12), (4, 12)):
    h = doc.styles[f'Heading {lvl}']; h.font.name = 'Times New Roman'; h.font.size = Pt(size); h.font.bold = True; h.font.italic = lvl == 4
    h.font.color.rgb = None; h.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman'); h.element.rPr.rFonts.set(qn('w:ascii'), 'Times New Roman'); h.element.rPr.rFonts.set(qn('w:hAnsi'), 'Times New Roman')
    for a_ in ('w:asciiTheme', 'w:hAnsiTheme', 'w:eastAsiaTheme', 'w:cstheme'):
        if h.element.rPr.rFonts.get(qn(a_)) is not None: del h.element.rPr.rFonts.attrib[qn(a_)]
    pf = h.paragraph_format; pf.space_before = Pt(12); pf.space_after = Pt(6); pf.keep_with_next = True; pf.line_spacing_rule = WD_LINE_SPACING.SINGLE if PLAIN else WD_LINE_SPACING.DOUBLE
TOK = re.compile(r'(\[authors[^\]]*\]|\*\*.+?\*\*|\*[^*\s][^*]*?\*|\^[^^\s]+?\^|~[^~\s]+?~|`[^`]+`)')
def runs(p, text, size=None):
    text = re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)', r'\1 (\2)', text).replace('\\*', '\x01')
    for part in TOK.split(text):
        if not part: continue
        b = i = sup = sub = hl = False
        if part.startswith('[authors'): hl = True
        if part.startswith('**') and part.endswith('**') and len(part) > 4: part, b = part[2:-2], True
        elif part.startswith('*') and part.endswith('*') and len(part) > 2: part, i = part[1:-1], True
        elif part.startswith('^') and part.endswith('^') and len(part) > 2: part, sup = part[1:-1], True
        elif part.startswith('~') and part.endswith('~') and len(part) > 2: part, sub = part[1:-1], True
        elif part.startswith('`') and part.endswith('`'): part = part[1:-1]
        r = p.add_run(part.replace('\x01', '*')); r.bold = b or None;
        if hl: r.font.highlight_color = WD_COLOR_INDEX.YELLOW
        r.italic = i or None
        if sup: r.font.superscript = True   # superscript and subscript share w:vertAlign: set only the one used
        elif sub: r.font.subscript = True
        if size: r.font.size = Pt(size)
def table(rows):
    cells = [[c.strip() for c in r.strip().strip('|').split('|')] for r in rows if not re.match(r'^\s*\|?\s*:?-{2,}', r)]
    n = max(len(r) for r in cells); t = doc.add_table(rows=len(cells), cols=n); t.style = 'Table Grid'
    tbl = t._tbl; borders = OxmlElement('w:tblBorders')   # horizontal rules only (no vertical rules)
    for e in ('top', 'bottom', 'insideH'):
        el = OxmlElement(f'w:{e}'); el.set(qn('w:val'), 'single'); el.set(qn('w:sz'), '4'); el.set(qn('w:color'), '000000'); borders.append(el)
    for e in ('left', 'right', 'insideV'):
        el = OxmlElement(f'w:{e}'); el.set(qn('w:val'), 'nil'); borders.append(el)
    tbl.tblPr.append(borders); t.autofit = False
    if n > 8:   # wide tables: narrow cell padding so numbers do not wrap
        mar = OxmlElement('w:tblCellMar')
        for e in ('left', 'right'):
            el = OxmlElement(f'w:{e}'); el.set(qn('w:w'), '40'); el.set(qn('w:type'), 'dxa'); mar.append(el)
        tbl.tblPr.append(mar)
    usable = (sec.page_width - sec.left_margin - sec.right_margin)   # column widths from the longest word in each column
    wt = [max([len(w) for r in cells for w in re.sub(r'[*^~]', '', (r[ci] if ci < len(r) else '')).split()] + [4]) + 3 for ci in range(n)]   # +3 allows for cell padding
    for ci in range(n):
        for ri in range(len(cells)): t.cell(ri, ci).width = int(usable * wt[ci] / sum(wt))
    for ri, r in enumerate(cells):
        for ci in range(n):
            c = t.cell(ri, ci); p = c.paragraphs[0]; p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
            runs(p, r[ci] if ci < len(r) else '', size=8 if n > 8 else 9)
            if ri == 0:
                for rr in p.runs: rr.bold = True
    doc.add_paragraph()
raw = open(src, encoding='utf-8-sig').read().splitlines(); lines = []
for L in raw:   # close title-block superscripts; keep each affiliation/author line as its own paragraph
    L2 = re.sub(r'\^([a-z](?:,\\\*)?)(?=[\s,]|$)', r'^\1^', L)
    lines.append(L2)
    if L2 != L: lines.append('')
k = 0; para = []
def flush():
    global para
    if para: runs(doc.add_paragraph(), ' '.join(s.strip() for s in para)); para = []
while k < len(lines):
    L = lines[k]
    if L.strip().startswith('|'):
        flush(); blk = []
        while k < len(lines) and lines[k].strip().startswith('|'): blk.append(lines[k]); k += 1
        table(blk); continue
    m = re.match(r'^(#{1,4})\s+(.*)$', L)
    if m: flush(); h = doc.add_heading(level=len(m.group(1))); runs(h, m.group(2)); k += 1; continue
    if L.strip() in ('---', '***', ''): flush(); k += 1; continue
    if L.strip().startswith('<!--'):
        while k < len(lines) and '-->' not in lines[k]: k += 1
        k += 1; continue
    if re.match(r'^\s*[-*]\s+', L):
        flush(); p = doc.add_paragraph(style='List Bullet'); runs(p, re.sub(r'^\s*[-*]\s+', '', L)); k += 1; continue
    if re.match(r'^\s*\d+\.\s+', L): flush(); runs(doc.add_paragraph(), L.strip()); k += 1; continue
    para.append(L); k += 1
flush()
fs = OxmlElement('w:pgNumType'); sec._sectPr.append(fs)
footer = sec.footer.paragraphs[0]; footer.alignment = 1
fld = OxmlElement('w:fldSimple'); fld.set(qn('w:instr'), 'PAGE'); footer._p.append(fld)
doc.save(dst); print('saved', dst, 'paragraphs', len(doc.paragraphs), 'tables', len(doc.tables))
