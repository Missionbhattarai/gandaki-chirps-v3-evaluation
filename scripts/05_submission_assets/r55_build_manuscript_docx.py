"""R55: r45 plus figures placed in the text. A line [[FIG:n]] inserts <figures_dir>/Figure_n.png at 17 cm (page margins 2 cm); figure and table captions are single spaced and kept with
their figure or table; table rows do not split. [[NOTE]] starts a small table note; [[LANDSCAPE]] and [[PORTRAIT]] lines change the page orientation. Usage: python -I r55_build_manuscript_docx.py <in.md> <out.docx> --figs=<dir> [--plain]
Based on R45: convert the submission Markdown to an editable single-column Word file (JHRS: Word, single column; line numbers and double spacing for review).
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
from docx.enum.text import WD_COLOR_INDEX, WD_ALIGN_PARAGRAPH
FIGS = [a.split('=', 1)[1] for a in sys.argv[3:] if a.startswith('--figs=')]; FIGS = FIGS[0] if FIGS else None; nfig = 0
doc = Document(); sec = doc.sections[0]
sec.page_height, sec.page_width = (Cm(21.0), Cm(29.7)) if LAND else (Cm(29.7), Cm(21.0))
if LAND:
    from docx.enum.section import WD_ORIENT; sec.orientation = WD_ORIENT.LANDSCAPE
for side in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, side, Cm(2.0))
ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous'); ln.set(qn('w:distance'), '284')
if not PLAIN: sec._sectPr.append(ln)
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE if PLAIN else WD_LINE_SPACING.ONE_POINT_FIVE; st.paragraph_format.space_after = Pt(6)
for lvl, size in ((1, 14), (2, 13), (3, 12), (4, 12)):
    h = doc.styles[f'Heading {lvl}']; h.font.name = 'Times New Roman'; h.font.size = Pt(size); h.font.bold = True; h.font.italic = lvl == 4
    h.font.color.rgb = None; h.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman'); h.element.rPr.rFonts.set(qn('w:ascii'), 'Times New Roman'); h.element.rPr.rFonts.set(qn('w:hAnsi'), 'Times New Roman')
    for a_ in ('w:asciiTheme', 'w:hAnsiTheme', 'w:eastAsiaTheme', 'w:cstheme'):
        if h.element.rPr.rFonts.get(qn(a_)) is not None: del h.element.rPr.rFonts.attrib[qn(a_)]
    pf = h.paragraph_format; pf.space_before = Pt(12); pf.space_after = Pt(6); pf.keep_with_next = True; pf.line_spacing_rule = WD_LINE_SPACING.SINGLE if PLAIN else WD_LINE_SPACING.ONE_POINT_FIVE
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
    grid = [list(rw.cells) for rw in t.rows]   # cached: cell lookup by index is slow in long tables
    for ci in range(n):
        for ri in range(len(cells)): grid[ri][ci].width = int(usable * wt[ci] / sum(wt))
    for ri, r in enumerate(cells):
        trp = t.rows[ri]._tr.get_or_add_trPr(); trp.append(OxmlElement('w:cantSplit'))
        if ri == 0: trp.append(OxmlElement('w:tblHeader'))
        for ci in range(n):
            c = grid[ri][ci]; p = c.paragraphs[0]; p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE; p.paragraph_format.space_after = Pt(1); p.paragraph_format.space_before = Pt(1); p.paragraph_format.keep_with_next = len(cells) < 20 and ri < len(cells) - 1
            if ci and n <= 9: p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            runs(p, r[ci] if ci < len(r) else '', size=8 if n > 8 else 9)
            if ri == 0:
                for rr in p.runs: rr.bold = True
    sp = doc.add_paragraph(); sp.paragraph_format.space_after = Pt(0); sp.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
raw = open(src, encoding='utf-8-sig').read().splitlines(); lines = []
for L in raw:   # close title-block superscripts; keep each affiliation/author line as its own paragraph
    L2 = re.sub(r'\^([a-z](?:,(?:\\\*|[a-z]))*)(?=[\s,]|$)', r'^\1^', L)
    lines.append(L2)
    if L2 != L: lines.append('')
k = 0; para = []
def flush():
    global para
    if para:
        txt = ' '.join(s.strip() for s in para); p = doc.add_paragraph(); cap = re.match(r'^\*\*(Figure|Table) S?\d+\.\*\*', txt); note = txt.startswith('[[NOTE]]'); runs(p, txt.replace('[[NOTE]]', '').strip(), size=10 if cap else 9 if note else None)
        if note: p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE; p.paragraph_format.space_after = Pt(10)
        if cap:
            p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE; p.paragraph_format.space_after = Pt(4 if cap.group(1) == 'Table' else 12)
            p.paragraph_format.keep_with_next = cap.group(1) == 'Table'; p.paragraph_format.keep_together = True
            if cap.group(1) == 'Table': p.paragraph_format.space_before = Pt(8)
        para = []
while k < len(lines):
    L = lines[k]
    mf = re.match(r'^\[\[FIG:(S?\d+)\]\]$', L.strip())
    if mf:
        flush(); p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.keep_with_next = True; p.paragraph_format.space_before = Pt(8); p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
        p.add_run().add_picture(os.path.join(FIGS, f'Figure_{mf.group(1)}.png'), width=Cm(17.0)); nfig += 1; k += 1; continue
    if L.strip() in ('[[LANDSCAPE]]', '[[PORTRAIT]]'):
        from docx.enum.section import WD_ORIENT, WD_SECTION
        flush(); sec = doc.add_section(WD_SECTION.NEW_PAGE); wide = 'LAND' in L; sec.orientation = WD_ORIENT.LANDSCAPE if wide else WD_ORIENT.PORTRAIT
        sec.page_width, sec.page_height = (Cm(29.7), Cm(21.0)) if wide else (Cm(21.0), Cm(29.7)); k += 1; continue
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
footer = doc.sections[0].footer.paragraphs[0]; footer.alignment = 1
fld = OxmlElement('w:fldSimple'); fld.set(qn('w:instr'), 'PAGE'); footer._p.append(fld)
doc.save(dst); print('saved', dst, 'paragraphs', len(doc.paragraphs), 'tables', len(doc.tables), 'figures', nfig)
