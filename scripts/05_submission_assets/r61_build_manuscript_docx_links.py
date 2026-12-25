"""R61: R55 plus hyperlinks. Citations link to their reference entry; Fig./Table/Section/Text mentions link to their target; DOIs, URLs and e-mail addresses are external links.
Mentions of items that are not in the same file stay plain text and are listed at the end of the run. All of R55 below still applies.
R55: r45 plus figures placed in the text. A line [[FIG:n]] inserts <figures_dir>/Figure_n.png at 17 cm (page margins 2 cm); figure and table captions are single spaced and kept with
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
# ---- hyperlinks
RAWTXT = open(src, encoding='utf-8-sig').read(); BODY, REFS = re.split(r'\n#+ References', RAWTXT + '\n')[:2]; INREF = False; UNRES = []; NLINK = {'cite': 0, 'item': 0, 'ext': 0}; _bid = [100]
LINKC = '1F4E79'
strip = lambda q: q.replace('[dataset] ', '').strip()
REF = {}                                                       # (first author, year) -> (bookmark, number of authors, second author)
for L_ in REFS.splitlines():
    m_ = re.match(r'^(.+?), ((?:19|20)\d\d[a-z]?)\. ', strip(L_))
    if not m_ or L_.startswith('#'): continue
    au = re.findall(r"([^\W\d_][\w\u2019' -]*?), (?:[^\W\d_][.\-]*\s?)+", m_.group(1) + ','); first = au[0] if au else m_.group(1)
    key = (first, m_.group(2)); assert key not in REF, key
    REF[key] = ('ref_%d' % len(REF), len(au), au[1] if len(au) > 1 else '')
ANCH = {}                                                      # 'Figure 3', 'Table S5', 'Section 4.2', 'Text S3' -> bookmark
for L_ in RAWTXT.splitlines():
    m_ = re.match(r'^\*\*(Figure|Table) (S?\d+)\.\*\*', L_)
    if m_: ANCH[f'{m_.group(1)} {m_.group(2)}'] = f'{m_.group(1).lower()}_{m_.group(2)}'
    m_ = re.match(r'^#+\s+(\d+(?:\.\d+)?)\.?\s', L_)
    if m_: ANCH['Section ' + m_.group(1)] = 'sec_' + m_.group(1).replace('.', '_')
    m_ = re.match(r'^#+\s+Text (S\d+)', L_)
    if m_: ANCH['Text ' + m_.group(1)] = 'text_' + m_.group(1)
CITES = []
for (a_, y_), (bm, n_, a2) in REF.items():
    nm = re.escape(a_) + (' et al\\.' if n_ > 2 else ' and ' + re.escape(a2) if n_ == 2 else '')
    CITES.append((re.compile(nm + r',? \(?' + y_ + r'(?![\da-z])\)?'), bm))
URL = re.compile(r'https?://[^\s)]+[^\s).,;]|[\w.+-]+@[\w-]+(?:\.[\w-]+)+')
ITEM = re.compile(r'(?P<k>Figures?|Figs?\.|Tables?|Sections?|Texts?)(?P<sp>[ \u00a0])(?P<n>S?\d+(?:\.\d+)?(?:[a-c](?:,[a-c])*)?)(?P<more>(?:(?:, | and |\u2013)S?\d+(?:\.\d+)?(?:[a-c](?:,[a-c])*)?)*)')
KIND = {'F': 'Figure', 'S': 'Section'}


def spans(x):
    """non-overlapping (start, end, 'int'|'ext', target) in plain text x"""
    out = [(m.start(), m.end(), 'ext', ('mailto:' if '@' in m.group() and not m.group().startswith('http') else '') + m.group()) for m in URL.finditer(x)]
    if INREF: return out
    for rx, bm in CITES:
        for m in rx.finditer(x): e = m.end() - (1 if m.group().endswith(')') and '(' not in m.group() else 0); out.append((m.start(), e, 'cite', bm))
    for m in ITEM.finditer(x):
        k = m.group('k'); kind = 'Figure' if k[0] == 'F' else 'Section' if k[0] == 'S' else 'Table' if k.startswith('Ta') else 'Text'; base = lambda q: re.match(r'S?\d+(?:\.\d+)?', q).group()
        parts = [(m.start(), m.end('n'), base(m.group('n')))] + [(m.start('more') + q.start(), m.start('more') + q.end(), base(q.group())) for q in re.finditer(r'S?\d+(?:\.\d+)?(?:[a-c](?:,[a-c])*)?', m.group('more'))]
        for a, b, n in parts:
            if f'{kind} {n}' in ANCH: out.append((a, b, 'item', ANCH[f'{kind} {n}']))
            else: UNRES.append(f'{kind} {n}')
    out.sort(); res = []; end = -1
    for q in out:
        if q[0] >= end: res.append(q); end = q[1]
    return res


def bookmark(p, name):
    _bid[0] += 1; a = OxmlElement('w:bookmarkStart'); a.set(qn('w:id'), str(_bid[0])); a.set(qn('w:name'), name); b = OxmlElement('w:bookmarkEnd'); b.set(qn('w:id'), str(_bid[0]))
    ppr = p._p.pPr
    if ppr is not None: ppr.addnext(a)
    else: p._p.insert(0, a)
    p._p.append(b)


def linkify(p):
    """wrap the linked stretches of a finished paragraph in w:hyperlink, splitting runs where needed"""
    rs = [r for r in p.runs]; txt = ''.join(r.text for r in rs)
    if CAPTION_NOW: skip = CAPTION_NOW
    else: skip = 0
    todo = [q for q in spans(txt) if q[0] >= skip]
    if not todo: return
    from copy import deepcopy
    pos = 0; pieces = []
    cuts = sorted({c for q in todo for c in q[:2]})
    for r in rs:
        a, b = pos, pos + len(r.text); pos = b; cc = [a] + [c for c in cuts if a < c < b] + [b]
        if a == b: continue
        T_ = r.text; el = r._r
        for i in range(len(cc) - 1):
            e2 = deepcopy(el)
            for ch in list(e2):
                if ch.tag != qn('w:rPr'): e2.remove(ch)
            tx = OxmlElement('w:t'); tx.text = T_[cc[i] - a:cc[i + 1] - a]; tx.set(qn('xml:space'), 'preserve'); e2.append(tx); el.addprevious(e2); pieces.append((cc[i], cc[i + 1], e2))
        el.getparent().remove(el)
    for a, b, kind, tgt in todo:
        h = OxmlElement('w:hyperlink'); h.set(qn('w:history'), '1')
        if kind == 'ext': h.set(qn('r:id'), p.part.relate_to(tgt, 'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink', is_external=True))
        else: h.set(qn('w:anchor'), tgt)
        NLINK[kind] += 1; mine = [e for s_, t_, e in pieces if s_ >= a and t_ <= b]; mine[0].addprevious(h)
        for e in mine:
            h.append(e); rp = e.find(qn('w:rPr'))
            if rp is None: rp = OxmlElement('w:rPr'); e.insert(0, rp)
            for old in rp.findall(qn('w:color')): rp.remove(old)
            c = OxmlElement('w:color'); c.set(qn('w:val'), LINKC); nxt = [z for z in rp if z.tag in {qn('w:' + q) for q in ('spacing', 'w', 'kern', 'position', 'sz', 'szCs', 'highlight', 'u', 'effect', 'bdr', 'shd', 'fitText', 'vertAlign', 'rtl', 'cs', 'em', 'lang')}]
            nxt[0].addprevious(c) if nxt else rp.append(c)


CAPTION_NOW = 0
def runs(p, text, size=None):
    runs0(p, text, size); linkify(p)


def runs0(p, text, size=None):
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
k = 0; para = []; DONE = set()
def flush():
    global para, CAPTION_NOW
    if para:
        txt = ' '.join(s.strip() for s in para); p = doc.add_paragraph(); cap = re.match(r'^\*\*(Figure|Table) S?\d+\.\*\*', txt); note = txt.startswith('[[NOTE]]'); CAPTION_NOW = len(cap.group(0)) - 4 if cap else 0; runs(p, txt.replace('[[NOTE]]', '').strip(), size=10 if cap else 9 if note else None)
        CAPTION_NOW = 0
        if cap: bookmark(p, ANCH[cap.group(0).strip('*. ')])
        if INREF:
            for (a_, y_), v_ in REF.items():
                if strip(txt).startswith(a_ + ',') and re.match(r'^(.+?), ' + y_ + r'\. ', strip(txt)): bookmark(p, v_[0]); DONE.add(v_[0])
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
    if m:
        flush(); h = doc.add_heading(level=len(m.group(1))); runs0(h, m.group(2)); INREF = m.group(2).strip() == 'References'
        ms = re.match(r'^(\d+(?:\.\d+)?)\.?\s', m.group(2)); mt = re.match(r'^Text (S\d+)', m.group(2)); hk = 'Section ' + ms.group(1) if ms else 'Text ' + mt.group(1) if mt else None
        if hk: bookmark(h, ANCH[hk])
        k += 1; continue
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
assert DONE == {v[0] for v in REF.values()}, ('reference without bookmark', {v[0] for v in REF.values()} - DONE)
used = {e.get(qn('w:anchor')) for e in doc.element.body.iter(qn('w:hyperlink'))}; print('links', NLINK, '| references never linked:', [k_ for k_, v_ in REF.items() if v_[0] not in used], '| mentions without target here:', sorted(set(UNRES)))
doc.save(dst); print('saved', dst, 'paragraphs', len(doc.paragraphs), 'tables', len(doc.tables), 'figures', nfig)
