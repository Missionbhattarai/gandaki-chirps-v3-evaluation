"""R46: review copy of the manuscript with Figures 1-5 embedded above their captions (the JHRS upload still uses separate figure files).
Images are rendered at 300 dpi from the vector Figure_N.pdf files. Usage: python -I r46_embed_figures.py <manuscript.docx> <figures_dir> <out.docx> <tmp_dir>"""
import sys, os, re, copy
import pymupdf
from docx import Document
from docx.shared import Cm
src, figdir, dst, tmp = (os.path.abspath(a) for a in sys.argv[1:5]); assert not os.path.exists(dst); os.makedirs(tmp, exist_ok=True)
doc = Document(src); done = []
for p in doc.paragraphs:
    m = re.match(r'^Figure (\d)\.', p.text)
    if not m or m.group(1) in done: continue
    n = m.group(1); png = os.path.join(tmp, f'Figure_{n}.png')
    pymupdf.open(os.path.join(figdir, f'Figure_{n}.pdf'))[0].get_pixmap(dpi=300, alpha=False).save(png)
    new = copy.deepcopy(p._p); p._p.addprevious(new)          # new paragraph before the caption
    from docx.text.paragraph import Paragraph
    fp = Paragraph(new, p._parent)
    for r in list(fp.runs): r._r.getparent().remove(r._r)
    fp.paragraph_format.keep_with_next = True; fp.alignment = 1
    fp.add_run().add_picture(png, width=Cm(16)); done.append(n)
assert done == ['1', '2', '3', '4', '5'], done
doc.save(dst); print('embedded', done)
