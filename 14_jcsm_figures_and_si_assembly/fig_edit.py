"""Vector overlay edits for JCSM compliance (originals untouched).
- Fig7: 8 panels (a-h) -> 6 panels (a-f): a = three Visium maps; d..h relabelled b..f
- Fig4, Fig6: remove in-image caption-like footnotes (JCSM: no captions inside figures)
- Fig6 panel c subtitle: wet-lab claim replaced by explicit PRELIMINARY marker
"""
import io, sys, shutil
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

SRC = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
pdfmetrics.registerFont(TTFont('Arial-Bold', '/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf'))
pdfmetrics.registerFont(TTFont('Arial', '/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf'))

def overlay(src, dst, ops):
    r = PdfReader(str(src)); page = r.pages[0]
    W, H = float(page.mediabox.width), float(page.mediabox.height)
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(W, H))
    for op in ops:
        if op[0] == 'white':                      # (x0, top, x1, bottom) in pdfplumber coords
            _, x0, top, x1, bot = op
            c.setFillColorRGB(1, 1, 1); c.setStrokeColorRGB(1, 1, 1)
            c.rect(x0, H - bot, x1 - x0, bot - top, stroke=0, fill=1)
        elif op[0] == 'text':                     # (x0, baseline_top_coord, font, size, text, rgb)
            _, x0, base, font, size, txt, rgb = op
            c.setFillColorRGB(*rgb); c.setFont(font, size); c.drawString(x0, H - base, txt)
    c.save(); buf.seek(0)
    page.merge_page(PdfReader(buf).pages[0])
    w = PdfWriter(); w.add_page(page); w.write(str(dst))

F = {p.name.split('_')[0]: p for p in SRC.glob('Fig*.pdf')}

# ---- Fig 7: relabel ----
LET = 14.5; ops = []
old = {'b': (426.8, 5.1, 435.6, 19.6), 'c': (847.8, 5.1, 855.9, 19.6),
       'd': (22.4, 332.4, 31.3, 346.9), 'e': (470.2, 332.4, 478.3, 346.9),
       'f': (932.4, 338.1, 937.2, 352.6), 'g': (932.4, 585.4, 941.2, 599.9), 'h': (932.4, 829.1, 941.2, 843.6)}
for k, (x0, t, x1, b) in old.items():
    ops.append(('white', x0 - 1.5, t - 0.5, x1 + 1.5, b + 0.5))
new = {'d': 'b', 'e': 'c', 'f': 'd', 'g': 'e', 'h': 'f'}
for k, v in new.items():
    x0, t, x1, b = old[k]
    ops.append(('text', x0, b - 3.4, 'Arial-Bold', LET, v, (0, 0, 0)))
overlay(F['Fig7'], OUT / 'Fig7.pdf', ops)

# ---- Fig 4: remove footnote (panel d caption text, 2 lines) ----
overlay(F['Fig4'], OUT / 'Fig4.pdf', [('white', 725, 785, 1100, 804)])

# ---- Fig 6: remove footnote + neutralise wet-lab claim in panel c subtitle ----
overlay(F['Fig6'], OUT / 'Fig6.pdf', [
    ('white', 78, 791, 470, 810),
    ('white', 79, 428.0, 445, 438.8),
    ('text', 80.8, 436.4, 'Arial-Bold', 8.6, '[In-house WAT mass / adiponectin: PRELIMINARY, quantification pending]', (0.0, 0.32, 0.8)),
])

# ---- unchanged figures: copy with JCSM file names ----
for k in ['Fig1', 'Fig2', 'Fig3', 'Fig5', 'Fig8']:
    shutil.copy(F[k], OUT / f'{k}.pdf')
print(sorted(p.name for p in OUT.glob('*.pdf')))
