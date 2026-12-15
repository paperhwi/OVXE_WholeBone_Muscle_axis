"""Build Supporting Information PDFs for JCSM.
Usage: python si_build.py <original_unified_manuscript.md> <supp_fig_pdf_dir> <out_dir>
- Supporting Information_Figures S1-S10.pdf : cover page + (caption page, vector figure page) per figure
- Supporting Information_Appendix S1.pdf    : extended methods (from the unified manuscript Methods)
"""
import re, sys, io
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, PageBreak
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ORIG, SUPDIR, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); OUT.mkdir(parents=True, exist_ok=True)
for n, f in [('Serif', 'LiberationSerif-Regular'), ('Serif-B', 'LiberationSerif-Bold'), ('Serif-I', 'LiberationSerif-Italic'), ('Serif-BI', 'LiberationSerif-BoldItalic')]:
    pdfmetrics.registerFont(TTFont(n, f'/usr/share/fonts/truetype/liberation/{f}.ttf'))
from reportlab.pdfbase.pdfmetrics import registerFontFamily
registerFontFamily('Serif', normal='Serif', bold='Serif-B', italic='Serif-I', boldItalic='Serif-BI')
ss = getSampleStyleSheet()
BODY = ParagraphStyle('b', parent=ss['Normal'], fontName='Serif', fontSize=10.5, leading=15, spaceAfter=8)
H1 = ParagraphStyle('h1', parent=BODY, fontName='Serif-B', fontSize=13, leading=17, spaceBefore=6, spaceAfter=10)
H2 = ParagraphStyle('h2', parent=BODY, fontName='Serif-B', fontSize=11, spaceBefore=8)
PLAN = ParagraphStyle('pl', parent=BODY, textColor=colors.HexColor('#0052CC'), backColor=colors.HexColor('#DDEBF7'), borderPadding=4)

TITLE = 'Ovariectomy and ethanol remodel the bone secretome alongside muscle and adipose metabolic reprogramming in rats'
COVER = [Paragraph(f'<b>{TITLE}</b>', H1), Paragraph('<i>Journal of Cachexia, Sarcopenia and Muscle</i>', BODY),
         Paragraph('<b>Authors:</b> <font backColor="yellow">[Author list]</font>', BODY),
         Paragraph('<b>Corresponding author:</b> <font backColor="yellow">[Name, affiliation, e-mail]</font>', BODY)]

src = ORIG.read_text(encoding='utf-8')
def clean(t):
    t = re.sub(r'<span[^>]*>|</span>', '', t)
    t = re.sub(r'\b[Ff]orensically audited\s+', '', t); t = re.sub(r'\b[Ff]orensic(ally)?\s+', '', t)
    t = t.replace('Extended Data Figs. ', 'Supporting Information Figures S').replace('Extended Data Fig. ', 'Supporting Information Figure S')
    out = []
    for i, seg in enumerate(t.split('`')):
        seg = seg.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
        if i % 2 == 0:   # markdown (outside code spans)
            seg = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', seg)
            seg = re.sub(r'(?<![\w*])\*([^*\n]+?)\*(?![\w*])', r'<i>\1</i>', seg)
        out.append(seg)
    return ''.join(out).strip()

# ---------- Figures S1-S10 ----------
leg = src.split('## Extended Data Figure Legends')[1]
blocks = re.findall(r'### Extended Data Figure (\d+) \| (.+?)\n\*\*\(`(.+?)\.png/\.pdf`\)\*\*\s*\n(.+?)(?=\n### |\Z)', leg, re.S)
w = PdfWriter()
def story_pdf(story):
    buf = io.BytesIO(); SimpleDocTemplate(buf, pagesize=A4, leftMargin=2.2*cm, rightMargin=2.2*cm, topMargin=2*cm, bottomMargin=2*cm).build(story); buf.seek(0); return PdfReader(buf)
for p in story_pdf(COVER + [Spacer(1, 12), Paragraph('<b>Supporting Information Figures S1–S10</b>', H2)] +
                   [Paragraph(f'Figure S{n}. {clean(t)}', BODY) for n, t, f, _ in blocks]).pages: w.add_page(p)
captions = {}
for n, t, f, body in blocks:
    cap = f'<b>Supporting Information Figure S{n}</b> {clean(t).rstrip(".")}. {clean(body)}'
    captions[int(n)] = cap
    for p in story_pdf([Paragraph(cap, BODY)]).pages: w.add_page(p)
    for p in PdfReader(str(SUPDIR / f'{f}.pdf')).pages: w.add_page(p)
w.write(str(OUT / 'Supporting Information_Figures S1-S10.pdf'))

# ---------- Appendix S1: extended methods ----------
meth = src.split('## Methods')[1].split('## References')[0]
story = COVER + [Spacer(1, 10), Paragraph('<b>Supporting Information Appendix S1. Extended methods</b>', H1),
    Paragraph('Primary differential expression used DESeq2; edgeR quasi-likelihood and limma-voom/camera results are supporting sensitivity metrics only.', BODY)]
for h, body in re.findall(r'### (.+?)\n(.+?)(?=\n### |\n---|\Z)', meth, re.S):
    story.append(Paragraph(clean(h), H2))
    body = body.strip()
    if 'PLANNED' in body:
        story.append(Paragraph('<b>[PLANNED – NOT YET PERFORMED]</b> ' + clean(body.replace('[PLANNED · DATA PENDING]', '')), PLAN))
    else:
        story.append(Paragraph(clean(body), BODY))
story_pdf_obj = story_pdf(story); w2 = PdfWriter()
for p in story_pdf_obj.pages: w2.add_page(p)
w2.write(str(OUT / 'Supporting Information_Appendix S1.pdf'))
print('S figs:', sorted(captions), '| appendix pages:', len(story_pdf_obj.pages))
