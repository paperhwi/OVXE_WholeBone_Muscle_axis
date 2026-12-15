"""Recompose the current JCSM supporting artwork as a consistent vector-first set."""

import math
from pathlib import Path

import pymupdf as fitz


BUILD = Path(__file__).resolve().parent
PROJECT = BUILD.parents[2]
SUPPORT = PROJECT / "supporting_information"
ART = SUPPORT / "Figures4Papers_2026-12-15"
SOURCE = SUPPORT / "Supporting Information_Figures S1-S13 and Table S1_KJH_2026-12-15.pdf"
OUTPUT = SUPPORT / "Supporting Information_Figures S1-S16 and Table S1_KJH_2026-12-15_Figures4Papers.pdf"

NAVY = (15 / 255, 77 / 255, 146 / 255)
INK = (.10, .16, .21)
MUTED = (.31, .38, .44)
RULE = (.80, .85, .88)
PAGE_WIDTH = 1080
MARGIN = 42
FONT = "C:/Windows/Fonts/arial.ttf"
BOLD = "C:/Windows/Fonts/arialbd.ttf"
CORE_FES = "GSE33785: ethanol vs carbohydrate pair-fed control."

TITLES = [
    "Whole-bone differential expression and rat OVX reference profiles",
    "Osteoclast reference and 21-day culture profiles",
    "Bone ligand candidates and TA stromal-marker analyses",
    "Transcriptional profiles across five hindlimb muscles",
    "Whole-bone ligands and liver expression associations",
    "Rat identity and matched-tissue concordance",
    "Expression sensitivity and cohort quality control",
    "Adipose and liver expression across contrasts",
    "Serum analytical ranges and adipose specimen checks",
    "Comparison with rodent natural ageing",
    "Postn and response transcripts in muscle cell populations",
    "Tibialis anterior and visceral adipose single-cell references",
    "Factorial effects, tissue associations and liver spatial gradients",
    "Independent rat zonation and rodent ethanol-response benchmarks",
    "Arteriovenous amino acids and female mouse tissue pools",
    "Independent POSTN profiles and matched fat–liver comparisons",
]

CAPTIONS = [
    "<b>a</b> Mapping of 244 whole-bone OVXE versus SC DEGs to consensus bone and marrow lineages. <b>b</b> Up- and downregulated module enrichment in GSE280407 and the osteocyte reference GSE325591. <b>c</b> Relative cell fractions in the pre-OVX and 4-week OVX GSE343407 libraries. <b>d</b> B-cell subpopulation fractions in the same libraries. The reference fractions are descriptive at library level.",
    "<b>a</b> Osteoclast and other lineage markers in public rat pseudobulks and four 21-day cultures. <b>b</b> Twenty-two transcripts compared across public in vivo OVX and cultured cells. <b>c</b> Eight culture gene profiles. There was one marrow donor per experimental group. These comparisons describe transcript levels after culture.",
    "<b>a</b> Candidate bone ligands and their alignment with TA pathways. Signed NicheNet ranked periostin first. Same-animal associations used 10 rats. Daggers mark nominal group-only associations. <b>b</b> Factorial TA contrasts for stromal and myogenic markers. <b>c</b> Bulk expression relative to <i>Pdgfra</i> or the <i>Pdgfra/Cd34/Dcn</i> reference. The ratios describe relative abundance in bulk TA.",
    "<b>a</b> Sixteen expression modules in replicated TA (three rats per group) and in five exploratory muscles (one rat per group). <b>b</b> Contractile marker contrasts. <b>c</b> Concordance with the replicated TA response for OVXC versus SC and OVXE versus OVXC. <b>d</b> Exploratory OVXE versus SC fold changes for core, contractile, myokine and matrix genes.",
    "<b>a</b> Mean expression of 33 whole-bone factors in bone and liver. Twenty-eight met the 1.5-fold bone-to-liver expression threshold. <b>b</b> Signed NicheNet alignment in liver. <b>c</b> Partial correlations in nine SNP-matched rats (SC 3, SE 3, OVXC 1, OVXE 2), adjusted for the corresponding liver transcript where detectable and circadian variation. Four of 231 associations met the original FDR threshold, and zero did under within-group adjustment. <b>d</b> KEGG and Reactome over-representation for 31 correlation-selected liver DEGs.",
    "<b>a</b> Germline SNP agreement in the 48-library Macrogen subset of the 92-library audit. <b>b</b> Circadian phase correlations across SNP-matched tissues. <b>c</b> R21 sample QC for mismatches and mixed profiles. <b>d</b> Cross-cohort SNP matching and the vWAT library flagged for exclusion.",
    "<b>a</b> OVXE versus SC DEG counts from DESeq2 and edgeR quasi-likelihood (QL). <b>b</b> Feature-wise effect-size concordance across contrasts, including sensitivity to the repeated OVXC liver library. <b>c</b> Hepatic effect-size decomposition in the original sensitivity analysis. <b>d</b> Cohort inclusion and exclusion ledger.",
    "<b>a–c</b> Existing vWAT and TA gene-set sensitivity analyses. <b>d</b> Common six-rat cross-organ correlation screen. <b>e</b> Individual vWAT normalised counts (SC 3, SE 1, OVXC 2, OVXE 2). <b>f</b> Liver lipid-related gene changes for OVXE versus SC in the replicated liver cohort (11 unique rats across groups). The matched-contrast vWAT–liver comparison is shown in Figure S16b,c.",
    "<b>a</b> Analytical ranges for 630 serum analytes. Sixty were within the quantifiable range across all four groups. <b>b</b> Anserine audit for muscle carry-over in adipose samples. OVXE_399_Fat (245.0 µM) was excluded. <b>c</b> Examples of quantification decisions. Exploratory measurements used one rat per group. LOD, limit of detection. LLOQ and ULOQ, lower and upper limits of quantification.",
    "<b>a,b</b> Feature-wise log fold-change rank and direction in the natural-ageing RNA-seq reference GSE132040 and the OVXE contrast. <b>c</b> Existing camera analyses for senescence and related pathway sets. <b>d</b> Selected gene-level changes. Bars and symbols denote the age/sex definitions in the original comparison.",
    "Detection and pseudobulk expression of <i>Postn</i>, candidate targets and receptor subunits in rat skeletal muscle nuclei (GSM4331861), mouse TA nuclei (GSM4522964), and mouse TA cells from PBS and injury reference libraries (GSE214892). In parentheses, cell or nucleus counts. Dot area is detection frequency. Colour encodes log<sub>10</sub>(1 + CPM). Open symbols denote zero counts, and crosses denote missing features. PBS and injury each derive from a pooled library.",
    "<b>a</b> Author-labelled cells from three uninjured mouse TA libraries (GSE143437). <b>b</b> Periovarian visceral adipose nuclei from two chow-fed female mice (GSE176171). Dot area is detection percentage. Colour is mean log(1 + CP10K) including zeros. In parentheses, cell or nucleus counts. Open circles denote zero detection and crosses denote unavailable features.",
    "<b>a</b> Interaction DEGs divided by the union of DEGs across the four simple contrasts and the interaction. Bone and TA, 12 rats each. vWAT, eight rats. Liver, 11 rats. <b>b</b> Existing same-animal association sensitivity (TA–liver, 10 rats and 80 pairs. vWAT–liver, seven rats and 72 pairs). <b>c</b> Feature-wise spatial associations in four GSE192741 reference sections. <b>d</b> Selected liver enzyme transcripts for OVXE versus SC.",
    "<b>a</b> Healthy Wistar rat Visium A1 (2,437 spots) and B1 (2,404 spots). Points show the 25% tails estimate for the portal-like versus central-like marker score. Line ranges show sensitivity across the 20%, 25% and 33% tails. Target genes were excluded from the score. <b>b</b> " + CORE_FES + " RMA and batch-corrected RMA use 12 pre-hepatectomy liver samples per diet. The flagged-sample sensitivity uses 12 ethanol and 10 control rats. <b>c</b> Female mouse chronic ethanol compared with water. Published liver RNA and protein effects, with absent features left blank. The underlying cohorts differed in sex, species and exposure. These panels report effect estimates and sensitivity to data selection.",
    "<b>a,b</b> Alanine and glutamine from the corrected Jang et al. workbook, five fasted pigs. Small points are repeated blood draws and open diamonds are medians, printed to the right. Liver ratios use hepatic venous blood divided by the source study’s weighted arterial and portal inflow. Other ratios use venous/arterial concentration. <b>c</b> Published metabolite changes in female mouse plantarflexor and liver extracts after chronic ethanol drinking. The six compounds are shown as selected pool estimates, with identification confidence in the source workbook. The concentration gradients do not specify tissue-of-origin tracing or nitrogen flux.",
    "<b>a</b> Published <i>Postn</i> RNA and POSTN protein estimates in female mouse plantarflexor and liver after ethanol drinking compared with water. <b>b,c</b> Lipogenic gene estimates from study rat vWAT and liver for identical within-panel contrasts. Group sizes denote unique rats, with OVXC liver represented by three libraries from two rats in the fitted model. Published and study effects are descriptive in this figure. Bulk <i>Postn</i> and POSTN protein can vary independently of tissue supply, and transcript abundance does not determine lipogenesis flux.",
]

LEGACY_ART = (2,4,6,8,10,12,14,16,18,20,22,23,24)
CLIPS = {12: (77,146,539,526), 13: (54,181,539,544)}
EDITS = {
    1: {
        "Cycling Pro-B / Pre-B Surge at 4-Wk OVX": "Cycling Pro-B / Pre-B fractions at 4-week OVX",
        "(Explains Whole-Bone Rag1/Dntt/Ebf1/Pax5 Up DEGs)": "Rag1, Dntt, Ebf1 and Pax5 increased in OVXE bone",
    },
    2: {"Canonical OC Markers vs Zero Osteoblast /": "Osteoclast, osteoblast and",
        "Chondrocyte / B-Cell Carryover": "chondrocyte / B-cell markers"},
    4: {"Red vs White Polarity: Opposite Contractile Remodeling Under OVXE": "Contractile transcript changes by muscle",
        "Two-Stage Dissection: TA & Soleus Amplify Two-Hit; Femoral Reverses on EtOH": "Agreement with TA across the two treatment contrasts"},
    5: {"Signed NicheNet in Liver (Postn & 2nd-Hit Reversal)": "Signed liver NicheNet across treatment contrasts",
        "ORA of 31 Bone-Coupled Liver OVXE DEGs (KEGG/Reactome)": "Pathway enrichment of 31 correlation-selected liver DEGs"},
    6: {"Within-Animal Circadian Synchronization Proves": "Within-animal circadian phase correlations",
        "Biological Donor Matching Across Organs": "in SNP-matched tissues"},
    7: {"Hepatic Remodeling Is Primarily Additive (Not Super-Additive Synergy)": "Hepatic variance decomposition across treatment terms"},
    8: {"Replicated Liver (n = 11 Unique Rats): Opposite Lipogenesis": "Liver lipid-related transcripts (OVXE vs SC, 11 unique rats)"},
}


def text(page, pos, string, size, color=INK, bold=False):
    face = "F4PArialBold" if bold else "F4PArial"
    page.insert_font(fontname=face, fontfile=BOLD if bold else FONT)
    page.insert_text(pos, string, fontsize=size, fontname=face, color=color)


def relabel(page, replacements):
    if not replacements:
        return
    changed = []
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            spans = line["spans"]
            if len(spans) != 1:
                continue
            span = spans[0]
            full = span["text"].strip()
            if full not in replacements:
                continue
            rect = fitz.Rect(span["bbox"])
            rect.y0 += .25
            rect.y1 -= .25
            page.add_redact_annot(rect, fill=None, cross_out=False)
            changed.append((span["origin"], replacements[full], span["size"], full))
    matched = {old for _,_,_,old in changed}
    if matched != replacements.keys():
        print("Unchanged legacy title lines:", sorted(replacements.keys() - matched))
    if changed:
        page.apply_redactions(images=0, graphics=0, text=0)
        for origin, title, fontsize, _ in changed:
            text(page, origin, title, fontsize, bold=True)


def finish_legacy(source):
    for number,index in enumerate(LEGACY_ART, 1):
        with fitz.open() as working, fitz.open() as output:
            working.insert_pdf(source,from_page=index,to_page=index)
            edited = working[0]
            relabel(edited,EDITS.get(number,{}))
            clip = fitz.Rect(CLIPS.get(number,tuple(edited.rect)))
            if number in CLIPS:
                page = output.new_page(width=clip.width,height=clip.height)
                page.show_pdf_page(page.rect,working,0,clip=clip)
            else:
                output.insert_pdf(working)
            path = ART / f"FigS{number:02d}.pdf"
            output.save(path,garbage=4,deflate=True)
            output[0].get_pixmap(dpi=230,alpha=False).save(path.with_suffix(".png"))


def cover(doc):
    page = doc.new_page(width=PAGE_WIDTH,height=656)
    page.draw_line((MARGIN,53),(MARGIN+43,53),color=NAVY,width=4)
    text(page,(MARGIN,96),"Supporting information",27,bold=True)
    text(page,(MARGIN,124),"KJH four-organ rat study",15,color=MUTED)
    text(page,(MARGIN,187),"Study results and technical sensitivity",15,bold=True)
    for n,title in enumerate(TITLES[:13],1):
        y = 214+(n-1)*23
        text(page,(MARGIN,y),f"S{n}",11.6,color=NAVY,bold=True)
        text(page,(MARGIN+41,y),title,11.6)
    x=580
    text(page,(x,187),"Public reference and matched contrasts",15,bold=True)
    for n,title in enumerate(TITLES[13:],14):
        y=214+(n-14)*26
        text(page,(x,y),f"S{n}",11.6,color=NAVY,bold=True)
        text(page,(x+40,y),title,11.3)
    text(page,(x,309),"Table S1",11.6,color=NAVY,bold=True)
    text(page,(x+65,309),"Exploratory metabolite measurements",11.3)


def place_figure(out, file, number):
    with fitz.open(file) as art:
        art_width,art_height=art[0].rect.width,art[0].rect.height
        scale=min((PAGE_WIDTH-2*MARGIN)/art_width,1.51)
        width,height=art_width*scale,art_height*scale
        top=78
        text_top=top+height+19
        caption_height=32+math.ceil(len(CAPTIONS[number-1])/150)*15
        page=out.new_page(width=PAGE_WIDTH,height=text_top+caption_height+25)
        text(page,(MARGIN,38),f"Figure S{number}",17,color=NAVY,bold=True)
        text(page,(MARGIN+122,38),TITLES[number-1],17,bold=True)
        page.draw_line((MARGIN,54),(PAGE_WIDTH-MARGIN,54),color=RULE,width=.65)
        x=(PAGE_WIDTH-width)/2
        page.show_pdf_page(fitz.Rect(x,top,x+width,top+height),art,0)
        content=f"<p>{CAPTIONS[number-1]}</p>"
        box=fitz.Rect(MARGIN,text_top,PAGE_WIDTH-MARGIN,page.rect.height-28)
        spare,scale=page.insert_htmlbox(box,content,css="p {font-family: sans-serif; font-size: 11.4pt; line-height:1.42; margin:0}",scale_low=1)
        assert spare>=0 and scale==1,(file,spare,scale)
        y=page.rect.height-15
        text(page,(MARGIN,y),"Supporting information",8.7,color=MUTED)
        text(page,(PAGE_WIDTH-MARGIN-13,y),str(number+1),8.7,color=MUTED)


def main():
    with fitz.open(SOURCE) as source,fitz.open() as bundle:
        assert len(source)==26 and "Supporting Information Table S1" in source[-1].get_text()
        finish_legacy(source)
        cover(bundle)
        bookmarks=[[1,"Supporting information",1]]
        for n,title in enumerate(TITLES,1):
            filename = ART / (f"FigS{n:02d}.pdf" if n<=13 else f"FigS{n}.pdf")
            place_figure(bundle,filename,n)
            bookmarks.append([2,f"S{n} {title}",len(bundle)])
        bundle.insert_pdf(source,from_page=len(source)-1,to_page=len(source)-1)
        bookmarks.append([2,"Table S1 Exploratory metabolite measurements",len(bundle)])
        bundle.set_toc(bookmarks)
        bundle.save(OUTPUT,garbage=4,deflate=True)
        print(f"Saved 16 supplementary figures and Table S1 to {OUTPUT.name}")


if __name__=="__main__":
    main()
