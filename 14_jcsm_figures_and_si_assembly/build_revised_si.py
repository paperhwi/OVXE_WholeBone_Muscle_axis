"""Build logic-revised Supporting Information PDFs (Figures S1-S16 without orphan Table S1, and updated Appendices S1-S2)."""

from html import escape
import math
from pathlib import Path
import re

import pymupdf as fitz


WORK = Path(__file__).resolve().parent
ROOT = WORK.parent
SUPPORT = ROOT / "supporting_information"
ART = SUPPORT / "Figures4Papers_2026-12-15"

OUT_FIGS = SUPPORT / "Supporting Information_Figures S1-S16_KJH_2026-12-15_LogicRevised.pdf"
OUT_APP = SUPPORT / "Supporting Information_Appendices S1-S2_KJH_2026-12-15_LogicRevised.pdf"

NAVY = (15 / 255, 77 / 255, 146 / 255)
INK = (0.10, 0.16, 0.21)
MUTED = (0.31, 0.38, 0.44)
RULE = (0.80, 0.85, 0.88)
PAGE_WIDTH = 1080
MARGIN = 42
FONT = "C:/Windows/Fonts/arial.ttf"
BOLD = "C:/Windows/Fonts/arialbd.ttf"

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
    "<b>a</b> Mapping of 244 whole-bone OVXE versus SC DEGs to consensus bone and marrow lineages. <b>b</b> Up- and downregulated module enrichment in GSE280407 and the osteocyte reference GSE325591. <b>c</b> Relative cell fractions in the pre-OVX and 4-week OVX GSE343407 libraries. <b>d</b> B-cell subpopulation fractions in the same libraries. The reference fractions are descriptive at library level (one pooled library per timepoint).",
    "<b>a</b> Osteoclast and other lineage markers in public rat pseudobulks and four 21-day cultures. <b>b</b> Twenty-two transcripts compared across public in vivo OVX and cultured cells. <b>c</b> Eight culture gene profiles. There was one marrow donor per experimental group. These comparisons describe transcript levels after culture.",
    "<b>a</b> Candidate bone ligands and their alignment with TA pathways. Signed NicheNet ranked periostin first; <i>Igf1_Proxy</i> uses IGF-1 target weights as a proxy for reduced bone <i>Igfbp2</i> and <i>Pappa2</i>. Same-animal associations used 10 rats. Daggers mark nominal group-only associations. <b>b</b> Factorial TA contrasts for stromal and myogenic markers. <b>c</b> Bulk expression relative to <i>Pdgfra</i> or the <i>Pdgfra/Cd34/Dcn</i> reference. The ratios describe relative abundance in bulk TA.",
    "<b>a</b> Sixteen expression modules in replicated TA (three rats per group) and in five exploratory muscles (one rat per group). <b>b</b> Contractile marker contrasts. <b>c</b> Concordance with the replicated TA response for OVXC versus SC and OVXE versus OVXC. <b>d</b> Exploratory OVXE versus SC fold changes for core, contractile, myokine and matrix genes.",
    "<b>a</b> Mean expression of 33 whole-bone factors in bone and liver. Twenty-eight met the 1.5-fold bone-to-liver expression threshold. <b>b</b> Signed NicheNet alignment in liver. <b>c</b> Partial correlations in nine SNP-matched rats (SC 3, SE 3, OVXC 1, OVXE 2), adjusted for the corresponding liver transcript where detectable and circadian variation. Four of 231 associations met FDR &lt; 0.05, and zero did under within-group adjustment. <b>d</b> KEGG and Reactome over-representation for 31 correlation-selected liver DEGs.",
    "<b>a</b> Germline SNP agreement in the 48-library Macrogen subset of the 92-library audit. <b>b</b> Circadian phase correlations across SNP-matched tissues. <b>c</b> R21 sample QC for mismatches and mixed profiles. <b>d</b> Cross-cohort SNP matching and the vWAT library flagged for exclusion.",
    "<b>a</b> OVXE versus SC DEG counts from DESeq2 (independent filtering disabled) and edgeR quasi-likelihood (QL). <b>b</b> Feature-wise effect-size concordance across contrasts, including sensitivity to the repeated OVXC liver library. <b>c</b> Hepatic effect-size decomposition in the primary analysis. <b>d</b> Cohort inclusion and exclusion ledger.",
    "<b>a–c</b> Correlation-aware limma-voom/camera gene-set tests in vWAT and TA. <b>d</b> Common six-rat cross-organ correlation screen (0 of 24 at FDR &lt; 0.05). <b>e</b> Individual vWAT normalised counts (SC 3, SE 1, OVXC 2, OVXE 2). <b>f</b> Liver lipid-related gene changes for OVXE versus SC in the replicated liver cohort (11 unique rats). The matched-contrast vWAT–liver comparison is shown in Figure S16b,c.",
    "<b>a</b> Analytical ranges for 630 serum analytes. Sixty were within the quantifiable range across all four groups. <b>b</b> Anserine audit for muscle carry-over in adipose samples. OVXE_399_Fat (245.0 µM) was excluded. <b>c</b> Examples of quantification decisions. Exploratory measurements used one rat per group. LOD, limit of detection. LLOQ and ULOQ, lower and upper limits of quantification.",
    "<b>a,b</b> Feature-wise log fold-change rank and direction in the natural-ageing RNA-seq reference GSE132040 and the OVXE contrast. <b>c</b> Correlation-aware camera analyses for 32 ageing and senescence pathway sets (0 of 32 at FDR &lt; 0.05). <b>d</b> Selected gene-level changes.",
    "Detection and pseudobulk expression of <i>Postn</i>, candidate targets and receptor subunits in rat skeletal muscle nuclei (GSM4331861), mouse TA nuclei (GSM4522964), and mouse TA cells from PBS and injury reference libraries (GSE214892). In parentheses, cell or nucleus counts. Dot area is detection frequency. Colour encodes log<sub>10</sub>(1 + CPM). Open symbols denote zero counts, and crosses denote missing features. PBS and injury each derive from a pooled library.",
    "<b>a</b> Author-labelled cells from three uninjured mouse TA libraries (GSE143437). <b>b</b> Periovarian visceral adipose nuclei from two chow-fed female mice (GSE176171). Dot area is detection percentage. Colour is mean log(1 + CP10K) including zeros. In parentheses, cell or nucleus counts. Open circles denote zero detection and crosses denote unavailable features.",
    "<b>a</b> Interaction DEGs divided by the union of DEGs across the four simple contrasts and the interaction using expression-filtered models (Appendix S2). Bone and TA, 12 rats each; vWAT, eight rats; liver, 11 rats. <b>b</b> Same-animal association sensitivity (TA–liver, 10 rats and 80 pairs; vWAT–liver, seven rats and 72 pairs). <b>c</b> Feature-wise spatial associations in four GSE192741 reference sections. <b>d</b> Selected liver enzyme transcripts for OVXE versus SC.",
    "<b>a</b> Healthy Wistar rat Visium A1 (2,437 spots) and B1 (2,404 spots). Points show the 25% tails estimate for the portal-like versus central-like marker score; line ranges show sensitivity across 20%, 25% and 33% tails. Target genes were excluded from the score. <b>b</b> GSE33785: ethanol vs carbohydrate pair-fed control. RMA and batch-corrected RMA use 12 pre-hepatectomy liver samples per diet; flagged-sample sensitivity uses 12 ethanol and 10 control rats. <b>c</b> Female mouse chronic ethanol compared with water. Published liver RNA and protein effects, with absent features left blank.",
    "<b>a,b</b> Alanine and glutamine from the corrected Jang et al. workbook, five fasted pigs. Small points are repeated blood draws and open diamonds are medians, printed to the right. Liver ratios use hepatic venous blood divided by the source study's weighted arterial and portal inflow; other ratios use venous/arterial concentration. <b>c</b> Published metabolite changes in female mouse plantarflexor and liver extracts after chronic ethanol drinking. Concentration gradients do not establish tissue-of-origin tracing or nitrogen flux.",
    "<b>a</b> Published <i>Postn</i> RNA and POSTN protein estimates in female mouse plantarflexor and liver after ethanol drinking compared with water. <b>b,c</b> Lipogenic gene estimates from study rat vWAT and liver for identical within-panel contrasts. Group sizes denote unique rats, with OVXC liver represented by three libraries from two rats in the fitted model. Bulk <i>Postn</i> RNA and POSTN protein can vary independently of tissue supply, and transcript abundance does not determine lipogenesis flux.",
]


def draw_text(page, pos, string, size, color=INK, bold=False):
    face = "F4PArialBold" if bold else "F4PArial"
    page.insert_font(fontname=face, fontfile=BOLD if bold else FONT)
    page.insert_text(pos, string, fontsize=size, fontname=face, color=color)


def build_si_figures():
    with fitz.open() as bundle:
        # Clean cover page (Figures S1-S16 ONLY; no orphan pancreatic Table S1)
        page = bundle.new_page(width=PAGE_WIDTH, height=620)
        page.draw_line((MARGIN, 53), (MARGIN + 43, 53), color=NAVY, width=4)
        draw_text(page, (MARGIN, 96), "Supporting information", 27, bold=True)
        draw_text(page, (MARGIN, 124), "Four-organ ovariectomy and ethanol rat study (Figures S1–S16)", 14.5, color=MUTED)
        draw_text(page, (MARGIN, 182), "Study results and technical sensitivity", 15, bold=True)
        for n, title in enumerate(TITLES[:13], 1):
            y = 210 + (n - 1) * 24
            draw_text(page, (MARGIN, y), f"S{n}", 11.6, color=NAVY, bold=True)
            draw_text(page, (MARGIN + 41, y), title, 11.5)
        x = 580
        draw_text(page, (x, 182), "Public references and matched contrasts", 15, bold=True)
        for n, title in enumerate(TITLES[13:], 14):
            y = 210 + (n - 14) * 28
            draw_text(page, (x, y), f"S{n}", 11.6, color=NAVY, bold=True)
            draw_text(page, (x + 40, y), title, 11.3)
        draw_text(page, (MARGIN, 594), "Supporting Information — Figures S1–S16", 8.8, color=MUTED)
        draw_text(page, (PAGE_WIDTH - MARGIN - 10, 594), "1", 8.8, color=MUTED)

        bookmarks = [[1, "Supporting information", 1]]
        for n, title in enumerate(TITLES, 1):
            f_path = ART / (f"FigS{n:02d}.pdf" if (ART / f"FigS{n:02d}.pdf").exists() else f"FigS{n}.pdf")
            assert f_path.exists(), f"Missing {f_path}"
            with fitz.open(f_path) as art:
                aw, ah = art[0].rect.width, art[0].rect.height
                scale = min((PAGE_WIDTH - 2 * MARGIN) / aw, 1.51)
                w, h = aw * scale, ah * scale
                top = 78
                text_top = top + h + 19
                cap_h = 34 + math.ceil(len(CAPTIONS[n - 1]) / 145) * 16
                pg = bundle.new_page(width=PAGE_WIDTH, height=text_top + cap_h + 26)
                draw_text(pg, (MARGIN, 38), f"Figure S{n}", 17, color=NAVY, bold=True)
                draw_text(pg, (MARGIN + 122, 38), title, 17, bold=True)
                pg.draw_line((MARGIN, 54), (PAGE_WIDTH - MARGIN, 54), color=RULE, width=0.65)
                x0 = (PAGE_WIDTH - w) / 2
                pg.show_pdf_page(fitz.Rect(x0, top, x0 + w, top + h), art, 0)
                box = fitz.Rect(MARGIN, text_top, PAGE_WIDTH - MARGIN, pg.rect.height - 28)
                spare, sc = pg.insert_htmlbox(
                    box,
                    f"<p>{CAPTIONS[n - 1]}</p>",
                    css="p {font-family: sans-serif; font-size: 11.4pt; line-height: 1.42; margin: 0}",
                    scale_low=1,
                )
                assert spare >= 0 and sc == 1, (f_path, spare, sc)
                y_ft = pg.rect.height - 15
                draw_text(pg, (MARGIN, y_ft), "Supporting Information", 8.7, color=MUTED)
                draw_text(pg, (PAGE_WIDTH - MARGIN - 16, y_ft), str(n + 1), 8.7, color=MUTED)
                bookmarks.append([2, f"S{n} {title}", len(bundle)])

        bundle.set_toc(bookmarks)
        validate_no_leaks(bundle)
        bundle.save(OUT_FIGS, garbage=4, deflate=True)
        print(f"Saved {OUT_FIGS.name} ({len(bundle)} pages, S1-S16 cleanly numbered 1..{len(bundle)})")


S1_PAGES = [
    ("Study design, quality control and differential expression", [
        ("Animal model and sample identity",
         "Female Sprague–Dawley rats underwent bilateral ovariectomy (OVX) or sham surgery (S) and received an ethanol liquid diet (E) or an isocaloric pair-fed control diet (C), yielding SC, SE, OVXC and OVXE. The replicated RNA-seq cohorts included whole bone, tibialis anterior (TA) and liver at three libraries per group. Two liver libraries came from one OVXC rat, yielding 11 unique liver rats. After quality control, visceral white adipose tissue (vWAT) included eight rats (SC 3, SE 1, OVXC 2, OVXE 2)."),
        ("Cohorts and quality control",
         "Genotype concordance across 92 archived alignments was assessed in the initial identity audit (Supporting Information Figure S6). Three vWAT libraries with muscle carry-over and the mislabelled vWAT 5F2-27 library were excluded. The R21 exploratory cohort supplied selected skeletal-muscle, adipose, liver and serum profiles (one rat per group). Swapped or mixed tissue libraries were excluded from analyses requiring verified identity. The 21-day M-CSF/RANKL osteoclast cultures used one marrow donor per group and were treated descriptively. Archival osteoclast qPCR and TRAP image files with conflicting animal labels were kept strictly excluded."),
        ("Differential expression and sensitivity pipelines",
         "Primary differential expression used DESeq2 (Wald test, Benjamini–Hochberg FDR < 0.05, independent filtering disabled) with a ~ovx × alcohol design and, for whole bone, the 133-gene skeletal-muscle carry-over covariate (muscle133_z). EdgeR quasi-likelihood F-tests provided a conservative small-sample sensitivity benchmark, alongside genome-wide fold-change Spearman rank correlation (Supporting Information Figure S7a,b). Liver models were additionally audited after merging the duplicate OVXC donor (n = 11 unique rats) or excluding both libraries (n = 10 rats). A separate four-organ factorial sensitivity pipeline applied edgeR expression filtering within each organ prior to refitting all four simple contrasts and the OVX × ethanol interaction (yielding 4 liver interaction DEGs vs 5 without pre-filtering; Supporting Information Figure S13a)."),
        ("Rodent natural-ageing negative control",
         "Whole-bone, TA, adipose and liver transcript changes were benchmarked against rodent natural-ageing RNA-seq (GSE132040) via genome-wide Spearman correlation, directional concordance and correlation-aware limma-voom/camera tests across 32 ageing and senescence sets (0 of 32 at FDR < 0.05; Supporting Information Figure S10)."),
    ]),
    ("Cell references, ligand screens and targeted metabolomics", [
        ("Bone single-cell mapping and 4-cohort vs 5-atlas sensitivity",
         "The 33 whole-bone secreted candidates and all 244 whole-bone DEGs were mapped across five public rodent bone and marrow atlases (GSE280407, GSE343407, GSE341138, GSE128423 and GSE325591; 57,994 profiles). In the four-cohort per-cell expression heatmap (Fig. 2a), 14 of 20 increased versus 4 of 13 decreased factors mapped to periosteal, osteoblast or superficial chondrocyte lineages (two-sided Fisher's exact P = 0.038). Adding GSE343407 in the five-atlas consensus (Fig. 2b) reassigned nine factors—shifting Pi15, Arsi, Igfbp2 and Cytl1 (decreased) to vascular or growth-plate lineages and Col12a1, Ptn and Wnt16 (increased) to periosteal progenitors—giving 17 of 20 versus 0 of 13 (P = 9.8 × 10−7). Rat femur osteoclast fractions in GSE343407 (H0 pre-OVX vs H1 4-week OVX, one pooled library per timepoint; 0.70% to 1.53%, 2.17-fold) are reported descriptively without cell-level inferential P-values. Receptor transcripts for altered hepatokines were mapped across the same five bone atlases (Fig. 8b)."),
        ("Spatial mapping, NicheNet and paired-tissue models",
         "Four 10x Visium mouse liver sections (GSE192741, 7,187 spots) defined 20 periportal and 20 pericentral reference genes. Signed NicheNet screens tested 24 bone ligands in TA and liver; Igf1_Proxy applied IGF-1 target weights as a proxy for reduced bone Igfbp2 and Pappa2 (bone-to-TA ratio 22×; TA NicheNet FDR = 0.059). TA Gene Ontology over-representation adjusted across all 7,305 eligible terms. Matched-animal partial correlations used bone–TA (n = 10, 225 pairs), bone–liver (n = 9, 231 ligand–module pairs), TA–liver (n = 10, 80 pairs), vWAT–liver (n = 7, 72 pairs) and the quad-matched common intersection (n = 6, 24 pre-specified module tests; Supporting Information Figure S8d)."),
        ("Targeted metabolomics and common-panel concordance sensitivity",
         "The Biocrates MxP Quant 500 platform profiled 630 analytes across serum, five hindlimb muscles, adipose depots and liver (exploratory R21 cohort, one rat per group). Quantitative fold changes were withheld whenever any contrasted sample was <LOD, >ULOQ or Not Validated (Supporting Information Figure S9). OVXE_399_Fat (anserine 245 µM) was excluded. Because unequal analyte denominators can shift cross-organ rankings in Fig. 8d (all available analytes: liver–serum ρ = 0.385 across 205 analytes; amino acids ρ = 0.25), a common-panel sensitivity restricted to 24 analytes quantifiable across organs (excluding muscle-flagged adipose samples) gave liver–serum ρ = 0.225 and soleus–serum ρ = 0.523. All n = 1/group metabolite correlations are reported descriptively without inferential asterisks."),
    ]),
]

S2_PAGES = [
    ("External single-cell, sensitivity and public reference analyses", [
        ("Skeletal muscle and adipose reference profiles",
         "Author-labelled uninjured mouse TA cells (GSE143437, 7,028 cells across three libraries) [23] and chow-fed female mouse periovarian adipose nuclei (GSE176171, 7,391 adipocytes among two donors; male epididymal nuclei as sensitivity) [24] were quantified for detection frequency (non-zero counts) and mean log(1 + CP10K) including zeros (Supporting Information Figure S12). In TA, Col6a6 detection was 12.9% in FAPs, 0.5% in tenocytes and 0.9% in mature muscle; Sfrp2 was 4.5%, 15.4% and 0.4%; FAPs co-detected Itgav with Itgb5 (12.5%) and Itgb3 (3.0%). In periovarian fat, Scd1, Fasn and Retn were detected in 60.1%, 30.3% and 66.8% of adipocytes, whereas Fkbp5 was more frequent in adipose progenitors (27.5%) and macrophages (22.4%) than adipocytes (3.7%)."),
        ("Four-organ factorial and cross-organ confounder sensitivity",
         "In the expression-filtered factorial audit (12 bone, 12 TA, 8 vWAT, 11 liver rats), interaction DEGs represented 26/472 (5.5%) in bone, 7/1,119 (0.6%) in TA, 50/356 (14.0%) in vWAT and 4/1,875 (0.2%) in liver (Supporting Information Figure S13a). Across 10,002 rat–mouse liver orthologues mapped to pooled GSE192741 Visium gradients, 507 periportal genes averaged +0.127 log2FC versus +0.059 for 940 pericentral genes (feature-wise P = 0.011). In the 231-pair bone–liver module family (n = 9), four pairs met FDR < 0.05 after local-expression and circadian adjustment (Cpxm1, Postn, Igsf10 with periportal; Htra1 with amino acid/urea) and 0/231 with within-group adjustment (Figure S5c). In a targeted 18-pair cross-organ glucocorticoid-response (GR) sensitivity screen, bone Postn remained associated with the hepatic periportal score after target GR adjustment (r = 0.870, P = 0.0050, BH FDR = 0.018 across 18 pairs; circadian + GR r = 0.872, P = 0.0105, df = 5). Across 80 TA–liver pairs (n = 10), 20/80 met FDR < 0.05 unadjusted and 0/80 after combined circadian and GR adjustment (vWAT–liver 0/72 throughout, Figure S13b); TA Pla2g2c versus hepatic GH–STAT5 gave raw r = −0.911 (FDR = 0.0066), circadian-adjusted r = −0.862 (P = 0.0028, FDR = 0.042, df = 7), GR-adjusted r = −0.760 (P = 0.017, FDR = 0.175) and circadian + GR adjusted r = −0.743 (P = 0.035, FDR = 0.230, df = 6)."),
        ("Independent public reference benchmarks",
         "Four external resources contextualised the inter-organ findings descriptively without pooling cohorts: (i) healthy Wistar rat liver Visium sections A1 (2,437 spots) and B1 (2,404 spots) [25], scoring upper vs lower 25% tails (with 20% and 33% sensitivity) after holding out Gpt, Gls2, Ass1 and Asl (Fig. 7g, Figure S14a); (ii) pre-hepatectomy male Sprague–Dawley rat liver microarrays from GSE33785 (12 ethanol vs 12 carbohydrate pair-fed rats; batch-corrected RMA, raw RMA and outlier-excluded sensitivity) [26] (Fig. 7h, Figure S14b); (iii) corrected fasted porcine arteriovenous ratios (five pigs, 10 draws/bed; weighted arterial/portal liver inflow) [27] (Fig. 8g, Figure S15a,b); and (iv) chronic ethanol female C57BL/6 mouse multi-omics (Data S1, 14 ethanol vs 9 water controls) [28] for liver nitrogen genes (Figure S14c), plantarflexor/liver amino acid pools (Figure S15c) and plantarflexor/liver Postn RNA versus POSTN protein (Figure S16a)."),
    ]),
    ("Planned validation programme and reporting standards", [
        ("Planned phenotyping and mechanistic validation (Figure 1)",
         "Figure 1 reserves the layout for pending experimental phenotyping across SC, SE, OVXC and OVXE rats. Planned endpoints include distal-femur micro-CT (BV/TV, Tb.N, Tb.Th, Tb.Sp, Ct.Th) and bone/marrow H&E and TRAP histomorphometry; TA and soleus histology, myofibre cross-sectional area, PDGFRα+ FAP density and SFRP2/COL6A6 immunofluorescence; vWAT/iWAT adipocyte morphometry and Sirius Red/Masson collagen quantification; BAT lipid-droplet morphometry and UCP1/DIO2 immunohistochemistry (n = 3/group planned for adipose follow-up); liver H&E, Oil Red O, Sirius Red and zonal immunofluorescence (ASS1/SDS vs GLUL/CYP2E1); body weight, pair-fed intake, IP-GTT, IP-ITT and serum ELISA for osteokines, hepatokines, PAI-1, resistin and adiponectin isoforms (HMW vs total); replicated osteoclast differentiation, resorption and MHC class II flow cytometry; and replicated muscle/serum LC-MS/MS."),
        ("Experimental unit, preliminary observations and statistical governance",
         "Each rat is the sole biological replicate (experimental unit); individual cells, myofibres, histological fields, transcripts and metabolites will never be treated as independent animal replicates. Quantitative endpoints will use two-way factorial ANOVA (ovariectomy × ethanol) with Benjamini–Hochberg multiplicity control and 95% confidence intervals. Preliminary in-house observations of reduced WAT mass relative to body weight and divergent circulating adiponectin isoforms (lower high-molecular-weight versus higher total adiponectin) await raw quantitative verification and are not reported as formal results."),
    ]),
]


def validate_no_leaks(doc):
    pat = re.compile(r"pancrea|\bislets?\b|Table\s*S1|GSE(?:84133|86469|230665|226151|111016|143318|81608)", re.I)
    hits = {i + 1: pat.findall(p.get_text()) for i, p in enumerate(doc) if pat.search(p.get_text())}
    assert not hits, f"Forbidden leak tokens found in SI PDF: {hits}"


def build_appendices():
    def render_pages(doc, label, pages, offset):
        for heading, groups in pages:
            pg = doc.new_page(width=595.28, height=841.89)
            pg.insert_textbox(fitz.Rect(54, 42, 541, 70), f"Supporting Information Appendix {label}",
                              fontsize=14.5, fontname="hebo", color=NAVY)
            pg.insert_textbox(fitz.Rect(54, 68, 541, 95), heading,
                              fontsize=11.5, fontname="hebo", color=INK)
            pg.draw_line((54, 90), (541, 90), color=RULE, width=0.75)
            html = "".join(f"<h3>{escape(sub)}</h3><p>{escape(txt)}</p>" for sub, txt in groups)
            css = (
                "h3 {font-family: sans-serif; font-size: 9.8pt; line-height: 1.22; margin: 7pt 0 2.5pt 0; color: #0F4D92;}"
                "p {font-family: serif; font-size: 9.7pt; line-height: 1.33; margin: 0 0 6.5pt 0; color: #161D24;}"
            )
            spare, sc = pg.insert_htmlbox(fitz.Rect(54, 98, 541, 792), html, css=css, scale_low=1)
            assert spare >= 0 and sc == 1, (heading, spare, sc)
            pg.insert_text((54, 814), "Supporting Information", fontsize=8, fontname="helv", color=MUTED)
            pg.insert_text((530, 814), str(offset + len(doc)), fontsize=8, fontname="helv", color=MUTED)

    with fitz.open() as app:
        render_pages(app, "S1", S1_PAGES, 0)
        render_pages(app, "S2", S2_PAGES, 0)
        validate_no_leaks(app)
        app.save(OUT_APP, garbage=4, deflate=True)
        print(f"Saved {OUT_APP.name} ({len(app)} pages, clean 4-organ Appendices S1-S2)")


if __name__ == "__main__":
    build_si_figures()
    build_appendices()
