"""Assemble the supplementary figures and methods for the four-organ KJH draft."""
from html import escape
from pathlib import Path
import re

import matplotlib as mpl
import pymupdf as fitz

from figures_four_organ import (WORK, KJH, OLD_SI, apply_publication_style, FigureStyle,
                              erase, relabel, label_runs, save_new, rodent_atlas,
                              audit_metabolites, liver_module_results, build_s5)

SUPP = KJH / "supporting_information"
FIGURES = SUPP / "Supporting Information_Figures S1-S13_KJH_2026-12-14_FourOrgan.pdf"
S1 = WORK / "Supporting Information_Appendix S1_KJH_2026-12-14_FourOrgan.pdf"
S2 = WORK / "Supporting Information_Appendix S2_KJH_2026-12-14_FourOrgan.pdf"
INK=(.10,.16,.22)
SOURCE_INK=(.21,.27,.32)
TITLES=[
    "Whole-bone differential expression and four-week ovariectomy single-cell analysis",
    "Osteoclast lineage specificity, matched comparison and stepwise gene profiles",
    "Bone ligand candidates and tibialis anterior stromal marker analyses",
    "Functional programmes and shared gene responses across five hindlimb muscles",
    "Bone ligand candidates, matched liver expression and hepatic pathway enrichment",
    "Germline SNP identity verification and within-animal circadian synchrony",
    "Differential expression sensitivity, liver donor de-duplication and sample quality control",
    "Correlation-aware gene-set tests and matched four-organ sensitivity analyses",
    "Serum analytical ranges, adipose specimen quality and quantification decisions",
    "Comparison with rodent natural-ageing transcriptomes (GSE132040)",
    "Postn and candidate response genes in skeletal-muscle cell populations",
    "Rodent tibialis anterior and visceral adipose single-cell references",
    "Four-organ factorial and inter-organ sensitivity analyses",
]
S5_TEXT = [
    "(a) Mean abundance of the 33 whole-bone factors in bone and liver. Twenty-eight met the bone-to-liver enrichment threshold of 1.5-fold.",
    "(b) Signed liver NicheNet enrichment for selected bone ligands across contrasts and sample sets. Periostin targets showed a nominal contrast-specific pattern and passed the adjusted Mann–Whitney test in the primary OVXE versus SC comparison (FDR = 0.044).",
    "(c) Nine SNP-matched rats (SC 3, SE 3, OVXC 1, OVXE 2). The plot shows selected bone ligands across seven hepatic modules. Associations adjust for liver expression of the candidate ligand where detectable and for circadian variation. Benjamini–Hochberg correction across 231 pairs yielded four at FDR < 0.05. No pair met this threshold with within-group adjustment. AA, amino acids. HSC, hepatic stellate cells. UPR, unfolded protein response. GH, growth hormone. ER in the GH/ER/KLB module, oestrogen receptor. ER in the UPR module, endoplasmic reticulum.",
    "(d) KEGG and Reactome over-representation among 31 liver OVXE differentially expressed genes selected through gene-level bone–liver correlations.",
]
S9_TEXT=[
    "(a) Analytical-range classification for 630 targeted serum analytes. Sixty were quantifiable within the lower and upper limits of quantification in all four groups.",
    "(b) Anserine as a skeletal-muscle carry-over marker in adipose samples. OVXE_399_Fat (245.0 μM) was excluded. The audit flagged OVXC inguinal white adipose (74.8 μM) and SE and OVXC brown adipose (36.6 and 35.4 μM).",
    "(c) Examples of quantification decisions for selected analytes. LOD, limit of detection. LLOQ and ULOQ, lower and upper limits of quantification. Concentration data in the exploratory cohort are descriptive (one rat per group).",
]
S12_TEXT=[
    "(a) Author-labelled cells from three uninjured mouse tibialis anterior libraries (GSE143437). (b) Periovarian adipose nuclei from two chow-fed female mice (GSE176171). Parentheses indicate the number of profiles per plotted population.",
    "Dot area denotes the proportion with non-zero counts. Colour denotes the mean of log(1 + counts per 10,000) across all profiles, including zeros. Open circles indicate zero detection and crosses indicate unavailable features. Rat Scd corresponds to mouse Scd1. FAP, fibro-adipogenic progenitor. MuSC, muscle stem cell. ASPC, adipose stem and progenitor cell.",
]

def box(pg, rect, words, size=10.6):
    style=f"p{{font-family:serif;font-size:{size}pt;line-height:1.36;margin:0 0 8pt 0}}"
    html="".join(f"<p>{escape(p)}</p>" for p in words)
    spare,scale=pg.insert_htmlbox(rect,html,css=style,scale_low=1)
    assert spare>=0 and scale==1,(spare,scale,words[0][:70])

def title(pg, title, y=68, size=13):
    remainder=pg.insert_textbox(fitz.Rect(58,y,pg.rect.width-57,y+53),title,fontsize=size,fontname="hebo",color=INK)
    assert remainder>=0

def footer(pg,num):
    y=pg.rect.height-33
    pg.insert_text((58,y),"Supporting Information",fontsize=8,fontname="helv",color=SOURCE_INK)
    pg.insert_text((pg.rect.width-65,y),str(num),fontsize=8,fontname="helv",color=SOURCE_INK)

def new_page(doc):
    return doc.new_page(width=595.28,height=841.89)

def caption_at(doc,index,number,paragraphs):
    doc.delete_page(index)
    pg=doc.new_page(pno=index,width=595.28,height=841.89)
    title(pg,f"Supporting Information Figure S{number}. {TITLES[number-1]}")
    box(pg,fitz.Rect(58,125,537,769),paragraphs)
    footer(pg,index+1)

def patch_cover(pg):
    erase(pg,[(60,190,550,720)],fill=(1,1,1))
    title(pg,"Supporting Information Figures S1–S13",194)
    for i,name in enumerate(TITLES,1):
        pg.insert_text((59,225+(i-1)*23),f"Figure S{i}. {name}.",fontsize=9.6,fontname="helv",color=INK)

def build_support():
    with fitz.open(OLD_SI) as original, fitz.open() as result:
        result.insert_pdf(original,from_page=0,to_page=22)
        patch_cover(result[0])
        caption_at(result,9,5,S5_TEXT)
        build_s5(result,10,liver_module_results())
        q=result[14]
        rects=[fitz.Rect(s["bbox"])+(-.08,.15,.08,-.15) for s in label_runs(q) if
               "R21 Pancreas RNA" in s["text"] or "Excluded from RNA analysis (RIN" in s["text"]]
        assert len(rects)>=1
        erase(q,rects)
        # The ledger's scope is the retained samples.
        relabel(q,[("Forensic Cohort Audit & Sample-Exclusion Ledger","Cohort audit and sample exclusions")])
        caption_at(result,17,9,S9_TEXT)
        result.delete_page(18)
        art=result.new_page(pno=18,width=820,height=508)
        with audit_metabolites() as audit:
            art.show_pdf_page(art.rect,audit,0)
        pg=new_page(result)
        title(pg,f"Figure S12. {TITLES[11]}",50)
        with rodent_atlas() as atlas:
            pg.show_pdf_page(fitz.Rect(48,102,548,588),atlas,0)
        box(pg,fitz.Rect(59,624,535,796),S12_TEXT,10.1)
        footer(pg,len(result))

        result.insert_pdf(original,from_page=26,to_page=26)
        pg=result[-1]
        relabel(pg,[("Figure S15. Four-organ factorial and inter-organ sensitivity analyses",
                     "Figure S13. Four-organ factorial and inter-organ sensitivity analyses")])
        erase(pg,[(524,798,557,817)],fill=(1,1,1))
        pg.insert_text((528,809),str(len(result)),fontsize=8,fontname="helv",color=SOURCE_INK)
        assert len(result)==25
        validate(result)
        save_new(result,FIGURES)

S1_PAGES=[
    ("Study design and technical sensitivity",[
        ("Animal model and sample identity",
         "Female Sprague–Dawley rats underwent bilateral ovariectomy (OVX) or sham surgery (S) and received an ethanol liquid diet (E) or an isocaloric pair-fed control diet (C), yielding SC, SE, OVXC and OVXE. The replicated RNA-seq cohorts included whole bone, tibialis anterior (TA) and liver at three libraries per group. Two liver libraries came from one OVXC rat, yielding 11 unique liver rats. After quality control, visceral white adipose tissue (vWAT) included eight rats (SC 3, SE 1, OVXC 2, OVXE 2)."),
        ("Cohorts and quality control",
         "Genotype concordance across 92 archived alignments was assessed in the initial identity audit (Supporting Information Figure S6). Three vWAT libraries with muscle carry-over and the mislabelled vWAT 5F2-27 library were excluded. The R21 exploratory cohort supplied selected skeletal-muscle, adipose, liver and serum profiles (one rat per group). Swapped or mixed tissue libraries were excluded from the analyses that required correct identity. The 21-day M-CSF/RANKL osteoclast cultures used one marrow donor per group and were treated as descriptive. Archival osteoclast and TRAP files with unresolved animal labels were excluded."),
        ("Differential expression",
         "DESeq2 used Wald tests with Benjamini–Hochberg adjustment, and independent filtering was disabled in the primary comparison. Whole-bone models included the skeletal-muscle carry-over covariate (muscle133_z). The models represented ovariectomy, ethanol and their interaction. EdgeR quasi-likelihood provided a small-sample sensitivity analysis. Liver analyses compared 12 libraries, 11 unique rats after merging duplicate libraries, and the clean set of 10 rats. Low-count genes were indicated where relevant (Supporting Information Figure S7)."),
        ("Rodent natural-ageing comparison",
         "Whole-bone, TA, adipose and liver transcript changes were compared with published rodent natural-ageing RNA-seq (GSE132040) by feature-wise Spearman correlation, directional agreement and limma-voom/camera tests across 32 ageing and senescence sets (Supporting Information Figure S10)."),
    ]),
    ("Cell references, ligand screens and targeted metabolomics",[
        ("Bone and liver references",
         "The 33 secreted candidates and all 244 whole-bone differentially expressed genes were mapped across five public rodent bone and marrow single-cell or single-nucleus atlases (57,994 profiles). Fisher's exact test assessed lineage enrichment. Pseudobulk profiles of rat femoral osteoclasts from GSE343407 were used to benchmark cultured osteoclasts across lineage-specific genes and functional modules. Receptor transcripts for candidate hepatokines were mapped across five rodent bone references (Fig. 8b)."),
        ("Spatial mapping",
         "Four 10x Visium mouse liver sections (GSE192741, 7,187 spots) provided 20 periportal and 20 pericentral reference genes. The analyses used zone scores, polarity, and leave-one-gene-out gradients across nine lobular layers. Rat liver bulk data were analysed separately with expression-based gene sets and two-way ANOVA on organ-level scores (Fig. 7)."),
        ("NicheNet and paired tissue analyses",
         "Liver and TA signed NicheNet screens used 24 testable bone ligands. TA Gene Ontology over-representation used 7,305 terms. Camera accounted for gene correlations in sets covering adipose mass, TA stromal profiles and liver metabolic and cellular programmes. TA stromal expression was expressed relative to the mean of log2 Pdgfra, Cd34 and Dcn. SNP-confirmed partial correlations used paired bone–TA (n = 10) and bone–liver (n = 9) expression with local ligand adjustment, circadian adjustment where indicated, and sensitivity to leave-one-out and treatment-group adjustment. The common four-organ analysis used six matched rats (Supporting Information Figure S8d)."),
        ("Metabolomics",
         "The Biocrates MxP Quant 500 platform measured 630 targeted metabolites. Serum, five hindlimb muscles, selected adipose depots and liver were profiled in the exploratory R21 cohort (one animal per group). Fold changes were withheld when analytical limits or validation criteria were violated. Anserine and carnosine informed the adipose muscle carry-over assessment. The OVXE R21 Fat 399-F-2 sample was excluded (anserine 245 μM)."),
    ]),
]

S2_PAGES=[
    ("Additional rodent analyses",[
        ("Skeletal muscle and adipose reference profiles",
         "We extracted author-labelled profiles from three uninjured mouse tibialis anterior libraries (GSE143437) [23] and chow-fed mouse visceral adipose nuclei (GSE176171) [24]. Periovarian adipose nuclei from two female mice were the primary displayed reference. Male epididymal nuclei were evaluated as a sensitivity check. Detection was defined as a non-zero transcript count. Mean log(1 + counts per 10,000) included profiles with zero counts. Per-donor and per-library quantities were measured for descriptive comparison. Co-detection refers to transcript detection in the same cell."),
        ("Four-organ factorial analysis",
         "An edgeR expression filter was applied within each organ before fitting DESeq2 and edgeR models for four simple contrasts and the OVX-by-ethanol interaction (12 bone, 12 TA, eight vWAT and 11 liver rats). Limma-voom/camera tested systemic and cellular expression programmes. The numbers of interaction differentially expressed genes relative to each contrast union were 26/472 for bone, 7/1,119 for TA, 50/356 for vWAT and 4/1,875 for liver (Supporting Information Figure S13a)."),
        ("Spatial and matched-tissue sensitivity",
         "Visium spot gradients were pooled across four reference sections and matched to 10,002 rat liver orthologues. The 507 periportal genes averaged +0.127 log2 fold change in OVXE versus SC and the 940 pericentral genes averaged +0.059 (feature-wise P = 0.011). Ahsg and Spp1 showed portal gradients, and Apoe and Gdf2 showed central gradients. TA–liver and vWAT–liver correlations were screened before and after adjustment for a target glucocorticoid-response expression score and a circadian expression score. Twenty of 80 TA–liver pairs passed FDR < 0.05 unadjusted and zero did after both scores were included. No vWAT–liver pair passed in any model (72 tests across seven rats)."),
        ("Matched bone–liver module family",
         "Benjamini–Hochberg correction was applied to the retained 33 bone ligands across seven liver-expression modules (231 tests, nine matched rats). Four associations met FDR < 0.05 after local ligand-expression and clock adjustment: Cpxm1, Postn and Igsf10 with the periportal module, and Htra1 with amino acid and urea metabolism. Zero of 231 met that threshold with within-group adjustment (Supporting Information Figure S5c)."),
    ]),
    ("Additional results and planned validation",[
        ("Cell-type localisation",
         "In the uninjured mouse TA reference (7,028 cells), Col6a6 detection was 12.9% in FAPs, 0.5% in tenocytes and 0.9% in mature skeletal muscle. Sfrp2 was detected in 4.5%, 15.4% and 0.4%, respectively. FAPs co-detected Itgav with Itgb5 in 12.5% and Itgb3 in 3.0%. In the female periovarian reference, Scd1, Fasn and Retn were detected in 60.1%, 30.3% and 66.8% of 7,391 adipocyte nuclei. Fkbp5 was detected in 27.5% of adipose progenitors, 22.4% of macrophages and 3.7% of adipocytes. Zbtb16 was detected in 92.0% of adipocytes."),
        ("Planned validation",
         "Figure 1 outlines the planned rat phenotyping. Planned steps include distal-femur micro-CT and H&E/TRAP staining, muscle histology and fibre typing, adiposity and adipocyte morphometry, and liver lipid, fibrosis and zonal staining. Circulating protein assays will evaluate selected bone- and liver-derived factors and adiponectin isoforms. Osteoclast differentiation, resorption and MHC class II flow cytometry are planned in replicated cultures. TA FAP and satellite-cell counts, sorted-cell expression and replicated muscle LC-MS/MS are planned. Body weight, glucose and insulin tolerance, and serum biochemical measures will support assessment of whole-animal metabolic status."),
        ("Experimental unit and reporting",
         "Each rat is a biological replicate (planned sample sizes pending). Quantitative endpoints will use two-way factorial analysis of ovariectomy and ethanol with multiplicity control, and will report uncertainty intervals. The preliminary adipose mass and adiponectin observations await quantitative verification."),
    ]),
]

def append_pdf(output,number,pages,page_offset=0):
    with fitz.open() as doc:
        for heading,groups in pages:
            pg=new_page(doc)
            title(pg,f"Supporting Information Appendix {number}",49,15)
            title(pg,heading,83,12)
            html="".join(f"<h3>{escape(sub)}</h3><p>{escape(text)}</p>" for sub,text in groups)
            css="h3{font-family:sans-serif;font-size:10.5pt;line-height:1.25;margin:8pt 0 4pt 0} p{font-family:serif;font-size:10.6pt;line-height:1.36;margin:0 0 9pt 0}"
            rest,scale=pg.insert_htmlbox(fitz.Rect(58,112,536,779),html,css=css,scale_low=1)
            assert rest>=0 and scale==1,(heading,rest,scale)
            footer(pg,page_offset+len(doc))
        validate(doc)
        save_new(doc,output)

def validate(doc):
    exclusion=re.compile(r"pancrea|\bislets?\b|\bhuman\b|\bclinical\b|GSE(?:84133|86469|230665|226151|111016|143318|81608)",re.I)
    hits={i+1:exclusion.findall(p.get_text()) for i,p in enumerate(doc) if exclusion.search(p.get_text())}
    assert not hits,hits

if __name__=="__main__":
    apply_publication_style(FigureStyle(font_size=9,axes_linewidth=1,lang="en"))
    mpl.rcParams.update({"pdf.fonttype":42,"mathtext.fontset":"dejavusans"})
    build_support()
    append_pdf(S1,"S1",S1_PAGES)
    append_pdf(S2,"S2",S2_PAGES,page_offset=len(S1_PAGES))
    with fitz.open() as appendix, fitz.open(S1) as s1, fitz.open(S2) as s2:
        appendix.insert_pdf(s1)
        appendix.insert_pdf(s2)
        combined=SUPP/"Supporting Information_Appendices S1-S2_KJH_2026-12-14_FourOrgan.pdf"
        save_new(appendix,combined)
    print(FIGURES,combined,sep="\n")
