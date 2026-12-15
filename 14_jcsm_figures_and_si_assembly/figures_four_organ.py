"""Prepare figures and recalculated liver-module multiplicity for the four-organ draft."""
from io import BytesIO
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
import pymupdf as fitz
from statsmodels.stats.multitest import multipletests

WORK = Path(__file__).resolve().parent
KJH = WORK.parent
OUTPUTS = KJH.parent
FIGS = KJH / "figures"
OLD_SI = KJH / "supporting_information/Supporting Information_Figures S1-S15_KJH_2026-12-14.pdf"
LIVER_TABLES = OUTPUTS / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables"
ADD = OUTPUTS / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14/external_validation"
sys.path.insert(0,str(OUTPUTS.parent / ".agents/skills/scientific-figure-making/scripts"))
sys.path.insert(0,str(KJH / "analysis_postn_single_nucleus_2026-12-14"))
sys.path.insert(0,str(ADD / "scripts"))
from figures4papers_style import FigureStyle, apply_publication_style, despine
from build_kjh_postn_figures import relabel, label_runs
from make_figures import dot, dot_key, panel
from common import MUSCLE, ADIPOSE

BLUE = "#2c6b9f"
RED = "#a83c3c"
TEAL = "#337d84"
GRAY = "#536475"

def figure(width, height):
    return plt.figure(figsize=(width/72,height/72),facecolor="white")

def vector(fig):
    with BytesIO() as mem:
        fig.savefig(mem,format="pdf",facecolor="white")
        plt.close(fig)
        return fitz.open(stream=mem.getvalue(),filetype="pdf")

def erase(page, rects, remove_art=False, fill=None):
    for rect in rects:
        page.add_redact_annot(fitz.Rect(rect),fill=fill,cross_out=False)
    page.apply_redactions(images=2 if remove_art else 0,
                          graphics=2 if remove_art else 0,text=0)

def save_new(pdf, path):
    pdf.save(path,garbage=4,deflate=True)

def build_fig1():
    out=FIGS/"Fig1_KJH_2026-12-14_FourOrgan.pdf"
    with fitz.open(FIGS/"source_pdf/Fig1.pdf") as doc:
        pg=doc[0]
        relabel(pg,[("Liver & pancreas histology","Liver histology")])
        target,=[span for span in label_runs(pg) if "Pancreas insulin/glucagon" in span["text"]]
        erase(pg,[fitz.Rect(target["bbox"])+(-.15,.12,.15,-.12)])
        save_new(doc,out)
    return out

def blood_chart():
    src=pd.read_csv(next(LIVER_TABLES.glob("05d_*")))
    organs=["Liver","Gastroc","Soleus","iWAT","BAT","EDL","TA","Femoral"]
    data=src.loc[src.Contrast.eq("OVXE_vs_OVXC") & src.Organ.isin(organs)].set_index("Organ").loc[organs]
    assert data.Spearman_vs_Blood.is_monotonic_decreasing
    data.to_csv(WORK/"Fig8_Tissue_vs_Serum_Rat.csv")
    f=figure(241,105)
    ax=f.add_axes([.19,.25,.79,.62])
    y=np.arange(len(data))
    ax.barh(y,data.Spearman_vs_Blood,color=[RED]+[BLUE]*7,height=.64,edgecolor="black",linewidth=.65)
    for i,(_,r) in enumerate(data.iterrows()):
        p=r.p_vs_Blood
        stars="***" if p<.001 else "**" if p<.01 else "*" if p<.05 else " ns"
        ax.text(r.Spearman_vs_Blood+.013,i,f"+{r.Spearman_vs_Blood:.2f}{stars}",
                fontsize=6.9,va="center",fontweight="bold" if i==0 else "normal")
    ax.set(yticks=y,yticklabels=organs,xlim=(0,.65),xticks=np.arange(0,.7,.1),ylim=(7.6,-.55))
    ax.tick_params(axis="both",labelsize=7.1,pad=2,length=2,width=.7)
    ax.set_xlabel("Tissue–serum ρ (OVXE/OVXC)",fontsize=8.2,fontweight="bold",labelpad=2)
    f.text(.03,.91,"d",fontsize=11,fontweight="bold")
    f.text(.19,.91,"Tissue–serum metabolite concordance",fontsize=9.2,fontweight="bold")
    despine(ax)
    return vector(f)

def build_fig8():
    out=FIGS/"Fig8_KJH_2026-12-14_FourOrgan.pdf"
    with fitz.open(FIGS/"source_pdf/Fig8.pdf") as original,blood_chart() as new,fitz.open() as doc:
        source=original[0]
        upper_d=fitz.Rect(250,183,source.rect.width,290)
        erase(source,[upper_d,(0,411,source.rect.width,source.rect.height)],True)
        pg=doc.new_page(width=source.rect.width,height=412)
        pg.show_pdf_page(pg.rect,original,0,clip=pg.rect)
        pg.show_pdf_page(upper_d,new,0)
        save_new(doc,out)
    return out

def liver_module_results():
    all_pairs=pd.read_csv(next(LIVER_TABLES.glob("01c_*")))
    keep=["Liv_Zone1_Periportal","Liv_Zone3_Pericentral","Liv_AA_Urea_Catabolism",
          "Liv_DNL_Steatosis","Liv_ECM_HSC_Integrin","Liv_ER_UPR_Proteostasis","Liv_GH_ER_Klb_WntReceptors"]
    new=all_pairs.loc[all_pairs.Liver_Module_NoLR.isin(keep)].copy()
    assert len(new)==231 and new.Liver_Module_NoLR.nunique()==7
    for model in ("LocClk","WithinGrp"):
        assert new[f"{model}_p"].notna().all()
        new[f"{model}_BH_q_four_organ"]=multipletests(new[f"{model}_p"],method="fdr_bh")[1]
    assert (new.LocClk_BH_q_four_organ<.05).sum()==4
    assert (new.WithinGrp_BH_q_four_organ<.05).sum()==0
    new[["Bone_Ligand","Liver_Module_NoLR","LocClk_r","LocClk_p","LocClk_BH_q_four_organ",
         "WithinGrp_r","WithinGrp_p","WithinGrp_BH_q_four_organ"]].to_csv(WORK/"S5c_Bone_Liver_Module_231_tests.csv",index=False)
    return new

def liver_heatmap(pairs):
    modules={
        "Liv_Zone1_Periportal":"Periportal",
        "Liv_Zone3_Pericentral":"Pericentral",
        "Liv_AA_Urea_Catabolism":"AA / urea",
        "Liv_DNL_Steatosis":"Lipogenesis",
        "Liv_ECM_HSC_Integrin":"ECM / HSC",
        "Liv_ER_UPR_Proteostasis":"ER / UPR",
        "Liv_GH_ER_Klb_WntReceptors":"GH / ER / KLB",
    }
    labels=["Postn","Cpxm1","Col12a1","Igsf10","Htra1","Wnt16","Mmp3","Serpine1","Dkk3",
            "Gdf10","Sema3g","Col2a1","Igfbp2","Pappa2"]
    a=pairs.set_index(["Bone_Ligand","Liver_Module_NoLR"])
    r=a.LocClk_r.unstack().loc[labels,list(modules)]
    q=a.LocClk_BH_q_four_organ.unstack().loc[labels,list(modules)]
    fig=figure(520,389)
    ax=fig.add_axes([.14,.12,.74,.80])
    view=ax.imshow(r,cmap="RdBu_r",vmin=-1,vmax=1,aspect="auto",interpolation="nearest")
    ax.set_yticks(range(len(r)),r.index,fontsize=8,fontstyle="italic")
    ax.set_xticks(range(len(modules)),list(modules.values()),fontsize=7.2)
    ax.tick_params(length=2,pad=3)
    for i in range(len(r)):
        for j in range(len(modules)):
            cell=r.iat[i,j]
            ax.text(j,i,f"{cell:+.2f}"+("*" if q.iat[i,j]<.05 else ""),fontsize=7.4,ha="center",va="center",
                    color="white" if abs(cell)>.64 else "#192028")
    cax=fig.add_axes([.90,.12,.027,.80])
    cbar=fig.colorbar(view,cax=cax,ticks=[-1,-.5,0,.5,1])
    cbar.ax.tick_params(labelsize=7.5)
    cbar.set_label("Partial Pearson r",fontsize=8)
    fig.text(.015,.96,"c",fontsize=13,fontweight="bold")
    fig.text(.14,.96,"Bone ligands and liver modules in matched rats (n = 9)",fontsize=10,fontweight="bold")
    fig.text(.14,.035,"Local expression and clock adjustment. * BH FDR < 0.05 across 231 tests.",fontsize=8.0,color=GRAY)
    return vector(fig)

def build_s5(doc,index,pairs):
    with fitz.open(OLD_SI) as source, liver_heatmap(pairs) as chart:
        original=source[index]
        excluded=[fitz.Rect(s["bbox"]) for s in label_runs(original) if "Pancreas" in s["text"]]
        assert len(excluded)==1
        erase(original,excluded)
        w,h=original.rect.width,original.rect.height
        doc.delete_page(index)
        page=doc.new_page(pno=index,width=w,height=h)
        for clip in [fitz.Rect(0,0,w,447),fitz.Rect(544,447,w,h)]:
            page.show_pdf_page(clip,source,index,clip=clip)
        page.show_pdf_page(fitz.Rect(7,455,535,850),chart,0)

def audit_metabolites():
    ranges=pd.read_csv(OUTPUTS/"Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/Blood630_analytical_limits.csv")
    qc=pd.read_csv(OUTPUTS/"MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/01_Metabolomics_44Sample_QC_and_ClassTotals.csv")
    cat=[
        ("4/4 within stated limits","4/4 within LLOQ–ULOQ",TEAL),
        ("4/4 above LLOQ; ULOQ exceeded","4/4 ≥ LLOQ, with > ULOQ","#b88728"),
        ("4/4 above LOD; quantitation limited","4/4 ≥ LOD, quantitation limited",BLUE),
        ("2–3 above LOD","2–3 ≥ LOD","#9eb9cb"),
        ("0–1 above LOD","0–1 ≥ LOD","#d99896"),
        ("Not validated","Not analytically validated","#adadad"),
    ]
    counts=ranges.Blood_QuantStatus.value_counts()
    seq=[counts[key] for key,_,_ in cat]
    assert sum(seq)==630 and seq[0]==60
    f=figure(820,508)
    a=f.add_axes([.202,.46,.267,.440])
    b=f.add_axes([.642,.46,.328,.44])
    a.barh(range(len(cat)),seq,color=[t[2] for t in cat],edgecolor="black",linewidth=.8,height=.66)
    a.set(yticks=list(range(len(cat))),yticklabels=[c[1] for c in cat],ylim=(5.55,-.55),xlim=(0,294))
    for i,n in enumerate(seq):
        a.text(n+5,i,f"{n} ({n/630:.1%})",fontsize=9.1,va="center")
    a.set_xlabel("Serum analytes (total = 630)",fontsize=9.5,labelpad=7)
    a.tick_params(labelsize=9.2)
    data=qc.loc[qc.Tissue.isin(["Fat","iWAT","BAT"])].sort_values("Anserine_uM",ascending=False)
    numbers=data.Anserine_uM.to_numpy()
    xs=np.log10(numbers+0.1)
    assert len(data)==12
    b.barh(range(len(xs)),xs,color=[RED if v>100 else "#b88728" if v>15 else TEAL for v in numbers],
           edgecolor="black",linewidth=.8,height=.7)
    b.set(yticks=list(range(len(data))),yticklabels=data.Standard_ID,ylim=(len(data)-.4,-.55),xlim=(-1.05,3.45))
    for i,(x,n) in enumerate(zip(xs,numbers)):
        if n>15:
            b.text(x+.04,i,f"{n:.1f} μM"+(" excluded" if n>100 else ""),fontsize=8.8,va="center",
                   bbox={"facecolor":"white","edgecolor":"none","pad":.35},zorder=4)
    for threshold,color in [(15.1,"#a07210"),(100.1,RED)]:
        b.axvline(np.log10(threshold),color=color,linestyle="--",linewidth=.8)
    b.set_xlabel("log10(anserine concentration in μM + 0.1)",fontsize=9.5,labelpad=7)
    b.tick_params(labelsize=9.2)
    for ax in [a,b]:
        despine(ax)
    f.text(.025,.944,"a",fontsize=13,fontweight="bold")
    f.text(.202,.944,"Analytical range of serum metabolites",fontsize=11,fontweight="bold")
    f.text(.512,.944,"b",fontsize=13,fontweight="bold")
    f.text(.642,.944,"Adipose specimen carry-over audit",fontsize=11,fontweight="bold")
    f.text(.025,.305,"c",fontsize=13,fontweight="bold")
    f.text(.202,.305,"Selected quantification decisions",fontsize=11,fontweight="bold")
    entries=[
        ("Serum homoarginine","SC 13.7 and SE 10.9 μM exceeded the ULOQ (8.75 μM). OVXE/SC fold change was withheld."),
        ("Serum acetylcarnitine","OVXE 0.030 μM fell below the LOD (0.044 μM). C2-based ratios were withheld."),
        ("Serum ceramides","SC Cer(18:0) and OVXC Cer(16:0) fell below the LOD. Affected contrasts were withheld."),
        ("BAT kynurenine","SC and OVXE fell below the LLOQ (1.0 μM). Liver OVXE fell below the LOD."),
        ("In-range serum examples","Kynurenine (1.89 to 5.38 μM, SC to OVXE) and five conjugated bile acids shown in Fig. 6a."),
    ]
    for i,(lab,desc) in enumerate(entries):
        y=.254-i*.043
        f.text(.202,y,lab,fontsize=9.3,fontweight="bold",va="center")
        f.text(.365,y,desc,fontsize=9.1,va="center")
    return vector(f)

def rodent_atlas():
    fig,axs=plt.subplots(2,1,figsize=(8.55,6.65))
    fig.subplots_adjust(left=.244,right=.985,top=.946,bottom=.215,hspace=.66)
    panel(axs[0],"a","Uninjured mouse tibialis anterior (GSE143437, 3 libraries)")
    muscle=["FAPs","Tenocytes","Mature skeletal muscle","MuSCs and progenitors","Endothelial","Smooth muscle cells"]
    dot(axs[0],"GSE143437",muscle,MUSCLE,2.8,
        {"Mature skeletal muscle":"Mature muscle","MuSCs and progenitors":"MuSCs / progenitors"})
    panel(axs[1],"b","Female mouse periovarian fat (GSE176171, 2 chow-fed donors)")
    adip=["adipocyte","ASPC","mesothelium","endothelial","macrophage","monocyte"]
    dot(axs[1],"GSE176171_female",adip,["Scd1" if g=="Scd" else g for g in ADIPOSE],2.8,
        {"ASPC":"Adipose progenitors","adipocyte":"Adipocytes","mesothelium":"Mesothelium",
         "endothelial":"Endothelium","macrophage":"Macrophages","monocyte":"Monocytes"})
    dot_key(fig,2.8,(.28,.055,.60,.068))
    return vector(fig)

if __name__=="__main__":
    apply_publication_style(FigureStyle(font_size=9,axes_linewidth=1,lang="en"))
    mpl.rcParams.update({"pdf.fonttype":42,"mathtext.fontset":"dejavusans"})
    print(build_fig1())
    print(build_fig8())
    pairs=liver_module_results()
    print("Restricted tests",len(pairs),"significant",sum(pairs.LocClk_BH_q_four_organ<.05))

