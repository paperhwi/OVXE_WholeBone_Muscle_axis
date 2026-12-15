"""Make supporting figures from the exported atlas and cohort tables."""
import sys
import textwrap

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

from common import ROOT, RESULT, TABLES, WORKSPACE, MUSCLE, ADIPOSE, PANCREAS

sys.path.insert(0,str(WORKSPACE/".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, apply_publication_style, finalize_figure

apply_publication_style(FigureStyle(font_size=9,axes_linewidth=1.35,lang="en"))
plt.rcParams.update({"pdf.fonttype":42,"axes.labelsize":9,"xtick.labelsize":8,"ytick.labelsize":8,"axes.titleweight":"bold"})
FIG = ROOT/"figures"
GRAY="#4a5764"
TEAL="#176d77"
ORANGE="#b54d2c"

def panel(ax,label,title):
    ax.set_title(f"{label}   {title}",loc="left",fontsize=10,pad=9)

def dot(ax, accession, rows, genes, vmax, synonyms=None):
    synonyms=synonyms or {}
    raw=pd.read_csv(RESULT/f"{accession}_atlas.csv")
    data=raw.query("sample == 'all'").set_index(["cell_type","gene"])
    for j,label in enumerate(rows):
        for i,gene in enumerate(genes):
            key=(label,gene)
            if key not in data.index:
                ax.scatter(i,j,s=13,marker="x",c="#737d85",linewidth=.8)
                continue
            row=data.loc[key]
            ratio=row.pct_detected/100
            if ratio==0:
                ax.scatter(i,j,s=12,facecolors="white",edgecolors="#8b9aa4",linewidth=.75)
                continue
            shade=row.mean_log1p_cp10k if np.isfinite(row.mean_log1p_cp10k) else 0.0
            ax.scatter(i,j,s=8+92*ratio,c=[shade],cmap="Blues",vmin=0,vmax=vmax,edgecolors="#455f72",linewidths=.35)
    labels=[]
    for label in rows:
        subset=raw.loc[raw.cell_type.eq(label)&raw["sample"].eq("all")]
        if len(subset):
            labels.append(f"{synonyms.get(label,label)}  ({int(subset.iloc[0].n_profiles):,})")
        else:
            labels.append(synonyms.get(label,label))
    ax.set_yticks(range(len(rows)),labels)
    ax.set_xticks(range(len(genes)),genes,rotation=45,ha="right",rotation_mode="anchor")
    for tick in ax.get_xticklabels():
        tick.set_fontstyle("italic")
    ax.set_xlim(-.66,len(genes)-.34)
    ax.set_ylim(len(rows)-.4,-.56)
    ax.tick_params(axis="both",length=0,pad=4)
    for side in ["bottom","left"]:
        ax.spines[side].set_color("#bfc8d0")
        ax.spines[side].set_linewidth(.65)

def dot_key(fig,vmax, coords):
    x,y,w,h=coords
    ax=fig.add_axes([x,y,w,h])
    ax.set_axis_off()
    for i,pct in enumerate([0,10,50,100]):
        ax.scatter(.08+i*.15,.53,s=8+pct*.92,edgecolors="#455f72",linewidths=.65,facecolors="white" if not pct else "#81a9cd",transform=ax.transAxes)
        ax.text(.08+i*.15,.04,f"{pct}%",ha="center",va="bottom",size=8,transform=ax.transAxes)
    ax.text(.37,.97,"Profiles with detected RNA",ha="center",va="bottom",size=8,transform=ax.transAxes)
    cax=fig.add_axes([x+w*.73,y+h*.37,w*.25,.012])
    c=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,vmax),cmap="Blues"),cax=cax,orientation="horizontal")
    c.set_ticks(np.linspace(0,vmax,3))
    c.ax.tick_params(labelsize=7,length=2)
    c.ax.set_title("Mean log(1 + CP10K)",fontsize=8,pad=3)

def anchors():
    fig,axs=plt.subplots(3,1,figsize=(8.8,10.1),gridspec_kw={"height_ratios":[1.15,1,1]})
    fig.subplots_adjust(left=.26,right=.974,top=.955,bottom=.15,hspace=.61)
    panel(axs[0],"a","Uninjured mouse tibialis anterior | GSE143437 (3 libraries)")
    dot(axs[0],"GSE143437",["FAPs","Tenocytes","Mature skeletal muscle","MuSCs and progenitors","Endothelial","Smooth muscle cells"],MUSCLE,2.8, {"Mature skeletal muscle":"Mature muscle","MuSCs and progenitors":"MuSCs / progenitors"})
    rows=["adipocyte","ASPC","mesothelium","endothelial","macrophage","monocyte"]
    labels={"ASPC":"Adipose progenitors","adipocyte":"Adipocytes","mesothelium":"Mesothelium","endothelial":"Endothelium","macrophage":"Macrophages","monocyte":"Monocytes"}
    panel(axs[1],"b","Female mouse periovarian fat | GSE176171 (2 chow-fed donors)")
    genes=["Scd1" if g=="Scd" else g for g in ADIPOSE]
    dot(axs[1],"GSE176171_female",rows,genes,2.8,labels)
    panel(axs[2],"c","Female human omental fat | GSE176171 (7 donors)")
    tab=pd.read_csv(RESULT/"GSE176171_human_atlas.csv")
    displayed=[g.upper() for g in ADIPOSE if g.upper() in set(tab.gene)]
    dot(axs[2],"GSE176171_human",rows,displayed,2.8,labels)
    dot_key(fig,2.8,(.32,.025,.53,.049))
    finalize_figure(fig,str(FIG/"Figure_S12_TA_vWAT_reference"),formats=("png","pdf"),dpi=300)

def pancreatic():
    fig,axs=plt.subplots(2,1,figsize=(8.3,6.7))
    fig.subplots_adjust(left=.26,right=.96,top=.93,bottom=.24,hspace=.8)
    panel(axs[0],"a","Human pancreas | GSE84133 (4 donors)")
    panel(axs[1],"b","Non-diabetic human islet preparations | GSE86469 (5 donors)")
    dot(axs[0],"GSE84133",["Beta","Alpha","Acinar","Activated stellate","Quiescent stellate"],PANCREAS,3.5)
    dot(axs[1],"GSE86469_ND",["Beta","Alpha","Acinar","Stellate"],PANCREAS,3.5)
    dot_key(fig,3.5,(.30,.055,.60,.068))
    finalize_figure(fig,str(FIG/"Figure_S13_Pancreas_receptors"),formats=("png","pdf"),dpi=300)

def clinical():
    d=pd.read_csv(RESULT/"clinical_signature_tests.csv")
    labels=["Osteoporosis | bone","Sarcopenia | muscle (women)","Sarcopenia | muscle (men)","Severe hepatitis | sulfur / carnitine","Severe hepatitis | hepatokines","Cirrhosis | sulfur / carnitine","Cirrhosis | hepatokines"]
    fig,(ax,bx)=plt.subplots(2,1,figsize=(8.5,6.5),gridspec_kw={"height_ratios":[1.48,1]})
    fig.subplots_adjust(left=.30,right=.78,top=.93,bottom=.12,hspace=.65)
    panel(ax,"a","Human disease and rat signature direction")
    ys=np.arange(len(d))
    ax.axvline(0,color="#85949e",linestyle="--",linewidth=1)
    for i,r in d.iterrows():
        ax.errorbar(r.effect,i,xerr=[[r.effect-r.ci_low],[r.ci_high-r.effect]],fmt="o",markersize=5,color=TEAL,capsize=2,linewidth=1.25)
        ax.text(1.045,i,f"{r.n_match}/{r.n_tested:<2}       {r.q:.2f}",transform=ax.get_yaxis_transform(),ha="left",va="center",size=8)
    ax.text(1.045,-.93,"Same sign     FDR",transform=ax.get_yaxis_transform(),ha="left",va="center",size=8,weight="bold")
    ax.set_yticks(ys,labels)
    ax.set_ylim(len(d)-.45,-1.2)
    ax.set_xlabel("Case–control difference in signed mean gene z-score (95% CI)",labelpad=6)
    ax.tick_params(axis="y",length=0)
    t=pd.read_csv(RESULT/"t2d_receptor_comparison.csv")
    panel(bx,"b","Donor-level β-cell receptor estimates in type 2 diabetes")
    bx.axvline(0,color="#85949e",linestyle="--",linewidth=1)
    for r in t.query("cell_type=='beta'&gene in ['ITGAV','CAP1']").itertuples():
        i={"ITGAV":0,"CAP1":1}[r.gene] + (-.12 if r.accession=="GSE81608" else .12)
        bx.errorbar(r.effect,i,xerr=[[r.effect-r.ci_low],[r.ci_high-r.effect]],fmt="o" if r.accession=="GSE81608" else "s",label=r.accession,markersize=5,color=TEAL if r.accession=="GSE81608" else ORANGE,capsize=2,linewidth=1.2)
    h,l=bx.get_legend_handles_labels()
    by={n:x for x,n in zip(h,l)}
    bx.legend(by.values(),by.keys(),loc="upper left",bbox_to_anchor=(1.02,1.05),frameon=False,fontsize=8)
    bx.set_yticks([0,1],["ITGAV","CAP1"])
    bx.set_ylim(1.5,-.5)
    bx.tick_params(axis="y",length=0)
    bx.set_xlabel("Case–control difference in donor mean log expression (95% CI)")
    finalize_figure(fig,str(FIG/"Figure_S14_Human_benchmarks"),formats=("png","pdf"),dpi=300)

def bridge():
    fig,axs=plt.subplots(2,2,figsize=(8.3,6.15))
    fig.subplots_adjust(left=.15,right=.96,top=.92,bottom=.18,wspace=.6,hspace=.7)
    ax=axs[0,0]
    fact=pd.read_csv(next(TABLES.glob("01b_*"))).set_index("Organ").loc[["Bone","TA","vWAT","Liver"]]
    yy=np.arange(len(fact))
    panel(ax,"a","Factorial interaction")
    ax.barh(yy,fact.Pct_Union_Interaction,color=TEAL,edgecolor="black",linewidth=.8)
    ax.set_yticks(yy,fact.index)
    ax.set_ylim(3.55,-.55)
    ax.set_xlim(0,18)
    for i,r in enumerate(fact.itertuples()): ax.text(r.Pct_Union_Interaction+.35,i,f"{r.Class_Interaction}/{r.Union_AnyContrast}",va="center",size=8)
    ax.set_xlabel("Interaction DEGs / union (%)")
    ax=axs[0,1]
    panel(ax,"b","Matched-rat association screens")
    adj_labels=["Unadjusted","Clock + GR"]
    for j,(prefix,color,name) in enumerate([("02e",TEAL,"TA–liver"),("02d",ORANGE,"vWAT–liver")]):
        d=pd.read_csv(next(TABLES.glob(prefix+"_*")))
        total=[d.q_Raw.lt(.05).sum(),d.q_ClkGRAdj.lt(.05).sum()]
        ax.barh(np.arange(2)+(j-.5)*.27,total,height=.25,color=color,edgecolor="black",linewidth=.65,label=name)
        for i,n in enumerate(total): ax.text(n+.28,i+(j-.5)*.27,f"{n}/{len(d)}",va="center",size=8)
    ax.set_xlim(0,27)
    ax.set_yticks(range(2),adj_labels)
    ax.set_ylim(1.50,-.50)
    ax.set_xlabel("Pairs at FDR < 0.05")
    ax.legend(frameon=False,fontsize=8,loc="lower right")
    ax=axs[1,0]
    panel(ax,"c","Portal–central spatial gradients")
    z=pd.read_csv(next(TABLES.glob("03b_*")))
    title={"Ahsg":"Ahsg","Spp1":"Spp1","Apoe":"Apoe","Gdf2":"Gdf2"}
    symbol=next(c for c in z.columns if c in ("Rat_Symbol","Gene_Symbol"))
    rho=next(c for c in z.columns if "Spot_Spearman_rho" in c)
    data=z.set_index(symbol).reindex(title)[rho]
    ax.axvline(0,color="#717e8d",linewidth=1)
    ax.barh(np.arange(4),data,color=[TEAL if x>=0 else ORANGE for x in data],edgecolor="black",linewidth=.8)
    ax.set_yticks(range(4),title)
    ax.set_ylim(3.6,-.6)
    ax.set_xlim(-.52,.52)
    ax.set_xlabel("Spearman ρ, central → portal")
    ax=axs[1,1]
    panel(ax,"d","Liver metabolic transcripts")
    rr=pd.read_csv(next(TABLES.glob("01_Full4Organ_DESeq2_edgeR_Liver*"))).sort_values("baseMean",ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
    vals=rr.loc[["Sds","Cbs","Csad","Crat"],"OVXE_vs_SC_lfc"]
    ax.axvline(0,color="#717e8d",linewidth=1)
    ax.barh(np.arange(4),vals,color=[TEAL if x>=0 else ORANGE for x in vals],edgecolor="black",linewidth=.8)
    ax.set_yticks(range(4),vals.index)
    ax.set_ylim(3.6,-.6)
    ax.set_xlabel("OVXE vs SC, log2 fold change")
    finalize_figure(fig,str(FIG/"Figure_S15_Multi_organ_sensitivity"),formats=("png","pdf"),dpi=300)

if __name__=="__main__":
    imports={"anchors":anchors,"pancreatic":pancreatic,"clinical":clinical,"bridge":bridge}
    for key in sys.argv[1:] or imports:
        imports[key]()

