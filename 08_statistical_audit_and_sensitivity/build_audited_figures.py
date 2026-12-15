
"""Render revised magazine figures and companion panels using the original house style."""
from pathlib import Path
import os
import re
import sys
from textwrap import fill

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from matplotlib.text import Text
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

REV = Path(__file__).resolve().parents[1]
ORIGINAL = REV.parent
AXIS = ORIGINAL.parent / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09/tables"
SUPP = REV / "supplementary"
FIG = REV / "figures"
PANELS = REV / "analysis/panels"
PANELS.mkdir(exist_ok=True)
sys.path.insert(0,str(ORIGINAL.parents[1] / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, add_panel_label, apply_publication_style, despine, finalize_figure

STEMS = [
    "Fig1_Planned_Tissue_Phenotyping",
    "Fig2_WholeBone_and_Cultured_Osteoclasts",
    "Fig3_Bone_TA_Expression_Associations",
    "Fig4_FiveMuscle_RNA_and_Traits",
    "Fig5_Muscle_Serum_Metabolite_Profiles",
    "Fig6_Adipose_and_CrossTissue_Profiles",
    "Fig7_Serum_Limits_Metabolites_and_vWAT_CAMERA",
    "Fig8_TA_Ligand_Screens_and_Matched_Associations",
]
BLUE = PALETTE["blue_main"]
GREEN = PALETTE["teal"]
RED = PALETTE["red_strong"]
GRAY = PALETTE["neutral_dark"]
AMBER = "#9A6700"
MODEL6 = [
    ("Expression by tissue", "Primary DESeq2 DEGs: whole bone 244, TA 931, vWAT 213 (edgeR QL sensitivity ρ = 0.991–0.9998; full counts in Supplement). vWAT CAMERA: 0/14 after BH."),
    ("Serum and tissue profiles", "One animal per group. Serum (60/630 in range) and tissue ranks are descriptive; values outside LOD/LLOQ/ULOQ or carrying purity flags are marked."),
    ("Candidate links", "Kynurenine (replicated Liver Afmid/Kmo/Haao↑ vs TA KAT↓), conjugated bile acids and TA-enriched RNAs warrant follow-up. Origin, flux and mediation remain unresolved."),
]
MODEL8 = [
    ("TA RNA candidate screen", "18/68 TA-enriched candidates by the 4-organ TPM rule (67/68 OVXE/SC BH; 39/47 Class 3 have vWAT > TA). Follow-up protein assays are required."),
    ("Adipose target-set screens", "0 ligand sets passed BH with correlation-aware vWAT testing (Fndc5 p = .021, q = .138). R21 iWAT/BAT screens are gene-rank only (n = 1/group)."),
    ("Matched animals", "0/96 local-screen BH hits per family; 0/20 conditional n = 7 hits (lowest q = .0554) and 0/24 common n = 6 pre-specified hits (lowest q = .110). Organ dominance unresolved."),
]
pending6 = [
    ("Serum proteins (ELISA)", "Candidate adipokines (PAI-1 in plasma, resistin, insulin) and TA-enriched myokines (FNDC5/irisin, NPPC/CNP, FGF13)."),
    ("Targeted LC–MS/MS", "In-range replicated assays for kynurenine, kynurenic acid, diluted homoarginine (>ULOQ in SC/SE) and conjugated bile acids."),
    ("Study design & reporting", "Pre-specify primary endpoint, meaningful effect, variance and attrition; report individual animals and matrix-specific assay limits."),
]

# Keep the existing matplotlib figures for panels whose data/geometry were unaffected.
def record_label(ax, label, *args, extra_axes=None, **kwargs):
    start = len(ax.texts)
    add_panel_label(ax,label,*args, **kwargs)
    ax._revision_label = (label,list(ax.texts[start:]), list(extra_axes or []))


def write_figure(fig, number):
    for artist in fig.findobj(match=Text):
        if any(char in artist.get_text() for char in "₀₁₂₃₄₅₆₇₈₉⁻⁰¹²³⁴⁵⁶⁷⁸⁹"):
            artist.set_fontfamily("DejaVu Sans")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        if not hasattr(ax,"_revision_label"):
            continue
        label, text, extra_axes = ax._revision_label
        relatives = {ax} | set(extra_axes)
        for other in fig.axes:
            colorbar = getattr(other, "_colorbar", None)
            if colorbar is not None and getattr(colorbar.mappable, "axes", None) in relatives:
                relatives.add(other)
        for t in text:
            t.set_visible(False)
        boxes = [a.get_tightbbox(renderer) for a in relatives]
        bbox = Bbox.union([b for b in boxes if b is not None]).transformed(fig.dpi_scale_trans.inverted())
        # Save only the selected axis and its related colorbar/subpanels so neighboring labels never bleed into a panel.
        other_axes = [a for a in fig.axes if a not in relatives and a.get_visible()]
        others = [t for t in fig.texts if t.get_visible()]
        for item in other_axes + others:
            item.set_visible(False)
        fig.savefig(PANELS / f"Fig{number}_{label}.png", dpi=300, bbox_inches=bbox.padded(.10), facecolor="white")
        for item in other_axes + others + text:
            item.set_visible(True)
    finalize_figure(fig, FIG / STEMS[number - 1], formats=("png","pdf"), dpi=300)


def source_table(prefix):
    return pd.read_csv(next(AXIS.glob(prefix + "*")))


def supp(name):
    return pd.read_csv(SUPP / (name + ".csv"))


def replace(src, pairs):
    for a,b in pairs:
        if a not in src:
            raise ValueError("Legacy figure source drift: " + a)
        src = src.replace(a,b)
    return src


def load_early():
    p = ORIGINAL / "generate_highdensity_audited_6_figures_2026_12_08.py"
    src = p.read_text(encoding="utf-8-sig")
    src = replace(src, [
        ('OUT_ROOT = Path(r"D:\\HN00222960\\outputs\\Nature_Metabolism_Manuscript_2026-12-03")','OUT_ROOT = REVISION_OUTPUT'),
        ('FIG_OUT  = OUT_ROOT / "figures_2026_12_08_latest"','FIG_OUT = OUT_ROOT / "figures"'),
        ('[PANEL RESERVED FOR QUANTITATIVE DATA]', 'PLANNED · QUANTITATIVE DATA PENDING'),
        ('BV/TV (%), BMD, Tb.N, Tb.Sp, Ct.Th','BV/TV, BMD and microarchitecture per animal'),
        ('• Steatosis score & fibrotic area (%)\\n  across SC, SE, OVXC, and OVXE','• Steatosis and fibrosis quantified per animal\\n  with sections/fields nested within animal'),
        ('• Pair-fed diet intake verification\\n  across SC, SE, OVXC, and OVXE','• Intake per recorded unit (e.g. cage)\\n• Report repeated body weights per animal'),
        ('• Myofiber cross-sectional area (CSA) distribution & muscle wet mass','• Fiber area measured within animals and wet mass per animal'),
        ('  across SC, SE, OVXC, and OVXE"),','  across all groups; fields nested within animals"),'),
        ('Whole-Bone Canonical-33 Candidates (n = 3/grp)','Whole-Bone Canonical-33 (3 rats/group)'),
        ('Whole-Bone OVXE vs SC log2FC (*q < 0.05; †p < 0.05)','OVXE/SC log₂FC (DESeq2 *q < .05, †nominal p < .05)'),
        ('Up: 20 strict*','Genome-wide FDR hits:\\nDESeq2 244 · edgeR 2'.replace("\n",r"\n")),
        ('Top 3 lineages: 17/20 vs 0/13\\nFisher','17/20 vs 0/13 genes\\nFour-atlas sensitivity: 14/20 vs 4/13\\nFisher'),
        ('Reference sc/snRNA Lineage Assignments','Predominant Expression in Reference Atlases'),
        ('52-Gene M1–M5 Concordance:', '52-Gene M1–M5 Concordance (gene-level):'),
        ('Osteoclast Resorption, Metabolic & MHC-II Markers','Selected RNA Markers in Individual Cultures'),
        ('Candidate Circulating Proteins (SC, SE, OVXC, OVXE)','Proposed measurements with animal-level endpoints'),
        ('POSTN (↑ cand.)','POSTN'),
        ('DLK1 / Pref-1 (↑ cand.)','DLK1 / Pref-1'),
        ('CTHRC1 (↑ cand.)','CTHRC1'),
        ('Free IGF-1 (↓ cand.)','Free IGF-1'),
        ('IGFBP2 (↓ cand.)','IGFBP2'),
        ('Whole-bone loss','Whole-bone RNA candidate'),
        ('ta_go  = pd.read_csv(TA_DIR / "04_GO_Enrichment_LR_Responsive_TA_DEGs.csv")','ta_go = REVISED_GO.rename(columns={"GO_ID":"GO_Term","Fold_LR84":"Fold_Enrichment_LR84","q_LR84":"BH_q_LR84"})'),
        ('-log10(BH q) among 84 Selected TA DEGs (bg: TA baseMean ≥ 20)','−log₁₀(BH q), 7,305 GO terms (84 selected TA genes)'),
        ('8.6× / 17.0× enriched (q < .003)','BH q = .0327 / .00470'),
        ('5.5 \\times 10^{-7}', '5.01 \\times 10^{-6}'),
        ('5.4× / 9.0× enriched (q < .004)','BH q = .00574 / .0281'),
        ('Dlk1 ↑ (+1.20*, q = 0.0056)','Dlk1 ↑ (+1.20*, q = 0.0053)'),
        ('Gdf10 ↑ (+1.17*, q = 0.00035)','Gdf10 ↑ (+1.17*, q = 0.00031)'),
        ('Notch1–4 & Itgb1 Unchanged (ns)','Notch1–4 & Itgb1 RNA estimates'),
        ('Proposed Model (Candidate Links for Follow-Up): Whole-bone transcript shifts associate with lower TA Notch, BMP/SMAD and insulin/autophagy transcripts (*BH q < 0.05; †nominal p < 0.05).',
         'Candidate links based on RNA and curated pathways. Arrowheads indicate hypotheses. *DESeq2 BH q < .05, †nominal p < .05.'),
        ('Exploratory Trait–Outcome Spearman ρ (n = 5)','Descriptive Spearman ρ Across 5 Muscle Types'),
        ('Transcript–Metabolite Associations Across 5 Muscles','RNA–Metabolite Profiles Across 5 Muscle Types'),
        ('lod_mask[1, 5] = True  # Blood OVXE C2 < LOD','lod_mask[1, 5] = True  # Blood OVXE C2 < LOD\n    lod_mask[12, 5] = True  # Serum Cer(d18:1/18:0) SC < LOD'),
        ('5-Muscle & Serum Metabolite Indicators (OVXE vs SC; †SC <LOD)','5-Muscle & Serum Profiles (OVXE/SC; <LOD withheld)'),
    ])
    src = re.sub(r'(?m)^    ax_c\.annotate\("3\.26× vs OVXC/SC"[^\n]+\n[^\n]+\n','',src)
    start = src.index("    tiers_lbl = [")
    end = src.index("    despine(ax)",start)
    src = src[:start]+'''    tiers_lbl = ["Local fit: BH hits / 225", "After excluding clock targets",
                 "Tier 1: plus nominal clock or group result",
                 "Clock-adjusted: BH hits", "Group-adjusted: BH hits"]
    tiers_cnt = [57, 55, 21, 0, 0]
    y = np.arange(len(tiers_lbl))
    ax.barh(y, tiers_cnt, height=.65, color=PALETTE["blue_main"], edgecolor="black", lw=1.3)
    for i, c in enumerate(tiers_cnt):
        ax.text(c+1, i, str(c), va="center", fontsize=8.5)
    ax.set_yticks(y,tiers_lbl,fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Pair count (10 matched rats)")
    ax.set_xlim(0,70)
'''+src[end:]
    src = re.sub(r'finalize_figure\(fig, FIG_OUT / "Fig([1-5])_[^"]+", formats=\("png", "pdf"\), dpi=300\)',r'WRITE_FIGURE(fig,\1)',src)
    env={"__name__":"revised_early","REVISION_OUTPUT":REV,"WRITE_FIGURE":write_figure,"REVISED_GO":supp("TA_GO_7305_terms")}
    exec(compile(src,str(p),"exec"),env)
    env["add_panel_label"]=record_label
    return env


def cards(ax, title, items):
    ax.axis("off")
    ax.set_title(title, pad=11)
    fills = ["#EDF3FA","#EDF7F5","#FBF3E5"]
    for i,(head,body) in enumerate(items):
        top = .98 - i*.325
        patch = FancyBboxPatch((.02,top-.295),.96,.28,transform=ax.transAxes,boxstyle="round,pad=.01,rounding_size=.025",
                               facecolor=fills[i],edgecolor="#64748B",linewidth=1.25)
        ax.add_patch(patch)
        ax.text(.055,top-.045,head,transform=ax.transAxes,va="top",fontsize=9.2,fontweight="bold",color=BLUE)
        ax.text(.055,top-.115,fill(body,56),transform=ax.transAxes,va="top",fontsize=7.8,linespacing=1.24)


def fig6():
    p = ORIGINAL / "generate_audited_8_figures_and_panels_2026_12_09.py"
    src = p.read_text(encoding="utf-8")
    start = src.index("def build_updated_fig6")
    end = src.index("    # Panel e: UPDATED Planned", start)
    src = src[start:end]
    src += '''
    ax_a.text(4 - w_a, 4.18, "low-ct\\nNS", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=PALETTE["subink"])
    ax_e = fig.add_subplot(gs[1,1])
    cards(ax_e,"Planned Serum Validation",pending6)
    add_panel_label(ax_e,"e",x=-.13,y=1.06)
    ax_f = fig.add_subplot(gs[1,2])
    cards(ax_f,"Evidence Across Tissues",MODEL6)
    add_panel_label(ax_f,"f",x=-.13,y=1.06)
    write_figure(fig,6)
'''
    stats = supp("Fig6a_gene_rank_concordance_n8").set_index("Comparison").Spearman_r
    src = replace(src, [
        ('pd.read_csv(T_TAB / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv")','supp("Fig6a_adipose_profiles_n8")'),
        ('pd.read_csv(T_TAB / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv")','supp("Fig6d_cross_compartment_profiles_n8")'),
        ('Subcut. iWAT (ρ = +0.51 vs WAT)',f'iWAT (1/group; ρ = {stats.R21_iWAT_OVXE:+.2f})'),
        ('Brown BAT (ρ = -0.24 vs WAT)',f'BAT (1/group; ρ = {stats.R21_BAT_OVXE:+.2f})'),
        ('Selected Tissue Metabolite Indicators (†C0 <LLOQ)','Tissue Metabolite Indicators (†<LLOQ; OE/OC fat flag)'),
        ('suf = "†" if (ri == 1 and ci == 0) else ""',
         'suf = "†" if ((ri == 1 and ci == 0) or (ri == 7 and ci == 1)) else ""'),
        ('Cross-Compartment OVXE/SC Summary (7/8 OCTN2↓)','Cross-Tissue RNA Profiles (7/8 OCTN2 < −0.25)'),
    ])
    from figures4papers_style import F4P_DIV_CMAP, style_heatmap_axes
    from scipy.stats import spearmanr
    from matplotlib import gridspec
    env = dict(globals(), T_TAB=ORIGINAL.parent/"MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01"/"tables",
               F4P_DIV_CMAP=F4P_DIV_CMAP,style_heatmap_axes=style_heatmap_axes,spearmanr=spearmanr,
               gridspec=gridspec,add_panel_label=record_label)
    exec(compile(src,str(p),"exec"),env)
    env["build_updated_fig6"]()


def canvas():
    apply_publication_style(FigureStyle(font_size=10, axes_linewidth=1.7, tick_length=4, lang="en", dpi=300))
    return plt.subplots(2,3,figsize=(18.0,11.3),gridspec_kw=dict(left=.11,right=.98,bottom=.08,top=.93,wspace=.52,hspace=.42))


def letters(axs):
    for ax, label in zip(axs.flat, "abcdef"):
        record_label(ax,label,x=-.16,y=1.08,fontsize=15)


def plot_7():
    apply_publication_style(FigureStyle(font_size=10, axes_linewidth=1.7, tick_length=4, lang="en", dpi=300))
    from matplotlib import gridspec
    fig = plt.figure(figsize=(18.4, 11.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, left=.11, right=.98, bottom=.09, top=.93, wspace=.48, hspace=.44)
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[0, 1])
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 2], width_ratios=[1.15, 1.0], wspace=0.42)
    c1 = fig.add_subplot(gs_c[0])
    c2 = fig.add_subplot(gs_c[1])
    d = fig.add_subplot(gs[1, 0])
    e = fig.add_subplot(gs[1, 1])
    f = fig.add_subplot(gs[1, 2])

    blood = supp("Blood630_analytical_limits").set_index("Analyte")
    quant_labels = ["4/4 in range", "4/4 ≥ LLOQ; ≥1 > ULOQ", "4/4 detected; limited quant.", "2–3 above LOD", "0–1 above LOD", "Not validated"]
    statuses = [60,12,229,102,128,99]
    palette = [BLUE,AMBER,GREEN,"#D1A567","#C7CCD3",RED]
    a.barh(range(6), statuses, color=palette,edgecolor="black")
    for i,n in enumerate(statuses):
        a.text(n+5,i,f"{n} ({n/630:.0%})",va="center",fontsize=8.8)
    a.set(yticks=range(6),yticklabels=quant_labels,xlim=(0,290),xlabel="Serum targets (N = 630)",
          title="Serum Analytical Status (4 Animals)")
    a.invert_yaxis()
    despine(a)

    targets = ["C16","C18","C18:1","Kynurenine","AABA","HArg","Asn","TMCA","GCA"]
    sub = blood.loc[targets]
    labels = {"White4_MeanRob_OESC":"White/mixed muscle",
              "Blood_OESC_lfc":"Serum","BAT_Rob_OESC":"BAT (PQN)","iWAT_Rob_OESC":"iWAT (PQN)"}
    short_tag = {"White4_MeanRob_OESC":"Mus","Blood_OESC_lfc":"Ser","BAT_Rob_OESC":"BAT","iWAT_Rob_OESC":"iWAT"}
    colors = [BLUE,RED,AMBER,GREEN]
    for i, gene in enumerate(targets):
        notes = []
        note_col = GRAY
        for offset,(column,_),color in zip([-.24,-.08,.08,.24],labels.items(),colors):
            value = sub.at[gene, column]
            if pd.isna(value):
                notes.append(short_tag[column])
                continue
            status = sub.at[gene,"Blood_OESC_status"]
            if column=="Blood_OESC_lfc" and status != "In range":
                if status in ["Above ULOQ","Below LOD","Not validated"]:
                    notes.append("Ser>ULOQ" if status=="Above ULOQ" else "Ser")
                    if status == "Above ULOQ":
                        note_col = RED
                    continue
                b.scatter(value,i+offset,s=24,facecolors="white",edgecolors=color,linewidths=1.2,zorder=3)
            else:
                b.scatter(value,i+offset,s=23,color=color,edgecolors="black",linewidths=.45,zorder=3)
        if notes:
            txt = ", ".join(notes)
            lbl = txt if "ULOQ" in txt else f"NA: {txt}"
            b.text(4.62, i, lbl, va="center", ha="left", fontsize=6.7,
                   fontweight="bold" if "ULOQ" in txt else "normal", color=note_col)
    handles = [Line2D([0],[0],marker="o",linestyle="",color=color,markeredgecolor="black",markeredgewidth=.4,label=label) for label,color in zip(labels.values(),colors)]
    handles.append(Line2D([0],[0],marker="o",linestyle="",markerfacecolor="white",markeredgecolor=RED,markeredgewidth=1.2,label="Limited serum"))
    b.legend(handles=handles,frameon=False,loc="upper center",bbox_to_anchor=(.45,-.16),ncol=2,fontsize=7.3)
    b.axvline(0,color=GRAY,lw=1)
    b.axvline(4.50,color="#CBD5E1",lw=0.9,ls=":")
    b.set(yticks=range(len(targets)),yticklabels=targets,xlim=(-3.85,6.85),xticks=[-3,-2,-1,0,1,2,3,4],
          xlabel="OVXE/SC observed log₂FC",title="Cross-Tissue Metabolite Profiles")
    b.invert_yaxis()
    despine(b)

    # Panel c: Replicated Macrogen n=3/grp Kynurenine Enzymes (Left) + 4-Animal Serum Kynurenine (Right)
    kdf = supp("Kynurenine_pathway_replicated_RNA")
    k_ord = ["Tdo2","Afmid","Kmo","Haao","Kyat1","Kyat3","Got2"]
    k_liv = kdf[(kdf.Organ=="Liver_n12")].set_index("Gene_Symbol").reindex(k_ord)
    k_ta  = kdf[(kdf.Organ=="TA_n12")].set_index("Gene_Symbol").reindex(k_ord)
    yk = np.arange(len(k_ord)); hk = 0.34
    c1.barh(yk - hk/2, k_liv["DESeq2_lfc"].fillna(0), height=hk, color=RED, edgecolor="black", lw=0.8, label="Liver (n=3)")
    ta_expr = k_ta["baseMean"].fillna(0) >= 20.0
    ta_vals = np.where(ta_expr, k_ta["DESeq2_lfc"].fillna(0), 0.0)
    c1.barh(yk + hk/2, ta_vals, height=hk, color=BLUE, edgecolor="black", lw=0.8, label="TA (n=3)")
    c1.axvline(0, color="black", lw=1.1)
    c1.axhline(3.5, color=GRAY, lw=0.9, ls="--")
    for i, g in enumerate(k_ord):
        lv_v, lv_q = k_liv.at[g,"DESeq2_lfc"], k_liv.at[g,"DESeq2_q"]
        if pd.notna(lv_q) and lv_q < 0.001:
            c1.text(lv_v + 0.05, i - hk/2, "*", va="center", ha="left", fontsize=9.5, fontweight="bold", color=RED)
        if not ta_expr.iloc[i]:
            bm_v = k_ta.at[g,"baseMean"]
            tag_nd = "ND" if pd.isna(bm_v) else "low"
            c1.text(0.06, i + hk/2, tag_nd, va="center", ha="left", fontsize=6.4, color=GRAY, style="italic")
    c1.set(yticks=yk, yticklabels=k_ord, xlim=(-1.65, 1.15), ylim=(len(k_ord)-0.35, -0.55),
           xlabel="DESeq2 log₂FC (*q<.001)", title="Kyn Enzymes (n=3)")
    c1.legend(loc="lower right", frameon=False, fontsize=6.4, handlelength=1.1)
    despine(c1)

    y_kyn = blood.loc["Kynurenine",["Blood_SC_uM","Blood_SE_uM","Blood_OVXC_uM","Blood_OVXE_uM"]].astype(float)
    c2.scatter(range(4),y_kyn,s=56,facecolors=BLUE,edgecolors="black",zorder=3)
    for xpos,value in enumerate(y_kyn):
        c2.text(xpos,value+.22,f"{value:.2f}",ha="center",fontsize=8.2,fontweight="bold")
    c2.axhline(1.0, color=GREEN, ls="--", lw=1.0)
    c2.text(3.30, 1.08, "LLOQ 1.0", ha="right", va="bottom", fontsize=6.4, color=GREEN, fontweight="bold")
    c2.text(.03,.96,"4/4 in range (1/grp)\nBAT: +4.30 (OE/SC),\n−0.71 (OE/OC) <LLOQ\nLiver OE <LOD",
            transform=c2.transAxes,va="top",fontsize=6.6,color=BLUE,linespacing=1.22)
    c2.set(xticks=range(4),xticklabels=["SC","SE","OVXC","OVXE"],ylim=(0,8.2),xlim=(-.40,3.40),
           ylabel="Serum Kyn (µM)",title="Serum Kyn (n=1)")
    despine(c2)

    sums = supp("Matched_analyte_profile_ranks").set_index(["Contrast","Source_Organ","Target_Adipose"])
    specs = [("OESC","EDL","iWAT"),("OESC","TA","iWAT"),("OESC","TA","BAT"),
             ("OEOC","Liver","iWAT"),("OEOC","Liver","BAT")]
    columns = ["Rho_Src_vs_Tgt_Raw","Rho_Src_vs_Tgt_CtrlBlood","Rho_Src_vs_Tgt_CtrlLiver"]
    for j,(col,legend,color) in enumerate(zip(columns,["Unadjusted","Given serum","Given liver"],colors)):
        points = sums.loc[specs,col].to_numpy()
        pos = np.arange(len(specs))+(j-1)*.20
        d.scatter(points,pos,color=color,edgecolors="black",linewidths=.45,label=legend,s=30,zorder=3)
        for pi, point in zip(pos,points):
            if np.isnan(point):
                d.text(-.315,pi,"Given liver: N/A",fontsize=6.6,color=GRAY,va="center",ha="left",style="italic")
    ys = [f"{s}–{t} ({'OE/SC' if k=='OESC' else 'OE/OC'})\n{int(sums.loc[(k,s,t),'N_Shared_GeLOD_All4'])} analytes" for k,s,t in specs]
    d.set(yticks=range(len(ys)),yticklabels=ys,xlim=(-.33,.44),ylim=(len(specs)-0.40, -0.55),
          xlabel="Spearman ρ across analytes",title="Matched-Analyte Rank Similarity")
    d.axvline(0,color=GRAY,lw=1)
    d.legend(loc="upper center",bbox_to_anchor=(.5,-.16),ncol=3,frameon=False,fontsize=7.8)
    despine(d)

    ba = blood.loc[["TCA","TCDCA","TMCA","GCA","TDCA"],"Blood_OESC_quantitative_log2FC"]
    e.barh(range(len(ba)),ba,color=BLUE,edgecolor="black")
    for i,v in enumerate(ba):
        e.text(v-.08,i,f"{v:+.2f}",ha="right",va="center",fontsize=8.3)
    e.set(yticks=range(5),yticklabels=ba.index,xlim=(-3.0,.10),xlabel="Serum OVXE/SC log₂FC",
          title="Conjugated Bile Acids (In Range)")
    e.invert_yaxis()
    e.text(0,-.21,"BAT screening: total bile acids −5.23 log₂FC (n = 1/grp)",transform=e.transAxes,fontsize=8.0,color=BLUE)
    despine(e)

    cv = supp("vWAT_camera_limma").query("Contrast == 'OVXE_vs_SC'").copy()
    mod_map = {
        "01_Estrogen_Response_ERa": "Estrogen response",
        "02_Carnitine_FA_BetaOx":   "Carnitine / FAO",
        "03_DeNovo_Lipogenesis":    "De novo lipogenesis",
        "04_Thermogenesis_Browning":"Thermogenesis",
        "05_Mitochondrial_OXPHOS":  "OXPHOS",
        "06_ECM_Collagen_Fibrosis": "ECM / collagen",
        "07_Adipokines_IR_Markers": "Adipokines",
        "08_Insulin_PI3K_GLUT4":    "Insulin / PI3K",
        "09_M2_Macrophage_MHCII":   "M2 / MHC-II",
        "10_TLR_NFkB_Inflammation": "TLR / NF-κB",
        "11_ER_Stress_UPR":         "ER stress / UPR",
        "12_Ceramide_Sphingolipid": "Ceramide",
        "13_Kynurenine_AhR_Pathway":"Kynurenine / AhR",
        "14_CellCycle_Senescence":  "Cell cycle / senescence",
    }
    cv["Name"] = cv["Module"].map(mod_map)
    cv["signed"] = np.where(cv.Direction.eq("Up"),1,-1)*(-np.log10(cv.PValue))
    cv = cv.sort_values("signed")
    f.axvline(0,color=GRAY,lw=1)
    f.scatter(cv.signed,range(len(cv)),s=26,c=[RED if x>0 else BLUE for x in cv.signed],edgecolors="black",linewidths=.4)
    for i,(_,row) in enumerate(cv.iterrows()):
        f.text(2.28,i,f"{row.FDR:.3f}",va="center",ha="right",fontsize=7.5)
    f.text(.99,1.01,"BH q",transform=f.transAxes,ha="right",fontsize=8.3,fontweight="bold")
    f.set(yticks=range(len(cv)),yticklabels=cv.Name,xlim=(-1.95,2.37),xlabel="Signed −log₁₀(nominal p)",
          title="vWAT CAMERA (n = 8; 0/14 BH Hits)")
    despine(f)

    record_label(a, "a", x=-.24, y=1.08, fontsize=15)
    record_label(b, "b", x=-.16, y=1.08, fontsize=15)
    record_label(c1,"c", x=-.32, y=1.08, fontsize=15, extra_axes=[c2])
    record_label(d, "d", x=-.24, y=1.08, fontsize=15)
    record_label(e, "e", x=-.16, y=1.08, fontsize=15)
    record_label(f, "f", x=-.24, y=1.08, fontsize=15)
    write_figure(fig,7)


def plot_8():
    fig, axs = canvas()
    a,b,c,d,e,f = axs.flat
    from figures4papers_style import F4P_DIV_CMAP, style_heatmap_axes

    ligand = supp("TA_ligand_candidate_screen")
    colors = [RED,AMBER,GRAY]
    for idx,color in zip([1,2,3],colors):
        sub = ligand[ligand.Origin_Class.str.startswith(f"Class {idx}")]
        tag = {1:"TA-enriched (18)",2:"Bone/liver higher (3)",3:"Below 1.5× (47)"}[idx]
        if sub.empty:
            continue
        a.scatter(sub.TA_OESC_lfc,np.log2(sub.Ratio_TA_over_vWAT.clip(lower=.004)),s=32,
                  edgecolors="black",linewidths=.45,color=color,label=tag,zorder=5 if idx==1 else 3)
    lbl_offsets = {
        "Wnt16":    (-0.25,  0.85),
        "Fndc5":    (-1.05,  0.45),
        "Hspb6":    ( 0.85,  1.15),
        "Fgf13":    ( 0.80, -0.35),
        "Nppc":     (-1.15,  0.25),
        "Pla2g12a": (-1.55,  0.50),
        "Ucn":      ( 0.40,  0.35),
        "Pla2g2c":  ( 0.30, -0.35),
        "Adam11":   ( 0.55, -0.45),
        "Hmgb1":    ( 0.70, -0.80),
    }
    for gene, (dx, dy) in lbl_offsets.items():
        row = ligand[ligand.Gene_Symbol.eq(gene)].iloc[0]
        gx, gy = float(row.TA_OESC_lfc), float(np.log2(row.Ratio_TA_over_vWAT))
        a.annotate(gene, xy=(gx, gy), xytext=(gx+dx, gy+dy), fontsize=7.0, fontweight="bold",
                   arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75))
    a.axhline(np.log2(1.5),ls="--",color=BLUE,lw=1)
    a.axvline(0,ls=":",color=GRAY,lw=1)
    a.set(xlim=(-3.9, 3.8), ylim=(-6.4, 7.6),
          xlabel="TA OVXE/SC log₂FC (67/68 BH hits)",ylabel="log₂(TA/vWAT mean TPM ratio)",title="Four-Organ RNA Candidate Screen")
    a.legend(loc="lower right",fontsize=7.6,frameon=False)
    despine(a)

    selected = ["Fndc5","Nppc","Wnt16","Pla2g12a","Hspb6","Fgf13","Ucn","Pla2g2c","Adam11","C1qtnf3","Hmgb1"]
    cols_8b = ["TA_OESC_lfc","R21_TA_OESC","R21_EDL_OESC","R21_Femoral_OESC","R21_Soleus_OESC"]
    mat = ligand.set_index("Gene_Symbol").loc[selected, cols_8b].to_numpy(float)
    # Mask verified 0/0-read undetected R21 cells so they display as ND rather than misleading +0.00
    nd_cells = {
        ("Ucn", 1), ("Ucn", 2), ("Ucn", 3), ("Ucn", 4),
        ("Adam11", 1), ("Adam11", 3), ("Adam11", 4),
        ("Pla2g2c", 4),
    }
    mat_plot = mat.copy()
    for ri, g in enumerate(selected):
        for ci in range(5):
            if (g, ci) in nd_cells:
                mat_plot[ri, ci] = np.nan
    cmap_nd = F4P_DIV_CMAP.copy()
    cmap_nd.set_bad("#EEF1F5")
    image = b.imshow(np.clip(mat_plot,-2.5,2.5),cmap=cmap_nd,vmin=-2.5,vmax=2.5,aspect="auto")
    for i,row in enumerate(mat_plot):
        for j,val in enumerate(row):
            if not np.isfinite(val):
                b.text(j,i,"ND",ha="center",va="center",fontsize=7.0,color=GRAY,style="italic")
            else:
                b.text(j,i,f"{val:+.2f}",ha="center",va="center",fontsize=7.4,
                       color="white" if abs(val)>=1.5 else "black")
    b.set(xticks=range(5),xticklabels=["Mac TA","R21 TA","R21 EDL","R21 Fem.","R21 Sol."],
          yticks=range(len(selected)),yticklabels=selected,title="TA Candidates in Four R21 Muscles")
    b.set_xlabel("ND = 0 reads in both SC and OVXE (R21)", fontsize=7.6)
    b.tick_params(length=0)
    style_heatmap_axes(b,border_lw=1.5)
    fig.colorbar(image,ax=b,fraction=.045,pad=.035,label="OVXE/SC log₂FC")

    bench = source_table("03e_").set_index("Source_Organ")
    metrics = ["vWAT8_OEOC_MWU_q05","R21_iWAT_OEOC_MWU_q05","R21_BAT_OESC_MWU_q05"]
    order = ["Muscle_TA","WholeBone_C33","Liver_Hepatokines"]
    onames = ["TA (38)","Bone (23)","Liver (61)"]
    for i,(organ,oname,col) in enumerate(zip(order,onames,[BLUE,AMBER,RED])):
        raw = bench.loc[organ,metrics].to_numpy(float)
        values = raw / bench.loc[organ,"N_Tested_Ligands"] * 100
        x = np.arange(3)+(i-1)*.24
        c.bar(x,values,width=.22,label=oname,color=col,edgecolor="black",linewidth=.8)
        for xi,v,s in zip(x,values,raw):
            c.text(xi,v+.9,str(int(s)),ha="center",fontsize=8.1)
    c.set(xticks=range(3),xticklabels=["vWAT\nOE/OC","R21 iWAT\nOE/OC","R21 BAT\nOE/SC"],ylim=(0,55),
          ylabel="Gene-rank BH hits (%)",title="NicheNet Candidate Target Screens")
    c.legend(ncol=3,fontsize=7.7,loc="upper left",frameon=False)
    c.text(.02,.84,"vWAT CAMERA-style: 0 BH hits\nFndc5: nominal p=.021, q=.138",
           transform=c.transAxes,va="top",color=BLUE,fontsize=8.4)
    despine(c)

    outcomes = ["vWAT_ERa_Response","vWAT_ECM_Fibrosis","vWAT_Retn_IR_Adipokine","vWAT_M2_MHCII"]
    stress = supp("TA_stress_partial_correlations").set_index(["TA_Stress_Program","vWAT_Target_Module"])
    pc = supp("TA_ligand_partial_correlations").set_index(["Myokine","vWAT_Module"])
    show = [(stress,"TA_Slc22a5_OCTN2","Slc22a5"),(stress,"TA_FAO_Carnitine_Core","FAO/carnitine"),
            (stress,"TA_KAT_KynClearance","KAT set")]
    show += [(pc,g,g) for g in ["Fndc5","Fgf13","Hspb6","Pla2g12a","Pla2g2c","Ucn","C1qtnf3"]]
    records = [table.loc[[(k,o) for o in outcomes]] for table,k,_ in show]
    mat = np.array([rows.CtrlLocal_r for rows in records])
    im = d.imshow(mat,cmap=F4P_DIV_CMAP,vmin=-1,vmax=1,aspect="auto")
    for i,rows in enumerate(records):
        for j,(_,row) in enumerate(rows.iterrows()):
            is_nom = (row.CtrlLocal_p < .05 and row.CtrlLocal_LOO_Flips == 0)
            is_raw = (row.df_local == 6)
            suffix = ("†" if is_nom else "") + ("‡" if is_raw else "")
            d.text(j,i,f"{row.CtrlLocal_r:+.2f}{suffix}",ha="center",va="center",fontsize=7.7,
                   color="white" if abs(row.CtrlLocal_r)>=.65 else "black")
    d.set(xticks=range(4),xticklabels=["ER","ECM","Retn/IR","M2/MHC-II"],
          yticks=range(len(show)),yticklabels=[lab for _,_,lab in show],title="Matched TA–vWAT Screen (n = 8)")
    d.tick_params(length=0)
    d.set_xlabel("† nom. p<.05 (0 LOO) · ‡ raw fallback (0/96 BH)",fontsize=7.7)
    fig.colorbar(im,ax=d,fraction=.043,pad=.035,label="Partial r")

    cor = supp("Organ_score_partial_correlations")
    cor6 = supp("Organ_score_partial_correlations_common_n6")
    outcomes_e = ["vWAT_Global_OVXE_Axis","vWAT_ECM_Fibrosis","vWAT_Retn_IR_Adipokine"]
    split = [("TA","Whole bone"),("Whole bone","TA"),("TA","Liver"),("Liver","TA")]
    for j,((label,cond),color) in enumerate(zip(split,[BLUE,AMBER,GREEN,RED])):
        r = cor[(cor.Source_score==label)&(cor.Conditioning_score==cond)].set_index("Outcome").loc[outcomes_e]
        for k,(_,row) in enumerate(r.iterrows()):
            yloc = k + (j-1.5)*.16
            e.errorbar(row.r,yloc,xerr=np.array([[row.r-row.Approx_CI95_low],[row.Approx_CI95_high-row.r]]),
                      ms=4.5,fmt="o",color=color,elinewidth=1.1,capsize=2.2,
                      label=f"{label} | {cond}" if k==0 else None)
    e.axvline(0,color=GRAY,lw=.9)
    q = cor.q_BH_20_conditional_tests.min()
    q6 = cor6.q_BH_24_prespecified.min()
    e.set(yticks=range(3),yticklabels=["Global axis*\n(in-sample DEGs)","ECM\n(pre-spec.)","Retn/IR\n(pre-spec.)"],
          xlim=(-1.08,1.08),ylim=(2.58, -0.82),
          xlabel="Conditional r and approximate 95% CI",title="Matched Organ Scores (Two n = 7 Sets)")
    e.legend(loc="upper center",bbox_to_anchor=(.5,-.16),ncol=2,fontsize=7.4,frameon=False)
    e.text(0.50, 0.96, f"n=7 sets: 0/20 BH (min q={q:.4f}) · common n=6: 0/24 BH (min q={q6:.3f})",
           transform=e.transAxes, ha="center", va="top", color=BLUE, fontsize=7.0, fontweight="bold",
           bbox=dict(boxstyle="round,pad=0.18", fc="#EDF3FA", ec="#94A3B8", lw=0.8))
    despine(e)

    cards(f,"Evidence and Limits",MODEL8)
    letters(axs)
    write_figure(fig,8)


if __name__=="__main__":
    early = load_early()
    for nr in range(1,6):
        early[f"build_figure_{nr}"]()
    fig6()
    plot_7()
    plot_8()

