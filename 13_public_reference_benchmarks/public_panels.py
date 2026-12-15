"""Draw the selected public-data comparisons and their supporting panels."""

from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, ScalarFormatter
import numpy as np
from openpyxl import load_workbook
import pandas as pd


BUILD = Path(__file__).resolve().parent
PROJECT = BUILD.parents[2]
ANALYSIS = PROJECT / "analysis_public_logic_gap_2026-12-15"
ART = PROJECT / "supporting_information" / "Figures4Papers_2026-12-15"
sys.path.insert(0, str(PROJECT.parents[1] / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine, finalize_figure


CORE = ["Gpt", "Gls2", "Ass1", "Asl"]
GENES = CORE + ["Sds", "Gpt2", "Cps1", "Otc", "Arg1"]
LIPOGENIC = ["Fasn", "Scd", "Scd2", "Elovl6", "Srebf1"]
AMINO = ["alanine", "glutamine", "glutamate", "asparagine", "citrulline", "proline"]
NAVY, BLUE, RED, PINK, TEAL, GRAY = (PALETTE[k] for k in (
    "blue_main", "blue_secondary", "red_strong", "red_2", "teal", "neutral"))
INK = "#151B20"
MUTED = "#52616B"

apply_publication_style(FigureStyle(font_size=12, axes_linewidth=1.85, tick_length=4.8, lang="en", dpi=450))
mpl.rcParams.update({"axes.labelweight": "normal", "mathtext.fontset": "dejavusans", "axes.unicode_minus": True})


def load(name):
    return pd.read_csv(ANALYSIS / name)


spatial = load("01_rat_spatial_zonation.csv")
pigs = load("02_pig_arteriovenous_gradients.csv")
ethanol = load("03_rat_ethanol_baseline_GSE33785.csv")
female = load("05_female_mouse_ethanol_transcript_and_protein_effects.csv")
mouse_pools = load("06_female_mouse_ethanol_metabolite_effects.csv")
lipogenic = load("07_internal_fat_liver_matching_contrasts.csv")


def heading(ax, letter, title, description=None, offset=-.17, small=False):
    ax.text(offset, 1.19, letter, transform=ax.transAxes, ha="left", va="bottom", fontsize=17, fontweight="bold", color=INK)
    ax.text(0, 1.21, title, transform=ax.transAxes, ha="left", va="bottom", fontsize=13 if small else 14, fontweight="bold", color=INK)
    if description:
        ax.text(0, 1.08, description, transform=ax.transAxes, ha="left", va="bottom", fontsize=10.5, color=MUTED, linespacing=1.18)


def baseline(ax, value=0):
    ax.axvline(value, color="#4C555F", lw=1.1, ls=(0,(3,2)), zorder=1)
    ax.grid(False)
    despine(ax)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)


def sign(value, digits=2):
    return f"{value:+.{digits}f}".replace("-", "−")


def bars(ax, labels, data, xlim, xlabel, *, italic=True, exact=False, size=11, legend=None):
    y = np.arange(len(labels))
    count = len(data)
    bar_height = min(0.63 / count, 0.42)
    baseline(ax)
    for idx, (name, values, face, hatch) in enumerate(data):
        values = np.asarray(values, float)
        pos = y + (idx - (count - 1) / 2) * bar_height
        good = np.isfinite(values)
        ax.barh(pos[good], values[good], height=bar_height * .92, color=face,
                edgecolor="black", linewidth=1.55, label=name, hatch=hatch, zorder=2)
        if exact:
            span = xlim[1] - xlim[0]
            for yi, val in zip(pos[good], values[good]):
                ax.text(val + span * .022 * (1 if val >= 0 else -1), yi, sign(val),
                        ha="left" if val >= 0 else "right", va="center", fontsize=size, color=INK)
    ax.set_yticks(y, labels, fontstyle="italic" if italic else "normal")
    ax.set_ylim(len(labels) - .47, -.55)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel, labelpad=8)
    if legend:
        ax.legend(loc=legend, frameon=False, fontsize=10.3, borderaxespad=0.25, handlelength=1.35)


def common_scale(ax, step):
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.xaxis.set_major_formatter(ScalarFormatter())


def corrected(subset="all_t0"):
    return ethanol.loc[ethanol.control.eq("Carbohydrate") & ethanol.layer.eq("author_batch_corrected_RMA") &
                       ethanol["filter"].eq(subset)].set_index("gene").ethanol_minus_control_log2_RMA


def make_main():
    fig, axes = plt.subplots(1, 3, figsize=(13.9, 5.0), gridspec_kw={"wspace": .60})
    fig.subplots_adjust(left=.071, right=.985, top=.73, bottom=.25)
    a, b, c = axes
    anchor = spatial.loc[spatial.tail_fraction.eq(.25)].pivot(index="gene", columns="section", values="portal_central_log2_ratio")
    heading(a, "a", "Rat liver zonation", "Healthy Wistar rat Visium\n2 sections, upper vs lower score quartile")
    bars(a, CORE, [("Section A1", anchor.loc[CORE,"A1"], BLUE, ""), ("Section B1", anchor.loc[CORE,"B1"], TEAL, "//")],
         (0, 1.10), r"log$_2$ periportal / pericentral expression")
    common_scale(a,.25)
    a.legend(loc="upper center", bbox_to_anchor=(.48,-.25), ncol=2, frameon=False, fontsize=10.2, handlelength=1.4)
    heading(b, "b", "Rat hepatic response to ethanol", "GSE33785, pre-hepatectomy liver\nEthanol vs pair-fed, 12 rats/group", small=True)
    bars(b, CORE, [("Batch-corrected array", corrected().loc[CORE], RED, "")], (0, 1.36),
         r"Mean difference (log$_2$ RMA)", exact=True)
    common_scale(b,.30)
    heading(c, "c", "Arteriovenous gradients", "Fasted pig reference, 5 animals\nMedian of 10 blood draws per bed", small=True)
    med = pigs.pivot(index="vascular_bed", columns="metabolite", values="median_ratio").loc[["leg","portal","liver"]]
    baseline(c,1)
    y = np.arange(3)
    for i,(name,color,marker) in enumerate((("alanine",NAVY,"o"),("glutamine",RED,"D"))):
        c.scatter(med[name], y + (i-.5)*.28, color=color, marker=marker, edgecolors="black", s=62, linewidth=1, label=name.capitalize(), zorder=4)
    c.set_yticks(y, ["Hindlimb", "Portal", "Liver"])
    c.set_ylim(2.55,-.6)
    c.set_xlim(.72,1.58)
    c.set_xticks([.8,1,1.2,1.4])
    c.set_xlabel("Outflow / inflow concentration", labelpad=8)
    c.legend(loc="upper center", bbox_to_anchor=(.50,-.25), ncol=2, frameon=False, fontsize=10.2, handletextpad=.2)
    finalize_figure(fig, PROJECT / "figures/Fig9_KJH_2026-12-15_PublicReference", dpi=450, pad_inches=.18)


def support14():
    fig, (a,b,c) = plt.subplots(1,3, figsize=(15.4, 6.9), gridspec_kw={"wspace":.57})
    fig.subplots_adjust(top=.79,bottom=.21,left=.065,right=.99)
    heading(a,"a","Rat Visium tail sensitivity","Normal Wistar rat, 2 sections\nEqual top/bottom tails at 20%, 25% and 33%")
    g = spatial.loc[spatial.gene.isin(GENES)]
    y = np.arange(len(GENES))
    baseline(a)
    for i,(section,color,shape) in enumerate((("A1",NAVY,"o"),("B1",TEAL,"s"))):
        s = g.loc[g.section.eq(section)].pivot(index="gene",columns="tail_fraction",values="portal_central_log2_ratio").loc[GENES]
        pos = y + (i-.5)*.30
        a.hlines(pos,s.min(axis=1),s.max(axis=1),color=color,lw=2)
        a.scatter(s[.25],pos,marker=shape,color=color,edgecolor="black",label=f"Section {section}",linewidth=.8,s=48,zorder=4)
    a.set_yticks(y,GENES,fontstyle="italic")
    a.set_ylim(len(y)-.40,-.60)
    a.set_xlim(-.09,1.84)
    a.set_xlabel(r"log$_2$ periportal / pericentral expression")
    common_scale(a,.5)
    a.legend(loc="upper center",bbox_to_anchor=(.48,-.16),ncol=2,frameon=False,fontsize=10.2,handletextpad=.30)

    heading(b,"b","Rat ethanol comparison","GSE33785, baseline liver\nEthanol vs carbohydrate control (12/group)",small=True)
    raw = ethanol.loc[ethanol.control.eq("Carbohydrate") & ethanol.layer.eq("deposited_RMA") & ethanol["filter"].eq("all_t0")].set_index("gene")
    bars(b,GENES,[("Deposited RMA",raw.loc[GENES,"ethanol_minus_control_log2_RMA"],GRAY,""),
                   ("Batch-corrected RMA",corrected().loc[GENES],RED,""),
                   ("Corrected, flagged samples excluded",corrected("excluding_author_flagged").loc[GENES],PINK,"//")],
         (-.77,1.36),r"Mean difference (log$_2$ RMA)")
    common_scale(b,.5)
    b.legend(loc="upper left",bbox_to_anchor=(-.06,-.15),frameon=False,fontsize=10.1,ncol=1,handlelength=1.3)

    heading(c,"c","Female mouse liver comparison","Willis et al., chronic ethanol vs water\nSource cohort: 14 ethanol, 9 control",small=True)
    selected = female.loc[female.tissue.eq("liver") & female.gene.isin(GENES)].pivot(index="gene",columns="assay",values="published_Alcohol_vs_Control_log2FC").reindex(GENES)
    bars(c,GENES,[("RNA",selected.RNA,NAVY,""),("Protein",selected.protein,TEAL,"//")],(-.92,.77),r"Published log$_2$ fold change")
    common_scale(c,.4)
    c.legend(loc="upper center",bbox_to_anchor=(.48,-.16),ncol=2,frameon=False,fontsize=10.2,handlelength=1.3)
    finalize_figure(fig,ART/"FigS14",dpi=450,pad_inches=.18)


def read_draws():
    book = load_workbook(ANALYSIS / "sources/pig_av_correction.xlsx", read_only=True, data_only=True)
    columns = {}
    values = {}
    for row in book["V to A ratio"].values:
        name = str(row[0]).strip().lower()
        if name == "metabolite":
            columns = {bed:[i for i,v in enumerate(row) if v == bed] for bed in ("leg","portal","liver","kidney") if bed in row}
        elif name in ("alanine","glutamine"):
            for bed, keys in columns.items():
                draws = [float(row[k]) for k in keys]
                assert len(draws) == 10 and np.isclose(np.median(draws),
                    pigs.loc[pigs.metabolite.eq(name)&pigs.vascular_bed.eq(bed),"median_ratio"].iloc[0],atol=1e-5)
                values[(name,bed)] = np.array(draws)
    book.close()
    return values


def support15():
    fig, (a,b,c) = plt.subplots(1,3, figsize=(15.4, 6.1), gridspec_kw={"wspace":.58})
    fig.subplots_adjust(top=.76,bottom=.21,left=.075,right=.99)
    values = read_draws()
    beds = ["leg","portal","liver","kidney"]
    for axis,letter,name,col in ((a,"a","alanine",NAVY),(b,"b","glutamine",RED)):
        heading(axis,letter,f"{name.capitalize()} across vascular beds","Fasted pig reference, 5 animals\nTwo draws per animal per bed",small=True)
        baseline(axis,1)
        for y,bed in enumerate(beds):
            vals = values[(name,bed)]
            axis.scatter(vals,y+np.linspace(-.12,.12,len(vals)),s=37,facecolors=col,edgecolors="black",linewidths=.50,alpha=.67,zorder=2)
            axis.scatter(np.median(vals),y,s=96,marker="D",facecolors="white",edgecolors="black",linewidths=1.6,zorder=3)
            axis.text(2.03,y,f"{np.median(vals):.3f}",ha="right",va="center",fontsize=10.7,color=INK)
        axis.set_yticks(range(4),["Hindlimb","Portal","Liver","Kidney"])
        axis.set_ylim(3.48,-.50)
        axis.set_xlim(.72,2.07)
        axis.set_xticks([.8,1.0,1.2,1.4,1.6,1.8])
        axis.set_xlabel("Outflow / inflow concentration")
    heading(c,"c","Female mouse tissue pools","Willis et al., ethanol vs water\nSource cohort: 14 ethanol, 9 control",small=True)
    m = mouse_pools.pivot(index="metabolite",columns="tissue",values="published_Alcohol_vs_Control_log2FC").loc[AMINO]
    bars(c,[x.capitalize() for x in AMINO],[("Plantarflexor",m["plantarflexor muscle"],NAVY,""),("Liver",m.liver,TEAL,"//")],
         (-.79,.94),r"Published log$_2$ fold change",italic=False)
    common_scale(c,.4)
    c.legend(loc="upper center",bbox_to_anchor=(.45,-.2),ncol=2,frameon=False,fontsize=10.2,handlelength=1.3)
    finalize_figure(fig,ART/"FigS15",dpi=450,pad_inches=.18)


def support16():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(15.4,6.05),gridspec_kw={"wspace":.62})
    fig.subplots_adjust(top=.77,bottom=.22,left=.088,right=.988)
    heading(a,"a","Muscle and liver POSTN","Independent female mouse model\nEthanol vs water",offset=-.28)
    postn = female.loc[female.gene.eq("Postn")].pivot(index="tissue",columns="assay",values="published_Alcohol_vs_Control_log2FC")
    order=["plantarflexor muscle","liver"]
    bars(a,["Plantarflexor","Liver"],[("Postn RNA",postn.loc[order,"RNA"],BLUE,""),("POSTN protein",postn.loc[order,"protein"],TEAL,"//")],
         (-.65,2.89),r"Published log$_2$ fold change",italic=False,exact=True)
    common_scale(a,.6)
    a.legend(loc="upper center",bbox_to_anchor=(.46,-.20),frameon=False,ncol=2,fontsize=10.2,handlelength=1.3)
    for ax,letter,contrast,column,samples in (
        (b,"b","OVXE vs OVXC","OVXE_vs_OVXC_lfc","vWAT 2 vs 2, liver 3 vs 2 rats"),
        (c,"c","OVXE vs SC","OVXE_vs_SC_lfc","vWAT 2 vs 3, liver 3 vs 3 rats"),
    ):
        heading(ax,letter,contrast,f"Lipogenic transcripts in study rats\n{samples}")
        panel = lipogenic.pivot(index="Gene_Symbol",columns="tissue",values=column).loc[LIPOGENIC]
        bars(ax,LIPOGENIC,[("vWAT",panel.vWAT,RED,""),("Liver",panel.Liver,NAVY,"//")],(-2.48,1.71),r"Rat log$_2$ fold change")
        common_scale(ax,1)
        ax.legend(loc="upper center",bbox_to_anchor=(.46,-.20),frameon=False,ncol=2,fontsize=10.2,handlelength=1.3)
    finalize_figure(fig,ART/"FigS16",dpi=450,pad_inches=.18)


if __name__ == "__main__":
    make_main()
    support14()
    support15()
    support16()
