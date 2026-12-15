"""Plot the same ligand, candidate targets and markers in matched cell classes."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
GENES = "Postn Itgav Itgb5 Col6a6 Sept4 Nceh1 Pln Prss53 Fap Sfrp2".split()
ROWS = [
    ("GSM4331861", "Tenocyte-like", "Rat muscle snRNA"),
    ("GSM4331861", "FAP", ""),
    ("GSM4331861", "MTJ myonucleus", ""),
    ("GSM4331861", "Myofiber", ""),
    ("GSM4522964", "Tenocyte", "Mouse TA snRNA"),
    ("GSM4522964", "FAP", ""),
    ("GSM4522964", "MTJ myonucleus", ""),
    ("GSM4522964", "Myofiber", ""),
    ("GSM6617506", "FAP", "Mouse TA scRNA"),
    ("GSM6617505", "FAP", ""),
    ("GSM6617505", "Tendon-like stromal", ""),
]


data = pd.read_csv(HERE / "tables/04_focus_gene_expression.csv").drop_duplicates(["sample", "label", "rat_gene"])
data = data.set_index(["sample", "label", "rat_gene"]).sort_index()
fig, ax = plt.subplots(figsize=(10.6, 5.75))
fig.subplots_adjust(left=.37, bottom=.22, right=.85, top=.83)
norm = Normalize(0, 4)
style = dict(cmap="viridis", norm=norm, linewidths=0)
for i, (sample, identity, group) in enumerate(ROWS):
    block = data.loc[(sample, identity)].reindex(GENES)
    available = block.n_profiles.notna()
    measured = available & block.detection_pct.gt(0)
    x = np.arange(len(GENES))
    ax.scatter(x[measured], np.full(measured.sum(), i),
               s=7 + 2.6*block.loc[measured, "detection_pct"],
               c=np.log10(1 + block.loc[measured, "pseudobulk_CPM"]), **style)
    ax.scatter(x[available & ~measured], np.full((available & ~measured).sum(), i),
               s=12, facecolors="none", edgecolors="#9a9da5", linewidths=.7)
    ax.scatter(x[~available], np.full((~available).sum(), i), s=13, color="#9a9da5", marker="x", linewidths=.8)
    if group:
        ax.text(.027, i, group, transform=blended_transform_factory(fig.transFigure, ax.transData),
                ha="left", va="center", weight="bold", fontsize=9.2)
    if sample in ["GSM6617506", "GSM6617505"]:
        identity = ("PBS " if sample == "GSM6617506" else "CTX ") + identity
    ax.text(-.026, i, f"{identity}  ({int(block.n_profiles.max()):,})",
            transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.8)
for y in (3.5, 7.5):
    ax.axhline(y, color="#d9dbe0", lw=.9)
ax.set(ylim=(len(ROWS)-.55, -.56), xlim=(-.48, len(GENES)-.50), yticks=[])
ax.set_xticks(range(len(GENES)), GENES, rotation=38, ha="right", fontstyle="italic")
ax.tick_params(axis="x", length=0, pad=9)
for spine in ax.spines.values():
    spine.set_visible(False)
bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="viridis"), ax=ax, pad=.045, fraction=.045)
bar.set_label("log₁₀(1 + pseudobulk CPM)", fontsize=8.5)
bar.outline.set_visible(False)
fig.text(.027, .935, "Postn and candidate transcripts in skeletal muscle", fontsize=17, weight="bold", ha="left")
fig.text(.027, .878, "Selected cell classes from the original count matrices", fontsize=10.5, color="#4c535f", ha="left")
fig.text(.037, .053, "Dot area increases with detection percentage. Open circle indicates zero counts. × indicates no feature in the source matrix.",
         fontsize=8.6, color="#4c535f")
fig.savefig(HERE / "Postn_muscle_cell_type_dotplot.png", dpi=210, facecolor="white")
fig.savefig(HERE / "Postn_muscle_cell_type_dotplot.pdf", facecolor="white")
