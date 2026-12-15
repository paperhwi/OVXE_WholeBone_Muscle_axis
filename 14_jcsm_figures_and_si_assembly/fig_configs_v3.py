"""v3 (final for the figure-embedded docx): v1 two-column layouts, but each figure is shortened so the plot
panels keep landscape proportions close to the original Nature Metabolism panels and the figure plus its legend
fit on one A4 page; Fig 2d minis and the Fig 8 heatmaps are widened to their original proportions."""
import copy, re
from fig_configs import CONFIG as V1

CONFIG = copy.deepcopy(V1)
H = {1: 6.6, 2: 8.2, 3: 7.6, 4: 7.0, 5: 7.4, 6: 7.4, 7: 8.4, 8: 8.0}

def set_h(n, h):
    c = CONFIG[n]; c["height"] = h
    c["edits"] = [(a, re.sub(r"figsize=\(6\.85, [0-9.]+\)", f"figsize=(6.85, {h})", b)) for a, b in c["edits"]]

for n, h in H.items():
    set_h(n, h)

def swap(n, old_b_sub, new_b_sub):
    for i, (a, b) in enumerate(CONFIG[n]["edits"]):
        if old_b_sub in b:
            CONFIG[n]["edits"][i] = (a, b.replace(old_b_sub, new_b_sub)); return
    raise KeyError(old_b_sub)

# Fig 2: give the per-animal minis (d) more height so they are not flattened
swap(2, "height_ratios=[3.1, 1.0, 0.55]", "height_ratios=[2.75, 1.0, 0.8]")
# Fig 3: balance rows
swap(3, "height_ratios=[1.0, 1.1, 1.0]", "height_ratios=[1.0, 1.15, 1.0]")
# Fig 8: wider right column so the receptor (b) and KEGG (f) heatmaps keep their original landscape shape
swap(8, "height_ratios=[0.95, 1.45, 1.0], width_ratios=[1.0, 1.2]", "height_ratios=[1.0, 1.35, 1.05], width_ratios=[0.9, 1.35]")

def add(n, a, b):
    CONFIG[n]["edits"].append((a, b))
def rep_b(n, old, new):
    for i, (a, b) in enumerate(CONFIG[n]["edits"]):
        if old in b:
            CONFIG[n]["edits"][i] = (a, b.replace(old, new)); return
    raise KeyError(old)

# ---- Fig 3 polish
rep_b(3, "ax_b.set_ylim(0, 2.75)", "ax_b.set_ylim(0, 3.6)")
rep_b(3, "'OVX expands the OC lineage in vivo'".strip("'"), "OVX expands the OC lineage")
rep_b(3, "21-day ex vivo culture (n = 1/group)", "Ex vivo culture (n = 1/group)")
rep_b(3, "ax_a.set_ylim(-30, 62)", "ax_a.set_ylim(-30, 95)")
rep_b(3, "ax_c.set_xlim(-0.12, 0.75)", "ax_c.set_xlim(-0.12, 0.9)")
add(3, "ax_d.set_ylim(0, 420)", "ax_d.set_ylim(0, 520)")
rep_b(3, "[2.02, 2.12, 2.12, 2.02]", "[2.62, 2.72, 2.72, 2.62]")
rep_b(3, "ax_b.text(0.5 - w/2, 2.15,", "ax_b.text(0.5 - w/2, 2.76,")
# --- 2nd user fix (Fig 3 b,e overlaps) ---
rep_b(3, '"2.17× (P = 6.2e-9)"', '"2.17×\\nP = 6.2e-9"')
rep_b(3, "ax_b.set_ylim(0, 3.6)", "ax_b.set_ylim(0, 4.6)")
add(3, 'ax_b.axvline(2.5, color="gray", ls="--", lw=1.2)', 'ax_b.plot([2.5, 2.5], [0, 2.3], color="gray", ls="--", lw=1.2)')
add(3, '(0.04, 0.30, "center") if sid == "Pub_GSE343407_H1_T1"', '(0.08, 0.0, "left") if sid == "Pub_GSE343407_H1_T1"')
add(3, '(-0.08, -0.35, "right") if sid == "Real_OVXE_396"', '(0.0, -0.66, "center") if sid == "Real_OVXE_396"')
add(3, 'ax_e.set_ylim(-3.1, 2.35)', 'ax_e.set_ylim(-3.6, 2.35)')
add(3, 'fontsize=7.2, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="black", lw=1.0))', 'fontsize=7.2, zorder=20, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="black", lw=1.0))')

# ---- Fig 2: 33 heatmap rows need >= 0.13 in each at 8 pt
set_h(2, 8.9)
rep_b(2, "height_ratios=[2.75, 1.0, 0.8]", "height_ratios=[3.4, 1.0, 0.72]")
rep_b(5, "ax_e.set_ylim(-2.6, 3.9)", "ax_e.set_ylim(-2.6, 4.7)")

# ---- Fig 8: more height for the 14-row receptor heatmap and the 10-class bridge panel
set_h(8, 8.7)
rep_b(8, "height_ratios=[1.0, 1.35, 1.05], width_ratios=[0.9, 1.35]", "height_ratios=[1.05, 1.5, 1.05], width_ratios=[0.95, 1.3]")

# panel letters: place automatically at the top-left of each panel's tight box
for n in CONFIG:
    CONFIG[n]["letters"] = True

# --- user fix: Fig 7 b,c camera boxes to lower right (rows there have only near-zero/negative bars) ---
rep_b(7, '0.985, 0.42, box_txt, transform=ax_br.transAxes,\n                ha="right", va="center",', '0.995, 0.005, box_txt, transform=ax_br.transAxes,\n                ha="right", va="bottom", multialignment="center",')
rep_b(7, '"9 up / 0 down\\n"\n                "camera q = 0.022"', '"9 up / 0 down\\n"\n                "camera\\nq = 0.022"')
rep_b(7, '"3 up / 2 down\\n"\n                "camera P = 0.328"', '"3 up / 2 down\\n"\n                "camera\\nP = 0.328"')
