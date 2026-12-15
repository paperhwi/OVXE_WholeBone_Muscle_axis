"""v4 (post-audit JCSM 174 mm figures):
1. Fig. 4a: Include Postn Bone/TA abundance ratio (5.9x) alongside q=0.0013* so all bars show ratios per caption.
2. Fig. 5d: Clarify x-axis as 'log10 reference muscle mass (mg)' (resolving apparent contradiction with Discussion).
3. Fig. 6d: Clarify y-axis as 'log2FC (OVXE/OVXC; BAT vs SC)' so BAT (vs SC) matches axis label.
4. Fig. 7e: Deduplicate Liver-7 & Liver-8 (same OVXC rat Rat_OVXC_01) to n = 11 unique rats (SC 3, SE 3, OVXC 2, OVXE 3), matching n = 11 Type-II two-way ANOVA (OVX P = 0.0118, EtOH P = 0.0141, Int P = 0.681).
5. Fig. 8a: Title '131 altered hepatokines' and move Prg4/Nucb2/Gas6/Manf labels into open white space so Prg4 no longer overlaps blue scatter dots.
6. Fig. 8d: Replace truncated 13-char class slices ('Glycosylceram', 'Glycerophosph', 'Triacylglycer', 'Aminoacids Re') with clean untruncated publication labels.
"""
import copy
from fig_configs_v3 import CONFIG as V3

CONFIG = copy.deepcopy(V3)

def rep_b(n, old, new):
    for i, (a, b) in enumerate(CONFIG[n]["edits"]):
        if old in b:
            CONFIG[n]["edits"][i] = (a, b.replace(old, new))
            return
    raise KeyError(f"Fig {n}: {old!r} not found in edits")

def add(n, a, b):
    CONFIG[n]["edits"].append((a, b))

# ---- 1. Fig 4a: show Postn Bone/TA ratio (6x) alongside q=0.0013* ----
rep_b(
    4,
    'tag = f"q={r[\'Signed_2Sided_Min_BH_q\']:.4f}*" if r["Signed_2Sided_Min_BH_q"] < 0.05 else f"{rat_tpm:.0f}×" if rat_tpm >= 2 else f"{rat_tpm:.1f}×"',
    'tag = f"{rat_tpm:.0f}× (q={r[\'Signed_2Sided_Min_BH_q\']:.4f}*)" if r["Signed_2Sided_Min_BH_q"] < 0.05 else f"{rat_tpm:.0f}×" if rat_tpm >= 2 else f"{rat_tpm:.1f}×"',
)
rep_b(4, "ax_a.set_xlim(0, 4.3)", "ax_a.set_xlim(0, 5.1)")

# ---- 2. Fig 5d: clarify reference muscle mass ----
rep_b(5, 'ax_d.set_xlabel("log10 muscle mass (mg)")', 'ax_d.set_xlabel("log10 ref. muscle mass (mg)")')

# ---- 3. Fig 6d: clarify y-axis label for BAT (vs SC) ----
rep_b(6, 'ax_d.set_ylabel("OVXE/OVXC log2FC", fontsize=9.2)', 'ax_d.set_ylabel("log2FC (OVXE/OVXC; BAT vs SC)", fontsize=9.2)')

# ---- 4. Fig 7e: n = 11 unique rats (merging duplicate donor Liver-7 & Liver-8) ----
add(
    7,
    '    liv_sids = [f"Liver-{i}" for i in range(1, 13)]\n'
    '    grp_idx = {"SC": [0, 1, 2], "SE": [3, 4, 5], "OVXC": [6, 7, 8], "OVXE": [9, 10, 11]}\n\n'
    '    def panel_rat_scores(gene_list):\n'
    '        use = [g for g in gene_list if g in liv_lcpm.index]\n'
    '        X = liv_lcpm.loc[use, liv_sids].to_numpy(dtype=float)\n'
    '        Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)\n'
    '        return Z.mean(axis=0)',
    '    liv_sids = [f"Liver-{i}" for i in range(1, 13)]\n'
    '    grp_idx = {"SC": [0, 1, 2], "SE": [3, 4, 5], "OVXC": [6, 7], "OVXE": [8, 9, 10]}\n\n'
    '    def panel_rat_scores(gene_list):\n'
    '        use = [g for g in gene_list if g in liv_lcpm.index]\n'
    '        X12 = liv_lcpm.loc[use, liv_sids].to_numpy(dtype=float)\n'
    '        X = np.column_stack([X12[:, :6], X12[:, 6:8].mean(axis=1), X12[:, 8:]])\n'
    '        Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, ddof=1, keepdims=True) + 1e-8)\n'
    '        return Z.mean(axis=0)',
)
add(
    7,
    '    e1 = [sc_z1[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]\n'
    '    m3 = [sc_z3[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]\n'
    '    e3 = [sc_z3[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]',
    '    e1 = [sc_z1[grp_idx[g]].std(ddof=1) / np.sqrt(len(grp_idx[g])) for g in ["SC", "SE", "OVXC", "OVXE"]]\n'
    '    m3 = [sc_z3[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]\n'
    '    e3 = [sc_z3[grp_idx[g]].std(ddof=1) / np.sqrt(len(grp_idx[g])) for g in ["SC", "SE", "OVXC", "OVXE"]]',
)
add(
    7,
    '        idx3 = grp_idx[gname]\n'
    '        ax_g.scatter(\n'
    '            np.full(3, gi - 0.10) + np.array([-0.045, 0.0, 0.045]), sc_z1[idx3],',
    '        idx3 = grp_idx[gname]\n'
    '        _jit = np.linspace(-0.045, 0.045, len(idx3))\n'
    '        ax_g.scatter(\n'
    '            np.full(len(idx3), gi - 0.10) + _jit, sc_z1[idx3],',
)
add(
    7,
    '        ax_g.scatter(\n'
    '            np.full(3, gi + 0.10) + np.array([-0.045, 0.0, 0.045]), sc_z3[idx3],',
    '        ax_g.scatter(\n'
    '            np.full(len(idx3), gi + 0.10) + _jit, sc_z3[idx3],',
)
rep_b(7, '"Individual rats"', '"Unique rats (n = 11)"')

# ---- 5. Fig 8a,b,f: cax inset_axes for mpl 3.8 constrained_layout + '131 altered hepatokines' + collision-free labels ----
rep_b(8, "cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.05, pad=0.02, shrink=0.6, ticks=[0, 0.5, 1])",
      "cbar_b = fig.colorbar(im_b, cax=ax_b.inset_axes([1.03, 0.20, 0.035, 0.60]), ticks=[0, 0.5, 1])")
rep_b(8, "cbar_f = fig.colorbar(im_f, ax=ax_f, fraction=0.05, pad=0.02, shrink=0.6)",
      "cbar_f = fig.colorbar(im_f, cax=ax_f.inset_axes([1.03, 0.20, 0.035, 0.60]))")
rep_b(8, "ax_a.set_xlim(-6.8, 4.0); ax_a.set_ylim(0, 5.6)", "ax_a.set_xlim(-6.8, 4.5); ax_a.set_ylim(0, 5.6)")
rep_b(8, '"131 hepatokines"', '"131 altered hepatokines"')
add(
    8,
    '    ann_h = {\n'
    '        "Ahsg": (0.85, 0.22), "Apoe": (0.95, -0.35), "Enpp2": (1.15, 0.22), "Spp1": (0.85, 0.35),\n'
    '        "Ctgf": (1.25, 0.35), "Nucb2": (-1.35, 0.15), "Gas6": (-1.35, 0.22), "Manf": (-0.95, 0.42),\n'
    '        "Prg4": (-1.30, -0.45), "Fgf21": (-1.1, -0.35), "A1bg": (-0.35, -0.42)\n'
    '    }',
    '    ann_h = {\n'
    '        "Ahsg": (0.95, 0.22), "Apoe": (1.10, -0.35), "Enpp2": (1.25, 0.24), "Spp1": (1.30, 0.45),\n'
    '        "Ctgf": (1.35, 0.48), "Nucb2": (-1.55, 0.50), "Gas6": (-1.45, 0.82), "Manf": (-0.85, 0.94),\n'
    '        "Prg4": (-2.45, 0.12), "Fgf21": (-1.35, 0.48), "A1bg": (-0.65, -0.58)\n'
    '    }',
)
rep_b(8, "ax_e.set_xlim(-3.0, 4.0)", "ax_e.set_xlim(-3.4, 4.0)")

# ---- 6. Fig 8d: clean untruncated metabolite class names ----
add(
    8,
    'ax_d2.set_yticklabels([f"{c[:13]} ({n})" for c, n in zip(bc_sub["Class"], bc_sub["N_Analytes"])], fontsize=6.8)',
    '_cls_map = {"Bile Acids": "Bile acids", "Glycosylceramides": "Hexosylceramides", '
    '"Glycerophospholipids": "Phospholipids", "Sphingolipids": "Sphingolipids", '
    '"Triacylglycerols": "Triacylglycerols", "Acylcarnitines": "Acylcarnitines", '
    '"Aminoacids": "Amino acids", "Aminoacids Related": "AA-related", '
    '"Fatty Acids": "Fatty acids", "Ceramides": "Ceramides"}\n'
    '    ax_d2.set_yticklabels([f"{_cls_map.get(c, c)} ({n})" for c, n in zip(bc_sub["Class"], bc_sub["N_Analytes"])], fontsize=6.8)',
)
