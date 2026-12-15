"""Exploratory animal-level and feature-panel sensitivity checks for JCSM."""

from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats
from statsmodels.stats.multitest import multipletests


OUT = Path(__file__).resolve().parent
OUTPUTS = OUT.parent.parent
ROOT = OUTPUTS.parent
MSA = OUTPUTS / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09" / "tables"
LIVER = OUTPUTS / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04" / "tables"
LIVER_QC = OUTPUTS / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
DE_QC = OUTPUTS / "DryLab_Complete_2026-11-18" / "de_qc"
GROUPS = ("SC", "SE", "OVXC", "OVXE")
CONTRASTS = {"OVXE_vs_SC": ("OVXE", "SC"), "OVXE_vs_OVXC": ("OVXE", "OVXC"),
             "OVXC_vs_SC": ("OVXC", "SC"), "SE_vs_SC": ("SE", "SC")}
DNL = "Fasn Acaca Acly Scd Scd2 Elovl6 Me1 G6pd Pgd Srebf1 Mlxipl Thrsp Gpat3 Dgat1 Dgat2 Lpin1".split()
ORGANS = ("Liver", "Pancreas", "iWAT", "BAT", "Soleus", "EDL", "TA", "Femoral", "Gastroc")
PANCREAS_QC_CLASSES = {"Bile Acids", "Diacylglycerols", "Triacylglycerols", "Fatty Acids"}
QC_COMPARATOR_EXCLUSIONS = {"OVXE_vs_OVXC": {"iWAT", "BAT"}, "OVXC_vs_SC": {"iWAT", "BAT"},
                            "SE_vs_SC": {"BAT"}}


def write(frame, name):
    frame.to_csv(OUT / name, index=False, encoding="utf-8-sig", float_format="%.9g")


def expression_by_symbol(frame, samples, genes, annotation):
    candidates = frame.loc[:, samples].join(annotation.set_index("Gene_ID")["Gene_Symbol"])
    candidates = candidates[candidates.Gene_Symbol.isin(genes)].copy()
    candidates["mean"] = candidates[samples].mean(axis=1)
    candidates = candidates.sort_values("mean", ascending=False).drop_duplicates("Gene_Symbol")
    result = candidates.set_index("Gene_Symbol")[samples].reindex(genes)
    if not np.isfinite(result).all().all():
        raise ValueError(f"Missing or non-finite expression: {result.index[result.isna().any(axis=1)].tolist()}")
    return result


def exact_label_p(x, y):
    values = np.r_[x, y]
    masks = np.array(list(combinations(range(len(values)), len(x))))
    selection = values[masks].sum(axis=1)
    diffs = selection / len(x) - (values.sum() - selection) / len(y)
    p = np.mean(np.abs(diffs) >= abs(x.mean() - y.mean()) - 1e-10)
    return p, len(diffs)


def welch_interval(x, y):
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    margin = stats.t.ppf(.975, df) * np.sqrt(vx + vy)
    delta = x.mean() - y.mean()
    return delta - margin, delta + margin


def paired_dnl(annotation):
    manifest = pd.read_csv(MSA / "04a_SameRat_Matched_Animal_Manifest_n8_TA_vWAT.csv").dropna(
        subset=["Liver_Sample", "vWAT_Sample"]
    ).reset_index(drop=True)
    if not manifest.Genetic_Rat_ID.is_unique or manifest.Group.value_counts().to_dict() != {
        "SC": 3, "SE": 1, "OVXC": 1, "OVXE": 2
    }:
        raise ValueError("Unexpected vWAT–liver pairing")
    liver = pd.read_csv(MSA / "01_NormLog2_Macrogen_Liver_n12.csv", index_col=0)
    fat = pd.read_csv(MSA / "01_NormLog2_vWAT_clean_n8.csv", index_col=0)
    fat_genes = expression_by_symbol(fat, manifest.vWAT_Sample.tolist(), DNL, annotation)
    liver_genes = expression_by_symbol(liver, manifest.Liver_Sample.tolist(), DNL, annotation)
    columns = ["Genetic_Rat_ID", "Group", "vWAT_Sample", "Liver_Sample"]
    scores = manifest[columns].assign(
        liver_score=liver_genes.mean().to_numpy(), vWAT_score=fat_genes.mean().to_numpy()
    )
    scores["liver_minus_vWAT"] = scores.liver_score - scores.vWAT_score
    write(scores, "01a_matched_liver_vwat_scores.csv")
    write(scores.groupby("Group")[["liver_score", "vWAT_score", "liver_minus_vWAT"]].agg(
        ["count", "mean", "std"]).reset_index().set_axis(
            ["Group"] + [f"{column}_{stat}" for column in ("liver", "vWAT", "difference")
                         for stat in ("n", "mean", "sd")], axis=1), "01b_matched_liver_vwat_groups.csv")
    contrasts = []
    per_gene = []
    for name, (first, second) in CONTRASTS.items():
        a, b = scores.Group == first, scores.Group == second
        x, y = scores.loc[a, "liver_minus_vWAT"].to_numpy(), scores.loc[b, "liver_minus_vWAT"].to_numpy()
        dl = liver_genes.iloc[:, a.to_numpy()].mean(axis=1) - liver_genes.iloc[:, b.to_numpy()].mean(axis=1)
        dv = fat_genes.iloc[:, a.to_numpy()].mean(axis=1) - fat_genes.iloc[:, b.to_numpy()].mean(axis=1)
        dd = (dl - dv).to_numpy()
        leave_rat_out = [np.delete(x, i).mean() - y.mean() for i in range(len(x)) if len(x) > 1]
        leave_rat_out += [x.mean() - np.delete(y, i).mean() for i in range(len(y)) if len(y) > 1]
        lo, hi, p, allocations = np.nan, np.nan, np.nan, np.nan
        if min(len(x), len(y)) >= 2:
            lo, hi = welch_interval(x, y)
            p, allocations = exact_label_p(x, y)
        contrasts.append(dict(
            contrast=name, n_first=len(x), n_second=len(y), liver_delta=dl.mean(), vWAT_delta=dv.mean(),
            difference_of_deltas=x.mean() - y.mean(), welch_ci_low=lo, welch_ci_high=hi,
            exact_exchangeability_p=p, allocations=allocations, genes_liver_up_vWAT_down=int(((dl > 0) & (dv < 0)).sum()),
            leave_one_gene_low=(dd.sum() - dd.max()) / (len(dd) - 1),
            leave_one_gene_high=(dd.sum() - dd.min()) / (len(dd) - 1),
            leave_one_rat_low=min(leave_rat_out), leave_one_rat_high=max(leave_rat_out),
        ))
        per_gene.append(pd.DataFrame(dict(contrast=name, gene=DNL, liver_delta=dl.to_numpy(), vWAT_delta=dv.to_numpy())))
    write(pd.DataFrame(contrasts), "01c_matched_liver_vwat_contrasts.csv")
    write(pd.concat(per_gene), "01d_matched_liver_vwat_gene_effects.csv")


def liver_zonation(annotation):
    source = pd.read_csv(LIVER / "02a_Liver_CellType_Zonation_GenePanel_DE.csv")
    portal = source.loc[source.Panel.eq("Hepatocyte_Zone1_Periportal"), "Gene"].tolist()
    central = source.loc[source.Panel.eq("Hepatocyte_Zone3_Pericentral"), "Gene"].tolist()
    if len(portal) != 20 or len(central) != 20 or len(set(portal + central)) != 40:
        raise ValueError("Unexpected zonation panels")
    matrix = pd.read_csv(LIVER_QC / "01_Expression_Matrices/Liver_12samples_edgeR_TMM_logCPM.csv", index_col="Gene_ID")
    manifest = pd.read_csv(DE_QC / "metadata/all48_metadata.csv")
    manifest = manifest[manifest["sample"].isin(matrix.columns)].set_index("sample").loc[matrix.columns]
    genes = expression_by_symbol(matrix, list(matrix.columns), portal + central, annotation)
    donors = manifest.groupby("Genetic_Rat_ID").Group.agg(["first", "nunique", "size"])
    if len(donors) != 11 or donors["nunique"].max() != 1 or donors["size"].max() != 2:
        raise ValueError("Unexpected liver donor assignments")
    unique = genes.T.groupby(manifest.Genetic_Rat_ID).mean().T
    animals = unique.columns
    clean = animals[donors.loc[animals, "size"].eq(1)]
    rows, by_rat = [], []
    for subset_name, ids in [("merge_duplicate_mean_logCPM", animals), ("exclude_duplicate_donor", clean)]:
        groups = donors.loc[ids, "first"]
        settings = [("all_40", portal, central), ("exclude_Sds", [g for g in portal if g != "Sds"], central)]
        settings.extend((f"leave_gene_out_{g}", [x for x in portal if x != g], [x for x in central if x != g])
                        for g in portal + central if g != "Sds")
        for panel, pp, pc in settings:
            s = pd.DataFrame(dict(group=groups, periportal=unique.loc[pp, ids].mean(),
                                  pericentral=unique.loc[pc, ids].mean()))
            s["portal_minus_central"] = s.periportal - s.pericentral
            if panel == "all_40":
                by_rat.append(s.reset_index().assign(subset=subset_name))
            for outcome in s.columns[1:]:
                g = s.groupby("group")[outcome]
                mu, size, sd = g.mean().reindex(GROUPS), g.size().reindex(GROUPS), g.std().reindex(GROUPS)
                df = len(s) - len(GROUPS)
                pooled = np.sum((size - 1) * sd ** 2) / df
                for name, coef in (
                    ("OVXE_vs_SC", [-1, 0, 0, 1]),
                    ("OVXE_vs_OVXC", [0, 0, -1, 1]),
                    ("OVX_average_over_diets", [-.5, -.5, .5, .5]),
                    ("ethanol_average_over_surgeries", [-.5, .5, -.5, .5]),
                    ("OVX_by_ethanol", [1, -1, -1, 1]),
                ):
                    delta = float(np.dot(coef, mu))
                    se = np.sqrt(pooled * np.sum(np.square(coef) / size))
                    margin = se * stats.t.ppf(.975, df)
                    x, y = s.loc[s.group.eq("OVXE"), outcome].to_numpy(), s.loc[s.group.eq("SC"), outcome].to_numpy()
                    p_exact, _ = exact_label_p(x, y) if name == "OVXE_vs_SC" else (np.nan, np.nan)
                    rows.append(dict(subset=subset_name, panel=panel, outcome=outcome, contrast=name,
                                     n=len(s), n_SC=size["SC"], n_SE=size["SE"], n_OVXC=size["OVXC"],
                                     n_OVXE=size["OVXE"], estimate=delta, ci_low=delta-margin, ci_high=delta+margin,
                                     df=df, p_pooled=2 * stats.t.sf(abs(delta/se), df),
                                     p_exact_two_group=p_exact))
    summary = pd.DataFrame(rows)
    main = summary.subset.eq("merge_duplicate_mean_logCPM") & summary.panel.eq("all_40") & summary.outcome.eq("portal_minus_central")
    summary.loc[main, "q_BH_5_contrasts"] = multipletests(summary.loc[main, "p_pooled"], method="fdr_bh")[1]
    write(pd.concat(by_rat), "02a_liver_zonation_scores.csv")
    write(summary, "02b_liver_zonation_specificity.csv")


def read_metabolites():
    workbook, = ROOT.glob("*44ea.xlsx")
    raw = pd.read_excel(workbook, sheet_name="Raw data", header=None)
    group_label = dict(zip(("Control", "SD-E", "OVX-C", "OVX-E"), GROUPS))
    suffix = {"Liver": "Liver", "Pancreas": "Pancreas", "Fat": "Fat", "iWAT": "iWAT",
              "Brown Fat": "BAT", "Femoral Muscle": "Femoral", "Soleus Muscle": "Soleus",
              "EDL Muscle": "EDL", "TA Muscle": "TA", "Gastronecnimus Muscle": "Gastroc", "Blood": "Blood"}
    cols = []
    for name in raw.iloc[6, 28:72]:
        prefix, = [prefix for prefix in group_label if name.startswith(prefix)]
        cols.append((suffix[name[len(prefix):].strip(" -")], group_label[prefix]))
    conc = raw.iloc[8:, 28:72].apply(pd.to_numeric, errors="coerce").copy()
    conc.columns = pd.MultiIndex.from_tuples(cols)
    info = raw.iloc[8:, [0, 1, 22, 23, 24, 27]].set_axis(
        ["Analyte", "Class", "LOD", "ULOQ", "LLOQ", "Classification"], axis=1
    ).copy()
    info["Classification"] = info.Classification.str.strip()
    info[["LOD", "ULOQ", "LLOQ"]] = info[["LOD", "ULOQ", "LLOQ"]].apply(pd.to_numeric, errors="coerce")
    if conc.shape != (630, 44) or not conc.columns.is_unique or not info.Analyte.is_unique:
        raise ValueError("Unexpected metabolomics workbook layout")
    return info, conc


def metabolite_concordance():
    info, raw = read_metabolites()
    valid = info.Classification.isin(["Quantitative", "Relative Quantitative", "Quantitative with Restrictions"])
    finite = raw.notna() & raw.gt(0) & np.isfinite(raw)
    bounds = finite & raw.ge(info.LOD, axis=0) & (raw.le(info.ULOQ, axis=0) | info.ULOQ.isna().to_numpy()[:, None])
    quant = bounds & raw.ge(info.LLOQ, axis=0) & raw.le(info.ULOQ, axis=0)
    clean_classes = ~info.Class.isin(PANCREAS_QC_CLASSES)
    serum_quant4 = valid & quant["Blood"].all(axis=1)
    write(info.assign(vendor_validated_class=valid, serum_in_range_all4=serum_quant4), "03a_metabolite_panel_membership.csv")

    summaries, paired, classes = [], [], []
    for contrast, (first, second) in CONTRASTS.items():
        lfc = pd.DataFrame({organ: np.log2(raw[(organ, first)].where(finite[(organ, first)]))
                                    - np.log2(raw[(organ, second)].where(finite[(organ, second)]))
                            for organ in ORGANS + ("Blood",)})
        tissue2 = {organ: bounds[[(organ, second), (organ, first)]].all(axis=1) for organ in ORGANS}
        quant2 = {organ: quant[[(organ, second), (organ, first)]].all(axis=1) for organ in ORGANS}
        qcpan = tissue2["Pancreas"] & clean_classes
        for organ in ORGANS:
            mask = valid & bounds[[("Blood", second), ("Blood", first)]].all(axis=1) & tissue2["Liver"] & tissue2[organ]
            if organ == "Pancreas":
                mask &= clean_classes
            for name, use in [("same_analytes_vendor_valid_geLOD", mask),
                              ("same_analytes_serum_all4_LLOQ_ULOQ", mask & serum_quant4)]:
                z = lfc.loc[use]
                if len(z) < 3:
                    continue
                r_l = stats.spearmanr(z.Liver, z.Blood).statistic
                r_o = stats.spearmanr(z[organ], z.Blood).statistic
                paired.append(dict(contrast=contrast, comparison=name, organ=organ, n_analytes=len(z),
                                   rho_liver_serum=r_l, rho_comparator_serum=r_o, delta_rho=r_l-r_o))

        all_organs = pd.DataFrame(tissue2).all(axis=1)
        qc_organs = tuple(o for o in ORGANS if o not in QC_COMPARATOR_EXCLUSIONS.get(contrast, set()))
        qc_organs_common = pd.DataFrame(tissue2).loc[:, list(qc_organs)].all(axis=1)
        strict_tri = serum_quant4 & tissue2["Liver"] & qcpan
        panels = [
            ("all_organs_geLOD_validated", ORGANS, valid & bounds[[("Blood", first), ("Blood", second)]].all(axis=1)
             & all_organs & clean_classes),
            ("all_organs_serum_LLOQ_ULOQ", ORGANS, serum_quant4 & all_organs & clean_classes),
            ("exclude_flagged_organs_serum_LLOQ_ULOQ", qc_organs,
             serum_quant4 & qc_organs_common & clean_classes),
            ("triad_serum_LLOQ_ULOQ", ("Liver", "Pancreas"), strict_tri),
            ("triad_all_tissues_vendor_LLOQ_ULOQ", ("Liver", "Pancreas"),
             strict_tri & quant2["Liver"] & quant2["Pancreas"]),
        ]
        for name, organs, mask in panels:
            x = lfc.loc[mask]
            grouped = info.loc[mask, "Class"].groupby(info.loc[mask, "Class"]).groups
            for source, target in [(organ, "Blood") for organ in organs] + [("Liver", "Pancreas")]:
                r = stats.spearmanr(x[source], x[target]).statistic if len(x) >= 3 else np.nan
                within_class = []
                omit_class = []
                for cls, idx in grouped.items():
                    if len(idx) >= 4 and x.loc[idx, source].nunique() > 1 and x.loc[idx, target].nunique() > 1:
                        rr = stats.spearmanr(x.loc[idx, source], x.loc[idx, target]).statistic
                        within_class.append(rr)
                        classes.append(dict(contrast=contrast, panel=name, source=source, target=target,
                                            chemical_class=cls, n_analytes=len(idx), within_class_rho=rr))
                    remain = x.drop(idx)
                    if len(remain) >= 3:
                        omit_class.append(stats.spearmanr(remain[source], remain[target]).statistic)
                summaries.append(dict(contrast=contrast, panel=name, source=source, target=target,
                                      n_analytes=len(x), n_classes=len(grouped), spearman_rho=r,
                                      n_classes_ge4=len(within_class),
                                      equal_class_mean_rho=np.mean(within_class) if within_class else np.nan,
                                      leave_class_out_min=min(omit_class, default=np.nan),
                                      leave_class_out_max=max(omit_class, default=np.nan)))
    write(pd.DataFrame(summaries), "03b_common_metabolite_profile_concordance.csv")
    write(pd.DataFrame(paired), "03c_liver_vs_each_organ_equal_analytes.csv")
    write(pd.DataFrame(classes), "03d_within_class_concordance.csv")


def partial_correlation(x, y, design):
    rank = np.linalg.matrix_rank(design)
    rx = x - design @ np.linalg.lstsq(design, x, rcond=None)[0]
    ry = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
    df = len(x) - rank - 1
    if df <= 0 or min(rx.std(), ry.std()) < 1e-10:
        return np.nan, np.nan, df
    r = stats.pearsonr(rx, ry).statistic
    t = r * np.sqrt(df / max(1 - r*r, 1e-15))
    return r, 2 * stats.t.sf(abs(t), df), df


def bone_ta_sensitivity():
    reference = OUTPUTS / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20" / "tables"
    pairs = pd.read_csv(reference / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
    if len(pairs) != 225:
        raise ValueError("The Figure 4 test family must contain 225 pairs")
    cw = pd.read_csv(OUTPUTS / "BM_First_Cumulative_Hypothesis_2026-11-13/tables/Genetic_Animal_Crosswalk_48libs.csv")
    bm = cw.loc[cw.Tissue.eq("Bone")].set_index("Genetic_Rat_ID")
    ta = cw.loc[cw.Tissue.eq("TA")].set_index("Genetic_Rat_ID")
    matched = ta.index[ta.index.isin(bm.index)]
    if len(matched) != 10 or not ta.loc[matched, "Group"].equals(bm.loc[matched, "Group"]):
        raise ValueError("Unexpected bone–TA pairings")
    bs, ts = bm.loc[matched, "Sample_ID"], ta.loc[matched, "Sample_ID"]
    metadata = pd.read_csv(OUTPUTS / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/meta_bm.csv", index_col=0)
    cov = metadata.loc[bm.Sample_ID]
    expr = pd.read_csv(ROOT / "Macrogen n=3/result_RNAseq/Expression_profile/StringTie/Expression_Profile.rn6.gene.txt",
                       sep="\t", usecols=["Gene_Symbol"] + [f"{s}_Read_Count" for s in cw.Sample_ID])
    counts = expr.groupby("Gene_Symbol").sum()
    counts.columns = counts.columns.str.removesuffix("_Read_Count")
    values = np.log2(1 + counts.divide(counts.sum()) * 1e6)
    carryover = cov.muscle133_z.to_numpy()
    carry_design = np.column_stack([pd.get_dummies(cov.group, dtype=float), carryover])
    intercept = np.ones((len(matched), 1))
    group_design = np.column_stack([intercept, pd.get_dummies(ta.loc[matched, "Group"], drop_first=True, dtype=float)])
    rows, point_rows = [], []
    for lig, target in zip(pairs.Bone_Ligand, pairs.TA_DEG, strict=True):
        unadjusted_bm = values.loc[lig, bm.Sample_ID].to_numpy()
        carry_coef = np.linalg.lstsq(carry_design, unadjusted_bm, rcond=None)[0][-1]
        clean_bm = pd.Series(unadjusted_bm - carryover * carry_coef, index=bm.Sample_ID)
        x, y = clean_bm.loc[bs].to_numpy(), values.loc[target, ts].to_numpy()
        local = values.loc[lig, ts].to_numpy()
        for label, design in (
            ("local_TA_ligand_only", np.column_stack([intercept, local])),
            ("four_level_group_only", group_design),
            ("group_and_local_TA_ligand", np.column_stack([group_design, local])),
        ):
            has_local = label != "four_level_group_only"
            has_group = label != "local_TA_ligand_only"
            group_rank = np.linalg.matrix_rank(group_design if has_group else intercept)
            r, p, df = partial_correlation(x, y, design)
            if has_local and (np.linalg.matrix_rank(design) == group_rank):
                r, p = np.nan, np.nan
            rows.append(dict(ligand=lig, target=target, model=label, n=len(x), df=df, r=r, p=p))
        if (lig, target) == ("Pappa2", "Insr"):
            groups = ta.loc[matched, "Group"].to_numpy()
            indices = [np.flatnonzero(groups == group) for group in GROUPS]
            observed = partial_correlation(x, y, group_design)[0]
            null = []
            for assignment in product(*(permutations(idx) for idx in indices)):
                shuffled = y.copy()
                for idx, perm in zip(indices, assignment, strict=True):
                    shuffled[idx] = y[list(perm)]
                null.append(partial_correlation(x, shuffled, group_design)[0])
            point_rows.append(dict(ligand=lig, target=target, model="four_level_group_only",
                                   within_group_n_permutations=len(null),
                                   within_group_exact_p=np.mean(np.abs(null) >= abs(observed) - 1e-10)))
    screen = pd.DataFrame(rows)
    for _, model in screen.groupby("model"):
        adjusted = multipletests(model.p.fillna(1.0), method="fdr_bh")[1]
        screen.loc[model.index, "BH_q_225"] = pd.Series(adjusted, index=model.index).where(model.p.notna())
    write(screen, "04a_bone_ta_group_and_local_sensitivity.csv")
    write(pd.DataFrame(point_rows), "04b_pappa2_insr_exact_within_group.csv")


def curated_enzyme_sensitivity():
    pairs = pd.read_csv(LIVER / "04a_Liver_EnzymeRNA_vs_Metabolite_Coupling.csv")
    if len(pairs) != 25 or int(pairs.Biochemically_Concordant_OESC.sum()) != 23:
        raise ValueError("Unexpected liver enzyme–metabolite reference table")
    # Use the same signs as the source code, fixed before the contrast comparison.
    inverse = {("Sds", "Ser"), ("Gpt", "Ala"), ("Ass1", "Cit"), ("Mlxipl", "H1"),
               ("Cd36", "FA(18:2)"), ("Cyp8b1", "CDCA"), ("Cpt1a", "RATIO_LONGAC_C2")}
    pairs["original_expected_sign"] = [-1 if key in inverse else 1 for key in
                                       zip(pairs.Enzyme_Gene, pairs.Metabolite_Metric, strict=True)]
    summary = []
    for contrast, rna, metabolite, q in (
        ("OVXE_vs_SC", "RNA_OVXE_lfc", "Metab_OESC_lfc", "RNA_OVXE_q"),
        ("OVXE_vs_OVXC", "RNA_OEOC_lfc", "Metab_OEOC_lfc", "RNA_OEOC_q"),
        ("OVXC_vs_SC", "RNA_OVXC_lfc", "Metab_OCSC_lfc", None),
    ):
        measurable = pairs[rna].notna() & pairs[metabolite].notna() & pairs[rna].ne(0) & pairs[metabolite].ne(0)
        observed = (pairs.original_expected_sign * np.sign(pairs[rna])).eq(np.sign(pairs[metabolite]))
        pairs[f"{contrast}_sign_agreement"] = observed.where(measurable)
        for name, keep in (("all_rows", pd.Series(True, index=pairs.index)),
                           ("source_RNA_q_under_05", pairs[q].lt(.05) if q else None)):
            if keep is None:
                continue
            summary.append(dict(contrast=contrast, rows=name, n_measurable=int((keep & measurable).sum()),
                                n_agree=int((keep & measurable & observed).sum())))
    write(pairs, "05a_curated_enzyme_metabolite_contrast_audit.csv")
    write(pd.DataFrame(summary), "05b_curated_enzyme_metabolite_summary.csv")


def five_muscle_sensitivity():
    profiles = pd.read_csv(
        OUTPUTS / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables/"
        "13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv", index_col="Muscle"
    )
    metabolites = pd.read_csv(
        OUTPUTS / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/"
        "04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv", index_col="Indicator"
    )
    indicators = ["AC_Long_Sum", "Ratio_IncompleteBetaOx_LongAC_over_C2", "BCAA_Sum"]
    profiles = profiles.join(metabolites.loc[indicators].T)
    traits = ["Myh4_TypeIIb_Pct", "log10_Mass_mg", "Direct_Periosteal_Shaft"]
    outcomes = ["Repro_All931_Clean_rho", "Repro_4CanonAxes_Clean_SignPct", "Mod_ECM_Fibrosis_OEOC"] + indicators
    write(profiles[traits + outcomes].reset_index(), "06a_five_muscle_profiles.csv")
    rows = []
    for omitted in ["none", *profiles.index]:
        x = profiles if omitted == "none" else profiles.drop(omitted)
        for source in traits:
            for target in [c for c in traits if c != source] + outcomes:
                rho = stats.spearmanr(x[source], x[target]).statistic
                rows.append(dict(omitted=omitted, n_muscle_types=len(x), trait=source, target=target, rho=rho))
    design = np.column_stack([np.ones(len(profiles)), profiles[traits]])
    rank = np.linalg.matrix_rank(design)
    write(pd.DataFrame(rows), "06b_five_muscle_leave_one_type_out.csv")
    write(pd.DataFrame([dict(n_muscle_types=len(profiles), design_rank=rank,
                             residual_df_for_joint_descriptive_model=len(profiles) - rank)]), "06c_five_muscle_design.csv")


def external_alcohol_only():
    willis = pd.read_excel(OUT / "Willis_2026_DataS1.xlsx", sheet_name="Fig2A-B", header=1)
    spatial = pd.read_csv(LIVER / "02e_GSE192741_Spatial_40Genes_LOGO_9Layer_Profiles.csv")
    spatial_map = dict(zip(spatial.Rat_Gene, spatial.Mouse_Ortholog, strict=True))
    panels = [("Liver", label, dict(zip(frame.Rat_Gene, frame.Mouse_Ortholog)), 1)
              for label, frame in spatial.groupby("Zone_Panel", sort=False)]
    panels += [("Liver", "DNL", {g: spatial_map.get(g, g) for g in DNL}, 1)]
    panels += [("TA", "FAP_high_markers", {g: g for g in ["Sfrp2", "Col6a6", "Fap"]}, 1),
               ("TA", "myogenic_markers", {g: g for g in ["Myod1", "Sdc4"]}, -1)]
    rows, summaries = [], []
    for tissue, panel, mapping, direction in panels:
        appendix = "" if tissue == "Liver" else ".1"
        de_mouse = willis[[c + appendix for c in ("external_gene_name", "logFC", "adj.P.Val")]].copy()
        de_mouse.columns = ["symbol", "mouse_etoh_lfc", "mouse_etoh_q"]
        de_mouse = de_mouse.dropna(subset=["symbol"]).set_index("symbol")
        harmonized = OUTPUTS / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14/tables"
        rat = pd.read_csv(harmonized / f"01_Full4Organ_DESeq2_edgeR_{tissue}.csv.gz")
        rat = rat.sort_values("baseMean", ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
        stats_columns = [f"{contrast}_{stat}" for contrast in ("SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC")
                         for stat in ("lfc", "q")]
        panel_data = pd.DataFrame(dict(rat_symbol=list(mapping), mouse_symbol=list(mapping.values())))
        if set(mapping.values()) & set(de_mouse.index[de_mouse.index.duplicated()]):
            raise ValueError(f"Duplicated mouse ortholog in {panel}")
        panel_data = panel_data.join(rat[stats_columns].add_prefix("rat_"), on="rat_symbol")
        panel_data = panel_data.join(de_mouse, on="mouse_symbol")
        rows.append(panel_data.assign(tissue=tissue, panel=panel, rat_manuscript_marker_sign=direction))
        common = panel_data.dropna(subset=["mouse_etoh_lfc"] + [f"rat_{c}_lfc" for c in
                                                               ("SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC")])
        for contrast in ("SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC"):
            summaries.append(dict(
                tissue=tissue, panel=panel, n_expected=len(mapping), n_common=len(common), rat_contrast=contrast,
                mouse_mean_lfc=common.mouse_etoh_lfc.mean(), rat_mean_lfc=common[f"rat_{contrast}_lfc"].mean(),
                same_sign=int((np.sign(common.mouse_etoh_lfc) == np.sign(common[f"rat_{contrast}_lfc"])).sum()),
                mouse_positive=int(common.mouse_etoh_lfc.gt(0).sum()),
                mouse_q05=int(common.mouse_etoh_q.lt(.05).sum()),
                mouse_in_manuscript_marker_direction=int((direction * common.mouse_etoh_lfc > 0).sum()),
            ))
    write(pd.concat(rows), "07a_alcohol_only_external_gene_effects.csv")
    write(pd.DataFrame(summaries), "07b_alcohol_only_external_panel_summary.csv")


if __name__ == "__main__":
    annotation = pd.read_csv(DE_QC / "inputs/gene_annotation.csv")
    paired_dnl(annotation)
    liver_zonation(annotation)
    metabolite_concordance()
    bone_ta_sensitivity()
    curated_enzyme_sensitivity()
    five_muscle_sensitivity()
    external_alcohol_only()
    print(f"Python analysis completed with pandas {pd.__version__}, NumPy {np.__version__}, SciPy {scipy.__version__}")
