
"""Generate corrected source tables for the 2026-12-09 statistical revision."""
from contextlib import redirect_stdout
import io
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

REVISION = Path(__file__).resolve().parents[1]
OUT = REVISION / "supplementary"
OUTPUTS = REVISION.parents[1]
AXIS = OUTPUTS / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09"
TA = OUTPUTS / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20" / "tables"


def source(prefix):
    return pd.read_csv(next((AXIS / "tables").glob(prefix + "*")))


def save(frame, filename):
    frame.to_csv(OUT / filename, index=False)


def bh(p):
    return multipletests(p, method="fdr_bh")[1]


def go_full_family():
    ranks = pd.read_csv(OUTPUTS / "OVX_Aging_Senescence_2026-10-21/ranks/TA_muscle__OVXE_vs_SC__all_genes.csv")
    ranks = ranks[np.isfinite(ranks.stat) & np.isfinite(ranks.BH_q_all_finite_tests)]
    ids = ranks.Gene_ID.astype(int).astype(str)
    by_symbol = dict(zip(ranks.Gene_Symbol, ids))
    universe = set(ids[ranks.baseMean >= 20])
    pairs = pd.read_csv(TA / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
    pairs = pairs[~pairs.Is_Clock_Gene]
    selections = {
        "LR84": pairs, "NN70": pairs[pairs.Evidence_Source.str.contains("NicheNet_Top250")],
        "LocalFDR32": pairs[pairs.CtrlLocal_BH_q < 0.05],
    }
    keys = {k: {by_symbol[s] for s in df.TA_DEG if s in by_symbol} & universe for k, df in selections.items()}
    assert len(universe) == 15693
    assert list(map(len, keys.values())) == [84, 70, 32]
    rows = []
    gmt = OUTPUTS / "OVX_GO_GSEA_2026-10-19" / "rat_GO_gene_sets_10_1000.gmt"
    for line in gmt.read_text(encoding="utf-8").splitlines():
        term, description, *members = line.split("\t")
        expressed = set(members) & universe
        if not 10 <= len(expressed) <= 500:
            continue
        entry = {"GO_ID": term, "Description": description, "Expressed_term_size": len(expressed)}
        for name, selected in keys.items():
            overlap = len(expressed & selected)
            entry[f"Overlap_{name}"] = overlap
            entry[f"Fold_{name}"] = (overlap / len(selected)) / (len(expressed) / len(universe))
            entry[f"p_{name}"] = hypergeom.sf(overlap - 1, len(universe), len(expressed), len(selected))
        rows.append(entry)
    full = pd.DataFrame(rows)
    assert len(full) == 7305
    for name in keys:
        full[f"q_{name}"] = bh(full[f"p_{name}"])
    save(full.sort_values("p_LR84"), "TA_GO_7305_terms.csv")
    print(full[full.GO_ID.isin(["GO:0141091","GO:0007219","GO:0000045","GO:0045445",
                               "GO:1903053","GO:0032868"])][["GO_ID", "Fold_LR84","q_LR84","q_NN70"]].to_string(index=False))


def metabolite_tables():
    d = source("02a_")
    levels = [
        "4/4 within stated limits", "4/4 above LLOQ; ULOQ exceeded",
        "4/4 above LOD; quantitation limited", "2–3 above LOD", "0–1 above LOD", "Not validated",
    ]
    d["Blood_QuantStatus"] = np.select(
        [d.Blood_Audit_Grade.str.startswith("Grade_A") & d.Blood_N_in_QuantRange.eq(4),
         d.Blood_Audit_Grade.str.startswith("Grade_A"),
         d.Blood_Audit_Grade.str.startswith("Grade_B"),
         d.Blood_Audit_Grade.str.startswith("Grade_C"),
         d.Blood_Audit_Grade.str.startswith("Grade_D")],
        levels[:-1], default=levels[-1],
    )
    assert d.Blood_QuantStatus.value_counts().reindex(levels).tolist() == [60,12,229,102,128,99]
    for suffix, control in [("OESC", "SC"), ("OEOC", "OVXC")]:
        both = d[[f"Blood_{control}_uM", "Blood_OVXE_uM"]]
        lower = d[["LOD_uM", "LLOQ_uM"]].max(axis=1)
        unvalidated = d.Blood_QuantStatus.eq("Not validated")
        quantified = both.ge(lower, axis=0).all(axis=1) & both.le(d.ULOQ_uM, axis=0).all(axis=1)
        quantified &= d.LLOQ_uM.gt(0) & d.ULOQ_uM.gt(0) & ~unvalidated
        d[f"Blood_{suffix}_quantitative_log2FC"] = d[f"Blood_{suffix}_lfc"].where(quantified)
        d[f"Blood_{suffix}_status"] = np.select(
            [unvalidated, both.lt(d.LOD_uM, axis=0).any(axis=1),
             both.gt(d.ULOQ_uM.where(d.ULOQ_uM.gt(0)), axis=0).any(axis=1), quantified],
            ["Not validated", "Below LOD", "Above ULOQ", "In range"],
            default="Detected; quantitative limits unmet or unavailable",
        )
    save(d, "Blood630_analytical_limits.csv")
    relays = source("02b_").rename(columns={"Relay_Category":"Original_threshold_pattern"})
    relays["Liver_comparator"] = np.where(relays.Liver_Rob_lfc.isna(),"Unavailable","Observed")
    relays = relays.merge(d[["Analyte","Blood_OESC_status","Blood_OEOC_status"]], on="Analyte", validate="many_to_one")
    relays["Blood_contrast_status"] = np.where(relays.Contrast.eq("OESC"), relays.Blood_OESC_status, relays.Blood_OEOC_status)
    pattern_labels = {
        "1": "White-muscle + adipose concordance", "2": "White-muscle + liver + adipose concordance",
        "3": "Liver + adipose concordance", "4": "Adipose concordance", "5": "White-muscle concordance",
        "6": "Liver concordance", "7": "Blood threshold only", "8": "White-muscle shift; small blood difference",
        "9": "White-muscle shift; blood detection limited",
    }
    relays["Descriptive_pattern"] = relays.Original_threshold_pattern.str.extract(r"^(\d)_")[0].map(pattern_labels)
    save(relays.drop(columns=["Original_threshold_pattern","Blood_OESC_status","Blood_OEOC_status"]), "Organ_metabolite_patterns.csv")
    for pre, target in [("02c_", "Pairwise_metabolite_profiles.csv"), ("02d_", "Matched_analyte_profile_ranks.csv")]:
        c = source(pre)
        c = c.drop(columns=[k for k in c if k.startswith(("P_", "p_"))])
        c.insert(0,"Animals_per_group",1)
        save(c,target)


def ligand_tables():
    d = source("03c_")
    d["Pass_OESC_BH"] = d.TA_OESC_q.lt(.05)
    d["Pass_OEOC_BH"] = d.TA_OEOC_q.lt(.05)
    d["Pass_Interaction_BH"] = d.TA_Int_q.lt(.05)
    d["vWAT_TPM_exceeds_TA"] = d.vWAT_MeanTPM.gt(d.TA_MeanTPM)
    d["Origin_Class"] = d.Origin_Class.str[:6].map(
        {"Class1":"Class 1 – TA-enriched RNA", "Class2":"Class 2 – higher bone/liver RNA",
         "Class3":"Class 3 – below TA/vWAT threshold"})
    assert d.Pass_OESC_BH.sum() == 67
    assert d.vWAT_TPM_exceeds_TA.sum() == 39
    assert (d.In_UniProt_KW0964 & d.In_NicheNet).sum() == 22
    save(d, "TA_ligand_candidate_screen.csv")
    n = source("03d_")
    flags = n.filter(regex=r"^R21_.*_MWU_[pq]$").columns
    save(n.rename(columns={v: v + "_gene_rank_only" for v in flags}), "Adipose_ligand_target_screen.csv")


def correlations():
    src = next((AXIS / "scripts").glob("04_*"))
    env = {"__name__":"__main__","__file__":str(src)}
    with patch.object(pd.DataFrame, "to_csv"), redirect_stdout(io.StringIO()):
        exec(compile(src.read_text(encoding="utf-8"), str(src), "exec"), env)
    main = env["df_04d"]
    rows = []
    for prefix, label, idx, organ_key, ta_key in [
        ("Bone","Whole bone","idx_bt","bm_sec_bt","ta_sec_bt"),
        ("Liver","Liver","idx_lt","lv_sec_lt","ta_sec_lt"),
    ]:
        sub = env[idx]
        g = env["grp8_dum"][sub]
        identifiers = env["man_df"].iloc[sub].Genetic_Rat_ID
        pc = env["partial_corr_df"]
        for outcome, y_all in env["VWAT_OUTCOMES"].items():
            target = y_all[sub]
            for x, z, exposure, covariate in [
                (env[organ_key],env[ta_key],label,"TA"),
                (env[ta_key],env[organ_key],"TA",label),
            ]:
                r, p, df = pc(x,target,z)
                gr, gp, gd = pc(x,target,np.column_stack([z,g]))
                loo, r_min = env["loo_flips"](x,target,z)
                z_margin = 1.959964 / np.sqrt(len(sub)-4)
                ci = np.tanh(np.arctanh(np.clip(r, -0.999999, 0.999999)) + np.array([-z_margin,z_margin]))
                rows.append({
                    "Analysis_subset": f"{label}–TA–vWAT","Outcome":outcome,"Source_score":exposure,
                    "Conditioning_score":covariate,"n_animals":len(sub),"df":df,"r":r,
                    "Approx_CI95_low":ci[0],"Approx_CI95_high":ci[1],"p_nominal":p,
                    "LOO_sign_flips":loo,"LOO_min_abs_r":r_min,"Additional_group_r":gr,
                    "Additional_group_p_nominal":gp,"Additional_group_df":gd,"Animal_IDs":", ".join(identifiers),
                })
    data = pd.DataFrame(rows)
    data["q_BH_20_conditional_tests"] = bh(data.p_nominal)
    assert len(data) == 20 and round(data.q_BH_20_conditional_tests.min(),3) == .055
    save(data,"Organ_score_partial_correlations.csv")
    for code in ("04b", "04c"):
        a = env["df_"+code].copy()
        a["n_all_animals"] = len(env["man_df"])
        a["df_raw"] = 6
        a["df_clock"] = 5
        a["df_group"] = 3
        if code == "04b":
            fit_local = a.TA_Stress_Program.map({
                name: np.isfinite(x).all() and np.std(x) > 1e-8
                for name, x in env["vwat_local"].items()
            })
        else:
            local = env["vwat_nl2"]
            fit_local = a.Myokine.map({
                name: gid in local.index and np.std(local.loc[gid, env["s_vwat8"]].to_numpy(float)) > 1e-8
                for name in a.Myokine.unique() if (gid := env["pick_gid"](name, env["ta_nl2"])) is not None
            })
        a["df_local"] = np.where(fit_local,5,6)
        a["Local_fit"] = np.where(a.df_local.eq(5),"Adjusted","Raw fallback; invariant/unavailable local expression")
        if code == "04c":
            cls = set(env["ta_sec"].loc[env["ta_sec"].Origin_Class.str.startswith("Class1"),"Gene_Symbol"])
            a["Candidate_family"] = np.where(a.Myokine.isin(cls),"Class 1","Added canonical candidate")
            for covariate in ("Bone", "Liver"):
                available = a[f"Ctrl{covariate}_n7_p"].notna()
                a[f"n_{covariate.lower()}_fit"] = np.where(available,7,np.nan)
                a[f"df_{covariate.lower()}_fit"] = np.where(available,4,np.nan)
        save(a, {"04b":"TA_stress_partial_correlations.csv", "04c":"TA_ligand_partial_correlations.csv"}[code])
    print(data.nsmallest(3,"p_nominal").to_string(index=False))


if __name__ == "__main__":
    go_full_family()
    metabolite_tables()
    ligand_tables()
    correlations()

