"""
run_collectri_progeny_2026_12_29.py
High-Value Analysis #1:
  4-Organ x 4-Contrast Unbiased Transcription Factor Activity (CollecTRI rat 10116, ULM)
  & Signaling Pathway Activity (PROGENy mouse top-500 & top-100 sensitivity, MLM)
  + RNA-Binding Protein (RBP) Differential Expression Atlas across all 4 Macrogen organs.

Mathematically identical to decoupleR (Badia-i-Mompel et al. 2022) run_ulm / run_mlm:
  - Input: Primary DESeq2 Wald `stat` vector across ALL expressed genes per organ x contrast
    (WholeBone_n12 [muscle133_z-adjusted], TA_n12, vWAT_n8, Liver_n11 [unique rats]).
  - CollecTRI ULM: OLS t-statistic + two-sided P + full-universe BH FDR across all eligible TFs (minsize >= 5).
  - PROGENy MLM: Joint 14-pathway OLS t-statistic + two-sided P + BH FDR across all 14 pathways
    (and across all 56 organ x contrast tests as strict global sensitivity).
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29")
RES_DIR = BASE / "resources"
DE_DIR = BASE / "deseq2_stats"
OUT_DIR = BASE / "tables"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ORGANS = ["WholeBone_n12", "TA_n12", "vWAT_n8", "Liver_n11"]
CONTRASTS = ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC"]


def load_collectri_rat() -> pd.DataFrame:
    # Mouse CollecTRI (10090) has complete MGI gene symbols (~96%+ 1:1 with rat symbols),
    # whereas OmniPath 10116 leaves ~85% of proteins as unmapped UniProt accessions.
    df = pd.read_csv(RES_DIR / "collectri_mouse.tsv", sep="\t")
    df = df.dropna(subset=["source_genesymbol", "target_genesymbol"]).copy()
    df = df[~df["source_genesymbol"].astype(str).str.match(r"^[A-Z][0-9][A-Z0-9]{4,}$", na=False)].copy()
    df = df[~df["target_genesymbol"].astype(str).str.match(r"^[A-Z][0-9][A-Z0-9]{4,}$", na=False)].copy()

    def get_mor(row):
        inh = bool(row["consensus_inhibition"]) or (bool(row["is_inhibition"]) and not bool(row["is_stimulation"]))
        stim = bool(row["consensus_stimulation"]) or (bool(row["is_stimulation"]) and not bool(row["is_inhibition"]))
        if inh and not stim:
            return -1.0
        return 1.0

    df["mor"] = df.apply(get_mor, axis=1)
    net = (
        df.groupby(["source_genesymbol", "target_genesymbol"], as_index=False)["mor"]
        .mean()
        .assign(mor=lambda d: np.where(d["mor"] < 0, -1.0, 1.0))
    )
    net["target_lower"] = net["target_genesymbol"].str.lower()
    print(f"Loaded CollecTRI mouse->rat clean network: {len(net):,} edges, {net['source_genesymbol'].nunique()} TFs")
    return net


def load_progeny(top_n: int = 500) -> pd.DataFrame:
    df = pd.read_csv(RES_DIR / "progeny_mouse_full.csv")
    # Standard decoupleR PROGENy: select top `top_n` genes per pathway ranked by lowest p.value
    df_top = (
        df.sort_values(["pathway", "p.value"])
        .groupby("pathway", as_index=False)
        .head(top_n)
        .copy()
    )
    df_top["gene_lower"] = df_top["gene"].str.lower()
    print(f"Loaded PROGENy mouse (top={top_n}/pathway): {len(df_top):,} edges, {df_top['pathway'].nunique()} pathways")
    return df_top


def load_organ_stat_matrix(organ: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(DE_DIR / f"{organ}_primary_4contrasts_DESeq2.csv")
    df = df.dropna(subset=["Gene_Symbol", "stat"]).copy()
    df["sym_lower"] = df["Gene_Symbol"].astype(str).str.lower()
    # Collapse duplicate Gene_Symbols per contrast by highest baseMean
    df_col = (
        df.sort_values("baseMean", ascending=False)
        .drop_duplicates(subset=["Contrast", "sym_lower"])
    )
    piv = df_col.pivot(index="sym_lower", columns="Contrast", values="stat")
    piv = piv[CONTRASTS].dropna(how="any")
    return piv, df_col


def run_ulm_vectorized(y_vec: np.ndarray, gene_idx: dict[str, int], net_grouped: list[tuple[str, np.ndarray, np.ndarray]]) -> pd.DataFrame:
    """Exact decoupleR ULM: OLS y = b0 + b1*w + eps across all G expressed genes."""
    G = len(y_vec)
    y_c = y_vec - y_vec.mean()
    syy = float(np.dot(y_c, y_c))
    df_resid = G - 2
    rows = []
    for tf, idxs, mors in net_grouped:
        n_t = len(idxs)
        if n_t < 5:
            continue
        w_sum = float(mors.sum())
        w_sq = float(np.dot(mors, mors))
        sxx = w_sq - (w_sum * w_sum) / G
        if sxx <= 1e-12:
            continue
        # w_c dot y_c = sum(mors * y_c[idxs])
        sxy = float(np.dot(mors, y_c[idxs]))
        r = sxy / np.sqrt(sxx * syy)
        r = np.clip(r, -0.9999999, 0.9999999)
        t_val = r * np.sqrt(df_resid / (1.0 - r * r))
        p_val = float(2.0 * stats.t.sf(abs(t_val), df=df_resid))
        rows.append((tf, n_t, t_val, p_val))
    res = pd.DataFrame(rows, columns=["TF", "n_targets", "ULM_t", "pvalue"])
    res["FDR"] = multipletests(res["pvalue"], method="fdr_bh")[1]
    return res


def run_mlm_progeny(y_vec: np.ndarray, gene_list: list[str], prog_df: pd.DataFrame) -> pd.DataFrame:
    """Exact decoupleR MLM: joint OLS y = b0 + X*beta + eps across all 14 pathways."""
    pathways = sorted(prog_df["pathway"].unique())
    G = len(gene_list)
    g_map = {g: i for i, g in enumerate(gene_list)}
    X = np.zeros((G, len(pathways) + 1), dtype=float)
    X[:, 0] = 1.0  # intercept
    n_hits = []
    for j, pw in enumerate(pathways, 1):
        sub = prog_df.loc[prog_df["pathway"] == pw]
        cnt = 0
        for g, w in zip(sub["gene_lower"], sub["weight"]):
            idx = g_map.get(g)
            if idx is not None:
                X[idx, j] = w
                cnt += 1
        n_hits.append(cnt)

    # Exact OLS via QR / lstsq
    beta, _, _, _ = np.linalg.lstsq(X, y_vec, rcond=None)
    resid = y_vec - X @ beta
    df_resid = G - X.shape[1]
    sigma2 = float(np.dot(resid, resid)) / df_resid
    cov = sigma2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    t_vals = beta[1:] / se[1:]
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=df_resid)
    res = pd.DataFrame({
        "Pathway": pathways,
        "n_genes": n_hits,
        "MLM_t": t_vals,
        "pvalue": p_vals,
    })
    res["FDR_within"] = multipletests(res["pvalue"], method="fdr_bh")[1]
    return res


def main():
    col_net = load_collectri_rat()
    prog500 = load_progeny(500)
    prog100 = load_progeny(100)

    tf_all, prog500_all, prog100_all, rbp_all = [], [], [], []
    RBPS = [
        "Rbfox1", "Rbfox2", "Mbnl1", "Mbnl2", "Ptbp1", "Ptbp2", "Celf1", "Celf2",
        "Rbm20", "Rbm24", "Qki", "Esrp1", "Esrp2", "Khdrbs1", "Nova1", "Elavl1",
        "Srsf1", "Srsf2", "Srsf3", "Srsf4", "Srsf5", "Srsf6", "Srsf7", "Srsf9", "Srsf10",
        "Hnrnpa1", "Hnrnpa2b1", "Hnrnpk", "Hnrnpl", "Hnrnpm", "Zfp36", "Tia1", "Tial1",
    ]
    rbp_low = {r.lower() for r in RBPS}

    for org in ORGANS:
        piv, df_raw = load_organ_stat_matrix(org)
        genes = list(piv.index)
        g_idx = {g: i for i, g in enumerate(genes)}

        # Pre-index CollecTRI edges for this organ
        col_sub = col_net[col_net["target_lower"].isin(g_idx)]
        net_grouped = []
        for tf, grp in col_sub.groupby("source_genesymbol"):
            idxs = np.array([g_idx[g] for g in grp["target_lower"]], dtype=int)
            mors = grp["mor"].to_numpy(dtype=float)
            if len(idxs) >= 5:
                net_grouped.append((tf, idxs, mors))

        # Extract RBP DE table
        rbp_sub = df_raw[df_raw["sym_lower"].isin(rbp_low)].copy()
        rbp_all.append(rbp_sub)

        for ctr in CONTRASTS:
            y = piv[ctr].to_numpy(dtype=float)
            # 1. CollecTRI ULM
            r_tf = run_ulm_vectorized(y, g_idx, net_grouped)
            r_tf.insert(0, "Contrast", ctr)
            r_tf.insert(0, "Organ", org)
            tf_all.append(r_tf)

            # 2. PROGENy MLM (top=500 primary + top=100 sensitivity)
            r_p5 = run_mlm_progeny(y, genes, prog500)
            r_p5.insert(0, "Contrast", ctr)
            r_p5.insert(0, "Organ", org)
            prog500_all.append(r_p5)

            r_p1 = run_mlm_progeny(y, genes, prog100)
            r_p1.insert(0, "Contrast", ctr)
            r_p1.insert(0, "Organ", org)
            prog100_all.append(r_p1)

        n_sig_tf = int((tf_all[-1]["FDR"] < 0.05).sum())
        n_sig_pw = int((prog500_all[-1]["FDR_within"] < 0.05).sum())
        print(f"  {org:14s} (G={len(genes):5d}, TFs={len(net_grouped):3d}): OVXE/SC sig TFs={n_sig_tf:3d}, sig PROGENy={n_sig_pw:2d}")

    df_tf = pd.concat(tf_all, ignore_index=True)
    df_p5 = pd.concat(prog500_all, ignore_index=True)
    df_p5["FDR_global_224"] = multipletests(df_p5["pvalue"], method="fdr_bh")[1]
    df_p1 = pd.concat(prog100_all, ignore_index=True)
    df_p1["FDR_global_224"] = multipletests(df_p1["pvalue"], method="fdr_bh")[1]
    df_rbp = pd.concat(rbp_all, ignore_index=True)

    df_tf.to_csv(OUT_DIR / "01_CollecTRI_4Organ_4Contrasts_ULM.csv", index=False)
    df_p5.to_csv(OUT_DIR / "02_PROGENy_top500_4Organ_4Contrasts_MLM.csv", index=False)
    df_p1.to_csv(OUT_DIR / "02b_PROGENy_top100_Sensitivity_MLM.csv", index=False)
    df_rbp.to_csv(OUT_DIR / "03_RBP_4Organ_4Contrasts_DESeq2.csv", index=False)

    # Print executive summary tables!
    print("\n=== PROGENy TOP-500 OVXE_vs_SC & OVXE_vs_OVXC (MLM t, * FDR_within<0.05) ===")
    for ctr in ["OVXE_vs_SC", "OVXE_vs_OVXC"]:
        sub = df_p5[df_p5["Contrast"] == ctr]
        piv_t = sub.pivot(index="Pathway", columns="Organ", values="MLM_t")[ORGANS]
        piv_q = sub.pivot(index="Pathway", columns="Organ", values="FDR_within")[ORGANS]
        disp = piv_t.copy().astype(object)
        for p in piv_t.index:
            for o in ORGANS:
                q = piv_q.loc[p, o]
                v = piv_t.loc[p, o]
                star = "**" if q < 0.01 else ("*" if q < 0.05 else "")
                disp.loc[p, o] = f"{v:+.2f}{star}"
        print(f"\n--- PROGENy {ctr} ---")
        print(disp.to_string())

    print("\n=== TOP 10 COLLEC-TRI TFs PER ORGAN (OVXE_vs_SC) ===")
    for org in ORGANS:
        sub = df_tf[(df_tf["Organ"] == org) & (df_tf["Contrast"] == "OVXE_vs_SC")].copy()
        sub["abs_t"] = sub["ULM_t"].abs()
        top = sub.sort_values("abs_t", ascending=False).head(12)
        print(f"\n  [{org}] OVXE_vs_SC (sig FDR<0.05 = {(sub['FDR']<0.05).sum()} / {len(sub)} TFs):")
        print(top[["TF", "n_targets", "ULM_t", "pvalue", "FDR"]].to_string(index=False))

    print("\n=== KEY MECHANISTIC TFs ACROSS ALL 4 ORGANS (OVXE_vs_SC & OVXE_vs_OVXC) ===")
    key_tfs = ["Esr1", "Nr3c1", "Srebf1", "Srebf2", "Stat5a", "Stat5b", "Hnf4a", "Ppara", "Pparg",
               "Nr1i2", "Nfe2l2", "Atf4", "Myod1", "Myog", "Foxo1", "Foxo3", "Smad2", "Smad3", "Smad4",
               "Runx2", "Sp7", "Arntl", "Clock", "Nr1d1", "Nfkb1", "Rela", "Hif1a", "Myc", "E2f1", "Trp53", "Stat3", "Cebpa", "Cebpb"]
    for ctr in ["OVXE_vs_SC", "OVXE_vs_OVXC"]:
        sub = df_tf[(df_tf["Contrast"] == ctr) & (df_tf["TF"].isin(key_tfs))]
        if len(sub):
            pt = sub.pivot(index="TF", columns="Organ", values="ULM_t").reindex(columns=ORGANS)
            pq = sub.pivot(index="TF", columns="Organ", values="FDR").reindex(columns=ORGANS)
            disp = pt.copy().astype(object)
            for tf in pt.index:
                for o in ORGANS:
                    if pd.isna(pt.loc[tf, o]):
                        disp.loc[tf, o] = "NA"
                    else:
                        q = pq.loc[tf, o]
                        v = pt.loc[tf, o]
                        star = "**" if q < 0.01 else ("*" if q < 0.05 else "")
                        disp.loc[tf, o] = f"{v:+.2f}{star}"
            print(f"\n--- Key TFs ({ctr}) ---")
            print(disp.to_string())

    print("\n=== SIGNIFICANT RBPs (FDR < 0.05 in ANY Organ OVXE_vs_SC or OVXE_vs_OVXC) ===")
    rbp_sig = df_rbp[(df_rbp["Contrast"].isin(["OVXE_vs_SC", "OVXE_vs_OVXC"])) & (df_rbp["padj"] < 0.05)]
    print(rbp_sig[["Organ", "Contrast", "Gene_Symbol", "baseMean", "log2FoldChange", "pvalue", "padj"]].sort_values(["Organ", "Contrast", "padj"]).to_string(index=False))


if __name__ == "__main__":
    main()
