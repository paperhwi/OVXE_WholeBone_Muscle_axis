"""
01_analyze_rat_bm_osteo_ovxe.py
Comprehensive OVXE DEG / Expression-Change Analysis of Rat-BM-Osteo (21-day Cultured BM Osteoclasts)
and Systematic Reproducibility Audit Against Prior Multi-Organ & Whole-Bone DEG Results.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

XLSX_PATH = BASE / "OVX-Osteoclast" / "Rat-BM-Osteo" / "Rat-BM-Osteo" / "4. Report" / "QuantSeq 3'mRNA-Seq_Report_서울성모병원_홍옥기 (20211130).xlsx"
ALIGN_PATH = BASE / "OVX-Osteoclast" / "Rat-BM-Osteo" / "Rat-BM-Osteo" / "6. Align_summary" / "align_summary.xlsx"

# Sample mapping verified across 마우스 정보.pdf (p.2), Osteoclast(20190705)-Image, Osteoclast bulk raw, and 3'-UTR germline SNPs:
# 390 = SC, 393 = SE, 405 = OVXC, 396 = OVXE
SAMPLES = ["390", "393", "405", "396"]
GRP_BY_ID = {"390": "SC", "393": "SE", "405": "OVXC", "396": "OVXE"}
ID_BY_GRP = {v: k for k, v in GRP_BY_ID.items()}
RIN_BY_GRP = {"SC": 7.8, "SE": 6.6, "OVXC": 8.0, "OVXE": 8.5}


def load_rat_bm_osteo() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    wb = openpyxl.load_workbook(XLSX_PATH, read_only=True, data_only=True)
    ws = wb["Data"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()

    # Row 0: group headers, Row 1: column headers
    # Col indices verified:
    # 0: ID, 1: Gene symbol
    # 2: FC 393/390, 3: FC 396/405, 4: FC 405/390, 5: FC 396/393
    # 6..9: Normalized data (log2): 390, 405, 393, 396
    # 10..13: Raw data: 390, 405, 393, 396
    # 14: KEGG Entrez, 19: Gene ID, 20: Entrez ID, 21: chr, 22: start, 23: end, 25: strand, 26: gene_biotype, 28: transcript_id, 30: description
    recs = []
    for r in rows[2:]:
        if r is None or r[0] is None:
            continue
        vid = int(r[0])
        sym = str(r[1] or "").strip()
        entrez_raw = r[20] if r[20] is not None else r[14]
        entrez = ""
        if entrez_raw is not None and str(entrez_raw).strip() not in ("", ".", "NA", "None"):
            try:
                entrez = str(int(float(str(entrez_raw).strip())))
            except ValueError:
                entrez = str(entrez_raw).strip()
        # Vendor column order in Normalized & Raw is: 390 (SC), 405 (OVXC), 393 (SE), 396 (OVXE)!
        norm_390 = float(r[6] or 0.0)
        norm_405 = float(r[7] or 0.0)
        norm_393 = float(r[8] or 0.0)
        norm_396 = float(r[9] or 0.0)

        rc_390 = int(round(float(r[10] or 0)))
        rc_405 = int(round(float(r[11] or 0)))
        rc_393 = int(round(float(r[12] or 0)))
        rc_396 = int(round(float(r[13] or 0)))

        recs.append({
            "Vendor_Row_ID": vid,
            "Gene_Symbol": sym,
            "Entrez_ID": entrez,
            "Chromosome": str(r[21] or ""),
            "Gene_Biotype": str(r[26] or ""),
            "Transcript_ID": str(r[28] or ""),
            "Description": str(r[30] or ""),
            "RC_SC": rc_390,
            "RC_SE": rc_393,
            "RC_OVXC": rc_405,
            "RC_OVXE": rc_396,
            "NormLog2_SC": norm_390,
            "NormLog2_SE": norm_393,
            "NormLog2_OVXC": norm_405,
            "NormLog2_OVXE": norm_396,
        })

    raw_df = pd.DataFrame(recs)
    raw_df["Total_RC"] = raw_df[["RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE"]].sum(axis=1)
    raw_df["Max_RC"] = raw_df[["RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE"]].max(axis=1)
    raw_df["Min_RC"] = raw_df[["RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE"]].min(axis=1)

    # Schema & missing/duplicate audit
    n_total_rows = len(raw_df)
    n_missing_entrez = int((raw_df["Entrez_ID"] == "").sum())
    n_missing_symbol = int((raw_df["Gene_Symbol"] == "").strip() == "" if False else (raw_df["Gene_Symbol"] == "").sum())

    # Deduplicate: group by Entrez_ID when available, else Gene_Symbol; keep highest Total_RC, tie-break smallest Vendor_Row_ID
    raw_df["Dedup_Key"] = np.where(raw_df["Entrez_ID"] != "", "E:" + raw_df["Entrez_ID"], "S:" + raw_df["Gene_Symbol"].str.lower())
    dedup_df = (
        raw_df[raw_df["Gene_Symbol"] != ""]
        .sort_values(["Total_RC", "Vendor_Row_ID"], ascending=[False, True])
        .drop_duplicates(subset=["Dedup_Key"], keep="first")
        .sort_values("Vendor_Row_ID")
        .reset_index(drop=True)
    )

    # Compute alternative normalizations on deduplicated matrix to verify robustness:
    # 1) CPM + log2(CPM + 1)
    for g in ["SC", "SE", "OVXC", "OVXE"]:
        lib_sum = dedup_df[f"RC_{g}"].sum()
        dedup_df[f"CPM_{g}"] = dedup_df[f"RC_{g}"] / lib_sum * 1e6
        dedup_df[f"Log2CPM1_{g}"] = np.log2(dedup_df[f"CPM_{g}"] + 1.0)

    # 2) DESeq2 median-of-ratios size factors on genes with all 4 counts > 0
    rc_mat = dedup_df[["RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE"]].to_numpy(dtype=float)
    pos_mask = (rc_mat > 0).all(axis=1)
    log_geo = np.log(rc_mat[pos_mask]).mean(axis=1, keepdims=True)
    size_factors = np.exp(np.median(np.log(rc_mat[pos_mask]) - log_geo, axis=0))
    for idx_g, g in enumerate(["SC", "SE", "OVXC", "OVXE"]):
        dedup_df[f"MOR_Log2_{g}"] = np.log2(rc_mat[:, idx_g] / size_factors[idx_g] + 1.0)

    # Contrasts using primary Vendor Quantile Normalized log2(RC+1) and MOR sensitivity
    contrasts = [
        ("OVXE_vs_SC", "OVXE", "SC"),
        ("OVXE_vs_OVXC", "OVXE", "OVXC"),
        ("OVXE_vs_SE", "OVXE", "SE"),
        ("SE_vs_SC", "SE", "SC"),
        ("OVXC_vs_SC", "OVXC", "SC"),
        ("OVXC_vs_SE", "OVXC", "SE"),
    ]
    for cname, num, den in contrasts:
        dedup_df[f"lfc_{cname}"] = dedup_df[f"NormLog2_{num}"] - dedup_df[f"NormLog2_{den}"]
        dedup_df[f"mor_lfc_{cname}"] = dedup_df[f"MOR_Log2_{num}"] - dedup_df[f"MOR_Log2_{den}"]
        dedup_df[f"cpm_lfc_{cname}"] = dedup_df[f"Log2CPM1_{num}"] - dedup_df[f"Log2CPM1_{den}"]
        dedup_df[f"elig10_{cname}"] = (dedup_df[f"RC_{num}"] >= 10) & (dedup_df[f"RC_{den}"] >= 10)
        dedup_df[f"any10_{cname}"] = (dedup_df[f"RC_{num}"] >= 10) | (dedup_df[f"RC_{den}"] >= 10)

    dedup_df["lfc_OVX_main"] = 0.5 * (dedup_df["lfc_OVXC_vs_SC"] + dedup_df["lfc_OVXE_vs_SE"])
    dedup_df["lfc_Alcohol_main"] = 0.5 * (dedup_df["lfc_SE_vs_SC"] + dedup_df["lfc_OVXE_vs_OVXC"])
    dedup_df["lfc_Interaction"] = dedup_df["lfc_OVXE_vs_OVXC"] - dedup_df["lfc_SE_vs_SC"]

    # Align summary
    align_df = pd.read_excel(ALIGN_PATH)
    qc_meta = {
        "n_vendor_rows": n_total_rows,
        "n_missing_entrez_rows": n_missing_entrez,
        "n_missing_symbol_rows": n_missing_symbol,
        "n_dedup_genes": len(dedup_df),
        "n_expressed_any_gt0": int((dedup_df["Max_RC"] > 0).sum()),
        "n_expressed_max_ge10": int((dedup_df["Max_RC"] >= 10).sum()),
        "n_expressed_all4_ge10": int((dedup_df["Min_RC"] >= 10).sum()),
        "deseq2_size_factors": dict(zip(["SC", "SE", "OVXC", "OVXE"], [round(float(x), 4) for x in size_factors])),
    }
    return raw_df, dedup_df, qc_meta, align_df


def main() -> None:
    raw_df, df, qc_meta, align_df = load_rat_bm_osteo()
    print("=== 1. QC & SCHEMA SUMMARY ===")
    print(json.dumps(qc_meta, indent=2))
    print("\n=== ALIGN SUMMARY ===")
    print(align_df.to_string(index=False))

    # Per-sample QC table
    sample_qc_rows = []
    for sid, grp in [("390", "SC"), ("393", "SE"), ("405", "OVXC"), ("396", "OVXE")]:
        arow = align_df[align_df["Sample"].astype(str) == sid].iloc[0]
        sample_qc_rows.append({
            "Sample_ID": sid,
            "Group": grp,
            "RIN": RIN_BY_GRP[grp],
            "Trimmed_Reads": int(arow["Processed_read"]),
            "Mapped_Reads": int(arow["Mapped_read"]),
            "Mapping_Rate": str(arow["Mapping_rate"]),
            "Gene_Assigned_Reads_Dedup": int(df[f"RC_{grp}"].sum()),
            "Detected_Genes_RC_gt0": int((df[f"RC_{grp}"] > 0).sum()),
            "Expressed_Genes_RC_ge10": int((df[f"RC_{grp}"] >= 10).sum()),
            "MOR_Size_Factor": qc_meta["deseq2_size_factors"][grp],
        })
    sample_qc_df = pd.DataFrame(sample_qc_rows)
    sample_qc_df.to_csv(TAB_DIR / "01_Sample_QC_Summary.csv", index=False, encoding="utf-8-sig")
    print("\n=== SAMPLE QC TABLE ===")
    print(sample_qc_df.to_string(index=False))

    # Contrast summary table
    contrasts = ["OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE", "SE_vs_SC", "OVXC_vs_SC", "OVXC_vs_SE"]
    csum_rows = []
    for c in contrasts:
        el = df[f"elig10_{c}"]
        any10 = df[f"any10_{c}"]
        lfc = df[f"lfc_{c}"]
        mor = df[f"mor_lfc_{c}"]
        up_2f = el & (lfc >= 1.0)
        dn_2f = el & (lfc <= -1.0)
        up_1p5f = el & (lfc >= np.log2(1.5))
        dn_1p5f = el & (lfc <= -np.log2(1.5))
        low_switch = any10 & (~el) & (lfc.abs() >= 1.0)
        rho_norm, _ = stats.spearmanr(lfc[el], mor[el])
        dir_agree = float((np.sign(lfc[up_2f | dn_2f]) == np.sign(mor[up_2f | dn_2f])).mean())
        csum_rows.append({
            "Contrast": c,
            "Any_Count_ge10": int(any10.sum()),
            "Both_Count_ge10": int(el.sum()),
            "Up_2Fold_BothGe10": int(up_2f.sum()),
            "Down_2Fold_BothGe10": int(dn_2f.sum()),
            "Total_2Fold_BothGe10": int((up_2f | dn_2f).sum()),
            "Up_1p5Fold_BothGe10": int(up_1p5f.sum()),
            "Down_1p5Fold_BothGe10": int(dn_1p5f.sum()),
            "LowCount_Switch_ge2Fold": int(low_switch.sum()),
            "Quantile_vs_MOR_Spearman": round(float(rho_norm), 5),
            "Candidate_Direction_Agreement": round(dir_agree, 4),
        })
    csum_df = pd.DataFrame(csum_rows)
    csum_df.to_csv(TAB_DIR / "02_Contrast_Candidate_Summary.csv", index=False, encoding="utf-8-sig")
    print("\n=== CONTRAST CANDIDATE SUMMARY ===")
    print(csum_df.to_string(index=False))

    # Core OVXE-Specific / Two-Hit Extreme Candidates:
    # (A) Strict 3-way OVXE 2-fold candidates: Max_RC >= 10, and OVXE is >= 2-fold (|lfc|>=1) vs SC, SE, AND OVXC in same direction!
    up_3way = (df["RC_OVXE"] >= 10) & (df["lfc_OVXE_vs_SC"] >= 1.0) & (df["lfc_OVXE_vs_OVXC"] >= 1.0) & (df["lfc_OVXE_vs_SE"] >= 1.0)
    dn_3way = (df[["RC_SC", "RC_SE", "RC_OVXC"]].min(axis=1) >= 10) & (df["lfc_OVXE_vs_SC"] <= -1.0) & (df["lfc_OVXE_vs_OVXC"] <= -1.0) & (df["lfc_OVXE_vs_SE"] <= -1.0)
    df["OVXE_3Way_Extreme_2Fold"] = np.where(up_3way, "Up_All3", np.where(dn_3way, "Down_All3", "No"))

    # Save full deduplicated master table and OVXE_vs_SC 2-fold candidate table
    df.to_csv(TAB_DIR / "03_Rat_BM_Osteo_AllGenes_Quantified.csv", index=False, encoding="utf-8-sig")
    ovxe_sc_cands = df[df["any10_OVXE_vs_SC"] & (df["lfc_OVXE_vs_SC"].abs() >= 1.0)].copy()
    ovxe_sc_cands["Tier"] = np.where(ovxe_sc_cands["elig10_OVXE_vs_SC"], "Primary_BothGe10_2Fold", "Switch_OneLt10_2Fold")
    ovxe_sc_cands = ovxe_sc_cands.sort_values("lfc_OVXE_vs_SC", ascending=False)
    ovxe_sc_cands.to_csv(TAB_DIR / "04_OVXE_vs_SC_2Fold_Candidates.csv", index=False, encoding="utf-8-sig")

    three_way_df = df[df["OVXE_3Way_Extreme_2Fold"] != "No"].copy()
    three_way_df["Mean_OVXE_lfc"] = three_way_df[["lfc_OVXE_vs_SC", "lfc_OVXE_vs_OVXC", "lfc_OVXE_vs_SE"]].mean(axis=1)
    three_way_df = three_way_df.sort_values("Mean_OVXE_lfc", ascending=False)
    three_way_df.to_csv(TAB_DIR / "05_OVXE_3Way_Consistent_Extreme_Candidates.csv", index=False, encoding="utf-8-sig")

    print(f"\n3-Way OVXE Consistent >=2-fold Candidates (vs SC, SE, and OVXC simultaneously): Up = {int(up_3way.sum())}, Down = {int(dn_3way.sum())}, Total = {len(three_way_df)}")
    print("\nTop 20 Up in OVXE_vs_SC (Both_RC>=10):")
    p_cols = ["Gene_Symbol", "RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE", "lfc_OVXE_vs_SC", "lfc_OVXE_vs_OVXC", "lfc_OVXE_vs_SE", "lfc_Interaction", "OVXE_3Way_Extreme_2Fold", "Description"]
    print(df[df["elig10_OVXE_vs_SC"]].sort_values("lfc_OVXE_vs_SC", ascending=False).head(20)[p_cols].to_string(index=False))
    print("\nTop 20 Down in OVXE_vs_SC (Both_RC>=10):")
    print(df[df["elig10_OVXE_vs_SC"]].sort_values("lfc_OVXE_vs_SC", ascending=True).head(20)[p_cols].to_string(index=False))

    print("\nTop 20 3-Way OVXE Up Candidates:")
    print(three_way_df[three_way_df["OVXE_3Way_Extreme_2Fold"] == "Up_All3"].head(20)[p_cols].to_string(index=False))
    print("\nTop 20 3-Way OVXE Down Candidates:")
    print(three_way_df[three_way_df["OVXE_3Way_Extreme_2Fold"] == "Down_All3"].tail(20)[p_cols].to_string(index=False))

    # Check Osteoclast / Myeloid / Bone Lineage / Muscle Purity Markers
    oc_markers = [
        ("Osteoclast Resorption & Fusion", ["Mmp9", "Acp5", "Ctsk", "Atp6v0d2", "Oscar", "Dcstamp", "Ocstamp", "Tcirg1", "Clcn7", "Car2", "Itgb3", "Src", "Siglec15", "Calcr"]),
        ("Osteoclastogenic TF & Receptor", ["Tnfrsf11a", "Csf1r", "Nfatc1", "Fos", "Jun", "Mitf", "Spi1", "Tyrobp", "Fcer1g", "Trem2"]),
        ("Pan-Myeloid / Macrophage", ["Ptprc", "Cd68", "Adgre1", "Itgam", "Lyz2", "Csf1", "Ccl2", "Ccl9", "Cxcl13", "Cxcl14"]),
        ("qPCR Bone/Myokine Panel", ["Mstn", "Bmp2", "Bmp4", "Bmp7", "Tgfb1", "Igf1"]),
        ("Non-Myeloid Bone & Muscle Purity", ["Bglap", "Sp7", "Alpl", "Sost", "Dmp1", "Col2a1", "Col10a1", "Ihh", "Pax5", "Cd19", "Cd3e", "Acta1", "Myh4", "Ckm"]),
    ]
    sym_lookup = {s.lower(): idx for idx, s in enumerate(df["Gene_Symbol"])}
    entrez_lookup = {e: idx for idx, e in enumerate(df["Entrez_ID"]) if e != ""}

    m_rows = []
    for cat, glist in oc_markers:
        for g in glist:
            idx = sym_lookup.get(g.lower())
            if idx is not None:
                r = df.iloc[idx]
                m_rows.append({
                    "Category": cat,
                    "Gene_Symbol": r["Gene_Symbol"],
                    "RC_SC": int(r["RC_SC"]),
                    "RC_SE": int(r["RC_SE"]),
                    "RC_OVXC": int(r["RC_OVXC"]),
                    "RC_OVXE": int(r["RC_OVXE"]),
                    "CPM_OVXE": round(float(r["CPM_OVXE"]), 2),
                    "lfc_SE_vs_SC": round(float(r["lfc_SE_vs_SC"]), 3),
                    "lfc_OVXC_vs_SC": round(float(r["lfc_OVXC_vs_SC"]), 3),
                    "lfc_OVXE_vs_SC": round(float(r["lfc_OVXE_vs_SC"]), 3),
                    "lfc_OVXE_vs_OVXC": round(float(r["lfc_OVXE_vs_OVXC"]), 3),
                    "lfc_OVXE_vs_SE": round(float(r["lfc_OVXE_vs_SE"]), 3),
                    "lfc_Interaction": round(float(r["lfc_Interaction"]), 3),
                })
            else:
                m_rows.append({"Category": cat, "Gene_Symbol": g, "RC_SC": -1})
    marker_df = pd.DataFrame(m_rows)
    marker_df.to_csv(TAB_DIR / "06_Lineage_Purity_and_Osteoclast_Markers.csv", index=False, encoding="utf-8-sig")
    print("\n=== LINEAGE PURITY & OSTEOCLAST / qPCR MARKERS ===")
    print(marker_df.to_string(index=False))

    # =========================================================================
    # PART 2: REPRODUCIBILITY AUDIT AGAINST PRIOR PROJECT DEG SETS
    # =========================================================================
    def match_gene_row(gene_id, symbol):
        gid_s = str(int(gene_id)) if pd.notna(gene_id) and str(gene_id).strip() != "" else ""
        if gid_s in entrez_lookup:
            return df.iloc[entrez_lookup[gid_s]]
        if pd.notna(symbol) and str(symbol).strip().lower() in sym_lookup:
            return df.iloc[sym_lookup[str(symbol).strip().lower()]]
        return None

    # 2A. Whole-Bone OVXE_vs_SC 244 DEGs + scRNA-seq Lineage Origin
    wb244 = pd.read_csv(BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables" / "WholeBone_OVXE_244_DEGs.csv")
    lin239 = pd.read_csv(BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables" / "AllOVXE239_Consensus_CellOrigin_Master.csv")
    lin_map = dict(zip(lin239["Gene_Symbol"].astype(str), lin239["Consensus_Broad_Lineage"].astype(str)))
    tau_map = dict(zip(lin239["Gene_Symbol"].astype(str), lin239["Mean_Tau"]))

    wb244_rows = []
    for _, wr in wb244.iterrows():
        gsym = str(wr["Gene_Symbol"])
        mr = match_gene_row(wr["Gene_ID"], gsym)
        lin = lin_map.get(gsym, "Unmapped_LOC_or_LowUMI")
        tau = tau_map.get(gsym, np.nan)
        wb_lfc = float(wr["DESeq2_lfc"])
        if mr is None:
            wb244_rows.append({
                "Gene_ID": wr["Gene_ID"],
                "Gene_Symbol": gsym,
                "WB_Direction": wr["Direction"],
                "WB_OVXE_vs_SC_lfc": round(wb_lfc, 4),
                "WB_OVXE_vs_SC_q": wr["DESeq2_q"],
                "In_Canonical33": bool(wr["In_Canonical33"]),
                "scRNA_Consensus_Lineage": lin,
                "scRNA_Mean_Tau": tau,
                "In_QuantSeq_Annotation": False,
                "OC_Expressed_MaxGe10": False,
                "OC_BothGe10_OVXE_SC": False,
                "OC_RC_SC": np.nan, "OC_RC_SE": np.nan, "OC_RC_OVXC": np.nan, "OC_RC_OVXE": np.nan,
                "OC_OVXE_vs_SC_lfc": np.nan,
                "OC_OVXE_vs_OVXC_lfc": np.nan,
                "OC_OVXE_vs_SE_lfc": np.nan,
                "Same_Direction_OVXE_SC": np.nan,
                "Repro_Status": "Not_In_rn6_RefSeq_QuantSeq",
            })
        else:
            max_rc = int(mr["Max_RC"])
            exp10 = max_rc >= 10
            both10 = bool(mr["elig10_OVXE_vs_SC"])
            oc_lfc = float(mr["lfc_OVXE_vs_SC"])
            same_dir = (np.sign(oc_lfc) == np.sign(wb_lfc)) if (exp10 and abs(oc_lfc) > 1e-9) else False
            if not exp10:
                status = "Unexpressed_in_Osteoclast_Culture (<10 reads)"
            elif same_dir and abs(oc_lfc) >= 1.0:
                status = "Reproduced_Strong (SameDir & |log2FC|>=1)"
            elif same_dir and abs(oc_lfc) >= 0.5:
                status = "Reproduced_Moderate (SameDir & 0.5<=|log2FC|<1)"
            elif same_dir:
                status = "SameDir_Subthreshold (0<|log2FC|<0.5)"
            elif abs(oc_lfc) >= 1.0:
                status = "Opposite_Strong (OppDir & |log2FC|>=1)"
            else:
                status = "Opposite_Weak_or_Flat"
            wb244_rows.append({
                "Gene_ID": wr["Gene_ID"],
                "Gene_Symbol": gsym,
                "WB_Direction": wr["Direction"],
                "WB_OVXE_vs_SC_lfc": round(wb_lfc, 4),
                "WB_OVXE_vs_SC_q": wr["DESeq2_q"],
                "In_Canonical33": bool(wr["In_Canonical33"]),
                "scRNA_Consensus_Lineage": lin,
                "scRNA_Mean_Tau": tau,
                "In_QuantSeq_Annotation": True,
                "OC_Expressed_MaxGe10": exp10,
                "OC_BothGe10_OVXE_SC": both10,
                "OC_RC_SC": int(mr["RC_SC"]),
                "OC_RC_SE": int(mr["RC_SE"]),
                "OC_RC_OVXC": int(mr["RC_OVXC"]),
                "OC_RC_OVXE": int(mr["RC_OVXE"]),
                "OC_OVXE_vs_SC_lfc": round(oc_lfc, 4),
                "OC_OVXE_vs_OVXC_lfc": round(float(mr["lfc_OVXE_vs_OVXC"]), 4),
                "OC_OVXE_vs_SE_lfc": round(float(mr["lfc_OVXE_vs_SE"]), 4),
                "Same_Direction_OVXE_SC": bool(same_dir) if exp10 else np.nan,
                "Repro_Status": status,
            })
    wb244_res = pd.DataFrame(wb244_rows)
    wb244_res.to_csv(TAB_DIR / "07_WholeBone_244_OVXE_DEGs_in_RatBMOsteo.csv", index=False, encoding="utf-8-sig")

    print("\n=== 2A. WHOLE-BONE 244 OVXE_vs_SC DEGs REPRODUCIBILITY SUMMARY ===")
    print(wb244_res["Repro_Status"].value_counts(dropna=False).to_string())

    exp_wb = wb244_res[wb244_res["OC_Expressed_MaxGe10"] == True].copy()
    r_wb, p_wb = stats.pearsonr(exp_wb["WB_OVXE_vs_SC_lfc"], exp_wb["OC_OVXE_vs_SC_lfc"])
    rho_wb, prho_wb = stats.spearmanr(exp_wb["WB_OVXE_vs_SC_lfc"], exp_wb["OC_OVXE_vs_SC_lfc"])
    n_same = int((exp_wb["Same_Direction_OVXE_SC"] == True).sum())
    binom_p = stats.binomtest(n_same, len(exp_wb), 0.5).pvalue
    print(f"Expressed in Rat-BM-Osteo (Max_RC>=10): {len(exp_wb)} / {len(wb244_res)} mapped ({int(wb244_res['In_QuantSeq_Annotation'].sum())} in QuantSeq)")
    print(f"Overall Expressed Direction Concordance: {n_same}/{len(exp_wb)} ({n_same/len(exp_wb)*100:.1f}%), Binomial p = {binom_p:.4g}")
    print(f"Overall Expressed log2FC Correlation: Pearson r = {r_wb:.3f} (p={p_wb:.4g}), Spearman rho = {rho_wb:.3f} (p={prho_wb:.4g})")

    # Lineage-stratified summary of Whole-Bone 244 DEGs
    lin_summary_rows = []
    for lin, grp_df in wb244_res.groupby("scRNA_Consensus_Lineage"):
        n_tot = len(grp_df)
        n_annot = int(grp_df["In_QuantSeq_Annotation"].sum())
        sub_e = grp_df[grp_df["OC_Expressed_MaxGe10"] == True]
        n_e = len(sub_e)
        n_sd = int((sub_e["Same_Direction_OVXE_SC"] == True).sum()) if n_e > 0 else 0
        n_rep1 = int((sub_e["Repro_Status"] == "Reproduced_Strong (SameDir & |log2FC|>=1)").sum()) if n_e > 0 else 0
        n_rep05 = int(sub_e["Repro_Status"].str.startswith("Reproduced_").sum()) if n_e > 0 else 0
        lin_summary_rows.append({
            "scRNA_Consensus_Lineage": lin,
            "WB_OVXE_DEGs": n_tot,
            "Mapped_in_QuantSeq": n_annot,
            "Expressed_in_OC_Ge10": n_e,
            "Expressed_Pct_of_Mapped": round(n_e / n_annot * 100, 1) if n_annot > 0 else 0.0,
            "Same_Direction_Count": n_sd,
            "Same_Direction_Pct_of_Expressed": round(n_sd / n_e * 100, 1) if n_e > 0 else np.nan,
            "Reproduced_ge1p4Fold_abs0p5": n_rep05,
            "Reproduced_ge2Fold_abs1p0": n_rep1,
            "Expressed_Genes_List": "; ".join(
                f"{r.Gene_Symbol}(WB:{r.WB_OVXE_vs_SC_lfc:+.2f},OC:{r.OC_OVXE_vs_SC_lfc:+.2f})"
                for r in sub_e.sort_values("OC_OVXE_vs_SC_lfc", ascending=False).itertuples()
            ),
        })
    lin_sum_df = pd.DataFrame(lin_summary_rows).sort_values("Expressed_Pct_of_Mapped", ascending=False)
    lin_sum_df.to_csv(TAB_DIR / "08_WholeBone_244_By_scRNA_Lineage_in_OC.csv", index=False, encoding="utf-8-sig")
    print("\n=== LINEAGE-STRATIFIED EXPRESSION & REPRODUCIBILITY OF WHOLE-BONE 244 DEGs ===")
    print(lin_sum_df.drop(columns=["Expressed_Genes_List"]).to_string(index=False))
    print("\nDetailed Expressed Genes in Osteoclast/Myeloid & Key Lineages:")
    for r in lin_sum_df.itertuples():
        if r.Expressed_in_OC_Ge10 > 0:
            print(f"  [{r.scRNA_Consensus_Lineage}] ({r.Expressed_in_OC_Ge10}/{r.Mapped_in_QuantSeq} expressed): {r.Expressed_Genes_List}")

    # 2B. Canonical-33 Whole-Bone Secretome DEGs
    can33 = pd.read_csv(BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables" / "Canonical33_Consensus_CellOrigin_Master.csv")
    c33_rows = []
    for _, cr in can33.iterrows():
        gsym = str(cr["Gene_Symbol"])
        mr = match_gene_row(None, gsym)
        wb_lfc = float(cr["Bulk_WholeBone_log2FC"])
        if mr is None:
            c33_rows.append({"Gene_Symbol": gsym, "WB_Direction": cr["Direction"], "WB_lfc": wb_lfc, "Primary_Lineage": cr["Consensus_Primary_Lineage"], "OC_Max_RC": -1})
        else:
            c33_rows.append({
                "Gene_Symbol": gsym,
                "WB_Direction": cr["Direction"],
                "WB_lfc": wb_lfc,
                "WB_FDR_q": cr["Bulk_WholeBone_FDR_q"],
                "Primary_Lineage": cr["Consensus_Primary_Lineage"],
                "OC_RC_SC": int(mr["RC_SC"]),
                "OC_RC_SE": int(mr["RC_SE"]),
                "OC_RC_OVXC": int(mr["RC_OVXC"]),
                "OC_RC_OVXE": int(mr["RC_OVXE"]),
                "OC_Max_RC": int(mr["Max_RC"]),
                "OC_OVXE_vs_SC_lfc": round(float(mr["lfc_OVXE_vs_SC"]), 3),
                "OC_OVXE_vs_OVXC_lfc": round(float(mr["lfc_OVXE_vs_OVXC"]), 3),
                "OC_OVXE_vs_SE_lfc": round(float(mr["lfc_OVXE_vs_SE"]), 3),
            })
    c33_df = pd.DataFrame(c33_rows)
    c33_df.to_csv(TAB_DIR / "09_Canonical33_Secretome_in_RatBMOsteo.csv", index=False, encoding="utf-8-sig")
    print("\n=== 2B. CANONICAL-33 WHOLE-BONE SECRETOME DEGs IN RAT-BM-OSTEO ===")
    print(c33_df.to_string(index=False))

    # 2C. Extended 134 BM Secreted Factors (BM_Secreted_Factors_Master_134.csv)
    sec134 = pd.read_csv(BASE / "outputs" / "BM_Peripheral_Interactome_Analysis_2026-11-16" / "tables" / "BM_Secreted_Factors_Master_134.csv")
    s134_rows = []
    for _, sr in sec134.iterrows():
        gsym = str(sr["Ligand_Symbol"])
        mr = match_gene_row(sr["Gene_ID"], gsym)
        if mr is not None:
            exp10 = int(mr["Max_RC"]) >= 10
            oc_lfc = float(mr["lfc_OVXE_vs_SC"])
            bm_lfc = float(sr["BM_OVXE_vs_SC_lfc"])
            s134_rows.append({
                "Gene_ID": sr["Gene_ID"],
                "Ligand_Symbol": gsym,
                "Evidence_Class": sr["Evidence_Class"],
                "BM_Direction": sr["BM_Direction"],
                "BM_OVXE_vs_SC_lfc": round(bm_lfc, 3),
                "BM_OVXE_vs_SC_q": sr["BM_OVXE_vs_SC_q"],
                "OC_Expressed_MaxGe10": exp10,
                "OC_RC_SC": int(mr["RC_SC"]),
                "OC_RC_SE": int(mr["RC_SE"]),
                "OC_RC_OVXC": int(mr["RC_OVXC"]),
                "OC_RC_OVXE": int(mr["RC_OVXE"]),
                "OC_OVXE_vs_SC_lfc": round(oc_lfc, 3),
                "OC_OVXE_vs_OVXC_lfc": round(float(mr["lfc_OVXE_vs_OVXC"]), 3),
                "OC_OVXE_vs_SE_lfc": round(float(mr["lfc_OVXE_vs_SE"]), 3),
                "Same_Direction_OVXE_SC": (np.sign(oc_lfc) == np.sign(bm_lfc)) if exp10 and abs(oc_lfc) > 1e-9 else np.nan,
            })
    s134_df = pd.DataFrame(s134_rows)
    s134_df.to_csv(TAB_DIR / "10_BM_134_Secreted_Factors_in_RatBMOsteo.csv", index=False, encoding="utf-8-sig")
    s134_exp = s134_df[s134_df["OC_Expressed_MaxGe10"] == True]
    print(f"\n=== 2C. 134 BM SECRETED FACTORS: {len(s134_exp)}/{len(s134_df)} expressed (Max_RC>=10) in Rat-BM-Osteo ===")
    print("Expressed & |OC_OVXE_vs_SC_lfc| >= 0.8 among 134 BM Secreted Factors:")
    print(s134_exp[s134_exp["OC_OVXE_vs_SC_lfc"].abs() >= 0.8].sort_values("OC_OVXE_vs_SC_lfc", ascending=False).to_string(index=False))

    # 2D. Multi-Organ OVXE_vs_SC DEGs (Whole-Bone 244, Whole-Bone OVXC 349, Whole-Bone OVX_main 1310, Liver 1754, TA 931, Fat_n9 141, Fat_n11 149)
    organ_sets = []
    # WholeBone 244
    organ_sets.append(("Whole-Bone OVXE_vs_SC (q<0.05)", wb244[["Gene_ID", "Gene_Symbol", "DESeq2_lfc"]].rename(columns={"DESeq2_lfc": "ref_lfc"})))
    # WholeBone OVXC 349
    wb349 = pd.read_csv(BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables" / "WholeBone_OVXC_349_DEGs.csv")
    organ_sets.append(("Whole-Bone OVXC_vs_SC (q<0.05)", wb349[["Gene_ID", "Gene_Symbol", "DESeq2_lfc"]].rename(columns={"DESeq2_lfc": "ref_lfc"}), "lfc_OVXC_vs_SC"))
    # WholeBone OVX_main 1310
    wb1310 = pd.read_csv(BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables" / "WholeBone_OVXmain_1310_DEGs.csv")
    organ_sets.append(("Whole-Bone OVX_main (q<0.05)", wb1310[["Gene_ID", "Gene_Symbol", "DESeq2_lfc"]].rename(columns={"DESeq2_lfc": "ref_lfc"}), "lfc_OVX_main"))

    # Liver & TA
    for oname, fn in [("Liver OVXE_vs_SC (q<0.05)", "Liver__OVXE_vs_SC__all_genes.csv"),
                      ("TA Muscle OVXE_vs_SC (q<0.05)", "TA_muscle__OVXE_vs_SC__all_genes.csv")]:
        odf = pd.read_csv(BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks" / fn)
        odf_sig = odf[odf["BH_q_all_finite_tests"] < 0.05][["Gene_ID", "Gene_Symbol", "log2FoldChange"]].rename(columns={"log2FoldChange": "ref_lfc"})
        organ_sets.append((oname, odf_sig, "lfc_OVXE_vs_SC"))

    # Clean Fat_n9 & Fat_n11
    for oname, fn in [("Clean Fat_n9 OVXE_vs_SC (q<0.05)", "fit_fat_minus3.csv.gz"),
                      ("Clean Fat_n11 OVXE_vs_SC (q<0.05)", "fit_fat_minus24.csv.gz")]:
        fdf = pd.read_csv(BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28" / fn)
        fdf_sig = fdf[(fdf["contrast"] == "OVXE_vs_SC") & (fdf["DESeq2_q"] < 0.05)].copy()
        sym_col = "Gene_Symbol" if "Gene_Symbol" in fdf_sig.columns else ("symbol" if "symbol" in fdf_sig.columns else None)
        if sym_col is None:
            fdf_sig["Gene_Symbol"] = ""
        else:
            fdf_sig = fdf_sig.rename(columns={sym_col: "Gene_Symbol"})
        organ_sets.append((oname, fdf_sig[["Gene_ID", "Gene_Symbol", "DESeq2_lfc"]].rename(columns={"DESeq2_lfc": "ref_lfc"}), "lfc_OVXE_vs_SC"))

    cross_rows = []
    shared_ovxe_genes = {}
    for item in organ_sets:
        if len(item) == 2:
            sname, sdf = item
            oc_col = "lfc_OVXE_vs_SC"
        else:
            sname, sdf, oc_col = item
        n_deg = len(sdf)
        mapped = 0
        exp10 = 0
        same_all = 0
        cand2f_tot = 0
        cand2f_same = 0
        ref_vals, oc_vals = [], []
        same_2f_syms = []
        for _, r in sdf.iterrows():
            mr = match_gene_row(r["Gene_ID"], r["Gene_Symbol"])
            if mr is not None:
                mapped += 1
                if int(mr["Max_RC"]) >= 10:
                    exp10 += 1
                    rl = float(r["ref_lfc"])
                    ol = float(mr[oc_col])
                    ref_vals.append(rl)
                    oc_vals.append(ol)
                    if np.sign(rl) == np.sign(ol):
                        same_all += 1
                    if abs(ol) >= 1.0:
                        cand2f_tot += 1
                        if np.sign(rl) == np.sign(ol):
                            cand2f_same += 1
                            same_2f_syms.append(f"{mr['Gene_Symbol']}({rl:+.2f}/{ol:+.2f})")
        rho, prho = stats.spearmanr(ref_vals, oc_vals) if len(ref_vals) >= 5 else (np.nan, np.nan)
        bp_all = stats.binomtest(same_all, exp10, 0.5).pvalue if exp10 > 0 else np.nan
        bp_2f = stats.binomtest(cand2f_same, cand2f_tot, 0.5).pvalue if cand2f_tot > 0 else np.nan
        cross_rows.append({
            "Prior_DEG_Set": sname,
            "OC_Contrast": oc_col.replace("lfc_", ""),
            "Total_Prior_DEGs": n_deg,
            "Mapped_in_OC": mapped,
            "Expressed_in_OC_Ge10": exp10,
            "Expressed_Pct": round(exp10 / mapped * 100, 1) if mapped else 0.0,
            "SameDir_AllExpressed": f"{same_all}/{exp10} ({same_all/exp10*100:.1f}%)" if exp10 else "0/0",
            "Binom_p_AllExpressed": round(float(bp_all), 5) if pd.notna(bp_all) else np.nan,
            "OC_2Fold_Overlap": cand2f_tot,
            "SameDir_Among_OC_2Fold": f"{cand2f_same}/{cand2f_tot} ({cand2f_same/cand2f_tot*100:.1f}%)" if cand2f_tot else "0/0",
            "Binom_p_OC_2Fold": round(float(bp_2f), 5) if pd.notna(bp_2f) else np.nan,
            "Spearman_rho": round(float(rho), 3) if pd.notna(rho) else np.nan,
            "Spearman_p": round(float(prho), 5) if pd.notna(prho) else np.nan,
            "Top_Concordant_2Fold_Genes": "; ".join(same_2f_syms[:18]),
        })
        shared_ovxe_genes[sname] = same_2f_syms

    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(TAB_DIR / "11_CrossCohort_DEG_Reproducibility_Summary.csv", index=False, encoding="utf-8-sig")
    print("\n=== 2D. CROSS-COHORT / MULTI-ORGAN DEG REPRODUCIBILITY SUMMARY ===")
    print(cross_df.drop(columns=["Top_Concordant_2Fold_Genes"]).to_string(index=False))
    for k, v in shared_ovxe_genes.items():
        print(f"\nConcordant |OC log2FC|>=1 genes for [{k}] ({len(v)} total): {'; '.join(v[:25])}")

    # 2E. Summarize KEGG & GO_BP GSEA pathways for OVXE_vs_SC (C05), OVXE_vs_OVXC (C02), OVXE_vs_SE (C04)
    gsea_dir = BASE / "outputs" / "Osteoclast_DEG_GSEA_2026-10-26" / "tables"
    for cid, cname in [("C05", "OVXE_vs_SC"), ("C02", "OVXE_vs_OVXC"), ("C04", "OVXE_vs_SE")]:
        kdf = pd.read_csv(gsea_dir / f"{cid}_KEGG_GSEA_q05.csv")
        gdf = pd.read_csv(gsea_dir / f"{cid}_GO_BP_GSEA_q05.csv")
        print(f"\n=== GSEA SIGNIFICANT PATHWAYS ({cname}): KEGG={len(kdf)}, GO_BP={len(gdf)} ===")
        print("  Top KEGG Up & Down:")
        print(pd.concat([kdf.sort_values("NES", ascending=False).head(6), kdf.sort_values("NES", ascending=True).head(6)])[["term_name", "NES", "GSEA_FDR_q", "set_size_in_rank", "leading_edge_symbols"]].to_string(index=False))
        print("  Top GO_BP Up & Down:")
        print(pd.concat([gdf.sort_values("NES", ascending=False).head(5), gdf.sort_values("NES", ascending=True).head(5)])[["term_name", "NES", "GSEA_FDR_q", "set_size_in_rank"]].to_string(index=False))


if __name__ == "__main__":
    main()
