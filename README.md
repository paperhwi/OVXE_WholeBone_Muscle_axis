# OVXE_WholeBone_Muscle_axis

Reproducible analysis, statistical audit, public-reference benchmarking, and **latest publication figure-generation codebase** for the four-organ female rat study:

> **Bone and peripheral tissue responses to ovariectomy and chronic ethanol in female rats**

> **Latest-version, code-only repository:** All superseded legacy figure scripts (`v1–v4`, earlier multi-panel drafts, and preliminary pre-QC pipelines) have been removed so that this repository reflects **only the latest audited four-organ codebase**. Raw sequencing reads (FASTQ/BAM), gene expression matrices, targeted metabolomics sheets, unpublished manuscript text, and rendered binary figures are **not** tracked in version control. All scripts here reproduce the final analyses, sensitivity audits, external reference benchmarks, upgraded **Main Figures 1–8** (174 mm print width, 600 dpi), and streamlined **Supporting Information Figures S1–S19**.

---

## Study Overview & Key Positioning Axes

Using a **calorie-balanced, isocaloric pair-fed 2 × 2 ovariectomy-by-chronic-ethanol female Sprague–Dawley rat model** (5% ethanol vs isocaloric pair-fed control liquid diet for 6 weeks; compensated pre-failure window with intact hepatic synthetic genes *Alb*, *Apob*, *F2*, *Fgb*), this codebase integrates simultaneous four-organ replicated RNA-seq (`Whole Bone n = 12`, `TA n = 12`, `clean vWAT n = 8`, `unique-rat Liver n = 11`), germline SNP identity matching (`92` BAMs), direct `48`-BAM splice-junction auditing, single-cell/single-nucleus deconvolution, PROGENy/CollecTRI regulatory inference, seven-cohort cross-duration hepatic benchmarking (`10 days–40 weeks`), multi-organ natural-ageing/senescence specificity screening (`GSE132040`: `0/32` ageing sets, `0/56` positive senescence/SASP hallmarks, anti-correlated vWAT), 21-day *ex vivo* osteoclast profiling, and exploratory five-muscle/serum targeted metabolomics to distil two precision pre-failure validation targets:

1. **Six-week pre-failure hepatic inflection:** Stepwise periportal hepatocyte expansion (`65.1% → 79.6%`, `FDR = 0.0005`; flat HSC `1.52%`), `118` altered hepatokine transcripts, vWAT lipogenic-to-glucocorticoid/catabolic reversal (`CAMERA FDR = 0.030`, `0/6` shifted adipose lineages), NRF2 decay (`+1.07 → +0.07`), lipogenic flip (`OVXE +0.79` vs intact `SE −0.20`), and `9/10` early ECM/integrin priming DEGs anticipating 16-week Western-diet–alcohol fibrosis ahead of overt *Acta2*/*Timp1* activation.
2. **Periosteal PN4-*Postn*/osteolytic protease niche → TA intrinsic FAP state-shift axis:** Muscle-carry-over-adjusted whole-bone secretome reprogramming (`33` DEGs; `17/20` up vs `0/13` down in osteogenic surface lineages across 5 bone atlases, `P = 9.8 × 10⁻⁷`), bone-unique convergence of secretable *Postn* PN4 dominance (`85.4 ± 4.5%`, `0/24` PN1; *Dlk1* ADAM17-cleavable Ex5 `93.7%`), `5.3-fold` PN4-TPM surge, and `1,254-TPM` osteolytic protease niche (vs splicing-locked TA `29.3%` PN4 [`6/9` PN1] and OVXE-flat vWAT; `93.5%` Ex17 `GSLQPIIK` skipping guiding pan-isoform ELISA), coupled with composition-independent TA FAP reprogramming (*Sfrp2*, *Col6a6*, *Myod1*), five-muscle bone-proximity *Postn* divergence (`ρ = −0.95`), TA-vs-femoral target heterogeneity (`Z = +3.00/+4.91` vs `−1.53`), and shaft-muscle acylcarnitine/β-oxidation shifts.

---

## Quick Map: Final Figures (`Figs. 1–8` & `Figs. S1–S19`) to Code

| Manuscript Item | Core Content | Reproducibility Folders |
| :--- | :--- | :--- |
| **Fig. 1** | Calorie-balanced 2 × 2 factorial design, cohort QC summary and reserved phenotyping/histology layout | `01_preprocessing_and_snp_qc/`, `10_final_figures_and_qa/` |
| **Fig. 2 (`a–f`) & Fig. S1 (`a–e`)** | Secretion-first muscle-adjusted whole-bone secretome (`2a`: all 33 DEGs, `2b`: 6 flagship rat counts), 5-atlas cell-of-origin (`2c`, 57,994 profiles) & 4-cohort replication (`2d`; 4-cohort 33-factor heatmap in `Fig. S1e`), whole-bone *Postn* PN4 (`85.4%`) & *Dlk1* Ex5 (`93.7%`) dominance (`2e`), and cross-organ *Postn* PN4 phasing & `1,254-TPM` osteolytic protease specificity (`2f`) | `01_preprocessing_and_snp_qc/`, `02_bone_secretome_and_osteoclast/`, `09_postn_dlk1_isoforms_and_bone_proximity/`, `10_final_figures_and_qa/` |
| **Fig. 3 & Fig. S2** | Rat femur osteoclast sub-clustering (`GSE343407`; whole-library QC denominator) & 21-day *ex vivo* osteoclast profiles (`n = 1/group`, descriptive) | `02_bone_secretome_and_osteoclast/`, `10_final_figures_and_qa/` |
| **Fig. 4 (`a–f`) & Figs. S3, S8c, S11, S12a** | Signed NicheNet (`Postn`, `Igf1_Proxy`), 7,305-term GO, matched-rat bone–TA correlations (`n = 10`), TA FAP ratios & *Dgat2*, TA FAP-% / Fast-Type-II-% composition-adjusted DESeq2 (`4e`), TA CollecTRI TFs & replicated FAO/mitophagy DEGs (`4f`), muscle `Postn` snRNA/scRNA | `03_bone_muscle_interaction_and_fap/`, `08_regulatory_deconvolution_and_fao/`, `10_final_figures_and_qa/` |
| **Fig. 5 (`a–f`) & Fig. S4** | Five hindlimb muscles (Soleus, EDL, TA, Gastrocnemius, Femoral): myosin shares (`5a`), contractile shifts (`5b`), two-stage dissection + divergent NicheNet *Postn* targets (`TA +3.00/+4.91` vs `Femoral −1.53`) (`5c`), ECM vs mass + local *Postn* by bone proximity (`Bone-shaft` ↓ vs `Non-shaft` ↑, `ρ = −0.95`) (`5d`), acylcarnitines (`5e`), ceramides & BCAAs (`5f`) | `04_five_muscle_and_metabolomics/`, `09_postn_dlk1_isoforms_and_bone_proximity/`, `10_final_figures_and_qa/` |
| **Fig. 6 (`a–f`) & Figs. S8a–b,d–e, S9, S12b** | Serum kynurenine & conjugated bile acids, TA myokines, clean vWAT (`n = 8`) DESeq2 & `camera` GR/catabolic enrichment (`m = 8, FDR = 0.030`), iWAT/BAT depots, vWAT PROGENy JAK-STAT/NF-κB & CollecTRI reversal (`6e`), vWAT `CompPC1` composition-independence audit (`6f`; `0/6` shifted), periovarian adipose snRNA (`GSE176171`), common `n = 6` model | `01_preprocessing_and_snp_qc/`, `03_bone_muscle_interaction_and_fap/`, `04_five_muscle_and_metabolomics/`, `08_regulatory_deconvolution_and_fao/`, `10_final_figures_and_qa/` |
| **Fig. 7 (`a–f`) & Figs. S5, S7, S8f, S13, S14** | Mouse Visium (`GSE192741`) Zone 1/3 spatial maps (`7a`) & 9-layer curves (`7d`), 20 periportal/pericentral genes (`CAMERA q = 0.056/0.344`; `7b–c`), 11-rat Zone ANOVA (`7e`) & cross-contrast check (`7f`), clean 3-panel confounder sensitivity (`Fig. S13`), independent rat/mouse benchmarks (`Fig. S14`) | `01_preprocessing_and_snp_qc/`, `05_liver_zonation_and_hepatokines/`, `07_public_and_cross_duration_benchmarks/`, `10_final_figures_and_qa/` |
| **Fig. 8 & Figs. S13b–c, S15, S16** | `118` altered hepatokines (unique-rat `n = 11`; 6 dual-contrast hits incl. *Hyal1*), bone receptor mapping, `17/20` QC-evaluable enzyme–metabolite pairs, tissue–serum concordance (+ 28-analyte shared panel), serum/muscle amino acids, muscle PQN sensitivity (`S15a–c`) & AA–nitrogen hypothesis (`S15d`) | `04_five_muscle_and_metabolomics/`, `05_liver_zonation_and_hepatokines/`, `07_public_and_cross_duration_benchmarks/`, `10_final_figures_and_qa/` |
| **Fig. S6** | 92-BAM germline SNP identity verification & within-animal circadian synchrony | `01_preprocessing_and_snp_qc/` |
| **Fig. S10** | Multi-organ Tabula Muris Senis natural-ageing (`GSE132040`, `0/32` across 3 benchmarks) & 14 senescence/SASP hallmarks (`0/56` positive; TA `Nutrient/IGF/Insulin FDR = 0.038`) | `06_natural_aging_negative_control/` |
| **Fig. S17 (`a–g`)** | Direct 48-BAM splice-junction audit (*Postn* PN4/Ex23, *Dlk1* Ex5, *Igf1*, *Enpp2*, *Fndc5*, *Cxcl12*, *Spp1*, *Fgf13*), predicted POSTN/DLK1 pools & 77-candidate processing classes | `09_postn_dlk1_isoforms_and_bone_proximity/` |
| **Fig. S18 (`a–e`)** | Complete 4-organ PROGENy (`14×8`) & CollecTRI (`16×8`) heatmaps, Liver HSC-%-adjusted `DESeq2` (`1,298` DEGs), 4-organ DWLS-NNLS deconvolution trajectories, and orthogonal bone carry-over validation (`S18e`; `r = 0.912, ρ = 0.972`) | `08_regulatory_deconvolution_and_fao/`, `10_final_figures_and_qa/` |
| **Fig. S19 (`a–d`)** | Cross-duration hepatic benchmarking (`10 days–40 weeks`) across 7 public intact-rodent ethanol cohorts: module trajectories (`S19a`), 6-wk OVXE vs 16-wk WDA ECM priming (`S19b`), global OVXE-DEG concordance (`S19c`) & 9-cohort × 31-gene matrix (`S19d`) | `07_public_and_cross_duration_benchmarks/`, `10_final_figures_and_qa/` |

---

## Clean Repository Structure (`01_` → `10_`)

### `01_preprocessing_and_snp_qc/` — Upstream Quantification, Germline SNP Audit & Core DE Sensitivity
- `01_setup_align_tools_and_rn6_ref.sh`, `01b_prepare_rn6_gtf_and_anno.py`, `02_align_and_quantify_40tissues.sh`, `04_build_expression_matrices_and_qc.py` — `rn6` (NCBI RefSeq 106) alignment and stranded quantification for the exploratory multi-tissue cohort.
- `03_germline_snp_identity_audit.py`, `03b_forensic_check_anomalies.py`, `04b_purity_chry_liver_check.py` — 92-BAM germline SNP identity verification separating same-animal (≥93.3%) from distinct-animal (≤81.8%) pairs (**Fig. S6**, **Fig. S7d**).
- `prepare_inputs.py`, `run_unified_de.R`, `01_run_validated_reanalysis.py`, `redo_rna_and_camera.R`, `01_run_clean_vwat_n8_deseq2.R`, `redo_supplementary_tables.py` — Primary `DESeq2` (`muscle133_z`-adjusted whole bone, TA `n = 12`, clean vWAT `n = 8`, unique-rat liver `n = 11`), `edgeR` quasi-likelihood sensitivity (`ρ = 0.991–0.9998`), and `limma-voom/camera` module tests (**Figs. S7–S8**).

### `02_bone_secretome_and_osteoclast/` — Whole-Bone Secretome Origin & Ex Vivo Osteoclast Profiles (**Figs. 2–3, S1–S2**)
- `sc_bone_utils.py`, `01_download_bone_scrna_refs.py`, `02b_build_rat_mouse_orthologs.py`, `03a_cluster_and_discover_markers.py`, `03b_quantify_wholebone_deg_origins.py`, `04_build_consensus_lineage_tables.py` — Five-atlas bone/marrow sc/snRNA-seq integration (`GSE280407`, `GSE343407`, `GSE341138`, `GSE128423`, `GSE325591`; 57,994 profiles) and flushed marrow (`GSE137869`).
- `01_analyze_rat_bm_osteo_ovxe.py`, `01_build_rat_oc_pseudobulks_and_compare.py` — Rat femur phagocyte/osteoclast sub-clustering and 21-day *ex vivo* osteoclast benchmarking (`n = 1/group`, descriptive).

### `03_bone_muscle_interaction_and_fap/` — Bone-to-TA Coupling, FAP State Audit & External Muscle/Adipose Atlases (**Figs. 4a–d, S3, S8c, S11–S12**)
- `01_reaudit_ta_bone_secretome.py`, `03_add_origin_and_go_figures.py`, `run_coupling.py` — Bone-to-TA TPM ratios, signed NicheNet (24 ligands), 7,305-term GO enrichment, and `n = 10` SNP-matched bone–TA partial correlations.
- `01_ta_fap_tierA_camera_and_ratios.R`, `04_deseq2_only_vs_edger_camera_comparison.R` — Pan-FAP normalised ratios (`Sfrp2 +2.30, FDR = 0.029`) and `0/40` CAMERA audit.
- `run_postn_atlas.py`, `ext_atlas_common.py`, `ext_atlas_download_inputs.py`, `ext_atlas_range_download.py`, `ext_muscle_adipose_atlas.py` — Reanalysis of rat/mouse muscle snRNA/scRNA (`GSM4331861`, `GSM4522964`, `GSE214892`, `GSE143437`) and female mouse periovarian adipose nuclei (`GSE176171`).

### `04_five_muscle_and_metabolomics/` — Five-Muscle Atlas, 630-Analyte Metabolomics & vWAT Catabolic Mechanism (**Figs. 5, 6a–d, 8d–f, S4, S8–S9, S15**)
- `01_five_muscle_baseline_and_secretome_reproduction.py`, `02_comprehensive_five_muscle_axis_and_trait_analysis.py`, `03_clean_nucDESeq2_five_muscle_deep_audit.py`, `04_divergent_programs_and_myokines.py` — Myosin profiles, TA concordance, two-stage dissection, and ECM–mass divergence across five hindlimb muscles.
- `01_metabolomics_qc_and_five_muscle_multiomics.py`, `02_multiorgan_and_3cohort_meta_analysis.py`, `02_full630_metabolome_muscle_serum_adipose_audit.py`, `03_adipose_stress_sensors_and_muscle_secretome_benchmark.py`, `04_samerat_TA_to_vWAT_coupling_and_organ_competition.py` — Biocrates MxP Quant 500 `LOD`/`LLOQ`/`ULOQ` grading, anserine contamination check, PQN sensitivity, and quad-matched `n = 6` competing-organ models.
- `01_wat_massloss_camera_and_gene_audit.R` — Two-stage vWAT lipogenesis collapse (*Scd*/*Scd2*) and targeted `m = 8` glucocorticoid/catabolic `CAMERA` test (`FDR = 0.030`).

### `05_liver_zonation_and_hepatokines/` — Spatially Anchored Liver Zonation, Hepatokines & Systemic Confounders (**Figs. 7, 8a–c, S5, S13**)
- `01_pillar1_liver_bone_secretome_reaudit.py`, `02_pillar2_3_liver_zonation_and_triad_relay.py`, `03_pillar4_5_6_metabolome_and_phenotype_audit.py`, `10_spatial_visium_zonation_validation_and_fig7.py` — Mouse 10x Visium (`GSE192741`, 7,187 spots) 9-layer zonation, 11-rat Zone ANOVA, `118` hepatokines, bone receptor mapping, and `17/20` enzyme–metabolite pairs.
- `01_pillar1_four_organ_factorial_and_systemic_confounder_audit.R`, `02_pillar2_portal_vwat_and_ta_to_liver_bridges.py`, `03_pillar3_visium_spatial_receptors_hepatokines_sulfur.py`, `04_pillar4_wholebody_biochemical_flux_circuits.py`, `run_logic_audit.py` — Unified 4-organ Type III variance decomposition, circadian/GR confounder adjustments, and residual degrees-of-freedom audits.

### `06_natural_aging_negative_control/` — Natural-Ageing & Senescence Specificity Benchmark (**Fig. S10**)
- `01_download_aging_benchmarks.py`, `02_run_accelerated_aging_audit.R`, `03_plot_aging_audit_figure.py` — Tabula Muris Senis (`GSE132040`) 3 natural-ageing benchmarks (`0/32` CAMERA) and 14 canonical senescence/SASP modules (`0/56` positive; TA `Nutrient/IGF/Insulin FDR = 0.038`).

### `07_public_and_cross_duration_benchmarks/` — External Rodent Benchmarks & 7-Cohort Cross-Duration Hepatic Trajectory (**Figs. S14, S15c, S16, S19**)
- `analyze_public_benchmarks.py` — Healthy Wistar rat Visium A1/B1, male rat ethanol liver arrays (`GSE33785`), and chronic ethanol female mouse multi-omics (`Willis et al. 2026` Data S1).
- `run_cross_duration_liver_de.R`, `analyze_cross_duration_liver.py` — Recomputed R 4.3.2 `DESeq2`/`limma` differential expression across six public GEO rodent ethanol liver cohorts (`GSE346368`, `GSE280478`, `GSE221713`, `GSE33785`, `GSE239714`, `GSE269058`) integrated with `Willis et al. 2026` (34–40 weeks) and our 6-week `Liver n = 11` cohort.

### `08_regulatory_deconvolution_and_fao/` — PROGENy/CollecTRI, Bulk Deconvolution & Mitonuclear/FAO Audit (**Main Figs. 4e–f, 6e–f & Fig. S18**)
- `run_collectri_progeny_2026_12_29.py` — Unbiased 4-organ PROGENy pathway activity (MLM, 14 pathways, top-500 vs top-100 sensitivity) and OmniPath CollecTRI regulon inference (ULM, 502–524 TFs/organ).
- `run_analysis3_mitonuclear_2026_12_29.R` — Replicated 4-organ mitonuclear negative control (`0/88` CAMERA sets, 48-BAM `chrM` fractions) and replicated FAO/carnitine DEGs.
- `run_analysis4_deconvolution_2026_12_29.py`, `run_analysis4_comp_adjusted_de_2026_12_29.R`, `run_analysis4_targeted_fap_hsc_2026_12_29.R` — Four-organ DWLS/MuSiC-style NNLS deconvolution (`ρ = 0.958–0.993` vs relative-NNLS) and composition-adjusted `DESeq2` sensitivity.

### `09_postn_dlk1_isoforms_and_bone_proximity/` — Multi-Organ *Postn*/*Dlk1* Isoform & Five-Muscle Bone-Proximity Audit (**Main Figs. 2e–f, 5c–d & Fig. S17**)
- `analyze_multiorgan_postn_dlk1_isoforms_2026_12_29.py` — Cross-organ *Postn* PN4 (`ΔEx17/ΔEx21`), *Dlk1* cleavable Ex5 (`DLK1-A`), single-molecule paired-end PN1 phasing, secretable `PN4-TPM`, osteolytic protease-niche (`1,254 TPM`), splicing-factor correlations, and five-muscle `NucDESeq2` bone-proximity *Postn* audit.
- `build_notebook_analysis6_2026_12_29.py` — Generates the executed reproducible Jupyter notebook for the isoform and bone-proximity analysis.

### `10_final_figures_and_qa/` — Final Publication Figures (`Figs. 1–8`, `Figs. S13, S18–S19`) & Programmatic QA
- `figures4papers_style.py` — Shared publication Matplotlib style helper (despined high-contrast axes, semantic palette, editable TrueType Type-42 PDF export).
- `build_main_figures_2026_12_29.py` — Final upgraded **Main Figures 1–8** builder (174.0 mm print width, 600-dpi RGB LZW TIFF ZIP + Review Preview PDF).
- `build_figS13_3panel_2026_12_29.py` — Clean 3-panel **Supporting Figure S13**.
- `build_consolidated_si_S18_S19_2026_12_29.py` — Final consolidated **Supporting Figures S18 & S19**.
- `qa_audit_2026_12_29.py` — End-to-end programmatic QA suite verifying dynamic word/reference counts, sequential `[1]–[40]` citations, 600-dpi/174 mm TIFF specifications, 20-page `S1–S19` SI PDF integrity, and zero forbidden/markup/ghost-text leaks.

---

## Software Requirements & Path Configuration

- **Python ≥ 3.11**: `pip install -r requirements.txt`
- **R 4.3.2**: `DESeq2` (`1.42.0`), `edgeR` (`4.0.16`), `limma` (`3.58.1`), `Rsamtools` (`2.18.0`), `GenomicAlignments` (`1.38.2`), `readxl`, `dplyr`, `readr`, `tibble`
- **Optional alignment tools** (`01_preprocessing_and_snp_qc/*.sh`): `hisat2`, `samtools`, `subread` (`featureCounts`)

Because private animal sequencing files, metabolomics matrices, and unpublished manuscript prose are excluded from version control, update the top-level directory constants (`BASE` / `ROOT` / `OUT`) in each script to your local data directory and run sequentially (`01_` → `10_`). All external public cohorts are downloaded from GEO or the cited primary archives (`GSE280407`, `GSE343407`, `GSE341138`, `GSE137869`, `GSE128423`, `GSE325591`, `GSE192740`, `GSE192741`, `GSE132040`, `GSE150065`, `GSE214892`, `GSE143437`, `GSE176171`, `GSE33785`, `GSE346368`, `GSE280478`, `GSE221713`, `GSE239714`, `GSE269058`, UCSC rat liver Visium browser, and `Willis et al. 2026` Data S1 / `PRJNA1274880`).
