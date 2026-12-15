# OVXE_WholeBone_Muscle_axis

Analysis, statistical audit, public-reference benchmarking, and publication figure-generation codebase for the four-organ rat study:

> **Ovariectomy and ethanol remodel the bone secretome alongside muscle, adipose and periportal liver reprogramming**

> **Code-only repository:** Raw sequencing reads (FASTQ/BAM), gene expression matrices, targeted metabolomics sheets, unpublished manuscript text, and rendered binary figures are **not** included in this repository. All scripts contained here reproduce the computational analyses, sensitivity audits, external reference benchmarks, main figures (**Figures 1–8**), and supporting figures (**Supporting Information Figures S1–S16** and **Appendices S1–S2**).

---

## Quick Map: Manuscript Figures to Code

| Manuscript Item | Core Content | Reproducibility Folders |
| :--- | :--- | :--- |
| **Fig. 1** | Reserved layout for planned multi-organ phenotyping | `14_jcsm_figures_and_si_assembly/` |
| **Fig. 2 & Fig. S1** | Muscle-adjusted whole-bone secretome (33 factors), 4-cohort vs 5-atlas bone single-cell origin (57,994 profiles), 4-week OVX reference | `01_preprocessing_and_de/`, `02_fig2_bone_secretome_and_osteoclast/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 3 & Fig. S2** | Rat femur osteoclast sub-clustering (`GSE343407`) & 21-day *ex vivo* osteoclast profiles (`n = 1/group`, descriptive) | `02_fig2_bone_secretome_and_osteoclast/`, `12_four_organ_logic_bridge_and_single_cell/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 4 & Figs. S3, S8c, S11, S12a, S16a** | Signed NicheNet (`Postn`, `Igf1_Proxy`), 7,305-term GO, matched-rat bone–TA correlations (`n = 10`), TA FAP ratios, skeletal-muscle `Postn` snRNA/scRNA (`GSM4331861`, `GSM4522964`, `GSE214892`, `GSE143437`) & female mouse comparator | `03_fig3_bone_ta_secretome_interaction/`, `09_ta_fap_and_wat_mechanism/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 5 & Fig. S4** | Five hindlimb muscles (Soleus, EDL, TA, Gastrocnemius, Femoral): myosin gradient, contractile/ECM shifts, acylcarnitines, ceramides, BCAAs | `04_fig4_five_muscle_comparison/`, `05_fig5_fig6_metabolomics_and_multiorgan/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 6 & Figs. S8a–b,d–e, S9, S12b, S16b–c** | In-range serum kynurenine & conjugated bile acids, TA myokines, clean vWAT (`n = 8`) DESeq2 & `camera` GR/catabolic enrichment, iWAT/BAT depots, periovarian adipose snRNA (`GSE176171`), common `n = 6` organ model | `05_fig5_fig6_metabolomics_and_multiorgan/`, `08_statistical_audit_and_sensitivity/`, `09_ta_fap_and_wat_mechanism/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 7 & Figs. S5, S7, S8f, S13, S14** | Spatially anchored periportal liver remodelling (`GSE192741` mouse Visium, 11 unique rats ANOVA), bone/TA/vWAT–liver confounder sensitivity, healthy Wistar rat Visium & `GSE33785` rat ethanol benchmarks | `07_supplementary_liver_wat_n3/`, `08_statistical_audit_and_sensitivity/`, `10_liver_visium_and_hepatokines/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 8 & Figs. S13c–d, S15** | 131 altered hepatokines, bone receptor mapping, 23/25 liver enzyme–metabolite coupling, tissue–serum concordance (+ 24-analyte common-panel sensitivity), serum/muscle amino acids & porcine arteriovenous gradients | `10_liver_visium_and_hepatokines/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. S6** | 92-BAM germline SNP identity verification & within-animal circadian synchrony | `01_preprocessing_and_de/` |
| **Fig. S10** | Natural-ageing and senescence negative control (`GSE132040`, 0/32 sets by `camera`) | `11_natural_aging_negative_control/` |

---

## Repository Structure (`01_` → `14_`)

### `01_preprocessing_and_de/` — Upstream Quantification, Germline SNP Identity Audit & Core DE
- `prepare_inputs.py`, `run_unified_de.R`, `01_run_validated_reanalysis.py` — Primary `n = 3/group` multi-tissue count preparation, muscle-adjusted whole-bone DESeq2, and 33-factor secretome curation.
- `01_setup_align_tools_and_rn6_ref.sh`, `01b_prepare_rn6_gtf_and_anno.py`, `02_align_and_quantify_40tissues.sh`, `04_build_expression_matrices_and_qc.py` — HISAT2 alignment and `featureCounts` stranded quantification against `rn6` (NCBI RefSeq 106) for the exploratory 5-muscle and multi-organ cohort.
- `03_germline_snp_identity_audit.py`, `03b_forensic_check_anomalies.py`, `04b_purity_chry_liver_check.py` — Pairwise germline SNP concordance across 92 archived BAM alignments separating same-animal (≥93.3%) from distinct-animal (≤81.8%) pairs and identifying duplicate, mislabelled, swapped, and chimeric libraries (**Fig. S6**, **Fig. S7d**).

### `02_fig2_bone_secretome_and_osteoclast/` — Whole-Bone Secretome Origin & Ex Vivo Osteoclast Profiles (**Figs. 2–3, S1–S2**)
- `sc_bone_utils.py`, `01_download_bone_scrna_refs.py`, `02b_build_rat_mouse_orthologs.py`, `03a_cluster_and_discover_markers.py`, `03b_quantify_wholebone_deg_origins.py`, `04_build_consensus_lineage_tables.py` — Integrates five rodent bone/marrow sc/snRNA-seq atlases (`GSE280407`, `GSE343407`, `GSE341138`, `GSE128423`, `GSE325591`; 57,994 profiles) and flushed rat marrow (`GSE137869`) for both 4-cohort (`P = 0.038`) and 5-atlas (`P = 9.8 × 10⁻⁷`) lineage mapping.
- `01_analyze_rat_bm_osteo_ovxe.py`, `01_build_rat_oc_pseudobulks_and_compare.py` — Sub-clustering of rat femur osteoclast lineages (`GSE343407`) and descriptive benchmarking of 21-day M-CSF/RANKL osteoclast cultures (`n = 1/group`) across 553 lineage-specific genes (`τ ≥ 0.70`) and 7 functional modules.

### `03_fig3_bone_ta_secretome_interaction/` — Bone-to-TA Ligand–Target & Same-Rat Coupling (**Figs. 4a–c, S3a**)
- `01_reaudit_ta_bone_secretome.py`, `run_coupling.py`, `03_add_origin_and_go_figures.py`, `04_add_sign_of_action_panel.py` — Bone-to-TA TPM ratios, signed NicheNet enrichment across 24 ligands (`Postn`, `Igf1_Proxy`), 7,305-term GO enrichment, and `n = 10` SNP-matched bone–TA partial correlations (local-adjusted, group-only, and group + local sensitivity).

### `04_fig4_five_muscle_comparison/` — Five-Muscle Comparative Susceptibility (**Figs. 5a–d, S4**)
- `01_five_muscle_baseline_and_secretome_reproduction.py`, `02_comprehensive_five_muscle_axis_and_trait_analysis.py`, `03_clean_nucDESeq2_five_muscle_deep_audit.py`, `04_divergent_programs_and_myokines.py` — Myosin heavy-chain shares (`Myh7/2/1/4`), TA signature concordance, two-stage OVX vs ethanol dissection, ECM–mass divergence, and contractile/myokine shifts across Soleus, EDL, TA, Gastrocnemius, and Femoral quadriceps.

### `05_fig5_fig6_metabolomics_and_multiorgan/` — Targeted Metabolomics & Multi-Organ Survey (**Figs. 5e–f, 6a,d, S9**)
- `01_metabolomics_qc_and_five_muscle_multiomics.py`, `02_multiorgan_and_3cohort_meta_analysis.py` — Biocrates MxP Quant 500 (630 analytes) QC, acylcarnitine/ceramide/BCAA profiling across five muscles, adipose depot divergence (vWAT, iWAT, BAT), and circulating metabolite comparisons.

### `06_figure_generation/` — Initial Multi-Panel Styling & Standalone Panel Utilities
- `figures4papers_style.py`, `render_all_standalone_panels.py`, `generate_revised_6_figures.py`, `generate_nm_figures_4_and_6.py`, `build_editable_nm_figures_pptx.py` — Shared `figures4papers` house-style helper and earlier composite rendering scripts.

### `07_supplementary_liver_wat_n3/` — Baseline Liver & Visceral WAT (`n = 3`) Diagnostics and Enrichment
- Post-fit DE/interaction diagnostics, GO/KEGG/Reactome ORA/GSEA, marrow-PC1 covariate models, and baseline bone–liver/WAT interactome scripts.

### `08_statistical_audit_and_sensitivity/` — Small-Sample Method Sensitivity, Clean vWAT (`n = 8`) & Full Analytical Range Audit (**Figs. S7, S8, S9**)
- `redo_rna_and_camera.R`, `redo_supplementary_tables.py`, `build_audited_figures.py`, `update_adipose_panels.py`, `build_panel_source_index.py` — Primary DESeq2 vs conservative edgeR quasi-likelihood F-test concordance (`ρ = 0.991–0.9998`), liver duplicate-donor deduplication (`n = 11` and `n = 10`), correlation-aware `limma-voom/camera` module tests, and strict `LOD`/`LLOQ`/`ULOQ` serum grading (60/630 in range).
- `01_run_clean_vwat_n8_deseq2.R`, `02_full630_metabolome_muscle_serum_adipose_audit.py`, `03_adipose_stress_sensors_and_muscle_secretome_benchmark.py`, `04_samerat_TA_to_vWAT_coupling_and_organ_competition.py`, `05_plot_muscle_serum_adipose_figures_f4p.py` — Quality-controlled vWAT (`n = 8`), anserine muscle carry-over audit (`OVXE_399_Fat` exclusion), and quad-matched common-subset (`n = 6`) competing-organ attribution audit (**Fig. S8d**).

### `09_ta_fap_and_wat_mechanism/` — TA FAP State Audit & vWAT Catabolic Mechanism (**Figs. 4d, 6b–c, S3b–c, S8a–c,e–f**)
- `01_ta_fap_tierA_camera_and_ratios.R`, `02_plot_ta_fap_tierA_f4p.py`, `04_deseq2_only_vs_edger_camera_comparison.R`, `05_plot_deseq2_only_vs_edger_camera_f4p.py` — Pan-FAP normalised ratios (`log2(gene) − mean log2(Pdgfra, Cd34, Dcn)`, 20 ratios/contrast; `Sfrp2 +2.30, FDR = 0.029`) and `camera` tests across 8 TA stromal/immune modules (`0/40` FDR < 0.05).
- `01_wat_massloss_camera_and_gene_audit.R`, `02_plot_wat_massloss_f4p.py` — Two-stage `OVXC/SC` vs `OVXE/OVXC` vWAT lipogenesis (`Scd/Scd2↓`) and glucocorticoid/catabolic `camera` module test (`FDR = 0.030`).

### `10_liver_visium_and_hepatokines/` — Spatially Anchored Liver Zonation & Hepatokines (**Figs. 7a–f, 8a–d, S5**)
- `01_pillar1_liver_bone_secretome_reaudit.py`, `02_pillar2_3_liver_zonation_and_triad_relay.py`, `03_pillar4_5_6_metabolome_and_phenotype_audit.py`, `09_generate_fig3_spatial_zonation_f4p.py`, `10_spatial_visium_zonation_validation_and_fig7.py` — Mouse 10x Visium (`GSE192741`, 7,187 spots) 9-layer CV→PV zonation scoring, 11-rat additive two-way ANOVA, 131 altered hepatokines, bone receptor mapping, 23/25 curated enzyme–metabolite coupling, and 9-rat bone–liver module screens.

### `11_natural_aging_negative_control/` — Rodent Natural-Ageing Benchmark (**Fig. S10**)
- `01_download_aging_benchmarks.py`, `02_run_accelerated_aging_audit.R`, `03_plot_aging_audit_figure.py` — Transcriptome-wide correlation and `limma-voom/camera` testing against `GSE132040` across 32 ageing/senescence gene sets in all four organs (`0/32` at FDR < 0.05).

### `12_four_organ_logic_bridge_and_single_cell/` — Four-Organ Sensitivity, Muscle `Postn` snRNA/scRNA & External Rodent Cell Atlases (**Figs. S11–S13**)
- `01_pillar1_four_organ_factorial_and_systemic_confounder_audit.R`, `02_pillar2_portal_vwat_and_ta_to_liver_bridges.py`, `03_pillar3_visium_spatial_receptors_hepatokines_sulfur.py`, `04_pillar4_wholebody_biochemical_flux_circuits.py`, `05_pillar5_osteoclast_clastokine_4organ_specificity_pancreas.py` — Expression-filtered four-organ factorial interaction audit (`Fig. S13a`), circadian/glucocorticoid confounder adjustment across TA/vWAT/bone–liver pairs (`Fig. S13b`, `TA Pla2g2c–GH–STAT5`, 18-pair GR sensitivity), 10,002-orthologue Visium gradients (`Fig. S13c`), sulfur/nitrogen circuits (`Fig. S13d`, `Fig. 8e–f`), and 4-organ secretome specificity (`11/33` highest in bone).
- `run_postn_atlas.py`, `plot_postn_atlas.py`, `build_kjh_postn_figures.py` — Reanalysis of rat muscle snRNA (`GSM4331861`), mouse TA snRNA (`GSM4522964`), and mouse TA cardiotoxin injury scRNA (`GSE214892`) plus 10-rat bone/TA *Postn* multiple regression (**Fig. S11**).
- `ext_atlas_common.py`, `ext_atlas_download_inputs.py`, `ext_atlas_range_download.py`, `ext_muscle_adipose_atlas.py`, `ext_muscle_adipose_figures.py` — Author-labelled uninjured mouse TA (`GSE143437`, 7,028 cells) and chow-fed female mouse periovarian adipose nuclei (`GSE176171`, 7,391 adipocytes) (**Fig. S12**).
- `run_logic_audit.py` — Post-hoc verification of `Pappa2–Insr`/`Mmp2–Grb10` residual degrees of freedom (`df = 5` and `df = 4`), common-panel tissue–serum metabolite concordance (`24 common analytes: liver +0.23, soleus +0.52`), and matched-rat liver–vWAT DNL contrasts.

### `13_public_reference_benchmarks/` — Cross-Cohort Physiological & Species Benchmarks (**Figs. 7g–h, 8g, S14–S16**)
- `analyze_public_benchmarks.py`, `public_panels.py`, `assemble_support.py` — Independent descriptive validation using healthy Wistar rat liver Visium sections A1/B1, pre-hepatectomy rat ethanol liver arrays (`GSE33785`, 12/group), corrected fasted porcine arteriovenous amino acid gradients (five pigs, 10 draws/bed), and chronic ethanol female mouse multi-omics (Data S1; liver nitrogen genes, plantarflexor/liver amino acids, and *Postn* RNA vs POSTN protein).

### `14_jcsm_figures_and_si_assembly/` — Final JCSM 174 mm Publication Figures & Supporting Information Build
- `01_generate_main_figs_1_to_4.py`, `02_generate_main_figs_5_to_7_and_supp.py`, `04_generate_upgraded_main_figs_2_3_5_8.py`, `05_stage_and_generate_extended_data_S1_to_S10.py` — Base multi-panel main and extended-data figure generators.
- `figures4papers_style.py`, `fig_configs*.py`, `jcsm_compact*.py`, `m01.py`, `m02.py`, `m04.py`, `m10.py`, `run_redraw*.py`, `fig_edit.py`, `si_build.py`, `render_figures.sh`, `figures_four_organ.py`, `supplement_four_organ.py`, `fig8_amino_acid_nitrogen.py`, `merge_fig7.py` — 174 mm print-width vector figure redraw and 4-organ layout pipeline.
- `build_revised_figures.py`, `build_revised_si.py` — Final 2026-12-15 logic-revised builders generating updated **Figs. 3, 6, 7 (`a–h`), and 8 (`a–h`)** and the clean four-organ **Supporting Information Figures S1–S16** and **Appendices S1–S2** PDFs.

---

## Software Requirements

- **Python ≥ 3.10**: `pip install -r requirements.txt`
- **R ≥ 4.2**: `DESeq2`, `edgeR`, `limma`, `dplyr`, `readr`, `tibble`
- **Alignment tools** (optional, for raw FASTQ processing in `01_preprocessing_and_de/*.sh`): `hisat2`, `samtools`, `subread` (`featureCounts`)

## Data Availability & Path Configuration

Because private animal RNA-seq, metabolomics matrices, and unpublished manuscript text are excluded from version control, scripts reference local workspace root constants (`BASE` / `ROOT` / `OUT`) at the top of each script. Update the root path variables to your local data directory and run the folders sequentially (`01_` → `14_`). All external public datasets are fetched directly from GEO or the cited primary archives (`GSE280407`, `GSE343407`, `GSE341138`, `GSE137869`, `GSE128423`, `GSE325591`, `GSE192741`, `GSE132040`, `GSE214892`, `GSE143437`, `GSE176171`, `GSE33785`, UCSC rat liver Visium browser, PMC9514224 corrected porcine AV Data File 3, and Willis et al. 2026 Data S1).
