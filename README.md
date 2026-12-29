# OVXE_WholeBone_Muscle_axis

Analysis, statistical audit, public-reference benchmarking, and publication figure-generation codebase for the four-organ rat study:

> **Bone and peripheral tissue responses to ovariectomy and chronic ethanol in female rats**

> **Code-only repository:** Raw sequencing reads (FASTQ/BAM), gene expression matrices, targeted metabolomics sheets, unpublished manuscript text, and rendered binary figures are **not** included in this repository. All scripts contained here reproduce the computational analyses, sensitivity audits, external reference benchmarks, upgraded main figures (**Figures 1–8**, featuring secretion-first + cross-organ isoform-specificity `Fig. 2a–f`, promoted regulatory/deconvolution/FAO panels `4e–f` & `6e–f`, and restored Zone 1/3 `Fig. 7a–f`), and streamlined supporting figures (**Supporting Information Figures S1–S19** and **Appendices S1–S3**).

---

## Quick Map: Manuscript Figures to Code

| Manuscript Item | Core Content | Reproducibility Folders |
| :--- | :--- | :--- |
| **Fig. 1** | Factorial design, cohort QC summary and reserved phenotyping/histology layout | `14_jcsm_figures_and_si_assembly/` |
| **Fig. 2 (`a–f`) & Fig. S1 (`a–e`)** | **Secretion-first** whole-bone muscle-adjusted secretome (`2a`: all 33 DEGs, `2b`: 6 flagship individual-rat counts), 5-atlas bone single-cell origin (`2c`, 57,994 profiles) & 4-cohort replication (`2d`; 4-cohort 33-factor heatmap in `Fig. S1e`), **whole-bone secreted-isoform dominance (`2e`: *Postn* PN4 `85.4 ± 4.5%` & *Dlk1* cleavable Ex5 `93.7 ± 8.5%`)**, and **cross-organ *Postn* specificity (`2f`: Bone vs TA `29.3%` [`P = 4.7 × 10⁻⁵`, `6/9` vs `0/24` PN1] vs OVXE-flat vWAT vs ND Liver + `1,254 TPM` osteolytic protease niche)** | `01_preprocessing_and_de/`, `02_fig2_bone_secretome_and_osteoclast/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 3 & Fig. S2** | Rat femur osteoclast sub-clustering (`GSE343407`; whole-library QC denominator) & 21-day *ex vivo* osteoclast profiles (`n = 1/group`, descriptive) | `02_fig2_bone_secretome_and_osteoclast/`, `12_four_organ_logic_bridge_and_single_cell/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 4 (`a–f`) & Figs. S3, S8c, S11, S12a, S16a** | Signed NicheNet (`Postn`, `Igf1_Proxy`), 7,305-term GO, matched-rat bone–TA correlations (`n = 10`), TA FAP ratios & *Dgat2*, **TA FAP-% / Fast-Type-II-% composition-adjusted DESeq2 (`4e`)**, **TA CollecTRI TF regulons & replicated FAO/mitophagy DEGs (`4f`)**, skeletal-muscle `Postn` snRNA/scRNA & female mouse comparator | `03_fig3_bone_ta_secretome_interaction/`, `09_ta_fap_and_wat_mechanism/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/`, `15_regulatory_deconvolution_and_fao/` |
| **Fig. 5 (`a–f`) & Fig. S4** | Five hindlimb muscles (Soleus, EDL, TA, Gastrocnemius, Femoral): myosin gradient (`5a`), contractile shifts (`5b`), two-stage dissection + **divergent NicheNet *Postn* targets (`TA` `+3.00/+4.91` vs `Femoral` `−1.53`) (`5c`)**, ECM vs mass (`ρ = −0.90`) + **local *Postn* (`Bone-shaft [direct periosteal contact]` ↓ vs `Non-shaft` ↑, `ρ = −0.95`) (`5d`)**, acylcarnitines (`5e`), ceramides & BCAAs (`5f`) | `04_fig4_five_muscle_comparison/`, `05_fig5_fig6_metabolomics_and_multiorgan/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 6 (`a–f`) & Figs. S8a–b,d–e, S9, S12b, S16b–c** | In-range serum kynurenine & conjugated bile acids, TA myokines, clean vWAT (`n = 8`) DESeq2 & `camera` GR/catabolic enrichment (`m = 8`, FDR = 0.030), iWAT/BAT depots, **vWAT PROGENy JAK-STAT/NF-κB & CollecTRI TF reversal (`6e`)**, **vWAT `CompPC1` composition-independence audit (`6f`; 0/6 shifted)**, periovarian adipose snRNA (`GSE176171`), common `n = 6` organ model | `05_fig5_fig6_metabolomics_and_multiorgan/`, `08_statistical_audit_and_sensitivity/`, `09_ta_fap_and_wat_mechanism/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/`, `15_regulatory_deconvolution_and_fao/` |
| **Fig. 7 (`a–f`) & Figs. S5, S7, S8f, S13, S14** | Spatially anchored periportal liver remodelling (`GSE192741` mouse Visium 9-layer curves `7d`, 20 periportal/pericentral genes `CAMERA q = 0.056/0.344`, 11 unique rats Zone Z-score ANOVA `7e` & cross-contrast check `7f`), confounder sensitivity (clean 3-panel `Fig. S13`), independent rat/mouse benchmarks (`Fig. S14`) | `07_supplementary_liver_wat_n3/`, `08_statistical_audit_and_sensitivity/`, `10_liver_visium_and_hepatokines/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. 8 & Figs. S13b–c, S15** | 118 altered hepatokines (unique-rat `n = 11` model; 6 dual-contrast hits incl. *Hyal1*), bone receptor mapping, 17/20 QC-evaluable liver enzyme–metabolite pairs, tissue–serum concordance (+ 28-analyte common-panel sensitivity), serum/muscle amino acids, muscle PQN sensitivity (`S15a–c`) & exploratory AA–nitrogen hypothesis (`S15d`) | `10_liver_visium_and_hepatokines/`, `12_four_organ_logic_bridge_and_single_cell/`, `13_public_reference_benchmarks/`, `14_jcsm_figures_and_si_assembly/` |
| **Fig. S6** | 92-BAM germline SNP identity verification & within-animal circadian synchrony | `01_preprocessing_and_de/` |
| **Fig. S10** | Natural-ageing and senescence negative control (`GSE132040`, 0/32 sets by `camera`) | `11_natural_aging_negative_control/` |
| **Fig. S17 (`a–g`)** | Direct 48-BAM splice-junction audit (*Postn* PN4/Ex23, *Dlk1* Ex5, *Igf1*, *Enpp2*, *Fndc5*, *Cxcl12*, *Spp1*, *Fgf13*), predicted POSTN/DLK1 pools (`S17f`) & 77-candidate processing classes (`S17g`) | `14_jcsm_figures_and_si_assembly/` |
| **Fig. S18 (`a–e`)** | Complete 4-organ PROGENy (`14×8`) & CollecTRI (`16×8`) heatmaps, Liver HSC-%-adjusted `DESeq2` (`1,298` DEGs), 4-organ DWLS-NNLS deconvolution trajectories (`Liver Periportal %`, `TA Fast II %`, `vWAT Adipocyte %`, `Bone Periosteal %`), and **orthogonal bone muscle carry-over validation (`S18e`; `r = 0.912, ρ = 0.972`)** | `14_jcsm_figures_and_si_assembly/`, `15_regulatory_deconvolution_and_fao/` |
| **Fig. S19 (`a–d`)** | Cross-duration hepatic transcriptional benchmarking (`10 days to 40 weeks`) across 7 public intact-rodent ethanol cohorts: module trajectories (`S19a`), 6-wk OVXE vs 16-wk WDA ECM priming scatter (`S19b`), global OVXE-DEG concordance (`S19c`) and complete 9-cohort × 31-gene hepatic matrix (`S19d`) | `14_jcsm_figures_and_si_assembly/`, `16_cross_duration_liver_benchmarking/` |

---

## Repository Structure (`01_` → `16_`)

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
- `01_wat_massloss_camera_and_gene_audit.R`, `02_plot_wat_massloss_f4p.py` — Two-stage `OVXC/SC` vs `OVXE/OVXC` vWAT lipogenesis (`Scd/Scd2↓`) and glucocorticoid/catabolic `camera` module test (`m = 8`, `FDR = 0.030`).

### `10_liver_visium_and_hepatokines/` — Spatially Anchored Liver Zonation & Hepatokines (**Figs. 7a–f, 8a–d, S5**)
- `01_pillar1_liver_bone_secretome_reaudit.py`, `02_pillar2_3_liver_zonation_and_triad_relay.py`, `03_pillar4_5_6_metabolome_and_phenotype_audit.py`, `09_generate_fig3_spatial_zonation_f4p.py`, `10_spatial_visium_zonation_validation_and_fig7.py` — Mouse 10x Visium (`GSE192741`, 7,187 spots) 9-layer CV→PV zonation scoring, 11-rat additive two-way ANOVA, unique-rat hepatokine screen (`118` DEGs), bone receptor mapping, QC-filtered enzyme–metabolite coupling (`17/20`), and 9-rat bone–liver module screens.

### `11_natural_aging_negative_control/` — Rodent Natural-Ageing Benchmark (**Fig. S10**)
- `01_download_aging_benchmarks.py`, `02_run_accelerated_aging_audit.R`, `03_plot_aging_audit_figure.py` — Transcriptome-wide correlation and `limma-voom/camera` testing against `GSE132040` across 32 ageing/senescence gene sets in all four organs (`0/32` at FDR < 0.05).

### `12_four_organ_logic_bridge_and_single_cell/` — Four-Organ Sensitivity, Muscle `Postn` snRNA/scRNA & External Rodent Cell Atlases (**Figs. S11–S13**)
- `01_pillar1_four_organ_factorial_and_systemic_confounder_audit.R`, `02_pillar2_portal_vwat_and_ta_to_liver_bridges.py`, `03_pillar3_visium_spatial_receptors_hepatokines_sulfur.py`, `04_pillar4_wholebody_biochemical_flux_circuits.py`, `05_pillar5_osteoclast_clastokine_4organ_specificity_pancreas.py` — Circadian/glucocorticoid confounder adjustment across TA/vWAT/bone–liver pairs (`TA Pla2g2c–GH–STAT5`, 18-pair GR sensitivity), 10,002-orthologue Visium gradients, sulfur/nitrogen circuits, and 4-organ secretome specificity (`11/33` highest in bone).
- `run_postn_atlas.py`, `plot_postn_atlas.py`, `build_kjh_postn_figures.py` — Reanalysis of rat muscle snRNA (`GSM4331861`), mouse TA snRNA (`GSM4522964`), and mouse TA cardiotoxin injury scRNA (`GSE214892`) plus 10-rat bone/TA *Postn* multiple regression (**Fig. S11**).
- `ext_atlas_common.py`, `ext_atlas_download_inputs.py`, `ext_atlas_range_download.py`, `ext_muscle_adipose_atlas.py`, `ext_muscle_adipose_figures.py` — Author-labelled uninjured mouse TA (`GSE143437`, 7,028 cells) and chow-fed female mouse periovarian adipose nuclei (`GSE176171`, 7,391 adipocytes) (**Fig. S12**).
- `run_logic_audit.py` — Post-hoc verification of `Pappa2–Insr`/`Mmp2–Grb10` residual degrees of freedom (`df = 5` and `df = 4`), common-panel tissue–serum metabolite concordance, and matched-rat liver–vWAT DNL contrasts.

### `13_public_reference_benchmarks/` — Cross-Cohort Physiological & Rodent Benchmarks (**Figs. S14–S16**)
- `analyze_public_benchmarks.py`, `public_panels.py`, `assemble_support.py` — Independent descriptive validation using healthy Wistar rat liver Visium sections A1/B1, pre-hepatectomy rat ethanol liver arrays (`GSE33785`, 12/group), and chronic ethanol female mouse multi-omics (`Willis et al. 2026` Data S1; liver nitrogen genes, plantarflexor/liver amino acids, and *Postn* RNA vs POSTN protein).

### `14_jcsm_figures_and_si_assembly/` — Final JCSM 174 mm Publication Figures, Cross-Organ Isoform Audit & Programmatic QA
- `analyze_multiorgan_postn_dlk1_isoforms_2026_12_29.py` — Cross-organ *Postn* PN4 (`ΔEx17/ΔEx21`), *Dlk1* cleavable Ex5 (`DLK1-A`), single-molecule paired-end phasing (`0/24` Bone & `0/66` vWAT vs `6/9` TA PN1), secretable `PN4-TPM`, osteolytic protease-niche (`Ctsk+Mmp13+Mmp9+Phex`), between- vs within-organ splicing-factor audit powering **Main Fig. 2e–f**, and five-muscle `NucDESeq2` bone-proximity *Postn* & TA-vs-femoral target responsiveness audit.
- `build_main_figures_2026_12_29.py` — Final 2026-12-29 upgraded Main Figures `1–8` builder (174 mm, 600-dpi LZW TIFF ZIP + review preview PDF; redesigned secretion-first + cross-organ isoform `Fig. 2a–f`, promoted `4e–f` & `6e–f`, zero-overlap `Fig. 5`, restored Zone 1/3 `Fig. 7a–f`, and `Fig. 8` 118 hepatokines with *Hyal1* and zero off-clip vector leaks).
- `build_consolidated_si_S18_S19_2026_12_29.py` — Builds consolidated Supporting Figures `S18` (4-organ PROGENy/CollecTRI heatmaps + Liver HSC-%-adjusted DEGs + 4-organ deconvolution + orthogonal bone carry-over validation `S18e`) and `S19` (cross-duration hepatic trajectories + 16-wk WDA ECM priming + 7-cohort OVXE-DEG concordance + complete 9-cohort × 31-gene matrix).
- `build_figS13_3panel_2026_12_29.py` — Clean 3-panel `Figure S13` (`a` matched-rat association screens, `b` portal–central spatial gradients, `c` liver metabolic transcripts).
- `qa_audit_2026_12_29.py` — Programmatic JCSM compliance & leak audit (verifying dynamic word/ref limits, sequential `[1]–[40]` citations, 600-dpi/174 mm TIFF dimensions, 20-page streamlined `S1–S19` SI PDF, and zero forbidden/ghost text strings across PDFs and DOCX).
- Earlier base figure redraw and layout utilities (`01_generate_main_figs_1_to_4.py` through `build_revised_si.py`).

### `15_regulatory_deconvolution_and_fao/` — Four-Organ PROGENy/CollecTRI, Bulk Deconvolution & Mitonuclear/FAO Audit (**Main Figs. 2e–f, 4e–f, 6e–f & Fig. S18**)
- `run_collectri_progeny_2026_12_29.py`, `build_figS20_progeny_collectri_2026_12_29.py` — Unbiased PROGENy pathway activity (MLM, 14 mouse pathways, top-500 primary vs top-100 sensitivity) and OmniPath CollecTRI transcription-factor regulon inference (ULM, 502–524 TFs/organ) from primary DESeq2 Wald statistics.
- `run_analysis3_mitonuclear_2026_12_29.R` — Replicated 4-organ mitonuclear/OXPHOS negative control (`0/88` CAMERA sets, 48-BAM `chrM` read fractions) and replicated fatty-acid β-oxidation gene audit (*Ppara, Cpt1b, Echs1, Acox1, Bnip3, Crat, Cpt2, Pdk4, Hadhb*; promoted to **Fig. 4f**).
- `run_analysis4_deconvolution_2026_12_29.py`, `run_analysis4_comp_adjusted_de_2026_12_29.R`, `run_analysis4_targeted_fap_hsc_2026_12_29.R`, `build_figs_3_4_and_notebook_2026_12_29.py` — Four-organ inverse-variance weighted NNLS deconvolution (`DWLS/MuSiC`-style, verified against relative-NNLS at `ρ = 0.958–0.993`) using matched sc/snRNA atlases (`GSE343407+GSM4331861`, `GSM4331861/GSM4522964`, `GSE176171`, `GSE192740`) and composition-adjusted `DESeq2` sensitivity.

### `16_cross_duration_liver_benchmarking/` — Cross-Duration Hepatic Trajectory Across 7 Public Cohorts (**Fig. S19**)
- `run_cross_duration_liver_de.R` — Official R 4.3.2 `DESeq2 1.42.0` / `limma 3.58.1` differential expression across six public rodent ethanol liver cohorts spanning 10 days to 16 weeks (`GSE346368`, `GSE280478`, `GSE221713`, `GSE33785`, `GSE239714`, `GSE269058`).
- `analyze_cross_duration_liver.py`, `build_figS22_liver_timecourse_2026_12_29.py` — Integrates all six GEO cohorts with `Willis et al. 2026` (34–40 weeks, `PRJNA1274880`) and our 6-week `Liver n = 11` cohort (`OVXE/SC` and `SE/SC`), computing concordance, 8 module trajectories, and gene-level progression.

---

## Software Requirements

- **Python ≥ 3.11**: `pip install -r requirements.txt`
- **R 4.3.2**: `DESeq2` (`1.42.0`), `edgeR` (`4.0.16`), `limma` (`3.58.1`), `Rsamtools` (`2.18.0`), `GenomicAlignments` (`1.38.2`), `readxl`, `dplyr`, `readr`, `tibble`
- **Alignment tools** (optional, for raw FASTQ processing in `01_preprocessing_and_de/*.sh`): `hisat2`, `samtools`, `subread` (`featureCounts`)

## Data Availability & Path Configuration

Because private animal RNA-seq, metabolomics matrices, and unpublished manuscript text are excluded from version control, scripts reference local workspace root constants (`BASE` / `ROOT` / `OUT`) at the top of each script. Update the root path variables to your local data directory and run the folders sequentially (`01_` → `16_`). All external public datasets are fetched directly from GEO or the cited primary archives (`GSE280407`, `GSE343407`, `GSE341138`, `GSE137869`, `GSE128423`, `GSE325591`, `GSE192740`, `GSE192741`, `GSE132040`, `GSE150065`, `GSE214892`, `GSE143437`, `GSE176171`, `GSE33785`, `GSE346368`, `GSE280478`, `GSE221713`, `GSE239714`, `GSE269058`, UCSC rat liver Visium browser, and `Willis et al. 2026` Data S1 / `PRJNA1274880`).
