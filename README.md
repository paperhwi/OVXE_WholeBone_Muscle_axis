# OVXE_WholeBone_Muscle_axis

Analysis and publication figure-generation codebase for the manuscript investigating the cumulative two-hit effect of ovariectomy (**OVX**) and chronic ethanol intake (**EtOH**; **OVXE**) on the **whole-bone secretome**, **osteoclast epigenetic priming**, **five distinct skeletal muscles** (Soleus, TA, Gastrocnemius, EDL, Femoral), **paired skeletal-muscle/serum metabolomics**, and **adipose-centric multi-organ systemic reprogramming**.

> **Code-only repository:** Raw sequencing reads, gene expression matrices, targeted metabolomics sheets, and derived data tables are **not** included in this repository. All scripts contained here correspond strictly to the computational analyses and publication figures presented in **Figures 2–6** (with **Figure 1** reserved for experimental micro-CT, histology, body-weight, and accelerated-aging tissue data).

---

## Repository Structure (Mapped to Manuscript Figures)

### `01_preprocessing_and_de/` — Upstream Quantification & Differential Expression (Feeds Figs. 2–6)
- `prepare_inputs.py` — Validates and structures the primary Macrogen *n* = 3 multi-tissue read-count matrices (Whole Bone, TA muscle, Liver, visceral eWAT) and sample metadata.
- `run_unified_de.R` — Unified DESeq2 differential expression (`SE/SC`, `OVXC/SC`, `OVXE/SC`, `OVXE/OVXC`, `OVXE/SE`, and interaction contrasts) and median-of-ratios / TMM normalization.
- `01_run_validated_reanalysis.py` — Curates the **Canonical-33** whole-bone secretome (`20 Up / 13 Down`, FDR *q* < 0.05) and bone-to-peripheral ligand–receptor interactome foundation (**Fig. 2a**, **Fig. 3**).
- `01_setup_align_tools_and_rn6_ref.sh`, `01b_prepare_rn6_gtf_and_anno.py`, `02_align_and_quantify_40tissues.sh` — HISAT2 alignment and `featureCounts` stranded quantification pipeline against `rn6` (NCBI RefSeq 106) for the paired 5-muscle and multi-organ cohort (**Figs. 4–6**).
- `04_build_expression_matrices_and_qc.py` — Builds nuclear-gene expression matrices (raw counts, CPM, per-tissue DESeq2 normalization) across 5 hindlimb muscles, iWAT, BAT, and Liver.

### `02_fig2_bone_secretome_and_osteoclast/` — Whole-Bone Secretome Origin & Ex Vivo Osteoclast Priming (**Fig. 2**)
- `sc_bone_utils.py`, `01_download_bone_scrna_refs.py`, `02b_build_rat_mouse_orthologs.py`, `03a_cluster_and_discover_markers.py`, `03b_quantify_wholebone_deg_origins.py`, `04_build_consensus_lineage_tables.py` — Integrates 5 published whole-bone sc/snRNA-seq atlases (57,994 cells) to resolve the cellular origin of Canonical-33 ligands (Periosteal fibro-osteoprogenitors/osteoblasts ↑ vs growth-plate chondrocytes/vascular/osteocytes ↓; Fisher *p* = 2.0 × 10⁻⁷; **Fig. 2b**).
- `01_analyze_rat_bm_osteo_ovxe.py` — Ex vivo 21-day M-CSF + RANKL cultured osteoclast bulk RNA-seq audit, osteoclast scRNA purity verification (*p* < 10⁻¹⁸), and OVXE two-hit transcriptional surge (3.3× vs OVXC/SC; **Fig. 2c**).
- `01_build_rat_oc_pseudobulks_and_compare.py` — Cross-study comparison against in vivo OVX 4-week mature osteoclast pseudobulk (`GSE343407`) demonstrating 7-module epigenetic lock-in in OVXE (M1–M5 ρ = +0.55, *p* = 2.6 × 10⁻⁵) versus washout in OVXC (ρ = −0.01) and divergent MHC-II collapse (**Fig. 2d–e**).

### `03_fig3_bone_ta_secretome_interaction/` — Bone-to-TA Muscle Secretome Signaling & Same-Rat Coupling (**Fig. 3**)
- `run_coupling.py` — Same-rat partial correlation engine (autocrine TA-ligand-controlled, circadian-clock-adjusted, within-group residual, and leave-one-out stability; *n* = 10 paired rats; **Fig. 3e–f**).
- `01_reaudit_ta_bone_secretome.py` — Bone-vs-TA TPM origin ratio (`22/33 ≥ 1.5×` bone-dominant), sign-aware NicheNet weighted-Z and signed Mann–Whitney U regulon inference (`17/63` FDR *q* < 0.05), TA receptor/intracellular cascade shifts, and multi-tier same-rat coupling (**Fig. 3a–b, d–f**).
- `03_add_origin_and_go_figures.py` — Functional GO enrichment of the 84 ligand–receptor-responsive TA DEGs (TGF-β/BMP, myoblast differentiation, insulin response, autophagosome assembly; **Fig. 3c**).
- `04_add_sign_of_action_panel.py` — Push–Pull sign-of-action convergence analysis integrating active inhibitory bone ligands (*Dlk1*, *Gdf10*) and collapsed anabolic signaling (*Igfbp2*/*Pappa2*/IGF-1 → *Insr*–PI3K–AKT; **Fig. 3g**).

### `04_fig4_five_muscle_comparison/` — Five-Muscle Comparative Susceptibility (**Fig. 4**)
- `01_five_muscle_baseline_and_secretome_reproduction.py` — Empirical myosin heavy-chain isoform share (`Myh7`, `Myh2`, `Myh1`, `Myh4`) and cross-cohort TA DEG reproduction across Soleus, TA, Gastrocnemius, EDL, and Femoral muscles (**Fig. 4a**).
- `02_comprehensive_five_muscle_axis_and_trait_analysis.py` & `03_clean_nucDESeq2_five_muscle_deep_audit.py` — Zero-batch nuclear-DESeq2 (`OVXE/OVXC`) and `OVXE/SC` trait-gating analyses quantifying Red vs. White reception (ρ = −0.80), direct cortical bone-shaft proximity & local *Postn*/periosteal ECM negative feedback, muscle mass SA/V decay (ρ = −0.90), and Trait–Outcome Spearman coupling (**Fig. 4b–d, f**).
- `04_divergent_programs_and_myokines.py` — Opposite contractile polarity between glycolytic-switching TA/Gastroc and oxidative-protected Red Soleus (*Ppargc1a*↑, *Scd*↑, *Arrdc2*↓; **Fig. 4e**).

### `05_fig5_fig6_metabolomics_and_multiorgan/` — Paired Metabolomics & Multi-Organ Reprogramming (**Figs. 5 & 6**)
- `01_metabolomics_qc_and_five_muscle_multiomics.py` — Targeted metabolomics across all 5 muscles and blood serum: acylcarnitine β-oxidation bottleneck (`Long-AC/C2` ↑ in white/mixed muscles and +5.5 log₂FC in serum vs. cleared in Red Soleus), bone-shaft ceramide lipotoxicity (`Cer(d18:1/18:0)`, proximity ρ = +0.95) & intramuscular BCAA burn (ρ = −0.95), and same-rat RNA-enzyme ↔ metabolite coupling (**Fig. 5a–d**).
- `02_multiorgan_and_3cohort_meta_analysis.py` — Adipose depot divergence (visceral eWAT vs. fibrotic iWAT vs. BAT whitening: *Scd* −8.4, *Fasn* −4.9), multi-organ metabolome remodeling, 21-class organ-to-serum metabolome mirror (`iWAT` #1 mirror, ρ = +0.68), and 3-cohort 8-compartment pan-organ meta-genes highlighting `Slc22a5` (OCTN2) suppression across 7/8 compartments (**Fig. 6a–d**).

### `06_figure_generation/` — Publication Styling, Standalone Panels & Editable PowerPoint Workbench
- `figures4papers_style.py` — Publication styling module (Arial sans-serif typography, despined high-contrast axes, semantic color palette, editable vector font settings).
- `render_all_standalone_panels.py` — Generates all 26 standalone large-font 300-DPI panel PNGs for **Figs. 2–6** without baked-in panel letters.
- `generate_revised_6_figures.py` & `generate_nm_figures_4_and_6.py` — Renders multi-panel composite publication figures (including reserved ELISA confirmation slots in **Fig. 2f** and **Fig. 6e**).
- `build_editable_nm_figures_pptx.py` — Assembles the 6-slide editable PowerPoint workbench (`13.333 × 9.0 in`) with aspect-ratio-preserved standalone panel PNGs, native editable panel letters (`a–g`), **Fig. 1** tissue placeholders, **Fig. 2f / 6e** serum ELISA confirmation cards, and a native vector **Fig. 6f** Integrated Systems Model.

### `07_supplementary_liver_wat_n3/` — Supplementary Liver & Visceral WAT (*n* = 3) Analyses (Not in Main Figs. 1–6)
- **DE Diagnostics & Interaction Verification**: `liver_wat_postfit_diagnostics.R`, `liver_wat_postfit_qc.py`, `liver_wat_verify_interaction_contrast.R`, `liver_wat_audit_interactions.py` — Post-fit dispersion/residual diagnostics and two-hit OVX × EtOH interaction audits for the Macrogen *n* = 3 Liver and visceral WAT cohorts.
- **Liver Pathway Enrichment & Gene-Set Scoring**: `liver_01_download_reactome_gmt.py`, `liver_02_run_go_kegg_reactome_ora_gsea.R`, `liver_03_prepare_gene_set_scores.py`, `liver_04_annotate_gene_set_ttests.py` — Comprehensive GO, KEGG, and Reactome ORA/GSEA enrichment and SenMayo/aging/inflammatory gene-set scoring across all Liver *n* = 3 contrasts.
- **Visceral WAT (*n* = 3) Covariate Modeling**: `wat_01_revised_models_and_marrow_pc1.R` — Clean visceral WAT DESeq2 models and marrow-PC1 covariate sensitivity regressions.
- **Bone → Liver / WAT Downstream Secretome & Peripheral Interactome**: `liver_wat_01_bm_peripheral_interactome.py`, `liver_wat_02_plot_peripheral_interactome.py`, `liver_wat_03_network_robustness.py`, `liver_wat_04_summarize_network.py`, `liver_05_downstream_extract_ovx_average.R`, `liver_06_downstream_secretome_heatmaps.py`, `liver_07_igf_axis_heatmaps.py`, `liver_08_translation_energy_gsea_heatmap.py` — Whole-bone-to-liver/WAT ligand–receptor interactome, network robustness auditing, IGF-axis NES heatmaps, and translation/energy GSEA profiles.

---

## Software Requirements

- **Python ≥ 3.10**: Install packages via `pip install -r requirements.txt`
- **R ≥ 4.2** (for `01_preprocessing_and_de/run_unified_de.R`): `DESeq2`, `edgeR`, `limma`, `dplyr`, `readr`
- **Alignment tools** (optional, for raw FASTQ processing in `01_preprocessing_and_de/*.sh`): `hisat2`, `samtools`, `subread` (`featureCounts`)

## Data Availability & Usage Note

Because raw animal RNA-seq and metabolomics files are excluded from version control, each script expects local workspace input paths (`BASE` / `OUT` path constants at the top of each script) pointing to the private raw data and generated intermediate table directories. Adjust the root path variables to your local data directory before re-running the pipeline in numerical folder order (`01_` → `06_`).
