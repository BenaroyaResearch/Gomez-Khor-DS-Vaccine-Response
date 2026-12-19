# Gomez-Khor DS Vaccine Response

Analysis code for the manuscript **"Antigen-specific lymphocyte profiling links immune aging and impaired class switching to Down syndrome vaccine response."**

*Citation: to be added on publication.*

## About the study

People with Down syndrome (DS) and typical controls (Ctrl) were sampled before SARS-CoV-2 mRNA vaccination (T1), about 2 weeks after the vaccine series (T2) and about 6 months after it (T3). This repository contains the code for the following analyses:

| Workflow | What it does | Figures |
| --- | --- | --- |
| Serum antibody response | Anti-spike IgG, IgM and IgA titres across timepoints and cohorts | 1, S1 |
| Mass cytometry (CyTOF) and IMPACD | Gating and IMPACD subset definition of baseline immune architecture | Upstream of 1, 2, S2–S4 |
| Immune aging | Control-trained immune-age models (BRI-2025 and the BRI-2022 reference), related to vaccine response | 1, S2, S3 |
| Vaccine-response models | Control-trained models of 6-month anti-spike IgG: a literature-derived signature (VAX) and IMPACD-derived subsets (BRI-TITER-2025) | 2, S4 |
| Antigen-specific flow cytometry | Spike-specific memory CD4 T cells (activation-induced marker assay) and spike-specific B cells: frequencies, phenotype, LDA and T/B co-regulation networks | 3, 4, S1, S5, S6 |
| B-cell mechanisms | Single-cell RNA-seq and BCR-seq of spike-specific B cells (isotype use, sterile transcripts, somatic hypermutation, differential expression) | 5, S7 |

### How to read this repository

Every figure panel is listed in the [figure-to-code mapping](#figure-to-code-mapping). Each entry in the scripts column carries a role:

| Role | Meaning |
| --- | --- |
| **Generates** | The script computes the analysis and draws the panel. |
| **Redraws** | The script draws the panel from previously computed results that are included in this repository as inputs, such as an exported differential-expression table. The computation that produced those results is not part of this repository. |
| **Upstream only** | The repository contains the processing that produces the values shown, but not the panel-specific plotting or statistics. |
| **Not included** | The panel is a schematic, or its analysis was performed in prism/flowjo. Data can be accessed for this (and all figures with data) in the manuscript figure data tables. |


## Repository structure

```text
.
├── analysis/
│   ├── 00_cytometry_processing/            IMPACD gating (CyTOF, flow T and B cells), B-cell object
│   │   │                                   assembly, Level 1 subset statistics and modifier analysis
│   │   ├── R/                              Shared functions (assay helpers, common.R, project_settings.R)
│   │   ├── tables/, flow_annotation/       Support inputs: titres, timepoints, sample annotation,
│   │   │                                   gate lists and reference gating counts
│   │   └── docs/                           Original project documentation
│   ├── 01_cohort_and_antibody_response/    Cohort description and serum antibody analyses
│   ├── 02_immune_age/                      Immune age and its relationship to vaccine response
│   │   ├── BRI_2025/                       IMPACD-derived BRI-2025 immune-age model
│   │   └── BRI_2022_reference/             BRI-2022 reference immune-age model
│   ├── 03_vaccine_response_clocks/         Models of 6-month anti-spike IgG
│   │   ├── VAX/                            Literature-derived signature model
│   │   ├── BRI_TITER_2025/                 IMPACD-derived model
│   │   └── validation/                     Leave-one-out checks of the titre models
│   ├── 04_antigen_specific_flow/           Spike-specific T and B cells: frequencies, heatmaps, LDA, network
│   └── 05_b_cell_mechanisms/
│       └── scRNAseqAnalysisCode/           Single-cell pipeline, panel scripts and processed inputs
├── archive/                                Superseded script versions and archival policy
├── outputs/                                Figure files written by the scripts (created locally; not tracked)
└── IMPACD_LEVEL1_MODIFIER_ANALYSIS.md      Description of the Level 1 statistics and modifier analysis
```

Each directory has a README with its panels, entry points, inputs and execution order:

- [00_cytometry_processing](analysis/00_cytometry_processing/README.md)
- [01_cohort_and_antibody_response](analysis/01_cohort_and_antibody_response/README.md)
- [02_immune_age](analysis/02_immune_age/README.md)
- [03_vaccine_response_clocks](analysis/03_vaccine_response_clocks/README.md)
- [04_antigen_specific_flow](analysis/04_antigen_specific_flow/README.md)
- [05_b_cell_mechanisms](analysis/05_b_cell_mechanisms/README.md)
- [scRNAseqAnalysisCode](analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/README.md)

### Script naming conventions

| Pattern | Meaning |
| --- | --- |
| `gating_*.Rmd` | IMPACD gate reconstruction and count/matrix generation for one assay. The `PBplus_`, `SM_`, `NSM_`, `Tn_` and `DN_` notebooks gate B-cell subpopulations. |
| `Build_*.Rmd` | Assembly of analysis objects from gated counts |
| `analysis_*.Rmd` | IMPACD Level 1 subset statistics and modifier analysis |
| `FeatureSelectionPipeline`, `ImmuneAgeModeling` | Age-associated subset screening and immune-age modelling |
| `titre`, `TitreClock`, `vaxResponseModeling` | Antibody-titre subset screening and vaccine-response models |
| `P635_*` | Single-cell pipeline steps (P635 is the sequencing project ID) |
| `Fig5*`, `SupplFig7*` | Single-cell panel scripts, named for the panel they draw (`SupplFig7H_*` draws Supplementary Figure S7H) |
| `RG_YYYY_MM`, `_06Feb2026`, `FLOW_3`, `flow_4` | Version labels; they are not figure numbers |
| `TC` / `Ctrl` | Typical controls: `TC` in code, "Ctrl" in figures |
| `T1`, `T2`, `T3` | Before vaccination, about 2 weeks after the series, about 6 months after the series |
| `global` / `antigen_specific` | All cells of a lineage versus spike-enriched (or, for T cells, M/N-stimulated) populations |

## Figure-to-code mapping

Main-figure headings are the figure titles; supplementary-figure headings are short descriptions. Panel letters follow the final figure files. Notebook entries name the relevant chunk or section; run those, with their prerequisites, rather than rendering whole notebooks (see [Running the analyses](#running-the-analyses)).

### Figure 1. Advanced immune aging explains aging-related defects in vaccine response of people with DS

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| 1A | Study design: cohorts, timepoints, assays | **Not included** | — | Schematic |
| 1B | Serum anti-spike IgG (clinical assay), T1–T3, DS vs Ctrl | **Not included** | Titre data are loaded and modelled in [`analysis_vax_response_high_level.Rmd`][hl] and [`analysis_vax_response_RG_2025_06.Rmd`][aVax] (with [`abTiter_analysis_RG_2025_06.R`][abT]) | |
| 1C | Serum anti-spike IgM (ELISA) | **Not included** | As 1B | |
| 1D | Serum anti-spike IgA (ELISA) | **Not included** | As 1B | |
| 1E | T3 IgG vs chronological age: control-trained regression, DS projection, residuals | **Generates** [`CHRONO_AGE_PredictedAge_v_T3_linearRegression.R`][chrono] | T3 titres; sample design from the cytometry objects | |
| 1F | T3 IgG vs BRI-2025 immune age | **Generates** [`PredictedAge_v_T3_linearRegression.R`][pav] | [`FeatureSelectionPipeline.R`][fsp] → [`ImmuneAgeModeling.R`][iam]; CyTOF subsets from [`gating_CyTOF_RG_2025_10.Rmd`][gCy] and [`analysis_CyTOF_RG_2025_05.Rmd`][aCy] | |
| 1G | Contribution of each of the 26 BRI-2025 subsets to advanced immune aging (volcano) | **Generates** [`ImmuneAgeModeling.R`][iam], section "Mini-clock volcano (UNFILTERED)": per-subset `Age ~ z + sex` fitted in Ctrl, `DiffAge_j`, DS vs Ctrl with BH adjustment | [`FeatureSelectionPipeline.R`][fsp] | |

### Figure 2. Unbiased identification of novel candidate biomarkers of vaccine response

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| 2A | VAX model: PCA of literature-derived baseline subsets trained on T3 IgG in Ctrl; DS projected; residuals | **Generates** [`supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R`][vaxc] | Titre-policy tables (`PI_policy_titre_spearman_TC_only.csv`) from [`Supervised_Signatures_T2T3_titreClocksandCorrelations.Rmd`][sup], chunk `09_loop_all_sets_and_timepoints`; supervised-signature CyTOF feature matrix (from the [00_cytometry_processing](analysis/00_cytometry_processing/README.md) CyTOF workflow); T3 titres | |
| 2B | Terminal-node markers of baseline subsets that correlate with T3 IgG (radial plots) | **Generates** [`T3_titre_TitreClock_SubsetAnalysis.R`][t3sa] | [`T3_titre_featureSelectionPipeline.R`][t3fs] (titre-association screen in Ctrl); CyTOF subsets from IMPACD | |
| 2C | BRI-TITER-2025 model: PCA of IMPACD titre-associated subsets trained in Ctrl; DS projected; residuals | **Generates** [`Cytof_T3_TitreClock_BRI2025_06Feb2026.R`][t3clk] | [`T3_titre_featureSelectionPipeline.R`][t3fs] | |

### Figure 3. The spike-specific CD4+ T cell response to vaccination is dysregulated in people with DS

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| 3A | Sample-sparing pipeline for spike-specific B and CD4 T cells | **Not included** | Gating: [`gating_flow_T_cells_RG_2025_09.Rmd`][gT], [`gating_flow_B_cells_RG_2025_08.Rmd`][gB] | Schematic with gating illustrations |
| 3B | Spike-specific memory CD4 T-cell frequency (DMSO-subtracted), T1–T3 | **Generates** [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunks `normalize the counts` and `plot normalized data` | T-cell gating [`gating_flow_T_cells_RG_2025_09.Rmd`][gT] | |
| 3C | Phenotype heatmap: spike-specific vs total memory CD4 T cells, DS vs Ctrl, T1–T3 | **Generates** statistics: [`analysis_FLOW_3_RG_2025_05.Rmd`][aT] with [`flow_4_analysis_RG_2025_09.R`][fT] and [`common.R`][common]; heatmap: [`custom_script_RG_2025_06.R`][hm] | [`gating_flow_T_cells_RG_2025_09.Rmd`][gT] | The heatmap script reads the Level 1 statistics workbooks and displays spike-specific HLA-DR+ as no change at T1 and T3; see the [04 README][r04]. |
| 3D | LDA of memory CD4 phenotypes, with cross-validated AUC | **Generates** [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunks `LDA Ag-specific T cells` and `LDA Global T cells` | Subset frequencies from [`analysis_FLOW_3_RG_2025_05.Rmd`][aT] | |
| 3E | In vitro effects of IL-6, IFNγ and trisomy 21 on four spike-specific CD4 features | **Not included** | — | |

### Figure 4. The spike-specific B cell response to vaccination is dysregulated in people with DS

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| 4A | Spike-specific B-cell frequency, T1–T3 | **Generates** [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunk `calc & plot RBD freq` | [`gating_flow_B_cells_RG_2025_08.Rmd`][gB] and the B-cell subpopulation gating notebooks → [`Build_full_Flow_Bcell_objects_2025_09.Rmd`][bB] | |
| 4B | Phenotype heatmap: spike-specific vs total B cells, DS vs Ctrl, T1–T3 | **Generates** statistics: [`analysis_FLOW_Bcell_RG_2025_05.Rmd`][aB] with [`flow_Bcell_analysis_RG_2025_11.R`][fB] and [`common.R`][common]; heatmap: [`custom_script_RG_2025_06.R`][hm] | [`Build_full_Flow_Bcell_objects_2025_09.Rmd`][bB] | |
| 4C | LDA of B-cell phenotypes | **Generates** [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunks `Global B cell LDA analysis` and `antigen specific B cell LDA analysis` | Subset frequencies from [`analysis_FLOW_Bcell_RG_2025_05.Rmd`][aB] | Two chunks share the first label; see the [04 README][r04]. |
| 4D | Network of co-regulated spike-specific B and CD4 T-cell subsets (T2 → T3) in Ctrl | **Generates** [`NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd`][net] | Memory CD4 and B-cell objects from the IMPACD flow workflows | |

### Figure 5. Spike-specific B cells from people with DS show impaired class switch recombination and intact somatic hypermutation

Single-cell panels: spike-specific B cells from 8 participants per cohort.

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| 5A | IgH isotype frequencies (BCR-seq) | **Generates** [`Fig5A_isotype_frequencies.R`][f5a] | [Step 1][s1] → [step 2][s2] | |
| 5B | Sterile IgM and IgG transcripts in IgM+ cells | **Redraws** [`Fig5B_sterile_transcripts.R`][f5b] | Included per-cell sciCSR annotations (`inputs/sterile_transcript_annot_all_donors_Jan2026.csv`) | |
| 5C | In vitro class switching (% IgG+ after culture) | **Not included** | — | |
| 5D | Somatic hypermutation per cell at each Ig locus, IgG+ and IgM+ cells | **Generates** [`Fig5D_somatic_hypermutation.R`][f5d] | Included IMGT/HighV-QUEST outputs (`inputs/imgt_vquest/`); [step 1][s1] | |
| 5E | FLAIRR-seq somatic hypermutation in total B cells | **Not included** | — | |
| 5F | Avidity of anti-spike IgG at T3 | **Not included** | — | |

### Supplementary Figure S1. Cohort and antibody details

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S1A | Age distribution per cohort | **Not included** | — | |
| S1B | Samples collected per timepoint | **Not included** | — | |
| S1C | Demographics and clinical metadata | **Generates** (partial) [`Age_and_sex_distribution.R`][agesex]: sex by cohort (Fisher's test) | Sample design from the cytometry objects | |
| S1D | M/N-specific memory CD4 T-cell frequency before vaccination | **Upstream only** | [`gating_flow_T_cells_RG_2025_09.Rmd`][gT], [`flow_4_analysis_RG_2025_09.R`][fT] | |
| S1E | Serum anti-spike IgM (ELISA) | **Not included** | As 1B | |
| S1F | Serum anti-spike IgA (ELISA) | **Not included** | As 1B | |
| S1G | Serum anti-spike IgG (clinical assay) | **Not included** | As 1B | |
| S1H | Serum anti-spike IgG (ELISA) | **Not included** | As 1B | |

### Supplementary Figure S2. BRI-2025 immune-age model

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S2A | CyTOF gating hierarchy | **Upstream only** | [`gating_CyTOF_RG_2025_10.Rmd`][gCy], [`cytof_gating_RG_2025_10.R`][cyG] | Gating illustration |
| S2B | IMPACD schematic; marker use among age-correlated subsets (radar plots) | **Generates** [`Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd`][p2], section "CyTOF Age-correlated subsets: Radial (radar-style) distributions" | [`FeatureSelectionPipeline.R`][fsp] | The schematic is not computational. |
| S2C | BRI-2025 PC1 loadings; representative subsets vs age | **Generates** [`ImmuneAgeModeling.R`][iam] (loadings) | [`FeatureSelectionPipeline.R`][fsp] | |
| S2D | BRI-2025 model trained in Ctrl, DS projected, immune age minus age | **Generates** [`ImmuneAgeModeling.R`][iam], section `STEP 3` | [`FeatureSelectionPipeline.R`][fsp] | |
| S2E | Fixed-model dropout: effect of removing each subset on advanced immune aging | **Generates** [`ImmuneAge_LOO_CorrelationMatrices.Rmd`][loo], chunk `immuneAge_fixedModel_dropout_LOO` | [`ImmuneAgeModeling.R`][iam] outputs | The fitted model is kept fixed; this is not a refit. |
| S2F | Clustering of subsets by two measures of contribution | **Generates** [`ImmuneAge_LOO_CorrelationMatrices.Rmd`][loo], chunk `corr_heatmap_with_3top_tracks_BINS7_delta_FIXED` | [`ImmuneAgeModeling.R`][iam] outputs; S2E | |

### Supplementary Figure S3. BRI-2022 reference immune-age model

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S3A | Re-clustering of previously published age-correlated subsets | **Not included** | — | |
| S3B | BRI-2022 model in the published 2022 data | **Generates** [`ImmuneAgeModel_2022.R`][iam22] | Published 2022 data | |
| S3C | Age correlation and PC1 loadings of the BRI-2022 subsets in the current Ctrl cohort | **Generates** [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22] | Supervised-signature CyTOF feature matrix | |
| S3D | BRI-2022 model trained in Ctrl, DS projected, immune age minus age | **Generates** [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22] | As S3C | |
| S3E | T3 IgG vs BRI-2022 immune age, with residuals | **Generates** [`Y_AXIS_CHANGE_T2_T3_titre_v_BRI_2022_ImmuneAge.R`][t23] | [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22] | |
| S3F | BRI-2025 vs BRI-2022 immune age | **Generates** [`6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd`][c6], from the chunk "Compare ImmuneAge predictions: Unfiltered_6_cluster_STM vs 2025 model" | [`ImmuneAgeModeling.R`][iam] and [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22] predictions | |

### Supplementary Figure S4. Vaccine-response model details

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S4A | VAX model loadings | **Generates** [`supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R`][vaxc] (`pc1_loadings_COMBINED8_TC_PCA`) | As 2A | |
| S4B | BRI-TITER-2025 loadings; representative subsets vs IgG in Ctrl | **Generates** [`Cytof_T3_TitreClock_BRI2025_06Feb2026.R`][t3clk] (loadings) | [`T3_titre_featureSelectionPipeline.R`][t3fs] | |
| S4C | Leave-one-out cross-validation of VAX and BRI-TITER-2025 | **Not included** | — | |

### Supplementary Figure S5. CD4 T-cell details

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S5A | Naive spike-specific CD4 T-cell frequency before vaccination | **Generates** [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunks beginning `figure3_naive_AIMpp_` | [`gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd`][gTn] | |
| S5B | Spike-specific memory CD4 T-cell frequency by timepoint, paired by donor | **Upstream only** | [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunk `normalize the counts` | |
| S5C | Two representative subsets that differ between DS and Ctrl | **Not included** | Subset statistics from [`analysis_FLOW_3_RG_2025_05.Rmd`][aT] | |

### Supplementary Figure S6. B-cell and integrated correlations

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S6A | Spike-specific B-cell frequency by timepoint, paired by donor | **Upstream only** | [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], chunk `calc & plot RBD freq` | |
| S6B | Spearman correlations of antibodies with spike-specific T- and B-cell frequencies, by cohort | **Not included** | — | |

### Supplementary Figure S7. Single-cell and FLAIRR-seq details

| Panel | Analysis | Scripts | Upstream processing / dependencies | Notes |
| --- | --- | --- | --- | --- |
| S7A | T3 IgG vs spike-specific B-cell frequency; sequenced donors highlighted | **Not included** | — | |
| S7B | Cells sequenced per donor | **Generates** [`SupplFig7B_cells_per_donor.R`][s7b] | [Step 1][s1] → [step 2][s2] | |
| S7C | Heavy and light chains recovered per cell | **Generates** [`SupplFig7C_chains_per_cell.R`][s7c] | [Step 2][s2] | |
| S7D | Repertoire features and clonal expansion | **Generates** [`SupplFig7D_repertoire_metrics.R`][s7dr]; **Redraws** [`SupplFig7D_clonal_expansion.R`][s7dc] | [Step 2][s2]; included per-donor clonal-expansion values | The per-donor clonal-expansion values were recovered from the published plot; the [inputs README](analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/inputs/README.md) describes how, and how they were checked against the published p value. |
| S7E | Somatic hypermutation subtypes | **Generates** [`SupplFig7E_shm_subtypes.R`][s7e] | Included IMGT/HighV-QUEST outputs; [step 1][s1] | |
| S7F | FLAIRR-seq total mutations | **Not included** | — | |
| S7G | FLAIRR-seq mutation subtypes | **Not included** | — | |
| S7H | Concordance of DS-vs-Ctrl gene dysregulation between IgG+ and IgM+ cells | **Redraws** [`SupplFig7H_isotype_concordance.R`][s7h] | Included per-isotype MAST results (`inputs/mast_de/`) | |
| S7I | Differential expression, DS vs Ctrl (MAST with donor random effect) | **Generates** [`P635_step4_DE_mast_combined.Rmd`][s4] → [`SupplFig7I_mast_volcano.R`][s7i] | [Steps 1][s1]–[3][s3] | |
| S7J | Hallmark gene sets (cameraPR) | **Generates** [`P635_step4_DE_mast_combined.Rmd`][s4] → [`SupplFig7J_cameraPR_genesets.R`][s7j] | [Steps 1][s1]–[3][s3] | |
| S7K | Hallmark gene-set overlap of genes dysregulated in IgG+ or IgM+ cells | **Redraws** [`SupplFig7K_hallmark_enrichment.R`][s7k] | Included MSigDB overlap export and per-isotype MAST results | |

## Supplementary tables and statistical analyses

### Supplementary tables

| Table | Content | Code |
| --- | --- | --- |
| Supplementary Table 1 | Participant characteristics and representation in each assay | **Not included** |
| Supplementary Table 2 | Key results re-examined with sex or autoimmunity as covariates, and in a Pfizer-only subgroup | **Not included** |
| Supplementary Table 3 | Antibody panel | Not computational |
| Supporting Data Values | Values behind each plotted panel | Single-cell panels: [`build_supporting_data_values.R`][sdv] assembles one tab per panel from the panel scripts' outputs. |

### Statistical analyses

| Analysis | Panels | Code |
| --- | --- | --- |
| IMPACD Level 1 statistics (a model per subset, DS vs Ctrl, FDR-corrected) and modifier analysis | 3C, 4B | [`common.R`][common] with the assay helpers ([`flow_4_analysis_RG_2025_09.R`][fT], [`flow_Bcell_analysis_RG_2025_11.R`][fB], [`cytof_analysis_RG_2025_05.R`][cyA]); method description in [IMPACD_LEVEL1_MODIFIER_ANALYSIS.md](IMPACD_LEVEL1_MODIFIER_ANALYSIS.md) |
| Screens for subsets associated with age or with T3 IgG in Ctrl | 1F–G, 2B–C, S2 | [`FeatureSelectionPipeline.R`][fsp], [`T3_titre_featureSelectionPipeline.R`][t3fs] |
| Control-trained PCA models (`Age ~ PC1 + sex`; `log2_titre ~ PC1`), DS projection, Mann–Whitney tests on residuals | 1E–F, 2A, 2C, S2D, S3B–F | [`ImmuneAgeModeling.R`][iam], [`PredictedAge_v_T3_linearRegression.R`][pav], [`CHRONO_AGE_PredictedAge_v_T3_linearRegression.R`][chrono], [`supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R`][vaxc], [`Cytof_T3_TitreClock_BRI2025_06Feb2026.R`][t3clk], [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22], [`6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd`][c6] |
| Per-subset mini-clocks with BH adjustment | 1G | [`ImmuneAgeModeling.R`][iam] |
| Fixed-model feature dropout | S2E–F | [`ImmuneAge_LOO_CorrelationMatrices.Rmd`][loo] |
| LDA with cross-validated AUC | 3D, 4C | [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp] |
| Spearman co-regulation network with FDR filtering | 4D | [`NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd`][net] |
| Frequency comparisons: Mann–Whitney with BH correction (3B, 4A); paired two-sided Wilcoxon signed-rank with BH correction (S5B, S6A) | 3B, 4A, S5B, S6A | [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp] (3B, 4A); **Not included** (S5B, S6A) |
| Mixed-effects models of DS vs Ctrl across timepoints (spike-specific memory CD4 T cells and B cells; reported in Results) | Text | **Not included** |
| Antibody comparisons: Mann–Whitney with Holm–Šídák correction | 1B–D, S1E–G | **Not included** |
| Other Mann–Whitney comparisons | S1C–D, S1H, 3E, 5C, 5F, S5C | **Not included** |
| Leave-one-out cross-validation of vaccine-response models | S4C | **Not included** |
| Donor-level Wilcoxon tests (5A, 5B, 5D, S7D); Welch two-sample t test (S7E) | 5A, 5B, 5D, S7D–E | The corresponding [single-cell panel scripts](#figure-5-spike-specific-b-cells-from-people-with-ds-show-impaired-class-switch-recombination-and-intact-somatic-hypermutation) |
| MAST with donor random effect; cameraPR gene-set tests | S7I–J | [`P635_step4_DE_mast_combined.Rmd`][s4] |

## Data availability

| Data | Where to obtain |
| --- | --- |
| Mass and flow cytometry (FCS files) | ImmPort, study SDY3834 |
| Single-cell RNA-seq and BCR-seq | GEO, accession GSE354307 |
| Values for every plotted data point | Supporting Data Values file published with the article |
| Processed single-cell inputs | **Included** in [`analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/inputs/`](analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/inputs/README.md): gene counts with sample annotation and QC metrics, the MiXCR repertoire summary, the library exclusion list, sample processing times, IMGT/HighV-QUEST outputs, per-isotype MAST results, the MSigDB overlap export, per-cell sterile-transcript annotations and per-donor clonal-expansion values. The inputs README documents the provenance of each file. |
| Processed cytometry objects (gated counts and frequencies, sample design) | **Not included.** They are produced from the ImmPort FCS files by the gating notebooks in [`00_cytometry_processing`](analysis/00_cytometry_processing/README.md), which also need the FlowJo gating workspaces. The scripts expect them in that folder's `data/counts/` and `data_RG_2025_05/` subfolders. |
| Antibody titres, timepoints, sample annotation, flow gate list, spike-specific B-cell counts and reference gating counts | **Included** in `analysis/00_cytometry_processing/` (`tables/` and `flow_annotation/`); listed in [that folder's README](analysis/00_cytometry_processing/README.md#folder-contents). Draw dates were removed from the two sample-annotation tables. |
| Intermediate statistics and model tables | **Not included.** They are written by earlier steps of each workflow, into `results_RG_2025_05/` and `tables_RG_2025_05/` under `analysis/00_cytometry_processing/`. |

## Running the analyses

### Software

The analyses are written in R, as R scripts and R Markdown notebooks. The packages used by each workflow are listed below.

| Workflow | Packages |
| --- | --- |
| Cytometry gating | [IMPACD](https://github.com/BenaroyaResearch/IMPACD) (GitHub); flowWorkspace, CytoML, flowCore, ggcyto (Bioconductor) |
| Cytometry statistics, immune-age and vaccine-response models, flow analyses | tidyverse (dplyr, tidyr, readr, stringr, purrr, tibble, forcats, ggplot2), data.table, readxl, openxlsx, limma (Bioconductor), emmeans, betareg, contrast, lme4, lmerTest, broom, MASS, pROC, rstatix, FNN, rdist, cluster, future, future.apply, glue, knitr, rmarkdown |
| Plotting | ComplexHeatmap (Bioconductor), circlize, ggpubr, ggrepel, patchwork, cowplot, gridExtra, pheatmap, dendextend, ggdendro, RColorBrewer, scales, UpSetR, VennDiagram, igraph, ggraph, ggforce, ggnewscale |
| Single cell | MAST, SingleCellExperiment, SummarizedExperiment, edgeR, limma (Bioconductor); alakazam, shazam, msigdbr, Matrix, matrixStats, stringdist, uwot, lme4; annotables (GitHub) |

Package versions were not recorded with the code; the versions of the main tools are given in the Methods. Some inputs came from software outside R, also described in the Methods: FlowJo (gating workspaces), STAR, MiXCR, sciCSR, IMGT/HighV-QUEST and the MSigDB website.

### Configuration

- **Paths.** All paths are relative to the folder of the script or notebook that uses them, so run each one with its own folder as the working directory. Knitting an R Markdown notebook does this by default; for an `.R` script, `setwd()` to its folder first. Shared inputs and intermediate files live under `analysis/00_cytometry_processing/`: its support tables are included, and the processed cytometry objects and intermediate results go in its `data/counts/`, `data_RG_2025_05/` and `results_RG_2025_05/` subfolders. Notebooks that source [`project_settings.R`][pset] get the same base folder from it. Figure files are written under `outputs/` at the repository root. [`.gitignore`](.gitignore) keeps these local data and output folders out of version control.
- **Assay helpers.** Load one assay helper ([`flow_4_analysis_RG_2025_09.R`][fT], [`flow_Bcell_analysis_RG_2025_11.R`][fB] or [`cytof_analysis_RG_2025_05.R`][cyA]) at a time, with [`common.R`][common]. The helpers define overlapping function names.
- **Notebooks.** The R Markdown notebooks contain historical and exploratory sections, and some reuse chunk labels. Run the chunks named in the mapping above, interactively and with their prerequisites. To render a whole notebook, set `options(knitr.duplicate.label = "allow")` first. Rendering a whole notebook will also run sections that are not used in the manuscript.
- **Single-cell code.** Run it from inside `analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/`. It reads `inputs/` and writes `pseudobulk_clean_output/` there.

### Order of execution

1. **Cytometry processing** ([00_cytometry_processing](analysis/00_cytometry_processing/README.md)):
   - CyTOF: [`gating_CyTOF_RG_2025_10.Rmd`][gCy] → [`analysis_CyTOF_RG_2025_05.Rmd`][aCy].
   - Flow T cells: [`gating_flow_T_cells_RG_2025_09.Rmd`][gT] (and [`gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd`][gTn]) → [`analysis_FLOW_3_RG_2025_05.Rmd`][aT].
   - Flow B cells: [`gating_flow_B_cells_RG_2025_08.Rmd`][gB] and the subpopulation gating notebooks → [`Build_full_Flow_Bcell_objects_2025_09.Rmd`][bB] → [`analysis_FLOW_Bcell_RG_2025_05.Rmd`][aB].
2. **Immune age** ([02 README][r02]): [`FeatureSelectionPipeline.R`][fsp] → [`ImmuneAgeModeling.R`][iam] → [`PredictedAge_v_T3_linearRegression.R`][pav] and [`CHRONO_AGE_PredictedAge_v_T3_linearRegression.R`][chrono] → [`ImmuneAge_LOO_CorrelationMatrices.Rmd`][loo]. Then the BRI-2022 reference: [`NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd`][new22] → [`Y_AXIS_CHANGE_T2_T3_titre_v_BRI_2022_ImmuneAge.R`][t23] → [`6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd`][c6].
3. **Vaccine-response models** ([03 README][r03]): [`T3_titre_featureSelectionPipeline.R`][t3fs] → [`Cytof_T3_TitreClock_BRI2025_06Feb2026.R`][t3clk] → [`T3_titre_TitreClock_SubsetAnalysis.R`][t3sa]; separately, [`Supervised_Signatures_T2T3_titreClocksandCorrelations.Rmd`][sup] (titre-policy tables) → [`supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R`][vaxc].
4. **Antigen-specific flow** ([04 README][r04]): the named chunks of [`Covidvax_Manuscript_plots_RG_2025_09.Rmd`][mp], then [`custom_script_RG_2025_06.R`][hm] and [`NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd`][net].
5. **Single cell** ([05 README][r05]). All inputs are included. From the repository root:

   ```bash
   cd analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode
   Rscript -e 'for (s in c("P635_pseudobulk_step1_QC", "P635_pseudobulk_step2_BCR_repertoire", "P635_pseudobulk_step3_time_structure", "P635_step4_DE_mast_combined")) rmarkdown::render(file.path("pseudobulkCode", paste0(s, ".Rmd")), knit_root_dir = getwd())'
   for f in Fig5*.R SupplFig7*.R; do Rscript "$f"; done
   Rscript build_supporting_data_values.R
   ```

   Each panel script writes its figure to `pseudobulk_clean_output/figures/` and its source-data tables to `pseudobulk_clean_output/figure_source_data/`. Some scripts' header comments say `Rscript figure_panels/...`, an earlier folder name; run them from this directory as shown.

## Further documentation

- [IMPACD_LEVEL1_MODIFIER_ANALYSIS.md](IMPACD_LEVEL1_MODIFIER_ANALYSIS.md): the Level 1 statistics and modifier analysis.

The cytometry, immune-age, vaccine-response and flow code was developed in [BenaroyaResearch/Khor_covidvax_response_IMPACD](https://github.com/BenaroyaResearch/Khor_covidvax_response_IMPACD) and copied here at commit `0a35cd8` with only file-path changes, together with the support tables it reads; nothing in this repository depends on that repository.

<!-- Link definitions -->
[pset]: analysis/00_cytometry_processing/R/project_settings.R
[gCy]: analysis/00_cytometry_processing/gating_CyTOF_RG_2025_10.Rmd
[aCy]: analysis/00_cytometry_processing/analysis_CyTOF_RG_2025_05.Rmd
[cyG]: analysis/00_cytometry_processing/R/cytof_gating_RG_2025_10.R
[cyA]: analysis/00_cytometry_processing/R/cytof_analysis_RG_2025_05.R
[gT]: analysis/00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd
[gTn]: analysis/00_cytometry_processing/gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd
[aT]: analysis/00_cytometry_processing/analysis_FLOW_3_RG_2025_05.Rmd
[fT]: analysis/00_cytometry_processing/R/flow_4_analysis_RG_2025_09.R
[gB]: analysis/00_cytometry_processing/gating_flow_B_cells_RG_2025_08.Rmd
[bB]: analysis/00_cytometry_processing/Build_full_Flow_Bcell_objects_2025_09.Rmd
[aB]: analysis/00_cytometry_processing/analysis_FLOW_Bcell_RG_2025_05.Rmd
[fB]: analysis/00_cytometry_processing/R/flow_Bcell_analysis_RG_2025_11.R
[common]: analysis/00_cytometry_processing/R/common.R
[aVax]: analysis/00_cytometry_processing/analysis_vax_response_RG_2025_06.Rmd
[abT]: analysis/00_cytometry_processing/R/abTiter_analysis_RG_2025_06.R
[hl]: analysis/01_cohort_and_antibody_response/analysis_vax_response_high_level.Rmd
[agesex]: analysis/01_cohort_and_antibody_response/Age_and_sex_distribution.R
[chrono]: analysis/02_immune_age/CHRONO_AGE_PredictedAge_v_T3_linearRegression.R
[fsp]: analysis/02_immune_age/BRI_2025/FeatureSelectionPipeline.R
[iam]: analysis/02_immune_age/BRI_2025/ImmuneAgeModeling.R
[pav]: analysis/02_immune_age/BRI_2025/PredictedAge_v_T3_linearRegression.R
[loo]: analysis/02_immune_age/BRI_2025/ImmuneAge_LOO_CorrelationMatrices.Rmd
[p2]: analysis/02_immune_age/BRI_2025/Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd
[iam22]: analysis/02_immune_age/BRI_2022_reference/ImmuneAgeModel_2022.R
[new22]: analysis/02_immune_age/BRI_2022_reference/NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd
[c6]: analysis/02_immune_age/BRI_2022_reference/6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd
[t23]: analysis/02_immune_age/BRI_2022_reference/Y_AXIS_CHANGE_T2_T3_titre_v_BRI_2022_ImmuneAge.R
[sup]: analysis/03_vaccine_response_clocks/VAX/Supervised_Signatures_T2T3_titreClocksandCorrelations.Rmd
[vaxc]: analysis/03_vaccine_response_clocks/VAX/supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R
[t3fs]: analysis/03_vaccine_response_clocks/BRI_TITER_2025/T3_titre_featureSelectionPipeline.R
[t3sa]: analysis/03_vaccine_response_clocks/BRI_TITER_2025/T3_titre_TitreClock_SubsetAnalysis.R
[t3clk]: analysis/03_vaccine_response_clocks/BRI_TITER_2025/Cytof_T3_TitreClock_BRI2025_06Feb2026.R
[mp]: analysis/04_antigen_specific_flow/Covidvax_Manuscript_plots_RG_2025_09.Rmd
[net]: analysis/04_antigen_specific_flow/NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd
[hm]: analysis/04_antigen_specific_flow/custom_script_RG_2025_06.R
[s1]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/pseudobulkCode/P635_pseudobulk_step1_QC.Rmd
[s2]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/pseudobulkCode/P635_pseudobulk_step2_BCR_repertoire.Rmd
[s3]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/pseudobulkCode/P635_pseudobulk_step3_time_structure.Rmd
[s4]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/pseudobulkCode/P635_step4_DE_mast_combined.Rmd
[f5a]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/Fig5A_isotype_frequencies.R
[f5b]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/Fig5B_sterile_transcripts.R
[f5d]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/Fig5D_somatic_hypermutation.R
[s7h]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7H_isotype_concordance.R
[s7k]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7K_hallmark_enrichment.R
[s7b]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7B_cells_per_donor.R
[s7c]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7C_chains_per_cell.R
[s7dc]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7D_clonal_expansion.R
[s7dr]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7D_repertoire_metrics.R
[s7e]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7E_shm_subtypes.R
[s7i]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7I_mast_volcano.R
[s7j]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/SupplFig7J_cameraPR_genesets.R
[sdv]: analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode/build_supporting_data_values.R
[r02]: analysis/02_immune_age/README.md
[r03]: analysis/03_vaccine_response_clocks/README.md
[r04]: analysis/04_antigen_specific_flow/README.md
[r05]: analysis/05_b_cell_mechanisms/README.md
