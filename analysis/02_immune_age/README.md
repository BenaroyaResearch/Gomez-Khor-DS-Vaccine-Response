# 02 Immune age

Chronological age and immune age versus vaccine response. Includes the BRI-2025 immune-age model built from IMPACD CyTOF subsets, and the BRI-2022 reference model.

## Panels

| Panel | Entry point | Status |
| --- | --- | --- |
| 1E | `CHRONO_AGE_PredictedAge_v_T3_linearRegression.R` | Mapped. |
| 1F | `BRI_2025/FeatureSelectionPipeline.R` → `BRI_2025/ImmuneAgeModeling.R` → `BRI_2025/PredictedAge_v_T3_linearRegression.R` | Mapped. |
| 1G | `BRI_2025/FeatureSelectionPipeline.R` → `BRI_2025/ImmuneAgeModeling.R` (mini-clock sections: `Age ~ z + sex`, `ControlAge_j`, `DiffAge_j`, BH adjustment, volcano) | Mapped. |
| S2B | `BRI_2025/FeatureSelectionPipeline.R` → `BRI_2025/Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd` (chunk `CyTOF Age-correlated subsets: Radial (radar-style) distributions`) | Mapped. The notebook has several radial variants (INCLUDE/EXCLUDE_NKT, MERGE_NAIVE); the variant used is not recorded. |
| S2C | `BRI_2025/ImmuneAgeModeling.R` | Mapped (loadings). |
| S2D | `BRI_2025/ImmuneAgeModeling.R` (`STEP 3`) | Mapped. |
| S2E | `BRI_2025/ImmuneAge_LOO_CorrelationMatrices.Rmd` (chunk `immuneAge_fixedModel_dropout_LOO`) | Mapped. Fixed-model dropout: one standardised feature is set to zero while the fitted PCA and clock are kept. This is not a refit. |
| S2F | `BRI_2025/ImmuneAge_LOO_CorrelationMatrices.Rmd` (chunk `corr_heatmap_with_3top_tracks_BINS7_delta_FIXED`) | Mapped. |
| S3A | — | Not included. |
| S3B | `BRI_2022_reference/ImmuneAgeModel_2022.R` | Mapped. |
| S3C–D | `BRI_2022_reference/NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd` | Mapped. |
| S3E | `BRI_2022_reference/Y_AXIS_CHANGE_T2_T3_titre_v_BRI_2022_ImmuneAge.R` | Mapped. This is the most recent version: `T2_T3_titre_v_BRI_2022_ImmuneAge.R` with fixed y-axis limits (`c(1.7, 7.3)`) added. The earlier script is in [`archive/`](../../archive/README.md). |
| S3F | `BRI_2022_reference/6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd` (from chunk `Compare ImmuneAge predictions: Unfiltered_6_cluster_STM vs 2025 model`) | Mapped. Needs the BRI-2025 predictions. |

## Execution order

1. Upstream CyTOF gating and subset frequencies: [`00_cytometry_processing/gating_CyTOF_RG_2025_10.Rmd`](../00_cytometry_processing/gating_CyTOF_RG_2025_10.Rmd), [`00_cytometry_processing/analysis_CyTOF_RG_2025_05.Rmd`](../00_cytometry_processing/analysis_CyTOF_RG_2025_05.Rmd).
2. `BRI_2025/FeatureSelectionPipeline.R`: age-association screen in controls and pruning to the BRI-2025 feature set.
3. `BRI_2025/ImmuneAgeModeling.R`: control standardisation, PCA, `Age ~ PC1 + sex`, DS projection, mini-clocks.
4. `BRI_2025/PredictedAge_v_T3_linearRegression.R` and `CHRONO_AGE_PredictedAge_v_T3_linearRegression.R`: control-trained titre regressions and DS residuals.
5. `BRI_2025/ImmuneAge_LOO_CorrelationMatrices.Rmd`: fixed-model dropout and correlation matrices, from the step 3 outputs.
6. `BRI_2022_reference/`: `NEW_ImmuneAgeModeling_CyToF_Supervised_Sigs.Rmd` → `Y_AXIS_CHANGE_T2_T3_titre_v_BRI_2022_ImmuneAge.R` → `6_cluster_2025Model_T2T3_AbTitre_linearRegression.Rmd` (needs step 3).

`BRI_2025/Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd` also contains T- and B-cell flow sections. It is kept once, here, and is cross-referenced from [`04_antigen_specific_flow`](../04_antigen_specific_flow/README.md).

## Inputs

Paths are relative to each script's folder, so run each script from its own folder. Inputs are read from `analysis/00_cytometry_processing/`:

- `data/counts/` holds the CyTOF count objects (`*.Rdata`, including `Bcells.Rdata` for the sample design and `supervised_signatures_MASTER_CLEANED.Rdata`). Not included.
- `results_RG_2025_05/Age/CyTOF/` holds intermediate model tables, written by one step and read by the next.
- `tables/` holds `ab_titer.csv` and `timePoints.csv` (included) and `testId_sampleName_timePoints_khorLabId.csv` (not included).

Figure files are written under `outputs/Plots/` at the repository root.


