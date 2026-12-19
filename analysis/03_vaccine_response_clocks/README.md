# 03 Vaccine response clocks

Models that predict 6-month (T3) anti-spike IgG from baseline CyTOF subsets. They are trained in controls and applied to participants with DS.

## Panels

| Panel | Entry point | Status |
| --- | --- | --- |
| 2A, S4A | `VAX/Supervised_Signatures_T2T3_titreClocksandCorrelations.Rmd` (chunk `09_loop_all_sets_and_timepoints`, titre-policy tables) → `VAX/supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R` | Mapped. The script is the most recent version of the notebook's `T3_combined8_signature_and_titreclock` chunk. It combines the eight titre-associated FluVax and Flu2 subsets into a composite score (the mean of control-standardised frequencies), fits `log2_titre ~ PC1` in controls, projects DS and tests the residuals. A PCA of the same subsets gives the S4A loadings (`pc1_loadings_COMBINED8_TC_PCA`). The earlier chunks (`07_pca_clock`, `T3_combined8_signature_and_titreclock`) remain in the notebook, which is not split. |
| 2B | `BRI_TITER_2025/T3_titre_featureSelectionPipeline.R` → `BRI_TITER_2025/T3_titre_TitreClock_SubsetAnalysis.R` | Mapped (terminal-node composition and radial plots). |
| 2C, S4B (loadings) | `BRI_TITER_2025/T3_titre_featureSelectionPipeline.R` → `BRI_TITER_2025/Cytof_T3_TitreClock_BRI2025_06Feb2026.R` | Mapped. This is the most recent model script (updated 6 Feb 2026). The earlier `T3_titre_vaxResponseModeling.R`, which writes the same file names, is in [`archive/`](../../archive/README.md). |
| S4C | — | Not included. |

## Execution order

1. Upstream CyTOF gating and subset frequencies in [`00_cytometry_processing/`](../00_cytometry_processing/README.md); T3 titres from the antibody tables.
2. `BRI_TITER_2025/T3_titre_featureSelectionPipeline.R`: titre-association screen in controls and pruning.
3. `BRI_TITER_2025/Cytof_T3_TitreClock_BRI2025_06Feb2026.R`: feature matrices, control standardisation and PCA, `log2_titre ~ PC1`, DS projection and residuals.
4. `BRI_TITER_2025/T3_titre_TitreClock_SubsetAnalysis.R`: terminal-node composition and polar plots. Its age section is related to, but not the source of, S2B.
5. `VAX/Supervised_Signatures_T2T3_titreClocksandCorrelations.Rmd` (chunk `09_loop_all_sets_and_timepoints` writes the titre-policy tables) → `VAX/supervised_composite_VAX_T3_TitreClock_BRI2025_06Feb2026.R`. These use the supervised-signature master object, not steps 2–3.

`validation/CyTOF_T2_T3_TitreClocks_LOO_CorrelationMatrices.Rmd` runs fixed-PCA leave-one-out (PRESS) and feature dropout for the titre models.

## Inputs

Paths are relative to each script's folder, so run each script from its own folder. Inputs are read from `analysis/00_cytometry_processing/` (none of these are included):

- `data/counts/`: CyTOF count objects, `MANIFEST_CyTOF_counts_88.csv` and `supervised_signatures_MASTER_CLEANED.Rdata`.
- `results_RG_2025_05/vax_response/CyTOF/` and `results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/`: titre tables and intermediate model outputs.

T3 titres come from `tables/ab_titer.csv` (included). Figure files are written under `outputs/Plots/` at the repository root.
