# 01 Cohort and antibody response

Cohort description and serum anti-spike antibody analyses.

## Panels

| Panel | Code here | Status |
| --- | --- | --- |
| 1A | — | Study design schematic; not computational. |
| 1B–D | — | Not included. Titre data are loaded and modelled in `analysis_vax_response_high_level.Rmd`. |
| S1A–B | — | Not included. |
| S1C | `Age_and_sex_distribution.R` (partial) | Builds the group × sex table and runs Fisher's and chi-square tests. |
| S1E–H | — | Not included; as 1B–D. |

## Files

| File | Role |
| --- | --- |
| `analysis_vax_response_high_level.Rmd` | Antibody titre plots and models of titre response by study group, age and sex. |
| `Age_and_sex_distribution.R` | Sex distribution by group. It expects a `matrices` object (with `matrices$design`) already in the session, for example from a cytometry count object. |

Related shared code in [`00_cytometry_processing/`](../00_cytometry_processing/README.md): [`analysis_vax_response_RG_2025_06.Rmd`](../00_cytometry_processing/analysis_vax_response_RG_2025_06.Rmd) and [`R/abTiter_analysis_RG_2025_06.R`](../00_cytometry_processing/R/abTiter_analysis_RG_2025_06.R).

## Inputs and running

- `analysis_vax_response_high_level.Rmd` sources [`00_cytometry_processing/R/project_settings.R`](../00_cytometry_processing/R/project_settings.R) which sets the base folder to `analysis/00_cytometry_processing/`. The notebook reads `tables/ab_titer.csv` and `tables/RBD_data.csv` (included) and the processed objects `data/counts/ag-specific_Bcells_non-PB.Rdata`, `data/counts/flow/TFH.Rdata` and `data/counts/flow/CD4RO+.Rdata` (not included) from that folder.
- Knit with the working directory set to this folder.
