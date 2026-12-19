# 04 Antigen-specific flow cytometry

Spike-specific (and M/N-specific) T-cell and B-cell frequencies, phenotype heatmaps, LDA, and the T/B correlation network. Gating and Level 1 subset statistics are in [`00_cytometry_processing/`](../00_cytometry_processing/README.md).

## Panels

| Panel | Code | Status |
| --- | --- | --- |
| 3A | [`00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd`](../00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd), [`00_cytometry_processing/gating_flow_B_cells_RG_2025_08.Rmd`](../00_cytometry_processing/gating_flow_B_cells_RG_2025_08.Rmd) | Upstream; the panel is gating artwork. |
| 3B | `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunks `normalize the counts` and `plot normalized data` (spike-minus-DMSO normalisation, group comparison) | Mapped. |
| 3C | [`00_cytometry_processing/analysis_FLOW_3_RG_2025_05.Rmd`](../00_cytometry_processing/analysis_FLOW_3_RG_2025_05.Rmd), [`00_cytometry_processing/R/flow_4_analysis_RG_2025_09.R`](../00_cytometry_processing/R/flow_4_analysis_RG_2025_09.R), [`00_cytometry_processing/R/common.R`](../00_cytometry_processing/R/common.R) (statistics) → `custom_script_RG_2025_06.R` (heatmap) | Mapped. See the HLA-DR+ note below. |
| 3D | `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunks `LDA Ag-specific T cells` and `LDA Global T cells` | Mapped. |
| 4A | `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunk `calc & plot RBD freq` | Mapped. |
| 4B | [`00_cytometry_processing/analysis_FLOW_Bcell_RG_2025_05.Rmd`](../00_cytometry_processing/analysis_FLOW_Bcell_RG_2025_05.Rmd), [`00_cytometry_processing/R/flow_Bcell_analysis_RG_2025_11.R`](../00_cytometry_processing/R/flow_Bcell_analysis_RG_2025_11.R), [`00_cytometry_processing/R/common.R`](../00_cytometry_processing/R/common.R) (statistics) → `custom_script_RG_2025_06.R` (heatmap) | Mapped. |
| 4C | `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunks `Global B cell LDA analysis` and `antigen specific B cell LDA analysis` | Mapped. See the note below about the duplicate chunk label. |
| 4D | `NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd` | Mapped. Matched donors, time-tagged nodes, Spearman correlations, control-edge and FDR filtering. |
| S1D | [`00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd`](../00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd) | Upstream only. |
| S5A | [`00_cytometry_processing/gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd`](../00_cytometry_processing/gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd) → `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunks beginning `figure3_naive_AIMpp_` | Mapped. |
| S5B | `Covidvax_Manuscript_plots_RG_2025_09.Rmd` (normalisation chunks, as 3B) | Upstream only. |
| S5C | — | Not included. |
| S6A | `Covidvax_Manuscript_plots_RG_2025_09.Rmd`, chunk `calc & plot RBD freq` | Upstream only. |
| S6B | — | Not included. |

## Execution order

1. T cells: [`00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd`](../00_cytometry_processing/gating_flow_T_cells_RG_2025_09.Rmd) (plus [`gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd`](../00_cytometry_processing/gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd) for naive AIM++) → [`00_cytometry_processing/analysis_FLOW_3_RG_2025_05.Rmd`](../00_cytometry_processing/analysis_FLOW_3_RG_2025_05.Rmd).
2. B cells: [`00_cytometry_processing/gating_flow_B_cells_RG_2025_08.Rmd`](../00_cytometry_processing/gating_flow_B_cells_RG_2025_08.Rmd) and the `PBplus_`, `SM_`, `NSM_`, `Tn_` and `DN_` gating notebooks → [`00_cytometry_processing/Build_full_Flow_Bcell_objects_2025_09.Rmd`](../00_cytometry_processing/Build_full_Flow_Bcell_objects_2025_09.Rmd) → [`00_cytometry_processing/analysis_FLOW_Bcell_RG_2025_05.Rmd`](../00_cytometry_processing/analysis_FLOW_Bcell_RG_2025_05.Rmd).
3. Run the named chunks of `Covidvax_Manuscript_plots_RG_2025_09.Rmd` for frequencies and LDA. The notebook also contains historical and exploratory sections.
4. `custom_script_RG_2025_06.R` for the 3C and 4B heatmaps. It reads the Level 1 statistics workbooks written in steps 1–2.
5. `NETWORK_ANALYSIS_T2_to_T3_CrossTime_TB_Differential_Corr_median_6.Rmd` for the network.

Additional T- and B-cell sections are in [`../02_immune_age/BRI_2025/Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd`](../02_immune_age/BRI_2025/Covidvax_Manuscript_plots_part_II_RG_2026_01.Rmd), which is kept once under the immune-age directory.

## Heatmap script (3C, 4B)

`custom_script_RG_2025_06.R` comes from the original project's `Custom_scripts_RG_2025_06/Flow/` folder; only its file paths were changed.

- **Inactive code.** Lines 1–583 are earlier attempts, commented out.
- **Active code (lines 584–838).** It reads the Level 1 workbooks (`*_level1.xlsx`) for T1–T3. For B cells these are the non-plasmablast global and antigen-specific workbooks. For memory CD4 T cells they are the global (DMSO) and antigen-specific (spike) workbooks.
- **Heatmaps.** It plots log2 fold change (DS vs Ctrl) for a fixed list of terminal-node subsets, capped at ±6. Significance marks: `**` FDR < 0.005, `*` FDR < 0.05, `n` nominal p < 0.05 with FDR ≥ 0.05.
- **Outputs.** It writes the four PDFs used for the figures: `CD4RO_global_heatmap_log2FC_figure_3.pdf`, `CD4RO_spike_antigen_specific_heatmap_log2FC_figure_3.pdf`, `nonPB_Bcells_global_heatmap_log2FC_figure_4.pdf` and `nonPB_Bcells_antigen_specific_heatmap_log2FC_figure_4.pdf`.

**Manual override (lines 819–826).** For spike-specific memory CD4 T cells, the script sets the HLA-DR+ fold change to 1 (no change) at T1 and T3. At T1 it also sets p and FDR to 1, so no significance mark is shown. At T3 the tabulated p and FDR are kept. The code labels this a "lab override".

## Inputs

Paths are relative to each script's folder, so run each one from this folder. Inputs are read from `analysis/00_cytometry_processing/`:

- `data/counts/flow/` (`CD4RO+.Rdata`, `Bcells_non-PB.Rdata`, `Full_object_Bcells.Rdata`) and `data_RG_2025_05/roots/`: processed objects, not included.
- `flow_annotation/DS_with_annotation_flow.csv` and `flow_annotation/longitudinalDrawDescription_Timepoint_key.csv`: included.
- `tables/RBD_data.csv`: included.
- `tables_RG_2025_05/Flow/`: intermediate tables, not included.
- The heatmap script reads `results_RG_2025_05/Flow/DS vs TC/CD4RO+/` and `results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/`.

They write to `analysis/00_cytometry_processing/plots_RG_2025_05/manu/` and, for figure files, `outputs/Plots/` at the repository root. Lines 79–86 of `Covidvax_Manuscript_plots_RG_2025_09.Rmd` contain a five-row table mapping assay sample IDs to coded study IDs.
