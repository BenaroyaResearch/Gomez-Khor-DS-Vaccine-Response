# 00 Cytometry processing

IMPACD gating, Level 1 statistics, and modifier analysis of CyTOF, flow T-cell and flow B-cell data. The other cytometry-based analyses (`01`–`04`) read their inputs and intermediate files from this folder.

The research notebooks and shared functions are kept as they were developed, including historical and exploratory sections; only file paths were changed.

## Folder contents

| Path | Contents | Included |
| --- | --- | --- |
| `*.Rmd`, `R/` | Gating, object-building and analysis notebooks, and shared functions (described below) | Yes |
| `tables/ab_titer.csv`, `tables/donorIds_and_abTiter.csv` | Anti-spike IgG per sample, and per donor at T1–T3 | Yes |
| `tables/timePoints.csv` | Timepoint of each sample | Yes |
| `tables/annotation_cleaned.xlsx` | Sample annotation. Sheet 1 maps assay sample IDs to test IDs; sheet 2 gives study group, coded donor ID, age at draw, sex, draw description, race and ethnicity. Draw dates were removed. | Yes |
| `flow_annotation/DS_with_annotation_flow.csv` | Flow sample annotation (draw dates removed) | Yes |
| `flow_annotation/longitudinalDrawDescription_Timepoint_key.csv` | Key from draw description to T1–T3 | Yes |
| `tables/RBD_data.csv`, `tables/rbd_per_mil_amber.csv` | Spike (RBD)-specific B-cell counts per million B cells | Yes |
| `tables/Tcell_gateList.csv` | Gate list for the flow T-cell panel | Yes |
| `tables/T_cell_root_and_all_pars_counts_D4.csv`, `tables/CyTOF_validation_hierarchical_gating.csv`, `tables/CyTOF_validation_modifiers.csv` | Reference population counts used to validate the R gating | Yes |
| `fcs_files_RG_2025_05/` and FlowJo workspaces | FCS files (ImmPort SDY3834) and the gating workspaces | No: supply locally |
| `data/counts/`, `data_RG_2025_05/` | Processed count objects, written by the gating and object-building notebooks and read by later analyses | No: created locally |
| `results_RG_2025_05/`, `tables_RG_2025_05/`, `plots_RG_2025_05/` | Statistics workbooks, intermediate model tables and plots | No: created locally |

The local folders in the last three rows are excluded by the repository's `.gitignore`.

The original project documentation is preserved in [docs/SOURCE_README.md](docs/SOURCE_README.md). It contains historical progress notes that may describe earlier implementations.

## Analysis file map

| Data | Analysis notebook | Shared analysis functions |
| --- | --- | --- |
| CyTOF | `analysis_CyTOF_RG_2025_05.Rmd` | `R/cytof_analysis_RG_2025_05.R` |
| Flow T cells | `analysis_FLOW_3_RG_2025_05.Rmd` | `R/flow_4_analysis_RG_2025_09.R` |
| Flow B cells | `analysis_FLOW_Bcell_RG_2025_05.Rmd` | `R/flow_Bcell_analysis_RG_2025_11.R` |

`R/common.R` contains the shared Level 1, multiple testing, and spreadsheet export functions.

Antibody titre analysis is preserved in `analysis_vax_response_RG_2025_06.Rmd` and `R/abTiter_analysis_RG_2025_06.R`. Its modifier analysis compares model slopes and differs from the DS vs TC distribution comparisons described below.

## Gating and object preparation

1. CyTOF gating is in `gating_CyTOF_RG_2025_10.Rmd` and `gating_CyTOF_RG_2025_10_TEMRA.Rmd`, supported by `R/cytof_gating_RG_2025_10.R`. The two notebooks retain different selections of roots for rerunning gating.
2. Flow T cell gating is in `gating_flow_T_cells_RG_2025_09.Rmd`. Additional naive CD4 AIM++ gating is in `gating_flow_T_cells_Tn_AIMpp_RG_2026_01.Rmd`.
3. Flow B cell gating is in `gating_flow_B_cells_RG_2025_08.Rmd` and the accompanying PBplus, SM, NSM, Tn, and DN gating notebooks.
4. `Build_full_Flow_Bcell_objects_2025_09.Rmd` assembles the B cell analysis objects from the gated counts.

The analysis inputs contain `pctParent`, `popCounts`, `parentCounts`, `nodes`, and `design`. These provide population frequencies, event counts, parent counts, gating relationships, and sample annotations.

## Level 1 analysis

The DS vs TC analysis functions fit models to eligible populations and calculate contrasts. Their default Gaussian model uses `pctParent ~ studyGroup`, weighted by parent counts.

`getLevel1()` in `R/common.R` selects `depth == 1` and recalculates BH adjusted p values within each comparison using that Level 1 subset.

The Level 1 table and the full statistics table therefore use different multiple testing sets. The DS vs TC modifier functions receive the full statistics table, rather than the separately adjusted Level 1 table.

## DS vs TC modifier analysis

The modifier functions first select populations using the primary statistics and count filters.

For each selected population, DS frequencies are centered by subtracting that population's TC median frequency. Parent and child distributions are then compared using `wilcox.test(..., exact = FALSE)`.

Round 1 selects children with the same terminal node at the next depth. For parents with modifiers, the existing modifier sequence must also match.

Round 2 tests surviving depth 3 populations against additional depth 2 candidates matched using the child's `modifier_2` and the candidate parent's `modifier_1`.

The code retains modifier hits and comparison records, including Round 2 kept and kicked results.

The Wilcoxon comparisons use raw p values against the threshold named `fdrCutoff`. These functions do not apply an additional BH correction to those Wilcoxon p values. This filtering step should be distinguished from the BH correction of the primary statistics and Level 1 tables.

## Before running

1. Run each notebook with this folder as the working directory, which is the default when knitting. All paths are relative to this folder. `R/project_settings.R` sets `baseDir` to `../00_cytometry_processing`, which points here from the working directory of any `analysis/<folder>/` notebook that sources it, including this one. The `setwd(".")` lines in the analysis notebooks replace the original `setwd()` calls and have no effect.
2. Supply the FCS files, FlowJo workspaces and processed count objects for the selected workflow in the local folders listed above. Two small inputs read by the B-cell gating notebooks are also not included: `tables/sandbox_root_and_all_pars_counts_D4.csv` and `data/counts/flow/flow_annotation/DS_with_annotation_flow_Bcells.csv`.
3. Install the packages loaded by that workflow. Gating uses IMPACD, flowWorkspace, and CytoML; analysis also uses the statistical, plotting, and export packages named in the scripts.
4. Load one assay's analysis helper at a time. The helpers define overlapping function names.
5. Review notebook chunks and active root selections before running. Some selections represent targeted reruns rather than a complete analysis.
6. Legacy aging chunks in the three main analysis notebooks reference `cytof_functions.R`, which is not included in this directory. Those chunks require correction or exclusion before rendering the whole notebook. Late sections of the B-cell gating notebooks also read `../results/Bcells/Bcells_full_stats.xlsx`, a location outside the original project folder.

The code files match their originals apart from file paths. The scientific analyses were not rerun during this transfer.
