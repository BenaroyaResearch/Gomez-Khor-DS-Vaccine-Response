# 05 B-cell mechanisms

Mechanisms of impaired class switching in spike-specific B cells: single-cell RNA-seq and BCR-seq (8 donors per cohort).

| Subdirectory | Panels | Contents |
| --- | --- | --- |
| [`scRNAseqAnalysisCode/`](scRNAseqAnalysisCode/README.md) | 5A, 5B, 5D, S7B–E, S7H–K | Pipeline notebooks, panel scripts and processed inputs. This directory was moved here unchanged from the repository root. |

## Single-cell panels

| Panel (current artwork) | Script | Depends on |
| --- | --- | --- |
| 5A | `Fig5A_isotype_frequencies.R` | Steps 1–2 |
| 5B | `Fig5B_sterile_transcripts.R` | `inputs/sterile_transcript_annot_all_donors_Jan2026.csv` (cached sciCSR annotations; see caveats) |
| 5D | `Fig5D_somatic_hypermutation.R` | `inputs/imgt_vquest/` + step 1 |
| S7B | `SupplFig7B_cells_per_donor.R` | Step 2 |
| S7C | `SupplFig7C_chains_per_cell.R` | Step 2 |
| S7D | `SupplFig7D_clonal_expansion.R`; `SupplFig7D_repertoire_metrics.R` | `inputs/clonal_expansion_per_donor_prior_analyst.csv`; step 2 |
| S7E | `SupplFig7E_shm_subtypes.R` | `inputs/imgt_vquest/IgH_IgG.txt` + step 1 |
| S7H | `SupplFig7H_isotype_concordance.R` | `inputs/mast_de/` (original per-isotype MAST results) |
| S7I | `SupplFig7I_mast_volcano.R` | Step 4 (donor-aware combined MAST) |
| S7J | `SupplFig7J_cameraPR_genesets.R` | Step 4 |
| S7K | `SupplFig7K_hallmark_enrichment.R` | `inputs/GSEA_Hallmark_geneset_DysregGenes_IgGIgM.tsv` + `inputs/mast_de/` |

## Running

Run everything from inside `scRNAseqAnalysisCode/`. The pipeline notebooks read `inputs/` and write `pseudobulk_clean_output/` relative to the working directory. The panel scripts find `_shared.R` and `pseudobulk_clean_output/` from the current directory.

```r
setwd("analysis/05_b_cell_mechanisms/scRNAseqAnalysisCode")
for (s in c("P635_pseudobulk_step1_QC", "P635_pseudobulk_step2_BCR_repertoire",
            "P635_pseudobulk_step3_time_structure", "P635_step4_DE_mast_combined")) {
  rmarkdown::render(file.path("pseudobulkCode", paste0(s, ".Rmd")), knit_root_dir = getwd())
}
```

Then run each panel script with `Rscript <script>.R` from the same directory.

The `Run:` comments in the scripts, and the commands in [`scRNAseqAnalysisCode/README.md`](scRNAseqAnalysisCode/README.md), say `Rscript figure_panels/...`. That refers to an earlier folder name. The scripts also look for `figure_panels/_shared.R` first, then fall back to `_shared.R` in the current directory, so they work unchanged from inside `scRNAseqAnalysisCode/`. The directory move did not need any path edits.

Step order: QC (step 1) → BCR repertoire (step 2) → time structure (step 3) → donor-aware MAST (step 4) → panel scripts → `build_supporting_data_values.R`, which assembles the Supporting Data Values workbook tabs.


