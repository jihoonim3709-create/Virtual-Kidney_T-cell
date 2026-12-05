# Virtual Kidney T Cell

Reproducible analyses of kidney T cell states and their tissue niches. The current priority is to establish a donor-supported T-cell reference from KPMP single-cell RNA-seq.

## KPMP T-cell reclustering

Run from the repository root with Seurat 5 and the QC-reviewed Stage 24 immune checkpoint from the existing KPMP workflow.

```sh
Rscript --vanilla scripts/01c_kpmp_tcell_recluster.R "data/processed/obj_immune_core_stage24.rds" "results/kpmp/tcell_recluster"
```

Substitute the actual checkpoint path and choose a new output directory for each run. The checkpoint must contain the RNA counts layer, `condition`, `KPMPID`, `SpecimenID`, `LibraryID`, and `cluster_immune_r0.4`.

The screen starts with reviewed Stage 24 immune clusters 0, 1, 5, 7, and 10. It retains cells with at least two detected T-panel genes (`CD3D`, `CD3E`, `TRAC`) or detection of `TRDC`, a `TRGC` gene, and `CD3D` or `CD3E`. This RNA-supported subset can omit T cells with low marker capture. γδ candidates outside the reviewed clusters are saved for follow-up. Cytotoxic marker expression is retained for review.

The workflow recalculates normalization, variable features, PCA, Louvain clusters and UMAP within the selected subset. It saves the Seurat object, cluster and condition UMAPs, a marker dot plot, per-cell coordinates, selection counts, and donor coverage. The default uses up to 30 PCs for neighbors and embedding, resolution 0.4, and seed 42. Use the marker plot and donor coverage to review cluster labels before comparing conditions.

## KPMP scRNA-seq audit

Inspect the original KPMP PREMIERE SC version 2 file and count captured cells, donors, specimens, and libraries by condition. Review missing identifiers and design conflicts before comparing groups. The audit reads metadata without loading the RNA expression matrix.

```sh
Rscript --vanilla scripts/01_kpmp_inspect_h5seurat.R "path/to/KPMP.h5seurat"
Rscript --vanilla scripts/01b_kpmp_scrna_audit.R "path/to/KPMP.h5seurat" results/kpmp/atlas_audit subclass.level.l1
```

The audit expects `condition`, `KPMPID`, `SpecimenID`, and `LibraryID`. The last argument selects the annotation or cluster column. When omitted, it uses `subclass.level.l1` if available. Check the original atlas label before selecting T/NK cells because a broad lymphoid annotation can also contain B and plasma cells.

For an existing reclustered T/NK object, export one row per cell. Replace `tnk` with the object in your R session and use the column that holds the reviewed cluster IDs in place of `new_cluster` if it has another name.

```r
dir.create("data", showWarnings = FALSE)
md <- tnk[[]]
fields <- c("condition", "KPMPID", "SpecimenID", "LibraryID", "new_cluster")
stopifnot(all(fields %in% names(md)))
write.csv(data.frame(cell = rownames(md), md[fields]),
          "data/kpmp_tnk_metadata.csv", row.names = FALSE)
```

```sh
Rscript --vanilla scripts/01b_kpmp_scrna_audit.R data/kpmp_tnk_metadata.csv results/kpmp/tnk_audit new_cluster
```

The output includes cohort and sample inventories, missingness and mapping checks, counts per donor and subgroup, and subgroup coverage. Coverage is calculated from donor-level counts within each condition and subgroup. The largest donor share is the largest donor count divided by the sum of donor-assigned cells. Cells with missing keys are reported in the missingness table. Cohort totals count all cells with a recorded condition, while the manifest and subgroup tables require their respective keys.

Use the cohort inventory to retain the original condition categories. Review T/NK annotations and donor representation before choosing groups for donor-level expression analysis. These summaries describe the cells captured in the input object.

## γδ T cell and epithelial follow-up

| Step | Input | Output |
| --- | --- | --- |
| Summarize γδ T candidates | Annotated KPMP Seurat `.rds` with raw RNA counts | Donor-level counts for three candidate definitions and `CD69`/`ITGAE` co-detection |
| Compare epithelial `CDH1` detection | The same annotated object | Within-donor differences against mature proximal tubule, cohort summaries, and a PNG figure |

### Running the follow-up locally

1. Open `Virtual-Kidney_T-cell.Rproj` in RStudio. Install `hdf5r` for the schema inspection and `SeuratObject` 5.x for the analyses. If your object uses classes from the full `Seurat` package, use the Seurat setup that produced it.
2. Check the metadata in your copy of the atlas. Use the RDS from your existing Seurat workflow, or save its annotated object with `saveRDS()`. Preserve the raw RNA counts so that a positive count can be used to define gene detection.
3. Copy `config/kpmp.example.R` to `config/kpmp.R`. Set the RDS path and the exact metadata column names and annotation labels from your object. Set `strict_t_labels` to the atlas T cell labels you reviewed for the strict γδ candidate rule. The example epithelial labels come from the earlier analysis and should be checked against the object's exact labels.
4. Run from the project root.

```sh
Rscript --vanilla scripts/02_kpmp_gdt_summary.R config/kpmp.R
Rscript --vanilla scripts/03_kpmp_epithelial_cdh1.R config/kpmp.R
```

## Definitions

- **γδ T candidates.** Start with annotated lymphoid cells and require detection of `TRDC`, either `TRGC1` or `TRGC2`, and either `CD3D` or `CD3E`. The second rule adds `TRDC` count ≥ 2. The third applies the reviewed T cell annotations on top of that rule. Each donor and candidate rule has its own denominator. A donor with zero candidates has a missing co-detection percentage.
- **Epithelial comparison.** Summarize `CDH1` detection in each configured mature epithelial group. Pair each group with mature proximal tubule within the same donor and cohort. The default minimum is 20 cells in each group. Report differences in percentage points and the number of paired donors.
- **Interpretation.** The RNA-based γδ assignments are candidates for lineage confirmation. The `CDH1` comparisons prioritize compartments for spatial follow-up. Tissue imaging can assess proximity, and functional evidence is needed to assess the contribution of adhesion.

The initial scripts cover Healthy Reference and CKD and focus on the mature epithelial comparison. Spatial, mouse recovery, and CellGemma analyses can be linked as those workflows are added. Keep source data and generated results in local or lab storage. The example config is tracked, and project-specific paths are stored in the ignored local config.

The schema inspector and analysis scripts were checked on synthetic HDF5 and Seurat objects using R 4.5.0, hdf5r 1.3.12, and SeuratObject 5.0.2. Those checks exercised legacy RNA assays, v5 RNA assays, and split counts layers.

Data source: [KPMP Kidney Tissue Atlas](https://atlas.kpmp.org/explorer/).
