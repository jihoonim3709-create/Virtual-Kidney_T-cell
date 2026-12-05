# Virtual Kidney T Cell

Reproducible analyses of kidney T cell states and their tissue niches. The first workflow uses KPMP single-cell RNA-seq to summarize putative γδ T cells across donors and prioritize tubular epithelial compartments for spatial follow-up.

## First workflow

| Step | Input | Output |
| --- | --- | --- |
| Inspect the h5Seurat schema | KPMP PREMIERE SC version 2 `.h5seurat` | Available metadata fields and assay structure |
| Summarize γδ T candidates | Annotated KPMP Seurat `.rds` with raw RNA counts | Donor-level counts for three candidate definitions and `CD69`/`ITGAE` co-detection |
| Compare epithelial `CDH1` detection | The same annotated object | Within-donor differences against mature proximal tubule, cohort summaries, and a PNG figure |

## Running locally

1. Open `Virtual-Kidney_T-cell.Rproj` in RStudio. Install `hdf5r` for the schema inspection and `SeuratObject` 5.x for the analyses. If your object uses classes from the full `Seurat` package, use the Seurat setup that produced it.
2. Check the metadata in your copy of the atlas. Use the RDS from your existing Seurat workflow, or save its annotated object with `saveRDS()`. Preserve the raw RNA counts so that a positive count can be used to define gene detection.
3. Copy `config/kpmp.example.R` to `config/kpmp.R`. Set the RDS path and the exact metadata column names and annotation labels from your object. Set `strict_t_labels` to the atlas T cell labels you reviewed for the strict γδ candidate rule. The example epithelial labels come from the earlier analysis and should be checked against the object's exact labels.
4. Run from the project root.

```sh
Rscript --vanilla scripts/01_kpmp_inspect_h5seurat.R "path/to/KPMP.h5seurat"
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
