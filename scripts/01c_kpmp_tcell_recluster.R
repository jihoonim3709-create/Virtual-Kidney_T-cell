# Recluster transcript-supported T cells from the reviewed KPMP Stage 24 immune object.
source("scripts/kpmp_common.R")

recluster_kpmp_tcells <- function(input_path, output_dir) {
  if (!file.exists(input_path)) stop("Stage 24 RDS not found: ", input_path, call. = FALSE)
  if (file.exists(output_dir)) stop("Choose a new output directory: ", output_dir, call. = FALSE)
  if (!requireNamespace("Seurat", quietly = TRUE) || utils::packageVersion("Seurat") < "5.0.0") {
    stop("Install Seurat 5 before running T-cell reclustering.", call. = FALSE)
  }

  immune <- readRDS(input_path)
  if (!inherits(immune, "Seurat")) stop("Expected a Stage 24 Seurat object.", call. = FALSE)
  metadata <- immune[[]]
  sample_fields <- c("condition", "KPMPID", "SpecimenID", "LibraryID")
  cluster_field <- "cluster_immune_r0.4"
  required <- c(sample_fields, cluster_field)
  missing <- setdiff(required, names(metadata))
  if (length(missing)) {
    stop("Stage 24 metadata columns not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  for (field in required) metadata[[field]] <- trimws(as.character(metadata[[field]]))
  if (anyNA(metadata[required]) || any(vapply(metadata[required], function(x) any(!nzchar(x)), logical(1)))) {
    stop("Resolve missing Stage 24 sample IDs or cluster labels before reclustering.", call. = FALSE)
  }

  core_clusters <- c("0", "1", "5", "7", "10")
  parent_cluster <- metadata[[cluster_field]]
  if (!all(core_clusters %in% parent_cluster)) {
    stop("Expected the reviewed Stage 24 immune clusters 0, 1, 5, 7 and 10.", call. = FALSE)
  }
  if (!"RNA" %in% names(immune@assays)) stop("The Stage 24 RNA assay is required.", call. = FALSE)
  assay <- immune[["RNA"]]
  layers <- SeuratObject::Layers(assay, search = NA)
  if (!identical(grep("^counts($|\\.)", layers, value = TRUE), "counts")) {
    stop("Expected a single RNA counts layer in the Stage 24 checkpoint.", call. = FALSE)
  }

  t_panel <- c("CD3D", "CD3E", "TRAC")
  required_genes <- c(t_panel, "TRDC")
  gamma_genes <- intersect(c("TRGC1", "TRGC2"), rownames(assay))
  if (!all(required_genes %in% rownames(assay)) || !length(gamma_genes)) {
    stop("The RNA assay needs CD3D, CD3E, TRAC, TRDC and at least one TRGC gene.", call. = FALSE)
  }
  message("Reviewing Stage 24 T-cell evidence from RNA counts.")
  detected <- read_gene_counts(assay, c(required_genes, gamma_genes), rownames(metadata)) > 0
  n_t_hits <- colSums(detected[t_panel, , drop = FALSE])
  gamma_candidate <- detected["TRDC", ] &
    colSums(detected[gamma_genes, , drop = FALSE]) >= 1L &
    colSums(detected[c("CD3D", "CD3E"), , drop = FALSE]) >= 1L
  in_core <- parent_cluster %in% core_clusters
  selected <- in_core & (n_t_hits >= 2L | gamma_candidate)

  selection <- stats::aggregate(
    data.frame(n_input = 1L, n_t_panel_ge2 = as.integer(n_t_hits >= 2L),
               n_gamma_candidates = as.integer(gamma_candidate), n_selected = as.integer(selected)),
    by = list(condition = metadata$condition, stage24_cluster = parent_cluster), FUN = sum
  )
  outside_core <- data.frame(cell = rownames(metadata)[!in_core & gamma_candidate],
                             metadata[!in_core & gamma_candidate, required, drop = FALSE],
                             row.names = NULL)
  if (sum(selected) < 20L) {
    stop("Fewer than 20 T-supported cells were found. Check the Stage 24 object and count layer.",
         call. = FALSE)
  }
  cells <- rownames(metadata)[selected]
  raw_counts <- if (inherits(assay, "Assay")) {
    SeuratObject::GetAssayData(assay, layer = "counts")
  } else {
    SeuratObject::LayerData(assay, layer = "counts", cells = cells)
  }
  counts <- raw_counts[, cells, drop = FALSE]
  selected_metadata <- metadata[cells, , drop = FALSE]
  selected_metadata$t_panel_genes_detected <- unname(n_t_hits[selected])
  selected_metadata$gamma_delta_candidate <- unname(gamma_candidate[selected])
  tcells <- SeuratObject::CreateSeuratObject(
    counts = counts, assay = "RNA", project = "KPMP_Tcells",
    meta.data = selected_metadata, min.cells = 0, min.features = 0
  )
  if (!identical(colnames(tcells), cells)) {
    stop("Cell IDs changed while creating the T-cell object.", call. = FALSE)
  }
  rm(immune, assay, raw_counts, counts, detected, metadata)
  invisible(gc())

  seed <- 42L
  set.seed(seed)
  message("Recalculating normalization, variable features and PCA in ", length(cells), " T cells.")
  tcells <- Seurat::NormalizeData(tcells, normalization.method = "LogNormalize", scale.factor = 10000)
  tcells <- Seurat::FindVariableFeatures(tcells, selection.method = "vst", nfeatures = 3000L)
  features <- SeuratObject::VariableFeatures(tcells)
  n_pcs <- min(50L, length(cells) - 1L, length(features) - 1L)
  if (n_pcs < 5L) stop("Too few variable features for PCA.", call. = FALSE)
  tcells <- Seurat::ScaleData(tcells, features = features, block.size = 100L)
  tcells <- Seurat::RunPCA(tcells, features = features, npcs = n_pcs, seed.use = seed, verbose = FALSE)
  dims <- seq_len(min(30L, ncol(SeuratObject::Embeddings(tcells, "pca"))))
  tcells <- Seurat::FindNeighbors(tcells, dims = dims, k.param = min(20L, length(cells) - 1L))
  tcells <- Seurat::FindClusters(tcells, resolution = 0.4, algorithm = 1L, random.seed = seed)
  tcells$new_cluster <- as.character(SeuratObject::Idents(tcells))
  tcells <- Seurat::RunUMAP(tcells, dims = dims, umap.method = "uwot", metric = "cosine",
                           n.neighbors = min(30L, length(cells) - 1L), min.dist = 0.3, seed.use = seed)

  parent_dir <- dirname(output_dir)
  dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".kpmp_tcells_", tmpdir = parent_dir)
  if (!dir.create(staging)) stop("Unable to create output staging directory.", call. = FALSE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)

  md <- tcells[[]]
  xy <- SeuratObject::Embeddings(tcells, "umap")
  if (!identical(rownames(xy), rownames(md)) || any(!is.finite(xy))) {
    stop("UMAP coordinates are missing or misaligned with cell IDs.", call. = FALSE)
  }
  colnames(xy) <- c("UMAP_1", "UMAP_2")
  coords <- data.frame(cell = rownames(md), xy, md[c(required, "new_cluster",
                       "t_panel_genes_detected", "gamma_delta_candidate")], row.names = NULL)
  groups <- data.frame(condition = md$condition, subgroup = md$new_cluster, KPMPID = md$KPMPID)
  by_donor <- count_rows(groups, c("condition", "subgroup", "KPMPID"))
  coverage <- summarize_groups(by_donor)
  stopifnot(sum(coverage$n_cells) == nrow(md))
  names(coverage)[names(coverage) == "subgroup"] <- "new_cluster"
  names(by_donor)[names(by_donor) == "subgroup"] <- "new_cluster"

  utils::write.csv(selection, file.path(staging, "tcell_selection_by_stage24_cluster.csv"), row.names = FALSE)
  utils::write.csv(outside_core, file.path(staging, "gamma_delta_candidates_outside_core.csv"), row.names = FALSE)
  utils::write.csv(coords, file.path(staging, "kpmp_tcell_umap.csv"), row.names = FALSE)
  utils::write.csv(by_donor, file.path(staging, "kpmp_tcell_cluster_donor_counts.csv"), row.names = FALSE)
  utils::write.csv(coverage, file.path(staging, "kpmp_tcell_cluster_donor_coverage.csv"), row.names = FALSE)
  saveRDS(tcells, file.path(staging, "kpmp_tcells_reclustered.rds"), compress = FALSE)

  for (field in c("new_cluster", "condition")) {
    plot <- Seurat::DimPlot(tcells, reduction = "umap", group.by = field,
                           label = field == "new_cluster", raster = FALSE, shuffle = TRUE, seed = seed)
    ggplot2::ggsave(file.path(staging, paste0("kpmp_tcell_umap_", field, ".png")),
                    plot, width = 8, height = 6, dpi = 240, bg = "white")
  }
  markers <- c(t_panel, "CD4", "CD8A", "CD8B", "CCR7", "IL7R", "FOXP3", "IL2RA",
               "TRDC", gamma_genes, "NKG7", "GNLY", "KLRD1", "CD69", "ITGAE", "ITGA1",
               "CXCR6", "ZNF683", "MKI67", "MS4A1", "LST1")
  dot <- Seurat::DotPlot(tcells, features = intersect(markers, rownames(tcells)),
                         group.by = "new_cluster") + Seurat::RotatedAxis()
  ggplot2::ggsave(file.path(staging, "kpmp_tcell_marker_dotplot.png"), dot,
                  width = 11, height = 6, dpi = 240, bg = "white")

  writeLines(c(paste("Input:", basename(input_path)),
               paste("Retained cells:", length(cells)),
               paste("Stage 24 core clusters:", paste(core_clusters, collapse = ", ")),
               paste("PCs used:", length(dims)), "Louvain resolution: 0.4", paste("Seed:", seed),
               "", capture.output(sessionInfo())), file.path(staging, "run_settings.txt"))
  if (file.exists(output_dir) || !file.rename(staging, output_dir)) {
    stop("Could not publish the results to ", output_dir, ". Choose a new directory.", call. = FALSE)
  }
  message("Wrote T-cell UMAP, marker review and donor summaries to ", output_dir, ".")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript --vanilla scripts/01c_kpmp_tcell_recluster.R <stage24.rds> <new-output-dir>",
       call. = FALSE)
}
recluster_kpmp_tcells(args[[1L]], args[[2L]])
