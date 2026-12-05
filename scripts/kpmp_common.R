normalize_labels <- function(x) tolower(trimws(enc2utf8(as.character(x))))

read_kpmp <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L || !file.exists(args[[1L]])) {
    stop("Pass your local config as the only argument (see config/kpmp.example.R).", call. = FALSE)
  }
  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      utils::packageVersion("SeuratObject") < "5.0.0") {
    stop("Install SeuratObject 5.x before running this analysis.", call. = FALSE)
  }

  cfg <- dget(args[[1L]])
  if (any(grepl("^REPLACE_WITH_", cfg$columns)) || !file.exists(cfg$object_path)) {
    stop("Set the exact metadata columns and the annotated RDS path in the config.", call. = FALSE)
  }
  object <- readRDS(cfg$object_path)
  metadata <- object[[]]
  missing <- setdiff(unname(cfg$columns), colnames(metadata))
  if (length(missing)) {
    stop("Metadata columns not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  metadata <- metadata[, unname(cfg$columns), drop = FALSE]
  names(metadata) <- names(cfg$columns)
  metadata$diagnosis <- trimws(as.character(metadata$diagnosis))
  metadata$donor <- trimws(as.character(metadata$donor))
  missing <- setdiff(cfg$diagnoses, unique(metadata$diagnosis))
  if (length(missing)) {
    stop("Diagnosis labels not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  metadata <- metadata[metadata$diagnosis %in% cfg$diagnoses, , drop = FALSE]
  if (any(is.na(metadata$donor) | !nzchar(metadata$donor))) {
    stop("Selected disease groups contain cells with missing donor IDs.", call. = FALSE)
  }
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  list(config = cfg, metadata = metadata, assay = object[[cfg$assay]])
}

read_gene_counts <- function(assay, genes, cells) {
  layer_names <- SeuratObject::Layers(assay, search = NA)
  count_layers <- grep("^counts($|\\.)", layer_names, value = TRUE)
  if (!length(count_layers)) {
    stop("The configured assay has no raw counts layer.", call. = FALSE)
  }

  counts <- matrix(NA_real_, nrow = length(genes), ncol = length(cells),
                   dimnames = list(genes, cells))
  assigned <- rep(FALSE, length(cells))
  for (layer in count_layers) {
    in_layer <- which(cells %in% SeuratObject::Cells(assay, layer = layer))
    if (!length(in_layer)) next
    if (any(assigned[in_layer])) {
      stop("Overlapping raw counts layers. Resolve duplicate layers in the input object.", call. = FALSE)
    }
    missing <- setdiff(genes, SeuratObject::Features(assay, layer = layer))
    if (length(missing)) {
      stop("Genes missing in ", layer, ": ", paste(missing, collapse = ", "), call. = FALSE)
    }
    slice <- if (inherits(assay, "Assay")) {
      # Legacy LayerData drops dimensions when only one feature or cell is requested.
      SeuratObject::GetAssayData(assay, layer = layer)
    } else {
      SeuratObject::LayerData(assay, layer = layer, cells = cells[in_layer], features = genes)
    }
    counts[, in_layer] <- as.matrix(slice[genes, cells[in_layer], drop = FALSE])
    assigned[in_layer] <- TRUE
  }
  if (any(!assigned) || anyNA(counts) || any(!is.finite(counts) | counts < 0 | counts %% 1 != 0)) {
    stop("Requested cells must have complete, non-negative integer RNA counts.", call. = FALSE)
  }
  counts
}

count_rows <- function(metadata, keys) {
  columns <- metadata[stats::complete.cases(metadata[keys]), keys, drop = FALSE]
  if (!nrow(columns)) {
    columns$n_cells <- integer()
    return(columns)
  }
  stats::aggregate(list(n_cells = rep.int(1L, nrow(columns))), columns, sum)
}

summarize_groups <- function(counts) {
  if (!nrow(counts)) {
    return(data.frame(condition = character(), subgroup = character(), n_cells = integer(),
                      n_donors = integer(), n_donors_ge10 = integer(), n_donors_ge20 = integer(),
                      top_donor_share_pct = numeric()))
  }
  keys <- unique(counts[c("condition", "subgroup")])
  # There is exactly one row per donor within each condition and subgroup.
  summary <- lapply(seq_len(nrow(keys)), function(index) {
    select <- counts$condition == keys$condition[index] & counts$subgroup == keys$subgroup[index]
    n <- counts$n_cells[select]
    data.frame(keys[index, , drop = FALSE], n_cells = sum(n), n_donors = length(n),
               n_donors_ge10 = sum(n >= 10L), n_donors_ge20 = sum(n >= 20L),
               top_donor_share_pct = 100 * max(n) / sum(n))
  })
  do.call(rbind, summary)
}
