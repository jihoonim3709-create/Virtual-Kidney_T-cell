# Inspect the h5Seurat schema without loading the expression matrix.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript --vanilla scripts/01_kpmp_inspect_h5seurat.R <input.h5seurat>", call. = FALSE)
}

inspect_kpmp_h5seurat <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Install hdf5r with install.packages('hdf5r') and rerun.", call. = FALSE)
  }

  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  required <- c("cell.names", "meta.data", "assays")
  missing <- setdiff(required, h5$ls()$name)
  if (length(missing) > 0L) {
    stop("Missing h5Seurat entries: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  cat("\n[File]\n")
  cat("File:", basename(path), "\n")
  cat("Size (GiB):", round(file.info(path)$size / 1024^3, 2), "\n")
  cat("Cells in file:", h5[["cell.names"]]$dims, "\n")
  attributes_to_print <- intersect(c("version", "active.assay"), hdf5r::h5attr_names(h5))
  for (attribute in attributes_to_print) {
    cat(attribute, "=", hdf5r::h5attr(h5, attribute), "\n")
  }

  cat("\n[Metadata columns]\n")
  metadata <- h5[["meta.data"]]
  if (inherits(metadata, "H5Group")) {
    columns <- setdiff(metadata$ls()$name, "row.names")
  } else {
    datatype <- metadata$get_type()
    if (!inherits(datatype, "H5T_COMPOUND")) {
      stop("Unsupported metadata representation in /meta.data.", call. = FALSE)
    }
    columns <- datatype$get_cpd_labels()
  }
  cat(paste(columns, collapse = ", "), "\n")

  candidates <- list(
    donor = "donor|participant|patient|subject|individual|kpmp[._ ]?id",
    specimen_or_library = "specimen|sample|biopsy|library|orig[._]?ident",
    diagnosis = "diagnos|disease|condition|cohort|phenotype|group",
    cell_annotation = "cell[._]?type|cell[._]?state|annotat|label|subtype|cluster|ident|predicted",
    assay_or_batch = "batch|assay|platform|technolog|prep|modality|method|source"
  )
  cat("\n[Candidate metadata fields]\n")
  for (role in names(candidates)) {
    matches <- grep(candidates[[role]], columns, value = TRUE, ignore.case = TRUE)
    cat(role, "=", if (length(matches)) paste(matches, collapse = ", ") else "(none)", "\n")
  }

  cat("\n[Assays and counts entries]\n")
  assays <- h5[["assays"]]
  for (assay_name in assays$ls()$name) {
    assay <- assays[[assay_name]]
    if (!inherits(assay, "H5Group")) {
      next
    }
    cat("\n/assays/", assay_name, "\n", sep = "")
    print(assay$ls(), row.names = FALSE)
    if (assay$exists("counts") && inherits(assay[["counts"]], "H5Group")) {
      cat("counts group entries:\n")
      print(assay[["counts"]]$ls(), row.names = FALSE)
    }
    if (assay$exists("layers") && inherits(assay[["layers"]], "H5Group")) {
      cat("layers group entries:\n")
      print(assay[["layers"]]$ls(), row.names = FALSE)
    }
  }
  invisible(NULL)
}

inspect_kpmp_h5seurat(args[[1L]])
