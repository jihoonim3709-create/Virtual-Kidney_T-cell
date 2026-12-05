# Audit captured cells, sampling units, and donor coverage without loading RNA counts.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) {
  stop("Usage: Rscript --vanilla scripts/01b_kpmp_scrna_audit.R <h5seurat-or-metadata.csv> <output-dir> [group-column]",
       call. = FALSE)
}

read_metadata <- function(path, required, group_column) {
  if (!file.exists(path)) stop("Input not found: ", path, call. = FALSE)
  extension <- tolower(tools::file_ext(path))
  if (extension == "csv") {
    metadata <- utils::read.csv(path, colClasses = "character", check.names = FALSE,
                                na.strings = c("", "NA"))
  } else if (extension == "h5seurat") {
    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      stop("Install hdf5r to read metadata from h5Seurat.", call. = FALSE)
    }
    file <- hdf5r::H5File$new(path, mode = "r")
    on.exit(file$close_all(), add = TRUE)
    if (!all(c("cell.names", "meta.data") %in% file$ls()$name)) {
      stop("Expected cell.names and meta.data in this h5Seurat file.", call. = FALSE)
    }
    node <- file[["meta.data"]]
    if (inherits(node, "H5Group")) {
      fields <- node$ls()$name
      wanted <- intersect(unique(c(required, group_column)), fields)
      columns <- lapply(setNames(wanted, wanted), function(field) {
        column <- node[[field]]
        if (!inherits(column, "H5Group")) return(column[])
        if (!all(c("levels", "values") %in% column$ls()$name)) {
          stop("Unsupported metadata field in h5Seurat: ", field, call. = FALSE)
        }
        levels <- column[["levels"]][]
        codes <- column[["values"]][]
        if (any(!is.na(codes) & (codes < 1L | codes > length(levels)))) {
          stop("Invalid h5Seurat factor codes in ", field, call. = FALSE)
        }
        levels[codes]
      })
      if (length(columns) && any(lengths(columns) != file[["cell.names"]]$dims)) {
        stop("h5Seurat metadata columns must have one entry per cell.", call. = FALSE)
      }
      metadata <- as.data.frame(columns, check.names = FALSE)
    } else {
      metadata <- as.data.frame(node$read(), check.names = FALSE)
      if (nrow(metadata) != file[["cell.names"]]$dims) {
        stop("Expected one h5Seurat metadata row per cell.", call. = FALSE)
      }
    }
  } else {
    stop("Use an h5Seurat file or a one-row-per-cell metadata CSV.", call. = FALSE)
  }

  if (anyDuplicated(names(metadata))) stop("Metadata column names must be unique.", call. = FALSE)
  missing <- setdiff(required, names(metadata))
  if (length(missing)) {
    stop("Metadata columns not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!nrow(metadata)) stop("No cell metadata rows were found.", call. = FALSE)
  if ("cell" %in% names(metadata) &&
      (anyNA(metadata$cell) || any(!nzchar(trimws(metadata$cell))) || anyDuplicated(metadata$cell))) {
    stop("The cell column must contain unique, non-empty cell IDs.", call. = FALSE)
  }
  metadata[] <- lapply(metadata, function(column) {
    values <- trimws(as.character(column))
    values[!is.na(values) & !nzchar(values)] <- NA_character_
    values
  })
  metadata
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

flag_mapping <- function(metadata, key, context, check) {
  fields <- c(key, context)
  mappings <- unique(metadata[stats::complete.cases(metadata[fields]), fields, drop = FALSE])
  repeated <- unique(mappings[[key]][duplicated(mappings[[key]])])
  data.frame(check = rep(check, length(repeated)), id = repeated)
}

required <- c("condition", "KPMPID", "SpecimenID", "LibraryID")
requested_group <- length(args) == 3L
group_column <- if (requested_group) args[[3L]] else "subclass.level.l1"
metadata <- read_metadata(args[[1L]], required, group_column)
if (requested_group && !group_column %in% names(metadata)) {
  stop("Requested group column not found: ", group_column, call. = FALSE)
}
if (!group_column %in% names(metadata)) group_column <- NULL

fields <- unique(c(required, group_column))
missingness <- data.frame(
  field = fields,
  n_cells_missing = vapply(metadata[fields], function(x) sum(is.na(x)), integer(1L)),
  n_cells_total = nrow(metadata)
)
manifest <- count_rows(metadata, required)
mapping_issues <- rbind(
  flag_mapping(metadata, "KPMPID", "condition", "donor_in_multiple_conditions"),
  flag_mapping(metadata, "SpecimenID", "KPMPID", "specimen_in_multiple_donors"),
  flag_mapping(metadata, "LibraryID", c("KPMPID", "SpecimenID"), "library_in_multiple_specimens")
)
conditions <- sort(unique(metadata$condition[!is.na(metadata$condition)]))
inventory <- data.frame(
  condition = conditions,
  n_cells = integer(length(conditions)),
  n_donors = integer(length(conditions)),
  n_specimens = integer(length(conditions)),
  n_libraries = integer(length(conditions)),
  n_cells_complete_design = integer(length(conditions))
)
for (i in seq_along(conditions)) {
  rows <- which(metadata$condition == conditions[i])
  part <- metadata[rows, required, drop = FALSE]
  inventory$n_cells[i] <- nrow(part)
  inventory$n_donors[i] <- length(unique(stats::na.omit(part$KPMPID)))
  inventory$n_specimens[i] <- length(unique(stats::na.omit(part$SpecimenID)))
  inventory$n_libraries[i] <- length(unique(stats::na.omit(part$LibraryID)))
  inventory$n_cells_complete_design[i] <- sum(stats::complete.cases(part))
}

output_dir <- args[[2L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
subgroup <- if (is.null(group_column)) rep(NA_character_, nrow(metadata)) else metadata[[group_column]]
groups <- data.frame(condition = metadata$condition, subgroup = subgroup, KPMPID = metadata$KPMPID)
by_donor <- count_rows(groups, c("condition", "subgroup", "KPMPID"))
coverage <- summarize_groups(by_donor)
if (is.null(group_column)) group_column <- NA_character_
by_donor$group_column <- rep(group_column, nrow(by_donor))
coverage$group_column <- rep(group_column, nrow(coverage))
tables <- list(kpmp_cohort_inventory = inventory, kpmp_metadata_missingness = missingness,
               kpmp_sample_manifest = manifest, kpmp_design_issues = mapping_issues,
               kpmp_subgroup_donor_counts = by_donor, kpmp_subgroup_donor_coverage = coverage)
for (name in names(tables)) {
  utils::write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
}
message("Audited ", nrow(metadata), " cells. Wrote ", length(tables), " tables to ", output_dir, ".")
