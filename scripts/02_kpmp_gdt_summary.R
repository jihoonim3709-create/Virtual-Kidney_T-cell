source("scripts/kpmp_common.R")

project <- read_kpmp()
cfg <- project$config
metadata <- project$metadata
annotation <- normalize_labels(metadata$annotation)
strict_labels <- normalize_labels(cfg$strict_t_labels)
compartments <- normalize_labels(metadata$compartment)
lymphoid_labels <- normalize_labels(cfg$lymphoid_labels)
if (!length(strict_labels) || any(grepl("^replace_with_", strict_labels))) {
  stop("Set strict_t_labels to the reviewed fine T cell annotation labels.", call. = FALSE)
}
is_lymphoid <- compartments %in% lymphoid_labels
if (!any(is_lymphoid)) {
  stop("No lymphoid cells match the configured compartment labels.", call. = FALSE)
}
missing_labels <- setdiff(strict_labels, annotation[is_lymphoid])
if (length(missing_labels)) {
  stop("Reviewed T labels not found among lymphoid cells: ",
       paste(missing_labels, collapse = ", "), call. = FALSE)
}

lymphoid <- metadata[is_lymphoid, , drop = FALSE]
genes <- c("TRDC", "TRGC1", "TRGC2", "CD3D", "CD3E", "CD69", "ITGAE")
counts <- read_gene_counts(project$assay, genes, rownames(lymphoid))
broad <- counts["TRDC", ] > 0L &
  (counts["TRGC1", ] > 0L | counts["TRGC2", ] > 0L) &
  (counts["CD3D", ] > 0L | counts["CD3E", ] > 0L)
higher_count <- broad & counts["TRDC", ] >= 2L
rules <- list(
  broad = broad,
  trdc_at_least_2 = higher_count,
  reviewed_t_labels = higher_count & annotation[is_lymphoid] %in% strict_labels
)
double_positive <- counts["CD69", ] > 0L & counts["ITGAE", ] > 0L

donors <- unique(metadata[c("diagnosis", "donor")])
group <- lymphoid[c("diagnosis", "donor")]
by_donor <- lapply(names(rules), function(rule) {
  in_rule <- rules[[rule]]
  summed <- stats::aggregate(
    data.frame(n_lymphoid = rep(1L, nrow(lymphoid)), n_candidates = as.integer(in_rule),
               n_cd69_itgae_detected = as.integer(in_rule & double_positive)),
    by = group, FUN = sum
  )
  joined <- merge(donors, summed, by = c("diagnosis", "donor"), all.x = TRUE)
  count_fields <- c("n_lymphoid", "n_candidates", "n_cd69_itgae_detected")
  for (field in count_fields) {
    joined[[field]][is.na(joined[[field]])] <- 0L
  }
  joined$rule <- rule
  joined$co_detection_percent <- 100 * joined$n_cd69_itgae_detected /
    ifelse(joined$n_candidates > 0L, joined$n_candidates, NA_real_)
  joined
})
out <- file.path(cfg$output_dir, "gdt_candidates_by_donor.csv")
utils::write.csv(do.call(rbind, by_donor), out, row.names = FALSE)
message("Wrote ", out)
