source("scripts/kpmp_common.R")

project <- read_kpmp()
cfg <- project$config
metadata <- project$metadata
groups <- cfg$epithelial_groups
if (!"PT" %in% names(groups) || length(groups) < 2L ||
    anyDuplicated(names(groups)) || any(lengths(groups) == 0L)) {
  stop("Configure a PT reference and at least one epithelial comparison group.", call. = FALSE)
}
minimum <- cfg$min_epithelial_cells
if (length(minimum) != 1L || is.na(minimum) || minimum < 1L || minimum %% 1 != 0) {
  stop("min_epithelial_cells must be a positive integer.", call. = FALSE)
}
labels <- normalize_labels(unlist(groups, use.names = FALSE))
if (anyDuplicated(labels)) {
  stop("An epithelial annotation may belong to only one comparison group.", call. = FALSE)
}

cell_groups <- rep(names(groups), lengths(groups))
group <- cell_groups[match(normalize_labels(metadata$annotation), labels)]
keep <- !is.na(group)
missing <- setdiff(names(groups), unique(group[keep]))
if (length(missing)) {
  stop("No cells matched these configured groups: ", paste(missing, collapse = ", "), call. = FALSE)
}

epithelium <- metadata[keep, c("diagnosis", "donor"), drop = FALSE]
epithelium$segment <- group[keep]
counts <- read_gene_counts(project$assay, "CDH1", rownames(epithelium))
summaries <- stats::aggregate(
  data.frame(n_cells = rep(1L, nrow(epithelium)), n_detected = as.integer(counts["CDH1", ] > 0L)),
  by = epithelium, FUN = sum
)
summaries$detection_percent <- 100 * summaries$n_detected / summaries$n_cells

eligible <- summaries[summaries$n_cells >= minimum, ]
pt <- eligible[eligible$segment == "PT", c("diagnosis", "donor", "n_cells", "detection_percent")]
names(pt)[3:4] <- c("n_pt_cells", "pt_detection_percent")
pairs <- merge(eligible[eligible$segment != "PT", ], pt, by = c("diagnosis", "donor"))
pairs$delta_pp <- pairs$detection_percent - pairs$pt_detection_percent

cohort <- expand.grid(diagnosis = cfg$diagnoses, segment = setdiff(names(groups), "PT"),
                      stringsAsFactors = FALSE)
cohort$n_paired_donors <- 0L
cohort$median_delta_pp <- NA_real_
cohort$n_donors_above_pt <- 0L
for (row in seq_len(nrow(cohort))) {
  delta <- pairs$delta_pp[pairs$diagnosis == cohort$diagnosis[row] &
                           pairs$segment == cohort$segment[row]]
  cohort$n_paired_donors[row] <- length(delta)
  cohort$median_delta_pp[row] <- stats::median(delta)
  cohort$n_donors_above_pt[row] <- sum(delta > 0)
}

utils::write.csv(summaries, file.path(cfg$output_dir, "cdh1_detection_by_donor.csv"), row.names = FALSE)
utils::write.csv(pairs, file.path(cfg$output_dir, "cdh1_paired_vs_pt.csv"), row.names = FALSE)
utils::write.csv(cohort, file.path(cfg$output_dir, "cdh1_paired_cohort_summary.csv"), row.names = FALSE)

figure_path <- file.path(cfg$output_dir, "cdh1_paired_vs_pt.png")
render_plot <- function() {
  grDevices::png(figure_path, width = 1600, height = 1100, res = 160)
  on.exit(grDevices::dev.off(), add = TRUE)
  if (nrow(pairs) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No segment and PT pairs met the cell threshold.")
    return(invisible(NULL))
  }

  graphics::par(mfrow = c(length(cfg$diagnoses), 1L), mar = c(5, 5, 3, 1))
  limits <- range(c(0, pairs$delta_pp))
  if (diff(limits) == 0) limits <- c(-1, 1)
  for (diagnosis in cfg$diagnoses) {
    current <- cohort[cohort$diagnosis == diagnosis, ]
    values <- pairs[pairs$diagnosis == diagnosis, ]
    segments <- current$segment
    labels <- paste0(segments, "\n(n = ", current$n_paired_donors, ")")
    graphics::plot(
      NA_real_, NA_real_, type = "n", xlim = c(0.5, length(segments) + 0.5),
      ylim = limits, xaxt = "n", xlab = "", ylab = "CDH1 detection vs. PT (pp)",
      main = diagnosis
    )
    graphics::axis(1, at = seq_along(segments), labels = labels)
    graphics::abline(h = 0, lty = 2, col = "gray50")
    for (index in seq_along(segments)) {
      delta <- values$delta_pp[values$segment == segments[index]]
      if (!length(delta)) next
      sorted <- sort(delta)
      offset <- if (length(sorted) == 1L) 0 else seq(-0.18, 0.18, length.out = length(sorted))
      graphics::points(index + offset, sorted, col = "#24689A", pch = 16)
      middle <- current$median_delta_pp[index]
      graphics::segments(index - 0.24, middle, index + 0.24, middle, lwd = 2)
    }
  }
}
render_plot()
message("Wrote CDH1 tables and figure to ", cfg$output_dir)
