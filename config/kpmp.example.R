# Copy to kpmp.R and replace the column names and labels with those in your object.
# Use / in Windows paths as well. Supply an annotated RDS with raw RNA counts.
list(
  object_path = "data/kpmp_annotated.rds",
  output_dir = "results/kpmp",
  assay = "RNA",
  columns = c(
    donor = "KPMPID",
    diagnosis = "REPLACE_WITH_DIAGNOSIS_COLUMN",
    compartment = "REPLACE_WITH_COMPARTMENT_COLUMN",
    annotation = "REPLACE_WITH_FINE_ANNOTATION_COLUMN"
  ),
  diagnoses = c("Healthy Reference Tissue", "Chronic Kidney Disease"),
  lymphoid_labels = "Lymphoid",
  strict_t_labels = "REPLACE_WITH_REVIEWED_T_CELL_LABELS",
  min_epithelial_cells = 20L,
  epithelial_groups = list(
    PT = c("PT-S1/S2", "PT-S2/S3"),
    `CNT-PC` = "CNT-PC",
    `CCD-PC` = "CCD-PC",
    `OMCD-PC` = "OMCD-PC",
    `IC-A` = "IC-A",
    `IC-B` = "IC-B"
  )
)
