# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3 Phase0 donor identity freeze
# GSE295174 DOGMA-seq
############################################################

library(readr)
library(dplyr)

PROJECT_DIR <- gal3_path("E:/AD3/Result 1")
GEO_DIR <- file.path(PROJECT_DIR, "GSE295174")

DONOR_MAP <- file.path(
  GEO_DIR,
  "GSE295174_manual_donor_map_verified_v1.csv"
)

cat("\n=====================================\n")
cat("Loading frozen donor map\n")
cat("=====================================\n")

if (!file.exists(DONOR_MAP)) {
  stop("Frozen donor map not found: ", DONOR_MAP)
}

donor_map <- read_csv(
  DONOR_MAP,
  show_col_types = FALSE
)

required_cols <- c(
  "donor_raw",
  "donor_id",
  "group",
  "batch"
)

if (!all(required_cols %in% colnames(donor_map))) {
  stop("Missing required freeze columns")
}

patient_level <- donor_map %>%
  distinct(donor_id, group, batch)

group_audit <- patient_level %>%
  count(group)

print(group_audit)

expected <- data.frame(
  group = c("HC","FR","SR"),
  n = c(4,8,8)
)

if (!all(group_audit$group %in% expected$group)) {
  stop("Unexpected group detected")
}

AUDIT_DIR <- file.path(
  PROJECT_DIR,
  "Result1_phase0_freeze"
)

dir.create(
  AUDIT_DIR,
  showWarnings = FALSE
)

write_tsv(
  donor_map,
  file.path(
    AUDIT_DIR,
    "GSE295174_donor_identity_freeze.tsv"
  )
)

write_tsv(
  group_audit,
  file.path(
    AUDIT_DIR,
    "GSE295174_group_count_audit.tsv"
  )
)

cat("\n=====================================\n")
cat("DONOR FREEZE COMPLETE\n")
cat("=====================================\n")

