############################################################
# Result1_GRN_regulatory_architecture_integration_v2.6.R
#
# Purpose:
#   Integrate GRN enhancer motif architecture with:
#   - TF regulatory modules
#   - peak-level motif combinations
#   - composite regulatory ranking
#
# Inputs:
#   v2.5.5.1:
#     GRN_peak_TF_motif_matrix.csv
#     GRN_PWM_motif_summary.csv
#
# Output:
#   - enhancer regulatory ranking
#   - TF architecture summary
#
############################################################

rm(list=ls())
# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}
options(stringsAsFactors=FALSE)

############################################################
# PATH
############################################################

BASE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.5.5.1_GRN_motif_PWM_SCAN_FIX")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.6_GRN_regulatory_architecture_integration")

dir.create(
  OUT,
  recursive=TRUE,
  showWarnings=FALSE
)

############################################################
# Load motif matrix
############################################################

cat("==============================\n")
cat("Loading motif architecture\n")
cat("==============================\n")

peak_tf <- read.csv(
  file.path(
    BASE,
    "GRN_peak_TF_motif_matrix.csv"
  ),
  check.names=FALSE
)

summary_tf <- read.csv(
  file.path(
    BASE,
    "GRN_PWM_motif_summary.csv"
  ),
  check.names=FALSE
)


############################################################
# Define regulatory modules
############################################################

cat("==============================\n")
cat("Defining regulatory modules\n")
cat("==============================\n")


# Myeloid identity
peak_tf$SPI1_module <- peak_tf$SPI1

# Lysosomal adaptation
peak_tf$TFEB_MITF_module <-
  peak_tf$TFEB |
  peak_tf$MITF

# Adaptive myeloid response
peak_tf$CEBPB_module <-
  peak_tf$CEBPB

# Stress/AP1 response
peak_tf$AP1_module <-
  peak_tf$JUN |
  peak_tf$FOS


############################################################
# Composite regulatory score
############################################################

cat("==============================\n")
cat("Calculating enhancer regulatory score\n")
cat("==============================\n")


peak_tf$Myeloid_score <-
  as.numeric(peak_tf$SPI1)

peak_tf$Lysosomal_score <-
  as.numeric(peak_tf$TFEB) +
  as.numeric(peak_tf$MITF)

peak_tf$Adaptive_score <-
  as.numeric(peak_tf$CEBPB)

peak_tf$Stress_score <-
  as.numeric(peak_tf$JUN) +
  as.numeric(peak_tf$FOS)


peak_tf$Composite_GRN_score <-
  peak_tf$Myeloid_score +
  peak_tf$Lysosomal_score +
  peak_tf$Adaptive_score +
  peak_tf$Stress_score


peak_tf$Regulatory_rank <-
  rank(
    -peak_tf$Composite_GRN_score,
    ties.method="first"
  )


peak_tf <- peak_tf[
  order(
    peak_tf$Regulatory_rank
  ),
]


############################################################
# TF architecture summary
############################################################

cat("==============================\n")
cat("Generating TF architecture summary\n")
cat("==============================\n")


architecture <- data.frame(

  Module=c(
    "Myeloid_identity",
    "Lysosomal_adaptation",
    "Adaptive_response",
    "AP1_stress_response"
  ),

  TF=c(
    "SPI1",
    "TFEB/MITF",
    "CEBPB",
    "JUN/FOS"
  ),

  Positive_peaks=c(
    sum(peak_tf$SPI1),
    sum(peak_tf$TFEB | peak_tf$MITF),
    sum(peak_tf$CEBPB),
    sum(peak_tf$JUN | peak_tf$FOS)
  ),

  Fraction=c(
    mean(peak_tf$SPI1),
    mean(peak_tf$TFEB | peak_tf$MITF),
    mean(peak_tf$CEBPB),
    mean(peak_tf$JUN | peak_tf$FOS)
  )
)


############################################################
# Save
############################################################

write.csv(
  peak_tf,
  file.path(
    OUT,
    "GRN_enhancer_regulatory_ranking.csv"
  ),
  row.names=FALSE
)


write.csv(
  architecture,
  file.path(
    OUT,
    "GRN_regulatory_architecture_summary.csv"
  ),
  row.names=FALSE
)


cat("==============================\n")
cat("RESULT1 v2.6 COMPLETE\n")
cat("==============================\n")

print(architecture)

cat("\nTop regulatory enhancers:\n")
print(
  head(
    peak_tf,
    10
  )
)

cat("\nOutput:\n")
cat(OUT,"\n")

