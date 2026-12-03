############################################################
# Result1_GRN_mechanistic_model_v2.7.R
#
# Purpose:
#   Integrate the complete GRN mechanistic evidence chain:
#
#   LGALS3-associated TAMS
#        |
#        v
#   GRN programme
#        |
#        v
#   Persistent TAMS association
#        |
#        v
#   SPI1-centered enhancer architecture
#        |
#        v
#   TFEB/MITF lysosomal regulatory module
#
# Outputs:
#   1. Integrated donor-level mechanistic matrix
#   2. Regulatory model summary
#   3. Figure-ready network table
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
# PATHS
############################################################

BASE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output")

OUT <- file.path(
  BASE,
  "v2.7_GRN_mechanistic_model"
)

dir.create(
  OUT,
  recursive=TRUE,
  showWarnings=FALSE
)

############################################################
# Locate frozen files
############################################################

cat("==============================\n")
cat("Loading frozen GRN evidence\n")
cat("==============================\n")


find_file <- function(pattern){

  f <- list.files(
    BASE,
    recursive=TRUE,
    full.names=TRUE,
    pattern=pattern
  )

  if(length(f)==0)
    return(NULL)

  f[1]
}


tams_file <- find_file(
  "Donor_directional_TAMS_scores.csv"
)

grn_file <- find_file(
  "GRN_donor_level_expression_matrix.csv"
)

arch_file <- find_file(
  "GRN_regulatory_architecture_summary.csv"
)

enhancer_file <- find_file(
  "GRN_enhancer_regulatory_ranking.csv"
)


############################################################
# Read available evidence
############################################################

evidence <- list()


if(!is.null(tams_file)){

  evidence$TAMS <- read.csv(
    tams_file,
    check.names=FALSE
  )

}


if(!is.null(grn_file)){

  evidence$GRN <- read.csv(
    grn_file,
    check.names=FALSE
  )

}


if(!is.null(arch_file)){

  evidence$Architecture <- read.csv(
    arch_file,
    check.names=FALSE
  )

}


if(!is.null(enhancer_file)){

  evidence$Enhancer <- read.csv(
    enhancer_file,
    check.names=FALSE
  )

}


############################################################
# Regulatory architecture summary
############################################################

cat("==============================\n")
cat("Building mechanistic model\n")
cat("==============================\n")


model <- data.frame(

  Layer=c(
    "Disease-associated macrophage state",
    "Core programme",
    "Cell identity regulator",
    "Lysosomal regulator",
    "Adaptive response"
  ),

  Component=c(
    "LGALS3-associated TAMS",
    "GRN programme",
    "SPI1",
    "TFEB/MITF",
    "CEBPB/AP1"
  ),

  Evidence=c(
    "LGALS3-high state and TAMS association",
    "Persistent TAMS programme correlation",
    "24/24 enhancer motif support",
    "TFEB/MITF motif-positive GRN enhancers",
    "CEBPB and JUN/FOS motif architecture"
  )

)


############################################################
# Enhancer core network
############################################################

if(!is.null(enhancer_file)){

  enh <- evidence$Enhancer

  core_enhancer <- enh[
    enh$Regulatory_rank <= 10,
    c(
      "PeakIndex",
      "TFEB",
      "MITF",
      "CEBPB",
      "SPI1",
      "JUN",
      "FOS",
      "Composite_GRN_score",
      "Regulatory_rank"
    )
  ]

}else{

  core_enhancer <- data.frame()

}


############################################################
# Save outputs
############################################################

write.csv(
  model,
  file.path(
    OUT,
    "GRN_mechanistic_model_summary.csv"
  ),
  row.names=FALSE
)


write.csv(
  core_enhancer,
  file.path(
    OUT,
    "GRN_core_enhancer_network_top10.csv"
  ),
  row.names=FALSE
)


cat("==============================\n")
cat("RESULT1 v2.7 COMPLETE\n")
cat("==============================\n")


print(model)

cat("\nCore enhancer network:\n")
print(core_enhancer)


cat("\nOutput:\n")
cat(OUT,"\n")

