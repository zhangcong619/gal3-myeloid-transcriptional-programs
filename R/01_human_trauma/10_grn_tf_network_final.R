############################################################
# Result1_GRN_TF_regulatory_network_v2.3.R
#
# Result 1 - GRN-centered TF regulatory network
#
# Purpose:
# 1. Evaluate GRN-associated regulatory TF programmes
# 2. Test GRN relationship with:
#       SPI1 / CEBPB myeloid regulation
#       AP-1 family activity
# 3. Prepare GRN regulatory architecture evidence
#
# Biological hypothesis:
#
# Persistent TAMS programme
#          |
#          v
#   TF regulatory module
#          |
#          v
#        GRN
#          |
#          v
# Lysosomal adaptive programme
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

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

############################################################
# PATH
############################################################

RDS_FILE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/GSE295174_Result1_LGALS3_sender_processed.rds")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.3_GRN_TF_regulatory_network")

dir.create(
  OUT,
  recursive=TRUE,
  showWarnings=FALSE
)

############################################################
# Load object
############################################################

cat("==============================\n")
cat("Loading frozen object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

rna_cells <- Cells(obj, assay="RNA")
rownames(obj@meta.data) <- rna_cells

meta <- obj@meta.data

DefaultAssay(obj) <- "RNA"

rna <- GetAssayData(
  obj,
  assay="RNA",
  layer="data"
)

############################################################
# Extract GRN
############################################################

if(!"GRN" %in% rownames(rna)){
  stop("GRN not detected")
}

meta$GRN_expression <- as.numeric(
  rna["GRN",rownames(meta)]
)

############################################################
# TF modules
############################################################

cat("==============================\n")
cat("TF module scoring\n")
cat("==============================\n")

TF_modules <- list(

  SPI1_CEBPB_myeloid = c(
    "SPI1",
    "CEBPB",
    "FCER1G",
    "TYROBP",
    "CTSD"
  ),

  AP1_activity = c(
    "JUN",
    "JUNB",
    "FOS",
    "FOSB",
    "ATF3"
  ),

  inflammatory_TF = c(
    "NFKBIA",
    "REL",
    "RELA",
    "STAT3"
  ),

  lysosomal_regulation = c(
    "TFEB",
    "MITF",
    "CTSA",
    "CTSD",
    "LAMP1"
  )
)


for(m in names(TF_modules)){

  genes <- intersect(
    TF_modules[[m]],
    rownames(rna)
  )

  if(length(genes)>0){

    meta[[paste0(m,"_score")]] <-
      colMeans(
        rna[genes,,drop=FALSE],
        na.rm=TRUE
      )

  }
}

############################################################
# GRN-TF correlations
############################################################

cat("==============================\n")
cat("GRN-TF correlation\n")
cat("==============================\n")

corr <- data.frame()

score_cols <- grep(
  "_score$",
  colnames(meta),
  value=TRUE
)

for(s in score_cols){

  ct <- cor.test(
    meta$GRN_expression,
    meta[[s]],
    method="spearman"
  )

  corr <- rbind(
    corr,
    data.frame(
      Module=s,
      rho=unname(ct$estimate),
      p=ct$p.value,
      n=nrow(meta)
    )
  )
}

corr$FDR <- p.adjust(
  corr$p,
  method="BH"
)

write.csv(
  corr,
  file.path(
    OUT,
    "GRN_TF_module_correlation.csv"
  ),
  row.names=FALSE
)

############################################################
# GRN high / low TF state
############################################################

cat("==============================\n")
cat("GRN high low TF programme\n")
cat("==============================\n")

meta$GRN_state <- ifelse(
  meta$GRN_expression >= median(meta$GRN_expression,na.rm=TRUE),
  "GRN_high",
  "GRN_low"
)

summary <- data.frame()

for(s in score_cols){

  tmp <- aggregate(
    meta[[s]],
    by=list(
      GRN_state=meta$GRN_state
    ),
    FUN=mean
  )

  colnames(tmp) <- c(
    "GRN_state",
    "mean_score"
  )

  tmp$Module <- s

  summary <- rbind(
    summary,
    tmp
  )
}

write.csv(
  summary,
  file.path(
    OUT,
    "GRN_high_low_TF_module_summary.csv"
  ),
  row.names=FALSE
)

############################################################
# Finish
############################################################

cat("==============================\n")
cat("RESULT1 v2.3 COMPLETE\n")
cat("==============================\n")

print(corr)

cat("\nOutput:\n")
cat(OUT,"\n")

