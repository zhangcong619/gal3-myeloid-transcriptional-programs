############################################################
# Result1_GRN_TF_target_axis_v2.4.R
#
# Result 1 - GRN TF-target axis validation
#
# Purpose:
# 1. Test GRN relationship with individual TF candidates:
#       SPI1
#       CEBPB
# 2. Integrate GRN-associated distal ATAC peaks
# 3. Prepare evidence for:
#
# SPI1/CEBPB regulatory axis
#              |
#              v
#             GRN
#              |
#              v
# Persistent TAMS lysosomal programme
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

ATAC_FILE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v1.9.4_GRN_S100A9_CLU_ATAC_enhancer/candidate_distal_peak_mapping.csv")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.4_GRN_TF_target_axis")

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
# Extract genes
############################################################

target_genes <- c(
  "GRN",
  "SPI1",
  "CEBPB",
  "LGALS3",
  "CTSD"
)

for(g in target_genes){

  if(g %in% rownames(rna)){

    meta[[paste0(g,"_expression")]] <-
      as.numeric(
        rna[g, rownames(meta)]
      )

  }

}

############################################################
# Single gene correlation
############################################################

cat("==============================\n")
cat("GRN target axis correlation\n")
cat("==============================\n")

corr <- data.frame()

for(tf in c(
  "SPI1_expression",
  "CEBPB_expression",
  "CTSD_expression",
  "LGALS3_expression"
)){

  if(tf %in% colnames(meta)){

    ct <- cor.test(
      meta$GRN_expression,
      meta[[tf]],
      method="spearman"
    )

    corr <- rbind(
      corr,
      data.frame(
        Gene=tf,
        rho=unname(ct$estimate),
        p=ct$p.value,
        n=nrow(meta)
      )
    )

  }

}

corr$FDR <- p.adjust(
  corr$p,
  method="BH"
)

write.csv(
  corr,
  file.path(
    OUT,
    "GRN_single_gene_TF_target_correlation.csv"
  ),
  row.names=FALSE
)

############################################################
# GRN high low comparison
############################################################

cat("==============================\n")
cat("GRN high low target axis\n")
cat("==============================\n")

meta$GRN_state <- ifelse(
  meta$GRN_expression >= median(meta$GRN_expression,na.rm=TRUE),
  "GRN_high",
  "GRN_low"
)

summary <- data.frame()

for(g in target_genes){

  col <- paste0(g,"_expression")

  if(col %in% colnames(meta)){

    tmp <- aggregate(
      meta[[col]],
      by=list(
        GRN_state=meta$GRN_state
      ),
      FUN=mean
    )

    colnames(tmp) <- c(
      "GRN_state",
      "mean_expression"
    )

    tmp$Gene <- g

    summary <- rbind(
      summary,
      tmp
    )
  }
}

write.csv(
  summary,
  file.path(
    OUT,
    "GRN_high_low_target_summary.csv"
  ),
  row.names=FALSE
)

############################################################
# ATAC peak extraction
############################################################

cat("==============================\n")
cat("GRN distal peak extraction\n")
cat("==============================\n")

if(file.exists(ATAC_FILE)){

  peaks <- read.csv(
    ATAC_FILE,
    check.names=FALSE
  )

  if("Gene" %in% colnames(peaks)){

    grn_peaks <- peaks[
      peaks$Gene=="GRN",
      ]

    write.csv(
      grn_peaks,
      file.path(
        OUT,
        "GRN_distal_peak_candidates.csv"
      ),
      row.names=FALSE
    )

  }

}

############################################################
# Finish
############################################################

cat("==============================\n")
cat("RESULT1 v2.4 COMPLETE\n")
cat("==============================\n")

print(corr)

cat("\nOutput:\n")
cat(OUT,"\n")

