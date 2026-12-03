############################################################
# Result1_LGALS3_functional_program_v1.6.3_ROBUST_FINAL.R
#
# Fix:
# 1. Avoid dplyr::select namespace conflict
# 2. Keep GSEA failure tolerant
# 3. Complete DEG / GO / Signature scoring workflow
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
options(stringsAsFactors = FALSE)

library(Seurat)
library(Signac)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)

BASE <- gal3_path("E:/AD3/Result 1/GSE295174")

RDS_FILE <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.4_LGALS3_state_transition",
  "GSE295174_LGALS3_state_transition_object.rds"
)

OUT <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.6.3_LGALS3_functional_program_FINAL"
)

dir.create(
  OUT,
  recursive=TRUE,
  showWarnings=FALSE
)

cat("==============================\n")
cat("Loading object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

DefaultAssay(obj) <- "RNA"

############################################################
# Restore barcode consistency
############################################################

rna_cells <- Cells(obj, assay="RNA")

if(!identical(rownames(obj@meta.data), rna_cells)){
  rownames(obj@meta.data) <- rna_cells
}


cat("==============================\n")
cat("Metadata audit\n")
cat("==============================\n")

print(table(obj$Group))
print(table(obj$LGALS3_state))


############################################################
# DEG
############################################################

cat("==============================\n")
cat("Running LGALS3-high vs LGALS3-low DEG\n")
cat("==============================\n")

Idents(obj) <- obj$LGALS3_state

deg <- FindMarkers(
  obj,
  ident.1="LGALS3_high",
  ident.2="LGALS3_low",
  assay="RNA",
  logfc.threshold=0,
  min.pct=0.1
)

deg$gene <- rownames(deg)

write.csv(
  deg,
  file.path(OUT,"LGALS3_high_vs_low_DEG.csv"),
  row.names=FALSE
)


############################################################
# GO enrichment
############################################################

cat("==============================\n")
cat("GO enrichment\n")
cat("==============================\n")

up_genes <- deg %>%
  filter(
    avg_log2FC > 0,
    p_val_adj < 0.05
  ) %>%
  pull(gene)

if(length(up_genes)>10){

  ego <- enrichGO(
    gene=up_genes,
    OrgDb=org.Hs.eg.db,
    keyType="SYMBOL",
    ont="BP",
    pAdjustMethod="BH",
    readable=TRUE
  )

  write.csv(
    as.data.frame(ego),
    file.path(OUT,"GO_BP_LGALS3_high_upregulated.csv"),
    row.names=FALSE
  )
}


############################################################
# Hallmark GSEA (failure tolerant)
############################################################

cat("==============================\n")
cat("Hallmark GSEA\n")
cat("==============================\n")


tryCatch({

  if(!requireNamespace("msigdbr", quietly=TRUE)){
    stop("msigdbr package unavailable")
  }

  library(msigdbr)

  msig <- msigdbr(
    species="Homo sapiens",
    category="H"
  )

  pathways <- split(
    msig$gene_symbol,
    msig$gs_name
  )

  gene_rank <- deg$avg_log2FC
  names(gene_rank) <- deg$gene

  gene_rank <- sort(
    gene_rank,
    decreasing=TRUE
  )

  gsea <- GSEA(
    geneList=gene_rank,
    TERM2GENE=pathways,
    pvalueCutoff=0.05
  )

  write.csv(
    as.data.frame(gsea),
    file.path(OUT,"GSEA_Hallmark_LGALS3_state.csv"),
    row.names=FALSE
  )

}, error=function(e){

  writeLines(
    paste("GSEA failed:",e$message),
    file.path(OUT,"GSEA_skipped_reason.txt")
  )

  cat("GSEA skipped:",e$message,"\n")

})


############################################################
# Signature scoring
############################################################

cat("==============================\n")
cat("Signature scoring\n")
cat("==============================\n")


MCSF_signature <- list(
  c(
    "CSF1R",
    "MS4A7",
    "LST1",
    "TYROBP",
    "FCER1G",
    "CTSS",
    "CTSB",
    "CSTA"
  )
)


AP1_signature <- list(
  c(
    "JUN",
    "JUNB",
    "FOS",
    "ATF3",
    "DUSP1"
  )
)


obj <- AddModuleScore(
  obj,
  features=MCSF_signature,
  name="MCSF_response"
)


obj <- AddModuleScore(
  obj,
  features=AP1_signature,
  name="AP1_program"
)


############################################################
# IMPORTANT:
# use base indexing to avoid select() conflict
############################################################

meta <- obj@meta.data

score_df <- meta[,c(
  "SampleID",
  "Group",
  "LGALS3_state",
  "MCSF_response1",
  "AP1_program1"
)]


write.csv(
  score_df,
  file.path(OUT,"LGALS3_signature_scores.csv"),
  row.names=FALSE
)


############################################################
# Summary
############################################################

summary_df <- score_df %>%
  group_by(LGALS3_state) %>%
  summarise(
    MCSF_mean=mean(MCSF_response1),
    AP1_mean=mean(AP1_program1),
    n=n(),
    .groups="drop"
  )


write.csv(
  summary_df,
  file.path(OUT,"LGALS3_signature_summary.csv"),
  row.names=FALSE
)


saveRDS(
  obj,
  file.path(OUT,"GSE295174_LGALS3_functional_program_object.rds")
)


cat("==============================\n")
cat("RESULT1 v1.6.3 ROBUST FINAL COMPLETED\n")
cat("==============================\n")

