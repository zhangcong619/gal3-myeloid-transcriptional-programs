############################################################
# Result1_GRN_S100A9_CLU_ATAC_enhancer_v1.9.4.R
#
# Purpose:
# Distal ATAC regulatory validation for frozen candidates:
# GRN / S100A9 / CLU / CTSD
#
# Strategy:
#   candidate gene
#       |
#       | +/- 100 kb
#       |
#   accessible ATAC peaks
#       |
#       |
#   donor-level peak accessibility
#       |
#       |
#   RNA-peak correlation
#
# Biological unit: donor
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
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
})

RDS_FILE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/GSE295174_Result1_LGALS3_sender_processed.rds")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v1.9.4_GRN_S100A9_CLU_ATAC_enhancer")

dir.create(
  OUT,
  recursive=TRUE,
  showWarnings=FALSE
)

genes <- c(
  "GRN",
  "S100A9",
  "CLU",
  "CTSD"
)

WINDOW <- 100000

cat("==============================\n")
cat("Loading frozen object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

############################################################
# Restore barcode identity
############################################################

rna_cells <- Cells(obj, assay="RNA")

rownames(obj@meta.data) <- rna_cells

meta <- obj@meta.data

cat("RNA barcode restored:", length(rna_cells), "\n")

############################################################
# RNA donor pseudobulk
############################################################

cat("==============================\n")
cat("RNA donor pseudobulk\n")
cat("==============================\n")

DefaultAssay(obj) <- "RNA"

rna <- GetAssayData(
  obj,
  assay="RNA",
  layer="data"
)

donors <- sort(unique(meta$SampleID))

rna_summary <- data.frame(
  SampleID=donors
)

for(g in intersect(genes, rownames(rna))){

  rna_summary[[g]] <- sapply(
    donors,
    function(d){

      cells <- rownames(meta)[meta$SampleID==d]

      mean(
        as.numeric(rna[g,cells]),
        na.rm=TRUE
      )
    }
  )
}

############################################################
# ATAC peak extraction
############################################################

cat("==============================\n")
cat("ATAC enhancer peak search\n")
cat("==============================\n")

DefaultAssay(obj) <- "ATAC"

peaks <- granges(obj[["ATAC"]])

anno <- Annotation(obj[["ATAC"]])

if(is.null(anno)){
  stop("ATAC annotation missing")
}

peak_gene_map <- data.frame()

for(g in genes){

  gene_region <- anno[anno$gene_name==g]

  if(length(gene_region)>0){

    region <- resize(
      gene_region,
      width=1,
      fix="center"
    )

    region100k <- resize(
      region,
      width=WINDOW*2,
      fix="center"
    )

    hits <- findOverlaps(
      peaks,
      region100k
    )

    if(length(hits)>0){

      peak_gene_map <- rbind(
        peak_gene_map,
        data.frame(
          Gene=g,
          PeakIndex=unique(queryHits(hits))
        )
      )
    }
  }
}

peak_gene_map <- unique(peak_gene_map)

write.csv(
  peak_gene_map,
  file.path(
    OUT,
    "candidate_distal_peak_mapping.csv"
  ),
  row.names=FALSE
)

cat(
  "Mapped peaks:",
  nrow(peak_gene_map),
  "\n"
)

############################################################
# Donor peak accessibility
############################################################

atac_counts <- GetAssayData(
  obj,
  assay="ATAC",
  layer="counts"
)

peak_summary <- data.frame(
  SampleID=donors
)

peak_results <- data.frame()

for(i in seq_len(nrow(peak_gene_map))){

  g <- peak_gene_map$Gene[i]
  p <- peak_gene_map$PeakIndex[i]

  peak_values <- sapply(
    donors,
    function(d){

      cells <- rownames(meta)[meta$SampleID==d]

      mean(
        as.numeric(
          atac_counts[p,cells]
        ),
        na.rm=TRUE
      )
    }
  )

  rna_col <- g

  if(rna_col %in% colnames(rna_summary)){

    ct <- cor.test(
      peak_values,
      rna_summary[[rna_col]],
      method="spearman"
    )

    peak_results <- rbind(
      peak_results,
      data.frame(
        Gene=g,
        PeakIndex=p,
        rho=unname(ct$estimate),
        p=ct$p.value
      )
    )
  }
}

if(nrow(peak_results)>0){

  peak_results$FDR <- p.adjust(
    peak_results$p,
    method="BH"
  )
}

write.csv(
  peak_results,
  file.path(
    OUT,
    "candidate_distal_peak_RNA_correlation.csv"
  ),
  row.names=FALSE
)

############################################################
# Summary
############################################################

cat("==============================\n")
cat("RESULT1 v1.9.4 COMPLETE\n")
cat("==============================\n")

if(nrow(peak_results)>0){

  print(
    head(
      peak_results[
        order(
          peak_results$FDR
        ),
      ],
      20
    )
  )
}

cat("\nOutput:\n")
cat(OUT,"\n")

