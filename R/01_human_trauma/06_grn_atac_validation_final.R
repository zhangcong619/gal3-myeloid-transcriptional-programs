############################################################
# Result1_GRN_S100A9_CLU_ATAC_validation_v1.9.3_NO_GeneActivity.R
#
# Fix:
# GeneActivity() requires indexed fragment file.
# This version avoids GeneActivity and uses ATAC peak accessibility
# around candidate gene promoters.
#
# Donor-level RNA-ATAC validation.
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
})

RDS_FILE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/GSE295174_Result1_LGALS3_sender_processed.rds")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v1.9.3_GRN_S100A9_CLU_ATAC_promoter_validation")

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

genes <- c("GRN","S100A9","CLU","CTSD")

cat("==============================\n")
cat("Loading frozen object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

# restore barcode identity
rna_cells <- Cells(obj, assay="RNA")
rownames(obj@meta.data) <- rna_cells

meta <- obj@meta.data

cat("RNA barcode restored:", length(rna_cells), "\n")

############################################################
# RNA donor pseudobulk
############################################################

DefaultAssay(obj) <- "RNA"

rna <- GetAssayData(
  obj,
  assay="RNA",
  layer="data"
)

donors <- sort(unique(meta$SampleID))

rna_summary <- data.frame(SampleID=donors)

for(g in intersect(genes,rownames(rna))){
  rna_summary[[g]] <- sapply(
    donors,
    function(d){
      cells <- rownames(meta)[meta$SampleID==d]
      mean(as.numeric(rna[g,cells]),na.rm=TRUE)
    }
  )
}

############################################################
# ATAC promoter accessibility
############################################################

cat("==============================\n")
cat("ATAC promoter accessibility\n")
cat("==============================\n")

DefaultAssay(obj) <- "ATAC"

peaks <- granges(obj[["ATAC"]])

anno <- Annotation(obj[["ATAC"]])

if(is.null(anno)){
  stop("ATAC annotation missing")
}

candidate_rows <- data.frame()

for(g in genes){

  gene_anno <- anno[anno$gene_name==g]

  if(length(gene_anno)>0){

    promoter <- promoters(
      gene_anno,
      upstream=2000,
      downstream=2000
    )

    overlap <- findOverlaps(
      peaks,
      promoter
    )

    candidate_rows <- rbind(
      candidate_rows,
      data.frame(
        Gene=g,
        PeakIndex=unique(queryHits(overlap))
      )
    )
  }
}

candidate_rows <- unique(candidate_rows)

write.csv(
  candidate_rows,
  file.path(OUT,"candidate_promoter_peak_index.csv"),
  row.names=FALSE
)

peak_matrix <- GetAssayData(
  obj,
  assay="ATAC",
  layer="counts"
)

atac_summary <- data.frame(SampleID=donors)

for(g in genes){

  idx <- candidate_rows$PeakIndex[
    candidate_rows$Gene==g
  ]

  if(length(idx)>0){

    atac_summary[[g]] <- sapply(
      donors,
      function(d){

        cells <- rownames(meta)[meta$SampleID==d]

        mean(
          Matrix::colMeans(
            peak_matrix[idx,cells,drop=FALSE]
          ),
          na.rm=TRUE
        )
      }
    )
  }
}

############################################################
# RNA ATAC correlation
############################################################

donor <- merge(
  rna_summary,
  atac_summary,
  by="SampleID",
  suffixes=c("_RNA","_ATAC")
)

write.csv(
  donor,
  file.path(OUT,"candidate_RNA_ATAC_donor_level_matrix.csv"),
  row.names=FALSE
)

cor_table <- data.frame()

for(g in genes){

 r <- paste0(g,"_RNA")
 a <- paste0(g,"_ATAC")

 if(r %in% colnames(donor) && a %in% colnames(donor)){

  ok <- complete.cases(donor[,c(r,a)])

  if(sum(ok)>=4){

   ct <- cor.test(
     donor[[r]][ok],
     donor[[a]][ok],
     method="spearman"
   )

   cor_table <- rbind(
    cor_table,
    data.frame(
      Gene=g,
      rho=unname(ct$estimate),
      p=ct$p.value,
      n=sum(ok)
    )
   )
  }
 }
}

if(nrow(cor_table)>0){
 cor_table$FDR <- p.adjust(cor_table$p,"BH")
}

write.csv(
 cor_table,
 file.path(OUT,"candidate_RNA_ATAC_concordance.csv"),
 row.names=FALSE
)

cat("==============================\n")
cat("RESULT1 v1.9.3 COMPLETE\n")
cat("==============================\n")

print(cor_table)
cat("\nOutput:\n",OUT,"\n")

