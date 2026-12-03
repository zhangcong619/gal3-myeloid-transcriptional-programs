############################################################
# SCI3_Result2_GSE211119_bulkRNA_pipeline_v2.1.3_PCA_VARIANCE_FIX.R
#
# Fix:
# prcomp error:
# "cannot rescale a constant/zero variance column"
#
# Cause:
# vst matrix contains genes with zero variance.
# Remove zero-variance genes before PCA.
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

library(DESeq2)
library(ggplot2)
library(dplyr)

BASE <- gal3_path("E:/AD3/Result 2/GSE211119")

OUT <- file.path(
  BASE,
  "SCI3_Result2_GSE211119_v2.1.3_output"
)

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)


raw_file <- file.path(BASE,"GSE211119_RAW.tar")

tmp <- file.path(tempdir(),"SCI3_GSE211119_RAW_v213")
unlink(tmp,recursive=TRUE)
dir.create(tmp,recursive=TRUE)

untar(raw_file,exdir=tmp,tar="internal")

count_files <- list.files(
  tmp,
  pattern="counts\\.txt\\.gz$",
  full.names=TRUE
)

cat("Detected count files:",length(count_files),"\n")


read_count_file <- function(file){

  x <- read.table(
    gzfile(file),
    header=TRUE,
    sep="\t",
    stringsAsFactors=FALSE,
    check.names=FALSE
  )

  v <- x[,2]
  names(v) <- x[,1]
  v
}


count_list <- lapply(count_files,read_count_file)

common_gene <- Reduce(
  intersect,
  lapply(count_list,names)
)

count_matrix <- do.call(
  cbind,
  lapply(count_list,function(x)x[common_gene])
)

colnames(count_matrix) <- gsub(
  "\\.counts.*",
  "",
  basename(count_files)
)



meta <- data.frame(
 sample=colnames(count_matrix)
)

meta$group <- case_when(
 grepl("Vehicle",meta$sample) ~ "Vehicle",
 grepl("TD139",meta$sample) ~ "TD139",
 grepl("Ctrl|Naive",meta$sample) ~ "Naive",
 TRUE ~ "Unknown"
)

print(table(meta$group))


merge_pair <- function(x){
 rowSums(count_matrix[,x,drop=FALSE])
}


Vehicle_samples <- meta$sample[meta$group=="Vehicle"]
TD139_samples <- meta$sample[meta$group=="TD139"]
Naive_samples <- meta$sample[meta$group=="Naive"]


count_rep <- cbind(
 Naive_1=merge_pair(Naive_samples[1:2]),
 Naive_2=merge_pair(Naive_samples[3:4]),
 Naive_3=merge_pair(Naive_samples[5:6]),

 Vehicle_1=merge_pair(Vehicle_samples[1:2]),
 Vehicle_2=merge_pair(Vehicle_samples[3:4]),
 Vehicle_3=merge_pair(Vehicle_samples[5:6]),

 TD139_1=merge_pair(TD139_samples[1:2]),
 TD139_2=merge_pair(TD139_samples[3:4]),
 TD139_3=merge_pair(TD139_samples[5:6])
)



condition <- factor(
 c(rep("Naive",3),
   rep("Vehicle",3),
   rep("TD139",3)),
 levels=c("Vehicle","TD139","Naive")
)

coldata <- data.frame(
 row.names=colnames(count_rep),
 condition=condition
)


dds <- DESeqDataSetFromMatrix(
 countData=round(count_rep),
 colData=coldata,
 design=~condition
)

dds <- DESeq(dds)


res <- results(
 dds,
 contrast=c("condition","TD139","Vehicle")
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

write.csv(
 res_df,
 file.path(OUT,"DESeq2_TD139_vs_Vehicle.csv"),
 row.names=FALSE
)



############################################################
# PCA FIX: remove zero variance genes
############################################################

vsd <- vst(
 dds,
 blind=FALSE
)

mat <- assay(vsd)


# genes x samples
gene_var <- apply(
 mat,
 1,
 var
)

mat_pca <- mat[
 gene_var > 0 & !is.na(gene_var),
]


cat(
"PCA genes retained:",
nrow(mat_pca),
"\n"
)


# samples x genes
pca <- prcomp(
 t(mat_pca),
 scale.=TRUE
)


pca_df <- data.frame(
 pca$x[,1:2],
 condition=condition,
 sample=rownames(pca$x)
)


percent <- round(
100*(pca$sdev^2/sum(pca$sdev^2))[1:2],
1
)


p <- ggplot(
 pca_df,
 aes(
 PC1,
 PC2,
 color=condition,
 label=sample
 )
)+
 geom_point(size=4)+
 geom_text(vjust=-0.8,size=3)+
 xlab(paste0("PC1: ",percent[1],"%"))+
 ylab(paste0("PC2: ",percent[2],"%"))+
 theme_bw()


pdf(
 file.path(OUT,"PCA_manual.pdf"),
 width=6,
 height=5
)

print(p)

dev.off()



############################################################
# Volcano
############################################################

pdf(file.path(OUT,"Volcano.pdf"))

plot(
 res_df$log2FoldChange,
 -log10(res_df$pvalue),
 pch=16,
 xlab="log2FC",
 ylab="-log10P"
)

dev.off()


saveRDS(
 dds,
 file.path(OUT,"GSE211119_DESeq2_object.rds")
)


cat("==============================\n")
cat("SCI3 Result2 v2.1.3 completed\n")
cat("==============================\n")

