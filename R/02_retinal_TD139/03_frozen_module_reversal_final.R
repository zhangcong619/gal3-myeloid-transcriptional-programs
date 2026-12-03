############################################################
# SCI3_Result2_GSE211119_Frozen_Module_Reversal_v2.4_DEBUG_FINAL.R
#
# Purpose:
# Final minimal and traceable version.
# Avoid ggplot2/pheatmap/dplyr/merge.
#
# Input:
# GSE211119_DESeq2_object.rds
# Frozen external module TSV files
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

cat("START SCI3 Result2 v2.4\n")

# Public-release frozen module definitions (exact Supplementary Table S3 membership).
# Frozen seven-module definitions used by the manuscript.
# Gene membership transcribed from Supplementary Table S3; symbols are unchanged.
frozen_modules <- list(
  DAM_canonical = c("APOE","TYROBP","B2M","FTH1","CTSB","CTSD","CST7","CLEC7A","LPL","SPP1","AXL","CSF1","ITGAX","CD63","CD9","CTSL","CTSZ","TREM2","GPNMB","TIMP2"),
  DAM_effector = c("APOE","B2M","FTH1","CTSB","CTSD","CST7","CLEC7A","LPL","SPP1","AXL","CSF1","ITGAX","CD63","CD9","CTSL","CTSZ","GPNMB","TIMP2"),
  TREM2_TYROBP_SYK = c("TREM2","TYROBP","SYK"),
  Cathepsin_LMP = c("CTSB","CTSD","CTSL","CTSS","LAMP1","LAMP2"),
  NLRP3_inflammasome = c("NLRP3","PYCARD","CASP1","NEK7","GSDMD","IL1B","IL18"),
  Homeostatic_Microglia = c("P2RY12","P2RY13","TMEM119","CX3CR1","SALL1","HEXB","CSF1R","OLFML3","GPR34"),
  TLR4_MyD88_NFkB = c("TLR4","TIRAP","MYD88","IRAK4","IRAK1","TRAF6","MAP3K7","IKBKB","NFKB1","RELA","NFKBIA","TNFAIP3")
)

BASE <- gal3_path("E:/AD3/Result 2/GSE211119")

DDS_FILE <- file.path(
  BASE,
  "SCI3_Result2_GSE211119_v2.1.3_output",
  "GSE211119_DESeq2_object.rds"
)

SIGNATURE_DIR <- gal3_path("E:/AD3/SCI3_Frozen_External_GeneSets_v1")

OUT <- file.path(
  BASE,
  "SCI3_Result2_Frozen_Module_Reversal_v2.4_output"
)

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

############################################################
# STEP 1 load expression
############################################################

cat("STEP 1 loading DESeq2 object\n")

dds <- readRDS(DDS_FILE)

vsd <- vst(dds, blind=FALSE)

expr <- assay(vsd)

cat(
  "Expression:",
  nrow(expr),
  "genes x",
  ncol(expr),
  "samples\n"
)

############################################################
# STEP 2 sample annotation
############################################################

cat("STEP 2 annotation\n")

sample_group <- c(
  rep("Naive",3),
  rep("Vehicle",3),
  rep("TD139",3)
)

names(sample_group) <- colnames(expr)


############################################################
# STEP 3 modules
############################################################

module_files <- c(
"DAM_canonical"="DAM_canonical_v1.tsv",
"DAM_effector"="DAM_effector_no_TREM2_TYROBP_v1.tsv",
"TREM2_TYROBP_SYK"="TREM2_TYROBP_SYK_core_v1.tsv",
"TLR4_MyD88_NFkB"="TLR4_MyD88_NFkB_core_v1.tsv",
"NLRP3_inflammasome"="NLRP3_inflammasome_core_v1.tsv",
"Cathepsin_LMP"="Cathepsin_LMP_proxy_v1.tsv",
"Homeostatic_Microglia"="Homeostatic_Microglia_core_v1.tsv"
)


scores <- data.frame(
sample=colnames(expr),
stringsAsFactors=FALSE
)

detected <- c()


cat("STEP 3 calculating module scores\n")


for(m in names(module_files)){

  cat("Processing:",m,"\n")

  f <- file.path(
    SIGNATURE_DIR,
    module_files[m]
  )

  if (file.exists(f)) {
    tab <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE, check.names=FALSE)
    genes <- unique(tab$gene_symbol_mouse)
  } else {
    genes <- frozen_modules[[m]]
  }

  genes <- genes[
    !is.na(genes) &
    genes!=""
  ]

  matched <- intersect(
    genes,
    rownames(expr)
  )

  cat(
    m,
    "matched:",
    length(matched),
    "/",
    length(genes),
    "\n"
  )


  if(length(matched)>=2){

    scores[[m]] <- colMeans(
      expr[
        matched,
        ,
        drop=FALSE
      ]
    )

    detected <- c(
      detected,
      m
    )
  }
}

cat("STEP 3 finished\n")


############################################################
# STEP 4 save scores
############################################################

cat("STEP 4 save scores\n")

scores$group <- sample_group[scores$sample]

write.csv(
scores,
file.path(
OUT,
"SCI3_Result2_Module_scores.csv"
),
row.names=FALSE
)


############################################################
# STEP 5 statistics
############################################################

cat("STEP 5 statistics\n")

stat <- data.frame()

for(m in detected){

  v <- scores[
    scores$group=="Vehicle",
    m
  ]

  t <- scores[
    scores$group=="TD139",
    m
  ]

  tt <- t.test(v,t)

  stat <- rbind(
    stat,
    data.frame(
      module=m,
      Vehicle_mean=mean(v),
      TD139_mean=mean(t),
      delta=mean(t)-mean(v),
      direction=ifelse(mean(t)<mean(v),
                       "decreased",
                       "increased"),
      p_value=tt$p.value
    )
  )
}


write.csv(
stat,
file.path(
OUT,
"SCI3_Result2_Module_reversal_statistics.csv"
),
row.names=FALSE
)


############################################################
# STEP 6 simple PDFs
############################################################

cat("STEP 6 plots\n")

for(m in detected){

 pdf(
 file.path(
 OUT,
 paste0(m,"_reversal.pdf")
 ),
 width=5,
 height=4
 )

 boxplot(
 scores[[m]] ~ scores$group,
 subset=scores$group!="Naive",
 main=m,
 ylab="Module score"
 )

 dev.off()
}


############################################################
# STEP 7 finish
############################################################

cat("==============================\n")
cat("SCI3 Result2 v2.4 completed\n")
cat("==============================\n")





