############################################################
# Result1_LGALS3_state_transition_v1.4.4_FINAL.R
#
# Final fix:
# Restore Seurat metadata cell barcode names before LGALS3 analysis
#
# Input:
# E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/
# GSE295174_Result1_LGALS3_sender_processed.rds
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
library(ggplot2)


BASE <- gal3_path("E:/AD3/Result 1/GSE295174")

RDS_FILE <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "GSE295174_Result1_LGALS3_sender_processed.rds"
)

OUT <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.4_LGALS3_state_transition"
)

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)


cat("==============================\n")
cat("Loading frozen object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

DefaultAssay(obj) <- "RNA"


cat("==============================\n")
cat("Restoring cell barcode identity\n")
cat("==============================\n")

rna_cells <- Cells(obj, assay="RNA")

if(length(rna_cells) != nrow(obj@meta.data)){
  stop("RNA cells and metadata rows are inconsistent")
}

rownames(obj@meta.data) <- rna_cells


cat("==============================\n")
cat("Metadata audit\n")
cat("==============================\n")

print(table(obj$Group))
print(table(obj$CellType))


cat("==============================\n")
cat("Extracting LGALS3\n")
cat("==============================\n")

lgals3_df <- FetchData(
  obj,
  vars="LGALS3",
  assay="RNA"
)

obj$LGALS3 <- lgals3_df$LGALS3


if(length(obj$LGALS3) != ncol(obj)){
  stop("LGALS3 assignment failed")
}


cat("LGALS3 extraction completed\n")


############################################################
# Define LGALS3 high state
############################################################

cat("==============================\n")
cat("Defining LGALS3 state\n")
cat("==============================\n")

cutoff <- quantile(
  obj$LGALS3,
  probs=0.8,
  na.rm=TRUE
)

obj$LGALS3_state <- ifelse(
  obj$LGALS3 >= cutoff,
  "LGALS3_high",
  "LGALS3_low"
)

print(table(obj$LGALS3_state))


############################################################
# Fraction analysis
############################################################

fraction <- obj@meta.data %>%
  group_by(Group, LGALS3_state) %>%
  summarise(
    cells=n(),
    fraction=cells/sum(cells),
    .groups="drop"
  )

write.csv(
  fraction,
  file.path(
    OUT,
    "LGALS3_state_fraction_FR_SR_HC.csv"
  ),
  row.names=FALSE
)


p <- ggplot(
  fraction,
  aes(
    x=Group,
    y=fraction,
    fill=LGALS3_state
  )
)+
geom_col(position="fill")+
theme_classic()+
labs(
  y="Fraction",
  title="LGALS3-high monocyte state distribution"
)


ggsave(
  file.path(
    OUT,
    "Figure_LGALS3_state_fraction.pdf"
  ),
  p,
  width=6,
  height=5
)


############################################################
# DEG
############################################################

cat("==============================\n")
cat("Running DEG\n")
cat("==============================\n")

Idents(obj) <- obj$LGALS3_state

print(table(Idents(obj)))


deg <- FindMarkers(
  obj,
  ident.1="LGALS3_high",
  ident.2="LGALS3_low",
  assay="RNA",
  logfc.threshold=0,
  min.pct=0.1
)

deg$gene <- rownames(deg)

deg <- deg %>%
  arrange(desc(avg_log2FC))


write.csv(
  deg,
  file.path(
    OUT,
    "DEG_LGALS3_high_vs_low.csv"
  ),
  row.names=FALSE
)


saveRDS(
  obj,
  file.path(
    OUT,
    "GSE295174_LGALS3_state_transition_object.rds"
  )
)


cat("==============================\n")
cat("RESULT1 v1.4.4 FINAL COMPLETED\n")
cat("==============================\n")

