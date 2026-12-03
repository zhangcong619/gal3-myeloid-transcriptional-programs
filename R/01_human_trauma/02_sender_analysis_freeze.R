############################################################
# Result1_LGALS3_sender_analysis_FREEZE_v1.3.1.R
# Fix: ggplot '+' line break syntax
# GSE295174 DOGMA-seq
############################################################

rm(list = ls())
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
library(openxlsx)
library(patchwork)

BASE <- gal3_path("E:/AD3/Result 1/GSE295174")

RDS_FILE <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "GSE295174_Result1_LGALS3_sender_processed.rds"
)

OUT <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.3_sender_analysis"
)

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat("==============================\n")
cat("Loading frozen processed object\n")
cat("==============================\n")

obj <- readRDS(RDS_FILE)

DefaultAssay(obj) <- "RNA"

meta <- obj@meta.data

cat("==============================\n")
cat("CellType distribution\n")
cat("==============================\n")

print(table(meta$CellType, useNA="always"))
print(table(meta$Group, useNA="always"))

if(!"LGALS3" %in% rownames(obj)){
  stop("LGALS3 not found in RNA assay")
}

expr <- FetchData(
  obj,
  vars=c("LGALS3","CellType","Group","Sample_ID")
)

expr$LGALS3_positive <- expr$LGALS3 > 0

write.csv(
  expr,
  file.path(OUT,"LGALS3_cell_level_expression.csv"),
  row.names=FALSE
)

sender_rank <- expr %>%
  group_by(CellType) %>%
  summarise(
    cells=n(),
    mean_LGALS3=mean(LGALS3, na.rm=TRUE),
    median_LGALS3=median(LGALS3, na.rm=TRUE),
    LGALS3_positive_fraction=mean(LGALS3_positive),
    .groups="drop"
  ) %>%
  arrange(desc(mean_LGALS3))

write.csv(
  sender_rank,
  file.path(OUT,"LGALS3_sender_rank.csv"),
  row.names=FALSE
)

group_sender <- expr %>%
  group_by(CellType, Group) %>%
  summarise(
    cells=n(),
    mean_LGALS3=mean(LGALS3, na.rm=TRUE),
    positive_fraction=mean(LGALS3_positive),
    .groups="drop"
  )

write.csv(
  group_sender,
  file.path(OUT,"LGALS3_sender_group_comparison.csv"),
  row.names=FALSE
)

p_rank <- ggplot(
  sender_rank,
  aes(
    x=reorder(CellType, mean_LGALS3),
    y=mean_LGALS3
  )
) +
  geom_col() +
  coord_flip() +
  theme_classic() +
  labs(
    x="Cell type",
    y="Mean LGALS3 expression",
    title="LGALS3 sender ranking"
  )

ggsave(
  file.path(OUT,"Figure1_LGALS3_sender_rank.pdf"),
  p_rank,
  width=7,
  height=5
)

p_violin <- ggplot(
  expr,
  aes(
    x=Group,
    y=LGALS3,
    fill=Group
  )
) +
  geom_violin(scale="width") +
  geom_boxplot(width=0.15) +
  facet_wrap(~CellType, scales="free_y") +
  theme_classic() +
  labs(
    title="LGALS3 expression by cell type and recovery group"
  )

ggsave(
  file.path(OUT,"Figure1_LGALS3_group_celltype_violin.pdf"),
  p_violin,
  width=12,
  height=8
)

p_dot <- ggplot(
  group_sender,
  aes(
    x=Group,
    y=CellType,
    size=positive_fraction,
    color=mean_LGALS3
  )
) +
  geom_point() +
  theme_classic() +
  labs(
    title="LGALS3 sender landscape",
    size="LGALS3 positive fraction"
  )

ggsave(
  file.path(OUT,"Figure1_LGALS3_sender_dotplot.pdf"),
  p_dot,
  width=8,
  height=8
)

wb <- createWorkbook()

addWorksheet(wb,"Sender_rank")
writeData(wb,"Sender_rank",sender_rank)

addWorksheet(wb,"Group_comparison")
writeData(wb,"Group_comparison",group_sender)

saveWorkbook(
  wb,
  file.path(OUT,"Result1_LGALS3_sender_summary.xlsx"),
  overwrite=TRUE
)

cat("==============================\n")
cat("RESULT1 v1.3.1 COMPLETED\n")
cat("==============================\n")

