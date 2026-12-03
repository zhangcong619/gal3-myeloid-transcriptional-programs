############################################################
# SCI3_Result3_Figure_HighImpact_v2.5_FINAL_LOCK.R
#
# PURPOSE
#   Submission-polish version of SCI3 Result3 Figure.
#
# MAIN FIGURE
#   A. Compact genetic-perturbation strategy + Lag3 depletion inset
#   B. Transcriptome-wide primary AD x Lag3KO interaction volcano
#   C. Top-25 primary interaction genes heatmap
#   D. Integrated stage-dependent frozen-module remodeling map
#
# SUPPLEMENTARY FIGURE S1
#   A. Full age-specific DIRECT Lag3KO;5xFAD - 5xFAD forest
#   B. Age-resolved interaction heatmap for primary significant genes
#   C. Age-specific interaction concordance + sign-switch summary
#   D. Full Lag3 knockout validation
#
# STATISTICAL FRAMEWORK IS UNCHANGED.
#
# Compatibility:
#   Base R + DESeq2 only.
#   No ggplot2 / dplyr / pheatmap / GSVA.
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
set.seed(20260903)

############################################################
# 0. PATHS
############################################################

BASE <- gal3_path("E:/AD3/Result 3")

PRIMARY_DIR <- file.path(
  BASE,
  "SCI3_Result3_GSE307127_v1.0.1_output"
)

HET_DIR <- file.path(
  BASE,
  "SCI3_Result3_Heterogeneity_AgeSpecific_v1.0_output"
)

COUNTS_FILE <- file.path(
  BASE,
  "GSE307127_Counts.Raw.txt.gz"
)

META_FILE <- file.path(
  PRIMARY_DIR,
  "01_resolved_sample_metadata.csv"
)

PRIMARY_DE_FILE <- file.path(
  PRIMARY_DIR,
  "04_PRIMARY_DESeq2_ADxLag3KO_interaction.csv"
)

GATE_FILE <- file.path(
  PRIMARY_DIR,
  "09_gate_gene_normalized_expression.csv"
)

HET_FILE <- file.path(
  HET_DIR,
  "01_FORMAL_Age_AD_Lag3KO_3way_heterogeneity.csv"
)

DIRECT_EFFECT_FILE <- file.path(
  HET_DIR,
  "02_AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_module_effects.csv"
)

AGE_INT_FILES <- c(
  `3` = file.path(
    PRIMARY_DIR,
    "14_DESeq2_ADxLag3KO_interaction_3month.csv"
  ),
  `6` = file.path(
    PRIMARY_DIR,
    "14_DESeq2_ADxLag3KO_interaction_6month.csv"
  ),
  `9` = file.path(
    PRIMARY_DIR,
    "14_DESeq2_ADxLag3KO_interaction_9month.csv"
  )
)

OUT <- file.path(
  BASE,
  "SCI3_Result3_Figure_HighImpact_v2.5_FINAL_LOCK_output"
)

SOURCE_OUT <- file.path(
  OUT,
  "Figure_Source_Data"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  SOURCE_OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("============================================================\n")
cat("SCI3 Result3 Figure — High-Impact v2.5 FINAL LOCK\n")
cat("============================================================\n")
cat("Output:\n", OUT, "\n\n")

required_files <- c(
  COUNTS_FILE,
  META_FILE,
  PRIMARY_DE_FILE,
  GATE_FILE,
  HET_FILE,
  DIRECT_EFFECT_FILE,
  AGE_INT_FILES
)

if (any(!file.exists(required_files))) {

  cat("Missing required files:\n")
  print(required_files[!file.exists(required_files)])

  stop("Required Result3 input files are missing.")
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 is required.")
}

suppressPackageStartupMessages(
  library(DESeq2)
)

############################################################
# 1. READ INPUTS
############################################################

cat("STEP 1: reading Result3 outputs...\n")

meta <- read.csv(
  META_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

primary_de <- read.csv(
  PRIMARY_DE_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

gate <- read.csv(
  GATE_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

hetero <- read.csv(
  HET_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

direct <- read.csv(
  DIRECT_EFFECT_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

age_int <- lapply(
  AGE_INT_FILES,
  function(f) {
    read.csv(
      f,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
)

required_de_cols <- c(
  "gene",
  "baseMean",
  "log2FoldChange",
  "pvalue",
  "padj"
)

if (
  any(
    !required_de_cols %in%
      colnames(primary_de)
  )
) {
  stop("Primary DE file lacks expected DESeq2 columns.")
}

primary_sig <- primary_de[
  !is.na(primary_de$padj) &
    primary_de$padj < 0.05,
  ,
  drop = FALSE
]

N_PRIMARY_SIG <- nrow(primary_sig)
N_UP <- sum(primary_sig$log2FoldChange > 0, na.rm = TRUE)
N_DOWN <- sum(primary_sig$log2FoldChange < 0, na.rm = TRUE)

cat(
  "Primary interaction q<0.05:",
  N_PRIMARY_SIG,
  "(positive",
  N_UP,
  ", negative",
  N_DOWN,
  ")\n"
)

############################################################
# 2. DISPLAY CONSTANTS
############################################################

module_order <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

display_name <- c(
  DAM_canonical = "DAM canonical",
  DAM_effector = "DAM effector",
  TREM2_TYROBP_SYK = "TREM2-TYROBP-SYK",
  Cathepsin_LMP = "Cathepsin-LMP",
  NLRP3_inflammasome = "NLRP3 inflammasome",
  Homeostatic_Microglia = "Homeostatic microglia",
  TLR4_MyD88_NFkB = "TLR4-MyD88-NFkB"
)

COL_BLUE <- "#365F7D"
COL_RED <- "#A95858"
COL_TEAL <- "#4F7B78"
COL_GRAY <- "#A8A8A8"
COL_DARK <- "#222222"
COL_MID <- "#666666"
COL_LIGHT <- "#F5F5F5"

GENO_COL <- c(
  WT = "#A5A5A5",
  FAD = "#B86767",
  Lag3KO = "#708EA2",
  Lag3KO_FAD = "#4F7B78"
)

AGE_COL <- c(
  `3` = "#A0A0A0",
  `6` = "#365F7D",
  `9` = "#9A5E63"
)

AGE_PCH <- c(
  `3` = 21,
  `6` = 22,
  `9` = 24
)

geno_levels <- c(
  "WT",
  "FAD",
  "Lag3KO",
  "Lag3KO_FAD"
)

############################################################
# 3. RECONSTRUCT VST MATRIX
############################################################

cat("STEP 2: reconstructing VST matrix...\n")

raw <- read.delim(
  gzfile(COUNTS_FILE),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

if (!"Geneid" %in% colnames(raw)) {
  stop("Geneid column not found in raw count matrix.")
}

if (!"count_column" %in% colnames(meta)) {
  stop("Metadata lacks count_column.")
}

if (
  any(
    !meta$count_column %in%
      colnames(raw)
  )
) {
  stop("Some metadata count columns are absent from raw counts.")
}

counts_mat <- as.matrix(
  raw[
    ,
    meta$count_column,
    drop = FALSE
  ]
)

storage.mode(counts_mat) <- "numeric"
counts_mat <- round(counts_mat)
rownames(counts_mat) <- as.character(raw$Geneid)

rm(raw)

if (anyDuplicated(rownames(counts_mat)) > 0) {
  counts_mat <- rowsum(
    counts_mat,
    group = rownames(counts_mat),
    reorder = FALSE
  )
}

meta2 <- meta

meta2$AgeF <- factor(
  meta2$age_month,
  levels = c(3, 6, 9)
)

meta2$AD <- factor(
  meta2$AD,
  levels = c("NoAD", "AD")
)

meta2$Lag3Status <- factor(
  meta2$Lag3Status,
  levels = c("WT", "KO")
)

rownames(meta2) <- meta2$count_column

keep_gene <- rowSums(counts_mat) >= 10

counts_vst <- counts_mat[
  keep_gene,
  ,
  drop = FALSE
]

dds <- DESeqDataSetFromMatrix(
  countData = counts_vst,
  colData = meta2,
  design = ~ AgeF + AD * Lag3Status
)

dds <- DESeq(
  dds,
  quiet = TRUE
)

vsd <- vst(
  dds,
  blind = FALSE
)

expr_vst <- assay(vsd)

############################################################
# 4. TOP-25 HEATMAP PREPARATION
############################################################

cat("STEP 3: preparing top-25 interaction gene heatmap...\n")

primary_sig_ord <- primary_sig[
  order(
    primary_sig$padj,
    -abs(primary_sig$log2FoldChange),
    primary_sig$pvalue
  ),
  ,
  drop = FALSE
]

top25 <- head(
  primary_sig_ord,
  25
)

top25 <- top25[
  top25$gene %in%
    rownames(expr_vst),
  ,
  drop = FALSE
]

top_expr <- expr_vst[
  top25$gene,
  ,
  drop = FALSE
]

row_sd <- apply(
  top_expr,
  1,
  sd
)

top_expr <- top_expr[
  is.finite(row_sd) &
    row_sd > 0,
  ,
  drop = FALSE
]

top_z <- t(
  scale(
    t(top_expr)
  )
)

top_z[!is.finite(top_z)] <- 0

geno_rank <- match(
  meta2$Genotype4,
  geno_levels
)

ord_samples <- order(
  meta2$age_month,
  geno_rank,
  meta2$replicate
)

top_z <- top_z[
  ,
  ord_samples,
  drop = FALSE
]

meta_ord <- meta2[
  ord_samples,
  ,
  drop = FALSE
]

# cluster genes only for visualization
if (nrow(top_z) >= 3) {
  gene_hc <- hclust(
    dist(top_z)
  )

  top_z <- top_z[
    gene_hc$order,
    ,
    drop = FALSE
  ]
}

############################################################
# 5. AGE-SPECIFIC TRANSCRIPTOME MATRIX
############################################################

cat("STEP 4: preparing age-specific transcriptome matrix...\n")

sig_genes <- primary_sig$gene

age_lfc_mat <- matrix(
  NA_real_,
  nrow = length(sig_genes),
  ncol = 3,
  dimnames = list(
    sig_genes,
    c(
      "3_month",
      "6_month",
      "9_month"
    )
  )
)

for (age in c(3, 6, 9)) {

  aa <- age_int[[
    as.character(age)
  ]]

  idx <- match(
    sig_genes,
    aa$gene
  )

  age_lfc_mat[
    ,
    paste0(age, "_month")
  ] <- aa$log2FoldChange[
    idx
  ]
}

keep_lfc <- rowSums(
  is.finite(age_lfc_mat)
) >= 2

age_lfc_mat <- age_lfc_mat[
  keep_lfc,
  ,
  drop = FALSE
]

N_AGE_RESOLVED <- nrow(
  age_lfc_mat
)

age_lfc_mat <- age_lfc_mat[
  order(
    age_lfc_mat[
      ,
      "6_month"
    ],
    na.last = TRUE
  ),
  ,
  drop = FALSE
]

age_cor <- cor(
  age_lfc_mat,
  method = "spearman",
  use = "pairwise.complete.obs"
)

sign_switch_fraction <- function(x, y) {

  ok <- is.finite(x) &
    is.finite(y) &
    x != 0 &
    y != 0

  if (sum(ok) == 0) {
    return(NA_real_)
  }

  mean(
    sign(x[ok]) != sign(y[ok])
  )
}

switch_df <- data.frame(
  comparison = c(
    "3 vs 6 months",
    "6 vs 9 months",
    "3 vs 9 months"
  ),
  opposite_sign_fraction = c(
    sign_switch_fraction(
      age_lfc_mat[, "3_month"],
      age_lfc_mat[, "6_month"]
    ),
    sign_switch_fraction(
      age_lfc_mat[, "6_month"],
      age_lfc_mat[, "9_month"]
    ),
    sign_switch_fraction(
      age_lfc_mat[, "3_month"],
      age_lfc_mat[, "9_month"]
    )
  ),
  stringsAsFactors = FALSE
)

############################################################
# 6. EXPORT SOURCE DATA
############################################################

write.csv(
  primary_de,
  file.path(
    SOURCE_OUT,
    "MainFigure_B_primary_interaction_DE.csv"
  ),
  row.names = FALSE
)

write.csv(
  top25,
  file.path(
    SOURCE_OUT,
    "MainFigure_C_top25_interaction_gene_statistics.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene = rownames(top_z),
    top_z,
    check.names = FALSE
  ),
  file.path(
    SOURCE_OUT,
    "MainFigure_C_top25_expression_rowZ.csv"
  ),
  row.names = FALSE
)

write.csv(
  hetero,
  file.path(
    SOURCE_OUT,
    "MainFigure_D_formal_heterogeneity.csv"
  ),
  row.names = FALSE
)

write.csv(
  direct,
  file.path(
    SOURCE_OUT,
    "MainFigure_D_age_specific_direct_effects.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene = rownames(age_lfc_mat),
    age_lfc_mat,
    check.names = FALSE
  ),
  file.path(
    SOURCE_OUT,
    "SuppFigure_S1B_age_resolved_primary_interaction_LFC.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    age = rownames(age_cor),
    age_cor,
    check.names = FALSE
  ),
  file.path(
    SOURCE_OUT,
    "SuppFigure_S1C_age_concordance.csv"
  ),
  row.names = FALSE
)

write.csv(
  switch_df,
  file.path(
    SOURCE_OUT,
    "SuppFigure_S1C_sign_switch_fraction.csv"
  ),
  row.names = FALSE
)

write.csv(
  gate[
    gate$gene == "Lag3",
    ,
    drop = FALSE
  ],
  file.path(
    SOURCE_OUT,
    "Lag3_KO_validation_source.csv"
  ),
  row.names = FALSE
)

############################################################
# 7. HELPERS
############################################################

panel_label <- function(
  lab,
  x = -0.06,
  y = 1.07,
  cex = 1.30
) {

  usr <- par("usr")

  text(
    usr[1] +
      x *
        (usr[2] - usr[1]),
    usr[3] +
      y *
        (usr[4] - usr[3]),
    labels = lab,
    adj = c(0, 1),
    font = 2,
    cex = cex,
    xpd = NA
  )
}

draw_arrow <- function(
  x0,
  y0,
  x1,
  y1
) {

  arrows(
    x0,
    y0,
    x1,
    y1,
    length = 0.050,
    angle = 22,
    lwd = 0.85,
    col = "#6A6A6A"
  )
}

############################################################
# 8. MAIN A — COMPACT DESIGN + KO VALIDATION INSET
############################################################

draw_main_A <- function() {

  par(
    mar = c(
      0.3,
      0.3,
      1.0,
      0.3
    ),
    family = "sans"
  )

  plot.new()

  plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1)
  )

  text(
    0.008,
    0.995,
    "A",
    adj = c(0, 1),
    font = 2,
    cex = 1.36
  )

  text(
    0.50,
    0.94,
    "Genetic perturbation strategy",
    font = 2,
    cex = 1.08
  )

  # Female-mouse source block.
  rect(
    0.045,
    0.650,
    0.205,
    0.795,
    col = "#F1F1F1",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.125,
    0.740,
    "Female mice",
    font = 2,
    cex = 0.78
  )

  text(
    0.125,
    0.682,
    "n = 36",
    cex = 0.67,
    col = COL_MID
  )

  # Genotype block: deliberately increased lower padding so the
  # final genotype never touches the bottom border after export.
  rect(
    0.285,
    0.525,
    0.520,
    0.845,
    col = "#FAFAFA",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.4025,
    0.800,
    "4 genotypes",
    font = 2,
    cex = 0.76
  )

  geno_text <- c(
    "WT",
    "5xFAD",
    "Lag3-/-",
    "Lag3-/-; 5xFAD"
  )

  geno_y <- c(
    0.725,
    0.670,
    0.615,
    0.560
  )

  for (i in seq_along(geno_text)) {

    text(
      0.4025,
      geno_y[i],
      geno_text[i],
      cex = 0.65
    )
  }

  # Age block.
  rect(
    0.610,
    0.625,
    0.815,
    0.792,
    col = "#F7F7F7",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.7125,
    0.744,
    "3 / 6 / 9 months",
    font = 2,
    cex = 0.70
  )

  text(
    0.7125,
    0.678,
    "n = 3 per genotype-age",
    cex = 0.57,
    col = COL_MID
  )

  draw_arrow(
    0.205,
    0.720,
    0.285,
    0.720
  )

  draw_arrow(
    0.520,
    0.720,
    0.610,
    0.720
  )

  # Tissue / assay / inference flow.
  rect(
    0.075,
    0.285,
    0.275,
    0.415,
    col = "#EDF3F6",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.175,
    0.365,
    "FACS-purified",
    font = 2,
    cex = 0.63
  )

  text(
    0.175,
    0.325,
    "hippocampal microglia",
    font = 2,
    cex = 0.60
  )

  rect(
    0.345,
    0.285,
    0.495,
    0.415,
    col = "#F6F6F6",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.420,
    0.350,
    "Bulk RNA-seq",
    font = 2,
    cex = 0.67
  )

  rect(
    0.565,
    0.245,
    0.785,
    0.455,
    col = "#F8F8F8",
    border = "#6A6A6A",
    lwd = 0.75
  )

  text(
    0.675,
    0.405,
    "Primary",
    font = 2,
    cex = 0.64
  )

  text(
    0.675,
    0.355,
    "AD x Lag3KO",
    font = 2,
    cex = 0.66
  )

  text(
    0.675,
    0.302,
    "Secondary",
    font = 2,
    cex = 0.60
  )

  text(
    0.675,
    0.262,
    "stage heterogeneity",
    cex = 0.58
  )

  # The age-to-microglia arrow terminates at the left edge of the
  # microglia block and remains visually separate from the box text.
  draw_arrow(
    0.7125,
    0.625,
    0.275,
    0.390
  )

  draw_arrow(
    0.275,
    0.350,
    0.345,
    0.350
  )

  draw_arrow(
    0.495,
    0.350,
    0.565,
    0.350
  )

  # Compact Lag3 transcript-depletion inset.
  lag3 <- gate[
    gate$gene == "Lag3",
    ,
    drop = FALSE
  ]

  lag3$age_month <- as.integer(
    lag3$age_month
  )

  inset_x0 <- 0.835
  inset_x1 <- 0.985
  inset_y0 <- 0.245
  inset_y1 <- 0.455

  rect(
    inset_x0,
    inset_y0,
    inset_x1,
    inset_y1,
    col = "#FCFCFC",
    border = "#AFAFAF",
    lwd = 0.65
  )

  text(
    (inset_x0 + inset_x1) / 2,
    inset_y1 + 0.035,
    "Lag3 transcript",
    font = 2,
    cex = 0.52
  )

  age_vals <- c(
    3,
    6,
    9
  )

  y_all <- lag3$log2_normalized_count
  ymin <- min(
    y_all,
    na.rm = TRUE
  )
  ymax <- max(
    y_all,
    na.rm = TRUE
  )

  mapx <- function(age) {

    inset_x0 +
      0.018 +
      (
        age - 3
      ) /
        6 *
        (
          inset_x1 -
            inset_x0 -
            0.036
        )
  }

  mapy <- function(y) {

    inset_y0 +
      0.025 +
      (
        y - ymin
      ) /
        (
          ymax - ymin
        ) *
        (
          inset_y1 -
            inset_y0 -
            0.050
        )
  }

  for (g in geno_levels) {

    means <- sapply(
      age_vals,
      function(a) {

        mean(
          lag3$log2_normalized_count[
            lag3$age_month == a &
              lag3$Genotype4 == g
          ]
        )
      }
    )

    lines(
      mapx(age_vals),
      mapy(means),
      col = GENO_COL[g],
      lwd = if (
        g %in%
          c(
            "FAD",
            "Lag3KO_FAD"
          )
      ) {
        1.10
      } else {
        0.80
      }
    )

    points(
      mapx(age_vals),
      mapy(means),
      pch = 16,
      cex = 0.36,
      col = GENO_COL[g]
    )
  }

  text(
    mapx(3),
    inset_y0 - 0.014,
    "3",
    cex = 0.39
  )

  text(
    mapx(6),
    inset_y0 - 0.014,
    "6",
    cex = 0.39
  )

  text(
    mapx(9),
    inset_y0 - 0.014,
    "9",
    cex = 0.39
  )

  text(
    0.50,
    0.080,
    "36 biological samples | prespecified frozen programmes",
    cex = 0.58,
    col = COL_MID
  )
}

############################################################
# 9. MAIN B — VOLCANO
############################################################

draw_main_B <- function() {

  dd <- primary_de

  yy <- -log10(
    pmax(
      dd$pvalue,
      .Machine$double.xmin
    )
  )

  sig <- !is.na(dd$padj) &
    dd$padj < 0.05

  up <- sig &
    dd$log2FoldChange > 0

  down <- sig &
    dd$log2FoldChange < 0

  xcap <- as.numeric(
    quantile(
      abs(
        dd$log2FoldChange[
          is.finite(
            dd$log2FoldChange
          )
        ]
      ),
      0.995,
      na.rm = TRUE
    )
  )

  xcap <- max(
    4,
    min(
      12,
      xcap
    )
  )

  xplot <- pmax(
    -xcap,
    pmin(
      xcap,
      dd$log2FoldChange
    )
  )

  ymax <- max(
    yy[
      is.finite(yy)
    ],
    na.rm = TRUE
  )

  ylim_top <- ymax * 1.075

  par(
    mar = c(
      4.8,
      5.0,
      2.5,
      1.0
    ),
    family = "sans",
    cex.axis = 1.06,
    cex.lab = 1.08
  )

  plot(
    xplot,
    yy,
    pch = 16,
    cex = 0.30,
    col = adjustcolor(
      COL_GRAY,
      alpha.f = 0.40
    ),
    xlab = "AD x Lag3KO interaction log2 fold change",
    ylab = expression(-log[10]("P value")),
    main = "Transcriptome-wide primary interaction",
    bty = "n",
    xlim = c(
      -xcap,
      xcap
    ),
    ylim = c(
      0,
      ylim_top
    ),
    cex.main = 1.10
  )

  points(
    xplot[down],
    yy[down],
    pch = 16,
    cex = 0.38,
    col = adjustcolor(
      COL_BLUE,
      alpha.f = 0.72
    )
  )

  points(
    xplot[up],
    yy[up],
    pch = 16,
    cex = 0.38,
    col = adjustcolor(
      COL_RED,
      alpha.f = 0.72
    )
  )

  abline(
    v = 0,
    lty = 2,
    lwd = 0.7,
    col = "#AAAAAA"
  )

  lab <- primary_sig[
    order(
      primary_sig$padj,
      -abs(
        primary_sig$log2FoldChange
      )
    ),
    ,
    drop = FALSE
  ]

  lab <- head(
    lab,
    min(
      6,
      nrow(lab)
    )
  )

  lab$plot_x <- pmax(
    -xcap,
    pmin(
      xcap,
      lab$log2FoldChange
    )
  )

  lab$plot_y <- -log10(
    pmax(
      lab$pvalue,
      .Machine$double.xmin
    )
  )

  place_side_labels <- function(
    tab,
    side = c(
      "left",
      "right"
    )
  ) {

    side <- match.arg(side)

    if (nrow(tab) == 0) {
      return(invisible(NULL))
    }

    tab <- tab[
      order(
        tab$plot_y,
        decreasing = TRUE
      ),
      ,
      drop = FALSE
    ]

    nlab <- nrow(tab)

    target_y <- seq(
      from = ylim_top * 0.955,
      to = max(
        ylim_top * 0.770,
        ylim_top * 0.955 -
          (nlab - 1) *
            ylim_top *
            0.042
      ),
      length.out = nlab
    )

    target_x <- if (
      side == "left"
    ) {
      -0.52 * xcap
    } else {
      0.52 * xcap
    }

    for (i in seq_len(nlab)) {

      line_end_x <- if (
        side == "left"
      ) {
        target_x + 0.08
      } else {
        target_x - 0.08
      }

      segments(
        tab$plot_x[i],
        tab$plot_y[i],
        line_end_x,
        target_y[i],
        col = "#737373",
        lwd = 0.48
      )

      text(
        target_x,
        target_y[i],
        labels = tab$gene[i],
        adj = if (
          side == "left"
        ) {
          c(1, 0.5)
        } else {
          c(0, 0.5)
        },
        cex = 0.55,
        col = COL_DARK,
        xpd = NA
      )
    }

    invisible(NULL)
  }

  place_side_labels(
    lab[
      lab$plot_x < 0,
      ,
      drop = FALSE
    ],
    "left"
  )

  place_side_labels(
    lab[
      lab$plot_x >= 0,
      ,
      drop = FALSE
    ],
    "right"
  )

  legend(
    "topright",
    legend = c(
      paste0(
        "q<0.05, positive (",
        N_UP,
        ")"
      ),
      paste0(
        "q<0.05, negative (",
        N_DOWN,
        ")"
      )
    ),
    pch = 16,
    col = c(
      COL_RED,
      COL_BLUE
    ),
    bty = "n",
    cex = 0.64,
    pt.cex = 0.84
  )

  mtext(
    paste0(
      "Display x-axis truncated at +/-",
      sprintf(
        "%.1f",
        xcap
      )
    ),
    side = 1,
    line = 3.25,
    adj = 1,
    cex = 0.55,
    col = COL_MID
  )

  panel_label(
    "B",
    x = -0.085,
    y = 1.065,
    cex = 1.36
  )
}

############################################################
# 10. MAIN C — TOP25 HEATMAP
############################################################

draw_main_C <- function() {

  z <- top_z

  nr <- nrow(z)
  nc <- ncol(z)

  cap <- max(
    2,
    as.numeric(
      quantile(
        abs(z),
        0.98,
        na.rm = TRUE
      )
    )
  )

  pal <- colorRampPalette(
    c(
      COL_BLUE,
      "#F7F7F7",
      COL_RED
    )
  )(
    121
  )

  breaks <- seq(
    -cap,
    cap,
    length.out = length(pal) + 1
  )

  par(
    mar = c(
      2.7,
      6.9,
      2.3,
      0.9
    ),
    family = "sans",
    cex.main = 1.10
  )

  plot(
    NA,
    xlim = c(
      0.5,
      nc + 0.5
    ),
    ylim = c(
      0.5,
      nr + 3.0
    ),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = "Top primary interaction genes",
    bty = "n"
  )

  for (i in seq_len(nr)) {

    yy <- nr - i + 1

    for (j in seq_len(nc)) {

      val <- max(
        -cap,
        min(
          cap,
          z[i, j]
        )
      )

      k <- findInterval(
        val,
        breaks,
        all.inside = TRUE
      )

      rect(
        j - 0.5,
        yy - 0.5,
        j + 0.5,
        yy + 0.5,
        col = pal[k],
        border = NA
      )
    }
  }

  for (j in seq_len(nc)) {

    g <- as.character(
      meta_ord$Genotype4[j]
    )

    a <- as.character(
      meta_ord$age_month[j]
    )

    rect(
      j - 0.5,
      nr + 0.80,
      j + 0.5,
      nr + 1.11,
      col = GENO_COL[g],
      border = NA
    )

    rect(
      j - 0.5,
      nr + 1.19,
      j + 0.5,
      nr + 1.50,
      col = AGE_COL[a],
      border = NA
    )
  }

  axis(
    2,
    at = rev(
      seq_len(nr)
    ),
    labels = rownames(z),
    las = 2,
    tick = FALSE,
    cex.axis = 0.69
  )

  block <- interaction(
    meta_ord$age_month,
    meta_ord$Genotype4,
    drop = TRUE,
    lex.order = TRUE
  )

  block_change <- which(
    block[-1] !=
      block[
        -length(block)
      ]
  )

  if (length(block_change) > 0) {
    abline(
      v = block_change + 0.5,
      col = "#FFFFFF",
      lwd = 0.75
    )
  }

  for (age in c(3, 6, 9)) {

    jj <- which(
      meta_ord$age_month == age
    )

    text(
      mean(range(jj)),
      nr + 1.94,
      paste0(age, " mo"),
      font = 2,
      cex = 0.63
    )
  }

  text(
    0.55,
    nr + 1.35,
    "Age",
    adj = c(0, 0.5),
    xpd = NA,
    cex = 0.50,
    col = COL_MID
  )

  text(
    0.55,
    nr + 0.96,
    "Genotype",
    adj = c(0, 0.5),
    xpd = NA,
    cex = 0.50,
    col = COL_MID
  )

  mtext(
    "Row z-score",
    side = 1,
    line = 1.05,
    adj = 1,
    cex = 0.55,
    col = COL_MID
  )

  panel_label(
    "C",
    x = -0.12,
    y = 1.07,
    cex = 1.36
  )
}

############################################################
# 11. MAIN D — POLISHED INTEGRATED MODULE MAP
############################################################

draw_main_D <- function() {

  dd <- direct[
    direct$module %in%
      module_order,
    ,
    drop = FALSE
  ]

  hh <- hetero[
    hetero$module %in%
      module_order,
    ,
    drop = FALSE
  ]

  effect_mat <- matrix(
    NA_real_,
    nrow = length(module_order),
    ncol = 3,
    dimnames = list(
      module_order,
      c(
        "3",
        "6",
        "9"
      )
    )
  )

  q_mat <- effect_mat

  for (m in module_order) {

    for (age in c(3, 6, 9)) {

      rr <- dd[
        dd$module == m &
          dd$age_month == age,
        ,
        drop = FALSE
      ]

      if (nrow(rr) == 1) {

        effect_mat[
          m,
          as.character(age)
        ] <- rr$direct_effect_KOFAD_minus_FAD

        q_mat[
          m,
          as.character(age)
        ] <- rr$BH_FDR_within_age
      }
    }
  }

  hetero_q <- hh$omnibus_3way_BH_FDR_7modules[
    match(
      module_order,
      hh$module
    )
  ]

  cap <- max(
    1,
    max(
      abs(effect_mat),
      na.rm = TRUE
    )
  )

  pal <- colorRampPalette(
    c(
      COL_BLUE,
      "#F7F7F7",
      COL_RED
    )
  )(
    151
  )

  par(
    mar = c(
      5.0,
      9.4,
      2.5,
      1.0
    ),
    family = "sans",
    cex.axis = 1.06
  )

  plot(
    NA,
    xlim = c(
      0.45,
      4.58
    ),
    ylim = c(
      0.45,
      length(module_order) + 0.62
    ),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = "Stage-dependent module remodeling",
    bty = "n",
    cex.main = 1.10
  )

  y_positions <- rev(
    seq_len(
      length(module_order)
    )
  )

  for (i in seq_along(module_order)) {

    m <- module_order[i]
    yy <- y_positions[i]

    for (j in 1:3) {

      val <- effect_mat[m, j]
      qv <- q_mat[m, j]

      val_clip <- max(
        -cap,
        min(
          cap,
          val
        )
      )

      idx <- round(
        (
          val_clip + cap
        ) /
          (
            2 * cap
          ) *
          150
      ) + 1

      idx <- max(
        1,
        min(
          151,
          idx
        )
      )

      rect(
        j - 0.40,
        yy - 0.38,
        j + 0.40,
        yy + 0.38,
        col = pal[idx],
        border = "#FFFFFF",
        lwd = 1.0
      )

      if (
        is.finite(qv) &&
          qv < 0.05
      ) {

        points(
          j,
          yy,
          pch = 16,
          cex = 0.54,
          col = if (
            abs(val_clip) >
              0.42 * cap
          ) {
            "#FFFFFF"
          } else {
            COL_DARK
          }
        )
      }
    }

    qh <- hetero_q[i]

    text(
      3.58,
      yy,
      labels = if (
        is.finite(qh)
      ) {
        if (
          qh < 0.001
        ) {
          "<0.001"
        } else {
          sprintf(
            "%.3f",
            qh
          )
        }
      } else {
        "NA"
      },
      cex = 0.67,
      font = if (
        is.finite(qh) &&
          qh < 0.05
      ) {
        2
      } else {
        1
      },
      col = if (
        is.finite(qh) &&
          qh < 0.05
      ) {
        COL_DARK
      } else {
        COL_MID
      }
    )
  }

  axis(
    2,
    at = y_positions,
    labels = display_name[
      module_order
    ],
    las = 2,
    tick = FALSE,
    cex.axis = 0.76
  )

  axis(
    1,
    at = 1:3,
    labels = c(
      "3 months",
      "6 months",
      "9 months"
    ),
    tick = FALSE,
    cex.axis = 0.76,
    line = -0.20
  )

  text(
    3.58,
    length(module_order) + 0.49,
    "3-way q",
    font = 2,
    cex = 0.67
  )

  key_x0 <- 4.02
  key_x1 <- 4.14
  key_y0 <- 1.20
  key_y1 <- 6.80

  key_breaks <- seq(
    key_y0,
    key_y1,
    length.out = 152
  )

  for (k in 1:151) {

    rect(
      key_x0,
      key_breaks[k],
      key_x1,
      key_breaks[k + 1],
      col = pal[k],
      border = NA
    )
  }

  text(
    (key_x0 + key_x1) / 2,
    length(module_order) + 0.49,
    "Effect",
    font = 2,
    cex = 0.63
  )

  text(
    4.20,
    key_y1,
    sprintf(
      "+%.1f",
      cap
    ),
    adj = c(0, 0.5),
    cex = 0.52,
    col = COL_MID
  )

  text(
    4.20,
    (key_y0 + key_y1) / 2,
    "0",
    adj = c(0, 0.5),
    cex = 0.52,
    col = COL_MID
  )

  text(
    4.20,
    key_y0,
    sprintf(
      "-%.1f",
      cap
    ),
    adj = c(0, 0.5),
    cex = 0.52,
    col = COL_MID
  )

  points(
    3.58,
    0.72,
    pch = 16,
    cex = 0.48,
    col = COL_DARK
  )

  text(
    3.68,
    0.72,
    "within-age BH q<0.05",
    adj = c(0, 0.5),
    cex = 0.55,
    col = COL_MID
  )

  mtext(
    "Direct effect: Lag3KO;5xFAD - 5xFAD module score",
    side = 1,
    line = 2.55,
    cex = 0.62,
    col = COL_MID
  )

  panel_label(
    "D",
    x = -0.105,
    y = 1.065,
    cex = 1.36
  )
}

############################################################
# 12. MAIN FIGURE COMPOSER
############################################################

draw_main_figure <- function() {

  layout(
    matrix(
      c(
        1,
        2,
        3,
        4
      ),
      nrow = 2,
      byrow = TRUE
    ),
    widths = c(
      0.84,
      1.16
    ),
    heights = c(
      0.91,
      1.09
    )
  )

  draw_main_A()
  draw_main_B()
  draw_main_C()
  draw_main_D()
}

cat("STEP 5: exporting polished main figure...\n")

pdf(
  file.path(
    OUT,
    "SCI3_Result3_MainFigure_HighImpact_v2.5.pdf"
  ),
  width = 14.0,
  height = 9.2,
  useDingbats = FALSE
)

draw_main_figure()
dev.off()

tiff(
  file.path(
    OUT,
    "SCI3_Result3_MainFigure_HighImpact_v2.5.tiff"
  ),
  width = 14.0,
  height = 9.2,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_main_figure()
dev.off()

png(
  file.path(
    OUT,
    "SCI3_Result3_MainFigure_HighImpact_v2.5.png"
  ),
  width = 14.0,
  height = 9.2,
  units = "in",
  res = 300
)

draw_main_figure()
dev.off()

############################################################
# 13. SUPPLEMENTARY A — FULL DIRECT-EFFECT FOREST
############################################################

draw_supp_A <- function() {

  dd <- direct[
    direct$module %in%
      module_order,
    ,
    drop = FALSE
  ]

  mod_plot <- rev(
    module_order
  )

  y_base <- seq_along(
    mod_plot
  )

  y_offset <- c(
    `3` = 0.22,
    `6` = 0,
    `9` = -0.22
  )

  xr <- range(
    c(
      dd$CI_low,
      dd$CI_high,
      0
    ),
    finite = TRUE
  )

  pad <- diff(xr) * 0.08

  if (
    !is.finite(pad) ||
      pad == 0
  ) {
    pad <- 0.2
  }

  par(
    mar = c(
      5.0,
      10.4,
      2.3,
      1.2
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = xr + c(-pad, pad),
    ylim = c(
      0.5,
      length(mod_plot) + 0.5
    ),
    yaxt = "n",
    xlab = "Direct module effect: Lag3KO;5xFAD - 5xFAD",
    ylab = "",
    main = "Age-specific Lag3KO effect in AD microglia",
    bty = "n"
  )

  abline(
    v = 0,
    lty = 2,
    lwd = 0.8,
    col = "#AAAAAA"
  )

  for (i in seq_along(mod_plot)) {

    m <- mod_plot[i]

    for (age in c(3, 6, 9)) {

      rr <- dd[
        dd$module == m &
          dd$age_month == age,
        ,
        drop = FALSE
      ]

      if (nrow(rr) != 1) {
        next
      }

      yy <- y_base[i] +
        y_offset[
          as.character(age)
        ]

      sig <- is.finite(
        rr$BH_FDR_within_age
      ) &&
        rr$BH_FDR_within_age < 0.05

      segments(
        rr$CI_low,
        yy,
        rr$CI_high,
        yy,
        col = AGE_COL[
          as.character(age)
        ],
        lwd = if (
          sig
        ) {
          1.8
        } else {
          1.0
        }
      )

      points(
        rr$direct_effect_KOFAD_minus_FAD,
        yy,
        pch = AGE_PCH[
          as.character(age)
        ],
        bg = if (
          sig
        ) {
          AGE_COL[
            as.character(age)
          ]
        } else {
          "#FFFFFF"
        },
        col = AGE_COL[
          as.character(age)
        ],
        cex = 0.95
      )
    }
  }

  axis(
    2,
    at = y_base,
    labels = display_name[
      mod_plot
    ],
    las = 2,
    tick = FALSE,
    cex.axis = 0.75
  )

  legend(
    x = 1.48,
    y = 1.78,
    legend = c(
      "3 months",
      "6 months",
      "9 months"
    ),
    pch = AGE_PCH,
    pt.bg = "#FFFFFF",
    col = AGE_COL,
    bty = "n",
    cex = 0.70,
    pt.cex = 0.92,
    x.intersp = 0.70,
    y.intersp = 0.92
  )

  mtext(
    "Filled symbols: BH q<0.05 within age",
    side = 1,
    line = 3.65,
    adj = 1,
    cex = 0.60,
    col = COL_MID
  )

  panel_label(
    "A",
    x = -0.10,
    y = 1.07,
    cex = 1.36
  )
}

############################################################
# 14. SUPPLEMENTARY B — AGE-RESOLVED PRIMARY GENES
############################################################

draw_supp_B <- function() {

  mat <- age_lfc_mat

  nr <- nrow(mat)

  if (nr == 0) {
    stop("Age-specific interaction matrix is empty.")
  }

  cap <- as.numeric(
    quantile(
      abs(
        as.vector(mat)
      ),
      0.975,
      na.rm = TRUE
    )
  )

  if (
    !is.finite(cap) ||
      cap <= 0
  ) {
    cap <- 1
  }

  pal <- colorRampPalette(
    c(
      COL_BLUE,
      "#F7F7F7",
      COL_RED
    )
  )(
    151
  )

  zplot <- mat
  zplot[zplot < -cap] <- -cap
  zplot[zplot > cap] <- cap

  par(
    mar = c(
      5.3,
      3.0,
      3.4,
      1.0
    ),
    family = "sans"
  )

  image(
    x = 1:3,
    y = seq_len(nrow(zplot)),
    z = t(zplot),
    col = pal,
    breaks = seq(
      -cap,
      cap,
      length.out = length(pal) + 1
    ),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = "Age-resolved transcriptome-wide interaction",
    useRaster = TRUE
  )

  mtext(
    paste0(
      N_AGE_RESOLVED,
      " of ",
      N_PRIMARY_SIG,
      " primary interaction genes with finite estimates in >=2 age strata"
    ),
    side = 3,
    line = 0.30,
    cex = 0.64,
    col = COL_MID
  )

  axis(
    1,
    at = 1:3,
    labels = c(
      "3 months",
      "6 months",
      "9 months"
    ),
    tick = FALSE,
    cex.axis = 0.78
  )

  mtext(
    "Age-specific AD x Lag3KO interaction coefficient",
    side = 1,
    line = 2.05,
    cex = 0.73
  )

  mtext(
    "Genes ordered by the 6-month coefficient; display scale truncated at the 97.5th percentile",
    side = 1,
    line = 3.45,
    cex = 0.54,
    col = COL_MID
  )

  panel_label(
    "B",
    x = -0.08,
    y = 1.07,
    cex = 1.36
  )
}

############################################################
# 15. SUPPLEMENTARY C — CONCORDANCE
############################################################

draw_supp_C <- function() {

  r <- age_cor

  lab <- c(
    "3 mo",
    "6 mo",
    "9 mo"
  )

  pal <- colorRampPalette(
    c(
      COL_BLUE,
      "#F7F7F7",
      COL_RED
    )
  )(
    101
  )

  par(
    mar = c(
      6.3,
      5.0,
      2.3,
      1.0
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.5,
      3.5
    ),
    ylim = c(
      0.2,
      3.5
    ),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = "Age-specific interaction concordance",
    bty = "n"
  )

  for (i in 1:3) {

    for (j in 1:3) {

      val <- r[i, j]

      idx <- round(
        (
          val + 1
        ) /
          2 *
          100
      ) + 1

      idx <- max(
        1,
        min(
          101,
          idx
        )
      )

      yy <- 4 - i

      rect(
        j - 0.46,
        yy - 0.46,
        j + 0.46,
        yy + 0.46,
        col = pal[idx],
        border = "#FFFFFF"
      )

      text(
        j,
        yy,
        sprintf(
          "\u03c1 = %.2f",
          val
        ),
        cex = 0.77,
        font = if (
          i == j
        ) {
          2
        } else {
          1
        }
      )
    }
  }

  axis(
    1,
    at = 1:3,
    labels = lab,
    tick = FALSE,
    cex.axis = 0.81
  )

  axis(
    2,
    at = 3:1,
    labels = lab,
    tick = FALSE,
    las = 2,
    cex.axis = 0.81
  )

  # Three separate footer lines are easier to read than a single
  # compressed sentence in a half-width supplementary panel.
  mtext(
    paste0(
      "3 vs 6 mo: ",
      sprintf(
        "%.1f%%",
        100 *
          switch_df$opposite_sign_fraction[
            switch_df$comparison == "3 vs 6 months"
          ]
      ),
      " opposite sign"
    ),
    side = 1,
    line = 3.15,
    cex = 0.56,
    col = COL_MID
  )

  mtext(
    paste0(
      "6 vs 9 mo: ",
      sprintf(
        "%.1f%%",
        100 *
          switch_df$opposite_sign_fraction[
            switch_df$comparison == "6 vs 9 months"
          ]
      ),
      " opposite sign"
    ),
    side = 1,
    line = 3.75,
    cex = 0.56,
    col = COL_MID
  )

  mtext(
    paste0(
      "3 vs 9 mo: ",
      sprintf(
        "%.1f%%",
        100 *
          switch_df$opposite_sign_fraction[
            switch_df$comparison == "3 vs 9 months"
          ]
      ),
      " opposite sign"
    ),
    side = 1,
    line = 4.35,
    cex = 0.56,
    col = COL_MID
  )

  panel_label(
    "C",
    x = -0.10,
    y = 1.07,
    cex = 1.36
  )
}

############################################################
# 16. SUPPLEMENTARY D — FULL LAG3 VALIDATION
############################################################

draw_supp_D <- function() {

  lag3 <- gate[
    gate$gene == "Lag3",
    ,
    drop = FALSE
  ]

  if (nrow(lag3) == 0) {
    stop("Lag3 gate data not found.")
  }

  lag3$age_month <- as.integer(
    lag3$age_month
  )

  lag3$Genotype4 <- factor(
    lag3$Genotype4,
    levels = geno_levels
  )

  par(
    mar = c(
      4.4,
      4.8,
      2.3,
      1.0
    ),
    family = "sans"
  )

  ylim <- range(
    lag3$log2_normalized_count,
    finite = TRUE
  )

  ylim <- ylim +
    c(
      -0.10,
      0.12
    ) *
      diff(ylim)

  plot(
    NA,
    xlim = c(
      2.6,
      9.4
    ),
    ylim = ylim,
    xaxt = "n",
    xlab = "Age (months)",
    ylab = expression(log[2]("normalized Lag3 count + 1")),
    main = "Lag3 knockout validation",
    bty = "n"
  )

  axis(
    1,
    at = c(3, 6, 9),
    labels = c("3", "6", "9")
  )

  xoffset <- c(
    WT = -0.17,
    FAD = -0.055,
    Lag3KO = 0.055,
    Lag3KO_FAD = 0.17
  )

  for (g in geno_levels) {

    gm_age <- c(3, 6, 9)
    gm_mean <- rep(NA_real_, 3)

    for (j in seq_along(gm_age)) {

      age <- gm_age[j]

      vals <- lag3$log2_normalized_count[
        lag3$age_month == age &
          as.character(
            lag3$Genotype4
          ) == g
      ]

      xx <- jitter(
        rep(
          age + xoffset[g],
          length(vals)
        ),
        amount = 0.035
      )

      points(
        xx,
        vals,
        pch = 21,
        bg = adjustcolor(
          GENO_COL[g],
          alpha.f = 0.55
        ),
        col = "#3A3A3A",
        cex = 0.80
      )

      gm_mean[j] <- mean(vals)
    }

    lines(
      gm_age + xoffset[g],
      gm_mean,
      col = GENO_COL[g],
      lwd = if (
        g %in%
          c(
            "FAD",
            "Lag3KO_FAD"
          )
      ) {
        1.7
      } else {
        1.1
      }
    )

    points(
      gm_age + xoffset[g],
      gm_mean,
      pch = 21,
      bg = GENO_COL[g],
      col = "#333333",
      cex = 0.97
    )
  }

  legend(
    "topright",
    inset = c(
      0.035,
      0.020
    ),
    legend = c(
      "WT",
      "5xFAD",
      "Lag3-/-",
      "Lag3-/-; 5xFAD"
    ),
    pch = 21,
    pt.bg = GENO_COL,
    col = "#333333",
    bty = "n",
    cex = 0.70,
    pt.cex = 0.88,
    x.intersp = 0.65,
    y.intersp = 0.92
  )

  panel_label(
    "D",
    x = -0.09,
    y = 1.07,
    cex = 1.36
  )
}

############################################################
# 17. SUPPLEMENTARY FIGURE COMPOSER
############################################################

draw_supp_figure <- function() {

  layout(
    matrix(
      c(
        1,
        2,
        3,
        4
      ),
      nrow = 2,
      byrow = TRUE
    ),
    widths = c(
      1.12,
      0.88
    ),
    heights = c(
      1.02,
      0.98
    )
  )

  draw_supp_A()
  draw_supp_B()
  draw_supp_C()
  draw_supp_D()
}

cat("STEP 6: exporting polished Supplementary Figure S1...\n")

pdf(
  file.path(
    OUT,
    "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.pdf"
  ),
  width = 14.0,
  height = 9.4,
  useDingbats = FALSE
)

draw_supp_figure()
dev.off()

tiff(
  file.path(
    OUT,
    "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.tiff"
  ),
  width = 14.0,
  height = 9.4,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_supp_figure()
dev.off()

png(
  file.path(
    OUT,
    "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.png"
  ),
  width = 14.0,
  height = 9.4,
  units = "in",
  res = 300
)

draw_supp_figure()
dev.off()

############################################################
# 18. UPDATED FIGURE LEGEND DRAFT
############################################################

legend_text <- c(
  "RESULT3 MAIN FIGURE — SUBMISSION-POLISH LEGEND DRAFT",
  "",
  "Lag3 deletion reshapes AD-associated microglial transcription in a disease-stage-dependent manner.",
  "",
  "(A) Experimental and analytical strategy for GSE307127. FACS-purified hippocampal microglia from 36 female mice were profiled across four genotypes (WT, 5xFAD, Lag3-/-, and Lag3-/-; 5xFAD), three ages (3, 6, and 9 months), and three biological replicates per genotype-age combination. The prespecified primary analysis tested the age-adjusted AD x Lag3KO interaction, followed by formal disease-stage heterogeneity analysis. The inset shows marked depletion of Lag3 transcript in knockout backgrounds across ages.",
  "",
  "(B) Transcriptome-wide age-adjusted AD x Lag3KO interaction. Genes with BH-adjusted q<0.05 are shown according to the sign of the interaction coefficient. The x-axis is truncated for visualization only; inferential statistics use the unmodified DESeq2 estimates.",
  "",
  "(C) Row-z-scored VST expression of the 25 most significant primary interaction genes across all 36 biological samples, ordered by age, genotype, and replicate; genes are hierarchically ordered for visualization.",
  "",
  "(D) Integrated stage-resolved remodeling of prespecified frozen microglial programmes. Tile color represents the direct Lag3KO;5xFAD minus 5xFAD module-score effect at each age; filled dots denote BH q<0.05 across seven modules within the corresponding age. The right column reports BH-adjusted q values from the formal Age x AD x Lag3KO omnibus heterogeneity test.",
  "",
  "SUPPLEMENTARY FIGURE S1 — SUBMISSION-POLISH LEGEND DRAFT",
  "",
  "Stage-resolved transcriptome and module-level validation of Lag3-dependent microglial remodeling.",
  "",
  "(A) Full age-specific direct Lag3KO;5xFAD minus 5xFAD effects for the seven prespecified frozen modules. Symbols denote estimated module-score differences and horizontal lines show 95% confidence intervals; filled symbols indicate BH q<0.05 within age.",
  "",
  paste0(
    "(B) Age-resolved transcriptome-wide interaction. Age-specific AD x Lag3KO interaction coefficients are shown for ",
    N_AGE_RESOLVED,
    " of ",
    N_PRIMARY_SIG,
    " primary interaction genes with finite estimates in at least two age strata. Genes are ordered by the 6-month coefficient; the display scale is truncated symmetrically at the 97.5th percentile of absolute coefficients."
  ),
  "",
  "(C) Spearman concordance of age-specific interaction coefficients among age-resolved primary interaction genes. The footer reports the fraction of genes with opposite coefficient signs between each age pair.",
  "",
  "(D) Lag3 expression as a genetic perturbation-validation gate. Points represent individual mice and connected symbols show genotype-specific means across ages. Knockout groups retain low residual reads at later ages but show marked transcript depletion relative to WT and 5xFAD controls."
)

writeLines(
  legend_text,
  file.path(
    OUT,
    "SCI3_Result3_Figure_Legend_HighImpact_v2.5.txt"
  )
)

############################################################
# 19. SUMMARY / MANIFEST / SAFE RUNTIME
############################################################

summary_df <- data.frame(
  metric = c(
    "primary_interaction_q_lt_0.05",
    "primary_positive_interaction",
    "primary_negative_interaction",
    "formal_heterogeneous_modules_q_lt_0.05",
    "top_genes_in_main_heatmap",
    "age_resolved_primary_interaction_genes"
  ),
  value = c(
    N_PRIMARY_SIG,
    N_UP,
    N_DOWN,
    sum(
      hetero$omnibus_3way_BH_FDR_7modules < 0.05,
      na.rm = TRUE
    ),
    nrow(top_z),
    N_AGE_RESOLVED
  ),
  stringsAsFactors = FALSE
)

write.csv(
  summary_df,
  file.path(
    SOURCE_OUT,
    "Result3_HighImpact_v2.5_summary.csv"
  ),
  row.names = FALSE
)

runtime_info <- c(
  paste0(
    "R.version.string: ",
    R.version.string
  ),
  paste0(
    "Platform: ",
    R.version$platform
  ),
  paste0(
    "Primary significant genes: ",
    N_PRIMARY_SIG
  ),
  paste0(
    "Age-resolved primary genes: ",
    N_AGE_RESOLVED
  ),
  paste0(
    "Main heatmap genes: ",
    nrow(top_z)
  ),
  paste0(
    "Output directory: ",
    OUT
  )
)

writeLines(
  runtime_info,
  file.path(
    OUT,
    "runtimeInfo_SAFE.txt"
  )
)

manifest <- c(
  "SCI3 Result3 High-Impact Figure v2.5 — Final Lock",
  "",
  "MAIN FIGURE:",
  "SCI3_Result3_MainFigure_HighImpact_v2.5.pdf",
  "SCI3_Result3_MainFigure_HighImpact_v2.5.tiff",
  "SCI3_Result3_MainFigure_HighImpact_v2.5.png",
  "",
  "SUPPLEMENTARY FIGURE S1:",
  "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.pdf",
  "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.tiff",
  "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.png",
  "",
  "LEGEND:",
  "SCI3_Result3_Figure_Legend_HighImpact_v2.5.txt",
  "",
  "SOURCE DATA:",
  "Figure_Source_Data/",
  "",
  "RUNTIME:",
  "runtimeInfo_SAFE.txt"
)

writeLines(
  manifest,
  file.path(
    OUT,
    "RESULT3_FIGURE_OUTPUT_MANIFEST_HighImpact_v2.5.txt"
  )
)

cat("\n============================================================\n")
cat("SCI3 Result3 High-Impact Figure v2.5 COMPLETE\n")
cat("============================================================\n")
cat("Main figure:\n")
cat(
  file.path(
    OUT,
    "SCI3_Result3_MainFigure_HighImpact_v2.5.pdf"
  ),
  "\n"
)
cat("Supplementary Figure S1:\n")
cat(
  file.path(
    OUT,
    "SCI3_Result3_SuppFigure_S1_HighImpact_v2.5.pdf"
  ),
  "\n"
)
cat("Source data:\n")
cat(
  SOURCE_OUT,
  "\n"
)
cat("============================================================\n")

