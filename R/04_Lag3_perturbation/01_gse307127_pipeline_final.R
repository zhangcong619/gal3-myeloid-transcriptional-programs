############################################################
# SCI3_Result3_GSE307127_pipeline_v1.0.1_RUNTIME_FIX.R
#
# SCI3 Result3 — LAG3 genetic adjudication in AD microglia
#
# Dataset:
#   GSE307127
#   Bulk RNA-seq of FACS-purified hippocampal microglia
#
# PRIMARY MODEL:
#   ~ AgeF + AD * Lag3Status
#
# PRIMARY COEFFICIENT:
#   AD x Lag3KO interaction
#
# Notes:
#   - Raw counts are used for DESeq2 inference.
#   - RPKM is NOT used for differential-expression inference.
#   - Result2 frozen modules are analyzed a priori.
#   - Result1 GRN-core projection is exploratory only and can never
#     stop the primary Result3 pipeline.
#   - sessionInfo() is intentionally NOT called because this user's
#     R installation has previously triggered:
#       x$Priority: $ operator is invalid for atomic vectors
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
set.seed(20260902)

############################################################
# 0. PATHS
############################################################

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

BASE <- gal3_path("E:/AD3/Result 3")

COUNTS_FILE <- file.path(BASE, "GSE307127_Counts.Raw.txt.gz")
RPKM_FILE <- file.path(BASE, "GSE307127_RPKM.values.txt.gz")
SOFT_FILE <- file.path(BASE, "GSE307127_family.soft.gz")
SERIES_MATRIX_FILE <- file.path(BASE, "GSE307127_series_matrix.txt.gz")

FROZEN_DIR <- gal3_path("E:/AD3/SCI3_Frozen_External_GeneSets_v1")

OUT <- file.path(
  BASE,
  "SCI3_Result3_GSE307127_v1.0.1_output"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

ALLOW_ORDER_FALLBACK <- TRUE
MIN_TOTAL_COUNT <- 10
PCA_TOP_N <- 1000

cat("====================================================\n")
cat("SCI3 Result3 — GSE307127 pipeline v1.0.1 RUNTIME FIX\n")
cat("====================================================\n")
cat("Counts file:\n", COUNTS_FILE, "\n")
cat("Output:\n", OUT, "\n\n")

if (!file.exists(COUNTS_FILE)) {
  stop(paste0("Counts file not found:\n", COUNTS_FILE))
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("Package DESeq2 is required. Please install DESeq2 first.")
}

suppressPackageStartupMessages(
  library(DESeq2)
)

############################################################
# 1. EXPECTED METADATA
############################################################

ages <- c(3, 6, 9)

genotype_order <- c(
  "WT",
  "FAD",
  "Lag3KO",
  "Lag3KO_FAD"
)

expected_list <- list()
k <- 1

for (age in ages) {
  for (geno in genotype_order) {
    for (replicate in 1:3) {

      expected_list[[k]] <- data.frame(
        geo_order = k,
        GSM = paste0("GSM", 9216950 + k),
        age_month = age,
        replicate = replicate,
        Genotype4 = geno,
        stringsAsFactors = FALSE
      )

      k <- k + 1
    }
  }
}

expected_meta <- do.call(
  rbind,
  expected_list
)

expected_meta$AD <- ifelse(
  expected_meta$Genotype4 %in% c("FAD", "Lag3KO_FAD"),
  "AD",
  "NoAD"
)

expected_meta$Lag3Status <- ifelse(
  expected_meta$Genotype4 %in% c("Lag3KO", "Lag3KO_FAD"),
  "KO",
  "WT"
)

expected_meta$AD_num <- ifelse(
  expected_meta$AD == "AD",
  1,
  0
)

expected_meta$Lag3KO_num <- ifelse(
  expected_meta$Lag3Status == "KO",
  1,
  0
)

write.csv(
  expected_meta,
  file.path(OUT, "00_expected_GEO_metadata.csv"),
  row.names = FALSE
)

############################################################
# 2. READ RAW COUNTS
############################################################

cat("STEP 1: reading raw counts...\n")

raw <- read.delim(
  gzfile(COUNTS_FILE),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

cat(
  "Raw table dimensions:",
  nrow(raw),
  "rows x",
  ncol(raw),
  "columns\n"
)

numeric_fraction <- function(v) {
  if (is.numeric(v)) return(1)
  vv <- suppressWarnings(as.numeric(v))
  mean(!is.na(vv))
}

num_frac <- vapply(
  raw,
  numeric_fraction,
  numeric(1)
)

cn <- colnames(raw)

gsm_named <- grepl(
  "GSM[0-9]+",
  cn,
  ignore.case = TRUE
)

if (sum(gsm_named) == 36) {

  sample_idx <- which(gsm_named)
  sample_detection_method <- "36 GSM-labelled columns"

} else {

  numeric_like <- which(
    num_frac >= 0.98
  )

  if (length(numeric_like) < 36) {
    stop(
      paste0(
        "Could not detect 36 numeric count columns. Detected: ",
        length(numeric_like)
      )
    )
  }

  sample_idx <- tail(
    numeric_like,
    36
  )

  sample_detection_method <- "last 36 numeric-like columns"
}

annotation_idx <- setdiff(
  seq_len(ncol(raw)),
  sample_idx
)

cat(
  "Detected sample columns:",
  length(sample_idx),
  "\n"
)

cat(
  "Sample-column detection:",
  sample_detection_method,
  "\n"
)

cat(
  "Annotation columns:",
  paste(colnames(raw)[annotation_idx], collapse = " | "),
  "\n"
)

ann_names <- colnames(raw)[annotation_idx]

choose_gene_column <- function(ann_names) {

  p1 <- grep(
    "gene.?symbol|symbol",
    ann_names,
    ignore.case = TRUE
  )

  if (length(p1) > 0) return(ann_names[p1[1]])

  p2 <- grep(
    "gene.?name|external.?gene",
    ann_names,
    ignore.case = TRUE
  )

  if (length(p2) > 0) return(ann_names[p2[1]])

  p3 <- grep(
    "^gene$|geneid|gene_id|gene",
    ann_names,
    ignore.case = TRUE
  )

  if (length(p3) > 0) return(ann_names[p3[1]])

  ann_names[1]
}

gene_col <- choose_gene_column(
  ann_names
)

cat(
  "Selected gene identifier column:",
  gene_col,
  "\n"
)

gene_id <- trimws(
  as.character(
    raw[[gene_col]]
  )
)

counts <- as.matrix(
  raw[, sample_idx, drop = FALSE]
)

storage.mode(counts) <- "numeric"

if (any(!is.finite(counts))) {
  stop("Count matrix contains non-finite values.")
}

if (any(counts < 0)) {
  stop("Count matrix contains negative values.")
}

max_noninteger <- max(
  abs(counts - round(counts))
)

cat(
  "Maximum non-integer deviation:",
  signif(max_noninteger, 4),
  "\n"
)

counts <- round(counts)

keep_gene <- !is.na(gene_id) & gene_id != ""

gene_id <- gene_id[keep_gene]
counts <- counts[keep_gene, , drop = FALSE]

if (mean(grepl("^ENSMUSG", gene_id)) > 0.50) {
  gene_id <- sub("\\.[0-9]+$", "", gene_id)
}

if (anyDuplicated(gene_id) > 0) {

  counts <- rowsum(
    counts,
    group = gene_id,
    reorder = FALSE
  )

} else {

  rownames(counts) <- gene_id
}

rm(raw)

cat(
  "Final count matrix:",
  nrow(counts),
  "genes x",
  ncol(counts),
  "samples\n"
)

############################################################
# 3. RESOLVE SAMPLE METADATA
############################################################

cat("\nSTEP 2: resolving sample metadata...\n")

count_colnames <- colnames(counts)

extract_gsm <- function(s) {

  s2 <- toupper(s)

  hit <- regexpr(
    "GSM[0-9]+",
    s2
  )

  if (hit[1] < 0) return(NA_character_)

  regmatches(
    s2,
    hit
  )
}

resolved_gsm <- vapply(
  count_colnames,
  extract_gsm,
  character(1)
)

resolution_method <- rep(
  NA_character_,
  length(count_colnames)
)

direct_ok <- !is.na(resolved_gsm) &
  resolved_gsm %in%
  expected_meta$GSM

resolution_method[direct_ok] <- "GSM"

unresolved <- which(
  is.na(resolved_gsm) |
    !resolved_gsm %in%
    expected_meta$GSM
)

if (length(unresolved) > 0) {

  if (
    ALLOW_ORDER_FALLBACK &&
      length(count_colnames) == 36
  ) {

    cat("\nWARNING: sample labels were not fully resolvable.\n")
    cat("Using GEO order fallback for all 36 columns.\n")

    resolved_gsm <- expected_meta$GSM
    resolution_method[] <- "GEO_order_fallback"

  } else {

    stop("Sample metadata could not be resolved safely.")
  }
}

if (anyDuplicated(resolved_gsm) > 0) {
  stop("Resolved GSM IDs are duplicated.")
}

meta <- expected_meta[
  match(resolved_gsm, expected_meta$GSM),
  ,
  drop = FALSE
]

meta$count_column <- count_colnames
meta$resolution_method <- resolution_method

meta$AgeF <- factor(
  meta$age_month,
  levels = c(3, 6, 9)
)

meta$AD <- factor(
  meta$AD,
  levels = c("NoAD", "AD")
)

meta$Lag3Status <- factor(
  meta$Lag3Status,
  levels = c("WT", "KO")
)

meta$Genotype4 <- factor(
  meta$Genotype4,
  levels = c("WT", "FAD", "Lag3KO", "Lag3KO_FAD")
)

rownames(meta) <- colnames(counts)

write.csv(
  meta,
  file.path(OUT, "01_resolved_sample_metadata.csv"),
  row.names = FALSE
)

cat("Metadata resolution methods:\n")
print(table(meta$resolution_method))

cat("\nDesign counts:\n")
print(with(meta, table(AgeF, Genotype4)))

############################################################
# 4. FILTER COUNTS
############################################################

cat("\nSTEP 3: filtering low-count genes...\n")

keep <- rowSums(counts) >= MIN_TOTAL_COUNT

counts_filt <- counts[
  keep,
  ,
  drop = FALSE
]

cat(
  "Genes retained:",
  nrow(counts_filt),
  "/",
  nrow(counts),
  "\n"
)

write.csv(
  data.frame(
    metric = c("genes_raw", "genes_after_filter", "samples"),
    value = c(nrow(counts), nrow(counts_filt), ncol(counts_filt))
  ),
  file.path(OUT, "02_count_filter_audit.csv"),
  row.names = FALSE
)

############################################################
# 5. PRIMARY DESEQ2 INTERACTION MODEL
############################################################

cat("\nSTEP 4: primary DESeq2 interaction model...\n")

dds_int <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = meta,
  design = ~ AgeF + AD * Lag3Status
)

dds_int <- DESeq(
  dds_int,
  quiet = TRUE
)

rn_int <- resultsNames(dds_int)

writeLines(
  rn_int,
  file.path(OUT, "03_primary_DESeq2_resultsNames.txt")
)

cat("Primary model coefficients:\n")
print(rn_int)

interaction_candidates <- grep(
  "AD.*Lag3Status|Lag3Status.*AD",
  rn_int,
  value = TRUE
)

interaction_candidates <- interaction_candidates[
  grepl("Lag3Status", interaction_candidates) &
    grepl("AD", interaction_candidates)
]

if (length(interaction_candidates) != 1) {
  stop("Could not uniquely identify AD x Lag3 interaction coefficient.")
}

interaction_name <- interaction_candidates[1]

cat(
  "Primary interaction coefficient:",
  interaction_name,
  "\n"
)

res_interaction <- results(
  dds_int,
  name = interaction_name,
  alpha = 0.05
)

res_interaction_df <- data.frame(
  gene = rownames(res_interaction),
  as.data.frame(res_interaction),
  stringsAsFactors = FALSE
)

res_interaction_df <- res_interaction_df[
  order(
    res_interaction_df$padj,
    res_interaction_df$pvalue
  ),
  ,
  drop = FALSE
]

write.csv(
  res_interaction_df,
  file.path(OUT, "04_PRIMARY_DESeq2_ADxLag3KO_interaction.csv"),
  row.names = FALSE
)

cat(
  "Primary interaction genes padj<0.05:",
  sum(res_interaction_df$padj < 0.05, na.rm = TRUE),
  "\n"
)

############################################################
# 6. AGE-ADJUSTED SIMPLE CONTRASTS
############################################################

cat("\nSTEP 5: age-adjusted simple genotype contrasts...\n")

dds_group <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = meta,
  design = ~ AgeF + Genotype4
)

dds_group <- DESeq(
  dds_group,
  quiet = TRUE
)

save_result_csv <- function(res, filename) {

  df <- data.frame(
    gene = rownames(res),
    as.data.frame(res),
    stringsAsFactors = FALSE
  )

  df <- df[
    order(df$padj, df$pvalue),
    ,
    drop = FALSE
  ]

  write.csv(
    df,
    file.path(OUT, filename),
    row.names = FALSE
  )

  invisible(df)
}

res_FAD_vs_WT <- results(
  dds_group,
  contrast = c("Genotype4", "FAD", "WT"),
  alpha = 0.05
)

res_KOFAD_vs_FAD <- results(
  dds_group,
  contrast = c("Genotype4", "Lag3KO_FAD", "FAD"),
  alpha = 0.05
)

res_KO_vs_WT <- results(
  dds_group,
  contrast = c("Genotype4", "Lag3KO", "WT"),
  alpha = 0.05
)

save_result_csv(
  res_FAD_vs_WT,
  "05_DESeq2_FAD_vs_WT_age_adjusted.csv"
)

save_result_csv(
  res_KOFAD_vs_FAD,
  "06_DESeq2_Lag3KO_FAD_vs_FAD_age_adjusted.csv"
)

save_result_csv(
  res_KO_vs_WT,
  "07_DESeq2_Lag3KO_vs_WT_age_adjusted.csv"
)

############################################################
# 7. VST + MANUAL PCA
############################################################

cat("\nSTEP 6: VST + manual PCA...\n")

vsd <- vst(
  dds_group,
  blind = FALSE
)

expr_vst <- assay(vsd)

gene_var <- apply(
  expr_vst,
  1,
  var
)

gene_var[!is.finite(gene_var)] <- 0

var_genes <- names(
  sort(
    gene_var,
    decreasing = TRUE
  )
)

var_genes <- var_genes[
  gene_var[var_genes] > 0
]

var_genes <- head(
  var_genes,
  min(PCA_TOP_N, length(var_genes))
)

pca_input <- t(
  expr_vst[
    var_genes,
    ,
    drop = FALSE
  ]
)

pca_sd <- apply(
  pca_input,
  2,
  sd
)

pca_input <- pca_input[
  ,
  is.finite(pca_sd) & pca_sd > 0,
  drop = FALSE
]

pca <- prcomp(
  pca_input,
  center = TRUE,
  scale. = TRUE
)

pc_var <- (
  pca$sdev^2 /
    sum(pca$sdev^2)
) * 100

pca_df <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  meta,
  stringsAsFactors = FALSE
)

write.csv(
  pca_df,
  file.path(OUT, "08_PCA_coordinates.csv"),
  row.names = FALSE
)

############################################################
# 8. LAG3 EXPRESSION / KO GATE
############################################################

cat("\nSTEP 7: Lag3 expression / KO validation gate...\n")

norm_counts <- counts(
  dds_group,
  normalized = TRUE
)

find_gene_ci <- function(target, genes) {

  idx <- which(
    toupper(genes) ==
      toupper(target)
  )

  if (length(idx) == 0) {
    return(NA_integer_)
  }

  idx[1]
}

gate_genes <- c(
  "Lag3",
  "Lgals3",
  "Trem2",
  "Tyrobp"
)

gate_outputs <- list()

for (g in gate_genes) {

  idx <- find_gene_ci(
    g,
    rownames(norm_counts)
  )

  if (is.na(idx)) {

    cat(
      "Gate gene not found:",
      g,
      "\n"
    )

    next
  }

  tmp <- data.frame(
    gene = g,
    sample = colnames(norm_counts),
    normalized_count = as.numeric(norm_counts[idx, ]),
    log2_normalized_count = log2(as.numeric(norm_counts[idx, ]) + 1),
    meta,
    stringsAsFactors = FALSE
  )

  gate_outputs[[g]] <- tmp
}

if (length(gate_outputs) > 0) {

  gate_df <- do.call(
    rbind,
    gate_outputs
  )

  write.csv(
    gate_df,
    file.path(OUT, "09_gate_gene_normalized_expression.csv"),
    row.names = FALSE
  )

  gate_summary <- aggregate(
    log2_normalized_count ~ gene + age_month + Genotype4,
    data = gate_df,
    FUN = function(x) {
      c(
        mean = mean(x),
        sd = sd(x),
        n = length(x)
      )
    }
  )

  gate_summary_out <- data.frame(
    gene = gate_summary$gene,
    age_month = gate_summary$age_month,
    Genotype4 = gate_summary$Genotype4,
    mean_log2_norm = gate_summary$log2_normalized_count[, "mean"],
    sd_log2_norm = gate_summary$log2_normalized_count[, "sd"],
    n = gate_summary$log2_normalized_count[, "n"],
    stringsAsFactors = FALSE
  )

  write.csv(
    gate_summary_out,
    file.path(OUT, "10_gate_gene_group_summary.csv"),
    row.names = FALSE
  )
}

############################################################
# 9. FROZEN RESULT2 MODULES
############################################################

cat("\nSTEP 8: projecting frozen modules...\n")

module_files <- c(
  DAM_canonical = "DAM_canonical_v1.tsv",
  DAM_effector = "DAM_effector_no_TREM2_TYROBP_v1.tsv",
  TREM2_TYROBP_SYK = "TREM2_TYROBP_SYK_core_v1.tsv",
  Cathepsin_LMP = "Cathepsin_LMP_proxy_v1.tsv",
  NLRP3_inflammasome = "NLRP3_inflammasome_core_v1.tsv",
  Homeostatic_Microglia = "Homeostatic_Microglia_core_v1.tsv",
  TLR4_MyD88_NFkB = "TLR4_MyD88_NFkB_core_v1.tsv"
)

read_frozen_mouse_genes <- function(filename) {
  module_name <- names(module_files)[module_files == filename][1]
  if (!is.na(module_name) && !file.exists(file.path(FROZEN_DIR, filename))) return(frozen_modules[[module_name]])

  f <- file.path(
    FROZEN_DIR,
    filename
  )

  if (!file.exists(f)) {
    stop(paste0("Frozen module file not found:\n", f))
  }

  tab <- read.delim(
    f,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if ("gene_symbol_mouse" %in% colnames(tab)) {

    genes <- tab$gene_symbol_mouse

  } else {

    overlap_n <- sapply(
      tab,
      function(v) {
        sum(
          toupper(as.character(v)) %in%
            toupper(rownames(expr_vst)),
          na.rm = TRUE
        )
      }
    )

    best_col <- names(
      which.max(overlap_n)
    )

    genes <- tab[[best_col]]
  }

  genes <- unique(
    trimws(
      as.character(genes)
    )
  )

  genes[
    !is.na(genes) &
      genes != ""
  ]
}

expr_upper <- toupper(
  rownames(expr_vst)
)

module_score_df <- data.frame(
  sample = colnames(expr_vst),
  stringsAsFactors = FALSE
)

overlap_audit <- list()

for (m in names(module_files)) {

  genes <- read_frozen_mouse_genes(
    module_files[m]
  )

  idx <- match(
    toupper(genes),
    expr_upper
  )

  idx <- unique(
    idx[
      !is.na(idx)
    ]
  )

  matched_genes <- rownames(expr_vst)[idx]

  cat(
    m,
    "matched genes:",
    length(matched_genes),
    "/",
    length(genes),
    "\n"
  )

  overlap_audit[[m]] <- data.frame(
    module = m,
    requested_gene = genes,
    matched = toupper(genes) %in% toupper(matched_genes),
    stringsAsFactors = FALSE
  )

  if (length(matched_genes) < 2) {

    warning(
      paste0(
        "Skipping module ",
        m,
        ": fewer than 2 genes matched."
      )
    )

    next
  }

  mm <- expr_vst[
    matched_genes,
    ,
    drop = FALSE
  ]

  gene_sd <- apply(
    mm,
    1,
    sd
  )

  mm <- mm[
    is.finite(gene_sd) &
      gene_sd > 0,
    ,
    drop = FALSE
  ]

  zz <- t(
    scale(
      t(mm)
    )
  )

  zz[!is.finite(zz)] <- NA_real_

  module_score_df[[m]] <- colMeans(
    zz,
    na.rm = TRUE
  )
}

overlap_audit_df <- do.call(
  rbind,
  overlap_audit
)

write.csv(
  overlap_audit_df,
  file.path(OUT, "11_frozen_module_gene_overlap_audit.csv"),
  row.names = FALSE
)

module_score_df <- cbind(
  module_score_df,
  meta[
    match(
      module_score_df$sample,
      rownames(meta)
    ),
    ,
    drop = FALSE
  ]
)

write.csv(
  module_score_df,
  file.path(OUT, "12_frozen_module_scores.csv"),
  row.names = FALSE
)

############################################################
# 10. PRIMARY MODULE INTERACTION TESTS
############################################################

cat("\nSTEP 9: primary frozen-module interaction tests...\n")

detected_modules <- intersect(
  names(module_files),
  colnames(module_score_df)
)

module_primary_list <- list()

for (m in detected_modules) {

  dd <- module_score_df

  fit <- lm(
    dd[[m]] ~ AgeF + AD_num * Lag3KO_num,
    data = dd
  )

  coef_name <- "AD_num:Lag3KO_num"

  sm <- summary(fit)$coefficients
  ci <- confint(fit)

  fit_group_wt <- lm(
    dd[[m]] ~ AgeF + Genotype4,
    data = dd
  )

  sm_wt <- summary(
    fit_group_wt
  )$coefficients

  dd$GenotypeFADref <- relevel(
    dd$Genotype4,
    ref = "FAD"
  )

  fit_group_fad <- lm(
    dd[[m]] ~ AgeF + GenotypeFADref,
    data = dd
  )

  sm_fad <- summary(
    fit_group_fad
  )$coefficients

  fad_coef <- "Genotype4FAD"
  ko_fad_coef <- "GenotypeFADrefLag3KO_FAD"

  module_primary_list[[m]] <- data.frame(
    module = m,
    interaction_beta = sm[coef_name, "Estimate"],
    interaction_CI_low = ci[coef_name, 1],
    interaction_CI_high = ci[coef_name, 2],
    interaction_P = sm[coef_name, "Pr(>|t|)"],
    FAD_vs_WT_beta = if (fad_coef %in% rownames(sm_wt)) sm_wt[fad_coef, "Estimate"] else NA_real_,
    FAD_vs_WT_P = if (fad_coef %in% rownames(sm_wt)) sm_wt[fad_coef, "Pr(>|t|)"] else NA_real_,
    Lag3KO_FAD_vs_FAD_beta = if (ko_fad_coef %in% rownames(sm_fad)) sm_fad[ko_fad_coef, "Estimate"] else NA_real_,
    Lag3KO_FAD_vs_FAD_P = if (ko_fad_coef %in% rownames(sm_fad)) sm_fad[ko_fad_coef, "Pr(>|t|)"] else NA_real_,
    stringsAsFactors = FALSE
  )
}

module_primary <- do.call(
  rbind,
  module_primary_list
)

module_primary$interaction_BH_FDR <- p.adjust(
  module_primary$interaction_P,
  method = "BH"
)

module_primary$Lag3KO_FAD_vs_FAD_BH_FDR <- p.adjust(
  module_primary$Lag3KO_FAD_vs_FAD_P,
  method = "BH"
)

module_primary <- module_primary[
  order(
    module_primary$interaction_BH_FDR,
    module_primary$interaction_P
  ),
  ,
  drop = FALSE
]

write.csv(
  module_primary,
  file.path(OUT, "13_PRIMARY_frozen_module_ADxLag3KO_interaction.csv"),
  row.names = FALSE
)

############################################################
# 11. AGE-SPECIFIC SECONDARY ANALYSES
############################################################

cat("\nSTEP 10: age-specific secondary analyses...\n")

age_module_list <- list()

for (age in ages) {

  idx_age <- which(
    meta$age_month == age
  )

  meta_age <- meta[
    idx_age,
    ,
    drop = FALSE
  ]

  counts_age <- counts_filt[
    ,
    idx_age,
    drop = FALSE
  ]

  dds_age_int <- DESeqDataSetFromMatrix(
    countData = counts_age,
    colData = meta_age,
    design = ~ AD * Lag3Status
  )

  dds_age_int <- DESeq(
    dds_age_int,
    quiet = TRUE
  )

  rn_age <- resultsNames(
    dds_age_int
  )

  int_age_candidates <- grep(
    "AD.*Lag3Status|Lag3Status.*AD",
    rn_age,
    value = TRUE
  )

  if (length(int_age_candidates) == 1) {

    res_age_int <- results(
      dds_age_int,
      name = int_age_candidates[1],
      alpha = 0.05
    )

    save_result_csv(
      res_age_int,
      paste0(
        "14_DESeq2_ADxLag3KO_interaction_",
        age,
        "month.csv"
      )
    )
  }

  dds_age_group <- DESeqDataSetFromMatrix(
    countData = counts_age,
    colData = meta_age,
    design = ~ Genotype4
  )

  dds_age_group <- DESeq(
    dds_age_group,
    quiet = TRUE
  )

  res_age_KOFAD <- results(
    dds_age_group,
    contrast = c(
      "Genotype4",
      "Lag3KO_FAD",
      "FAD"
    ),
    alpha = 0.05
  )

  save_result_csv(
    res_age_KOFAD,
    paste0(
      "15_DESeq2_Lag3KO_FAD_vs_FAD_",
      age,
      "month.csv"
    )
  )

  ddm <- module_score_df[
    module_score_df$age_month == age,
    ,
    drop = FALSE
  ]

  tmp_list <- list()

  for (m in detected_modules) {

    fit <- lm(
      ddm[[m]] ~ AD_num * Lag3KO_num,
      data = ddm
    )

    sm <- summary(fit)$coefficients
    ci <- confint(fit)
    coef_name <- "AD_num:Lag3KO_num"

    tmp_list[[m]] <- data.frame(
      age_month = age,
      module = m,
      interaction_beta = sm[coef_name, "Estimate"],
      interaction_CI_low = ci[coef_name, 1],
      interaction_CI_high = ci[coef_name, 2],
      interaction_P = sm[coef_name, "Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }

  tmp_age <- do.call(
    rbind,
    tmp_list
  )

  tmp_age$BH_FDR <- p.adjust(
    tmp_age$interaction_P,
    method = "BH"
  )

  age_module_list[[as.character(age)]] <- tmp_age
}

age_module_df <- do.call(
  rbind,
  age_module_list
)

write.csv(
  age_module_df,
  file.path(OUT, "16_SECONDARY_age_specific_module_interactions.csv"),
  row.names = FALSE
)

############################################################
# 12. MODULE GROUP SUMMARY
############################################################

summary_list <- list()

for (m in detected_modules) {
  for (age in ages) {
    for (geno in genotype_order) {

      vals <- module_score_df[
        module_score_df$age_month == age &
          as.character(module_score_df$Genotype4) == geno,
        m
      ]

      summary_list[[length(summary_list) + 1]] <- data.frame(
        module = m,
        age_month = age,
        Genotype4 = geno,
        mean_score = mean(vals),
        sd_score = sd(vals),
        n = length(vals),
        stringsAsFactors = FALSE
      )
    }
  }
}

module_group_summary <- do.call(
  rbind,
  summary_list
)

write.csv(
  module_group_summary,
  file.path(OUT, "17_frozen_module_group_summary.csv"),
  row.names = FALSE
)

############################################################
# 13. OPTIONAL RESULT1 GRN CORE — GUARDED
############################################################

cat("\nSTEP 11: optional Result1 GRN-core exploratory projection...\n")

GRN_FILE <- file.path(
  FROZEN_DIR,
  "GRN_core_enhancer_network_top10.csv"
)

tryCatch({

  if (file.exists(GRN_FILE)) {

    grn_tab <- read.csv(
      GRN_FILE,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )

    overlap_by_col <- sapply(
      grn_tab,
      function(v) {

        vv <- unique(
          trimws(
            as.character(v)
          )
        )

        vv <- vv[
          !is.na(vv) &
            vv != ""
        ]

        sum(
          toupper(vv) %in%
            expr_upper
        )
      }
    )

    grn_overlap_audit <- data.frame(
      column = names(overlap_by_col),
      matched_expression_genes = as.integer(overlap_by_col),
      stringsAsFactors = FALSE
    )

    write.csv(
      grn_overlap_audit,
      file.path(
        OUT,
        "18_EXPLORATORY_Result1_GRN_column_overlap_audit.csv"
      ),
      row.names = FALSE
    )

    if (
      length(overlap_by_col) == 0 ||
      max(overlap_by_col) < 3
    ) {

      cat(
        "Result1 GRN-core matched <3 genes; exploratory projection skipped safely.\n"
      )

    } else {

      best_col <- names(
        which.max(overlap_by_col)
      )

      grn_genes <- unique(
        trimws(
          as.character(
            grn_tab[[best_col]]
          )
        )
      )

      grn_genes <- grn_genes[
        !is.na(grn_genes) &
          grn_genes != ""
      ]

      grn_idx <- match(
        toupper(grn_genes),
        expr_upper
      )

      grn_idx <- unique(
        grn_idx[
          !is.na(grn_idx)
        ]
      )

      cat(
        "Result1 GRN-core best column:",
        best_col,
        "\n"
      )

      cat(
        "Result1 GRN-core matched genes:",
        length(grn_idx),
        "\n"
      )

      grn_expr <- expr_vst[
        grn_idx,
        ,
        drop = FALSE
      ]

      grn_sd <- apply(
        grn_expr,
        1,
        sd
      )

      grn_expr <- grn_expr[
        is.finite(grn_sd) &
          grn_sd > 0,
        ,
        drop = FALSE
      ]

      if (nrow(grn_expr) >= 3) {

        grn_z <- t(
          scale(
            t(grn_expr)
          )
        )

        grn_z[!is.finite(grn_z)] <- NA_real_

        grn_score <- colMeans(
          grn_z,
          na.rm = TRUE
        )

        grn_df <- data.frame(
          sample = colnames(expr_vst),
          Result1_GRN_core_score = grn_score,
          meta,
          stringsAsFactors = FALSE
        )

        write.csv(
          grn_df,
          file.path(
            OUT,
            "19_EXPLORATORY_Result1_GRN_core_scores.csv"
          ),
          row.names = FALSE
        )

        fit_grn <- lm(
          Result1_GRN_core_score ~
            AgeF +
            AD_num *
            Lag3KO_num,
          data = grn_df
        )

        grn_coef <- summary(
          fit_grn
        )$coefficients

        grn_ci <- confint(
          fit_grn
        )

        cn_grn <- "AD_num:Lag3KO_num"

        grn_stats <- data.frame(
          analysis = "Result1_GRN_core_exploratory",
          source_column = best_col,
          n_matched_genes = nrow(grn_expr),
          interaction_beta = grn_coef[cn_grn, "Estimate"],
          interaction_CI_low = grn_ci[cn_grn, 1],
          interaction_CI_high = grn_ci[cn_grn, 2],
          interaction_P = grn_coef[cn_grn, "Pr(>|t|)"],
          stringsAsFactors = FALSE
        )

        write.csv(
          grn_stats,
          file.path(
            OUT,
            "20_EXPLORATORY_Result1_GRN_core_interaction.csv"
          ),
          row.names = FALSE
        )
      }
    }

  } else {

    cat(
      "GRN core file not found; optional projection skipped safely.\n"
    )
  }

}, error = function(e) {

  cat(
    "WARNING: optional Result1 GRN projection failed but primary Result3 is preserved:\n"
  )

  cat(
    conditionMessage(e),
    "\n"
  )

  writeLines(
    c(
      "Optional Result1 GRN projection failed.",
      paste0("Message: ", conditionMessage(e)),
      "Primary Result3 DESeq2 and frozen-module analyses remain valid."
    ),
    file.path(
      OUT,
      "18_EXPLORATORY_Result1_GRN_optional_error.txt"
    )
  )
})

############################################################
# 14. FREEZE NOTES
############################################################

freeze_notes <- c(
  "SCI3 Result3 GSE307127 v1.0.1",
  "",
  "PRIMARY QUESTION:",
  "Does Lag3 deletion modify AD-associated expression of frozen Gal3-responsive microglial programmes?",
  "",
  "PRIMARY MODEL:",
  "~ AgeF + AD * Lag3Status",
  "",
  "PRIMARY COEFFICIENT:",
  "AD x Lag3KO interaction.",
  "",
  "PRIMARY FROZEN MODULES:",
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB",
  "",
  "MANDATORY GATE:",
  "Lag3 expression and KO validation.",
  "",
  "SECONDARY:",
  "3-, 6-, and 9-month age-specific analyses.",
  "",
  "IMPORTANT:",
  "RPKM is not used for inferential differential expression.",
  "Frozen modules are not re-selected using GSE307127 significance.",
  "Result1 GRN-core is exploratory only."
)

writeLines(
  freeze_notes,
  file.path(
    OUT,
    "RESULT3_ANALYSIS_FREEZE_NOTES_v1.0.1.txt"
  )
)

############################################################
# 15. SAFE RUNTIME INFO
############################################################

cat("\nSTEP 12: writing safe runtime information...\n")

runtime_info <- c(
  paste0("R.version.string: ", R.version.string),
  paste0("Platform: ", R.version$platform),
  paste0(
    "Running under: ",
    Sys.info()[["sysname"]],
    " ",
    Sys.info()[["release"]]
  ),
  paste0(
    "DESeq2 loaded: ",
    "DESeq2" %in% loadedNamespaces()
  ),
  paste0(
    "Loaded namespaces: ",
    paste(
      sort(loadedNamespaces()),
      collapse = ", "
    )
  )
)

writeLines(
  runtime_info,
  file.path(
    OUT,
    "runtimeInfo_SAFE.txt"
  )
)

############################################################
# 16. MANIFEST
############################################################

manifest <- c(
  "SCI3 Result3 GSE307127 pipeline v1.0.1 outputs",
  "",
  "Metadata / QC:",
  "00_expected_GEO_metadata.csv",
  "01_resolved_sample_metadata.csv",
  "02_count_filter_audit.csv",
  "03_primary_DESeq2_resultsNames.txt",
  "08_PCA_coordinates.csv",
  "",
  "Primary transcriptome:",
  "04_PRIMARY_DESeq2_ADxLag3KO_interaction.csv",
  "",
  "Age-adjusted simple contrasts:",
  "05_DESeq2_FAD_vs_WT_age_adjusted.csv",
  "06_DESeq2_Lag3KO_FAD_vs_FAD_age_adjusted.csv",
  "07_DESeq2_Lag3KO_vs_WT_age_adjusted.csv",
  "",
  "Lag3 gate:",
  "09_gate_gene_normalized_expression.csv",
  "10_gate_gene_group_summary.csv",
  "",
  "Frozen modules:",
  "11_frozen_module_gene_overlap_audit.csv",
  "12_frozen_module_scores.csv",
  "13_PRIMARY_frozen_module_ADxLag3KO_interaction.csv",
  "",
  "Age-specific secondary:",
  "14_DESeq2_ADxLag3KO_interaction_[3/6/9]month.csv",
  "15_DESeq2_Lag3KO_FAD_vs_FAD_[3/6/9]month.csv",
  "16_SECONDARY_age_specific_module_interactions.csv",
  "17_frozen_module_group_summary.csv",
  "",
  "Optional Result1 GRN exploratory:",
  "18_EXPLORATORY_Result1_GRN_column_overlap_audit.csv",
  "19_EXPLORATORY_Result1_GRN_core_scores.csv",
  "20_EXPLORATORY_Result1_GRN_core_interaction.csv",
  "",
  "Freeze notes:",
  "RESULT3_ANALYSIS_FREEZE_NOTES_v1.0.1.txt",
  "",
  "Runtime:",
  "runtimeInfo_SAFE.txt"
)

writeLines(
  manifest,
  file.path(
    OUT,
    "RESULT3_OUTPUT_MANIFEST_v1.0.1.txt"
  )
)

cat("\n====================================================\n")
cat("SCI3 Result3 GSE307127 v1.0.1 COMPLETE\n")
cat("Output:\n", OUT, "\n")
cat("====================================================\n")




