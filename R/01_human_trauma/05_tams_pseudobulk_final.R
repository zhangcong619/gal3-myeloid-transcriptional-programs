############################################################
# Result1_LGALS3_TAMS_pseudobulk_primary_v1.7.1_DIRECTIONAL_FIX.R
#
# SCI3 Result 1 -- corrected PRIMARY RNA GATE
#
# IMPORTANT SCIENTIFIC FIX relative to v1.7:
#   v1.7 treated frozen TAMS genes as an unweighted set.
#   The frozen SCI2 signatures contain direction_weight (-1/+1),
#   and the frozen scoring rule is:
#
#       donor pseudobulk logCPM
#         -> gene-wise z-score across donors
#         -> multiply each gene by frozen direction_weight
#         -> mean across genes
#
#   This script restores that frozen directional scoring exactly.
#
# Biological inference unit = donor, never cell.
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
set.seed(20260901)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
})

############################################################
# 0. PATHS / CONSTANTS
############################################################

BASE <- gal3_path("E:/AD3/Result 1/GSE295174")

RDS_FILE <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.4_LGALS3_state_transition",
  "GSE295174_LGALS3_state_transition_object.rds"
)

TAMS_FILE <- paste0(
  "E:/AD2/result1/Result2_TAMS_GSE36809_v1/",
  "05_TAMS_validation_freeze/TAMS_signature_v1.tsv"
)

PERSISTENT_TAMS_FILE <- paste0(
  "E:/AD2/result1/Result2_TAMS_GSE36809_v1/",
  "05_TAMS_validation_freeze/TAMS_persistent_subprogramme_v1.tsv"
)

OUT <- file.path(
  BASE,
  "Result1_LGALS3_output",
  "v1.7.1_LGALS3_TAMS_pseudobulk_DIRECTIONAL_FIX"
)

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ALPHA_PRIMARY <- 0.05
N_BOOT_COR <- 10000L
N_BOOT_GROUP <- 5000L

############################################################
# 1. HELPERS
############################################################

clean_gene <- function(x) {
  toupper(trimws(as.character(x)))
}

get_rna_counts <- function(obj) {
  assay_obj <- obj[["RNA"]]

  lyr <- tryCatch(
    SeuratObject::Layers(assay_obj),
    error = function(e) character(0)
  )

  if ("counts" %in% lyr) {
    return(
      SeuratObject::LayerData(assay_obj, layer = "counts")
    )
  }

  x <- tryCatch(
    Seurat::GetAssayData(obj, assay = "RNA", slot = "counts"),
    error = function(e) NULL
  )

  if (!is.null(x)) return(x)

  count_layers <- grep("^counts", lyr, value = TRUE)

  if (length(count_layers) > 1L) {
    obj2 <- tryCatch(
      SeuratObject::JoinLayers(obj, assay = "RNA"),
      error = function(e) NULL
    )

    if (!is.null(obj2)) {
      return(
        SeuratObject::LayerData(
          obj2[["RNA"]],
          layer = "counts"
        )
      )
    }
  }

  stop("Could not retrieve raw RNA counts.")
}

aggregate_counts_by_group <- function(counts, group_ids) {
  group_ids <- as.character(group_ids)

  keep <- !is.na(group_ids) & nzchar(group_ids)
  counts <- counts[, keep, drop = FALSE]
  group_ids <- group_ids[keep]

  groups <- sort(unique(group_ids))

  mm <- Matrix::sparse.model.matrix(
    ~ 0 + factor(group_ids, levels = groups)
  )

  colnames(mm) <- groups

  out <- counts %*% mm
  colnames(out) <- groups
  out
}

make_logcpm <- function(counts, prior_count = 2) {
  y <- edgeR::DGEList(counts = counts)

  # New edgeR name first; old name as fallback.
  y <- tryCatch(
    edgeR::normLibSizes(y),
    error = function(e) edgeR::calcNormFactors(y)
  )

  edgeR::cpm(
    y,
    log = TRUE,
    prior.count = prior_count
  )
}

z_by_gene <- function(expr) {
  z <- t(
    apply(
      expr,
      1,
      function(v) {
        s <- stats::sd(v, na.rm = TRUE)

        if (!is.finite(s) || s == 0) {
          rep(0, length(v))
        } else {
          as.numeric(scale(v))
        }
      }
    )
  )

  rownames(z) <- rownames(expr)
  colnames(z) <- colnames(expr)
  z
}

read_frozen_directional <- function(path, expected_n, label) {
  if (!file.exists(path)) {
    stop(label, " file not found:\n", path)
  }

  x <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!all(c("gene", "direction_weight") %in% colnames(x))) {
    stop(
      label,
      " must contain columns 'gene' and 'direction_weight'. ",
      "Observed columns: ",
      paste(colnames(x), collapse = ", ")
    )
  }

  x$gene <- clean_gene(x$gene)
  x$direction_weight <- suppressWarnings(
    as.numeric(x$direction_weight)
  )

  x <- x[!is.na(x$gene) & nzchar(x$gene), , drop = FALSE]

  if (nrow(x) != expected_n) {
    stop(
      label, " expected ", expected_n,
      " rows; found ", nrow(x)
    )
  }

  if (anyDuplicated(x$gene)) {
    stop(label, " contains duplicated gene symbols.")
  }

  if (any(!x$direction_weight %in% c(-1, 1))) {
    stop(label, ": direction_weight must be only -1/+1.")
  }

  x
}

score_directional_frozen <- function(logcpm, frozen, score_name) {
  gene_map <- setNames(
    rownames(logcpm),
    clean_gene(rownames(logcpm))
  )

  genes <- intersect(
    clean_gene(frozen$gene),
    names(gene_map)
  )

  genes <- unique(genes)

  coverage <- length(genes) / nrow(frozen)

  if (coverage < 0.50) {
    stop(
      score_name,
      ": coverage <50% (",
      length(genes), "/", nrow(frozen), ")"
    )
  }

  if (coverage < 0.80) {
    warning(
      score_name,
      ": coverage = ",
      round(100 * coverage, 1), "%"
    )
  }

  actual_rows <- unname(gene_map[genes])

  sub <- logcpm[
    actual_rows,
    ,
    drop = FALSE
  ]

  rownames(sub) <- genes

  z <- z_by_gene(sub)

  weights <- frozen$direction_weight[
    match(genes, clean_gene(frozen$gene))
  ]

  weights <- as.numeric(weights)

  if (any(!weights %in% c(-1, 1))) {
    stop(score_name, ": invalid direction weights.")
  }

  weighted_z <- z * weights

  score <- colMeans(
    weighted_z,
    na.rm = TRUE
  )

  list(
    name = score_name,
    score = score,
    genes = genes,
    n_genes = length(genes),
    coverage = coverage,
    z = z,
    weights = weights
  )
}

mode_character <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]

  if (length(x) == 0L) return(NA_character_)

  tab <- sort(table(x), decreasing = TRUE)
  names(tab)[1]
}

collapse_pool_batch <- function(x) {
  x <- as.character(x)
  x[x %in% c("P3a", "P3b")] <- "P3"
  x
}

bootstrap_spearman <- function(x, y, B = N_BOOT_COR) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]

  ct <- suppressWarnings(
    cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE,
      alternative = "two.sided"
    )
  )

  n <- length(x)

  boot <- replicate(
    B,
    {
      idx <- sample(seq_len(n), n, replace = TRUE)

      if (
        length(unique(x[idx])) < 2 ||
        length(unique(y[idx])) < 2
      ) {
        NA_real_
      } else {
        suppressWarnings(
          cor(
            x[idx],
            y[idx],
            method = "spearman"
          )
        )
      }
    }
  )

  boot <- boot[is.finite(boot)]

  ci <- if (length(boot) >= 100) {
    as.numeric(
      quantile(
        boot,
        probs = c(0.025, 0.975),
        na.rm = TRUE,
        names = FALSE
      )
    )
  } else {
    c(NA_real_, NA_real_)
  }

  data.frame(
    n = n,
    rho = unname(ct$estimate),
    p = unname(ct$p.value),
    CI95_low = ci[1],
    CI95_high = ci[2]
  )
}

lm_group_test <- function(
  y,
  donor_meta,
  comparison,
  batch_col = "batch"
) {
  d <- donor_meta

  d$y <- as.numeric(
    y[match(d$SampleID, names(y))]
  )

  if (comparison == "Trauma_vs_HC") {
    d <- d[
      d$Group %in% c("HC", "FR", "SR") &
        is.finite(d$y),
      ,
      drop = FALSE
    ]

    d$trauma <- ifelse(d$Group == "HC", 0, 1)

    use_batch <- (
      !is.null(batch_col) &&
        batch_col %in% colnames(d) &&
        sum(!is.na(d[[batch_col]])) == nrow(d) &&
        length(unique(d[[batch_col]])) > 1
    )

    if (use_batch) {
      f <- as.formula(
        paste0("y ~ trauma + ", batch_col)
      )

      mm <- model.matrix(f, data = d)

      if (qr(mm)$rank < ncol(mm)) {
        use_batch <- FALSE
      }
    }

    fit <- if (use_batch) {
      lm(
        as.formula(
          paste0("y ~ trauma + ", batch_col)
        ),
        data = d
      )
    } else {
      lm(y ~ trauma, data = d)
    }

    cf <- summary(fit)$coefficients

    return(
      data.frame(
        comparison = comparison,
        n = nrow(d),
        estimate = unname(coef(fit)[["trauma"]]),
        p = cf["trauma", "Pr(>|t|)"],
        batch_adjusted = use_batch
      )
    )
  }

  if (comparison == "FR_vs_SR") {
    d <- d[
      d$Group %in% c("FR", "SR") &
        is.finite(d$y),
      ,
      drop = FALSE
    ]

    d$FR <- ifelse(d$Group == "FR", 1, 0)

    use_batch <- (
      !is.null(batch_col) &&
        batch_col %in% colnames(d) &&
        sum(!is.na(d[[batch_col]])) == nrow(d) &&
        length(unique(d[[batch_col]])) > 1
    )

    if (use_batch) {
      f <- as.formula(
        paste0("y ~ FR + ", batch_col)
      )

      mm <- model.matrix(f, data = d)

      if (qr(mm)$rank < ncol(mm)) {
        use_batch <- FALSE
      }
    }

    fit <- if (use_batch) {
      lm(
        as.formula(
          paste0("y ~ FR + ", batch_col)
        ),
        data = d
      )
    } else {
      lm(y ~ FR, data = d)
    }

    cf <- summary(fit)$coefficients

    return(
      data.frame(
        comparison = comparison,
        n = nrow(d),
        estimate = unname(coef(fit)[["FR"]]),
        p = cf["FR", "Pr(>|t|)"],
        batch_adjusted = use_batch
      )
    )
  }

  stop("Unknown comparison: ", comparison)
}

wilcox_sensitivity <- function(y, groups, g1, g2) {
  x <- y[groups == g1]
  z <- y[groups == g2]

  x <- x[is.finite(x)]
  z <- z[is.finite(z)]

  if (length(x) < 2 || length(z) < 2) {
    return(
      data.frame(
        group1 = g1,
        group2 = g2,
        n1 = length(x),
        n2 = length(z),
        median_diff = NA_real_,
        p = NA_real_
      )
    )
  }

  wt <- suppressWarnings(
    wilcox.test(
      x,
      z,
      exact = FALSE,
      alternative = "two.sided"
    )
  )

  data.frame(
    group1 = g1,
    group2 = g2,
    n1 = length(x),
    n2 = length(z),
    median_diff = median(x) - median(z),
    p = wt$p.value
  )
}

jackknife_cor <- function(df, score_col, label) {
  out <- vector("list", nrow(df))

  for (i in seq_len(nrow(df))) {
    d <- df[-i, , drop = FALSE]

    ct <- suppressWarnings(
      cor.test(
        d$LGALS3_logCPM,
        d[[score_col]],
        method = "spearman",
        exact = FALSE
      )
    )

    out[[i]] <- data.frame(
      association = label,
      omitted_donor = df$SampleID[i],
      omitted_group = df$Group[i],
      n_remaining = nrow(d),
      rho = unname(ct$estimate),
      p = ct$p.value
    )
  }

  do.call(rbind, out)
}

############################################################
# 2. LOAD OBJECT AND RESTORE CELL ALIGNMENT
############################################################

cat("\n========================================\n")
cat("Loading object\n")
cat("========================================\n")

if (!file.exists(RDS_FILE)) {
  stop("RDS not found:\n", RDS_FILE)
}

obj <- readRDS(RDS_FILE)
DefaultAssay(obj) <- "RNA"

counts <- get_rna_counts(obj)

meta <- obj@meta.data
rna_cells <- colnames(counts)

if (!identical(rownames(meta), rna_cells)) {
  if (setequal(rownames(meta), rna_cells)) {
    meta <- meta[rna_cells, , drop = FALSE]
  } else if (nrow(meta) == length(rna_cells)) {
    warning(
      "Metadata rownames did not match RNA barcodes; ",
      "restoring by preserved cell order."
    )
    rownames(meta) <- rna_cells
  } else {
    stop("Cannot reconcile metadata with RNA cells.")
  }
}

required_meta <- c("SampleID", "Group")
miss <- setdiff(required_meta, colnames(meta))

if (length(miss) > 0L) {
  stop(
    "Missing metadata columns: ",
    paste(miss, collapse = ", ")
  )
}

meta$SampleID <- as.character(meta$SampleID)
meta$Group <- as.character(meta$Group)

############################################################
# 3. DONOR AND BATCH AUDIT
############################################################

donor_group <- unique(
  meta[, c("SampleID", "Group"), drop = FALSE]
)

if (any(table(donor_group$SampleID) != 1L)) {
  stop("A SampleID maps to more than one Group.")
}

group_n <- table(donor_group$Group)

cat("\nDistinct biological donors:\n")
print(group_n)

expected <- c(FR = 8L, HC = 4L, SR = 8L)

obs <- as.integer(group_n[names(expected)])
obs[is.na(obs)] <- 0L

if (!identical(obs, as.integer(expected))) {
  stop(
    "Expected FR=8 / HC=4 / SR=8, observed: ",
    paste(names(expected), obs, collapse = "; ")
  )
}

cat("Donor freeze audit PASSED: 8 FR / 8 SR / 4 HC\n")

# Recover technical batch where possible.
# P3a/P3b are technical replicate pools of the same cell suspension,
# so they are represented as a single P3 technical batch at donor level.
if ("PoolID" %in% colnames(meta)) {
  meta$batch_collapsed <- collapse_pool_batch(meta$PoolID)

  donor_batch <- vapply(
    sort(unique(meta$SampleID)),
    function(id) {
      z <- unique(
        meta$batch_collapsed[
          meta$SampleID == id &
            !is.na(meta$batch_collapsed)
        ]
      )

      if (length(z) == 1L) {
        z
      } else {
        mode_character(z)
      }
    },
    character(1)
  )
} else {
  donor_batch <- setNames(
    rep(NA_character_, length(unique(meta$SampleID))),
    sort(unique(meta$SampleID))
  )
}

############################################################
# 4. DONOR PSEUDOBULK + FROZEN SIGNATURES
############################################################

cat("\n========================================\n")
cat("Building donor pseudobulk\n")
cat("========================================\n")

pb_counts <- aggregate_counts_by_group(
  counts,
  meta$SampleID
)

rna_logcpm <- make_logcpm(
  pb_counts,
  prior_count = 2
)

cat("\n========================================\n")
cat("Reading frozen directional TAMS objects\n")
cat("========================================\n")

TAMS <- read_frozen_directional(
  TAMS_FILE,
  1045L,
  "TAMS_signature_v1"
)

PERSISTENT <- read_frozen_directional(
  PERSISTENT_TAMS_FILE,
  873L,
  "TAMS_persistent_subprogramme_v1"
)

cat(
  "TAMS rows:", nrow(TAMS),
  "| direction weights:",
  paste(sort(unique(TAMS$direction_weight)), collapse = ","),
  "\n"
)

cat(
  "Persistent rows:", nrow(PERSISTENT),
  "| direction weights:",
  paste(sort(unique(PERSISTENT$direction_weight)), collapse = ","),
  "\n"
)

TAMS_contains_LGALS3 <- "LGALS3" %in% TAMS$gene
PERSISTENT_contains_LGALS3 <- "LGALS3" %in% PERSISTENT$gene

cat(
  "TAMS contains LGALS3:",
  TAMS_contains_LGALS3,
  "\n"
)

cat(
  "Persistent-TAMS contains LGALS3:",
  PERSISTENT_contains_LGALS3,
  "\n"
)

TAMS_LOO <- if (TAMS_contains_LGALS3) {
  TAMS[TAMS$gene != "LGALS3", , drop = FALSE]
} else {
  TAMS
}

PERSISTENT_LOO <- if (PERSISTENT_contains_LGALS3) {
  PERSISTENT[
    PERSISTENT$gene != "LGALS3",
    ,
    drop = FALSE
  ]
} else {
  PERSISTENT
}

TAMS_obj <- score_directional_frozen(
  rna_logcpm,
  TAMS,
  "SCI2_TAMS_signature_v1"
)

PERSISTENT_obj <- score_directional_frozen(
  rna_logcpm,
  PERSISTENT,
  "SCI2_Persistent_TAMS_v1"
)

TAMS_LOO_obj <- score_directional_frozen(
  rna_logcpm,
  TAMS_LOO,
  "SCI2_TAMS_signature_v1_LOO"
)

PERSISTENT_LOO_obj <- score_directional_frozen(
  rna_logcpm,
  PERSISTENT_LOO,
  "SCI2_Persistent_TAMS_v1_LOO"
)

############################################################
# 5. DONOR SCORE TABLE
############################################################

gene_map <- setNames(
  rownames(rna_logcpm),
  clean_gene(rownames(rna_logcpm))
)

if (!"LGALS3" %in% names(gene_map)) {
  stop("LGALS3 not found in pseudobulk RNA.")
}

lg_row <- gene_map[["LGALS3"]]

donors <- colnames(rna_logcpm)

cell_n <- table(meta$SampleID)

donor_df <- data.frame(
  SampleID = donors,
  Group = donor_group$Group[
    match(donors, donor_group$SampleID)
  ],
  batch = unname(donor_batch[donors]),
  n_cells = as.integer(cell_n[donors]),
  library_size = as.numeric(
    Matrix::colSums(pb_counts)[donors]
  ),
  LGALS3_logCPM = as.numeric(
    rna_logcpm[lg_row, donors]
  ),
  TAMS_score = as.numeric(
    TAMS_obj$score[donors]
  ),
  TAMS_score_LOO = as.numeric(
    TAMS_LOO_obj$score[donors]
  ),
  Persistent_TAMS_score = as.numeric(
    PERSISTENT_obj$score[donors]
  ),
  Persistent_TAMS_score_LOO = as.numeric(
    PERSISTENT_LOO_obj$score[donors]
  ),
  stringsAsFactors = FALSE
)

donor_df$Group <- factor(
  donor_df$Group,
  levels = c("HC", "SR", "FR")
)

donor_df <- donor_df[
  order(donor_df$Group, donor_df$SampleID),
  ,
  drop = FALSE
]

write.csv(
  donor_df,
  file.path(
    OUT,
    "Donor_directional_TAMS_scores.csv"
  ),
  row.names = FALSE
)

signature_audit <- data.frame(
  signature = c(
    "TAMS",
    "Persistent_TAMS"
  ),
  frozen_n = c(
    nrow(TAMS),
    nrow(PERSISTENT)
  ),
  mapped_n = c(
    TAMS_obj$n_genes,
    PERSISTENT_obj$n_genes
  ),
  coverage = c(
    TAMS_obj$coverage,
    PERSISTENT_obj$coverage
  ),
  contains_LGALS3 = c(
    TAMS_contains_LGALS3,
    PERSISTENT_contains_LGALS3
  ),
  n_direction_up = c(
    sum(TAMS$direction_weight == 1),
    sum(PERSISTENT$direction_weight == 1)
  ),
  n_direction_down = c(
    sum(TAMS$direction_weight == -1),
    sum(PERSISTENT$direction_weight == -1)
  )
)

write.csv(
  signature_audit,
  file.path(
    OUT,
    "Frozen_directional_signature_audit.csv"
  ),
  row.names = FALSE
)

############################################################
# 6. R1_C1 PRIMARY: TRAUMA-ONLY LGALS3 vs TAMS
############################################################

cat("\n========================================\n")
cat("R1_C1: trauma-only LGALS3 vs TAMS\n")
cat("========================================\n")

trauma <- donor_df[
  donor_df$Group %in% c("FR", "SR"),
  ,
  drop = FALSE
]

cor_TAMS <- bootstrap_spearman(
  trauma$LGALS3_logCPM,
  trauma$TAMS_score_LOO,
  B = N_BOOT_COR
)

cor_TAMS$association <- "LGALS3_vs_TAMS_in_trauma"

cor_PERSISTENT <- bootstrap_spearman(
  trauma$LGALS3_logCPM,
  trauma$Persistent_TAMS_score_LOO,
  B = N_BOOT_COR
)

cor_PERSISTENT$association <- paste0(
  "LGALS3_vs_Persistent_TAMS_in_trauma"
)

cor_table <- rbind(
  cor_TAMS,
  cor_PERSISTENT
)

cor_table <- cor_table[
  ,
  c(
    "association",
    "n",
    "rho",
    "p",
    "CI95_low",
    "CI95_high"
  )
]

write.csv(
  cor_table,
  file.path(
    OUT,
    "R1_C1_directional_correlations.csv"
  ),
  row.names = FALSE
)

############################################################
# 7. R1_C2 / C3 FROZEN GROUP TESTS
############################################################

cat("\n========================================\n")
cat("R1_C2/C3 directional donor-level models\n")
cat("========================================\n")

endpoints <- list(
  LGALS3 = setNames(
    donor_df$LGALS3_logCPM,
    donor_df$SampleID
  ),
  TAMS = setNames(
    donor_df$TAMS_score,
    donor_df$SampleID
  ),
  Persistent_TAMS = setNames(
    donor_df$Persistent_TAMS_score,
    donor_df$SampleID
  )
)

group_tests <- list()

for (nm in names(endpoints)) {
  a <- lm_group_test(
    endpoints[[nm]],
    donor_df,
    comparison = "Trauma_vs_HC",
    batch_col = "batch"
  )
  a$endpoint <- nm

  b <- lm_group_test(
    endpoints[[nm]],
    donor_df,
    comparison = "FR_vs_SR",
    batch_col = "batch"
  )
  b$endpoint <- nm

  group_tests[[length(group_tests) + 1L]] <- a
  group_tests[[length(group_tests) + 1L]] <- b
}

group_tests <- do.call(
  rbind,
  group_tests
)

group_tests$FDR <- NA_real_

# TAMS family correction for R1_C2
idx_c2_tams <- (
  group_tests$comparison == "Trauma_vs_HC" &
    group_tests$endpoint %in%
    c("TAMS", "Persistent_TAMS")
)

group_tests$FDR[idx_c2_tams] <- p.adjust(
  group_tests$p[idx_c2_tams],
  method = "BH"
)

# Entire R1_C3 secondary family
idx_c3 <- group_tests$comparison == "FR_vs_SR"

group_tests$FDR[idx_c3] <- p.adjust(
  group_tests$p[idx_c3],
  method = "BH"
)

group_tests <- group_tests[
  ,
  c(
    "endpoint",
    "comparison",
    "n",
    "estimate",
    "p",
    "FDR",
    "batch_adjusted"
  )
]

write.csv(
  group_tests,
  file.path(
    OUT,
    "R1_C2_C3_directional_group_tests.csv"
  ),
  row.names = FALSE
)

############################################################
# 8. NONPARAMETRIC SENSITIVITY
############################################################

sens_list <- list()
ii <- 1L

for (nm in names(endpoints)) {
  yy <- endpoints[[nm]]

  yy_d <- yy[
    match(
      donor_df$SampleID,
      names(yy)
    )
  ]

  w1 <- wilcox_sensitivity(
    yy_d,
    ifelse(
      donor_df$Group == "HC",
      "HC",
      "Trauma"
    ),
    "Trauma",
    "HC"
  )

  w1$endpoint <- nm
  w1$comparison <- "Trauma_vs_HC"

  sens_list[[ii]] <- w1
  ii <- ii + 1L

  w2 <- wilcox_sensitivity(
    yy_d,
    as.character(donor_df$Group),
    "FR",
    "SR"
  )

  w2$endpoint <- nm
  w2$comparison <- "FR_vs_SR"

  sens_list[[ii]] <- w2
  ii <- ii + 1L
}

wilcox_table <- do.call(
  rbind,
  sens_list
)

wilcox_table <- wilcox_table[
  ,
  c(
    "endpoint",
    "comparison",
    "group1",
    "group2",
    "n1",
    "n2",
    "median_diff",
    "p"
  )
]

write.csv(
  wilcox_table,
  file.path(
    OUT,
    "Wilcoxon_donor_level_sensitivity.csv"
  ),
  row.names = FALSE
)

############################################################
# 9. JACKKNIFE FOR PRIMARY ASSOCIATIONS
############################################################

jack <- rbind(
  jackknife_cor(
    trauma,
    "TAMS_score_LOO",
    "LGALS3_vs_TAMS"
  ),
  jackknife_cor(
    trauma,
    "Persistent_TAMS_score_LOO",
    "LGALS3_vs_Persistent_TAMS"
  )
)

write.csv(
  jack,
  file.path(
    OUT,
    "R1_C1_donor_jackknife.csv"
  ),
  row.names = FALSE
)

############################################################
# 10. GATE
############################################################

get_group <- function(endpoint, comparison) {
  group_tests[
    group_tests$endpoint == endpoint &
      group_tests$comparison == comparison,
    ,
    drop = FALSE
  ]
}

lg_c2 <- get_group(
  "LGALS3",
  "Trauma_vs_HC"
)

tams_c2 <- get_group(
  "TAMS",
  "Trauma_vs_HC"
)

pers_c2 <- get_group(
  "Persistent_TAMS",
  "Trauma_vs_HC"
)

C1_PASS <- (
  nrow(cor_TAMS) == 1 &&
    is.finite(cor_TAMS$rho) &&
    is.finite(cor_TAMS$p) &&
    cor_TAMS$rho > 0 &&
    cor_TAMS$p < ALPHA_PRIMARY
)

LGALS3_C2_PASS <- (
  nrow(lg_c2) == 1 &&
    is.finite(lg_c2$estimate) &&
    is.finite(lg_c2$p) &&
    lg_c2$estimate > 0 &&
    lg_c2$p < ALPHA_PRIMARY
)

TAMS_C2_PASS <- (
  nrow(tams_c2) == 1 &&
    is.finite(tams_c2$estimate) &&
    is.finite(tams_c2$FDR) &&
    tams_c2$estimate > 0 &&
    tams_c2$FDR < ALPHA_PRIMARY
)

PERSISTENT_C2_PASS <- (
  nrow(pers_c2) == 1 &&
    is.finite(pers_c2$estimate) &&
    is.finite(pers_c2$FDR) &&
    pers_c2$estimate > 0 &&
    pers_c2$FDR < ALPHA_PRIMARY
)

RNA_DIMENSION_PASS <- (
  LGALS3_C2_PASS &&
    (TAMS_C2_PASS || PERSISTENT_C2_PASS)
)

gate <- data.frame(
  criterion = c(
    "R1_C1_LGALS3_vs_TAMS_trauma_only",
    "R1_C2_LGALS3_Trauma_vs_HC",
    "R1_C2_TAMS_Trauma_vs_HC",
    "R1_C2_Persistent_TAMS_Trauma_vs_HC",
    "R1_RNA_dimension"
  ),
  pass = c(
    C1_PASS,
    LGALS3_C2_PASS,
    TAMS_C2_PASS,
    PERSISTENT_C2_PASS,
    RNA_DIMENSION_PASS
  )
)

write.csv(
  gate,
  file.path(
    OUT,
    "R1_v1.7.1_DIRECTIONAL_RNA_gate.csv"
  ),
  row.names = FALSE
)

############################################################
# 11. AUDIT NOTE
############################################################

audit_note <- c(
  "SCI3 Result 1 v1.7.1 directional scoring correction",
  "===================================================",
  "",
  "Reason for new version:",
  paste0(
    "v1.7 correctly used donor-level pseudobulk but ",
    "incorrectly ignored frozen TAMS direction_weight."
  ),
  paste0(
    "This is a methodological implementation correction, ",
    "not post-result gene-set re-selection."
  ),
  "",
  "Frozen scoring restored here:",
  "1) edgeR donor pseudobulk logCPM, prior.count=2",
  "2) gene-wise z-score across donors",
  "3) multiply by inherited direction_weight (-1/+1)",
  "4) mean weighted z across frozen genes",
  "",
  paste0(
    "TAMS contains LGALS3: ",
    TAMS_contains_LGALS3
  ),
  paste0(
    "Persistent-TAMS contains LGALS3: ",
    PERSISTENT_contains_LGALS3
  ),
  "",
  paste0(
    "Batch variable: PoolID collapsed P3a/P3b -> P3 ",
    "because P3a/P3b are technical replicate pools."
  ),
  paste0(
    "If batch adjustment makes the model matrix rank-deficient, ",
    "the script automatically uses the unadjusted donor model."
  ),
  "",
  "Cells are never inferential replicates."
)

writeLines(
  audit_note,
  file.path(
    OUT,
    "v1.7.1_correction_audit.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    OUT,
    "sessionInfo_v1.7.1.txt"
  )
)

############################################################
# 12. CONSOLE SUMMARY
############################################################

cat("\n========================================\n")
cat("RESULT1 v1.7.1 DIRECTIONAL FIX COMPLETE\n")
cat("========================================\n")

cat("\nFrozen directional signature audit:\n")
print(signature_audit, row.names = FALSE)

cat("\nR1_C1 trauma-only correlations:\n")
print(cor_table, row.names = FALSE)

cat("\nR1_C2 / C3 directional group tests:\n")
print(group_tests, row.names = FALSE)

cat("\nRNA gate:\n")
print(gate, row.names = FALSE)

cat("\nOutput directory:\n")
cat(OUT, "\n")

cat("\n========================================\n")
cat("v1.7.1 FINISHED\n")
cat("========================================\n")

