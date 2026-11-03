# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result6_FinalIntegrationPipeline_v1.0.1_FIGURE6FIX.R
#
# Purpose
# -------
# Correct Result6 integration/heatmap after inspection of v1.0 outputs.
#
# Major fixes
# -----------
# 1. Result4 A11OC rows are no longer split into 14 pseudo-contrasts by
#    the numeric column direct_KO_minus_WT_under_stimulus.
# 2. Figure 6B now uses the validated Result4 ALL receptor-by-stimulus
#    interaction table: 2 receptor contexts x 3 stimuli x 7 modules.
# 3. Core heatmap contains 11 biologically defined contrasts:
#       Result3: overall ADxLag3KO + 3m + 6m + 9m
#       Result4: Trem2KO x A11OC/LPS/OC
#                TyrobpKO x A11OC/LPS/OC
#       Result5: AD x KBxN
# 4. Cross-context concordance is DESCRIPTIVE ONLY. No inferential
#    p/FDR is calculated across the seven modules.
# 5. Result5 ADxChallenge is retained as a transparent negative/null
#    module-level context and must not be described as significant
#    disease-background routing if upstream FDR is null.
#
# Base R only.
############################################################

options(stringsAsFactors = FALSE)

# ============================================================
# 0. Paths
# ============================================================

R3_ROOT <- gal3_path("E:/AD3/Result 3/SCI3_Result3_GSE307127_v1.0.1_output")
R4_ROOT <- gal3_path("E:/AD3/Result 4/SCI3_Result4_GSE316055_v1.1.0_output")
R5_ROOT <- gal3_path("E:/AD3/Result 5/SCI3_Result5_GSE213157_v1.0.1_output")

OUTDIR <- gal3_path("E:/AD3/Result 6/SCI3_Result6_FinalIntegrationPipeline_v1.0.1_FIGURE6FIX_output")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

MODULE_ORDER <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

cat("\n============================================================\n")
cat("SCI3 Result6 Final Integration v1.0.1 — FIGURE6 FIX\n")
cat("============================================================\n\n")


# ============================================================
# 1. Helpers
# ============================================================

find_exact <- function(root, basename_target) {
  ff <- list.files(root, recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
  hit <- ff[basename(ff) == basename_target]
  if (length(hit) == 0L) stop("Missing file: ", basename_target)
  hit[1]
}

read_csv_safe <- function(path) {
  x <- read.csv(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (nrow(x) == 0L) stop("Empty file: ", path)
  x
}

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

canonical_module <- function(x) {
  x0 <- trimws(as.character(x))
  xu <- toupper(x0)
  out <- rep(NA_character_, length(x0))

  out[grepl("DAM", xu) & grepl("CANON", xu)] <- "DAM_canonical"
  out[grepl("DAM", xu) & grepl("EFFECT", xu)] <- "DAM_effector"
  out[grepl("TREM2", xu) & (grepl("TYROBP", xu) | grepl("SYK", xu))] <- "TREM2_TYROBP_SYK"
  out[grepl("CATHEPSIN", xu) | grepl("LMP", xu)] <- "Cathepsin_LMP"
  out[grepl("NLRP3", xu) | grepl("INFLAMMASOME", xu)] <- "NLRP3_inflammasome"
  out[grepl("HOMEOST", xu)] <- "Homeostatic_Microglia"
  out[grepl("TLR4", xu)] <- "TLR4_MyD88_NFkB"

  exact <- x0 %in% MODULE_ORDER
  out[exact] <- x0[exact]
  out
}

sig_symbol <- function(q) {
  out <- rep("", length(q))
  out[is.finite(q) & q < 0.10] <- "·"
  out[is.finite(q) & q < 0.05] <- "*"
  out[is.finite(q) & q < 0.01] <- "**"
  out[is.finite(q) & q < 0.001] <- "***"
  out
}

standard_record <- function(source_result, dataset, module, contrast,
                            effect, pvalue, fdr, table_role, source_file) {
  z <- data.frame(
    source_result = source_result,
    dataset = dataset,
    table_role = table_role,
    source_file = basename(source_file),
    module = canonical_module(module),
    contrast = contrast,
    effect = num(effect),
    pvalue = num(pvalue),
    fdr = num(fdr),
    stringsAsFactors = FALSE
  )
  z <- z[!is.na(z$module) & is.finite(z$effect), , drop = FALSE]
  z$direction <- ifelse(z$effect > 0, "Up", ifelse(z$effect < 0, "Down", "Zero"))
  z$significance <- sig_symbol(z$fdr)
  z
}

check_modules_per_contrast <- function(df) {
  tabs <- table(df$contrast, df$module)
  summary <- data.frame(
    contrast = rownames(tabs),
    n_modules_present = rowSums(tabs > 0),
    all_7_present = rowSums(tabs > 0) == 7L,
    stringsAsFactors = FALSE
  )
  summary
}


# ============================================================
# 2. Resolve source files
# ============================================================

F_R3_PRIMARY <- find_exact(
  R3_ROOT,
  "13_PRIMARY_frozen_module_ADxLag3KO_interaction.csv"
)

F_R3_AGE <- find_exact(
  R3_ROOT,
  "16_SECONDARY_age_specific_module_interactions.csv"
)

F_R4_ALL <- find_exact(
  R4_ROOT,
  "17_receptor_by_stimulus_frozen_module_interactions.csv"
)

F_R5_PRIMARY <- find_exact(
  R5_ROOT,
  "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv"
)

manifest <- data.frame(
  role = c("R3_primary", "R3_age", "R4_all_receptor_by_stimulus", "R5_primary"),
  path = c(F_R3_PRIMARY, F_R3_AGE, F_R4_ALL, F_R5_PRIMARY),
  md5 = unname(tools::md5sum(c(F_R3_PRIMARY, F_R3_AGE, F_R4_ALL, F_R5_PRIMARY))),
  stringsAsFactors = FALSE
)

write.csv(
  manifest,
  file.path(OUTDIR, "00_source_manifest.csv"),
  row.names = FALSE
)


# ============================================================
# 3. Result3 — overall AD x Lag3KO
# ============================================================

r3p <- read_csv_safe(F_R3_PRIMARY)

required_r3p <- c(
  "module",
  "interaction_beta",
  "interaction_P",
  "interaction_BH_FDR"
)

miss <- setdiff(required_r3p, colnames(r3p))
if (length(miss)) stop("R3 primary missing columns: ", paste(miss, collapse = ", "))

R3_PRIMARY <- standard_record(
  source_result = "Result3",
  dataset = "GSE307127",
  module = r3p$module,
  contrast = rep("R3 | AD×Lag3KO overall", nrow(r3p)),
  effect = r3p$interaction_beta,
  pvalue = r3p$interaction_P,
  fdr = r3p$interaction_BH_FDR,
  table_role = "PRIMARY_ADxLag3KO",
  source_file = F_R3_PRIMARY
)


# ============================================================
# 4. Result3 — age-specific interactions
# ============================================================

r3a <- read_csv_safe(F_R3_AGE)

required_r3a <- c(
  "module",
  "age_month",
  "interaction_beta",
  "interaction_P",
  "BH_FDR"
)

miss <- setdiff(required_r3a, colnames(r3a))
if (length(miss)) stop("R3 age-specific missing columns: ", paste(miss, collapse = ", "))

R3_AGE <- standard_record(
  source_result = "Result3",
  dataset = "GSE307127",
  module = r3a$module,
  contrast = paste0("R3 | Lag3KO×AD | ", r3a$age_month, " mo"),
  effect = r3a$interaction_beta,
  pvalue = r3a$interaction_P,
  fdr = r3a$BH_FDR,
  table_role = "SECONDARY_age_specific",
  source_file = F_R3_AGE
)


# ============================================================
# 5. Result4 — ALL receptor x stimulus interactions
# ============================================================

r4 <- read_csv_safe(F_R4_ALL)

required_r4 <- c(
  "module",
  "receptor_KO",
  "stimulus",
  "interaction_beta",
  "P",
  "BH_FDR_7modules"
)

miss <- setdiff(required_r4, colnames(r4))
if (length(miss)) stop("R4 all-interactions missing columns: ", paste(miss, collapse = ", "))

# IMPORTANT:
# Only receptor_KO + stimulus define the biological contrast.
# Numeric direct_KO_minus_WT_under_stimulus must NOT enter the label.
R4_ALL <- standard_record(
  source_result = "Result4",
  dataset = "GSE316055",
  module = r4$module,
  contrast = paste0(
    "R4 | ",
    r4$receptor_KO,
    "×",
    r4$stimulus
  ),
  effect = r4$interaction_beta,
  pvalue = r4$P,
  fdr = r4$BH_FDR_7modules,
  table_role = "receptor_by_stimulus_interaction",
  source_file = F_R4_ALL
)


# ============================================================
# 6. Result5 — AD x KBxN
# ============================================================

r5 <- read_csv_safe(F_R5_PRIMARY)

required_r5 <- c(
  "module",
  "estimate",
  "P",
  "BH_FDR_7modules_within_contrast"
)

miss <- setdiff(required_r5, colnames(r5))
if (length(miss)) stop("R5 primary missing columns: ", paste(miss, collapse = ", "))

R5_PRIMARY <- standard_record(
  source_result = "Result5",
  dataset = "GSE213157",
  module = r5$module,
  contrast = rep("R5 | AD×KBxN", nrow(r5)),
  effect = r5$estimate,
  pvalue = r5$P,
  fdr = r5$BH_FDR_7modules_within_contrast,
  table_role = "PRIMARY_ADxChallenge",
  source_file = F_R5_PRIMARY
)


# ============================================================
# 7. Build corrected core integration table
# ============================================================

CORE <- rbind(
  R3_PRIMARY,
  R3_AGE,
  R4_ALL,
  R5_PRIMARY
)

# Explicit biologically meaningful order.
CONTRAST_ORDER <- c(
  "R3 | AD×Lag3KO overall",
  "R3 | Lag3KO×AD | 3 mo",
  "R3 | Lag3KO×AD | 6 mo",
  "R3 | Lag3KO×AD | 9 mo",
  "R4 | Trem2KO×A11OC",
  "R4 | Trem2KO×LPS",
  "R4 | Trem2KO×OC",
  "R4 | TyrobpKO×A11OC",
  "R4 | TyrobpKO×LPS",
  "R4 | TyrobpKO×OC",
  "R5 | AD×KBxN"
)

unexpected <- setdiff(unique(CORE$contrast), CONTRAST_ORDER)
if (length(unexpected)) {
  warning("Unexpected contrast labels: ", paste(unexpected, collapse = " | "))
  CONTRAST_ORDER <- c(CONTRAST_ORDER, unexpected)
}

CORE$module <- factor(CORE$module, levels = MODULE_ORDER)
CORE$contrast <- factor(CORE$contrast, levels = CONTRAST_ORDER)

CORE <- CORE[
  order(CORE$contrast, CORE$module),
  ,
  drop = FALSE
]

CORE$module <- as.character(CORE$module)
CORE$contrast <- as.character(CORE$contrast)

# Within-contrast relative effect for visualization only.
CORE$relative_effect_within_contrast <- NA_real_

for (cc in unique(CORE$contrast)) {
  idx <- which(CORE$contrast == cc & is.finite(CORE$effect))
  den <- max(abs(CORE$effect[idx]), na.rm = TRUE)
  if (is.finite(den) && den > 0) {
    CORE$relative_effect_within_contrast[idx] <- CORE$effect[idx] / den
  }
}

write.csv(
  CORE,
  file.path(OUTDIR, "01_Result6_CORE_corrected_LONG.csv"),
  row.names = FALSE
)

coverage <- check_modules_per_contrast(CORE)

write.csv(
  coverage,
  file.path(OUTDIR, "02_contrast_7module_coverage_audit.csv"),
  row.names = FALSE
)

if (any(!coverage$all_7_present)) {
  warning("At least one core contrast does not contain all seven modules.")
}


# ============================================================
# 8. Wide matrices
# ============================================================

wide_matrix <- function(df, value_col) {

  mat <- matrix(
    NA_real_,
    nrow = length(MODULE_ORDER),
    ncol = length(CONTRAST_ORDER),
    dimnames = list(MODULE_ORDER, CONTRAST_ORDER)
  )

  for (i in seq_len(nrow(df))) {
    m <- df$module[i]
    c <- df$contrast[i]
    if (m %in% rownames(mat) && c %in% colnames(mat)) {
      mat[m, c] <- df[[value_col]][i]
    }
  }

  mat
}

REL <- wide_matrix(CORE, "relative_effect_within_contrast")
RAW <- wide_matrix(CORE, "effect")
FDR <- wide_matrix(CORE, "fdr")
PVAL <- wide_matrix(CORE, "pvalue")

write.csv(
  data.frame(module = rownames(REL), REL, check.names = FALSE),
  file.path(OUTDIR, "03_Figure6B_relative_effect_matrix.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(module = rownames(RAW), RAW, check.names = FALSE),
  file.path(OUTDIR, "04_Figure6B_raw_effect_matrix.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(module = rownames(FDR), FDR, check.names = FALSE),
  file.path(OUTDIR, "05_Figure6B_FDR_matrix.csv"),
  row.names = FALSE
)


# ============================================================
# 9. Routing-state matrix
# ============================================================

STATE <- matrix(
  "",
  nrow = nrow(RAW),
  ncol = ncol(RAW),
  dimnames = dimnames(RAW)
)

for (i in seq_len(nrow(RAW))) {
  for (j in seq_len(ncol(RAW))) {

    e <- RAW[i, j]
    q <- FDR[i, j]

    if (!is.finite(e)) next

    if (is.finite(q) && q < 0.05) {
      STATE[i, j] <- ifelse(e > 0, "UP_FDR<0.05", "DOWN_FDR<0.05")
    } else {
      STATE[i, j] <- ifelse(e > 0, "Up_NS", ifelse(e < 0, "Down_NS", "Zero"))
    }
  }
}

write.csv(
  data.frame(module = rownames(STATE), STATE, check.names = FALSE),
  file.path(OUTDIR, "06_Figure6B_routing_state_matrix.csv"),
  row.names = FALSE
)


# ============================================================
# 10. Corrected module summary
# ============================================================

module_summary <- do.call(
  rbind,
  lapply(MODULE_ORDER, function(m) {

    z <- CORE[CORE$module == m, , drop = FALSE]
    sig <- is.finite(z$fdr) & z$fdr < 0.05

    data.frame(
      module = m,
      n_context_effects = nrow(z),
      n_significant_FDR05 = sum(sig),
      n_significant_up = sum(sig & z$effect > 0),
      n_significant_down = sum(sig & z$effect < 0),
      n_positive_effects_all = sum(z$effect > 0),
      n_negative_effects_all = sum(z$effect < 0),
      mixed_direction_across_contexts =
        any(z$effect > 0) && any(z$effect < 0),
      stringsAsFactors = FALSE
    )
  })
)

write.csv(
  module_summary,
  file.path(OUTDIR, "07_Result6_module_cross_context_summary_corrected.csv"),
  row.names = FALSE
)


# ============================================================
# 11. Descriptive cross-context concordance ONLY
# ============================================================

desc <- list()
k <- 1L

for (i in seq_len(ncol(RAW) - 1L)) {
  for (j in (i + 1L):ncol(RAW)) {

    a <- RAW[, i]
    b <- RAW[, j]
    keep <- is.finite(a) & is.finite(b)

    if (sum(keep) >= 4L) {

      rho <- suppressWarnings(
        cor(a[keep], b[keep], method = "spearman")
      )

      desc[[k]] <- data.frame(
        contrast_1 = colnames(RAW)[i],
        contrast_2 = colnames(RAW)[j],
        n_modules = sum(keep),
        spearman_rho_descriptive = rho,
        same_direction_fraction = mean(sign(a[keep]) == sign(b[keep])),
        stringsAsFactors = FALSE
      )

      k <- k + 1L
    }
  }
}

DESC <- do.call(rbind, desc)

write.csv(
  DESC,
  file.path(OUTDIR, "08_cross_context_concordance_DESCRIPTIVE_ONLY.csv"),
  row.names = FALSE
)


# ============================================================
# 12. R4 focused summary
# ============================================================

R4_SUM <- R4_ALL[
  order(
    match(R4_ALL$contrast, CONTRAST_ORDER),
    match(R4_ALL$module, MODULE_ORDER)
  ),
  ,
  drop = FALSE
]

write.csv(
  R4_SUM,
  file.path(OUTDIR, "09_Result4_receptor_by_stimulus_interactions_clean.csv"),
  row.names = FALSE
)

R4_SIG <- R4_SUM[
  is.finite(R4_SUM$fdr) & R4_SUM$fdr < 0.05,
  ,
  drop = FALSE
]

write.csv(
  R4_SIG,
  file.path(OUTDIR, "10_Result4_significant_interactions_FDR05.csv"),
  row.names = FALSE
)


# ============================================================
# 13. Result5 null-context audit
# ============================================================

R5_AUDIT <- data.frame(
  contrast = "R5 | AD×KBxN",
  n_modules = nrow(R5_PRIMARY),
  n_FDR_lt_0.05 = sum(R5_PRIMARY$fdr < 0.05, na.rm = TRUE),
  minimum_FDR = min(R5_PRIMARY$fdr, na.rm = TRUE),
  interpretation =
    if (sum(R5_PRIMARY$fdr < 0.05, na.rm = TRUE) == 0L) {
      "No frozen-module AD×KBxN interaction passed FDR<0.05; retain as a null/context-specific comparator, not positive routing evidence."
    } else {
      "At least one frozen-module AD×KBxN interaction passed FDR<0.05."
    },
  stringsAsFactors = FALSE
)

write.csv(
  R5_AUDIT,
  file.path(OUTDIR, "11_Result5_primary_interaction_audit.csv"),
  row.names = FALSE
)


# ============================================================
# 14. Publication-style corrected heatmap
# ============================================================

draw_heatmap <- function(outfile, device = c("pdf", "png")) {

  device <- match.arg(device)

  if (device == "pdf") {
    pdf(outfile, width = 12.8, height = 7.2, useDingbats = FALSE)
  } else {
    png(outfile, width = 3900, height = 2200, res = 300)
  }

  op <- par(no.readonly = TRUE)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)

  par(mar = c(9.5, 12.5, 4.4, 2.5), xpd = NA)

  cols <- colorRampPalette(
    c("#2C7BB6", "#F7F7F7", "#D7191C")
  )(101)

  z <- REL
  z[z < -1] <- -1
  z[z > 1] <- 1

  image(
    x = seq_len(ncol(z)),
    y = seq_len(nrow(z)),
    z = t(z[nrow(z):1, , drop = FALSE]),
    col = cols,
    zlim = c(-1, 1),
    axes = FALSE,
    xlab = "",
    ylab = ""
  )

  short_labels <- c(
    "R3 overall",
    "R3 3 mo",
    "R3 6 mo",
    "R3 9 mo",
    "Trem2KO × A11OC",
    "Trem2KO × LPS",
    "Trem2KO × OC",
    "TyrobpKO × A11OC",
    "TyrobpKO × LPS",
    "TyrobpKO × OC",
    "R5 AD × KBxN"
  )

  axis(
    1,
    at = seq_len(ncol(z)),
    labels = short_labels,
    las = 2,
    cex.axis = 0.82,
    tick = FALSE
  )

  axis(
    2,
    at = seq_len(nrow(z)),
    labels = rev(rownames(z)),
    las = 2,
    cex.axis = 0.88,
    tick = FALSE
  )

  # Group separators
  abline(v = 4.5, lwd = 1.2)
  abline(v = 10.5, lwd = 1.2)

  # Significance labels
  for (i in seq_len(nrow(z))) {
    for (j in seq_len(ncol(z))) {

      q <- FDR[i, j]
      if (!is.finite(q)) next

      ss <- sig_symbol(q)

      if (nzchar(ss)) {
        text(
          x = j,
          y = nrow(z) - i + 1,
          labels = ss,
          cex = 0.85,
          font = 2
        )
      }
    }
  }

  title(
    main = "Receptor- and context-dependent routing of frozen microglial programmes",
    cex.main = 1.05,
    font.main = 2
  )

  mtext(
    "Within-contrast relative effect; symbols denote upstream FDR",
    side = 3,
    line = 0.35,
    cex = 0.78
  )

  # Group headings
  text(
    x = 2.5,
    y = nrow(z) + 0.95,
    labels = "LAG3 / AD stage",
    font = 2,
    cex = 0.9
  )

  text(
    x = 7.5,
    y = nrow(z) + 0.95,
    labels = "TREM2–TYROBP / stimulus",
    font = 2,
    cex = 0.9
  )

  text(
    x = 11,
    y = nrow(z) + 0.95,
    labels = "AD / second hit",
    font = 2,
    cex = 0.9
  )

  box()
}

draw_heatmap(
  file.path(OUTDIR, "Figure6B_corrected_heatmap.pdf"),
  "pdf"
)

draw_heatmap(
  file.path(OUTDIR, "Figure6B_corrected_heatmap.png"),
  "png"
)


# ============================================================
# 15. Freeze note
# ============================================================

notes <- c(
  "SCI3 Result6 Final Integration v1.0.1 — FIGURE6 FIX",
  "===================================================",
  "",
  "Critical correction:",
  "The v1.0 Figure6B incorrectly allowed the numeric Result4 field",
  "'direct_KO_minus_WT_under_stimulus' to enter the contrast label.",
  "This split 14 A11OC module rows into 14 pseudo-contrasts and produced",
  "a sparse diagonal heatmap. That visualization must not be used.",
  "",
  "Corrected core design:",
  "Result3: overall ADxLag3KO + age-specific 3/6/9-month interactions.",
  "Result4: six receptor-by-stimulus interactions (Trem2KO or TyrobpKO",
  "         crossed with A11OC, LPS, or OC).",
  "Result5: primary ADxKBxN interaction retained transparently.",
  "",
  "Interpretation constraints:",
  "- Result3 supports strong stage dependence, especially at 6 months.",
  "- Result4 supports stimulus-dependent receptor-context routing.",
  "- A11OC receptor interactions are weak/null at the frozen-module level.",
  "- Result5 ADxKBxN frozen-module interaction is null if no module reaches FDR<0.05.",
  "- Do not claim a significant AD-background second-hit module interaction when null.",
  "- Do not claim a constitutive linear LGALS3->LAG3->TREM2 pathway.",
  "- Cross-context concordance is descriptive only; no p/FDR is assigned across 7 modules."
)

writeLines(
  notes,
  file.path(OUTDIR, "RESULT6_v1.0.1_ANALYSIS_FREEZE_NOTES.txt"),
  useBytes = TRUE
)


# ============================================================
# 16. Console
# ============================================================

cat("\n============================================================\n")
cat("RESULT6 v1.0.1 FIGURE6 FIX COMPLETE\n")
cat("============================================================\n")
cat("Core rows: ", nrow(CORE), "\n", sep = "")
cat("Core contrasts: ", length(unique(CORE$contrast)), "\n", sep = "")
cat("Contrasts with all 7 modules: ", sum(coverage$all_7_present), "/",
    nrow(coverage), "\n", sep = "")
cat("Result4 significant receptor×stimulus module interactions (FDR<0.05): ",
    nrow(R4_SIG), "\n", sep = "")
cat("Result5 significant AD×KBxN module interactions (FDR<0.05): ",
    sum(R5_PRIMARY$fdr < 0.05, na.rm = TRUE), "\n", sep = "")
cat("\nOutput:\n  ", OUTDIR, "\n", sep = "")
cat("============================================================\n")

