# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result6_Figure6_FINAL_Publication_v1.0.R
#
# Purpose
# -------
# Generate the FINAL publication-ready Figure 6 for Result6.
#
# Input:
#   E:/AD3/Result 6/
#   SCI3_Result6_FinalIntegrationPipeline_v1.0.1_FIGURE6FIX_output/
#     01_Result6_CORE_corrected_LONG.csv
#
# Main Figure 6:
#   FDR-masked heatmap
#
# Visual encoding:
#   - Cell hue = within-contrast relative effect
#   - FDR < 0.05  : full color
#   - 0.05 <= FDR < 0.10 : pale color
#   - FDR >= 0.10 : neutral light gray
#   - Symbols:
#       .   FDR < 0.10
#       *   FDR < 0.05
#       **  FDR < 0.01
#       *** FDR < 0.001
#
# Supplementary:
#   Unmasked heatmap showing all effect directions/magnitudes.
#
# IMPORTANT
# ---------
# No new statistical inference is performed here.
# Upstream validated effect estimates and FDR values are used as-is.
#
# Base R only.
############################################################

options(stringsAsFactors = FALSE)

# ============================================================
# 0. Paths
# ============================================================

ROOT <- gal3_path("E:/AD3/Result 6")

INPUT_DIR <- file.path(
  ROOT,
  "SCI3_Result6_FinalIntegrationPipeline_v1.0.1_FIGURE6FIX_output"
)

INPUT_FILE <- file.path(
  INPUT_DIR,
  "01_Result6_CORE_corrected_LONG.csv"
)

OUTDIR <- file.path(
  ROOT,
  "SCI3_Result6_Figure6_FINAL_Publication_v1.0_output"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(INPUT_FILE)) {
  stop(
    "Required input file not found:\n",
    INPUT_FILE,
    "\nRun SCI3_Result6_FinalIntegrationPipeline_v1.0.1_FIGURE6FIX.R first."
  )
}


# ============================================================
# 1. Frozen ordering
# ============================================================

MODULE_ORDER <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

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

DISPLAY_LABELS <- c(
  "Overall",
  "3 mo",
  "6 mo",
  "9 mo",
  "Trem2KO × A11OC",
  "Trem2KO × LPS",
  "Trem2KO × OC",
  "TyrobpKO × A11OC",
  "TyrobpKO × LPS",
  "TyrobpKO × OC",
  "AD × KBxN"
)

MODULE_DISPLAY <- c(
  "DAM canonical",
  "DAM effector",
  "TREM2–TYROBP–SYK",
  "Cathepsin–LMP",
  "NLRP3 inflammasome",
  "Homeostatic microglia",
  "TLR4–MyD88–NF-κB"
)


# ============================================================
# 2. Read and validate data
# ============================================================

core <- read.csv(
  INPUT_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_cols <- c(
  "module",
  "contrast",
  "effect",
  "fdr",
  "relative_effect_within_contrast"
)

missing_cols <- setdiff(required_cols, colnames(core))

if (length(missing_cols) > 0L) {
  stop(
    "Missing required columns:\n",
    paste(missing_cols, collapse = ", ")
  )
}

core$effect <- suppressWarnings(as.numeric(core$effect))
core$fdr <- suppressWarnings(as.numeric(core$fdr))
core$relative_effect_within_contrast <- suppressWarnings(
  as.numeric(core$relative_effect_within_contrast)
)

# Keep only frozen modules / frozen contrasts.
core <- core[
  core$module %in% MODULE_ORDER &
  core$contrast %in% CONTRAST_ORDER,
  ,
  drop = FALSE
]

# Verify exact 7 x 11 structure.
coverage <- table(core$module, core$contrast)

if (!all(MODULE_ORDER %in% rownames(coverage))) {
  stop("Not all 7 frozen modules are represented.")
}

if (!all(CONTRAST_ORDER %in% colnames(coverage))) {
  stop("Not all 11 frozen contrasts are represented.")
}

if (nrow(core) != 77L) {
  warning(
    "Expected 77 rows (7 modules x 11 contrasts), observed ",
    nrow(core),
    "."
  )
}


# ============================================================
# 3. Build matrices
# ============================================================

make_matrix <- function(value_col) {

  mat <- matrix(
    NA_real_,
    nrow = length(MODULE_ORDER),
    ncol = length(CONTRAST_ORDER),
    dimnames = list(MODULE_ORDER, CONTRAST_ORDER)
  )

  for (i in seq_len(nrow(core))) {

    m <- core$module[i]
    c <- core$contrast[i]

    mat[m, c] <- core[[value_col]][i]
  }

  mat
}

REL <- make_matrix("relative_effect_within_contrast")
RAW <- make_matrix("effect")
FDR <- make_matrix("fdr")

# Clamp visualization scale.
REL[REL < -1] <- -1
REL[REL > 1] <- 1


# ============================================================
# 4. Significance helpers
# ============================================================

sig_symbol <- function(q) {

  if (!is.finite(q)) return("")

  if (q < 0.001) return("***")
  if (q < 0.01) return("**")
  if (q < 0.05) return("*")
  if (q < 0.10) return(".")

  ""
}

sig_class <- function(q) {

  if (!is.finite(q)) return("missing")

  if (q < 0.05) return("significant")
  if (q < 0.10) return("trend")

  "nonsignificant"
}


# ============================================================
# 5. Color functions
# ============================================================

# Diverging palette.
NEG_COLOR <- "#2C7BB6"
MID_COLOR <- "#F7F7F7"
POS_COLOR <- "#D7191C"
NS_COLOR  <- "#ECEFF1"

palette_fun <- colorRampPalette(
  c(NEG_COLOR, MID_COLOR, POS_COLOR)
)

PALETTE <- palette_fun(201)

effect_to_color <- function(x) {

  if (!is.finite(x)) return("#FFFFFF")

  x <- max(-1, min(1, x))

  idx <- round((x + 1) / 2 * 200) + 1
  idx <- max(1, min(201, idx))

  PALETTE[idx]
}

masked_cell_color <- function(effect, q) {

  cls <- sig_class(q)

  if (cls == "missing") {
    return("#FFFFFF")
  }

  if (cls == "nonsignificant") {
    return(NS_COLOR)
  }

  base_col <- effect_to_color(effect)

  if (cls == "trend") {
    return(adjustcolor(base_col, alpha.f = 0.38))
  }

  # Full color for FDR < 0.05
  base_col
}


# ============================================================
# 6. Figure layout constants
# ============================================================

N_MOD <- length(MODULE_ORDER)
N_CON <- length(CONTRAST_ORDER)

X_LEFT <- 0.5
X_RIGHT <- N_CON + 0.5
Y_BOTTOM <- 0.5
Y_TOP <- N_MOD + 0.5

# Major group boundaries:
# columns 1-4 = Result3
# columns 5-10 = Result4
# column 11 = Result5
GROUP_BREAKS <- c(4.5, 10.5)


# ============================================================
# 7. Drawing engine
# ============================================================

draw_heatmap_cells <- function(masked = TRUE) {

  plot(
    NA,
    xlim = c(X_LEFT, X_RIGHT),
    ylim = c(Y_BOTTOM, Y_TOP),
    xaxs = "i",
    yaxs = "i",
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  for (i in seq_len(N_MOD)) {

    for (j in seq_len(N_CON)) {

      eff <- REL[i, j]
      q <- FDR[i, j]

      fill <- if (masked) {
        masked_cell_color(eff, q)
      } else {
        effect_to_color(eff)
      }

      rect(
        xleft = j - 0.5,
        ybottom = N_MOD - i + 0.5,
        xright = j + 0.5,
        ytop = N_MOD - i + 1.5,
        col = fill,
        border = NA
      )

      ss <- sig_symbol(q)

      if (nzchar(ss)) {
        text(
          x = j,
          y = N_MOD - i + 1,
          labels = ss,
          cex = 0.85,
          font = 2
        )
      }
    }
  }

  # Outer border
  rect(
    X_LEFT,
    Y_BOTTOM,
    X_RIGHT,
    Y_TOP,
    border = "#303030",
    lwd = 1.2
  )

  # Major group separators
  for (b in GROUP_BREAKS) {
    segments(
      x0 = b,
      y0 = Y_BOTTOM,
      x1 = b,
      y1 = Y_TOP,
      lwd = 1.25,
      col = "#303030"
    )
  }

  # X labels
  axis(
    1,
    at = seq_len(N_CON),
    labels = DISPLAY_LABELS,
    las = 2,
    tick = FALSE,
    line = -0.2,
    cex.axis = 0.80
  )

  # Y labels
  axis(
    2,
    at = seq_len(N_MOD),
    labels = rev(MODULE_DISPLAY),
    las = 2,
    tick = FALSE,
    line = -0.3,
    cex.axis = 0.86
  )
}


draw_group_headers <- function() {

  usr <- par("usr")

  y_header <- usr[4] + 0.23

  text(
    x = 2.5,
    y = y_header,
    labels = "LAG3 / AD stage",
    font = 2,
    cex = 0.90,
    xpd = NA
  )

  text(
    x = 7.5,
    y = y_header,
    labels = "TREM2–TYROBP / stimulus",
    font = 2,
    cex = 0.90,
    xpd = NA
  )

  text(
    x = 11,
    y = y_header,
    labels = "AD / second hit",
    font = 2,
    cex = 0.90,
    xpd = NA
  )
}


draw_colorbar <- function() {

  par(fig = c(0.42, 0.73, 0.03, 0.085), new = TRUE, mar = c(1.7, 0.5, 0.2, 0.5))

  z <- matrix(seq(-1, 1, length.out = 201), nrow = 1)

  image(
    x = seq(-1, 1, length.out = 201),
    y = 1,
    z = t(z),
    col = PALETTE,
    axes = FALSE,
    xlab = "",
    ylab = "",
    zlim = c(-1, 1)
  )

  axis(
    1,
    at = c(-1, 0, 1),
    labels = c("-1", "0", "+1"),
    tick = TRUE,
    cex.axis = 0.72,
    line = -0.2
  )

  mtext(
    "Within-contrast relative effect",
    side = 1,
    line = 1.0,
    cex = 0.72
  )

  box()
}


draw_significance_legend <- function(masked = TRUE) {

  par(fig = c(0.75, 0.985, 0.02, 0.095), new = TRUE, mar = c(0, 0, 0, 0))

  plot(
    NA,
    xlim = c(0, 1),
    ylim = c(0, 1),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  if (masked) {

    legend(
      "center",
      legend = c(
        "FDR < 0.05: full color",
        "0.05 ≤ FDR < 0.10: pale color",
        "FDR ≥ 0.10: neutral gray",
        ". <0.10   * <0.05   ** <0.01   *** <0.001"
      ),
      bty = "n",
      cex = 0.66,
      x.intersp = 0.5,
      y.intersp = 0.92
    )

  } else {

    legend(
      "center",
      legend = c(
        "All cells show relative effect",
        ". <0.10   * <0.05   ** <0.01   *** <0.001"
      ),
      bty = "n",
      cex = 0.68,
      y.intersp = 0.95
    )
  }
}


draw_full_figure <- function(masked = TRUE) {

  layout(matrix(c(1, 1), nrow = 1))

  par(
    mar = c(8.7, 12.2, 5.0, 1.4),
    oma = c(2.6, 0.6, 0.6, 0.6),
    xpd = NA
  )

  draw_heatmap_cells(masked = masked)

  title(
    main = "Receptor- and context-dependent routing of frozen microglial programmes",
    cex.main = 1.08,
    font.main = 2,
    line = 2.5
  )

  subtitle <- if (masked) {
    "FDR-masked effect map; symbols denote upstream false-discovery rates"
  } else {
    "Unmasked within-contrast relative effects; symbols denote upstream false-discovery rates"
  }

  mtext(
    subtitle,
    side = 3,
    line = 1.0,
    cex = 0.78
  )

  draw_group_headers()
  draw_colorbar()
  draw_significance_legend(masked = masked)
}


# ============================================================
# 8. Export devices
# ============================================================

export_pdf <- function(path, masked = TRUE) {
  pdf(
    path,
    width = 13.0,
    height = 8.0,
    useDingbats = FALSE,
    family = "sans"
  )
  draw_full_figure(masked)
  dev.off()
}

export_png <- function(path, masked = TRUE, dpi = 600) {
  png(
    path,
    width = 13.0,
    height = 8.0,
    units = "in",
    res = dpi,
    type = "cairo-png"
  )
  draw_full_figure(masked)
  dev.off()
}

export_tiff <- function(path, masked = TRUE, dpi = 600) {
  tiff(
    path,
    width = 13.0,
    height = 8.0,
    units = "in",
    res = dpi,
    compression = "lzw",
    type = "cairo"
  )
  draw_full_figure(masked)
  dev.off()
}


# ============================================================
# 9. Main Figure 6
# ============================================================

cat("Exporting FINAL Figure 6...\n")

export_pdf(
  file.path(OUTDIR, "Figure6_FINAL_FDRmasked.pdf"),
  masked = TRUE
)

export_png(
  file.path(OUTDIR, "Figure6_FINAL_FDRmasked_600dpi.png"),
  masked = TRUE,
  dpi = 600
)

# TIFF may fail on some Windows builds if cairo TIFF support is absent.
try(
  export_tiff(
    file.path(OUTDIR, "Figure6_FINAL_FDRmasked_600dpi.tiff"),
    masked = TRUE,
    dpi = 600
  ),
  silent = TRUE
)


# ============================================================
# 10. Supplementary unmasked version
# ============================================================

cat("Exporting Supplementary unmasked heatmap...\n")

export_pdf(
  file.path(OUTDIR, "FigureS_Result6_unmasked_effect_heatmap.pdf"),
  masked = FALSE
)

export_png(
  file.path(OUTDIR, "FigureS_Result6_unmasked_effect_heatmap_600dpi.png"),
  masked = FALSE,
  dpi = 600
)


# ============================================================
# 11. Source-data table for Figure 6
# ============================================================

SOURCE_DATA <- core[
  match(
    paste(
      rep(MODULE_ORDER, times = length(CONTRAST_ORDER)),
      rep(CONTRAST_ORDER, each = length(MODULE_ORDER)),
      sep = "||"
    ),
    paste(core$module, core$contrast, sep = "||")
  ),
  ,
  drop = FALSE
]

SOURCE_DATA$display_module <- MODULE_DISPLAY[
  match(SOURCE_DATA$module, MODULE_ORDER)
]

SOURCE_DATA$display_contrast <- DISPLAY_LABELS[
  match(SOURCE_DATA$contrast, CONTRAST_ORDER)
]

SOURCE_DATA$FDR_display_class <- ifelse(
  SOURCE_DATA$fdr < 0.05,
  "FDR<0.05",
  ifelse(
    SOURCE_DATA$fdr < 0.10,
    "0.05<=FDR<0.10",
    "FDR>=0.10"
  )
)

SOURCE_DATA$significance_symbol <- vapply(
  SOURCE_DATA$fdr,
  sig_symbol,
  character(1)
)

write.csv(
  SOURCE_DATA,
  file.path(OUTDIR, "Figure6_SOURCE_DATA.csv"),
  row.names = FALSE
)


# ============================================================
# 12. Figure legend draft
# ============================================================

legend_text <- c(
  "Figure 6. Receptor- and context-dependent routing of frozen microglial programmes.",
  "",
  paste0(
    "Cross-dataset integration of seven prespecified microglial modules using ",
    "validated within-dataset effect estimates from Result3 (GSE307127), ",
    "Result4 (GSE316055), and Result5 (GSE213157). "
  ),
  paste0(
    "Columns represent the overall and age-specific AD×Lag3KO interactions, ",
    "Trem2KO- or TyrobpKO-by-stimulus interactions, and the AD×KBxN interaction. "
  ),
  paste0(
    "Cell hue denotes the effect direction and magnitude after scaling each ",
    "contrast by its maximum absolute effect; therefore, color intensity is ",
    "interpreted only within a contrast and is not an absolute cross-dataset ",
    "comparison. "
  ),
  paste0(
    "To emphasize inferential support, cells with FDR<0.05 are shown at full ",
    "saturation, cells with 0.05≤FDR<0.10 are shown in pale color, and cells ",
    "with FDR≥0.10 are shown in neutral gray. "
  ),
  paste0(
    "Symbols denote upstream false-discovery rates: . FDR<0.10, * FDR<0.05, ",
    "** FDR<0.01, and *** FDR<0.001. "
  ),
  paste0(
    "The visualization highlights pronounced mid-stage LAG3-dependent remodeling ",
    "and stimulus-contingent TREM2/TYROBP-dependent routing, while the AD×KBxN ",
    "comparison did not show a significant frozen-module interaction after ",
    "multiple-testing correction."
  )
)

writeLines(
  legend_text,
  file.path(OUTDIR, "Figure6_LEGEND_DRAFT.txt"),
  useBytes = TRUE
)


# ============================================================
# 13. Freeze notes
# ============================================================

freeze_notes <- c(
  "SCI3 Result6 Figure 6 FINAL Publication v1.0",
  "============================================",
  "",
  "MAIN FIGURE:",
  "Figure6_FINAL_FDRmasked.*",
  "",
  "VISUAL RULES:",
  "1. Hue = within-contrast relative effect.",
  "2. FDR<0.05 = full color.",
  "3. 0.05<=FDR<0.10 = pale color.",
  "4. FDR>=0.10 = neutral gray.",
  "5. Upstream FDR symbols are preserved.",
  "",
  "INTERPRETATION RULES:",
  "1. Color intensity must not be compared quantitatively across datasets.",
  "2. Result3 supports strong stage dependence, with broad remodeling at 6 months.",
  "3. Result4 supports stimulus-contingent receptor-context routing.",
  "4. A11OC interactions are weak/null at the seven-module level.",
  "5. Result5 ADxKBxN has 0/7 modules significant at FDR<0.05 and is retained as a null/context comparator.",
  "6. Do not claim a constitutive linear LGALS3->LAG3->TREM2 pathway.",
  "7. Do not claim significant TyrobpKO-vs-Trem2KO differences unless supported by the direct upstream formal contrast.",
  "",
  "SUPPLEMENTARY:",
  "FigureS_Result6_unmasked_effect_heatmap.* preserves all effect colors for transparency."
)

writeLines(
  freeze_notes,
  file.path(OUTDIR, "RESULT6_FIGURE6_FINAL_FREEZE_NOTES.txt"),
  useBytes = TRUE
)


# ============================================================
# 14. Console summary
# ============================================================

cat("\n============================================================\n")
cat("SCI3 Result6 Figure 6 FINAL Publication v1.0 COMPLETE\n")
cat("============================================================\n")
cat("Rows in source data: ", nrow(SOURCE_DATA), "\n", sep = "")
cat("Modules: 7\n")
cat("Contrasts: 11\n")
cat("Main figure: Figure6_FINAL_FDRmasked\n")
cat("Supplementary: FigureS_Result6_unmasked_effect_heatmap\n")
cat("\nOutput directory:\n  ", OUTDIR, "\n", sep = "")
cat("============================================================\n")

