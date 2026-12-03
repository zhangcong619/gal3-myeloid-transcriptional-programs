############################################################
# SCI3_Result2_Figure_Integration_v3.6.2_TRULY_FINAL.R
#
# TRULY FINAL refinement:
# 1) Panel D keeps simple straight leader lines.
# 2) Dense lower-right labels are separated into four non-crossing directions.
# 3) DAM canonical is moved further up-left to avoid overlap with point/dashed line.
# 4) DAM effector is moved lower-left; TREM2 is moved upper-right;
#    Cathepsin-LMP is moved left, producing a radial label layout.
# 5) Dashed-line annotation is pushed to the extreme lower-right margin.
# 6) Other panels/statistics remain unchanged.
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

BASE <- gal3_path("E:/AD3/Result 2/GSE211119")

INPUT_CANDIDATES <- c(
  file.path(BASE, "SCI3_Result2_Frozen_Module_Reversal_v2.4_output", "SCI3_Result2_Module_scores.csv"),
  file.path(BASE, "SCI3_Result2_Frozen_Module_Reversal_v2.3_output", "SCI3_Result2_Module_scores.csv"),
  file.path(BASE, "SCI3_Result2_Frozen_Module_Reversal_v2.2_output", "SCI3_Result2_Module_scores.csv"),
  file.path(BASE, "SCI3_Result2_Frozen_Module_Reversal_v2.1_output", "SCI3_Result2_Module_scores.csv")
)

FOUND <- INPUT_CANDIDATES[file.exists(INPUT_CANDIDATES)]
if (length(FOUND) == 0) stop("Cannot find SCI3_Result2_Module_scores.csv")
SCORE_FILE <- FOUND[1]

OUT <- file.path(BASE, "SCI3_Result2_Figure_Integration_v3.6.2_TRULY_FINAL_output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("===========================================================\n")
cat("SCI3 Result2 Figure Integration v3.6.2 TRULY FINAL\n")
cat("===========================================================\n")
cat("Input:\n", SCORE_FILE, "\n\n")

############################################################
# 1. LOAD DATA
############################################################

dat <- read.csv(SCORE_FILE, check.names = FALSE, stringsAsFactors = FALSE)

if (!all(c("sample", "group") %in% colnames(dat))) {
  stop("Input must contain sample and group columns.")
}

module_cols <- setdiff(colnames(dat), c("sample", "group"))

for (m in module_cols) {
  dat[[m]] <- suppressWarnings(as.numeric(dat[[m]]))
}

group_order <- c("Naive", "Vehicle", "TD139")
if (any(!dat$group %in% group_order)) stop("Unexpected group labels.")

dat$group <- factor(dat$group, levels = group_order)
dat <- dat[order(dat$group, dat$sample), , drop = FALSE]
rownames(dat) <- NULL

cat("Biological replicates:\n")
print(table(dat$group))
cat("\n")

write.csv(dat, file.path(OUT, "00_Module_scores_input_frozen.csv"), row.names = FALSE)

############################################################
# 2. MODULE ORDER / LABELS
############################################################

preferred_order <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

module_order <- c(
  intersect(preferred_order, module_cols),
  setdiff(module_cols, preferred_order)
)

pretty_names <- c(
  DAM_canonical = "DAM canonical",
  DAM_effector = "DAM effector",
  TREM2_TYROBP_SYK = "TREM2-TYROBP-SYK",
  Cathepsin_LMP = "Cathepsin-LMP",
  NLRP3_inflammasome = "NLRP3 inflammasome",
  Homeostatic_Microglia = "Homeostatic microglia",
  TLR4_MyD88_NFkB = "TLR4-MyD88-NFkB"
)

pretty <- function(x) {
  y <- pretty_names[x]
  y[is.na(y)] <- gsub("_", " ", x[is.na(y)])
  unname(y)
}

############################################################
# 3. PALETTE
############################################################

COL_TEXT        <- "#1E1E1E"
COL_AXIS        <- "#515151"
COL_GRID        <- "#D9D9D9"
COL_GREY        <- "#B5B5B5"
COL_GREY_DARK   <- "#777777"
COL_GREY_LIGHT  <- "#EEEEEE"

COL_BLUE        <- "#527D99"
COL_BLUE_DARK   <- "#2E5871"
COL_BLUE_LIGHT  <- "#DCE8EF"

COL_RED         <- "#C66A6A"
COL_RED_LIGHT   <- "#F0DADA"

COL_TEAL        <- "#648E89"
COL_WHITE       <- "#FFFFFF"

COL_LEADER      <- "#A4A4A4"

GROUP_COL <- c(
  Naive   = "#B8B8B8",
  Vehicle = "#C96C6C",
  TD139   = "#5E88A3"
)

HEAT_COL <- colorRampPalette(c("#4B78A4", "#F7F7F7", "#C75F5F"))(101)

############################################################
# 4. STATISTICAL HELPERS
############################################################

safe_ttest <- function(x, y) {
  out <- tryCatch(
    t.test(x, y, var.equal = FALSE),
    error = function(e) NULL
  )

  if (is.null(out)) {
    return(c(delta = mean(x) - mean(y), ci_low = NA_real_, ci_high = NA_real_, p = NA_real_))
  }

  c(
    delta   = mean(x) - mean(y),
    ci_low  = unname(out$conf.int[1]),
    ci_high = unname(out$conf.int[2]),
    p       = out$p.value
  )
}

hedges_g <- function(td139, vehicle) {
  n1 <- length(td139)
  n0 <- length(vehicle)
  if (n1 < 2 || n0 < 2) return(NA_real_)

  s1 <- var(td139)
  s0 <- var(vehicle)
  df <- n1 + n0 - 2
  sp <- sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / df)

  if (!is.finite(sp) || sp == 0) return(NA_real_)

  d <- (mean(td139) - mean(vehicle)) / sp
  J <- 1 - 3 / (4 * df - 1)
  J * d
}

exact_perm_p_3v3 <- function(td139, vehicle) {
  x <- c(td139, vehicle)
  if (length(x) != 6) return(NA_real_)

  obs <- abs(mean(td139) - mean(vehicle))
  cmb <- combn(6, 3)
  diffs <- apply(cmb, 2, function(idx) abs(mean(x[idx]) - mean(x[-idx])))
  mean(diffs >= (obs - 1e-12))
}

############################################################
# 5. STATISTICS TABLE
############################################################

stats_list <- vector("list", length(module_order))

for (i in seq_along(module_order)) {
  m <- module_order[i]

  naive   <- dat[dat$group == "Naive",   m]
  vehicle <- dat[dat$group == "Vehicle", m]
  td139   <- dat[dat$group == "TD139",   m]

  ws <- safe_ttest(td139, vehicle)

  naive_mean   <- mean(naive)
  vehicle_mean <- mean(vehicle)
  td139_mean   <- mean(td139)

  induction_delta <- vehicle_mean - naive_mean
  treatment_delta <- td139_mean - vehicle_mean

  baseline_distance <- abs(vehicle_mean - naive_mean)
  post_distance     <- abs(td139_mean - naive_mean)

  return_fraction <- if (baseline_distance > 1e-10) {
    (baseline_distance - post_distance) / baseline_distance
  } else {
    NA_real_
  }

  stats_list[[i]] <- data.frame(
    module = m,
    label  = pretty(m),
    Naive_mean   = naive_mean,
    Vehicle_mean = vehicle_mean,
    TD139_mean   = td139_mean,
    Vehicle_minus_Naive = induction_delta,
    TD139_minus_Vehicle = treatment_delta,
    Delta_CI_low  = ws["ci_low"],
    Delta_CI_high = ws["ci_high"],
    Welch_P       = ws["p"],
    Exact_permutation_P_3v3 = exact_perm_p_3v3(td139, vehicle),
    Hedges_g = hedges_g(td139, vehicle),
    Return_to_naive_fraction = return_fraction,
    stringsAsFactors = FALSE
  )
}

stats_df <- do.call(rbind, stats_list)

stats_df$BH_FDR <- p.adjust(stats_df$Welch_P, method = "BH")

stats_df$Reversal_class <- ifelse(
  stats_df$BH_FDR < 0.05 & stats_df$Return_to_naive_fraction >= 0.80,
  "near-complete return",
  ifelse(
    stats_df$BH_FDR < 0.05 & stats_df$Return_to_naive_fraction > 0,
    "partial return",
    "not significant"
  )
)

write.csv(stats_df, file.path(OUT, "01_Module_effect_size_and_reversal_statistics_v3.6.2.csv"), row.names = FALSE)

############################################################
# 6. CORRELATION TABLE
############################################################

score_mat <- as.matrix(dat[, module_order, drop = FALSE])
storage.mode(score_mat) <- "double"

cor_mat <- cor(score_mat, method = "spearman", use = "pairwise.complete.obs")

pairs <- combn(module_order, 2, simplify = FALSE)
edge_list <- lapply(pairs, function(pair) {
  ct <- suppressWarnings(cor.test(score_mat[, pair[1]], score_mat[, pair[2]], method = "spearman", exact = FALSE))
  data.frame(
    module1 = pair[1],
    module2 = pair[2],
    rho = unname(ct$estimate),
    p_value = ct$p.value,
    stringsAsFactors = FALSE
  )
})

edges <- do.call(rbind, edge_list)
edges$BH_FDR <- p.adjust(edges$p_value, method = "BH")
edges$abs_rho <- abs(edges$rho)

write.csv(edges, file.path(OUT, "02_Module_Spearman_edges_v3.6.2.csv"), row.names = FALSE)
write.csv(cor_mat, file.path(OUT, "03_Module_Spearman_matrix_v3.6.2.csv"))

############################################################
# 7. GRAPHICS HELPERS
############################################################

save_triplet <- function(draw_fun, prefix, width, height) {
  pdf(paste0(prefix, ".pdf"), width = width, height = height, family = "sans", useDingbats = FALSE)
  draw_fun()
  dev.off()

  tiff(paste0(prefix, ".tiff"), width = width, height = height, units = "in", res = 600, compression = "lzw")
  draw_fun()
  dev.off()

  png(paste0(prefix, ".png"), width = width, height = height, units = "in", res = 300)
  draw_fun()
  dev.off()
}

panel_header <- function(letter, title_text) {
  mtext(letter, side = 3, line = 0.62, adj = 0, font = 2, cex = 1.42, col = COL_TEXT)
  mtext(title_text, side = 3, line = 0.62, adj = 0.50, font = 2, cex = 1.02, col = COL_TEXT)
}

draw_straight_leader <- function(px, py, lx, ly, adjx = 0, col = COL_LEADER, lwd = 0.46) {
  end_x <- if (adjx == 0) lx - 0.015 else lx + 0.015
  segments(px, py, end_x, ly, col = col, lwd = lwd)
}

############################################################
# 8A. PANEL A
############################################################

draw_panel_A <- function(show_letter = TRUE) {

  par(mar = c(2.05, 1.00, 3.05, 1.00), xpd = FALSE, family = "sans")

  plot(NA, xlim = c(0, 10), ylim = c(0, 6), axes = FALSE, xlab = "", ylab = "", bty = "n")

  if (show_letter) panel_header("A", "GSE211119 perturbation design")

  rect(0.62, 2.48, 2.25, 3.52, border = COL_AXIS, lwd = 0.92, col = "#F7F7F7")
  text(1.435, 3.15, "BALB/cJ mice", font = 2, cex = 0.92, col = COL_TEXT)
  text(1.435, 2.77, "retina", cex = 0.78, col = COL_AXIS)

  segments(2.25, 3.00, 2.82, 3.00, lwd = 0.92, col = COL_AXIS)
  segments(2.82, 3.00, 2.82, 4.10, lwd = 0.92, col = COL_AXIS)
  segments(2.82, 3.00, 2.82, 1.90, lwd = 0.92, col = COL_AXIS)
  arrows(2.82, 4.10, 3.30, 4.10, length = 0.060, lwd = 0.92, col = COL_AXIS)

  rect(3.40, 3.52, 5.72, 4.70, border = COL_AXIS, lwd = 0.92, col = COL_GREY_LIGHT)
  rect(3.40, 4.47, 5.72, 4.70, border = NA, col = GROUP_COL["Naive"])
  text(4.56, 4.16, "Naive control", font = 2, cex = 0.98, col = COL_TEXT)
  text(4.56, 3.80, "No light injury  |  n = 3", cex = 0.76, col = COL_AXIS)

  arrows(2.82, 1.90, 3.30, 1.90, length = 0.060, lwd = 0.92, col = COL_AXIS)
  rect(3.40, 1.43, 5.08, 2.37, border = COL_AXIS, lwd = 0.92, col = "#F8F8F8")
  text(4.24, 2.04, "Light injury", font = 2, cex = 0.92, col = COL_TEXT)
  text(4.24, 1.67, "4 days", cex = 0.74, col = COL_AXIS)

  segments(5.08, 1.90, 5.67, 1.90, lwd = 0.92, col = COL_AXIS)
  segments(5.67, 1.90, 5.67, 2.66, lwd = 0.92, col = COL_AXIS)
  segments(5.67, 1.90, 5.67, 1.06, lwd = 0.92, col = COL_AXIS)

  arrows(5.67, 2.66, 6.20, 2.66, length = 0.060, lwd = 0.92, col = COL_AXIS)
  rect(6.30, 2.18, 9.03, 3.16, border = COL_AXIS, lwd = 0.92, col = COL_RED_LIGHT)
  rect(6.30, 2.93, 9.03, 3.16, border = NA, col = GROUP_COL["Vehicle"])
  text(7.665, 2.66, "Vehicle", font = 2, cex = 0.97, col = COL_TEXT)
  text(7.665, 2.36, "n = 3", cex = 0.74, col = COL_AXIS)

  arrows(5.67, 1.06, 6.20, 1.06, length = 0.060, lwd = 0.92, col = COL_AXIS)
  rect(6.30, 0.57, 9.03, 1.55, border = COL_AXIS, lwd = 0.92, col = COL_BLUE_LIGHT)
  rect(6.30, 1.32, 9.03, 1.55, border = NA, col = GROUP_COL["TD139"])
  text(7.665, 1.07, "TD139", font = 2, cex = 0.97, col = COL_TEXT)
  text(7.665, 0.77, "Gal3 inhibitor  |  n = 3", cex = 0.73, col = COL_AXIS)

  text(5.0, 0.11, "LFC1/LFC2 libraries summed within biological replicate", cex = 0.72, col = COL_AXIS)
}

############################################################
# 8B. PANEL B
############################################################

draw_panel_B <- function(show_letter = TRUE) {

  par(mar = c(5.50, 8.45, 3.05, 1.05), xpd = FALSE, family = "sans")

  hm_raw <- as.matrix(dat[, module_order, drop = FALSE])
  hm_z <- scale(hm_raw)
  hm <- t(hm_z)
  hm[hm > 2.3] <- 2.3
  hm[hm < -2.3] <- -2.3

  plot_modules <- rev(module_order)
  hm_plot <- hm[plot_modules, , drop = FALSE]

  plot(NA,
       xlim = c(0.5, 9.5),
       ylim = c(-0.30, length(plot_modules) + 1.40),
       axes = FALSE, xlab = "", ylab = "", bty = "n")

  if (show_letter) panel_header("B", "Frozen module activity")

  zmin <- -2.3
  zmax <-  2.3

  map_color <- function(z) {
    idx <- round((z - zmin) / (zmax - zmin) * 100) + 1
    idx <- max(1, min(101, idx))
    HEAT_COL[idx]
  }

  for (i in seq_len(nrow(hm_plot))) {
    for (j in seq_len(ncol(hm_plot))) {
      rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, border = NA, col = map_color(hm_plot[i, j]))
    }
  }

  rect(0.5, 0.5, 9.5, nrow(hm_plot) + 0.5, border = COL_AXIS, lwd = 0.72)
  abline(v = c(3.5, 6.5), col = COL_WHITE, lwd = 1.8)

  axis(2, at = seq_len(nrow(hm_plot)), labels = pretty(plot_modules),
       las = 2, tick = FALSE, line = -0.14, cex.axis = 0.84, col.axis = COL_TEXT)

  axis(1, at = 1:9, labels = c("N1","N2","N3","V1","V2","V3","T1","T2","T3"),
       tick = FALSE, line = -0.06, cex.axis = 0.84, col.axis = COL_TEXT)

  y1 <- nrow(hm_plot) + 0.70
  y2 <- nrow(hm_plot) + 0.86

  rect(0.5, y1, 3.5, y2, border = NA, col = GROUP_COL["Naive"])
  rect(3.5, y1, 6.5, y2, border = NA, col = GROUP_COL["Vehicle"])
  rect(6.5, y1, 9.5, y2, border = NA, col = GROUP_COL["TD139"])

  text(c(2, 5, 8), rep(nrow(hm_plot) + 1.01, 3), c("Naive","Vehicle","TD139"),
       cex = 0.75, font = 2, col = COL_TEXT)

  key_left  <- 5.90
  key_right <- 8.92
  key_y1 <- -0.10
  key_y2 <- 0.055

  key_x <- seq(key_left, key_right, length.out = 102)
  for (i in 1:101) rect(key_x[i], key_y1, key_x[i + 1], key_y2, border = NA, col = HEAT_COL[i])

  text(5.55, -0.022, "Row z-score", adj = c(1, 0.5), cex = 0.70, col = COL_AXIS)
  text(c(key_left, (key_left + key_right) / 2, key_right), rep(-0.22, 3),
       c("-2.3", "0", "+2.3"), cex = 0.64, col = COL_AXIS)
}

############################################################
# 8C. PANEL C
############################################################

draw_panel_C <- function(show_letter = TRUE) {

  es <- stats_df[order(stats_df$TD139_minus_Vehicle, decreasing = FALSE), , drop = FALSE]
  es <- es[nrow(es):1, , drop = FALSE]

  n  <- nrow(es)
  yy <- seq_len(n)

  all_ci <- c(es$Delta_CI_low, es$Delta_CI_high, 0)
  xmin <- min(all_ci, na.rm = TRUE)
  xmax <- max(all_ci, na.rm = TRUE)
  span <- xmax - xmin
  if (!is.finite(span) || span <= 0) span <- 1

  x_q <- xmax + 0.058 * span
  xlim <- c(xmin - 0.05 * span, xmax + 0.145 * span)

  par(mar = c(4.55, 8.05, 3.05, 0.85), xpd = FALSE, family = "sans")

  plot(NA, xlim = xlim, ylim = c(0.45, n + 0.62), axes = FALSE, xlab = "", ylab = "", bty = "n")

  if (show_letter) panel_header("C", "TD139 effect-size ranking")

  axis(1, col = COL_AXIS, col.axis = COL_TEXT, cex.axis = 0.84, lwd = 0.76, tck = -0.015)
  axis(2, at = yy, labels = es$label, las = 2, tick = FALSE, line = -0.10, cex.axis = 0.83, col.axis = COL_TEXT)

  abline(v = 0, lty = 2, lwd = 0.85, col = COL_GREY)

  for (i in seq_len(n)) {

    sig <- is.finite(es$BH_FDR[i]) && es$BH_FDR[i] < 0.05
    line_col <- if (sig) COL_BLUE_DARK else COL_GREY_DARK
    fill_col <- if (sig) COL_BLUE else COL_WHITE

    segments(es$Delta_CI_low[i], yy[i], es$Delta_CI_high[i], yy[i], lwd = 1.35, col = line_col)
    segments(es$Delta_CI_low[i], yy[i] - 0.060, es$Delta_CI_low[i], yy[i] + 0.060, lwd = 0.88, col = line_col)
    segments(es$Delta_CI_high[i], yy[i] - 0.060, es$Delta_CI_high[i], yy[i] + 0.060, lwd = 0.88, col = line_col)

    points(es$TD139_minus_Vehicle[i], yy[i], pch = 21, cex = 1.03, lwd = 0.70, col = COL_TEXT, bg = fill_col)

    q_lab <- if (es$BH_FDR[i] < 0.001) "q<0.001" else sprintf("q=%.3f", es$BH_FDR[i])

    text(x_q, yy[i], q_lab,
         adj = c(0, 0.5), cex = 0.73,
         font = if (sig) 2 else 1,
         col = if (sig) COL_BLUE_DARK else COL_AXIS)
  }

  text(x_q, n + 0.47, "BH q", adj = c(0, 0.5), cex = 0.73, font = 2, col = COL_TEXT)

  mtext(expression(Delta * " module score (TD139 - Vehicle), 95% CI"),
        side = 1, line = 2.76, cex = 0.83, col = COL_TEXT)
}

############################################################
# 8D. PANEL D
############################################################

draw_panel_D <- function(show_letter = TRUE) {

  dd <- stats_df

  x <- dd$Vehicle_minus_Naive
  y <- dd$TD139_minus_Vehicle
  names(x) <- dd$module
  names(y) <- dd$module

  xlim_use <- c(-0.12, 1.72)
  ylim_use <- c(-1.48, 0.18)

  par(mar = c(5.05, 5.45, 3.05, 1.15), xpd = FALSE, family = "sans")

  plot(NA, xlim = xlim_use, ylim = ylim_use, xlab = "", ylab = "", axes = FALSE, bty = "n")
  if (show_letter) panel_header("D", "Injury induction and TD139 reversal")

  axis(1, at = seq(0, 1.5, by = 0.5), cex.axis = 0.84, col.axis = COL_TEXT,
       col = COL_AXIS, lwd = 0.76, tck = -0.015)

  axis(2, at = seq(-1.5, 0, by = 0.5), las = 1, cex.axis = 0.84,
       col.axis = COL_TEXT, col = COL_AXIS, lwd = 0.76, tck = -0.015)

  abline(h = 0, v = 0, col = COL_GRID, lwd = 0.75)
  abline(a = 0, b = -1, lty = 2, lwd = 0.90, col = COL_GREY_DARK)

  for (i in seq_len(nrow(dd))) {
    sig <- is.finite(dd$BH_FDR[i]) && dd$BH_FDR[i] < 0.05
    ret <- dd$Return_to_naive_fraction[i]

    point_fill <- if (sig && is.finite(ret) && ret >= 0.80) {
      COL_TEAL
    } else if (sig) {
      COL_BLUE
    } else {
      COL_WHITE
    }

    point_border <- if (sig) COL_TEXT else COL_GREY_DARK

    points(x[i], y[i], pch = 21, cex = 1.34, lwd = 0.78, col = point_border, bg = point_fill)
  }

  # TRULY FINAL straight-leader layout.
  # The dense lower-right cluster is deliberately spread radially:
  # Cathepsin -> left, DAM canonical -> up-left,
  # DAM effector -> down-left, TREM2 -> up-right.
  label_pos <- data.frame(
    module = c(
      "TLR4_MyD88_NFkB",
      "NLRP3_inflammasome",
      "Homeostatic_Microglia",
      "Cathepsin_LMP",
      "DAM_canonical",
      "DAM_effector",
      "TREM2_TYROBP_SYK"
    ),
    lx = c(
      0.12,
      0.33,
      0.60,
      0.72,
      0.94,
      0.95,
      1.48
    ),
    ly = c(
       0.105,
      -0.100,
      -0.425,
      -0.930,
      -0.735,
      -1.355,
      -0.885
    ),
    adjx = c(
      0,
      0,
      0,
      1,
      1,
      1,
      0
    ),
    label = c(
      "TLR4-NFkB",
      "NLRP3",
      "Homeostatic",
      "Cathepsin-LMP",
      "DAM canonical",
      "DAM effector",
      "TREM2-TYROBP-SYK"
    ),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(label_pos))) {
    m <- label_pos$module[i]
    if (!(m %in% names(x))) next

    draw_straight_leader(
      px = x[m],
      py = y[m],
      lx = label_pos$lx[i],
      ly = label_pos$ly[i],
      adjx = label_pos$adjx[i],
      col = COL_LEADER,
      lwd = 0.46
    )

    text(label_pos$lx[i], label_pos$ly[i],
         label_pos$label[i],
         adj = c(label_pos$adjx[i], 0.5),
         cex = 0.70,
         font = if (dd$BH_FDR[match(m, dd$module)] < 0.05) 2 else 1,
         col = COL_TEXT)
  }

  mtext("Injury induction: Vehicle - Naive", side = 1, line = 2.90, cex = 0.83, col = COL_TEXT)
  mtext("TD139 effect: TD139 - Vehicle", side = 2, line = 3.28, cex = 0.83, col = COL_TEXT)

  text(1.50, -1.445,
       "Dashed line: complete return\nto the Naive mean",
       cex = 0.59, col = COL_AXIS, adj = c(0.5, 0.5))

  legend("bottomleft",
         inset = c(0.01, 0.018),
         legend = c("q<0.05; return >=80%", "q<0.05; partial return", "not significant"),
         pch = 21,
         pt.bg = c(COL_TEAL, COL_BLUE, COL_WHITE),
         col = c(COL_TEXT, COL_TEXT, COL_GREY_DARK),
         pt.cex = 0.98,
         bty = "n",
         cex = 0.61,
         y.intersp = 0.96)
}

############################################################
# 9. MAIN FIGURE
############################################################

draw_main_figure <- function() {
  layout(matrix(c(1,2,3,4), nrow = 2, byrow = TRUE),
         widths = c(0.94, 1.06),
         heights = c(0.88, 1.12))
  par(oma = c(0.12, 0.12, 0.12, 0.12))
  draw_panel_A(TRUE)
  draw_panel_B(TRUE)
  draw_panel_C(TRUE)
  draw_panel_D(TRUE)
}

############################################################
# 10. SUPPLEMENTARY CORRELATION NETWORK
############################################################

draw_supp_network <- function() {

  core_nodes <- c("DAM_canonical", "DAM_effector", "TREM2_TYROBP_SYK", "Cathepsin_LMP", "NLRP3_inflammasome")
  core_nodes <- intersect(core_nodes, module_order)

  core_edges <- edges[
    edges$module1 %in% core_nodes &
    edges$module2 %in% core_nodes &
    edges$BH_FDR < 0.05 &
    edges$abs_rho >= 0.80, , drop = FALSE
  ]

  pos <- data.frame(
    module = c("DAM_canonical", "DAM_effector", "TREM2_TYROBP_SYK", "Cathepsin_LMP", "NLRP3_inflammasome"),
    x = c(-0.82, 0.82, 0.00, -0.68, 0.68),
    y = c(0.82, 0.82, 0.05, -0.76, -0.76),
    stringsAsFactors = FALSE
  )
  pos <- pos[pos$module %in% core_nodes, , drop = FALSE]
  rownames(pos) <- pos$module

  par(mar = c(2.4, 1.0, 2.9, 1.0), xpd = FALSE, family = "sans")
  plot(NA, xlim = c(-1.35, 1.35), ylim = c(-1.18, 1.23), axes = FALSE,
       xlab = "", ylab = "", bty = "n", asp = 1)
  mtext("Exploratory core module correlation network", side = 3, line = 0.5, font = 2, cex = 1.02)

  if (nrow(core_edges) > 0) {
    for (i in seq_len(nrow(core_edges))) {
      a <- core_edges$module1[i]
      b <- core_edges$module2[i]
      rho <- core_edges$rho[i]

      if (!(a %in% rownames(pos)) || !(b %in% rownames(pos))) next

      edge_col <- if (rho >= 0) COL_RED else COL_BLUE
      edge_lwd <- 1.0 + 2.8 * ((abs(rho) - 0.80) / 0.20)
      edge_lwd <- max(1.0, min(3.8, edge_lwd))

      segments(pos[a, "x"], pos[a, "y"], pos[b, "x"], pos[b, "y"],
               col = adjustcolor(edge_col, alpha.f = 0.44), lwd = edge_lwd)
    }
  }

  for (m in rownames(pos)) {
    central <- (m == "TREM2_TYROBP_SYK")
    points(pos[m, "x"], pos[m, "y"], pch = 21,
           cex = if (central) 4.2 else 3.8,
           lwd = if (central) 1.6 else 1.1,
           col = COL_BLUE_DARK,
           bg  = if (central) "#AFC9DA" else "#DCE8EF")
  }

  lab <- data.frame(
    module = c("DAM_canonical", "DAM_effector", "TREM2_TYROBP_SYK", "Cathepsin_LMP", "NLRP3_inflammasome"),
    x = c(-0.96, 0.96, 0.00, -0.82, 0.82),
    y = c(1.05, 1.05, -0.22, -1.01, -1.01),
    label = c("DAM\ncanonical", "DAM\neffector", "TREM2-TYROBP-SYK", "Cathepsin-LMP", "NLRP3\ninflammasome"),
    stringsAsFactors = FALSE
  )
  lab <- lab[lab$module %in% core_nodes, , drop = FALSE]

  for (i in seq_len(nrow(lab))) {
    text(lab$x[i], lab$y[i], lab$label[i], cex = 0.73, font = 2, col = COL_TEXT)
  }

  text(0, -1.13,
       expression(paste("Spearman, n=9; edges: |", rho, "| ", "\u2265", " 0.80 and BH q<0.05")),
       cex = 0.67, col = COL_AXIS)
}

############################################################
# 11. SUPPLEMENTARY TRAJECTORY GRID
############################################################

draw_trajectory_grid <- function() {

  par(mfrow = c(3,3),
      mar = c(3.8, 4.0, 2.4, 0.8),
      oma = c(0.4, 0.4, 1.7, 0.4),
      family = "sans")

  for (m in module_order) {
    yy <- dat[[m]]

    boxplot(yy ~ dat$group,
            outline = FALSE,
            border = COL_AXIS,
            col = c(COL_GREY_LIGHT, COL_RED_LIGHT, COL_BLUE_LIGHT),
            ylab = "Module score",
            xlab = "",
            main = pretty(m),
            cex.main = 0.89,
            cex.axis = 0.77,
            cex.lab = 0.79)

    for (g in seq_along(group_order)) {
      vals <- yy[dat$group == group_order[g]]
      points(jitter(rep(g, length(vals)), amount = 0.06), vals,
             pch = 21, cex = 0.94, col = COL_TEXT, bg = GROUP_COL[group_order[g]])
    }

    means <- sapply(group_order, function(g) mean(yy[dat$group == g]))
    lines(1:3, means, type = "b", pch = 19, lwd = 1.05, col = COL_AXIS)
  }

  remaining <- 9 - length(module_order)
  if (remaining > 0) for (i in seq_len(remaining)) plot.new()

  mtext("Naive - Vehicle - TD139 module trajectories", outer = TRUE, line = 0.5, font = 2, cex = 1.06)
}

############################################################
# 12. SAVE FIGURES
############################################################

cat("Saving v3.6.2 main figure...\n")

save_triplet(draw_main_figure,
             file.path(OUT, "SCI3_Result2_Figure_v3.6.2_TRULY_FINAL"),
             width = 13.4, height = 9.0)

save_triplet(function() draw_panel_A(FALSE),
             file.path(OUT, "Panel_A_Experimental_Design_v3.6.2"),
             width = 7.3, height = 4.3)

save_triplet(function() draw_panel_B(FALSE),
             file.path(OUT, "Panel_B_Module_Heatmap_v3.6.2"),
             width = 7.6, height = 5.2)

save_triplet(function() draw_panel_C(FALSE),
             file.path(OUT, "Panel_C_DeltaScore_Forest_v3.6.2"),
             width = 7.2, height = 5.1)

save_triplet(function() draw_panel_D(FALSE),
             file.path(OUT, "Panel_D_Injury_TD139_Reversal_Map_v3.6.2"),
             width = 7.0, height = 5.8)

save_triplet(draw_supp_network,
             file.path(OUT, "Supplementary_Core_Module_Correlation_Network_v3.6.2"),
             width = 6.5, height = 5.8)

save_triplet(draw_trajectory_grid,
             file.path(OUT, "Supplementary_Module_Trajectories_v3.6.2"),
             width = 10.5, height = 9.0)

############################################################
# 13. TEXT OUTPUTS
############################################################

legend_text <- c(
  "Figure X. Pharmacological Galectin-3 inhibition reverses injury-associated transcriptional programmes.",
  "",
  "(A) Experimental design of GSE211119. BALB/cJ retinal samples were assigned to a Naive control arm or light-injury arms receiving vehicle or the Galectin-3 inhibitor TD139. LFC1/LFC2 technical libraries from the same biological replicate were summed upstream, yielding three biological replicates per group.",
  "",
  "(B) Row-standardized scores of seven prespecified frozen modules across Naive, Vehicle, and TD139 biological replicates. Blue and red denote relatively lower and higher module activity, respectively.",
  "",
  "(C) TD139 effect-size ranking. Points show mean module-score differences (TD139 minus Vehicle), and horizontal lines show Welch 95% confidence intervals. Benjamini-Hochberg adjusted q values are shown at right.",
  "",
  "(D) Injury induction-TD139 reversal map. The x-axis represents injury-associated induction (Vehicle minus Naive), whereas the y-axis represents the TD139 effect (TD139 minus Vehicle). The dashed y = -x line denotes complete return to the Naive group mean. Teal points indicate modules with BH q < 0.05 and at least 80% return toward the Naive mean; blue points indicate significant partial return; open points are not significant."
)

writeLines(legend_text, file.path(OUT, "Figure_legend_draft_v3.6.2.txt"))

notes_text <- c(
  "SCI3 Result2 v3.6.2 TRULY FINAL — statistical and figure notes",
  "",
  "Biological unit:",
  "- LFC1/LFC2 technical libraries belonging to the same biological replicate were summed upstream.",
  "- The module analysis therefore contains n=3 biological replicates per group.",
  "",
  "Primary comparison:",
  "- TD139 vs Vehicle.",
  "",
  "Statistics:",
  "- Welch two-sample t test is used for the displayed module-score comparison.",
  "- Benjamini-Hochberg correction is applied across the seven frozen modules.",
  "- Hedges g is retained in the output table.",
  "- Exact 3-vs-3 permutation P is retained as a small-sample sensitivity analysis.",
  "",
  "Panel D:",
  "- Vehicle minus Naive represents injury-associated induction.",
  "- TD139 minus Vehicle represents pharmacological treatment effect.",
  "- y = -x is the exact group-mean position expected for complete return to the Naive mean.",
  "- This version uses straight leader lines with a radial, non-crossing label layout in the dense lower-right cluster."
)

writeLines(notes_text, file.path(OUT, "STATISTICAL_AND_FIGURE_NOTES_v3.6.2.txt"))

manifest <- c(
  "SCI3 Result2 Figure Integration v3.6.2 TRULY FINAL",
  "",
  "Main figure:",
  "SCI3_Result2_Figure_v3.6.2_TRULY_FINAL.pdf",
  "SCI3_Result2_Figure_v3.6.2_TRULY_FINAL.tiff",
  "SCI3_Result2_Figure_v3.6.2_TRULY_FINAL.png",
  "",
  "Individual main panels:",
  "Panel_A_Experimental_Design_v3.6.2.*",
  "Panel_B_Module_Heatmap_v3.6.2.*",
  "Panel_C_DeltaScore_Forest_v3.6.2.*",
  "Panel_D_Injury_TD139_Reversal_Map_v3.6.2.*",
  "",
  "Supplementary:",
  "Supplementary_Core_Module_Correlation_Network_v3.6.2.*",
  "Supplementary_Module_Trajectories_v3.6.2.*",
  "",
  "Statistics:",
  "00_Module_scores_input_frozen.csv",
  "01_Module_effect_size_and_reversal_statistics_v3.6.2.csv",
  "02_Module_Spearman_edges_v3.6.2.csv",
  "03_Module_Spearman_matrix_v3.6.2.csv"
)

writeLines(manifest, file.path(OUT, "FIGURE_MANIFEST_v3.6.2.txt"))

cat("\n===========================================================\n")
cat("SCI3 Result2 v3.6.2 TRULY FINAL COMPLETE\n")
cat("Output:\n", OUT, "\n")
cat("===========================================================\n")

