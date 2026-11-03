# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result7_FigureGeneration_v1.3_RESULT1to6_STYLEMATCH_FINAL.R
#
# Result7 publication figure generation — style matched to Results1–6.
#
# IMPORTANT
# ---------
# This script is FIGURE-ONLY.
# It does NOT refit any statistical model, recalculate P/FDR values,
# alter the frozen seven modules, or change the post-hoc HC definition.
#
# Frozen analysis source:
#   SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY_output
#
# Main Figure 7 is reorganized to match the visual grammar used in
# Results1–6:
#   A. Cross-dataset boundary-testing framework
#   B. Context-dependent boundary-testing synthesis
#   C. Integrated frozen-programme effect heatmap
#   D. Context-dependent Tet2KO effect profiles
#
# The UMAP and diagnostic plots are moved to Supplementary Figure S7,
# where they serve their proper annotation/sensitivity role.
#
# Supplementary Figure S7:
#   A. GSE298597 UMAP localization
#   B. GSE174412 bulk effect forest plot
#   C. Cluster marker-score audit
#   D. Broad sample-level cell-class composition
#   E. High-confidence retention by sample
#   F. Mouse-level MAIN WT vs Tet2KO module scores
############################################################

options(stringsAsFactors = FALSE)
options(width = 180)

# ============================================================
# 0. Paths
# ============================================================

ROOT <- gal3_path("E:/AD3/Result 7")

ANALYSIS_DIR <- file.path(
  ROOT,
  "SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY_output"
)

OUTDIR <- file.path(
  ROOT,
  "SCI3_Result7_FigureGeneration_v1.3_RESULT1to6_STYLEMATCH_FINAL_output"
)

PANEL_DIR <- file.path(OUTDIR, "INDIVIDUAL_PANELS")
SUPP_DIR <- file.path(OUTDIR, "SUPPLEMENTARY")
SOURCE_DIR <- file.path(OUTDIR, "SOURCE_DATA")

for (d in c(OUTDIR, PANEL_DIR, SUPP_DIR, SOURCE_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ============================================================
# 1. Packages
# ============================================================

required_packages <- c("ggplot2")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    ". Install them first, then rerun."
  )
}

library(ggplot2)

# ============================================================
# 2. Frozen inputs
# ============================================================

FILES <- list(
  bulk_long = file.path(
    ANALYSIS_DIR, "CROSS_DATASET",
    "01_PRIMARY_bulk_frozen_module_effects_LONG.csv"
  ),
  bulk_summary = file.path(
    ANALYSIS_DIR, "CROSS_DATASET",
    "06_PRIMARY_bulk_analysis_summary.csv"
  ),
  key_summary = file.path(
    ANALYSIS_DIR, "CROSS_DATASET",
    "07_RESULT7_key_summary_metrics.csv"
  ),
  cluster_hc = file.path(
    ANALYSIS_DIR, "GSE298597",
    "04B_POSTHOC_high_confidence_infiltrating_cluster_audit.csv"
  ),
  sample_comp = file.path(
    ANALYSIS_DIR, "GSE298597",
    "05_EXPLORATORY_sample_cell_composition.csv"
  ),
  sample_hc = file.path(
    ANALYSIS_DIR, "GSE298597",
    "05B_POSTHOC_high_confidence_infiltrating_sample_composition.csv"
  ),
  hc_scores = file.path(
    ANALYSIS_DIR, "GSE298597",
    "08B_POSTHOC_high_confidence_frozen_module_pseudobulk_scores.csv"
  ),
  hc_contrasts = file.path(
    ANALYSIS_DIR, "GSE298597",
    "09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv"
  ),
  sensitivity = file.path(
    ANALYSIS_DIR, "GSE298597",
    "10_POSTHOC_broad_vs_high_confidence_sensitivity_comparison.csv"
  ),
  umap = file.path(
    ANALYSIS_DIR, "GSE298597",
    "10_EXPLORATORY_UMAP_coordinates.csv"
  )
)

missing_files <- names(FILES)[!file.exists(unlist(FILES))]

if (length(missing_files) > 0L) {
  stop(
    "Required frozen Result7 file(s) missing:\n",
    paste0("  - ", missing_files, ": ", unlist(FILES[missing_files]), collapse = "\n"),
    "\nRun SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY.R first."
  )
}

read_csv_safe <- function(path) {
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

bulk_long <- read_csv_safe(FILES$bulk_long)
bulk_summary <- read_csv_safe(FILES$bulk_summary)
key_summary <- read_csv_safe(FILES$key_summary)
cluster_hc <- read_csv_safe(FILES$cluster_hc)
sample_comp <- read_csv_safe(FILES$sample_comp)
sample_hc <- read_csv_safe(FILES$sample_hc)
hc_scores <- read_csv_safe(FILES$hc_scores)
hc_contrasts <- read_csv_safe(FILES$hc_contrasts)
sensitivity <- read_csv_safe(FILES$sensitivity)
umap <- read_csv_safe(FILES$umap)

# ============================================================
# 3. Frozen labels / style system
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

MODULE_DISPLAY <- c(
  DAM_canonical = "DAM canonical",
  DAM_effector = "DAM effector",
  TREM2_TYROBP_SYK = "TREM2-TYROBP-SYK",
  Cathepsin_LMP = "Cathepsin-LMP",
  NLRP3_inflammasome = "NLRP3 inflammasome",
  Homeostatic_Microglia = "Homeostatic microglia",
  TLR4_MyD88_NFkB = "TLR4-MyD88-NF-kB"
)

STRATUM_DISPLAY <- c(
  MAIN_CD11a_LPS = "MAIN: CD11a + LPS",
  VALIDATION_CD45_noLPS = "VALIDATION: CD45 + no LPS"
)

# Results1–6 style palette
COL_NAVY <- "#123A63"
COL_BLUE <- "#2C7FB8"
COL_BLUE_DARK <- "#1F5A92"
COL_BLUE_PALE <- "#EEF6FB"

COL_GREEN <- "#159D74"
COL_GREEN_DARK <- "#0B7D5B"
COL_GREEN_PALE <- "#EFF9F4"

COL_ORANGE <- "#E68613"
COL_ORANGE_DARK <- "#C96A00"
COL_ORANGE_PALE <- "#FFF5E8"

COL_GREY <- "#6F7882"
COL_GREY_DARK <- "#3F474F"
COL_GREY_MID <- "#BFC6CC"
COL_GREY_PALE <- "#F3F5F6"

COL_RED <- "#D73027"
COL_HEAT_BLUE <- "#2C7BB6"
COL_HEAT_ZERO <- "#F7F7F7"
COL_TEXT <- "#14181C"
COL_GRID <- "#E2E5E8"

COL_TET2 <- "#D55E00"
COL_DNMT3A <- "#0072B2"
COL_WT <- "#4D4D4D"

# ============================================================
# 4. Helpers
# ============================================================

safe_num <- function(x) suppressWarnings(as.numeric(x))

sig_code <- function(q) {
  out <- rep("", length(q))
  ok <- is.finite(q)
  out[ok & q < 0.10] <- "."
  out[ok & q < 0.05] <- "*"
  out[ok & q < 0.01] <- "**"
  out[ok & q < 0.001] <- "***"
  out
}

metric_value <- function(df, metric_name, default = NA_character_) {
  if (!all(c("metric", "value") %in% colnames(df))) return(default)
  hit <- df$value[df$metric == metric_name]
  if (length(hit) == 0L) return(default)
  as.character(hit[1])
}

panel_theme <- function(base_size = 9.2, grid_y = TRUE) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(family = "sans", color = COL_TEXT),
      axis.text = element_text(color = COL_TEXT),
      axis.title = element_text(color = COL_TEXT),
      axis.line = element_line(color = "#4F555B", size = 0.45),
      axis.ticks = element_line(color = "#4F555B", size = 0.4),
      panel.grid.major.y = if (grid_y) {
        element_line(color = COL_GRID, size = 0.38)
      } else {
        element_blank()
      },
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(
        face = "bold", size = base_size + 2.4,
        hjust = 0, margin = margin(b = 3)
      ),
      plot.subtitle = element_text(
        size = base_size - 0.5, color = "#4B5055",
        hjust = 0, margin = margin(b = 3)
      ),
      plot.tag = element_text(
        face = "bold", size = base_size + 9,
        color = COL_NAVY
      ),
      plot.tag.position = c(-0.03, 1.03),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = COL_TEXT),
      plot.margin = margin(8, 8, 8, 10)
    )
}

heat_theme <- function(base_size = 9.0) {
  theme_void(base_size = base_size) +
    theme(
      text = element_text(family = "sans", color = COL_TEXT),
      plot.title = element_text(
        face = "bold", size = base_size + 2.7,
        hjust = 0, margin = margin(b = 4)
      ),
      plot.subtitle = element_text(
        size = base_size - 0.3, color = "#4B5055",
        hjust = 0, margin = margin(b = 3)
      ),
      plot.tag = element_text(
        face = "bold", size = base_size + 9,
        color = COL_NAVY
      ),
      plot.tag.position = c(-0.03, 1.03),
      legend.title = element_text(face = "bold", size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.5),
      plot.caption = element_text(
        size = base_size - 1.0, color = "#333333", hjust = 0
      ),
      plot.margin = margin(22, 15, 8, 15)
    )
}

open_device <- function(path, type = c("pdf", "png", "tiff"), width, height, res = 600) {
  type <- match.arg(type)

  if (type == "pdf") {
    grDevices::pdf(
      path, width = width, height = height,
      useDingbats = FALSE, family = "sans", onefile = TRUE
    )
  } else if (type == "png") {
    grDevices::png(
      path, width = width, height = height,
      units = "in", res = res, bg = "white"
    )
  } else {
    grDevices::tiff(
      path, width = width, height = height,
      units = "in", res = res, compression = "lzw", bg = "white"
    )
  }
}

save_plot <- function(plot_obj, stem, width, height, outdir = PANEL_DIR) {
  for (tp in c("pdf", "png", "tiff")) {
    ext <- if (tp == "tiff") "tiff" else tp
    fn <- if (tp == "pdf") {
      paste0(stem, ".pdf")
    } else {
      paste0(stem, "_600dpi.", ext)
    }

    open_device(file.path(outdir, fn), tp, width, height, 600)
    print(plot_obj)
    grDevices::dev.off()
  }
}

write_source <- function(df, filename) {
  write.csv(df, file.path(SOURCE_DIR, filename), row.names = FALSE)
}

draw_box <- function(xmin, xmax, ymin, ymax, fill, border, title, body,
                     title_y = NULL, body_y = NULL,
                     title_size = 3.2, body_size = 2.7) {
  if (is.null(title_y)) title_y <- ymax - 0.07
  if (is.null(body_y)) body_y <- (ymin + ymax) / 2 - 0.03

  list(
    annotate(
      "rect",
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
      fill = fill, color = border, size = 0.75
    ),
    annotate(
      "text",
      x = (xmin + xmax) / 2, y = title_y,
      label = title, fontface = "bold",
      size = title_size, color = COL_TEXT
    ),
    annotate(
      "text",
      x = (xmin + xmax) / 2, y = body_y,
      label = body, size = body_size,
      lineheight = 0.98, color = COL_TEXT
    )
  )
}

# ============================================================
# 5. Frozen summary values
# ============================================================

n174_sig <- 0L
if ("GSE174412" %in% bulk_summary$dataset) {
  z <- safe_num(
    bulk_summary$n_modules_FDR_lt_0_05[
      bulk_summary$dataset == "GSE174412"
    ]
  )
  if (length(z) > 0L && is.finite(z[1])) n174_sig <- as.integer(z[1])
}

n_r5_sig <- suppressWarnings(as.integer(metric_value(
  key_summary,
  "Result5_ADxKBxN_modules_FDR_lt_0_05",
  "0"
)))
if (!is.finite(n_r5_sig)) n_r5_sig <- 0L

main_hc_tet2 <- hc_contrasts[
  hc_contrasts$stratum == "MAIN_CD11a_LPS" &
    hc_contrasts$contrast == "Tet2KO_vs_WT",
  ,
  drop = FALSE
]

val_hc_tet2 <- hc_contrasts[
  hc_contrasts$stratum == "VALIDATION_CD45_noLPS" &
    hc_contrasts$contrast == "Tet2KO_vs_WT",
  ,
  drop = FALSE
]

main_hc_dnmt3a <- hc_contrasts[
  hc_contrasts$stratum == "MAIN_CD11a_LPS" &
    hc_contrasts$contrast == "Dnmt3aKO_vs_WT",
  ,
  drop = FALSE
]

val_hc_dnmt3a <- hc_contrasts[
  hc_contrasts$stratum == "VALIDATION_CD45_noLPS" &
    hc_contrasts$contrast == "Dnmt3aKO_vs_WT",
  ,
  drop = FALSE
]

n_main_hc_sig <- sum(safe_num(main_hc_tet2$BH_FDR_7modules) < 0.05, na.rm = TRUE)
n_val_hc_sig <- sum(safe_num(val_hc_tet2$BH_FDR_7modules) < 0.05, na.rm = TRUE)

# ============================================================
# 6. MAIN FIGURE 7A
# Cross-dataset boundary-testing framework
# ============================================================

pA <- ggplot() +
  draw_box(
    0.03, 0.31, 0.61, 0.91,
    COL_BLUE_PALE, COL_BLUE,
    "Surgical-injury bulk",
    paste0(
      "GSE95426 | GSE174412\n",
      "mapping-limited | ", n174_sig, "/7 FDR<0.05"
    )
  ) +
  annotate(
    "text", x = 0.17, y = 0.64,
    label = "independent injury boundary",
    size = 2.65, fontface = "bold", color = COL_BLUE_DARK
  ) +
  draw_box(
    0.36, 0.64, 0.61, 0.91,
    COL_GREEN_PALE, COL_GREEN,
    "GSE298597",
    "5xFAD BM chimeras\nTet2KO / Dnmt3aKO\nMAIN vs VALIDATION"
  ) +
  annotate(
    "text", x = 0.50, y = 0.64,
    label = "genotype x context",
    size = 2.65, fontface = "bold", color = COL_GREEN_DARK
  ) +
  draw_box(
    0.69, 0.97, 0.61, 0.91,
    COL_ORANGE_PALE, COL_ORANGE,
    "GSE213157",
    paste0(
      "AD x KBxN frozen comparator\n",
      n_r5_sig, "/7 modules FDR<0.05"
    )
  ) +
  annotate(
    "text", x = 0.83, y = 0.64,
    label = "second-hit boundary",
    size = 2.65, fontface = "bold", color = COL_ORANGE_DARK
  ) +
  annotate(
    "rect",
    xmin = 0.30, xmax = 0.70, ymin = 0.31, ymax = 0.49,
    fill = COL_GREY_PALE, color = COL_GREY, size = 0.70
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.42,
    label = "7 prespecified frozen modules",
    fontface = "bold", size = 3.25
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.345,
    label = "DAM | TREM2-TYROBP | lysosome | NLRP3 | homeostatic | TLR4",
    size = 2.28, color = COL_GREY_DARK
  ) +
  annotate(
    "rect",
    xmin = 0.27, xmax = 0.73, ymin = 0.07, ymax = 0.20,
    fill = "#F5F7F8", color = "#87919A", size = 0.65
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.135,
    label = "Mouse/sample-level inference + within-contrast BH FDR",
    fontface = "bold", size = 2.85
  ) +
  geom_segment(
    data = data.frame(
      x = c(0.17, 0.50, 0.83),
      y = rep(0.61, 3),
      xend = rep(0.50, 3),
      yend = rep(0.50, 3)
    ),
    aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE,
    color = "#6A7076", size = 0.55,
    arrow = grid::arrow(length = grid::unit(0.075, "inches"), type = "closed")
  ) +
  annotate(
    "segment",
    x = 0.50, xend = 0.50, y = 0.31, yend = 0.21,
    color = "#6A7076", size = 0.55,
    arrow = grid::arrow(length = grid::unit(0.075, "inches"), type = "closed")
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void() +
  theme(
    plot.title = element_text(
      face = "bold", size = 12.4, hjust = 0,
      margin = margin(b = 2)
    ),
    plot.tag = element_text(
      face = "bold", size = 20, color = COL_NAVY
    ),
    plot.tag.position = c(-0.03, 1.04),
    plot.margin = margin(10, 8, 4, 12)
  ) +
  labs(
    tag = "A",
    title = "Cross-dataset boundary-testing framework"
  )

# ============================================================
# 7. MAIN FIGURE 7B
# Context-dependent boundary-testing synthesis
# ============================================================

pB <- ggplot() +
  annotate(
    "rect",
    xmin = 0.24, xmax = 0.76, ymin = 0.80, ymax = 0.94,
    fill = "#F5F7F8", color = "#727C85", size = 0.70
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.87,
    label = "Frozen disease-associated myeloid programme",
    fontface = "bold", size = 3.2
  ) +
  draw_box(
    0.03, 0.31, 0.51, 0.70,
    COL_BLUE_PALE, COL_BLUE,
    "Surgical-injury boundary",
    paste0(
      "GSE174412: ", n174_sig, "/7 FDR<0.05\n",
      "GSE95426: mapping-limited"
    ),
    title_size = 2.9, body_size = 2.5
  ) +
  draw_box(
    0.36, 0.64, 0.51, 0.70,
    COL_GREEN_PALE, COL_GREEN,
    "MAIN Tet2KO",
    paste0(
      "DAM canonical / effector down\n",
      n_main_hc_sig, "/7 HC FDR<0.05"
    ),
    title_size = 2.9, body_size = 2.5
  ) +
  draw_box(
    0.69, 0.97, 0.51, 0.70,
    COL_ORANGE_PALE, COL_ORANGE,
    "Alternate context",
    paste0(
      "VALIDATION Tet2KO: ", n_val_hc_sig, "/7\n",
      "Dnmt3aKO: no matched pattern"
    ),
    title_size = 2.9, body_size = 2.5
  ) +
  annotate(
    "rect",
    xmin = 0.30, xmax = 0.70, ymin = 0.24, ymax = 0.37,
    fill = COL_GREY_PALE, color = "#707980", size = 0.65
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.305,
    label = "Context-dependent programme perturbation",
    fontface = "bold", size = 2.95
  ) +
  annotate(
    "rect",
    xmin = 0.27, xmax = 0.73, ymin = 0.04, ymax = 0.15,
    fill = "#EEF5FB", color = "#7A9ABB", size = 0.65
  ) +
  annotate(
    "text",
    x = 0.50, y = 0.095,
    label = "Boundary-defined rather than universal replication",
    fontface = "bold", size = 2.85
  ) +
  geom_segment(
    data = data.frame(
      x = rep(0.50, 3),
      y = rep(0.80, 3),
      xend = c(0.17, 0.50, 0.83),
      yend = rep(0.71, 3)
    ),
    aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE,
    color = "#6A7076", size = 0.50,
    arrow = grid::arrow(length = grid::unit(0.07, "inches"), type = "closed")
  ) +
  geom_segment(
    data = data.frame(
      x = c(0.17, 0.50, 0.83),
      y = rep(0.51, 3),
      xend = rep(0.50, 3),
      yend = rep(0.38, 3)
    ),
    aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE,
    color = "#6A7076", size = 0.50,
    arrow = grid::arrow(length = grid::unit(0.07, "inches"), type = "closed")
  ) +
  annotate(
    "segment",
    x = 0.50, xend = 0.50, y = 0.24, yend = 0.16,
    color = "#6A7076", size = 0.50,
    arrow = grid::arrow(length = grid::unit(0.07, "inches"), type = "closed")
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void() +
  theme(
    plot.title = element_text(
      face = "bold", size = 12.4, hjust = 0,
      margin = margin(b = 2)
    ),
    plot.tag = element_text(
      face = "bold", size = 20, color = COL_NAVY
    ),
    plot.tag.position = c(-0.03, 1.04),
    plot.margin = margin(10, 8, 4, 12)
  ) +
  labs(
    tag = "B",
    title = "Context-dependent boundary-testing synthesis"
  )

# ============================================================
# 8. MAIN FIGURE 7C
# Integrated frozen-programme heatmap
# ============================================================

b174 <- bulk_long[
  bulk_long$dataset == "GSE174412" &
    bulk_long$module %in% MODULE_ORDER,
  ,
  drop = FALSE
]

main_sens <- sensitivity[
  sensitivity$stratum == "MAIN_CD11a_LPS" &
    sensitivity$contrast == "Tet2KO_vs_WT" &
    sensitivity$module %in% MODULE_ORDER,
  ,
  drop = FALSE
]

make_profile <- function(module, beta, fdr, profile, group) {
  data.frame(
    module = module,
    beta = safe_num(beta),
    FDR = safe_num(fdr),
    profile = profile,
    group = group,
    stringsAsFactors = FALSE
  )
}

c_long <- rbind(
  make_profile(
    b174$module, b174$effect_beta, b174$BH_FDR_7modules,
    "GSE174412\nPND", "Surgical injury"
  ),
  make_profile(
    main_sens$module, main_sens$broad_effect_beta,
    main_sens$broad_BH_FDR_7modules,
    "MAIN\nTet2 broad", "Tet2KO / context"
  ),
  make_profile(
    main_sens$module, main_sens$HC_effect_beta,
    main_sens$HC_BH_FDR_7modules,
    "MAIN\nTet2 HC", "Tet2KO / context"
  ),
  make_profile(
    val_hc_tet2$module, val_hc_tet2$effect_beta,
    val_hc_tet2$BH_FDR_7modules,
    "VALIDATION\nTet2 HC", "Tet2KO / context"
  ),
  make_profile(
    main_hc_dnmt3a$module, main_hc_dnmt3a$effect_beta,
    main_hc_dnmt3a$BH_FDR_7modules,
    "MAIN\nDnmt3a HC", "Dnmt3aKO / context"
  ),
  make_profile(
    val_hc_dnmt3a$module, val_hc_dnmt3a$effect_beta,
    val_hc_dnmt3a$BH_FDR_7modules,
    "VALIDATION\nDnmt3a HC", "Dnmt3aKO / context"
  )
)

PROFILE_ORDER <- c(
  "GSE174412\nPND",
  "MAIN\nTet2 broad",
  "MAIN\nTet2 HC",
  "VALIDATION\nTet2 HC",
  "MAIN\nDnmt3a HC",
  "VALIDATION\nDnmt3a HC"
)

c_long$profile <- factor(c_long$profile, levels = PROFILE_ORDER)

# Visualization-only within-contrast scaling.
# This mirrors the Results1–6 heatmap visual grammar and avoids implying
# absolute beta comparability across different datasets/cell definitions.
c_long$relative_effect <- NA_real_

for (pp in PROFILE_ORDER) {
  idx <- which(as.character(c_long$profile) == pp)
  vv <- c_long$beta[idx]
  den <- max(abs(vv), na.rm = TRUE)

  if (is.finite(den) && den > 0) {
    c_long$relative_effect[idx] <- vv / den
  } else {
    c_long$relative_effect[idx] <- 0
  }
}

c_long$sig <- sig_code(c_long$FDR)
c_long$x <- match(as.character(c_long$profile), PROFILE_ORDER)
c_long$y <- match(c_long$module, rev(MODULE_ORDER))

module_axis <- unname(MODULE_DISPLAY[rev(MODULE_ORDER)])

pC <- ggplot(c_long, aes(x = x, y = y, fill = relative_effect)) +
  geom_tile(width = 0.98, height = 0.96, color = "white", size = 0.55) +
  geom_text(
    aes(label = sig),
    fontface = "bold", size = 3.3, color = "black"
  ) +
  geom_vline(
    xintercept = c(1.5, 4.5),
    linetype = 2, size = 0.55, color = "#707070"
  ) +
  annotate(
    "segment", x = 0.55, xend = 1.45, y = 7.58, yend = 7.58,
    color = COL_BLUE, size = 1.15
  ) +
  annotate(
    "text", x = 1.00, y = 7.88,
    label = "Surgical injury", fontface = "bold",
    size = 3.25, color = COL_TEXT
  ) +
  annotate(
    "segment", x = 1.55, xend = 4.45, y = 7.58, yend = 7.58,
    color = COL_GREEN, size = 1.15
  ) +
  annotate(
    "text", x = 3.00, y = 7.88,
    label = "Tet2KO / context", fontface = "bold",
    size = 3.25, color = COL_TEXT
  ) +
  annotate(
    "segment", x = 4.55, xend = 6.45, y = 7.58, yend = 7.58,
    color = COL_ORANGE, size = 1.15
  ) +
  annotate(
    "text", x = 5.50, y = 7.88,
    label = "Dnmt3aKO / context", fontface = "bold",
    size = 3.25, color = COL_TEXT
  ) +
  scale_x_continuous(
    breaks = seq_along(PROFILE_ORDER),
    labels = PROFILE_ORDER,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    breaks = seq_along(module_axis),
    labels = module_axis,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_gradient2(
    low = COL_HEAT_BLUE,
    mid = COL_HEAT_ZERO,
    high = COL_RED,
    midpoint = 0,
    limits = c(-1, 1),
    name = "Within-contrast\nrelative effect",
    guide = guide_colorbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(2.8, "inches"),
      barheight = grid::unit(0.13, "inches")
    )
  ) +
  coord_cartesian(
    xlim = c(0.5, 6.5),
    ylim = c(0.5, 8.12),
    clip = "off"
  ) +
  labs(
    tag = "C",
    title = "Integrated boundary testing of frozen myeloid programmes",
    caption = "FDR (within contrast):   . <0.10     * <0.05     ** <0.01     *** <0.001"
  ) +
  heat_theme(9.1) +
  theme(
    axis.text.x = element_text(
      size = 8.0, color = COL_TEXT, angle = 0,
      hjust = 0.5, vjust = 1
    ),
    axis.text.y = element_text(
      size = 8.6, color = COL_TEXT, hjust = 1
    ),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = -2, b = 0),
    plot.caption = element_text(
      size = 7.8, hjust = 0.60, color = "#333333"
    )
  )

write_source(
  c_long,
  "Figure7C_integrated_boundary_heatmap_source.csv"
)

# ============================================================
# 9. MAIN FIGURE 7D
# Context-dependent Tet2KO effect profiles
# ============================================================

d_main_broad <- make_profile(
  main_sens$module,
  main_sens$broad_effect_beta,
  main_sens$broad_BH_FDR_7modules,
  "Broad exploratory",
  "MAIN"
)

d_main_hc <- make_profile(
  main_sens$module,
  main_sens$HC_effect_beta,
  main_sens$HC_BH_FDR_7modules,
  "High-confidence",
  "MAIN"
)

d_val_hc <- make_profile(
  val_hc_tet2$module,
  val_hc_tet2$effect_beta,
  val_hc_tet2$BH_FDR_7modules,
  "High-confidence",
  "VALIDATION"
)

d_long <- rbind(d_main_broad, d_main_hc, d_val_hc)
d_long$context <- d_long$group
d_long$analysis <- d_long$profile
d_long$sig05 <- is.finite(d_long$FDR) & d_long$FDR < 0.05

d_long$module_y <- match(d_long$module, rev(MODULE_ORDER))
d_long$y_plot <- d_long$module_y

d_long$y_plot[
  d_long$context == "MAIN" &
    d_long$analysis == "Broad exploratory"
] <- d_long$module_y[
  d_long$context == "MAIN" &
    d_long$analysis == "Broad exploratory"
] - 0.13

d_long$y_plot[
  d_long$context == "MAIN" &
    d_long$analysis == "High-confidence"
] <- d_long$module_y[
  d_long$context == "MAIN" &
    d_long$analysis == "High-confidence"
]

d_long$y_plot[
  d_long$context == "VALIDATION"
] <- d_long$module_y[
  d_long$context == "VALIDATION"
] + 0.13

d_connect <- merge(
  d_main_broad[, c("module", "beta")],
  d_main_hc[, c("module", "beta")],
  by = "module",
  suffixes = c("_broad", "_hc")
)
d_connect$y <- match(d_connect$module, rev(MODULE_ORDER))

d_non <- d_long[!d_long$sig05, , drop = FALSE]
d_sig <- d_long[d_long$sig05, , drop = FALSE]

pD <- ggplot() +
  geom_hline(
    yintercept = seq_along(module_axis),
    color = COL_GRID, size = 0.42
  ) +
  geom_vline(
    xintercept = 0, linetype = 2,
    color = "#8A8F94", size = 0.48
  ) +
  geom_segment(
    data = d_connect,
    aes(x = beta_broad, xend = beta_hc, y = y, yend = y),
    inherit.aes = FALSE,
    color = "#B4BBC1", size = 0.80
  ) +
  geom_point(
    data = d_non,
    aes(
      x = beta, y = y_plot,
      color = context, shape = analysis
    ),
    size = 3.1, stroke = 1.0, fill = "white"
  ) +
  geom_point(
    data = d_sig,
    aes(
      x = beta, y = y_plot,
      color = context, fill = context, shape = analysis
    ),
    size = 3.1, stroke = 1.0
  ) +
  scale_color_manual(
    values = c(MAIN = COL_GREEN, VALIDATION = COL_ORANGE),
    name = "Context"
  ) +
  scale_fill_manual(
    values = c(MAIN = COL_GREEN, VALIDATION = COL_ORANGE),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(
      "Broad exploratory" = 21,
      "High-confidence" = 24
    ),
    name = "Analysis"
  ) +
  scale_y_continuous(
    breaks = seq_along(module_axis),
    labels = module_axis,
    expand = expansion(add = c(0.35, 0.35))
  ) +
  labs(
    x = "Tet2KO vs WT module effect (beta)",
    y = NULL,
    tag = "D",
    title = "Context-dependent Tet2KO programme effects",
    subtitle = "Broad-to-high-confidence robustness in MAIN; alternate-context boundary in VALIDATION",
    caption = "Filled symbols: within-contrast BH FDR < 0.05"
  ) +
  panel_theme(9.2, grid_y = FALSE) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 8.4, face = "bold"),
    legend.text = element_text(size = 8.0),
    axis.text.y = element_text(size = 8.6),
    axis.text.x = element_text(size = 8.2),
    plot.caption = element_text(
      hjust = 0, size = 7.6, color = "#333333"
    ),
    plot.margin = margin(7, 12, 6, 12)
  )

write_source(
  d_long,
  "Figure7D_context_dependent_Tet2_effect_profiles.csv"
)

# ============================================================
# 10. Save main panels
# ============================================================

save_plot(pA, "Figure7A_cross_dataset_framework", 6.2, 3.2)
save_plot(pB, "Figure7B_context_dependent_synthesis", 6.2, 3.2)
save_plot(pC, "Figure7C_integrated_boundary_heatmap", 12.0, 3.4)
save_plot(pD, "Figure7D_context_dependent_Tet2_profiles", 12.0, 3.5)

# ============================================================
# 11. Assemble main Figure 7 — Results1–6 style
# ============================================================

compose_main <- function(path, type = c("pdf", "png", "tiff")) {
  type <- match.arg(type)

  width <- 12.0
  height <- 9.0

  open_device(path, type, width, height, 600)
  grid::grid.newpage()

  lay <- grid::grid.layout(
    nrow = 3,
    ncol = 2,
    widths = grid::unit(c(1, 1), "null"),
    heights = grid::unit(c(0.95, 1.12, 1.16), "null")
  )

  vp <- grid::viewport(layout = lay)
  grid::pushViewport(vp)

  print(
    pA,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)
  )
  print(
    pB,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2)
  )
  print(
    pC,
    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1:2)
  )
  print(
    pD,
    vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1:2)
  )

  grid::popViewport()
  grDevices::dev.off()
}

compose_main(
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL.pdf"),
  "pdf"
)
compose_main(
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL_600dpi.png"),
  "png"
)
compose_main(
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL_600dpi.tiff"),
  "tiff"
)

# ============================================================
# 12. SUPPLEMENTARY FIGURE S7A
# GSE298597 UMAP localization
# ============================================================

hc_clusters <- as.character(
  cluster_hc$cluster[as.logical(cluster_hc$HC_infiltrating_pass)]
)

umap$cluster <- as.character(umap$cluster)
umap$plot_class <- "Other cells"

is_broad <- umap$exploratory_class == "Infiltrating_myeloid_like"
is_hc <- is_broad & umap$cluster %in% hc_clusters

umap$plot_class[is_broad & !is_hc] <- "Broad-only infiltrating"
umap$plot_class[is_hc] <- "High-confidence infiltrating"

umap$plot_class <- factor(
  umap$plot_class,
  levels = c(
    "Other cells",
    "Broad-only infiltrating",
    "High-confidence infiltrating"
  )
)

umap$stratum_display <- unname(STRATUM_DISPLAY[umap$stratum])
umap$stratum_display <- factor(
  umap$stratum_display,
  levels = unname(STRATUM_DISPLAY[
    c("MAIN_CD11a_LPS", "VALIDATION_CD45_noLPS")
  ])
)

set.seed(20260907)
MAX_UMAP_PER_STRATUM_CLASS <- 6000L

split_key <- interaction(
  umap$stratum, umap$plot_class,
  drop = TRUE, lex.order = TRUE
)

umap_parts <- split(umap, split_key)

umap_plot <- do.call(
  rbind,
  lapply(umap_parts, function(z) {
    if (nrow(z) > MAX_UMAP_PER_STRATUM_CLASS) {
      z[sample.int(nrow(z), MAX_UMAP_PER_STRATUM_CLASS), , drop = FALSE]
    } else {
      z
    }
  })
)

umap_plot <- umap_plot[
  order(as.integer(umap_plot$plot_class)),
  ,
  drop = FALSE
]

pS7A <- ggplot(
  umap_plot,
  aes(
    x = UMAP1, y = UMAP2,
    color = plot_class,
    alpha = plot_class,
    size = plot_class
  )
) +
  geom_point(stroke = 0) +
  facet_wrap(~stratum_display, nrow = 1) +
  coord_equal() +
  scale_color_manual(
    values = c(
      "Other cells" = "#D7DBDE",
      "Broad-only infiltrating" = COL_ORANGE,
      "High-confidence infiltrating" = COL_GREEN
    ),
    name = NULL
  ) +
  scale_alpha_manual(
    values = c(
      "Other cells" = 0.10,
      "Broad-only infiltrating" = 0.62,
      "High-confidence infiltrating" = 0.85
    ),
    guide = "none"
  ) +
  scale_size_manual(
    values = c(
      "Other cells" = 0.10,
      "Broad-only infiltrating" = 0.26,
      "High-confidence infiltrating" = 0.31
    ),
    guide = "none"
  ) +
  guides(
    color = guide_legend(
      nrow = 1, byrow = TRUE,
      override.aes = list(alpha = 1, size = 2.2)
    )
  ) +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    tag = "A",
    title = "GSE298597 infiltrating-myeloid localization",
    subtitle = "Broad exploratory and conservative high-confidence sensitivity sets"
  ) +
  panel_theme(8.8, grid_y = FALSE) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "#A8ADB2", fill = NA, size = 0.45
    ),
    strip.text = element_text(
      face = "bold", size = 8.0, color = COL_TEXT
    ),
    legend.position = "bottom",
    legend.text = element_text(size = 7.2),
    plot.margin = margin(7, 7, 6, 10)
  )

write_source(
  umap_plot[, c(
    "cell", "UMAP1", "UMAP2", "GSM", "stratum",
    "genotype", "cluster", "exploratory_class", "plot_class"
  )],
  "FigureS7A_UMAP_visualization_sample.csv"
)

# ============================================================
# 13. SUPPLEMENTARY FIGURE S7B
# GSE174412 bulk forest
# ============================================================

s7b <- b174
s7b$effect_beta <- safe_num(s7b$effect_beta)
s7b$SE <- safe_num(s7b$SE)
s7b$FDR <- safe_num(s7b$BH_FDR_7modules)
s7b$ci_low <- s7b$effect_beta - 1.96 * s7b$SE
s7b$ci_high <- s7b$effect_beta + 1.96 * s7b$SE
s7b$module_y <- match(s7b$module, rev(MODULE_ORDER))

pS7B <- ggplot(s7b) +
  geom_hline(
    yintercept = seq_along(module_axis),
    color = COL_GRID, size = 0.38
  ) +
  geom_vline(
    xintercept = 0, linetype = 2,
    color = "#8C9298", size = 0.45
  ) +
  geom_segment(
    aes(
      x = ci_low, xend = ci_high,
      y = module_y, yend = module_y
    ),
    color = "#555B61", size = 0.75
  ) +
  geom_point(
    aes(x = effect_beta, y = module_y),
    shape = 21, size = 2.9, stroke = 0.9,
    fill = "white", color = COL_BLUE_DARK
  ) +
  scale_y_continuous(
    breaks = seq_along(module_axis),
    labels = module_axis,
    expand = expansion(add = c(0.35, 0.35))
  ) +
  labs(
    x = "Module effect (PND - Control)",
    y = NULL,
    tag = "B",
    title = "Surgical-injury bulk effect estimates",
    subtitle = "GSE174412 prefrontal cortex; beta and stored-model 95% CI",
    caption = paste0(n174_sig, "/7 modules BH FDR < 0.05")
  ) +
  panel_theme(8.8, grid_y = FALSE) +
  theme(
    axis.text.y = element_text(size = 7.8),
    plot.caption = element_text(
      hjust = 0, size = 7.4, color = "#4A4F54"
    )
  )

write_source(
  s7b[, c(
    "dataset", "contrast", "module", "effect_beta", "SE",
    "ci_low", "ci_high", "P", "BH_FDR_7modules"
  )],
  "FigureS7B_GSE174412_forest_source.csv"
)

# ============================================================
# 14. SUPPLEMENTARY FIGURE S7C
# Cluster marker-score audit
# ============================================================

marker_cols <- c(
  "myeloid_score",
  "microglia_score",
  "infiltrating_score",
  "lymphoid_score"
)

missing_marker_cols <- setdiff(marker_cols, colnames(cluster_hc))
if (length(missing_marker_cols) > 0L) {
  stop(
    "Cluster audit missing marker-score columns: ",
    paste(missing_marker_cols, collapse = ", ")
  )
}

cluster_hc$cluster_num <- suppressWarnings(as.numeric(cluster_hc$cluster))
cluster_hc$cluster_label <- ifelse(
  as.logical(cluster_hc$HC_infiltrating_pass),
  paste0(cluster_hc$cluster, " *"),
  as.character(cluster_hc$cluster)
)

cluster_hc <- cluster_hc[
  order(cluster_hc$cluster_num, na.last = TRUE),
  ,
  drop = FALSE
]

cluster_levels <- rev(cluster_hc$cluster_label)

MARKER_DISPLAY <- c(
  myeloid_score = "Myeloid",
  microglia_score = "Microglia",
  infiltrating_score = "Infiltrating",
  lymphoid_score = "Lymphoid"
)

s7c_long <- do.call(
  rbind,
  lapply(marker_cols, function(mc) {
    data.frame(
      cluster = cluster_hc$cluster,
      cluster_label = cluster_hc$cluster_label,
      marker_class = mc,
      marker_display = unname(MARKER_DISPLAY[mc]),
      score = safe_num(cluster_hc[[mc]]),
      HC_infiltrating_pass = as.logical(cluster_hc$HC_infiltrating_pass),
      stringsAsFactors = FALSE
    )
  })
)

s7c_long$cluster_label <- factor(
  s7c_long$cluster_label,
  levels = cluster_levels
)
s7c_long$marker_display <- factor(
  s7c_long$marker_display,
  levels = unname(MARKER_DISPLAY[marker_cols])
)

pS7C <- ggplot(
  s7c_long,
  aes(x = marker_display, y = cluster_label, fill = score)
) +
  geom_tile(color = "white", size = 0.48) +
  scale_fill_gradient(
    low = "#F5F8FB",
    high = COL_NAVY,
    name = "Marker score"
  ) +
  labs(
    x = NULL,
    y = "Cluster",
    tag = "C",
    title = "Cluster marker-score audit",
    subtitle = "* retained in the high-confidence infiltrating sensitivity set"
  ) +
  panel_theme(8.6, grid_y = FALSE) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      angle = 22, hjust = 1, size = 7.3
    ),
    axis.text.y = element_text(size = 6.3),
    legend.position = "right"
  )

write_source(
  s7c_long,
  "FigureS7C_cluster_marker_score_audit.csv"
)

# ============================================================
# 15. SUPPLEMENTARY FIGURE S7D
# Broad cell composition
# ============================================================

class_cols <- c(
  "Infiltrating_myeloid_like",
  "Microglia_like",
  "Myeloid_intermediate",
  "Other_immune"
)

missing_class_cols <- setdiff(class_cols, colnames(sample_comp))
if (length(missing_class_cols) > 0L) {
  stop(
    "Sample composition file missing columns: ",
    paste(missing_class_cols, collapse = ", ")
  )
}

CLASS_DISPLAY <- c(
  Infiltrating_myeloid_like = "Infiltrating myeloid-like",
  Microglia_like = "Microglia-like",
  Myeloid_intermediate = "Myeloid intermediate",
  Other_immune = "Other immune"
)

CLASS_COLORS <- c(
  "Infiltrating myeloid-like" = COL_ORANGE,
  "Microglia-like" = "#56B4E9",
  "Myeloid intermediate" = COL_GREEN,
  "Other immune" = "#B8BDC2"
)

s7d_long <- do.call(
  rbind,
  lapply(class_cols, function(cc) {
    data.frame(
      GSM = sample_comp$GSM,
      stratum = sample_comp$stratum,
      genotype = sample_comp$genotype,
      class = cc,
      class_display = unname(CLASS_DISPLAY[cc]),
      n_cells = safe_num(sample_comp[[cc]]),
      total_QC_cells = safe_num(sample_comp$total_QC_cells),
      stringsAsFactors = FALSE
    )
  })
)

s7d_long$class_display <- factor(
  s7d_long$class_display,
  levels = unname(CLASS_DISPLAY[class_cols])
)

s7d_long$stratum_display <- unname(
  STRATUM_DISPLAY[s7d_long$stratum]
)
s7d_long$stratum_display <- factor(
  s7d_long$stratum_display,
  levels = unname(STRATUM_DISPLAY[
    c("MAIN_CD11a_LPS", "VALIDATION_CD45_noLPS")
  ])
)

s7d_long$GSM <- factor(
  s7d_long$GSM,
  levels = unique(sample_comp$GSM)
)

pS7D <- ggplot(
  s7d_long,
  aes(x = GSM, y = n_cells, fill = class_display)
) +
  geom_col(position = "fill", width = 0.80) +
  facet_grid(
    . ~ stratum_display,
    scales = "free_x", space = "free_x"
  ) +
  scale_fill_manual(
    values = CLASS_COLORS,
    name = "Exploratory class"
  ) +
  scale_y_continuous(
    breaks = c(0, 0.25, 0.50, 0.75, 1.0),
    labels = c("0", "25", "50", "75", "100"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Biological sample",
    y = "Cell composition (%)",
    tag = "D",
    title = "Broad exploratory cell-class composition"
  ) +
  panel_theme(8.5, grid_y = TRUE) +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1, size = 6.5
    ),
    strip.text = element_text(face = "bold", size = 7.4),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 6.4),
    legend.title = element_text(size = 6.6, face = "bold"),
    legend.key.width = grid::unit(0.13, "inches")
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

write_source(
  s7d_long,
  "FigureS7D_sample_cell_composition.csv"
)

# ============================================================
# 16. SUPPLEMENTARY FIGURE S7E
# HC retention by sample
# ============================================================

if (!"HC_fraction_of_broad_infiltrating" %in% colnames(sample_hc)) {
  stop(
    "High-confidence sample composition file lacks ",
    "HC_fraction_of_broad_infiltrating."
  )
}

s7e <- sample_hc
s7e$HC_fraction_of_broad_infiltrating <- safe_num(
  s7e$HC_fraction_of_broad_infiltrating
)
s7e$stratum_display <- unname(STRATUM_DISPLAY[s7e$stratum])
s7e$stratum_display <- factor(
  s7e$stratum_display,
  levels = unname(STRATUM_DISPLAY[
    c("MAIN_CD11a_LPS", "VALIDATION_CD45_noLPS")
  ])
)
s7e$GSM <- factor(s7e$GSM, levels = unique(sample_hc$GSM))
s7e$genotype <- factor(
  s7e$genotype,
  levels = c("WT", "Tet2KO", "Dnmt3aKO")
)

pS7E <- ggplot(
  s7e,
  aes(
    x = GSM,
    y = HC_fraction_of_broad_infiltrating,
    fill = genotype
  )
) +
  geom_col(width = 0.72) +
  facet_grid(
    . ~ stratum_display,
    scales = "free_x", space = "free_x"
  ) +
  scale_fill_manual(
    values = c(
      WT = COL_WT,
      Tet2KO = COL_TET2,
      Dnmt3aKO = COL_DNMT3A
    ),
    name = "Genotype"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.50, 0.75, 1.0),
    labels = c("0", "25", "50", "75", "100"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Biological sample",
    y = "High-confidence / broad infiltrating (%)",
    tag = "E",
    title = "Sensitivity-set retention by sample"
  ) +
  panel_theme(8.5, grid_y = TRUE) +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1, size = 6.5
    ),
    strip.text = element_text(face = "bold", size = 7.4),
    legend.position = "bottom"
  )

write_source(
  s7e,
  "FigureS7E_HC_retention_by_sample.csv"
)

# ============================================================
# 17. SUPPLEMENTARY FIGURE S7F
# Mouse-level MAIN WT vs Tet2KO module scores
# ============================================================

score_modules <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP"
)

missing_score_cols <- setdiff(score_modules, colnames(hc_scores))
if (length(missing_score_cols) > 0L) {
  stop(
    "HC score table missing modules: ",
    paste(missing_score_cols, collapse = ", ")
  )
}

s7f0 <- hc_scores[
  hc_scores$stratum == "MAIN_CD11a_LPS" &
    hc_scores$genotype %in% c("WT", "Tet2KO"),
  ,
  drop = FALSE
]

s7f_long <- do.call(
  rbind,
  lapply(score_modules, function(m) {
    data.frame(
      GSM = s7f0$GSM,
      genotype = s7f0$genotype,
      module = m,
      module_display = unname(MODULE_DISPLAY[m]),
      score = safe_num(s7f0[[m]]),
      stringsAsFactors = FALSE
    )
  })
)

s7f_long$genotype <- factor(
  s7f_long$genotype,
  levels = c("WT", "Tet2KO")
)
s7f_long$module_display <- factor(
  s7f_long$module_display,
  levels = unname(MODULE_DISPLAY[score_modules])
)

pS7F <- ggplot(
  s7f_long,
  aes(x = genotype, y = score, color = genotype)
) +
  geom_hline(
    yintercept = 0, linetype = 3,
    color = "#B9BEC3", size = 0.40
  ) +
  geom_point(
    position = position_jitter(width = 0.06, height = 0),
    size = 2.8, alpha = 0.95
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 95, size = 8,
    color = "black"
  ) +
  facet_wrap(
    ~module_display,
    ncol = 2,
    scales = "free_y"
  ) +
  scale_color_manual(
    values = c(
      WT = COL_WT,
      Tet2KO = COL_TET2
    )
  ) +
  labs(
    x = NULL,
    y = "High-confidence pseudobulk module score",
    tag = "F",
    title = "Mouse-level MAIN WT vs Tet2KO module scores",
    subtitle = "n=2/genotype; points are biological mice and bars denote means"
  ) +
  panel_theme(8.5, grid_y = TRUE) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "bold", size = 7.5),
    strip.text = element_text(face = "bold", size = 7.4)
  )

write_source(
  s7f_long,
  "FigureS7F_MAIN_Tet2_mouse_level_scores.csv"
)

# ============================================================
# 18. Save supplementary panels
# ============================================================

save_plot(pS7A, "FigureS7A_UMAP_localization", 6.2, 4.4, SUPP_DIR)
save_plot(pS7B, "FigureS7B_GSE174412_forest", 6.2, 4.4, SUPP_DIR)
save_plot(pS7C, "FigureS7C_cluster_marker_audit", 6.2, 5.1, SUPP_DIR)
save_plot(pS7D, "FigureS7D_cell_composition", 6.2, 4.6, SUPP_DIR)
save_plot(pS7E, "FigureS7E_HC_retention", 6.2, 4.2, SUPP_DIR)
save_plot(pS7F, "FigureS7F_mouse_scores", 6.2, 4.8, SUPP_DIR)

# ============================================================
# 19. Assemble Supplementary Figure S7
# ============================================================

compose_supp <- function(path, type = c("pdf", "png", "tiff")) {
  type <- match.arg(type)

  width <- 12.0
  height <- 12.0

  open_device(path, type, width, height, 600)
  grid::grid.newpage()

  lay <- grid::grid.layout(
    nrow = 3,
    ncol = 2,
    widths = grid::unit(c(1, 1), "null"),
    heights = grid::unit(c(1.05, 1.18, 1.05), "null")
  )

  vp <- grid::viewport(layout = lay)
  grid::pushViewport(vp)

  print(
    pS7A,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)
  )
  print(
    pS7B,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2)
  )
  print(
    pS7C,
    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1)
  )
  print(
    pS7D,
    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2)
  )
  print(
    pS7E,
    vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1)
  )
  print(
    pS7F,
    vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 2)
  )

  grid::popViewport()
  grDevices::dev.off()
}

compose_supp(
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL.pdf"
  ),
  "pdf"
)

compose_supp(
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL_600dpi.png"
  ),
  "png"
)

compose_supp(
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL_600dpi.tiff"
  ),
  "tiff"
)

# ============================================================
# 20. Source-data manifest
# ============================================================

manifest <- data.frame(
  figure_panel = c(
    "Figure7A", "Figure7B", "Figure7C", "Figure7D",
    "FigureS7A", "FigureS7B", "FigureS7C",
    "FigureS7D", "FigureS7E", "FigureS7F"
  ),
  source_output = c(
    "CROSS_DATASET/06_PRIMARY_bulk_analysis_summary.csv + 07_RESULT7_key_summary_metrics.csv + GSE298597/09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv",
    "CROSS_DATASET/06_PRIMARY_bulk_analysis_summary.csv + 07_RESULT7_key_summary_metrics.csv + GSE298597/09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv",
    "CROSS_DATASET/01_PRIMARY_bulk_frozen_module_effects_LONG.csv + GSE298597/10_POSTHOC_broad_vs_high_confidence_sensitivity_comparison.csv + GSE298597/09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv",
    "GSE298597/10_POSTHOC_broad_vs_high_confidence_sensitivity_comparison.csv + GSE298597/09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv",
    "GSE298597/10_EXPLORATORY_UMAP_coordinates.csv + 04B_POSTHOC_high_confidence_infiltrating_cluster_audit.csv",
    "CROSS_DATASET/01_PRIMARY_bulk_frozen_module_effects_LONG.csv",
    "GSE298597/04B_POSTHOC_high_confidence_infiltrating_cluster_audit.csv",
    "GSE298597/05_EXPLORATORY_sample_cell_composition.csv",
    "GSE298597/05B_POSTHOC_high_confidence_infiltrating_sample_composition.csv",
    "GSE298597/08B_POSTHOC_high_confidence_frozen_module_pseudobulk_scores.csv"
  ),
  inferential_status = c(
    "descriptive framework",
    "descriptive synthesis",
    "visualization of frozen effects; within-profile scaling only",
    "frozen broad + post-hoc HC effects",
    "visualization only; deterministic UMAP downsampling",
    "frozen primary bulk model",
    "post-hoc annotation sensitivity audit",
    "descriptive",
    "descriptive sensitivity retention",
    "descriptive mouse-level visualization"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  manifest,
  file.path(OUTDIR, "Figure7_SOURCE_DATA_manifest.csv"),
  row.names = FALSE
)

# ============================================================
# 21. Draft legends
# ============================================================

main_tet2_dam_q <- safe_num(
  main_hc_tet2$BH_FDR_7modules[
    main_hc_tet2$module == "DAM_canonical"
  ]
)

main_tet2_eff_q <- safe_num(
  main_hc_tet2$BH_FDR_7modules[
    main_hc_tet2$module == "DAM_effector"
  ]
)

legend_main <- c(
  "Figure 7. Boundary testing reveals context-dependent disruption of the frozen disease-associated myeloid programme.",
  "(A) Cross-dataset analytical framework. The seven prespecified frozen modules were projected into independent surgical-injury bulk datasets, the frozen GSE213157 second-hit comparator, and exploratory GSE298597 single-cell data. Biological samples or mice, rather than individual cells, were used as inferential units.",
  "(B) Synthesis of the Result7 boundary-testing outcome. Surgical-injury bulk data did not provide formal seven-module replication, whereas Tet2KO within the MAIN CD11a-enriched/LPS stratum showed coordinated attenuation of DAM-like programmes. The corresponding Tet2KO pattern was not reproduced in the VALIDATION CD45-enriched/no-LPS stratum, and Dnmt3aKO did not show a matched seven-module pattern.",
  "(C) Integrated heatmap of frozen-module effects. Colors denote within-contrast relative effects obtained by dividing each stored effect beta by the maximum absolute beta within that profile; this visualization-only scaling avoids implying absolute effect-size comparability across datasets or cell definitions. Symbols denote within-contrast BH FDR (. <0.10, * <0.05, ** <0.01, *** <0.001).",
  paste0(
    "(D) Tet2KO effect profiles in GSE298597. Circles denote the broad exploratory analysis and triangles the conservative high-confidence sensitivity analysis; green indicates MAIN and orange VALIDATION. Filled symbols indicate BH FDR <0.05. DAM canonical and DAM effector remained significant in the MAIN high-confidence sensitivity analysis (FDR ",
    ifelse(length(main_tet2_dam_q) > 0, sprintf("%.3f", main_tet2_dam_q[1]), "NA"),
    " and ",
    ifelse(length(main_tet2_eff_q) > 0, sprintf("%.3f", main_tet2_eff_q[1]), "NA"),
    ", respectively)."
  ),
  "MAIN and VALIDATION are not directly compared because enrichment strategy and LPS exposure are confounded by design. All GSE298597 genotype contrasts remain exploratory (n=2/genotype/stratum)."
)

writeLines(
  legend_main,
  file.path(OUTDIR, "Figure7_legend_STYLEMATCH_draft.txt"),
  useBytes = TRUE
)

legend_supp <- c(
  "Supplementary Figure S7. Annotation, bulk-boundary, and sensitivity diagnostics supporting Result7.",
  "(A) GSE298597 UMAP showing other cells, broad-only infiltrating-myeloid-like cells, and the conservative high-confidence infiltrating-myeloid sensitivity set. UMAP points are deterministically downsampled for visualization only.",
  "(B) GSE174412 module effect estimates (PND minus Control) with 95% confidence intervals based on stored model standard errors.",
  "(C) Cluster-level marker-score audit; an asterisk denotes clusters retained in the high-confidence infiltrating-myeloid sensitivity set.",
  "(D) Broad exploratory cell-class composition across the 12 biological samples.",
  "(E) Fraction of broad infiltrating-myeloid-like cells retained by the high-confidence definition in each biological sample.",
  "(F) Mouse-level high-confidence pseudobulk module scores for MAIN WT and Tet2KO samples. Each point represents one biological mouse; horizontal bars denote group means."
)

writeLines(
  legend_supp,
  file.path(SUPP_DIR, "FigureS7_legend_STYLEMATCH_draft.txt"),
  useBytes = TRUE
)

# ============================================================
# 22. Freeze / style notes
# ============================================================

freeze_notes <- c(
  "SCI3 Result7 Figure Generation v1.3 — Results1–6 style match",
  "===========================================================",
  "",
  "FIGURE-ONLY SCRIPT.",
  "No inferential statistic is recomputed.",
  "",
  "MAIN FIGURE REORGANIZATION",
  "The main figure now follows the established Results1–6 visual grammar:",
  "A/B = analytical framework + synthesis;",
  "C = integrated blue-white-red programme heatmap;",
  "D = full-width effect-profile plot with color/shape encoding.",
  "",
  "UMAP and annotation/sensitivity diagnostics were moved to Supplementary Figure S7.",
  "",
  "IMPORTANT VISUALIZATION TRANSFORMATION",
  "Figure7C uses within-profile relative effects (beta / max absolute beta within that profile).",
  "This is visualization only and does not alter P values, FDR values, ranking, or direction.",
  "It is used specifically to avoid implying absolute beta comparability across datasets and cell definitions.",
  "",
  "FROZEN BIOLOGICAL INTERPRETATION",
  "Result7 is boundary testing, not universal external replication.",
  "GSE174412: no formal seven-module replication after BH correction.",
  "GSE298597 MAIN Tet2KO: robust DAM canonical / DAM effector attenuation.",
  "TREM2-TYROBP-SYK and Cathepsin/LMP remain directionally concordant but less robust in HC sensitivity.",
  "VALIDATION does not reproduce the MAIN Tet2KO pattern.",
  "MAIN vs VALIDATION cannot be attributed specifically to LPS because enrichment and LPS are confounded.",
  "Dnmt3aKO remains an exploratory comparator, not a second mechanistic story."
)

writeLines(
  freeze_notes,
  file.path(OUTDIR, "RESULT7_STYLEMATCH_FREEZE_NOTES.txt"),
  useBytes = TRUE
)

# ============================================================
# 23. Provenance
# ============================================================

prov <- data.frame(
  item = c(
    "figure_script",
    "analysis_input_dir",
    "figure_output_dir",
    "analysis_version",
    "visual_style_reference",
    "umap_visualization_seed",
    "umap_max_per_stratum_class",
    "generated_at"
  ),
  value = c(
    "SCI3_Result7_FigureGeneration_v1.3_RESULT1to6_STYLEMATCH_FINAL.R",
    ANALYSIS_DIR,
    OUTDIR,
    "SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY",
    "Results1-6: navy panel letters; framework/synthesis boxes; grouped heatmap; full-width effect profile",
    "20260907",
    as.character(MAX_UMAP_PER_STRATUM_CLASS),
    as.character(Sys.time())
  ),
  stringsAsFactors = FALSE
)

write.csv(
  prov,
  file.path(OUTDIR, "FIGURE_GENERATION_PROVENANCE.csv"),
  row.names = FALSE
)

# ============================================================
# 24. Console summary
# ============================================================

cat("\n")
cat("============================================================\n")
cat("SCI3 RESULT7 FIGURE GENERATION v1.3 STYLEMATCH COMPLETE\n")
cat("============================================================\n")
cat("Frozen analysis source:\n  ", ANALYSIS_DIR, "\n", sep = "")
cat("\nMain Figure 7:\n")
cat(
  "  ",
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL.pdf"),
  "\n", sep = ""
)
cat(
  "  ",
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL_600dpi.png"),
  "\n", sep = ""
)
cat(
  "  ",
  file.path(OUTDIR, "Figure7_RESULT1to6_STYLEMATCH_FINAL_600dpi.tiff"),
  "\n", sep = ""
)
cat("\nSupplementary Figure S7:\n")
cat(
  "  ",
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL.pdf"
  ),
  "\n", sep = ""
)
cat(
  "  ",
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL_600dpi.png"
  ),
  "\n", sep = ""
)
cat(
  "  ",
  file.path(
    SUPP_DIR,
    "FigureS7_RESULT1to6_STYLEMATCH_FINAL_600dpi.tiff"
  ),
  "\n", sep = ""
)
cat("\nAlso generated:\n")
cat("  individual panels (PDF/PNG/TIFF)\n")
cat("  panel-specific source-data CSVs\n")
cat("  Figure7_SOURCE_DATA_manifest.csv\n")
cat("  Figure7_legend_STYLEMATCH_draft.txt\n")
cat("  Supplementary/FigureS7_legend_STYLEMATCH_draft.txt\n")
cat("  RESULT7_STYLEMATCH_FREEZE_NOTES.txt\n")
cat("============================================================\n")

