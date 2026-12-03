############################################################
# SCI3_Result4_Figure_HighImpact_v1.0.R
#
# RESULT 4 — HIGH-IMPACT MAIN + SUPPLEMENTARY FIGURES
#
# Biological frame frozen after Result4 v1.1.0:
#
#   1) TREM2/TYROBP-associated signaling contributes to basal
#      microglial state maintenance.
#
#   2) TYROBP acts as a broader adaptor hub shaping
#      stimulus-dependent transcriptional routing.
#
#   3) The Result4 primary Trem2KO x A11OC interaction remains
#      the prespecified primary inference and is retained as a
#      clean null result.
#
#   4) A11OC differs from LPS / OC-only at the programme-routing
#      level, especially after Tyrobp deletion.
#
#   5) Lgals3 is formally linked to receptor context, most strongly
#      to TYROBP-associated basal state maintenance, without evidence
#      for a significant Lgals3 receptor x stimulus interaction.
#
# IMPORTANT STATISTICAL BOUNDARIES
#   - Do NOT claim direct Gal3-TREM2 or Gal3-TYROBP binding.
#   - Do NOT claim TyrobpKO is significantly stronger than Trem2KO
#     across all seven frozen modules; direct between-KO module
#     contrasts do not survive BH correction.
#   - It IS supported that TyrobpKO produces broader transcriptome-
#     wide stimulus heterogeneity than Trem2KO.
#
# INPUT
#   E:/AD3/Result 4/SCI3_Result4_GSE316055_v1.1.0_output/
#
# OUTPUT
#   E:/AD3/Result 4/SCI3_Result4_Figure_HighImpact_v1.0_output/
#
# STYLE
#   Base R only
#   restrained blue / red / neutral palette
#   vector PDF + 600-dpi LZW TIFF + 300-dpi PNG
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

############################################################
# 0. PATHS
############################################################

BASE <- gal3_path("E:/AD3/Result 4")

IN_DIR <- file.path(
  BASE,
  "SCI3_Result4_GSE316055_v1.1.0_output"
)

OUT_DIR <- file.path(
  BASE,
  "SCI3_Result4_Figure_HighImpact_v1.0_output"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FILES <- c(
  PCA =
    "11_PCA_coordinates.csv",

  GATE =
    "12_receptor_gate_normalized_expression.csv",

  INTERACTIONS =
    "17_receptor_by_stimulus_frozen_module_interactions.csv",

  DIRECT =
    "20_DIRECT_KO_vs_WT_frozen_module_effects.csv",

  TARGET_EXCLUDED =
    "26_TARGET_EXCLUDED_receptor_by_stimulus_interactions.csv",

  GENE_BETWEEN_KO =
    "29_GENELEVEL_TyrobpKO_vs_Trem2KO_interaction_summary.csv",

  MODULE_BETWEEN_KO =
    "30_MODULELEVEL_TyrobpKO_vs_Trem2KO_formal_routing_contrast.csv",

  LGALS3 =
    "31_FORMAL_Lgals3_genotype_stimulus_interaction_analysis.csv",

  GENE_HET =
    "35_GENELEVEL_stimulus_heterogeneity_summary.csv",

  MODULE_HET =
    "36_FORMAL_2df_module_stimulus_heterogeneity.csv",

  PAIRWISE_HET =
    "37_SECONDARY_pairwise_module_stimulus_heterogeneity.csv"
)

read_required <- function(tag) {

  f <- file.path(
    IN_DIR,
    FILES[[tag]]
  )

  if (!file.exists(f)) {

    stop(
      paste0(
        "Required figure input missing:\n",
        f
      )
    )
  }

  read.csv(
    f,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

input_audit <- data.frame(
  tag = names(FILES),
  file = unname(FILES),
  full_path = file.path(
    IN_DIR,
    unname(FILES)
  ),
  exists = file.exists(
    file.path(
      IN_DIR,
      unname(FILES)
    )
  ),
  stringsAsFactors = FALSE
)

write.csv(
  input_audit,
  file.path(
    OUT_DIR,
    "00_Result4_Figure_Input_Audit.csv"
  ),
  row.names = FALSE
)

if (!all(input_audit$exists)) {

  print(
    input_audit[
      !input_audit$exists,
      ,
      drop = FALSE
    ]
  )

  stop(
    "One or more required Result4 figure inputs are missing."
  )
}

PCA_DF <- read_required("PCA")
GATE_DF <- read_required("GATE")
INT_DF <- read_required("INTERACTIONS")
DIRECT_DF <- read_required("DIRECT")
TE_DF <- read_required("TARGET_EXCLUDED")
GENE_KO_DF <- read_required("GENE_BETWEEN_KO")
MODULE_KO_DF <- read_required("MODULE_BETWEEN_KO")
LGALS3_DF <- read_required("LGALS3")
GENE_HET_DF <- read_required("GENE_HET")
MODULE_HET_DF <- read_required("MODULE_HET")
PAIR_HET_DF <- read_required("PAIRWISE_HET")

############################################################
# 1. FROZEN DISPLAY ORDER / LABELS
############################################################

MODULE_ORDER <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

MODULE_LABEL <- c(
  DAM_canonical =
    "DAM canonical",

  DAM_effector =
    "DAM effector",

  TREM2_TYROBP_SYK =
    "TREM2-TYROBP-SYK",

  Cathepsin_LMP =
    "Cathepsin-LMP",

  NLRP3_inflammasome =
    "NLRP3 inflammasome",

  Homeostatic_Microglia =
    "Homeostatic microglia",

  TLR4_MyD88_NFkB =
    "TLR4-MyD88-NFkB"
)

STIM_ORDER <- c(
  "Control",
  "A11OC",
  "LPS",
  "OC"
)

STIM_LABEL <- c(
  Control =
    "Control",

  A11OC =
    "A11/OC mix",

  LPS =
    "LPS",

  OC =
    "OC-only"
)

KO_ORDER <- c(
  "Trem2KO",
  "TyrobpKO"
)

KO_LABEL <- c(
  Trem2KO =
    "Trem2-/-",

  TyrobpKO =
    "Tyrobp-/-"
)

############################################################
# 2. STYLE
############################################################

COL_BLUE <- "#355F7A"
COL_BLUE_LIGHT <- "#AFC2CE"

COL_RED <- "#A34F4F"
COL_RED_LIGHT <- "#D9B2B2"

COL_DARK <- "#262626"
COL_MID <- "#676767"
COL_LIGHT <- "#E8E8E8"
COL_VLIGHT <- "#F6F6F6"
COL_GRID <- "#D7D7D7"
COL_WHITE <- "#FFFFFF"

KO_COL <- c(
  Trem2KO = COL_BLUE,
  TyrobpKO = COL_RED
)

GENO_COL <- c(
  WT = "#8A8A8A",
  Trem2KO = COL_BLUE,
  TyrobpKO = COL_RED
)

STIM_PCH <- c(
  Control = 21,
  A11OC = 22,
  LPS = 24,
  OC = 23
)

HEAT_LIM <- 2.0

HEAT_FUN <- colorRampPalette(
  c(
    "#315F7D",
    "#B8CCD8",
    "#F7F7F7",
    "#E5B8B3",
    "#A54545"
  )
)

HEAT_COLS <- HEAT_FUN(201)

value_to_col <- function(
  x,
  lim = HEAT_LIM
) {

  if (
    is.na(x) ||
      !is.finite(x)
  ) {

    return(
      COL_VLIGHT
    )
  }

  xx <- max(
    -lim,
    min(
      lim,
      x
    )
  )

  idx <- round(
    (
      xx +
        lim
    ) /
      (
        2 *
          lim
      ) *
      (
        length(
          HEAT_COLS
        ) -
          1
      )
  ) +
    1

  HEAT_COLS[
    idx
  ]
}

fmt_q <- function(q) {

  if (
    is.na(q) ||
      !is.finite(q)
  ) {

    return(
      "NA"
    )
  }

  if (
    q <
      0.001
  ) {

    return(
      formatC(
        q,
        format = "e",
        digits = 1
      )
    )
  }

  sprintf(
    "%.3f",
    q
  )
}

fmt_beta <- function(x) {

  if (
    is.na(x) ||
      !is.finite(x)
  ) {

    return(
      "NA"
    )
  }

  sprintf(
    "%+.2f",
    x
  )
}

panel_letter <- function(
  letter
) {

  mtext(
    letter,
    side = 3,
    line = 0.55,
    adj = -0.04,
    cex = 1.42,
    font = 2,
    col = COL_DARK
  )
}

panel_title <- function(
  title,
  subtitle = NULL
) {

  mtext(
    title,
    side = 3,
    line = 0.55,
    adj = 0,
    cex = 0.92,
    font = 2,
    col = COL_DARK
  )

  if (
    !is.null(
      subtitle
    )
  ) {

    mtext(
      subtitle,
      side = 3,
      line = -0.45,
      adj = 0,
      cex = 0.62,
      col = COL_MID
    )
  }
}

draw_heat_legend <- function(
  xleft,
  xright,
  ybottom,
  ytop,
  lim = HEAT_LIM,
  cex = 0.52
) {

  n <- 100

  xs <- seq(
    xleft,
    xright,
    length.out = n +
      1
  )

  vals <- seq(
    -lim,
    lim,
    length.out = n
  )

  for (
    i in seq_len(
      n
    )
  ) {

    rect(
      xs[i],
      ybottom,
      xs[i + 1],
      ytop,
      col = value_to_col(
        vals[i],
        lim = lim
      ),
      border = NA,
      xpd = NA
    )
  }

  text(
    xleft,
    ybottom -
      0.06,
    labels = paste0(
      "-",
      lim
    ),
    adj = c(
      0,
      1
    ),
    cex = cex,
    col = COL_MID,
    xpd = NA
  )

  text(
    (
      xleft +
        xright
    ) /
      2,
    ybottom -
      0.06,
    labels = "0",
    cex = cex,
    col = COL_MID,
    xpd = NA
  )

  text(
    xright,
    ybottom -
      0.06,
    labels = paste0(
      "+",
      lim
    ),
    adj = c(
      1,
      1
    ),
    cex = cex,
    col = COL_MID,
    xpd = NA
  )

  text(
    (
      xleft +
        xright
    ) /
      2,
    ytop +
      0.07,
    labels = "effect beta",
    cex = cex,
    col = COL_MID,
    xpd = NA
  )
}

############################################################
# 3. DATA PREPARATION
############################################################

# Main B — direct KO-vs-WT effects in Control.
B_DF <- DIRECT_DF[
  DIRECT_DF$stimulus ==
    "Control",
  ,
  drop = FALSE
]

# Main C — receptor x stimulus interactions.
C_DF <- INT_DF[
  INT_DF$stimulus %in%
    c(
      "A11OC",
      "LPS",
      "OC"
    ),
  ,
  drop = FALSE
]

# Main D — direct Lgals3 effects.
D_DF <- LGALS3_DF[
  LGALS3_DF$analysis_class ==
    "DIRECT_KO_VS_WT",
  ,
  drop = FALSE
]

D_DF$receptor_KO <- ifelse(
  grepl(
    "^Trem2KO",
    D_DF$contrast
  ),
  "Trem2KO",
  "TyrobpKO"
)

D_DF$stimulus <- sub(
  ".*_under_",
  "",
  D_DF$contrast
)

D_DF$CI_low <- D_DF$log2FoldChange -
  1.96 *
    D_DF$lfcSE

D_DF$CI_high <- D_DF$log2FoldChange +
  1.96 *
    D_DF$lfcSE

# Supplement B — knockout gate.
GATE_TARGET <- GATE_DF[
  (
    GATE_DF$gene ==
      "Trem2" &
      GATE_DF$Genotype %in%
        c(
          "WT",
          "Trem2KO"
        )
  ) |
    (
      GATE_DF$gene ==
        "Tyrobp" &
        GATE_DF$Genotype %in%
          c(
            "WT",
            "TyrobpKO"
          )
    ),
  ,
  drop = FALSE
]

############################################################
# 4. MAIN PANEL A — DESIGN
############################################################

draw_main_A <- function() {

  par(
    mar = c(
      0.4,
      0.5,
      2.0,
      0.5
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0,
      1
    ),
    ylim = c(
      0,
      1
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("A")

  text(
    0.03,
    0.93,
    "GSE316055 primary microglia",
    adj = c(
      0,
      0.5
    ),
    cex = 1.02,
    font = 2,
    col = COL_DARK
  )

  text(
    0.03,
    0.865,
    "71 usable processed profiles; one empty WT OC replicate excluded without imputation",
    adj = c(
      0,
      0.5
    ),
    cex = 0.63,
    col = COL_MID
  )

  # Genotypes
  geno_x <- c(
    0.09,
    0.28,
    0.47
  )

  geno_lab <- c(
    "WT",
    "Trem2-/-",
    "Tyrobp-/-"
  )

  geno_fill <- c(
    "#EFEFEF",
    "#EAF1F5",
    "#F6ECEC"
  )

  for (
    i in 1:3
  ) {

    rect(
      geno_x[i] -
        0.075,
      0.65,
      geno_x[i] +
        0.075,
      0.76,
      col = geno_fill[i],
      border = if (
        i ==
          1
      ) {
        "#B0B0B0"
      } else if (
        i ==
          2
      ) {
        COL_BLUE
      } else {
        COL_RED
      },
      lwd = 1.3
    )

    text(
      geno_x[i],
      0.705,
      geno_lab[i],
      cex = 0.76,
      font = 2,
      col = COL_DARK
    )
  }

  text(
    0.28,
    0.605,
    "genotype",
    cex = 0.58,
    col = COL_MID
  )

  # Arrow
  arrows(
    0.55,
    0.705,
    0.64,
    0.705,
    length = 0.07,
    lwd = 1.2,
    col = COL_MID
  )

  # Stimuli
  stim_y <- c(
    0.79,
    0.69,
    0.59,
    0.49
  )

  stim_lab <- c(
    "Control",
    "A11/OC mix",
    "LPS",
    "OC-only"
  )

  stim_sub <- c(
    "baseline state",
    "prespecified primary context",
    "acute inflammatory context",
    "amyloid conformational context"
  )

  for (
    i in 1:4
  ) {

    rect(
      0.67,
      stim_y[i] -
        0.04,
      0.96,
      stim_y[i] +
        0.04,
      col = if (
        i ==
          2
      ) {
        "#F0F3F5"
      } else {
        COL_VLIGHT
      },
      border = if (
        i ==
          2
      ) {
        "#7E929F"
      } else {
        "#C8C8C8"
      },
      lwd = if (
        i ==
          2
      ) {
        1.3
      } else {
        1.0
      }
    )

    text(
      0.69,
      stim_y[i] +
        0.011,
      stim_lab[i],
      adj = c(
        0,
        0.5
      ),
      cex = 0.68,
      font = 2,
      col = COL_DARK
    )

    text(
      0.69,
      stim_y[i] -
        0.019,
      stim_sub[i],
      adj = c(
        0,
        0.5
      ),
      cex = 0.47,
      col = COL_MID
    )
  }

  # Analysis workflow
  y0 <- 0.29

  rect(
    0.04,
    y0 -
      0.07,
    0.31,
    y0 +
      0.07,
    col = "#FAFAFA",
    border = "#BEBEBE"
  )

  text(
    0.175,
    y0 +
      0.025,
    "7 frozen programmes",
    cex = 0.69,
    font = 2
  )

  text(
    0.175,
    y0 -
      0.020,
    "same programme family as Results 2-3",
    cex = 0.49,
    col = COL_MID
  )

  arrows(
    0.32,
    y0,
    0.405,
    y0,
    length = 0.07,
    col = COL_MID,
    lwd = 1.1
  )

  rect(
    0.42,
    y0 -
      0.07,
    0.67,
    y0 +
      0.07,
    col = "#FAFAFA",
    border = "#BEBEBE"
  )

  text(
    0.545,
    y0 +
      0.025,
    "receptor x stimulus",
    cex = 0.69,
    font = 2
  )

  text(
    0.545,
    y0 -
      0.020,
    "interaction + direct effects",
    cex = 0.49,
    col = COL_MID
  )

  arrows(
    0.68,
    y0,
    0.755,
    y0,
    length = 0.07,
    col = COL_MID,
    lwd = 1.1
  )

  rect(
    0.77,
    y0 -
      0.07,
    0.96,
    y0 +
      0.07,
    col = "#FAFAFA",
    border = "#BEBEBE"
  )

  text(
    0.865,
    y0 +
      0.025,
    "2-df heterogeneity",
    cex = 0.66,
    font = 2
  )

  text(
    0.865,
    y0 -
      0.020,
    "A11/OC vs LPS vs OC",
    cex = 0.49,
    col = COL_MID
  )

  text(
    0.04,
    0.10,
    "Primary inference retained: Trem2-/- x A11/OC mix",
    adj = c(
      0,
      0.5
    ),
    cex = 0.61,
    font = 2,
    col = COL_BLUE
  )

  text(
    0.04,
    0.045,
    "Mechanistic follow-up: basal licensing, TYROBP-dominant routing, Lgals3 bridge",
    adj = c(
      0,
      0.5
    ),
    cex = 0.57,
    col = COL_MID
  )
}

############################################################
# 5. MAIN PANEL B — BASAL STATE LICENSING
############################################################

draw_main_B <- function() {

  par(
    mar = c(
      3.9,
      8.8,
      2.0,
      0.8
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.45,
      2.55
    ),
    ylim = c(
      -0.55,
      7.55
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("B")

  panel_title(
    "Basal state licensing",
    "Direct KO-vs-WT effects under Control"
  )

  ypos <- setNames(
    rev(
      seq_along(
        MODULE_ORDER
      )
    ),
    MODULE_ORDER
  )

  xpos <- c(
    Trem2KO = 1,
    TyrobpKO = 2
  )

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    text(
      0.40,
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.66,
      col = COL_DARK,
      xpd = NA
    )

    for (
      ko in KO_ORDER
    ) {

      rr <- B_DF[
        B_DF$module ==
          m &
          B_DF$receptor_KO ==
            ko,
        ,
        drop = FALSE
      ]

      if (
        nrow(
          rr
        ) !=
          1
      ) {

        next
      }

      x <- xpos[[ko]]
      v <- rr$direct_beta

      rect(
        x -
          0.43,
        y -
          0.43,
        x +
          0.43,
        y +
          0.43,
        col = value_to_col(v),
        border = COL_WHITE,
        lwd = 1.2
      )

      text(
        x,
        y,
        fmt_beta(v),
        cex = 0.62,
        font = 2,
        col = if (
          abs(v) >
            1.05
        ) {
          COL_WHITE
        } else {
          COL_DARK
        }
      )

      if (
        is.finite(
          rr$BH_FDR_7modules
        ) &&
          rr$BH_FDR_7modules <
            0.05
      ) {

        points(
          x +
            0.31,
          y +
            0.30,
          pch = 16,
          cex = 0.48,
          col = COL_DARK
        )
      }
    }
  }

  text(
    1,
    7.46,
    "Trem2-/-",
    cex = 0.72,
    font = 2
  )

  text(
    2,
    7.46,
    "Tyrobp-/-",
    cex = 0.72,
    font = 2
  )

  draw_heat_legend(
    0.72,
    2.28,
    -0.28,
    -0.12,
    lim = HEAT_LIM
  )

  text(
    2.48,
    -0.40,
    "dot: BH q<0.05",
    adj = c(
      1,
      0.5
    ),
    cex = 0.50,
    col = COL_MID,
    xpd = NA
  )
}

############################################################
# 6. MAIN PANEL C — STIMULUS-DEPENDENT ROUTING
############################################################

draw_main_C <- function() {

  par(
    mar = c(
      5.2,
      8.8,
      2.2,
      1.2
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.35,
      9.65
    ),
    ylim = c(
      -0.62,
      7.72
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("C")

  panel_title(
    "Stimulus-dependent receptor routing",
    "Interaction beta = change in stimulus response after KO"
  )

  ypos <- setNames(
    rev(
      seq_along(
        MODULE_ORDER
      )
    ),
    MODULE_ORDER
  )

  col_key <- data.frame(
    receptor_KO = c(
      rep(
        "Trem2KO",
        3
      ),
      rep(
        "TyrobpKO",
        3
      )
    ),
    stimulus = rep(
      c(
        "A11OC",
        "LPS",
        "OC"
      ),
      2
    ),
    x = 1:6,
    stringsAsFactors = FALSE
  )

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    text(
      0.27,
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.64,
      col = COL_DARK,
      xpd = NA
    )

    for (
      j in seq_len(
        nrow(
          col_key
        )
      )
    ) {

      ko <- col_key$receptor_KO[j]
      stim <- col_key$stimulus[j]
      x <- col_key$x[j]

      rr <- C_DF[
        C_DF$module ==
          m &
          C_DF$receptor_KO ==
            ko &
          C_DF$stimulus ==
            stim,
        ,
        drop = FALSE
      ]

      if (
        nrow(
          rr
        ) !=
          1
      ) {

        next
      }

      v <- rr$interaction_beta

      rect(
        x -
          0.43,
        y -
          0.43,
        x +
          0.43,
        y +
          0.43,
        col = value_to_col(v),
        border = COL_WHITE,
        lwd = 1.15
      )

      if (
        is.finite(
          rr$BH_FDR_7modules
        ) &&
          rr$BH_FDR_7modules <
            0.05
      ) {

        points(
          x,
          y,
          pch = 16,
          cex = 0.62,
          col = COL_DARK
        )
      }
    }
  }

  # Group headers
  text(
    2,
    7.54,
    "Trem2-/-",
    cex = 0.68,
    font = 2,
    col = COL_BLUE
  )

  text(
    5,
    7.54,
    "Tyrobp-/-",
    cex = 0.68,
    font = 2,
    col = COL_RED
  )

  segments(
    3.48,
    0.52,
    3.48,
    7.42,
    col = "#CFCFCF",
    lwd = 1.1
  )

  segments(
    6.60,
    0.52,
    6.60,
    7.42,
    col = "#BFBFBF",
    lwd = 1.1
  )

  xlabels <- c(
    "A11/OC",
    "LPS",
    "OC",
    "A11/OC",
    "LPS",
    "OC"
  )

  for (
    i in 1:6
  ) {

    text(
      i,
      0.20,
      xlabels[i],
      srt = 45,
      adj = c(
        1,
        0.5
      ),
      cex = 0.56,
      col = COL_MID,
      xpd = NA
    )
  }

  # Formal 2-df heterogeneity q on the right.
  text(
    7.75,
    7.52,
    "Trem2",
    cex = 0.56,
    font = 2,
    col = COL_BLUE
  )

  text(
    8.85,
    7.52,
    "Tyrobp",
    cex = 0.56,
    font = 2,
    col = COL_RED
  )

  text(
    8.30,
    7.20,
    "2-df heterogeneity q",
    cex = 0.48,
    col = COL_MID
  )

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    for (
      z in 1:2
    ) {

      ko <- KO_ORDER[z]
      x <- if (
        z ==
          1
      ) {
        7.75
      } else {
        8.85
      }

      rr <- MODULE_HET_DF[
        MODULE_HET_DF$module ==
          m &
          MODULE_HET_DF$receptor_KO ==
            ko,
        ,
        drop = FALSE
      ]

      if (
        nrow(
          rr
        ) ==
          1
      ) {

        qv <- rr$BH_FDR_7modules_within_receptor

        text(
          x,
          y,
          fmt_q(qv),
          cex = 0.52,
          font = if (
            is.finite(qv) &&
              qv <
                0.05
          ) {
            2
          } else {
            1
          },
          col = if (
            is.finite(qv) &&
              qv <
                0.05
          ) {
            if (
              ko ==
                "Trem2KO"
            ) {
              COL_BLUE
            } else {
              COL_RED
            }
          } else {
            COL_MID
          }
        )
      }
    }
  }

  draw_heat_legend(
    1.15,
    5.85,
    -0.36,
    -0.20,
    lim = HEAT_LIM,
    cex = 0.48
  )

  text(
    8.95,
    -0.30,
    "dot: interaction BH q<0.05",
    adj = c(
      1,
      0.5
    ),
    cex = 0.47,
    col = COL_MID,
    xpd = NA
  )
}

############################################################
# 7. MAIN PANEL D — LGALS3 BRIDGE
############################################################

draw_main_D <- function() {

  par(
    mar = c(
      4.6,
      6.8,
      2.0,
      1.0
    ),
    family = "sans"
  )

  stim_top <- c(
    "Control",
    "A11OC",
    "LPS",
    "OC"
  )

  ybase <- setNames(
    rev(
      seq_along(
        stim_top
      )
    ),
    stim_top
  )

  yoff <- c(
    Trem2KO = 0.12,
    TyrobpKO = -0.12
  )

  xr <- range(
    c(
      D_DF$CI_low,
      D_DF$CI_high,
      0
    ),
    finite = TRUE
  )

  pad <- 0.18

  plot(
    NA,
    xlim = c(
      min(
        xr
      ) -
        pad,
      max(
        xr
      ) +
        pad
    ),
    ylim = c(
      0.45,
      4.55
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("D")

  panel_title(
    "Lgals3 bridge to receptor context",
    "Direct KO-vs-WT effect on Lgals3 expression"
  )

  abline(
    v = 0,
    lty = 2,
    col = "#B5B5B5",
    lwd = 1.0
  )

  for (
    stim in stim_top
  ) {

    y <- ybase[[stim]]

    text(
      min(
        xr
      ) -
        pad *
          0.55,
      y,
      STIM_LABEL[[stim]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.68,
      col = COL_DARK,
      xpd = NA
    )

    for (
      ko in KO_ORDER
    ) {

      rr <- D_DF[
        D_DF$stimulus ==
          stim &
          D_DF$receptor_KO ==
            ko,
        ,
        drop = FALSE
      ]

      if (
        nrow(
          rr
        ) !=
          1
      ) {

        next
      }

      yy <- y +
        yoff[[ko]]

      col_use <- KO_COL[[ko]]

      segments(
        rr$CI_low,
        yy,
        rr$CI_high,
        yy,
        col = col_use,
        lwd = 1.6
      )

      targeted_sig <- (
        is.finite(
          rr$BH_FDR_across_17_Lgals3_tests
        ) &&
          rr$BH_FDR_across_17_Lgals3_tests <
            0.05
      )

      genome_sig <- (
        is.finite(
          rr$genomewide_BH_FDR
        ) &&
          rr$genomewide_BH_FDR <
            0.05
      )

      points(
        rr$log2FoldChange,
        yy,
        pch = 21,
        bg = if (
          targeted_sig
        ) {
          col_use
        } else {
          COL_WHITE
        },
        col = col_use,
        cex = 1.0,
        lwd = 1.2
      )

      if (
        genome_sig
      ) {

        text(
          rr$CI_high +
            0.05,
          yy,
          "*",
          cex = 0.88,
          font = 2,
          col = col_use,
          adj = c(
            0,
            0.45
          )
        )
      }
    }
  }

  axis(
    1,
    cex.axis = 0.66,
    col = COL_DARK,
    col.axis = COL_MID,
    tck = -0.02
  )

  mtext(
    "Lgals3 log2 fold change",
    side = 1,
    line = 2.25,
    cex = 0.67,
    col = COL_DARK
  )

  legend(
    "bottomleft",
    inset = c(
      0,
      -0.02
    ),
    legend = c(
      "Trem2-/-",
      "Tyrobp-/-"
    ),
    pch = 21,
    pt.bg = c(
      COL_BLUE,
      COL_RED
    ),
    col = c(
      COL_BLUE,
      COL_RED
    ),
    bty = "n",
    cex = 0.61,
    pt.cex = 0.9,
    horiz = TRUE
  )

  text(
    max(
      xr
    ) +
      pad *
        0.85,
    0.58,
    "filled: targeted BH q<0.05\n*: genome-wide BH q<0.05",
    adj = c(
      1,
      0
    ),
    cex = 0.48,
    col = COL_MID,
    xpd = NA
  )

  int_lg <- LGALS3_DF[
    LGALS3_DF$analysis_class ==
      "RECEPTOR_X_STIMULUS_INTERACTION",
    ,
    drop = FALSE
  ]

  all_int_ns <- all(
    int_lg$BH_FDR_across_17_Lgals3_tests >=
      0.05,
    na.rm = TRUE
  )

  if (
    all_int_ns
  ) {

    text(
      max(
        xr
      ) +
        pad *
          0.85,
      4.39,
      "Lgals3 receptor x stimulus interactions: ns",
      adj = c(
        1,
        0.5
      ),
      cex = 0.51,
      col = COL_MID,
      xpd = NA
    )
  }
}

############################################################
# 8. MAIN FIGURE
############################################################

make_main_figure <- function() {

  par(
    family = "sans",
    oma = c(
      0.3,
      0.3,
      1.0,
      0.3
    )
  )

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
      1.08,
      0.92
    ),
    heights = c(
      0.90,
      1.10
    )
  )

  draw_main_A()
  draw_main_B()
  draw_main_C()
  draw_main_D()

  mtext(
    "TREM2-TYROBP signaling licenses basal microglial state and shapes stimulus-dependent receptor routing",
    outer = TRUE,
    side = 3,
    line = -0.15,
    cex = 1.05,
    font = 2,
    col = COL_DARK
  )
}

############################################################
# 9. SUPPLEMENTARY PANEL A — PCA
############################################################

draw_supp_A <- function() {

  par(
    mar = c(
      4.3,
      4.5,
      2.0,
      0.8
    ),
    family = "sans"
  )

  xr <- range(
    PCA_DF$PC1,
    finite = TRUE
  )

  yr <- range(
    PCA_DF$PC2,
    finite = TRUE
  )

  plot(
    PCA_DF$PC1,
    PCA_DF$PC2,
    type = "n",
    xlab = "",
    ylab = "",
    axes = FALSE,
    bty = "n",
    xlim = xr,
    ylim = yr
  )

  panel_letter("A")

  panel_title(
    "Transcriptome-level QC",
    "PCA of 71 usable primary-microglia profiles"
  )

  abline(
    h = 0,
    v = 0,
    col = "#EEEEEE",
    lwd = 0.8
  )

  for (
    i in seq_len(
      nrow(
        PCA_DF
      )
    )
  ) {

    points(
      PCA_DF$PC1[i],
      PCA_DF$PC2[i],
      pch = STIM_PCH[[
        PCA_DF$Stimulus[i]
      ]],
      bg = GENO_COL[[
        PCA_DF$Genotype[i]
      ]],
      col = "#444444",
      cex = 0.82,
      lwd = 0.6
    )
  }

  axis(
    1,
    cex.axis = 0.60,
    col.axis = COL_MID,
    col = COL_DARK,
    tck = -0.02
  )

  axis(
    2,
    cex.axis = 0.60,
    col.axis = COL_MID,
    col = COL_DARK,
    las = 1,
    tck = -0.02
  )

  mtext(
    "PC1",
    side = 1,
    line = 2.4,
    cex = 0.66
  )

  mtext(
    "PC2",
    side = 2,
    line = 2.8,
    cex = 0.66
  )

  legend(
    "topright",
    legend = c(
      "WT",
      "Trem2-/-",
      "Tyrobp-/-"
    ),
    pch = 21,
    pt.bg = GENO_COL[
      c(
        "WT",
        "Trem2KO",
        "TyrobpKO"
      )
    ],
    col = "#444444",
    bty = "n",
    cex = 0.55,
    pt.cex = 0.75
  )

  legend(
    "bottomright",
    legend = c(
      "Control",
      "A11/OC",
      "LPS",
      "OC"
    ),
    pch = STIM_PCH[
      c(
        "Control",
        "A11OC",
        "LPS",
        "OC"
      )
    ],
    pt.bg = COL_WHITE,
    col = "#444444",
    bty = "n",
    cex = 0.52,
    pt.cex = 0.72
  )
}

############################################################
# 10. SUPPLEMENTARY PANEL B — KO VALIDATION
############################################################

mean_se <- function(x) {

  x <- x[
    is.finite(x)
  ]

  c(
    mean = mean(x),
    se = sd(x) /
      sqrt(
        length(x)
      )
  )
}

draw_supp_B <- function() {

  par(
    mar = c(
      5.0,
      4.8,
      2.0,
      0.8
    ),
    family = "sans"
  )

  yvals <- GATE_TARGET$log2_normalized_count

  yr <- range(
    yvals,
    finite = TRUE
  )

  plot(
    NA,
    xlim = c(
      0.4,
      9.6
    ),
    ylim = c(
      yr[1] -
        0.7,
      yr[2] +
        0.7
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("B")

  panel_title(
    "Knockout validation",
    "Target transcript depletion across all stimulus contexts"
  )

  blocks <- list(
    Trem2 = list(
      x = 1:4,
      wt = "WT",
      ko = "Trem2KO",
      col = COL_BLUE
    ),
    Tyrobp = list(
      x = 6:9,
      wt = "WT",
      ko = "TyrobpKO",
      col = COL_RED
    )
  )

  for (
    gene in names(
      blocks
    )
  ) {

    b <- blocks[[gene]]

    for (
      i in seq_along(
        STIM_ORDER
      )
    ) {

      stim <- STIM_ORDER[i]
      x0 <- b$x[i]

      wt_vals <- GATE_TARGET$log2_normalized_count[
        GATE_TARGET$gene ==
          gene &
          GATE_TARGET$Genotype ==
            b$wt &
          GATE_TARGET$Stimulus ==
            stim
      ]

      ko_vals <- GATE_TARGET$log2_normalized_count[
        GATE_TARGET$gene ==
          gene &
          GATE_TARGET$Genotype ==
            b$ko &
          GATE_TARGET$Stimulus ==
            stim
      ]

      wt_s <- mean_se(
        wt_vals
      )

      ko_s <- mean_se(
        ko_vals
      )

      x_wt <- x0 -
        0.13

      x_ko <- x0 +
        0.13

      points(
        rep(
          x_wt,
          length(
            wt_vals
          )
        ),
        wt_vals,
        pch = 16,
        cex = 0.32,
        col = adjustcolor(
          "#777777",
          alpha.f = 0.45
        )
      )

      points(
        rep(
          x_ko,
          length(
            ko_vals
          )
        ),
        ko_vals,
        pch = 16,
        cex = 0.32,
        col = adjustcolor(
          b$col,
          alpha.f = 0.45
        )
      )

      segments(
        x_wt,
        wt_s["mean"] -
          wt_s["se"],
        x_wt,
        wt_s["mean"] +
          wt_s["se"],
        col = "#666666",
        lwd = 1.2
      )

      segments(
        x_ko,
        ko_s["mean"] -
          ko_s["se"],
        x_ko,
        ko_s["mean"] +
          ko_s["se"],
        col = b$col,
        lwd = 1.2
      )

      points(
        x_wt,
        wt_s["mean"],
        pch = 21,
        bg = COL_WHITE,
        col = "#555555",
        cex = 0.85
      )

      points(
        x_ko,
        ko_s["mean"],
        pch = 21,
        bg = b$col,
        col = b$col,
        cex = 0.85
      )

      text(
        x0,
        yr[1] -
          0.35,
        c(
          "Ctrl",
          "A11",
          "LPS",
          "OC"
        )[i],
        cex = 0.50,
        col = COL_MID,
        xpd = NA
      )
    }

    text(
      mean(
        b$x
      ),
      yr[2] +
        0.42,
      gene,
      font = 2,
      cex = 0.68,
      col = b$col
    )
  }

  segments(
    5.0,
    yr[1] -
      0.20,
    5.0,
    yr[2] +
      0.35,
    col = "#D9D9D9",
    lwd = 1.0
  )

  axis(
    2,
    las = 1,
    cex.axis = 0.58,
    col.axis = COL_MID,
    tck = -0.02
  )

  mtext(
    "log2(normalized count + 1)",
    side = 2,
    line = 3.0,
    cex = 0.62
  )

  legend(
    "bottomleft",
    legend = c(
      "WT",
      "corresponding KO"
    ),
    pch = 21,
    pt.bg = c(
      COL_WHITE,
      COL_BLUE
    ),
    col = c(
      "#555555",
      COL_BLUE
    ),
    bty = "n",
    cex = 0.52,
    pt.cex = 0.72
  )
}

############################################################
# 11. SUPPLEMENTARY PANEL C — FULL DIRECT EFFECT MAP
############################################################

draw_supp_C <- function() {

  par(
    mar = c(
      6.0,
      8.5,
      2.0,
      0.8
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.45,
      8.55
    ),
    ylim = c(
      -0.55,
      7.55
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("C")

  panel_title(
    "Direct KO-vs-WT programme effects",
    "All four contexts; dot = BH q<0.05 within seven frozen modules"
  )

  ypos <- setNames(
    rev(
      seq_along(
        MODULE_ORDER
      )
    ),
    MODULE_ORDER
  )

  key <- expand.grid(
    stimulus = STIM_ORDER,
    receptor_KO = KO_ORDER,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  key <- key[
    order(
      match(
        key$receptor_KO,
        KO_ORDER
      ),
      match(
        key$stimulus,
        STIM_ORDER
      )
    ),
    ,
    drop = FALSE
  ]

  key$x <- seq_len(
    nrow(
      key
    )
  )

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    text(
      0.33,
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.60,
      xpd = NA
    )

    for (
      j in seq_len(
        nrow(
          key
        )
      )
    ) {

      rr <- DIRECT_DF[
        DIRECT_DF$module ==
          m &
          DIRECT_DF$receptor_KO ==
            key$receptor_KO[j] &
          DIRECT_DF$stimulus ==
            key$stimulus[j],
        ,
        drop = FALSE
      ]

      if (
        nrow(
          rr
        ) !=
          1
      ) {

        next
      }

      x <- key$x[j]
      v <- rr$direct_beta

      rect(
        x -
          0.43,
        y -
          0.43,
        x +
          0.43,
        y +
          0.43,
        col = value_to_col(v),
        border = COL_WHITE
      )

      if (
        is.finite(
          rr$BH_FDR_7modules
        ) &&
          rr$BH_FDR_7modules <
            0.05
      ) {

        points(
          x,
          y,
          pch = 16,
          cex = 0.52
        )
      }
    }
  }

  segments(
    4.5,
    0.52,
    4.5,
    7.42,
    col = "#CFCFCF"
  )

  text(
    2.5,
    7.48,
    "Trem2-/-",
    cex = 0.62,
    font = 2,
    col = COL_BLUE
  )

  text(
    6.5,
    7.48,
    "Tyrobp-/-",
    cex = 0.62,
    font = 2,
    col = COL_RED
  )

  for (
    j in seq_len(
      nrow(
        key
      )
    )
  ) {

    lab <- c(
      Control = "Ctrl",
      A11OC = "A11/OC",
      LPS = "LPS",
      OC = "OC"
    )[
      key$stimulus[j]
    ]

    text(
      key$x[j],
      0.18,
      lab,
      srt = 45,
      adj = c(
        1,
        0.5
      ),
      cex = 0.51,
      col = COL_MID,
      xpd = NA
    )
  }

  draw_heat_legend(
    1.2,
    7.8,
    -0.34,
    -0.19,
    lim = HEAT_LIM,
    cex = 0.46
  )
}

############################################################
# 12. SUPPLEMENTARY PANEL D — TARGET-EXCLUDED SENSITIVITY
############################################################

draw_supp_D <- function() {

  par(
    mar = c(
      4.6,
      7.8,
      2.0,
      0.8
    ),
    family = "sans"
  )

  order_df <- expand.grid(
    receptor_KO = KO_ORDER,
    stimulus = c(
      "A11OC",
      "LPS",
      "OC"
    ),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  order_df <- order_df[
    order(
      match(
        order_df$receptor_KO,
        KO_ORDER
      ),
      match(
        order_df$stimulus,
        c(
          "A11OC",
          "LPS",
          "OC"
        )
      )
    ),
    ,
    drop = FALSE
  ]

  order_df$y <- rev(
    seq_len(
      nrow(
        order_df
      )
    )
  )

  xr <- range(
    c(
      TE_DF$CI_low,
      TE_DF$CI_high,
      0
    ),
    finite = TRUE
  )

  plot(
    NA,
    xlim = xr +
      c(
        -0.08,
        0.08
      ),
    ylim = c(
      0.45,
      6.55
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("D")

  panel_title(
    "Target-excluded sensitivity",
    "Trem2KO score = Tyrobp+Syk; TyrobpKO score = Trem2+Syk"
  )

  abline(
    v = 0,
    lty = 2,
    col = "#B7B7B7"
  )

  for (
    i in seq_len(
      nrow(
        order_df
      )
    )
  ) {

    ko <- order_df$receptor_KO[i]
    stim <- order_df$stimulus[i]
    yy <- order_df$y[i]

    rr <- TE_DF[
      TE_DF$receptor_KO ==
        ko &
        TE_DF$stimulus ==
          stim,
      ,
      drop = FALSE
    ]

    text(
      xr[1] -
        0.03,
      yy,
      paste0(
        KO_LABEL[[ko]],
        " | ",
        STIM_LABEL[[stim]]
      ),
      adj = c(
        1,
        0.5
      ),
      cex = 0.56,
      xpd = NA
    )

    segments(
      rr$CI_low,
      yy,
      rr$CI_high,
      yy,
      col = KO_COL[[ko]],
      lwd = 1.5
    )

    sig <- rr$BH_FDR_6tests <
      0.05

    points(
      rr$interaction_beta,
      yy,
      pch = 21,
      bg = if (
        sig
      ) {
        KO_COL[[ko]]
      } else {
        COL_WHITE
      },
      col = KO_COL[[ko]],
      cex = 0.95
    )
  }

  axis(
    1,
    cex.axis = 0.58,
    col.axis = COL_MID,
    tck = -0.02
  )

  mtext(
    "target-excluded interaction beta",
    side = 1,
    line = 2.35,
    cex = 0.61
  )

  text(
    xr[2],
    0.62,
    "filled: BH q<0.05",
    adj = c(
      1,
      0.5
    ),
    cex = 0.49,
    col = COL_MID
  )
}

############################################################
# 13. SUPPLEMENTARY PANEL E — FORMAL BETWEEN-KO ROUTING
############################################################

draw_supp_E <- function() {

  par(
    mar = c(
      5.0,
      8.5,
      2.0,
      0.8
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.45,
      3.55
    ),
    ylim = c(
      -0.42,
      7.75
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("E")

  panel_title(
    "Formal Tyrobp-vs-Trem2 routing contrast",
    "Signed difference between receptor x stimulus interactions"
  )

  ypos <- setNames(
    rev(
      seq_along(
        MODULE_ORDER
      )
    ),
    MODULE_ORDER
  )

  xpos <- c(
    A11OC = 1,
    LPS = 2,
    OC = 3
  )

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    text(
      0.34,
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.60,
      xpd = NA
    )

    for (
      stim in names(
        xpos
      )
    ) {

      rr <- MODULE_KO_DF[
        MODULE_KO_DF$module ==
          m &
          MODULE_KO_DF$stimulus ==
            stim,
        ,
        drop = FALSE
      ]

      x <- xpos[[stim]]
      v <- rr$signed_difference_beta

      rect(
        x -
          0.43,
        y -
          0.43,
        x +
          0.43,
        y +
          0.43,
        col = value_to_col(v),
        border = COL_WHITE
      )

      if (
        rr$BH_FDR_7modules_within_stimulus <
          0.05
      ) {

        points(
          x,
          y,
          pch = 16,
          cex = 0.55
        )
      }
    }
  }

  gene_counts <- setNames(
    GENE_KO_DF$n_padj_lt_0.05,
    GENE_KO_DF$stimulus
  )

  for (
    stim in names(
      xpos
    )
  ) {

    x <- xpos[[stim]]

    text(
      x,
      7.46,
      STIM_LABEL[[stim]],
      cex = 0.59,
      font = 2
    )

    text(
      x,
      7.16,
      paste0(
        "genes q<.05: ",
        gene_counts[[stim]]
      ),
      cex = 0.45,
      col = COL_MID
    )
  }

  draw_heat_legend(
    0.76,
    3.24,
    -0.23,
    -0.09,
    lim = HEAT_LIM,
    cex = 0.44
  )

  text(
    3.45,
    -0.31,
    "dot: module BH q<0.05",
    adj = c(
      1,
      0.5
    ),
    cex = 0.45,
    col = COL_MID,
    xpd = NA
  )
}

############################################################
# 14. SUPPLEMENTARY PANEL F — PAIRWISE HETEROGENEITY
############################################################

draw_supp_F <- function() {

  par(
    mar = c(
      6.0,
      8.5,
      2.0,
      0.9
    ),
    family = "sans"
  )

  plot(
    NA,
    xlim = c(
      0.45,
      6.55
    ),
    ylim = c(
      -0.52,
      7.85
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  panel_letter("F")

  panel_title(
    "Pairwise stimulus heterogeneity",
    "Secondary follow-up to the formal 2-df omnibus test"
  )

  ypos <- setNames(
    rev(
      seq_along(
        MODULE_ORDER
      )
    ),
    MODULE_ORDER
  )

  pair_order <- c(
    "LPS_minus_A11OC",
    "OC_minus_A11OC",
    "OC_minus_LPS"
  )

  key <- expand.grid(
    receptor_KO = KO_ORDER,
    pairwise_contrast = pair_order,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  key <- key[
    order(
      match(
        key$receptor_KO,
        KO_ORDER
      ),
      match(
        key$pairwise_contrast,
        pair_order
      )
    ),
    ,
    drop = FALSE
  ]

  key$x <- 1:6

  for (
    m in MODULE_ORDER
  ) {

    y <- ypos[[m]]

    text(
      0.34,
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1,
        0.5
      ),
      cex = 0.59,
      xpd = NA
    )

    for (
      j in seq_len(
        nrow(
          key
        )
      )
    ) {

      rr <- PAIR_HET_DF[
        PAIR_HET_DF$module ==
          m &
          PAIR_HET_DF$receptor_KO ==
            key$receptor_KO[j] &
          PAIR_HET_DF$pairwise_contrast ==
            key$pairwise_contrast[j],
        ,
        drop = FALSE
      ]

      x <- key$x[j]
      v <- rr$estimate

      rect(
        x -
          0.43,
        y -
          0.43,
        x +
          0.43,
        y +
          0.43,
        col = value_to_col(v),
        border = COL_WHITE
      )

      if (
        rr$BH_FDR_7modules_within_receptor_pair <
          0.05
      ) {

        points(
          x,
          y,
          pch = 16,
          cex = 0.54
        )
      }
    }
  }

  segments(
    3.5,
    0.52,
    3.5,
    7.42,
    col = "#CFCFCF"
  )

  het_counts <- setNames(
    GENE_HET_DF$n_BH_FDR_lt_0.05,
    GENE_HET_DF$receptor_KO
  )

  text(
    2,
    7.57,
    paste0(
      "Trem2-/-   |   2-df heterogeneous genes: ",
      het_counts[["Trem2KO"]]
    ),
    cex = 0.54,
    font = 2,
    col = COL_BLUE
  )

  text(
    5,
    7.57,
    paste0(
      "Tyrobp-/-   |   2-df heterogeneous genes: ",
      het_counts[["TyrobpKO"]]
    ),
    cex = 0.54,
    font = 2,
    col = COL_RED
  )

  short_lab <- c(
    LPS_minus_A11OC =
      "LPS-A11/OC",

    OC_minus_A11OC =
      "OC-A11/OC",

    OC_minus_LPS =
      "OC-LPS"
  )

  for (
    j in seq_len(
      nrow(
        key
      )
    )
  ) {

    text(
      key$x[j],
      0.17,
      short_lab[[
        key$pairwise_contrast[j]
      ]],
      srt = 45,
      adj = c(
        1,
        0.5
      ),
      cex = 0.46,
      col = COL_MID,
      xpd = NA
    )
  }

  draw_heat_legend(
    1.1,
    5.9,
    -0.33,
    -0.18,
    lim = HEAT_LIM,
    cex = 0.43
  )

  text(
    6.45,
    -0.40,
    "dot: BH q<0.05",
    adj = c(
      1,
      0.5
    ),
    cex = 0.44,
    col = COL_MID,
    xpd = NA
  )
}

############################################################
# 15. SUPPLEMENTARY FIGURE
############################################################

make_supp_figure <- function() {

  par(
    family = "sans",
    oma = c(
      0.3,
      0.3,
      1.0,
      0.3
    )
  )

  layout(
    matrix(
      1:6,
      nrow = 3,
      byrow = TRUE
    ),
    widths = c(
      1,
      1
    ),
    heights = c(
      1,
      1,
      1
    )
  )

  draw_supp_A()
  draw_supp_B()
  draw_supp_C()
  draw_supp_D()
  draw_supp_E()
  draw_supp_F()

  mtext(
    "Result4 supplementary analyses: QC, knockout validation and receptor-routing sensitivity",
    outer = TRUE,
    side = 3,
    line = -0.15,
    cex = 1.00,
    font = 2,
    col = COL_DARK
  )
}

############################################################
# 16. EXPORT HELPERS
############################################################

export_figure <- function(
  draw_fun,
  prefix,
  width,
  height
) {

  pdf_file <- file.path(
    OUT_DIR,
    paste0(
      prefix,
      ".pdf"
    )
  )

  tiff_file <- file.path(
    OUT_DIR,
    paste0(
      prefix,
      ".tiff"
    )
  )

  png_file <- file.path(
    OUT_DIR,
    paste0(
      prefix,
      ".png"
    )
  )

  pdf(
    pdf_file,
    width = width,
    height = height,
    family = "sans",
    useDingbats = FALSE,
    onefile = FALSE
  )

  draw_fun()
  dev.off()

  tiff(
    tiff_file,
    width = width,
    height = height,
    units = "in",
    res = 600,
    compression = "lzw"
  )

  draw_fun()
  dev.off()

  png(
    png_file,
    width = width,
    height = height,
    units = "in",
    res = 300
  )

  draw_fun()
  dev.off()

  invisible(
    c(
      pdf_file,
      tiff_file,
      png_file
    )
  )
}

############################################################
# 17. EXPORT
############################################################

cat(
  "Generating Result4 high-impact main figure...\n"
)

main_files <- export_figure(
  make_main_figure,
  "SCI3_Result4_MainFigure_HighImpact_v1.0",
  width = 13.5,
  height = 10.2
)

cat(
  "Generating Result4 high-impact supplementary figure...\n"
)

supp_files <- export_figure(
  make_supp_figure,
  "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0",
  width = 13.5,
  height = 14.2
)

############################################################
# 18. DRAFT LEGENDS
############################################################

main_legend <- c(
  "Figure 4. TREM2-TYROBP signaling licenses basal microglial state and shapes stimulus-dependent receptor routing.",
  "",
  "(A) Experimental design of GSE316055. Primary microglia from WT, Trem2-deficient and Tyrobp-deficient mice were examined under Control, mixed A11/OC amyloid-beta, LPS and OC-only conditions. Seventy-one processed RNA-seq profiles were usable; one empty WT-OC replicate was excluded without imputation. The prespecified primary inference remained the Trem2KO x A11OC interaction, followed by secondary receptor-context analyses using the seven frozen programmes established in Results 2-3.",
  "",
  "(B) Direct knockout-versus-WT effects under Control conditions across the seven frozen programmes. Cell color denotes the module-score effect; dots indicate BH q<0.05 across the seven-module family. Both receptor perturbations altered the basal microglial programme architecture, with broader reductions after Tyrobp deletion.",
  "",
  "(C) Stimulus-dependent receptor routing. Heatmap colors show receptor x stimulus interaction coefficients for A11/OC, LPS and OC-only stimulation. Dots indicate BH q<0.05 within each prespecified seven-module receptor-stimulus family. Formal two-degree-of-freedom stimulus-heterogeneity q values are shown at right. The primary A11/OC context was largely null, whereas Tyrobp deletion produced broad programme-level heterogeneity across stimulus identities.",
  "",
  "(D) Formal Lgals3 bridge analysis. Points show direct Trem2KO-versus-WT or TyrobpKO-versus-WT log2 fold changes in Lgals3 expression with approximate 95% confidence intervals. Filled symbols indicate BH q<0.05 across the 17 prespecified Lgals3 tests; asterisks indicate genome-wide BH q<0.05. Receptor x stimulus interaction terms for Lgals3 were not significant, supporting a receptor-context association with basal Lgals3 state rather than a stimulus-specific interaction.",
  "",
  "Interpretation is restricted to transcriptional state regulation and does not establish direct Galectin-3 binding to TREM2 or TYROBP."
)

writeLines(
  main_legend,
  file.path(
    OUT_DIR,
    "SCI3_Result4_MainFigure_HighImpact_v1.0_Legend_Draft.txt"
  )
)

supp_legend <- c(
  "Supplementary Figure S2. Quality control and sensitivity analyses supporting Result 4.",
  "",
  "(A) PCA of the 71 usable primary-microglia transcriptomes, with genotype encoded by fill color and stimulus context by point shape.",
  "",
  "(B) Transcript-level knockout validation for Trem2 and Tyrobp across Control, A11/OC, LPS and OC-only contexts. Individual samples and mean +/- SE are shown.",
  "",
  "(C) Direct Trem2KO-versus-WT and TyrobpKO-versus-WT effects across all seven frozen programmes and all four stimulus contexts. Dots indicate BH q<0.05 within the corresponding seven-module family.",
  "",
  "(D) Target-excluded sensitivity analysis of the TREM2-TYROBP-SYK programme. For Trem2KO, the sensitivity score contains Tyrobp and Syk; for TyrobpKO, it contains Trem2 and Syk. Filled points indicate BH q<0.05 across the six target-excluded interaction tests.",
  "",
  "(E) Formal signed module-level contrast between TyrobpKO and Trem2KO receptor x stimulus interactions. Genome-wide numbers of genes showing a significant between-KO interaction difference are indicated above each stimulus. No prespecified frozen module survived BH correction for the direct between-KO contrast.",
  "",
  "(F) Pairwise stimulus-heterogeneity follow-up contrasts. Cell color denotes the difference in KO-versus-WT effect between stimulus contexts; dots indicate BH q<0.05 within each receptor-pairwise-contrast seven-module family. Genome-wide two-degree-of-freedom stimulus-heterogeneity counts are shown above the Trem2KO and TyrobpKO blocks."
)

writeLines(
  supp_legend,
  file.path(
    OUT_DIR,
    "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0_Legend_Draft.txt"
  )
)

############################################################
# 19. OUTPUT MANIFEST
############################################################

manifest <- c(
  "SCI3 Result4 High-Impact Figures v1.0",
  "",
  "MAIN FIGURE",
  "SCI3_Result4_MainFigure_HighImpact_v1.0.pdf",
  "SCI3_Result4_MainFigure_HighImpact_v1.0.tiff",
  "SCI3_Result4_MainFigure_HighImpact_v1.0.png",
  "SCI3_Result4_MainFigure_HighImpact_v1.0_Legend_Draft.txt",
  "",
  "SUPPLEMENTARY FIGURE",
  "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0.pdf",
  "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0.tiff",
  "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0.png",
  "SCI3_Result4_SuppFigure_S2_HighImpact_v1.0_Legend_Draft.txt",
  "",
  "INPUT AUDIT",
  "00_Result4_Figure_Input_Audit.csv",
  "",
  "MAIN FIGURE LOGIC",
  "A: design and inferential hierarchy",
  "B: basal-state licensing under Control",
  "C: receptor x stimulus routing + formal 2-df heterogeneity",
  "D: Lgals3 receptor-context bridge",
  "",
  "SUPPLEMENTARY LOGIC",
  "A: PCA",
  "B: Trem2/Tyrobp knockout validation",
  "C: full direct KO-vs-WT module map",
  "D: target-excluded sensitivity",
  "E: formal TyrobpKO-vs-Trem2KO routing contrast",
  "F: pairwise stimulus heterogeneity",
  "",
  paste0(
    "Input directory: ",
    IN_DIR
  ),
  paste0(
    "Output directory: ",
    OUT_DIR
  )
)

writeLines(
  manifest,
  file.path(
    OUT_DIR,
    "RESULT4_FIGURE_OUTPUT_MANIFEST_v1.0.txt"
  )
)

cat(
  "\n============================================================\n"
)

cat(
  "SCI3 Result4 High-Impact Figure v1.0 COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "Main figure:\n"
)

cat(
  "  SCI3_Result4_MainFigure_HighImpact_v1.0.pdf/.tiff/.png\n"
)

cat(
  "Supplementary figure:\n"
)

cat(
  "  SCI3_Result4_SuppFigure_S2_HighImpact_v1.0.pdf/.tiff/.png\n"
)

cat(
  "Legends:\n"
)

cat(
  "  SCI3_Result4_MainFigure_HighImpact_v1.0_Legend_Draft.txt\n"
)

cat(
  "  SCI3_Result4_SuppFigure_S2_HighImpact_v1.0_Legend_Draft.txt\n"
)

cat(
  "\nOutput directory:\n",
  OUT_DIR,
  "\n"
)

cat(
  "============================================================\n"
)

