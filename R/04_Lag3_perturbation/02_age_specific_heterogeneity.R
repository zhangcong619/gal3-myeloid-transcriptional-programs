############################################################
# SCI3_Result3_GSE307127_Heterogeneity_AgeSpecific_v1.0.R
#
# PURPOSE
#   Supplement SCI3 Result3 with:
#
#   1) FORMAL module-level Age x AD x Lag3KO heterogeneity test
#      across 3, 6, and 9 months.
#
#   2) Age-specific DIRECT Lag3KO_FAD vs FAD module effects
#      with estimate, 95% CI, raw P, BH-FDR within age,
#      and BH-FDR across all 21 age-module tests.
#
# IMPORTANT
#   - This script DOES NOT replace the prespecified primary analysis.
#   - Primary remains:
#         module_score ~ AgeF + AD * Lag3KO
#   - This script is a planned secondary/heterogeneity analysis.
#   - Uses the already-generated frozen module score file:
#         12_frozen_module_scores.csv
#   - No pathway/module re-selection is performed.
#   - Base R only. No ggplot2/dplyr/pheatmap required.
#
# FORMAL HETEROGENEITY TEST
#   Full model:
#       score ~ AgeF * AD_num * Lag3KO_num
#
#   Reduced model:
#       score ~ AgeF * AD_num +
#               AgeF * Lag3KO_num +
#               AD_num * Lag3KO_num
#
#   Omnibus 3-way heterogeneity:
#       nested-model partial F test (2 df because Age has 3 levels)
#
# AGE-SPECIFIC DIRECT EFFECT
#   Within each age:
#       score ~ AD_num * Lag3KO_num
#
#   Direct effect of Lag3KO in AD background:
#       beta(Lag3KO_num) + beta(AD_num:Lag3KO_num)
#
#   This is exactly:
#       Lag3KO_FAD - FAD
#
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

RESULT3_DIR <- file.path(
  BASE,
  "SCI3_Result3_GSE307127_v1.0.1_output"
)

SCORE_FILE <- file.path(
  RESULT3_DIR,
  "12_frozen_module_scores.csv"
)

OUT <- file.path(
  BASE,
  "SCI3_Result3_Heterogeneity_AgeSpecific_v1.0_output"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("============================================================\n")
cat("SCI3 Result3 heterogeneity + age-specific module analysis\n")
cat("Version 1.0\n")
cat("============================================================\n")
cat("Input:\n", SCORE_FILE, "\n")
cat("Output:\n", OUT, "\n\n")

if (!file.exists(SCORE_FILE)) {
  stop(
    paste0(
      "Input module score file not found:\n",
      SCORE_FILE
    )
  )
}

############################################################
# 1. READ AND AUDIT MODULE SCORE TABLE
############################################################

cat("STEP 1: reading module scores...\n")

dat <- read.csv(
  SCORE_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat(
  "Dimensions:",
  nrow(dat),
  "rows x",
  ncol(dat),
  "columns\n"
)

required_cols <- c(
  "sample",
  "age_month",
  "Genotype4",
  "AD_num",
  "Lag3KO_num"
)

missing_required <- setdiff(
  required_cols,
  colnames(dat)
)

if (length(missing_required) > 0) {
  stop(
    paste0(
      "Missing required columns: ",
      paste(missing_required, collapse = ", ")
    )
  )
}

# Frozen modules from Result2 / Result3.
module_order <- c(
  "DAM_canonical",
  "DAM_effector",
  "TREM2_TYROBP_SYK",
  "Cathepsin_LMP",
  "NLRP3_inflammasome",
  "Homeostatic_Microglia",
  "TLR4_MyD88_NFkB"
)

modules <- intersect(
  module_order,
  colnames(dat)
)

if (length(modules) != 7) {
  stop(
    paste0(
      "Expected 7 frozen modules, detected ",
      length(modules),
      ":\n",
      paste(modules, collapse = ", ")
    )
  )
}

# Standardize metadata.
dat$age_month <- as.integer(
  dat$age_month
)

dat$AgeF <- factor(
  dat$age_month,
  levels = c(3, 6, 9)
)

# Rebuild binary variables safely from genotype if needed.
if (
  any(is.na(dat$AD_num)) ||
  any(!dat$AD_num %in% c(0, 1))
) {
  dat$AD_num <- ifelse(
    dat$Genotype4 %in% c("FAD", "Lag3KO_FAD"),
    1,
    0
  )
}

if (
  any(is.na(dat$Lag3KO_num)) ||
  any(!dat$Lag3KO_num %in% c(0, 1))
) {
  dat$Lag3KO_num <- ifelse(
    dat$Genotype4 %in% c("Lag3KO", "Lag3KO_FAD"),
    1,
    0
  )
}

dat$Genotype4 <- factor(
  dat$Genotype4,
  levels = c(
    "WT",
    "FAD",
    "Lag3KO",
    "Lag3KO_FAD"
  )
)

cat("\nDesign audit:\n")
print(
  with(
    dat,
    table(
      AgeF,
      Genotype4
    )
  )
)

if (nrow(dat) != 36) {
  warning(
    paste0(
      "Expected 36 biological samples, observed ",
      nrow(dat),
      "."
    )
  )
}

# Ensure each age/genotype cell has n=3.
design_tab <- with(
  dat,
  table(
    AgeF,
    Genotype4
  )
)

if (!all(design_tab == 3)) {
  stop(
    "Age x genotype design is not balanced at n=3 per cell. Stop."
  )
}

write.csv(
  data.frame(
    age_month = rep(
      rownames(design_tab),
      times = ncol(design_tab)
    ),
    Genotype4 = rep(
      colnames(design_tab),
      each = nrow(design_tab)
    ),
    n = as.vector(design_tab),
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT,
    "00_design_audit.csv"
  ),
  row.names = FALSE
)

############################################################
# 2. HELPER FUNCTIONS
############################################################

safe_confint <- function(fit, term, level = 0.95) {

  ci <- tryCatch(
    confint(
      fit,
      parm = term,
      level = level
    ),
    error = function(e) {
      c(
        NA_real_,
        NA_real_
      )
    }
  )

  as.numeric(ci)
}

linear_contrast <- function(
  fit,
  L,
  level = 0.95
) {

  b <- coef(fit)
  V <- vcov(fit)

  if (length(L) != length(b)) {
    stop("Contrast vector length does not match model coefficients.")
  }

  names(L) <- names(b)

  est <- sum(
    L * b
  )

  se <- sqrt(
    as.numeric(
      t(L) %*%
        V %*%
        L
    )
  )

  df <- df.residual(
    fit
  )

  tval <- est / se

  p <- 2 *
    pt(
      -abs(tval),
      df = df
    )

  alpha <- 1 - level

  crit <- qt(
    1 - alpha / 2,
    df = df
  )

  ci_low <- est - crit * se
  ci_high <- est + crit * se

  data.frame(
    estimate = est,
    SE = se,
    df = df,
    t = tval,
    P = p,
    CI_low = ci_low,
    CI_high = ci_high,
    stringsAsFactors = FALSE
  )
}

############################################################
# 3. FORMAL 3-WAY HETEROGENEITY TEST
############################################################

cat("\nSTEP 2: formal Age x AD x Lag3KO heterogeneity tests...\n")

hetero_list <- list()

for (m in modules) {

  dd <- dat[
    is.finite(
      dat[[m]]
    ),
    ,
    drop = FALSE
  ]

  # Full model includes all main effects, 2-way interactions,
  # and the Age x AD x Lag3KO interaction.
  fit_full <- lm(
    dd[[m]] ~
      AgeF *
      AD_num *
      Lag3KO_num,
    data = dd
  )

  # Reduced model contains all terms except the 3-way interaction.
  fit_reduced <- lm(
    dd[[m]] ~
      AgeF * AD_num +
      AgeF * Lag3KO_num +
      AD_num * Lag3KO_num,
    data = dd
  )

  # Formal omnibus partial F test for the two 3-way age terms.
  cmp <- anova(
    fit_reduced,
    fit_full
  )

  omnibus_F <- cmp$F[2]
  omnibus_P <- cmp$`Pr(>F)`[2]
  df_num <- cmp$Df[2]
  df_den <- df.residual(fit_full)

  sm <- summary(
    fit_full
  )$coefficients

  # With 3 months as reference:
  # AgeF6:AD:Lag3 = change in the AD x KO interaction at 6 vs 3 mo
  # AgeF9:AD:Lag3 = change in the AD x KO interaction at 9 vs 3 mo.
  term6_candidates <- rownames(sm)[
    grepl(
      "AgeF6",
      rownames(sm)
    ) &
      grepl(
        "AD_num",
        rownames(sm)
      ) &
      grepl(
        "Lag3KO_num",
        rownames(sm)
      )
  ]

  term9_candidates <- rownames(sm)[
    grepl(
      "AgeF9",
      rownames(sm)
    ) &
      grepl(
        "AD_num",
        rownames(sm)
      ) &
      grepl(
        "Lag3KO_num",
        rownames(sm)
      )
  ]

  term6 <- if (length(term6_candidates) == 1) {
    term6_candidates
  } else {
    NA_character_
  }

  term9 <- if (length(term9_candidates) == 1) {
    term9_candidates
  } else {
    NA_character_
  }

  beta6 <- p6 <- ci6_low <- ci6_high <- NA_real_
  beta9 <- p9 <- ci9_low <- ci9_high <- NA_real_

  if (!is.na(term6)) {

    ci6 <- safe_confint(
      fit_full,
      term6
    )

    beta6 <- sm[
      term6,
      "Estimate"
    ]

    p6 <- sm[
      term6,
      "Pr(>|t|)"
    ]

    ci6_low <- ci6[1]
    ci6_high <- ci6[2]
  }

  if (!is.na(term9)) {

    ci9 <- safe_confint(
      fit_full,
      term9
    )

    beta9 <- sm[
      term9,
      "Estimate"
    ]

    p9 <- sm[
      term9,
      "Pr(>|t|)"
    ]

    ci9_low <- ci9[1]
    ci9_high <- ci9[2]
  }

  hetero_list[[m]] <- data.frame(
    module = m,
    n = nrow(dd),

    omnibus_3way_df_num = df_num,
    omnibus_3way_df_den = df_den,
    omnibus_3way_F = omnibus_F,
    omnibus_3way_P = omnibus_P,

    interaction_change_6_vs_3_beta = beta6,
    interaction_change_6_vs_3_CI_low = ci6_low,
    interaction_change_6_vs_3_CI_high = ci6_high,
    interaction_change_6_vs_3_P = p6,

    interaction_change_9_vs_3_beta = beta9,
    interaction_change_9_vs_3_CI_low = ci9_low,
    interaction_change_9_vs_3_CI_high = ci9_high,
    interaction_change_9_vs_3_P = p9,

    stringsAsFactors = FALSE
  )
}

hetero <- do.call(
  rbind,
  hetero_list
)

# Primary correction for 7 prespecified frozen modules.
hetero$omnibus_3way_BH_FDR_7modules <- p.adjust(
  hetero$omnibus_3way_P,
  method = "BH"
)

# Coefficient-level P values are descriptive secondary outputs.
hetero$interaction_change_6_vs_3_BH_FDR <- p.adjust(
  hetero$interaction_change_6_vs_3_P,
  method = "BH"
)

hetero$interaction_change_9_vs_3_BH_FDR <- p.adjust(
  hetero$interaction_change_9_vs_3_P,
  method = "BH"
)

hetero <- hetero[
  order(
    hetero$omnibus_3way_BH_FDR_7modules,
    hetero$omnibus_3way_P
  ),
  ,
  drop = FALSE
]

write.csv(
  hetero,
  file.path(
    OUT,
    "01_FORMAL_Age_AD_Lag3KO_3way_heterogeneity.csv"
  ),
  row.names = FALSE
)

cat("\nFormal 3-way heterogeneity results:\n")
print(
  hetero[
    ,
    c(
      "module",
      "omnibus_3way_F",
      "omnibus_3way_P",
      "omnibus_3way_BH_FDR_7modules"
    )
  ],
  row.names = FALSE
)

############################################################
# 4. AGE-SPECIFIC DIRECT Lag3KO_FAD vs FAD EFFECT
############################################################

cat("\nSTEP 3: age-specific direct Lag3KO_FAD vs FAD module effects...\n")

age_effect_list <- list()
kk <- 1

for (age in c(3, 6, 9)) {

  dd_age <- dat[
    dat$age_month == age,
    ,
    drop = FALSE
  ]

  for (m in modules) {

    dd <- dd_age[
      is.finite(
        dd_age[[m]]
      ),
      ,
      drop = FALSE
    ]

    # 2x2 factorial model.
    fit <- lm(
      dd[[m]] ~
        AD_num *
        Lag3KO_num,
      data = dd
    )

    bnames <- names(
      coef(fit)
    )

    # Direct Lag3KO effect within AD:
    # beta_KO + beta_ADxKO.
    ko_term <- which(
      bnames == "Lag3KO_num"
    )

    int_term <- which(
      grepl(
        "AD_num:Lag3KO_num|Lag3KO_num:AD_num",
        bnames
      )
    )

    if (
      length(ko_term) != 1 ||
      length(int_term) != 1
    ) {
      stop(
        paste0(
          "Could not identify KO and interaction terms for ",
          m,
          " at age ",
          age
        )
      )
    }

    L <- rep(
      0,
      length(
        bnames
      )
    )

    L[ko_term] <- 1
    L[int_term] <- 1

    ct <- linear_contrast(
      fit,
      L
    )

    # Direct group means for audit / biological interpretation.
    mean_FAD <- mean(
      dd[[m]][
        dd$AD_num == 1 &
          dd$Lag3KO_num == 0
      ]
    )

    sd_FAD <- sd(
      dd[[m]][
        dd$AD_num == 1 &
          dd$Lag3KO_num == 0
      ]
    )

    n_FAD <- sum(
      dd$AD_num == 1 &
        dd$Lag3KO_num == 0
    )

    mean_KOFAD <- mean(
      dd[[m]][
        dd$AD_num == 1 &
          dd$Lag3KO_num == 1
      ]
    )

    sd_KOFAD <- sd(
      dd[[m]][
        dd$AD_num == 1 &
          dd$Lag3KO_num == 1
      ]
    )

    n_KOFAD <- sum(
      dd$AD_num == 1 &
        dd$Lag3KO_num == 1
    )

    # AD induction in WT-Lag3 background at the same age.
    mean_WT <- mean(
      dd[[m]][
        dd$AD_num == 0 &
          dd$Lag3KO_num == 0
      ]
    )

    AD_induction_WT <- mean_FAD - mean_WT

    # Descriptive "fractional reversal toward WT".
    # Positive = KO-FAD moves toward WT relative to the FAD displacement.
    # Not used as an inferential statistic.
    if (
      is.finite(AD_induction_WT) &&
      abs(AD_induction_WT) > 1e-12
    ) {

      return_fraction <- (
        abs(mean_FAD - mean_WT) -
          abs(mean_KOFAD - mean_WT)
      ) /
        abs(mean_FAD - mean_WT)

    } else {

      return_fraction <- NA_real_
    }

    age_effect_list[[kk]] <- data.frame(
      age_month = age,
      module = m,

      FAD_mean = mean_FAD,
      FAD_SD = sd_FAD,
      FAD_n = n_FAD,

      Lag3KO_FAD_mean = mean_KOFAD,
      Lag3KO_FAD_SD = sd_KOFAD,
      Lag3KO_FAD_n = n_KOFAD,

      direct_effect_KOFAD_minus_FAD = ct$estimate,
      SE = ct$SE,
      df = ct$df,
      t = ct$t,
      P = ct$P,
      CI_low = ct$CI_low,
      CI_high = ct$CI_high,

      WT_mean = mean_WT,
      FAD_minus_WT = AD_induction_WT,
      return_toward_WT_fraction = return_fraction,

      stringsAsFactors = FALSE
    )

    kk <- kk + 1
  }
}

age_effect <- do.call(
  rbind,
  age_effect_list
)

# BH correction within each age across the 7 prespecified modules.
age_effect$BH_FDR_within_age <- NA_real_

for (age in c(3, 6, 9)) {

  ii <- which(
    age_effect$age_month == age
  )

  age_effect$BH_FDR_within_age[ii] <- p.adjust(
    age_effect$P[ii],
    method = "BH"
  )
}

# More conservative family across all 21 age-module tests.
age_effect$BH_FDR_global_21 <- p.adjust(
  age_effect$P,
  method = "BH"
)

age_effect <- age_effect[
  order(
    age_effect$age_month,
    match(
      age_effect$module,
      module_order
    )
  ),
  ,
  drop = FALSE
]

write.csv(
  age_effect,
  file.path(
    OUT,
    "02_AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_module_effects.csv"
  ),
  row.names = FALSE
)

############################################################
# 5. COMPACT AGE x MODULE MATRIX FOR FIGURE DESIGN
############################################################

cat("\nSTEP 4: building compact age-effect matrices...\n")

make_matrix <- function(value_col) {

  mat <- matrix(
    NA_real_,
    nrow = length(modules),
    ncol = 3,
    dimnames = list(
      modules,
      c(
        "3_month",
        "6_month",
        "9_month"
      )
    )
  )

  for (m in modules) {
    for (age in c(3, 6, 9)) {

      hit <- age_effect[
        age_effect$module == m &
          age_effect$age_month == age,
        value_col
      ]

      if (length(hit) == 1) {
        mat[
          m,
          paste0(
            age,
            "_month"
          )
        ] <- hit
      }
    }
  }

  mat
}

effect_matrix <- make_matrix(
  "direct_effect_KOFAD_minus_FAD"
)

q_matrix <- make_matrix(
  "BH_FDR_within_age"
)

return_matrix <- make_matrix(
  "return_toward_WT_fraction"
)

write.csv(
  data.frame(
    module = rownames(effect_matrix),
    effect_matrix,
    check.names = FALSE
  ),
  file.path(
    OUT,
    "03_matrix_direct_KOFAD_minus_FAD_effect.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    module = rownames(q_matrix),
    q_matrix,
    check.names = FALSE
  ),
  file.path(
    OUT,
    "04_matrix_direct_effect_BH_FDR_within_age.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    module = rownames(return_matrix),
    return_matrix,
    check.names = FALSE
  ),
  file.path(
    OUT,
    "05_matrix_return_toward_WT_fraction.csv"
  ),
  row.names = FALSE
)

############################################################
# 6. FIGURE-READY FOREST: AGE-SPECIFIC DIRECT EFFECTS
############################################################

cat("\nSTEP 5: generating age-specific direct-effect forest plot...\n")

AGE_COL <- c(
  "3" = "#A7A7A7",
  "6" = "#4F7893",
  "9" = "#9A5F64"
)

AGE_PCH <- c(
  "3" = 21,
  "6" = 22,
  "9" = 24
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

draw_age_forest <- function() {

  par(
    mar = c(
      5.0,
      11.0,
      3.0,
      1.5
    ),
    family = "sans"
  )

  # Reverse order so first module appears at top.
  mod_plot <- rev(
    modules
  )

  y_base <- seq_along(
    mod_plot
  )

  y_offset <- c(
    "3" = 0.22,
    "6" = 0,
    "9" = -0.22
  )

  xr <- range(
    c(
      age_effect$CI_low,
      age_effect$CI_high,
      0
    ),
    finite = TRUE
  )

  padx <- diff(xr) * 0.10

  if (!is.finite(padx) || padx == 0) {
    padx <- 0.2
  }

  plot(
    NA,
    xlim = xr + c(-padx, padx),
    ylim = c(0.5, length(mod_plot) + 0.5),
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
    col = "#999999"
  )

  for (i in seq_along(mod_plot)) {

    m <- mod_plot[i]

    for (age in c(3, 6, 9)) {

      rr <- age_effect[
        age_effect$module == m &
          age_effect$age_month == age,
        ,
        drop = FALSE
      ]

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
        lwd = if (sig) 1.8 else 1.1
      )

      points(
        rr$direct_effect_KOFAD_minus_FAD,
        yy,
        pch = AGE_PCH[
          as.character(age)
        ],
        bg = if (sig) {
          AGE_COL[
            as.character(age)
          ]
        } else {
          "#FFFFFF"
        },
        col = AGE_COL[
          as.character(age)
        ],
        cex = 1.00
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
    cex.axis = 0.80
  )

  legend(
    "bottomright",
    legend = c(
      "3 months",
      "6 months",
      "9 months"
    ),
    pch = AGE_PCH,
    pt.bg = "#FFFFFF",
    col = AGE_COL,
    bty = "n",
    cex = 0.78
  )

  mtext(
    "Filled symbols: BH q<0.05 within age",
    side = 1,
    line = 3.4,
    adj = 1,
    cex = 0.65,
    col = "#666666"
  )
}

pdf(
  file.path(
    OUT,
    "AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_forest.pdf"
  ),
  width = 7.6,
  height = 5.8,
  useDingbats = FALSE
)

draw_age_forest()
dev.off()

tiff(
  file.path(
    OUT,
    "AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_forest.tiff"
  ),
  width = 7.6,
  height = 5.8,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_age_forest()
dev.off()

png(
  file.path(
    OUT,
    "AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_forest.png"
  ),
  width = 7.6,
  height = 5.8,
  units = "in",
  res = 300
)

draw_age_forest()
dev.off()

############################################################
# 7. FIGURE-READY HETEROGENEITY -LOG10(q) PLOT
############################################################

cat("\nSTEP 6: generating formal heterogeneity summary plot...\n")

draw_heterogeneity <- function() {

  dd <- hetero[
    order(
      hetero$omnibus_3way_BH_FDR_7modules,
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]

  q <- pmax(
    dd$omnibus_3way_BH_FDR_7modules,
    .Machine$double.xmin
  )

  xx <- -log10(
    q
  )

  yy <- seq_len(
    nrow(dd)
  )

  par(
    mar = c(
      5.0,
      11.0,
      2.8,
      1.2
    ),
    family = "sans"
  )

  plot(
    xx,
    yy,
    pch = 21,
    bg = ifelse(
      dd$omnibus_3way_BH_FDR_7modules < 0.05,
      "#527D99",
      "#FFFFFF"
    ),
    col = "#333333",
    cex = 1.15,
    yaxt = "n",
    ylab = "",
    xlab = expression(-log[10]("BH q for Age x AD x Lag3KO")),
    main = "Formal disease-stage heterogeneity",
    bty = "n",
    xlim = c(
      0,
      max(
        xx,
        -log10(0.05)
      ) * 1.12
    )
  )

  abline(
    v = -log10(0.05),
    lty = 2,
    col = "#999999"
  )

  axis(
    2,
    at = yy,
    labels = display_name[
      dd$module
    ],
    las = 2,
    tick = FALSE,
    cex.axis = 0.80
  )

  mtext(
    "Dashed line: BH q=0.05",
    side = 1,
    line = 3.4,
    adj = 1,
    cex = 0.65,
    col = "#666666"
  )
}

pdf(
  file.path(
    OUT,
    "Formal_Age_AD_Lag3KO_heterogeneity.pdf"
  ),
  width = 7.0,
  height = 5.4,
  useDingbats = FALSE
)

draw_heterogeneity()
dev.off()

png(
  file.path(
    OUT,
    "Formal_Age_AD_Lag3KO_heterogeneity.png"
  ),
  width = 7.0,
  height = 5.4,
  units = "in",
  res = 300
)

draw_heterogeneity()
dev.off()

############################################################
# 8. PUBLICATION-READY SUMMARY TABLE
############################################################

cat("\nSTEP 7: building publication-ready summary table...\n")

pub_list <- list()

for (m in modules) {

  hh <- hetero[
    hetero$module == m,
    ,
    drop = FALSE
  ]

  aa <- age_effect[
    age_effect$module == m,
    ,
    drop = FALSE
  ]

  get_age <- function(a, col) {
    z <- aa[
      aa$age_month == a,
      col
    ]
    if (length(z) == 1) z else NA_real_
  }

  pub_list[[m]] <- data.frame(
    module = m,

    heterogeneity_F = hh$omnibus_3way_F,
    heterogeneity_P = hh$omnibus_3way_P,
    heterogeneity_BH_q = hh$omnibus_3way_BH_FDR_7modules,

    effect_3m = get_age(
      3,
      "direct_effect_KOFAD_minus_FAD"
    ),
    CI_low_3m = get_age(
      3,
      "CI_low"
    ),
    CI_high_3m = get_age(
      3,
      "CI_high"
    ),
    q_3m = get_age(
      3,
      "BH_FDR_within_age"
    ),

    effect_6m = get_age(
      6,
      "direct_effect_KOFAD_minus_FAD"
    ),
    CI_low_6m = get_age(
      6,
      "CI_low"
    ),
    CI_high_6m = get_age(
      6,
      "CI_high"
    ),
    q_6m = get_age(
      6,
      "BH_FDR_within_age"
    ),

    effect_9m = get_age(
      9,
      "direct_effect_KOFAD_minus_FAD"
    ),
    CI_low_9m = get_age(
      9,
      "CI_low"
    ),
    CI_high_9m = get_age(
      9,
      "CI_high"
    ),
    q_9m = get_age(
      9,
      "BH_FDR_within_age"
    ),

    stringsAsFactors = FALSE
  )
}

pub <- do.call(
  rbind,
  pub_list
)

write.csv(
  pub,
  file.path(
    OUT,
    "06_PUBLICATION_READY_heterogeneity_and_age_effect_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 9. STATISTICAL INTERPRETATION NOTES
############################################################

notes <- c(
  "SCI3 Result3 secondary heterogeneity analysis v1.0",
  "",
  "PRIMARY ANALYSIS REMAINS UNCHANGED:",
  "Age-adjusted AD x Lag3KO interaction from the prespecified Result3 pipeline.",
  "",
  "FORMAL HETEROGENEITY:",
  "For each frozen module, a full model score ~ AgeF * AD_num * Lag3KO_num was compared with a reduced model containing all main effects and all 2-way interactions but no 3-way term.",
  "The nested-model partial F test is the omnibus test of whether the AD x Lag3KO interaction differs across 3, 6, and 9 months.",
  "Because AgeF has three levels, the omnibus 3-way test has 2 numerator degrees of freedom.",
  "BH correction is applied across the seven prespecified frozen modules.",
  "",
  "AGE-SPECIFIC DIRECT EFFECT:",
  "Within each age, the model score ~ AD_num * Lag3KO_num was fitted.",
  "Lag3KO_FAD vs FAD is estimated as beta(Lag3KO_num) + beta(AD_num:Lag3KO_num).",
  "This is a direct contrast, not the age-specific AD x Lag3KO interaction coefficient.",
  "BH-FDR is reported within each age across seven modules and globally across all 21 age-module tests.",
  "",
  "RETURN-TO-WT FRACTION:",
  "A descriptive group-mean metric only. It is not used for inferential significance.",
  "Positive values indicate movement of Lag3KO_FAD toward the WT group mean relative to FAD.",
  "",
  "CLAIM CEILING:",
  "A significant Age x AD x Lag3KO term supports disease-stage heterogeneity of the Lag3-dependent module response.",
  "It does not establish direct Galectin-3/LAG3 ligand-receptor binding."
)

writeLines(
  notes,
  file.path(
    OUT,
    "07_STATISTICAL_INTERPRETATION_NOTES.txt"
  )
)

############################################################
# 10. SAFE RUNTIME INFO
############################################################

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
    "Input score file: ",
    SCORE_FILE
  ),
  paste0(
    "Output directory: ",
    OUT
  ),
  paste0(
    "Samples analyzed: ",
    nrow(dat)
  ),
  paste0(
    "Frozen modules analyzed: ",
    length(modules)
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
# 11. COMPLETE
############################################################

cat("\n============================================================\n")
cat("SCI3 Result3 heterogeneity analysis v1.0 COMPLETE\n")
cat("============================================================\n")
cat("Key outputs:\n")
cat("  01_FORMAL_Age_AD_Lag3KO_3way_heterogeneity.csv\n")
cat("  02_AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_module_effects.csv\n")
cat("  06_PUBLICATION_READY_heterogeneity_and_age_effect_summary.csv\n")
cat("  AgeSpecific_DIRECT_Lag3KO_FAD_vs_FAD_forest.pdf\n")
cat("  Formal_Age_AD_Lag3KO_heterogeneity.pdf\n")
cat("\nOutput directory:\n", OUT, "\n")
cat("============================================================\n")

