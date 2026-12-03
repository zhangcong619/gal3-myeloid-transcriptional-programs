############################################################
# SCI3_Result5_GSE213157_DiseaseBackgroundRouting_pipeline_v1.0.1_NONGENE_ROW_FIX.R
#
# RESULT 5 — DISEASE-BACKGROUND ROUTING OF THE
# GAL3-ASSOCIATED MICROGLIAL STATE
#
# Upgraded Result5 question after Results 1–4:
#
#   Does chronic AD background reprogram how an acute peripheral
#   inflammatory challenge accesses the same Gal3-associated
#   microglial programme family?
#
# DATASET
#   GSE213157
#   FACS-purified CD45low CD11b+ CX3CR1+ microglia from dorsal
#   lumbar spinal cord, 6-month-old WT or TASTPM mice, under
#   Control or K/BxN serum-transfer inflammatory arthritis.
#
# Expected biological design:
#                       Genotype
#   Challenge           WT      TASTPM
#   Control             n=3     n=3
#   K/BxN               n=4     n=4
#
# IMPORTANT DATA-PROCESSING NOTE
#   The GEO supplementary processed file contains DESeq2-VST
#   normalized expression values, NOT raw counts.
#
#   Therefore this script DOES NOT run DESeq2 on the processed
#   expression matrix. Transcriptome-wide inference uses:
#
#     - limma empirical-Bayes linear models if limma is installed
#       and loads successfully;
#     - otherwise a mathematically equivalent ordinary least-
#       squares 2x2 factorial model implemented in base R.
#
# PRIMARY MODEL
#   expression ~ AD + Challenge + AD x Challenge
#
#   Primary contrast:
#
#     (TASTPM_KBxN - TASTPM_Control)
#       - (WT_KBxN - WT_Control)
#
#   This tests disease-background-dependent inflammatory routing.
#
# FROZEN MODULE FAMILY
#   Same seven prespecified modules used in Results 2–4:
#
#     DAM canonical
#     DAM effector
#     TREM2-TYROBP-SYK
#     Cathepsin-LMP
#     NLRP3 inflammasome
#     Homeostatic microglia
#     TLR4-MyD88-NFkB
#
# RESULT5 INFERENTIAL HIERARCHY
#
#   Primary
#     AD x Challenge interaction
#
#   Secondary
#     1) WT K/BxN induction
#     2) baseline TASTPM vs WT shift
#     3) TASTPM K/BxN induction
#     4) TASTPM vs WT under K/BxN
#     5) targeted Lgals3/Tlr4/P2ry12 bridge
#     6) response-vector/routing map
#
# CLAIM CEILING
#   This analysis tests transcriptional state routing. It does not
#   establish direct Gal3–TLR4 binding, direct receptor occupancy,
#   or a universal pathway shared across all disease contexts.
#
# INPUT DIRECTORY
#   E:/AD3/Result 5/
#
# OUTPUT DIRECTORY
#   E:/AD3/Result 5/SCI3_Result5_GSE213157_v1.0.1_output/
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
# 0. PATHS / CONSTANTS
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

BASE <- gal3_path("E:/AD3/Result 5")

PROCESSED_FILE <- file.path(
  BASE,
  "GSE213157_GSE_Sideris_Malcangio_2022_processed.txt.gz"
)

SOFT_FILE <- file.path(
  BASE,
  "GSE213157_family.soft.gz"
)

SERIES_MATRIX_FILE <- file.path(
  BASE,
  "GSE213157_series_matrix.txt.gz"
)

FROZEN_DIR <- gal3_path("E:/AD3/SCI3_Frozen_External_GeneSets_v1")

OUT <- file.path(
  BASE,
  "SCI3_Result5_GSE213157_v1.0.1_output"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

EXPECTED_N_SAMPLES <- 14
PCA_TOP_N <- 1000

cat(
  "============================================================\n"
)

cat(
  "SCI3 Result5 — GSE213157 disease-background routing v1.0.1 NON-GENE ROW FIX\n"
)

cat(
  "============================================================\n"
)

cat(
  "Processed VST file:\n ",
  PROCESSED_FILE,
  "\n"
)

cat(
  "SOFT:\n ",
  SOFT_FILE,
  "\n"
)

cat(
  "Frozen modules:\n ",
  FROZEN_DIR,
  "\n"
)

cat(
  "Output:\n ",
  OUT,
  "\n\n"
)

for (
  f in c(
    PROCESSED_FILE,
    SOFT_FILE
  )
) {

  if (!file.exists(f)) {

    stop(
      paste0(
        "Required input file not found:\n",
        f
      )
    )
  }
}

############################################################
# 1. GENERAL HELPERS
############################################################

clean_chr <- function(x) {

  x <- trimws(
    as.character(x)
  )

  x[
    x %in%
      c(
        "",
        "NA",
        "N/A",
        "NULL"
      )
  ] <- NA_character_

  x
}

norm_key <- function(x) {

  x <- clean_chr(x)

  out <- tolower(
    gsub(
      "[^A-Za-z0-9]",
      "",
      x
    )
  )

  out
}

safe_numeric_fraction <- function(v) {

  if (
    is.numeric(v) ||
      is.integer(v)
  ) {

    return(1)
  }

  x <- clean_chr(v)

  ok <- !is.na(x)

  if (
    sum(ok) ==
      0
  ) {

    return(0)
  }

  y <- suppressWarnings(
    as.numeric(
      x[ok]
    )
  )

  mean(
    is.finite(y)
  )
}

safe_ensembl_fraction <- function(v) {

  x <- clean_chr(v)

  x <- x[
    !is.na(x)
  ]

  if (
    length(x) ==
      0
  ) {

    return(0)
  }

  mean(
    grepl(
      "^ENSMUSG[0-9]+",
      x,
      ignore.case = TRUE
    )
  )
}

first_nonempty <- function(x) {

  x <- clean_chr(x)

  x <- x[
    !is.na(x)
  ]

  if (
    length(x) ==
      0
  ) {

    return(
      NA_character_
    )
  }

  x[1]
}

bh <- function(p) {

  p.adjust(
    p,
    method = "BH"
  )
}

fmt_num <- function(
  x,
  digits = 4
) {

  ifelse(
    is.finite(x),
    formatC(
      x,
      digits = digits,
      format = "g"
    ),
    NA_character_
  )
}

############################################################
# 2. FROZEN MODULES
############################################################

MODULE_FILES <- c(
  DAM_canonical =
    "DAM_canonical_v1.tsv",

  DAM_effector =
    "DAM_effector_no_TREM2_TYROBP_v1.tsv",

  TREM2_TYROBP_SYK =
    "TREM2_TYROBP_SYK_core_v1.tsv",

  Cathepsin_LMP =
    "Cathepsin_LMP_proxy_v1.tsv",

  NLRP3_inflammasome =
    "NLRP3_inflammasome_core_v1.tsv",

  Homeostatic_Microglia =
    "Homeostatic_Microglia_core_v1.tsv",

  TLR4_MyD88_NFkB =
    "TLR4_MyD88_NFkB_core_v1.tsv"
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

read_gene_set <- function(path) {
  module_name <- names(MODULE_FILES)[MODULE_FILES == basename(path)][1]
  if (!is.na(module_name) && !file.exists(path)) return(frozen_modules[[module_name]])

  if (!file.exists(path)) {

    stop(
      paste0(
        "Frozen gene-set file not found:\n",
        path
      )
    )
  }

  z <- read.delim(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  preferred <- c(
    "gene_symbol_mouse",
    "mouse_gene_symbol",
    "gene_symbol",
    "symbol",
    "gene"
  )

  hit <- preferred[
    preferred %in%
      colnames(z)
  ]

  if (
    length(hit) >
      0
  ) {

    g <- z[[
      hit[1]
    ]]

  } else {

    # Fallback: choose the column with the highest proportion of
    # nonempty alphabetic strings.
    score <- vapply(
      z,
      function(v) {

        x <- clean_chr(v)

        if (
          all(
            is.na(x)
          )
        ) {

          return(0)
        }

        mean(
          grepl(
            "[A-Za-z]",
            x[
              !is.na(x)
            ]
          )
        )
      },
      numeric(1)
    )

    g <- z[[
      which.max(score)
    ]]
  }

  g <- unique(
    clean_chr(g)
  )

  g <- g[
    !is.na(g)
  ]

  g
}

modules <- lapply(
  names(MODULE_FILES),
  function(m) {

    read_gene_set(
      file.path(
        FROZEN_DIR,
        MODULE_FILES[[m]]
      )
    )
  }
)

names(modules) <- names(
  MODULE_FILES
)

all_frozen_genes <- unique(
  unlist(
    modules,
    use.names = FALSE
  )
)

cat(
  "Frozen modules loaded:\n"
)

for (
  m in names(modules)
) {

  cat(
    "  ",
    m,
    ": ",
    length(
      modules[[m]]
    ),
    " genes\n",
    sep = ""
  )
}

############################################################
# 3. EXPECTED GEO METADATA — FROZEN FROM SERIES DESIGN
############################################################

cat(
  "\nSTEP 1: building expected 2x2 GEO design...\n"
)

expected_meta <- data.frame(
  GSM = c(
    "GSM6573683",
    "GSM6573684",
    "GSM6573685",
    "GSM6573686",
    "GSM6573687",
    "GSM6573688",
    "GSM6573689",
    "GSM6573690",
    "GSM6573691",
    "GSM6573692",
    "GSM6573693",
    "GSM6573694",
    "GSM6573695",
    "GSM6573696"
  ),

  title_expected = c(
    "Microglia, TASTPM_KBxN, R1",
    "Microglia, TASTPM_KBxN, R2",
    "Microglia, TASTPM_KBxN, R3",
    "Microglia, TASTPM_KBxN, R4",
    "Microglia, TASTPM_Control, R5",
    "Microglia, TASTPM_Control, R6",
    "Microglia, TASTPM_Control, R7",
    "Microglia, WT_KBxN, R8",
    "Microglia, WT_KBxN, R9",
    "Microglia, WT_KBxN, R10",
    "Microglia, WT_KBxN, R11",
    "Microglia, WT_Control, R12",
    "Microglia, WT_Control, R13",
    "Microglia, WT_Control, R14"
  ),

  Genotype = c(
    rep(
      "TASTPM",
      7
    ),
    rep(
      "WT",
      7
    )
  ),

  Challenge = c(
    rep(
      "KBxN",
      4
    ),
    rep(
      "Control",
      3
    ),
    rep(
      "KBxN",
      4
    ),
    rep(
      "Control",
      3
    )
  ),

  replicate = paste0(
    "R",
    1:14
  ),

  stringsAsFactors = FALSE
)

expected_meta$Group <- paste(
  expected_meta$Genotype,
  expected_meta$Challenge,
  sep = "__"
)

expected_meta$title_key <- norm_key(
  expected_meta$title_expected
)

expected_meta$replicate_key <- norm_key(
  expected_meta$replicate
)

design_expected <- with(
  expected_meta,
  table(
    Challenge,
    Genotype
  )
)

cat(
  "Expected design:\n"
)

print(
  design_expected
)

write.csv(
  expected_meta,
  file.path(
    OUT,
    "01_expected_GEO_metadata.csv"
  ),
  row.names = FALSE
)

############################################################
# 4. PARSE LOCAL GEO FAMILY SOFT AND VERIFY TITLES
############################################################

cat(
  "\nSTEP 2: parsing local GEO family SOFT...\n"
)

soft_lines <- readLines(
  gzfile(
    SOFT_FILE
  ),
  warn = FALSE
)

sample_start <- grep(
  "^\\^SAMPLE = ",
  soft_lines
)

if (
  length(
    sample_start
  ) !=
    EXPECTED_N_SAMPLES
) {

  stop(
    paste0(
      "Expected ",
      EXPECTED_N_SAMPLES,
      " SOFT samples but found ",
      length(sample_start),
      "."
    )
  )
}

sample_end <- c(
  sample_start[-1] -
    1,
  length(
    soft_lines
  )
)

parse_soft_sample <- function(
  z
) {

  gsm <- sub(
    "^\\^SAMPLE = ",
    "",
    z[
      grep(
        "^\\^SAMPLE = ",
        z
      )[1]
    ]
  )

  title_hit <- z[
    grep(
      "^!Sample_title = ",
      z
    )
  ]

  title <- if (
    length(
      title_hit
    ) >
      0
  ) {

    sub(
      "^!Sample_title = ",
      "",
      title_hit[1]
    )

  } else {

    NA_character_
  }

  desc_hit <- z[
    grep(
      "^!Sample_description = ",
      z
    )
  ]

  desc <- if (
    length(
      desc_hit
    ) >
      0
  ) {

    paste(
      sub(
        "^!Sample_description = ",
        "",
        desc_hit
      ),
      collapse = " | "
    )

  } else {

    NA_character_
  }

  data.frame(
    GSM = gsm,
    title_soft = title,
    description_soft = desc,
    stringsAsFactors = FALSE
  )
}

soft_meta_list <- vector(
  "list",
  length(
    sample_start
  )
)

for (
  i in seq_along(
    sample_start
  )
) {

  z <- soft_lines[
    sample_start[i]:
      sample_end[i]
  ]

  soft_meta_list[[i]] <- parse_soft_sample(
    z
  )
}

soft_meta <- do.call(
  rbind,
  soft_meta_list
)

soft_meta$title_key <- norm_key(
  soft_meta$title_soft
)

soft_check <- merge(
  expected_meta[
    ,
    c(
      "GSM",
      "title_expected",
      "title_key"
    )
  ],
  soft_meta,
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

soft_check$title_match <- soft_check$title_key.x ==
  soft_check$title_key.y

cat(
  "SOFT title matches:",
  sum(
    soft_check$title_match,
    na.rm = TRUE
  ),
  "/",
  nrow(
    soft_check
  ),
  "\n"
)

write.csv(
  soft_check,
  file.path(
    OUT,
    "02_SOFT_metadata_verification.csv"
  ),
  row.names = FALSE
)

if (
  !all(
    soft_check$title_match
  )
) {

  stop(
    "SOFT sample titles do not match the frozen expected design."
  )
}

############################################################
# 5. READ PROCESSED DESEQ2-VST MATRIX
############################################################

cat(
  "\nSTEP 3: reading processed DESeq2-VST matrix...\n"
)

raw <- read.delim(
  gzfile(
    PROCESSED_FILE
  ),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = "",
  fill = TRUE
)

cat(
  "Raw processed table:",
  nrow(raw),
  "rows x",
  ncol(raw),
  "columns\n"
)

if (
  nrow(raw) <
    100
) {

  stop(
    "Processed expression matrix has unexpectedly few rows."
  )
}

col_audit <- data.frame(
  column_index = seq_len(
    ncol(raw)
  ),
  column_name = colnames(raw),
  numeric_fraction = vapply(
    raw,
    safe_numeric_fraction,
    numeric(1)
  ),
  ensembl_fraction = vapply(
    raw,
    safe_ensembl_fraction,
    numeric(1)
  ),
  stringsAsFactors = FALSE
)

############################################################
# 6. RESOLVE THE 14 SAMPLE COLUMNS
############################################################

extract_r_token <- function(x) {

  z <- toupper(
    as.character(x)
  )

  m <- regexpr(
    "(^|[^A-Z0-9])R(1[0-4]|[1-9])([^A-Z0-9]|$)",
    z,
    perl = TRUE
  )

  if (
    m[1] <
      0
  ) {

    return(
      NA_character_
    )
  }

  hit <- regmatches(
    z,
    m
  )

  mm <- regexpr(
    "R(1[0-4]|[1-9])",
    hit,
    perl = TRUE
  )

  regmatches(
    hit,
    mm
  )
}

header_r <- vapply(
  colnames(raw),
  extract_r_token,
  character(1)
)

# Also inspect exact normalized title/GSM matches.
header_key <- norm_key(
  colnames(raw)
)

sample_idx <- integer(0)
resolved_GSM <- character(0)
resolution_method <- character(0)

# Method 1: GSM embedded in header.
for (
  i in seq_len(
    ncol(raw)
  )
) {

  h <- toupper(
    colnames(raw)[i]
  )

  gsm_hit <- regmatches(
    h,
    regexpr(
      "GSM[0-9]+",
      h
    )
  )

  if (
    length(gsm_hit) >
      0 &&
      gsm_hit %in%
        expected_meta$GSM
  ) {

    sample_idx <- c(
      sample_idx,
      i
    )

    resolved_GSM <- c(
      resolved_GSM,
      gsm_hit
    )

    resolution_method <- c(
      resolution_method,
      "GSM_in_header"
    )
  }
}

# Method 2: replicate token R1-R14.
if (
  length(
    unique(
      resolved_GSM
    )
  ) <
    EXPECTED_N_SAMPLES
) {

  for (
    i in seq_len(
      ncol(raw)
    )
  ) {

    if (
      i %in%
        sample_idx
    ) {

      next
    }

    rt <- header_r[i]

    if (
      !is.na(rt)
    ) {

      hit <- which(
        expected_meta$replicate ==
          rt
      )

      if (
        length(hit) ==
          1
      ) {

        sample_idx <- c(
          sample_idx,
          i
        )

        resolved_GSM <- c(
          resolved_GSM,
          expected_meta$GSM[
            hit
          ]
        )

        resolution_method <- c(
          resolution_method,
          "replicate_R_token"
        )
      }
    }
  }
}

# Method 3: normalized full-title match.
if (
  length(
    unique(
      resolved_GSM
    )
  ) <
    EXPECTED_N_SAMPLES
) {

  for (
    i in seq_len(
      ncol(raw)
    )
  ) {

    if (
      i %in%
        sample_idx
    ) {

      next
    }

    hit <- which(
      expected_meta$title_key ==
        header_key[i]
    )

    if (
      length(hit) ==
        1
    ) {

      sample_idx <- c(
        sample_idx,
        i
      )

      resolved_GSM <- c(
        resolved_GSM,
        expected_meta$GSM[
          hit
        ]
      )

      resolution_method <- c(
        resolution_method,
        "full_title_match"
      )
    }
  }
}

# Deduplicate on GSM, preferring the first resolved column.
if (
  length(
    resolved_GSM
  ) >
    0
) {

  keep_unique <- !duplicated(
    resolved_GSM
  )

  sample_idx <- sample_idx[
    keep_unique
  ]

  resolution_method <- resolution_method[
    keep_unique
  ]

  resolved_GSM <- resolved_GSM[
    keep_unique
  ]
}

# Method 4: if exactly 14 strongly numeric columns exist, use their
# physical order only after comparing against the known R1-R14 order.
if (
  length(
    sample_idx
  ) !=
    EXPECTED_N_SAMPLES
) {

  numeric_candidates <- which(
    col_audit$numeric_fraction >=
      0.98
  )

  annotation_like <- col_audit$ensembl_fraction >=
    0.20

  numeric_candidates <- numeric_candidates[
    !annotation_like[
      numeric_candidates
    ]
  ]

  if (
    length(
      numeric_candidates
    ) ==
      EXPECTED_N_SAMPLES
  ) {

    cat(
      "WARNING: direct header resolution was incomplete; using the 14 numeric expression columns in physical order.\n"
    )

    sample_idx <- numeric_candidates
    resolved_GSM <- expected_meta$GSM
    resolution_method <- rep(
      "14_numeric_columns_GEO_order_fallback",
      EXPECTED_N_SAMPLES
    )

  } else {

    write.csv(
      col_audit,
      file.path(
        OUT,
        "03A_processed_column_audit_FAILED.csv"
      ),
      row.names = FALSE
    )

    stop(
      paste0(
        "Could not safely resolve all 14 processed sample columns. ",
        "Resolved ",
        length(sample_idx),
        "; numeric candidates ",
        length(numeric_candidates),
        ". See 03A_processed_column_audit_FAILED.csv."
      )
    )
  }
}

sample_map <- data.frame(
  column_index = sample_idx,
  processed_column = colnames(raw)[
    sample_idx
  ],
  GSM = resolved_GSM,
  resolution_method = resolution_method,
  stringsAsFactors = FALSE
)

sample_map <- merge(
  sample_map,
  expected_meta[
    ,
    c(
      "GSM",
      "Genotype",
      "Challenge",
      "replicate",
      "Group"
    )
  ],
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

# Reorder to original processed column order.
sample_map <- sample_map[
  order(
    sample_map$column_index
  ),
  ,
  drop = FALSE
]

sample_idx <- sample_map$column_index

write.csv(
  col_audit,
  file.path(
    OUT,
    "03A_processed_column_audit.csv"
  ),
  row.names = FALSE
)

write.csv(
  sample_map,
  file.path(
    OUT,
    "03B_processed_sample_column_map.csv"
  ),
  row.names = FALSE
)

cat(
  "Resolved processed sample columns:",
  nrow(sample_map),
  "/",
  EXPECTED_N_SAMPLES,
  "\n"
)

if (
  nrow(sample_map) !=
    EXPECTED_N_SAMPLES ||
    anyDuplicated(
      sample_map$GSM
    ) >
      0
) {

  stop(
    "Processed sample-column resolution is not one-to-one."
  )
}

############################################################
# 7. IDENTIFY GENE-ID / SYMBOL ANNOTATION
############################################################

cat(
  "\nSTEP 4: resolving gene identifiers and symbols...\n"
)

annotation_idx <- setdiff(
  seq_len(
    ncol(raw)
  ),
  sample_idx
)

if (
  length(
    annotation_idx
  ) <
    1
) {

  stop(
    "No annotation column remained after sample resolution."
  )
}

safe_frozen_overlap <- function(v) {

  x <- unique(
    clean_chr(v)
  )

  x <- x[
    !is.na(x)
  ]

  if (
    length(x) ==
      0
  ) {

    return(0)
  }

  sum(
    toupper(x) %in%
      toupper(all_frozen_genes)
  )
}

ann_audit <- data.frame(
  annotation_index = annotation_idx,
  annotation_name = colnames(raw)[
    annotation_idx
  ],
  numeric_fraction = vapply(
    annotation_idx,
    function(j) {
      safe_numeric_fraction(
        raw[[j]]
      )
    },
    numeric(1)
  ),
  ensembl_fraction = vapply(
    annotation_idx,
    function(j) {
      safe_ensembl_fraction(
        raw[[j]]
      )
    },
    numeric(1)
  ),
  frozen_overlap = vapply(
    annotation_idx,
    function(j) {
      safe_frozen_overlap(
        raw[[j]]
      )
    },
    numeric(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  ann_audit,
  file.path(
    OUT,
    "04_gene_annotation_column_audit.csv"
  ),
  row.names = FALSE
)

print(
  ann_audit
)

# Independently retain the most Ensembl-like annotation column for
# row-level quality control, even when a direct gene-symbol column is
# used for the downstream expression matrix.
ens_qc_pos <- which.max(
  ann_audit$ensembl_fraction
)

ens_qc_idx <- ann_audit$annotation_index[
  ens_qc_pos
]

ens_qc_fraction <- ann_audit$ensembl_fraction[
  ens_qc_pos
]

gene_id_qc_raw <- clean_chr(
  raw[[
    ens_qc_idx
  ]]
)

gene_id_qc_clean <- sub(
  "\\.[0-9]+$",
  "",
  gene_id_qc_raw
)

gene_id_qc_is_ensembl <- !is.na(
  gene_id_qc_clean
) &
  grepl(
    "^ENSMUSG[0-9]+$",
    gene_id_qc_clean,
    ignore.case = TRUE
  )

cat(
  "Row-QC Ensembl annotation column:",
  ifelse(
    colnames(raw)[
      ens_qc_idx
    ] == "",
    "<blank header>",
    colnames(raw)[
      ens_qc_idx
    ]
  ),
  "(index",
  ens_qc_idx,
  "); Ensembl fraction =",
  sprintf(
    "%.6f",
    ens_qc_fraction
  ),
  "\n"
)

# Prefer direct mouse symbol annotation if available.
symbol_pos <- which.max(
  ann_audit$frozen_overlap
)

gene_symbol_raw <- rep(
  NA_character_,
  nrow(raw)
)

gene_id_raw <- rep(
  NA_character_,
  nrow(raw)
)

mapping_method <- NA_character_

if (
  ann_audit$frozen_overlap[
    symbol_pos
  ] >=
    3
) {

  symbol_idx <- ann_audit$annotation_index[
    symbol_pos
  ]

  gene_symbol_raw <- clean_chr(
    raw[[
      symbol_idx
    ]]
  )

  gene_id_raw <- gene_symbol_raw

  mapping_method <- paste0(
    "direct_symbol_column:",
    colnames(raw)[
      symbol_idx
    ]
  )

} else {

  ens_pos <- which.max(
    ann_audit$ensembl_fraction
  )

  if (
    ann_audit$ensembl_fraction[
      ens_pos
    ] >=
      0.50
  ) {

    id_idx <- ann_audit$annotation_index[
      ens_pos
    ]

    gene_id_raw <- clean_chr(
      raw[[
        id_idx
      ]]
    )

    gene_id_clean <- sub(
      "\\.[0-9]+$",
      "",
      gene_id_raw
    )

    can_map <- FALSE

    can_map <- tryCatch(
      {
        requireNamespace(
          "AnnotationDbi",
          quietly = TRUE
        ) &&
          requireNamespace(
            "org.Mm.eg.db",
            quietly = TRUE
          )
      },
      error = function(e) {
        FALSE
      }
    )

    if (
      can_map
    ) {

      cat(
        "Ensembl IDs detected; mapping with installed org.Mm.eg.db...\n"
      )

      mapped <- AnnotationDbi::mapIds(
        org.Mm.eg.db::org.Mm.eg.db,
        keys = unique(
          gene_id_clean[
            !is.na(
              gene_id_clean
            )
          ]
        ),
        keytype = "ENSEMBL",
        column = "SYMBOL",
        multiVals = "first"
      )

      gene_symbol_raw <- unname(
        mapped[
          gene_id_clean
        ]
      )

      mapping_method <-
        "org.Mm.eg.db_ENSEMBL_to_SYMBOL"

    } else {

      stop(
        paste0(
          "Processed matrix appears Ensembl-based but no direct symbol column ",
          "was found and org.Mm.eg.db/AnnotationDbi are unavailable."
        )
      )
    }

  } else {

    # Last fallback: use the least numeric annotation as a symbol-like ID.
    id_pos <- which.min(
      ann_audit$numeric_fraction
    )

    id_idx <- ann_audit$annotation_index[
      id_pos
    ]

    gene_id_raw <- clean_chr(
      raw[[
        id_idx
      ]]
    )

    gene_symbol_raw <- gene_id_raw

    mapping_method <- paste0(
      "symbol_like_annotation_fallback:",
      colnames(raw)[
        id_idx
      ]
    )
  }
}

cat(
  "Gene-symbol mapping method:",
  mapping_method,
  "\n"
)

############################################################
# 8. BUILD VST EXPRESSION MATRIX
############################################################

cat(
  "\nSTEP 5: validating processed VST expression values...\n"
)

expr_df <- raw[
  ,
  sample_idx,
  drop = FALSE
]

# ----------------------------------------------------------
# 8A. Detect and remove only obvious non-gene contamination
# ----------------------------------------------------------
#
# A row is removable only when BOTH are true:
#   1) it fails the Ensembl gene-ID check; AND
#   2) at least one of the 14 expression cells contains a true
#      nonnumeric, nonmissing token.
#
# This removes embedded header/footer/metadata contamination
# without imputing or deleting genuine numeric gene rows.

coerce_vst_column <- function(v) {

  x <- trimws(
    as.character(v)
  )

  conventional_missing <- is.na(x) |
    x == "" |
    toupper(x) %in%
      c(
        "NA",
        "N/A",
        "NULL",
        "NAN",
        "."
      )

  x2 <- x
  x2[
    conventional_missing
  ] <- NA_character_

  y <- suppressWarnings(
    as.numeric(x2)
  )

  bad_nonnumeric <- is.na(y) &
    !conventional_missing

  list(
    raw = x,
    numeric = y,
    conventional_missing = conventional_missing,
    bad_nonnumeric = bad_nonnumeric
  )
}

coerced_pre <- lapply(
  expr_df,
  coerce_vst_column
)

bad_matrix_pre <- do.call(
  cbind,
  lapply(
    coerced_pre,
    function(z) {
      z$bad_nonnumeric
    }
  )
)

colnames(
  bad_matrix_pre
) <- colnames(
  expr_df
)

row_bad_n <- rowSums(
  bad_matrix_pre
)

non_gene_contamination <- !gene_id_qc_is_ensembl &
  row_bad_n >
    0

removed_row_audit <- data.frame()

if (
  any(
    non_gene_contamination
  )
) {

  bad_rows <- which(
    non_gene_contamination
  )

  bad_token_summary <- vapply(
    bad_rows,
    function(i) {

      vals <- character(0)

      for (
        j in seq_along(
          coerced_pre
        )
      ) {

        if (
          coerced_pre[[j]]$bad_nonnumeric[i]
        ) {

          vals <- c(
            vals,
            paste0(
              colnames(expr_df)[j],
              "=",
              coerced_pre[[j]]$raw[i]
            )
          )
        }
      }

      paste(
        head(
          vals,
          20
        ),
        collapse = " | "
      )
    },
    character(1)
  )

  removed_row_audit <- data.frame(
    original_row = bad_rows,
    gene_symbol_annotation = gene_symbol_raw[
      bad_rows
    ],
    ensembl_annotation = gene_id_qc_raw[
      bad_rows
    ],
    n_nonnumeric_sample_cells = row_bad_n[
      bad_rows
    ],
    nonnumeric_examples = bad_token_summary,
    removal_reason =
      "non-Ensembl row with nonnumeric expression token(s); treated as embedded non-gene metadata/header/footer contamination",
    stringsAsFactors = FALSE
  )

  write.csv(
    removed_row_audit,
    file.path(
      OUT,
      "05A1_removed_non_gene_processed_rows.csv"
    ),
    row.names = FALSE
  )

  cat(
    "Removing",
    nrow(
      removed_row_audit
    ),
    "non-gene contaminated processed row(s) before VST analysis.\\n"
  )

  print(
    removed_row_audit[
      ,
      c(
        "original_row",
        "gene_symbol_annotation",
        "ensembl_annotation",
        "n_nonnumeric_sample_cells"
      ),
      drop = FALSE
    ]
  )

  keep_row_qc <- !non_gene_contamination

  expr_df <- expr_df[
    keep_row_qc,
    ,
    drop = FALSE
  ]

  gene_symbol_raw <- gene_symbol_raw[
    keep_row_qc
  ]

  gene_id_raw <- gene_id_raw[
    keep_row_qc
  ]

  gene_id_qc_raw <- gene_id_qc_raw[
    keep_row_qc
  ]

  gene_id_qc_clean <- gene_id_qc_clean[
    keep_row_qc
  ]

  gene_id_qc_is_ensembl <- gene_id_qc_is_ensembl[
    keep_row_qc
  ]

} else {

  cat(
    "No non-gene contaminated processed rows detected.\\n"
  )
}

# ----------------------------------------------------------
# 8B. Strict validation after non-gene cleanup
# ----------------------------------------------------------

coerced <- lapply(
  expr_df,
  coerce_vst_column
)

bad_counts <- vapply(
  coerced,
  function(z) {
    sum(
      z$bad_nonnumeric
    )
  },
  numeric(1)
)

missing_counts <- vapply(
  coerced,
  function(z) {
    sum(
      z$conventional_missing
    )
  },
  numeric(1)
)

coercion_audit <- data.frame(
  processed_column = colnames(expr_df),
  bad_nonnumeric = bad_counts,
  conventional_missing = missing_counts,
  stringsAsFactors = FALSE
)

write.csv(
  coercion_audit,
  file.path(
    OUT,
    "05A_VST_numeric_coercion_audit.csv"
  ),
  row.names = FALSE
)

if (
  any(
    bad_counts >
      0
  )
) {

  remaining_bad <- list()
  kk_bad <- 1

  for (
    j in which(
      bad_counts >
        0
    )
  ) {

    idx <- which(
      coerced[[j]]$bad_nonnumeric
    )

    remaining_bad[[kk_bad]] <- data.frame(
      processed_column = colnames(expr_df)[j],
      row_after_cleanup = idx,
      gene_symbol = gene_symbol_raw[
        idx
      ],
      ensembl_id = gene_id_qc_raw[
        idx
      ],
      bad_value = coerced[[j]]$raw[
        idx
      ],
      stringsAsFactors = FALSE
    )

    kk_bad <- kk_bad +
      1
  }

  remaining_bad <- do.call(
    rbind,
    remaining_bad
  )

  write.csv(
    remaining_bad,
    file.path(
      OUT,
      "05A2_REMAINING_nonnumeric_gene_values_FAILED.csv"
    ),
    row.names = FALSE
  )

  stop(
    paste0(
      "True nonnumeric values remain in gene-expression rows after safe non-gene cleanup. ",
      "No imputation/deletion was performed. See 05A2_REMAINING_nonnumeric_gene_values_FAILED.csv."
    )
  )
}

if (
  any(
    missing_counts >
      0
  )
) {

  missing_detail <- list()
  kk_miss <- 1

  for (
    j in which(
      missing_counts >
        0
    )
  ) {

    idx <- which(
      coerced[[j]]$conventional_missing
    )

    missing_detail[[kk_miss]] <- data.frame(
      processed_column = colnames(expr_df)[j],
      row_after_cleanup = idx,
      gene_symbol = gene_symbol_raw[
        idx
      ],
      ensembl_id = gene_id_qc_raw[
        idx
      ],
      stringsAsFactors = FALSE
    )

    kk_miss <- kk_miss +
      1
  }

  missing_detail <- do.call(
    rbind,
    missing_detail
  )

  write.csv(
    missing_detail,
    file.path(
      OUT,
      "05A3_REMAINING_missing_gene_values_FAILED.csv"
    ),
    row.names = FALSE
  )

  stop(
    paste0(
      "Missing VST values remain in genuine gene rows after safe cleanup. ",
      "No imputation was performed. See 05A3_REMAINING_missing_gene_values_FAILED.csv."
    )
  )
}

expr <- do.call(
  cbind,
  lapply(
    coerced,
    function(z) {
      z$numeric
    }
  )
)

colnames(expr) <- sample_map$GSM

keep_gene <- !is.na(
  gene_symbol_raw
) &
  gene_symbol_raw != ""

expr <- expr[
  keep_gene,
  ,
  drop = FALSE
]

gene_symbol_raw <- gene_symbol_raw[
  keep_gene
]

gene_id_raw <- gene_id_raw[
  keep_gene
]

# Deduplicate symbol rows by retaining the row with largest across-sample variance.
gene_symbol_up <- toupper(
  gene_symbol_raw
)

split_idx <- split(
  seq_along(
    gene_symbol_up
  ),
  gene_symbol_up
)

keep_rows <- integer(
  length(
    split_idx
  )
)

kk <- 1

for (
  idx in split_idx
) {

  if (
    length(idx) ==
      1
  ) {

    keep_rows[kk] <- idx

  } else {

    vv <- apply(
      expr[
        idx,
        ,
        drop = FALSE
      ],
      1,
      var
    )

    keep_rows[kk] <- idx[
      which.max(
        vv
      )
    ]
  }

  kk <- kk +
    1
}

expr <- expr[
  keep_rows,
  ,
  drop = FALSE
]

gene_symbol <- gene_symbol_raw[
  keep_rows
]

gene_id <- gene_id_raw[
  keep_rows
]

rownames(expr) <- gene_symbol

# Keep a unique symbol mapping table.
gene_map <- data.frame(
  gene_symbol = gene_symbol,
  source_gene_id = gene_id,
  stringsAsFactors = FALSE
)

write.csv(
  gene_map,
  file.path(
    OUT,
    "05B_gene_symbol_mapping_used.csv"
  ),
  row.names = FALSE
)

cat(
  "Final VST expression matrix:",
  nrow(expr),
  "genes x",
  ncol(expr),
  "samples\n"
)

rm(
  raw,
  expr_df,
  coerced
)

############################################################
# 9. FINAL SAMPLE METADATA IN EXPRESSION ORDER
############################################################

meta <- expected_meta[
  match(
    colnames(expr),
    expected_meta$GSM
  ),
  ,
  drop = FALSE
]

if (
  any(
    is.na(
      meta$GSM
    )
  )
) {

  stop(
    "Expression columns could not be aligned to expected metadata."
  )
}

meta$AD_num <- ifelse(
  meta$Genotype ==
    "TASTPM",
  1,
  0
)

meta$Challenge_num <- ifelse(
  meta$Challenge ==
    "KBxN",
  1,
  0
)

meta$ADxChallenge <- meta$AD_num *
  meta$Challenge_num

meta$GroupF <- factor(
  meta$Group,
  levels = c(
    "WT__Control",
    "WT__KBxN",
    "TASTPM__Control",
    "TASTPM__KBxN"
  )
)

rownames(meta) <- meta$GSM

write.csv(
  meta,
  file.path(
    OUT,
    "06_resolved_sample_metadata.csv"
  ),
  row.names = FALSE
)

cat(
  "Final design counts:\n"
)

print(
  with(
    meta,
    table(
      Challenge,
      Genotype
    )
  )
)

############################################################
# 10. PCA QC
############################################################

cat(
  "\nSTEP 6: PCA QC...\n"
)

gene_var <- apply(
  expr,
  1,
  var
)

gene_var[!is.finite(gene_var)] <- 0

top_idx <- order(
  gene_var,
  decreasing = TRUE
)[
  seq_len(
    min(
      PCA_TOP_N,
      nrow(expr)
    )
  )
]

pca <- prcomp(
  t(
    expr[
      top_idx,
      ,
      drop = FALSE
    ]
  ),
  center = TRUE,
  scale. = FALSE
)

pca_df <- data.frame(
  GSM = rownames(
    pca$x
  ),
  PC1 = pca$x[
    ,
    1
  ],
  PC2 = pca$x[
    ,
    2
  ],
  stringsAsFactors = FALSE
)

pca_df <- merge(
  pca_df,
  meta[
    ,
    c(
      "GSM",
      "Genotype",
      "Challenge",
      "Group",
      "replicate"
    )
  ],
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

pca_df <- pca_df[
  match(
    rownames(
      pca$x
    ),
    pca_df$GSM
  ),
  ,
  drop = FALSE
]

write.csv(
  pca_df,
  file.path(
    OUT,
    "07_PCA_coordinates.csv"
  ),
  row.names = FALSE
)

############################################################
# 11. 2x2 FACTORIAL DESIGN AND CONTRASTS
############################################################

X <- cbind(
  Intercept = 1,
  AD_TASTPM = meta$AD_num,
  Challenge_KBxN = meta$Challenge_num,
  ADxChallenge = meta$ADxChallenge
)

rownames(X) <- meta$GSM

CONTRASTS <- list(
  BASELINE_AD =
    c(
      0,
      1,
      0,
      0
    ),

  WT_KBxN_INDUCTION =
    c(
      0,
      0,
      1,
      0
    ),

  PRIMARY_ADxCHALLENGE =
    c(
      0,
      0,
      0,
      1
    ),

  TASTPM_KBxN_INDUCTION =
    c(
      0,
      0,
      1,
      1
    ),

  AD_EFFECT_UNDER_KBxN =
    c(
      0,
      1,
      0,
      1
    )
)

############################################################
# 12. TRANSCRIPTOME-WIDE GENE-LEVEL ENGINE
############################################################

cat(
  "\nSTEP 7: transcriptome-wide 2x2 factorial inference...\n"
)

limma_available <- FALSE

limma_available <- tryCatch(
  {
    requireNamespace(
      "limma",
      quietly = TRUE
    )
  },
  error = function(e) {
    FALSE
  }
)

analysis_engine <- if (
  limma_available
) {
  "limma_empirical_bayes_on_DESeq2_VST"
} else {
  "base_R_ordinary_least_squares_on_DESeq2_VST"
}

cat(
  "Gene-level inference engine:",
  analysis_engine,
  "\n"
)

writeLines(
  c(
    paste0(
      "Gene-level analysis engine: ",
      analysis_engine
    ),
    "Input data: GEO-provided DESeq2-VST normalized expression.",
    "DESeq2 was NOT rerun on VST data."
  ),
  file.path(
    OUT,
    "08_gene_level_analysis_engine.txt"
  )
)

make_gene_table <- function(
  contrast_name,
  estimate,
  se,
  stat,
  p,
  df
) {

  q <- bh(p)

  ci_mult <- ifelse(
    is.finite(df),
    qt(
      0.975,
      df = df
    ),
    1.96
  )

  data.frame(
    gene_symbol = rownames(expr),
    contrast = contrast_name,
    estimate = estimate,
    SE = se,
    statistic = stat,
    df = df,
    P = p,
    BH_FDR = q,
    CI_low = estimate -
      ci_mult *
        se,
    CI_high = estimate +
      ci_mult *
        se,
    stringsAsFactors = FALSE
  )
}

gene_results <- list()

if (
  limma_available
) {

  fit0 <- limma::lmFit(
    expr,
    X
  )

  Cmat <- do.call(
    cbind,
    CONTRASTS
  )

  rownames(Cmat) <- colnames(X)

  fitc <- limma::contrasts.fit(
    fit0,
    Cmat
  )

  fitc <- limma::eBayes(
    fitc
  )

  for (
    cn in colnames(
      Cmat
    )
  ) {

    est <- fitc$coefficients[
      ,
      cn
    ]

    # posterior standard error
    se <- fitc$stdev.unscaled[
      ,
      cn
    ] *
      sqrt(
        fitc$s2.post
      )

    stat <- fitc$t[
      ,
      cn
    ]

    p <- fitc$p.value[
      ,
      cn
    ]

    df <- fitc$df.total

    gene_results[[cn]] <- make_gene_table(
      cn,
      est,
      se,
      stat,
      p,
      df
    )
  }

} else {

  Y <- t(
    expr
  )

  XtX_inv <- solve(
    crossprod(
      X
    )
  )

  B <- XtX_inv %*%
    crossprod(
      X,
      Y
    )

  residual <- Y -
    X %*%
      B

  df_resid <- nrow(X) -
    ncol(X)

  sigma2 <- colSums(
    residual^2
  ) /
    df_resid

  for (
    cn in names(
      CONTRASTS
    )
  ) {

    cvec <- CONTRASTS[[cn]]

    est <- as.numeric(
      crossprod(
        cvec,
        B
      )
    )

    cvar <- as.numeric(
      t(cvec) %*%
        XtX_inv %*%
        cvec
    )

    se <- sqrt(
      sigma2 *
        cvar
    )

    stat <- est /
      se

    p <- 2 *
      pt(
        -abs(
          stat
        ),
        df = df_resid
      )

    gene_results[[cn]] <- make_gene_table(
      cn,
      est,
      se,
      stat,
      p,
      rep(
        df_resid,
        length(est)
      )
    )
  }
}

GENE_FILE_NAMES <- c(
  BASELINE_AD =
    "09_GENELEVEL_baseline_TASTPM_vs_WT_Control.csv",

  WT_KBxN_INDUCTION =
    "10_GENELEVEL_WT_KBxN_vs_Control.csv",

  PRIMARY_ADxCHALLENGE =
    "11_PRIMARY_GENELEVEL_ADxChallenge_interaction.csv",

  TASTPM_KBxN_INDUCTION =
    "12_GENELEVEL_TASTPM_KBxN_vs_Control.csv",

  AD_EFFECT_UNDER_KBxN =
    "13_GENELEVEL_TASTPM_vs_WT_under_KBxN.csv"
)

for (
  cn in names(
    GENE_FILE_NAMES
  )
) {

  z <- gene_results[[cn]]

  z <- z[
    order(
      z$BH_FDR,
      z$P
    ),
    ,
    drop = FALSE
  ]

  write.csv(
    z,
    file.path(
      OUT,
      GENE_FILE_NAMES[[cn]]
    ),
    row.names = FALSE
  )
}

gene_summary <- data.frame(
  contrast = names(
    GENE_FILE_NAMES
  ),
  n_BH_FDR_lt_0.05 = vapply(
    names(
      GENE_FILE_NAMES
    ),
    function(cn) {
      sum(
        gene_results[[cn]]$BH_FDR <
          0.05,
        na.rm = TRUE
      )
    },
    numeric(1)
  ),
  n_positive_BH_FDR_lt_0.05 = vapply(
    names(
      GENE_FILE_NAMES
    ),
    function(cn) {
      z <- gene_results[[cn]]
      sum(
        z$BH_FDR <
          0.05 &
          z$estimate >
            0,
        na.rm = TRUE
      )
    },
    numeric(1)
  ),
  n_negative_BH_FDR_lt_0.05 = vapply(
    names(
      GENE_FILE_NAMES
    ),
    function(cn) {
      z <- gene_results[[cn]]
      sum(
        z$BH_FDR <
          0.05 &
          z$estimate <
            0,
        na.rm = TRUE
      )
    },
    numeric(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  gene_summary,
  file.path(
    OUT,
    "14_gene_level_contrast_summary.csv"
  ),
  row.names = FALSE
)

cat(
  "Gene-level contrast summary:\n"
)

print(
  gene_summary
)

############################################################
# 13. FROZEN MODULE PROJECTION
############################################################

cat(
  "\nSTEP 8: projecting the seven frozen programmes...\n"
)

expr_symbols_up <- toupper(
  rownames(
    expr
  )
)

module_scores <- data.frame(
  GSM = colnames(
    expr
  ),
  stringsAsFactors = FALSE
)

coverage_list <- list()

for (
  m in names(
    modules
  )
) {

  requested <- modules[[m]]

  idx <- match(
    toupper(
      requested
    ),
    expr_symbols_up
  )

  matched <- !is.na(
    idx
  )

  coverage_list[[m]] <- data.frame(
    module = m,
    requested_gene = requested,
    matched = matched,
    matched_expression_symbol = ifelse(
      matched,
      rownames(expr)[
        idx[
          matched
        ]
      ],
      NA_character_
    ),
    stringsAsFactors = FALSE
  )

  idx <- idx[
    matched
  ]

  if (
    length(idx) <
      2
  ) {

    stop(
      paste0(
        "Frozen module ",
        m,
        " matched fewer than 2 genes."
      )
    )
  }

  mm <- expr[
    idx,
    ,
    drop = FALSE
  ]

  gene_sd <- apply(
    mm,
    1,
    sd
  )

  mm <- mm[
    is.finite(
      gene_sd
    ) &
      gene_sd >
        0,
    ,
    drop = FALSE
  ]

  zz <- t(
    scale(
      t(
        mm
      )
    )
  )

  zz[
    !is.finite(
      zz
    )
  ] <- NA_real_

  module_scores[[m]] <- colMeans(
    zz,
    na.rm = TRUE
  )

  cat(
    m,
    "matched genes:",
    sum(matched),
    "/",
    length(
      requested
    ),
    "\n"
  )
}

coverage_df <- do.call(
  rbind,
  coverage_list
)

write.csv(
  coverage_df,
  file.path(
    OUT,
    "15_frozen_module_gene_coverage.csv"
  ),
  row.names = FALSE
)

module_scores <- merge(
  module_scores,
  meta[
    ,
    c(
      "GSM",
      "Genotype",
      "Challenge",
      "Group",
      "replicate",
      "AD_num",
      "Challenge_num",
      "ADxChallenge"
    )
  ],
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

module_scores <- module_scores[
  match(
    colnames(expr),
    module_scores$GSM
  ),
  ,
  drop = FALSE
]

write.csv(
  module_scores,
  file.path(
    OUT,
    "16_frozen_module_sample_scores.csv"
  ),
  row.names = FALSE
)

############################################################
# 14. MODULE-LEVEL FORMAL CONTRASTS
############################################################

cat(
  "\nSTEP 9: module-level 2x2 factorial contrasts...\n"
)

contrast_ols <- function(
  y,
  X,
  cvec
) {

  fit <- lm.fit(
    x = X,
    y = y
  )

  beta <- fit$coefficients

  resid <- fit$residuals

  df <- nrow(X) -
    ncol(X)

  sigma2 <- sum(
    resid^2
  ) /
    df

  XtX_inv <- solve(
    crossprod(
      X
    )
  )

  est <- sum(
    cvec *
      beta
  )

  se <- sqrt(
    sigma2 *
      as.numeric(
        t(cvec) %*%
          XtX_inv %*%
          cvec
      )
  )

  tval <- est /
    se

  p <- 2 *
    pt(
      -abs(
        tval
      ),
      df = df
    )

  qcrit <- qt(
    0.975,
    df
  )

  data.frame(
    estimate = est,
    SE = se,
    df = df,
    t = tval,
    P = p,
    CI_low = est -
      qcrit *
        se,
    CI_high = est +
      qcrit *
        se,
    stringsAsFactors = FALSE
  )
}

module_contrast_list <- list()
ii <- 1

for (
  m in names(
    modules
  )
) {

  y <- module_scores[[m]]

  for (
    cn in names(
      CONTRASTS
    )
  ) {

    rr <- contrast_ols(
      y,
      X,
      CONTRASTS[[cn]]
    )

    module_contrast_list[[ii]] <- data.frame(
      module = m,
      module_label = MODULE_LABEL[[m]],
      contrast = cn,
      rr,
      stringsAsFactors = FALSE
    )

    ii <- ii +
      1
  }
}

module_contrasts <- do.call(
  rbind,
  module_contrast_list
)

module_contrasts$BH_FDR_7modules_within_contrast <-
  NA_real_

for (
  cn in names(
    CONTRASTS
  )
) {

  idx <- which(
    module_contrasts$contrast ==
      cn
  )

  module_contrasts$BH_FDR_7modules_within_contrast[
    idx
  ] <- bh(
    module_contrasts$P[
      idx
    ]
  )
}

write.csv(
  module_contrasts,
  file.path(
    OUT,
    "17_ALL_frozen_module_formal_contrasts.csv"
  ),
  row.names = FALSE
)

module_primary <- module_contrasts[
  module_contrasts$contrast ==
    "PRIMARY_ADxCHALLENGE",
  ,
  drop = FALSE
]

write.csv(
  module_primary,
  file.path(
    OUT,
    "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv"
  ),
  row.names = FALSE
)

module_wt_induction <- module_contrasts[
  module_contrasts$contrast ==
    "WT_KBxN_INDUCTION",
  ,
  drop = FALSE
]

write.csv(
  module_wt_induction,
  file.path(
    OUT,
    "19_CONTEXT_WT_KBxN_induction_frozen_modules.csv"
  ),
  row.names = FALSE
)

module_baseline <- module_contrasts[
  module_contrasts$contrast ==
    "BASELINE_AD",
  ,
  drop = FALSE
]

write.csv(
  module_baseline,
  file.path(
    OUT,
    "20_BASELINE_TASTPM_vs_WT_frozen_modules.csv"
  ),
  row.names = FALSE
)

module_tastpm_induction <- module_contrasts[
  module_contrasts$contrast ==
    "TASTPM_KBxN_INDUCTION",
  ,
  drop = FALSE
]

write.csv(
  module_tastpm_induction,
  file.path(
    OUT,
    "21_TASTPM_KBxN_induction_frozen_modules.csv"
  ),
  row.names = FALSE
)

module_disease_under_kbxn <- module_contrasts[
  module_contrasts$contrast ==
    "AD_EFFECT_UNDER_KBxN",
  ,
  drop = FALSE
]

write.csv(
  module_disease_under_kbxn,
  file.path(
    OUT,
    "22_TASTPM_vs_WT_under_KBxN_frozen_modules.csv"
  ),
  row.names = FALSE
)

############################################################
# 15. MODULE GROUP SUMMARY
############################################################

module_group_summary_list <- list()
ii <- 1

for (
  m in names(
    modules
  )
) {

  for (
    geno in c(
      "WT",
      "TASTPM"
    )
  ) {

    for (
      chall in c(
        "Control",
        "KBxN"
      )
    ) {

      vals <- module_scores[
        module_scores$Genotype ==
          geno &
          module_scores$Challenge ==
            chall,
        m
      ]

      module_group_summary_list[[ii]] <- data.frame(
        module = m,
        module_label = MODULE_LABEL[[m]],
        Genotype = geno,
        Challenge = chall,
        mean_score = mean(
          vals
        ),
        sd_score = sd(
          vals
        ),
        se_score = sd(
          vals
        ) /
          sqrt(
            length(
              vals
            )
          ),
        n = length(
          vals
        ),
        stringsAsFactors = FALSE
      )

      ii <- ii +
        1
    }
  }
}

module_group_summary <- do.call(
  rbind,
  module_group_summary_list
)

write.csv(
  module_group_summary,
  file.path(
    OUT,
    "23_frozen_module_group_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 16. DISEASE-BACKGROUND ROUTING PROFILE
############################################################

cat(
  "\nSTEP 10: building disease-background routing profile...\n"
)

routing_profile <- data.frame(
  module = names(
    modules
  ),
  module_label = unname(
    MODULE_LABEL[
      names(
        modules
      )
    ]
  ),
  stringsAsFactors = FALSE
)

get_mod <- function(
  m,
  contrast_name,
  col
) {

  z <- module_contrasts[
    module_contrasts$module ==
      m &
      module_contrasts$contrast ==
        contrast_name,
    ,
    drop = FALSE
  ]

  z[[col]][1]
}

routing_profile$WT_KBxN_induction <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "WT_KBxN_INDUCTION",
      "estimate"
    )
  },
  numeric(1)
)

routing_profile$TASTPM_KBxN_induction <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "TASTPM_KBxN_INDUCTION",
      "estimate"
    )
  },
  numeric(1)
)

routing_profile$ADxChallenge_interaction <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "PRIMARY_ADxCHALLENGE",
      "estimate"
    )
  },
  numeric(1)
)

routing_profile$interaction_P <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "PRIMARY_ADxCHALLENGE",
      "P"
    )
  },
  numeric(1)
)

routing_profile$interaction_BH_FDR <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "PRIMARY_ADxCHALLENGE",
      "BH_FDR_7modules_within_contrast"
    )
  },
  numeric(1)
)

routing_profile$baseline_TASTPM_vs_WT <- vapply(
  routing_profile$module,
  function(m) {
    get_mod(
      m,
      "BASELINE_AD",
      "estimate"
    )
  },
  numeric(1)
)

routing_profile$response_magnitude_WT <- abs(
  routing_profile$WT_KBxN_induction
)

routing_profile$response_magnitude_TASTPM <- abs(
  routing_profile$TASTPM_KBxN_induction
)

routing_profile$response_magnitude_ratio_TASTPM_over_WT <-
  routing_profile$response_magnitude_TASTPM /
    pmax(
      routing_profile$response_magnitude_WT,
      1e-8
    )

routing_profile$opposite_direction <- sign(
  routing_profile$WT_KBxN_induction
) !=
  sign(
    routing_profile$TASTPM_KBxN_induction
)

write.csv(
  routing_profile,
  file.path(
    OUT,
    "24_PRIMARY_disease_background_routing_profile.csv"
  ),
  row.names = FALSE
)

routing_cor <- suppressWarnings(
  cor.test(
    routing_profile$WT_KBxN_induction,
    routing_profile$TASTPM_KBxN_induction,
    method = "spearman",
    exact = FALSE
  )
)

routing_concordance <- data.frame(
  n_modules = nrow(
    routing_profile
  ),
  Spearman_rho = unname(
    routing_cor$estimate
  ),
  P = routing_cor$p.value,
  n_opposite_direction = sum(
    routing_profile$opposite_direction
  ),
  proportion_opposite_direction = mean(
    routing_profile$opposite_direction
  ),
  stringsAsFactors = FALSE
)

write.csv(
  routing_concordance,
  file.path(
    OUT,
    "25_module_response_vector_concordance.csv"
  ),
  row.names = FALSE
)

############################################################
# 17. TARGETED GAL3 / TLR4 / MICROGLIAL BRIDGE
############################################################

cat(
  "\nSTEP 11: targeted bridge analysis...\n"
)

TARGET_GENES <- c(
  "Lgals3",
  "Tlr4",
  "P2ry12",
  "Nlrp3",
  "Trem2",
  "Tyrobp"
)

target_present <- TARGET_GENES[
  toupper(
    TARGET_GENES
  ) %in%
    toupper(
      rownames(
        expr
      )
    )
]

target_missing <- setdiff(
  TARGET_GENES,
  target_present
)

bridge_audit <- data.frame(
  requested_gene = TARGET_GENES,
  present = toupper(
    TARGET_GENES
  ) %in%
    toupper(
      rownames(
        expr
      )
    ),
  stringsAsFactors = FALSE
)

write.csv(
  bridge_audit,
  file.path(
    OUT,
    "26_targeted_bridge_gene_audit.csv"
  ),
  row.names = FALSE
)

if (
  length(
    target_missing
  ) >
    0
) {

  cat(
    "Targeted genes not found:",
    paste(
      target_missing,
      collapse = ", "
    ),
    "\n"
  )
}

bridge_list <- list()
ii <- 1

for (
  cn in names(
    CONTRASTS
  )
) {

  z <- gene_results[[cn]]

  for (
    g in target_present
  ) {

    hit <- which(
      toupper(
        z$gene_symbol
      ) ==
        toupper(
          g
        )
    )

    if (
      length(
        hit
      ) ==
        1
    ) {

      rr <- z[
        hit,
        ,
        drop = FALSE
      ]

      bridge_list[[ii]] <- data.frame(
        gene_symbol = g,
        contrast = cn,
        estimate = rr$estimate,
        SE = rr$SE,
        statistic = rr$statistic,
        df = rr$df,
        P = rr$P,
        genomewide_BH_FDR = rr$BH_FDR,
        CI_low = rr$CI_low,
        CI_high = rr$CI_high,
        stringsAsFactors = FALSE
      )

      ii <- ii +
        1
    }
  }
}

bridge <- do.call(
  rbind,
  bridge_list
)

bridge$BH_FDR_within_contrast_across_target_genes <-
  NA_real_

for (
  cn in unique(
    bridge$contrast
  )
) {

  idx <- which(
    bridge$contrast ==
      cn
  )

  bridge$BH_FDR_within_contrast_across_target_genes[
    idx
  ] <- bh(
    bridge$P[
      idx
    ]
  )
}

bridge$BH_FDR_global_targeted_family <- bh(
  bridge$P
)

write.csv(
  bridge,
  file.path(
    OUT,
    "27_FORMAL_targeted_Lgals3_Tlr4_P2ry12_bridge_analysis.csv"
  ),
  row.names = FALSE
)

# Group-level VST expression summary for bridge genes.
bridge_group_list <- list()
ii <- 1

for (
  g in target_present
) {

  row_idx <- which(
    toupper(
      rownames(
        expr
      )
    ) ==
      toupper(
        g
      )
  )[1]

  for (
    geno in c(
      "WT",
      "TASTPM"
    )
  ) {

    for (
      chall in c(
        "Control",
        "KBxN"
      )
    ) {

      idx <- meta$Genotype ==
        geno &
        meta$Challenge ==
          chall

      vals <- expr[
        row_idx,
        idx
      ]

      bridge_group_list[[ii]] <- data.frame(
        gene_symbol = g,
        Genotype = geno,
        Challenge = chall,
        mean_VST = mean(
          vals
        ),
        sd_VST = sd(
          vals
        ),
        se_VST = sd(
          vals
        ) /
          sqrt(
            length(vals)
          ),
        n = length(
          vals
        ),
        stringsAsFactors = FALSE
      )

      ii <- ii +
        1
    }
  }
}

bridge_group_summary <- do.call(
  rbind,
  bridge_group_list
)

write.csv(
  bridge_group_summary,
  file.path(
    OUT,
    "28_targeted_bridge_VST_group_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 18. PRELIMINARY RESULT5 MAIN FIGURE
############################################################

cat(
  "\nSTEP 12: preliminary Result5 figure...\n"
)

COL_BLUE <- "#356B8C"
COL_RED <- "#B44949"
COL_GREEN <- "#5E8E83"
COL_GRAY <- "#8A8A8A"
COL_LIGHT <- "#ECECEC"
COL_DARK <- "#222222"

module_order <- names(
  modules
)

module_y <- rev(
  seq_along(
    module_order
  )
)

draw_preliminary <- function() {

  par(
    family = "sans",
    oma = c(
      0.5,
      0.5,
      1.0,
      0.5
    )
  )

  layout(
    matrix(
      1:4,
      nrow = 2,
      byrow = TRUE
    )
  )

  # Panel A — design
  par(
    mar = c(
      1.2,
      1.0,
      2.5,
      1.0
    )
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
    ylab = ""
  )

  mtext(
    "A",
    side = 3,
    line = 0.2,
    adj = -0.05,
    cex = 1.4,
    font = 2
  )

  title(
    "Disease-background routing design",
    adj = 0,
    cex.main = 1.0
  )

  rect(
    0.05,
    0.63,
    0.28,
    0.82,
    col = "#F7F7F7",
    border = COL_GRAY
  )

  text(
    0.165,
    0.75,
    "6-month microglia",
    font = 2,
    cex = 0.78
  )

  text(
    0.165,
    0.69,
    "dorsal lumbar spinal cord",
    cex = 0.58,
    col = COL_GRAY
  )

  arrows(
    0.29,
    0.725,
    0.39,
    0.725,
    length = 0.07
  )

  rect(
    0.40,
    0.58,
    0.62,
    0.86,
    col = "#F8F8F8",
    border = COL_GRAY
  )

  text(
    0.51,
    0.78,
    "WT",
    font = 2
  )

  text(
    0.51,
    0.66,
    "TASTPM",
    font = 2
  )

  arrows(
    0.63,
    0.725,
    0.71,
    0.725,
    length = 0.07
  )

  rect(
    0.72,
    0.58,
    0.95,
    0.86,
    col = "#F8F8F8",
    border = COL_GRAY
  )

  text(
    0.835,
    0.78,
    "Control",
    font = 2
  )

  text(
    0.835,
    0.66,
    "K/BxN",
    font = 2
  )

  text(
    0.835,
    0.60,
    "serum transfer",
    cex = 0.57,
    col = COL_GRAY
  )

  rect(
    0.15,
    0.22,
    0.85,
    0.42,
    col = "#EDF3F6",
    border = "#8EA5B2"
  )

  text(
    0.50,
    0.34,
    "Primary: AD x inflammatory challenge",
    font = 2,
    col = COL_BLUE,
    cex = 0.82
  )

  text(
    0.50,
    0.27,
    "7 frozen programmes + targeted Gal3/TLR4 bridge",
    cex = 0.62,
    col = COL_GRAY
  )

  # Panel B — module interaction forest
  par(
    mar = c(
      4.5,
      8.5,
      2.5,
      1.0
    )
  )

  z <- module_primary

  xr <- range(
    c(
      z$CI_low,
      z$CI_high,
      0
    ),
    finite = TRUE
  )

  plot(
    NA,
    xlim = xr,
    ylim = c(
      0.5,
      length(
        module_order
      ) +
        0.5
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "Primary AD x challenge effects"
  )

  mtext(
    "B",
    side = 3,
    line = 0.2,
    adj = -0.05,
    cex = 1.4,
    font = 2
  )

  abline(
    v = 0,
    lty = 2,
    col = "#BBBBBB"
  )

  for (
    i in seq_along(
      module_order
    )
  ) {

    m <- module_order[i]

    rr <- z[
      z$module ==
        m,
      ,
      drop = FALSE
    ]

    y <- module_y[i]

    segments(
      rr$CI_low,
      y,
      rr$CI_high,
      y,
      col = COL_BLUE,
      lwd = 1.4
    )

    sig <- rr$BH_FDR_7modules_within_contrast <
      0.05

    points(
      rr$estimate,
      y,
      pch = 21,
      bg = if (
        sig
      ) {
        COL_BLUE
      } else {
        "white"
      },
      col = COL_BLUE,
      cex = 1.0
    )

    text(
      xr[1],
      y,
      MODULE_LABEL[[m]],
      adj = c(
        1.05,
        0.5
      ),
      xpd = NA,
      cex = 0.65
    )
  }

  axis(
    1,
    cex.axis = 0.65
  )

  mtext(
    "interaction effect (TASTPM response - WT response)",
    side = 1,
    line = 2.5,
    cex = 0.70
  )

  # Panel C — routing map
  par(
    mar = c(
      5.0,
      5.0,
      2.5,
      1.0
    )
  )

  x <- routing_profile$WT_KBxN_induction
  y <- routing_profile$TASTPM_KBxN_induction

  lim <- range(
    c(
      x,
      y,
      0
    ),
    finite = TRUE
  )

  pad <- diff(
    lim
  ) *
    0.08

  lim <- lim +
    c(
      -pad,
      pad
    )

  plot(
    x,
    y,
    xlim = lim,
    ylim = lim,
    pch = 21,
    bg = ifelse(
      routing_profile$interaction_BH_FDR <
        0.05,
      COL_RED,
      COL_GREEN
    ),
    col = COL_DARK,
    xlab = "WT inflammatory response",
    ylab = "TASTPM inflammatory response",
    main = "Inflammatory response routing",
    cex = 1.15
  )

  mtext(
    "C",
    side = 3,
    line = 0.2,
    adj = -0.12,
    cex = 1.4,
    font = 2
  )

  abline(
    a = 0,
    b = 1,
    lty = 2,
    col = "#AAAAAA"
  )

  abline(
    h = 0,
    v = 0,
    col = "#E0E0E0"
  )

  text(
    x,
    y,
    labels = routing_profile$module_label,
    pos = 4,
    cex = 0.50
  )

  # Panel D — targeted bridge interactions
  par(
    mar = c(
      4.8,
      7.0,
      2.5,
      1.0
    )
  )

  bz <- bridge[
    bridge$contrast ==
      "PRIMARY_ADxCHALLENGE",
    ,
    drop = FALSE
  ]

  if (
    nrow(bz) >
      0
  ) {

    bz <- bz[
      match(
        target_present,
        bz$gene_symbol
      ),
      ,
      drop = FALSE
    ]

    bz <- bz[
      !is.na(
        bz$gene_symbol
      ),
      ,
      drop = FALSE
    ]

    yr <- rev(
      seq_len(
        nrow(
          bz
        )
      )
    )

    xr <- range(
      c(
        bz$CI_low,
        bz$CI_high,
        0
      ),
      finite = TRUE
    )

    plot(
      NA,
      xlim = xr,
      ylim = c(
        0.5,
        nrow(
          bz
        ) +
          0.5
      ),
      axes = FALSE,
      xlab = "",
      ylab = "",
      main = "Targeted Gal3/TLR4 bridge"
    )

    mtext(
      "D",
      side = 3,
      line = 0.2,
      adj = -0.05,
      cex = 1.4,
      font = 2
    )

    abline(
      v = 0,
      lty = 2,
      col = "#BBBBBB"
    )

    for (
      i in seq_len(
        nrow(
          bz
        )
      )
    ) {

      segments(
        bz$CI_low[i],
        yr[i],
        bz$CI_high[i],
        yr[i],
        col = COL_RED,
        lwd = 1.4
      )

      sig <- bz$BH_FDR_within_contrast_across_target_genes[i] <
        0.05

      points(
        bz$estimate[i],
        yr[i],
        pch = 21,
        bg = if (
          sig
        ) {
          COL_RED
        } else {
          "white"
        },
        col = COL_RED,
        cex = 1.0
      )

      text(
        xr[1],
        yr[i],
        bz$gene_symbol[i],
        adj = c(
          1.05,
          0.5
        ),
        xpd = NA,
        cex = 0.70
      )
    }

    axis(
      1,
      cex.axis = 0.65
    )

    mtext(
      "AD x challenge interaction",
      side = 1,
      line = 2.4,
      cex = 0.70
    )
  }

  mtext(
    "Result5: AD background-dependent inflammatory routing of the Gal3-associated microglial state",
    outer = TRUE,
    side = 3,
    line = -0.1,
    cex = 1.0,
    font = 2
  )
}

pdf(
  file.path(
    OUT,
    "Result5_disease_background_routing_preliminary.pdf"
  ),
  width = 12,
  height = 9,
  useDingbats = FALSE
)

draw_preliminary()
dev.off()

png(
  file.path(
    OUT,
    "Result5_disease_background_routing_preliminary.png"
  ),
  width = 12,
  height = 9,
  units = "in",
  res = 300
)

draw_preliminary()
dev.off()

############################################################
# 19. FREEZE NOTES / MANIFEST
############################################################

freeze_notes <- c(
  "SCI3 Result5 GSE213157 disease-background routing v1.0.1",
  "",
  "DATA:",
  "GEO processed supplementary matrix contains DESeq2-VST normalized values.",
  "The script does NOT rerun DESeq2 on VST data.",
  "Embedded non-gene processed rows are removed only if they simultaneously fail the Ensembl-gene check and contain true nonnumeric sample tokens; genuine gene rows are never imputed.",
  paste0(
    "Gene-level inference engine used: ",
    analysis_engine
  ),
  "",
  "DESIGN:",
  "WT Control n=3",
  "WT K/BxN n=4",
  "TASTPM Control n=3",
  "TASTPM K/BxN n=4",
  "",
  "PRIMARY:",
  "(TASTPM_KBxN - TASTPM_Control) - (WT_KBxN - WT_Control)",
  "This is the formal disease-background x inflammatory-challenge interaction.",
  "",
  "SECONDARY:",
  "WT K/BxN induction",
  "baseline TASTPM vs WT shift",
  "TASTPM K/BxN induction",
  "TASTPM vs WT under K/BxN",
  "targeted Lgals3/Tlr4/P2ry12/Nlrp3/Trem2/Tyrobp bridge",
  "module response-vector concordance / routing map",
  "",
  "FROZEN PROGRAMMES:",
  paste(
    names(
      modules
    ),
    collapse = "; "
  ),
  "",
  "INTERPRETATION:",
  "A significant AD x challenge interaction means that chronic AD background changes the transcriptional response to the same inflammatory challenge.",
  "It does not establish a direct Gal3-receptor binding mechanism.",
  "Results should be framed as disease-background-dependent routing of a frozen Gal3-associated microglial programme family.",
  "",
  paste0(
    "Output directory: ",
    OUT
  )
)

writeLines(
  freeze_notes,
  file.path(
    OUT,
    "RESULT5_ANALYSIS_FREEZE_NOTES_v1.0.1.txt"
  )
)

manifest <- c(
  "SCI3 Result5 GSE213157 v1.0 output manifest",
  "",
  "METADATA / AUDIT",
  "01_expected_GEO_metadata.csv",
  "02_SOFT_metadata_verification.csv",
  "03A_processed_column_audit.csv",
  "03B_processed_sample_column_map.csv",
  "04_gene_annotation_column_audit.csv",
  "05A_VST_numeric_coercion_audit.csv",
  "05A1_removed_non_gene_processed_rows.csv (created only when applicable)",
  "05A2_REMAINING_nonnumeric_gene_values_FAILED.csv (created only on failure)",
  "05A3_REMAINING_missing_gene_values_FAILED.csv (created only on failure)",
  "05B_gene_symbol_mapping_used.csv",
  "06_resolved_sample_metadata.csv",
  "07_PCA_coordinates.csv",
  "08_gene_level_analysis_engine.txt",
  "",
  "GENE-LEVEL",
  "09_GENELEVEL_baseline_TASTPM_vs_WT_Control.csv",
  "10_GENELEVEL_WT_KBxN_vs_Control.csv",
  "11_PRIMARY_GENELEVEL_ADxChallenge_interaction.csv",
  "12_GENELEVEL_TASTPM_KBxN_vs_Control.csv",
  "13_GENELEVEL_TASTPM_vs_WT_under_KBxN.csv",
  "14_gene_level_contrast_summary.csv",
  "",
  "FROZEN MODULES",
  "15_frozen_module_gene_coverage.csv",
  "16_frozen_module_sample_scores.csv",
  "17_ALL_frozen_module_formal_contrasts.csv",
  "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv",
  "19_CONTEXT_WT_KBxN_induction_frozen_modules.csv",
  "20_BASELINE_TASTPM_vs_WT_frozen_modules.csv",
  "21_TASTPM_KBxN_induction_frozen_modules.csv",
  "22_TASTPM_vs_WT_under_KBxN_frozen_modules.csv",
  "23_frozen_module_group_summary.csv",
  "24_PRIMARY_disease_background_routing_profile.csv",
  "25_module_response_vector_concordance.csv",
  "",
  "TARGETED BRIDGE",
  "26_targeted_bridge_gene_audit.csv",
  "27_FORMAL_targeted_Lgals3_Tlr4_P2ry12_bridge_analysis.csv",
  "28_targeted_bridge_VST_group_summary.csv",
  "",
  "PRELIMINARY FIGURE",
  "Result5_disease_background_routing_preliminary.pdf",
  "Result5_disease_background_routing_preliminary.png",
  "",
  "FREEZE",
  "RESULT5_ANALYSIS_FREEZE_NOTES_v1.0.1.txt",
  "",
  paste0(
    "Output directory: ",
    OUT
  )
)

writeLines(
  manifest,
  file.path(
    OUT,
    "RESULT5_OUTPUT_MANIFEST_v1.0.1.txt"
  )
)

############################################################
# 20. FINAL CONSOLE SUMMARY
############################################################

cat(
  "\n============================================================\n"
)

cat(
  "SCI3 Result5 GSE213157 disease-background routing v1.0.1 COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "Gene-level engine:\n  ",
  analysis_engine,
  "\n"
)

cat(
  "Key files:\n"
)

cat(
  "  06_resolved_sample_metadata.csv\n"
)

cat(
  "  11_PRIMARY_GENELEVEL_ADxChallenge_interaction.csv\n"
)

cat(
  "  14_gene_level_contrast_summary.csv\n"
)

cat(
  "  18_PRIMARY_frozen_module_ADxChallenge_interaction.csv\n"
)

cat(
  "  19_CONTEXT_WT_KBxN_induction_frozen_modules.csv\n"
)

cat(
  "  20_BASELINE_TASTPM_vs_WT_frozen_modules.csv\n"
)

cat(
  "  21_TASTPM_KBxN_induction_frozen_modules.csv\n"
)

cat(
  "  24_PRIMARY_disease_background_routing_profile.csv\n"
)

cat(
  "  27_FORMAL_targeted_Lgals3_Tlr4_P2ry12_bridge_analysis.csv\n"
)

cat(
  "\nOutput directory:\n ",
  OUT,
  "\n"
)

cat(
  "============================================================\n"
)




