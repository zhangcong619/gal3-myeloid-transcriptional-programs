############################################################
# SCI3_Result4_GSE316055_ReceptorRouting_pipeline_v1.1.0_FOUR_ANALYSES.R
#
# SCI3 RESULT 4
# TREM2-TYROBP receptor-context routing of the Gal3-responsive
# DAM-lysosomal microglial programme
#
# DATASET
#   GSE316055
#
# LOCAL FILES
#   E:/AD3/Result 4/GSE316055_family.soft.gz
#   E:/AD3/Result 4/GSE316055_series_matrix.txt.gz
#   E:/AD3/Result 4/GSE316055_STARcounts.txt.gz
#
# VERIFIED GEO DESIGN
#   72 primary-microglia RNA-seq samples
#   3 genotypes:
#       WT
#       Trem2KO
#       TyrobpKO
#   4 conditions:
#       Control
#       LPS
#       A11OC  = mixed A11/OC amyloid-beta preparation
#       OC     = OC-only amyloid-beta preparation
#   n = 6 per genotype-condition cell
#
# UPDATED RESULT4 BIOLOGICAL QUESTION
#   Does TREM2-TYROBP provide a stimulus-dependent execution/routing
#   context for the Galectin-3-responsive DAM-lysosomal programme,
#   whereas LAG3 acts primarily as a stage-dependent modifier?
#
# FROZEN INFERENCE HIERARCHY
#
#   PRIMARY:
#     Trem2KO x A11OC interaction
#
#   PATHWAY-INTERNAL VALIDATION:
#     TyrobpKO x A11OC interaction
#
#   SECONDARY / SPECIFICITY:
#     Trem2KO x LPS
#     TyrobpKO x LPS
#     Trem2KO x OC
#     TyrobpKO x OC
#
#   CONTEXT:
#     WT A11OC vs WT Control
#     WT LPS   vs WT Control
#     WT OC    vs WT Control
#
# FROZEN MODULES
#   DAM_canonical
#   DAM_effector
#   TREM2_TYROBP_SYK
#   Cathepsin_LMP
#   NLRP3_inflammasome
#   Homeostatic_Microglia
#   TLR4_MyD88_NFkB
#
# IMPORTANT
#   - Raw STAR counts are used for DESeq2 inference.
#   - Modules are NOT re-selected from GSE316055.
#   - Module scoring uses gene-wise z-scored VST expression followed
#     by the mean across matched frozen genes.
#   - Module interaction statistics use the 12-cell balanced design.
#   - "Attenuation fraction" is descriptive only and is not used
#     for inferential significance.
#   - No claim of direct Gal3-TREM2 binding is made by this analysis.
#
# SOFTWARE STRATEGY
#   Base R + DESeq2.
#   AnnotationDbi/org.Mm.eg.db are used only if Ensembl-to-symbol
#   conversion is needed and those packages are already installed.
#   No ggplot2/dplyr/pheatmap/GSVA required.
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
# 0. PATHS AND ANALYSIS CONSTANTS
############################################################

BASE <- gal3_path("E:/AD3/Result 4")

COUNTS_FILE <- file.path(
  BASE,
  "GSE316055_STARcounts.txt.gz"
)

SOFT_FILE <- file.path(
  BASE,
  "GSE316055_family.soft.gz"
)

SERIES_MATRIX_FILE <- file.path(
  BASE,
  "GSE316055_series_matrix.txt.gz"
)

FROZEN_DIR <- gal3_path("E:/AD3/SCI3_Frozen_External_GeneSets_v1")

OUT <- file.path(
  BASE,
  "SCI3_Result4_GSE316055_v1.1.0_output"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

MIN_TOTAL_COUNT <- 10
PCA_TOP_N <- 1000
EXPECTED_N_SAMPLES <- 72
ALLOW_GEO_ORDER_FALLBACK <- TRUE

cat("============================================================\n")
cat("SCI3 Result4 — GSE316055 receptor-routing pipeline v1.1.0 FOUR-ANALYSES\n")
cat("============================================================\n")
cat("Counts:\n", COUNTS_FILE, "\n")
cat("SOFT:\n", SOFT_FILE, "\n")
cat("Frozen modules:\n", FROZEN_DIR, "\n")
cat("Output:\n", OUT, "\n\n")

required_files <- c(
  COUNTS_FILE,
  SOFT_FILE
)

if (any(!file.exists(required_files))) {

  cat("Missing required files:\n")
  print(
    required_files[
      !file.exists(required_files)
    ]
  )

  stop("Required Result4 input file(s) are missing.")
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 is required.")
}

suppressPackageStartupMessages(
  library(DESeq2)
)

############################################################
# 1. FROZEN MODULE DEFINITIONS
############################################################

module_files <- c(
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

module_order <- names(
  module_files
)

display_name <- c(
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

read_frozen_mouse_genes <- function(filename) {

  f <- file.path(
    FROZEN_DIR,
    filename
  )

  if (!file.exists(f)) {
    stop(
      paste0(
        "Frozen module file not found:\n",
        f
      )
    )
  }

  tab <- read.delim(
    f,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (
    "gene_symbol_mouse" %in%
      colnames(tab)
  ) {

    genes <- tab$gene_symbol_mouse

  } else {

    # Fallback for older frozen TSV structure.
    tab2 <- read.delim(
      f,
      header = FALSE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = ""
    )

    # Previous freeze files used mouse symbol in V4.
    if (ncol(tab2) >= 4) {
      genes <- tab2[[4]]
      genes <- genes[
        toupper(genes) !=
          "GENE_SYMBOL_MOUSE"
      ]
    } else {
      stop(
        paste0(
          "Could not locate mouse-gene column in:\n",
          f
        )
      )
    }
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

frozen_gene_sets <- lapply(
  module_files,
  read_frozen_mouse_genes
)

all_frozen_genes <- unique(
  unlist(
    frozen_gene_sets,
    use.names = FALSE
  )
)

cat("Frozen modules loaded:\n")

for (m in module_order) {

  cat(
    "  ",
    m,
    ":",
    length(
      frozen_gene_sets[[m]]
    ),
    "genes\n"
  )
}

############################################################
# 2. FREEZE EXPECTED GEO METADATA
############################################################

cat("\nSTEP 1: building expected GEO metadata...\n")

genotypes <- c(
  "WT",
  "Trem2KO",
  "TyrobpKO"
)

stimuli <- c(
  "Control",
  "LPS",
  "A11OC",
  "OC"
)

expected_list <- list()

gsm_num <- 9443887
kk <- 1

# GEO ordering:
# Control: WT -> Trem2KO -> TyrobpKO
# LPS:     WT -> Trem2KO -> TyrobpKO
# A11OC:   WT -> Trem2KO -> TyrobpKO
# OC:      WT -> Trem2KO -> TyrobpKO
for (stim in stimuli) {

  for (geno in genotypes) {

    for (replicate in 1:6) {

      expected_list[[kk]] <- data.frame(
        geo_order = kk,
        GSM = paste0(
          "GSM",
          gsm_num
        ),
        Genotype = geno,
        Stimulus = stim,
        replicate = replicate,
        title_expected = paste(
          geno,
          stim,
          replicate,
          sep = ", "
        ),
        library_expected = paste(
          geno,
          stim,
          replicate,
          sep = "_"
        ),
        stringsAsFactors = FALSE
      )

      gsm_num <- gsm_num + 1
      kk <- kk + 1
    }
  }
}

expected_meta <- do.call(
  rbind,
  expected_list
)

expected_meta$GenotypeF <- factor(
  expected_meta$Genotype,
  levels = c(
    "WT",
    "Trem2KO",
    "TyrobpKO"
  )
)

expected_meta$StimulusF <- factor(
  expected_meta$Stimulus,
  levels = c(
    "Control",
    "A11OC",
    "LPS",
    "OC"
  )
)

expected_meta$Group <- paste(
  expected_meta$Genotype,
  expected_meta$Stimulus,
  sep = "__"
)

write.csv(
  expected_meta,
  file.path(
    OUT,
    "00_expected_GEO_metadata.csv"
  ),
  row.names = FALSE
)

cat("Expected design:\n")

print(
  with(
    expected_meta,
    table(
      Stimulus,
      Genotype
    )
  )
)

############################################################
# 3. PARSE LOCAL GEO FAMILY SOFT
############################################################

cat("\nSTEP 2: parsing local GEO family SOFT...\n")

soft_lines <- readLines(
  gzfile(SOFT_FILE),
  warn = FALSE
)

sample_starts <- grep(
  "^\\^SAMPLE = GSM[0-9]+",
  soft_lines
)

if (length(sample_starts) != 72) {

  warning(
    paste0(
      "Expected 72 SAMPLE blocks in SOFT; found ",
      length(sample_starts),
      "."
    )
  )
}

parse_soft_sample <- function(
  lines,
  start_i,
  end_i
) {

  z <- lines[
    start_i:end_i
  ]

  gsm_line <- z[
    grep(
      "^\\^SAMPLE = ",
      z
    )
  ][1]

  gsm <- sub(
    "^\\^SAMPLE = ",
    "",
    gsm_line
  )

  title_line <- z[
    grep(
      "^!Sample_title = ",
      z
    )
  ]

  title <- if (
    length(title_line) > 0
  ) {

    sub(
      "^!Sample_title = ",
      "",
      title_line[1]
    )

  } else {

    NA_character_
  }

  desc_lines <- z[
    grep(
      "^!Sample_description = ",
      z
    )
  ]

  descriptions <- sub(
    "^!Sample_description = ",
    "",
    desc_lines
  )

  library_name <- NA_character_
  sequencing_id <- NA_character_

  if (
    length(
      descriptions
    ) > 0
  ) {

    lib_hit <- descriptions[
      grepl(
        "Library name:",
        descriptions,
        ignore.case = TRUE
      )
    ]

    if (
      length(
        lib_hit
      ) > 0
    ) {

      library_name <- trimws(
        sub(
          ".*Library name:\\s*",
          "",
          lib_hit[1],
          ignore.case = TRUE
        )
      )
    }

    # GEO descriptions contain sequencing/sample identifiers such as
    # GQ08_S69_L008.  The combined STAR-count matrix may use the same
    # identifier with or without the lane suffix.  Capture it here so
    # count columns can be matched to GSM records directly rather than
    # inferred from physical column position.
    seq_hits <- unlist(
      regmatches(
        descriptions,
        gregexpr(
          "GQ[0-9]+_S[0-9]+(?:_L[0-9]+)?",
          descriptions,
          ignore.case = TRUE,
          perl = TRUE
        )
      )
    )

    seq_hits <- unique(
      seq_hits[
        !is.na(
          seq_hits
        ) &
          seq_hits != ""
      ]
    )

    if (
      length(
        seq_hits
      ) > 0
    ) {

      sequencing_id <- seq_hits[1]
    }
  }

  data.frame(
    GSM = gsm,
    title_soft = title,
    library_soft = library_name,
    sequencing_id_soft = sequencing_id,
    description_soft = paste(
      descriptions,
      collapse = " | "
    ),
    stringsAsFactors = FALSE
  )
}

soft_meta_list <- list()

if (length(sample_starts) > 0) {

  for (
    i in seq_along(
      sample_starts
    )
  ) {

    end_i <- if (
      i <
        length(sample_starts)
    ) {

      sample_starts[i + 1] - 1

    } else {

      length(
        soft_lines
      )
    }

    soft_meta_list[[i]] <- parse_soft_sample(
      soft_lines,
      sample_starts[i],
      end_i
    )
  }
}

soft_meta <- do.call(
  rbind,
  soft_meta_list
)


normalize_seq_id <- function(x) {

  x <- toupper(
    trimws(
      as.character(x)
    )
  )

  x <- sub(
    "_L[0-9]+$",
    "",
    x,
    perl = TRUE
  )

  gsub(
    "[^A-Z0-9]",
    "",
    x
  )
}

soft_meta$sequencing_core <- normalize_seq_id(
  soft_meta$sequencing_id_soft
)

cat(
  "SOFT sequencing identifiers resolved:",
  sum(
    !is.na(
      soft_meta$sequencing_id_soft
    ) &
      soft_meta$sequencing_id_soft != ""
  ),
  "/",
  nrow(
    soft_meta
  ),
  "\n"
)

if (
  anyDuplicated(
    soft_meta$sequencing_core[
      !is.na(
        soft_meta$sequencing_core
      ) &
        soft_meta$sequencing_core != ""
    ]
  ) >
    0
) {

  stop(
    "SOFT sequencing identifiers are not unique after lane normalization."
  )
}

soft_audit <- merge(
  expected_meta,
  soft_meta,
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

soft_audit <- soft_audit[
  match(
    expected_meta$GSM,
    soft_audit$GSM
  ),
  ,
  drop = FALSE
]

soft_audit$title_matches_expected <- (
  trimws(
    soft_audit$title_soft
  ) ==
    trimws(
      soft_audit$title_expected
    )
)

write.csv(
  soft_audit,
  file.path(
    OUT,
    "01_SOFT_metadata_audit.csv"
  ),
  row.names = FALSE
)

cat(
  "SOFT title matches:",
  sum(
    soft_audit$title_matches_expected,
    na.rm = TRUE
  ),
  "/",
  nrow(
    soft_audit
  ),
  "\n"
)

############################################################
# 4. READ STAR COUNTS — 71 EXACT HEADERS + 1 SAFE ELIMINATION
############################################################

cat("\nSTEP 3: reading STAR count matrix...\n")

raw <- read.delim(
  gzfile(COUNTS_FILE),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = "",
  fill = TRUE
)

cat(
  "Raw table:",
  nrow(raw),
  "rows x",
  ncol(raw),
  "columns\n"
)

numeric_fraction <- function(v) {

  if (
    is.numeric(v) ||
      is.integer(v)
  ) {
    return(1)
  }

  x <- trimws(
    as.character(v)
  )

  missing_token <- is.na(x) |
    x == "" |
    toupper(x) %in%
      c(
        "NA",
        "N/A",
        "NULL",
        "."
      )

  vv <- suppressWarnings(
    as.numeric(x)
  )

  denom <- sum(
    !missing_token
  )

  if (denom == 0) {
    return(0)
  }

  sum(
    !is.na(vv) &
      !missing_token
  ) /
    denom
}

safe_ensembl_fraction_col <- function(v) {

  x <- trimws(
    as.character(v)
  )

  ok <- !is.na(x) &
    x != ""

  if (sum(ok) == 0) {
    return(0)
  }

  mean(
    grepl(
      "^ENSMUSG[0-9]+",
      x[ok],
      ignore.case = TRUE
    )
  )
}

safe_frozen_overlap_col <- function(v) {

  x <- unique(
    trimws(
      as.character(v)
    )
  )

  x <- x[
    !is.na(x) &
      x != ""
  ]

  if (length(x) == 0) {
    return(0)
  }

  sum(
    toupper(x) %in%
      toupper(all_frozen_genes)
  )
}

raw_header <- colnames(raw)
raw_header_core <- normalize_seq_id(raw_header)

numeric_frac <- vapply(
  raw,
  numeric_fraction,
  numeric(1)
)

ensembl_frac_all <- vapply(
  raw,
  safe_ensembl_fraction_col,
  numeric(1)
)

frozen_overlap_all <- vapply(
  raw,
  safe_frozen_overlap_col,
  numeric(1)
)

# Annotation columns are identified by CONTENT, not by physical position.
# In this matrix one column is Ensembl-rich and another is nonnumeric
# annotation/symbol-like. We also preserve any column not plausibly a sample.
gene_id_annotation_idx <- which.max(
  ensembl_frac_all
)

annotation_idx_initial <- integer(0)

if (
  is.finite(
    ensembl_frac_all[
      gene_id_annotation_idx
    ]
  ) &&
    ensembl_frac_all[
      gene_id_annotation_idx
    ] >= 0.50
) {

  annotation_idx_initial <- c(
    annotation_idx_initial,
    gene_id_annotation_idx
  )
}

# Exact SOFT sequencing-header matches.
seq_match_idx <- match(
  soft_meta$sequencing_core,
  raw_header_core
)

seq_match_ok <- !is.na(seq_match_idx) &
  !is.na(soft_meta$sequencing_core) &
  soft_meta$sequencing_core != ""

exact_sample_idx <- unique(
  seq_match_idx[
    seq_match_ok
  ]
)

cat(
  "SOFT-to-count sequencing-header matches:",
  length(exact_sample_idx),
  "/",
  EXPECTED_N_SAMPLES,
  "\n"
)

# Identify the expected GSM that has no exact sequencing-header match.
matched_soft_rows <- which(
  seq_match_ok
)

unmatched_soft_rows <- setdiff(
  seq_len(
    nrow(soft_meta)
  ),
  matched_soft_rows
)

# Candidate columns not already used as exact samples and not Ensembl-rich.
remaining_idx <- setdiff(
  seq_len(
    ncol(raw)
  ),
  c(
    exact_sample_idx,
    annotation_idx_initial
  )
)

# Among remaining columns, obvious annotation columns are fully/near-fully
# nonnumeric and contain gene symbols / text.  The one unmatched sample
# placeholder, if present, can also be nonnumeric/all-missing, so we do NOT
# discard it yet; instead we solve by one-to-one elimination.
remaining_audit <- data.frame(
  column_index = remaining_idx,
  column_name = raw_header[
    remaining_idx
  ],
  numeric_fraction = numeric_frac[
    remaining_idx
  ],
  ensembl_fraction = ensembl_frac_all[
    remaining_idx
  ],
  frozen_gene_overlap = frozen_overlap_all[
    remaining_idx
  ],
  stringsAsFactors = FALSE
)

write.csv(
  remaining_audit,
  file.path(
    OUT,
    "02A_remaining_column_audit_before_elimination.csv"
  ),
  row.names = FALSE
)

# Use high frozen-gene overlap or clear nonempty textual content to nominate
# the second annotation column.  In the observed file this is the final
# nonnumeric annotation column.
second_annotation_candidates <- remaining_idx[
  frozen_overlap_all[
    remaining_idx
  ] >= 1
]

# If multiple remain, take the one with the largest frozen overlap.
if (
  length(
    second_annotation_candidates
  ) >
    0
) {

  second_annotation_idx <- second_annotation_candidates[
    which.max(
      frozen_overlap_all[
        second_annotation_candidates
      ]
    )
  ]

} else {

  # Fallback: among remaining unmatched columns, choose the column with
  # the largest number of distinct nonnumeric nonmissing tokens.
  textual_score <- vapply(
    remaining_idx,
    function(j) {

      x <- trimws(
        as.character(
          raw[[j]]
        )
      )

      vv <- suppressWarnings(
        as.numeric(x)
      )

      tok <- unique(
        x[
          !is.na(x) &
            x != "" &
            is.na(vv)
        ]
      )

      length(tok)
    },
    numeric(1)
  )

  if (
    length(
      textual_score
    ) >
      0 &&
      max(
        textual_score
      ) >
        0
  ) {

    second_annotation_idx <- remaining_idx[
      which.max(
        textual_score
      )
    ]

  } else {

    second_annotation_idx <- integer(0)
  }
}

annotation_idx <- unique(
  c(
    annotation_idx_initial,
    second_annotation_idx
  )
)

sample_candidate_idx <- setdiff(
  seq_len(
    ncol(raw)
  ),
  annotation_idx
)

# The GEO series has 72 GSMs. After removing two annotation columns from
# the observed 74-column matrix, exactly 72 sample/placeholder columns
# should remain.
if (
  length(
    sample_candidate_idx
  ) !=
    EXPECTED_N_SAMPLES
) {

  stop(
    paste0(
      "After content-based annotation removal, expected 72 sample candidates but found ",
      length(sample_candidate_idx),
      ". See 02A_remaining_column_audit_before_elimination.csv."
    )
  )
}

sample_idx <- sample_candidate_idx
count_colnames <- raw_header[
  sample_idx
]

annotation_names <- raw_header[
  annotation_idx
]

# Map exact 71 header matches.
resolved_gsm_from_header <- rep(
  NA_character_,
  length(sample_idx)
)

names(
  resolved_gsm_from_header
) <- as.character(
  sample_idx
)

for (
  r in matched_soft_rows
) {

  col_idx <- seq_match_idx[r]

  pos <- match(
    col_idx,
    sample_idx
  )

  if (!is.na(pos)) {
    resolved_gsm_from_header[pos] <- soft_meta$GSM[r]
  }
}

# If there is exactly one unmatched GSM and exactly one unmatched physical
# sample column, assign by elimination.  This does NOT imply that the column
# contains usable counts; usability is checked separately below.
unmatched_sample_positions <- which(
  is.na(
    resolved_gsm_from_header
  )
)

if (
  length(
    unmatched_soft_rows
  ) ==
    1 &&
    length(
      unmatched_sample_positions
    ) ==
      1
) {

  resolved_gsm_from_header[
    unmatched_sample_positions
  ] <- soft_meta$GSM[
    unmatched_soft_rows
  ]

  header_resolution_method <- rep(
    "SOFT_sequencing_ID_header_match",
    length(sample_idx)
  )

  header_resolution_method[
    unmatched_sample_positions
  ] <- "one_to_one_elimination_for_unmatched_GSM"

  cat(
    "One unmatched GSM resolved by one-to-one elimination:",
    soft_meta$GSM[
      unmatched_soft_rows
    ],
    "-> count column",
    ifelse(
      count_colnames[
        unmatched_sample_positions
      ] == "",
      "<blank header>",
      count_colnames[
        unmatched_sample_positions
      ]
    ),
    "\n"
  )

} else if (
  length(
    unmatched_soft_rows
  ) ==
    0 &&
    length(
      unmatched_sample_positions
    ) ==
      0
) {

  header_resolution_method <- rep(
    "SOFT_sequencing_ID_header_match",
    length(sample_idx)
  )

} else {

  stop(
    paste0(
      "Could not safely resolve count headers: unmatched GSMs=",
      length(unmatched_soft_rows),
      "; unmatched sample columns=",
      length(unmatched_sample_positions),
      "."
    )
  )
}

sample_detection_method <-
  "71_exact_SOFT_header_matches_plus_safe_one_to_one_elimination"

cat(
  "Sample-column detection method:",
  sample_detection_method,
  "\n"
)

cat(
  "Detected sample/placeholder columns:",
  length(sample_idx),
  "\n"
)

cat(
  "Annotation columns:",
  paste(
    paste0(
      "#",
      annotation_idx,
      ":",
      ifelse(
        annotation_names == "",
        "<blank header>",
        annotation_names
      )
    ),
    collapse = " | "
  ),
  "\n"
)

header_map <- data.frame(
  count_column_index = sample_idx,
  count_column = count_colnames,
  GSM = resolved_gsm_from_header,
  header_resolution_method = header_resolution_method,
  numeric_fraction = numeric_frac[
    sample_idx
  ],
  stringsAsFactors = FALSE
)

header_map <- merge(
  header_map,
  expected_meta[
    ,
    c(
      "GSM",
      "Genotype",
      "Stimulus",
      "replicate"
    ),
    drop = FALSE
  ],
  by = "GSM",
  all.x = TRUE,
  sort = FALSE
)

header_map <- header_map[
  match(
    sample_idx,
    header_map$count_column_index
  ),
  ,
  drop = FALSE
]

write.csv(
  header_map,
  file.path(
    OUT,
    "02B_STARcount_header_to_GSM_map.csv"
  ),
  row.names = FALSE
)

############################################################
# 5. SELECT GENE IDENTIFIER + SYMBOL MAPPING
############################################################

cat("\nSTEP 4: resolving gene identifiers...\n")

if (
  length(
    annotation_idx
  ) <
    1
) {

  stop(
    "No annotation column remained after sample-column detection."
  )
}

safe_ensembl_fraction <- function(v) {

  x <- trimws(
    as.character(
      v
    )
  )

  ok <- !is.na(
    x
  ) &
    x != ""

  if (
    sum(
      ok
    ) ==
      0
  ) {

    return(
      0
    )
  }

  mean(
    grepl(
      "^ENSMUSG[0-9]+",
      x[
        ok
      ],
      ignore.case = TRUE
    )
  )
}

safe_frozen_overlap <- function(v) {

  x <- unique(
    trimws(
      as.character(
        v
      )
    )
  )

  x <- x[
    !is.na(
      x
    ) &
      x != ""
  ]

  if (
    length(
      x
    ) ==
      0
  ) {

    return(
      0
    )
  }

  sum(
    toupper(
      x
    ) %in%
      toupper(
        all_frozen_genes
      )
  )
}

safe_numeric_fraction <- function(v) {

  numeric_fraction(
    v
  )
}

annotation_audit <- data.frame(
  annotation_index = annotation_idx,
  annotation_name = annotation_names,
  ensembl_fraction = vapply(
    annotation_idx,
    function(j) {

      safe_ensembl_fraction(
        raw[[
          j
        ]]
      )
    },
    numeric(1)
  ),
  frozen_gene_overlap = vapply(
    annotation_idx,
    function(j) {

      safe_frozen_overlap(
        raw[[
          j
        ]]
      )
    },
    numeric(1)
  ),
  numeric_fraction = vapply(
    annotation_idx,
    function(j) {

      safe_numeric_fraction(
        raw[[
          j
        ]]
      )
    },
    numeric(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  annotation_audit,
  file.path(
    OUT,
    "02C_gene_annotation_content_audit.csv"
  ),
  row.names = FALSE
)

cat("Annotation-content audit:\n")
print(
  annotation_audit
)

# Prefer an annotation column that contains Ensembl mouse gene IDs.
gene_id_row <- which.max(
  annotation_audit$ensembl_fraction
)

if (
  length(
    gene_id_row
  ) ==
    0 ||
    !is.finite(
      annotation_audit$ensembl_fraction[
        gene_id_row
      ]
    )
) {

  stop(
    "Could not score annotation columns for gene identifiers."
  )
}

if (
  annotation_audit$ensembl_fraction[
    gene_id_row
  ] >=
    0.50
) {

  gene_id_idx <- annotation_audit$annotation_index[
    gene_id_row
  ]

} else {

  # If no Ensembl-rich column exists, prefer a frozen-symbol-rich
  # annotation column; otherwise use the least-numeric annotation
  # column with the highest number of non-empty unique values.
  symbol_best <- which.max(
    annotation_audit$frozen_gene_overlap
  )

  if (
    annotation_audit$frozen_gene_overlap[
      symbol_best
    ] >=
      3
  ) {

    gene_id_idx <- annotation_audit$annotation_index[
      symbol_best
    ]

  } else {

    gene_id_idx <- annotation_audit$annotation_index[
      which.min(
        annotation_audit$numeric_fraction
      )
    ]
  }
}

gene_id_col_display <- colnames(
  raw
)[
  gene_id_idx
]

if (
  is.na(
    gene_id_col_display
  ) ||
    gene_id_col_display ==
      ""
) {

  gene_id_col_display <- "<blank header>"
}

gene_id_raw <- trimws(
  as.character(
    raw[[
      gene_id_idx
    ]]
  )
)

gene_id_clean <- sub(
  "\\.[0-9]+$",
  "",
  gene_id_raw
)

cat(
  "Selected gene identifier column:",
  gene_id_col_display,
  "(index",
  gene_id_idx,
  ")\n"
)

# Search annotation columns for a direct mouse gene-symbol column.
symbol_overlap_by_idx <- vapply(
  annotation_idx,
  function(j) {

    safe_frozen_overlap(
      raw[[
        j
      ]]
    )
  },
  numeric(1)
)

best_symbol_pos <- which.max(
  symbol_overlap_by_idx
)

best_symbol_idx <- annotation_idx[
  best_symbol_pos
]

best_symbol_overlap <- symbol_overlap_by_idx[
  best_symbol_pos
]

gene_symbol_raw <- rep(
  NA_character_,
  length(
    gene_id_clean
  )
)

mapping_method <- "unresolved"

if (
  is.finite(
    best_symbol_overlap
  ) &&
    best_symbol_overlap >=
      3
) {

  gene_symbol_raw <- trimws(
    as.character(
      raw[[
        best_symbol_idx
      ]]
    )
  )

  symbol_col_display <- colnames(
    raw
  )[
    best_symbol_idx
  ]

  if (
    is.na(
      symbol_col_display
    ) ||
      symbol_col_display ==
        ""
  ) {

    symbol_col_display <- "<blank header>"
  }

  mapping_method <- paste0(
    "direct_annotation_column_index_",
    best_symbol_idx,
    ":",
    symbol_col_display
  )

} else {

  # Check whether the chosen gene identifier is itself a symbol.
  id_overlap <- sum(
    toupper(
      gene_id_clean
    ) %in%
      toupper(
        all_frozen_genes
      ),
    na.rm = TRUE
  )

  if (
    is.finite(
      id_overlap
    ) &&
      id_overlap >=
        3
  ) {

    gene_symbol_raw <- gene_id_clean
    mapping_method <- "gene_identifier_is_symbol"

  } else {

    ensembl_fraction <- safe_ensembl_fraction(
      gene_id_clean
    )

    if (
      is.finite(
        ensembl_fraction
      ) &&
        ensembl_fraction >
          0.50 &&
        requireNamespace(
          "AnnotationDbi",
          quietly = TRUE
        ) &&
        requireNamespace(
          "org.Mm.eg.db",
          quietly = TRUE
        )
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
            ) &
              gene_id_clean != ""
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

    } else if (
      is.finite(
        ensembl_fraction
      ) &&
        ensembl_fraction >
          0.50
    ) {

      mapping_method <-
        "Ensembl_detected_but_org.Mm.eg.db_not_available"

    } else {

      mapping_method <-
        "no_symbol_mapping_available"
    }
  }
}

cat(
  "Gene-symbol mapping method:",
  mapping_method,
  "\n"
)

############################################################
# 6. BUILD COUNT MATRIX — EXCLUDE ONLY A COMPLETELY EMPTY SAMPLE
############################################################

cat("\nSTEP 4B: validating selected count columns...\n")

counts_df <- raw[
  ,
  sample_idx,
  drop = FALSE
]

coerce_count_column <- function(v) {

  x <- trimws(
    as.character(v)
  )

  missing_token <- is.na(x) |
    x == "" |
    toupper(x) %in%
      c(
        "NA",
        "N/A",
        "NULL",
        "."
      )

  y <- suppressWarnings(
    as.numeric(x)
  )

  list(
    numeric = y,
    missing_token = missing_token,
    raw = x
  )
}

coerced <- lapply(
  counts_df,
  coerce_count_column
)

bad_summary <- data.frame(
  sample_position = seq_along(
    coerced
  ),
  sample_column = colnames(
    counts_df
  ),
  GSM = header_map$GSM,
  Genotype = header_map$Genotype,
  Stimulus = header_map$Stimulus,
  replicate = header_map$replicate,
  total_rows = nrow(
    counts_df
  ),
  numeric_values = integer(
    ncol(
      counts_df
    )
  ),
  conventional_missing_tokens = integer(
    ncol(
      counts_df
    )
  ),
  nonnumeric_nonmissing_tokens = integer(
    ncol(
      counts_df
    )
  ),
  all_missing = FALSE,
  stringsAsFactors = FALSE
)

for (
  j in seq_along(
    coerced
  )
) {

  cc <- coerced[[j]]

  bad_nonmissing <- is.na(
    cc$numeric
  ) &
    !cc$missing_token

  bad_summary$numeric_values[j] <- sum(
    !is.na(
      cc$numeric
    )
  )

  bad_summary$conventional_missing_tokens[j] <- sum(
    cc$missing_token
  )

  bad_summary$nonnumeric_nonmissing_tokens[j] <- sum(
    bad_nonmissing
  )

  bad_summary$all_missing[j] <- (
    bad_summary$numeric_values[j] ==
      0 &&
      bad_summary$nonnumeric_nonmissing_tokens[j] ==
        0
  )
}

write.csv(
  bad_summary,
  file.path(
    OUT,
    "02C_STARcount_numeric_coercion_audit.csv"
  ),
  row.names = FALSE
)

# True textual contamination is never accepted.
if (
  any(
    bad_summary$nonnumeric_nonmissing_tokens >
      0
  )
) {

  bad_cols <- which(
    bad_summary$nonnumeric_nonmissing_tokens >
      0
  )

  bad_examples <- list()

  kk_bad <- 1

  for (
    j in bad_cols
  ) {

    cc <- coerced[[j]]

    bad_nonmissing <- is.na(
      cc$numeric
    ) &
      !cc$missing_token

    vals <- unique(
      cc$raw[
        bad_nonmissing
      ]
    )

    vals <- head(
      vals,
      10
    )

    bad_examples[[kk_bad]] <- data.frame(
      sample_column = colnames(
        counts_df
      )[j],
      GSM = header_map$GSM[j],
      example_bad_value = vals,
      stringsAsFactors = FALSE
    )

    kk_bad <- kk_bad + 1
  }

  bad_examples <- do.call(
    rbind,
    bad_examples
  )

  write.csv(
    bad_examples,
    file.path(
      OUT,
      "02D_STARcount_nonnumeric_value_examples.csv"
    ),
    row.names = FALSE
  )

  stop(
    paste0(
      "Selected sample columns contain true nonnumeric values. ",
      "See 02D_STARcount_nonnumeric_value_examples.csv."
    )
  )
}

all_missing_pos <- which(
  bad_summary$all_missing
)

# Partial missingness is not permitted because raw counts must not be imputed.
partial_missing_pos <- which(
  bad_summary$conventional_missing_tokens >
    0 &
    !bad_summary$all_missing
)

if (
  length(
    partial_missing_pos
  ) >
    0
) {

  stop(
    paste0(
      "At least one sample column contains partial missingness. ",
      "No imputation was performed. See 02C_STARcount_numeric_coercion_audit.csv."
    )
  )
}

if (
  length(
    all_missing_pos
  ) >
    1
) {

  stop(
    paste0(
      "More than one completely empty sample column was detected (n=",
      length(all_missing_pos),
      "). Manual inspection is required."
    )
  )
}

excluded_sample_audit <- data.frame()

if (
  length(
    all_missing_pos
  ) ==
    1
) {

  j <- all_missing_pos

  excluded_sample_audit <- bad_summary[
    j,
    ,
    drop = FALSE
  ]

  excluded_sample_audit$reason <-
    "processed STAR-count column completely empty; excluded without imputation"

  write.csv(
    excluded_sample_audit,
    file.path(
      OUT,
      "02E_EXCLUDED_empty_processed_sample.csv"
    ),
    row.names = FALSE
  )

  cat(
    "\nIMPORTANT: one processed sample column is completely empty and will be excluded WITHOUT imputation:\n"
  )

  print(
    excluded_sample_audit[
      ,
      c(
        "GSM",
        "Genotype",
        "Stimulus",
        "replicate",
        "sample_column"
      ),
      drop = FALSE
    ]
  )

  usable_pos <- setdiff(
    seq_along(
      coerced
    ),
    j
  )

} else {

  usable_pos <- seq_along(
    coerced
  )

  cat(
    "All 72 selected sample columns contain usable numeric counts.\n"
  )
}

counts_raw <- do.call(
  cbind,
  lapply(
    coerced[
      usable_pos
    ],
    function(x) {
      x$numeric
    }
  )
)

colnames(
  counts_raw
) <- colnames(
  counts_df
)[
  usable_pos
]

if (
  any(
    !is.finite(
      counts_raw
    )
  )
) {

  stop(
    "Usable count matrix contains non-finite values after exclusion audit."
  )
}

if (
  any(
    counts_raw < 0
  )
) {

  stop(
    "Count matrix contains negative values."
  )
}

max_noninteger <- max(
  abs(
    counts_raw -
      round(
        counts_raw
      )
  )
)

cat(
  "Maximum non-integer deviation:",
  signif(
    max_noninteger,
    4
  ),
  "\n"
)

counts_raw <- round(
  counts_raw
)

# Update usable sample header map now, before metadata construction.
header_map_usable <- header_map[
  usable_pos,
  ,
  drop = FALSE
]

keep_id <- !is.na(
  gene_id_clean
) &
  gene_id_clean != ""

gene_id_clean <- gene_id_clean[
  keep_id
]

gene_symbol_raw <- gene_symbol_raw[
  keep_id
]

counts_raw <- counts_raw[
  keep_id,
  ,
  drop = FALSE
]

symbol_split <- split(
  gene_symbol_raw,
  gene_id_clean
)

symbol_first <- vapply(
  symbol_split,
  function(x) {

    x <- x[
      !is.na(x) &
        x != ""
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
  },
  character(1)
)

if (
  anyDuplicated(
    gene_id_clean
  ) >
    0
) {

  counts_mat <- rowsum(
    counts_raw,
    group = gene_id_clean,
    reorder = FALSE
  )

} else {

  counts_mat <- counts_raw
  rownames(
    counts_mat
  ) <- gene_id_clean
}

rm(
  counts_raw,
  counts_df,
  coerced,
  raw
)

gene_symbol_lookup <- symbol_first[
  rownames(
    counts_mat
  )
]

names(
  gene_symbol_lookup
) <- rownames(
  counts_mat
)

cat(
  "Final usable raw count matrix:",
  nrow(
    counts_mat
  ),
  "genes x",
  ncol(
    counts_mat
  ),
  "samples\n"
)

############################################################
# 7. RESOLVE COUNT-COLUMN METADATA
############################################################

cat("\nSTEP 5: resolving usable count columns to GEO samples...\n")

resolved_gsm <- header_map_usable$GSM

if (
  any(
    is.na(
      resolved_gsm
    )
  )
) {

  stop(
    "One or more usable count columns lack a resolved GSM."
  )
}

if (
  anyDuplicated(
    resolved_gsm
  ) >
    0
) {

  stop(
    "Resolved GSM IDs contain duplicates."
  )
}

meta <- expected_meta[
  match(
    resolved_gsm,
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
    "One or more resolved GSM IDs are absent from expected metadata."
  )
}

meta$count_column <- header_map_usable$count_column
meta$resolution_method <-
  header_map_usable$header_resolution_method

meta$GenotypeF <- factor(
  meta$Genotype,
  levels = c(
    "WT",
    "Trem2KO",
    "TyrobpKO"
  )
)

meta$StimulusF <- factor(
  meta$Stimulus,
  levels = c(
    "Control",
    "A11OC",
    "LPS",
    "OC"
  )
)

group_levels <- c(
  "WT__Control",
  "Trem2KO__Control",
  "TyrobpKO__Control",

  "WT__A11OC",
  "Trem2KO__A11OC",
  "TyrobpKO__A11OC",

  "WT__LPS",
  "Trem2KO__LPS",
  "TyrobpKO__LPS",

  "WT__OC",
  "Trem2KO__OC",
  "TyrobpKO__OC"
)

meta$Group <- paste(
  meta$Genotype,
  meta$Stimulus,
  sep = "__"
)

meta$GroupF <- factor(
  meta$Group,
  levels = group_levels
)

rownames(
  meta
) <- meta$count_column

counts_mat <- counts_mat[
  ,
  meta$count_column,
  drop = FALSE
]

write.csv(
  meta,
  file.path(
    OUT,
    "03_resolved_sample_metadata.csv"
  ),
  row.names = FALSE
)

cat("Resolution methods:\n")
print(
  table(
    meta$resolution_method
  )
)

design_tab <- with(
  meta,
  table(
    StimulusF,
    GenotypeF
  )
)

cat("\nFinal usable design counts:\n")
print(
  design_tab
)

# A single n=5 cell is permitted only if one completely empty processed
# sample was documented and excluded above.  No sample is imputed.
if (
  length(
    all_missing_pos
  ) ==
    0
) {

  if (
    !all(
      design_tab ==
        6
    )
  ) {

    stop(
      "No sample was excluded, so the design should remain exactly n=6 per cell."
    )
  }

} else {

  vals <- as.integer(
    design_tab
  )

  if (
    sum(
      vals ==
        5
    ) !=
      1 ||
      any(
        !vals %in%
          c(
            5,
            6
          )
      )
  ) {

    stop(
      "After excluding one empty processed sample, expected exactly one n=5 cell and all other cells n=6."
    )
  }

  cat(
    "\nProceeding with an unbalanced but fully estimable factorial design: one cell n=5, remaining cells n=6.\n"
  )

  cat(
    "The excluded processed sample is documented in 02E_EXCLUDED_empty_processed_sample.csv.\n"
  )
}

############################################################
# 8. FILTER LOW-COUNT GENES
############################################################

cat("\nSTEP 6: filtering low-count genes...\n")

keep_gene <- rowSums(
  counts_mat
) >=
  MIN_TOTAL_COUNT

counts_filt <- counts_mat[
  keep_gene,
  ,
  drop = FALSE
]

gene_symbol_filt <- gene_symbol_lookup[
  rownames(
    counts_filt
  )
]

cat(
  "Genes retained:",
  nrow(
    counts_filt
  ),
  "/",
  nrow(
    counts_mat
  ),
  "\n"
)

write.csv(
  data.frame(
    metric = c(
      "genes_raw",
      "genes_after_filter",
      "samples",
      "gene_symbol_mapping_method"
    ),
    value = c(
      nrow(
        counts_mat
      ),
      nrow(
        counts_filt
      ),
      ncol(
        counts_filt
      ),
      mapping_method
    ),
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT,
    "04_count_and_annotation_audit.csv"
  ),
  row.names = FALSE
)

############################################################
# 9. DESEQ2 FACTORIAL INTERACTION MODEL
############################################################

cat("\nSTEP 7: DESeq2 factorial interaction model...\n")

dds_int <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = meta,
  design = ~
    GenotypeF *
    StimulusF
)

dds_int <- DESeq(
  dds_int,
  quiet = TRUE
)

rn_int <- resultsNames(
  dds_int
)

writeLines(
  rn_int,
  file.path(
    OUT,
    "05_DESeq2_factorial_resultsNames.txt"
  )
)

cat("DESeq2 coefficients:\n")
print(
  rn_int
)

find_interaction_name <- function(
  rn,
  genotype,
  stimulus
) {

  # DESeq2 encodes these interaction terms deterministically as:
  #   GenotypeF<genotype>.StimulusF<stimulus>
  #
  # Never use simple substring matching for the stimulus because
  # "OC" is contained within "A11OC".

  exact_expected <- paste0(
    "GenotypeF",
    genotype,
    ".StimulusF",
    stimulus
  )

  if (
    exact_expected %in%
      rn
  ) {

    return(
      exact_expected
    )
  }

  # Anchored fallback for possible future naming changes.
  pattern <- paste0(
    "^GenotypeF",
    genotype,
    "\\.StimulusF",
    stimulus,
    "$"
  )

  cand <- rn[
    grepl(
      pattern,
      rn,
      perl = TRUE
    )
  ]

  if (
    length(
      cand
    ) !=
      1
  ) {

    stop(
      paste0(
        "Could not uniquely identify interaction coefficient for ",
        genotype,
        " x ",
        stimulus,
        ". Expected exact name: ",
        exact_expected,
        ". Candidates after anchored matching: ",
        paste(
          cand,
          collapse = " | "
        )
      )
    )
  }

  cand[1]
}

interaction_map <- data.frame(
  class = c(
    "PRIMARY",
    "VALIDATION",
    "SECONDARY",
    "SECONDARY",
    "SECONDARY",
    "SECONDARY"
  ),
  genotype = c(
    "Trem2KO",
    "TyrobpKO",
    "Trem2KO",
    "TyrobpKO",
    "Trem2KO",
    "TyrobpKO"
  ),
  stimulus = c(
    "A11OC",
    "A11OC",
    "LPS",
    "LPS",
    "OC",
    "OC"
  ),
  stringsAsFactors = FALSE
)

interaction_map$coefficient <- mapply(
  function(g, s) {

    find_interaction_name(
      rn_int,
      g,
      s
    )
  },
  interaction_map$genotype,
  interaction_map$stimulus,
  USE.NAMES = FALSE
)

cat("\nResolved interaction coefficients:\n")
print(
  interaction_map[
    ,
    c(
      "class",
      "genotype",
      "stimulus",
      "coefficient"
    ),
    drop = FALSE
  ]
)

if (
  anyDuplicated(
    interaction_map$coefficient
  ) >
    0
) {

  stop(
    "Interaction coefficient map contains duplicates; refusing to continue."
  )
}

write.csv(
  interaction_map,
  file.path(
    OUT,
    "06_gene_level_interaction_coefficient_map.csv"
  ),
  row.names = FALSE
)

add_gene_symbol <- function(df) {

  df$gene_symbol <- gene_symbol_filt[
    match(
      df$gene_id,
      names(
        gene_symbol_filt
      )
    )
  ]

  df
}

save_deseq_result <- function(
  res,
  filename
) {

  df <- data.frame(
    gene_id = rownames(
      res
    ),
    as.data.frame(
      res
    ),
    stringsAsFactors = FALSE
  )

  df <- add_gene_symbol(
    df
  )

  df <- df[
    order(
      df$padj,
      df$pvalue
    ),
    ,
    drop = FALSE
  ]

  write.csv(
    df,
    file.path(
      OUT,
      filename
    ),
    row.names = FALSE
  )

  invisible(
    df
  )
}

gene_interaction_summary <- list()

for (
  i in seq_len(
    nrow(
      interaction_map
    )
  )
) {

  rr <- results(
    dds_int,
    name = interaction_map$coefficient[i],
    alpha = 0.05
  )

  file_tag <- paste0(
    interaction_map$class[i],
    "_",
    interaction_map$genotype[i],
    "x",
    interaction_map$stimulus[i],
    "_interaction.csv"
  )

  df <- save_deseq_result(
    rr,
    paste0(
      "07_",
      file_tag
    )
  )

  gene_interaction_summary[[i]] <- data.frame(
    class = interaction_map$class[i],
    genotype = interaction_map$genotype[i],
    stimulus = interaction_map$stimulus[i],
    coefficient = interaction_map$coefficient[i],
    n_padj_lt_0.05 = sum(
      df$padj < 0.05,
      na.rm = TRUE
    ),
    n_positive_padj_lt_0.05 = sum(
      df$padj < 0.05 &
        df$log2FoldChange > 0,
      na.rm = TRUE
    ),
    n_negative_padj_lt_0.05 = sum(
      df$padj < 0.05 &
        df$log2FoldChange < 0,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
}

gene_interaction_summary <- do.call(
  rbind,
  gene_interaction_summary
)

write.csv(
  gene_interaction_summary,
  file.path(
    OUT,
    "08_gene_level_interaction_summary.csv"
  ),
  row.names = FALSE
)

cat("\nGene-level interaction summary:\n")
print(
  gene_interaction_summary
)

############################################################
# 10. DESEQ2 12-GROUP MODEL FOR DIRECT CONTRASTS
############################################################

cat("\nSTEP 8: DESeq2 group model for direct contrasts...\n")

dds_group <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = meta,
  design = ~ GroupF
)

dds_group <- DESeq(
  dds_group,
  quiet = TRUE
)

save_group_contrast <- function(
  numerator,
  denominator,
  filename
) {

  rr <- results(
    dds_group,
    contrast = c(
      "GroupF",
      numerator,
      denominator
    ),
    alpha = 0.05
  )

  save_deseq_result(
    rr,
    filename
  )
}

# WT stimulus induction.
for (
  stim in c(
    "A11OC",
    "LPS",
    "OC"
  )
) {

  save_group_contrast(
    paste0(
      "WT__",
      stim
    ),
    "WT__Control",
    paste0(
      "09_CONTEXT_WT_",
      stim,
      "_vs_Control.csv"
    )
  )
}

# Direct KO vs WT within each condition.
for (
  stim in c(
    "Control",
    "A11OC",
    "LPS",
    "OC"
  )
) {

  for (
    ko in c(
      "Trem2KO",
      "TyrobpKO"
    )
  ) {

    save_group_contrast(
      paste0(
        ko,
        "__",
        stim
      ),
      paste0(
        "WT__",
        stim
      ),
      paste0(
        "10_DIRECT_",
        ko,
        "_vs_WT_under_",
        stim,
        ".csv"
      )
    )
  }
}

############################################################
# 11. VST + MANUAL PCA
############################################################

cat("\nSTEP 9: VST and PCA...\n")

vsd <- vst(
  dds_group,
  blind = FALSE
)

expr_vst <- assay(
  vsd
)

gene_var <- apply(
  expr_vst,
  1,
  var
)

gene_var[
  !is.finite(
    gene_var
  )
] <- 0

var_genes <- names(
  sort(
    gene_var,
    decreasing = TRUE
  )
)

var_genes <- var_genes[
  gene_var[
    var_genes
  ] >
    0
]

var_genes <- head(
  var_genes,
  min(
    PCA_TOP_N,
    length(
      var_genes
    )
  )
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
  is.finite(
    pca_sd
  ) &
    pca_sd >
      0,
  drop = FALSE
]

pca <- prcomp(
  pca_input,
  center = TRUE,
  scale. = TRUE
)

pc_var <- (
  pca$sdev^2 /
    sum(
      pca$sdev^2
    )
) *
  100

pca_df <- data.frame(
  sample = rownames(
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
  meta[
    match(
      rownames(
        pca$x
      ),
      rownames(
        meta
      )
    ),
    ,
    drop = FALSE
  ],
  stringsAsFactors = FALSE
)

write.csv(
  pca_df,
  file.path(
    OUT,
    "11_PCA_coordinates.csv"
  ),
  row.names = FALSE
)

# Preliminary PCA PDF.
pdf(
  file.path(
    OUT,
    "PCA_GSE316055_preliminary.pdf"
  ),
  width = 7.2,
  height = 5.8,
  useDingbats = FALSE
)

geno_cols <- c(
  WT = "#8E8E8E",
  Trem2KO = "#4F7893",
  TyrobpKO = "#A45F62"
)

stim_pch <- c(
  Control = 21,
  A11OC = 22,
  LPS = 24,
  OC = 23
)

plot(
  pca_df$PC1,
  pca_df$PC2,
  pch = stim_pch[
    pca_df$Stimulus
  ],
  bg = geno_cols[
    pca_df$Genotype
  ],
  col = "#333333",
  cex = 1.0,
  xlab = paste0(
    "PC1 (",
    sprintf(
      "%.1f",
      pc_var[1]
    ),
    "%)"
  ),
  ylab = paste0(
    "PC2 (",
    sprintf(
      "%.1f",
      pc_var[2]
    ),
    "%)"
  ),
  main = "GSE316055 primary microglia",
  bty = "n"
)

legend(
  "topright",
  legend = c(
    "WT",
    "Trem2KO",
    "TyrobpKO"
  ),
  pch = 21,
  pt.bg = geno_cols,
  col = "#333333",
  bty = "n",
  cex = 0.75
)

legend(
  "bottomright",
  legend = c(
    "Control",
    "A11OC",
    "LPS",
    "OC"
  ),
  pch = stim_pch,
  pt.bg = "#FFFFFF",
  col = "#333333",
  bty = "n",
  cex = 0.75
)

dev.off()

############################################################
# 12. GENE-SYMBOL LOOKUP FOR VST / NORMALIZED COUNTS
############################################################

symbol_for_expr <- gene_symbol_filt[
  match(
    rownames(
      expr_vst
    ),
    names(
      gene_symbol_filt
    )
  )
]

names(
  symbol_for_expr
) <- rownames(
  expr_vst
)

symbol_overlap_total <- sum(
  toupper(
    symbol_for_expr
  ) %in%
    toupper(
      all_frozen_genes
    ),
  na.rm = TRUE
)

cat(
  "Frozen-gene symbols directly resolvable in expression matrix:",
  symbol_overlap_total,
  "\n"
)

if (
  symbol_overlap_total <
    10
) {

  stop(
    paste0(
      "\nFrozen-module gene-symbol mapping is insufficient.\n",
      "Current mapping method: ",
      mapping_method,
      "\n",
      "If the count file uses Ensembl IDs, install AnnotationDbi and org.Mm.eg.db, ",
      "then rerun this same script.\n",
      "Primary DESeq2 outputs produced before this stop remain available."
    )
  )
}

############################################################
# 13. KO / RECEPTOR VALIDATION GATE
############################################################

cat("\nSTEP 10: Trem2/Tyrobp receptor validation gate...\n")

norm_counts <- counts(
  dds_group,
  normalized = TRUE
)

symbol_for_norm <- gene_symbol_filt[
  match(
    rownames(
      norm_counts
    ),
    names(
      gene_symbol_filt
    )
  )
]

names(
  symbol_for_norm
) <- rownames(
  norm_counts
)

find_symbol_row <- function(
  target,
  symbol_lookup,
  expression_matrix
) {

  idx <- which(
    toupper(
      symbol_lookup
    ) ==
      toupper(
        target
      )
  )

  if (
    length(
      idx
    ) ==
      0
  ) {

    return(
      NA_integer_
    )
  }

  if (
    length(
      idx
    ) >
      1
  ) {

    mu <- rowMeans(
      expression_matrix[
        idx,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )

    idx <- idx[
      which.max(
        mu
      )
    ]
  }

  idx[1]
}

gate_genes <- c(
  "Trem2",
  "Tyrobp",
  "Lgals3",
  "Lag3"
)

gate_list <- list()

for (
  g in gate_genes
) {

  idx <- find_symbol_row(
    g,
    symbol_for_norm,
    norm_counts
  )

  if (
    is.na(
      idx
    )
  ) {

    cat(
      "Gate gene not found:",
      g,
      "\n"
    )

    next
  }

  tmp <- data.frame(
    gene = g,
    gene_id = rownames(
      norm_counts
    )[idx],
    sample = colnames(
      norm_counts
    ),
    normalized_count = as.numeric(
      norm_counts[
        idx,
        ]
    ),
    log2_normalized_count = log2(
      as.numeric(
        norm_counts[
          idx,
          ]
      ) +
        1
    ),
    meta,
    stringsAsFactors = FALSE
  )

  gate_list[[g]] <- tmp
}

gate_df <- do.call(
  rbind,
  gate_list
)

write.csv(
  gate_df,
  file.path(
    OUT,
    "12_receptor_gate_normalized_expression.csv"
  ),
  row.names = FALSE
)

gate_summary_list <- list()

gg <- 1

for (
  g in unique(
    gate_df$gene
  )
) {

  for (
    geno in genotypes
  ) {

    for (
      stim in stimuli
    ) {

      vals <- gate_df$log2_normalized_count[
        gate_df$gene == g &
          gate_df$Genotype == geno &
          gate_df$Stimulus == stim
      ]

      gate_summary_list[[gg]] <- data.frame(
        gene = g,
        Genotype = geno,
        Stimulus = stim,
        mean_log2_norm = mean(
          vals
        ),
        sd_log2_norm = sd(
          vals
        ),
        n = length(
          vals
        ),
        stringsAsFactors = FALSE
      )

      gg <- gg + 1
    }
  }
}

gate_summary <- do.call(
  rbind,
  gate_summary_list
)

write.csv(
  gate_summary,
  file.path(
    OUT,
    "13_receptor_gate_group_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 14. FROZEN MODULE SCORING
############################################################

cat("\nSTEP 11: projecting frozen modules...\n")

module_score_df <- data.frame(
  sample = colnames(
    expr_vst
  ),
  stringsAsFactors = FALSE
)

module_overlap_list <- list()

for (
  m in module_order
) {

  requested <- frozen_gene_sets[[
    m
  ]]

  selected_rows <- integer(
    0
  )

  selected_symbols <- character(
    0
  )

  for (
    g in requested
  ) {

    idx <- which(
      toupper(
        symbol_for_expr
      ) ==
        toupper(
          g
        )
    )

    if (
      length(
        idx
      ) >
        0
    ) {

      if (
        length(
          idx
        ) >
          1
      ) {

        mu <- rowMeans(
          expr_vst[
            idx,
            ,
            drop = FALSE
          ],
          na.rm = TRUE
        )

        idx <- idx[
          which.max(
            mu
          )
        ]
      }

      selected_rows <- c(
        selected_rows,
        idx[1]
      )

      selected_symbols <- c(
        selected_symbols,
        g
      )
    }
  }

  selected_rows <- unique(
    selected_rows
  )

  cat(
    m,
    "matched genes:",
    length(
      selected_rows
    ),
    "/",
    length(
      requested
    ),
    "\n"
  )

  module_overlap_list[[m]] <- data.frame(
    module = m,
    requested_gene = requested,
    matched = toupper(
      requested
    ) %in%
      toupper(
        selected_symbols
      ),
    stringsAsFactors = FALSE
  )

  if (
    length(
      selected_rows
    ) <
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

  mm <- expr_vst[
    selected_rows,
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

  module_score_df[[m]] <- colMeans(
    zz,
    na.rm = TRUE
  )
}

module_overlap <- do.call(
  rbind,
  module_overlap_list
)

write.csv(
  module_overlap,
  file.path(
    OUT,
    "14_frozen_module_gene_overlap_audit.csv"
  ),
  row.names = FALSE
)

module_score_df <- cbind(
  module_score_df,
  meta[
    match(
      module_score_df$sample,
      rownames(
        meta
      )
    ),
    ,
    drop = FALSE
  ]
)

write.csv(
  module_score_df,
  file.path(
    OUT,
    "15_frozen_module_scores.csv"
  ),
  row.names = FALSE
)

############################################################
# 15. MODULE-LEVEL LINEAR CONTRAST HELPERS
############################################################

cat("\nSTEP 12: module-level factorial contrasts...\n")

linear_contrast <- function(
  fit,
  L,
  level = 0.95
) {

  b <- coef(
    fit
  )

  V <- vcov(
    fit
  )

  if (
    length(
      L
    ) !=
      length(
        b
      )
  ) {

    stop(
      "Contrast-vector length mismatch."
    )
  }

  names(
    L
  ) <- names(
    b
  )

  est <- sum(
    L *
      b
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

  tval <- est /
    se

  p <- 2 *
    pt(
      -abs(
        tval
      ),
      df = df
    )

  alpha <- 1 -
    level

  crit <- qt(
    1 -
      alpha /
        2,
    df = df
  )

  data.frame(
    estimate = est,
    SE = se,
    df = df,
    t = tval,
    P = p,
    CI_low = est -
      crit *
        se,
    CI_high = est +
      crit *
        se,
    stringsAsFactors = FALSE
  )
}

make_group_fit <- function(
  score,
  dat
) {

  lm(
    score ~
      0 +
      GroupF,
    data = dat
  )
}

group_coef_name <- function(
  group
) {

  paste0(
    "GroupF",
    group
  )
}

make_contrast_vector <- function(
  fit,
  weights
) {

  bnames <- names(
    coef(
      fit
    )
  )

  L <- rep(
    0,
    length(
      bnames
    )
  )

  names(
    L
  ) <- bnames

  for (
    g in names(
      weights
    )
  ) {

    cn <- group_coef_name(
      g
    )

    if (
      !cn %in%
        bnames
    ) {

      stop(
        paste0(
          "Group coefficient not found: ",
          cn
        )
      )
    }

    L[cn] <- weights[
      g
    ]
  }

  L
}

module_contrast_result <- function(
  fit,
  weights,
  label
) {

  L <- make_contrast_vector(
    fit,
    weights
  )

  rr <- linear_contrast(
    fit,
    L
  )

  cbind(
    contrast = label,
    rr,
    stringsAsFactors = FALSE
  )
}

############################################################
# 16. WT STIMULUS-INDUCED MODULE RESPONSES
############################################################

wt_context_list <- list()

ii <- 1

for (
  m in module_order
) {

  dd <- module_score_df

  fit <- make_group_fit(
    dd[[m]],
    dd
  )

  for (
    stim in c(
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    rr <- module_contrast_result(
      fit,
      c(
        setNames(
          1,
          paste0(
            "WT__",
            stim
          )
        ),
        setNames(
          -1,
          "WT__Control"
        )
      ),
      paste0(
        "WT_",
        stim,
        "_vs_Control"
      )
    )

    wt_context_list[[ii]] <- data.frame(
      module = m,
      stimulus = stim,
      estimate = rr$estimate,
      SE = rr$SE,
      df = rr$df,
      t = rr$t,
      P = rr$P,
      CI_low = rr$CI_low,
      CI_high = rr$CI_high,
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

wt_context <- do.call(
  rbind,
  wt_context_list
)

wt_context$BH_FDR_within_stimulus <- NA_real_

for (
  stim in c(
    "A11OC",
    "LPS",
    "OC"
  )
) {

  idx <- which(
    wt_context$stimulus ==
      stim
  )

  wt_context$BH_FDR_within_stimulus[
    idx
  ] <- p.adjust(
    wt_context$P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  wt_context,
  file.path(
    OUT,
    "16_CONTEXT_WT_stimulus_induction_frozen_modules.csv"
  ),
  row.names = FALSE
)

############################################################
# 17. RECEPTOR x STIMULUS MODULE INTERACTIONS
############################################################

module_interaction_list <- list()

ii <- 1

for (
  m in module_order
) {

  dd <- module_score_df

  fit <- make_group_fit(
    dd[[m]],
    dd
  )

  for (
    ko in c(
      "Trem2KO",
      "TyrobpKO"
    )
  ) {

    for (
      stim in c(
        "A11OC",
        "LPS",
        "OC"
      )
    ) {

      # (KO_stim - KO_control) - (WT_stim - WT_control)
      weights <- c(
        setNames(
          1,
          paste0(
            ko,
            "__",
            stim
          )
        ),
        setNames(
          -1,
          paste0(
            ko,
            "__Control"
          )
        ),
        setNames(
          -1,
          paste0(
            "WT__",
            stim
          )
        ),
        setNames(
          1,
          "WT__Control"
        )
      )

      rr <- module_contrast_result(
        fit,
        weights,
        paste0(
          ko,
          "x",
          stim
        )
      )

      class <- if (
        ko ==
          "Trem2KO" &&
          stim ==
            "A11OC"
      ) {

        "PRIMARY"

      } else if (
        ko ==
          "TyrobpKO" &&
          stim ==
            "A11OC"
      ) {

        "VALIDATION"

      } else {

        "SECONDARY"
      }

      module_interaction_list[[ii]] <- data.frame(
        class = class,
        module = m,
        receptor_KO = ko,
        stimulus = stim,
        interaction_beta = rr$estimate,
        SE = rr$SE,
        df = rr$df,
        t = rr$t,
        P = rr$P,
        CI_low = rr$CI_low,
        CI_high = rr$CI_high,
        stringsAsFactors = FALSE
      )

      ii <- ii + 1
    }
  }
}

module_interactions <- do.call(
  rbind,
  module_interaction_list
)

# BH within each prespecified receptor x stimulus family of seven modules.
module_interactions$BH_FDR_7modules <- NA_real_

family_keys <- unique(
  paste(
    module_interactions$receptor_KO,
    module_interactions$stimulus,
    sep = "__"
  )
)

for (
  fk in family_keys
) {

  idx <- which(
    paste(
      module_interactions$receptor_KO,
      module_interactions$stimulus,
      sep = "__"
    ) ==
      fk
  )

  module_interactions$BH_FDR_7modules[
    idx
  ] <- p.adjust(
    module_interactions$P[
      idx
    ],
    method = "BH"
  )
}

# Additional conservative correction across the 14 A11OC module tests.
idx_a11 <- which(
  module_interactions$stimulus ==
    "A11OC"
)

module_interactions$BH_FDR_A11OC_global14 <- NA_real_

module_interactions$BH_FDR_A11OC_global14[
  idx_a11
] <- p.adjust(
  module_interactions$P[
    idx_a11
  ],
  method = "BH"
)

write.csv(
  module_interactions,
  file.path(
    OUT,
    "17_receptor_by_stimulus_frozen_module_interactions.csv"
  ),
  row.names = FALSE
)

primary_module_Trem2 <- module_interactions[
  module_interactions$receptor_KO ==
    "Trem2KO" &
    module_interactions$stimulus ==
      "A11OC",
  ,
  drop = FALSE
]

primary_module_Trem2 <- primary_module_Trem2[
  match(
    module_order,
    primary_module_Trem2$module
  ),
  ,
  drop = FALSE
]

write.csv(
  primary_module_Trem2,
  file.path(
    OUT,
    "18_PRIMARY_Trem2KOxA11OC_frozen_modules.csv"
  ),
  row.names = FALSE
)

validation_module_Tyrobp <- module_interactions[
  module_interactions$receptor_KO ==
    "TyrobpKO" &
    module_interactions$stimulus ==
      "A11OC",
  ,
  drop = FALSE
]

validation_module_Tyrobp <- validation_module_Tyrobp[
  match(
    module_order,
    validation_module_Tyrobp$module
  ),
  ,
  drop = FALSE
]

write.csv(
  validation_module_Tyrobp,
  file.path(
    OUT,
    "19_VALIDATION_TyrobpKOxA11OC_frozen_modules.csv"
  ),
  row.names = FALSE
)

############################################################
# 18. DIRECT KO-vs-WT MODULE EFFECTS UNDER EACH CONDITION
############################################################

direct_module_list <- list()

ii <- 1

for (
  m in module_order
) {

  dd <- module_score_df

  fit <- make_group_fit(
    dd[[m]],
    dd
  )

  for (
    stim in c(
      "Control",
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    for (
      ko in c(
        "Trem2KO",
        "TyrobpKO"
      )
    ) {

      rr <- module_contrast_result(
        fit,
        c(
          setNames(
            1,
            paste0(
              ko,
              "__",
              stim
            )
          ),
          setNames(
            -1,
            paste0(
              "WT__",
              stim
            )
          )
        ),
        paste0(
          ko,
          "_minus_WT_under_",
          stim
        )
      )

      direct_module_list[[ii]] <- data.frame(
        module = m,
        receptor_KO = ko,
        stimulus = stim,
        direct_beta = rr$estimate,
        SE = rr$SE,
        df = rr$df,
        t = rr$t,
        P = rr$P,
        CI_low = rr$CI_low,
        CI_high = rr$CI_high,
        stringsAsFactors = FALSE
      )

      ii <- ii + 1
    }
  }
}

direct_module <- do.call(
  rbind,
  direct_module_list
)

direct_module$BH_FDR_7modules <- NA_real_

direct_keys <- unique(
  paste(
    direct_module$receptor_KO,
    direct_module$stimulus,
    sep = "__"
  )
)

for (
  fk in direct_keys
) {

  idx <- which(
    paste(
      direct_module$receptor_KO,
      direct_module$stimulus,
      sep = "__"
    ) ==
      fk
  )

  direct_module$BH_FDR_7modules[
    idx
  ] <- p.adjust(
    direct_module$P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  direct_module,
  file.path(
    OUT,
    "20_DIRECT_KO_vs_WT_frozen_module_effects.csv"
  ),
  row.names = FALSE
)

############################################################
# 19. RECEPTOR-ROUTING PROFILE
############################################################

cat("\nSTEP 13: building receptor-routing profile...\n")

routing_list <- list()

ii <- 1

for (
  m in module_order
) {

  dd <- module_score_df

  fit <- make_group_fit(
    dd[[m]],
    dd
  )

  for (
    ko in c(
      "Trem2KO",
      "TyrobpKO"
    )
  ) {

    for (
      stim in c(
        "A11OC",
        "LPS",
        "OC"
      )
    ) {

      # WT stimulus response
      wt_resp <- module_contrast_result(
        fit,
        c(
          setNames(
            1,
            paste0(
              "WT__",
              stim
            )
          ),
          setNames(
            -1,
            "WT__Control"
          )
        ),
        "WT_response"
      )

      # KO stimulus response relative to own control
      ko_resp <- module_contrast_result(
        fit,
        c(
          setNames(
            1,
            paste0(
              ko,
              "__",
              stim
            )
          ),
          setNames(
            -1,
            paste0(
              ko,
              "__Control"
            )
          )
        ),
        "KO_response"
      )

      # Formal interaction
      int_resp <- module_contrast_result(
        fit,
        c(
          setNames(
            1,
            paste0(
              ko,
              "__",
              stim
            )
          ),
          setNames(
            -1,
            paste0(
              ko,
              "__Control"
            )
          ),
          setNames(
            -1,
            paste0(
              "WT__",
              stim
            )
          ),
          setNames(
            1,
            "WT__Control"
          )
        ),
        "interaction"
      )

      # Direct stimulated KO-vs-WT
      direct_resp <- module_contrast_result(
        fit,
        c(
          setNames(
            1,
            paste0(
              ko,
              "__",
              stim
            )
          ),
          setNames(
            -1,
            paste0(
              "WT__",
              stim
            )
          )
        ),
        "direct"
      )

      wt_beta <- wt_resp$estimate
      ko_beta <- ko_resp$estimate

      attenuation_fraction <- if (
        is.finite(
          wt_beta
        ) &&
          abs(
            wt_beta
          ) >
            1e-10
      ) {

        1 -
          abs(
            ko_beta
          ) /
            abs(
              wt_beta
            )

      } else {

        NA_real_
      }

      routing_list[[ii]] <- data.frame(
        module = m,
        receptor_KO = ko,
        stimulus = stim,

        WT_stimulus_response =
          wt_beta,

        KO_stimulus_response =
          ko_beta,

        interaction_beta =
          int_resp$estimate,

        interaction_P =
          int_resp$P,

        direct_KO_minus_WT_under_stimulus =
          direct_resp$estimate,

        direct_P =
          direct_resp$P,

        attenuation_fraction_descriptive =
          attenuation_fraction,

        stringsAsFactors = FALSE
      )

      ii <- ii + 1
    }
  }
}

routing_profile <- do.call(
  rbind,
  routing_list
)

routing_profile$interaction_BH_FDR_7modules <- NA_real_

routing_keys <- unique(
  paste(
    routing_profile$receptor_KO,
    routing_profile$stimulus,
    sep = "__"
  )
)

for (
  fk in routing_keys
) {

  idx <- which(
    paste(
      routing_profile$receptor_KO,
      routing_profile$stimulus,
      sep = "__"
    ) ==
      fk
  )

  routing_profile$interaction_BH_FDR_7modules[
    idx
  ] <- p.adjust(
    routing_profile$interaction_P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  routing_profile,
  file.path(
    OUT,
    "21_Result4_receptor_routing_profile.csv"
  ),
  row.names = FALSE
)

a11_routing <- routing_profile[
  routing_profile$stimulus ==
    "A11OC",
  ,
  drop = FALSE
]

a11_routing <- a11_routing[
  order(
    match(
      a11_routing$module,
      module_order
    ),
    match(
      a11_routing$receptor_KO,
      c(
        "Trem2KO",
        "TyrobpKO"
      )
    )
  ),
  ,
  drop = FALSE
]

write.csv(
  a11_routing,
  file.path(
    OUT,
    "22_PRIMARY_A11OC_receptor_routing_profile.csv"
  ),
  row.names = FALSE
)

############################################################
# 20. GROUP SUMMARY FOR ALL FROZEN MODULES
############################################################

module_group_summary_list <- list()

ii <- 1

for (
  m in module_order
) {

  for (
    stim in stimuli
  ) {

    for (
      geno in genotypes
    ) {

      vals <- module_score_df[
        module_score_df$Stimulus ==
          stim &
          module_score_df$Genotype ==
            geno,
        m
      ]

      module_group_summary_list[[ii]] <- data.frame(
        module = m,
        Stimulus = stim,
        Genotype = geno,
        mean_score = mean(
          vals
        ),
        sd_score = sd(
          vals
        ),
        n = length(
          vals
        ),
        stringsAsFactors = FALSE
      )

      ii <- ii + 1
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
# 21A. TARGET-EXCLUDED SENSITIVITY ANALYSIS
############################################################

cat(
  "\nSTEP 14A: target-excluded sensitivity analysis...\n"
)

# The original frozen TREM2-TYROBP-SYK module contains the deleted
# target itself.  To ensure that any receptor-associated signal is not
# driven mechanically by loss of the target transcript, we build:
#
#   Trem2KO sensitivity score  = TYROBP + SYK
#   TyrobpKO sensitivity score = TREM2 + SYK
#
# DAM_effector is already frozen without TREM2/TYROBP and therefore
# does not require an additional target-exclusion variant.

score_gene_set <- function(
  genes,
  score_name
) {

  selected_rows <- integer(
    0
  )

  selected_symbols <- character(
    0
  )

  for (
    g in genes
  ) {

    idx <- which(
      toupper(
        symbol_for_expr
      ) ==
        toupper(
          g
        )
    )

    if (
      length(
        idx
      ) >
        0
    ) {

      if (
        length(
          idx
        ) >
          1
      ) {

        mu <- rowMeans(
          expr_vst[
            idx,
            ,
            drop = FALSE
          ],
          na.rm = TRUE
        )

        idx <- idx[
          which.max(
            mu
          )
        ]
      }

      selected_rows <- c(
        selected_rows,
        idx[1]
      )

      selected_symbols <- c(
        selected_symbols,
        g
      )
    }
  }

  selected_rows <- unique(
    selected_rows
  )

  if (
    length(
      selected_rows
    ) <
      2
  ) {

    stop(
      paste0(
        "Target-excluded score ",
        score_name,
        " matched fewer than 2 genes."
      )
    )
  }

  mm <- expr_vst[
    selected_rows,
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

  list(
    score = colMeans(
      zz,
      na.rm = TRUE
    ),
    matched_genes = selected_symbols,
    matched_rows = rownames(
      expr_vst
    )[
      selected_rows
    ]
  )
}

te_defs <- list(
  Trem2KO = c(
    "Tyrobp",
    "Syk"
  ),
  TyrobpKO = c(
    "Trem2",
    "Syk"
  )
)

te_labels <- c(
  Trem2KO =
    "TREM2_pathway_no_Trem2__Tyrobp_Syk",
  TyrobpKO =
    "TREM2_pathway_no_Tyrobp__Trem2_Syk"
)

te_score_df <- data.frame(
  sample = colnames(
    expr_vst
  ),
  stringsAsFactors = FALSE
)

te_gene_audit_list <- list()

for (
  ko in names(
    te_defs
  )
) {

  sc <- score_gene_set(
    te_defs[[ko]],
    te_labels[[ko]]
  )

  te_score_df[[
    te_labels[[ko]]
  ]] <- sc$score

  te_gene_audit_list[[ko]] <- data.frame(
    receptor_KO = ko,
    score_name = te_labels[[ko]],
    requested_gene = te_defs[[ko]],
    matched = toupper(
      te_defs[[ko]]
    ) %in%
      toupper(
        sc$matched_genes
      ),
    stringsAsFactors = FALSE
  )
}

te_score_df <- cbind(
  te_score_df,
  meta[
    match(
      te_score_df$sample,
      rownames(
        meta
      )
    ),
    ,
    drop = FALSE
  ]
)

te_gene_audit <- do.call(
  rbind,
  te_gene_audit_list
)

write.csv(
  te_gene_audit,
  file.path(
    OUT,
    "24_target_excluded_gene_membership_audit.csv"
  ),
  row.names = FALSE
)

write.csv(
  te_score_df,
  file.path(
    OUT,
    "25_target_excluded_sensitivity_scores.csv"
  ),
  row.names = FALSE
)

te_interaction_list <- list()
ii <- 1

for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  score_col <- te_labels[[ko]]

  fit <- make_group_fit(
    te_score_df[[score_col]],
    te_score_df
  )

  for (
    stim in c(
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    weights <- c(
      setNames(
        1,
        paste0(
          ko,
          "__",
          stim
        )
      ),
      setNames(
        -1,
        paste0(
          ko,
          "__Control"
        )
      ),
      setNames(
        -1,
        paste0(
          "WT__",
          stim
        )
      ),
      setNames(
        1,
        "WT__Control"
      )
    )

    rr <- module_contrast_result(
      fit,
      weights,
      paste0(
        ko,
        "x",
        stim,
        "_target_excluded"
      )
    )

    te_interaction_list[[ii]] <- data.frame(
      receptor_KO = ko,
      score_name = score_col,
      stimulus = stim,
      interaction_beta = rr$estimate,
      SE = rr$SE,
      df = rr$df,
      t = rr$t,
      P = rr$P,
      CI_low = rr$CI_low,
      CI_high = rr$CI_high,
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

te_interactions <- do.call(
  rbind,
  te_interaction_list
)

te_interactions$BH_FDR_6tests <- p.adjust(
  te_interactions$P,
  method = "BH"
)

write.csv(
  te_interactions,
  file.path(
    OUT,
    "26_TARGET_EXCLUDED_receptor_by_stimulus_interactions.csv"
  ),
  row.names = FALSE
)

te_direct_list <- list()
ii <- 1

for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  score_col <- te_labels[[ko]]

  fit <- make_group_fit(
    te_score_df[[score_col]],
    te_score_df
  )

  for (
    stim in c(
      "Control",
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    rr <- module_contrast_result(
      fit,
      c(
        setNames(
          1,
          paste0(
            ko,
            "__",
            stim
          )
        ),
        setNames(
          -1,
          paste0(
            "WT__",
            stim
          )
        )
      ),
      paste0(
        ko,
        "_minus_WT_under_",
        stim,
        "_target_excluded"
      )
    )

    te_direct_list[[ii]] <- data.frame(
      receptor_KO = ko,
      score_name = score_col,
      stimulus = stim,
      direct_beta = rr$estimate,
      SE = rr$SE,
      df = rr$df,
      t = rr$t,
      P = rr$P,
      CI_low = rr$CI_low,
      CI_high = rr$CI_high,
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

te_direct <- do.call(
  rbind,
  te_direct_list
)

te_direct$BH_FDR_8tests <- p.adjust(
  te_direct$P,
  method = "BH"
)

write.csv(
  te_direct,
  file.path(
    OUT,
    "27_TARGET_EXCLUDED_direct_KO_vs_WT_effects.csv"
  ),
  row.names = FALSE
)

############################################################
# 21B. FORMAL TYROBP-vs-TREM2 ROUTING CONTRAST
############################################################

cat(
  "\nSTEP 14B: formal TyrobpKO-vs-Trem2KO routing contrast...\n"
)

# Formal signed comparison:
#
#   [(TyrobpKO_stim - TyrobpKO_ctrl)
#       - (WT_stim - WT_ctrl)]
#   -
#   [(Trem2KO_stim - Trem2KO_ctrl)
#       - (WT_stim - WT_ctrl)]
#
# WT terms cancel, yielding:
#
#   (TyrobpKO_stim - TyrobpKO_ctrl)
#     - (Trem2KO_stim - Trem2KO_ctrl)
#
# Positive beta means the stimulus-induced shift is more positive in
# TyrobpKO than in Trem2KO.  This is a SIGNED formal contrast; the
# absolute-magnitude difference is also retained descriptively.

# ---- Gene-level DESeq2 signed contrast between interaction coefficients ----

gene_router_compare_list <- list()
gene_router_compare_summary_list <- list()

for (
  stim in c(
    "A11OC",
    "LPS",
    "OC"
  )
) {

  trem2_name <- find_interaction_name(
    rn_int,
    "Trem2KO",
    stim
  )

  tyrobp_name <- find_interaction_name(
    rn_int,
    "TyrobpKO",
    stim
  )

  rr <- results(
    dds_int,
    contrast = list(
      c(
        tyrobp_name
      ),
      c(
        trem2_name
      )
    ),
    listValues = c(
      1,
      -1
    ),
    alpha = 0.05
  )

  df <- data.frame(
    gene_id = rownames(
      rr
    ),
    as.data.frame(
      rr
    ),
    stringsAsFactors = FALSE
  )

  df <- add_gene_symbol(
    df
  )

  df$comparison <-
    "TyrobpKO_interaction_minus_Trem2KO_interaction"

  df$stimulus <- stim

  df <- df[
    order(
      df$padj,
      df$pvalue
    ),
    ,
    drop = FALSE
  ]

  gene_router_compare_list[[stim]] <- df

  write.csv(
    df,
    file.path(
      OUT,
      paste0(
        "28_GENELEVEL_TyrobpKO_minus_Trem2KO_interaction_",
        stim,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  gene_router_compare_summary_list[[stim]] <- data.frame(
    stimulus = stim,
    n_padj_lt_0.05 = sum(
      df$padj <
        0.05,
      na.rm = TRUE
    ),
    n_positive_padj_lt_0.05 = sum(
      df$padj <
        0.05 &
        df$log2FoldChange >
          0,
      na.rm = TRUE
    ),
    n_negative_padj_lt_0.05 = sum(
      df$padj <
        0.05 &
        df$log2FoldChange <
          0,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
}

gene_router_compare_summary <- do.call(
  rbind,
  gene_router_compare_summary_list
)

write.csv(
  gene_router_compare_summary,
  file.path(
    OUT,
    "29_GENELEVEL_TyrobpKO_vs_Trem2KO_interaction_summary.csv"
  ),
  row.names = FALSE
)

# ---- Module-level signed formal contrast ----

module_router_compare_list <- list()
ii <- 1

for (
  m in module_order
) {

  fit <- make_group_fit(
    module_score_df[[m]],
    module_score_df
  )

  for (
    stim in c(
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    weights <- c(
      setNames(
        1,
        paste0(
          "TyrobpKO__",
          stim
        )
      ),
      setNames(
        -1,
        "TyrobpKO__Control"
      ),
      setNames(
        -1,
        paste0(
          "Trem2KO__",
          stim
        )
      ),
      setNames(
        1,
        "Trem2KO__Control"
      )
    )

    rr <- module_contrast_result(
      fit,
      weights,
      paste0(
        "TyrobpKO_minus_Trem2KO_routing_",
        stim
      )
    )

    ty_row <- module_interactions[
      module_interactions$module ==
        m &
        module_interactions$receptor_KO ==
          "TyrobpKO" &
        module_interactions$stimulus ==
          stim,
      ,
      drop = FALSE
    ]

    tr_row <- module_interactions[
      module_interactions$module ==
        m &
        module_interactions$receptor_KO ==
          "Trem2KO" &
        module_interactions$stimulus ==
          stim,
      ,
      drop = FALSE
    ]

    module_router_compare_list[[ii]] <- data.frame(
      module = m,
      stimulus = stim,
      signed_difference_beta =
        rr$estimate,
      SE = rr$SE,
      df = rr$df,
      t = rr$t,
      P = rr$P,
      CI_low = rr$CI_low,
      CI_high = rr$CI_high,
      TyrobpKO_interaction_beta =
        ty_row$interaction_beta,
      Trem2KO_interaction_beta =
        tr_row$interaction_beta,
      abs_magnitude_difference_descriptive =
        abs(
          ty_row$interaction_beta
        ) -
        abs(
          tr_row$interaction_beta
        ),
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

module_router_compare <- do.call(
  rbind,
  module_router_compare_list
)

module_router_compare$BH_FDR_7modules_within_stimulus <-
  NA_real_

for (
  stim in c(
    "A11OC",
    "LPS",
    "OC"
  )
) {

  idx <- which(
    module_router_compare$stimulus ==
      stim
  )

  module_router_compare$BH_FDR_7modules_within_stimulus[
    idx
  ] <- p.adjust(
    module_router_compare$P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  module_router_compare,
  file.path(
    OUT,
    "30_MODULELEVEL_TyrobpKO_vs_Trem2KO_formal_routing_contrast.csv"
  ),
  row.names = FALSE
)

############################################################
# 21C. FORMAL LGALS3 BRIDGE ANALYSIS
############################################################

cat(
  "\nSTEP 14C: formal Lgals3 bridge analysis...\n"
)

lgals3_idx <- find_symbol_row(
  "Lgals3",
  symbol_for_norm,
  norm_counts
)

if (
  is.na(
    lgals3_idx
  )
) {

  stop(
    "Lgals3 could not be resolved for formal bridge analysis."
  )
}

lgals3_gene_id <- rownames(
  norm_counts
)[
  lgals3_idx
]

extract_gene_from_result <- function(
  res_object,
  gene_id,
  analysis_class,
  contrast_label
) {

  if (
    !gene_id %in%
      rownames(
        res_object
      )
  ) {

    stop(
      paste0(
        "Gene ID ",
        gene_id,
        " not present in DESeq2 result."
      )
    )
  }

  z <- as.data.frame(
    res_object[
      gene_id,
      ,
      drop = FALSE
    ]
  )

  data.frame(
    gene_id = gene_id,
    gene_symbol = "Lgals3",
    analysis_class = analysis_class,
    contrast = contrast_label,
    baseMean = z$baseMean,
    log2FoldChange = z$log2FoldChange,
    lfcSE = z$lfcSE,
    stat = z$stat,
    P = z$pvalue,
    genomewide_BH_FDR = z$padj,
    stringsAsFactors = FALSE
  )
}

lgals3_tests <- list()
ii <- 1

# WT stimulus induction relative to WT Control.
for (
  stim in c(
    "A11OC",
    "LPS",
    "OC"
  )
) {

  rr <- results(
    dds_group,
    contrast = c(
      "GroupF",
      paste0(
        "WT__",
        stim
      ),
      "WT__Control"
    ),
    alpha = 0.05
  )

  lgals3_tests[[ii]] <- extract_gene_from_result(
    rr,
    lgals3_gene_id,
    "WT_STIMULUS_RESPONSE",
    paste0(
      "WT_",
      stim,
      "_vs_Control"
    )
  )

  ii <- ii + 1
}

# Direct KO-vs-WT under all four conditions.
for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  for (
    stim in c(
      "Control",
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    rr <- results(
      dds_group,
      contrast = c(
        "GroupF",
        paste0(
          ko,
          "__",
          stim
        ),
        paste0(
          "WT__",
          stim
        )
      ),
      alpha = 0.05
    )

    lgals3_tests[[ii]] <- extract_gene_from_result(
      rr,
      lgals3_gene_id,
      "DIRECT_KO_VS_WT",
      paste0(
        ko,
        "_vs_WT_under_",
        stim
      )
    )

    ii <- ii + 1
  }
}

# Formal receptor x stimulus interactions.
for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  for (
    stim in c(
      "A11OC",
      "LPS",
      "OC"
    )
  ) {

    coef_name <- find_interaction_name(
      rn_int,
      ko,
      stim
    )

    rr <- results(
      dds_int,
      name = coef_name,
      alpha = 0.05
    )

    lgals3_tests[[ii]] <- extract_gene_from_result(
      rr,
      lgals3_gene_id,
      "RECEPTOR_X_STIMULUS_INTERACTION",
      paste0(
        ko,
        "x",
        stim
      )
    )

    ii <- ii + 1
  }
}

lgals3_formal <- do.call(
  rbind,
  lgals3_tests
)

lgals3_formal$BH_FDR_across_17_Lgals3_tests <- p.adjust(
  lgals3_formal$P,
  method = "BH"
)

write.csv(
  lgals3_formal,
  file.path(
    OUT,
    "31_FORMAL_Lgals3_genotype_stimulus_interaction_analysis.csv"
  ),
  row.names = FALSE
)

# A compact normalized-expression summary is included for interpretation.
lgals3_norm <- gate_df[
  gate_df$gene ==
    "Lgals3",
  ,
  drop = FALSE
]

lgals3_norm_summary_list <- list()
ii <- 1

for (
  geno in genotypes
) {

  for (
    stim in stimuli
  ) {

    vals <- lgals3_norm$normalized_count[
      lgals3_norm$Genotype ==
        geno &
        lgals3_norm$Stimulus ==
          stim
    ]

    lgals3_norm_summary_list[[ii]] <- data.frame(
      Genotype = geno,
      Stimulus = stim,
      mean_normalized_count = mean(
        vals,
        na.rm = TRUE
      ),
      sd_normalized_count = sd(
        vals,
        na.rm = TRUE
      ),
      n = sum(
        is.finite(
          vals
        )
      ),
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

lgals3_norm_summary <- do.call(
  rbind,
  lgals3_norm_summary_list
)

write.csv(
  lgals3_norm_summary,
  file.path(
    OUT,
    "32_Lgals3_normalized_expression_group_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 21D. FORMAL STIMULUS HETEROGENEITY
############################################################

cat(
  "\nSTEP 14D: formal stimulus heterogeneity...\n"
)

# We test whether the receptor effect differs among the three
# non-control stimuli A11OC, LPS and OC.
#
# This is intentionally separate from the original primary
# receptor x A11OC interaction.
#
# Gene level:
#   within WT + one KO and the three non-control stimuli only,
#   compare:
#       full    ~ Receptor * Stimulus
#       reduced ~ Receptor + Stimulus
#   using DESeq2 LRT.
#   The interaction contributes 2 df.
#
# Module level:
#   the analogous nested linear-model partial F test is used.
#
# This directly tests stimulus heterogeneity of the KO-vs-WT effect.

run_genelevel_stimulus_heterogeneity <- function(
  ko_name
) {

  keep <- meta$Genotype %in%
    c(
      "WT",
      ko_name
    ) &
    meta$Stimulus %in%
      c(
        "A11OC",
        "LPS",
        "OC"
      )

  sub_meta <- meta[
    keep,
    ,
    drop = FALSE
  ]

  sub_meta$ReceptorF <- factor(
    sub_meta$Genotype,
    levels = c(
      "WT",
      ko_name
    )
  )

  sub_meta$Stimulus3F <- factor(
    sub_meta$Stimulus,
    levels = c(
      "A11OC",
      "LPS",
      "OC"
    )
  )

  sub_counts <- counts_filt[
    ,
    rownames(
      sub_meta
    ),
    drop = FALSE
  ]

  dds_lrt <- DESeqDataSetFromMatrix(
    countData = sub_counts,
    colData = sub_meta,
    design = ~
      ReceptorF *
      Stimulus3F
  )

  dds_lrt <- DESeq(
    dds_lrt,
    test = "LRT",
    reduced = ~
      ReceptorF +
      Stimulus3F,
    quiet = TRUE
  )

  rr <- results(
    dds_lrt,
    alpha = 0.05
  )

  out_df <- data.frame(
    gene_id = rownames(
      rr
    ),
    LRT_stat = rr$stat,
    P = rr$pvalue,
    BH_FDR = rr$padj,
    stringsAsFactors = FALSE
  )

  out_df <- add_gene_symbol(
    out_df
  )

  out_df$receptor_KO <- ko_name
  out_df$test <-
    "2df_stimulus_heterogeneity_among_A11OC_LPS_OC"

  out_df <- out_df[
    order(
      out_df$BH_FDR,
      out_df$P
    ),
    ,
    drop = FALSE
  ]

  list(
    result = out_df,
    object = dds_lrt
  )
}

gene_het_trem2 <- run_genelevel_stimulus_heterogeneity(
  "Trem2KO"
)

gene_het_tyrobp <- run_genelevel_stimulus_heterogeneity(
  "TyrobpKO"
)

write.csv(
  gene_het_trem2$result,
  file.path(
    OUT,
    "33_GENELEVEL_2df_stimulus_heterogeneity_Trem2KO.csv"
  ),
  row.names = FALSE
)

write.csv(
  gene_het_tyrobp$result,
  file.path(
    OUT,
    "34_GENELEVEL_2df_stimulus_heterogeneity_TyrobpKO.csv"
  ),
  row.names = FALSE
)

gene_het_summary <- data.frame(
  receptor_KO = c(
    "Trem2KO",
    "TyrobpKO"
  ),
  n_BH_FDR_lt_0.05 = c(
    sum(
      gene_het_trem2$result$BH_FDR <
        0.05,
      na.rm = TRUE
    ),
    sum(
      gene_het_tyrobp$result$BH_FDR <
        0.05,
      na.rm = TRUE
    )
  ),
  stringsAsFactors = FALSE
)

write.csv(
  gene_het_summary,
  file.path(
    OUT,
    "35_GENELEVEL_stimulus_heterogeneity_summary.csv"
  ),
  row.names = FALSE
)

# ---- Module-level formal 2-df partial F test ----

module_het_list <- list()
ii <- 1

for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  keep <- module_score_df$Genotype %in%
    c(
      "WT",
      ko
    ) &
    module_score_df$Stimulus %in%
      c(
        "A11OC",
        "LPS",
        "OC"
      )

  dd <- module_score_df[
    keep,
    ,
    drop = FALSE
  ]

  dd$ReceptorF <- factor(
    dd$Genotype,
    levels = c(
      "WT",
      ko
    )
  )

  dd$Stimulus3F <- factor(
    dd$Stimulus,
    levels = c(
      "A11OC",
      "LPS",
      "OC"
    )
  )

  for (
    m in module_order
  ) {

    dd$score_for_test <- dd[[m]]

    fit_reduced <- lm(
      score_for_test ~
        ReceptorF +
        Stimulus3F,
      data = dd
    )

    fit_full <- lm(
      score_for_test ~
        ReceptorF *
        Stimulus3F,
      data = dd
    )

    aa <- anova(
      fit_reduced,
      fit_full
    )

    module_het_list[[ii]] <- data.frame(
      receptor_KO = ko,
      module = m,
      df1 = aa$Df[2],
      df2 = df.residual(
        fit_full
      ),
      F = aa$F[2],
      P = aa$`Pr(>F)`[2],
      stringsAsFactors = FALSE
    )

    ii <- ii + 1
  }
}

module_heterogeneity <- do.call(
  rbind,
  module_het_list
)

module_heterogeneity$BH_FDR_7modules_within_receptor <-
  NA_real_

for (
  ko in c(
    "Trem2KO",
    "TyrobpKO"
  )
) {

  idx <- which(
    module_heterogeneity$receptor_KO ==
      ko
  )

  module_heterogeneity$BH_FDR_7modules_within_receptor[
    idx
  ] <- p.adjust(
    module_heterogeneity$P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  module_heterogeneity,
  file.path(
    OUT,
    "36_FORMAL_2df_module_stimulus_heterogeneity.csv"
  ),
  row.names = FALSE
)

# Pairwise follow-up contrasts among non-control stimuli.
# These are secondary to the 2-df omnibus.
pair_defs <- list(
  LPS_minus_A11OC =
    c(
      "LPS",
      "A11OC"
    ),
  OC_minus_A11OC =
    c(
      "OC",
      "A11OC"
    ),
  OC_minus_LPS =
    c(
      "OC",
      "LPS"
    )
)

pairwise_het_list <- list()
ii <- 1

for (
  m in module_order
) {

  fit <- make_group_fit(
    module_score_df[[m]],
    module_score_df
  )

  for (
    ko in c(
      "Trem2KO",
      "TyrobpKO"
    )
  ) {

    for (
      pair_name in names(
        pair_defs
      )
    ) {

      stim_a <- pair_defs[[
        pair_name
      ]][1]

      stim_b <- pair_defs[[
        pair_name
      ]][2]

      # Difference in KO-vs-WT effect between two stimuli:
      # (KO_a - WT_a) - (KO_b - WT_b)
      weights <- c(
        setNames(
          1,
          paste0(
            ko,
            "__",
            stim_a
          )
        ),
        setNames(
          -1,
          paste0(
            "WT__",
            stim_a
          )
        ),
        setNames(
          -1,
          paste0(
            ko,
            "__",
            stim_b
          )
        ),
        setNames(
          1,
          paste0(
            "WT__",
            stim_b
          )
        )
      )

      rr <- module_contrast_result(
        fit,
        weights,
        paste0(
          ko,
          "_",
          pair_name
        )
      )

      pairwise_het_list[[ii]] <- data.frame(
        receptor_KO = ko,
        module = m,
        pairwise_contrast = pair_name,
        estimate = rr$estimate,
        SE = rr$SE,
        df = rr$df,
        t = rr$t,
        P = rr$P,
        CI_low = rr$CI_low,
        CI_high = rr$CI_high,
        stringsAsFactors = FALSE
      )

      ii <- ii + 1
    }
  }
}

pairwise_heterogeneity <- do.call(
  rbind,
  pairwise_het_list
)

pairwise_heterogeneity$BH_FDR_7modules_within_receptor_pair <-
  NA_real_

pair_keys <- unique(
  paste(
    pairwise_heterogeneity$receptor_KO,
    pairwise_heterogeneity$pairwise_contrast,
    sep = "__"
  )
)

for (
  pk in pair_keys
) {

  idx <- which(
    paste(
      pairwise_heterogeneity$receptor_KO,
      pairwise_heterogeneity$pairwise_contrast,
      sep = "__"
    ) ==
      pk
  )

  pairwise_heterogeneity$BH_FDR_7modules_within_receptor_pair[
    idx
  ] <- p.adjust(
    pairwise_heterogeneity$P[
      idx
    ],
    method = "BH"
  )
}

write.csv(
  pairwise_heterogeneity,
  file.path(
    OUT,
    "37_SECONDARY_pairwise_module_stimulus_heterogeneity.csv"
  ),
  row.names = FALSE
)

############################################################
# 21E. COMPACT FOUR-ANALYSIS SUMMARY
############################################################

four_analysis_summary <- rbind(
  data.frame(
    analysis = "Target-excluded sensitivity",
    key_test = te_interactions$receptor_KO,
    context = te_interactions$stimulus,
    feature = te_interactions$score_name,
    estimate = te_interactions$interaction_beta,
    P = te_interactions$P,
    adjusted_P = te_interactions$BH_FDR_6tests,
    stringsAsFactors = FALSE
  ),
  data.frame(
    analysis = "TyrobpKO vs Trem2KO routing",
    key_test =
      "TyrobpKO_interaction_minus_Trem2KO_interaction",
    context = module_router_compare$stimulus,
    feature = module_router_compare$module,
    estimate = module_router_compare$signed_difference_beta,
    P = module_router_compare$P,
    adjusted_P =
      module_router_compare$BH_FDR_7modules_within_stimulus,
    stringsAsFactors = FALSE
  ),
  data.frame(
    analysis = "Stimulus heterogeneity",
    key_test = module_heterogeneity$receptor_KO,
    context = "A11OC_vs_LPS_vs_OC_2df",
    feature = module_heterogeneity$module,
    estimate = module_heterogeneity$F,
    P = module_heterogeneity$P,
    adjusted_P =
      module_heterogeneity$BH_FDR_7modules_within_receptor,
    stringsAsFactors = FALSE
  )
)

write.csv(
  four_analysis_summary,
  file.path(
    OUT,
    "38_Result4_four_analysis_compact_summary.csv"
  ),
  row.names = FALSE
)

############################################################
# 22. PRELIMINARY MODULE ROUTING FOREST
############################################################

cat("\nSTEP 14: preliminary A11OC receptor-routing plot...\n")

plot_df <- module_interactions[
  module_interactions$stimulus ==
    "A11OC",
  ,
  drop = FALSE
]

draw_routing_forest <- function() {

  par(
    mar = c(
      5.2,
      10.5,
      2.6,
      1.2
    ),
    family = "sans"
  )

  mod_plot <- rev(
    module_order
  )

  y_base <- seq_along(
    mod_plot
  )

  yoff <- c(
    Trem2KO = 0.14,
    TyrobpKO = -0.14
  )

  xr <- range(
    c(
      plot_df$CI_low,
      plot_df$CI_high,
      0
    ),
    finite = TRUE
  )

  pad <- diff(
    xr
  ) *
    0.08

  if (
    !is.finite(
      pad
    ) ||
      pad ==
        0
  ) {
    pad <- 0.2
  }

  plot(
    NA,
    xlim = xr +
      c(
        -pad,
        pad
      ),
    ylim = c(
      0.5,
      length(
        mod_plot
      ) +
        0.5
    ),
    yaxt = "n",
    xlab = "A11OC response interaction: KO - WT",
    ylab = "",
    main = "A11OC receptor-context routing",
    bty = "n"
  )

  abline(
    v = 0,
    lty = 2,
    col = "#AAAAAA"
  )

  receptor_col <- c(
    Trem2KO = "#365F7D",
    TyrobpKO = "#A45F62"
  )

  receptor_pch <- c(
    Trem2KO = 22,
    TyrobpKO = 24
  )

  for (
    i in seq_along(
      mod_plot
    )
  ) {

    m <- mod_plot[i]

    for (
      ko in c(
        "Trem2KO",
        "TyrobpKO"
      )
    ) {

      rr <- plot_df[
        plot_df$module ==
          m &
          plot_df$receptor_KO ==
            ko,
        ,
        drop = FALSE
      ]

      yy <- y_base[i] +
        yoff[
          ko
        ]

      sig <- rr$BH_FDR_7modules <
        0.05

      segments(
        rr$CI_low,
        yy,
        rr$CI_high,
        yy,
        col = receptor_col[
          ko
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
        rr$interaction_beta,
        yy,
        pch = receptor_pch[
          ko
        ],
        bg = if (
          sig
        ) {
          receptor_col[
            ko
          ]
        } else {
          "#FFFFFF"
        },
        col = receptor_col[
          ko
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
    "bottomright",
    legend = c(
      "Trem2KO x A11OC",
      "TyrobpKO x A11OC"
    ),
    pch = receptor_pch,
    pt.bg = "#FFFFFF",
    col = receptor_col,
    bty = "n",
    cex = 0.72
  )

  mtext(
    "Filled symbols: BH q<0.05 across 7 frozen modules",
    side = 1,
    line = 3.7,
    adj = 1,
    cex = 0.58,
    col = "#666666"
  )
}

pdf(
  file.path(
    OUT,
    "A11OC_receptor_routing_forest_preliminary.pdf"
  ),
  width = 7.8,
  height = 5.8,
  useDingbats = FALSE
)

draw_routing_forest()
dev.off()

png(
  file.path(
    OUT,
    "A11OC_receptor_routing_forest_preliminary.png"
  ),
  width = 7.8,
  height = 5.8,
  units = "in",
  res = 300
)

draw_routing_forest()
dev.off()

############################################################
# 22. SAVE CORE OBJECTS
############################################################

saveRDS(
  dds_int,
  file.path(
    OUT,
    "GSE316055_DESeq2_factorial_object.rds"
  )
)

saveRDS(
  dds_group,
  file.path(
    OUT,
    "GSE316055_DESeq2_group_object.rds"
  )
)

saveRDS(
  vsd,
  file.path(
    OUT,
    "GSE316055_VST_object.rds"
  )
)


saveRDS(
  gene_het_trem2$object,
  file.path(
    OUT,
    "GSE316055_DESeq2_LRT_stimulus_heterogeneity_Trem2KO.rds"
  )
)

saveRDS(
  gene_het_tyrobp$object,
  file.path(
    OUT,
    "GSE316055_DESeq2_LRT_stimulus_heterogeneity_TyrobpKO.rds"
  )
)

############################################################
# 23. RESULT4 FREEZE NOTES
############################################################

freeze_notes <- c(
  "SCI3 Result4 GSE316055 receptor-routing analysis v1.1.0",
  "",
  "BIOLOGICAL QUESTION:",
  "Does TREM2-TYROBP provide a stimulus-dependent execution/routing context for the Galectin-3-responsive DAM-lysosomal programme?",
  "",
  "DATASET:",
  "GSE316055 primary microglia bulk RNA-seq.",
  paste0(
    "GEO records: 72 samples. Usable processed-count profiles in this run: ",
    ncol(
      counts_filt
    ),
    "."
  ),
  "If one processed sample column is completely empty, it is excluded without imputation and the affected cell is analyzed at n=5.",
  "",
  "GENOTYPES:",
  "WT",
  "Trem2KO",
  "TyrobpKO",
  "",
  "CONDITIONS:",
  "Control",
  "A11OC: mixed A11/OC amyloid-beta preparation; PRIMARY AD-relevant stimulus.",
  "LPS: secondary inflammatory specificity context.",
  "OC: OC-only amyloid-beta preparation; secondary amyloid context.",
  "",
  "PRIMARY:",
  "Trem2KO x A11OC interaction.",
  "",
  "PATHWAY-INTERNAL VALIDATION:",
  "TyrobpKO x A11OC interaction.",
  "",
  "SECONDARY:",
  "Trem2KO x LPS",
  "TyrobpKO x LPS",
  "Trem2KO x OC",
  "TyrobpKO x OC",
  "",
  "CONTEXT:",
  "WT stimulus induction relative to WT Control.",
  "",
  "FROZEN MODULE FAMILY:",
  paste(
    module_order,
    collapse = ", "
  ),
  "",
  "MODULE SCORE:",
  "Mean of gene-wise z-scored VST expression across matched frozen genes.",
  "",
  "MULTIPLE TESTING:",
  "BH correction across seven frozen modules within each receptor x stimulus family.",
  "An additional global BH across the 14 A11OC receptor-module tests is retained as a conservative sensitivity statistic.",
  "",
  "INTERPRETATION:",
  "A significant receptor x stimulus interaction means that deletion changes the stimulus-induced module response relative to WT.",
  "It does not by itself establish direct Galectin-3 binding to TREM2 or TYROBP.",
  "",
  "SECONDARY MECHANISTIC FOLLOW-UP ANALYSES ADDED AFTER THE PRIMARY RESULT4 RUN:",
  "1) target-excluded TREM2-pathway sensitivity scores;",
  "2) formal signed TyrobpKO-vs-Trem2KO routing contrast;",
  "3) formal Lgals3 bridge analysis;",
  "4) formal 2-df stimulus heterogeneity across A11OC, LPS and OC.",
  "These analyses do not replace or redefine the original primary Trem2KO x A11OC test.",
  "The primary A11OC interaction remains the prespecified primary Result4 inference.",
  "",
  "TARGET-EXCLUDED SENSITIVITY:",
  "For Trem2KO, the pathway sensitivity score uses Tyrobp + Syk.",
  "For TyrobpKO, the pathway sensitivity score uses Trem2 + Syk.",
  "DAM_effector was already frozen without TREM2/TYROBP.",
  "",
  "FORMAL TYROBP-vs-TREM2 CONTRAST:",
  "The signed contrast tests whether the stimulus-induced shift differs between TyrobpKO and Trem2KO.",
  "Positive beta means the shift is more positive in TyrobpKO; absolute-magnitude difference is descriptive only.",
  "",
  "STIMULUS HETEROGENEITY:",
  "Gene-level heterogeneity uses a 2-df DESeq2 LRT among A11OC/LPS/OC.",
  "Module-level heterogeneity uses the analogous 2-df nested partial F test.",
  "",
  "DESCRIPTIVE ROUTING METRIC:",
  "attenuation_fraction = 1 - abs(KO stimulus response) / abs(WT stimulus response).",
  "Positive values indicate reduced response magnitude in KO; negative values indicate amplification.",
  "This metric is descriptive only and is not used for inferential significance."
)

writeLines(
  freeze_notes,
  file.path(
    OUT,
    "RESULT4_ANALYSIS_FREEZE_NOTES_v1.1.0.txt"
  )
)

############################################################
# 24. SAFE RUNTIME INFO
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
    "DESeq2 loaded: ",
    "DESeq2" %in%
      loadedNamespaces()
  ),
  paste0(
    "Sample-column detection method: ",
    sample_detection_method
  ),
  paste0(
    "Gene-symbol mapping method: ",
    mapping_method
  ),
  paste0(
    "Genes after filter: ",
    nrow(
      counts_filt
    )
  ),
  paste0(
    "Usable samples: ",
    ncol(
      counts_filt
    )
  ),
  paste0(
    "Excluded completely empty processed samples: ",
    length(
      all_missing_pos
    )
  ),
  paste0(
    "Secondary mechanistic follow-ups: target-excluded sensitivity; Tyrobp-vs-Trem2 contrast; Lgals3 formal bridge; 2df stimulus heterogeneity"
  ),
  paste0(
    "Output: ",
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

############################################################
# 25. OUTPUT MANIFEST
############################################################

manifest <- c(
  "SCI3 Result4 GSE316055 receptor-routing pipeline v1.1.0",
  "",
  "METADATA / AUDIT",
  "00_expected_GEO_metadata.csv",
  "01_SOFT_metadata_audit.csv",
  "02_gene_annotation_column_audit.csv",
  "02A_STARcount_header_role_audit.csv",
  "02B_STARcount_header_to_GSM_map.csv",
  "02C_gene_annotation_content_audit.csv",
  "02C_STARcount_numeric_coercion_audit.csv",
  "02E_EXCLUDED_empty_processed_sample.csv",
  "03_resolved_sample_metadata.csv",
  "04_count_and_annotation_audit.csv",
  "",
  "GENE-LEVEL FACTORIAL INTERACTIONS",
  "05_DESeq2_factorial_resultsNames.txt",
  "06_gene_level_interaction_coefficient_map.csv",
  "07_PRIMARY_Trem2KOxA11OC_interaction.csv",
  "07_VALIDATION_TyrobpKOxA11OC_interaction.csv",
  "07_SECONDARY_Trem2KOxLPS_interaction.csv",
  "07_SECONDARY_TyrobpKOxLPS_interaction.csv",
  "07_SECONDARY_Trem2KOxOC_interaction.csv",
  "07_SECONDARY_TyrobpKOxOC_interaction.csv",
  "08_gene_level_interaction_summary.csv",
  "",
  "GENE-LEVEL DIRECT / CONTEXT CONTRASTS",
  "09_CONTEXT_WT_[A11OC/LPS/OC]_vs_Control.csv",
  "10_DIRECT_[Trem2KO/TyrobpKO]_vs_WT_under_[Control/A11OC/LPS/OC].csv",
  "",
  "QC",
  "11_PCA_coordinates.csv",
  "PCA_GSE316055_preliminary.pdf",
  "",
  "RECEPTOR VALIDATION GATE",
  "12_receptor_gate_normalized_expression.csv",
  "13_receptor_gate_group_summary.csv",
  "",
  "FROZEN MODULES",
  "14_frozen_module_gene_overlap_audit.csv",
  "15_frozen_module_scores.csv",
  "16_CONTEXT_WT_stimulus_induction_frozen_modules.csv",
  "17_receptor_by_stimulus_frozen_module_interactions.csv",
  "18_PRIMARY_Trem2KOxA11OC_frozen_modules.csv",
  "19_VALIDATION_TyrobpKOxA11OC_frozen_modules.csv",
  "20_DIRECT_KO_vs_WT_frozen_module_effects.csv",
  "21_Result4_receptor_routing_profile.csv",
  "22_PRIMARY_A11OC_receptor_routing_profile.csv",
  "23_frozen_module_group_summary.csv",
  "",
  "SECONDARY MECHANISTIC FOLLOW-UP: TARGET-EXCLUDED",
  "24_target_excluded_gene_membership_audit.csv",
  "25_target_excluded_sensitivity_scores.csv",
  "26_TARGET_EXCLUDED_receptor_by_stimulus_interactions.csv",
  "27_TARGET_EXCLUDED_direct_KO_vs_WT_effects.csv",
  "",
  "SECONDARY MECHANISTIC FOLLOW-UP: TYROBP-vs-TREM2",
  "28_GENELEVEL_TyrobpKO_minus_Trem2KO_interaction_[A11OC/LPS/OC].csv",
  "29_GENELEVEL_TyrobpKO_vs_Trem2KO_interaction_summary.csv",
  "30_MODULELEVEL_TyrobpKO_vs_Trem2KO_formal_routing_contrast.csv",
  "",
  "SECONDARY MECHANISTIC FOLLOW-UP: LGALS3",
  "31_FORMAL_Lgals3_genotype_stimulus_interaction_analysis.csv",
  "32_Lgals3_normalized_expression_group_summary.csv",
  "",
  "SECONDARY MECHANISTIC FOLLOW-UP: STIMULUS HETEROGENEITY",
  "33_GENELEVEL_2df_stimulus_heterogeneity_Trem2KO.csv",
  "34_GENELEVEL_2df_stimulus_heterogeneity_TyrobpKO.csv",
  "35_GENELEVEL_stimulus_heterogeneity_summary.csv",
  "36_FORMAL_2df_module_stimulus_heterogeneity.csv",
  "37_SECONDARY_pairwise_module_stimulus_heterogeneity.csv",
  "38_Result4_four_analysis_compact_summary.csv",
  "",
  "PRELIMINARY FIGURE",
  "A11OC_receptor_routing_forest_preliminary.pdf",
  "A11OC_receptor_routing_forest_preliminary.png",
  "",
  "R OBJECTS",
  "GSE316055_DESeq2_factorial_object.rds",
  "GSE316055_DESeq2_group_object.rds",
  "GSE316055_VST_object.rds",
  "GSE316055_DESeq2_LRT_stimulus_heterogeneity_Trem2KO.rds",
  "GSE316055_DESeq2_LRT_stimulus_heterogeneity_TyrobpKO.rds",
  "",
  "FREEZE / RUNTIME",
  "RESULT4_ANALYSIS_FREEZE_NOTES_v1.1.0.txt",
  "runtimeInfo_SAFE.txt"
)

writeLines(
  manifest,
  file.path(
    OUT,
    "RESULT4_OUTPUT_MANIFEST_v1.1.0.txt"
  )
)

cat("\n============================================================\n")
cat("SCI3 Result4 GSE316055 receptor-routing v1.1.0 COMPLETE\n")
cat("============================================================\n")
cat("Key files:\n")
cat("  03_resolved_sample_metadata.csv\n")
cat("  08_gene_level_interaction_summary.csv\n")
cat("  12_receptor_gate_normalized_expression.csv\n")
cat("  16_CONTEXT_WT_stimulus_induction_frozen_modules.csv\n")
cat("  18_PRIMARY_Trem2KOxA11OC_frozen_modules.csv\n")
cat("  19_VALIDATION_TyrobpKOxA11OC_frozen_modules.csv\n")
cat("  22_PRIMARY_A11OC_receptor_routing_profile.csv\n")
cat("  26_TARGET_EXCLUDED_receptor_by_stimulus_interactions.csv\n")
cat("  30_MODULELEVEL_TyrobpKO_vs_Trem2KO_formal_routing_contrast.csv\n")
cat("  31_FORMAL_Lgals3_genotype_stimulus_interaction_analysis.csv\n")
cat("  36_FORMAL_2df_module_stimulus_heterogeneity.csv\n")
cat("  38_Result4_four_analysis_compact_summary.csv\n")
cat("\nOutput directory:\n", OUT, "\n")
cat("============================================================\n")

