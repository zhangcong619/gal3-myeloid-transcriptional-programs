# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY.R
#
# Result7 formal analysis
# ============================================================
#
# Biological question
# -------------------
# Do the frozen disease-associated myeloid/microglial programmes
# defined in Results1-6 recur after peripheral surgical injury,
# and are they also detectable in brain-infiltrating peripheral
# myeloid cells in an AD context?
#
# Primary / secondary evidence architecture
# -----------------------------------------
# PRIMARY BULK VALIDATION
#   GSE95426  : aged mouse hippocampus, POCD vs Control (6 vs 6)
#   GSE174412 : aged mouse prefrontal cortex, PND surgery vs Control (3 vs 3)
#
# FROZEN BOUNDARY COMPARATOR
#   GSE213157 : reuse validated Result5 AD x KBxN frozen-module interaction
#               DO NOT REPROCESS
#
# EXPLORATORY SINGLE-CELL SUPPORT
#   GSE298597 : 5xFAD + WT/Tet2KO/Dnmt3aKO bone marrow
#               MAIN       = CD11a-enriched + LPS
#               VALIDATION = CD45-enriched + no LPS
#   IMPORTANT: main vs validation is NEVER tested as LPS vs no-LPS.
#              Genotype contrasts are performed WITHIN stratum only.
#
# Frozen 7 modules
# ----------------
# DAM canonical
# DAM effector
# TREM2-TYROBP-SYK
# Cathepsin/LMP
# NLRP3 inflammasome
# Homeostatic microglia
# TLR4-MyD88-NFkB
#
# Statistical principles
# ----------------------
# 1. Biological sample/mouse is the inferential unit.
# 2. No cell-level pseudoreplication.
# 3. Frozen-module family = 7 modules; BH correction within each contrast.
# 4. Whole-tissue bulk projection is interpreted as programme projection,
#    not proof of microglia-specific transcription.
# 5. GSE298597 genotype contrasts are exploratory because n=2/genotype/stratum.
# 6. No direct LGALS3-LAG3-TREM2 linear receptor cascade is inferred.
# 7. v1.0.1 canonicalizes Phase-0 GSE/GSM identifiers to prevent false encoding mismatches.
# 8. v1.0.7 fixes zero-hit identifier-map construction for GSE174412; zero direct symbol hits now return a true 0-row map instead of mixing 0-row vectors with a scalar mapping_method.
# 9. GSE174412 is parsed directly from its six per-sample FPKM/RPKM supplementary TXT files; expression is log2(FPKM+1) before frozen-module projection.
# 10. GSE95426 remains mapping-limited/supportive-only unless a separately audited GPL22782 sequence reannotation is available.
# 11. GSE298597 cell barcodes are prefixed by GSM before Seurat object creation to prevent cross-sample barcode collisions.
# 12. v1.0.8 fixes GSE298597 Seurat merging by using the S3 merge() generic, audits multi-modality H5 selection, explicitly joins/checks RNA layers for Seurat v5, and uses data-driven PCA dimensions.
# 13. v1.0.9 fixes Seurat metadata assignment after cluster annotation: cluster-named annotation vectors are converted to explicitly cell-indexed metadata before AddMetaData; downstream cell metadata lookups also use rowname-aligned meta.data rather than assuming $ vectors are cell-named.
# 14. v1.0.10 preserves the broad exploratory GSE298597 analysis and adds a clearly labeled post-hoc conservative high-confidence infiltrating-myeloid sensitivity analysis with broad-vs-strict concordance outputs.
#
# Software
# --------
# Base R + limma when available.
# GSE298597 additionally uses Matrix + Seurat if installed.
# This script does NOT install packages.
#
# Input root
# ----------
# E:/AD3/Result 7/
#
# Output
# ------
# E:/AD3/Result 7/SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY_output/
############################################################


options(stringsAsFactors = FALSE)
options(width = 180)

# ============================================================
# 0. Paths
# ============================================================

ROOT <- gal3_path("E:/AD3/Result 7")

GSE95426_DIR <- file.path(ROOT, "GSE95426")
GSE174412_DIR <- file.path(ROOT, "GSE174412")
GSE213157_DIR <- file.path(ROOT, "GSE213157")
GSE298597_DIR <- file.path(ROOT, "GSE298597")

PHASE0_DIR <- file.path(
  ROOT,
  "SCI3_Result7_Phase0_DataAudit_v1.0_output"
)

RESULT5_DIR <- gal3_path("E:/AD3/Result 5/SCI3_Result5_GSE213157_v1.0.1_output")

FROZEN_DIR <- gal3_path("E:/AD3/SCI3_Frozen_External_GeneSets_v1")

OUTDIR <- file.path(
  ROOT,
  "SCI3_Result7_FormalAnalysis_v1.0.10_GSE298597SENSITIVITY_output"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

for (d in c(
  "GSE95426",
  "GSE174412",
  "GSE213157_REUSED",
  "GSE298597",
  "CROSS_DATASET",
  "FIGURES"
)) {
  dir.create(
    file.path(OUTDIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# ============================================================
# 1. Global settings
# ============================================================

RUN_GSE298597_SINGLE_CELL <- TRUE

# Conservative QC for raw 10X H5 exploratory reanalysis.
SC_MIN_COUNTS <- 500
SC_MIN_FEATURES <- 200
SC_MAX_MT_PERCENT <- 20
SC_UPPER_QUANTILE <- 0.995
SC_MIN_CELLS_PER_SAMPLE_FOR_PSEUDOBULK <- 20

# Module gene coverage.
MIN_MODULE_GENES_PRIMARY <- 2L
MIN_TOTAL_FROZEN_GENES_DATASET <- 10L

# Plot colors.
COL_NEG <- "#4B8EB8"
COL_ZERO <- "#F7F7F7"
COL_POS <- "#D95F59"
COL_NS <- "#ECEFF1"
COL_TEXT <- "#202124"
COL_GRID <- "#E6E6E6"

HEAT_PALETTE <- colorRampPalette(
  c(COL_NEG, COL_ZERO, COL_POS)
)(201)


# ============================================================
# 2. Helpers
# ============================================================

msg <- function(...) {
  cat(..., "\n", sep = "")
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

safe_md5 <- function(path, max_bytes = 250 * 1024^2) {

  if (!file.exists(path)) {
    return(NA_character_)
  }

  sz <- file.info(path)$size

  if (is.na(sz) || sz > max_bytes) {
    return(NA_character_)
  }

  unname(tools::md5sum(path))
}

upper_gene <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x <- sub("\\.[0-9]+$", "", x)
  toupper(x)
}

sanitize_filename <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

bh <- function(p) {
  p.adjust(p, method = "BH")
}

sig_symbol <- function(q) {

  if (!is.finite(q)) return("")
  if (q < 0.001) return("***")
  if (q < 0.01) return("**")
  if (q < 0.05) return("*")
  if (q < 0.10) return(".")

  ""
}

effect_color <- function(x, lim = 2) {

  if (!is.finite(x)) {
    return("#FFFFFF")
  }

  x <- max(-lim, min(lim, x))

  idx <- round(
    (x + lim) / (2 * lim) * 200
  ) + 1L

  HEAT_PALETTE[
    max(1L, min(201L, idx))
  ]
}

read_text_lines <- function(path) {

  if (!file.exists(path)) {
    return(character())
  }

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {

    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)

    return(
      readLines(
        con,
        warn = FALSE,
        encoding = "UTF-8"
      )
    )
  }

  readLines(
    path,
    warn = FALSE,
    encoding = "UTF-8"
  )
}


# ============================================================
# 3. Read frozen modules
# ============================================================

MODULE_FILES <- c(
  DAM_canonical = "DAM_canonical_v1.tsv",
  DAM_effector = "DAM_effector_no_TREM2_TYROBP_v1.tsv",
  TREM2_TYROBP_SYK = "TREM2_TYROBP_SYK_core_v1.tsv",
  Cathepsin_LMP = "Cathepsin_LMP_proxy_v1.tsv",
  NLRP3_inflammasome = "NLRP3_inflammasome_core_v1.tsv",
  Homeostatic_Microglia = "Homeostatic_Microglia_core_v1.tsv",
  TLR4_MyD88_NFkB = "TLR4_MyD88_NFkB_core_v1.tsv"
)

MODULE_DISPLAY <- c(
  DAM_canonical = "DAM canonical",
  DAM_effector = "DAM effector",
  TREM2_TYROBP_SYK = "TREM2-TYROBP-SYK",
  Cathepsin_LMP = "Cathepsin-LMP",
  NLRP3_inflammasome = "NLRP3 inflammasome",
  Homeostatic_Microglia = "Homeostatic microglia",
  TLR4_MyD88_NFkB = "TLR4-MyD88-NFkB"
)

read_module_file <- function(path) {

  if (!file.exists(path)) {
    stop("Frozen module file missing: ", path)
  }

  x <- read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  candidates <- c(
    "gene_symbol_mouse",
    "gene_symbol",
    "symbol",
    "gene"
  )

  gc <- candidates[
    candidates %in% colnames(x)
  ]

  if (length(gc) == 0L) {
    stop(
      "No gene-symbol column recognized in frozen module file: ",
      path
    )
  }

  genes <- unique(
    upper_gene(
      x[[gc[1]]]
    )
  )

  genes[
    !is.na(genes) &
    nzchar(genes)
  ]
}

MODULES <- lapply(
  MODULE_FILES,
  function(f) {
    read_module_file(
      file.path(FROZEN_DIR, f)
    )
  }
)

ALL_FROZEN_GENES <- unique(
  unlist(
    MODULES,
    use.names = FALSE
  )
)

module_manifest <- do.call(
  rbind,
  lapply(
    names(MODULES),
    function(m) {
      data.frame(
        module = m,
        display = MODULE_DISPLAY[m],
        gene = MODULES[[m]],
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  module_manifest,
  file.path(
    OUTDIR,
    "00_FROZEN_7MODULE_manifest_used.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 4. Explicit sample mappings frozen from Phase-0
# ============================================================

META_95426 <- data.frame(
  dataset = "GSE95426",
  GSM = c(
    "GSM2510565", "GSM2510566", "GSM2510567",
    "GSM2510568", "GSM2510569", "GSM2510570",
    "GSM2510571", "GSM2510572", "GSM2510573",
    "GSM2510574", "GSM2510575", "GSM2510576"
  ),
  group = c(
    rep("Control", 6),
    rep("POCD", 6)
  ),
  case = c(
    rep(0, 6),
    rep(1, 6)
  ),
  tissue = "hippocampus",
  stringsAsFactors = FALSE
)

META_174412 <- data.frame(
  dataset = "GSE174412",
  GSM = c(
    "GSM5309242", "GSM5309243", "GSM5309244",
    "GSM5309245", "GSM5309246", "GSM5309247"
  ),
  group = c(
    rep("PND", 3),
    rep("Control", 3)
  ),
  case = c(
    rep(1, 3),
    rep(0, 3)
  ),
  tissue = "prefrontal_cortex",
  stringsAsFactors = FALSE
)

META_298597 <- data.frame(
  dataset = "GSE298597",
  GSM = c(
    "GSM9018241", "GSM9018242",
    "GSM9018243", "GSM9018244",
    "GSM9018245", "GSM9018246",
    "GSM9018247", "GSM9018248",
    "GSM9018249", "GSM9018250",
    "GSM9018251", "GSM9018252"
  ),
  stratum = c(
    rep("MAIN_CD11a_LPS", 6),
    rep("VALIDATION_CD45_noLPS", 6)
  ),
  genotype = c(
    "WT", "WT",
    "Tet2KO", "Tet2KO",
    "Dnmt3aKO", "Dnmt3aKO",
    "WT", "WT",
    "Tet2KO", "Tet2KO",
    "Dnmt3aKO", "Dnmt3aKO"
  ),
  enrichment = c(
    rep("CD11a", 6),
    rep("CD45", 6)
  ),
  treatment = c(
    rep("LPS", 6),
    rep("none", 6)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  META_95426,
  file.path(OUTDIR, "GSE95426", "01_FROZEN_sample_mapping.csv"),
  row.names = FALSE
)

write.csv(
  META_174412,
  file.path(OUTDIR, "GSE174412", "01_FROZEN_sample_mapping.csv"),
  row.names = FALSE
)

write.csv(
  META_298597,
  file.path(OUTDIR, "GSE298597", "01_FROZEN_sample_mapping.csv"),
  row.names = FALSE
)


# ============================================================
# 5. Robust consistency check with Phase-0 metadata
# ============================================================
#
# v1.0.1 FIX
# ----------
# The Phase-0 master CSV can contain non-ASCII GEO metadata and may be
# written/read under GB18030 on Windows. The formal GSM mappings themselves
# are ASCII and were resolved from GEO metadata in Phase-0. Therefore:
#
# 1. Read Phase-0 with several encodings.
# 2. Normalize identifiers by EXTRACTING canonical GSE/GSM tokens.
# 3. Compare canonical IDs, not raw strings/encodings.
# 4. Never fail because unrelated free-text metadata has an encoding issue.
# 5. Only stop if a canonical expected GSM truly is absent from a successfully
#    parsed Phase-0 dataset/GSM table.
#
# This specifically prevents a false mismatch caused by CSV encoding/string
# representation while preserving the no-positional-alignment rule.

phase0_master <- file.path(
  PHASE0_DIR,
  "03_MASTER_combined_sample_metadata_FOR_REVIEW.csv"
)

canonical_gse <- function(x) {

  x <- toupper(
    trimws(
      as.character(x)
    )
  )

  out <- rep(
    NA_character_,
    length(x)
  )

  mm <- regexpr(
    "GSE[0-9]+",
    x,
    perl = TRUE
  )

  ok <- mm > 0

  out[ok] <- regmatches(
    x,
    mm
  )[ok]

  out
}

canonical_gsm <- function(x) {

  x <- toupper(
    trimws(
      as.character(x)
    )
  )

  out <- rep(
    NA_character_,
    length(x)
  )

  mm <- regexpr(
    "GSM[0-9]+",
    x,
    perl = TRUE
  )

  ok <- mm > 0

  out[ok] <- regmatches(
    x,
    mm
  )[ok]

  out
}

read_phase0_csv_robust <- function(path) {

  encodings <- c(
    "GB18030",
    "UTF-8-BOM",
    "UTF-8",
    "latin1"
  )

  for (enc in encodings) {

    rr <- try(
      read.csv(
        path,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        fileEncoding = enc
      ),
      silent = TRUE
    )

    if (!inherits(rr, "try-error") &&
        nrow(rr) > 0L &&
        all(c("dataset", "GSM") %in% colnames(rr))) {

      attr(rr, "encoding_used") <- enc
      return(rr)
    }
  }

  NULL
}

expected <- rbind(
  META_95426[, c("dataset", "GSM")],
  META_174412[, c("dataset", "GSM")],
  META_298597[, c("dataset", "GSM")]
)

expected$dataset_canonical <- canonical_gse(
  expected$dataset
)

expected$GSM_canonical <- canonical_gsm(
  expected$GSM
)

phase0_check <- expected[
  ,
  c(
    "dataset",
    "GSM",
    "dataset_canonical",
    "GSM_canonical"
  ),
  drop = FALSE
]

phase0_check$phase0_file_exists <- file.exists(
  phase0_master
)

phase0_check$phase0_encoding_used <- NA_character_
phase0_check$found_in_phase0 <- NA
phase0_check$check_status <- "PHASE0_MASTER_NOT_AVAILABLE"

if (file.exists(
  phase0_master
)) {

  p0 <- read_phase0_csv_robust(
    phase0_master
  )

  if (is.null(p0)) {

    phase0_check$check_status <-
      "PHASE0_MASTER_UNREADABLE_NONFATAL"

    warning(
      paste0(
        "Phase-0 master CSV could not be read robustly. ",
        "Formal analysis will continue using the explicit frozen GSM mappings ",
        "resolved in Phase-0; no positional mapping is used."
      )
    )

  } else {

    enc_used <- attr(
      p0,
      "encoding_used"
    )

    p0$dataset_canonical <- canonical_gse(
      p0$dataset
    )

    p0$GSM_canonical <- canonical_gsm(
      p0$GSM
    )

    p0_ids <- unique(
      paste(
        p0$dataset_canonical,
        p0$GSM_canonical,
        sep = "::"
      )
    )

    expected_ids <- paste(
      phase0_check$dataset_canonical,
      phase0_check$GSM_canonical,
      sep = "::"
    )

    phase0_check$phase0_encoding_used <- enc_used

    phase0_check$found_in_phase0 <-
      expected_ids %in% p0_ids

    phase0_check$check_status <- ifelse(
      phase0_check$found_in_phase0,
      "PASS_CANONICAL_ID_MATCH",
      "MISSING_CANONICAL_ID"
    )

    # Save all canonical Phase-0 IDs as an additional audit.
    p0_id_audit <- unique(
      p0[
        ,
        c(
          "dataset",
          "GSM",
          "dataset_canonical",
          "GSM_canonical"
        ),
        drop = FALSE
      ]
    )

    write.csv(
      p0_id_audit,
      file.path(
        OUTDIR,
        "01A_Phase0_canonical_IDs_parsed.csv"
      ),
      row.names = FALSE
    )

    truly_missing <- phase0_check[
      is.na(phase0_check$found_in_phase0) |
      !phase0_check$found_in_phase0,
      ,
      drop = FALSE
    ]

    if (nrow(truly_missing) > 0L) {

      write.csv(
        truly_missing,
        file.path(
          OUTDIR,
          "01B_Phase0_TRUE_missing_expected_GSMs.csv"
        ),
        row.names = FALSE
      )

      stop(
        paste0(
          "Canonical Phase-0 GSM validation failed for ",
          nrow(truly_missing),
          " expected sample(s). See 01B_Phase0_TRUE_missing_expected_GSMs.csv. ",
          "This is a real ID-level mismatch and analysis is stopped."
        )
      )
    }
  }
}

write.csv(
  phase0_check,
  file.path(
    OUTDIR,
    "01_Phase0_to_Formal_sample_mapping_check.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 6. GEO series-matrix reader
# ============================================================

find_series_matrix <- function(dirpath, gse) {

  ff <- list.files(
    dirpath,
    full.names = TRUE,
    recursive = FALSE
  )

  hit <- ff[
    grepl(
      paste0("^", gse, "_series_matrix\\.txt\\.gz$"),
      basename(ff),
      ignore.case = TRUE
    )
  ]

  if (length(hit) == 0L) {
    return(NA_character_)
  }

  hit[1]
}

read_series_matrix_expression <- function(path) {

  lines <- read_text_lines(path)

  ib <- grep(
    "^!series_matrix_table_begin",
    lines
  )

  ie <- grep(
    "^!series_matrix_table_end",
    lines
  )

  if (length(ib) == 0L ||
      length(ie) == 0L) {
    stop("Series matrix table markers not found: ", path)
  }

  ib <- ib[1]
  ie <- ie[
    ie > ib
  ][1]

  txt <- lines[
    (ib + 1L):(ie - 1L)
  ]

  con <- textConnection(
    paste(txt, collapse = "\n")
  )
  on.exit(close(con), add = TRUE)

  tab <- read.delim(
    con,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "\""
  )

  if (ncol(tab) < 2L) {
    stop("Series matrix contains fewer than 2 columns: ", path)
  }

  ids <- as.character(
    tab[[1]]
  )

  expr <- as.matrix(
    tab[, -1, drop = FALSE]
  )

  storage.mode(expr) <- "numeric"

  rownames(expr) <- ids

  colnames(expr) <- gsub(
    '^"|"$',
    "",
    colnames(expr)
  )

  expr
}


# ============================================================
# 7. Match arbitrary annotation strings to frozen genes
# ============================================================

match_strings_to_frozen_gene <- function(x) {

  x0 <- toupper(
    as.character(x)
  )

  out <- rep(
    NA_character_,
    length(x0)
  )

  # Fast exact match first.
  exact <- x0 %in% ALL_FROZEN_GENES
  out[exact] <- x0[exact]

  unresolved <- which(
    is.na(out) &
    !is.na(x0) &
    nzchar(x0)
  )

  if (length(unresolved) == 0L) {
    return(out)
  }

  frozen_pattern <- paste(
    ALL_FROZEN_GENES,
    collapse = "|"
  )

  # Tokenize annotation text. Only exact tokens matching frozen genes survive.
  for (ii in unresolved) {

    tokens <- unlist(
      strsplit(
        x0[ii],
        "[^A-Z0-9_-]+"
      )
    )

    tokens <- tokens[
      nzchar(tokens)
    ]

    hit <- intersect(
      tokens,
      ALL_FROZEN_GENES
    )

    if (length(hit) == 1L) {
      out[ii] <- hit
    } else if (length(hit) > 1L) {
      # Ambiguous row: leave NA rather than force mapping.
      out[ii] <- NA_character_
    }
  }

  out
}


# ============================================================
# 8. Generic text-table reader for GEO supplementary/raw files
# ============================================================

find_header_line <- function(path, max_lines = 250L) {

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, "rt")
  } else {
    con <- file(path, "rt")
  }

  on.exit(close(con), add = TRUE)

  lines <- readLines(
    con,
    n = max_lines,
    warn = FALSE
  )

  if (length(lines) == 0L) {
    return(1L)
  }

  scores <- vapply(
    lines,
    function(z) {

      fields <- strsplit(
        z,
        "\t",
        fixed = TRUE
      )[[1]]

      if (length(fields) < 2L) {
        return(-Inf)
      }

      s <- 0

      if (any(grepl(
        "gene|symbol|probe|feature|systematic|id",
        fields,
        ignore.case = TRUE
      ))) {
        s <- s + 2
      }

      if (any(grepl(
        "processed|signal|fpkm|rpkm|count|value|expression",
        fields,
        ignore.case = TRUE
      ))) {
        s <- s + 3
      }

      s + log10(length(fields))
    },
    numeric(1)
  )

  if (all(!is.finite(scores))) {
    return(1L)
  }

  which.max(scores)
}

read_geo_text_table <- function(path) {

  skip <- find_header_line(path) - 1L

  tab <- try(
    read.delim(
      path,
      header = TRUE,
      skip = skip,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = "",
      fill = TRUE
    ),
    silent = TRUE
  )

  if (inherits(tab, "try-error")) {
    return(NULL)
  }

  if (nrow(tab) == 0L ||
      ncol(tab) < 2L) {
    return(NULL)
  }

  tab
}


# ============================================================
# 9. Detect gene/value/ID columns in supplementary tables
# ============================================================

score_gene_column <- function(v) {

  g <- match_strings_to_frozen_gene(v)

  sum(
    !is.na(g)
  )
}

select_gene_annotation_column <- function(tab) {

  cn <- colnames(tab)

  candidates <- which(
    grepl(
      "gene|symbol|systematic|description|probe|name|id",
      cn,
      ignore.case = TRUE
    )
  )

  if (length(candidates) == 0L) {
    candidates <- seq_len(ncol(tab))
  }

  scores <- vapply(
    candidates,
    function(j) {
      score_gene_column(
        tab[[j]]
      )
    },
    numeric(1)
  )

  if (max(scores, na.rm = TRUE) <= 0L) {
    return(
      list(
        col = NA_integer_,
        name = NA_character_,
        score = 0L
      )
    )
  }

  j <- candidates[
    which.max(scores)
  ]

  list(
    col = j,
    name = cn[j],
    score = max(scores)
  )
}

select_value_column <- function(tab) {

  cn <- colnames(tab)

  pref_patterns <- c(
    "^gProcessedSignal$",
    "ProcessedSignal",
    "FPKM",
    "RPKM",
    "TPM",
    "normalized",
    "expression",
    "value",
    "count"
  )

  for (pat in pref_patterns) {

    hit <- grep(
      pat,
      cn,
      ignore.case = TRUE
    )

    if (length(hit) > 0L) {

      for (j in hit) {

        vv <- safe_numeric(
          tab[[j]]
        )

        if (sum(is.finite(vv)) >= max(
          10L,
          floor(nrow(tab) * 0.50)
        )) {
          return(
            list(
              col = j,
              name = cn[j]
            )
          )
        }
      }
    }
  }

  # Fallback: numeric column with largest finite count,
  # excluding obvious IDs/coordinates.
  numeric_scores <- vapply(
    seq_len(ncol(tab)),
    function(j) {

      if (grepl(
        "id|feature|probe|row|col|position",
        cn[j],
        ignore.case = TRUE
      )) {
        return(-Inf)
      }

      vv <- safe_numeric(
        tab[[j]]
      )

      sum(is.finite(vv))
    },
    numeric(1)
  )

  if (all(!is.finite(numeric_scores))) {

    return(
      list(
        col = NA_integer_,
        name = NA_character_
      )
    )
  }

  j <- which.max(
    numeric_scores
  )

  list(
    col = j,
    name = cn[j]
  )
}

select_id_column <- function(tab) {

  cn <- colnames(tab)

  pref <- c(
    "^ProbeName$",
    "^ID_REF$",
    "^ID$",
    "^FeatureNum$",
    "probe",
    "feature"
  )

  for (pat in pref) {

    hit <- grep(
      pat,
      cn,
      ignore.case = TRUE
    )

    if (length(hit) > 0L) {

      v <- as.character(
        tab[[hit[1]]]
      )

      if (length(unique(v)) > nrow(tab) * 0.70) {

        return(
          list(
            col = hit[1],
            name = cn[hit[1]]
          )
        )
      }
    }
  }

  list(
    col = 1L,
    name = cn[1]
  )
}


# ============================================================
# 10. Extract TAR safely
# ============================================================

extract_tar_if_needed <- function(tarfile, outdir) {

  dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  existing <- list.files(
    outdir,
    full.names = TRUE,
    recursive = TRUE
  )

  if (length(existing) > 0L) {
    return(existing)
  }

  if (!file.exists(tarfile)) {
    stop("Archive not found: ", tarfile)
  }

  utils::untar(
    tarfile,
    exdir = outdir
  )

  list.files(
    outdir,
    full.names = TRUE,
    recursive = TRUE
  )
}


# ============================================================
# 11. Infer GSM from filename
# ============================================================

gsm_from_filename <- function(path, allowed_gsm) {

  b <- basename(path)

  hit <- allowed_gsm[
    vapply(
      allowed_gsm,
      function(g) {
        grepl(
          g,
          b,
          fixed = TRUE
        )
      },
      logical(1)
    )
  ]

  if (length(hit) == 1L) {
    return(hit)
  }

  NA_character_
}


# ============================================================
# 12. Supplementary-file importer
# ============================================================

import_supplementary_tables <- function(
  extracted_files,
  metadata,
  dataset,
  outdir
) {

  candidate_files <- extracted_files[
    grepl(
      "\\.(txt|tsv|csv)(\\.gz)?$",
      extracted_files,
      ignore.case = TRUE
    )
  ]

  if (length(candidate_files) == 0L) {
    return(NULL)
  }

  audits <- list()
  records <- list()

  for (f in candidate_files) {

    gsm <- gsm_from_filename(
      f,
      metadata$GSM
    )

    # If GSM is absent from filename, try one-to-one title/replicate matching later.
    tab <- read_geo_text_table(f)

    if (is.null(tab)) {
      next
    }

    gsel <- select_gene_annotation_column(tab)
    vsel <- select_value_column(tab)
    idsel <- select_id_column(tab)

    audits[[length(audits) + 1L]] <- data.frame(
      file = basename(f),
      GSM_from_filename = gsm,
      nrow = nrow(tab),
      ncol = ncol(tab),
      id_column = idsel$name,
      gene_annotation_column = gsel$name,
      frozen_gene_hits_in_annotation = gsel$score,
      value_column = vsel$name,
      stringsAsFactors = FALSE
    )

    if (!is.finite(gsel$col) ||
        is.na(gsel$col) ||
        !is.finite(vsel$col) ||
        is.na(vsel$col)) {
      next
    }

    frozen_gene <- match_strings_to_frozen_gene(
      tab[[gsel$col]]
    )

    value <- safe_numeric(
      tab[[vsel$col]]
    )

    id <- as.character(
      tab[[idsel$col]]
    )

    keep <- !is.na(frozen_gene) &
      is.finite(value)

    if (sum(keep) == 0L) {
      next
    }

    rec <- data.frame(
      file = basename(f),
      GSM = gsm,
      feature_id = id[keep],
      frozen_gene = frozen_gene[keep],
      value = value[keep],
      stringsAsFactors = FALSE
    )

    records[[length(records) + 1L]] <- rec
  }

  if (length(audits) > 0L) {

    audit_df <- do.call(
      rbind,
      audits
    )

    write.csv(
      audit_df,
      file.path(
        outdir,
        "02_supplementary_table_column_audit.csv"
      ),
      row.names = FALSE
    )
  }

  if (length(records) == 0L) {
    return(NULL)
  }

  long <- do.call(
    rbind,
    records
  )

  write.csv(
    long,
    file.path(
      outdir,
      "03_supplementary_frozen_gene_rows_detected.csv"
    ),
    row.names = FALSE
  )

  # Only files with a unique GSM can be used automatically.
  long <- long[
    !is.na(long$GSM) &
    long$GSM %in% metadata$GSM,
    ,
    drop = FALSE
  ]

  if (nrow(long) == 0L) {
    return(NULL)
  }

  # Collapse repeated features to gene mean within sample.
  agg <- aggregate(
    value ~ frozen_gene + GSM,
    data = long,
    FUN = mean,
    na.rm = TRUE
  )

  genes <- sort(
    unique(agg$frozen_gene)
  )

  mat <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = nrow(metadata),
    dimnames = list(
      genes,
      metadata$GSM
    )
  )

  for (i in seq_len(nrow(agg))) {
    mat[
      agg$frozen_gene[i],
      agg$GSM[i]
    ] <- agg$value[i]
  }

  mat
}


# ============================================================
# 13. Try mapping series matrix row IDs directly
# ============================================================

map_series_matrix_to_frozen <- function(expr) {

  mapped <- match_strings_to_frozen_gene(
    rownames(expr)
  )

  keep <- !is.na(mapped)

  if (sum(keep) == 0L) {
    return(NULL)
  }

  xx <- expr[
    keep,
    ,
    drop = FALSE
  ]

  g <- mapped[keep]

  # Collapse duplicate rows for the same frozen gene.
  genes <- unique(g)

  out <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = ncol(xx),
    dimnames = list(
      genes,
      colnames(xx)
    )
  )

  for (gg in genes) {
    out[gg, ] <- colMeans(
      xx[
        g == gg,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  }

  out
}


# ============================================================
# 14. Expression transform
# ============================================================

transform_expression_if_needed <- function(
  mat,
  dataset,
  outdir
) {

  finite_vals <- as.numeric(
    mat[
      is.finite(mat)
    ]
  )

  if (length(finite_vals) == 0L) {
    stop(dataset, ": expression matrix has no finite values.")
  }

  q <- quantile(
    finite_vals,
    c(0, 0.25, 0.5, 0.75, 0.99, 1),
    na.rm = TRUE
  )

  # Conservative heuristic:
  # raw intensity / FPKM / RPKM often has upper values >> 30.
  do_log2 <- is.finite(q["99%"]) &&
    q["99%"] > 50

  transformed <- mat

  if (do_log2) {

    if (min(finite_vals, na.rm = TRUE) < 0) {
      # Values already centered/log-like; do not log negative data.
      do_log2 <- FALSE
    } else {
      transformed <- log2(
        pmax(mat, 0) + 1
      )
    }
  }

  audit <- data.frame(
    dataset = dataset,
    min = q[1],
    q25 = q[2],
    median = q[3],
    q75 = q[4],
    q99 = q[5],
    max = q[6],
    log2_plus1_applied = do_log2,
    stringsAsFactors = FALSE
  )

  write.csv(
    audit,
    file.path(
      outdir,
      "04_expression_transform_audit.csv"
    ),
    row.names = FALSE
  )

  transformed
}


# ============================================================
# 14B. GSE174412 robust per-sample FPKM importer / ID mapper
# ============================================================
#
# Why this exists
# ---------------
# GSE174412 supplies one tab-delimited processed FPKM/RPKM text file per GSM.
# In some versions of the pipeline, the direct-symbol mapping branch attempted
# to construct a data.frame with 0 input_id rows, 0 gene_symbol rows, but a
# length-1 mapping_method string when a sample contained no direct frozen-symbol
# IDs. That is a pure coding-length bug, not a biological/data problem.
#
# This implementation is deliberately defensive:
#   * zero-hit mapping branches return TRUE 0-row data.frames;
#   * exact gene symbols are accepted only by exact frozen-gene match;
#   * numeric Entrez IDs are mapped through mouse NCBI gene_info;
#   * Ensembl gene IDs are mapped through a fixed Ensembl GRCm39 release-116 GTF;
#   * optional org.Mm.eg.db mapping is used only if already installed;
#   * no positional ID-to-symbol conversion is allowed;
#   * FPKM/RPKM is transformed as log2(value + 1) explicitly.

empty_id_map <- function() {

  data.frame(
    input_id = character(),
    gene_symbol = character(),
    mapping_method = character(),
    stringsAsFactors = FALSE
  )
}

strip_id_version <- function(x) {

  x <- trimws(as.character(x))
  sub("\\.[0-9]+$", "", x)
}

detect_identifier_type_174412 <- function(ids) {

  x <- trimws(as.character(ids))
  xu <- toupper(x)

  out <- rep("OTHER", length(x))

  out[grepl("^ENSMUSG[0-9]+(\\.[0-9]+)?$", xu)] <- "ENSEMBL_GENE"
  out[grepl("^[0-9]+$", x)] <- "ENTREZID"
  out[grepl("^(NM_|NR_|XM_|XR_)[0-9]+(\\.[0-9]+)?$", xu)] <- "REFSEQ"
  out[xu %in% ALL_FROZEN_GENES] <- "FROZEN_SYMBOL"

  out
}

download_cache_file_174412 <- function(url, dest) {

  if (file.exists(dest) && file.info(dest)$size > 1000) {
    return(TRUE)
  }

  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

  ok <- try(
    suppressWarnings(
      utils::download.file(
        url,
        destfile = dest,
        mode = "wb",
        quiet = TRUE
      )
    ),
    silent = TRUE
  )

  !inherits(ok, "try-error") &&
    file.exists(dest) &&
    is.finite(file.info(dest)$size) &&
    file.info(dest)$size > 1000
}

map_direct_frozen_symbols_174412 <- function(ids) {

  ids0 <- trimws(as.character(ids))
  xu <- upper_gene(ids0)
  hit <- xu %in% ALL_FROZEN_GENES

  # IMPORTANT v1.0.7 fix: if there are no direct hits, return a real
  # zero-row data.frame; never combine 0-length vectors with a scalar.
  if (!any(hit)) {
    return(empty_id_map())
  }

  data.frame(
    input_id = ids0[hit],
    gene_symbol = xu[hit],
    mapping_method = rep(
      "direct_exact_frozen_symbol",
      sum(hit)
    ),
    stringsAsFactors = FALSE
  )
}

map_with_org_mmeg_174412 <- function(ids) {

  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    return(empty_id_map())
  }

  ids0 <- unique(trimws(as.character(ids)))
  ids0 <- ids0[!is.na(ids0) & nzchar(ids0)]

  if (length(ids0) == 0L) {
    return(empty_id_map())
  }

  typ <- detect_identifier_type_174412(ids0)
  pieces <- list()

  keytype_specs <- list(
    ENTREZID = "ENTREZID",
    ENSEMBL_GENE = "ENSEMBL",
    REFSEQ = "REFSEQ"
  )

  for (tp in names(keytype_specs)) {

    z <- ids0[typ == tp]

    if (length(z) == 0L) {
      next
    }

    z_query <- if (tp == "ENSEMBL_GENE") {
      strip_id_version(z)
    } else if (tp == "REFSEQ") {
      strip_id_version(z)
    } else {
      z
    }

    mp <- try(
      AnnotationDbi::mapIds(
        org.Mm.eg.db::org.Mm.eg.db,
        keys = z_query,
        keytype = keytype_specs[[tp]],
        column = "SYMBOL",
        multiVals = "first"
      ),
      silent = TRUE
    )

    if (inherits(mp, "try-error")) {
      next
    }

    sym <- upper_gene(unname(mp))
    keep <- !is.na(sym) & sym %in% ALL_FROZEN_GENES

    if (!any(keep)) {
      next
    }

    pieces[[length(pieces) + 1L]] <- data.frame(
      input_id = z[keep],
      gene_symbol = sym[keep],
      mapping_method = rep(
        paste0("org.Mm.eg.db_", keytype_specs[[tp]]),
        sum(keep)
      ),
      stringsAsFactors = FALSE
    )
  }

  if (length(pieces) == 0L) {
    return(empty_id_map())
  }

  unique(do.call(rbind, pieces))
}

map_entrez_via_ncbi_gene_info_174412 <- function(ids, cache_dir) {

  ids0 <- unique(trimws(as.character(ids)))
  ids0 <- ids0[grepl("^[0-9]+$", ids0)]

  if (length(ids0) == 0L) {
    return(empty_id_map())
  }

  gf <- file.path(
    cache_dir,
    "Mus_musculus.gene_info.gz"
  )

  url <- paste0(
    "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/",
    "Mus_musculus.gene_info.gz"
  )

  if (!download_cache_file_174412(url, gf)) {
    return(empty_id_map())
  }

  gi <- try(
    read.delim(
      gzfile(gf, open = "rt"),
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = ""
    ),
    silent = TRUE
  )

  if (inherits(gi, "try-error") ||
      !all(c("GeneID", "Symbol") %in% colnames(gi))) {
    return(empty_id_map())
  }

  hit <- gi$GeneID %in% ids0

  if (!any(hit)) {
    return(empty_id_map())
  }

  z <- gi[hit, c("GeneID", "Symbol"), drop = FALSE]
  z$gene_symbol <- upper_gene(z$Symbol)
  z <- z[z$gene_symbol %in% ALL_FROZEN_GENES, , drop = FALSE]

  if (nrow(z) == 0L) {
    return(empty_id_map())
  }

  data.frame(
    input_id = as.character(z$GeneID),
    gene_symbol = z$gene_symbol,
    mapping_method = rep(
      "NCBI_Mus_musculus_gene_info_ENTREZID",
      nrow(z)
    ),
    stringsAsFactors = FALSE
  )
}

parse_ensembl_gtf_targets_174412 <- function(gtf_gz, targets) {

  targets <- unique(strip_id_version(targets))
  targets <- targets[grepl("^ENSMUSG[0-9]+$", toupper(targets))]

  if (length(targets) == 0L) {
    return(empty_id_map())
  }

  out <- list()
  con <- gzfile(gtf_gz, open = "rt")
  on.exit(close(con), add = TRUE)

  repeat {

    lines <- readLines(con, n = 50000L, warn = FALSE)

    if (length(lines) == 0L) {
      break
    }

    lines <- lines[!grepl("^#", lines)]

    if (length(lines) == 0L) {
      next
    }

    ff <- strsplit(lines, "\t", fixed = TRUE)

    for (x in ff) {

      if (length(x) < 9L || x[3] != "gene") {
        next
      }

      at <- x[9]

      gid <- sub(
        '.*gene_id "([^"]+)".*',
        '\\1',
        at
      )

      gid <- strip_id_version(gid)

      if (!gid %in% targets) {
        next
      }

      if (!grepl('gene_name "', at, fixed = TRUE)) {
        next
      }

      gname <- sub(
        '.*gene_name "([^"]+)".*',
        '\\1',
        at
      )

      sym <- upper_gene(gname)

      if (!sym %in% ALL_FROZEN_GENES) {
        next
      }

      out[[length(out) + 1L]] <- data.frame(
        input_id = gid,
        gene_symbol = sym,
        mapping_method = "Ensembl116_GRCm39_GTF_gene",
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(out) == 0L) {
    return(empty_id_map())
  }

  unique(do.call(rbind, out))
}

map_ensembl_via_gtf_174412 <- function(ids, cache_dir) {

  ids0 <- unique(trimws(as.character(ids)))
  typ <- detect_identifier_type_174412(ids0)
  z <- ids0[typ == "ENSEMBL_GENE"]

  if (length(z) == 0L) {
    return(empty_id_map())
  }

  gtf <- file.path(
    cache_dir,
    "Mus_musculus.GRCm39.116.gtf.gz"
  )

  url <- paste0(
    "https://ftp.ensembl.org/pub/release-116/gtf/",
    "mus_musculus/Mus_musculus.GRCm39.116.gtf.gz"
  )

  if (!download_cache_file_174412(url, gtf)) {
    return(empty_id_map())
  }

  mp <- parse_ensembl_gtf_targets_174412(
    gtf,
    z
  )

  if (nrow(mp) > 0L) {
    # GTF mapping uses version-stripped Ensembl IDs.
    mp$input_id <- strip_id_version(mp$input_id)
  }

  mp
}

build_identifier_map_174412 <- function(ids, outdir) {

  ids0 <- unique(trimws(as.character(ids)))
  ids0 <- ids0[!is.na(ids0) & nzchar(ids0)]

  if (length(ids0) == 0L) {
    return(empty_id_map())
  }

  cache_dir <- file.path(
    GSE174412_DIR,
    "IDENTIFIER_MAPPING_CACHE_SHARED"
  )

  dir.create(
    cache_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  pieces <- list()

  # 1. Exact direct frozen symbols.
  d1 <- map_direct_frozen_symbols_174412(ids0)
  if (nrow(d1) > 0L) {
    pieces[[length(pieces) + 1L]] <- d1
  }

  # Determine unresolved IDs after canonicalized comparison.
  mapped_input <- if (length(pieces) > 0L) {
    unique(do.call(rbind, pieces)$input_id)
  } else {
    character()
  }

  unresolved <- ids0[!ids0 %in% mapped_input]

  # 2. Installed Bioconductor mapping, if available.
  d2 <- map_with_org_mmeg_174412(unresolved)
  if (nrow(d2) > 0L) {
    pieces[[length(pieces) + 1L]] <- d2
  }

  mapped_input <- if (length(pieces) > 0L) {
    unique(do.call(rbind, pieces)$input_id)
  } else {
    character()
  }

  unresolved <- ids0[!ids0 %in% mapped_input]

  # 3. NCBI Entrez fallback.
  d3 <- map_entrez_via_ncbi_gene_info_174412(
    unresolved,
    cache_dir
  )

  if (nrow(d3) > 0L) {
    pieces[[length(pieces) + 1L]] <- d3
  }

  # 4. Ensembl fallback.
  mapped_input <- if (length(pieces) > 0L) {
    unique(do.call(rbind, pieces)$input_id)
  } else {
    character()
  }

  unresolved <- ids0[!ids0 %in% mapped_input]

  d4 <- map_ensembl_via_gtf_174412(
    unresolved,
    cache_dir
  )

  if (nrow(d4) > 0L) {
    pieces[[length(pieces) + 1L]] <- d4
  }

  if (length(pieces) == 0L) {
    mapping <- empty_id_map()
  } else {
    mapping <- unique(do.call(rbind, pieces))
  }

  # Keep only frozen genes and one unambiguous symbol per input ID.
  if (nrow(mapping) > 0L) {

    mapping$gene_symbol <- upper_gene(mapping$gene_symbol)
    mapping <- mapping[
      mapping$gene_symbol %in% ALL_FROZEN_GENES,
      ,
      drop = FALSE
    ]

    if (nrow(mapping) > 0L) {

      split_map <- split(
        mapping$gene_symbol,
        mapping$input_id
      )

      unambiguous_ids <- names(split_map)[
        vapply(
          split_map,
          function(z) length(unique(z)) == 1L,
          logical(1)
        )
      ]

      mapping <- mapping[
        mapping$input_id %in% unambiguous_ids,
        ,
        drop = FALSE
      ]

      mapping <- mapping[
        !duplicated(mapping$input_id),
        ,
        drop = FALSE
      ]
    }
  }

  write.csv(
    mapping,
    file.path(
      outdir,
      "05B_GSE174412_identifier_to_frozen_gene_mapping_v1.0.9.csv"
    ),
    row.names = FALSE
  )

  mapping
}

read_fpkm_table_174412 <- function(path) {

  # First try conventional tab-delimited header.
  z <- try(
    read.delim(
      path,
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = "",
      fill = TRUE
    ),
    silent = TRUE
  )

  if (!inherits(z, "try-error") &&
      nrow(z) > 0L &&
      ncol(z) >= 2L) {
    return(z)
  }

  # Headerless fallback. This does NOT infer biology; it only assigns
  # generic column names before explicit ID/value-column auditing.
  z <- read.delim(
    path,
    header = FALSE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    fill = TRUE
  )

  colnames(z) <- paste0(
    "V",
    seq_len(ncol(z))
  )

  z
}

choose_fpkm_columns_174412 <- function(tab) {

  cn <- colnames(tab)

  # Value column: prefer an explicit FPKM/RPKM field.
  value_candidates <- grep(
    "FPKM|RPKM|TPM|EXPRESSION|VALUE",
    cn,
    ignore.case = TRUE
  )

  value_col <- NA_integer_

  if (length(value_candidates) > 0L) {

    for (j in rev(value_candidates)) {

      vv <- safe_numeric(tab[[j]])

      if (sum(is.finite(vv)) >= max(10L, floor(0.8 * nrow(tab)))) {
        value_col <- j
        break
      }
    }
  }

  # Numeric-column fallback, preferring the rightmost high-numeric-fraction
  # column because simple processed files often store ID then FPKM.
  if (is.na(value_col)) {

    frac_num <- vapply(
      seq_len(ncol(tab)),
      function(j) {
        vv <- safe_numeric(tab[[j]])
        mean(is.finite(vv))
      },
      numeric(1)
    )

    eligible <- which(frac_num >= 0.80)

    if (length(eligible) > 0L) {
      value_col <- tail(eligible, 1L)
    }
  }

  # Identifier column: prefer gene/id fields excluding chosen value column.
  id_candidates <- grep(
    "GENE.*ID|GENE$|SYMBOL|ID$|ID_REF|ENSEMBL|ENTREZ|REFSEQ|NAME",
    cn,
    ignore.case = TRUE
  )

  id_candidates <- setdiff(
    id_candidates,
    value_col
  )

  if (length(id_candidates) > 0L) {
    id_col <- id_candidates[1]
  } else {
    nonvalue <- setdiff(seq_len(ncol(tab)), value_col)
    id_col <- nonvalue[1]
  }

  list(
    id_col = id_col,
    id_name = cn[id_col],
    value_col = value_col,
    value_name = if (is.na(value_col)) NA_character_ else cn[value_col]
  )
}

load_gse174412_fpkm_expression <- function(
  dirpath,
  metadata,
  outdir
) {

  tar_candidates <- list.files(
    dirpath,
    pattern = "_RAW\\.tar$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(tar_candidates) == 0L) {
    stop("GSE174412_RAW.tar not found.")
  }

  extract_dir <- file.path(
    outdir,
    "RAW_EXTRACTED"
  )

  if (!dir.exists(extract_dir) ||
      length(list.files(extract_dir, recursive = TRUE)) == 0L) {

    msg("Extracting GSE174412_RAW.tar...")

    dir.create(
      extract_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    utils::untar(
      tar_candidates[1],
      exdir = extract_dir
    )
  }

  files <- list.files(
    extract_dir,
    full.names = TRUE,
    recursive = TRUE
  )

  txt_files <- files[
    grepl("\\.txt(\\.gz)?$", files, ignore.case = TRUE)
  ]

  if (length(txt_files) < nrow(metadata)) {
    stop(
      "GSE174412: fewer processed TXT files than expected biological samples."
    )
  }

  sample_records <- list()
  audit_rows <- list()
  all_ids <- character()

  # First pass: parse files and lock GSM->file->ID/value columns.
  for (gsm in metadata$GSM) {

    hit <- txt_files[
      grepl(gsm, basename(txt_files), fixed = TRUE)
    ]

    if (length(hit) != 1L) {
      stop(
        "GSE174412: expected exactly one processed TXT file for ",
        gsm,
        "; found ",
        length(hit),
        "."
      )
    }

    f <- hit[1]

    msg(
      "Parsing GSE174412 ",
      gsm,
      ": ",
      basename(f)
    )

    tab <- read_fpkm_table_174412(f)
    sel <- choose_fpkm_columns_174412(tab)

    if (is.na(sel$value_col) ||
        is.na(sel$id_col)) {
      stop(
        "GSE174412: could not identify ID/FPKM columns in ",
        basename(f),
        "."
      )
    }

    ids <- trimws(as.character(tab[[sel$id_col]]))
    vals <- safe_numeric(tab[[sel$value_col]])

    keep <- !is.na(ids) &
      nzchar(ids) &
      is.finite(vals) &
      vals >= 0

    ids <- ids[keep]
    vals <- vals[keep]

    if (length(ids) < 100L) {
      stop(
        "GSE174412: fewer than 100 valid ID/value rows parsed from ",
        basename(f),
        "; column identification is unsafe."
      )
    }

    sample_records[[gsm]] <- data.frame(
      input_id = ids,
      value_raw = vals,
      stringsAsFactors = FALSE
    )

    all_ids <- c(all_ids, ids)

    typ <- detect_identifier_type_174412(ids)

    audit_rows[[length(audit_rows) + 1L]] <- data.frame(
      GSM = gsm,
      file = basename(f),
      n_rows_table = nrow(tab),
      n_valid_expression_rows = length(ids),
      id_column = sel$id_name,
      value_column = sel$value_name,
      n_direct_frozen_symbol_ids = sum(
        upper_gene(ids) %in% ALL_FROZEN_GENES
      ),
      predominant_identifier_type = names(
        sort(table(typ), decreasing = TRUE)
      )[1],
      stringsAsFactors = FALSE
    )
  }

  audit_df <- do.call(rbind, audit_rows)

  write.csv(
    audit_df,
    file.path(
      outdir,
      "05A_GSE174412_per_sample_FPKM_parse_audit_v1.0.7.csv"
    ),
    row.names = FALSE
  )

  mapping <- build_identifier_map_174412(
    unique(all_ids),
    outdir
  )

  if (nrow(mapping) == 0L) {
    stop(
      paste0(
        "GSE174412: identifier mapping completed but no frozen genes were recovered. ",
        "Review 05A and 05B audit files. No positional mapping was attempted."
      )
    )
  }

  recovered_genes <- sort(unique(mapping$gene_symbol))

  if (length(recovered_genes) < MIN_TOTAL_FROZEN_GENES_DATASET) {
    stop(
      paste0(
        "GSE174412: only ",
        length(recovered_genes),
        " unique frozen genes were mapped; at least ",
        MIN_TOTAL_FROZEN_GENES_DATASET,
        " are required. Review ID mapping audit rather than relaxing the threshold."
      )
    )
  }

  expr <- matrix(
    NA_real_,
    nrow = length(recovered_genes),
    ncol = nrow(metadata),
    dimnames = list(
      recovered_genes,
      metadata$GSM
    )
  )

  gene_sample_audit <- list()

  for (gsm in metadata$GSM) {

    rec <- sample_records[[gsm]]

    # Direct mappings may retain original case; numeric/Ensembl mapping uses
    # canonical IDs. Match exact first, then version-stripped Ensembl fallback.
    mp <- mapping

    idx_exact <- match(
      rec$input_id,
      mp$input_id
    )

    # Ensembl version fallback.
    miss <- is.na(idx_exact)

    if (any(miss)) {
      idx_strip <- match(
        strip_id_version(rec$input_id[miss]),
        strip_id_version(mp$input_id)
      )
      idx_exact[miss] <- idx_strip
    }

    gene <- mp$gene_symbol[idx_exact]

    use <- !is.na(gene) &
      gene %in% recovered_genes &
      is.finite(rec$value_raw)

    dd <- data.frame(
      gene_symbol = gene[use],
      value_raw = rec$value_raw[use],
      stringsAsFactors = FALSE
    )

    if (nrow(dd) == 0L) {
      next
    }

    # If more than one input ID maps to the same frozen gene, average the
    # submitted normalized expression values within the sample.
    aa <- aggregate(
      value_raw ~ gene_symbol,
      data = dd,
      FUN = mean,
      na.rm = TRUE
    )

    expr[
      aa$gene_symbol,
      gsm
    ] <- aa$value_raw

    gene_sample_audit[[gsm]] <- data.frame(
      GSM = gsm,
      n_mapped_frozen_gene_rows = nrow(dd),
      n_unique_frozen_genes = nrow(aa),
      stringsAsFactors = FALSE
    )
  }

  gsa <- do.call(rbind, gene_sample_audit)

  write.csv(
    gsa,
    file.path(
      outdir,
      "05C_GSE174412_sample_frozen_gene_coverage_v1.0.7.csv"
    ),
    row.names = FALSE
  )

  # Require each retained frozen gene to be available in every biological
  # sample so downstream z-scoring is based on a common gene set.
  complete_gene <- rowSums(is.finite(expr)) == ncol(expr)
  expr <- expr[complete_gene, , drop = FALSE]

  if (nrow(expr) < MIN_TOTAL_FROZEN_GENES_DATASET) {
    stop(
      paste0(
        "GSE174412: after enforcing complete six-sample coverage, only ",
        nrow(expr),
        " frozen genes remain. Review 05C audit."
      )
    )
  }

  # GEO states these processed files contain FPKM/RPKM-like normalized
  # expression. Use one explicit transform for all six samples.
  expr_log <- log2(expr + 1)

  transform_audit <- data.frame(
    dataset = "GSE174412",
    source = "per-sample GEO processed FPKM/RPKM TXT files",
    n_frozen_genes_complete = nrow(expr_log),
    n_samples = ncol(expr_log),
    transform = "log2(FPKM_or_RPKM + 1)",
    stringsAsFactors = FALSE
  )

  write.csv(
    transform_audit,
    file.path(
      outdir,
      "05D_GSE174412_FPKM_transform_audit_v1.0.7.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    data.frame(
      gene = rownames(expr_log),
      expr_log,
      check.names = FALSE
    ),
    file.path(
      outdir,
      "06_frozen_gene_expression_matrix_used.csv"
    ),
    row.names = FALSE
  )

  list(
    expression = expr_log,
    source = "GSE174412_per_sample_FPKM_TXT_log2plus1",
    status = "PASS_FORMAL_FPKM_ID_MAPPED"
  )
}

# ============================================================
# 15. Load a bulk dataset robustly
# ============================================================

load_bulk_frozen_expression <- function(
  dataset,
  dirpath,
  metadata
) {

  outdir <- file.path(
    OUTDIR,
    dataset
  )

  series_file <- find_series_matrix(
    dirpath,
    dataset
  )

  series_expr <- NULL
  series_frozen <- NULL

  if (!is.na(series_file)) {

    msg(
      dataset,
      ": reading series matrix..."
    )

    series_expr <- read_series_matrix_expression(
      series_file
    )

    # Exact GSM alignment only.
    present <- metadata$GSM[
      metadata$GSM %in% colnames(series_expr)
    ]

    if (length(present) == nrow(metadata)) {

      series_expr <- series_expr[
        ,
        metadata$GSM,
        drop = FALSE
      ]

      series_frozen <- map_series_matrix_to_frozen(
        series_expr
      )
    }
  }

  series_hits <- if (is.null(series_frozen)) {
    0L
  } else {
    nrow(series_frozen)
  }

  # Supplementary RAW archive fallback / confirmation.
  tar_candidates <- list.files(
    dirpath,
    pattern = "_RAW\\.tar$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  supplementary_frozen <- NULL

  if (length(tar_candidates) > 0L) {

    extract_dir <- file.path(
      outdir,
      "RAW_EXTRACTED"
    )

    extracted <- extract_tar_if_needed(
      tar_candidates[1],
      extract_dir
    )

    supplementary_frozen <- import_supplementary_tables(
      extracted,
      metadata,
      dataset,
      outdir
    )
  }

  supplementary_hits <- if (
    is.null(supplementary_frozen)
  ) {
    0L
  } else {
    nrow(supplementary_frozen)
  }

  selection_audit <- data.frame(
    dataset = dataset,
    series_matrix_frozen_genes = series_hits,
    supplementary_frozen_genes = supplementary_hits,
    selected_source = NA_character_,
    stringsAsFactors = FALSE
  )

  # Prefer source with larger frozen-gene coverage.
  # If both valid, series matrix is preferred when coverage ties,
  # because it is generally submitter-processed and sample-aligned.
  if (series_hits >= supplementary_hits &&
      series_hits >= MIN_TOTAL_FROZEN_GENES_DATASET) {

    selected <- series_frozen
    source <- "series_matrix"

  } else if (
    supplementary_hits >= MIN_TOTAL_FROZEN_GENES_DATASET
  ) {

    selected <- supplementary_frozen
    source <- "supplementary_RAW_or_processed_files"

  } else {

    selection_audit$selected_source <- "MAPPING_REVIEW_REQUIRED"

    write.csv(
      selection_audit,
      file.path(
        outdir,
        "05_expression_source_selection_audit.csv"
      ),
      row.names = FALSE
    )

    stop(
      dataset,
      ": fewer than ",
      MIN_TOTAL_FROZEN_GENES_DATASET,
      " unique frozen genes could be mapped automatically. ",
      "Do not force probe/gene mapping. Review 02-05 audit files."
    )
  }

  selection_audit$selected_source <- source

  write.csv(
    selection_audit,
    file.path(
      outdir,
      "05_expression_source_selection_audit.csv"
    ),
    row.names = FALSE
  )

  # Verify exact sample order.
  missing_samples <- setdiff(
    metadata$GSM,
    colnames(selected)
  )

  if (length(missing_samples) > 0L) {
    stop(
      dataset,
      ": selected expression source missing GSM(s): ",
      paste(missing_samples, collapse = ", ")
    )
  }

  selected <- selected[
    ,
    metadata$GSM,
    drop = FALSE
  ]

  selected <- transform_expression_if_needed(
    selected,
    dataset,
    outdir
  )

  write.csv(
    data.frame(
      gene = rownames(selected),
      selected,
      check.names = FALSE
    ),
    file.path(
      outdir,
      "06_frozen_gene_expression_matrix_used.csv"
    ),
    row.names = FALSE
  )

  list(
    expression = selected,
    source = source
  )
}


# ============================================================
# 16. Module coverage and scoring
# ============================================================

score_modules <- function(
  expr,
  metadata,
  dataset,
  outdir
) {

  expr_genes <- upper_gene(
    rownames(expr)
  )

  rownames(expr) <- expr_genes

  coverage <- do.call(
    rbind,
    lapply(
      names(MODULES),
      function(m) {

        present <- intersect(
          MODULES[[m]],
          expr_genes
        )

        data.frame(
          dataset = dataset,
          module = m,
          display = MODULE_DISPLAY[m],
          n_frozen = length(MODULES[[m]]),
          n_present = length(present),
          coverage_fraction = length(present) / length(MODULES[[m]]),
          genes_present = paste(
            present,
            collapse = ";"
          ),
          stringsAsFactors = FALSE
        )
      }
    )
  )

  write.csv(
    coverage,
    file.path(
      outdir,
      "07_frozen_module_gene_coverage.csv"
    ),
    row.names = FALSE
  )

  # Gene-wise z-score across biological samples.
  z <- t(
    apply(
      expr,
      1,
      function(v) {

        s <- sd(
          v,
          na.rm = TRUE
        )

        if (!is.finite(s) ||
            s == 0) {
          return(
            rep(
              NA_real_,
              length(v)
            )
          )
        }

        (
          v - mean(v, na.rm = TRUE)
        ) / s
      }
    )
  )

  colnames(z) <- colnames(expr)
  rownames(z) <- rownames(expr)

  score <- matrix(
    NA_real_,
    nrow = length(MODULES),
    ncol = ncol(expr),
    dimnames = list(
      names(MODULES),
      colnames(expr)
    )
  )

  for (m in names(MODULES)) {

    gg <- intersect(
      MODULES[[m]],
      rownames(z)
    )

    if (length(gg) >= MIN_MODULE_GENES_PRIMARY) {

      score[m, ] <- colMeans(
        z[
          gg,
          ,
          drop = FALSE
        ],
        na.rm = TRUE
      )
    }
  }

  score_df <- data.frame(
    dataset = dataset,
    GSM = colnames(score),
    t(score),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  score_df <- merge(
    metadata,
    score_df,
    by = c("dataset", "GSM"),
    all.x = TRUE,
    sort = FALSE
  )

  score_df <- score_df[
    match(
      metadata$GSM,
      score_df$GSM
    ),
    ,
    drop = FALSE
  ]

  write.csv(
    score_df,
    file.path(
      outdir,
      "08_frozen_module_sample_scores.csv"
    ),
    row.names = FALSE
  )

  list(
    scores = score,
    score_df = score_df,
    coverage = coverage
  )
}


# ============================================================
# 17. Module-level case-control statistics
# ============================================================

fit_module_case_control <- function(
  score,
  metadata,
  dataset,
  case_label,
  control_label,
  outdir
) {

  # Exact sample alignment.
  score <- score[
    ,
    metadata$GSM,
    drop = FALSE
  ]

  group <- factor(
    metadata$group,
    levels = c(
      control_label,
      case_label
    )
  )

  valid_modules <- rownames(score)[
    rowSums(
      is.finite(score)
    ) == ncol(score)
  ]

  if (length(valid_modules) == 0L) {
    stop(dataset, ": no complete module score rows available.")
  }

  Y <- score[
    valid_modules,
    ,
    drop = FALSE
  ]

  if (requireNamespace(
    "limma",
    quietly = TRUE
  )) {

    design <- model.matrix(
      ~ 0 + group
    )

    colnames(design) <- levels(group)

    fit <- limma::lmFit(
      Y,
      design
    )

    cont <- limma::makeContrasts(
      contrasts = paste0(
        case_label,
        "-",
        control_label
      ),
      levels = design
    )

    fit2 <- limma::contrasts.fit(
      fit,
      cont
    )

    fit2 <- limma::eBayes(
      fit2
    )

    tt <- limma::topTable(
      fit2,
      number = Inf,
      sort.by = "none"
    )

    tt$module <- rownames(tt)

    res <- data.frame(
      dataset = dataset,
      contrast = paste0(
        case_label,
        "_vs_",
        control_label
      ),
      module = tt$module,
      effect_beta = tt$logFC,
      SE = fit2$stdev.unscaled[, 1] *
        sqrt(fit2$s2.post),
      t = tt$t,
      P = tt$P.Value,
      stringsAsFactors = FALSE
    )

  } else {

    # Base-R fallback.
    res_list <- lapply(
      valid_modules,
      function(m) {

        y <- score[m, ]

        dat <- data.frame(
          y = y,
          group = group
        )

        fit <- lm(
          y ~ group,
          data = dat
        )

        co <- summary(fit)$coefficients

        data.frame(
          dataset = dataset,
          contrast = paste0(
            case_label,
            "_vs_",
            control_label
          ),
          module = m,
          effect_beta = co[2, 1],
          SE = co[2, 2],
          t = co[2, 3],
          P = co[2, 4],
          stringsAsFactors = FALSE
        )
      }
    )

    res <- do.call(
      rbind,
      res_list
    )
  }

  res$BH_FDR_7modules <- bh(
    res$P
  )

  # Group means.
  res$control_mean <- vapply(
    res$module,
    function(m) {
      mean(
        score[
          m,
          group == control_label
        ],
        na.rm = TRUE
      )
    },
    numeric(1)
  )

  res$case_mean <- vapply(
    res$module,
    function(m) {
      mean(
        score[
          m,
          group == case_label
        ],
        na.rm = TRUE
      )
    },
    numeric(1)
  )

  res$display <- MODULE_DISPLAY[
    res$module
  ]

  # Freeze module order.
  res <- res[
    match(
      names(MODULES),
      res$module
    ),
    ,
    drop = FALSE
  ]

  write.csv(
    res,
    file.path(
      outdir,
      "09_PRIMARY_frozen_module_case_control.csv"
    ),
    row.names = FALSE
  )

  res
}


# ============================================================
# 18. Targeted-gene case-control analysis
# ============================================================

TARGET_GENES <- upper_gene(
  c(
    "Lgals3",
    "Lag3",
    "Trem2",
    "Tyrobp",
    "Syk",
    "Nlrp3",
    "Tlr4",
    "P2ry12",
    "Tmem119",
    "Ctsb",
    "Ctsd",
    "Ctss"
  )
)

fit_target_genes <- function(
  expr,
  metadata,
  dataset,
  case_label,
  control_label,
  outdir
) {

  genes <- intersect(
    TARGET_GENES,
    rownames(expr)
  )

  if (length(genes) == 0L) {

    write.csv(
      data.frame(
        dataset = dataset,
        status = "NO_TARGET_GENES_MAPPED"
      ),
      file.path(
        outdir,
        "10_targeted_gene_analysis_status.csv"
      ),
      row.names = FALSE
    )

    return(NULL)
  }

  Y <- expr[
    genes,
    metadata$GSM,
    drop = FALSE
  ]

  group <- factor(
    metadata$group,
    levels = c(
      control_label,
      case_label
    )
  )

  if (requireNamespace(
    "limma",
    quietly = TRUE
  )) {

    design <- model.matrix(
      ~ 0 + group
    )

    colnames(design) <- levels(group)

    fit <- limma::lmFit(
      Y,
      design
    )

    cont <- limma::makeContrasts(
      contrasts = paste0(
        case_label,
        "-",
        control_label
      ),
      levels = design
    )

    fit2 <- limma::contrasts.fit(
      fit,
      cont
    )

    fit2 <- limma::eBayes(
      fit2
    )

    tt <- limma::topTable(
      fit2,
      number = Inf,
      sort.by = "none"
    )

    res <- data.frame(
      dataset = dataset,
      gene = rownames(tt),
      effect = tt$logFC,
      P = tt$P.Value,
      stringsAsFactors = FALSE
    )

  } else {

    res <- do.call(
      rbind,
      lapply(
        genes,
        function(g) {

          fit <- lm(
            as.numeric(Y[g, ]) ~ group
          )

          co <- summary(fit)$coefficients

          data.frame(
            dataset = dataset,
            gene = g,
            effect = co[2, 1],
            P = co[2, 4],
            stringsAsFactors = FALSE
          )
        }
      )
    )
  }

  res$BH_FDR_within_target_panel <- bh(
    res$P
  )

  write.csv(
    res,
    file.path(
      outdir,
      "10_SECONDARY_targeted_gene_case_control.csv"
    ),
    row.names = FALSE
  )

  res
}


# ============================================================
# 19. Effect-size helper for cross-dataset replication
# ============================================================

hedges_g <- function(y_case, y_ctrl) {

  y_case <- y_case[
    is.finite(y_case)
  ]

  y_ctrl <- y_ctrl[
    is.finite(y_ctrl)
  ]

  n1 <- length(y_case)
  n0 <- length(y_ctrl)

  if (n1 < 2L ||
      n0 < 2L) {
    return(
      c(
        g = NA,
        var_g = NA
      )
    )
  }

  s1 <- sd(y_case)
  s0 <- sd(y_ctrl)

  sp2 <- (
    (n1 - 1) * s1^2 +
    (n0 - 1) * s0^2
  ) / (
    n1 + n0 - 2
  )

  if (!is.finite(sp2) ||
      sp2 <= 0) {
    return(
      c(
        g = NA,
        var_g = NA
      )
    )
  }

  d <- (
    mean(y_case) -
      mean(y_ctrl)
  ) / sqrt(sp2)

  df <- n1 + n0 - 2

  J <- 1 - 3 / (
    4 * df - 1
  )

  g <- J * d

  var_d <- (
    n1 + n0
  ) / (
    n1 * n0
  ) +
    d^2 / (
      2 * (n1 + n0 - 2)
    )

  var_g <- J^2 * var_d

  c(
    g = g,
    var_g = var_g
  )
}


# ============================================================
# 20. Run primary bulk analyses — v1.0.7 safe architecture
# ============================================================

msg("")
msg("============================================================")
msg("RESULT7 PRIMARY BULK ANALYSIS")
msg("============================================================")

bulk_results <- list()
bulk_scores <- list()
bulk_expr <- list()
bulk_target <- list()
bulk_status <- list()

make_unavailable_result <- function(dataset, reason) {

  data.frame(
    dataset = dataset,
    contrast = NA_character_,
    module = names(MODULES),
    effect_beta = NA_real_,
    SE = NA_real_,
    t = NA_real_,
    P = NA_real_,
    BH_FDR_7modules = NA_real_,
    control_mean = NA_real_,
    case_mean = NA_real_,
    display = unname(MODULE_DISPLAY[names(MODULES)]),
    formal_status = reason,
    stringsAsFactors = FALSE
  )
}

# ---------------- GSE95426 ----------------
# Frozen decision: GPL22782 custom-array annotation remains mapping-limited
# unless a separately audited sequence-reannotation output is supplied.
# Do not force probe IDs into gene symbols merely to retain the dataset.

msg(
  "GSE95426: retained as mapping-limited supportive-only evidence; ",
  "formal frozen-module inference is not forced in v1.0.7."
)

bulk_status[["GSE95426"]] <- "MAPPING_LIMITED_SUPPORTIVE_ONLY"

res95426 <- make_unavailable_result(
  "GSE95426",
  "MAPPING_LIMITED_SUPPORTIVE_ONLY"
)

bulk_results[["GSE95426"]] <- res95426

writeLines(
  c(
    "GSE95426 formal module analysis not forced in Result7 v1.0.7.",
    "GPL22782 requires a separately validated probe-sequence reannotation workflow.",
    "No probe IDs were positionally or heuristically relabeled as frozen genes.",
    "The dataset remains supportive/mapping-limited and contributes no formal module P/FDR values in this run."
  ),
  file.path(
    OUTDIR,
    "GSE95426",
    "00_GPL22782_MAPPING_LIMITATION_AND_DECISION_v1.0.7.txt"
  ),
  useBytes = TRUE
)

# ---------------- GSE174412 ----------------
# Primary evaluable surgical-injury bulk dataset in this run.

load174412 <- load_gse174412_fpkm_expression(
  GSE174412_DIR,
  META_174412,
  file.path(OUTDIR, "GSE174412")
)

bulk_status[["GSE174412"]] <- load174412$status
bulk_expr[["GSE174412"]] <- load174412$expression

sc174412 <- score_modules(
  load174412$expression,
  META_174412,
  "GSE174412",
  file.path(OUTDIR, "GSE174412")
)

bulk_scores[["GSE174412"]] <- sc174412

res174412 <- fit_module_case_control(
  sc174412$scores,
  META_174412,
  "GSE174412",
  case_label = "PND",
  control_label = "Control",
  outdir = file.path(
    OUTDIR,
    "GSE174412"
  )
)

res174412$formal_status <- "PASS_FORMAL"

bulk_results[["GSE174412"]] <- res174412

bulk_target[["GSE174412"]] <- fit_target_genes(
  load174412$expression,
  META_174412,
  "GSE174412",
  "PND",
  "Control",
  file.path(
    OUTDIR,
    "GSE174412"
  )
)

bulk_status_df <- data.frame(
  dataset = c("GSE95426", "GSE174412"),
  formal_status = c(
    bulk_status[["GSE95426"]],
    bulk_status[["GSE174412"]]
  ),
  stringsAsFactors = FALSE
)

write.csv(
  bulk_status_df,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "00_bulk_dataset_formal_status.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 21. Cross-bulk replication table
# ============================================================

bulk_long <- rbind(
  res95426,
  res174412
)

write.csv(
  bulk_long,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "01_PRIMARY_bulk_frozen_module_effects_LONG.csv"
  ),
  row.names = FALSE
)

replication <- do.call(
  rbind,
  lapply(
    names(MODULES),
    function(m) {

      a <- res95426[
        res95426$module == m,
        ,
        drop = FALSE
      ]

      b <- res174412[
        res174412$module == m,
        ,
        drop = FALSE
      ]

      data.frame(
        module = m,
        display = MODULE_DISPLAY[m],
        GSE95426_beta = a$effect_beta,
        GSE95426_P = a$P,
        GSE95426_FDR = a$BH_FDR_7modules,
        GSE174412_beta = b$effect_beta,
        GSE174412_P = b$P,
        GSE174412_FDR = b$BH_FDR_7modules,
        direction_concordant = sign(
          a$effect_beta
        ) == sign(
          b$effect_beta
        ),
        both_nominal_P_lt_0_05 = (
          a$P < 0.05 &&
          b$P < 0.05
        ),
        both_FDR_lt_0_10 = (
          a$BH_FDR_7modules < 0.10 &&
          b$BH_FDR_7modules < 0.10
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  replication,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "02_PRIMARY_bulk_cross_dataset_replication.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 22. Secondary exploratory meta-analysis of Hedges g
# ============================================================

effect_rows <- list()

for (dataset in names(bulk_scores)) {

  sc <- bulk_scores[[dataset]]$scores

  meta <- if (dataset == "GSE95426") {
    META_95426
  } else if (dataset == "GSE174412") {
    META_174412
  } else {
    NULL
  }

  if (is.null(meta)) {
    next
  }

  for (m in rownames(sc)) {

    y <- sc[
      m,
      meta$GSM
    ]

    case_vals <- y[
      meta$case == 1
    ]

    ctrl_vals <- y[
      meta$case == 0
    ]

    hg <- hedges_g(
      case_vals,
      ctrl_vals
    )

    effect_rows[[length(effect_rows) + 1L]] <- data.frame(
      dataset = dataset,
      module = m,
      g = hg["g"],
      var_g = hg["var_g"],
      stringsAsFactors = FALSE
    )
  }
}

hedges_long <- do.call(
  rbind,
  effect_rows
)

write.csv(
  hedges_long,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "03_SECONDARY_Hedges_g_by_dataset.csv"
  ),
  row.names = FALSE
)

meta_res <- do.call(
  rbind,
  lapply(
    names(MODULES),
    function(m) {

      dd <- hedges_long[
        hedges_long$module == m &
        is.finite(hedges_long$g) &
        is.finite(hedges_long$var_g) &
        hedges_long$var_g > 0,
        ,
        drop = FALSE
      ]

      if (nrow(dd) < 2L) {

        return(
          data.frame(
            module = m,
            meta_g_fixed = NA_real_,
            SE = NA_real_,
            Z = NA_real_,
            P = NA_real_,
            Q = NA_real_,
            I2 = NA_real_,
            stringsAsFactors = FALSE
          )
        )
      }

      w <- 1 / dd$var_g

      ghat <- sum(
        w * dd$g
      ) / sum(w)

      se <- sqrt(
        1 / sum(w)
      )

      z <- ghat / se

      p <- 2 * pnorm(
        -abs(z)
      )

      Q <- sum(
        w * (
          dd$g - ghat
        )^2
      )

      dfQ <- nrow(dd) - 1

      I2 <- if (
        Q > 0
      ) {
        max(
          0,
          (Q - dfQ) / Q
        ) * 100
      } else {
        0
      }

      data.frame(
        module = m,
        meta_g_fixed = ghat,
        SE = se,
        Z = z,
        P = p,
        Q = Q,
        I2 = I2,
        stringsAsFactors = FALSE
      )
    }
  )
)

meta_res$BH_FDR_7modules <- bh(
  meta_res$P
)

meta_res$display <- MODULE_DISPLAY[
  meta_res$module
]

write.csv(
  meta_res,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "04_SECONDARY_EXPLORATORY_fixed_effect_meta.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 23. Reuse Result5 / GSE213157 boundary comparator
# ============================================================

msg("")
msg("============================================================")
msg("REUSING RESULT5 / GSE213157")
msg("============================================================")

r5_primary_file <- file.path(
  RESULT5_DIR,
  "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv"
)

if (!file.exists(r5_primary_file)) {
  stop(
    "Frozen Result5 primary interaction file missing: ",
    r5_primary_file
  )
}

r5 <- read.csv(
  r5_primary_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

write.csv(
  r5,
  file.path(
    OUTDIR,
    "GSE213157_REUSED",
    "01_REUSED_Result5_ADxKBxN_frozen_module_interaction.csv"
  ),
  row.names = FALSE
)

# Standardize effect/FDR names for Result7 synthesis.
effect_col_r5 <- c(
  "estimate",
  "interaction_beta",
  "effect"
)

effect_col_r5 <- effect_col_r5[
  effect_col_r5 %in% colnames(r5)
]

fdr_col_r5 <- grep(
  "FDR",
  colnames(r5),
  value = TRUE
)

if (length(effect_col_r5) == 0L ||
    length(fdr_col_r5) == 0L ||
    !"module" %in% colnames(r5)) {

  stop(
    "Could not recognize Result5 module/effect/FDR columns."
  )
}

r5_std <- data.frame(
  dataset = "GSE213157",
  context = "ADxKBxN",
  module = r5$module,
  effect_beta = safe_numeric(
    r5[[effect_col_r5[1]]]
  ),
  FDR = safe_numeric(
    r5[[fdr_col_r5[1]]]
  ),
  evidence_type = "FROZEN_BOUNDARY_COMPARATOR",
  stringsAsFactors = FALSE
)

write.csv(
  r5_std,
  file.path(
    OUTDIR,
    "GSE213157_REUSED",
    "02_STANDARDIZED_Result5_boundary_evidence.csv"
  ),
  row.names = FALSE
)

r5_boundary_summary <- data.frame(
  dataset = "GSE213157",
  contrast = "ADxKBxN",
  n_modules = nrow(r5_std),
  n_FDR_lt_0_05 = sum(
    r5_std$FDR < 0.05,
    na.rm = TRUE
  ),
  min_FDR = min(
    r5_std$FDR,
    na.rm = TRUE
  ),
  interpretation = "Null/boundary comparator; not positive second-hit routing evidence.",
  stringsAsFactors = FALSE
)

write.csv(
  r5_boundary_summary,
  file.path(
    OUTDIR,
    "GSE213157_REUSED",
    "03_Result5_boundary_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 24. GSE298597 single-cell helpers
# ============================================================

marker_sets <- list(
  Myeloid = upper_gene(
    c(
      "Aif1", "Lyz2", "Csf1r", "Tyrobp",
      "Fcer1g", "Ctss", "Lgals3"
    )
  ),
  Microglia = upper_gene(
    c(
      "P2ry12", "Tmem119", "Sall1",
      "Hexb", "Gpr34", "Siglech"
    )
  ),
  InfiltratingMyeloid = upper_gene(
    c(
      "Ccr2", "Ly6c2", "S100a8", "S100a9",
      "Ms4a7", "Lgals3", "Plac8", "Fcgr3", "Lyz2"
    )
  ),
  Lymphoid = upper_gene(
    c(
      "Cd3d", "Cd3e", "Trbc1", "Nkg7",
      "Ms4a1", "Cd79a"
    )
  )
)

simple_score_from_norm <- function(
  norm_mat,
  genes
) {

  present <- intersect(
    genes,
    upper_gene(
      rownames(norm_mat)
    )
  )

  if (length(present) == 0L) {
    return(
      rep(
        NA_real_,
        ncol(norm_mat)
      )
    )
  }

  rn_upper <- upper_gene(
    rownames(norm_mat)
  )

  idx <- match(
    present,
    rn_upper
  )

  Matrix::colMeans(
    norm_mat[
      idx,
      ,
      drop = FALSE
    ]
  )
}

get_rna_layer_names <- function(obj) {

  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      !"Layers" %in% getNamespaceExports("SeuratObject")) {
    return(character())
  }

  out <- try(
    SeuratObject::Layers(
      obj[["RNA"]]
    ),
    silent = TRUE
  )

  if (inherits(out, "try-error")) {
    return(character())
  }

  as.character(out)
}

select_10x_gene_expression_matrix <- function(raw, gsm) {

  if (!is.list(raw)) {
    return(
      list(
        matrix = raw,
        available_modalities = "single_matrix",
        selected_modality = "single_matrix"
      )
    )
  }

  nm <- names(raw)

  if (is.null(nm)) {
    nm <- rep("", length(raw))
  }

  exact <- which(
    tolower(nm) == "gene expression"
  )

  if (length(exact) == 1L) {
    j <- exact
  } else {
    candidate <- which(
      grepl(
        "gene[ _-]*expression|(^|[ _-])rna($|[ _-])",
        nm,
        ignore.case = TRUE,
        perl = TRUE
      )
    )

    if (length(candidate) == 1L) {
      j <- candidate
    } else {
      stop(
        gsm,
        ": H5 contains multiple modalities but Gene Expression could not be selected uniquely. Available modalities: ",
        paste(nm, collapse = "; ")
      )
    }
  }

  list(
    matrix = raw[[j]],
    available_modalities = paste(nm, collapse = "; "),
    selected_modality = if (nzchar(nm[j])) nm[j] else paste0("index_", j)
  )
}

merge_seurat_objects_compat <- function(objs) {

  if (length(objs) == 0L) {
    stop("No Seurat objects available for merging.")
  }

  if (length(objs) == 1L) {
    return(objs[[1]])
  }

  # IMPORTANT v1.0.8: merge is an S3 generic. It is NOT exported as
  # Seurat::merge. Barcodes were already GSM-prefixed before object creation.
  merge(
    x = objs[[1]],
    y = objs[-1],
    merge.data = FALSE,
    project = "GSE298597"
  )
}

join_rna_layers_compat <- function(obj) {

  Seurat::DefaultAssay(obj) <- "RNA"

  layers_before <- get_rna_layer_names(obj)
  count_layers_before <- layers_before[
    grepl("^counts($|\\.)", layers_before)
  ]

  if (length(count_layers_before) <= 1L) {
    return(obj)
  }

  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      !"JoinLayers" %in% getNamespaceExports("SeuratObject")) {
    stop(
      "RNA assay contains multiple counts layers after merge, but SeuratObject::JoinLayers is unavailable. ",
      "Please use Seurat/SeuratObject v5 or a compatible installation."
    )
  }

  joined <- try(
    SeuratObject::JoinLayers(
      obj,
      assay = "RNA"
    ),
    silent = TRUE
  )

  if (inherits(joined, "try-error")) {
    stop(
      "Seurat v5 RNA layer joining failed after merge: ",
      as.character(joined)
    )
  }

  layers_after <- get_rna_layer_names(joined)
  count_layers_after <- layers_after[
    grepl("^counts($|\\.)", layers_after)
  ]

  if (length(count_layers_after) > 1L) {
    stop(
      "RNA assay still contains multiple counts layers after JoinLayers: ",
      paste(count_layers_after, collapse = "; ")
    )
  }

  joined
}

get_seurat_layer_matrix <- function(obj, layer) {

  layers <- get_rna_layer_names(obj)

  if (length(layers) > 0L &&
      requireNamespace("SeuratObject", quietly = TRUE) &&
      "LayerData" %in% getNamespaceExports("SeuratObject")) {

    exact <- layers[layers == layer]
    prefixed <- layers[
      grepl(
        paste0("^", layer, "($|\\.)"),
        layers
      )
    ]

    chosen <- if (length(exact) == 1L) {
      exact
    } else if (length(prefixed) == 1L) {
      prefixed
    } else {
      character()
    }

    if (length(chosen) == 1L) {
      out <- try(
        SeuratObject::LayerData(
          obj,
          assay = "RNA",
          layer = chosen
        ),
        silent = TRUE
      )

      if (!inherits(out, "try-error")) {
        return(out)
      }
    }

    if (length(prefixed) > 1L) {
      stop(
        "Multiple RNA ",
        layer,
        " layers remain; refusing to use only one layer: ",
        paste(prefixed, collapse = "; ")
      )
    }
  }

  # Seurat v4 fallback. In Seurat v5 this succeeds only when the assay has
  # already been reduced to a single compatible layer.
  out <- try(
    Seurat::GetAssayData(
      obj,
      assay = "RNA",
      slot = layer
    ),
    silent = TRUE
  )

  if (inherits(out, "try-error")) {
    stop(
      "Could not retrieve RNA ",
      layer,
      " matrix from Seurat object: ",
      as.character(out)
    )
  }

  out
}

get_seurat_data_matrix <- function(obj) {
  get_seurat_layer_matrix(obj, "data")
}

get_seurat_counts_matrix <- function(obj) {
  get_seurat_layer_matrix(obj, "counts")
}


# ============================================================
# 25. Run GSE298597 exploratory single-cell analysis
# ============================================================

SC_STATUS <- data.frame(
  stage = "initialization",
  status = "NOT_RUN",
  message = NA_character_,
  stringsAsFactors = FALSE
)

sc_module_results <- NULL
sc_pseudobulk_scores <- NULL
sc_cluster_audit <- NULL
sc_sample_composition <- NULL

if (RUN_GSE298597_SINGLE_CELL) {

  msg("")
  msg("============================================================")
  msg("GSE298597 EXPLORATORY SINGLE-CELL ANALYSIS")
  msg("============================================================")

  have_packages <- all(
    vapply(
      c(
        "Matrix",
        "Seurat",
        "SeuratObject"
      ),
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  )

  if (!have_packages) {

    SC_STATUS <- data.frame(
      stage = "package_check",
      status = "SKIPPED",
      message = paste(
        "GSE298597 requires installed packages:",
        "Matrix, Seurat, SeuratObject.",
        "Bulk Result7 analysis remains valid and complete."
      ),
      stringsAsFactors = FALSE
    )

  } else {

    sc_try <- try({

      tar_candidates <- list.files(
        GSE298597_DIR,
        pattern = "_RAW\\.tar$",
        full.names = TRUE,
        ignore.case = TRUE
      )

      if (length(tar_candidates) == 0L) {
        stop("GSE298597 RAW.tar not found.")
      }

      sc_extract <- file.path(
        OUTDIR,
        "GSE298597",
        "H5_EXTRACTED"
      )

      dir.create(
        sc_extract,
        recursive = TRUE,
        showWarnings = FALSE
      )

      h5_files <- list.files(
        sc_extract,
        pattern = "\\.h5$",
        full.names = TRUE,
        recursive = TRUE,
        ignore.case = TRUE
      )

      if (length(h5_files) < 12L) {

        members <- utils::untar(
          tar_candidates[1],
          list = TRUE
        )

        h5_members <- members[
          grepl(
            "\\.h5$",
            members,
            ignore.case = TRUE
          )
        ]

        if (length(h5_members) == 0L) {
          stop("No H5 files found inside GSE298597 RAW.tar.")
        }

        utils::untar(
          tar_candidates[1],
          files = h5_members,
          exdir = sc_extract
        )

        h5_files <- list.files(
          sc_extract,
          pattern = "\\.h5$",
          full.names = TRUE,
          recursive = TRUE,
          ignore.case = TRUE
        )
      }

      h5_map <- data.frame(
        GSM = META_298597$GSM,
        h5_file = NA_character_,
        stringsAsFactors = FALSE
      )

      for (i in seq_len(nrow(h5_map))) {

        hit <- h5_files[
          grepl(
            h5_map$GSM[i],
            basename(h5_files),
            fixed = TRUE
          )
        ]

        if (length(hit) != 1L) {
          stop(
            "Could not uniquely map ",
            h5_map$GSM[i],
            " to one H5 file."
          )
        }

        h5_map$h5_file[i] <- hit
      }

      write.csv(
        h5_map,
        file.path(
          OUTDIR,
          "GSE298597",
          "02_H5_to_GSM_exact_mapping.csv"
        ),
        row.names = FALSE
      )

      objs <- list()
      qc_list <- list()
      modality_audit_list <- list()

      for (i in seq_len(nrow(META_298597))) {

        gsm <- META_298597$GSM[i]

        msg(
          "Reading ",
          gsm,
          "..."
        )

        raw <- Seurat::Read10X_h5(
          h5_map$h5_file[
            h5_map$GSM == gsm
          ],
          use.names = TRUE,
          unique.features = TRUE
        )

        modality_pick <- select_10x_gene_expression_matrix(
          raw,
          gsm
        )

        modality_audit_list[[gsm]] <- data.frame(
          GSM = gsm,
          available_modalities = modality_pick$available_modalities,
          selected_modality = modality_pick$selected_modality,
          stringsAsFactors = FALSE
        )

        raw <- modality_pick$matrix

        if (!inherits(raw, "Matrix") && !is.matrix(raw)) {
          stop(gsm, ": selected Gene Expression modality is not a matrix-like object.")
        }

        if (nrow(raw) == 0L || ncol(raw) == 0L) {
          stop(gsm, ": selected Gene Expression matrix is empty.")
        }

        # Row symbols to uppercase only for marker matching later;
        # retain original Seurat rownames to avoid forced renaming.
        nCount <- Matrix::colSums(raw)
        nFeature <- Matrix::colSums(raw > 0)

        mt_idx <- grep(
          "^MT-",
          toupper(
            rownames(raw)
          )
        )

        mt_count <- if (length(mt_idx) > 0L) {
          Matrix::colSums(
            raw[
              mt_idx,
              ,
              drop = FALSE
            ]
          )
        } else {
          rep(
            0,
            ncol(raw)
          )
        }

        pct_mt <- ifelse(
          nCount > 0,
          mt_count / nCount * 100,
          100
        )

        feature_pool <- nFeature[
          nFeature >= SC_MIN_FEATURES
        ]

        count_pool <- nCount[
          nCount >= SC_MIN_COUNTS
        ]

        if (length(feature_pool) == 0L ||
            length(count_pool) == 0L) {
          stop(
            gsm,
            ": no cells pass the basic count/feature floor before upper-quantile QC."
          )
        }

        upper_feat <- as.numeric(
          quantile(
            feature_pool,
            probs = SC_UPPER_QUANTILE,
            na.rm = TRUE
          )
        )

        upper_count <- as.numeric(
          quantile(
            count_pool,
            probs = SC_UPPER_QUANTILE,
            na.rm = TRUE
          )
        )

        keep <- nCount >= SC_MIN_COUNTS &
          nFeature >= SC_MIN_FEATURES &
          pct_mt < SC_MAX_MT_PERCENT &
          nFeature <= upper_feat &
          nCount <= upper_count

        keep[is.na(keep)] <- FALSE

        if (!any(keep)) {
          stop(gsm, ": QC retained zero cells.")
        }

        qc_list[[gsm]] <- data.frame(
          GSM = gsm,
          raw_barcodes = ncol(raw),
          retained_cells = sum(keep),
          retention_fraction = sum(keep) / ncol(raw),
          median_nCount_retained = median(
            nCount[keep],
            na.rm = TRUE
          ),
          median_nFeature_retained = median(
            nFeature[keep],
            na.rm = TRUE
          ),
          median_percent_mt_retained = median(
            pct_mt[keep],
            na.rm = TRUE
          ),
          stringsAsFactors = FALSE
        )

        raw_keep <- raw[
          ,
          keep,
          drop = FALSE
        ]

        # v1.0.7: prefix cell barcodes BEFORE object construction so identical
        # 10X barcodes from different biological samples can never collide.
        old_cells <- colnames(raw_keep)
        new_cells <- paste0(
          gsm,
          "__",
          old_cells
        )
        colnames(raw_keep) <- new_cells

        cell_meta <- data.frame(
          GSM = rep(gsm, length(new_cells)),
          stratum = rep(
            META_298597$stratum[
              META_298597$GSM == gsm
            ],
            length(new_cells)
          ),
          genotype = rep(
            META_298597$genotype[
              META_298597$GSM == gsm
            ],
            length(new_cells)
          ),
          enrichment = rep(
            META_298597$enrichment[
              META_298597$GSM == gsm
            ],
            length(new_cells)
          ),
          treatment = rep(
            META_298597$treatment[
              META_298597$GSM == gsm
            ],
            length(new_cells)
          ),
          percent.mt = pct_mt[keep],
          row.names = new_cells,
          stringsAsFactors = FALSE
        )

        obj <- Seurat::CreateSeuratObject(
          counts = raw_keep,
          project = gsm,
          meta.data = cell_meta,
          min.cells = 0,
          min.features = 0
        )

        objs[[gsm]] <- obj

        rm(
          raw,
          raw_keep,
          obj
        )

        invisible(gc())
      }

      qc_df <- do.call(
        rbind,
        qc_list
      )

      write.csv(
        qc_df,
        file.path(
          OUTDIR,
          "GSE298597",
          "03_single_cell_QC_by_sample.csv"
        ),
        row.names = FALSE
      )

      modality_audit_df <- do.call(
        rbind,
        modality_audit_list
      )

      write.csv(
        modality_audit_df,
        file.path(
          OUTDIR,
          "GSE298597",
          "02B_H5_modality_selection_audit.csv"
        ),
        row.names = FALSE
      )

      obj <- merge_seurat_objects_compat(
        objs
      )

      rm(objs)
      invisible(gc())

      Seurat::DefaultAssay(obj) <- "RNA"

      if (anyDuplicated(colnames(obj))) {
        stop("Duplicate cell names detected after GSE298597 merge.")
      }

      merged_sample_counts <- table(
        as.character(obj$GSM)
      )

      merged_audit <- data.frame(
        GSM = META_298597$GSM,
        retained_cells_premerge = qc_df$retained_cells[
          match(META_298597$GSM, qc_df$GSM)
        ],
        cells_postmerge = as.integer(
          merged_sample_counts[META_298597$GSM]
        ),
        stringsAsFactors = FALSE
      )

      merged_audit$cells_postmerge[
        is.na(merged_audit$cells_postmerge)
      ] <- 0L

      merged_audit$count_concordant <-
        merged_audit$retained_cells_premerge ==
        merged_audit$cells_postmerge

      write.csv(
        merged_audit,
        file.path(
          OUTDIR,
          "GSE298597",
          "03B_merged_object_sample_audit.csv"
        ),
        row.names = FALSE
      )

      if (any(!merged_audit$count_concordant) ||
          any(merged_audit$cells_postmerge <= 0L)) {
        stop(
          "GSE298597 post-merge sample audit failed; see 03B_merged_object_sample_audit.csv."
        )
      }

      # Seurat v5 may retain one counts layer per sample after merge.
      # Join explicitly and fail loudly if multiple layers remain.
      obj <- join_rna_layers_compat(
        obj
      )

      obj <- Seurat::NormalizeData(
        obj,
        normalization.method = "LogNormalize",
        scale.factor = 10000,
        verbose = FALSE
      )

      obj <- Seurat::FindVariableFeatures(
        obj,
        selection.method = "vst",
        nfeatures = 3000,
        verbose = FALSE
      )

      obj <- Seurat::ScaleData(
        obj,
        features = Seurat::VariableFeatures(obj),
        verbose = FALSE
      )

      n_variable <- length(
        Seurat::VariableFeatures(obj)
      )

      n_pcs_run <- min(
        30L,
        max(0L, n_variable - 1L),
        max(0L, ncol(obj) - 1L)
      )

      if (n_pcs_run < 2L) {
        stop(
          "Too few variable features/cells for PCA after GSE298597 QC."
        )
      }

      obj <- Seurat::RunPCA(
        obj,
        features = Seurat::VariableFeatures(obj),
        npcs = n_pcs_run,
        verbose = FALSE
      )

      dims_use <- seq_len(
        min(20L, n_pcs_run)
      )

      obj <- Seurat::FindNeighbors(
        obj,
        dims = dims_use,
        verbose = FALSE
      )

      obj <- Seurat::FindClusters(
        obj,
        resolution = 0.4,
        verbose = FALSE
      )

      # UMAP is visualization only.
      obj <- tryCatch(
        Seurat::RunUMAP(
          obj,
          dims = dims_use,
          verbose = FALSE
        ),
        error = function(e) {
          obj
        }
      )

      norm <- get_seurat_data_matrix(
        obj
      )

      # Map marker names case-insensitively.
      rn_upper <- upper_gene(
        rownames(norm)
      )

      marker_scores <- data.frame(
        cell = colnames(norm),
        myeloid = simple_score_from_norm(
          norm,
          marker_sets$Myeloid
        ),
        microglia = simple_score_from_norm(
          norm,
          marker_sets$Microglia
        ),
        infiltrating = simple_score_from_norm(
          norm,
          marker_sets$InfiltratingMyeloid
        ),
        lymphoid = simple_score_from_norm(
          norm,
          marker_sets$Lymphoid
        ),
        stringsAsFactors = FALSE
      )

      md <- obj[[]]

      marker_scores$cluster <- as.character(
        md[
          marker_scores$cell,
          "seurat_clusters"
        ]
      )

      marker_scores$GSM <- as.character(
        md[
          marker_scores$cell,
          "GSM"
        ]
      )

      # Cluster-level median marker profile.
      cluster_ids <- sort(
        unique(
          marker_scores$cluster
        )
      )

      cluster_audit <- do.call(
        rbind,
        lapply(
          cluster_ids,
          function(cl) {

            dd <- marker_scores[
              marker_scores$cluster == cl,
              ,
              drop = FALSE
            ]

            vals <- c(
              myeloid = median(dd$myeloid, na.rm = TRUE),
              microglia = median(dd$microglia, na.rm = TRUE),
              infiltrating = median(dd$infiltrating, na.rm = TRUE),
              lymphoid = median(dd$lymphoid, na.rm = TRUE)
            )

            # Exploratory marker-based annotation.
            # Require a myeloid signal exceeding lymphoid signal.
            if (
              is.finite(vals["myeloid"]) &&
              is.finite(vals["lymphoid"]) &&
              vals["myeloid"] > vals["lymphoid"]
            ) {

              if (
                vals["microglia"] >
                vals["infiltrating"] + 0.05
              ) {
                ann <- "Microglia_like"
              } else if (
                vals["infiltrating"] >
                vals["microglia"] + 0.05
              ) {
                ann <- "Infiltrating_myeloid_like"
              } else {
                ann <- "Myeloid_intermediate"
              }

            } else {
              ann <- "Other_immune"
            }

            data.frame(
              cluster = cl,
              n_cells = nrow(dd),
              myeloid_score = vals["myeloid"],
              microglia_score = vals["microglia"],
              infiltrating_score = vals["infiltrating"],
              lymphoid_score = vals["lymphoid"],
              exploratory_annotation = ann,
              stringsAsFactors = FALSE
            )
          }
        )
      )

      write.csv(
        cluster_audit,
        file.path(
          OUTDIR,
          "GSE298597",
          "04_EXPLORATORY_cluster_marker_annotation_audit.csv"
        ),
        row.names = FALSE
      )

      cluster_to_ann <- setNames(
        cluster_audit$exploratory_annotation,
        as.character(cluster_audit$cluster)
      )

      # v1.0.9 metadata fix
      # -------------------
      # cluster_to_ann[...] is naturally named by CLUSTER IDs (e.g. "0", "1"),
      # not by cell barcodes. In recent Seurat/SeuratObject versions, assigning that
      # named vector with obj$column <- ... can be interpreted as cell-indexed
      # metadata and fail with:
      #   "No cell overlap between new meta data and Seurat object".
      # Build an explicitly CELL-indexed data.frame instead.
      md_pre_ann <- obj[[]]

      cell_clusters <- as.character(
        md_pre_ann[
          colnames(obj),
          "seurat_clusters"
        ]
      )

      cell_ann <- unname(
        cluster_to_ann[
          cell_clusters
        ]
      )

      if (length(cell_ann) != ncol(obj)) {
        stop(
          "GSE298597 annotation length does not match Seurat cell number."
        )
      }

      if (anyNA(cell_ann)) {
        missing_clusters <- sort(
          unique(
            cell_clusters[
              is.na(cell_ann)
            ]
          )
        )

        stop(
          paste0(
            "GSE298597 cluster-to-annotation mapping is incomplete. Missing cluster(s): ",
            paste(missing_clusters, collapse = ", ")
          )
        )
      }

      ann_meta <- data.frame(
        exploratory_cell_class = as.character(cell_ann),
        row.names = colnames(obj),
        stringsAsFactors = FALSE
      )

      obj <- Seurat::AddMetaData(
        object = obj,
        metadata = ann_meta
      )

      md_post_ann <- obj[[]]

      if (!"exploratory_cell_class" %in% colnames(md_post_ann) ||
          anyNA(
            md_post_ann[
              colnames(obj),
              "exploratory_cell_class"
            ]
          )) {
        stop(
          "GSE298597 cell-class metadata assignment failed after AddMetaData."
        )
      }

      # Sample composition.
      comp_tab <- table(
        obj$GSM,
        obj$exploratory_cell_class
      )

      comp_df <- as.data.frame.matrix(
        comp_tab
      )

      comp_df$GSM <- rownames(
        comp_df
      )

      rownames(comp_df) <- NULL

      comp_long <- merge(
        META_298597,
        comp_df,
        by = "GSM",
        all.x = TRUE,
        sort = FALSE
      )

      comp_long <- comp_long[
        match(
          META_298597$GSM,
          comp_long$GSM
        ),
        ,
        drop = FALSE
      ]

      numeric_class_cols <- setdiff(
        colnames(comp_long),
        colnames(META_298597)
      )

      comp_long$total_QC_cells <- rowSums(
        comp_long[
          ,
          numeric_class_cols,
          drop = FALSE
        ],
        na.rm = TRUE
      )

      if ("Infiltrating_myeloid_like" %in%
          colnames(comp_long)) {

        comp_long$infiltrating_fraction <- comp_long$Infiltrating_myeloid_like /
          pmax(
            comp_long$total_QC_cells,
            1
          )
      } else {
        comp_long$infiltrating_fraction <- 0
      }

      write.csv(
        comp_long,
        file.path(
          OUTDIR,
          "GSE298597",
          "05_EXPLORATORY_sample_cell_composition.csv"
        ),
        row.names = FALSE
      )

      # Pseudobulk only marker-defined infiltrating-myeloid-like cells.
      # Use rowname-aligned meta.data explicitly; do not assume that vectors
      # returned by $ are named by cell barcode in every Seurat version.
      md_sc <- obj[[]]

      cell_class <- as.character(
        md_sc[
          colnames(obj),
          "exploratory_cell_class"
        ]
      )

      selected_cells <- colnames(obj)[
        which(
          !is.na(cell_class) &
          cell_class == "Infiltrating_myeloid_like"
        )
      ]

      if (length(selected_cells) == 0L) {
        stop(
          "No marker-defined infiltrating-myeloid-like cells found."
        )
      }

      counts <- get_seurat_counts_matrix(
        obj
      )

      missing_selected_counts <- setdiff(
        selected_cells,
        colnames(counts)
      )

      if (length(missing_selected_counts) > 0L) {
        stop(
          "Some selected infiltrating-myeloid cells are absent from the RNA counts matrix after layer joining."
        )
      }

      pb_list <- list()
      pb_cell_n <- integer()

      for (gsm in META_298597$GSM) {

        selected_gsm <- as.character(
          md_sc[
            selected_cells,
            "GSM"
          ]
        )

        cc <- selected_cells[
          selected_gsm == gsm
        ]

        pb_cell_n[gsm] <- length(cc)

        if (
          length(cc) >=
          SC_MIN_CELLS_PER_SAMPLE_FOR_PSEUDOBULK
        ) {

          pb_list[[gsm]] <- Matrix::rowSums(
            counts[
              ,
              cc,
              drop = FALSE
            ]
          )
        }
      }

      pb_audit <- data.frame(
        GSM = names(pb_cell_n),
        n_infiltrating_myeloid_like_cells = as.integer(pb_cell_n),
        eligible_for_pseudobulk = as.integer(pb_cell_n) >=
          SC_MIN_CELLS_PER_SAMPLE_FOR_PSEUDOBULK,
        stringsAsFactors = FALSE
      )

      pb_audit <- merge(
        META_298597,
        pb_audit,
        by = "GSM",
        all.x = TRUE,
        sort = FALSE
      )

      pb_audit <- pb_audit[
        match(
          META_298597$GSM,
          pb_audit$GSM
        ),
        ,
        drop = FALSE
      ]

      write.csv(
        pb_audit,
        file.path(
          OUTDIR,
          "GSE298597",
          "06_EXPLORATORY_pseudobulk_cell_number_audit.csv"
        ),
        row.names = FALSE
      )

      eligible <- META_298597$GSM[
        META_298597$GSM %in%
        names(pb_list)
      ]

      stratum_eligibility <- do.call(
        rbind,
        lapply(
          unique(META_298597$stratum),
          function(strat) {
            sm0 <- META_298597[
              META_298597$stratum == strat,
              ,
              drop = FALSE
            ]

            data.frame(
              stratum = strat,
              n_expected_samples = nrow(sm0),
              n_pseudobulk_eligible = sum(sm0$GSM %in% eligible),
              all_six_available = all(sm0$GSM %in% eligible),
              stringsAsFactors = FALSE
            )
          }
        )
      )

      write.csv(
        stratum_eligibility,
        file.path(
          OUTDIR,
          "GSE298597",
          "06B_EXPLORATORY_pseudobulk_stratum_eligibility.csv"
        ),
        row.names = FALSE
      )

      if (!any(stratum_eligibility$all_six_available)) {
        stop(
          "No GSE298597 stratum has all six biological samples eligible for infiltrating-myeloid pseudobulk; see 06B_EXPLORATORY_pseudobulk_stratum_eligibility.csv."
        )
      }

      pb_counts <- do.call(
        cbind,
        pb_list[
          eligible
        ]
      )

      colnames(pb_counts) <- eligible

      lib <- colSums(
        pb_counts
      )

      pb_logcpm <- log2(
        sweep(
          pb_counts,
          2,
          lib / 1e6,
          "/"
        ) + 1
      )

      # Collapse gene names to uppercase if duplicated.
      gu <- upper_gene(
        rownames(pb_logcpm)
      )

      keep_gene <- !is.na(gu) &
        nzchar(gu)

      pb_logcpm <- pb_logcpm[
        keep_gene,
        ,
        drop = FALSE
      ]

      gu <- gu[
        keep_gene
      ]

      ug <- unique(
        gu
      )

      pb_gene <- matrix(
        NA_real_,
        nrow = length(ug),
        ncol = ncol(pb_logcpm),
        dimnames = list(
          ug,
          colnames(pb_logcpm)
        )
      )

      for (gg in ug) {

        pb_gene[gg, ] <- colMeans(
          pb_logcpm[
            gu == gg,
            ,
            drop = FALSE
          ],
          na.rm = TRUE
        )
      }

      # Keep frozen genes and targeted genes for export.
      genes_export <- intersect(
        unique(
          c(
            ALL_FROZEN_GENES,
            TARGET_GENES
          )
        ),
        rownames(pb_gene)
      )

      write.csv(
        data.frame(
          gene = genes_export,
          pb_gene[
            genes_export,
            ,
            drop = FALSE
          ],
          check.names = FALSE
        ),
        file.path(
          OUTDIR,
          "GSE298597",
          "07_EXPLORATORY_infiltrating_myeloid_pseudobulk_logCPM.csv"
        ),
        row.names = FALSE
      )

      # Score modules separately within each stratum.
      sc_score_rows <- list()
      sc_stat_rows <- list()

      contrast_specs <- list(
        MAIN_CD11a_LPS = c(
          "Tet2KO-WT",
          "Dnmt3aKO-WT"
        ),
        VALIDATION_CD45_noLPS = c(
          "Tet2KO-WT",
          "Dnmt3aKO-WT"
        )
      )

      for (strat in names(contrast_specs)) {

        sm <- META_298597[
          META_298597$stratum == strat &
          META_298597$GSM %in%
          colnames(pb_gene),
          ,
          drop = FALSE
        ]

        # Frozen exploratory design requires all six biological samples
        # (n=2 per genotype) within a stratum. Never borrow samples across strata.
        expected_strat <- META_298597[
          META_298597$stratum == strat,
          ,
          drop = FALSE
        ]

        if (nrow(sm) != 6L ||
            !all(expected_strat$GSM %in% sm$GSM)) {
          next
        }

        expr_strat <- pb_gene[
          intersect(
            ALL_FROZEN_GENES,
            rownames(pb_gene)
          ),
          sm$GSM,
          drop = FALSE
        ]

        # Gene-wise z-score inside stratum only.
        z <- t(
          apply(
            expr_strat,
            1,
            function(v) {

              ss <- sd(
                v,
                na.rm = TRUE
              )

              if (!is.finite(ss) ||
                  ss == 0) {
                return(
                  rep(
                    NA_real_,
                    length(v)
                  )
                )
              }

              (
                v - mean(v, na.rm = TRUE)
              ) / ss
            }
          )
        )

        rownames(z) <- rownames(
          expr_strat
        )
        colnames(z) <- colnames(
          expr_strat
        )

        mod_sc <- matrix(
          NA_real_,
          nrow = length(MODULES),
          ncol = ncol(z),
          dimnames = list(
            names(MODULES),
            colnames(z)
          )
        )

        for (m in names(MODULES)) {

          gg <- intersect(
            MODULES[[m]],
            rownames(z)
          )

          if (length(gg) >=
              MIN_MODULE_GENES_PRIMARY) {

            mod_sc[m, ] <- colMeans(
              z[
                gg,
                ,
                drop = FALSE
              ],
              na.rm = TRUE
            )
          }
        }

        sc_score_rows[[strat]] <- data.frame(
          stratum = strat,
          GSM = colnames(mod_sc),
          genotype = sm$genotype[
            match(
              colnames(mod_sc),
              sm$GSM
            )
          ],
          t(mod_sc),
          check.names = FALSE,
          stringsAsFactors = FALSE
        )

        valid_mod <- rownames(mod_sc)[
          rowSums(
            is.finite(mod_sc)
          ) == ncol(mod_sc)
        ]

        if (length(valid_mod) == 0L) {
          next
        }

        Y <- mod_sc[
          valid_mod,
          ,
          drop = FALSE
        ]

        genotype <- factor(
          sm$genotype[
            match(
              colnames(Y),
              sm$GSM
            )
          ],
          levels = c(
            "WT",
            "Tet2KO",
            "Dnmt3aKO"
          )
        )

        design <- model.matrix(
          ~ 0 + genotype
        )

        colnames(design) <- levels(
          genotype
        )

        if (requireNamespace(
          "limma",
          quietly = TRUE
        )) {

          fit <- limma::lmFit(
            Y,
            design
          )

          cont <- limma::makeContrasts(
            Tet2KO_vs_WT = Tet2KO - WT,
            Dnmt3aKO_vs_WT = Dnmt3aKO - WT,
            levels = design
          )

          fit2 <- limma::contrasts.fit(
            fit,
            cont
          )

          fit2 <- limma::eBayes(
            fit2
          )

          for (cc in colnames(cont)) {

            tt <- limma::topTable(
              fit2,
              coef = cc,
              number = Inf,
              sort.by = "none"
            )

            tmp <- data.frame(
              dataset = "GSE298597",
              stratum = strat,
              contrast = cc,
              module = rownames(tt),
              effect_beta = tt$logFC,
              P = tt$P.Value,
              stringsAsFactors = FALSE
            )

            tmp$BH_FDR_7modules <- bh(
              tmp$P
            )

            tmp$evidence_type <- "EXPLORATORY_MOUSE_LEVEL_PSEUDOBULK"

            sc_stat_rows[[
              paste(
                strat,
                cc,
                sep = "__"
              )
            ]] <- tmp
          }

        } else {

          # No limma: descriptive effects only.
          for (cc in c(
            "Tet2KO_vs_WT",
            "Dnmt3aKO_vs_WT"
          )) {

            case_g <- sub(
              "_vs_WT$",
              "",
              cc
            )

            tmp <- do.call(
              rbind,
              lapply(
                valid_mod,
                function(m) {

                  y <- mod_sc[m, ]

                  data.frame(
                    dataset = "GSE298597",
                    stratum = strat,
                    contrast = cc,
                    module = m,
                    effect_beta = mean(
                      y[
                        genotype == case_g
                      ],
                      na.rm = TRUE
                    ) - mean(
                      y[
                        genotype == "WT"
                      ],
                      na.rm = TRUE
                    ),
                    P = NA_real_,
                    BH_FDR_7modules = NA_real_,
                    evidence_type = "EXPLORATORY_DESCRIPTIVE_NO_LIMMA",
                    stringsAsFactors = FALSE
                  )
                }
              )
            )

            sc_stat_rows[[
              paste(
                strat,
                cc,
                sep = "__"
              )
            ]] <- tmp
          }
        }
      }

      if (length(sc_score_rows) > 0L) {

        sc_pseudobulk_scores <- do.call(
          rbind,
          sc_score_rows
        )

        write.csv(
          sc_pseudobulk_scores,
          file.path(
            OUTDIR,
            "GSE298597",
            "08_EXPLORATORY_frozen_module_pseudobulk_scores.csv"
          ),
          row.names = FALSE
        )
      }

      if (length(sc_stat_rows) > 0L) {

        sc_module_results <- do.call(
          rbind,
          sc_stat_rows
        )

        write.csv(
          sc_module_results,
          file.path(
            OUTDIR,
            "GSE298597",
            "09_EXPLORATORY_within_stratum_genotype_module_contrasts.csv"
          ),
          row.names = FALSE
        )
      } else {
        stop(
          "GSE298597 reached pseudobulk scoring but no complete within-stratum genotype module contrast could be generated."
        )
      }


      # ========================================================
      # v1.0.10 POST-HOC CONSERVATIVE SENSITIVITY ANALYSIS
      # High-confidence infiltrating-myeloid subset
      # ========================================================
      # IMPORTANT:
      #   * This sensitivity analysis is post-hoc and does NOT replace the
      #     frozen broad marker-defined Infiltrating_myeloid_like analysis.
      #   * It exists because the broad cluster audit can include clusters
      #     with weak myeloid-vs-lymphoid separation or weak absolute
      #     infiltrating-marker signal.
      #   * MAIN and VALIDATION remain completely separate strata.
      #   * The biological mouse/sample remains the inferential unit.
      #   * n=2/genotype/stratum remains exploratory; moderated P/FDR values
      #     must never be presented as confirmatory evidence.

      HC_MIN_MYELOID_SCORE <- 1.00
      HC_MIN_INFILTRATING_SCORE <- 0.50
      HC_MYELOID_OVER_LYMPHOID_MARGIN <- 0.50
      HC_INFILTRATING_OVER_MICROGLIA_MARGIN <- 0.10

      cluster_audit$HC_infiltrating_pass <- with(
        cluster_audit,
        exploratory_annotation == "Infiltrating_myeloid_like" &
          is.finite(myeloid_score) &
          is.finite(microglia_score) &
          is.finite(infiltrating_score) &
          is.finite(lymphoid_score) &
          myeloid_score >= HC_MIN_MYELOID_SCORE &
          infiltrating_score >= HC_MIN_INFILTRATING_SCORE &
          (myeloid_score - lymphoid_score) >= HC_MYELOID_OVER_LYMPHOID_MARGIN &
          (infiltrating_score - microglia_score) >= HC_INFILTRATING_OVER_MICROGLIA_MARGIN
      )

      cluster_audit$HC_exclusion_reason <- vapply(
        seq_len(nrow(cluster_audit)),
        function(ii) {
          if (isTRUE(cluster_audit$HC_infiltrating_pass[ii])) {
            return("PASS_HIGH_CONFIDENCE")
          }
          rr <- character()
          if (cluster_audit$exploratory_annotation[ii] != "Infiltrating_myeloid_like") {
            rr <- c(rr, "NOT_BROAD_INFILTRATING")
          }
          if (!is.finite(cluster_audit$myeloid_score[ii]) ||
              cluster_audit$myeloid_score[ii] < HC_MIN_MYELOID_SCORE) {
            rr <- c(rr, "LOW_MYELOID_SCORE")
          }
          if (!is.finite(cluster_audit$infiltrating_score[ii]) ||
              cluster_audit$infiltrating_score[ii] < HC_MIN_INFILTRATING_SCORE) {
            rr <- c(rr, "LOW_INFILTRATING_SCORE")
          }
          if (!is.finite(cluster_audit$lymphoid_score[ii]) ||
              !is.finite(cluster_audit$myeloid_score[ii]) ||
              (cluster_audit$myeloid_score[ii] - cluster_audit$lymphoid_score[ii]) <
                HC_MYELOID_OVER_LYMPHOID_MARGIN) {
            rr <- c(rr, "INSUFFICIENT_MYELOID_OVER_LYMPHOID")
          }
          if (!is.finite(cluster_audit$microglia_score[ii]) ||
              !is.finite(cluster_audit$infiltrating_score[ii]) ||
              (cluster_audit$infiltrating_score[ii] - cluster_audit$microglia_score[ii]) <
                HC_INFILTRATING_OVER_MICROGLIA_MARGIN) {
            rr <- c(rr, "INSUFFICIENT_INFILTRATING_OVER_MICROGLIA")
          }
          if (length(rr) == 0L) rr <- "OTHER"
          paste(unique(rr), collapse = ";")
        },
        character(1)
      )

      write.csv(
        cluster_audit,
        file.path(
          OUTDIR,
          "GSE298597",
          "04B_POSTHOC_high_confidence_infiltrating_cluster_audit.csv"
        ),
        row.names = FALSE
      )

      hc_clusters <- as.character(
        cluster_audit$cluster[
          cluster_audit$HC_infiltrating_pass
        ]
      )

      if (length(hc_clusters) == 0L) {
        warning(
          "GSE298597 high-confidence sensitivity: no cluster passed conservative infiltrating-myeloid criteria. Broad analysis remains unchanged."
        )
      } else {

        md_hc <- obj[[]]
        hc_cells <- rownames(md_hc)[
          as.character(md_hc$seurat_clusters) %in% hc_clusters
        ]

        hc_gsm <- as.character(
          md_hc[
            hc_cells,
            "GSM"
          ]
        )

        hc_n <- table(
          factor(
            hc_gsm,
            levels = META_298597$GSM
          )
        )

        hc_comp <- data.frame(
          GSM = META_298597$GSM,
          n_high_confidence_infiltrating = as.integer(hc_n),
          stringsAsFactors = FALSE
        )

        hc_comp <- merge(
          META_298597,
          hc_comp,
          by = "GSM",
          all.x = TRUE,
          sort = FALSE
        )

        hc_comp <- hc_comp[
          match(META_298597$GSM, hc_comp$GSM),
          ,
          drop = FALSE
        ]

        broad_counts_for_hc <- comp_long$Infiltrating_myeloid_like[
          match(hc_comp$GSM, comp_long$GSM)
        ]
        total_counts_for_hc <- comp_long$total_QC_cells[
          match(hc_comp$GSM, comp_long$GSM)
        ]

        hc_comp$broad_infiltrating_cells <- broad_counts_for_hc
        hc_comp$total_QC_cells <- total_counts_for_hc
        hc_comp$HC_fraction_of_total <- hc_comp$n_high_confidence_infiltrating /
          pmax(hc_comp$total_QC_cells, 1)
        hc_comp$HC_fraction_of_broad_infiltrating <- hc_comp$n_high_confidence_infiltrating /
          pmax(hc_comp$broad_infiltrating_cells, 1)

        write.csv(
          hc_comp,
          file.path(
            OUTDIR,
            "GSE298597",
            "05B_POSTHOC_high_confidence_infiltrating_sample_composition.csv"
          ),
          row.names = FALSE
        )

        hc_pb_list <- list()
        hc_pb_n <- setNames(
          integer(nrow(META_298597)),
          META_298597$GSM
        )

        for (gsm in META_298597$GSM) {
          cc <- hc_cells[hc_gsm == gsm]
          hc_pb_n[gsm] <- length(cc)

          if (length(cc) >= SC_MIN_CELLS_PER_SAMPLE_FOR_PSEUDOBULK) {
            hc_pb_list[[gsm]] <- Matrix::rowSums(
              counts[
                ,
                cc,
                drop = FALSE
              ]
            )
          }
        }

        hc_pb_audit <- data.frame(
          GSM = META_298597$GSM,
          n_high_confidence_infiltrating = as.integer(
            hc_pb_n[META_298597$GSM]
          ),
          eligible_for_HC_pseudobulk = as.integer(
            hc_pb_n[META_298597$GSM]
          ) >= SC_MIN_CELLS_PER_SAMPLE_FOR_PSEUDOBULK,
          stringsAsFactors = FALSE
        )

        hc_pb_audit <- merge(
          META_298597,
          hc_pb_audit,
          by = "GSM",
          all.x = TRUE,
          sort = FALSE
        )

        hc_pb_audit <- hc_pb_audit[
          match(META_298597$GSM, hc_pb_audit$GSM),
          ,
          drop = FALSE
        ]

        write.csv(
          hc_pb_audit,
          file.path(
            OUTDIR,
            "GSE298597",
            "06C_POSTHOC_high_confidence_pseudobulk_cell_number_audit.csv"
          ),
          row.names = FALSE
        )

        hc_eligible <- META_298597$GSM[
          META_298597$GSM %in% names(hc_pb_list)
        ]

        hc_stratum_eligibility <- do.call(
          rbind,
          lapply(
            unique(META_298597$stratum),
            function(strat) {
              sm0 <- META_298597[
                META_298597$stratum == strat,
                ,
                drop = FALSE
              ]
              data.frame(
                stratum = strat,
                n_expected_samples = nrow(sm0),
                n_HC_pseudobulk_eligible = sum(sm0$GSM %in% hc_eligible),
                all_six_HC_available = all(sm0$GSM %in% hc_eligible),
                stringsAsFactors = FALSE
              )
            }
          )
        )

        write.csv(
          hc_stratum_eligibility,
          file.path(
            OUTDIR,
            "GSE298597",
            "06D_POSTHOC_high_confidence_pseudobulk_stratum_eligibility.csv"
          ),
          row.names = FALSE
        )

        if (any(hc_stratum_eligibility$all_six_HC_available)) {

          hc_pb_counts <- do.call(
            cbind,
            hc_pb_list[hc_eligible]
          )
          colnames(hc_pb_counts) <- hc_eligible

          hc_lib <- colSums(hc_pb_counts)
          hc_pb_logcpm <- log2(
            sweep(
              hc_pb_counts,
              2,
              hc_lib / 1e6,
              "/"
            ) + 1
          )

          hc_gu <- upper_gene(rownames(hc_pb_logcpm))
          hc_keep_gene <- !is.na(hc_gu) & nzchar(hc_gu)
          hc_pb_logcpm <- hc_pb_logcpm[
            hc_keep_gene,
            ,
            drop = FALSE
          ]
          hc_gu <- hc_gu[hc_keep_gene]
          hc_ug <- unique(hc_gu)

          hc_pb_gene <- matrix(
            NA_real_,
            nrow = length(hc_ug),
            ncol = ncol(hc_pb_logcpm),
            dimnames = list(
              hc_ug,
              colnames(hc_pb_logcpm)
            )
          )

          for (gg in hc_ug) {
            hc_pb_gene[gg, ] <- colMeans(
              hc_pb_logcpm[
                hc_gu == gg,
                ,
                drop = FALSE
              ],
              na.rm = TRUE
            )
          }

          hc_genes_export <- intersect(
            unique(c(ALL_FROZEN_GENES, TARGET_GENES)),
            rownames(hc_pb_gene)
          )

          write.csv(
            data.frame(
              gene = hc_genes_export,
              hc_pb_gene[
                hc_genes_export,
                ,
                drop = FALSE
              ],
              check.names = FALSE
            ),
            file.path(
              OUTDIR,
              "GSE298597",
              "07B_POSTHOC_high_confidence_infiltrating_pseudobulk_logCPM.csv"
            ),
            row.names = FALSE
          )

          hc_score_rows <- list()
          hc_stat_rows <- list()

          for (strat in unique(META_298597$stratum)) {

            if (!isTRUE(
              hc_stratum_eligibility$all_six_HC_available[
                match(strat, hc_stratum_eligibility$stratum)
              ]
            )) {
              next
            }

            sm <- META_298597[
              META_298597$stratum == strat &
                META_298597$GSM %in% colnames(hc_pb_gene),
              ,
              drop = FALSE
            ]

            sm <- sm[
              match(
                META_298597$GSM[META_298597$stratum == strat],
                sm$GSM
              ),
              ,
              drop = FALSE
            ]

            hc_expr_strat <- hc_pb_gene[
              intersect(ALL_FROZEN_GENES, rownames(hc_pb_gene)),
              sm$GSM,
              drop = FALSE
            ]

            hc_z <- t(
              apply(
                hc_expr_strat,
                1,
                function(v) {
                  ss <- sd(v, na.rm = TRUE)
                  if (!is.finite(ss) || ss == 0) {
                    return(rep(NA_real_, length(v)))
                  }
                  (v - mean(v, na.rm = TRUE)) / ss
                }
              )
            )
            rownames(hc_z) <- rownames(hc_expr_strat)
            colnames(hc_z) <- colnames(hc_expr_strat)

            hc_mod <- matrix(
              NA_real_,
              nrow = length(MODULES),
              ncol = ncol(hc_z),
              dimnames = list(names(MODULES), colnames(hc_z))
            )

            for (m in names(MODULES)) {
              gg <- intersect(MODULES[[m]], rownames(hc_z))
              if (length(gg) >= MIN_MODULE_GENES_PRIMARY) {
                hc_mod[m, ] <- colMeans(
                  hc_z[gg, , drop = FALSE],
                  na.rm = TRUE
                )
              }
            }

            hc_score_rows[[strat]] <- data.frame(
              stratum = strat,
              GSM = colnames(hc_mod),
              genotype = sm$genotype[
                match(colnames(hc_mod), sm$GSM)
              ],
              t(hc_mod),
              check.names = FALSE,
              stringsAsFactors = FALSE
            )

            hc_valid_mod <- rownames(hc_mod)[
              rowSums(is.finite(hc_mod)) == ncol(hc_mod)
            ]
            if (length(hc_valid_mod) == 0L) next

            hc_Y <- hc_mod[hc_valid_mod, , drop = FALSE]
            hc_genotype <- factor(
              sm$genotype[match(colnames(hc_Y), sm$GSM)],
              levels = c("WT", "Tet2KO", "Dnmt3aKO")
            )
            hc_design <- model.matrix(~ 0 + hc_genotype)
            colnames(hc_design) <- levels(hc_genotype)

            if (requireNamespace("limma", quietly = TRUE)) {
              hc_fit <- limma::lmFit(hc_Y, hc_design)
              hc_cont <- limma::makeContrasts(
                Tet2KO_vs_WT = Tet2KO - WT,
                Dnmt3aKO_vs_WT = Dnmt3aKO - WT,
                levels = hc_design
              )
              hc_fit2 <- limma::contrasts.fit(hc_fit, hc_cont)
              hc_fit2 <- limma::eBayes(hc_fit2)

              for (cc in colnames(hc_cont)) {
                tt <- limma::topTable(
                  hc_fit2,
                  coef = cc,
                  number = Inf,
                  sort.by = "none"
                )
                case_g <- sub("_vs_WT$", "", cc)
                tmp <- data.frame(
                  dataset = "GSE298597",
                  stratum = strat,
                  contrast = cc,
                  module = rownames(tt),
                  effect_beta = tt$logFC,
                  P = tt$P.Value,
                  stringsAsFactors = FALSE
                )
                tmp$BH_FDR_7modules <- bh(tmp$P)

                # Descriptive replicate-level robustness audit.
                tmp$complete_rank_separation <- vapply(
                  tmp$module,
                  function(m) {
                    y <- hc_Y[m, ]
                    wt <- y[hc_genotype == "WT"]
                    ca <- y[hc_genotype == case_g]
                    eff <- mean(ca, na.rm = TRUE) - mean(wt, na.rm = TRUE)
                    if (!is.finite(eff) || length(wt) < 2L || length(ca) < 2L) {
                      return(FALSE)
                    }
                    if (eff < 0) {
                      max(ca, na.rm = TRUE) < min(wt, na.rm = TRUE)
                    } else if (eff > 0) {
                      min(ca, na.rm = TRUE) > max(wt, na.rm = TRUE)
                    } else {
                      FALSE
                    }
                  },
                  logical(1)
                )

                tmp$evidence_type <-
                  "POSTHOC_HC_SENSITIVITY_MOUSE_LEVEL_PSEUDOBULK"

                hc_stat_rows[[paste(strat, cc, sep = "__")]] <- tmp
              }
            }
          }

          if (length(hc_score_rows) > 0L) {
            hc_scores <- do.call(rbind, hc_score_rows)
            write.csv(
              hc_scores,
              file.path(
                OUTDIR,
                "GSE298597",
                "08B_POSTHOC_high_confidence_frozen_module_pseudobulk_scores.csv"
              ),
              row.names = FALSE
            )
          }

          if (length(hc_stat_rows) > 0L) {
            hc_results <- do.call(rbind, hc_stat_rows)
            write.csv(
              hc_results,
              file.path(
                OUTDIR,
                "GSE298597",
                "09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv"
              ),
              row.names = FALSE
            )

            broad_key <- sc_module_results[
              ,
              c(
                "stratum",
                "contrast",
                "module",
                "effect_beta",
                "P",
                "BH_FDR_7modules"
              ),
              drop = FALSE
            ]
            colnames(broad_key)[4:6] <- c(
              "broad_effect_beta",
              "broad_P",
              "broad_BH_FDR_7modules"
            )

            hc_key <- hc_results[
              ,
              c(
                "stratum",
                "contrast",
                "module",
                "effect_beta",
                "P",
                "BH_FDR_7modules",
                "complete_rank_separation"
              ),
              drop = FALSE
            ]
            colnames(hc_key)[4:6] <- c(
              "HC_effect_beta",
              "HC_P",
              "HC_BH_FDR_7modules"
            )

            sens_compare <- merge(
              broad_key,
              hc_key,
              by = c("stratum", "contrast", "module"),
              all = TRUE,
              sort = FALSE
            )
            sens_compare$direction_concordant_broad_vs_HC <- with(
              sens_compare,
              is.finite(broad_effect_beta) &
                is.finite(HC_effect_beta) &
                sign(broad_effect_beta) == sign(HC_effect_beta)
            )
            sens_compare$broad_FDR_lt_0_05 <- with(
              sens_compare,
              is.finite(broad_BH_FDR_7modules) &
                broad_BH_FDR_7modules < 0.05
            )
            sens_compare$HC_FDR_lt_0_05 <- with(
              sens_compare,
              is.finite(HC_BH_FDR_7modules) &
                HC_BH_FDR_7modules < 0.05
            )

            write.csv(
              sens_compare,
              file.path(
                OUTDIR,
                "GSE298597",
                "10_POSTHOC_broad_vs_high_confidence_sensitivity_comparison.csv"
              ),
              row.names = FALSE
            )
          }
        } else {
          warning(
            "GSE298597 high-confidence sensitivity: no stratum retained all six samples; sensitivity inference skipped, broad analysis remains valid as exploratory."
          )
        }
      }

      # Save light UMAP coordinates only, not the full Seurat object.
      emb <- try(
        Seurat::Embeddings(
          obj,
          reduction = "umap"
        ),
        silent = TRUE
      )

      if (!inherits(emb, "try-error")) {

        md_umap <- obj[[]]
        umap_cells <- rownames(emb)

        missing_umap_cells <- setdiff(
          umap_cells,
          rownames(md_umap)
        )

        if (length(missing_umap_cells) > 0L) {
          stop(
            "Some UMAP cells are absent from Seurat metadata."
          )
        }

        umap_df <- data.frame(
          cell = umap_cells,
          UMAP1 = emb[, 1],
          UMAP2 = emb[, 2],
          GSM = as.character(
            md_umap[umap_cells, "GSM"]
          ),
          stratum = as.character(
            md_umap[umap_cells, "stratum"]
          ),
          genotype = as.character(
            md_umap[umap_cells, "genotype"]
          ),
          cluster = as.character(
            md_umap[umap_cells, "seurat_clusters"]
          ),
          exploratory_class = as.character(
            md_umap[umap_cells, "exploratory_cell_class"]
          ),
          stringsAsFactors = FALSE
        )

        write.csv(
          umap_df,
          file.path(
            OUTDIR,
            "GSE298597",
            "10_EXPLORATORY_UMAP_coordinates.csv"
          ),
          row.names = FALSE
        )
      }

      SC_STATUS <- data.frame(
        stage = "complete",
        status = "PASS_EXPLORATORY",
        message = paste(
          "GSE298597 analyzed within stratum only.",
          "No MAIN-vs-VALIDATION / LPS-vs-noLPS inference performed.",
          "Marker-defined cell annotation and n=2/genotype pseudobulk are exploratory."
        ),
        stringsAsFactors = FALSE
      )

      rm(
        obj,
        norm,
        counts
      )

      invisible(gc())

    }, silent = TRUE)

    if (inherits(
      sc_try,
      "try-error"
    )) {

      SC_STATUS <- data.frame(
        stage = "single_cell_pipeline",
        status = "FAILED_EXPLORATORY_SECTION",
        message = as.character(sc_try),
        stringsAsFactors = FALSE
      )
    }
  }

} else {

  SC_STATUS <- data.frame(
    stage = "user_setting",
    status = "SKIPPED",
    message = "RUN_GSE298597_SINGLE_CELL = FALSE",
    stringsAsFactors = FALSE
  )
}

write.csv(
  SC_STATUS,
  file.path(
    OUTDIR,
    "GSE298597",
    "00_single_cell_pipeline_status.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 26. Result7 standardized master evidence table
# ============================================================

master_bulk <- bulk_long[
  ,
  c(
    "dataset",
    "contrast",
    "module",
    "effect_beta",
    "P",
    "BH_FDR_7modules"
  ),
  drop = FALSE
]

master_bulk$context <- ifelse(
  master_bulk$dataset == "GSE95426",
  "Peripheral_surgery_to_hippocampus",
  "Peripheral_surgery_to_prefrontal_cortex"
)

master_bulk$evidence_type <- "PRIMARY_WHOLE_TISSUE_FROZEN_MODULE_PROJECTION"

colnames(master_bulk)[
  colnames(master_bulk) == "BH_FDR_7modules"
] <- "FDR"

master_r5 <- r5_std[
  ,
  c(
    "dataset",
    "context",
    "module",
    "effect_beta",
    "FDR",
    "evidence_type"
  ),
  drop = FALSE
]

master_r5$contrast <- "ADxKBxN"

master_r5$P <- NA_real_

master_r5 <- master_r5[
  ,
  colnames(master_bulk),
  drop = FALSE
]

master_list <- list(
  master_bulk,
  master_r5
)

if (!is.null(
  sc_module_results
)) {

  master_sc <- data.frame(
    dataset = sc_module_results$dataset,
    contrast = paste(
      sc_module_results$stratum,
      sc_module_results$contrast,
      sep = " | "
    ),
    module = sc_module_results$module,
    effect_beta = sc_module_results$effect_beta,
    P = sc_module_results$P,
    FDR = sc_module_results$BH_FDR_7modules,
    context = paste0(
      "Brain_infiltrating_myeloid | ",
      sc_module_results$stratum
    ),
    evidence_type = sc_module_results$evidence_type,
    stringsAsFactors = FALSE
  )

  master_list[[length(master_list) + 1L]] <- master_sc
}

master_evidence <- do.call(
  rbind,
  master_list
)

master_evidence$display <- MODULE_DISPLAY[
  master_evidence$module
]

write.csv(
  master_evidence,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "05_RESULT7_MASTER_standardized_evidence.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 27. Publication-candidate Figure 7A: primary bulk effects
# ============================================================

plot_bulk_effects <- function(path, type = c("pdf", "png")) {

  type <- match.arg(type)

  if (type == "pdf") {

    pdf(
      path,
      width = 7.6,
      height = 5.8,
      useDingbats = FALSE,
      family = "sans"
    )

  } else {

    png(
      path,
      width = 7.6,
      height = 5.8,
      units = "in",
      res = 600,
      type = "cairo-png"
    )
  }

  par(
    mar = c(5.0, 8.2, 1.8, 1.0),
    family = "sans"
  )

  xx <- bulk_long

  modules <- rev(
    names(MODULES)
  )

  ylim <- c(
    0.5,
    length(modules) + 0.5
  )

  xlim <- range(
    xx$effect_beta,
    finite = TRUE
  )

  pad <- max(
    0.25,
    diff(xlim) * 0.20
  )

  xlim <- c(
    xlim[1] - pad,
    xlim[2] + pad
  )

  plot(
    NA,
    xlim = xlim,
    ylim = ylim,
    axes = FALSE,
    xlab = "Frozen-module effect (case - control)",
    ylab = "",
    bty = "n"
  )

  abline(
    v = 0,
    lty = 2,
    col = "#999999"
  )

  for (i in seq_along(modules)) {

    abline(
      h = i,
      col = COL_GRID,
      lwd = 0.8
    )
  }

  ymap <- setNames(
    seq_along(modules),
    modules
  )

  offset <- c(
    GSE95426 = -0.11,
    GSE174412 = 0.11
  )

  pch_map <- c(
    GSE95426 = 21,
    GSE174412 = 24
  )

  col_map <- c(
    GSE95426 = "#1F5A92",
    GSE174412 = "#C44E52"
  )

  for (i in seq_len(nrow(xx))) {

    y <- ymap[
      xx$module[i]
    ] + offset[
      xx$dataset[i]
    ]

    sig <- is.finite(
      xx$BH_FDR_7modules[i]
    ) &&
      xx$BH_FDR_7modules[i] < 0.05

    points(
      xx$effect_beta[i],
      y,
      pch = pch_map[
        xx$dataset[i]
      ],
      col = col_map[
        xx$dataset[i]
      ],
      bg = if (sig) {
        col_map[
          xx$dataset[i]
        ]
      } else {
        "#FFFFFF"
      },
      cex = if (sig) 1.35 else 1.05,
      lwd = 1.2
    )
  }

  axis(
    1,
    cex.axis = 0.8
  )

  axis(
    2,
    at = seq_along(modules),
    labels = MODULE_DISPLAY[
      modules
    ],
    las = 1,
    tick = FALSE,
    cex.axis = 0.82
  )

  title(
    "Independent surgical-injury projection onto frozen programmes",
    font.main = 2,
    cex.main = 1.0
  )

  legend(
    "bottomright",
    legend = c(
      "GSE95426 hippocampus",
      "GSE174412 prefrontal cortex"
    ),
    pch = c(21, 24),
    col = c(
      "#1F5A92",
      "#C44E52"
    ),
    pt.bg = "#FFFFFF",
    bty = "n",
    cex = 0.78
  )

  mtext(
    "Filled/larger: BH FDR < 0.05 within the prespecified 7-module family",
    side = 1,
    line = 3.4,
    adj = 0,
    cex = 0.65,
    col = "#666666"
  )

  dev.off()
}

plot_bulk_effects(
  file.path(
    OUTDIR,
    "FIGURES",
    "Figure7A_PRIMARY_bulk_module_effects.pdf"
  ),
  "pdf"
)

plot_bulk_effects(
  file.path(
    OUTDIR,
    "FIGURES",
    "Figure7A_PRIMARY_bulk_module_effects_600dpi.png"
  ),
  "png"
)


# ============================================================
# 28. Publication-candidate Figure 7B: replication matrix
# ============================================================

plot_replication_heatmap <- function(path, type = c("pdf", "png")) {

  type <- match.arg(type)

  if (type == "pdf") {

    pdf(
      path,
      width = 6.5,
      height = 5.0,
      useDingbats = FALSE,
      family = "sans"
    )

  } else {

    png(
      path,
      width = 6.5,
      height = 5.0,
      units = "in",
      res = 600,
      type = "cairo-png"
    )
  }

  par(
    mar = c(5.0, 8.2, 1.5, 1.2),
    family = "sans"
  )

  datasets <- c(
    "GSE95426",
    "GSE174412"
  )

  modules <- rev(
    names(MODULES)
  )

  mat <- matrix(
    NA_real_,
    nrow = length(modules),
    ncol = length(datasets),
    dimnames = list(
      modules,
      datasets
    )
  )

  fdr <- mat

  for (i in seq_len(nrow(bulk_long))) {

    mat[
      bulk_long$module[i],
      bulk_long$dataset[i]
    ] <- bulk_long$effect_beta[i]

    fdr[
      bulk_long$module[i],
      bulk_long$dataset[i]
    ] <- bulk_long$BH_FDR_7modules[i]
  }

  maxabs <- max(
    abs(mat),
    na.rm = TRUE
  )

  plot(
    NA,
    xlim = c(
      0.5,
      2.5
    ),
    ylim = c(
      0.5,
      7.5
    ),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )

  for (i in seq_along(modules)) {

    for (j in seq_along(datasets)) {

      v <- mat[
        modules[i],
        datasets[j]
      ]

      q <- fdr[
        modules[i],
        datasets[j]
      ]

      col <- if (
        is.finite(q) &&
        q >= 0.10
      ) {
        COL_NS
      } else {
        effect_color(
          v,
          lim = maxabs
        )
      }

      if (
        is.finite(q) &&
        q >= 0.05 &&
        q < 0.10
      ) {
        col <- adjustcolor(
          col,
          alpha.f = 0.35
        )
      }

      rect(
        j - 0.5,
        i - 0.5,
        j + 0.5,
        i + 0.5,
        col = col,
        border = "#FFFFFF"
      )

      ss <- sig_symbol(q)

      if (nzchar(ss)) {
        text(
          j,
          i,
          ss,
          font = 2,
          cex = 0.9
        )
      }
    }
  }

  rect(
    0.5,
    0.5,
    2.5,
    7.5,
    border = "#555555"
  )

  axis(
    1,
    at = 1:2,
    labels = c(
      "GSE95426\nhippocampus",
      "GSE174412\nprefrontal cortex"
    ),
    tick = FALSE,
    cex.axis = 0.8
  )

  axis(
    2,
    at = 1:7,
    labels = MODULE_DISPLAY[
      modules
    ],
    las = 1,
    tick = FALSE,
    cex.axis = 0.80
  )

  title(
    "Cross-model frozen-programme replication",
    font.main = 2,
    cex.main = 1.0
  )

  mtext(
    ". FDR<0.10   * <0.05   ** <0.01   *** <0.001",
    side = 1,
    line = 3.5,
    cex = 0.66,
    col = "#666666"
  )

  dev.off()
}

plot_replication_heatmap(
  file.path(
    OUTDIR,
    "FIGURES",
    "Figure7B_PRIMARY_bulk_replication_heatmap.pdf"
  ),
  "pdf"
)

plot_replication_heatmap(
  file.path(
    OUTDIR,
    "FIGURES",
    "Figure7B_PRIMARY_bulk_replication_heatmap_600dpi.png"
  ),
  "png"
)


# ============================================================
# 29. Compact automated result summary
# ============================================================

summary_rows <- list()

for (dataset in c(
  "GSE95426",
  "GSE174412"
)) {

  rr <- bulk_results[[dataset]]

  summary_rows[[dataset]] <- data.frame(
    dataset = dataset,
    n_modules_FDR_lt_0_05 = sum(
      rr$BH_FDR_7modules < 0.05,
      na.rm = TRUE
    ),
    n_modules_FDR_lt_0_10 = sum(
      rr$BH_FDR_7modules < 0.10,
      na.rm = TRUE
    ),
    strongest_positive_module = if (
      any(is.finite(rr$effect_beta))
    ) {
      rr$module[
        which.max(
          rr$effect_beta
        )
      ]
    } else {
      NA_character_
    },
    strongest_negative_module = if (
      any(is.finite(rr$effect_beta))
    ) {
      rr$module[
        which.min(
          rr$effect_beta
        )
      ]
    } else {
      NA_character_
    },
    stringsAsFactors = FALSE
  )
}

bulk_summary <- do.call(
  rbind,
  summary_rows
)

write.csv(
  bulk_summary,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "06_PRIMARY_bulk_analysis_summary.csv"
  ),
  row.names = FALSE
)

cross_summary <- data.frame(
  metric = c(
    "direction_concordant_modules",
    "both_nominal_P_lt_0_05",
    "both_FDR_lt_0_10",
    "Result5_ADxKBxN_modules_FDR_lt_0_05",
    "GSE298597_single_cell_status"
  ),
  value = c(
    sum(
      replication$direction_concordant,
      na.rm = TRUE
    ),
    sum(
      replication$both_nominal_P_lt_0_05,
      na.rm = TRUE
    ),
    sum(
      replication$both_FDR_lt_0_10,
      na.rm = TRUE
    ),
    sum(
      r5_std$FDR < 0.05,
      na.rm = TRUE
    ),
    SC_STATUS$status[1]
  ),
  stringsAsFactors = FALSE
)

write.csv(
  cross_summary,
  file.path(
    OUTDIR,
    "CROSS_DATASET",
    "07_RESULT7_key_summary_metrics.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 30. Freeze notes
# ============================================================

freeze_notes <- c(
  "SCI3 Result7 Formal Analysis v1.0.10 GSE298597SENSITIVITY",
  "=================================",
  "",
  "PRIMARY QUESTION",
  "Whether peripheral surgical injury projects onto the same prespecified disease-associated myeloid/microglial programmes identified in Results1-6.",
  "",
  "PRIMARY DATASETS",
  "GSE95426: whole hippocampal tissue, POCD vs Control, n=6 vs 6.",
  "GSE174412: whole prefrontal cortex, PND surgery vs Control, n=3 vs 3.",
  "",
  "PRIMARY STATISTICAL UNIT",
  "Biological mouse/sample. Frozen modules are scored per sample after gene-wise standardization within dataset. Seven-module BH FDR is applied within each prespecified contrast.",
  "",
  "INTERPRETIVE LIMIT",
  "Because GSE95426 and GSE174412 are whole brain-region transcriptomes, module changes may reflect cellular abundance and/or transcriptional state. They are programme projections and are not interpreted as microglia-specific causal effects.",
  "",
  "RESULT5 / GSE213157",
  "Reused exactly from frozen Result5 outputs. The ADxKBxN seven-module interaction remains a null/boundary comparator and is not re-estimated from raw data.",
  "",
  "GSE298597",
  "Exploratory single-cell support only. MAIN (CD11a-enriched + LPS) and VALIDATION (CD45-enriched + no LPS) are analyzed as separate strata. No LPS-vs-noLPS or genotype-by-LPS test is permitted because enrichment protocol and LPS exposure are confounded.",
  "The single-cell section uses conservative QC and marker-defined exploratory cell classes because downloaded files are raw 10X H5 rather than the investigators' final published filtered object.",
  "Mouse-level pseudobulk is used for module contrasts; individual cells are never treated as independent biological replicates.",
  "v1.0.10 additionally performs a POST-HOC conservative high-confidence infiltrating-myeloid sensitivity analysis. This sensitivity analysis does not replace the broad exploratory result and is used only to assess annotation robustness.",
  "",
  "CROSS-DATASET ANALYSIS",
  "Direction concordance across the two surgical-injury datasets is primary descriptive replication. Fixed-effect Hedges-g meta-analysis is explicitly SECONDARY/EXPLORATORY because only two heterogeneous whole-tissue studies are available.",
  "",
  "CAUSAL CLAIMS NOT PERMITTED",
  "No direct LGALS3-LAG3-TREM2 ligand-receptor cascade.",
  "No proof that bulk-tissue module projection is microglia-specific.",
  "No MAIN-vs-VALIDATION inference in GSE298597.",
  "No cell-level pseudoreplication."
)

writeLines(
  freeze_notes,
  file.path(
    OUTDIR,
    "RESULT7_FORMAL_ANALYSIS_FREEZE_NOTES_v1.0.txt"
  ),
  useBytes = TRUE
)


# ============================================================
# 31. Input provenance
# ============================================================

provenance_paths <- c(
  file.path(
    GSE95426_DIR,
    "GSE95426_family.soft.gz"
  ),
  file.path(
    GSE95426_DIR,
    "GSE95426_series_matrix.txt.gz"
  ),
  file.path(
    GSE95426_DIR,
    "GSE95426_RAW.tar"
  ),
  file.path(
    GSE174412_DIR,
    "GSE174412_family.soft.gz"
  ),
  file.path(
    GSE174412_DIR,
    "GSE174412_series_matrix.txt.gz"
  ),
  file.path(
    GSE174412_DIR,
    "GSE174412_RAW.tar"
  ),
  r5_primary_file,
  file.path(
    GSE298597_DIR,
    "GSE298597_family.soft.gz"
  ),
  file.path(
    GSE298597_DIR,
    "GSE298597_series_matrix.txt.gz"
  ),
  file.path(
    GSE298597_DIR,
    "GSE298597_RAW.tar"
  )
)

provenance <- data.frame(
  path = provenance_paths,
  exists = file.exists(
    provenance_paths
  ),
  size_bytes = ifelse(
    file.exists(provenance_paths),
    file.info(provenance_paths)$size,
    NA_real_
  ),
  md5_if_le_250MB = vapply(
    provenance_paths,
    safe_md5,
    character(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  provenance,
  file.path(
    OUTDIR,
    "RESULT7_INPUT_PROVENANCE.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 32. Console summary
# ============================================================

msg("")
msg("============================================================")
msg("SCI3 RESULT7 FORMAL ANALYSIS v1.0.10 GSE298597SENSITIVITY COMPLETE")
msg("============================================================")
msg("")
msg("Primary bulk results:")
print(
  bulk_summary,
  row.names = FALSE
)

msg("")
msg("Cross-dataset replication:")
print(
  replication[
    ,
    c(
      "module",
      "GSE95426_beta",
      "GSE95426_FDR",
      "GSE174412_beta",
      "GSE174412_FDR",
      "direction_concordant"
    )
  ],
  row.names = FALSE
)

msg("")
msg(
  "Result5 GSE213157 boundary: ",
  sum(
    r5_std$FDR < 0.05,
    na.rm = TRUE
  ),
  "/",
  nrow(r5_std),
  " modules FDR<0.05"
)

msg("")
msg(
  "GSE298597 single-cell status: ",
  SC_STATUS$status[1]
)

if (!is.na(
  SC_STATUS$message[1]
)) {
  msg(
    "  ",
    SC_STATUS$message[1]
  )
}

msg("")
msg("Main output directory:")
msg("  ", OUTDIR)

msg("")
msg("Send me these files/results next:")
msg("  CROSS_DATASET/02_PRIMARY_bulk_cross_dataset_replication.csv")
msg("  CROSS_DATASET/04_SECONDARY_EXPLORATORY_fixed_effect_meta.csv")
msg("  CROSS_DATASET/07_RESULT7_key_summary_metrics.csv")
msg("  GSE95426/07_frozen_module_gene_coverage.csv")
msg("  GSE174412/07_frozen_module_gene_coverage.csv")
msg("  GSE298597/00_single_cell_pipeline_status.csv")
msg("  GSE298597/02B_H5_modality_selection_audit.csv")
msg("  GSE298597/03_single_cell_QC_by_sample.csv")
msg("  GSE298597/03B_merged_object_sample_audit.csv")
msg("  GSE298597/04_EXPLORATORY_cluster_marker_annotation_audit.csv")
msg("  GSE298597/05_EXPLORATORY_sample_cell_composition.csv")
msg("  GSE298597/06_EXPLORATORY_pseudobulk_cell_number_audit.csv")
msg("  GSE298597/06B_EXPLORATORY_pseudobulk_stratum_eligibility.csv")
msg("  GSE298597/09_EXPLORATORY_within_stratum_genotype_module_contrasts.csv (if generated)")
msg("  GSE298597/04B_POSTHOC_high_confidence_infiltrating_cluster_audit.csv")
msg("  GSE298597/05B_POSTHOC_high_confidence_infiltrating_sample_composition.csv")
msg("  GSE298597/06C_POSTHOC_high_confidence_pseudobulk_cell_number_audit.csv")
msg("  GSE298597/06D_POSTHOC_high_confidence_pseudobulk_stratum_eligibility.csv")
msg("  GSE298597/08B_POSTHOC_high_confidence_frozen_module_pseudobulk_scores.csv (if generated)")
msg("  GSE298597/09B_POSTHOC_high_confidence_within_stratum_genotype_module_contrasts.csv (if generated)")
msg("  GSE298597/10_POSTHOC_broad_vs_high_confidence_sensitivity_comparison.csv (if generated)")
msg("============================================================")

