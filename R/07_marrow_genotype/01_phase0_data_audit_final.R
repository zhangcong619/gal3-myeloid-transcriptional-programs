# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result7_Phase0_DataAudit_v1.0.R
#
# Purpose
# -------
# Phase-0 / data-structure audit for Result7.
#
# Datasets:
#   GSE95426
#   GSE174412
#   GSE213157  <- already processed/frozen in Result5; audit/reuse only
#   GSE298597
#
# Core principles
# ---------------
# 1. Do NOT infer biological groups from sample order.
# 2. Do NOT positionally align GEO metadata to raw-expression columns/files.
# 3. Do NOT reprocess GSE213157 if validated Result5 outputs are available.
# 4. First lock GSM -> title/source/characteristics -> raw file/column structure.
# 5. No new biological statistics are performed in this script.
# 6. Base R only. No package installation.
#
# Main output:
#   E:/AD3/Result 7/SCI3_Result7_Phase0_DataAudit_v1.0_output/
############################################################

options(stringsAsFactors = FALSE)
options(width = 180)

# ============================================================
# 0. Paths
# ============================================================

ROOT <- gal3_path("E:/AD3/Result 7")

DATASETS <- c(
  "GSE95426",
  "GSE174412",
  "GSE213157",
  "GSE298597"
)

DATA_DIRS <- setNames(
  file.path(ROOT, DATASETS),
  DATASETS
)

# Frozen Result5 location for GSE213157.
RESULT5_DIR <- gal3_path("E:/AD3/Result 5/SCI3_Result5_GSE213157_v1.0.1_output")

OUTDIR <- file.path(
  ROOT,
  "SCI3_Result7_Phase0_DataAudit_v1.0_output"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

for (d in DATASETS) {
  dir.create(
    file.path(OUTDIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ============================================================
# 1. Helpers
# ============================================================

trim_quotes <- function(x) {
  x <- trimws(x)
  x <- sub('^"', '', x)
  x <- sub('"$', '', x)
  x
}

safe_num <- function(x) {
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

file_ext2 <- function(x) {

  b <- basename(x)
  bl <- tolower(b)

  if (grepl("\\.tar\\.gz$", bl)) return("tar.gz")
  if (grepl("\\.txt\\.gz$", bl)) return("txt.gz")
  if (grepl("\\.tsv\\.gz$", bl)) return("tsv.gz")
  if (grepl("\\.csv\\.gz$", bl)) return("csv.gz")
  if (grepl("\\.mtx\\.gz$", bl)) return("mtx.gz")
  if (grepl("\\.fastq\\.gz$", bl)) return("fastq.gz")
  if (grepl("\\.fq\\.gz$", bl)) return("fq.gz")
  if (grepl("\\.cel\\.gz$", bl)) return("cel.gz")

  ext <- tools::file_ext(bl)

  if (!nzchar(ext)) {
    return("[none]")
  }

  ext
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

parse_tab_values <- function(line) {

  sp <- strsplit(
    line,
    "\t",
    fixed = TRUE
  )[[1]]

  if (length(sp) <= 1L) {
    return(character())
  }

  vapply(
    sp[-1],
    trim_quotes,
    character(1)
  )
}

normalize_field_name <- function(x) {

  x <- sub("^!Sample_", "", x)
  x <- sub("\\s*=.*$", "", x)
  x <- gsub("_ch[0-9]+$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)

  tolower(x)
}

sanitize_colname <- function(x) {

  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)

  if (!nzchar(x)) {
    x <- "characteristic"
  }

  x
}

collapse_unique <- function(x) {

  x <- x[
    !is.na(x) &
    nzchar(trimws(x))
  ]

  x <- unique(trimws(x))

  if (length(x) == 0L) {
    return(NA_character_)
  }

  paste(
    x,
    collapse = " | "
  )
}

# ============================================================
# 2. File inventory
# ============================================================

inventory_one_dataset <- function(dataset, dirpath) {

  if (!dir.exists(dirpath)) {

    return(
      data.frame(
        dataset = dataset,
        path = dirpath,
        filename = NA_character_,
        exists = FALSE,
        size_bytes = NA_real_,
        size_mb = NA_real_,
        extension = NA_character_,
        md5_if_le_250MB = NA_character_,
        stringsAsFactors = FALSE
      )
    )
  }

  ff <- list.files(
    dirpath,
    full.names = TRUE,
    recursive = FALSE,
    all.files = FALSE
  )

  if (length(ff) == 0L) {

    return(
      data.frame(
        dataset = dataset,
        path = dirpath,
        filename = NA_character_,
        exists = TRUE,
        size_bytes = NA_real_,
        size_mb = NA_real_,
        extension = NA_character_,
        md5_if_le_250MB = NA_character_,
        stringsAsFactors = FALSE
      )
    )
  }

  info <- file.info(ff)

  data.frame(
    dataset = dataset,
    path = normalizePath(
      ff,
      winslash = "/",
      mustWork = FALSE
    ),
    filename = basename(ff),
    exists = TRUE,
    size_bytes = info$size,
    size_mb = round(info$size / 1024^2, 3),
    extension = vapply(
      ff,
      file_ext2,
      character(1)
    ),
    md5_if_le_250MB = vapply(
      ff,
      safe_md5,
      character(1)
    ),
    stringsAsFactors = FALSE
  )
}

file_inventory <- do.call(
  rbind,
  lapply(
    DATASETS,
    function(d) {
      inventory_one_dataset(
        d,
        DATA_DIRS[[d]]
      )
    }
  )
)

write.csv(
  file_inventory,
  file.path(
    OUTDIR,
    "01_MASTER_file_inventory.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 3. SOFT parser
# ============================================================

parse_soft_samples <- function(path) {

  if (!file.exists(path)) {
    return(data.frame())
  }

  lines <- read_text_lines(path)

  sample_idx <- grep(
    "^\\^SAMPLE\\s*=",
    lines
  )

  if (length(sample_idx) == 0L) {
    return(data.frame())
  }

  out <- vector(
    "list",
    length(sample_idx)
  )

  for (i in seq_along(sample_idx)) {

    st <- sample_idx[i]

    en <- if (i < length(sample_idx)) {
      sample_idx[i + 1L] - 1L
    } else {
      length(lines)
    }

    blk <- lines[st:en]

    gsm <- trimws(
      sub(
        "^\\^SAMPLE\\s*=\\s*",
        "",
        blk[1]
      )
    )

    meta_lines <- blk[
      grepl(
        "^!Sample_",
        blk
      )
    ]

    rec <- list(
      GSM = gsm
    )

    if (length(meta_lines) > 0L) {

      for (ln in meta_lines) {

        key <- normalize_field_name(ln)

        val <- sub(
          "^[^=]*=\\s*",
          "",
          ln
        )

        val <- trim_quotes(val)

        if (is.null(rec[[key]])) {
          rec[[key]] <- val
        } else {
          rec[[key]] <- paste(
            rec[[key]],
            val,
            sep = " | "
          )
        }
      }
    }

    out[[i]] <- rec
  }

  all_keys <- unique(
    unlist(
      lapply(
        out,
        names
      )
    )
  )

  df <- as.data.frame(
    matrix(
      NA_character_,
      nrow = length(out),
      ncol = length(all_keys),
      dimnames = list(
        NULL,
        all_keys
      )
    ),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(out)) {

    for (nm in names(out[[i]])) {
      df[i, nm] <- out[[i]][[nm]]
    }
  }

  df
}

# ============================================================
# 4. Series-matrix metadata parser
# ============================================================

parse_series_matrix_metadata <- function(path) {

  if (!file.exists(path)) {
    return(data.frame())
  }

  lines <- read_text_lines(path)

  meta_lines <- lines[
    grepl(
      "^!Sample_",
      lines
    )
  ]

  if (length(meta_lines) == 0L) {
    return(data.frame())
  }

  records <- list()
  max_n <- 0L

  for (ln in meta_lines) {

    key_raw <- sub(
      "\\s*=.*$",
      "",
      ln
    )

    key <- normalize_field_name(
      key_raw
    )

    vals <- parse_tab_values(
      ln
    )

    if (length(vals) == 0L) {
      next
    }

    max_n <- max(
      max_n,
      length(vals)
    )

    if (is.null(records[[key]])) {
      records[[key]] <- list(vals)
    } else {
      records[[key]][[
        length(records[[key]]) + 1L
      ]] <- vals
    }
  }

  if (max_n == 0L) {
    return(data.frame())
  }

  df <- data.frame(
    sample_index = seq_len(max_n),
    stringsAsFactors = FALSE
  )

  for (key in names(records)) {

    rr <- records[[key]]

    if (length(rr) == 1L) {

      vals <- rr[[1]]

      length(vals) <- max_n

      df[[key]] <- vals

    } else {

      for (j in seq_along(rr)) {

        vals <- rr[[j]]
        length(vals) <- max_n

        df[[paste0(
          key,
          "_",
          j
        )]] <- vals
      }
    }
  }

  # Standardize GEO accession if available.
  geo_candidates <- grep(
    "^geo_accession",
    colnames(df),
    value = TRUE
  )

  if (length(geo_candidates) > 0L) {

    df$GSM <- df[[
      geo_candidates[1]
    ]]

  } else {

    df$GSM <- NA_character_
  }

  # Put GSM first.
  df <- df[
    ,
    c(
      "GSM",
      setdiff(
        colnames(df),
        "GSM"
      )
    ),
    drop = FALSE
  ]

  df
}

# ============================================================
# 5. Characteristics expansion
# ============================================================

expand_characteristics <- function(df) {

  if (nrow(df) == 0L) {
    return(df)
  }

  char_cols <- grep(
    "^characteristics",
    colnames(df),
    value = TRUE
  )

  if (length(char_cols) == 0L) {
    return(df)
  }

  key_value_rows <- vector(
    "list",
    nrow(df)
  )

  all_keys <- character()

  for (i in seq_len(nrow(df))) {

    kv <- list()

    vals <- unlist(
      df[
        i,
        char_cols,
        drop = FALSE
      ],
      use.names = FALSE
    )

    vals <- vals[
      !is.na(vals) &
      nzchar(trimws(vals))
    ]

    for (v in vals) {

      pieces <- unlist(
        strsplit(
          v,
          "\\s*\\|\\s*"
        )
      )

      for (piece in pieces) {

        if (!grepl(
          ":",
          piece,
          fixed = TRUE
        )) {
          next
        }

        k <- trimws(
          sub(
            ":.*$",
            "",
            piece
          )
        )

        vv <- trimws(
          sub(
            "^[^:]*:\\s*",
            "",
            piece
          )
        )

        kk <- sanitize_colname(k)

        if (is.null(kv[[kk]])) {
          kv[[kk]] <- vv
        } else {
          kv[[kk]] <- paste(
            kv[[kk]],
            vv,
            sep = " | "
          )
        }

        all_keys <- c(
          all_keys,
          kk
        )
      }
    }

    key_value_rows[[i]] <- kv
  }

  all_keys <- unique(
    all_keys
  )

  if (length(all_keys) == 0L) {
    return(df)
  }

  for (kk in all_keys) {

    df[[paste0(
      "char_",
      kk
    )]] <- NA_character_

    for (i in seq_len(nrow(df))) {

      if (!is.null(
        key_value_rows[[i]][[kk]]
      )) {

        df[
          i,
          paste0(
            "char_",
            kk
          )
        ] <- key_value_rows[[i]][[kk]]
      }
    }
  }

  df
}

# ============================================================
# 6. Series-matrix structure audit
# ============================================================

audit_series_matrix_structure <- function(path) {

  if (!file.exists(path)) {

    return(
      data.frame(
        file = path,
        table_begin_found = FALSE,
        table_end_found = FALSE,
        n_data_rows = NA_integer_,
        n_columns_header = NA_integer_,
        n_sample_columns = NA_integer_,
        first_column_name = NA_character_,
        sample_header_preview = NA_character_,
        stringsAsFactors = FALSE
      )
    )
  }

  lines <- read_text_lines(path)

  ib <- grep(
    "^!series_matrix_table_begin",
    lines
  )

  ie <- grep(
    "^!series_matrix_table_end",
    lines
  )

  if (length(ib) == 0L || length(ie) == 0L) {

    return(
      data.frame(
        file = path,
        table_begin_found = length(ib) > 0L,
        table_end_found = length(ie) > 0L,
        n_data_rows = NA_integer_,
        n_columns_header = NA_integer_,
        n_sample_columns = NA_integer_,
        first_column_name = NA_character_,
        sample_header_preview = NA_character_,
        stringsAsFactors = FALSE
      )
    )
  }

  ib <- ib[1]
  ie <- ie[
    ie > ib
  ][1]

  header_line <- lines[
    ib + 1L
  ]

  hdr <- strsplit(
    header_line,
    "\t",
    fixed = TRUE
  )[[1]]

  hdr <- vapply(
    hdr,
    trim_quotes,
    character(1)
  )

  data.frame(
    file = path,
    table_begin_found = TRUE,
    table_end_found = TRUE,
    n_data_rows = max(
      0L,
      ie - ib - 2L
    ),
    n_columns_header = length(hdr),
    n_sample_columns = max(
      0L,
      length(hdr) - 1L
    ),
    first_column_name = if (length(hdr) >= 1L) {
      hdr[1]
    } else {
      NA_character_
    },
    sample_header_preview = paste(
      head(
        hdr[-1],
        8L
      ),
      collapse = " | "
    ),
    stringsAsFactors = FALSE
  )
}

extract_series_matrix_sample_headers <- function(path) {

  if (!file.exists(path)) {
    return(character())
  }

  lines <- read_text_lines(path)

  ib <- grep(
    "^!series_matrix_table_begin",
    lines
  )

  if (length(ib) == 0L) {
    return(character())
  }

  hdr <- strsplit(
    lines[
      ib[1] + 1L
    ],
    "\t",
    fixed = TRUE
  )[[1]]

  hdr <- vapply(
    hdr,
    trim_quotes,
    character(1)
  )

  if (length(hdr) <= 1L) {
    return(character())
  }

  hdr[-1]
}

# ============================================================
# 7. TAR/archive inventory
# ============================================================

list_tar_members <- function(path) {

  if (!file.exists(path)) {
    return(character())
  }

  out <- try(
    utils::untar(
      path,
      list = TRUE
    ),
    silent = TRUE
  )

  if (inherits(
    out,
    "try-error"
  )) {
    return(character())
  }

  out
}

classify_member <- function(x) {

  y <- tolower(
    basename(x)
  )

  if (grepl("barcodes\\.tsv(\\.gz)?$", y)) {
    return("10x_barcodes")
  }

  if (grepl("(features|genes)\\.tsv(\\.gz)?$", y)) {
    return("10x_features")
  }

  if (grepl("matrix\\.mtx(\\.gz)?$", y)) {
    return("10x_matrix")
  }

  if (grepl("\\.h5(ad)?$", y)) {
    return("HDF5_or_h5ad")
  }

  if (grepl("\\.loom$", y)) {
    return("loom")
  }

  if (grepl("\\.rds$", y)) {
    return("RDS")
  }

  if (grepl("\\.cel(\\.gz)?$", y)) {
    return("microarray_CEL")
  }

  if (grepl("\\.(fastq|fq)(\\.gz)?$", y)) {
    return("FASTQ")
  }

  if (grepl("\\.(bam|sam|cram)$", y)) {
    return("alignment")
  }

  if (grepl("\\.(csv|tsv|txt)(\\.gz)?$", y)) {
    return("text_matrix_or_table")
  }

  if (grepl("\\.mtx(\\.gz)?$", y)) {
    return("matrix_market")
  }

  if (grepl("\\.gz$", y)) {
    return("gzip_other")
  }

  if (grepl("/$", x)) {
    return("directory")
  }

  "other"
}

audit_tar <- function(dataset, path, outdir) {

  members <- list_tar_members(
    path
  )

  if (length(members) == 0L) {

    return(
      data.frame(
        dataset = dataset,
        archive = path,
        n_members = 0L,
        dominant_member_type = NA_character_,
        inferred_modality = "UNRESOLVED_OR_ARCHIVE_LISTING_FAILED",
        stringsAsFactors = FALSE
      )
    )
  }

  types <- vapply(
    members,
    classify_member,
    character(1)
  )

  member_df <- data.frame(
    dataset = dataset,
    archive = basename(path),
    member = members,
    member_type = types,
    extension = vapply(
      members,
      file_ext2,
      character(1)
    ),
    stringsAsFactors = FALSE
  )

  write.csv(
    member_df,
    file.path(
      outdir,
      paste0(
        "05_",
        tools::file_path_sans_ext(
          basename(path)
        ),
        "_archive_members.csv"
      )
    ),
    row.names = FALSE
  )

  type_tab <- sort(
    table(types),
    decreasing = TRUE
  )

  summary_df <- data.frame(
    member_type = names(type_tab),
    n = as.integer(type_tab),
    stringsAsFactors = FALSE
  )

  write.csv(
    summary_df,
    file.path(
      outdir,
      paste0(
        "06_",
        tools::file_path_sans_ext(
          basename(path)
        ),
        "_archive_member_type_summary.csv"
      )
    ),
    row.names = FALSE
  )

  present <- names(type_tab)

  inferred <- if (
    all(
      c(
        "10x_barcodes",
        "10x_features",
        "10x_matrix"
      ) %in% present
    )
  ) {
    "10x_count_matrix_bundle"
  } else if (
    "microarray_CEL" %in% present
  ) {
    "microarray_CEL_raw"
  } else if (
    "FASTQ" %in% present
  ) {
    "FASTQ_raw_reads"
  } else if (
    "alignment" %in% present
  ) {
    "aligned_reads"
  } else if (
    "HDF5_or_h5ad" %in% present
  ) {
    "HDF5_h5_or_h5ad"
  } else if (
    "text_matrix_or_table" %in% present
  ) {
    "text_matrix_or_table"
  } else {
    "mixed_or_unresolved"
  }

  data.frame(
    dataset = dataset,
    archive = path,
    n_members = length(members),
    dominant_member_type = names(type_tab)[1],
    inferred_modality = inferred,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 8. Merge metadata sources conservatively
# ============================================================

merge_metadata_sources <- function(
  soft_df,
  series_df
) {

  if (nrow(soft_df) == 0L &&
      nrow(series_df) == 0L) {
    return(data.frame())
  }

  if (nrow(soft_df) == 0L) {
    out <- series_df
    out$metadata_source <- "series_matrix_only"
    return(out)
  }

  if (nrow(series_df) == 0L) {
    out <- soft_df
    out$metadata_source <- "SOFT_only"
    return(out)
  }

  if (!"GSM" %in% colnames(soft_df) ||
      !"GSM" %in% colnames(series_df)) {

    stop(
      "Cannot merge metadata because GSM column is absent."
    )
  }

  all_gsm <- unique(
    c(
      soft_df$GSM,
      series_df$GSM
    )
  )

  out <- data.frame(
    GSM = all_gsm,
    stringsAsFactors = FALSE
  )

  # Add source-prefixed fields to prevent silent overwriting.
  soft2 <- soft_df
  names(soft2)[
    names(soft2) != "GSM"
  ] <- paste0(
    "soft_",
    names(soft2)[
      names(soft2) != "GSM"
    ]
  )

  series2 <- series_df
  names(series2)[
    names(series2) != "GSM"
  ] <- paste0(
    "series_",
    names(series2)[
      names(series2) != "GSM"
    ]
  )

  out <- merge(
    out,
    soft2,
    by = "GSM",
    all.x = TRUE,
    sort = FALSE
  )

  out <- merge(
    out,
    series2,
    by = "GSM",
    all.x = TRUE,
    sort = FALSE
  )

  out$metadata_source <- ifelse(
    out$GSM %in% soft_df$GSM &
    out$GSM %in% series_df$GSM,
    "SOFT+series_matrix",
    ifelse(
      out$GSM %in% soft_df$GSM,
      "SOFT_only",
      "series_matrix_only"
    )
  )

  out
}

# ============================================================
# 9. GSM consistency audit
# ============================================================

audit_gsm_consistency <- function(
  soft_df,
  series_df,
  matrix_headers
) {

  soft_gsm <- if (
    nrow(soft_df) > 0L &&
    "GSM" %in% colnames(soft_df)
  ) {
    unique(
      soft_df$GSM[
        !is.na(soft_df$GSM) &
        nzchar(soft_df$GSM)
      ]
    )
  } else {
    character()
  }

  series_gsm <- if (
    nrow(series_df) > 0L &&
    "GSM" %in% colnames(series_df)
  ) {
    unique(
      series_df$GSM[
        !is.na(series_df$GSM) &
        nzchar(series_df$GSM)
      ]
    )
  } else {
    character()
  }

  matrix_gsm <- matrix_headers[
    grepl(
      "^GSM[0-9]+$",
      matrix_headers
    )
  ]

  data.frame(
    source = c(
      "SOFT",
      "series_metadata",
      "series_table_header"
    ),
    n_unique_GSM = c(
      length(soft_gsm),
      length(series_gsm),
      length(unique(matrix_gsm))
    ),
    duplicate_GSM = c(
      anyDuplicated(soft_gsm) > 0L,
      anyDuplicated(series_gsm) > 0L,
      anyDuplicated(matrix_gsm) > 0L
    ),
    GSM_preview = c(
      paste(head(soft_gsm, 8), collapse = " | "),
      paste(head(series_gsm, 8), collapse = " | "),
      paste(head(matrix_gsm, 8), collapse = " | ")
    ),
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 10. Result5 frozen-output audit for GSE213157
# ============================================================

audit_result5_frozen <- function() {

  required <- c(
    "06_resolved_sample_metadata.csv",
    "16_frozen_module_sample_scores.csv",
    "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv",
    "24_PRIMARY_disease_background_routing_profile.csv",
    "27_FORMAL_targeted_Lgals3_Tlr4_P2ry12_bridge_analysis.csv",
    "RESULT5_ANALYSIS_FREEZE_NOTES_v1.0.1.txt"
  )

  pp <- file.path(
    RESULT5_DIR,
    required
  )

  data.frame(
    file = required,
    path = pp,
    exists = file.exists(pp),
    size_bytes = ifelse(
      file.exists(pp),
      file.info(pp)$size,
      NA_real_
    ),
    stringsAsFactors = FALSE
  )
}

result5_frozen_audit <- audit_result5_frozen()

write.csv(
  result5_frozen_audit,
  file.path(
    OUTDIR,
    "GSE213157",
    "00_Result5_frozen_output_reuse_audit.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 11. Per-dataset audit
# ============================================================

dataset_summaries <- list()
archive_summaries <- list()
metadata_master <- list()

for (dataset in DATASETS) {

  cat(
    "\n============================================================\n"
  )
  cat(
    "Auditing ",
    dataset,
    "\n",
    sep = ""
  )
  cat(
    "============================================================\n"
  )

  ddir <- DATA_DIRS[[dataset]]
  odir <- file.path(
    OUTDIR,
    dataset
  )

  if (!dir.exists(ddir)) {

    dataset_summaries[[dataset]] <- data.frame(
      dataset = dataset,
      data_dir_exists = FALSE,
      n_files = 0L,
      soft_file = NA_character_,
      series_matrix_file = NA_character_,
      n_SOFT_samples = NA_integer_,
      n_series_metadata_samples = NA_integer_,
      n_series_table_sample_columns = NA_integer_,
      archive_modality = NA_character_,
      phase0_status = "FAIL_DATA_DIRECTORY_MISSING",
      stringsAsFactors = FALSE
    )

    next
  }

  ff <- list.files(
    ddir,
    full.names = TRUE,
    recursive = FALSE
  )

  soft_candidates <- ff[
    grepl(
      "_family\\.soft\\.gz$",
      ff,
      ignore.case = TRUE
    )
  ]

  series_candidates <- ff[
    grepl(
      "_series_matrix\\.txt\\.gz$",
      ff,
      ignore.case = TRUE
    )
  ]

  archive_candidates <- ff[
    grepl(
      "\\.(tar|tar\\.gz|tgz|zip)$",
      ff,
      ignore.case = TRUE
    )
  ]

  # Also include compressed processed files that may not be tar/zip.
  compressed_other <- ff[
    grepl(
      "\\.(gz|bz2|xz)$",
      ff,
      ignore.case = TRUE
    ) &
    !ff %in% c(
      soft_candidates,
      series_candidates
    )
  ]

  soft_file <- if (
    length(soft_candidates) > 0L
  ) {
    soft_candidates[1]
  } else {
    NA_character_
  }

  series_file <- if (
    length(series_candidates) > 0L
  ) {
    series_candidates[1]
  } else {
    NA_character_
  }

  # ----------------------------------------------------------
  # GSE213157 rule: reuse frozen Result5
  # ----------------------------------------------------------

  if (dataset == "GSE213157" &&
      all(result5_frozen_audit$exists)) {

    cat(
      "Validated Result5 outputs found: GSE213157 will be reused, not reprocessed.\n"
    )
  }

  # ----------------------------------------------------------
  # Parse SOFT
  # ----------------------------------------------------------

  soft_df <- if (
    !is.na(soft_file)
  ) {
    parse_soft_samples(
      soft_file
    )
  } else {
    data.frame()
  }

  soft_df <- expand_characteristics(
    soft_df
  )

  if (nrow(soft_df) > 0L) {

    write.csv(
      soft_df,
      file.path(
        odir,
        "01_SOFT_sample_metadata.csv"
      ),
      row.names = FALSE
    )
  }

  # ----------------------------------------------------------
  # Parse series metadata
  # ----------------------------------------------------------

  series_df <- if (
    !is.na(series_file)
  ) {
    parse_series_matrix_metadata(
      series_file
    )
  } else {
    data.frame()
  }

  series_df <- expand_characteristics(
    series_df
  )

  if (nrow(series_df) > 0L) {

    write.csv(
      series_df,
      file.path(
        odir,
        "02_series_matrix_sample_metadata.csv"
      ),
      row.names = FALSE
    )
  }

  # ----------------------------------------------------------
  # Conservative metadata merge
  # ----------------------------------------------------------

  merged_meta <- merge_metadata_sources(
    soft_df,
    series_df
  )

  if (nrow(merged_meta) > 0L) {

    merged_meta$dataset <- dataset

    merged_meta <- merged_meta[
      ,
      c(
        "dataset",
        "GSM",
        setdiff(
          colnames(merged_meta),
          c(
            "dataset",
            "GSM"
          )
        )
      ),
      drop = FALSE
    ]

    write.csv(
      merged_meta,
      file.path(
        odir,
        "03_COMBINED_sample_metadata_FOR_REVIEW.csv"
      ),
      row.names = FALSE
    )

    metadata_master[[dataset]] <- merged_meta
  }

  # ----------------------------------------------------------
  # Series structure
  # ----------------------------------------------------------

  series_structure <- if (
    !is.na(series_file)
  ) {
    audit_series_matrix_structure(
      series_file
    )
  } else {
    data.frame(
      file = NA_character_,
      table_begin_found = FALSE,
      table_end_found = FALSE,
      n_data_rows = NA_integer_,
      n_columns_header = NA_integer_,
      n_sample_columns = NA_integer_,
      first_column_name = NA_character_,
      sample_header_preview = NA_character_,
      stringsAsFactors = FALSE
    )
  }

  write.csv(
    series_structure,
    file.path(
      odir,
      "04_series_matrix_structure_audit.csv"
    ),
    row.names = FALSE
  )

  matrix_headers <- if (
    !is.na(series_file)
  ) {
    extract_series_matrix_sample_headers(
      series_file
    )
  } else {
    character()
  }

  gsm_consistency <- audit_gsm_consistency(
    soft_df,
    series_df,
    matrix_headers
  )

  write.csv(
    gsm_consistency,
    file.path(
      odir,
      "05_GSM_consistency_audit.csv"
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # Archive audits
  # ----------------------------------------------------------

  arch_sum_this <- list()

  if (length(archive_candidates) > 0L) {

    for (ap in archive_candidates) {

      aa <- audit_tar(
        dataset,
        ap,
        odir
      )

      arch_sum_this[[
        basename(ap)
      ]] <- aa
    }
  }

  if (length(arch_sum_this) > 0L) {

    archive_df <- do.call(
      rbind,
      arch_sum_this
    )

    write.csv(
      archive_df,
      file.path(
        odir,
        "07_archive_modality_summary.csv"
      ),
      row.names = FALSE
    )

    archive_summaries[[dataset]] <- archive_df

    inferred_modality <- paste(
      unique(
        archive_df$inferred_modality
      ),
      collapse = " | "
    )

  } else {

    inferred_modality <- if (
      length(compressed_other) > 0L
    ) {
      "processed_compressed_file_present_but_not_tar"
    } else {
      "no_archive_detected"
    }
  }

  # ----------------------------------------------------------
  # Special compressed-file inventory
  # ----------------------------------------------------------

  if (length(compressed_other) > 0L) {

    compressed_df <- data.frame(
      dataset = dataset,
      file = basename(compressed_other),
      path = compressed_other,
      size_mb = round(
        file.info(compressed_other)$size / 1024^2,
        3
      ),
      stringsAsFactors = FALSE
    )

    write.csv(
      compressed_df,
      file.path(
        odir,
        "08_other_compressed_processed_files.csv"
      ),
      row.names = FALSE
    )
  }

  # ----------------------------------------------------------
  # Phase-0 status
  # ----------------------------------------------------------

  n_soft <- nrow(
    soft_df
  )

  n_series <- nrow(
    series_df
  )

  n_matrix <- if (
    nrow(series_structure) > 0L
  ) {
    series_structure$n_sample_columns[1]
  } else {
    NA_integer_
  }

  has_geo <- any(
    c(
      n_soft,
      n_series
    ) > 0L
  )

  sample_count_consistent <- TRUE

  available_counts <- c(
    if (n_soft > 0L) n_soft else NA,
    if (n_series > 0L) n_series else NA,
    if (is.finite(n_matrix) && n_matrix > 0L) n_matrix else NA
  )

  available_counts <- available_counts[
    is.finite(
      available_counts
    )
  ]

  if (length(available_counts) >= 2L) {

    sample_count_consistent <- length(
      unique(
        available_counts
      )
    ) == 1L
  }

  phase0_status <- if (
    dataset == "GSE213157" &&
    all(result5_frozen_audit$exists)
  ) {
    "PASS_REUSE_RESULT5_FROZEN_OUTPUTS"
  } else if (
    !has_geo
  ) {
    "REVIEW_REQUIRED_NO_SAMPLE_METADATA_PARSED"
  } else if (
    !sample_count_consistent
  ) {
    "REVIEW_REQUIRED_SAMPLE_COUNT_MISMATCH"
  } else {
    "PASS_METADATA_STRUCTURE_AUDIT"
  }

  dataset_summaries[[dataset]] <- data.frame(
    dataset = dataset,
    data_dir_exists = TRUE,
    n_files = length(ff),
    soft_file = ifelse(
      is.na(soft_file),
      NA_character_,
      basename(soft_file)
    ),
    series_matrix_file = ifelse(
      is.na(series_file),
      NA_character_,
      basename(series_file)
    ),
    n_SOFT_samples = n_soft,
    n_series_metadata_samples = n_series,
    n_series_table_sample_columns = n_matrix,
    archive_modality = inferred_modality,
    phase0_status = phase0_status,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 12. Master outputs
# ============================================================

dataset_summary <- do.call(
  rbind,
  dataset_summaries
)

write.csv(
  dataset_summary,
  file.path(
    OUTDIR,
    "02_MASTER_dataset_structure_summary.csv"
  ),
  row.names = FALSE
)

if (length(metadata_master) > 0L) {

  all_cols <- unique(
    unlist(
      lapply(
        metadata_master,
        colnames
      )
    )
  )

  aligned <- lapply(
    metadata_master,
    function(df) {

      miss <- setdiff(
        all_cols,
        colnames(df)
      )

      for (m in miss) {
        df[[m]] <- NA_character_
      }

      df[
        ,
        all_cols,
        drop = FALSE
      ]
    }
  )

  master_metadata <- do.call(
    rbind,
    aligned
  )

  rownames(master_metadata) <- NULL

  write.csv(
    master_metadata,
    file.path(
      OUTDIR,
      "03_MASTER_combined_sample_metadata_FOR_REVIEW.csv"
    ),
    row.names = FALSE
  )
}

if (length(archive_summaries) > 0L) {

  master_archive <- do.call(
    rbind,
    archive_summaries
  )

  rownames(master_archive) <- NULL

  write.csv(
    master_archive,
    file.path(
      OUTDIR,
      "04_MASTER_archive_modality_summary.csv"
    ),
    row.names = FALSE
  )
}

# ============================================================
# 13. Frozen Result5 primary-interaction check
# ============================================================

result5_primary_file <- file.path(
  RESULT5_DIR,
  "18_PRIMARY_frozen_module_ADxChallenge_interaction.csv"
)

if (file.exists(
  result5_primary_file
)) {

  r5_primary <- read.csv(
    result5_primary_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  write.csv(
    r5_primary,
    file.path(
      OUTDIR,
      "GSE213157",
      "09_REUSED_Result5_PRIMARY_frozen_module_ADxChallenge_interaction.csv"
    ),
    row.names = FALSE
  )

  fdr_candidates <- grep(
    "FDR",
    colnames(r5_primary),
    value = TRUE
  )

  n_sig <- NA_integer_
  min_fdr <- NA_real_

  if (length(fdr_candidates) > 0L) {

    q <- suppressWarnings(
      as.numeric(
        r5_primary[[
          fdr_candidates[1]
        ]]
      )
    )

    n_sig <- sum(
      q < 0.05,
      na.rm = TRUE
    )

    min_fdr <- suppressWarnings(
      min(
        q,
        na.rm = TRUE
      )
    )

    if (!is.finite(min_fdr)) {
      min_fdr <- NA_real_
    }
  }

  r5_freeze_summary <- data.frame(
    dataset = "GSE213157",
    reused_from = "Result5",
    n_frozen_modules = nrow(r5_primary),
    n_FDR_lt_0_05 = n_sig,
    min_FDR = min_fdr,
    interpretation = "Boundary/null comparator unless upstream formal contrast supports otherwise.",
    stringsAsFactors = FALSE
  )

  write.csv(
    r5_freeze_summary,
    file.path(
      OUTDIR,
      "GSE213157",
      "10_Result5_reuse_freeze_summary.csv"
    ),
    row.names = FALSE
  )
}

# ============================================================
# 14. Phase-0 decision table
# ============================================================

decision <- dataset_summary[
  ,
  c(
    "dataset",
    "n_SOFT_samples",
    "n_series_metadata_samples",
    "n_series_table_sample_columns",
    "archive_modality",
    "phase0_status"
  ),
  drop = FALSE
]

decision$recommended_next_action <- NA_character_

for (i in seq_len(
  nrow(decision)
)) {

  d <- decision$dataset[i]
  st <- decision$phase0_status[i]

  decision$recommended_next_action[i] <- if (
    d == "GSE213157" &&
    grepl(
      "^PASS_REUSE_RESULT5",
      st
    )
  ) {
    "Do not reprocess raw data; reuse validated Result5 metadata/module scores/formal contrasts."
  } else if (
    grepl(
      "^PASS",
      st
    )
  ) {
    "Manually review biological group fields, then freeze GSM-to-group mapping before expression analysis."
  } else {
    "Resolve metadata/sample-count/archive structure before any expression analysis."
  }
}

write.csv(
  decision,
  file.path(
    OUTDIR,
    "05_MASTER_Phase0_decision_table.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 15. Human-readable freeze notes
# ============================================================

notes <- c(
  "SCI3 Result7 Phase-0 Data Audit v1.0",
  "====================================",
  "",
  "PURPOSE",
  "Lock the data structure and sample mapping for GSE95426, GSE174412, GSE213157 and GSE298597 before any new statistical analysis.",
  "",
  "NON-NEGOTIABLE RULES",
  "1. Never infer biological groups from file/sample order.",
  "2. Never force positional sample alignment.",
  "3. A matching number of columns and GSMs is not sufficient evidence of mapping.",
  "4. Biological group labels must come from GEO sample metadata and be frozen explicitly.",
  "5. GSE213157 is already validated in Result5 and should be reused when frozen Result5 outputs are present.",
  "6. Result5 frozen-module ADxKBxN interaction remains a null/boundary comparator (0/7 significant modules at FDR<0.05 in the frozen Result5 analysis).",
  "",
  "THIS SCRIPT DOES",
  "- local file inventory",
  "- SOFT sample-metadata parsing",
  "- series-matrix sample-metadata parsing",
  "- characteristics expansion",
  "- series-matrix table/header audit",
  "- GSM consistency audit",
  "- TAR member listing and modality inference",
  "- conservative metadata merge",
  "- Result5 frozen-output reuse audit for GSE213157",
  "",
  "THIS SCRIPT DOES NOT",
  "- normalize expression",
  "- infer cell types",
  "- calculate frozen-module scores",
  "- perform differential expression",
  "- perform cross-dataset effect integration",
  "",
  "NEXT STEP",
  "Review 05_MASTER_Phase0_decision_table.csv and each dataset's 03_COMBINED_sample_metadata_FOR_REVIEW.csv. Only after GSM-to-biological-group mapping is explicitly resolved should Result7 expression/statistical analysis proceed."
)

writeLines(
  notes,
  file.path(
    OUTDIR,
    "RESULT7_PHASE0_FREEZE_NOTES_v1.0.txt"
  ),
  useBytes = TRUE
)

# ============================================================
# 16. Console summary
# ============================================================

cat(
  "\n\n============================================================\n"
)
cat(
  "SCI3 Result7 Phase-0 Data Audit v1.0 COMPLETE\n"
)
cat(
  "============================================================\n"
)

print(
  dataset_summary,
  row.names = FALSE
)

cat(
  "\nMain output directory:\n  ",
  OUTDIR,
  "\n",
  sep = ""
)

cat(
  "\nReview these first:\n"
)
cat(
  "  01_MASTER_file_inventory.csv\n"
)
cat(
  "  02_MASTER_dataset_structure_summary.csv\n"
)
cat(
  "  03_MASTER_combined_sample_metadata_FOR_REVIEW.csv\n"
)
cat(
  "  05_MASTER_Phase0_decision_table.csv\n"
)
cat(
  "  RESULT7_PHASE0_FREEZE_NOTES_v1.0.txt\n"
)

cat(
  "============================================================\n"
)

