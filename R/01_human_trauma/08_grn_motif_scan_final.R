############################################################
# Result1_GRN_motif_scan_JASPAR_v2.5.3.3_COORD_ONLINE_FIX.R
#
# Fix for:
# Error: no such table: MATRIX
#
# Strategy:
# - Keep UCSC online sequence retrieval
# - Avoid broken JASPAR2024 SQLite object access
# - Use JASPAR2024 package through TFBSTools::getMatrixSet
#   with explicit error handling
#
############################################################

rm(list=ls())
# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}
options(stringsAsFactors=FALSE)

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(TFBSTools)
  library(Biostrings)
})

PEAK_FILE <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.5.2_GRN_peak_coordinate_restore/GRN_peak_coordinates_hg38.csv")

OUT <- gal3_path("E:/AD3/Result 1/GSE295174/Result1_LGALS3_output/v2.5.3.3_GRN_motif_scan_COORD_ONLINE_FIX")

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

cat("==============================\n")
cat("Loading GRN coordinates\n")
cat("==============================\n")

peaks <- read.csv(PEAK_FILE, check.names=FALSE)

cat("==============================\n")
cat("Retrieving hg38 sequences online\n")
cat("==============================\n")

get_ucsc_seq <- function(chr,start,end){

  url <- paste0(
    "https://api.genome.ucsc.edu/getData/sequence?",
    "genome=hg38;chrom=",chr,
    ";start=",start-1,
    ";end=",end
  )

  res <- GET(url)

  if(status_code(res)!=200) return(NA)

  jsonlite::fromJSON(
    content(res,"text",encoding="UTF-8")
  )$dna
}

seqs <- DNAStringSet(
  vapply(seq_len(nrow(peaks)), function(i){

    cat("Peak", peaks$PeakIndex[i], "retrieved\n")

    toupper(
      get_ucsc_seq(
        peaks$chr[i],
        peaks$start[i],
        peaks$end[i]
      )
    )

  }, character(1))
)

cat("==============================\n")
cat("Loading JASPAR motifs\n")
cat("==============================\n")

opts <- list(
  collection="CORE",
  tax_group="vertebrates",
  all_versions=FALSE
)

# Try package object through TFBSTools
pfm_all <- tryCatch({

  TFBSTools::getMatrixSet(
    "JASPAR2024",
    opts
  )

}, error=function(e){

  cat("JASPAR2024 retrieval failed:\n")
  cat(e$message,"\n")

  stop(
    "JASPAR database object unavailable. ",
    "Please reinstall/update JASPAR2024 package."
  )
})


target <- c(
  "TFEB",
  "MITF",
  "CEBPB",
  "SPI1",
  "JUN",
  "FOS"
)

motifs <- pfm_all[
  sapply(
    pfm_all,
    function(x){
      grepl(
        paste(target,collapse="|"),
        name(x),
        ignore.case=TRUE
      )
    }
  )
]

if(length(motifs)==0){
  stop("No target motifs detected")
}

cat("==============================\n")
cat("Running motif scan\n")
cat("==============================\n")

result <- data.frame()

for(m in motifs){

  pwm <- toPWM(m)

  hit <- vapply(
    seqs,
    function(s){
      length(
        matchPWM(
          pwm,
          s,
          min.score="80%"
        )
      ) > 0
    },
    logical(1)
  )

  result <- rbind(
    result,
    data.frame(
      TF=name(m),
      Peak_number=length(seqs),
      Motif_positive_peaks=sum(hit),
      Fraction=sum(hit)/length(seqs)
    )
  )
}

write.csv(
  result,
  file.path(
    OUT,
    "GRN_JASPAR_motif_scan_summary.csv"
  ),
  row.names=FALSE
)

cat("==============================\n")
cat("RESULT1 v2.5.3.3 COMPLETE\n")
cat("==============================\n")

print(result)

