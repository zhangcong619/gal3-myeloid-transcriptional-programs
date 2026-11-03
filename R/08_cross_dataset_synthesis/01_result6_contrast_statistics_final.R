# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3_Result6_ContrastPipeline_v1.1.2_STATISTICS_ModuleSource_FIXED.R
#
# Purpose:
# Formal Result6 statistics using ORIGINAL module identities.
#
# Critical fix:
# Module names are extracted from the original module score matrix,
# NOT inferred from merged metadata numeric columns.
#
# Models:
# GSE307127:
#   module ~ AD + Lag3Status + AD:Lag3Status
#
# GSE316055:
#   module ~ Genotype + Stimulus + Genotype:Stimulus
#
# GSE213157:
#   module ~ AD + Challenge + AD:Challenge
#
############################################################

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
})


root <- gal3_path("E:/AD3/Result 6")

merged_dir <- file.path(
  root,
  "SCI3_Result6_ContrastPipeline_v1.0.1_SAMPLEALIGN_FIXED"
)

module_files <- list(

 GSE307127=file.path(
  root,
  "SCI3_Result6_GSE307127_FIXED_output",
  "GSE307127_module_scores_FIXED.csv"
 ),

 GSE316055=file.path(
  root,
  "SCI3_Result6_v2.1.1_ModuleScore_FIXED",
  "GSE316055_module_scores_v2.1.1.csv"
 ),

 GSE213157=file.path(
  root,
  "SCI3_Result6_v2.1.1_ModuleScore_FIXED",
  "GSE213157_module_scores_v2.1.1.csv"
 )

)


outdir <- file.path(
 root,
 "SCI3_Result6_Statistics_v1.1.2_ModuleSource_FIXED"
)

dir.create(
 outdir,
 recursive=TRUE,
 showWarnings=FALSE
)



read_module_names <- function(file){

 x <- read.csv(
  file,
  row.names=1,
  check.names=FALSE
 )

 rownames(x)

}



read_merged <- function(gse){

 read.csv(
  file.path(
   merged_dir,
   paste0(
    gse,
    "_merged_metadata_module.csv"
   )
  ),
  check.names=FALSE
 )

}



run_lm <- function(df,
                   module_names,
                   formula_string,
                   dataset){

 results <- list()


 for(m in module_names){

  if(!m %in% colnames(df))
    next


  y <- df[[m]]

  keep <- is.finite(y)


  if(sum(keep)<5)
    next


  dat <- df[keep,,drop=FALSE]


  fit <- tryCatch(

    lm(
     as.formula(
      paste(
       m,
       "~",
       formula_string
      )
     ),
     data=dat
    ),

    error=function(e) NULL
  )


  if(is.null(fit))
    next


  co <- summary(fit)$coefficients


  results[[m]] <- data.frame(

    dataset=dataset,

    module=m,

    term=rownames(co),

    estimate=co[,1],

    SE=co[,2],

    pvalue=co[,4],

    n=sum(keep),

    stringsAsFactors=FALSE

  )

 }


 if(length(results)==0)
   return(data.frame())


 out <- bind_rows(results)

 out$FDR <- p.adjust(
  out$pvalue,
  method="BH"
 )

 out

}



# -----------------------------
# GSE307127
# -----------------------------

message("Running GSE307127")

g307 <- read_merged("GSE307127")

mods307 <- read_module_names(
 module_files$GSE307127
)

res307 <- run_lm(
 g307,
 mods307,
 "AD + Lag3Status + AD:Lag3Status",
 "GSE307127"
)

write.csv(
 res307,
 file.path(
  outdir,
  "GSE307127_AD_Lag3_interaction_results.csv"
 ),
 row.names=FALSE
)



# -----------------------------
# GSE316055
# -----------------------------

message("Running GSE316055")

g316 <- read_merged("GSE316055")

mods316 <- read_module_names(
 module_files$GSE316055
)

if(!"Genotype" %in% colnames(g316) &&
   "Genotype4" %in% colnames(g316)){

 g316$Genotype <- g316$Genotype4

}


res316 <- run_lm(
 g316,
 mods316,
 "Genotype + Stimulus + Genotype:Stimulus",
 "GSE316055"
)

write.csv(
 res316,
 file.path(
  outdir,
  "GSE316055_Genotype_Stimulus_interaction_results.csv"
 ),
 row.names=FALSE
)



# -----------------------------
# GSE213157
# -----------------------------

message("Running GSE213157")

g213 <- read_merged("GSE213157")

mods213 <- read_module_names(
 module_files$GSE213157
)


if(!"Challenge" %in% colnames(g213) &&
   "Stimulus" %in% colnames(g213)){

 g213$Challenge <- g213$Stimulus

}


res213 <- run_lm(
 g213,
 mods213,
 "AD + Challenge + AD:Challenge",
 "GSE213157"
)

write.csv(
 res213,
 file.path(
  outdir,
  "GSE213157_AD_Challenge_interaction_results.csv"
 ),
 row.names=FALSE
)



all_results <- bind_rows(
 res307,
 res316,
 res213
)


write.csv(
 all_results,
 file.path(
  outdir,
  "SCI3_Result6_all_statistics_results.csv"
 ),
 row.names=FALSE
)



message("
================================================
SCI3_Result6_ContrastPipeline_v1.1.2_STATISTICS_ModuleSource_FIXED COMPLETE
================================================
")

