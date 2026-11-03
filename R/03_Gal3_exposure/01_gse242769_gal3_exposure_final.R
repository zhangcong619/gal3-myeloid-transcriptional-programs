############################################################
# Result2_Gal3_GRN_projection_analysis_v1.3.7_RAW_GEO_FIX.R
#
# SCI3 - LGALS3 perturbation GRN projection
#
# Major correction:
# The uploaded GSE files are GEO SOFT / raw count resources,
# not a standard GSEMatrix expression object.
#
# This version:
# 1. Reads GEO series matrix only if it exists
# 2. Otherwise reads supplementary count tables
# 3. Detects gene ID column automatically
# 4. Produces gene x sample matrix for GRN scoring
############################################################

rm(list=ls())
# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}options(stringsAsFactors=FALSE)

library(pheatmap)

BASE <- gal3_path("E:/AD3/Result 2")
OUT <- file.path(BASE,"SCI3_LGALS3_GRN_projection_v1.3.7")

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

SPI1_module <- c("SPI1","FCER1G","LST1","TYROBP","CTSS","AIF1")
TFEB_MITF_module <- c("TFEB","MITF","GBA","CTSB","CTSD","CTSS","LAMP1","LAMP2","LAPTM5","NPC2","PSAP")
CEBPB_AP1_module <- c("CEBPB","JUN","FOS","ATF3","DDIT3")
Inflammasome_module <- c("NLRP3","PYCARD","CASP1","GSDMD","IL1B","IL18","NEK7")

LGALS3_GRN_module <- unique(c(
SPI1_module,
TFEB_MITF_module,
CEBPB_AP1_module,
Inflammasome_module,
"LGALS3"
))


read_count_file <- function(file){

cat("Reading:",file,"\n")

x <- read.table(
gzfile(file),
header=TRUE,
sep="\t",
check.names=FALSE,
comment.char="",
stringsAsFactors=FALSE
)

gene_col <- which(
tolower(colnames(x)) %in%
c("gene","gene_id","ensembl_gene_id")
)[1]

if(is.na(gene_col)){
gene_col <- 1
}

rownames(x) <- x[[gene_col]]

x <- x[,-gene_col,drop=FALSE]

x <- as.matrix(x)

mode(x) <- "numeric"

x
}


collapse_gene <- function(expr){

rownames(expr) <- toupper(
sub("\\..*$","",rownames(expr))
)

tmp <- data.frame(
Gene=rownames(expr),
expr,
check.names=FALSE
)

out <- aggregate(
tmp[,-1],
list(Gene=tmp$Gene),
FUN=median
)

rownames(out)<-out$Gene
out$Gene<-NULL

as.matrix(out)
}


module_score <- function(expr,genes){

hit <- intersect(genes,rownames(expr))

if(length(hit)==0)
return(rep(NA,ncol(expr)))

colMeans(expr[hit,,drop=FALSE])

}


project_GRN <- function(expr){

data.frame(
Sample=colnames(expr),
SPI1=module_score(expr,SPI1_module),
TFEB_MITF=module_score(expr,TFEB_MITF_module),
CEBPB_AP1=module_score(expr,CEBPB_AP1_module),
Inflammasome=module_score(expr,Inflammasome_module),
LGALS3_GRN=module_score(expr,LGALS3_GRN_module)
)

}


cat("
SCI3 v1.3.7 RAW GEO FIX
")

