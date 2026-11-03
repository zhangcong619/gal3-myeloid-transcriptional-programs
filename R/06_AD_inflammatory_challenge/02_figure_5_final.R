# Public-release portability helper: set GAL3_DATA_ROOT to a local data directory.
# This wrapper changes path resolution only; analysis logic and thresholds are unchanged.
gal3_path <- function(p) {
  root <- Sys.getenv("GAL3_DATA_ROOT", unset = getwd())
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  sub("^E:/AD3", root, p)
}############################################################
# SCI3 Result5 Figure5 v6.0 Final
# Disease background calibrates rather than rewires
# microglial stimulus responses
############################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

RESULT_DIR <- gal3_path("E:/AD3/Result 5/SCI3_Result5_GSE213157_v1.0.1_output")
OUT_DIR <- gal3_path("E:/AD3/Result 5/SCI3_Result5_Figure5_v6.0_output")

dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

safe_read <- function(file){
  read.csv(file, stringsAsFactors=FALSE, check.names=FALSE)
}

baseline <- safe_read(file.path(
  RESULT_DIR,
  "20_BASELINE_TASTPM_vs_WT_frozen_modules.csv"
))

wt_response <- safe_read(file.path(
  RESULT_DIR,
  "19_CONTEXT_WT_KBxN_induction_frozen_modules.csv"
))

ad_response <- safe_read(file.path(
  RESULT_DIR,
  "21_TASTPM_KBxN_induction_frozen_modules.csv"
))

routing <- safe_read(file.path(
  RESULT_DIR,
  "24_PRIMARY_disease_background_routing_profile.csv"
))

module_col <- function(df){
  x <- intersect(
    c("module_label","module","Module","module_name"),
    colnames(df)
  )
  x[1]
}

value_col <- function(df){
  x <- intersect(
    c("effect","estimate","response","Value","logFC",
      "WT_KBxN_induction","TASTPM_KBxN_induction"),
    colnames(df)
  )
  x[1]
}

# -------------------------------
# A experimental framework
# -------------------------------

pA <- ggplot()+
  annotate(
    "text",
    x=.5,y=.5,
    label="GSE213157 microglia RNA-seq\n\nWT / TASTPM\n+\nKBxN challenge\n\n↓\n\nFrozen microglial programme projection",
    size=5.5,
    fontface="bold"
  )+
  theme_void()


# -------------------------------
# B baseline disease imprint
# -------------------------------

if("module_label" %in% colnames(baseline)){
  baseline$Module <- baseline$module_label
}else{
  baseline$Module <- baseline[[module_col(baseline)]]
}

baseline$Value <- as.numeric(
  baseline[[value_col(baseline)]]
)

pB <- ggplot(
  baseline,
  aes(
    x="TASTPM-WT",
    y=reorder(Module,Value),
    fill=Value
  )
)+
geom_tile()+
scale_fill_gradient2(
  low="#2166ac",
  mid="white",
  high="#b2182b"
)+
theme_classic(base_size=13)+
labs(
 x=NULL,
 y=NULL,
 fill="Baseline effect"
)


# -------------------------------
# C conserved response architecture
# -------------------------------

make_response <- function(df){

  m <- df[[module_col(df)]]

  v <- as.numeric(df[[value_col(df)]])

  data.frame(
    Module=m,
    Response=v
  )
}

wt <- make_response(wt_response)
ad <- make_response(ad_response)

scatter <- merge(
  wt,
  ad,
  by="Module",
  suffixes=c("_WT","_TASTPM")
)

rho <- suppressWarnings(
  cor(
    scatter$Response_WT,
    scatter$Response_TASTPM,
    method="spearman"
  )
)

pC <- ggplot(
  scatter,
  aes(
    Response_WT,
    Response_TASTPM,
    label=Module
  )
)+
geom_abline(
 slope=1,
 intercept=0,
 linetype="dashed"
)+
geom_point(size=4)+
geom_text_repel(size=3)+
annotate(
 "text",
 x=min(scatter$Response_WT),
 y=max(scatter$Response_TASTPM),
 label=paste0("Spearman ρ = ",
              round(rho,2)),
 hjust=0
)+
theme_classic(base_size=13)+
labs(
 x="WT KBxN response",
 y="TASTPM KBxN response"
)


# -------------------------------
# D selective calibration
# -------------------------------

routing$Module <- if(
 "module_label" %in% colnames(routing)
){
 routing$module_label
}else{
 routing$module
}

routing$Calibration <-
 as.numeric(routing$response_magnitude_TASTPM) -
 as.numeric(routing$response_magnitude_WT)


pD <- ggplot(
 routing,
 aes(
 reorder(Module,Calibration),
 Calibration,
 fill=Calibration>0
 )
)+
geom_col(show.legend=FALSE)+
scale_fill_manual(
 values=c("#2166ac","#b2182b")
)+
coord_flip()+
geom_hline(
 yintercept=0,
 linetype="dashed"
)+
theme_classic(base_size=13)+
labs(
 x=NULL,
 y="Disease-dependent response calibration"
)


# -------------------------------
# E model
# -------------------------------

pE <- ggplot()+
annotate(
"text",
x=.5,y=.5,
label=
"Disease-associated microglial state\n\n(TREM2–LGALS3–LAG3 context)\n\n↓\n\nPreserved stimulus sensing\n\n↓\n\nSelective programme calibration\n\n↓\n\nAltered inflammatory execution",
size=5,
fontface="bold"
)+
theme_void()


figure5 <- (pA|pB)/(pC|pD)/pE


ggsave(
 file.path(OUT_DIR,"Figure5_v6.0_Final.pdf"),
 figure5,
 width=12,
 height=12,
 device=cairo_pdf
)

ggsave(
 file.path(OUT_DIR,"Figure5_v6.0_Final.png"),
 figure5,
 width=12,
 height=12,
 dpi=300
)

ggsave(
 file.path(OUT_DIR,"Figure5_v6.0_Final.tiff"),
 figure5,
 width=12,
 height=12,
 dpi=600,
 compression="lzw"
)

write.csv(
 routing,
 file.path(OUT_DIR,"Figure5_source_data.csv"),
 row.names=FALSE
)

cat("SCI3 Result5 Figure5 v6.0 COMPLETE\n")

