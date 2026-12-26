# =============================================================================
# SECTION 2 - STATE-TRANSITION SIGNATURE (DE, PATHWAYS, TF ACTIVITY)
# Setup: derived settings, input check, packages and the parallel backend.
# Contract for everything downstream: a positive log2FC, Wald statistic or NES
# means higher in GROUP_B (for a gene set: enriched in GROUP_B).
# =============================================================================
log_event("Section 2: state-transition signature analysis started.")
log_event(paste0("Objective: ", OBJECTIVE, " (", GROUP_B, " vs ", GROUP_A, ")."))

FIG_WIDTH_WIDE      <- CLI$FIG_WIDTH_WIDE * CLI$PLOT_WIDTH_SCALE
FIG_WIDTH_XWIDE     <- CLI$FIG_WIDTH_XWIDE * CLI$PLOT_WIDTH_SCALE
FIG_HEIGHT_STANDARD <- CLI$FIG_HEIGHT_STANDARD * CLI$PLOT_HEIGHT_SCALE
FIG_HEIGHT_TALL     <- CLI$FIG_HEIGHT_TALL * CLI$PLOT_HEIGHT_SCALE

# The version stamp (written into manifests) and the output file stem are
# separate settings, so bumping the version does not rename output files.
OUTPUT_FILE_STEM <- if (is.null(CLI$OUTPUT_FILE_STEM) || !nzchar(CLI$OUTPUT_FILE_STEM)) {
  PIPELINE_VERSION
} else {
  CLI$OUTPUT_FILE_STEM
}
PIPELINE_VERSION_FILE <- gsub("[^A-Za-z0-9_]+", "_", OUTPUT_FILE_STEM)
if (!identical(OUTPUT_FILE_STEM, PIPELINE_VERSION)) {
  log_event(paste0("Output filename stem ('", OUTPUT_FILE_STEM,
                   "') differs from pipeline version ('", PIPELINE_VERSION,
                   "'); manifests carry the version, filenames carry the stem."),
            level = "INFO")
}

set.seed(CLI$GLOBAL_SEED)

# Input folders a user may drop optional files into (the pathway-module lookup
# is written to databases/pathways on the first run).
for (f in c("databases/pathways", "databases/regulators")) {
  dir.create(file.path(PROJECT_DIR, f), recursive = TRUE, showWarnings = FALSE)
}

cat("Project folder:\n ", PROJECT_DIR, "\n")
cat("Working directory:\n", getwd(), "\n\n")
cat("Input files:\n")
cat("  mRNA count matrix: ", COUNT_FILE, "\n", sep = "")
cat("  mRNA metadata:     ", METADATA_FILE, "\n", sep = "")
if (file.exists(MIRNA_COUNT_FILE) && file.exists(MIRNA_METADATA_FILE)) {
  cat("  miRNA count matrix:", MIRNA_COUNT_FILE, "\n")
  cat("  miRNA metadata:    ", MIRNA_METADATA_FILE, "\n\n")
} else {
  cat("  miRNA files not found; the ranking will run on program opposition alone.\n\n")
}

# ---- packages ------------------------------------------------------------------

options(repos = c(CRAN = "https://cloud.r-project.org"))

if (isTRUE(INSTALL_MISSING_PACKAGES) && !requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran_pkgs <- c("tidyverse", "readr", "data.table", "janitor", "pheatmap", "msigdbr",
               "glmnet", "pROC", "ggrepel", "patchwork", "Matrix", "future",
               "future.apply", "parallelly", "ggalluvial", "digest")
bioc_pkgs <- c("DESeq2", "apeglm", "fgsea", "GSVA", "limma", "SummarizedExperiment",
               "AnnotationDbi")
# decoupleR::run_viper() needs the separate viper package as well.
if (isTRUE(RUN_DOROTHEA_TF_ACTIVITY)) bioc_pkgs <- unique(c(bioc_pkgs, "dorothea", "decoupleR", "viper"))
if (ORGANISM %in% c("Homo sapiens", "human", "Human")) bioc_pkgs <- unique(c(bioc_pkgs, "org.Hs.eg.db"))
if (ORGANISM %in% c("Mus musculus", "mouse", "Mouse")) bioc_pkgs <- unique(c(bioc_pkgs, "org.Mm.eg.db"))

install_if_missing <- function(pkgs, bioc = FALSE) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) return(invisible(NULL))
  if (!isTRUE(INSTALL_MISSING_PACKAGES)) {
    stop(
      "These packages are required but not installed:\n  ",
      paste(missing, collapse = ", "),
      "\nInstall them yourself, or rerun with --install-missing-packages true."
    )
  }
  for (pkg in missing) {
    cat("Installing:", pkg, "\n")
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }
  invisible(NULL)
}

install_if_missing(cran_pkgs, bioc = FALSE)
install_if_missing(bioc_pkgs, bioc = TRUE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(data.table)
  library(janitor)
  library(pheatmap)
  library(msigdbr)
  library(glmnet)
  library(pROC)
  library(ggrepel)
  library(patchwork)
  library(Matrix)
  library(future)
  library(future.apply)
  library(parallelly)

  library(DESeq2)
  library(apeglm)
  library(fgsea)
  library(GSVA)
  library(limma)
  library(SummarizedExperiment)
  library(AnnotationDbi)
})

cat("Packages loaded successfully.\n\n")

parallel_status <- configure_parallel_backend()
