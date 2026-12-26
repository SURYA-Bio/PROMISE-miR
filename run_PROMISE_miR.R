# =============================================================================
# PROMISE-miR v2.0.1 — ranking miRNAs predicted to oppose a transcriptional state
# =============================================================================
# You give it RNA-seq counts from two groups: a reference state (group A) and
# the state you want to reverse (group B) - drug-resistant vs parental, tumor
# vs normal, recurrent vs primary, non-responder vs responder. The pipeline
# finds the gene programs enriched in group B, then ranks human miRNAs by how
# strongly their validated and predicted targets sit inside those programs.
# The top of the ranking is a shortlist of miRNA mimics worth testing.
#
# The score is an ordinal, hypothesis-generating index. It does not by itself
# show target engagement, transcriptional reversal or therapeutic effect.
#
# PROJECT FOLDER
#     My_PROMISE_Project/
#       data/        count_matrix.csv, sample_metadata.csv          REQUIRED
#                    mirna_count_matrix.csv, mirna_sample_metadata.csv  optional
#       databases/   miRTarBase (required), miRDB (recommended), mature.fa,
#                    gold-standard list and DepMap files (optional)
#       results/     created for you; open results/README_results_guide.md
#
# Downloads: miRTarBase https://mirtarbase.cuhk.edu.cn/ (human MTI file);
# miRDB https://mirdb.org/download.html (use as downloaded); miRBase mature.fa
# https://www.mirbase.org/download/; DepMap https://depmap.org/portal/data_page/
# (CRISPRGeneEffect.csv, Model.csv, CRISPRInferredCommonEssentials.csv, one
# release). MSigDB collections are fetched by msigdbr. The merged target table
# is built in databases/ on the first run and reused afterwards.
#
# INPUT FORMATS
#   count_matrix.csv      first column gene identifier, then one column per
#                         sample (raw counts or normalized expression)
#   sample_metadata.csv   columns sample, group; optional include,
#                         count_matrix_column_name, cell_line, patient_id, batch
#   miRNA files           same layout; first matrix column = mature miRNA name
#   gold-standard CSV     mirna, direction (restore / inhibit /
#                         context_dependent), cancer_type, drug_context; one
#                         row per study. Only "restore" entries are positives;
#                         miRNAs with conflicting directions are excluded.
#
# RUN
#   Individual 600 dpi plots include the S9 method comparisons for this study.
#   Highlight chosen candidates with --focus-mirnas (semicolon-separated).
#   Reuse a completed study with tools/run_diagnostics.R (see DIAGNOSTICS.md).
#   Rscript run_PROMISE_miR.R --project-dir /path/to/folder \
#     --group-a parental --group-b resistant
#   Rscript run_PROMISE_miR.R --help        lists every option
#   Rscript run_PROMISE_miR.R --args-file config/PDAC.args
#                                           reads the options from a file, one
#                                           per line (the settings of a saved run)
#
# CODE LAYOUT (all pipeline modules are in R/)
#   00-07  Paths, settings, setup, input readers, scoring and ranking helpers
#   10     miRNA-target database
#   20-28  Signature, quality control, enrichment, stability and figures
#   30-37  Ranking, validation, annotation, figures and final outputs
#   40     Shared diagnostics runner loaded by 37 after ranking
#   41-43  Specificity inputs, figures and outputs
#   50-54  Robustness inputs, refits, analysis, figures and outputs
#   60-63  Method comparisons and weighting sensitivity (S9)
# =============================================================================


# =============================================================================
#  START HERE  —  the only part most people need to edit
# =============================================================================
# Anything given on the command line overrides these values.

# 1. Project folder (use forward slashes, also on Windows).
PROJECT_DIR_USER <- "/path/to/My_PROMISE_Project"

# 1b. Data file names, if yours differ (files live in data/).
COUNT_FILE_USER          <- "count_matrix.csv"           # required
METADATA_FILE_USER       <- "sample_metadata.csv"        # required
MIRNA_COUNT_FILE_USER    <- "mirna_count_matrix.csv"     # optional
MIRNA_METADATA_FILE_USER <- "mirna_sample_metadata.csv"  # optional

# 1c. Database file names (files live in databases/). A name pointing at a
#     file you do not have is reported at startup and that module is skipped.
MIRTARBASE_FILE_USER    <- "mirna/hsa_MTI.csv"                    # required
MIRDB_FILE_USER         <- "miRDB_v6.0_prediction_result.txt.gz"  # recommended
MIRBASE_FASTA_USER      <- "mature.fa"                            # optional
GOLD_STANDARD_FILE_USER <- "gold_standard_resistance_miRNAs.csv"  # optional, you curate this
DEPMAP_GENE_EFFECT_FILE_USER <- "CRISPRGeneEffect.csv"                # optional
DEPMAP_MODEL_FILE_USER       <- "Model.csv"                           # optional
DEPMAP_ESSENTIALS_FILE_USER  <- "CRISPRInferredCommonEssentials.csv"  # optional
TARGET_CACHE_NAME_USER  <- "multisource_mirna_targets_tiered.csv"   # built by the script

# 2. A label for this dataset (appears in the log and saved objects).
DATASET_ID_USER <- "MyStudy"  # any short label, e.g. "CRC" or "PDAC"

# 3. The two groups, spelled exactly as in the metadata group column.
#    GROUP_A = reference; GROUP_B = the state a mimic should push cells out of.
#    Positive fold change always means higher in GROUP_B.
GROUP_A_USER <- "parental"
GROUP_B_USER <- "resistant"

# 3b. What the ranking is for. "reverse_B" (the only option so far): rank miRNA
#     mimics that would repress the gene programs enriched in GROUP_B.
OBJECTIVE_USER <- "reverse_B"

# 4. "counts" (raw integers, DESeq2) or "normalized" (processed values, limma).
DATA_TYPE_USER <- "counts"

# 5. Gene identifiers in the first column: "SYMBOL", "ENSEMBL" or "ENTREZ".
GENE_ID_TYPE_USER <- "SYMBOL"

# 6. Matched miRNA sequencing: "auto" (use if present), "on" (require), "off".
USE_MIRNA_DATA_USER <- "auto"

# 7. Benchmark against your curated gold-standard miRNAs. The two patterns
#    describe YOUR comparison ("|" = or); NA leaves that criterion out, and
#    leaving both NA makes the context-matched benchmark report NA.
RUN_BENCHMARK_USER <- FALSE
BENCHMARK_DISEASE_TERMS_USER <- NA   # e.g. "colorectal|crc", "pancreatic|pdac"
BENCHMARK_DRUG_TERMS_USER    <- NA   # e.g. "oxaliplatin", "gemcitabine"

# 8. How many top candidates get their own figures and detail tables (the full
#    ranking is always saved).
TOP_N_CANDIDATES_USER <- 25

# =============================================================================
#  That is everything. The first run builds the target database and takes
#  longer; the run plan printed at the start shows what will run.
# =============================================================================

.promise_code_dir <- local({
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else
    tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  dir <- if (is.null(script)) getwd() else dirname(normalizePath(script))
  file.path(dir, "R")
})
if (!dir.exists(.promise_code_dir)) {
  stop("Cannot find the R/ folder next to run_PROMISE_miR.R (looked in ",
       .promise_code_dir, ").", call. = FALSE)
}

# print.eval = TRUE prints top-level values exactly as Rscript does for a
# single script, so the console and the log read the same as before.
for (.promise_module in c(
  "00_paths_and_outputs.R", "01_settings.R", "02_setup.R", "03_helpers.R", "04_benchmark_inputs.R",
  "05_target_evidence.R", "06_scoring_core.R", "07_ranking_helpers.R", "10_target_database.R",
  "20_signature_setup.R", "21_relevance_classifier.R", "22_expression_de.R",
  "23_pathways.R", "24_tf_activity.R", "25_pathway_activity_ml.R",
  "26_loo_stability.R", "27_signature_summary.R", "28_signature_figures.R",
  "30_ranking_setup.R", "31_ranking_inputs.R", "32_targets_and_tiers.R",
  "33_scoring.R", "34_ranking_validation.R", "35_annotation_benchmark.R",
  "36_ranking_figures.R", "37_final_outputs.R"
)) {
  # A module can mark later modules as having nothing to do (for example when
  # no miRNA could be scored); they are skipped, not failed.
  if (.promise_module %in% get0("PROMISE_SKIP_MODULES", envir = globalenv(),
                                ifnotfound = character(0))) {
    cat("Skipping ", .promise_module, " (nothing to evaluate; see the run log).\n", sep = "")
    next
  }
  source(file.path(.promise_code_dir, .promise_module), local = globalenv(),
         print.eval = TRUE, keep.source = FALSE)
  if (identical(.promise_module, "04_benchmark_inputs.R")) {
    benchmark_input <- NULL
    if (isTRUE(RUN_GOLD_STANDARD_BENCHMARK) && file.exists(GOLD_STANDARD_FILE)) {
      benchmark_input <- prepare_benchmark_input(
        GOLD_STANDARD_FILE, BENCHMARK_CONTEXT_REGEX, BENCHMARK_DRUG_REGEX
      )
    }
  }
}
