# Run with Rscript tests/benchmark_regressions.R.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg[1]))))
source(file.path(root, "R", "03_helpers.R"))
module <- file.path(root, "R", "04_benchmark_inputs.R")
source(module)

fixture <- tempfile(fileext = ".csv")
writeLines(c(
  "mirna,direction,cancer_type,drug_context,evidence_note",
  "hsa-miR-27b-3p,restore,colorectal,oxaliplatin,\"quoted, field\"",
  "hsa-miR-27b-3p,inhibit,gastric,oxaliplatin,another model",
  "hsa-miR-409-3p,restore,colorectal,oxaliplatin,example",
  "hsa-miR-409-3p,inhibit,colorectal,oxaliplatin,conflicting result",
  "hsa-miR-125b-2-3p,restore,colorectal,oxaliplatin,example",
  "hsa-miR-125b-2-3p,inhibit,colorectal,irinotecan,another drug"
), fixture)
malformed <- tempfile(fileext = ".csv")
writeLines(c(readLines(fixture), "hsa-miR-1-3p,restore,colorectal,oxaliplatin,extra,field"), malformed)

local({
  bad <- tryCatch(prepare_benchmark_input(malformed, "colorectal", "oxaliplatin"),
                  error = conditionMessage)
  stopifnot(is.character(bad), grepl("line 8", bad, fixed = TRUE))
  prepared <- prepare_benchmark_input(fixture, "colorectal", "oxaliplatin")
  stopifnot(nrow(prepared$evidence) == 6L)
  stopifnot(setequal(prepared$sets$restore_context_drug, c("mir-27b-3p", "mir-125b-2-3p")))
  stopifnot(identical(prepared$sets$restore_context, "mir-27b-3p"))
  stopifnot(length(prepared$sets$restore_any_context) == 0L)
  stopifnot(identical(prepared$conflicts$restore_context_drug, "mir-409-3p"))

  scores <- c(1, 1, 0.5, NA)
  y <- c(TRUE, FALSE, FALSE, TRUE)
  stopifnot(identical(benchmark_recall_at_k(scores, y, k = 1L, n_curated = 3L), 0.5 / 3))
  stopifnot(identical(benchmark_recall_at_k(scores, y, k = 20L, n_curated = 3L), 1 / 3))
  stopifnot(is.na(benchmark_recall_at_k(scores, y, k = 20L, n_curated = 0L)))
  stopifnot(is.na(benchmark_recall_at_k(c(NA_real_, NA_real_), c(TRUE, FALSE),
                                      k = 1L, n_curated = 1L)))

  # A single positive at row 2 catches R's sample(x, ...) length-one shortcut.
  set.seed(10)
  for (i in seq_len(20)) {
    idx <- benchmark_stratified_indices(c(FALSE, TRUE, FALSE))
    stopifnot(sum(idx == 2L) == 1L)
  }
  s1 <- c(0.7, 0.1, 0.2, 0.3, NA, NaN)
  s2 <- c(0.2, 0.6, 0.1, 0.3, 0.8, 0.8)
  label <- c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE)
  set.seed(24)
  paired <- benchmark_paired_bootstrap(
    s1, s2, label, average_precision_tied, n_boot = 20L,
    ci_level = 0.95, min_total = 4L, min_positives = 2L
  )
  observed <- average_precision_tied(s1[1:4], label[1:4]) -
    average_precision_tied(s2[1:4], label[1:4])
  stopifnot(identical(unname(paired[1]), observed), length(paired) == 3L)
})

local({
  suppressPackageStartupMessages(library(dplyr))
  RUN_SEED_FAMILY_COLLAPSE <- RUN_CANDIDATE_EVIDENCE_TIER <- FALSE
  RUN_DEPMAP_ANNOTATION <- RUN_BASELINE_RANKINGS <- FALSE
  RUN_GOLD_STANDARD_BENCHMARK <- TRUE
  BENCHMARK_REPORT_ALL_CURATED <- FALSE
  BENCHMARK_PRECISION_K <- c(1L, 3L)
  SEED_BENCHMARK_BOOTSTRAP <- 24L
  GOLD_STANDARD_FILE <- fixture
  benchmark_input <- prepare_benchmark_input(fixture, "colorectal", "oxaliplatin")
  baseline_compare <- tibble::tibble(
    mirna_key = c("mir-27b-3p", "mir-1-3p", "mir-409-3p"),
    mirna = paste0("hsa-", mirna_key),
    promise_score = c(1, 0.6, 0.3),
    baseline_hyper_score = c(0.2, 0.7, 0.4),
    baseline_logfc_score = c(0.8, NA, 0.1),
    promise_rank = c(1L, 2L, 3L), hyper_rank = c(3L, 1L, 2L),
    logfc_rank = c(1L, NA, 2L),
    in_primary_ranking = c(TRUE, FALSE, TRUE),
    is_program_specific = c(TRUE, FALSE, TRUE)
  )
  saved <- new.env(parent = emptyenv())
  save_table <- function(data, key) assign(key, data, envir = saved)
  save_pub_plot <- function(...) stop("Unexpected plot in descriptive benchmark mode.")
  log_event <- function(...) invisible(NULL)
  CLI <- list(BENCHMARK_DESCRIPTIVE_ONLY = TRUE)
  suppressMessages(invisible(capture.output(
    source(file.path(root, "R", "35_annotation_benchmark.R"), local = environment())
  )))
  stopifnot(identical(sort(ls(saved)), c("benchmark", "rank_recovery")))
  context_row <- saved$benchmark[
    saved$benchmark$gold_set == "restore_context_drug" & saved$benchmark$method == "PROMISE-miR", ]
  stopifnot(context_row$n_curated_positives == 2L,
            context_row$n_positives == 1L,
            context_row$n_scored_candidates == 3L,
            context_row$curated_recall_at_1 == 0.5,
            all(is.na(saved$benchmark$auroc)),
            all(is.na(saved$benchmark$average_precision)))
  missing_row <- saved$rank_recovery[saved$rank_recovery$mirna_key == "mir-125b-2-3p", ]
  stopifnot(identical(missing_row$scoring_status, "not_in_scorable_ranking"),
            is.na(missing_row$promise_rank), missing_row$in_restore_context_drug_set)
})

local({
  suppressPackageStartupMessages(library(dplyr))
  RUN_SEED_FAMILY_COLLAPSE <- RUN_CANDIDATE_EVIDENCE_TIER <- FALSE
  RUN_BASELINE_RANKINGS <- RUN_GOLD_STANDARD_BENCHMARK <- FALSE
  RUN_DEPMAP_ANNOTATION <- TRUE
  DEPMAP_GENE_EFFECT_FILE <- tempfile(fileext = ".csv")
  DEPMAP_MODEL_FILE <- tempfile(fileext = ".csv")
  DEPMAP_COMMON_ESSENTIAL_FILE <- tempfile(fileext = ".csv")
  DEPMAP_LINEAGE <- DEPMAP_MODEL_QUERY <- NA_character_
  DEPMAP_PRIMARY_DISEASE <- "^Colorectal$"
  DEPMAP_DEPENDENCY_CUTOFF <- -0.5
  DEPMAP_ESSENTIAL_CUTOFF <- -1
  DEPMAP_MODERATE_BURDEN_CUTOFF <- 0.07
  DEPMAP_HIGH_BURDEN_CUTOFF <- 0.15
  TOP_N_CANDIDATES <- 0L
  utils::write.csv(
    data.frame(ModelID = paste0("ACH-", 1:6), "TP53 (7157)" = c(rep(-1.2, 5), 0.5),
               check.names = FALSE),
    DEPMAP_GENE_EFFECT_FILE, row.names = FALSE
  )
  utils::write.csv(
    data.frame(ModelID = paste0("ACH-", 1:6),
               OncotreePrimaryDisease = c(rep("Colorectal", 5), "Pancreatic")),
    DEPMAP_MODEL_FILE, row.names = FALSE
  )
  ranked_miRNAs <- tibble::tibble(rank = 1L, mirna = "hsa-miR-27b-3p", mirna_key = "mir-27b-3p")
  active_target_hits_all <- tibble::tibble(mirna_key = "mir-27b-3p", target = "TP53")
  mt_universe <- dplyr::mutate(active_target_hits_all, conf_weight = 1)
  saved <- new.env(parent = emptyenv())
  save_table <- function(data, key) assign(key, data, envir = saved)
  suppressMessages(invisible(capture.output(
    source(file.path(root, "R", "35_annotation_benchmark.R"), local = environment())
  )))
  annotated <- saved$depmap_mirna
  stopifnot(identical(annotated$depmap_context, "OncotreePrimaryDisease ~ ^Colorectal$"),
            is.na(annotated$depmap_model_id), is.na(annotated$n_model_dependency_targets),
            identical(annotated$dependency_target_fraction, 1),
            grepl("^proxy:", annotated$common_essential_basis))
})

cat("Benchmark regression checks passed.\n")
