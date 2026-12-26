# Runtime regressions for repeated runs and unavailable optional results.
# Sourced by run_tests.R after the shared test helpers are defined.

cat("\nRun lifecycle and output provenance\n")

test("a new run clears no-signal skips and prior validation results", {
  PROMISE_SKIP_MODULES <- c("34_ranking_validation.R", "35_annotation_benchmark.R",
                            "36_ranking_figures.R")
  PRIMARY_RANKING_BASIS <- "no_scored_mirnas"
  N_PASSING_NULL_FDR <- 0L
  weight_sensitivity <- tibble(mirna_key = "previous_run")
  matched_target_null <- tibble(mirna_key = "previous_run")
  base::source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
  expect_identical(PROMISE_SKIP_MODULES, character(0))
  expect_identical(PRIMARY_RANKING_BASIS, "null_fdr_unavailable")
  expect_identical(N_PASSING_NULL_FDR, NA_integer_)
  expect_identical(weight_sensitivity, NULL)
  expect_identical(matched_target_null, NULL)
})

test("the runner executes ranking stages after a preceding no-signal run", {
  # Keep the real runner loop and stage 00. Replace only the expensive analysis
  # modules with observers; this tests the runner's skip routing, not DE/GSEA.
  loop <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("for")),
                 as.list(parse(file.path(PROJECT_ROOT, "run_PROMISE_miR.R"))))[[1]]
  run_env <- new.env(parent = globalenv())
  run_env$.promise_code_dir <- R_DIR
  run_env$RUN_GOLD_STANDARD_BENCHMARK <- FALSE
  visited <- list(character(), character())
  run_env$source <- function(file, ...) {
    module <- basename(file)
    visited[[run_env$pass]] <<- c(visited[[run_env$pass]], module)
    if (module == "00_paths_and_outputs.R") base::source(file, local = globalenv())
    if (run_env$pass == 1L && module == "33_scoring.R") {
      assign("PROMISE_SKIP_MODULES", c("34_ranking_validation.R", "35_annotation_benchmark.R",
                                      "36_ranking_figures.R"), globalenv())
    }
    invisible(NULL)
  }
  for (i in 1:2) {
    run_env$pass <- i
    quietly(eval(loop, run_env))
  }
  stages <- c("34_ranking_validation.R", "35_annotation_benchmark.R", "36_ranking_figures.R")
  expect_true(all(!stages %in% visited[[1]]))
  expect_true(all(stages %in% visited[[2]]))
})

test("a signal-to-no-signal rerun cannot retain prior null or weight results", {
  weight_sensitivity <- tibble(mirna_key = "old", score = 1)
  matched_target_null <- tibble(mirna_key = "old", empirical_p_right = 0.001)
  PRIMARY_RANKING_BASIS <- "null_fdr_qualified"
  N_PASSING_NULL_FDR <- 10L
  base::source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
  # These are the status assignments made by the no-scored-miRNA branch.
  PRIMARY_RANKING_BASIS <- "no_scored_mirnas"
  N_PASSING_NULL_FDR <- 0L
  expect_identical(weight_sensitivity, NULL)
  expect_identical(matched_target_null, NULL)
  expect_identical(N_PASSING_NULL_FDR, 0L)
})

test("a new output ledger forgets earlier files without deleting them", {
  old_path <- tempfile(fileext = ".csv")
  writeLines("old", old_path)
  record_output(old_path)
  expect_true(written_this_run(old_path))
  base::source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
  expect_true(!written_this_run(old_path))
  expect_true(file.exists(old_path))
})

test("an unregenerated workbook is listed as an earlier-run file", {
  out_dir <- tempfile("promise_guide_")
  dir.create(file.path(out_dir, "1_key_results"), recursive = TRUE)
  workbook <- file.path(out_dir, "1_key_results", "PROMISE_miR_key_results.xlsx")
  writeLines("existing workbook fixture", workbook)
  .PROMISE_WRITTEN_FILES <- character(0)
  guide <- write_results_guide(out_dir)
  lines <- readLines(guide, warn = FALSE)
  stale_start <- which(lines == "## Not written by this run")
  expect_identical(length(stale_start), 1L)
  expect_true(any(grepl("PROMISE_miR_key_results.xlsx", lines[stale_start:length(lines)], fixed = TRUE)))
  expect_true(!any(grepl("PROMISE_miR_key_results.xlsx", lines[seq_len(stale_start - 1L)], fixed = TRUE)))
  expect_true(file.exists(workbook))
})

if (requireNamespace("openxlsx", quietly = TRUE) && requireNamespace("data.table", quietly = TRUE)) {
  test("a second workbook includes current ranking but excludes the previous benchmark", {
    RESULTS_DIR <- tempfile("promise_workbook_")
    DATASET_ID <- "runtime_test"
    SAVE_MINIMAL_CSVS <- FALSE
    base::source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
    save_table(tibble(mirna = "old", score = 1), "benchmark")
    save_table(tibble(mirna = "first", score = 1), "ranked_mirnas")
    quietly(write_key_workbook())
    expect_true("Benchmark" %in% openxlsx::getSheetNames(output_path("key_workbook")))
    base::source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
    save_table(tibble(mirna = "second", score = 2), "ranked_mirnas")
    quietly(write_key_workbook())
    sheets <- openxlsx::getSheetNames(output_path("key_workbook"))
    expect_true("Primary ranking" %in% sheets)
    expect_true(!"Benchmark" %in% sheets)
    expect_identical(openxlsx::read.xlsx(output_path("key_workbook"), sheet = "Primary ranking")$mirna,
                     "second")
    expect_true(file.exists(output_path("benchmark")))
  })
}

# Locate and evaluate real pipeline expressions without sourcing the analysis.
.runtime_assignment <- function(module, name) {
  found <- NULL
  walk <- function(e) {
    if (!is.call(e) || !is.null(found)) return(invisible(NULL))
    if (identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name))) {
      found <<- e
      return(invisible(NULL))
    }
    for (part in as.list(e)) if (!missing(part)) walk(part)
    invisible(NULL)
  }
  for (e in parse(file.path(R_DIR, module), keep.source = FALSE)) walk(e)
  if (is.null(found)) stop(name, " not found in ", module)
  found
}

.runtime_profile <- function(tiers = NULL) {
  env <- new.env(parent = globalenv())
  env$CLI <- list(TOP_N_CANDIDATE_PROFILES = 2L)
  env$profile_source <- tibble(
    mirna = c("miR-one", "miR-two"), rank = 1:2, candidate_class = "candidate",
    program_opposition_score_0_1 = c(1, 0.5), mirna_loss_score_0_1 = c(0, 0.25),
    n_cancer_pathways_hit = c(2L, 1L), n_leading_edge_targets = c(4L, 2L),
    n_validated_targets = c(3L, 1L)
  )
  if (!is.null(tiers)) env$profile_source$evidence_tier_short <- tiers
  for (name in c("candidate_cards", "axis_order", "card_long")) {
    eval(.runtime_assignment("36_ranking_figures.R", name), env)
  }
  list(cards = env$candidate_cards, long = env$card_long)
}

cat("\nOptional candidate evidence labels\n")
test("candidate profiles work when evidence tiers were disabled", {
  out <- .runtime_profile()
  expect_identical(out$cards$evidence_tier, c(NA_character_, NA_character_))
  expect_identical(unique(out$long$mirna_label_chr),
                   c("miR-one  (rank 1)", "miR-two  (rank 2)"))
})

test("candidate profiles work when every evidence tier is missing", {
  out <- .runtime_profile(c(NA_character_, NA_character_))
  expect_true(all(is.na(out$cards$evidence_tier)))
  expect_true(!any(grepl(", tier", out$long$mirna_label_chr, fixed = TRUE)))
})

test("available candidate tiers and existing profile scores are retained", {
  out <- .runtime_profile(c("A", "B"))
  expect_identical(out$cards$evidence_tier, c("A", "B"))
  expect_identical(out$cards$`Pathway reversal`, c(1, 0.5))
  expect_identical(out$cards$`miRNA loss`, c(0, 0.25))
  expect_identical(unique(out$long$mirna_label_chr),
                   c("miR-one  (rank 1, tier A)", "miR-two  (rank 2, tier B)"))
})

.runtime_loo_fold <- function(min_genes, pathways = list()) {
  env <- new.env(parent = globalenv())
  env$CLI <- list(GSEA_MIN_RANKED_GENES = min_genes, GSEA_MIN_UNIQUE_RANK_VALUES = 2L)
  env$rank_metric_used_primary <- "wald_stat"
  env$pathways_by_collection <- list(H = pathways)
  env$MIN_GS_SIZE <- 1L
  env$MAX_GS_SIZE <- 500L
  # Load the production skip constructor when present; baseline fold code does
  # not have or call it and will fail the output-schema assertions below.
  skip_fn <- tryCatch(module_function("26_loo_stability.R", "loo_pathway_skip_record"),
                      error = function(e) NULL)
  if (!is.null(skip_fn)) env$loo_pathway_skip_record <- skip_fn
  assignment <- .runtime_assignment("26_loo_stability.R", "loo_pathway_list")
  fn <- eval(assignment[[3]][[3]], env)
  fn(tibble(iteration = 1L, removed_sample = "sample_one", gene_key = c("G1", "G2"),
             stat_value_loo = c(3, 1), rank_score_loo = c(3, 1)))
}

.runtime_loo_valid <- function(rows) {
  env <- new.env(parent = globalenv())
  env$loo_pathway_all <- rows
  eval(.runtime_assignment("26_loo_stability.R", "loo_pathway_valid"), env)
}

cat("\nUnavailable pathway-LOO results\n")
test("too few ranked genes gives a typed skipped pathway fold", {
  out <- .runtime_loo_fold(100L)
  expect_identical(out$skip_reason, "too_few_ranked_genes_for_fgsea")
  expect_identical(names(out), c("iteration", "removed_sample", "skipped", "skip_reason",
                                 "pathway_name", "NES", "pval", "padj", "loo_direction", "size"))
  expect_identical(nrow(.runtime_loo_valid(out)), 0L)
})

test("no eligible gene sets gives a typed skipped pathway fold", {
  out <- .runtime_loo_fold(2L)
  expect_identical(out$skip_reason, "no_gene_sets_after_fold_filtering")
  expect_identical(nrow(.runtime_loo_valid(out)), 0L)
})

test("an all-skipped pathway-LOO aggregate remains safely filterable", {
  rows <- dplyr::bind_rows(.runtime_loo_fold(100L), .runtime_loo_fold(2L))
  expect_identical(nrow(rows), 2L)
  expect_true(all(rows$skipped))
  expect_identical(nrow(.runtime_loo_valid(rows)), 0L)
})

test("mixing successful and skipped pathway folds preserves successful statistics", {
  success <- tibble(iteration = 2L, removed_sample = "sample_two", skipped = FALSE,
                     skip_reason = NA_character_, pathway_name = "TEST_PROGRAM", NES = 1.5,
                     pval = 0.01, padj = 0.02, loo_direction = "enriched_in_B_state", size = 12L)
  rows <- dplyr::bind_rows(.runtime_loo_fold(100L), success)
  expect_identical(.runtime_loo_valid(rows), success)
})
