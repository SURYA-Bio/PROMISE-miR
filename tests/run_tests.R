#!/usr/bin/env Rscript
# =============================================================================
# PROMISE-miR unit tests
#
# Run from anywhere:   Rscript tests/run_tests.R
# Plain R, no test framework. Needs only the packages the pipeline already
# uses (dplyr, tibble, tidyr, stringr, vctrs). Exits with status 1 if any test
# fails, so it can be used in a script or a CI job.
#
# These tests cover the helper functions where a silent mistake would change
# results: identifier collapse, count checks, covariate screening, the
# resource-sensitivity ranks, benchmark metrics,
# enrichment direction labels, the cancer-pathway classifier and the output
# registry. The full regression check (same data, same results) is
# tools/compare_runs.R, run on two complete result folders.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
})

.this_file <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg)) return(normalizePath(sub("^--file=", "", arg[1])))
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(of)) return(normalizePath(of))
  file.path(getwd(), "tests", "run_tests.R")
}
PROJECT_ROOT <- dirname(dirname(.this_file()))
R_DIR <- file.path(PROJECT_ROOT, "R")
if (!file.exists(file.path(R_DIR, "03_helpers.R"))) {
  stop("Cannot find R/03_helpers.R under ", PROJECT_ROOT,
       ". Run as: Rscript tests/run_tests.R from the project folder.")
}

# Globals some helpers read when an argument is not given.
GROUP_A <- "A_state"
GROUP_B <- "B_state"
log_event <- function(...) invisible(NULL)

# 21_relevance_classifier.R reads the pathway-relevance settings at load time.
# Take them from the shipped defaults in 01_settings.R rather than stubbing
# them, so the classifier is tested against the lists the pipeline really uses.
# 01_settings.R needs .promise_user_setting() from 00_paths_and_outputs.R, so
# load that first. Without this block the file stopped at
# "object 'CANCER_PATHWAY_KEYWORD_LIST' not found" in any clean R process; it
# only appeared to pass in a session that still held globals from a run.
invisible(capture.output(suppressMessages({
  source(file.path(R_DIR, "00_paths_and_outputs.R"), local = globalenv())
  source(file.path(R_DIR, "01_settings.R"), local = globalenv())
})))
local({
  spec <- get(".promise_cli_spec", envir = globalenv())
  needed <- c("CANCER_PATHWAY_KEYWORD_LIST", "EXCLUDE_PATHWAY_KEYWORD_LIST",
              "CANCER_HALLMARK_KEEP", "REACTOME_IS_CANCER_KEYWORD_MATCHED",
              "CANCER_PATHWAY_PREFIX_LIST", "STEMNESS_PATHWAY_PATTERN")
  missing <- needed[!needed %in% names(spec)]
  if (length(missing)) {
    stop("01_settings.R no longer defines: ", paste(missing, collapse = ", "),
         ". Update the settings pulled into the test environment.", call. = FALSE)
  }
  for (nm in needed) assign(nm, spec[[nm]]$default, envir = globalenv())
})

invisible(capture.output(
  source(file.path(R_DIR, "03_helpers.R"), local = globalenv()),
  source(file.path(R_DIR, "21_relevance_classifier.R"), local = globalenv())
))

# ---- minimal test runner ------------------------------------------------------

.n_pass <- 0L
.failures <- character(0)

test <- function(name, code) {
  outcome <- tryCatch({
    force(code)
    TRUE
  }, error = function(e) conditionMessage(e))
  if (isTRUE(outcome)) {
    .n_pass <<- .n_pass + 1L
    cat("  ok    ", name, "\n", sep = "")
  } else {
    .failures <<- c(.failures, paste0(name, ": ", outcome))
    cat("  FAIL  ", name, "\n        ", outcome, "\n", sep = "")
  }
}

expect_true <- function(x, what = deparse(substitute(x))) {
  if (!isTRUE(x)) stop("expected TRUE: ", paste(what, collapse = " "), call. = FALSE)
}
expect_identical <- function(x, y) {
  if (!identical(x, y)) {
    stop("not identical:\n", paste(utils::capture.output(str(x)), collapse = "\n"),
         "\n vs\n", paste(utils::capture.output(str(y)), collapse = "\n"), call. = FALSE)
  }
}
expect_equal <- function(x, y, tolerance = 1e-12) {
  ok <- all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)
  if (!isTRUE(ok)) stop(paste(ok, collapse = "; "), call. = FALSE)
}
expect_error <- function(code, pattern = NULL) {
  err <- tryCatch({ force(code); NULL }, error = function(e) conditionMessage(e))
  if (is.null(err)) stop("expected an error, got none", call. = FALSE)
  if (!is.null(pattern) && !grepl(pattern, err)) {
    stop("error message '", err, "' does not match '", pattern, "'", call. = FALSE)
  }
}
expect_warning <- function(code, pattern = NULL) {
  msgs <- character(0)
  value <- withCallingHandlers(force(code), warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (length(msgs) == 0) stop("expected a warning, got none", call. = FALSE)
  if (!is.null(pattern) && !any(grepl(pattern, msgs))) {
    stop("no warning matches '", pattern, "': ", paste(msgs, collapse = " | "), call. = FALSE)
  }
  invisible(value)
}
quietly <- function(code) {
  utils::capture.output(value <- suppressMessages(suppressWarnings(code)))
  value
}

# ---- pipeline layout ----------------------------------------------------------
cat("\nPipeline layout\n")

test("Pipeline modules have unique numbers and load from one R folder", {
  modules <- list.files(R_DIR, pattern = "[.]R$", recursive = TRUE)
  expect_true(all(grepl("^[0-9]{2}_[a-z][a-z0-9_]*[.]R$", modules)))
  expect_true(!anyDuplicated(substr(modules, 1, 2)))
  runner <- new.env()
  sys.source(file.path(R_DIR, "40_diagnostics.R"), envir = runner)
  analyses <- unique(unlist(lapply(c("specificity","robustness","comparison"), runner$diagnostic_modules)))
  expect_identical(analyses, grep("^(4[1-9]|5[0-9]|6[0-9])_", modules, value = TRUE))
})

# ---- enrichment direction labels ----------------------------------------------
cat("\nEnrichment direction\n")

test("NES > 0 is enriched in B, NES < 0 in A, 0 and NA get the fallback", {
  expect_identical(nes_direction(c(2, -1.5, 0, NA)),
                   c("enriched_in_B_state", "enriched_in_A_state", NA, NA))
  expect_identical(nes_direction(c(0, NA), none = "neutral"), c("neutral", "neutral"))
  expect_identical(nes_direction(1, group_a = "x", group_b = "y"), "enriched_in_y")
})

# ---- expression values and identifier collapse ---------------------------------
cat("\nExpression matrix checks and duplicate collapse\n")

test("text that is a number is converted; other text stops a counts run", {
  ok <- check_expression_values(tibble(g = "a", s1 = "12", s2 = " 3 "), c("s1", "s2"), "counts")
  expect_identical(ok$s1, 12)
  expect_identical(ok$s2, 3)
  expect_error(check_expression_values(tibble(g = "a", s1 = "12x"), "s1", "counts"),
               "not numbers")
})

test("text in normalized data is a warning and becomes NA", {
  out <- expect_warning(check_expression_values(tibble(g = c("a", "b"), s1 = c("1.5", "abc")),
                                                "s1", "normalized"), "not numbers")
  expect_identical(out$s1, c(1.5, NA))
})

test("negative or infinite counts stop the run", {
  expect_error(check_expression_values(tibble(g = "a", s1 = -1), "s1", "counts"), "negative")
  expect_error(check_expression_values(tibble(g = "a", s1 = Inf), "s1", "counts"), "infinite")
})

test("rows with a missing count are dropped with a warning, not summed as zero", {
  out <- expect_warning(check_expression_values(tibble(g = c("a", "b"), s1 = c(5, NA), s2 = c(1, 2)),
                                                c("s1", "s2"), "counts"), "missing count")
  expect_identical(out$g, "a")
})

test("non-integer counts are allowed (reported, rounded after summing)", {
  out <- quietly(check_expression_values(tibble(g = "a", s1 = 2.4), "s1", "counts"))
  expect_identical(out$s1, 2.4)
})

.expr_raw <- tibble(gene = c("A", "A", "B", "C", "D"),
                    s1 = c("10", "5", "3", "7", "1"),
                    s2 = c(1, 2, 3, 4, 2))
.id_map <- tibble(gene_symbol_original = c("A", "A", "B", "C", "D"),
                  gene_key = c("A", "A", "B", "", NA),
                  mapping_status = "symbol_used_directly")

test("an identifier listed twice is summed once (counts), not doubled", {
  out <- quietly(collapse_expression_matrix(.expr_raw, "gene", .id_map, c("s1", "s2"), "counts"))
  expect_identical(out$gene_key, c("A", "B"))   # blank and unmapped keys dropped
  expect_identical(out$s1, c(15L, 3L))
  expect_identical(out$s2, c(3L, 3L))
})

test("duplicates are averaged for normalized data", {
  out <- quietly(collapse_expression_matrix(.expr_raw, "gene", .id_map, c("s1", "s2"), "normalized"))
  expect_identical(out$s1, c(7.5, 3))
  expect_identical(out$s2, c(1.5, 3))
})

test("summed non-integer counts are rounded once, after summing", {
  raw <- tibble(gene = c("A", "A"), s1 = c(0.4, 0.4))
  map <- tibble(gene_symbol_original = c("A", "A"), gene_key = "A", mapping_status = "x")
  out <- quietly(collapse_expression_matrix(raw, "gene", map, "s1", "counts"))
  expect_identical(out$s1, 1L)                  # round(0.8), not round(0.4) + round(0.4)
})

test("an unknown data type stops", {
  expect_error(quietly(collapse_expression_matrix(.expr_raw, "gene", .id_map, "s1", "tpm")),
               "DATA_TYPE")
})

# ---- covariate screening --------------------------------------------------------
cat("\nCovariate screening\n")

.meta <- data.frame(
  group = rep(c("A", "B"), each = 4),
  batch = rep(c("b1", "b2"), times = 4),
  same_as_group = rep(c("x", "y"), each = 4),
  one_level = "z",
  with_na = c("u", "v", NA, "u", "v", "u", "v", "u"),
  dose = rep(c(1, 2), times = 4),
  stringsAsFactors = FALSE
)

test("a usable covariate is kept; unusable ones are skipped with a reason", {
  out <- select_usable_covariates(.meta, c("batch", "same_as_group", "one_level", "with_na", "absent"))
  expect_identical(out$usable_covariates, "batch")
  reasons <- stats::setNames(out$skipped_covariates$reason, out$skipped_covariates$covariate)
  expect_true(grepl("rank_deficient", reasons[["same_as_group"]]))
  expect_identical(reasons[["one_level"]], "fewer_than_two_levels")
  expect_identical(reasons[["with_na"]], "missing_values")
  expect_identical(reasons[["absent"]], "missing_from_metadata")
})

test("a numeric covariate is screened as a factor (as it is fitted)", {
  m <- .meta
  m$dose <- c(1, 2, 3, 4, 5, 6, 7, 8)              # 8 levels in 8 samples
  out <- select_usable_covariates(m, "dose")
  expect_identical(out$usable_covariates, character(0))
  out2 <- select_usable_covariates(.meta, "dose")  # 2 levels: fine
  expect_identical(out2$usable_covariates, "dose")
})

test("a covariate that leaves no residual degrees of freedom is skipped", {
  m <- data.frame(group = c("A", "A", "B", "B"), pair = c("p1", "p2", "p1", "p3"))
  out <- select_usable_covariates(m, "pair")
  expect_identical(out$usable_covariates, character(0))
  expect_identical(out$skipped_covariates$reason, "no_residual_degrees_of_freedom")
})

# ---- target-resource sensitivity ranks -------------------------------------------
cat("\nTarget-resource sensitivity ranks\n")

test("a candidate missing from a scenario ranks below everything that scenario scored", {
  main <- tibble(mirna_key = c("m1", "m2", "m3"), mirna = c("a", "b", "c"))
  scored <- tibble(
    mirna_key = c("m1", "m2", "x1", "x2", "x3", "m1"),
    mirna = c("a", "b", "x", "y", "z", "a"),
    subset_score = c(5, 4, 3, 2, 1, 9), n_targets = 1,
    subset_rank = c(1, 2, 3, 4, 5, 1),
    resource_subset = c(rep("all", 5), "small")
  )
  grid <- resource_rank_grid(main, scored)
  get <- function(k, s, col) grid[[col]][grid$mirna_key == k & grid$resource_subset == s]
  expect_identical(nrow(grid), 6L)                       # 3 candidates x 2 scenarios
  expect_identical(get("m3", "all", "subset_rank"), 6)   # 5 scored + 1, not 2 + 1
  expect_identical(get("m2", "small", "subset_rank"), 2) # 1 scored + 1
  expect_true(get("m2", "small", "subset_absent"))
  expect_true(!get("m1", "small", "subset_absent"))
  # an absent candidate never counts toward the top-k frequency
  topk <- grid %>% dplyr::group_by(mirna_key) %>%
    dplyr::summarise(f = mean(!subset_absent & subset_rank <= 2), .groups = "drop")
  expect_identical(topk$f, c(1, 0.5, 0))
})

test("a scenario that scored nothing is not part of the grid", {
  main <- tibble(mirna_key = "m1", mirna = "a")
  scored <- tibble(mirna_key = "m1", mirna = "a", subset_score = 1, n_targets = 1,
                   subset_rank = 1, resource_subset = "all")
  expect_identical(unique(resource_rank_grid(main, scored)$resource_subset), "all")
})

# ---- benchmark metrics --------------------------------------------------------------
cat("\nBenchmark metrics with tied scores\n")

# Standard (untied) average precision and precision@k, as in earlier versions.
.ap_plain <- function(score, y) {
  ok <- !is.na(score); score <- score[ok]; y <- as.logical(y[ok])
  if (sum(y) == 0) return(NA_real_)
  o <- order(score, decreasing = TRUE); y <- y[o]
  mean((cumsum(y) / seq_along(y))[y])
}
test("without ties average precision equals the standard definition", {
  set.seed(11)
  for (i in 1:200) {
    n <- sample(5:60, 1)
    score <- sample(stats::rnorm(n))                     # continuous: no ties
    y <- stats::runif(n) < 0.3
    if (!any(y)) y[1] <- TRUE
    expect_identical(average_precision_tied(score, y), .ap_plain(score, y))
  }
})

test("with ties the result does not depend on row order", {
  set.seed(12)
  score <- sample(1:5, 40, replace = TRUE)
  y <- stats::runif(40) < 0.4
  ap <- average_precision_tied(score, y)
  for (i in 1:50) {
    p <- sample(40)
    expect_equal(average_precision_tied(score[p], y[p]), ap)
  }
})

test("a score that ties everything gives the prevalence", {
  y <- c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)
  expect_equal(average_precision_tied(rep(1, 6), y), 1 / 3)
})

test("missing scores are ignored; no positives gives NA", {
  expect_equal(average_precision_tied(c(3, NA, 1), c(TRUE, TRUE, FALSE)), 1)
  expect_identical(average_precision_tied(c(3, 2), c(FALSE, FALSE)), NA_real_)
})

# pROC's default direction = "auto" reports an inverted classifier as AUC > 0.5
# (a no-signal leave-one-out run showed AUC = 1 this way), so every ROC call in
# the pipeline must fix the direction.
test("every pROC::roc() call in R/ fixes the direction", {
  calls <- list()
  walk <- function(e) {
    if (is.call(e)) {
      fn <- e[[1]]
      if (is.call(fn) && identical(fn[[1]], as.name("::")) &&
          identical(as.character(fn[[2]]), "pROC") && identical(as.character(fn[[3]]), "roc")) {
        calls[[length(calls) + 1]] <<- e
      }
      for (part in as.list(e)) if (!missing(part)) walk(part)
    }
  }
  for (f in list.files(R_DIR, pattern = "\\.R$", full.names = TRUE)) {
    for (e in parse(f, keep.source = FALSE)) walk(e)
  }
  expect_true(length(calls) >= 2, "found the ROC calls")
  for (cl in calls) {
    expect_true("direction" %in% names(as.list(cl)), paste(deparse(cl), collapse = " "))
  }
})

# ---- cancer-pathway classifier ---------------------------------------------------------
cat("\nCancer-pathway name classifier\n")

test("vectorised result equals classifying each name on its own", {
  nm <- c("HALLMARK_G2M_CHECKPOINT", "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT",
          "KEGG_PATHWAYS_IN_CANCER", "HALLMARK_G2M_CHECKPOINT", "KEGG_OLFACTORY_TRANSDUCTION",
          "WP_STEMNESS_MARKERS", "REACTOME_IMMUNE_SYSTEM", NA)
  one_by_one <- vapply(nm, is_manuscript_cancer_pathway_name, logical(1), USE.NAMES = FALSE)
  expect_identical(is_manuscript_cancer_pathway_name(nm), one_by_one)
  expect_identical(one_by_one[1:3], c(TRUE, FALSE, TRUE))
})

# ---- empty signature: typed zero-row outputs ------------------------------------------
cat("\nNo-signal inputs give typed empty tables\n")

# Functions defined inside pipeline modules, taken from the module file
# without running the module.
module_function <- function(module, name) {
  for (e in parse(file.path(R_DIR, module), keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name))) {
      return(eval(e[[3]], globalenv()))
    }
  }
  stop(name, " not found in ", module)
}
collection_priority <- module_function("23_pathways.R", "collection_priority")
collapse_one_direction <- module_function("23_pathways.R", "collapse_one_direction")
build_gene_tier_table <- module_function("06_scoring_core.R", "build_gene_tier_table")
save_table <- function(...) invisible(NULL)
USE_FAST_SPARSE_JACCARD <- TRUE
LEADING_EDGE_JACCARD_CUTOFF <- 0.3
GENE_TIER_ACTIVE_TF_DRIVER <- 1.25; GENE_TIER_LEADING_EDGE <- 1; GENE_TIER_PATHWAY_MEMBER <- 0.5
GENE_TIER_DEG_ONLY <- 0.15; TF_ALLOW_INFERENCE_ONLY_TIER <- TRUE; TF_ACTIVITY_WEIGHT_FLOOR <- 0.25

.sig <- local({
  set.seed(5)
  le <- replicate(12, sample(paste0("G", 1:40), 8), simplify = FALSE)
  tibble(pathway_name = paste0("P", 1:12), collection = "H", subcollection = NA_character_,
         NES = c(2, 1.5, -2, 1.8, -1.6, 2.2, -1.9, 1.7, 1.6, -2.1, 1.9, 2.4),
         padj = seq(0.001, 0.09, length.out = 12), pval = 0.001, strict_significant = TRUE,
         exploratory_significant = TRUE, leadingEdge = le, n_leading_edge_genes = 8L,
         leading_edge_genes = vapply(le, paste, "", collapse = ";")) %>%
    dplyr::mutate(direction = nes_direction(NES))
})

test("pathway collapse: an empty direction gives typed tables with the usual columns", {
  full <- quietly(collapse_one_direction(.sig, nes_direction(1)))
  empty_a <- quietly(collapse_one_direction(.sig[0, ], nes_direction(1)))
  empty_b <- quietly(collapse_one_direction(.sig, "no_such_direction"))
  for (k in c("clusters", "representatives", "summary")) {
    expect_identical(nrow(empty_a[[k]]), 0L)
    expect_identical(names(empty_a[[k]]), names(full[[k]]))
    expect_identical(names(empty_b[[k]]), names(full[[k]]))
  }
  # what 23_pathways.R does with the two directions must work when both are empty
  reps <- dplyr::bind_rows(empty_a$representatives, empty_b$representatives) %>%
    dplyr::arrange(cluster_best_FDR, dplyr::desc(cluster_best_abs_NES))
  expect_identical(nrow(reps), 0L)
})

test("gene tiers: no program, no up-gene and no active TF gives an empty typed table", {
  out <- build_gene_tier_table(program_long = NULL, deg_weight_tbl = NULL, label = "activated")
  expect_identical(nrow(out), 0L)
  expect_true(all(c("gene_key", "gene_tier", "tier_weight", "gene_tier_label", "is_active_tf",
                    "gene_tier_axis") %in% names(out)))
})

test("gene tiers: up-genes outside every program still get the DEG-only tier", {
  out <- build_gene_tier_table(program_long = NULL,
                               deg_weight_tbl = tibble(gene_key = c("A", "B"), gene_weight_0_1 = c(1, 0.5)),
                               label = "activated")
  expect_identical(out$gene_tier, c(0.15, 0.15))
  expect_identical(out$is_active_tf, c(FALSE, FALSE))
})

# ---- output registry ------------------------------------------------------------------
cat("\nOutput registry\n")

test("keys are unique, writers and levels are valid", {
  expect_true(!anyDuplicated(OUTPUT_REGISTRY$key))
  expect_true(all(OUTPUT_REGISTRY$writer %in%
                    c("csv", "csv_rn", "csv_flat", "fwrite", "rds", "txt", "png", "png_pdf",
                      "xlsx", "special")))
  expect_true(all(OUTPUT_REGISTRY$level %in% c("always", "extra")))
  expect_true(all(OUTPUT_REGISTRY$importance %in% 1:3))
})

test("no two outputs resolve to the same file", {
  paths <- file.path(OUTPUT_REGISTRY$folder,
                     vapply(OUTPUT_REGISTRY$file, .fill_template, character(1),
                            suffix = "SUFFIX", A = "A_state", B = "B_state", stem = "stem"))
  dup <- paths[duplicated(paths)]
  if (length(dup)) stop("duplicated paths: ", paste(dup, collapse = ", "))
})

# Every literal output key passed to a writer in the pipeline code must exist in
# the registry (a typo would otherwise fail only when that line runs).
.keys_used_in_code <- function(r_dir) {
  arg_pos <- c(save_table = 2, save_object = 2, save_text = 2, save_pub_plot = 2,
               figure_path = 1, output_path = 1, output_spec = 1)
  found <- character(0)
  walk <- function(e) {
    if (is.call(e)) {
      fn <- e[[1]]
      if (is.name(fn) && as.character(fn) %in% names(arg_pos)) {
        args <- as.list(e)[-1]
        nms <- names(args) %||% rep("", length(args))
        key <- if ("key" %in% nms) args[["key"]] else {
          unnamed <- args[nms == ""]
          if (length(unnamed) >= arg_pos[[as.character(fn)]]) unnamed[[arg_pos[[as.character(fn)]]]] else NULL
        }
        if (is.character(key) && length(key) == 1) found <<- c(found, key)
      }
      for (part in as.list(e)) if (!missing(part)) walk(part)
    }
  }
  for (f in list.files(r_dir, pattern = "\\.R$", full.names = TRUE)) {
    for (e in parse(f, keep.source = FALSE)) walk(e)
  }
  unique(found)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

test("every output key used in R/ exists in the registry", {
  used <- .keys_used_in_code(R_DIR)
  expect_true(length(used) > 50, "found the writer calls")
  unknown <- setdiff(used, OUTPUT_REGISTRY$key)
  if (length(unknown)) stop("unknown output keys: ", paste(unknown, collapse = ", "))
})

# ---- runtime regression cases ------------------------------------------------------------
source(file.path(PROJECT_ROOT, "tests", "runtime_regressions.R"), local = globalenv())

# ---- summary -----------------------------------------------------------------------------
cat("\n", .n_pass, " passed, ", length(.failures), " failed\n", sep = "")
if (length(.failures)) {
  cat("\nFailures:\n", paste0(" - ", .failures, collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 1)
}
