# Shared helpers for the matched-target null tests and tools.
# The null function lives inside R/34_ranking_validation.R, which runs the
# whole ranking module when sourced. These helpers pull out only the function
# definition and give it the handful of settings and tables it reads.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(Matrix)
})
# Same generator as the pipeline (R/02_setup.R), so seeded draws match a real run.
RNGkind(kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")

# Evaluate one top-level `name <- function(...)` assignment from a file.
load_function_from <- function(file, name, env) {
  for (e in parse(file, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name))) {
      eval(e, env)
      return(invisible(get(name, envir = env)))
    }
  }
  stop(name, " not found in ", file, call. = FALSE)
}

# An environment holding the null function(s) plus the settings they read.
# `mt_universe` needs mirna_key, mirna, target, conf_weight; `gene_tier_tbl`
# needs gene_key, gene_weight_0_1, tier_weight, n_activated_programs.
null_env <- function(code_dir, mt_universe, gene_tier_tbl, bins = 20L, degree_type = "count",
                     n_perm = 999L, seed = 1002L, min_bin_genes = 100L, reference = NULL) {
  env <- new.env(parent = globalenv())
  load_function_from(file.path(code_dir, "R", "34_ranking_validation.R"),
                     "run_matched_target_null", env)
  if (!is.null(reference)) sys.source(reference, envir = env)
  env$mt_universe <- mt_universe
  env$gene_tier_tbl <- gene_tier_tbl
  env$target_gate_universe <- unique(mt_universe$target)
  env$expressed_gene_universe <- unique(mt_universe$target)
  env$TARGET_NULL_BACKGROUND <- "target_database_universe"
  env$TARGET_NULL_SCORE_ALL_MIRNAS <- TRUE
  env$TARGET_NULL_TOP_N_MIRNAS <- 100L
  env$N_TARGET_NULL_PERMUTATIONS <- as.integer(n_perm)
  env$MIN_TARGETS_IN_GENE_UNIVERSE <- 5L
  env$W_PATHWAY <- 0.75
  env$W_COHERENCE <- 0.20
  env$PRIMARY_NULL_FDR <- 0.10
  env$SEED_MATCHED_NULL <- as.integer(seed)
  env$TARGET_NULL_DEGREE_BINS <- as.integer(bins)
  env$TARGET_NULL_DEGREE_TYPE <- degree_type
  env$TARGET_NULL_MIN_BIN_GENES <- as.integer(min_bin_genes)
  env$log_event <- function(msg, level = "INFO") invisible(NULL)
  env
}

score_table_for <- function(mt_universe) {
  tibble::tibble(mirna_key = sort(unique(mt_universe$mirna_key))) %>%
    dplyr::mutate(rank = dplyr::row_number())
}

# A synthetic network in which genes differ in targetability and the program
# genes are concentrated among the highly targeted ones: the situation in
# which a uniform null is biased. No miRNA has program-specific targeting
# unless `specific` miRNAs are requested.
simulate_confounded_network <- function(n_genes = 3000L, n_mirnas = 600L, specific = 0L,
                                        confound = 0.3, seed = 7L) {
  set.seed(seed)
  genes <- sprintf("G%04d", seq_len(n_genes))
  propensity <- stats::rlnorm(n_genes, 0, 1)
  # Program membership rises with propensity (the confounder).
  p_prog <- stats::plogis(-1.6 + confound * scale(log(propensity))[, 1])
  in_program <- stats::runif(n_genes) < p_prog
  tier <- tibble::tibble(gene_key = genes[in_program],
                         gene_weight_0_1 = stats::runif(sum(in_program), 0.2, 1),
                         tier_weight = sample(c(1, 0.5, 0.15), sum(in_program), TRUE),
                         n_activated_programs = sample(0:4, sum(in_program), TRUE))
  draw_targets <- function(k, prob) sample(genes, k, prob = prob)
  rows <- lapply(seq_len(n_mirnas), function(i) {
    k <- sample(50:min(400L, n_genes %/% 2L), 1)
    tibble::tibble(mirna_key = sprintf("mir-%03d", i), target = draw_targets(k, propensity))
  })
  if (specific > 0L) {
    # Specific miRNAs: same targetability profile, but three times as likely to hit
    # program genes as other genes of similar propensity.
    rows <- c(rows, lapply(seq_len(specific), function(i) {
      tibble::tibble(mirna_key = sprintf("spec-%02d", i),
                     target = draw_targets(min(250L, n_genes %/% 2L), propensity * ifelse(in_program, 3, 1)))
    }))
  }
  mt <- dplyr::bind_rows(rows) %>%
    dplyr::mutate(mirna = mirna_key,
                  conf_weight = sample(c(0.35, 0.55, 0.6, 0.85, 1.05), dplyr::n(), TRUE))
  list(mt_universe = mt, gene_tier_tbl = tier)
}
