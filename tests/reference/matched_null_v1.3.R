# Frozen copy of run_matched_target_null() from v1.3.0 (code version 1.3.1),
# R/34_ranking_validation.R. Used only as the regression reference for
# --target-null-degree-bins 1. Do not edit.
run_matched_target_null_v13 <- function(score_tbl, n_perm = N_TARGET_NULL_PERMUTATIONS,
                                    top_n = TARGET_NULL_TOP_N_MIRNAS) {
  started <- proc.time()[["elapsed"]]
  if (length(n_perm) != 1L || !is.finite(n_perm) || n_perm < 1L || n_perm != floor(n_perm)) {
    stop("The enabled matched-target null requires a positive integer permutation budget.")
  }
  n_perm <- as.integer(n_perm)

  # The expressed option applies the measured-expression and target gates to
  # both observed and random sets, including when the main expression gate is off.
  if (TARGET_NULL_BACKGROUND == "expressed_gene_universe") {
    background <- intersect(target_gate_universe, expressed_gene_universe)
    definition <- "Intersection of the run's target gate and genes with nonmissing expression rank score"
  } else {
    background <- unique(mt_universe$target)
    definition <- "Distinct database target genes after the run's gene and optional measured-miRNA gates, before candidate filtering"
  }
  background <- sort(unique(as.character(background[!is.na(background) & nzchar(background)])),
                     method = "radix")
  n_bg <- length(background)
  if (!n_bg) return(NULL)

  # Membership in the BH family uses only target support. Computing the
  # family after the observed DEG/program-hit filter would select on the signal.
  pairs <- mt_universe %>%
    dplyr::select(mirna_key, mirna, target, conf_weight) %>%
    dplyr::filter(target %in% background)
  if (anyDuplicated(pairs[c("mirna_key", "target")]) || any(!is.finite(pairs$conf_weight))) {
    stop("The matched-target null requires unique, finite-weight miRNA-target pairs.")
  }
  family <- pairs %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(mirna = dplyr::first(mirna), null_n_targets = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(null_n_targets >= MIN_TARGETS_IN_GENE_UNIVERSE) %>%
    dplyr::left_join(dplyr::select(score_tbl, mirna_key, rank), by = "mirna_key",
                     relationship = "one-to-one") %>%
    dplyr::arrange(mirna_key)
  m <- nrow(family)
  candidates <- family
  scope <- "all_target_count_eligible"
  if (!isTRUE(TARGET_NULL_SCORE_ALL_MIRNAS)) {
    candidates <- family %>% dplyr::filter(!is.na(rank)) %>%
      dplyr::arrange(rank, mirna_key) %>% dplyr::slice_head(n = top_n)
    scope <- "exploratory_score_selected_top_n_full_family_denominator"
  }
  if (!nrow(candidates)) return(NULL)

  # The upstream tier table has one collapsed row per opposition gene. Genes
  # outside that table contribute zero, including other measured database targets.
  if (anyDuplicated(gene_tier_tbl$gene_key)) stop("Duplicate gene in the opposition tier table.")
  scores <- numeric(n_bg)
  ix <- match(gene_tier_tbl$gene_key, background)
  in_bg <- !is.na(ix)
  scores[ix[in_bg]] <- with(gene_tier_tbl[in_bg, ],
    W_PATHWAY * gene_weight_0_1 * tier_weight + (W_COHERENCE / 2) * log1p(n_activated_programs))
  if (any(!is.finite(scores))) stop("Nonfinite gene score in the matched-target null.")

  pairs <- pairs[pairs$mirna_key %in% candidates$mirna_key, ]
  candidate_index <- match(pairs$mirna_key, candidates$mirna_key)
  target_weights <- Matrix::sparseMatrix(
    i = candidate_index, j = match(pairs$target, background),
    x = pairs$conf_weight, dims = c(nrow(candidates), n_bg))
  observed <- as.numeric(target_weights %*% scores)

  # Population moments of a weighted sum under permutation without replacement.
  # The population includes zero weights for the candidate's nontarget genes.
  weight_sum <- Matrix::rowSums(target_weights)
  expected <- mean(scores) * weight_sum
  mean_weight <- weight_sum / n_bg
  target_deviations <- (pairs$conf_weight - mean_weight[candidate_index])^2
  weight_ss_centered <- as.numeric(rowsum(target_deviations, candidate_index)) +
    (n_bg - candidates$null_n_targets) * mean_weight^2
  null_sd <- if (n_bg > 1L) sqrt(stats::var(scores) * weight_ss_centered) else rep(0, length(expected))

  # Each column assigns all nonzero scores to distinct random background
  # labels. This is equivalent to a uniform permutation of the full score
  # vector. All miRNAs see the same column, preserving target overlaps and
  # confidence weights. Sparse block multiplication bounds working memory.
  set.seed(SEED_MATCHED_NULL)
  nonzero <- scores[scores != 0]
  n_active <- length(nonzero)
  block_size <- max(1L, min(256L, floor(5e5 / max(n_active, nrow(candidates)))))
  exceed <- integer(nrow(candidates))
  prefix_exceed <- exceed
  prefix_b <- min(1000L, n_perm)
  # A relative roundoff allowance counts ties conservatively.
  threshold <- observed - abs(observed) * 1e-12
  log_event(paste("Matched-target null:", nrow(candidates), "tested of", m, "eligible;",
                  n_perm, "fixed draws over", n_bg, "background genes."))
  if (n_active) {
    for (first in seq.int(1L, n_perm, by = block_size)) {
      block_n <- min(block_size, n_perm - first + 1L)
      positions <- unlist(lapply(seq_len(block_n), function(j) sample.int(n_bg, n_active)),
                          use.names = FALSE)
      shuffled <- Matrix::sparseMatrix(i = positions,
        p = seq.int(0L, block_n * n_active, by = n_active),
        x = rep(nonzero, block_n), dims = c(n_bg, block_n))
      hits <- as.matrix(target_weights %*% shuffled) >= threshold
      exceed <- exceed + rowSums(hits)
      if (first <= prefix_b) {
        prefix_n <- min(block_n, prefix_b - first + 1L)
        prefix_exceed <- prefix_exceed + rowSums(hits[, seq_len(prefix_n), drop = FALSE])
      }
    }
  } else {
    exceed[] <- n_perm
    prefix_exceed[] <- prefix_b
  }
  # For the optional top-N screen, omitted hypotheses are assigned p=1 for BH.
  # The 1,000-draw prefix is a prespecified sensitivity check on the same stream.
  empirical_p <- (1 + exceed) / (1 + as.double(n_perm))
  prefix_p <- (1 + prefix_exceed) / (1 + prefix_b)
  bh <- stats::p.adjust(empirical_p, "BH", n = m)
  prefix_bh <- stats::p.adjust(prefix_p, "BH", n = m)
  cutoff <- PRIMARY_NULL_FDR
  p_floor <- 1 / (1 + as.double(n_perm))
  # Pointwise exact binomial intervals describe Monte Carlo error in each
  # underlying right-tail probability. They are not simultaneous BH intervals.
  lower <- numeric(length(exceed))
  upper <- rep(1, length(exceed))
  pos <- exceed > 0
  below_b <- exceed < n_perm
  lower[pos] <- stats::qbeta(0.025, exceed[pos], n_perm - exceed[pos] + 1)
  upper[below_b] <- stats::qbeta(0.975, exceed[below_b] + 1, n_perm - exceed[below_b])
  result <- candidates %>%
    dplyr::mutate(observed_null_score_raw = observed, null_mean = expected,
      null_sd = null_sd, null_z = ifelse(null_sd > 0, (observed - expected) / null_sd, NA_real_),
      null_exceedances = as.integer(exceed), null_permutations = n_perm,
      empirical_p_right = empirical_p, empirical_fdr_right = bh,
      mc_tail_probability_lower_95 = lower, mc_tail_probability_upper_95 = upper,
      prefix_permutations = prefix_b, prefix_exceedances = as.integer(prefix_exceed),
      prefix_empirical_p_right = prefix_p, prefix_empirical_fdr_right = prefix_bh,
      bh_family_size = m, null_background = TARGET_NULL_BACKGROUND,
      null_background_size = n_bg,
      null_note = "One-sided confidence-weighted tier and gene-level program-membership score under uniform gene-label permutation") %>%
    dplyr::arrange(empirical_p_right, rank, mirna_key)
  n_pass <- sum(bh <= cutoff)
  attr(result, "resolution") <- tibble::tibble(
    test_scope = scope, n_ranked = nrow(score_tbl), n_tested = nrow(candidates),
    n_ranked_tested = sum(!is.na(candidates$rank)), bh_family_size = m,
    minimum_targets_in_background = MIN_TARGETS_IN_GENE_UNIVERSE,
    background = TARGET_NULL_BACKGROUND, background_definition = definition,
    n_background = n_bg, n_nonzero_background_scores = n_active,
    null_statistic = "Sum over targets of confidence times (pathway weight * tier contribution + half coherence weight * log1p(gene program count))",
    randomization = "Uniform shared gene-label permutations; fixed weighted network; no gene-degree stratification",
    null_moments = "Exact finite-population mean and standard deviation",
    seed = SEED_MATCHED_NULL, permutations = n_perm, min_attainable_p = p_floor,
    bh_method = "Benjamini-Hochberg", bh_cutoff = cutoff, bh_rank1_p_threshold = cutoff / m,
    first_bh_rank_reachable_at_p_floor = if (p_floor <= cutoff) ceiling(m * p_floor / cutoff) else NA_real_,
    n_at_p_floor = sum(exceed == 0), minimum_observed_p = min(empirical_p),
    minimum_observed_bh = min(bh), n_passing_bh = n_pass,
    n_ranked_passing_bh = sum(bh <= cutoff & !is.na(candidates$rank)),
    largest_passing_p = if (n_pass) max(empirical_p[bh <= cutoff]) else NA_real_,
    prefix_permutations = prefix_b, prefix_p_floor = 1 / (1 + prefix_b),
    prefix_n_at_p_floor = sum(prefix_exceed == 0), prefix_n_passing_bh = sum(prefix_bh <= cutoff),
    passing_both = sum(bh <= cutoff & prefix_bh <= cutoff),
    passing_only_full = sum(bh <= cutoff & prefix_bh > cutoff),
    passing_only_prefix = sum(bh > cutoff & prefix_bh <= cutoff),
    elapsed_seconds = unname(proc.time()[["elapsed"]] - started))
  result
}
