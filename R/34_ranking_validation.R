# =============================================================================
# Part 3 | Robustness of the ranking.
#
# Does one score component dominate? Is the order stable when the weights are
# perturbed? Does each miRNA's program targeting exceed a target-count-matched
# random null (and pass its FDR gate)? Does the order depend on one target
# database? None of these modules changes the main score.
# =============================================================================
log_event("Ranking robustness modules started.")

set.seed(MIRNA_STAT_SEED)

# ---- Score-component correlation diagnostics --------------------------------

score_component_cols <- c(
  "program_opposition_0_1",
  "mechanistic_depth_0_1",
  "mechanistic_breadth_0_1",
  "validated_bonus_0_1",
  "protective_penalty_0_1",
  "promiscuity_penalty_0_1",
  "mirna_loss_0_1",
  "program_opposition_score_0_1",
  "integrated_priority_score"
)
score_component_cols <- score_component_cols[score_component_cols %in% colnames(ranked_miRNAs)]

if (isTRUE(RUN_MIRNA_SCORE_COMPONENT_CORRELATION) && length(score_component_cols) >= 3) {
  component_mat <- ranked_miRNAs %>%
    dplyr::select(dplyr::all_of(score_component_cols)) %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ suppressWarnings(as.numeric(.x))))

  component_cor <- suppressWarnings(stats::cor(component_mat, use = "pairwise.complete.obs", method = "spearman"))

  component_cor_long <- as.data.frame(component_cor) %>%
    tibble::rownames_to_column("component_1") %>%
    tidyr::pivot_longer(-component_1, names_to = "component_2", values_to = "spearman_rho")

  save_table(component_cor_long, "score_component_cor")

  p_cor <- ggplot2::ggplot(
    component_cor_long,
    ggplot2::aes(x = component_2, y = component_1, fill = spearman_rho)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-1, 1), name = "Spearman\nrho"
    ) +
    pub_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(
      title = "miRNA score-component correlation",
      subtitle = paste0("Spearman correlations among score components\n",
                        "and the integrated priority score"),
      x = NULL,
      y = NULL
    )

  # Main-text figure (Fig 7) - this
  # collinearity is the reason "Integrated priority" is dropped from
  # the candidate profile figure below.
  save_pub_plot(p_cor, "fig7_cor", width = 8.2, height = 7.2)
}

# ---- Random-weight sensitivity analysis -------------------------------------

run_weight_sensitivity <- function(score_tbl,
                                   n_iter = N_WEIGHT_SENSITIVITY,
                                   sdlog = WEIGHT_SENSITIVITY_SDLOG,
                                   top_k = WEIGHT_SENSITIVITY_TOP_K) {
  required_cols <- c(
    "mirna_key", "mirna", "program_opposition_raw",
    "mechanistic_depth_raw",
    "mechanistic_breadth_raw", "validated_bonus_raw",
    "protective_penalty_raw", "promiscuity_raw",
    "regulator_targeting_adjusted", "mirna_loss_score_0_1"
  )
  missing_cols <- setdiff(required_cols, colnames(score_tbl))
  if (length(missing_cols) > 0L) {
    warning("Skipping random-weight sensitivity; missing columns: ", paste(missing_cols, collapse = ", "))
    return(NULL)
  }
  base_weights <- c(
    pathway = W_PATHWAY, coherence = W_COHERENCE,
    validated = W_VALIDATED, regulator = W_REGULATOR,
    protective = W_PROTECTIVE, promiscuity = W_PROMISCUITY,
    expression = W_EXPRESSION_LOSS_EFFECTIVE
  )
  out_list <- vector("list", n_iter)
  for (i in seq_len(n_iter)) {
    perturbed <- base_weights * stats::rlnorm(length(base_weights), 0, sdlog)
    # Expression remains a convex-combination fraction. Other terms keep their
    # original relative scale rather than being mixed into one flat sum.
    perturbed[["expression"]] <- min(max(perturbed[["expression"]], 0), 1)
    tmp <- apply_promise_score_model(score_tbl, as.list(perturbed)) %>%
      dplyr::arrange(dplyr::desc(integrated_priority_score),
                     dplyr::desc(program_opposition_score_0_1), mirna_key) %>%
      dplyr::mutate(sensitivity_rank = dplyr::row_number(), iteration = i) %>%
      dplyr::select(iteration, mirna_key, mirna,
                    sensitivity_score_raw = integrated_priority_score,
                    sensitivity_rank)
    out_list[[i]] <- tmp
  }
  sensitivity_all <- dplyr::bind_rows(out_list)
  sensitivity_summary <- sensitivity_all %>%
    dplyr::group_by(mirna_key, mirna) %>%
    dplyr::summarise(
      sensitivity_rank_median = stats::median(sensitivity_rank, na.rm = TRUE),
      sensitivity_rank_mean = mean(sensitivity_rank, na.rm = TRUE),
      sensitivity_rank_iqr = stats::IQR(sensitivity_rank, na.rm = TRUE),
      sensitivity_rank_min = min(sensitivity_rank, na.rm = TRUE),
      sensitivity_rank_max = max(sensitivity_rank, na.rm = TRUE),
      sensitivity_top10_frequency = mean(sensitivity_rank <= top_k, na.rm = TRUE),
      sensitivity_top25_frequency = mean(
        sensitivity_rank <= min(25L, dplyr::n_distinct(score_tbl$mirna_key)),
        na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::arrange(sensitivity_rank_median,
                   dplyr::desc(sensitivity_top10_frequency), mirna_key)
  list(all = sensitivity_all, summary = sensitivity_summary)
}

weight_sensitivity <- NULL
if (isTRUE(RUN_MIRNA_WEIGHT_SENSITIVITY) && nrow(ranked_miRNAs) >= 5) {
  cat("Running random-weight sensitivity for miRNA ranking...\n")
  set.seed(SEED_WEIGHT_SENSITIVITY)   # module-specific seed stream
  weight_sensitivity <- run_weight_sensitivity(
    ranked_miRNAs,
    n_iter = N_WEIGHT_SENSITIVITY,
    sdlog = WEIGHT_SENSITIVITY_SDLOG,
    top_k = WEIGHT_SENSITIVITY_TOP_K
  )

  if (!is.null(weight_sensitivity)) {
    save_table(weight_sensitivity$summary, "weight_sens_summary")

    # Full iteration output can be large; save only when needed for auditability.
    save_table(
      weight_sensitivity$all %>%
        dplyr::filter(sensitivity_rank <= max(WEIGHT_SENSITIVITY_REPORT_TOP_N, WEIGHT_SENSITIVITY_TOP_K)),
      "weight_sens_top_iter"
    )

    ranked_miRNAs <- ranked_miRNAs %>%
      dplyr::left_join(weight_sensitivity$summary, by = c("mirna_key", "mirna"))

    stability_plot <- ranked_miRNAs %>%
      dplyr::arrange(rank) %>%
      dplyr::slice_head(n = min(WEIGHT_SENSITIVITY_REPORT_TOP_N, nrow(.))) %>%
      dplyr::mutate(mirna_label = forcats::fct_reorder(mirna, sensitivity_top10_frequency))

    p_weight <- ggplot2::ggplot(
      stability_plot,
      ggplot2::aes(x = sensitivity_top10_frequency, y = mirna_label)
    ) +
      ggplot2::geom_col(fill = "#0072B2", alpha = 0.85) +
      ggplot2::scale_x_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
      pub_theme() +
      ggplot2::labs(
        title = "miRNA rank stability under random score-weight perturbation",
        subtitle = paste0(N_WEIGHT_SENSITIVITY, " perturbations around the primary manuscript weights"),
        x = paste0("Frequency ranked in top ", WEIGHT_SENSITIVITY_TOP_K),
        y = NULL
      )

    save_pub_plot(p_weight, "figs_weight", width = 8.5, height = 7.2)
    cat("Random-weight sensitivity completed.\n\n")
  }
}

# ---- Score-component ablation ------------------------------------------------

component_ablation <- score_component_ablation(
  ranked_miRNAs,
  weights = list(
    pathway = W_PATHWAY, coherence = W_COHERENCE, validated = W_VALIDATED,
    regulator = W_REGULATOR, protective = W_PROTECTIVE,
    promiscuity = W_PROMISCUITY, expression = W_EXPRESSION_LOSS_EFFECTIVE
  ),
  top_k = TOP_N_CANDIDATES
)
save_table(component_ablation$summary, "component_ablation_summary")
save_table(component_ablation$ranks, "component_ablation_ranks")

# ---- Matched target-set null model ------------------------------------------
run_matched_target_null <- function(score_tbl, n_perm = N_TARGET_NULL_PERMUTATIONS,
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

  # ---- target-degree strata ---------------------------------------------------
  # A gene's chance of appearing in any miRNA's target list grows with the
  # number of miRNAs that target it. Degree is taken from the whole gated
  # network (every miRNA, not only the tested family), so it describes how
  # targetable each gene is rather than anything about the candidates.
  gene_pos_all <- match(pairs$target, background)
  degree <- if (identical(TARGET_NULL_DEGREE_TYPE, "weighted")) {
    out <- numeric(n_bg)
    agg <- rowsum(pairs$conf_weight, gene_pos_all)
    out[as.integer(rownames(agg))] <- agg[, 1]
    out
  } else {
    as.numeric(tabulate(gene_pos_all, nbins = n_bg))
  }
  n_bins_requested <- as.integer(TARGET_NULL_DEGREE_BINS)
  n_bins <- max(1L, min(n_bins_requested, n_bg %/% as.integer(TARGET_NULL_MIN_BIN_GENES)))
  if (n_bins < n_bins_requested) {
    log_event(paste0("Matched-target null: ", n_bg, " background genes support only ", n_bins,
                     " degree bin(s) of at least ", TARGET_NULL_MIN_BIN_GENES,
                     " genes (", n_bins_requested, " requested)."), level = "WARNING")
  }
  # Equal-size bins on degree rank. The background is sorted by gene symbol,
  # so ties are broken alphabetically and the binning is deterministic.
  gene_bin <- if (n_bins == 1L) {
    rep(1L, n_bg)
  } else {
    as.integer(floor((rank(degree, ties.method = "first") - 1) * n_bins / n_bg)) + 1L
  }
  degree_bins <- tibble::tibble(gene_key = background, degree = degree, bin = gene_bin,
                                score = scores) %>%
    dplyr::group_by(bin) %>%
    dplyr::summarise(n_genes = dplyr::n(), degree_min = min(degree), degree_max = max(degree),
                     n_nonzero_scores = sum(score != 0), fraction_nonzero = mean(score != 0),
                     mean_score = mean(score), .groups = "drop") %>%
    dplyr::mutate(degree_type = TARGET_NULL_DEGREE_TYPE)

  pairs <- pairs[pairs$mirna_key %in% candidates$mirna_key, ]
  candidate_index <- match(pairs$mirna_key, candidates$mirna_key)
  target_weights <- Matrix::sparseMatrix(
    i = candidate_index, j = match(pairs$target, background),
    x = pairs$conf_weight, dims = c(nrow(candidates), n_bg))
  observed <- as.numeric(target_weights %*% scores)

  # Exact moments of a weighted sum when gene labels are permuted without
  # replacement inside each bin. Within bin b, with n_b genes (zero weights for
  # the candidate's nontarget genes included):
  #   mean = mean(s_b) * sum(w_b)
  #   var  = var(s_b)  * (sum(w_b^2) - sum(w_b)^2 / n_b)
  # Bins are independent, so both add up. One bin gives the uniform null.
  stratified_moments <- function(bin) {
    k <- max(bin)
    n_b <- tabulate(bin, nbins = k)
    s_mean <- as.numeric(rowsum(scores, bin, reorder = TRUE)) / n_b
    s_dev2 <- as.numeric(rowsum((scores - s_mean[bin])^2, bin, reorder = TRUE))
    s_var <- ifelse(n_b > 1L, s_dev2 / pmax(n_b - 1L, 1L), 0)
    indicator <- Matrix::sparseMatrix(i = seq_len(n_bg), j = bin, x = 1, dims = c(n_bg, k))
    w_sum <- as.matrix(target_weights %*% indicator)
    w_sq <- as.matrix((target_weights^2) %*% indicator)
    centred <- pmax(w_sq - sweep(w_sum^2, 2, n_b, "/"), 0)   # keeps the matrix shape
    list(mean = as.numeric(w_sum %*% s_mean), sd = sqrt(as.numeric(centred %*% s_var)))
  }
  gate_moments <- stratified_moments(gene_bin)
  expected <- gate_moments$mean
  null_sd <- gate_moments$sd
  uniform_moments <- if (n_bins == 1L) gate_moments else stratified_moments(rep(1L, n_bg))

  # Each column assigns every bin's nonzero scores to distinct random genes of
  # the same bin, which is a uniform permutation of the score vector within
  # each bin. All miRNAs see the same column, preserving target overlaps and
  # confidence weights. With one bin the random-number stream and the draws
  # are identical to v1.3. Sparse block multiplication bounds working memory.
  set.seed(SEED_MATCHED_NULL)
  bin_genes <- split(seq_len(n_bg), gene_bin)
  bin_nonzero <- lapply(bin_genes, function(g) scores[g][scores[g] != 0])
  nz_bins <- which(lengths(bin_nonzero) > 0L)
  nonzero <- unlist(bin_nonzero[nz_bins], use.names = FALSE)
  n_active <- length(nonzero)
  draw_column <- function() {
    unlist(lapply(nz_bins, function(b) {
      g <- bin_genes[[b]]
      g[sample.int(length(g), length(bin_nonzero[[b]]))]
    }), use.names = FALSE)
  }
  block_size <- max(1L, min(256L, floor(5e5 / max(n_active, nrow(candidates)))))
  exceed <- integer(nrow(candidates))
  prefix_exceed <- exceed
  prefix_b <- min(1000L, n_perm)
  # A relative roundoff allowance counts ties conservatively.
  threshold <- observed - abs(observed) * 1e-12
  log_event(paste("Matched-target null:", nrow(candidates), "tested of", m, "eligible;",
                  n_perm, "fixed draws over", n_bg, "background genes in", n_bins,
                  "target-degree bin(s)."))
  if (n_active) {
    for (first in seq.int(1L, n_perm, by = block_size)) {
      block_n <- min(block_size, n_perm - first + 1L)
      positions <- unlist(lapply(seq_len(block_n), function(j) draw_column()),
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
  null_z <- ifelse(null_sd > 0, (observed - expected) / null_sd, NA_real_)
  null_z_uniform <- ifelse(uniform_moments$sd > 0,
                           (observed - uniform_moments$mean) / uniform_moments$sd, NA_real_)
  result <- candidates %>%
    dplyr::mutate(observed_null_score_raw = observed, null_mean = expected,
      null_sd = null_sd, null_z = null_z,
      null_mean_uniform = uniform_moments$mean, null_sd_uniform = uniform_moments$sd,
      null_z_uniform = null_z_uniform, null_degree_bins = n_bins,
      null_exceedances = as.integer(exceed), null_permutations = n_perm,
      empirical_p_right = empirical_p, empirical_fdr_right = bh,
      mc_tail_probability_lower_95 = lower, mc_tail_probability_upper_95 = upper,
      prefix_permutations = prefix_b, prefix_exceedances = as.integer(prefix_exceed),
      prefix_empirical_p_right = prefix_p, prefix_empirical_fdr_right = prefix_bh,
      bh_family_size = m, null_background = TARGET_NULL_BACKGROUND,
      null_background_size = n_bg,
      null_note = if (n_bins == 1L) {
        "One-sided confidence-weighted tier and gene-level program-membership score under uniform gene-label permutation"
      } else {
        paste0("One-sided confidence-weighted tier and gene-level program-membership score under gene-label permutation within ",
               n_bins, " target-degree bins; null_z_uniform is the uniform-permutation z for comparison")
      }) %>%
    dplyr::arrange(empirical_p_right, rank, mirna_key)
  n_pass <- sum(bh <= cutoff)
  .q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  # When a miRNA beats every permutation, its true P is below what the budget
  # can show, and BH decisions near the cutoff may change with more draws.
  if (any(exceed == 0L)) {
    log_event(paste0("Matched-target null: ", sum(exceed == 0L), " miRNA(s) exceeded every one of ",
                     n_perm, " permutations, so their P values sit at the floor of ", signif(p_floor, 2),
                     ". BH decisions near the ", cutoff, " cutoff may change with a larger ",
                     "--target-null-permutations."), level = "WARNING")
  }
  attr(result, "resolution") <- tibble::tibble(
    test_scope = scope, n_ranked = nrow(score_tbl), n_tested = nrow(candidates),
    n_ranked_tested = sum(!is.na(candidates$rank)), bh_family_size = m,
    minimum_targets_in_background = MIN_TARGETS_IN_GENE_UNIVERSE,
    background = TARGET_NULL_BACKGROUND, background_definition = definition,
    n_background = n_bg, n_nonzero_background_scores = n_active,
    null_statistic = "Sum over targets of confidence times (pathway weight * tier contribution + half coherence weight * log1p(gene program count))",
    randomization = if (n_bins == 1L) {
      "Uniform shared gene-label permutations; fixed weighted network; no gene-degree stratification"
    } else {
      paste0("Shared gene-label permutations within ", n_bins, " equal-size bins of gene target degree (",
             TARGET_NULL_DEGREE_TYPE, "); fixed weighted network")
    },
    degree_type = TARGET_NULL_DEGREE_TYPE, degree_bins_requested = n_bins_requested,
    degree_bins_used = n_bins, degree_bin_genes_min = min(degree_bins$n_genes),
    degree_bin_genes_max = max(degree_bins$n_genes),
    null_moments = "Exact finite-population mean and standard deviation (within bins)",
    # Calibration diagnostic: most miRNAs are not specific to the program, so
    # a calibrated null should centre their z scores near zero.
    median_null_z = .q(null_z, 0.5), null_z_q25 = .q(null_z, 0.25), null_z_q75 = .q(null_z, 0.75),
    median_null_z_uniform = .q(null_z_uniform, 0.5),
    null_z_uniform_q25 = .q(null_z_uniform, 0.25), null_z_uniform_q75 = .q(null_z_uniform, 0.75),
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
  attr(result, "degree_bins") <- degree_bins
  result
}

# ---- Target-resource sensitivity --------------------------------------------
# Re-rank miRNAs on interaction subsets drawn from the merged target database.
# Large rank changes describe dependence on the chosen evidence subset.
#
# Reuses the already-computed gene_weight (DEG) and pathway_weight (GSEA),
# rebuilding only the miRNA-target overlap per subset, so it is internally
# consistent with the main score.

target_resource_sensitivity <- NULL
# score_mirnas() reproduces the main score for the full target table and is
# used to rerank target subsets. The matched-target null has its own statistic.
# scoring_function_selfcheck.csv confirms the reproduction on every run.
# score_mirnas is defined in 06_scoring_core.R for both primary and sensitivity fits.

# Sanity check: the canonical function must reproduce the main ranking.
score_function_check <- tryCatch({
  .chk <- score_mirnas(mt_universe, label = "check", total_target_tbl = mt)
  if (is.null(.chk) || anyDuplicated(.chk$mirna_key) ||
      anyDuplicated(ranked_miRNAs$mirna_key) ||
      !setequal(.chk$mirna_key, ranked_miRNAs$mirna_key)) {
    stop("Canonical score self-check failed: candidate universes differ.")
  }
  .cmp <- ranked_miRNAs %>%
    dplyr::select(mirna_key, main_score = integrated_priority_score) %>%
    dplyr::inner_join(
      .chk %>% dplyr::select(mirna_key, fn_score = integrated_priority_score),
      by = "mirna_key"
    )
  rho <- suppressWarnings(stats::cor(.cmp$main_score, .cmp$fn_score,
                                     method = "spearman", use = "pairwise.complete.obs"))
  max_abs_difference <- max(abs(.cmp$main_score - .cmp$fn_score), na.rm = TRUE)
  exact_within_tolerance <- is.finite(max_abs_difference) && max_abs_difference <= 1e-12
  cat("score_mirnas() vs main ranking: n =", nrow(.cmp),
      "| Spearman rho =", round(rho, 4),
      "| max absolute difference =", format(max_abs_difference, scientific = TRUE), "\n")
  if (!isTRUE(exact_within_tolerance)) {
    stop("Canonical score self-check failed: the main and reconstructed scores differ.")
  }
  tibble::tibble(n_compared = nrow(.cmp), spearman_rho = rho,
                 max_abs_difference = max_abs_difference,
                 exact_within_tolerance = exact_within_tolerance)
}, error = function(e) {
  stop("score_mirnas() self-check failed: ", e$message, call. = FALSE)
})

if (!is.null(score_function_check)) {
  save_table(score_function_check, "score_selfcheck")
}

# The canonical scorer is defined before the null executes; this prevents an order-dependent clean-run failure.
matched_target_null <- NULL
if (
  isTRUE(RUN_MIRNA_MATCHED_TARGET_NULL) &&
  nrow(ranked_miRNAs) > 0L
) {
  
  cat(
    "Running degree-matched random gene-label null model...\n"
  )
  
  matched_target_null <- run_matched_target_null(
    score_tbl = ranked_miRNAs,
    n_perm = N_TARGET_NULL_PERMUTATIONS,
    top_n = TARGET_NULL_TOP_N_MIRNAS
  )
  
  if (
    !is.null(matched_target_null) &&
    nrow(matched_target_null) > 0
  ) {
    
    save_table(matched_target_null, "null_model")
    save_table(attr(matched_target_null, "resolution"), "null_resolution")
    save_table(attr(matched_target_null, "degree_bins"), "null_degree_bins")

    # Show every miRNA that passes, then the next best by null P, up to
    # NULL_PLOT_TOP_N bars in total. Bars are coloured by pass/fail and
    # labelled with their BH FDR.
    n_show <- max(sum(matched_target_null$empirical_fdr_right <= PRIMARY_NULL_FDR, na.rm = TRUE),
                  NULL_PLOT_TOP_N)

    # Short key-results table of the same miRNAs as the figure, with their
    # place in the coverage ranking. The full table stays in null_model.
    null_top <- matched_target_null %>%
      dplyr::filter(is.finite(null_z)) %>%
      dplyr::arrange(empirical_p_right, dplyr::desc(null_z), mirna_key) %>%
      dplyr::slice_head(n = n_show) %>%
      dplyr::left_join(
        dplyr::select(ranked_miRNAs, mirna_key,
                      dplyr::any_of(c("integrated_priority_score", "expression_status"))),
        by = "mirna_key") %>%
      dplyr::transmute(
        null_rank = dplyr::row_number(), mirna, mirna_key,
        coverage_rank = rank,
        dplyr::across(dplyr::any_of("integrated_priority_score")),
        n_targets_in_background = null_n_targets,
        null_z, null_z_uniform,
        permutation_p = empirical_p_right,
        permutation_p_lower_95 = mc_tail_probability_lower_95,
        permutation_p_upper_95 = mc_tail_probability_upper_95,
        specificity_q = empirical_fdr_right,
        is_program_specific = empirical_fdr_right <= PRIMARY_NULL_FDR,
        dplyr::across(dplyr::any_of("expression_status")))
    save_table(null_top, "null_top")
    null_plot <- matched_target_null %>%
      dplyr::filter(is.finite(null_z)) %>%
      dplyr::mutate(passes = empirical_fdr_right <= PRIMARY_NULL_FDR) %>%
      dplyr::arrange(empirical_p_right, dplyr::desc(null_z), mirna_key) %>%
      dplyr::slice_head(n = n_show) %>%
      # Bars follow the permutation P (the basis of the FDR), most significant
      # at the top; z can disagree slightly because the null tail is heavy.
      dplyr::mutate(mirna_label = factor(mirna, levels = rev(unique(mirna))),
                    fdr_label = sprintf("q %.2f", empirical_fdr_right))

    if (nrow(null_plot) > 0) {
      .res_plot <- attr(matched_target_null, "resolution")
      p_null <- ggplot2::ggplot(null_plot,
                                ggplot2::aes(x = null_z, y = mirna_label, fill = passes)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
        ggplot2::geom_col(alpha = 0.9) +
        ggplot2::geom_text(ggplot2::aes(label = fdr_label), hjust = -0.1, size = 2.7) +
        ggplot2::scale_fill_manual(
          values = c(`TRUE` = "#009E73", `FALSE` = "grey70"),
          labels = c(`TRUE` = paste0("specific (q <= ", PRIMARY_NULL_FDR, ")"),
                     `FALSE` = "no more specific than chance"),
          name = NULL, drop = FALSE) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.18))) +
        pub_theme() +
        ggplot2::theme(legend.position = "top") +
        ggplot2::labs(
          title = "Targeting specificity relative to chance",
          subtitle = paste0(
            .res_plot$n_passing_bh, " of ", .res_plot$bh_family_size,
            " miRNAs target the program more than a random\n",
            "miRNA whose genes are equally targetable (q <= ", .res_plot$bh_cutoff, "; ",
            .res_plot$degree_bins_used, " degree bins,\n",
            format(.res_plot$permutations, big.mark = ","), " permutations). q is the BH-adjusted P of this\n",
            "permutation test, not the miRNA differential-expression FDR."),
          caption = "Bars ordered by permutation P.",
          x = "Degree-matched null z-score", y = NULL)

      save_pub_plot(p_null, "figs_null", width = 7.5,
                    height = max(4.5, 0.18 * nrow(null_plot) + 1.8))
    }
    
    .res <- attr(matched_target_null, "resolution")
    cat(
      "Degree-matched null completed: median z ", round(.res$median_null_z, 2),
      " (uniform null: ", round(.res$median_null_z_uniform, 2), "); ",
      .res$n_passing_bh, " of ", .res$bh_family_size, " pass BH <= ", .res$bh_cutoff, ".\n\n",
      sep = ""
    )
  }
}                  
                            



rankings <- qualify_primary_ranking(ranked_miRNAs, matched_target_null, PRIMARY_NULL_FDR,
                                    full_family_test = TARGET_NULL_SCORE_ALL_MIRNAS,
                                    require_null = PRIMARY_REQUIRES_NULL_FDR)
ranked_miRNAs_unfiltered <- rankings$exploratory
ranked_miRNAs <- rankings$primary
PRIMARY_RANKING_BASIS <- rankings$basis
N_PASSING_NULL_FDR <- rankings$n_passing
save_table(ranked_miRNAs_unfiltered, "ranking_unfiltered")
log_event(paste0("Primary ranking: ", PRIMARY_RANKING_BASIS, ". ",
                 nrow(ranked_miRNAs), " of ", nrow(ranked_miRNAs_unfiltered),
                 " scored miRNAs ranked; ",
                 if (is.na(N_PASSING_NULL_FDR)) "matched-null FDR not available" else
                   paste0(N_PASSING_NULL_FDR, " pass matched-null FDR <= ", PRIMARY_NULL_FDR,
                          " (column is_program_specific)"),
                 if (isTRUE(PRIMARY_REQUIRES_NULL_FDR)) "; only those are kept." else
                   "; the null annotates the ranking and does not filter it."))
if (nrow(ranked_miRNAs) == 0L) {
  PROMISE_SKIP_MODULES <- union(PROMISE_SKIP_MODULES, "36_ranking_figures.R")
  log_event("No primary candidates. Candidate figures are skipped.")
}

if (isTRUE(RUN_TARGET_RESOURCE_SENSITIVITY) && nrow(ranked_miRNAs) > 0L) {

  cat("Running target-resource sensitivity (database-subset re-ranking)...\n")

  # Subset definitions.
  # TargetScan is not used, so targetscan_only would be empty and
  # drop_targetscan would be an exact duplicate of all_combined. Including
  # them inflated the denominator and made candidates look less stable than
  # they are. The evidence-class subsets below are more informative anyway.
  # Each scenario keeps the interactions supported by that source or evidence
  # class and scores them with the merged weights; "mirdb_supported" is the
  # miRDB-supported subset, not a pure miRDB-only score.
  resource_subsets <- list(
    all_combined           = function(d) d,
    mirtarbase_supported   = function(d) dplyr::filter(d, in_mirtarbase),
    mirdb_supported        = function(d) dplyr::filter(d, in_mirdb),
    site_specific          = function(d) dplyr::filter(d, is_site_specific),
    reporter_supported     = function(d) dplyr::filter(d, is_reporter_supported),
    expression_protein_supported = function(d) dplyr::filter(d, is_expression_protein_supported),
    physical_binding_supported = function(d) dplyr::filter(d, is_binding_supported),
    functional_assay_supported = function(d) dplyr::filter(d, is_validated),
    no_functional_assay    = function(d) dplyr::filter(d, !is_validated)
  )

  # Score every database subset with the SAME model as the main ranking
  # (score_mirnas), instead of the old simplified gene-score approximation.
  score_one_subset <- function(subset_fun, label) {
    sub_mt_full <- subset_fun(mt)
    sub_mt <- sub_mt_full %>%
      dplyr::filter(target %in% target_gate_universe)
    # Same measured-miRNA restriction as the main ranking.
    if (REQUIRE_MIRNA_MEASURED_FOR_RANKING) {
      sub_mt <- sub_mt %>% dplyr::filter(mirna_key %in% mirna_de$mirna_key)
    }
    sc <- score_mirnas(sub_mt, label = label, total_target_tbl = sub_mt_full)
    if (is.null(sc) || nrow(sc) == 0) return(NULL)
    sc %>%
      dplyr::arrange(dplyr::desc(integrated_priority_score),
                     dplyr::desc(program_opposition_score_0_1),
                     dplyr::desc(program_opposition_raw), mirna_key) %>%
      dplyr::mutate(subset_rank = dplyr::row_number()) %>%
      dplyr::transmute(
        mirna_key, mirna,
        subset_score = integrated_priority_score,
        n_targets = n_targets_universe, subset_rank,
        resource_subset = label
      )
  }

  resource_results <- purrr::imap_dfr(resource_subsets, function(f, nm) score_one_subset(f, nm))

  if (!is.null(resource_results) && nrow(resource_results) > 0) {
    top_k_ref <- ranked_miRNAs %>%
      dplyr::arrange(rank) %>%
      dplyr::slice_head(n = TARGET_RESOURCE_TOP_K) %>%
      dplyr::pull(mirna_key)

    # Every main candidate in every scenario that could be scored; see
    # resource_rank_grid() for how absent candidates are ranked.
    .not_scored <- setdiff(names(resource_subsets), unique(resource_results$resource_subset))
    if (length(.not_scored) > 0) {
      log_event(paste0("Target-resource scenarios that yielded no ranking: ",
                       paste(.not_scored, collapse = ", ")),
                level = "WARNING")
    }
    resource_grid <- resource_rank_grid(ranked_miRNAs, resource_results)
    .n_scenarios_scored <- dplyr::n_distinct(resource_results$resource_subset)

    target_resource_sensitivity <- summarise_resource_sensitivity(
      resource_grid, top_k_ref, TARGET_RESOURCE_TOP_K,
      CLI$RESOURCE_ROBUST_FREQUENCY_CUTOFF, CLI$RESOURCE_MODERATE_FREQUENCY_CUTOFF
    )

    resource_detail <- resource_grid %>%
      dplyr::filter(mirna_key %in% top_k_ref) %>%
      dplyr::left_join(
        resource_results %>% dplyr::count(resource_subset, name = "subset_candidate_count"),
        by = "resource_subset", relationship = "many-to-one"
      ) %>%
      dplyr::mutate(
        primary_rank = match(mirna_key, top_k_ref),
        subset_rank = dplyr::if_else(subset_absent, NA_real_, subset_rank)
      ) %>%
      dplyr::select(primary_rank, mirna, mirna_key, resource_subset,
                    subset_candidate_count, subset_rank, subset_absent,
                    n_targets, subset_score) %>%
      dplyr::arrange(primary_rank, resource_subset)

    # Per-subset rank of main top-k, wide, for the supplement.
    resource_wide <- resource_detail %>%
      dplyr::select(mirna_key, mirna, resource_subset, subset_rank) %>%
      tidyr::pivot_wider(names_from = resource_subset, values_from = subset_rank)

    save_table(target_resource_sensitivity, "resource_sens_summary")
    save_table(resource_wide, "resource_sens_wide")
    save_table(resource_detail, "resource_sens_long")

    ranked_miRNAs <- ranked_miRNAs %>%
      dplyr::left_join(
        target_resource_sensitivity %>%
          dplyr::select(mirna_key, median_subset_rank, topk_frequency,
                        rank_iqr_across_subsets, resource_dependency_flag,
                        worst_observed_subset_rank, worst_observed_rank_subsets,
                        n_subsets_absent, absent_subsets),
        by = "mirna_key", relationship = "one-to-one"
      )

    cat("Target-resource sensitivity completed across", .n_scenarios_scored, "of",
        length(resource_subsets), "subsets.\n")
    cat("Candidates ranked in the top k of every scored resource subset:",
        sum(target_resource_sensitivity$resource_dependency_flag == "top_k_in_all_scored_subsets"), "\n\n")
  }
}


cat("Primary ranking basis:", PRIMARY_RANKING_BASIS, "\n")

save_table(ranked_miRNAs, "ranked_mirnas")
save_table(primary_quick_review(ranked_miRNAs, TOP_N_CANDIDATES), "quick_review")

