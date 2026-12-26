# Ranking diagnostics use the score and resource subsets already defined by
# the pipeline. Both functions return tables and leave primary results intact.

score_component_ablation <- function(full_ranking, weights, top_k) {
  stopifnot(nrow(full_ranking) > 0L, !anyDuplicated(full_ranking$mirna_key),
            identical(sort(as.integer(full_ranking$rank)), seq_len(nrow(full_ranking))),
            length(top_k) == 1L, is.finite(top_k), top_k >= 1)
  top_k <- min(as.integer(top_k), nrow(full_ranking))
  weight_components <- c(program_opposition = "pathway", depth = "coherence",
                         breadth = "coherence", validated_bonus = "validated",
                         protective_penalty = "protective",
                         regulator_targeting = "regulator",
                         promiscuity_penalty = "promiscuity",
                         expression = "expression")

  ranks <- lapply(names(weight_components), function(component) {
    variant_weights <- weights
    variant <- full_ranking
    configured_weight <- weights[[weight_components[[component]]]]
    if (component == "depth" || component == "breadth") {
      configured_weight <- configured_weight / 2
      # Zero one input while keeping the other term's coherence weight.
      variant[[paste0("mechanistic_", component, "_raw")]] <- 0
    } else {
      variant_weights[[weight_components[[component]]]] <- 0
    }
    variant <- apply_promise_score_model(variant, variant_weights)
    # A removed program-opposition component cannot resolve score ties.
    variant$opposition_tie_break <- if (component == "program_opposition" &&
                                        configured_weight > 0) 0 else variant$program_opposition_raw
    variant %>%
      dplyr::arrange(dplyr::desc(integrated_priority_score),
                     dplyr::desc(program_opposition_score_0_1),
                     dplyr::desc(opposition_tie_break), mirna_key) %>%
      dplyr::transmute(
        removed_component = component,
        configured_weight = configured_weight,
        mirna_key, mirna,
        full_rank = rank,
        ablated_rank = dplyr::row_number(),
        rank_change = ablated_rank - full_rank,
        ablated_priority_score = integrated_priority_score
      )
  })
  ranks <- dplyr::bind_rows(ranks)
  summary <- ranks %>%
    dplyr::group_by(removed_component, configured_weight) %>%
    dplyr::summarise(
      candidate_universe = "full_scorable_pre_null_gate",
      n_candidates = dplyr::n(), top_k = top_k,
      top_k_overlap_n = sum(full_rank <= top_k & ablated_rank <= top_k),
      top_k_overlap_fraction = top_k_overlap_n / top_k,
      spearman_rank_correlation = if (dplyr::n() > 1L) {
        stats::cor(full_rank, ablated_rank, method = "spearman")
      } else NA_real_,
      median_abs_rank_change = stats::median(abs(rank_change)),
      maximum_abs_rank_change = max(abs(rank_change)),
      .groups = "drop"
    )
  list(ranks = ranks, summary = summary)
}

summarise_resource_sensitivity <- function(resource_grid, top_k_ref, top_k,
                                           robust_frequency, moderate_frequency) {
  resource_grid %>%
    dplyr::group_by(mirna_key, mirna) %>%
    dplyr::summarise(
      n_subsets_scored = sum(!subset_absent),
      n_subsets_total = dplyr::n(),
      n_subsets_absent = sum(subset_absent),
      median_subset_rank = stats::median(subset_rank),
      best_subset_rank = min(subset_rank),
      worst_subset_rank = max(subset_rank),
      rank_iqr_across_subsets = stats::IQR(subset_rank),
      worst_observed_subset_rank = if (n_subsets_scored > 0) {
        max(subset_rank[!subset_absent])
      } else NA_real_,
      worst_observed_rank_subsets = paste(
        resource_subset[which(!subset_absent & subset_rank == worst_observed_subset_rank)],
        collapse = ";"
      ),
      absent_subsets = paste(resource_subset[subset_absent], collapse = ";"),
      topk_frequency = mean(!subset_absent & subset_rank <= top_k),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      in_main_topk = mirna_key %in% top_k_ref,
      resource_dependency_flag = dplyr::case_when(
        !in_main_topk ~ "not_main_topk",
        topk_frequency == 1 ~ "top_k_in_all_scored_subsets",
        topk_frequency >= robust_frequency ~ "top_k_in_most_scored_subsets",
        topk_frequency >= moderate_frequency ~ "top_k_in_some_scored_subsets",
        TRUE ~ "top_k_in_few_scored_subsets"
      )
    ) %>%
    dplyr::arrange(median_subset_rank, mirna_key)
}
