# Run with Rscript tests/ranking_diagnostics_regressions.R.
# These fixtures exercise the release regressions without executing the pipeline.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg[[1]]))))
suppressPackageStartupMessages(library(dplyr))
source(file.path(root, "R", "03_helpers.R"))
source(file.path(root, "R", "07_ranking_helpers.R"))

# Load the real canonical score without triggering the target-table module.
tier_expressions <- parse(file.path(root, "R", "06_scoring_core.R"))
score_definition <- Filter(function(x) {
  is.call(x) && identical(x[[1L]], as.name("<-")) &&
    identical(x[[2L]], as.name("apply_promise_score_model"))
}, as.list(tier_expressions))
stopifnot(length(score_definition) == 1L)
eval(score_definition[[1L]])

main <- tibble::tibble(mirna_key = c("a", "b", "c"), mirna = c("A", "B", "C"))
scenarios <- paste0("subset_", 1:6)
resources <- dplyr::bind_rows(lapply(seq_along(scenarios), function(i) {
  keys <- c(main$mirna_key, paste0("extra_", seq_len(1263)))
  if (i == 6L) keys <- c(setdiff(keys, c("a", "c")), "a")
  tibble::tibble(mirna_key = keys, mirna = toupper(keys), subset_rank = seq_along(keys),
                 n_targets = 10L, resource_subset = scenarios[i])
}))
summary <- summarise_resource_sensitivity(
  resource_rank_grid(main, resources), top_k_ref = main$mirna_key,
  top_k = 10L, robust_frequency = 0.7, moderate_frequency = 0.4
)
row_a <- summary[summary$mirna_key == "a", ]
row_b <- summary[summary$mirna_key == "b", ]
row_c <- summary[summary$mirna_key == "c", ]
stopifnot(
  row_a$topk_frequency == 5 / 6,
  row_a$worst_observed_subset_rank == 1265L,
  row_a$worst_observed_rank_subsets == "subset_6",
  row_a$resource_dependency_flag == "top_k_in_most_scored_subsets",
  row_b$resource_dependency_flag == "top_k_in_all_scored_subsets",
  row_c$n_subsets_absent == 1L,
  row_c$absent_subsets == "subset_6",
  row_c$worst_observed_subset_rank == 3L
)

raw <- tibble::tibble(
  mirna_key = c("a", "b", "c"), mirna = c("A", "B", "C"),
  program_opposition_raw = c(3, 2, 1), mechanistic_depth_raw = c(0, 1, 1),
  mechanistic_breadth_raw = c(1, 0, 0), validated_bonus_raw = c(0, 1, 0),
  protective_penalty_raw = c(0, 0, 1), promiscuity_raw = c(0, 0, 0),
  regulator_targeting_adjusted = c(0, 0, 0), mirna_loss_score_0_1 = c(0, 0, 1)
)
weights <- list(pathway = 1, coherence = 0, validated = 0, regulator = 0,
                protective = 0, promiscuity = 0, expression = 0.8)
full <- apply_promise_score_model(raw, weights)
full <- full[order(-full$integrated_priority_score), ]
full$rank <- seq_len(nrow(full))
ablations <- score_component_ablation(full, weights, top_k = 1L)
without_loss <- ablations$ranks[ablations$ranks$removed_component == "expression", ]
without_coherence <- ablations$ranks[ablations$ranks$removed_component == "depth", ]
stopifnot(
  nrow(ablations$ranks) == 8L * nrow(full),
  all(table(ablations$ranks$mirna_key) == 8L),
  without_loss$mirna_key[which.min(without_loss$ablated_rank)] == "a",
  without_loss$mirna_key[which.min(without_loss$full_rank)] == "c",
  all(without_coherence$rank_change == 0L),
  all(ablations$summary$n_candidates == 3L),
  ablations$summary$top_k_overlap_n[ablations$summary$removed_component == "expression"] == 0L
)
cat("Ranking diagnostics regression checks passed.\n")
