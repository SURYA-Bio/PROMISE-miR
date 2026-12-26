# Diagnostic only. All three reference orders and the two one-factor refits
# share the original eligible miRNAs. No new claims of specificity are made.
cmp_order <- function(x, keys) {
  if (length(keys) != length(x) || anyNA(keys) || anyDuplicated(keys) || any(!is.finite(x)))
    stop("Invalid comparison metric or nonunique miRNA identifiers.")
  order(order(-x, keys, method = "radix"))
}

cmp_statistics <- function(counts, keys) {
  N <- counts$N
  K <- counts$K
  n <- counts$n
  k <- counts$k
  if (N < 1L || K < 0L || K > N || length(n) != length(k) ||
      any(n < 0 | n > N | k < 0 | k > pmin(n, K) | n-k > N-K))
    stop("Inconsistent target counts for enrichment.")
  # P(X >= k), calculated on the log scale to preserve very small tails.
  # Used for ordering only. The original eligibility rule depends on the data.
  strength <- -stats::phyper(k - 1L, K, N - K, n, lower.tail = FALSE, log.p = TRUE) / log(10)
  data.frame(measured_targets = n, up_targets = k, minus_log10_enrichment_tail = strength,
             count_rank = cmp_order(k, keys), enrichment_rank = cmp_order(strength, keys))
}

# rb_fit reconstructs ordinary gene tiers, retaining any expression/pathway
# evidence independently earned by a TF. Its separate regulator term is fixed.
cmp_without_tf <- function(s) {
  e <- s$env
  genes <- e$tf_genes
  tiers <- e$tf_tiers
  weights <- e$tf_weights
  on.exit({
    e$tf_genes <- genes
    e$tf_tiers <- tiers
    e$tf_weights <- weights
  })
  e$tf_genes <- character()
  e$tf_tiers <- e$tf_weights <- numeric()
  rb_fit(s)
}

# Reuse the same ablation function as module 34. Only the additive support
# term is removed for panel F; interaction-level confidence is preserved.
cmp_ablations <- function(s, baseline, root) {
  e <- s$env
  sys.source(file.path(root, "R", "07_ranking_helpers.R"), envir = e)
  weights <- list(pathway = e$W_PATHWAY, coherence = e$W_COHERENCE,
                  validated = e$W_VALIDATED, regulator = e$W_REGULATOR,
                  protective = e$W_PROTECTIVE, promiscuity = e$W_PROMISCUITY,
                  expression = e$W_EXPRESSION_LOSS_EFFECTIVE)
  tab <- e$score_component_ablation(baseline, weights, 25L)$ranks
  extract <- function(name) {
    z <- tab[tab$removed_component == name, ]
    i <- match(s$ref$mirna_key, z$mirna_key)
    if (anyNA(i) || anyDuplicated(z$mirna_key) || any(z$full_rank[i] != s$ref$rank))
      stop("Inconsistent component ablation for ", name)
    z[i, ]
  }
  list(support = extract("validated_bonus"), expression = extract("expression"))
}

cmp_overlap <- function(ranks, ks) {
  rows <- list()
  for (reference in c("primary_rank", "mrna_only_rank")) {
    for (metric in c("up_targets", "minus_log10_enrichment_tail")) {
      ref <- data.frame(mirna_key = ranks$mirna_key, rank = ranks[[reference]])
      method <- if (metric == "up_targets") "Target count" else "Enrichment"
      for (k in ks) {
        v <- rb_overlap(ref, ranks[[metric]], k)
        rows[[length(rows) + 1L]] <- data.frame(
          reference = reference, method = method, v, shared_fraction = v$overlap / k)
      }
    }
  }
  dplyr::bind_rows(rows)
}

cmp_analyse <- function(s, root) {
  a <- s$ref
  e <- s$env
  baseline <- rb_fit(s)
  checks <- rb_check(a, baseline)
  message("Verified all ", nrow(a), " ranks. Rebuilding tiers without TF promotion.")
  counts <- cmp_counts(s)
  stat <- cmp_statistics(counts, a$mirna_key)
  tf <- cmp_without_tf(s)
  if (anyDuplicated(tf$mirna_key) || !setequal(a$mirna_key, tf$mirna_key))
    stop("TF sensitivity changed candidate membership.")
  tf <- tf[match(a$mirna_key, tf$mirna_key), ]
  ab <- cmp_ablations(s, baseline, root)
  ranks <- data.frame(
    mirna = a$mirna, mirna_key = a$mirna_key, primary_rank = a$rank,
    mrna_only_rank = ab$expression$ablated_rank, stat,
    no_tf_promotion_rank = tf$rank, no_support_bonus_rank = ab$support$ablated_rank,
    tf_rank_change = tf$rank - a$rank, support_rank_change = ab$support$ablated_rank - a$rank,
    primary_score = a$integrated_priority_score,
    no_tf_promotion_score = tf$integrated_priority_score,
    no_support_bonus_score = ab$support$ablated_priority_score,
    raw_target_sum = a$program_opposition_raw, raw_target_sum_no_tf = tf$program_opposition_raw)
  ks <- sort(unique(pmin(nrow(a), c(10L, 25L, 50L, 100L))))
  support <- data.frame(mirna_key = a$mirna_key, rank = ranks$no_support_bonus_rank,
                        integrated_priority_score = ranks$no_support_bonus_score)
  sens <- dplyr::bind_rows(rb_scenario(a, tf, "no_tf_promotion", ks)$summary,
                           rb_scenario(a, support, "no_support_bonus", ks)$summary)
  meta <- data.frame(run_id = s$run, ranked = nrow(a), background_genes = counts$N,
                     up_genes = counts$K, expression_weight = e$W_EXPRESSION_LOSS_EFFECTIVE,
                     support_weight = e$W_VALIDATED, regulator_bonus = e$W_REGULATOR,
                     promoted_tfs = paste(sort(e$tf_genes), collapse = ";"))
  list(dataset_summary = meta, ranks = ranks, overlap = cmp_overlap(ranks, ks),
       sensitivity = sens, baseline_verification = checks,
       input_checksums = data.frame(role = names(s$paths), filename = basename(s$paths),
                                    sha256 = vapply(s$paths, rb_sha, character(1)), row.names = NULL))
}
