# =============================================================================
# Part 3 | Main miRNA scoring against the activated programs.
# =============================================================================
log_event("Canonical miRNA scoring started.")

cat("Scoring predicted program opposition by miRNAs...\n")

# Expanding target pairs to pathway links is intentional. Duplicates at
# either input's natural key would inflate the pathway-level evidence.
if (anyDuplicated(mt_universe[c("mirna_key", "target")]) ||
    anyDuplicated(active_targetable_long[c("gene_key", "pathway_name")]) ||
    anyDuplicated(suppressed_targetable_long[c("gene_key", "pathway_name")])) {
  stop("Scoring requires unique miRNA–target pairs and gene–pathway links.", call. = FALSE)
}

active_target_hits_all <- mt_universe %>%
  dplyr::inner_join(
    active_targetable_long,
    by = c("target" = "gene_key"), relationship = "many-to-many"
  ) %>%
  dplyr::mutate(
    hit_score = conf_weight * gene_weight_0_1 * pathway_weight_0_1 * layer_weight,
    leading_edge_hit = leading_edge_hit_possible
  )

suppressed_target_hits_all <- mt_universe %>%
  dplyr::inner_join(
    suppressed_targetable_long,
    by = c("target" = "gene_key"), relationship = "many-to-many"
  ) %>%
  dplyr::mutate(
    penalty_score = conf_weight * gene_weight_0_1 * pathway_weight_0_1 * layer_weight
  )

up_target_hits_all <- mt_universe %>%
  dplyr::inner_join(
    gene_weight_up,
    by = c("target" = "gene_key"), relationship = "many-to-one"
  ) %>%
  dplyr::mutate(
    direct_hit_score = conf_weight * gene_weight_0_1
  )

# THE primary program axis. One row per (miRNA, gene) - never per
# (miRNA, pathway, gene) - so a gene cannot be counted once per annotation.
program_opposition_hits_all <- mt_universe %>%
  dplyr::inner_join(
    gene_tier_tbl %>%
      dplyr::select(gene_key, gene_weight_0_1, tier_weight, gene_tier,
                    gene_tier_label, is_leading_edge, n_activated_programs),
    by = c("target" = "gene_key"), relationship = "many-to-one"
  ) %>%
  dplyr::mutate(
    opposition_hit_score = conf_weight * gene_weight_0_1 * tier_weight
  )

# The protective penalty is collapsed the same way, for symmetry.
protective_opposition_hits_all <- mt_universe %>%
  dplyr::inner_join(
    protective_tier_tbl %>%
      dplyr::select(gene_key, gene_weight_0_1, tier_weight),
    by = c("target" = "gene_key"), relationship = "many-to-one"
  ) %>%
  dplyr::mutate(
    protective_hit_score = conf_weight * gene_weight_0_1 * tier_weight
  )

# Per-miRNA pathway detail.
pathway_detail_all <- active_target_hits_all %>%
  dplyr::group_by(mirna_key, mirna, pathway_name, pathway_label) %>%
  dplyr::summarise(
    pathway_target_score_raw = sum(hit_score, na.rm = TRUE),
    n_hit_genes = dplyr::n_distinct(target),
    n_leading_edge_hit_genes = dplyr::n_distinct(target[leading_edge_hit]),
    hit_genes = collapse_values(target[order(-hit_score, target)], n = 40),
    top_gene_contributions = collapse_values(
      paste0(target[order(-hit_score, target)], "=", round(hit_score[order(-hit_score)], 3)),
      n = 15
    ),
    pathway_NES = dplyr::first(NES),
    pathway_FDR = dplyr::first(padj),
    .groups = "drop"
  ) %>%
  dplyr::filter(n_hit_genes > 0)

# ---- regulator-targeting (Step 2) -------------------------------
# A miRNA gets credit for targeting an ACTIVE TF, scaled by that TF's
# influence (activity x regulon-coverage of the up-DEG program) from the
# Part 2 TF-activity analysis. A miRNA can only "reach" a TF if the TF's
# mRNA is an actual target in the merged database (miRNAs bind 3'UTRs),
# so we intersect miRNA targets with active-driver TFs.
#
# regulator_targeting_raw(miRNA) = sum over targeted active TFs of
#     conf_weight(miRNA->TF) * tf_influence_raw(TF)
#
# Produces zero for all miRNAs (harmless) if the TF analysis was skipped.
regulator_hits <- NULL
regulator_hit_long <- NULL
active_tf_tbl <- NULL
if (exists("tf_influence") && !is.null(tf_influence) && nrow(tf_influence) > 0) {
  active_tf_tbl <- tf_influence %>%
    dplyr::filter(is_active_driver %in% TRUE) %>%
    dplyr::transmute(
      target = p3_clean_gene_symbol(tf),
      tf_influence_raw,
      tf_activity_score,
      tf_activity_fdr,
      n_regulon_up_deg,
      regulon_up_fraction,
      regulon_size
    ) %>%
    dplyr::filter(!is.na(target), target != "")

  if (nrow(active_tf_tbl) > 0) {
    regulator_hit_long <- mt_universe %>%
      dplyr::inner_join(active_tf_tbl, by = "target", relationship = "many-to-one") %>%
      dplyr::left_join(
        mirna_target_summary %>%
          dplyr::select(mirna_key, n_targets_universe),
        by = "mirna_key"
      ) %>%
      dplyr::mutate(
        regulator_hit_score_all = conf_weight * tf_influence_raw,
        regulator_hit_score_mirtarbase = dplyr::if_else(
          in_mirtarbase,
          conf_weight * tf_influence_raw,
          0
        ),
        # Regulator-specific specificity adjustment. This prevents broadly
        # targeting miRNAs from winning this component solely because they have
        # very large target catalogs after miRDB integration.
        regulator_hit_score_adjusted = regulator_hit_score_all /
          sqrt(pmax(n_targets_universe, 0) + 1),
        regulator_hit_score_mirtarbase_adjusted = regulator_hit_score_mirtarbase /
          sqrt(pmax(n_targets_universe, 0) + 1)
      )

    regulator_hits <- regulator_hit_long %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        n_active_tf_targets = dplyr::n_distinct(target),
        n_active_tf_targets_mirtarbase = dplyr::n_distinct(target[in_mirtarbase]),
        regulator_targeting_raw = sum(regulator_hit_score_all, na.rm = TRUE),
        regulator_targeting_adjusted = sum(regulator_hit_score_adjusted, na.rm = TRUE),
        regulator_targeting_mirtarbase_raw = sum(regulator_hit_score_mirtarbase, na.rm = TRUE),
        regulator_targeting_mirtarbase_adjusted = sum(
          regulator_hit_score_mirtarbase_adjusted, na.rm = TRUE
        ),
        targeted_active_tfs = collapse_values(
          target[order(-regulator_hit_score_adjusted, target)], n = 20
        ),
        targeted_active_tfs_mirtarbase = collapse_values(
          target[in_mirtarbase][order(-regulator_hit_score_mirtarbase_adjusted[in_mirtarbase])],
          n = 20
        ),
        top_regulon_coverage = max(n_regulon_up_deg, na.rm = TRUE),
        mean_targeted_tf_regulon_fraction = mean(regulon_up_fraction, na.rm = TRUE),
        mirtarbase_supported_tf_fraction =
          n_active_tf_targets_mirtarbase / pmax(n_active_tf_targets, 1),
        .groups = "drop"
      )

    cat("Regulator-targeting: miRNAs targeting >=1 active TF:",
        nrow(regulator_hits), "\n")
    cat("  Active TFs available as miRNA targets:", nrow(active_tf_tbl), "\n")
    cat("  Scoring uses target-count-adjusted all-source evidence;",
        "miRTarBase-only scores are retained as sensitivity results.\n\n")
  }
}


miRNA_scores <- mirna_target_summary %>%
  dplyr::left_join(
    up_target_hits_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        n_up_targets = dplyr::n_distinct(target),
        # RETAINED AS A DIAGNOSTIC ONLY - not a scored axis.
        direct_up_reversal_raw = sum(direct_hit_score, na.rm = TRUE),
        direct_up_hit_genes = collapse_values(target[order(-direct_hit_score, target)], n = 30),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    active_target_hits_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        n_active_pathway_targets = dplyr::n_distinct(target),
        n_cancer_pathways_hit = dplyr::n_distinct(pathway_name),
        # RETAINED AS DIAGNOSTICS ONLY - these are the legacy per-pathway sums,
        # kept so the collapsed and uncollapsed scores can be compared.
        pathway_reversal_raw = sum(hit_score, na.rm = TRUE),
        leading_edge_reversal_raw = sum(hit_score[leading_edge_hit], na.rm = TRUE),
        n_leading_edge_targets = dplyr::n_distinct(target[leading_edge_hit]),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    # THE scored program axis. One contribution per target gene.
    program_opposition_hits_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        program_opposition_raw = sum(opposition_hit_score, na.rm = TRUE),
        n_program_opposition_targets = dplyr::n_distinct(target),
        n_driver_targets = dplyr::n_distinct(target[is_leading_edge]),
        driver_target_fraction =
          dplyr::n_distinct(target[is_leading_edge]) /
          pmax(dplyr::n_distinct(target), 1),
        top_opposition_genes = collapse_values(
          target[order(-opposition_hit_score, target)], n = 30
        ),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    summarise_program_engagement(active_target_hits_all, program_size_table), by = "mirna_key"
  ) %>%
  dplyr::left_join(
    # Assay counts overlap when a target has more than one kind of evidence.
    active_target_hits_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        n_site_specific_active_targets = dplyr::n_distinct(target[is_site_specific]),
        n_direct_validated_active_targets = n_site_specific_active_targets,
        n_reporter_active_targets = dplyr::n_distinct(target[is_reporter_supported]),
        # Reporter-validated or curated site-specific: the Tier A target evidence.
        n_reporter_or_site_active_targets = dplyr::n_distinct(target[is_reporter_supported | is_site_specific]),
        n_expression_protein_active_targets = dplyr::n_distinct(target[is_expression_protein_supported]),
        n_binding_active_targets = dplyr::n_distinct(target[is_binding_supported]),
        n_prediction_active_targets = dplyr::n_distinct(target[is_prediction_supported]),
        n_unclassified_active_targets = dplyr::n_distinct(target[is_unclassified]),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    pathway_detail_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        best_single_pathway_score = max(pathway_target_score_raw, na.rm = TRUE),
        top_targeted_pathway = pathway_name[order(-pathway_target_score_raw, pathway_name)][1],
        top_targeted_pathway_label = pathway_label[order(-pathway_target_score_raw, pathway_name)][1],
        top_targeted_pathways = collapse_values(pathway_label[order(-pathway_target_score_raw, pathway_name)], n = 5),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    protective_opposition_hits_all %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        n_suppressed_pathway_targets = dplyr::n_distinct(target),
        # Collapsed per gene, matching the benefit axis.
        protective_penalty_raw = sum(protective_hit_score, na.rm = TRUE),
        suppressed_hit_genes = collapse_values(target[order(-protective_hit_score, target)], n = 30),
        .groups = "drop"
      ),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    if (!is.null(regulator_hits)) {
      regulator_hits
    } else {
      tibble::tibble(
        mirna_key = character(),
        n_active_tf_targets = integer(),
        n_active_tf_targets_mirtarbase = integer(),
        regulator_targeting_raw = numeric(),
        regulator_targeting_adjusted = numeric(),
        regulator_targeting_mirtarbase_raw = numeric(),
        regulator_targeting_mirtarbase_adjusted = numeric(),
        targeted_active_tfs = character(),
        targeted_active_tfs_mirtarbase = character(),
        top_regulon_coverage = numeric(),
        mean_targeted_tf_regulon_fraction = numeric(),
        mirtarbase_supported_tf_fraction = numeric()
      )
    },
    by = "mirna_key"
  ) %>%
  dplyr::mutate(
    dplyr::across(
      c(
        n_up_targets, direct_up_reversal_raw,
        n_active_pathway_targets, n_cancer_pathways_hit,
        n_site_specific_active_targets, n_direct_validated_active_targets,
        n_reporter_active_targets, n_reporter_or_site_active_targets, n_expression_protein_active_targets,
        n_binding_active_targets, n_prediction_active_targets, n_unclassified_active_targets,
        pathway_reversal_raw, leading_edge_reversal_raw,
        program_opposition_raw, n_program_opposition_targets,
        n_driver_targets, driver_target_fraction,
        n_leading_edge_targets, best_single_pathway_score,
        n_suppressed_pathway_targets, protective_penalty_raw,
        n_active_tf_targets, n_active_tf_targets_mirtarbase,
        regulator_targeting_raw, regulator_targeting_adjusted,
        regulator_targeting_mirtarbase_raw,
        regulator_targeting_mirtarbase_adjusted,
        mean_targeted_tf_regulon_fraction,
        mirtarbase_supported_tf_fraction
      ),
      ~ tidyr::replace_na(.x, 0)
    ),

    # Depth and breadth are two separate terms instead of being
    # multiplied together. This makes each independently inspectable and
    # independently weighted in the sensitivity analysis.
    #
    # Depth: mean fraction of each engaged program targeted.
    # The denominator is the complete measured leading edge (or complete
    # measured pathway membership when no leading edge exists), so candidates
    # cannot make a program appear small merely because few of its genes are targets.
    mechanistic_depth     = dplyr::coalesce(mean_program_depth_fraction, 0),
    mechanistic_depth_raw = mechanistic_depth,
    #
    # Breadth: distinct cancer pathways hit, log-scaled.
    # log1p (not squared) avoids over-rewarding generalist miRNAs relative
    # to specialists that hit fewer pathways deeply.
    # Breadth counts ENGAGED programs, not merely contacted.
    mechanistic_breadth_raw = log1p(dplyr::coalesce(n_programs_engaged, 0L)),

    # Specificity ratio replaces raw target-count promiscuity.
    # A high pathway_target_fraction means targets are concentrated in the
    # activated program rather than scattered across the genome.
    pathway_target_fraction = n_active_pathway_targets / (n_targets_total + 1),
    promiscuity_raw = 1 - scale01(pathway_target_fraction),

    validated_bonus_raw = n_validated_targets / sqrt(n_targets_universe + 1),
    mean_conf_weight = dplyr::coalesce(mean_conf_weight, 1)
  ) %>%
  dplyr::left_join(
    mirna_de %>%
      dplyr::select(
        mirna_key,
        mirna_measured = mirna,
        mirna_baseMean = baseMean,
        group_a_mean_expr,
        group_b_mean_expr,
        passes_abundance,
        mirna_log2FC_group_b_vs_group_a = log2FoldChange_used,
        mirna_pvalue = pvalue,
        mirna_padj = padj,
        mirna_padj_for_score = padj_for_score,
        mirna_loss_raw,
        mirna_loss_score_0_1,
        expression_status
      ),
    by = "mirna_key"
  ) %>%
  dplyr::mutate(
    mirna = dplyr::coalesce(mirna_measured, mirna),
    mirna_loss_raw = dplyr::coalesce(mirna_loss_raw, 0),
    mirna_loss_score_0_1 = dplyr::coalesce(mirna_loss_score_0_1, 0),
    expression_status = dplyr::coalesce(expression_status, "not_measured_in_miRNAseq")
  ) %>%
  dplyr::filter(n_up_targets >= MIN_TARGET_HITS_TO_SCORE | n_active_pathway_targets >= MIN_TARGET_HITS_TO_SCORE) %>%
  apply_promise_score_model() %>%
  dplyr::mutate(
    regulator_targeting_mirtarbase_0_1 = rank01_positive(
      regulator_targeting_mirtarbase_adjusted
    ),
    expression_evidence = dplyr::case_when(
      !isTRUE(USE_MIRNA_EXPRESSION) ~ "expression_neutral_unmeasured",
      # "trend_down_in_B" also contains "down_in", so the weaker label goes first.
      stringr::str_detect(expression_status, "trend_down") ~ "expression_weakly_supported",
      stringr::str_detect(expression_status, "down_in") ~ "expression_supported_lost",
      stringr::str_detect(expression_status, "up_in|trend_up") ~ "expression_conflicting_gained",
      TRUE ~ "expression_neutral_unmeasured"
    )
  )

high_reversal_cut <- stats::quantile(
  miRNA_scores$program_opposition_score_0_1,
  CANDIDATE_HIGH_QUANTILE, na.rm = TRUE)
high_priority_cut <- stats::quantile(
  miRNA_scores$integrated_priority_score,
  CANDIDATE_HIGH_QUANTILE, na.rm = TRUE)

# Class labels are built once, here, so the figures that filter on them cannot
# drift from the definition. They name the two groups rather than any disease
# or drug, so they read correctly for any two-state comparison.
CANDIDATE_CLASS_LABELS <- c(
  best        = paste0("best: lost in ", GROUP_B, " + strong program opposition"),
  trend_down  = paste0("strong program opposition + trending down in ", GROUP_B),
  up          = paste0("strong program opposition but miRNA is up in ", GROUP_B),
  neutral     = "strong program opposition, miRNA level neutral or not measured",
  lower       = "lower priority"
)

ranked_miRNAs <- miRNA_scores %>%
  dplyr::mutate(
    candidate_class = dplyr::case_when(
      integrated_priority_score >= high_priority_cut &
        expression_status == paste0("down_in_", GROUP_B) ~ CANDIDATE_CLASS_LABELS[["best"]],
      program_opposition_score_0_1 >= high_reversal_cut &
        stringr::str_detect(expression_status, "trend_down|down_in") ~ CANDIDATE_CLASS_LABELS[["trend_down"]],
      program_opposition_score_0_1 >= high_reversal_cut &
        expression_status == paste0("up_in_", GROUP_B) ~ CANDIDATE_CLASS_LABELS[["up"]],
      program_opposition_score_0_1 >= high_reversal_cut ~ CANDIDATE_CLASS_LABELS[["neutral"]],
      TRUE ~ CANDIDATE_CLASS_LABELS[["lower"]]
    )
  ) %>%
  dplyr::arrange(dplyr::desc(integrated_priority_score),
                 dplyr::desc(program_opposition_score_0_1),
                 dplyr::desc(program_opposition_raw), mirna_key) %>%
  dplyr::mutate(rank = dplyr::row_number()) %>%
  dplyr::select(
    rank, mirna, mirna_key, candidate_class,
    integrated_priority_score, program_opposition_score_0_1,
    mirna_loss_score_0_1, mirna_loss_0_1, expression_status, expression_evidence,
    mirna_log2FC_group_b_vs_group_a, mirna_padj,
    n_targets_universe, n_targets_total, n_validated_targets,
    n_up_targets, n_active_pathway_targets, n_leading_edge_targets,
    n_cancer_pathways_hit, top_targeted_pathway, top_targeted_pathway_label,
    top_targeted_pathways,
    program_opposition_raw, program_opposition_0_1,
    n_program_opposition_targets, n_driver_targets, driver_target_fraction,
    top_opposition_genes,
    direct_up_reversal_raw, pathway_reversal_raw,
    leading_edge_reversal_raw, mechanistic_depth_raw, mechanistic_breadth_raw,
    pathway_target_fraction, protective_penalty_raw,
    direct_up_hit_genes, suppressed_hit_genes,
    dplyr::everything()
  )

# (written once, with its validation columns, at the end of 34_ranking_validation.R)
cat("Scored miRNAs:", nrow(ranked_miRNAs), "\n")
cat("Highest exploratory scores before FDR qualification:\n")
print(ranked_miRNAs %>% dplyr::select(rank, mirna, integrated_priority_score, program_opposition_score_0_1, expression_status, top_targeted_pathways) %>% dplyr::slice_head(n = TOP_N_CONSOLE))
cat("\n")

# Regulator-source sensitivity: compare the all-source TF-targeting score used
# in ranking with a miRTarBase-supported-only version. This does not replace the
# main score; it reveals whether a candidate is driven mainly by miRDB predictions.
regulator_source_sensitivity <- ranked_miRNAs %>%
  dplyr::transmute(
    rank,
    mirna,
    mirna_key,
    integrated_priority_score,
    regulator_targeting_raw,
    regulator_targeting_adjusted,
    regulator_targeting_0_1,
    regulator_targeting_mirtarbase_raw,
    regulator_targeting_mirtarbase_adjusted,
    regulator_targeting_mirtarbase_0_1,
    n_active_tf_targets,
    n_active_tf_targets_mirtarbase,
    mirtarbase_supported_tf_fraction,
    all_source_regulator_rank = dplyr::min_rank(
      dplyr::desc(regulator_targeting_adjusted)
    ),
    mirtarbase_only_regulator_rank = dplyr::min_rank(
      dplyr::desc(regulator_targeting_mirtarbase_adjusted)
    )
  ) %>%
  dplyr::mutate(
    regulator_rank_shift_mirtarbase_minus_all =
      mirtarbase_only_regulator_rank - all_source_regulator_rank,
    regulator_evidence_interpretation = dplyr::case_when(
      regulator_targeting_adjusted <= 0 ~ "no_active_TF_targeting_signal",
      regulator_targeting_mirtarbase_adjusted > 0 &
        mirtarbase_supported_tf_fraction >= CLI$REGULATOR_SUBSTANTIAL_SUPPORT_FRACTION ~
        "substantial_miRTarBase_support",
      regulator_targeting_mirtarbase_adjusted > 0 ~ "partial_miRTarBase_support",
      TRUE ~ "miRDB_only_active_TF_targeting"
    )
  ) %>%
  dplyr::arrange(all_source_regulator_rank, rank)

save_table(regulator_source_sensitivity, "regulator_source_sensitivity")

if (any(regulator_source_sensitivity$regulator_targeting_adjusted > 0)) {
  regulator_rank_correlation <- suppressWarnings(stats::cor(
    regulator_source_sensitivity$regulator_targeting_adjusted,
    regulator_source_sensitivity$regulator_targeting_mirtarbase_adjusted,
    method = "spearman",
    use = "pairwise.complete.obs"
  ))
  cat("Regulator-score all-source vs miRTarBase-only Spearman correlation:",
      round(regulator_rank_correlation, 3), "\n\n")
}


# ---- no scorable miRNA -------------------------------------------------------------
# When nothing in group B can be opposed (no gene set enriched in B, no gene up
# in B and no qualifying active TF), no miRNA gets a score. That is a valid
# result, not an error (it is the expected outcome for a no-signal comparison,
# e.g. in label-permutation experiments). The empty ranking and the run record
# are written; the robustness, annotation and figure modules have nothing to
# evaluate and are skipped by the runner.
if (nrow(ranked_miRNAs) == 0) {
  rankings <- qualify_primary_ranking(ranked_miRNAs, NULL, PRIMARY_NULL_FDR,
                                      require_null = PRIMARY_REQUIRES_NULL_FDR)
  PRIMARY_RANKING_BASIS <- rankings$basis
  N_PASSING_NULL_FDR <- 0L
  log_event(paste0(
    "No miRNA could be scored: nothing to oppose in ", GROUP_B, " (gene sets enriched in ",
    GROUP_B, " used: ", nrow(activated_pathways), "; genes in the scored tiers: ",
    nrow(gene_tier_tbl), "). The ranking is empty; ranking robustness, annotation, ",
    "benchmark and ranking figures are skipped."), level = "WARNING")
  ranked_miRNAs <- rankings$primary
  ranked_miRNAs_unfiltered <- rankings$exploratory
  save_table(ranked_miRNAs_unfiltered, "ranking_unfiltered")
  save_table(ranked_miRNAs, "ranked_mirnas")
  save_table(primary_quick_review(ranked_miRNAs, TOP_N_CANDIDATES), "quick_review")
  PROMISE_SKIP_MODULES <- c("34_ranking_validation.R", "35_annotation_benchmark.R",
                            "36_ranking_figures.R")
}
