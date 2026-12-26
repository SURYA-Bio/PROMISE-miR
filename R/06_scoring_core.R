# Shared v1.4.1 scoring functions. The analysis and the robustness replays
# supply separate data environments and use the same definitions.

summarise_program_engagement <- function(act_hits,
                                         program_sizes,
                                         min_targets = MIN_TARGETS_PER_PROGRAM_HIT) {
  if (is.null(act_hits) || nrow(act_hits) == 0) {
    return(tibble::tibble(
      mirna_key = character(), n_programs_contacted = integer(),
      n_programs_engaged = integer(), mean_program_depth_fraction = numeric()
    ))
  }
  if (is.null(program_sizes) || nrow(program_sizes) == 0) {
    stop("Program-size table is empty; mechanistic depth cannot be calculated honestly.")
  }
  act_hits %>%
    dplyr::group_by(mirna_key, pathway_name) %>%
    dplyr::summarise(
      n_targets_in_program = dplyr::n_distinct(target),
      n_le_in_program      = dplyr::n_distinct(target[leading_edge_hit]),
      .groups = "drop"
    ) %>%
    dplyr::left_join(program_sizes, by = "pathway_name") %>%
    dplyr::mutate(
      engaged = n_targets_in_program >= min_targets,
      n_targets_for_depth = dplyr::if_else(program_basis == "leading_edge",
                                            n_le_in_program, n_targets_in_program),
      program_depth_fraction = dplyr::if_else(
        program_size > 0, pmin(n_targets_for_depth / program_size, 1), NA_real_)
    ) %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(
      n_programs_contacted = dplyr::n_distinct(pathway_name),
      n_programs_engaged   = dplyr::n_distinct(pathway_name[engaged]),
      mean_program_depth_fraction = mean(program_depth_fraction[engaged], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(mean_program_depth_fraction =
      dplyr::if_else(is.finite(mean_program_depth_fraction),
                     mean_program_depth_fraction, 0))
}

apply_promise_score_model <- function(score_tbl,
                                      weights = list(
                                        pathway = W_PATHWAY,
                                        coherence = W_COHERENCE,
                                        validated = W_VALIDATED,
                                        regulator = W_REGULATOR,
                                        protective = W_PROTECTIVE,
                                        promiscuity = W_PROMISCUITY,
                                        expression = W_EXPRESSION_LOSS_EFFECTIVE
                                      )) {
  required_raw <- c(
    "program_opposition_raw", "mechanistic_depth_raw",
    "mechanistic_breadth_raw", "validated_bonus_raw",
    "protective_penalty_raw", "promiscuity_raw",
    "regulator_targeting_adjusted", "mirna_loss_score_0_1"
  )
  missing_raw <- setdiff(required_raw, colnames(score_tbl))
  if (length(missing_raw) > 0L) {
    stop("Canonical score is missing raw component(s): ", paste(missing_raw, collapse = ", "))
  }
  w <- unlist(weights, use.names = TRUE)
  expected_weights <- c("pathway", "coherence",
                        "validated", "regulator", "protective",
                        "promiscuity", "expression")
  if (!all(expected_weights %in% names(w))) {
    stop("Canonical score weights must include: ", paste(expected_weights, collapse = ", "))
  }
  w[!is.finite(w)] <- 0
  if (w[["expression"]] < 0 || w[["expression"]] > 1) {
    stop("Canonical expression weight must be between 0 and 1.")
  }
  score_tbl %>%
    dplyr::mutate(
      # ONE program axis. The tier ratio inside it
      # (leading-edge driver > program member > up-DEG only) is declared at the
      # top of the script, not emergent from three overlapping sums.
      program_opposition_0_1    = rank01_positive(program_opposition_raw),
      # The three legacy axes are retained as DIAGNOSTICS so the collapsed
      # and uncollapsed scores can be reported side by side. They do not
      # enter the score.
      direct_up_reversal_0_1    = if ("direct_up_reversal_raw" %in% names(.)) rank01_positive(direct_up_reversal_raw) else NA_real_,
      pathway_reversal_0_1      = if ("pathway_reversal_raw" %in% names(.)) rank01_positive(pathway_reversal_raw) else NA_real_,
      leading_edge_reversal_0_1 = if ("leading_edge_reversal_raw" %in% names(.)) rank01_positive(leading_edge_reversal_raw) else NA_real_,
      mechanistic_depth_0_1     = rank01_positive(mechanistic_depth_raw),
      mechanistic_breadth_0_1   = rank01_positive(mechanistic_breadth_raw),
      validated_bonus_0_1       = rank01_positive(validated_bonus_raw),
      protective_penalty_0_1    = rank01_positive(protective_penalty_raw),
      promiscuity_penalty_0_1   = p3_rank01(promiscuity_raw),
      regulator_targeting_0_1   = rank01_positive(regulator_targeting_adjusted),
      mirna_loss_0_1            = rank01_positive(mirna_loss_score_0_1),
      program_opposition_score_raw =
        w[["pathway"]]      * program_opposition_0_1 +
        (w[["coherence"]] / 2) * mechanistic_depth_0_1 +
        (w[["coherence"]] / 2) * mechanistic_breadth_0_1 +
        w[["validated"]]    * validated_bonus_0_1 +
        w[["regulator"]]    * regulator_targeting_0_1 -
        w[["protective"]]   * protective_penalty_0_1 -
        w[["promiscuity"]]  * promiscuity_penalty_0_1,
      program_opposition_score_0_1 = p3_rank01(program_opposition_score_raw),
      integrated_priority_score =
        (1 - w[["expression"]]) * program_opposition_score_0_1 +
        w[["expression"]]       * mirna_loss_0_1
    )
}

build_gene_tier_table <- function(program_long,
                                  deg_weight_tbl,
                                  leading_edge_flag = "leading_edge_hit_possible",
                                  label = "activated",
                                  active_tf_genes = character(0),
                                  active_tf_tiers = numeric(0),
                                  active_tf_weights = numeric(0),
                                  deg_all_tbl = NULL) {

  # Tier (class weight) for a qualifying active TF.
  .tf_tier_for <- function(g) {
    if (length(active_tf_tiers) == 0L) {
      return(rep(GENE_TIER_ACTIVE_TF_DRIVER, length(g)))
    }
    dplyr::coalesce(unname(active_tf_tiers[g]), GENE_TIER_ACTIVE_TF_DRIVER)
  }

  # Gene weight for a qualifying active TF, derived from inferred activity and
  # regulon coverage rather than from the TF's own |log2FC|. NA for every gene
  # that is not a qualifying TF, so the DE-derived weight is kept for those.
  .tf_weight_for <- function(g) {
    if (length(active_tf_weights) == 0L) return(rep(NA_real_, length(g)))
    unname(active_tf_weights[g])
  }

  if (is.null(program_long) || nrow(program_long) == 0L) {
    program_tiers <- tibble::tibble(
      gene_key = character(), gene_weight_0_1 = numeric(),
      best_pathway_weight = numeric(), is_leading_edge = logical(),
      n_activated_programs = integer(), gene_tier = numeric(),
      tier_weight = numeric(), gene_tier_label = character(),
      is_active_tf = logical()
    )
  } else {
    pl <- program_long %>% dplyr::mutate(gene_key = as.character(gene_key))
    if (!leading_edge_flag %in% colnames(pl)) {
      # suppressed_targetable_long records the layer as a string rather than a flag
      pl <- pl %>%
        dplyr::mutate(.le_flag = grepl("leading_edge", target_layer, fixed = TRUE))
    } else {
      pl <- pl %>% dplyr::mutate(.le_flag = .data[[leading_edge_flag]])
    }

    program_tiers <- pl %>%
      dplyr::group_by(gene_key) %>%
      dplyr::summarise(
        gene_weight_0_1      = max(gene_weight_0_1, na.rm = TRUE),
        best_pathway_weight  = max(pathway_weight_0_1, na.rm = TRUE),
        is_leading_edge      = any(.le_flag, na.rm = TRUE),
        n_activated_programs = dplyr::n_distinct(pathway_name),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        # An inferred active TF that is ALSO a program gene is promoted
        # rather than scored twice. Under the old W_REGULATOR axis such a gene
        # contributed once here and again on the regulator axis, which is the
        # double counting the tier collapse was built to remove.
        is_active_tf = gene_key %in% active_tf_genes,
        .tf_tier = .tf_tier_for(gene_key),
        # These genes are up-regulated programme genes, so the DE-derived
        # weight was earned in the right direction; take whichever is larger.
        .tf_w = .tf_weight_for(gene_key),
        gene_weight_0_1 = dplyr::if_else(
          is_active_tf & !is.na(.tf_w),
          pmax(gene_weight_0_1, .tf_w),
          gene_weight_0_1
        ),
        gene_tier = dplyr::case_when(
          is_active_tf    ~ .tf_tier,
          is_leading_edge ~ GENE_TIER_LEADING_EDGE,
          TRUE            ~ GENE_TIER_PATHWAY_MEMBER
        ),
        # Pathway strength modulates but never inverts tier ordering:
        # weakest member = 0.50 * 0.50 = 0.25 > 0.15 DEG-only floor.
        # An active-TF tier is deliberately NOT modulated. Its weight comes
        # from how much of the up-regulated programme that TF drives, not from
        # which pathway it happens to be annotated to - otherwise a qualifying
        # TF inside a weakly enriched pathway scored BELOW the same TF sitting
        # outside every pathway.
        tier_weight = dplyr::if_else(
          is_active_tf,
          gene_tier,
          gene_tier * (0.5 + 0.5 * best_pathway_weight)
        ),
        gene_tier_label = dplyr::case_when(
          is_active_tf    ~ "active_tf_regulator_in_program",
          is_leading_edge ~ "leading_edge_driver",
          TRUE            ~ "activated_program_member"
        )
      )
  }

  deg_only <- tibble::tibble()
  if (!is.null(deg_weight_tbl) && nrow(deg_weight_tbl) > 0L) {
    deg_only <- deg_weight_tbl %>%
      dplyr::mutate(gene_key = as.character(gene_key)) %>%
      dplyr::filter(!gene_key %in% program_tiers$gene_key) %>%
      dplyr::group_by(gene_key) %>%
      dplyr::summarise(gene_weight_0_1 = max(gene_weight_0_1, na.rm = TRUE),
                       .groups = "drop") %>%
      dplyr::mutate(
        best_pathway_weight  = NA_real_,
        is_leading_edge      = FALSE,
        n_activated_programs = 0L,
        # A qualifying active TF is promoted here as well. Promotion used to
        # happen only in the programme branch above, so a TF that drives the
        # up-regulated programme but is not itself annotated to an enriched
        # pathway was scored at the 0.15 DEG-only floor - the single biggest
        # reason the old TF tier behaved backwards.
        is_active_tf         = gene_key %in% active_tf_genes,
        .tf_tier             = .tf_tier_for(gene_key),
        # Up-regulated genes here too, so again take the larger of the two.
        .tf_w                = .tf_weight_for(gene_key),
        gene_weight_0_1      = dplyr::if_else(
          is_active_tf & !is.na(.tf_w),
          pmax(gene_weight_0_1, .tf_w),
          gene_weight_0_1
        ),
        gene_tier            = dplyr::if_else(is_active_tf, .tf_tier, GENE_TIER_DEG_ONLY),
        tier_weight          = gene_tier,
        gene_tier_label      = dplyr::if_else(
          is_active_tf,
          "active_tf_regulator_outside_programs",
          "deg_only_outside_activated_programs"
        )
      )
  }

  # Inferred active TFs that are NOT program genes and NOT up-DEGs still
  # get the active-TF tier (same 1.25 class). VIPER infers TF activity
  # from regulon behaviour, so an active TF need not be differentially expressed
  # itself and would otherwise be invisible to the tier table entirely.
  tf_only <- tibble::tibble()
  if (isTRUE(TF_ALLOW_INFERENCE_ONLY_TIER) &&
      length(active_tf_genes) > 0L && !is.null(deg_all_tbl) && nrow(deg_all_tbl) > 0L) {
    .already <- c(program_tiers$gene_key, deg_only$gene_key)
    # These TFs are NOT up-regulated programme genes - their activity is
    # inferred from the regulon. So the weight is the activity-derived weight
    # ONLY: pmax against the DE weight here would hand a strongly DOWN TF its
    # large |log2FC| magnitude, which is the backwards behaviour this replaces.
    # The tier is the same class weight the other branches use, because what
    # earns it is activity and regulon coverage, not the TF's own expression.
    tf_only <- deg_all_tbl %>%
      dplyr::mutate(gene_key = as.character(gene_key)) %>%
      dplyr::filter(gene_key %in% active_tf_genes, !gene_key %in% .already) %>%
      dplyr::distinct(gene_key) %>%
      dplyr::mutate(
        .tf_w                = .tf_weight_for(gene_key),
        gene_weight_0_1      = dplyr::coalesce(.tf_w, TF_ACTIVITY_WEIGHT_FLOOR),
        best_pathway_weight  = NA_real_,
        is_leading_edge      = FALSE,
        is_active_tf         = TRUE,
        n_activated_programs = 0L,
        .tf_tier             = .tf_tier_for(gene_key),
        gene_tier            = .tf_tier,
        tier_weight          = .tf_tier,
        gene_tier_label      = "active_tf_regulator_inferred_activity"
      )
  }

  out <- dplyr::bind_rows(program_tiers, deg_only, tf_only) %>%
    dplyr::filter(is.finite(gene_weight_0_1), is.finite(tier_weight)) %>%
    dplyr::mutate(
      gene_tier_axis = label,
      is_active_tf = dplyr::coalesce(is_active_tf, FALSE)
    ) %>%
    dplyr::select(-dplyr::any_of(c(".tf_tier", ".tf_w")))

  out
}

score_mirnas <- function(target_tbl,
                         label = "main",
                         include_expression = TRUE,
                         total_target_tbl = target_tbl) {

  if (is.null(target_tbl) || nrow(target_tbl) == 0) return(NULL)
  if (anyDuplicated(target_tbl[c("mirna_key", "target")])) {
    stop("Target scoring requires unique miRNA–target pairs: ", label, call. = FALSE)
  }

  # --- per-miRNA target inventory (mirrors mirna_target_summary) ----
  tgt_summary <- target_tbl %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(
      mirna = dplyr::first(mirna),
      n_targets_universe  = dplyr::n_distinct(target),
      n_validated_targets = dplyr::n_distinct(target[is_validated]),
      mean_conf_weight    = mean(conf_weight, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_targets_universe >= MIN_TARGETS_IN_GENE_UNIVERSE)

  if (nrow(tgt_summary) == 0) return(NULL)

  if (is.null(total_target_tbl) || nrow(total_target_tbl) == 0L) total_target_tbl <- target_tbl
  tgt_total <- total_target_tbl %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(n_targets_total = dplyr::n_distinct(target), .groups = "drop")

  # Target joins expand one miRNA–gene pair into each eligible gene–pathway
  # link. Inputs are checked for unique pairs before the expansion.
  if (anyDuplicated(active_targetable_long[c("gene_key", "pathway_name")]) ||
      anyDuplicated(suppressed_targetable_long[c("gene_key", "pathway_name")])) {
    stop("Target scoring requires unique gene–pathway links.", call. = FALSE)
  }
  act_hits <- target_tbl %>%
    dplyr::inner_join(active_targetable_long, by = c("target" = "gene_key"),
                      relationship = "many-to-many") %>%
    dplyr::mutate(
      hit_score = conf_weight * gene_weight_0_1 * pathway_weight_0_1 * layer_weight,
      leading_edge_hit = leading_edge_hit_possible
    )

  sup_hits <- target_tbl %>%
    dplyr::inner_join(suppressed_targetable_long, by = c("target" = "gene_key"),
                      relationship = "many-to-many") %>%
    dplyr::mutate(
      penalty_score = conf_weight * gene_weight_0_1 * pathway_weight_0_1 * layer_weight
    )

  up_hits <- target_tbl %>%
    dplyr::inner_join(gene_weight_up, by = c("target" = "gene_key"),
                      relationship = "many-to-one") %>%
    dplyr::mutate(direct_hit_score = conf_weight * gene_weight_0_1)

  # The scored program axis, identical formula to the main path.
  opp_hits <- target_tbl %>%
    dplyr::inner_join(
      gene_tier_tbl %>%
        dplyr::select(gene_key, gene_weight_0_1, tier_weight, is_leading_edge),
      by = c("target" = "gene_key"), relationship = "many-to-one"
    ) %>%
    dplyr::mutate(opposition_hit_score = conf_weight * gene_weight_0_1 * tier_weight)

  prot_hits <- target_tbl %>%
    dplyr::inner_join(
      protective_tier_tbl %>%
        dplyr::select(gene_key, gene_weight_0_1, tier_weight),
      by = c("target" = "gene_key"), relationship = "many-to-one"
    ) %>%
    dplyr::mutate(protective_hit_score = conf_weight * gene_weight_0_1 * tier_weight)

  # --- regulator (TF) component, zero when TF analysis was skipped ----
  reg_tbl <- tibble::tibble(mirna_key = character(), regulator_targeting_adjusted = numeric())
  if (exists("active_tf_tbl") && !is.null(active_tf_tbl) && nrow(active_tf_tbl) > 0) {
    reg_tbl <- target_tbl %>%
      dplyr::inner_join(active_tf_tbl, by = "target", relationship = "many-to-one") %>%
      dplyr::left_join(tgt_summary %>% dplyr::select(mirna_key, n_targets_universe),
                       by = "mirna_key") %>%
      dplyr::mutate(
        regulator_hit_score_all = conf_weight * tf_influence_raw,
        regulator_hit_score_adjusted =
          regulator_hit_score_all / sqrt(pmax(n_targets_universe, 0) + 1)
      ) %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(
        regulator_targeting_adjusted = sum(regulator_hit_score_adjusted, na.rm = TRUE),
        .groups = "drop"
      )
  }

  out <- tgt_summary %>%
    dplyr::left_join(tgt_total, by = "mirna_key") %>%
    dplyr::left_join(
      up_hits %>%
        dplyr::group_by(mirna_key) %>%
        dplyr::summarise(
          n_up_targets = dplyr::n_distinct(target),
          direct_up_reversal_raw = sum(direct_hit_score, na.rm = TRUE),
          .groups = "drop"
        ),
      by = "mirna_key"
    ) %>%
    dplyr::left_join(
      act_hits %>%
        dplyr::group_by(mirna_key) %>%
        dplyr::summarise(
          n_active_pathway_targets = dplyr::n_distinct(target),
          n_cancer_pathways_hit    = dplyr::n_distinct(pathway_name),
          pathway_reversal_raw     = sum(hit_score, na.rm = TRUE),
          leading_edge_reversal_raw = sum(hit_score[leading_edge_hit], na.rm = TRUE),
          n_leading_edge_targets   = dplyr::n_distinct(target[leading_edge_hit]),
          .groups = "drop"
        ),
      by = "mirna_key"
    ) %>%
    dplyr::left_join(
      opp_hits %>%
        dplyr::group_by(mirna_key) %>%
        dplyr::summarise(
          program_opposition_raw = sum(opposition_hit_score, na.rm = TRUE),
          n_program_opposition_targets = dplyr::n_distinct(target),
          n_driver_targets = dplyr::n_distinct(target[is_leading_edge]),
          .groups = "drop"
        ),
      by = "mirna_key"
    ) %>%
    dplyr::left_join(summarise_program_engagement(act_hits, program_size_table), by = "mirna_key") %>%
    dplyr::left_join(
      prot_hits %>%
        dplyr::group_by(mirna_key) %>%
        dplyr::summarise(
          protective_penalty_raw = sum(protective_hit_score, na.rm = TRUE),
          .groups = "drop"
        ),
      by = "mirna_key"
    ) %>%
    dplyr::left_join(reg_tbl, by = "mirna_key") %>%
    dplyr::mutate(
      dplyr::across(
        c(n_up_targets, direct_up_reversal_raw, n_active_pathway_targets,
          n_cancer_pathways_hit, pathway_reversal_raw, leading_edge_reversal_raw,
          program_opposition_raw, n_program_opposition_targets, n_driver_targets,
          n_leading_edge_targets, protective_penalty_raw,
          n_programs_contacted, n_programs_engaged, mean_program_depth_fraction,
          regulator_targeting_adjusted),
        ~ tidyr::replace_na(.x, 0)
      ),
      n_targets_total = dplyr::coalesce(n_targets_total, n_targets_universe),
      mechanistic_depth_raw   = dplyr::coalesce(mean_program_depth_fraction, 0),
      mechanistic_breadth_raw = log1p(dplyr::coalesce(n_programs_engaged, 0L)),
      pathway_target_fraction = n_active_pathway_targets / (n_targets_total + 1),
      promiscuity_raw         = 1 - scale01(pathway_target_fraction),
      validated_bonus_raw     = n_validated_targets / sqrt(n_targets_universe + 1)
    ) %>%
    dplyr::filter(
      n_up_targets >= MIN_TARGET_HITS_TO_SCORE |
        n_active_pathway_targets >= MIN_TARGET_HITS_TO_SCORE
    )

  if (nrow(out) == 0) return(NULL)

  # --- expression-loss axis (held constant across target subsets) ----
  if (isTRUE(include_expression) && exists("mirna_de") && nrow(mirna_de) > 0) {
    out <- out %>%
      dplyr::left_join(
        mirna_de %>% dplyr::select(mirna_key, mirna_loss_score_0_1),
        by = "mirna_key"
      ) %>%
      dplyr::mutate(mirna_loss_score_0_1 = dplyr::coalesce(mirna_loss_score_0_1, 0))
  } else {
    out <- out %>% dplyr::mutate(mirna_loss_score_0_1 = 0)
  }

  w_expr <- if (isTRUE(include_expression)) W_EXPRESSION_LOSS_EFFECTIVE else 0

  out %>%
    apply_promise_score_model(weights = list(
      pathway = W_PATHWAY,
      coherence = W_COHERENCE,
      validated = W_VALIDATED,
      regulator = W_REGULATOR,
      protective = W_PROTECTIVE,
      promiscuity = W_PROMISCUITY,
      expression = w_expr
    )) %>%
    dplyr::mutate(scoring_source = label) %>%
    dplyr::arrange(dplyr::desc(integrated_priority_score),
                   dplyr::desc(program_opposition_score_0_1), mirna_key)
}
