# =============================================================================
# Part 3 | miRNA-target database, scoring equation and per-gene tiers.
# =============================================================================

# ---- miRNA-target database --------------------------------------------------------
log_event("Loading and auditing the miRNA-target database.")

cat("Loading miRNA-target interactions...\n")

if (!file.exists(MIRNA_TARGET_FILE)) {
  stop(
    "miRNA-target file not found:\n", MIRNA_TARGET_FILE, "\n\n",
    "Place a target database there or edit MIRNA_TARGET_FILE.\n",
    "Recommended columns: mirna, gene_key, target_weight, support_type."
  )
}

mt_raw <- read_table_any(MIRNA_TARGET_FILE) %>% janitor::clean_names()

mt <- read_scoring_target_pairs(mt_raw, from_mirtarbase = identical(
  normalizePath(MIRNA_TARGET_FILE, winslash = "/", mustWork = FALSE),
  normalizePath(MIRTARBASE_FILE, winslash = "/", mustWork = FALSE)
))
rm(mt_raw)
# Report source composition (informative for multi-source vs single-source runs).
cat("Target database source composition:\n")
cat("  in miRTarBase:", sum(mt$in_mirtarbase), "pairs\n")
cat("  in TargetScan:", sum(mt$in_targetscan), "pairs\n")
cat("  in miRDB     :", sum(mt$in_mirdb), "pairs\n")
cat("  multi-source (>=2):", sum(mt$n_sources >= 2), "pairs\n\n")

target_gate_universe <- gene_universe
if (isTRUE(RESTRICT_TARGETS_TO_EXPRESSED)) {
  target_gate_universe <- intersect(gene_universe, expressed_gene_universe)
}

.n_pairs_before <- nrow(mt)
mt_universe <- mt %>% dplyr::filter(target %in% target_gate_universe)

if (REQUIRE_MIRNA_MEASURED_FOR_RANKING) {
  mt_universe <- mt_universe %>%
    dplyr::filter(mirna_key %in% mirna_de$mirna_key)
}

cat("Target gating (context-specificity):\n")
cat("  gate universe          :",
    if (isTRUE(RESTRICT_TARGETS_TO_EXPRESSED)) "DEG universe INTERSECT expressed genes" else "DEG universe", "\n")
cat("  genes in gate          :", length(target_gate_universe), "\n")
cat("  miRNA-target pairs in  :", .n_pairs_before, "\n")
cat("  miRNA-target pairs kept:", nrow(mt_universe),
    sprintf("(%.1f%% dropped)\n", 100 * (1 - nrow(mt_universe) / max(.n_pairs_before, 1))))
cat("\n")

mirna_target_summary <- mt_universe %>%
  dplyr::group_by(mirna_key) %>%
  dplyr::summarise(
    mirna = dplyr::first(mirna),
    n_targets_universe = dplyr::n_distinct(target),
    n_validated_targets = dplyr::n_distinct(target[is_validated]),
    mean_conf_weight = mean(conf_weight, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::filter(n_targets_universe >= MIN_TARGETS_IN_GENE_UNIVERSE)

mirna_total_targets <- mt %>%
  dplyr::group_by(mirna_key) %>%
  dplyr::summarise(n_targets_total = dplyr::n_distinct(target), .groups = "drop")

mirna_target_summary <- mirna_target_summary %>%
  dplyr::left_join(mirna_total_targets, by = "mirna_key") %>%
  dplyr::mutate(n_targets_total = dplyr::coalesce(n_targets_total, n_targets_universe))

cat("Scorable miRNAs with target support:", nrow(mirna_target_summary), "\n\n")



# Apply the complete published scoring equation to a table of raw evidence
# components. Keeping normalization and weighting in one function prevents the
# main ranking, sensitivity analyses, and null model from testing different
# quantities under the same name.
# apply_promise_score_model is defined in 06_scoring_core.R for both primary and sensitivity fits.

# ---- per-gene tiers ---------------------------------------------------------------
# Each targetable gene is counted once, at the tier of the strongest activated
# program it reaches (defaults): inferred active TF 1.25, leading-edge driver
# 1.00, program member 0.50, up-DEG outside every activated program 0.15.
# Every qualifying TF gets 1.25, whether it sits inside a program, is only an
# up-DEG, or is not differentially expressed at all (inferred activity only).
# Breadth enters only through mechanistic_breadth_raw = log1p(n_programs_engaged).
#
# Active TFs are resolved once here so the tier table, null model and both
# sensitivity analyses use the same set. A TF qualifies on inferred activity
# (VIPER active, and at least TF_TIER_MIN_UP_REGULON_GENES up-regulated genes
# in its positive regulon), not on its own mRNA change. Its gene weight is
# therefore tf_influence_raw rank-scaled to 0-1 with a floor, not its |log2FC|,
# and program drive enters once, through that weight.
active_tf_driver_genes <- character(0)
active_tf_tier_lookup   <- numeric(0)
active_tf_weight_lookup <- numeric(0)
tf_tier_audit           <- NULL

if (isTRUE(PROMOTE_ACTIVE_TF_TIER) &&
    exists("tf_influence") && !is.null(tf_influence) && nrow(tf_influence) > 0) {

  .tf_cand <- tf_influence %>%
    dplyr::mutate(tf_gene_key = p3_clean_gene_symbol(tf)) %>%
    dplyr::filter(!is.na(tf_gene_key), nzchar(tf_gene_key)) %>%
    dplyr::group_by(tf_gene_key) %>%
    dplyr::summarise(
      is_active_driver       = any(is_active_driver %in% TRUE),
      tf_activity_score      = suppressWarnings(max(tf_activity_score, na.rm = TRUE)),
      tf_activity_fdr        = suppressWarnings(min(tf_activity_fdr, na.rm = TRUE)),
      n_regulon_up_deg       = suppressWarnings(max(n_regulon_up_deg, na.rm = TRUE)),
      regulon_up_fraction    = suppressWarnings(max(regulon_up_fraction, na.rm = TRUE)),
      regulon_up_fold        = suppressWarnings(max(regulon_up_fold, na.rm = TRUE)),
      regulon_up_fdr         = suppressWarnings(min(regulon_up_fdr, na.rm = TRUE)),
      regulon_up_weight_sum  = suppressWarnings(max(regulon_up_weight_sum, na.rm = TRUE)),
      tf_influence_raw       = suppressWarnings(max(tf_influence_raw, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dplyr::across(
        c(n_regulon_up_deg, regulon_up_fraction, regulon_up_fold,
          regulon_up_weight_sum, tf_influence_raw),
        ~ dplyr::if_else(is.finite(.x), .x, 0)
      ),
      # Recorded for the audit and for the Methods section, not used to gate.
      tf_mrna_direction = dplyr::case_when(
        tf_gene_key %in% up_genes   ~ paste0("up_in_", GROUP_B),
        tf_gene_key %in% down_genes ~ paste0("down_in_", GROUP_B),
        TRUE                        ~ "not_significant"
      ),
      tf_mrna_up_in_group_b = tf_gene_key %in% up_genes,

      # The transcript has to EXIST. Not be up-regulated - just measured.
      # Inferred activity says nothing about whether the regulator's own mRNA
      # is present, because it is read off the regulon rather than the
      # regulator. A regulator whose transcript was never measured cannot be
      # repressed by a mimic, and the scoring machinery already excludes it
      # from every miRNA's target list, so without this check it qualifies on
      # paper and then silently contributes nothing.
      tf_in_expression_data = tf_gene_key %in% gene_universe,
      tf_targetable         = tf_gene_key %in% target_gate_universe,
      tf_has_mirna_target   = tf_gene_key %in% mt_universe$target,

      drives_many_genes     = n_regulon_up_deg >= TF_TIER_MIN_UP_REGULON_GENES,
      qualifies_for_tf_tier =
        is_active_driver &
        drives_many_genes &
        tf_targetable &
        (!isTRUE(TF_REQUIRE_UP_IN_GROUP_B) | tf_mrna_up_in_group_b)
    )

  # Say so by name. A regulator that clears every biological bar and is then
  # dropped for want of a measured transcript is worth knowing about: it may
  # have been removed by the minimum-count filter rather than being genuinely
  # absent, and either way it is a bench question, not a silent zero.
  .tf_unscoreable <- .tf_cand %>%
    dplyr::filter(is_active_driver %in% TRUE,
                  drives_many_genes %in% TRUE,
                  !(tf_targetable %in% TRUE))

  if (nrow(.tf_unscoreable) > 0) {
    log_event(
      paste0(
        "Inferred active regulator(s) dropped from the gene tier because their own ",
        "transcript is absent from the expression data: ",
        paste0(.tf_unscoreable$tf_gene_key, " (", .tf_unscoreable$n_regulon_up_deg,
               " up-regulated regulon genes)", collapse = "; "),
        ". A mimic can only repress a transcript that was measured, so these cannot ",
        "enter the tier or be reached by any candidate. Check the raw counts for each: ",
        "a regulator removed by the minimum-count filter is recoverable, one with zero ",
        "reads is genuinely not expressed. Either way it belongs in the discussion, ",
        "not the ranking."
      ),
      level = "WARNING"
    )
    message(
      "NOTE: ", nrow(.tf_unscoreable),
      " inferred active regulator(s) could not be scored - transcript absent from the data: ",
      paste(.tf_unscoreable$tf_gene_key, collapse = ", ")
    )
  }

  .tf_keep <- .tf_cand %>% dplyr::filter(qualifies_for_tf_tier %in% TRUE)

  if (nrow(.tf_keep) > 0) {
    .tf_keep <- .tf_keep %>%
      dplyr::mutate(
        # How much of the up-regulated programme this TF drives, 0-1 within the
        # qualifying set. rank01 keeps it on the same scale as the DE-derived
        # gene weights it has to be comparable with.
        program_drive_0_1 = rank01_positive(tf_influence_raw),

        # The TF's gene weight. Replaces the |log2FC| weight for these genes.
        tf_activity_weight = TF_ACTIVITY_WEIGHT_FLOOR +
          (1 - TF_ACTIVITY_WEIGHT_FLOOR) * program_drive_0_1,

        # Flat class tier by default; see the note above on double counting.
        tf_tier_weight = if (isTRUE(TF_TIER_SCALE_BY_PROGRAM_DRIVE)) {
          GENE_TIER_LEADING_EDGE +
            (GENE_TIER_ACTIVE_TF_DRIVER - GENE_TIER_LEADING_EDGE) * program_drive_0_1
        } else {
          GENE_TIER_ACTIVE_TF_DRIVER
        }
      )

    active_tf_driver_genes  <- .tf_keep$tf_gene_key
    active_tf_tier_lookup   <- stats::setNames(.tf_keep$tf_tier_weight,     .tf_keep$tf_gene_key)
    active_tf_weight_lookup <- stats::setNames(.tf_keep$tf_activity_weight, .tf_keep$tf_gene_key)
  }

  # Written out so the gating is auditable rather than implicit, and so the
  # up / unchanged / down split of the qualifying TFs can be reported.
  tf_tier_audit <- .tf_cand %>%
    dplyr::left_join(
      if (nrow(.tf_keep) > 0) {
        .tf_keep %>% dplyr::select(tf_gene_key, program_drive_0_1,
                                   tf_activity_weight, tf_tier_weight)
      } else {
        tibble::tibble(tf_gene_key = character(), program_drive_0_1 = numeric(),
                       tf_activity_weight = numeric(), tf_tier_weight = numeric())
      },
      by = "tf_gene_key"
    ) %>%
    dplyr::mutate(
      not_scoreable_reason = dplyr::case_when(
        qualifies_for_tf_tier %in% TRUE          ~ NA_character_,
        !(is_active_driver %in% TRUE)            ~ "not_called_active",
        !(drives_many_genes %in% TRUE)           ~ "too_few_up_regulated_regulon_genes",
        !(tf_in_expression_data %in% TRUE)       ~ "transcript_absent_from_expression_data",
        !(tf_targetable %in% TRUE)               ~ "transcript_not_in_target_gate_universe",
        isTRUE(TF_REQUIRE_UP_IN_GROUP_B)         ~ "own_mRNA_not_up_in_group_b",
        TRUE                                     ~ "other"
      )
    ) %>%
    dplyr::arrange(dplyr::desc(qualifies_for_tf_tier),
                   dplyr::desc(tf_influence_raw), tf_gene_key)

  save_table(tf_tier_audit, "tf_tier_audit")

  cat("Inferred active TF regulators - gene tier:\n")
  cat("  called active by VIPER            :", sum(.tf_cand$is_active_driver), "\n")
  cat("  ... with the transcript measured   :",
      sum(.tf_cand$is_active_driver & .tf_cand$tf_targetable), "\n")
  cat("  ... driving >=", TF_TIER_MIN_UP_REGULON_GENES, "up genes      :", nrow(.tf_keep),
      "(these get the regulator tier)\n")
  if (nrow(.tf_unscoreable) > 0) {
    cat("  dropped, transcript not measured   :", nrow(.tf_unscoreable), "->",
        paste(.tf_unscoreable$tf_gene_key, collapse = ", "), "\n")
  }
  if (nrow(.tf_keep) > 0) {
    cat("  of those, own mRNA up / flat / down:",
        sum(.tf_keep$tf_mrna_direction == paste0("up_in_", GROUP_B)), "/",
        sum(.tf_keep$tf_mrna_direction == "not_significant"), "/",
        sum(.tf_keep$tf_mrna_direction == paste0("down_in_", GROUP_B)), "\n")
    cat("  activity-derived gene weight range:",
        paste(round(range(.tf_keep$tf_activity_weight), 3), collapse = " - "), "\n")
    cat("  tier weight                       :",
        paste(round(range(.tf_keep$tf_tier_weight), 3), collapse = " - "), "\n")
  }
  cat("  require TF mRNA up in group B     :", isTRUE(TF_REQUIRE_UP_IN_GROUP_B), "\n")
  cat("  inference-only TFs admitted       :", isTRUE(TF_ALLOW_INFERENCE_ONLY_TIER), "\n")
  cat("  scale TIER by drive as well       :", isTRUE(TF_TIER_SCALE_BY_PROGRAM_DRIVE), "\n\n")

  rm(.tf_cand, .tf_keep, .tf_unscoreable)
}

# build_gene_tier_table is defined in 06_scoring_core.R for both primary and sensitivity fits.

# Activated side: what the candidate is asked to OPPOSE.
gene_tier_tbl <- build_gene_tier_table(
  program_long    = active_targetable_long,
  deg_weight_tbl  = gene_weight_up,
  label           = "activated",
  active_tf_genes   = active_tf_driver_genes,
  active_tf_tiers   = active_tf_tier_lookup,
  active_tf_weights = active_tf_weight_lookup,
  deg_all_tbl       = deg
)

# Suppressed side: what the candidate would wrongly SUPPRESS FURTHER.
# Collapsed the same way, so the penalty is not inflated by annotation depth
# while the benefit axis is not.
# NOTE: active TFs are deliberately NOT promoted on the suppressed side. A TF
# driving the activated program is a reason to target a gene, not a reason to
# penalise targeting it; promoting it here would push the penalty in the wrong
# direction.
# A10: the benefit side gives an up-regulated gene outside every activated
# pathway a 0.15 floor, but the penalty side gave a down-regulated gene outside
# every suppressed pathway nothing at all. Setting
# --penalise-down-degs-outside-programs true mirrors the floor. Default FALSE,
# so the penalty behaves exactly as before unless you opt in.
protective_tier_tbl <- build_gene_tier_table(
  program_long    = suppressed_targetable_long,
  deg_weight_tbl  = if (isTRUE(PENALISE_DOWN_DEGS_OUTSIDE_PROGRAMS)) gene_weight_down else NULL,
  label           = "suppressed",
  active_tf_genes   = character(0),
  active_tf_tiers   = numeric(0),
  active_tf_weights = numeric(0),
  deg_all_tbl       = NULL
)

cat("Gene tiers (single program-opposition axis, inferred active TF regulators as a tier):\n")
cat("  active TF regulator in prog:", sum(gene_tier_tbl$gene_tier_label == "active_tf_regulator_in_program"), "\n")
cat("  active TF regulator outside:", sum(gene_tier_tbl$gene_tier_label == "active_tf_regulator_outside_programs"), "\n")
cat("  leading-edge drivers      :", sum(gene_tier_tbl$gene_tier_label == "leading_edge_driver"), "\n")
cat("  active TF reg, inferred only:", sum(gene_tier_tbl$gene_tier_label == "active_tf_regulator_inferred_activity"), "\n")
cat("  program members (enriched in", GROUP_B, "):", sum(gene_tier_tbl$gene_tier_label == "activated_program_member"), "\n")
cat("  up-DEG only (outside programs):", sum(gene_tier_tbl$gene_tier_label == "deg_only_outside_activated_programs"), "\n")
cat("  tier ratio (TF:LE:member:DEG):",
    paste(GENE_TIER_ACTIVE_TF_DRIVER, GENE_TIER_LEADING_EDGE,
          GENE_TIER_PATHWAY_MEMBER, GENE_TIER_DEG_ONLY, sep = " : "), "\n")
cat("  qualifying active TF regulators supplied:", length(active_tf_driver_genes),
    "(inferred more active in", GROUP_B, "and driving >=", TF_TIER_MIN_UP_REGULON_GENES, "up genes)\n")
cat("  inference-only TF tier enabled:", isTRUE(TF_ALLOW_INFERENCE_ONLY_TIER), "\n")
cat("  down-DEG penalty outside gene sets enriched in", GROUP_A, ":",
    isTRUE(PENALISE_DOWN_DEGS_OUTSIDE_PROGRAMS), "\n")
cat("  (promotion enabled:", isTRUE(PROMOTE_ACTIVE_TF_TIER),
    "| W_REGULATOR axis weight:", W_REGULATOR, ")\n")

# How much of the scored axis does each tier actually carry? Reported rather
# than assumed, so the declared ratio can be checked against its real effect.
.tier_mass <- gene_tier_tbl %>%
  dplyr::mutate(.tier_mass = gene_weight_0_1 * tier_weight) %>%
  dplyr::group_by(gene_tier_label) %>%
  dplyr::summarise(n_genes = dplyr::n(),
                   tier_mass = sum(.tier_mass, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(share_of_axis = tier_mass / sum(tier_mass, na.rm = TRUE)) %>%
  dplyr::arrange(dplyr::desc(share_of_axis))
cat("\n  Share of the program-opposition axis carried by each tier:\n")
print(as.data.frame(.tier_mass))
cat("\n")
save_table(.tier_mass, "tier_mass_share")

save_table(gene_tier_tbl, "gene_tier_assignment")
