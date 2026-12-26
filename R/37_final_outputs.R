# =============================================================================
# Part 3 | Final object, run summary, seed-family figure, key-results workbook,
# results guide and the reproducibility record.
# =============================================================================
log_event("Final output assembly started.")
null_resolution <- attr(matched_target_null, "resolution")

# Compact final object for reproducibility and manuscript auditing.
mirna_reversal_final_object <- list(
  ranked_miRNAs = ranked_miRNAs,
  ranked_miRNAs_exploratory = ranked_miRNAs_unfiltered,
  matched_null_resolution = null_resolution,
  program_size_table = get0("program_size_table", ifnotfound = NULL),
  activated_pathways = activated_pathways,
  suppressed_pathways = suppressed_pathways,
  active_targetable_long = active_targetable_long,
  suppressed_targetable_long = suppressed_targetable_long,
  mirna_de = mirna_de,
  target_database_summary = mirna_target_summary,
  tf_activity_result = if (exists("tf_activity_result")) tf_activity_result else NULL,
  tf_influence = if (exists("tf_influence")) tf_influence else NULL,
  regulator_hits = if (exists("regulator_hits")) regulator_hits else NULL,
  regulator_hit_long = if (exists("regulator_hit_long")) regulator_hit_long else NULL,
  regulator_source_sensitivity = if (exists("regulator_source_sensitivity")) regulator_source_sensitivity else NULL,
  weight_sensitivity = if (exists("weight_sensitivity")) weight_sensitivity else NULL,
  matched_target_null = if (exists("matched_target_null")) matched_target_null else NULL,
  relevance_filter = list(
    PROGRAM_RELEVANCE_FILTER = PROGRAM_RELEVANCE_FILTER,
    CANCER_PATHWAY_KEYWORD_LIST = paste(CANCER_PATHWAY_KEYWORD_LIST, collapse = ";"),
    EXCLUDE_PATHWAY_KEYWORD_LIST = paste(EXCLUDE_PATHWAY_KEYWORD_LIST, collapse = ";")
  ),
  score_weights = list(
    W_PATHWAY = W_PATHWAY,
    W_COHERENCE = W_COHERENCE, W_EXPRESSION_LOSS = W_EXPRESSION_LOSS,
    W_VALIDATED = W_VALIDATED, W_REGULATOR = W_REGULATOR,
    W_PROTECTIVE = W_PROTECTIVE, W_PROMISCUITY = W_PROMISCUITY,
    GENE_TIER_LEADING_EDGE = GENE_TIER_LEADING_EDGE,
    GENE_TIER_PATHWAY_MEMBER = GENE_TIER_PATHWAY_MEMBER,
    GENE_TIER_DEG_ONLY = GENE_TIER_DEG_ONLY,
    GENE_TIER_ACTIVE_TF_DRIVER = GENE_TIER_ACTIVE_TF_DRIVER,
    GENE_TIER_ACTIVE_TF_ONLY = GENE_TIER_ACTIVE_TF_ONLY,
    PROMOTE_ACTIVE_TF_TIER = PROMOTE_ACTIVE_TF_TIER,
    TF_REQUIRE_UP_IN_GROUP_B = TF_REQUIRE_UP_IN_GROUP_B,
    TF_TIER_MIN_UP_REGULON_GENES = TF_TIER_MIN_UP_REGULON_GENES,
    TF_TIER_SCALE_BY_PROGRAM_DRIVE = TF_TIER_SCALE_BY_PROGRAM_DRIVE,
    TF_ACTIVITY_WEIGHT_FLOOR = TF_ACTIVITY_WEIGHT_FLOOR,
    TF_REGULON_ENRICHMENT_MODE = TF_REGULON_ENRICHMENT_MODE,
    TF_REGULON_ENRICHMENT_FDR = TF_REGULON_ENRICHMENT_FDR,
    TF_ALLOW_INFERENCE_ONLY_TIER = TF_ALLOW_INFERENCE_ONLY_TIER,
    PENALISE_DOWN_DEGS_OUTSIDE_PROGRAMS = PENALISE_DOWN_DEGS_OUTSIDE_PROGRAMS,
    n_active_tf_driver_genes = length(active_tf_driver_genes)
  ),
  settings = list(
    objective = OBJECTIVE,
    primary_ranking_basis = PRIMARY_RANKING_BASIS,
    specificity_q_cutoff = PRIMARY_NULL_FDR,
    scored_miRNAs_program_specific = N_PASSING_NULL_FDR,
    pathway_universe = paste0(
      "Hallmark + KEGG_LEGACY",
      if (isTRUE(INCLUDE_REACTOME_COLLECTION)) " + Reactome" else "",
      if (isTRUE(INCLUDE_C6_COLLECTION)) " + C6" else "",
      " tested in full with per-collection FDR; cancer relevance applied after testing"
    ),
    use_nonredundant_pathways_for_mirna_scoring = USE_NONREDUNDANT_PATHWAYS_FOR_MIRNA_SCORING,
    leading_edge_jaccard_cutoff = if (exists("LEADING_EDGE_JACCARD_CUTOFF")) LEADING_EDGE_JACCARD_CUTOFF else NA_real_,
    target_null_permutations = N_TARGET_NULL_PERMUTATIONS,
    weight_sensitivity_iterations = N_WEIGHT_SENSITIVITY,
    tf_activity_min_score = TF_ACTIVITY_MIN_ABS_SCORE,
    tf_min_up_deg_overlap = TF_MIN_UP_DEG_OVERLAP,
    tf_min_up_regulon_fraction = TF_MIN_UP_REGULON_FRACTION,
    regulator_score_specificity_adjustment = "divide by sqrt(n_targets_universe + 1)",
    figure9b_candidate_selection = "top 15 final integrated PROMISE-miR candidates"
  ),
  session_info = utils::sessionInfo()
)

save_object(mirna_reversal_final_object, "final_rds")

summary_text <- tibble::tibble(
  item = c(
    "objective",
    "comparison",
    "primary_ranking_basis",
    "specificity_q_cutoff",
    "matched_null_test_scope",
    "matched_null_degree_bins",
    "matched_null_median_z",
    "matched_null_median_z_uniform",
    "matched_null_bh_family_size",
    "matched_null_family_members_tested",
    "specificity_family_members_passing",
    "exploratory_ranked_miRNAs",
    "miRNAs_with_specificity_q",
    "miRNAs_program_specific",
    "ranked_miRNAs",
    "top_candidates_reported",
    paste0("pathways_enriched_in_", GROUP_B, "_scored"),
    paste0("pathways_enriched_in_", GROUP_A, "_penalized"),
    "targetable_gene_pathway_links",
    "matched_miRNAs_tested",
    "random_weight_sensitivity_iterations",
    "matched_target_null_permutations",
    "inferred_active_TF_drivers",
    "promoted_TF_targets",
    "MSigDB_release",
    "best_candidate"
  ),
  value = c(
    OBJECTIVE,
    paste0(GROUP_B, " vs ", GROUP_A),
    PRIMARY_RANKING_BASIS,
    as.character(PRIMARY_NULL_FDR),
    if (is.null(null_resolution)) "not_run" else null_resolution$test_scope,
    if (is.null(null_resolution)) NA_character_ else as.character(null_resolution$degree_bins_used),
    if (is.null(null_resolution)) NA_character_ else as.character(round(null_resolution$median_null_z, 3)),
    if (is.null(null_resolution)) NA_character_ else as.character(round(null_resolution$median_null_z_uniform, 3)),
    if (is.null(null_resolution)) NA_character_ else as.character(null_resolution$bh_family_size),
    if (is.null(null_resolution)) NA_character_ else as.character(null_resolution$n_tested),
    if (is.null(null_resolution)) NA_character_ else as.character(null_resolution$n_passing_bh),
    as.character(nrow(ranked_miRNAs_unfiltered)),
    as.character(sum(is.finite(ranked_miRNAs_unfiltered$specificity_q))),
    as.character(N_PASSING_NULL_FDR),
    as.character(nrow(ranked_miRNAs)),
    as.character(min(TOP_N_CANDIDATES, nrow(ranked_miRNAs))),
    as.character(nrow(activated_pathways)),
    as.character(nrow(suppressed_pathways)),
    as.character(nrow(active_targetable_long)),
    as.character(nrow(mirna_de)),
    ifelse(exists("weight_sensitivity") && !is.null(weight_sensitivity), as.character(N_WEIGHT_SENSITIVITY), "not_run"),
    ifelse(exists("matched_target_null") && !is.null(matched_target_null), as.character(N_TARGET_NULL_PERMUTATIONS), "not_run"),
    ifelse(exists("tf_influence") && !is.null(tf_influence),
           as.character(sum(tf_influence$is_active_driver, na.rm = TRUE)), "not_run"),
    as.character(length(active_tf_driver_genes)),
    msigdb_release,
    ifelse(nrow(ranked_miRNAs) > 0, ranked_miRNAs$mirna[1], NA_character_)
  )
)

save_table(summary_text, "run_summary")

# ---- run manifest + session info --------------------------------
if (exists("run_manifest")) {
  save_table(run_manifest, "run_manifest")
  cat("\nRun manifest:\n")
  print(run_manifest %>% dplyr::select(path, exists, bytes))
}
try({
  save_text(
    c(paste0("run_id: ", if (exists("RUN_ID")) RUN_ID else NA),
      paste0("pipeline_version: ", PIPELINE_VERSION),
      paste0("target_db_schema: ",
             if (exists("TARGET_DB_SCHEMA_VERSION")) TARGET_DB_SCHEMA_VERSION else NA),
      "", "--- sessionInfo() ---",
      utils::capture.output(utils::sessionInfo())),
    "run_sessioninfo"
  )
}, silent = TRUE)

# ---- Fig 13: seed-family redundancy among the top candidates --------------------------
# Informational only; no table or ranking is collapsed here.
if (isTRUE(RUN_SEED_FAMILY_COLLAPSE) && "family_id" %in% colnames(ranked_miRNAs)) {


  seed_fig_df <- ranked_miRNAs %>%
    dplyr::filter(rank <= SEED_FIG_TOP_N) %>%
    dplyr::group_by(family_id) %>%
    dplyr::mutate(n_in_top = dplyr::n(), best_rank_in_family = min(rank, na.rm = TRUE)) %>%
    dplyr::ungroup()

  multi_df <- seed_fig_df %>% dplyr::filter(n_in_top > 1)

  n_families_top <- dplyr::n_distinct(seed_fig_df$family_id)
  n_shared       <- dplyr::n_distinct(multi_df$family_id)

  cat("\nSeed-family redundancy in the top", SEED_FIG_TOP_N, "candidates:\n")
  cat("  distinct seed families :", n_families_top, "\n")
  cat("  families with >1 member:", n_shared, "\n")

  save_table(
    seed_fig_df %>%
      dplyr::select(rank, mirna, family_id, n_in_top,
                    best_rank_in_family, integrated_priority_score) %>%
      dplyr::arrange(best_rank_in_family, family_id, rank),
    "seed_redundancy_top"
  )

  if (nrow(multi_df) > 0) {

    plot_df <- multi_df %>%
      dplyr::mutate(
        seed_label = ifelse(
          grepl("^SEED_", family_id),
          paste0("seed ", sub("^SEED_", "", family_id)),
          gsub("^JAC_", "target-overlap group ", family_id)
        ),
        family_label = paste0(seed_label, "  (", n_in_top, " miRNAs)")
      ) %>%
      dplyr::mutate(
        family_label = stats::reorder(family_label, -best_rank_in_family)
      )

    p_seed <- ggplot2::ggplot(plot_df, ggplot2::aes(x = rank, y = family_label)) +
      ggplot2::geom_line(ggplot2::aes(group = family_label),
                         color = "#C6DBEF", linewidth = 2.4, lineend = "round") +
      ggplot2::geom_point(color = "#2171B5", size = 3.4) +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = mirna),
        size = 3.9, direction = "y", nudge_y = 0.28,
        segment.color = "grey70", segment.size = 0.3, max.overlaps = 30,
        seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "seed_family_redundancy")
      ) +
      ggplot2::scale_x_continuous(
        limits = c(0, SEED_FIG_TOP_N + 1),
        breaks = scales::pretty_breaks(6)
      ) +
      pub_theme() +
      ggplot2::labs(
        title = "miRNA candidates sharing a seed family",
        subtitle = paste0(
          "Among the top ", SEED_FIG_TOP_N, " candidates there are only ",
          n_families_top, " distinct seed families;\n", n_shared,
          " families contribute more than one candidate. Same seed = largely the\n",
          "same target set, so these rows are not independent evidence."
        ),
        x = "Rank in the integrated priority ranking",
        y = NULL,
        caption = "All other figures and tables use the full, uncollapsed ranking."
      ) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_blank(),
        plot.caption = ggplot2::element_text(hjust = 0)
      )

    save_pub_plot(
      p_seed, "fig13",
      width = 10,
      height = max(4, 1.1 * n_shared + 2.2)
    )

    cat("  Fig 13 written (seed-family redundancy).\n\n")

  } else {
    message("No seed family contributes more than one candidate in the top ",
            SEED_FIG_TOP_N, "; Fig 13 skipped.")
  }
}


cat("============================================================\n")
cat("PART 3 COMPLETE\n")
cat("============================================================\n")
cat("Main ranking table:\n  ", output_path("ranked_mirnas"), "\n", sep = "")
cat("Results guide:\n  ", file.path(RESULTS_DIR, "README_results_guide.md"), "\n", sep = "")
cat("Exploratory ranking of all scored miRNAs:\n  ", output_path("ranking_unfiltered"), "\n", sep = "")
cat(if (isTRUE(PRIMARY_REQUIRES_NULL_FDR)) "\nFDR-qualified primary candidates:\n" else
      "\nTop of the primary (coverage) ranking; is_program_specific = targeting more specific than chance:\n")
print(
  ranked_miRNAs %>%
    dplyr::select(rank, mirna, candidate_class, integrated_priority_score, program_opposition_score_0_1, mirna_loss_score_0_1, expression_status, dplyr::any_of("is_program_specific"), top_targeted_pathways) %>%
    dplyr::slice_head(n = TOP_N_CONSOLE)
)

# ---- key-results workbook ---------------------------------------------------------------
# openxlsx only builds this convenience copy of the key CSV tables; without it
# the run still completes and every table is in the CSV files.
if (isTRUE(INSTALL_MISSING_PACKAGES) && !requireNamespace("openxlsx", quietly = TRUE)) {
  try(install.packages("openxlsx"), silent = TRUE)
}
try(write_key_workbook(), silent = FALSE)

# Isolated diagnostics are run only after the original ranking is finalized.
# Inputs and outputs from these analyses never participate in candidate scoring.
local({
  modes <- character()
  if (isTRUE(RUN_SPECIFICITY_PLOTS) && NROW(matched_target_null)>0L)
    modes <- c(modes,"specificity")
  if ((isTRUE(RUN_RANKING_ROBUSTNESS) || isTRUE(RUN_RANKING_COMPARISON)) && NROW(ranked_miRNAs)>0L) {
    if (isTRUE(PRIMARY_REQUIRES_NULL_FDR)) {
      log_event("Sensitivity replay skipped because the primary ranking was filtered by specificity.")
    } else {
      if (isTRUE(RUN_RANKING_ROBUSTNESS)) modes <- c(modes,"robustness")
      if (isTRUE(RUN_RANKING_COMPARISON)) modes <- c(modes,"comparison")
    }
  }
  if (length(modes)) {
    sys.source(file.path(.promise_code_dir,"40_diagnostics.R"),envir=environment())
    pipeline_diagnostics(dirname(.promise_code_dir),PROJECT_DIR,RESULTS_DIR,DATASET_ID,
                         modes,FIG_DPI,SAVE_PDF,record_output,log_event,COMPARISON_FOCUS_MIRNAS)
  }
})


# =============================================================================
# Reproducibility record. Package versions are captured after every optional
# module has loaded, so they describe the environment that produced the outputs.
# =============================================================================
RUN_END_TIME <- Sys.time()
log_event(paste0("Run completed in ",
                 round(as.numeric(difftime(RUN_END_TIME, RUN_START_TIME, units = "mins")), 2),
                 " minutes."))

.loaded_namespaces <- sort(loadedNamespaces())
.package_versions <- data.frame(
  package = .loaded_namespaces,
  version = vapply(.loaded_namespaces, function(pkg) {
    as.character(utils::packageVersion(pkg))
  }, character(1L)),
  stringsAsFactors = FALSE
)
utils::write.csv(.package_versions, RUN_PACKAGE_VERSION_FILE, row.names = FALSE)
record_output(RUN_PACKAGE_VERSION_FILE)
cat("\n--- sessionInfo() ---\n")
print(utils::sessionInfo())
cat("\nPackage-version table: ", RUN_PACKAGE_VERSION_FILE, "\n", sep = "")
cat("Parameter table: ", RUN_PARAMETER_FILE, "\n", sep = "")
cat("Execution log: ", RUN_LOG_FILE, "\n", sep = "")

write_results_guide()
cat("Results guide: ", file.path(RESULTS_DIR, "README_results_guide.md"), "\n", sep = "")

# Close message output first, then ordinary output, so the log is complete.
try(sink(type = "message"), silent = TRUE)
try(sink(), silent = TRUE)
try(close(.promise_log_connection), silent = TRUE)

