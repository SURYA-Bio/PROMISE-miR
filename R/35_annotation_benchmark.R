# =============================================================================
# Part 3 | Annotation and benchmarking of the ranking.
#
# Seed-family collapse, evidence tiers and DepMap annotation (none of which
# changes the score), simple baseline rankings, and recovery of the curated
# gold-standard miRNAs.
# =============================================================================

# ---- seed-family collapse -----------------------------------------------------------
# Same-seed miRNAs (e.g. miR-15a-5p/miR-424-5p) share most targets and are not
# independent discoveries; one representative per family is reported.

read_mirbase_seeds <- function(fa_path, seed_start = SEED_START, seed_end = SEED_END) {
  if (!file.exists(fa_path)) return(NULL)

  fa <- readLines(fa_path, warn = FALSE)
  hdr_idx <- grep("^>", fa)
  if (length(hdr_idx) == 0) return(NULL)

  nm  <- sub("^>\\s*", "", fa[hdr_idx])
  nm  <- sub("\\s.*$", "", nm)
  seq <- fa[hdr_idx + 1L]

  keep <- grepl("^hsa-", nm) & !is.na(seq)
  if (!any(keep)) return(NULL)

  tibble::tibble(
    mirna_fa   = nm[keep],
    mature_seq = toupper(gsub("U", "T", seq[keep]))
  ) %>%
    dplyr::mutate(
      mirna_key = normalize_mirna_key(mirna_fa),
      seed_seq  = substr(mature_seq, seed_start, seed_end)
    ) %>%
    dplyr::filter(nchar(seed_seq) == (seed_end - seed_start + 1L)) %>%
    dplyr::distinct(mirna_key, .keep_all = TRUE)
}

assign_families_by_jaccard <- function(keys, target_map, cutoff = FAMILY_FALLBACK_JACCARD) {
  keys <- keys[keys %in% names(target_map)]
  if (length(keys) < 2) return(NULL)

  n <- length(keys)
  d <- matrix(1, n, n, dimnames = list(keys, keys))
  for (i in seq_len(n)) {
    a <- target_map[[keys[i]]]
    for (j in seq_len(n)) {
      b <- target_map[[keys[j]]]
      if (length(a) && length(b)) {
        d[i, j] <- 1 - length(intersect(a, b)) / length(union(a, b))
      }
    }
  }
  cl <- stats::hclust(stats::as.dist(d), method = "average")
  grp <- stats::cutree(cl, h = 1 - cutoff)
  tibble::tibble(mirna_key = keys, family_id = paste0("JAC_", grp))
}

if (isTRUE(RUN_SEED_FAMILY_COLLAPSE)) {

  seed_tbl <- read_mirbase_seeds(MIRBASE_MATURE_FA)
  family_method <- "seed_sequence_miRBase"

  if (is.null(seed_tbl)) {
    warning("miRBase mature.fa not found at ", MIRBASE_MATURE_FA,
            " - falling back to target-set Jaccard families.", immediate. = TRUE)
    family_method <- "target_jaccard_fallback"

    fallback_keys <- ranked_miRNAs %>%
      dplyr::arrange(rank) %>%
      dplyr::slice_head(n = min(FAMILY_FALLBACK_MAX_MIRNAS, nrow(.))) %>%
      dplyr::pull(mirna_key)

    tmap <- mt_universe %>%
      dplyr::filter(mirna_key %in% fallback_keys) %>%
      dplyr::group_by(mirna_key) %>%
      dplyr::summarise(g = list(unique(target)), .groups = "drop")
    target_map <- stats::setNames(tmap$g, tmap$mirna_key)

    fam_tbl <- assign_families_by_jaccard(fallback_keys, target_map)
    if (is.null(fam_tbl)) fam_tbl <- tibble::tibble(mirna_key = character(), family_id = character())
  } else {
    fam_tbl <- seed_tbl %>%
      dplyr::select(mirna_key, seed_seq) %>%
      dplyr::mutate(family_id = paste0("SEED_", seed_seq))
  }

  ranked_miRNAs <- ranked_miRNAs %>%
    dplyr::left_join(fam_tbl, by = "mirna_key") %>%
    dplyr::mutate(
      family_method = family_method,
      # miRNAs with no family assignment are their own singleton family
      family_id = dplyr::coalesce(family_id, paste0("SINGLETON_", mirna_key))
    ) %>%
    dplyr::group_by(family_id) %>%
    dplyr::mutate(
      family_size = dplyr::n(),
      family_members = collapse_values(mirna, n = 12),
      family_best_score = max(integrated_priority_score, na.rm = TRUE),
      is_family_representative =
        integrated_priority_score == family_best_score &
        !duplicated(integrated_priority_score == family_best_score)
    ) %>%
    dplyr::ungroup()

  # Family-collapsed candidate list: this is what goes in the manuscript.
  ranked_miRNAs_families <- ranked_miRNAs %>%
    dplyr::filter(is_family_representative) %>%
    dplyr::arrange(rank) %>%
    dplyr::mutate(family_rank = dplyr::row_number())

  save_table(ranked_miRNAs_families, "ranked_families")
  save_table(
    ranked_miRNAs %>%
      dplyr::select(rank, mirna, mirna_key, family_id, family_size,
                    family_members, is_family_representative,
                    integrated_priority_score),
    "seed_family_assignments"
  )

  .collapsed <- nrow(ranked_miRNAs) - nrow(ranked_miRNAs_families)
  cat("Seed-family collapse (method:", family_method, ")\n")
  cat("  miRNAs ranked           :", nrow(ranked_miRNAs), "\n")
  cat("  distinct families       :", nrow(ranked_miRNAs_families), "\n")
  cat("  redundant members hidden:", .collapsed, "\n")
  cat("  multi-member families in top 25:\n")
  print(
    ranked_miRNAs %>%
      dplyr::filter(rank <= TOP_N_CANDIDATES, family_size > 1) %>%
      dplyr::select(rank, mirna, family_id, family_size, family_members)
  )
  cat("\n")
}


# ---- candidate evidence tiers -----------------------------------------------
# Tier A = miRNA measured, significantly and strongly lost in group B, present
#          in group A, and (by default) at least one reporter-validated or
#          curated site-specific target in a program enriched in group B
#          (--tier-a-target-evidence)
# Tier B = measured and lost or trending down, but not Tier A
# Tier C = measured, not lost
# Tier D = not measured in the miRNA data (annotation only)
# ------------------------------------------------------------

if (isTRUE(RUN_CANDIDATE_EVIDENCE_TIER)) {

  ranked_miRNAs <- ranked_miRNAs %>%
    dplyr::mutate(
      .measured = !is.na(mirna_log2FC_group_b_vs_group_a) &
        !("expression_status" %in% names(.) &
          expression_status == "low_abundance_not_scored"),
      .sig_down = .measured &
        !is.na(mirna_padj) & mirna_padj <= TIER_A_MIRNA_PADJ &
        mirna_log2FC_group_b_vs_group_a < 0,
      .trend_down = .measured &
        mirna_log2FC_group_b_vs_group_a <= TIER_B_MIRNA_LFC,
      # Tier A combines expression loss with prior evidence for a specific
      # target site in an active program. Database evidence may come from
      # another biological system.
      .group_a_ok = !is.na(group_a_mean_expr) &
        group_a_mean_expr >= MIRNA_MIN_GROUP_A_MEAN,
      .big_effect = !is.na(mirna_log2FC_group_b_vs_group_a) &
        abs(mirna_log2FC_group_b_vs_group_a) >= TIER_A_MIN_ABS_LFC,
      .has_direct_target = switch(TIER_A_TARGET_EVIDENCE,
        reporter = dplyr::coalesce(n_reporter_or_site_active_targets, 0L) >= 1L,
        site_specific = dplyr::coalesce(n_site_specific_active_targets, 0L) >= 1L,
        none = TRUE),
      .tier_a = .sig_down & .group_a_ok & .big_effect & .has_direct_target,
      .tier_b = !.tier_a & .measured & (.sig_down | .trend_down),
      .tier_c = !.tier_a & !.tier_b & .measured,

      evidence_tier_candidate = dplyr::case_when(
        .tier_a ~ "A_restoration_candidate",
        .tier_b ~ "B_probable_lost_weaker_support",
        .tier_c ~ "C_measured_not_lost_overexpression_not_restoration",
        TRUE    ~ "D_annotation_only_not_measured"
      ),
      evidence_tier_short = dplyr::case_when(
        .tier_a ~ "A",
        .tier_b ~ "B",
        .tier_c ~ "C",
        TRUE    ~ "D"
      )
    ) %>%
    dplyr::select(-.measured, -.sig_down, -.trend_down,
                  -.group_a_ok, -.big_effect, -.has_direct_target,
                  -.tier_a, -.tier_b, -.tier_c)

  if (!is.null(get0("ranked_miRNAs_families"))) {
    ranked_miRNAs_families <- ranked_miRNAs_families %>%
      dplyr::select(-dplyr::any_of(c("evidence_tier_candidate", "evidence_tier_short"))) %>%
      dplyr::left_join(
        ranked_miRNAs %>% dplyr::select(mirna_key, evidence_tier_candidate, evidence_tier_short),
        by = "mirna_key"
      )
  }

  save_table(
    ranked_miRNAs %>%
      dplyr::select(rank, mirna, evidence_tier_short, evidence_tier_candidate,
                    expression_status, dplyr::any_of(c("group_a_mean_expr",
                    "group_b_mean_expr", "n_reporter_or_site_active_targets", "n_site_specific_active_targets",
                    "n_programs_engaged", "mean_program_depth_fraction")),
                    mirna_log2FC_group_b_vs_group_a, mirna_padj,
                    integrated_priority_score),
    "evidence_tiers"
  )

  cat("Candidate evidence tiers:\n")
  print(ranked_miRNAs %>% dplyr::count(evidence_tier_candidate, name = "n_miRNAs"))
  cat("\nTier A candidates in top 25:\n")
  print(
    ranked_miRNAs %>%
      dplyr::filter(rank <= TOP_N_CANDIDATES, evidence_tier_short == "A") %>%
      dplyr::select(rank, mirna, mirna_log2FC_group_b_vs_group_a, mirna_padj)
  )
  cat("\n")
}


# ---- DepMap dependency and essentiality annotation --------------------------
# Needs: CRISPRGeneEffect.csv, Model.csv, optionally
# CRISPRInferredCommonEssentials.csv from depmap.org/portal/download.
# Annotates basal CRISPR fitness and essential-gene targeting for each
# candidate, with an explicit dependency scope and essentiality basis.
# ------------------------------------------------------------

if (isTRUE(RUN_DEPMAP_ANNOTATION) && file.exists(DEPMAP_GENE_EFFECT_FILE)) {

  cat("Loading DepMap CRISPR gene effect ...\n")

  ge <- data.table::fread(DEPMAP_GENE_EFFECT_FILE) %>% as.data.frame()
  rownames(ge) <- ge[[1]]
  ge <- ge[, -1, drop = FALSE]
  # DepMap columns look like "TP53 (7157)" - strip the Entrez suffix.
  colnames(ge) <- p3_clean_gene_symbol(sub("\\s*\\(.*\\)$", "", colnames(ge)))

  has_context_query <- !is.na(DEPMAP_LINEAGE) || !is.na(DEPMAP_PRIMARY_DISEASE)
  needs_models <- has_context_query || !is.na(DEPMAP_MODEL_QUERY)
  models <- if (needs_models && file.exists(DEPMAP_MODEL_FILE)) {
    data.table::fread(DEPMAP_MODEL_FILE) %>% tibble::as_tibble()
  } else NULL
  depmap_context <- "pan-cancer"
  model_effect <- NULL
  depmap_model_id <- NA_character_
  if (!is.null(models)) {
    lin_col <- find_col(colnames(models), c("oncotreelineage", "lineage"))
    dis_col <- find_col(colnames(models),
                            c("oncotreeprimarydisease", "primary_disease", "primarydisease"))
    id_col  <- find_col(colnames(models), c("modelid", "depmap_id", "dep_map_id"))
    matching_models <- function(column, query) {
      if (is.na(id_col) || is.na(column) || is.na(query)) return(character())
      hits <- grepl(query, models[[column]], ignore.case = TRUE)
      intersect(models[[id_col]][which(hits)], rownames(ge))
    }
    if (!is.na(DEPMAP_MODEL_QUERY)) {
      model_name_col <- find_col(colnames(models), c(
        "strippedcelllinename", "celllinename", "ccle_name", "stripped_cell_line_name"
      ))
      hits <- matching_models(model_name_col, DEPMAP_MODEL_QUERY)
      if (length(hits) == 1L) {
        depmap_model_id <- hits[1L]
        model_effect <- tibble::tibble(
          gene_key = colnames(ge),
          model_gene_effect = as.numeric(ge[depmap_model_id, ])
        )
      } else {
        warning("DepMap model query matched ", length(hits),
                " models with CRISPR data. A unique match is required for model-specific values.",
                call. = FALSE)
      }
    }
    if (has_context_query) {
      keep_ids <- matching_models(lin_col, DEPMAP_LINEAGE)
      match_field <- paste0("OncotreeLineage ~ ", DEPMAP_LINEAGE)
      if (length(keep_ids) < 5L && !is.na(DEPMAP_PRIMARY_DISEASE)) {
        keep_ids <- matching_models(dis_col, DEPMAP_PRIMARY_DISEASE)
        match_field <- paste0("OncotreePrimaryDisease ~ ", DEPMAP_PRIMARY_DISEASE)
      }
      if (length(keep_ids) >= 5L) {
        ge <- ge[keep_ids, , drop = FALSE]
        depmap_context <- match_field
      }
    }
  } else if (needs_models) {
    warning("DepMap model metadata is missing: ", DEPMAP_MODEL_FILE, call. = FALSE)
  }
  if (has_context_query && identical(depmap_context, "pan-cancer")) {
    DEPMAP_LINEAGE_FALLBACK <- TRUE
    depmap_context <- "pan-cancer fallback"
    warning("DepMap context needs at least five matching CRISPR models. Using pan-cancer summaries.",
            call. = FALSE)
  }
  cat("  DepMap context: ", depmap_context, " (", nrow(ge), " models)\n", sep = "")

  gene_effect_summary <- tibble::tibble(
    gene_key = colnames(ge),
    mean_gene_effect = suppressWarnings(colMeans(ge, na.rm = TRUE))
  ) %>%
    dplyr::filter(!is.na(gene_key), gene_key != "", is.finite(mean_gene_effect)) %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(mean_gene_effect = min(mean_gene_effect), .groups = "drop") %>%
    dplyr::mutate(is_dependency = mean_gene_effect <= DEPMAP_DEPENDENCY_CUTOFF)

  # Prevalence across lineage models is more interpretable and more
  # robust to a single outlier cell line than the mean effect alone.
  .prev <- tibble::tibble(
    gene_key = colnames(ge),
    lineage_dependency_prevalence =
      suppressWarnings(colMeans(ge <= DEPMAP_DEPENDENCY_CUTOFF, na.rm = TRUE))
  ) %>%
    dplyr::filter(!is.na(gene_key), gene_key != "") %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(lineage_dependency_prevalence =
                       if (any(is.finite(lineage_dependency_prevalence))) {
                         max(lineage_dependency_prevalence, na.rm = TRUE)
                       } else NA_real_, .groups = "drop")

  gene_effect_summary <- gene_effect_summary %>%
    dplyr::left_join(.prev, by = "gene_key")

  if (!is.null(model_effect)) {
    gene_effect_summary <- gene_effect_summary %>%
      dplyr::left_join(
        model_effect %>%
          dplyr::group_by(gene_key) %>%
          dplyr::summarise(model_gene_effect = if (any(is.finite(model_gene_effect))) {
            min(model_gene_effect, na.rm = TRUE)
          } else NA_real_, .groups = "drop"),
        by = "gene_key"
      ) %>%
      dplyr::mutate(
        model_is_dependency = model_gene_effect <= DEPMAP_DEPENDENCY_CUTOFF
      )
  } else {
    gene_effect_summary <- gene_effect_summary %>%
      dplyr::mutate(model_gene_effect = NA_real_, model_is_dependency = NA)
  }

  if (file.exists(DEPMAP_COMMON_ESSENTIAL_FILE)) {
    ess_raw <- data.table::fread(DEPMAP_COMMON_ESSENTIAL_FILE) %>% tibble::as_tibble()
    ess_genes <- p3_clean_gene_symbol(sub("\\s*\\(.*\\)$", "", ess_raw[[1]]))
    gene_effect_summary <- gene_effect_summary %>%
      dplyr::mutate(is_common_essential = gene_key %in% ess_genes,
                    common_essential_basis = "DepMap common-essentials list")
  } else {
    message("Common-essentials file not found; using mean gene effect <= ",
            DEPMAP_ESSENTIAL_CUTOFF, " as a proxy (not the same as DepMap's list).")
    gene_effect_summary <- gene_effect_summary %>%
      dplyr::mutate(is_common_essential = mean_gene_effect <= DEPMAP_ESSENTIAL_CUTOFF,
                    common_essential_basis = paste0("proxy: mean gene effect <= ", DEPMAP_ESSENTIAL_CUTOFF))
  }

  gene_effect_summary <- gene_effect_summary %>%
    dplyr::mutate(depmap_context = depmap_context, depmap_model_id = depmap_model_id)
  save_table(gene_effect_summary, "depmap_gene_effect")

  # Driver signal: are a miRNA's ACTIVE-PROGRAM targets real dependencies?
  active_targets_by_mirna <- active_target_hits_all %>%
    dplyr::distinct(mirna_key, target)

  depmap_mirna <- active_targets_by_mirna %>%
    dplyr::left_join(gene_effect_summary, by = c("target" = "gene_key")) %>%
    dplyr::left_join(
      mt_universe %>% dplyr::distinct(mirna_key, target, conf_weight),
      by = c("mirna_key", "target")
    ) %>%
    dplyr::mutate(conf_weight = dplyr::coalesce(conf_weight, 1)) %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(
      n_active_targets_with_depmap = sum(!is.na(mean_gene_effect)),
      n_dependency_targets = sum(is_dependency, na.rm = TRUE),
      mean_target_gene_effect = mean(mean_gene_effect, na.rm = TRUE),
      # Three separately interpretable dependency views. NA (unknown) when no
      # target has DepMap data, rather than a dependency fraction of zero.
      weighted_model_dependency_fraction = {
        .den <- sum(conf_weight[!is.na(model_is_dependency)], na.rm = TRUE)
        if (.den > 0) sum(conf_weight * as.numeric(model_is_dependency), na.rm = TRUE) / .den else NA_real_
      },
      weighted_lineage_dependency_fraction = {
        .den <- sum(conf_weight[!is.na(lineage_dependency_prevalence)], na.rm = TRUE)
        if (.den > 0) sum(conf_weight * lineage_dependency_prevalence, na.rm = TRUE) / .den else NA_real_
      },
      n_model_dependency_targets = if (any(!is.na(model_is_dependency))) {
        sum(model_is_dependency, na.rm = TRUE)
      } else NA_integer_,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dependency_target_fraction = dplyr::if_else(
        n_active_targets_with_depmap > 0,
        n_dependency_targets / n_active_targets_with_depmap, NA_real_
      ),
      # A raw dependency COUNT simply rewards miRNAs with more
      # targets. Rank the fraction instead so it is target-count adjusted.
      dependency_score_0_1 = p3_rank01(dplyr::coalesce(dependency_target_fraction, 0))
    )

  # Liability signal: how much of the FULL target set is common-essential?
  essential_liability <- mt_universe %>%
    dplyr::distinct(mirna_key, target) %>%
    dplyr::left_join(gene_effect_summary, by = c("target" = "gene_key")) %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(
      n_targets_with_depmap = sum(!is.na(mean_gene_effect)),
      n_essential_targets = sum(is_common_essential, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      essential_target_fraction = dplyr::if_else(
        n_targets_with_depmap > 0,
        n_essential_targets / n_targets_with_depmap, NA_real_
      ),
      common_essential_target_burden = dplyr::case_when(
        is.na(essential_target_fraction)   ~ "unknown",
        essential_target_fraction >= DEPMAP_HIGH_BURDEN_CUTOFF ~ "high_essential_target_burden",
        essential_target_fraction >= DEPMAP_MODERATE_BURDEN_CUTOFF ~ "moderate_essential_target_burden",
        TRUE                                ~ "low_essential_target_burden"
      )
    )

  ranked_miRNAs <- ranked_miRNAs %>%
    dplyr::left_join(depmap_mirna, by = "mirna_key") %>%
    dplyr::left_join(essential_liability, by = "mirna_key")

  if (!is.null(get0("ranked_miRNAs_families"))) {
    ranked_miRNAs_families <- ranked_miRNAs_families %>%
      dplyr::select(-dplyr::any_of(c(
        "n_dependency_targets", "dependency_target_fraction", "dependency_score_0_1",
        "mean_target_gene_effect", "n_model_dependency_targets",
        "weighted_model_dependency_fraction", "weighted_lineage_dependency_fraction",
        "n_essential_targets", "essential_target_fraction", "common_essential_target_burden"
      ))) %>%
      dplyr::left_join(
        ranked_miRNAs %>% dplyr::select(
          mirna_key, n_dependency_targets, dependency_target_fraction,
          dependency_score_0_1, mean_target_gene_effect,
          n_model_dependency_targets, weighted_model_dependency_fraction,
          weighted_lineage_dependency_fraction,
          n_essential_targets, essential_target_fraction, common_essential_target_burden
        ),
        by = "mirna_key"
      )
  }

  save_table(
    ranked_miRNAs %>%
      dplyr::select(rank, mirna, dplyr::any_of(c(
        "n_dependency_targets", "dependency_target_fraction", "mean_target_gene_effect",
        "n_model_dependency_targets", "weighted_model_dependency_fraction",
        "weighted_lineage_dependency_fraction",
        "n_essential_targets", "essential_target_fraction", "common_essential_target_burden"
      ))) %>%
      dplyr::mutate(
        depmap_context = depmap_context, depmap_model_id = depmap_model_id,
        common_essential_basis = dplyr::first(gene_effect_summary$common_essential_basis)
      ),
    "depmap_mirna"
  )

  dep_plot_df <- ranked_miRNAs %>%
    dplyr::filter(rank <= TOP_N_CANDIDATES, !is.na(dependency_target_fraction))

  if (nrow(dep_plot_df) > 0) {
    p_dep <- ggplot2::ggplot(
      dep_plot_df,
      ggplot2::aes(x = dependency_target_fraction,
                   y = stats::reorder(mirna, dependency_target_fraction))
    ) +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = dependency_target_fraction, yend = mirna),
        color = "grey80", linewidth = 1
      ) +
      ggplot2::geom_point(ggplot2::aes(color = common_essential_target_burden, size = n_dependency_targets)) +
      ggplot2::scale_color_manual(values = c(
        low_essential_target_burden      = "#1baf7a",
        moderate_essential_target_burden = "#e8a33d",
        high_essential_target_burden     = "#e34948",
        unknown                          = "grey60"
      ),
      breaks = c("low_essential_target_burden",
                 "moderate_essential_target_burden",
                 "high_essential_target_burden", "unknown"),
      labels = c("Low", "Moderate", "High", "Unknown"),
      name = "Essential-target\nburden") +
      ggplot2::scale_size_continuous(name = "Dependency\ntargets") +
      pub_theme() +
      ggplot2::labs(
        title = "DepMap basal-fitness annotation of candidate targets",
        subtitle = paste0(
          "Basal CRISPR fitness across ", nrow(ge), " models (", depmap_context, ")\n",
          "Essentiality basis: ", dplyr::first(gene_effect_summary$common_essential_basis)
        ),
        x = "Dependency target fraction", y = NULL
      )

    save_pub_plot(p_dep, "fig10_depmap", width = 10, height = 7)
  }

  cat("DepMap annotation complete.\n\n")

} else if (isTRUE(RUN_DEPMAP_ANNOTATION)) {
  message("DepMap gene effect file not found; skipping DepMap annotation. Expected: ",
          DEPMAP_GENE_EFFECT_FILE)
}


# ---- baseline rankings ------------------------------------------------------
# No new data required. Shows what the scoring machinery buys over
# two much simpler rankings computed on the SAME dataset:
#   (a) miRNA differential expression alone
#   (b) plain hypergeometric enrichment of targets in up-DEGs
# ------------------------------------------------------------

if (isTRUE(RUN_BASELINE_RANKINGS)) {

  # Use the full scored cohort for every method, even when no miRNA qualifies.
  .baseline_source <- ranked_miRNAs_unfiltered
  log_event(paste0("Baselines and the benchmark are evaluated on the full ranking (",
                   nrow(.baseline_source), " miRNAs; primary ranking basis: ",
                   PRIMARY_RANKING_BASIS, ")."))

  baseline_logfc <- .baseline_source %>%
    dplyr::transmute(
      mirna_key, mirna,
      baseline_logfc_score = -mirna_log2FC_group_b_vs_group_a
    )

  N_universe <- length(unique(target_gate_universe))
  K_up <- length(intersect(up_genes, target_gate_universe))

  baseline_hyper <- mt_universe %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(
      mirna = dplyr::first(mirna),
      n_targets = dplyr::n_distinct(target),
      n_up_hits = dplyr::n_distinct(target[target %in% up_genes]),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_targets >= MIN_TARGETS_IN_GENE_UNIVERSE) %>%
    dplyr::mutate(
      hyper_p = stats::phyper(
        q = n_up_hits - 1, m = K_up,
        n = N_universe - K_up, k = n_targets, lower.tail = FALSE
      ),
      hyper_fdr = stats::p.adjust(hyper_p, method = "BH"),
      baseline_hyper_score = -log10(hyper_p + 1e-300)
    )

  baseline_compare <- .baseline_source %>%
    dplyr::select(mirna_key, mirna, rank,
                  promise_score = integrated_priority_score,
                  specificity_q, is_program_specific = is_program_specific) %>%
    dplyr::left_join(baseline_logfc %>% dplyr::select(-mirna), by = "mirna_key") %>%
    dplyr::left_join(baseline_hyper %>% dplyr::select(-mirna), by = "mirna_key") %>%
    dplyr::mutate(
      # Gate status is carried as an annotation so the benchmark can be split
      # by it, rather than being applied as a filter before the comparison.
      in_primary_ranking = mirna_key %in% ranked_miRNAs$mirna_key,
      promise_rank = dplyr::min_rank(dplyr::desc(promise_score)),
      logfc_rank   = dplyr::min_rank(dplyr::desc(baseline_logfc_score)),
      hyper_rank   = dplyr::min_rank(dplyr::desc(baseline_hyper_score)),
      rank_shift_vs_hyper = hyper_rank - promise_rank,
      rank_shift_vs_logfc = logfc_rank - promise_rank
    ) %>%
    dplyr::arrange(promise_rank)

  save_table(baseline_compare, "baseline_compare")

  .sp <- function(a, b) {
    paired <- is.finite(a) & is.finite(b)
    if (sum(paired) < 2L) return(NA_real_)
    suppressWarnings(stats::cor(a[paired], b[paired], method = "spearman"))
  }
  # Ties broken by miRNA name, not by the PROMISE order the table is sorted in.
  topk <- function(col, k) {
    indices <- order(baseline_compare[[col]], baseline_compare$mirna_key, na.last = NA)
    baseline_compare$mirna_key[head(indices, k)]
  }
  overlap <- function(a, b) {
    top_a <- topk(a, BASELINE_TOP_K)
    top_b <- topk(b, BASELINE_TOP_K)
    if (!length(top_a) || !length(top_b)) return(NA_integer_)
    length(intersect(top_a, top_b))
  }

  baseline_summary <- tibble::tibble(
    comparison = c("PROMISE vs hypergeometric", "PROMISE vs miRNA logFC", "hypergeometric vs miRNA logFC"),
    spearman_rho = c(
      .sp(baseline_compare$promise_score, baseline_compare$baseline_hyper_score),
      .sp(baseline_compare$promise_score, baseline_compare$baseline_logfc_score),
      .sp(baseline_compare$baseline_hyper_score, baseline_compare$baseline_logfc_score)
    ),
    top_k_overlap = c(
      overlap("promise_rank", "hyper_rank"),
      overlap("promise_rank", "logfc_rank"),
      overlap("hyper_rank", "logfc_rank")
    ),
    k = BASELINE_TOP_K
  )

  save_table(baseline_summary, "baseline_summary")

  cat("Baseline ranking comparison:\n")
  print(baseline_summary)
  cat("\n")

  p_base <- ggplot2::ggplot(
    baseline_compare %>% dplyr::filter(!is.na(hyper_rank)),
    ggplot2::aes(x = hyper_rank, y = promise_rank)
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, color = "grey70", linetype = "dashed") +
    ggplot2::geom_point(alpha = 0.45, color = "#2171B5", size = 1.6) +
    ggplot2::geom_point(
      data = baseline_compare %>% dplyr::filter(promise_rank <= BASELINE_TOP_K),
      color = "#B2182B", size = 2.2
    ) +
    pub_theme() +
    ggplot2::labs(
      title = "PROMISE-miR vs a simple target-enrichment baseline",
      subtitle = "All scored miRNAs. Red marks the highest exploratory PROMISE-miR ranks.",
      x = "Rank by hypergeometric target enrichment",
      y = "Rank by PROMISE-miR integrated score"
    )

  save_pub_plot(p_base, "fig11", width = 8, height = 7)
}


# ---- gold-standard benchmark ------------------------------------------------
# Needs a curated CSV of miRNAs with published experimental evidence
# of modulating the phenotype in this or a related context.
# See GOLD_STANDARD_FILE above.
# ------------------------------------------------------------

auroc_from_scores <- function(score, is_positive) {
  ok <- !is.na(score) & !is.na(is_positive)
  score <- score[ok]; is_positive <- as.logical(is_positive[ok])
  n_pos <- sum(is_positive); n_neg <- sum(!is_positive)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[is_positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

if (isTRUE(RUN_GOLD_STANDARD_BENCHMARK) && !is.null(benchmark_input) &&
    !is.null(get0("baseline_compare"))) {
  evidence <- benchmark_input$evidence
  gold_sets <- benchmark_input$sets
  descriptive_only <- isTRUE(CLI$BENCHMARK_DESCRIPTIVE_ONLY)
  if (isTRUE(BENCHMARK_REPORT_ALL_CURATED)) {
    gold_sets[["all_curated_SUPPLEMENTARY_mixed_direction"]] <- unique(evidence$mirna_key)
  }
  method_scores <- list(
    `PROMISE-miR` = baseline_compare$promise_score,
    `Hypergeometric baseline` = baseline_compare$baseline_hyper_score,
    `miRNA logFC baseline` = baseline_compare$baseline_logfc_score
  )
  # Recovery uses each method's observed scores and the full positive set.
  # Formal comparisons use the same finite-score cohort for all usable methods.
  method_available <- vapply(method_scores, function(x) any(is.finite(x)), logical(1L))
  common <- rep(TRUE, nrow(baseline_compare))
  for (score in method_scores[method_available]) common <- common & is.finite(score)
  set.seed(SEED_BENCHMARK_BOOTSTRAP)

  summarize_method <- function(scope, method) {
    positives <- gold_sets[[scope]]
    label <- baseline_compare$mirna_key %in% positives
    score <- method_scores[[method]]
    recovery <- benchmark_recovery_summary(score, baseline_compare$mirna_key,
                                           positives, BENCHMARK_PRECISION_K)
    metric_label <- label[common]
    metric_score <- score[common]
    status <- if (!method_available[[method]]) {
      "no_scores_available"
    } else if (descriptive_only) {
      "exploratory_rank_recovery_only"
    } else if (grepl("^all_curated_", scope)) {
      "mixed_direction_rank_recovery_only"
    } else if (!benchmark_metric_available(metric_label, CLI$BENCHMARK_MIN_TOTAL,
                                            CLI$BENCHMARK_MIN_POSITIVES)) {
      "insufficient_common_cohort"
    } else {
      "positive_unlabelled"
    }

    auroc <- ap <- NA_real_
    auroc_ci <- ap_ci <- rep(NA_real_, 2L)
    if (identical(status, "positive_unlabelled")) {
      get_ci <- function(metric) benchmark_metric_interval(
        metric_score, metric_label, metric, CLI$BENCHMARK_BOOTSTRAPS,
        CLI$BENCHMARK_CI_LEVEL
      )
      auroc <- auroc_from_scores(metric_score, metric_label)
      ap <- average_precision_tied(metric_score, metric_label)
      auroc_ci <- get_ci(auroc_from_scores)
      ap_ci <- get_ci(average_precision_tied)
    }
    dplyr::bind_cols(
      tibble::tibble(gold_set = scope, method = method, benchmark_status = status,
                     n_common_candidates = sum(common),
                     n_common_positives = sum(metric_label),
                     auroc = auroc, auroc_lo = auroc_ci[1], auroc_hi = auroc_ci[2],
                     average_precision = ap, ap_lo = ap_ci[1], ap_hi = ap_ci[2]),
      recovery
    )
  }
  benchmark_results <- dplyr::bind_rows(lapply(names(gold_sets), function(scope) {
    dplyr::bind_rows(lapply(names(method_scores), function(method) summarize_method(scope, method)))
  }))
  save_table(benchmark_results, "benchmark")

  if (!descriptive_only) {
    paired_tests <- dplyr::bind_rows(lapply(names(benchmark_input$sets), function(scope) {
      label <- baseline_compare$mirna_key[common] %in% gold_sets[[scope]]
      paired <- function(metric) benchmark_paired_bootstrap(
        method_scores[["PROMISE-miR"]][common], method_scores[["Hypergeometric baseline"]][common],
        label, metric, CLI$BENCHMARK_BOOTSTRAPS, CLI$BENCHMARK_CI_LEVEL,
        CLI$BENCHMARK_MIN_TOTAL, CLI$BENCHMARK_MIN_POSITIVES
      )
      auroc <- paired(auroc_from_scores)
      ap <- paired(average_precision_tied)
      tibble::tibble(
        gold_set = scope, n_positives = sum(label), n_common_candidates = sum(common),
        comparison = "PROMISE minus hypergeometric",
        delta_auroc = auroc[1], delta_auroc_lo = auroc[2], delta_auroc_hi = auroc[3],
        delta_ap = ap[1], delta_ap_lo = ap[2], delta_ap_hi = ap[3],
        auroc_gain_excludes_zero = if (is.finite(auroc[2])) auroc[2] > 0 || auroc[3] < 0 else NA
      )
    }))
    save_table(paired_tests, "benchmark_paired")
  }

  catalogue <- dplyr::distinct(evidence, mirna_key, .keep_all = TRUE) %>%
    dplyr::select(mirna_key, catalogue_mirna = mirna)
  rank_recovery <- catalogue %>%
    dplyr::left_join(
      baseline_compare %>%
        dplyr::select(mirna_key, mirna, promise_rank, hyper_rank, logfc_rank,
                      in_primary_ranking, is_program_specific),
      by = "mirna_key"
    ) %>%
    dplyr::mutate(
      mirna = dplyr::coalesce(mirna, catalogue_mirna),
      reciprocal_rank = 1 / promise_rank,
      in_restore_set = mirna_key %in% gold_sets$restore_any_context,
      in_restore_context_set = mirna_key %in% gold_sets$restore_context,
      in_restore_context_drug_set = mirna_key %in% gold_sets$restore_context_drug,
      context_drug_direction_conflict = mirna_key %in% benchmark_input$conflicts$restore_context_drug,
      scoring_status = ifelse(is.na(promise_rank), "not_in_scorable_ranking", "scored")
    ) %>%
    dplyr::select(-catalogue_mirna) %>%
    dplyr::arrange(promise_rank, mirna_key)
  save_table(rank_recovery, "rank_recovery")

  log_event(paste0("Literature recovery used ", nrow(evidence), " validated input rows. ",
                   "Rank-recovery denominators include curated candidates with missing scores. ",
                   "Other candidates are unlabelled.",
                   if (descriptive_only) " Exploratory mode suppresses AUROC/AP and bootstrap comparisons."))
  print(benchmark_results)

  bench_plot_df <- benchmark_results %>%
    dplyr::filter(is.finite(auroc)) %>%
    dplyr::mutate(
      gold_label = paste0(gold_set, "\n(", n_common_positives,
                          " curated positives among ", n_common_candidates, " candidates)"),
      method = factor(method, levels = rev(names(method_scores)))
    )
  if (nrow(bench_plot_df) > 0) {
    p_bench <- ggplot2::ggplot(bench_plot_df, ggplot2::aes(x = auroc, y = method)) +
      ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey50") +
      ggplot2::geom_errorbar(
        ggplot2::aes(xmin = auroc_lo, xmax = auroc_hi),
        orientation = "y", width = 0.18, color = "grey55"
      ) +
      ggplot2::geom_point(size = 3.2, color = "#2171B5") +
      ggplot2::facet_wrap(~ gold_label, ncol = 1, scales = "free_y") +
      ggplot2::coord_cartesian(xlim = c(0, 1)) +
      pub_theme() +
      ggplot2::labs(
        title = "Recovery of literature-curated positive miRNAs",
        subtitle = paste0("Positive–unlabelled AUROC with ",
                          100 * CLI$BENCHMARK_CI_LEVEL, "% bootstrap intervals"),
        x = "AUROC", y = NULL
      )
    save_pub_plot(p_bench, "fig12", width = 8.5, height = 7.5)
  }
} else if (isTRUE(RUN_GOLD_STANDARD_BENCHMARK)) {
  
  # Say exactly WHY the benchmark was skipped: a missing curated file and a
  # disabled baselines module are different problems with different fixes.
  if (!file.exists(GOLD_STANDARD_FILE)) {
    message(
      "Gold-standard benchmark SKIPPED: curated file not found.\n",
      "  Expected: ", GOLD_STANDARD_FILE, "\n",
      "  Provide a CSV with a miRNA name column (mirna/name) and optional ",
      "direction, cancer_type, drug_context columns, or set --run-gold-standard-benchmark false."
    )
  } else {
    message(
      "Gold-standard benchmark SKIPPED: the baseline-ranking module did not run, ",
      "and the benchmark compares against its ranks.\n",
      "  The curated file WAS found at: ", GOLD_STANDARD_FILE, "\n",
      "  Set --run-baseline-rankings true to enable the benchmark."
    )
  }
  log_event("Gold-standard benchmark skipped; see console message for the specific cause.",
            level = "WARNING")
}
