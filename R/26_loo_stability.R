# =============================================================================
# Part 2 | Leave-one-sample-out stability of the gene and pathway signatures.
#
# Each sample is removed in turn; DE (and, for pathways, ranking and GSEA) is
# rerun on the rest. This measures robustness to single-sample removal, not
# replication. Folds with an invalid design are logged and skipped.
# =============================================================================

loo_pathway_skip_record <- function(iteration, removed_sample, reason) {
  # Match the successful-fold schema so an entirely skipped analysis can be
  # saved and filtered without inventing pathway statistics.
  tibble::tibble(
    iteration = iteration,
    removed_sample = removed_sample,
    skipped = TRUE,
    skip_reason = reason,
    pathway_name = NA_character_,
    NES = NA_real_,
    pval = NA_real_,
    padj = NA_real_,
    loo_direction = NA_character_,
    size = NA_integer_
  )
}

loo_stability_summary <- NULL
loo_skip_log <- NULL

run_deseq_once <- function(
    count_mat_sub,
    metadata_sub,
    design_formula_sub,
    covariates_clean,
    group_A,
    group_B,
    fdr_cutoff,
    log2fc_cutoff,
    rank_score_cap
) {

  design_check <- check_design_validity(
    metadata_df = metadata_sub,
    covariates = covariates_clean,
    group_col = "group"
  )

  if (!design_check$valid) {
    return(list(
      result = NULL,
      skipped = TRUE,
      skip_reason = paste(design_check$reasons, collapse = ";")
    ))
  }

  design_formula_sub <- design_check$formula

  coldata_sub <- metadata_sub %>%
    dplyr::select(sample, group, dplyr::all_of(design_check$usable_covariates)) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames("sample") %>%
    as.data.frame()

  for (cv in design_check$usable_covariates) {
    coldata_sub[[cv]] <- droplevels(factor(coldata_sub[[cv]]))
  }

  coldata_sub$group <- droplevels(factor(coldata_sub$group, levels = c(group_A, group_B)))

  count_mat_sub <- count_mat_sub[, rownames(coldata_sub), drop = FALSE]

  if (min(table(coldata_sub$group)) < 2) {
    return(list(result = NULL, skipped = TRUE, skip_reason = "one_group_has_less_than_2_samples_after_subset"))
  }

  dds_sub <- tryCatch({
    DESeq2::DESeqDataSetFromMatrix(
      countData = count_mat_sub,
      colData = coldata_sub,
      design = design_formula_sub
    )
  }, error = function(e) NULL)

  if (is.null(dds_sub)) {
    return(list(result = NULL, skipped = TRUE, skip_reason = "DESeqDataSetFromMatrix_failed"))
  }

  keep_sub <- rowSums(DESeq2::counts(dds_sub) >= CLI$MRNA_MIN_COUNT) >= min(table(coldata_sub$group))
  dds_sub <- dds_sub[keep_sub, ]

  if (nrow(dds_sub) < CLI$GSEA_MIN_RANKED_GENES) {
    return(list(result = NULL, skipped = TRUE, skip_reason = "less_than_100_genes_after_filtering"))
  }

  dds_sub <- tryCatch({
    DESeq2::DESeq(dds_sub, quiet = TRUE)
  }, error = function(e) NULL)

  if (is.null(dds_sub)) {
    return(list(result = NULL, skipped = TRUE, skip_reason = "DESeq_failed"))
  }

  res_sub <- tryCatch({
    DESeq2::results(
      dds_sub,
      contrast = c("group", group_B, group_A),
      alpha = fdr_cutoff
    )
  }, error = function(e) NULL)

  if (is.null(res_sub)) {
    return(list(result = NULL, skipped = TRUE, skip_reason = "DESeq2_results_failed"))
  }

  coef_sub <- get_group_coef_name(dds_sub, "group", group_B, group_A)

  res_sub_shrunk <- NULL

  if (!is.na(coef_sub)) {
    res_sub_shrunk <- tryCatch({
      DESeq2::lfcShrink(dds_sub, coef = coef_sub, type = "apeglm", quiet = TRUE)
    }, error = function(e) NULL)
  }

  if (!is.null(res_sub_shrunk)) {
    lfc_sub <- as.data.frame(res_sub_shrunk) %>%
      tibble::rownames_to_column("gene_key") %>%
      tibble::as_tibble() %>%
      dplyr::select(gene_key, shrunk_log2FC = log2FoldChange)
  } else {
    lfc_sub <- as.data.frame(res_sub) %>%
      tibble::rownames_to_column("gene_key") %>%
      tibble::as_tibble() %>%
      dplyr::select(gene_key, shrunk_log2FC = log2FoldChange)
  }

  res_tbl <- as.data.frame(res_sub) %>%
    tibble::rownames_to_column("gene_key") %>%
    tibble::as_tibble() %>%
    dplyr::select(gene_key, pvalue, padj, stat_value_loo = stat) %>%
    dplyr::left_join(lfc_sub, by = "gene_key") %>%
    dplyr::mutate(
      direction_loo = dplyr::case_when(
        padj <= fdr_cutoff & shrunk_log2FC >= log2fc_cutoff ~ paste0("up_in_", group_B),
        padj <= fdr_cutoff & shrunk_log2FC <= -log2fc_cutoff ~ paste0("down_in_", group_B),
        TRUE ~ "not_significant"
      ),
      rank_score_loo = cap_signed(
        shrunk_log2FC * safe_neglog10(pvalue, cap = rank_score_cap),
        cap = rank_score_cap
      )
    )

  list(
    result = res_tbl,
    skipped = FALSE,
    skip_reason = NA_character_
  )
}

if (RUN_LOO_STABILITY && tolower(DATA_TYPE) == "counts") {

  if (nrow(metadata) > MAX_LOO_SAMPLES) {

    warning("Skipping leave-one-out stability because dataset has more than MAX_LOO_SAMPLES samples.")

  } else {

    cat("Running leave-one-sample-out DE stability...\n")

    if (isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_LOO_STABILITY)) {
      cat("LOO DE stability will run in parallel using", parallel_status$workers, "workers.\n")
      cat("Note: DESeq2 LOO can be memory-heavy when parallelized.\n")
    }

    loo_iteration_results <- parallel_lapply(
      seq_len(nrow(metadata)),
      function(i) {
        sample_removed <- metadata$sample[i]

        metadata_sub <- metadata[-i, , drop = FALSE]
        metadata_sub$group <- droplevels(metadata_sub$group)

        for (cv in COVARIATES_CLEAN) {
          metadata_sub[[cv]] <- droplevels(metadata_sub[[cv]])
        }

        count_sub <- count_mat[, metadata_sub$sample, drop = FALSE]

        res_i <- run_deseq_once(
          count_mat_sub = count_sub,
          metadata_sub = metadata_sub,
          design_formula_sub = design_formula,
          covariates_clean = COVARIATES_CLEAN,
          group_A = GROUP_A,
          group_B = GROUP_B,
          fdr_cutoff = FDR_CUTOFF,
          log2fc_cutoff = LOG2FC_CUTOFF,
          rank_score_cap = RANK_SCORE_CAP
        )

        skip_tbl <- tibble::tibble(
          iteration = i,
          removed_sample = sample_removed,
          skipped = isTRUE(res_i$skipped),
          skip_reason = ifelse(isTRUE(res_i$skipped), res_i$skip_reason, NA_character_),
          remaining_group_counts = paste(names(table(metadata_sub$group)), as.integer(table(metadata_sub$group)), sep = "=", collapse = ";"),
          remaining_covariate_levels = paste(
            COVARIATES_CLEAN,
            vapply(COVARIATES_CLEAN, function(cv) length(unique(metadata_sub[[cv]])), numeric(1)),
            sep = "=",
            collapse = ";"
          )
        )

        result_tbl <- NULL
        if (!isTRUE(res_i$skipped) && !is.null(res_i$result)) {
          result_tbl <- res_i$result %>%
            dplyr::mutate(
              removed_sample = sample_removed,
              iteration = i
            )
        }

        list(skip = skip_tbl, result = result_tbl)
      },
      use_parallel = isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_LOO_STABILITY),
      future_seed = TRUE,
      future_packages = c("dplyr", "tibble", "DESeq2", "apeglm", "SummarizedExperiment", "magrittr")
    )

    loo_skip_list <- lapply(loo_iteration_results, `[[`, "skip")
    loo_results <- lapply(loo_iteration_results, `[[`, "result")

    loo_skip_log <- dplyr::bind_rows(loo_skip_list)

    save_table(loo_skip_log, "loo_skip_log")

    if (any(loo_skip_log$skipped, na.rm = TRUE)) {
      cat("\nWARNING: Some LOO iterations were skipped. See LOO_skipped_iterations_log file.\n")
      print(loo_skip_log %>% dplyr::filter(skipped))
      cat("\n")
    }

    loo_all <- dplyr::bind_rows(loo_results)

    if (nrow(loo_all) > 0) {

      save_table(loo_all, "loo_de_all")

      loo_stability_summary <- loo_all %>%
        dplyr::left_join(
          deg %>%
            dplyr::select(
              gene_key,
              full_shrunk_log2FC = shrunk_log2FC,
              full_padj = padj,
              full_direction = direction,
              full_rank_score = rank_score
            ),
          by = "gene_key"
        ) %>%
        dplyr::group_by(gene_key) %>%
        dplyr::summarise(
          n_loo_successful = dplyr::n_distinct(iteration),
          full_shrunk_log2FC = dplyr::first(full_shrunk_log2FC),
          full_padj = dplyr::first(full_padj),
          full_direction = dplyr::first(full_direction),
          full_rank_score = dplyr::first(full_rank_score),
          median_loo_log2FC = median(shrunk_log2FC, na.rm = TRUE),
          min_loo_log2FC = min(shrunk_log2FC, na.rm = TRUE),
          max_loo_log2FC = max(shrunk_log2FC, na.rm = TRUE),
          loo_significant_frequency = mean(direction_loo == full_direction & direction_loo != "not_significant", na.rm = TRUE),
          loo_same_sign_frequency = mean(sign(shrunk_log2FC) == sign(full_shrunk_log2FC), na.rm = TRUE),
          median_loo_rank_score = median(rank_score_loo, na.rm = TRUE),
          rank_score_IQR = IQR(rank_score_loo, na.rm = TRUE),
          destabilizing_removed_samples = collapse_unique(removed_sample[direction_loo != full_direction], n = 20),
          .groups = "drop"
        ) %>%
        dplyr::mutate(
          stable_signature_gene = full_direction != "not_significant" &
            loo_significant_frequency >= CLI$LOO_GENE_SIGNIFICANT_FREQUENCY_CUTOFF &
            loo_same_sign_frequency >= CLI$LOO_GENE_SIGN_FREQUENCY_CUTOFF
        ) %>%
        dplyr::arrange(dplyr::desc(stable_signature_gene), full_padj)

      save_table(loo_stability_summary, "loo_gene_stability")

      # ------------------------------------------------------------
      # Pathway-level LOO stability: rerun fgsea inside each LOO DE fold.
      # This is robustness to single-sample removal, not independent replication.
      # ------------------------------------------------------------
      loo_pathway_all <- NULL
      loo_pathway_stability_summary <- NULL
      loo_pathway_fold_quality <- NULL

      if (isTRUE(RUN_PATHWAY_LEVEL_LOO)) {
        cat("Running pathway-level LOO stability using fold-specific DE -> rank -> fgsea...\n")

        loo_pathway_list <- lapply(split(loo_all, loo_all$iteration), function(fold_tbl) {
          fold_id <- unique(fold_tbl$iteration)[1]
          removed_sample <- unique(fold_tbl$removed_sample)[1]

          rank_tbl_fold <- fold_tbl %>%
            dplyr::mutate(
              rank_value = dplyr::case_when(
                rank_metric_used_primary == "wald_stat" & !is.na(stat_value_loo) & is.finite(stat_value_loo) ~ stat_value_loo,
                TRUE ~ rank_score_loo
              )
            ) %>%
            dplyr::filter(!is.na(rank_value), is.finite(rank_value), !is.na(gene_key), gene_key != "") %>%
            dplyr::group_by(gene_key) %>%
            dplyr::summarise(rank_value = mean(rank_value, na.rm = TRUE), .groups = "drop") %>%
            dplyr::arrange(dplyr::desc(rank_value), gene_key)

          if (nrow(rank_tbl_fold) < CLI$GSEA_MIN_RANKED_GENES ||
              length(unique(rank_tbl_fold$rank_value)) < CLI$GSEA_MIN_UNIQUE_RANK_VALUES) {
            return(loo_pathway_skip_record(
              fold_id, removed_sample, "too_few_ranked_genes_for_fgsea"
            ))
          }

          rank_vector_fold <- rank_tbl_fold$rank_value
          names(rank_vector_fold) <- rank_tbl_fold$gene_key
          rank_vector_fold <- sort(rank_vector_fold, decreasing = TRUE)
          rank_vector_fold <- rank_vector_fold[!duplicated(names(rank_vector_fold))]
          rank_vector_fold <- rank_vector_fold[is.finite(rank_vector_fold)]

          pathways_fold <- lapply(pathways_by_collection, function(collection) {
            measured <- lapply(collection, intersect, y = names(rank_vector_fold))
            measured[lengths(measured) >= MIN_GS_SIZE & lengths(measured) <= MAX_GS_SIZE]
          })
          pathways_fold <- Filter(length, pathways_fold)
          if (!length(pathways_fold)) {
            return(loo_pathway_skip_record(
              fold_id, removed_sample, "no_gene_sets_after_fold_filtering"
            ))
          }

          collection_results <- lapply(names(pathways_fold), function(collection) {
            run_collection_fgsea(
              pathways_fold[[collection]], rank_vector_fold, collection,
              paste0("LOO::", removed_sample)
            )
          })
          if (any(lengths(collection_results) == 0L) ||
              any(vapply(collection_results, nrow, integer(1)) == 0L)) {
            return(loo_pathway_skip_record(fold_id, removed_sample, "fgsea_collection_failed"))
          }

          dplyr::bind_rows(collection_results) %>%
            dplyr::mutate(
              iteration = fold_id,
              removed_sample = removed_sample,
              skipped = FALSE,
              skip_reason = NA_character_,
              loo_direction = nes_direction(NES, none = "neutral")
            ) %>%
            dplyr::select(iteration, removed_sample, skipped, skip_reason, pathway_name, fgsea_collection,
                          NES, pval, padj, loo_direction, size)
        })

        loo_pathway_all <- dplyr::bind_rows(loo_pathway_list)

        save_table(loo_pathway_all, "loo_pathway_all")

        loo_pathway_valid <- loo_pathway_all %>%
          dplyr::filter(!skipped, !is.na(pathway_name), !is.na(NES), !is.na(padj))

        if (nrow(loo_pathway_valid) == 0L) {
          log_event(
            "Pathway-level LOO stability unavailable: no valid pathway results; see the skipped-fold records.",
            level = "WARNING"
          )
        }

        loo_pathway_fold_quality <- loo_all %>%
          dplyr::group_by(iteration, removed_sample) %>%
          dplyr::summarise(
            n_ranked_genes = sum(!is.na(rank_score_loo) | !is.na(stat_value_loo), na.rm = TRUE),
            n_genes_FDR_0_05 = sum(padj <= 0.05, na.rm = TRUE),
            n_genes_FDR_0_10 = sum(padj <= 0.10, na.rm = TRUE),
            n_genes_FDR_0_25 = sum(padj <= 0.25, na.rm = TRUE),
            n_up_genes_FDR_cutoff = sum(direction_loo == paste0("up_in_", GROUP_B), na.rm = TRUE),
            n_down_genes_FDR_cutoff = sum(direction_loo == paste0("down_in_", GROUP_B), na.rm = TRUE),
            .groups = "drop"
          ) %>%
          dplyr::left_join(
            loo_skip_log %>% dplyr::select(iteration, remaining_group_counts, remaining_covariate_levels),
            by = "iteration"
          )

        save_table(loo_pathway_fold_quality, "loo_fold_quality")

        if (nrow(loo_pathway_valid) > 0) {
          total_successful_pathway_folds <- dplyr::n_distinct(loo_pathway_valid$iteration)

          loo_pathway_stability_summary <- loo_pathway_valid %>%
            dplyr::left_join(
              gsea_df %>%
                dplyr::select(
                  pathway_name,
                  full_NES = NES,
                  full_FDR = padj,
                  full_direction = direction,
                  full_strict_significant = strict_significant,
                  full_exploratory_significant = exploratory_significant
                ),
              by = "pathway_name"
            ) %>%
            dplyr::group_by(pathway_name) %>%
            dplyr::summarise(
              n_loo_successful = dplyr::n_distinct(iteration),
              total_successful_pathway_folds = total_successful_pathway_folds,
              full_NES = dplyr::first(full_NES),
              full_FDR = dplyr::first(full_FDR),
              full_direction = dplyr::first(full_direction),
              full_strict_significant = dplyr::first(full_strict_significant),
              full_exploratory_significant = dplyr::first(full_exploratory_significant),
              median_loo_NES = median(NES, na.rm = TRUE),
              min_loo_NES = min(NES, na.rm = TRUE),
              max_loo_NES = max(NES, na.rm = TRUE),
              loo_same_direction_frequency = mean(loo_direction == full_direction, na.rm = TRUE),
              loo_significant_frequency = mean(padj <= LOO_PATHWAY_FDR_CUTOFF, na.rm = TRUE),
              loo_significant_same_direction_frequency = mean(padj <= LOO_PATHWAY_FDR_CUTOFF & loo_direction == full_direction, na.rm = TRUE),
              destabilizing_removed_samples = collapse_unique(removed_sample[loo_direction != full_direction | padj > LOO_PATHWAY_FDR_CUTOFF], n = 20),
              .groups = "drop"
            ) %>%
            dplyr::mutate(
              stable_pathway_signature = full_exploratory_significant %in% TRUE &
                loo_same_direction_frequency >= LOO_DIRECTION_STABLE_CUTOFF &
                loo_significant_same_direction_frequency >= LOO_SIGNIFICANT_STABLE_CUTOFF,
              loo_interpretation = "robust_to_single_sample_removal_not_independent_replication"
            ) %>%
            dplyr::arrange(dplyr::desc(stable_pathway_signature), full_FDR, dplyr::desc(abs(full_NES)))

          save_table(loo_pathway_stability_summary, "loo_pathway_stability")
        }
      }

      cat("LOO stability completed.\n\n")

    } else {
      warning("LOO DE stability produced no successful iterations.")
    }
  }
}



