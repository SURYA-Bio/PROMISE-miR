# =============================================================================
# Part 2 | Pathway-level summaries, sample-level activity and exploratory models.
#
# Direction and themed summaries of the GSEA result, ssGSEA activity per sample
# (with limma and a concordance check against GSEA), an exploratory elastic-net
# classifier with nested leave-one-out, and bootstrap selection stability.
# Positive NES = higher in group B.
# =============================================================================

# ---- pathway-level summaries ------------------------------------------------------

pathway_direction_summary <- gsea_df %>%
  dplyr::filter(padj <= GSEA_FDR_CUTOFF) %>%
  dplyr::group_by(direction) %>%
  dplyr::summarise(
    n_pathways = dplyr::n(),
    mean_NES = mean(NES, na.rm = TRUE),
    median_NES = median(NES, na.rm = TRUE),
    best_FDR = min(padj, na.rm = TRUE),
    top_pathways = collapse_unique(pathway_name[order(padj)], n = 15),
    .groups = "drop"
  ) %>%
  dplyr::arrange(direction, best_FDR)

save_table(pathway_direction_summary, "pathway_direction_summary")

# Targeted pathway-level biology report.
# This does NOT collapse pathways into axes; it only pulls out pathways
# commonly needed for biological interpretation, such as p53 up and G2/M down.

biology_focus_patterns <- c(
  p53_stress_response = "p53|tp53",
  apoptosis_cell_death = "apoptosis|caspase|programmed.cell.death|death.receptor|bcl",
  g2m_checkpoint_mitosis = "g2m|g2.m|mitotic|mitosis|spindle|chromosome.segregation",
  e2f_s_phase_proliferation = "e2f|s.phase|dna.replication|cell.cycle",
  dna_damage_repair = "dna.repair|homologous|mismatch|base.excision|nucleotide.excision|fanconi|atr|atm|damage",
  emt_stemness_plasticity = "emt|epithelial.mesenchymal|stem|stemness|wnt|beta.catenin|notch|hedgehog|tgf",
  mapk_ras_growth = "mapk|erk|ras|raf|egfr|growth.factor|rtk",
  pi3k_akt_mtor = "pi3k|akt|mtor",
  hippo_yap_tead = "hippo|yap|tead|taz",
  immune_inflammation = "interferon|tnfa|nfkb|nf.kappa|inflamm|jak|stat|interleukin|cytokine|immune|antigen",
  metabolism_nucleotide_folate = "glycolysis|oxidative.phosphorylation|oxphos|fatty.acid|lipid|cholesterol|amino.acid|metabolism|metabolic|pyrimidine|purine|nucleotide|folate|one.carbon",
  drug_transport_detox = "drug|xenobiotic|abc|transporter|efflux|detox|glutathione",
  ecm_invasion_adhesion = "extracellular.matrix|ecm|collagen|integrin|adhesion|migration|invasion"
)

key_biology_pathways <- purrr::imap_dfr(
  biology_focus_patterns,
  function(pattern, focus_name) {
    gsea_df %>%
      dplyr::filter(stringr::str_detect(tolower(pathway_name), pattern)) %>%
      dplyr::mutate(biology_focus = focus_name)
  }
) %>%
  dplyr::select(
    biology_focus,
    pathway_name,
    collection,
    subcollection,
    NES,
    pval,
    padj,
    direction,
    exploratory_significant,
    strict_significant,
    n_leading_edge_genes,
    leading_edge_genes
  ) %>%
  dplyr::arrange(biology_focus, padj, dplyr::desc(abs(NES)))

save_table(key_biology_pathways, "key_biology_report")

# Compact interpretation table for significant focused pathways only.
key_biology_significant <- key_biology_pathways %>%
  dplyr::filter(padj <= GSEA_FDR_CUTOFF) %>%
  dplyr::arrange(biology_focus, padj, dplyr::desc(abs(NES)))

save_table(key_biology_significant, "key_biology_significant")


# ---- sample-level pathway activity (ssGSEA) ---------------------------------------

cat("Calculating sample-level pathway activity scores using ssGSEA...\n")

vst_mat <- vst_mat_for_pathway

vst_mat <- vst_mat[rownames(vst_mat) %in% expressed_gene_universe, , drop = FALSE]

gene_sets <- pathway_db_expressed %>%
  dplyr::filter(gene_key %in% rownames(vst_mat)) %>%
  dplyr::group_by(pathway_name) %>%
  dplyr::summarise(genes = list(unique(gene_key)), .groups = "drop")

gene_sets_list <- gene_sets$genes
names(gene_sets_list) <- gene_sets$pathway_name

gene_sets_list <- gene_sets_list[
  lengths(gene_sets_list) >= MIN_GS_SIZE &
    lengths(gene_sets_list) <= MAX_GS_SIZE
]

run_ssgsea_safe <- function(expr_matrix, gene_sets_list, min_size = 10, max_size = 500) {

  expr_matrix <- as.matrix(expr_matrix)

  out <- tryCatch({
    if (exists("ssgseaParam", where = asNamespace("GSVA"), inherits = FALSE)) {
      param <- GSVA::ssgseaParam(
        exprData = expr_matrix,
        geneSets = gene_sets_list,
        minSize = min_size,
        maxSize = max_size,
        normalize = TRUE
      )
      GSVA::gsva(param, verbose = FALSE)
    } else {
      GSVA::gsva(
        expr_matrix,
        gene_sets_list,
        method = "ssgsea",
        min.sz = min_size,
        max.sz = max_size,
        verbose = FALSE
      )
    }
  }, error = function(e) {
    message("GSVA/ssGSEA failed:")
    message(e$message)
    stop("Please check your GSVA package version and the min_size/max_size settings.")
  })

  as.matrix(out)
}

pathway_activity <- run_ssgsea_safe(
  vst_mat,
  gene_sets_list,
  min_size = MIN_GS_SIZE,
  max_size = MAX_GS_SIZE
)

save_table(pathway_activity, "ssgsea_scores")

meta_path <- metadata %>%
  dplyr::select(sample, group, dplyr::all_of(COVARIATES_CLEAN)) %>%
  as.data.frame()

rownames(meta_path) <- meta_path$sample
meta_path <- meta_path[colnames(pathway_activity), , drop = FALSE]
meta_path$group <- factor(meta_path$group, levels = c(GROUP_A, GROUP_B))

for (cv in COVARIATES_CLEAN) {
  meta_path[[cv]] <- factor(meta_path[[cv]])
}

pathway_design <- model.matrix(design_formula, data = meta_path)

coef_hits <- grep("^group", colnames(pathway_design), value = TRUE)
if (length(coef_hits) == 0) {
  stop("Could not find group coefficient in pathway design matrix.")
}
pathway_coef <- coef_hits[1]

fit_path <- limma::lmFit(pathway_activity, pathway_design)
fit_path <- limma::eBayes(fit_path)

pathway_activity_diff <- limma::topTable(
  fit_path,
  coef = pathway_coef,
  number = Inf,
  sort.by = "P"
) %>%
  tibble::rownames_to_column("pathway_name") %>%
  tibble::as_tibble() %>%
  dplyr::rename(
    pathway_logFC = logFC,
    pathway_pvalue = P.Value,
    pathway_padj = adj.P.Val,
    pathway_t = t
  ) %>%
  dplyr::left_join(
    pathway_db_expressed %>%
      dplyr::distinct(pathway_name, collection, subcollection),
    by = "pathway_name"
  ) %>%
  dplyr::mutate(
    pathway_activity_direction = dplyr::case_when(
      pathway_padj <= FDR_CUTOFF & pathway_logFC > 0 ~ paste0("higher_activity_in_", GROUP_B),
      pathway_padj <= FDR_CUTOFF & pathway_logFC < 0 ~ paste0("lower_activity_in_", GROUP_B),
      TRUE ~ "not_significant"
    )
  ) %>%
  dplyr::arrange(pathway_padj)

save_table(pathway_activity_diff, "ssgsea_diff")

# Consistency check: fgsea direction should agree with sample-level ssGSEA scores.
# Both come from the same expression data, so this is internal consistency, not
# independent evidence; group means are compared without covariate adjustment.
pathway_activity_long <- as.data.frame(pathway_activity) %>%
  tibble::rownames_to_column("pathway_name") %>%
  tidyr::pivot_longer(-pathway_name, names_to = "sample", values_to = "ssgsea_activity") %>%
  dplyr::left_join(metadata %>% dplyr::select(sample, group), by = "sample")

pathway_activity_group_summary <- pathway_activity_long %>%
  dplyr::group_by(pathway_name) %>%
  dplyr::summarise(
    ssgsea_mean_group_A = mean(ssgsea_activity[group == GROUP_A], na.rm = TRUE),
    ssgsea_mean_group_B = mean(ssgsea_activity[group == GROUP_B], na.rm = TRUE),
    ssgsea_delta_group_B_minus_A = ssgsea_mean_group_B - ssgsea_mean_group_A,
    ssgsea_sd_group_A = sd(ssgsea_activity[group == GROUP_A], na.rm = TRUE),
    ssgsea_sd_group_B = sd(ssgsea_activity[group == GROUP_B], na.rm = TRUE),
    n_group_A = sum(group == GROUP_A),
    n_group_B = sum(group == GROUP_B),
    pooled_sd = sqrt(((n_group_A - 1) * ssgsea_sd_group_A^2 + (n_group_B - 1) * ssgsea_sd_group_B^2) / pmax(n_group_A + n_group_B - 2, 1)),
    ssgsea_effect_size_cohen_d = ifelse(is.finite(pooled_sd) & pooled_sd > 0, ssgsea_delta_group_B_minus_A / pooled_sd, NA_real_),
    .groups = "drop"
  )

pathway_activity_concordance <- gsea_df %>%
  dplyr::select(
    pathway_name, collection, subcollection, is_cancer_relevant,
    NES, padj, direction, exploratory_significant, strict_significant
  ) %>%
  dplyr::left_join(pathway_activity_group_summary, by = "pathway_name") %>%
  dplyr::left_join(
    pathway_activity_diff %>%
      dplyr::select(pathway_name, pathway_logFC, pathway_pvalue, pathway_padj, pathway_t, pathway_activity_direction),
    by = "pathway_name"
  ) %>%
  dplyr::mutate(
    fgsea_ssgsea_direction_concordant = dplyr::case_when(
      NES > 0 & ssgsea_delta_group_B_minus_A > 0 ~ TRUE,
      NES < 0 & ssgsea_delta_group_B_minus_A < 0 ~ TRUE,
      is.na(ssgsea_delta_group_B_minus_A) ~ NA,
      TRUE ~ FALSE
    ),
    ssgsea_direction = dplyr::case_when(
      ssgsea_delta_group_B_minus_A > 0 ~ paste0("higher_activity_in_", GROUP_B),
      ssgsea_delta_group_B_minus_A < 0 ~ paste0("lower_activity_in_", GROUP_B),
      TRUE ~ "no_change"
    )
  ) %>%
  dplyr::arrange(padj, dplyr::desc(abs(NES)), pathway_name)

save_table(pathway_activity_concordance, "ssgsea_concordance")

n_concordant_cancer_pathways <- sum(
  pathway_activity_concordance$is_cancer_relevant %in% TRUE &
    pathway_activity_concordance$exploratory_significant %in% TRUE &
    pathway_activity_concordance$fgsea_ssgsea_direction_concordant %in% TRUE,
  na.rm = TRUE
)
n_concordant_full_universe <- sum(
  pathway_activity_concordance$exploratory_significant %in% TRUE &
    pathway_activity_concordance$fgsea_ssgsea_direction_concordant %in% TRUE,
  na.rm = TRUE
)

cat("Pathway activity analysis completed.\n")
cat("Cancer-relevant significant pathways concordant between fgsea and ssGSEA:",
    n_concordant_cancer_pathways, "\n")
cat("Full-universe significant pathways concordant between fgsea and ssGSEA:",
    n_concordant_full_universe, "\n\n")


# ---- exploratory pathway-level classifier (elastic net) ---------------------------

ml_results_available <- FALSE
bootstrap_stability <- NULL
nested_cv_predictions <- NULL
nested_cv_summary <- NULL
nested_cv_selected_features <- NULL

if (RUN_ML) {

  cat("Running pathway-level ML model...\n")

  group_counts <- table(metadata$group)

  if (nrow(metadata) < CLI$ML_MIN_TOTAL_SAMPLES ||
      min(group_counts) < CLI$ML_MIN_SAMPLES_PER_GROUP) {

    warning("Sample size is below the configured exploratory ML minimum: need at least ",
            CLI$ML_MIN_SAMPLES_PER_GROUP, " samples per group and ",
            CLI$ML_MIN_TOTAL_SAMPLES, " total.")

  } else {

    ml_pathways <- pathway_activity_diff %>%
      dplyr::filter(!is.na(pathway_padj)) %>%
      dplyr::arrange(pathway_padj, dplyr::desc(abs(pathway_logFC)), pathway_name) %>%
      dplyr::slice_head(n = ML_TOP_PATHWAYS) %>%
      dplyr::pull(pathway_name)

    ml_matrix <- pathway_activity[ml_pathways, metadata$sample, drop = FALSE] %>%
      t() %>%
      as.matrix()

    pathway_sd <- apply(ml_matrix, 2, sd, na.rm = TRUE)
    ml_matrix <- ml_matrix[, pathway_sd > 0, drop = FALSE]

    ml_scaled <- scale_train_test(ml_matrix)
    ml_matrix_scaled <- ml_scaled$x_train_scaled

    y <- ifelse(metadata$group == GROUP_B, 1, 0)

    ml_cv <- fit_cv_glmnet_safe(
      x = ml_matrix_scaled,
      y = y,
      alpha = ML_ALPHA
    )

    if (is.null(ml_cv$fit)) {
      warning("Skipping pathway-level ML model: ", ml_cv$reason)
      ml_results_available <- FALSE
    } else {

    cvfit <- ml_cv$fit
    nfolds <- ml_cv$nfolds
    type_measure <- ml_cv$type_measure

    extract_coef <- function(coef_obj, label) {
      coef_df <- as.matrix(coef_obj) %>%
        as.data.frame() %>%
        tibble::rownames_to_column("pathway_name")

      colnames(coef_df)[2] <- "coefficient"

      coef_df %>%
        dplyr::filter(pathway_name != "(Intercept)") %>%
        dplyr::filter(coefficient != 0) %>%
        dplyr::mutate(lambda_choice = label) %>%
        dplyr::arrange(dplyr::desc(abs(coefficient)))
    }

    ml_coef_1se <- extract_coef(coef(cvfit, s = "lambda.1se"), "lambda.1se")
    ml_coef_min <- extract_coef(coef(cvfit, s = "lambda.min"), "lambda.min")

    if (nrow(ml_coef_1se) > 0) {
      ml_coef_final <- ml_coef_1se
      lambda_used <- "lambda.1se"
    } else {
      ml_coef_final <- ml_coef_min
      lambda_used <- "lambda.min"
    }

    ml_coef_final <- ml_coef_final %>%
      dplyr::left_join(
        pathway_activity_diff %>%
          dplyr::select(
            pathway_name,
            pathway_logFC,
            pathway_pvalue,
            pathway_padj,
              pathway_activity_direction
          ),
        by = "pathway_name"
      ) %>%
      dplyr::mutate(
        model_interpretation = dplyr::case_when(
          coefficient > 0 ~ paste0("higher_score_pushes_toward_", GROUP_B),
          coefficient < 0 ~ paste0("higher_score_pushes_toward_", GROUP_A),
          TRUE ~ "neutral"
        )
      )

    predicted_prob <- as.numeric(
      predict(cvfit, newx = ml_matrix_scaled, s = lambda_used, type = "response")
    )

    ml_prediction <- tibble::tibble(
      sample = metadata$sample,
      group = metadata$group,
      predicted_probability_group_B = predicted_prob
    )

    # Direction fixed (higher predicted P(B) = group B). pROC's default
    # direction = "auto" flips an inverted prediction and reports AUC >= 0.5.
    roc_obj <- tryCatch({
      pROC::roc(response = y, predictor = predicted_prob, levels = c(0, 1),
                direction = "<", quiet = TRUE)
    }, error = function(e) NULL)

    auc_value <- if (!is.null(roc_obj)) as.numeric(pROC::auc(roc_obj)) else NA_real_

    ml_summary <- tibble::tibble(
      comparison = paste0(GROUP_B, "_vs_", GROUP_A),
      n_samples = nrow(metadata),
      n_group_A = sum(metadata$group == GROUP_A),
      n_group_B = sum(metadata$group == GROUP_B),
      n_features_used = ncol(ml_matrix_scaled),
      model = "elastic_net_logistic_regression",
      alpha = ML_ALPHA,
      lambda_used = lambda_used,
      cv_type_measure = type_measure,
      apparent_auc_not_nested = auc_value,
      leakage_note = "Feature selection was performed before model fitting using all samples, so this apparent AUC is not unbiased predictive performance.",
      interpretation_note = "Use cautiously for small sample sizes; model is mainly for interpretable pathway ranking. Use nested_cv_auc if available for leakage-controlled evaluation.",
      small_sample_auc_note = ifelse(
        nrow(metadata) < CLI$NESTED_CV_MIN_TOTAL_SAMPLES,
        paste0("Fewer than ", CLI$NESTED_CV_MIN_TOTAL_SAMPLES,
               " samples: AUC has very high variance and should not be interpreted as reliable predictive performance."),
        "Sample size is still limited; external validation is required before predictive claims."
      )
    )

    save_table(ml_coef_final, "ml_selected")

    save_table(ml_prediction, "ml_predictions")

    save_table(ml_summary, "ml_summary")

    save_object(cvfit, "ml_model_rds")

    ml_results_available <- TRUE

    }


    # ------------------------------------------------------------
    # Optional leakage-controlled nested leave-one-out evaluation
    # Feature selection is repeated inside each training split.
    # ------------------------------------------------------------

    nested_cv_predictions <- NULL
    nested_cv_summary <- NULL
    nested_cv_selected_features <- NULL

    if (RUN_NESTED_CV_ML && isTRUE(ml_results_available)) {

      cat("Running leakage-controlled nested leave-one-out pathway ML evaluation...\n")

      if (isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_NESTED_CV)) {
        cat("Nested LOO pathway ML will run in parallel using", parallel_status$workers, "workers.\n")
      }

      nested_results <- parallel_lapply(
        seq_len(nrow(metadata)),
        function(test_i) {

          make_nested_skip <- function(test_sample, test_group, reason) {
            list(
              pred = tibble::tibble(
                sample = test_sample,
                group = as.character(test_group),
                predicted_probability_group_B_nested = NA_real_,
                skipped = TRUE,
                skip_reason = reason
              ),
              features = tibble::tibble()
            )
          }

          test_sample <- metadata$sample[test_i]
          train_samples <- metadata$sample[-test_i]

          train_meta <- metadata[-test_i, , drop = FALSE]
          test_meta <- metadata[test_i, , drop = FALSE]

          design_check_train <- check_design_validity(
            metadata_df = train_meta,
            covariates = COVARIATES_CLEAN,
            group_col = "group"
          )

          if (!design_check_train$valid) {
            return(make_nested_skip(
              test_sample,
              test_meta$group,
              paste(design_check_train$reasons, collapse = ";")
            ))
          }

          train_pathway_design <- model.matrix(design_check_train$formula, data = train_meta)
          coef_hits_train <- grep("^group", colnames(train_pathway_design), value = TRUE)

          if (length(coef_hits_train) == 0) {
            return(make_nested_skip(test_sample, test_meta$group, "no_group_coefficient_in_training_design"))
          }

          train_activity <- pathway_activity[, train_samples, drop = FALSE]

          fit_train_path <- tryCatch({
            fit0 <- limma::lmFit(train_activity, train_pathway_design)
            limma::eBayes(fit0)
          }, error = function(e) NULL)

          if (is.null(fit_train_path)) {
            return(make_nested_skip(test_sample, test_meta$group, "limma_feature_selection_failed"))
          }

          train_pathway_diff <- limma::topTable(
            fit_train_path,
            coef = coef_hits_train[1],
            number = Inf,
            sort.by = "P"
          ) %>%
            tibble::rownames_to_column("pathway_name") %>%
            tibble::as_tibble()

          selected_train_pathways <- train_pathway_diff %>%
            dplyr::arrange(adj.P.Val, P.Value, pathway_name) %>%
            dplyr::slice_head(n = ML_TOP_PATHWAYS) %>%
            dplyr::pull(pathway_name)

          selected_train_pathways <- intersect(selected_train_pathways, rownames(pathway_activity))

          if (length(selected_train_pathways) < 2) {
            return(make_nested_skip(test_sample, test_meta$group, "less_than_2_selected_pathways"))
          }

          x_train <- t(pathway_activity[selected_train_pathways, train_samples, drop = FALSE]) %>% as.matrix()
          x_test <- t(pathway_activity[selected_train_pathways, test_sample, drop = FALSE]) %>% as.matrix()

          feature_sd_train <- apply(x_train, 2, sd, na.rm = TRUE)
          keep_features <- feature_sd_train > 0

          x_train <- x_train[, keep_features, drop = FALSE]
          x_test <- x_test[, keep_features, drop = FALSE]

          if (ncol(x_train) < 2) {
            return(make_nested_skip(test_sample, test_meta$group, "less_than_2_nonzero_variance_features"))
          }

          nested_scaled <- scale_train_test(x_train, x_test)
          x_train_scaled <- nested_scaled$x_train_scaled
          x_test_scaled <- nested_scaled$x_test_scaled

          y_train <- ifelse(train_meta$group == GROUP_B, 1, 0)

          if (length(unique(y_train)) < 2 || min(table(y_train)) < 2) {
            return(make_nested_skip(test_sample, test_meta$group, "training_group_counts_too_small"))
          }

          nested_cv_fit <- fit_cv_glmnet_safe(
            x = x_train_scaled,
            y = y_train,
            alpha = ML_ALPHA
          )

          if (is.null(nested_cv_fit$fit)) {
            return(make_nested_skip(
              test_sample,
              test_meta$group,
              paste0("inner_cv_skipped_", nested_cv_fit$reason)
            ))
          }

          fit_nested <- nested_cv_fit$fit

          lambda_for_nested <- lambda_used
          if (!lambda_for_nested %in% c("lambda.1se", "lambda.min")) {
            lambda_for_nested <- "lambda.min"
          }

          pred_nested <- as.numeric(
            predict(fit_nested, newx = x_test_scaled, s = lambda_for_nested, type = "response")
          )

          pred_tbl <- tibble::tibble(
            sample = test_sample,
            group = as.character(test_meta$group),
            predicted_probability_group_B_nested = pred_nested,
            skipped = FALSE,
            skip_reason = NA_character_
          )

          selected_nested <- as.matrix(coef(fit_nested, s = lambda_for_nested)) %>%
            as.data.frame() %>%
            tibble::rownames_to_column("pathway_name")

          colnames(selected_nested)[2] <- "coefficient"

          feature_tbl <- selected_nested %>%
            dplyr::filter(pathway_name != "(Intercept)", coefficient != 0) %>%
            dplyr::mutate(
              held_out_sample = test_sample,
              lambda_used = lambda_for_nested
            )

          list(pred = pred_tbl, features = feature_tbl)
        },
        use_parallel = isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_NESTED_CV),
        future_seed = TRUE,
        future_packages = c("dplyr", "tibble", "limma", "glmnet", "magrittr")
      )

      nested_pred_list <- lapply(nested_results, `[[`, "pred")
      nested_feature_list <- lapply(nested_results, `[[`, "features")

      nested_cv_predictions <- dplyr::bind_rows(nested_pred_list)
      nested_cv_selected_features <- dplyr::bind_rows(nested_feature_list)

      nested_valid <- nested_cv_predictions %>%
        dplyr::filter(!skipped, !is.na(predicted_probability_group_B_nested))

      nested_auc <- NA_real_

      if (nrow(nested_valid) >= CLI$NESTED_CV_MIN_VALID_PREDICTIONS &&
          length(unique(nested_valid$group)) == 2) {
        nested_y <- ifelse(nested_valid$group == GROUP_B, 1, 0)
        nested_auc <- tryCatch({
          # Fixed direction: with no signal, leave-one-out predictions are
          # systematically inverted (the held-out class is the minority of the
          # training split), and direction = "auto" turned that into AUC = 1.
          as.numeric(pROC::auc(pROC::roc(nested_y, nested_valid$predicted_probability_group_B_nested,
                                         levels = c(0, 1), direction = "<", quiet = TRUE)))
        }, error = function(e) NA_real_)
      }

      nested_cv_summary <- tibble::tibble(
        comparison = paste0(GROUP_B, "_vs_", GROUP_A),
        method = "nested_leave_one_out_pathway_ML",
        n_samples_total = nrow(metadata),
        n_predictions_valid = nrow(nested_valid),
        n_predictions_skipped = sum(nested_cv_predictions$skipped, na.rm = TRUE),
        nested_cv_auc = nested_auc,
        feature_selection = "limma differential pathway activity performed inside each training split; pathways ranked by adjusted P value then nominal P value",
        model = "elastic_net_logistic_regression",
        alpha = ML_ALPHA,
        lambda_rule = lambda_used,
        interpretation_note = "This is leakage-controlled because pathway feature selection is repeated inside each held-out split.",
        small_sample_auc_note = ifelse(
          nrow(metadata) < CLI$NESTED_CV_MIN_TOTAL_SAMPLES,
          paste0("Fewer than ", CLI$NESTED_CV_MIN_TOTAL_SAMPLES,
                 " samples: nested LOO AUC is based on very few predictions and has very high variance; treat as exploratory only."),
          "Nested AUC is less leakage-prone than apparent AUC, but external validation is still required before predictive claims."
        )
      )

      save_table(nested_cv_predictions, "ml_nested_predictions")

      save_table(nested_cv_summary, "ml_nested_summary")

      if (!is.null(nested_cv_selected_features) && nrow(nested_cv_selected_features) > 0) {
        nested_feature_stability <- nested_cv_selected_features %>%
          dplyr::group_by(pathway_name) %>%
          dplyr::summarise(
            selected_in_nested_splits = dplyr::n_distinct(held_out_sample),
            nested_selection_frequency = selected_in_nested_splits / nrow(metadata),
            median_coefficient = median(coefficient, na.rm = TRUE),
            .groups = "drop"
          ) %>%
          dplyr::arrange(dplyr::desc(nested_selection_frequency), dplyr::desc(abs(median_coefficient)))

        save_table(nested_cv_selected_features, "ml_nested_features_all")

        save_table(nested_feature_stability, "ml_nested_feature_stability")
      }

      cat("Nested LOO ML evaluation completed. Nested AUC:", nested_auc, "\n\n")
    }

    if (isTRUE(ml_results_available)) {
      cat("ML model completed.\n")
      cat("Apparent/non-nested AUC:", auc_value, "\n")
      if (exists("nested_cv_summary") && !is.null(nested_cv_summary)) {
        cat("Nested/leakage-controlled AUC:", nested_cv_summary$nested_cv_auc[1], "\n")
      }
      cat("Selected pathways:", nrow(ml_coef_final), "\n\n")
    } else {
      cat("ML model not fitted (see the warning above); its outputs are skipped.\n\n")
    }
  }
}


# ---- bootstrap pathway-selection stability -----------------------------------------

if (RUN_ML && ml_results_available && N_BOOTSTRAP_PATHWAY > 0) {

  cat("Running bootstrap pathway-selection stability...\n")
  set.seed(CLI$SEED_PATHWAY_BOOTSTRAP)

  if (isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_BOOTSTRAP)) {
    cat("Bootstrap pathway stability will run in parallel using", parallel_status$workers, "workers.\n")
  }

  boot_selected <- parallel_lapply(
    seq_len(N_BOOTSTRAP_PATHWAY),
    function(b) {
      idx_A <- which(metadata$group == GROUP_A)
      idx_B <- which(metadata$group == GROUP_B)

      boot_idx <- c(
        sample(idx_A, size = length(idx_A), replace = TRUE),
        sample(idx_B, size = length(idx_B), replace = TRUE)
      )

      x_boot_raw <- ml_matrix[boot_idx, , drop = FALSE]
      y_boot <- y[boot_idx]

      if (length(unique(y_boot)) < 2) return(NULL)

      # Publication-ready stability estimate:
      # recompute centering/scaling from each bootstrap resample only.
      boot_scaled <- scale_train_test(x_boot_raw)
      x_boot <- boot_scaled$x_train_scaled

      boot_cv_fit <- fit_cv_glmnet_safe(
        x = x_boot,
        y = y_boot,
        alpha = ML_ALPHA,
        seed = stable_seed(CLI$SEED_ML_CV, paste0("pathway_bootstrap_", b))
      )

      if (is.null(boot_cv_fit$fit)) return(NULL)

      fit_boot <- boot_cv_fit$fit

      bootstrap_lambda_rule <- lambda_used
      if (!bootstrap_lambda_rule %in% c("lambda.1se", "lambda.min")) {
        bootstrap_lambda_rule <- "lambda.min"
      }

      selected <- as.matrix(coef(fit_boot, s = bootstrap_lambda_rule)) %>%
        as.data.frame() %>%
        tibble::rownames_to_column("pathway_name")

      colnames(selected)[2] <- "coefficient"

      selected %>%
        dplyr::filter(pathway_name != "(Intercept)") %>%
        dplyr::filter(coefficient != 0) %>%
        dplyr::mutate(iteration = b)
    },
    use_parallel = isTRUE(USE_PARALLEL) && isTRUE(PARALLELIZE_BOOTSTRAP),
    future_seed = TRUE,
    future_packages = c("dplyr", "tibble", "glmnet", "magrittr")
  )

  boot_selected_df <- dplyr::bind_rows(boot_selected)

  if (nrow(boot_selected_df) > 0) {

    bootstrap_stability <- boot_selected_df %>%
      dplyr::group_by(pathway_name) %>%
      dplyr::summarise(
        selected_n = dplyr::n(),
        selection_frequency = selected_n / N_BOOTSTRAP_PATHWAY,
        median_coefficient = median(coefficient, na.rm = TRUE),
        mean_coefficient = mean(coefficient, na.rm = TRUE),
        positive_frequency = mean(coefficient > 0, na.rm = TRUE),
        negative_frequency = mean(coefficient < 0, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::left_join(
        pathway_activity_diff %>%
          dplyr::select(
            pathway_name,
            pathway_logFC,
            pathway_padj,
              pathway_activity_direction
          ),
        by = "pathway_name"
      ) %>%
      dplyr::arrange(dplyr::desc(selection_frequency), dplyr::desc(abs(median_coefficient)))

    save_table(boot_selected_df, "bootstrap_all")

    save_table(bootstrap_stability, "bootstrap_stability")

    cat("Bootstrap stability completed.\n\n")

  } else {
    warning("Bootstrap model did not select any pathways.")
  }
}

