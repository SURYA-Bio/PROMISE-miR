# =============================================================================
# Part 2 | Transcription-factor activity in group B.
#
# DoRothEA signed regulons scored with decoupleR/VIPER on the differential-
# expression statistic. The activity and regulon-coverage tables feed Fig 6B,
# the active-regulator gene tier and the regulator-targeting annotation (Fig 9B).
# Skipped with a warning if dorothea, decoupleR or viper is unavailable.
# =============================================================================

tf_activity_result <- NULL
tf_influence <- NULL
regulon <- NULL

.tf_packages_available <- TRUE
if (isTRUE(RUN_DOROTHEA_TF_ACTIVITY)) {
  .required_tf_packages <- c("dorothea", "decoupleR", "viper")
  .missing_tf <- .required_tf_packages[
    !vapply(.required_tf_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(.missing_tf) > 0 && isTRUE(INSTALL_MISSING_PACKAGES)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    cat("Installing missing TF-activity package(s): ",
        paste(.missing_tf, collapse = ", "), "\n", sep = "")
    try(BiocManager::install(.missing_tf, ask = FALSE, update = FALSE), silent = TRUE)
    .missing_tf <- .required_tf_packages[
      !vapply(.required_tf_packages, requireNamespace, logical(1), quietly = TRUE)
    ]
  }
  if (length(.missing_tf) > 0) {
    .tf_packages_available <- FALSE
    log_event(
      paste0("TF-activity analysis SKIPPED - package(s) unavailable: ",
             paste(.missing_tf, collapse = ", "),
             ". Install with BiocManager::install(c('dorothea','decoupleR','viper')) ",
             "and rerun if you want the TF tier. The rest of the pipeline is unaffected ",
             "and no gene will receive an active-TF tier."),
      level = "WARNING"
    )
    message("TF-activity analysis skipped; missing package(s): ",
            paste(.missing_tf, collapse = ", "))
  }
}

if (isTRUE(RUN_DOROTHEA_TF_ACTIVITY) && isTRUE(.tf_packages_available)) {

  # Package availability was already established above, so there is nothing
  # left to check or install here.

  cat(
    "TF package versions: dorothea=",
    as.character(utils::packageVersion("dorothea")),
    "; decoupleR=", as.character(utils::packageVersion("decoupleR")),
    "; viper=", as.character(utils::packageVersion("viper")),
    "\n", sep = ""
  )

  # Signed DE statistic: target genes in rows, one comparison in columns.
  tf_stats <- gene_signal %>%
    dplyr::filter(!is.na(stat_value), is.finite(stat_value)) %>%
    dplyr::transmute(
      gene_key = clean_gene_symbol(gene_key),
      statistic = as.numeric(stat_value)
    ) %>%
    dplyr::filter(!is.na(gene_key), gene_key != "") %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(statistic = mean(statistic, na.rm = TRUE), .groups = "drop")

  if (nrow(tf_stats) < CLI$TF_MIN_STAT_GENES) {
    stop("TF-activity analysis has fewer than 100 finite gene statistics.")
  }

  mat_tf <- matrix(
    tf_stats$statistic,
    ncol = 1,
    dimnames = list(
      tf_stats$gene_key,
      paste0(GROUP_B, "_vs_", GROUP_A)
    )
  )

  # Version-safe DoRothEA preparation. Current dorothea_hs commonly lacks a
  # likelihood column; current decoupleR treats likelihood as 1, so we do not
  # require it. A likelihood column is added only for older decoupleR releases.
  dorothea_raw <- tryCatch(
    as.data.frame(dorothea::dorothea_hs, stringsAsFactors = FALSE),
    error = function(e) stop("Could not load dorothea_hs: ", e$message)
  )

  required_dorothea_cols <- c("tf", "target", "mor", "confidence")
  missing_dorothea_cols <- setdiff(required_dorothea_cols, colnames(dorothea_raw))
  if (length(missing_dorothea_cols) > 0) {
    stop(
      "dorothea_hs is missing required columns: ",
      paste(missing_dorothea_cols, collapse = ", "),
      "\nAvailable columns: ", paste(colnames(dorothea_raw), collapse = ", ")
    )
  }

  if (!"likelihood" %in% colnames(dorothea_raw)) {
    dorothea_raw$likelihood <- 1
  }

  regulon <- dorothea_raw %>%
    dplyr::filter(confidence %in% DOROTHEA_CONFIDENCE_LEVELS) %>%
    dplyr::transmute(
      source = as.character(tf),
      target = clean_gene_symbol(target),
      mor = suppressWarnings(as.numeric(mor)),
      likelihood = suppressWarnings(as.numeric(likelihood)),
      confidence = as.character(confidence)
    ) %>%
    dplyr::mutate(
      likelihood = dplyr::if_else(
        is.na(likelihood) | !is.finite(likelihood) | likelihood <= 0,
        1,
        likelihood
      )
    ) %>%
    dplyr::filter(
      !is.na(source), source != "",
      !is.na(target), target != "",
      is.finite(mor),
      target %in% rownames(mat_tf)
    ) %>%
    dplyr::distinct(source, target, .keep_all = TRUE)

  regulon_sizes_measured <- regulon %>%
    dplyr::count(source, name = "n_measured_targets")
  regulon <- regulon %>%
    dplyr::semi_join(
      regulon_sizes_measured %>%
        dplyr::filter(n_measured_targets >= TF_MIN_REGULON_SIZE),
      by = "source"
    )

  if (nrow(regulon) == 0 || dplyr::n_distinct(regulon$source) == 0) {
    stop(
      "No DoRothEA regulons retained after confidence, expression-universe, ",
      "and minimum-size filtering."
    )
  }

  cat("Running DoRothEA/decoupleR VIPER TF activity...\n")
  cat("  Measured genes:", nrow(mat_tf), "\n")
  cat("  Regulon edges retained:", nrow(regulon), "\n")
  cat("  TFs retained:", dplyr::n_distinct(regulon$source), "\n")

  # Current decoupleR uses .source/.target/.mor and treats .likelihood as
  # deprecated. The wrapper below also supports older releases that still
  # expose .likelihood explicitly.
  viper_formals <- names(formals(decoupleR::run_viper))
  viper_args <- list(
    mat = mat_tf,
    network = regulon,
    minsize = TF_MIN_REGULON_SIZE,
    verbose = FALSE
  )

  if (".source" %in% viper_formals) {
    viper_args$.source <- "source"
    viper_args$.target <- "target"
    viper_args$.mor <- "mor"
    if (".likelihood" %in% viper_formals) {
      viper_args$.likelihood <- "likelihood"
    }
  } else {
    # Compatibility with releases using undotted argument names.
    if ("source" %in% viper_formals) viper_args$source <- "source"
    if ("target" %in% viper_formals) viper_args$target <- "target"
    if ("mor" %in% viper_formals) viper_args$mor <- "mor"
    if ("likelihood" %in% viper_formals) viper_args$likelihood <- "likelihood"
  }

  tf_activity_raw <- tryCatch(
    do.call(decoupleR::run_viper, viper_args),
    error = function(e) {
      stop(
        "decoupleR::run_viper failed: ", e$message,
        "\nMatrix dimensions: ", paste(dim(mat_tf), collapse = " x "),
        "; regulon edges: ", nrow(regulon)
      )
    }
  )

  tf_activity_raw <- tibble::as_tibble(tf_activity_raw)
  tf_source_col <- intersect(c("source", "tf", "regulator"), colnames(tf_activity_raw))[1]
  tf_score_col <- intersect(c("score", "estimate", "activity", "statistic_value"), colnames(tf_activity_raw))[1]
  tf_p_col <- intersect(c("p_value", "pvalue", "p.val", "p_val"), colnames(tf_activity_raw))[1]
  tf_condition_col <- intersect(c("condition", "sample", "contrast"), colnames(tf_activity_raw))[1]

  if (is.na(tf_source_col) || is.na(tf_score_col)) {
    stop(
      "Could not identify source/score columns in decoupleR output. Columns: ",
      paste(colnames(tf_activity_raw), collapse = ", ")
    )
  }

  tf_activity_result <- tf_activity_raw %>%
    dplyr::transmute(
      statistic = if ("statistic" %in% colnames(tf_activity_raw)) {
        as.character(.data[["statistic"]])
      } else {
        "viper"
      },
      source = as.character(.data[[tf_source_col]]),
      condition = if (!is.na(tf_condition_col)) {
        as.character(.data[[tf_condition_col]])
      } else {
        paste0(GROUP_B, "_vs_", GROUP_A)
      },
      score = suppressWarnings(as.numeric(.data[[tf_score_col]])),
      p_value = if (!is.na(tf_p_col)) {
        suppressWarnings(as.numeric(.data[[tf_p_col]]))
      } else {
        NA_real_
      }
    ) %>%
    dplyr::filter(!is.na(source), source != "", is.finite(score)) %>%
    dplyr::mutate(
      tf_activity_fdr = if (any(is.finite(p_value))) {
        stats::p.adjust(p_value, method = "BH")
      } else {
        NA_real_
      }
    ) %>%
    dplyr::arrange(dplyr::desc(score))

  if (nrow(tf_activity_result) == 0) {
    stop("VIPER completed but returned no finite TF activity scores.")
  }

  save_table(tf_activity_result, "tf_activity")

  # Regulon coverage of the observed upregulated program.
  up_signature <- gene_signal %>%
    dplyr::filter(direction == paste0("up_in_", GROUP_B)) %>%
    dplyr::transmute(
      gene_key = clean_gene_symbol(gene_key),
      up_weight = dplyr::coalesce(up_signal_0_1, scale01(pmax(rank_score, 0)))
    ) %>%
    dplyr::filter(!is.na(gene_key), gene_key != "")

  regulon_pos <- regulon %>%
    dplyr::filter(mor > 0)

  regulon_coverage <- regulon_pos %>%
    dplyr::group_by(source) %>%
    dplyr::summarise(
      regulon_size = dplyr::n_distinct(target),
      dorothea_confidence_levels = collapse_values(sort(unique(confidence)), n = 10),
      .groups = "drop"
    ) %>%
    dplyr::left_join(
      regulon_pos %>%
        dplyr::inner_join(up_signature, by = c("target" = "gene_key")) %>%
        dplyr::group_by(source) %>%
        dplyr::summarise(
          n_regulon_up_deg = dplyr::n_distinct(target),
          regulon_up_weight_sum = sum(up_weight, na.rm = TRUE),
          regulon_up_genes = collapse_values(target[order(-up_weight)], n = 40),
          .groups = "drop"
        ),
      by = "source"
    ) %>%
    dplyr::mutate(
      n_regulon_up_deg = tidyr::replace_na(n_regulon_up_deg, 0L),
      regulon_up_weight_sum = tidyr::replace_na(regulon_up_weight_sum, 0),
      regulon_up_fraction = n_regulon_up_deg / pmax(regulon_size, 1)
    )

  # ---- size-matched regulon enrichment --------------------------------
  # Is this regulon's overlap with the up-regulated set bigger than chance
  # would give for a gene set of the same size? The universe is the measured
  # genes regulons were filtered to, so a 400-gene regulon and a 20-gene
  # regulon are judged on the same scale instead of against a fixed fraction.
  .tf_universe_genes <- rownames(mat_tf)
  .tf_universe_n     <- length(.tf_universe_genes)
  .tf_universe_up    <- length(intersect(unique(up_signature$gene_key), .tf_universe_genes))

  regulon_coverage <- regulon_coverage %>%
    dplyr::mutate(
      regulon_up_expected = regulon_size * (.tf_universe_up / pmax(.tf_universe_n, 1)),
      regulon_up_fold = dplyr::if_else(
        regulon_up_expected > 0, n_regulon_up_deg / regulon_up_expected, NA_real_
      ),
      regulon_up_p = dplyr::if_else(
        regulon_size > 0 & .tf_universe_up > 0,
        stats::phyper(
          q = n_regulon_up_deg - 1L,
          m = .tf_universe_up,
          n = pmax(.tf_universe_n - .tf_universe_up, 0),
          k = pmin(regulon_size, .tf_universe_n),
          lower.tail = FALSE
        ),
        NA_real_
      ),
      regulon_up_fdr = stats::p.adjust(regulon_up_p, method = "BH")
    )

  cat("Regulon up-regulation enrichment (", TF_REGULON_ENRICHMENT_MODE, "):\n", sep = "")
  cat("  measured gene universe     :", .tf_universe_n,
      "| up-regulated in it:", .tf_universe_up, "\n")
  cat("  regulons passing size-matched FDR <=", TF_REGULON_ENRICHMENT_FDR, ":",
      sum(!is.na(regulon_coverage$regulon_up_fdr) &
          regulon_coverage$regulon_up_fdr <= TF_REGULON_ENRICHMENT_FDR), "\n")
  cat("  regulons passing the old fixed", TF_MIN_UP_REGULON_FRACTION, "fraction:",
      sum(regulon_coverage$regulon_up_fraction >= TF_MIN_UP_REGULON_FRACTION), "\n\n")

  tf_influence <- tf_activity_result %>%
    dplyr::transmute(
      tf = source,
      tf_activity_score = score,
      tf_activity_p = p_value,
      tf_activity_fdr = tf_activity_fdr
    ) %>%
    dplyr::left_join(regulon_coverage, by = c("tf" = "source")) %>%
    dplyr::mutate(
      n_regulon_up_deg = tidyr::replace_na(n_regulon_up_deg, 0L),
      regulon_size = tidyr::replace_na(regulon_size, 0L),
      regulon_up_weight_sum = tidyr::replace_na(regulon_up_weight_sum, 0),
      regulon_up_fraction = tidyr::replace_na(regulon_up_fraction, 0),
      regulon_up_fold = tidyr::replace_na(regulon_up_fold, 0),
      dorothea_confidence_levels = dplyr::coalesce(dorothea_confidence_levels, "unknown"),
      tf_fdr_pass = if (isTRUE(TF_REQUIRE_FDR_FOR_DRIVER)) {
        !is.na(tf_activity_fdr) & tf_activity_fdr <= TF_ACTIVITY_FDR_CUTOFF
      } else {
        TRUE
      },

      # Size-matched by default; the fixed fraction is kept for comparison.
      regulon_enrichment_pass = if (identical(TF_REGULON_ENRICHMENT_MODE, "fixed_fraction")) {
        regulon_up_fraction >= TF_MIN_UP_REGULON_FRACTION
      } else {
        !is.na(regulon_up_fdr) & regulon_up_fdr <= TF_REGULON_ENRICHMENT_FDR
      },

      is_active_driver =
        tf_activity_score >= TF_ACTIVITY_MIN_ABS_SCORE &
        n_regulon_up_deg >= TF_MIN_UP_DEG_OVERLAP &
        regulon_enrichment_pass &
        tf_fdr_pass,

      # The concentration term is now enrichment over the size-matched
      # expectation rather than a raw proportion. A raw fraction is read
      # against nothing: 15% of a regulon being up-regulated is strong
      # evidence when 3% of genes moved and meaningless when 22% did, so the
      # same number means different things in different datasets and the
      # weights are not comparable across runs. Fold enrichment is measured
      # against this dataset's own background, so it is. It is capped because
      # a small regulon can post a very high fold on a handful of genes.
      tf_influence_raw = pmax(tf_activity_score, 0) * regulon_up_weight_sum *
        if (identical(TF_REGULON_ENRICHMENT_MODE, "fixed_fraction")) {
          sqrt(pmax(regulon_up_fraction, 0))
        } else {
          sqrt(pmin(pmax(regulon_up_fold, 0), 5))
        },
      tf_influence_0_1 = rank01_positive(tf_influence_raw),
      # How many of these would survive strict thresholds? Reported,
      # never used to filter - so the weakness of the evidence is visible
      # in the output instead of being an unstated assumption.
      would_pass_strict =
        is_active_driver &
        !is.na(tf_activity_fdr) & tf_activity_fdr <= TF_STRICT_FDR_FOR_SENSITIVITY &
        regulon_size >= TF_STRICT_REGULON_FOR_SENSITIVITY
    ) %>%
    dplyr::arrange(dplyr::desc(tf_influence_raw), dplyr::desc(tf_activity_score), tf)

  # One phrase describing the enrichment rule in force, reused in every report
  # so the figures and the audit cannot disagree with the gate that ran.
  .tf_enrichment_label <- if (identical(TF_REGULON_ENRICHMENT_MODE, "fixed_fraction")) {
    paste0("regulon fraction >= ", TF_MIN_UP_REGULON_FRACTION)
  } else {
    paste0("size-matched regulon enrichment FDR <= ", TF_REGULON_ENRICHMENT_FDR)
  }

  cat("TF activity inference (EXPLORATORY - permissive v21 settings):\n")
  cat("  DoRothEA confidence levels :", paste(DOROTHEA_CONFIDENCE_LEVELS, collapse = "/"), "\n")
  cat("  min regulon size           :", TF_MIN_REGULON_SIZE, "\n")
  cat("  inferred active regulators :", sum(tf_influence$is_active_driver, na.rm = TRUE), "\n")
  cat("  ... of which would survive strict thresholds (FDR <=",
      TF_STRICT_FDR_FOR_SENSITIVITY, ", regulon >=",
      TF_STRICT_REGULON_FOR_SENSITIVITY, "):",
      sum(tf_influence$would_pass_strict, na.rm = TRUE), "\n")
  cat("  -> report these as 'inferred active regulators', not 'drivers'.\n\n")

  # Audit unusually large TF scores rather than treating them automatically as
  # established biological drivers. This is particularly useful for inspecting
  # extreme candidates such as PRDM14-like outliers.
  extreme_cutoff <- stats::quantile(
    abs(tf_influence$tf_activity_score),
    probs = TF_EXTREME_ACTIVITY_QUANTILE,
    na.rm = TRUE,
    names = FALSE
  )

  tf_influence <- tf_influence %>%
    dplyr::mutate(
      extreme_activity_flag = abs(tf_activity_score) >= extreme_cutoff,
      small_positive_regulon_flag = regulon_size < CLI$TF_SMALL_REGULON_AUDIT_SIZE,
      driver_rule = paste0(
        "score>=", TF_ACTIVITY_MIN_ABS_SCORE,
        "; up_DEGs>=", TF_MIN_UP_DEG_OVERLAP,
        "; ", .tf_enrichment_label,
        if (isTRUE(TF_REQUIRE_FDR_FOR_DRIVER)) {
          paste0("; FDR<=", TF_ACTIVITY_FDR_CUTOFF)
        } else {
          "; FDR_not_required"
        }
      )
    )

  save_table(tf_influence, "tf_influence")
  save_table(
    tf_influence %>%
      dplyr::filter(is_active_driver | extreme_activity_flag) %>%
      dplyr::arrange(dplyr::desc(is_active_driver), dplyr::desc(abs(tf_activity_score))),
    "tf_audit"
  )

  cat("TF-activity analysis complete.\n")
  cat("  TFs scored:", nrow(tf_influence), "\n")
  cat(
    "  Inferred active regulators (score >=", TF_ACTIVITY_MIN_ABS_SCORE,
    "; up-DEG overlap >=", TF_MIN_UP_DEG_OVERLAP,
    "; ", .tf_enrichment_label, "):",
    sum(tf_influence$is_active_driver, na.rm = TRUE), "\n"
  )
  cat("  Extreme-score TFs flagged for audit:",
      sum(tf_influence$extreme_activity_flag, na.rm = TRUE), "\n\n")

  # Figure 6B: show the strongest positive and negative inferred TF activities.
  # Inferred active regulators are defined by the score + overlap + fraction rule.
  tf_plot_df <- tf_influence %>%
    dplyr::filter(is.finite(tf_activity_score)) %>%
    dplyr::arrange(dplyr::desc(abs(tf_activity_score)), tf) %>%
    dplyr::slice_head(n = TF_ACTIVITY_TOP_N_FIGURE) %>%
    dplyr::arrange(tf_activity_score, tf) %>%
    dplyr::mutate(
      tf = factor(tf, levels = tf),
      driver_label = dplyr::if_else(is_active_driver, "Inferred active regulator", "Other TF")
    )

  p_tf <- ggplot2::ggplot(
    tf_plot_df,
    ggplot2::aes(
      x = tf_activity_score,
      y = tf,
      size = n_regulon_up_deg,
      fill = driver_label
    )
  ) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, color = "grey65") +
    ggplot2::geom_vline(
      xintercept = c(-TF_ACTIVITY_MIN_ABS_SCORE, TF_ACTIVITY_MIN_ABS_SCORE),
      linetype = "dashed", linewidth = 0.35, color = "grey50"
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = tf_activity_score, y = tf, yend = tf),
      color = "grey75", linewidth = 0.4
    ) +
    ggplot2::geom_point(shape = 21, color = "grey25", alpha = 0.9) +
    ggplot2::scale_fill_manual(
      values = c(
        "Inferred active regulator" = "#D85A30",
        "Other TF" = "#B4B2A9"
      ),
      name = NULL
    ) +
    ggplot2::scale_size_continuous(
      name = "Upregulated genes\nin positive regulon",
      range = c(2, 9)
    ) +
    # Explicit legend order: without it ggplot2 orders an untitled legend by
    # a hash that changes between R sessions, so the figure was not
    # reproducible.
    ggplot2::guides(size = ggplot2::guide_legend(order = 1),
                    fill = ggplot2::guide_legend(order = 2)) +
    ggplot2::labs(
      title = paste0("Inferred transcription-factor activity elevated in ", GROUP_B),
      subtitle = paste0(
        "DoRothEA + VIPER: ", GROUP_B, " versus ", GROUP_A,
        "; active-driver rule = score >= ", TF_ACTIVITY_MIN_ABS_SCORE,
        ", up-DEGs >= ", TF_MIN_UP_DEG_OVERLAP,
        ", ", .tf_enrichment_label
      ),
      x = "VIPER inferred TF activity score",
      y = NULL
    ) +
    # The y axis carries transcription-factor gene symbols, so it is bolded
    # on the same rule as the other gene-symbol axes.
    pub_theme(label_face = "bold", face_axis = "y") +
    ggplot2::theme(legend.position = "right")

  fig6b_file <- figure_path("fig_tf_activity")
  ggplot2::ggsave(
    filename = fig6b_file,
    plot = p_tf,
    width = 10.5 * CLI$PLOT_WIDTH_SCALE,
    height = 7.2 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI,
    bg = "white"
  )
  cat("Figure 6B written to:", fig6b_file, "\n")

} else {
  message(
    "TF-activity analysis disabled (RUN_DOROTHEA_TF_ACTIVITY = FALSE). ",
    "Part 3 regulator-targeting score will be zero."
  )
}

