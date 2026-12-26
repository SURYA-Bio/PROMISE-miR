# =============================================================================
# Part 2 | Signature figures, saved signature object and analysis notes.
# =============================================================================

cat("Creating manuscript-oriented figures...\n")

# Consistent group colors for all ggplot-based figures, keyed to YOUR group
# labels; any additional groups get automatic colors from get_group_colors().
GROUP_COLORS <- stats::setNames(c("#4DBBD5", "#E64B35"), c(GROUP_A, GROUP_B))

get_group_colors <- function(groups) {
  groups <- as.character(groups)
  base <- GROUP_COLORS[names(GROUP_COLORS) %in% groups]
  missing_groups <- setdiff(groups, names(base))
  if (length(missing_groups) > 0) {
    extra_cols <- grDevices::hcl.colors(length(missing_groups), palette = "Dark 3")
    names(extra_cols) <- missing_groups
    base <- c(base, extra_cols)
  }
  base[groups]
}

# ---- Capped volcano plot with top-gene labels -------------------------------

volcano_df <- deg %>%
  dplyr::mutate(
    neglog10padj = -log10(pmax(padj, 1e-300)),
    neglog10padj_capped = pmin(neglog10padj, DISPLAY_NEGLOG10_CAP),
    significance = dplyr::case_when(
      padj <= FDR_CUTOFF & shrunk_log2FC >= LOG2FC_CUTOFF ~ paste0("Up in ", GROUP_B),
      padj <= FDR_CUTOFF & shrunk_log2FC <= -LOG2FC_CUTOFF ~ paste0("Down in ", GROUP_B),
      TRUE ~ "Not significant"
    )
  )

volcano_label_df <- volcano_df %>%
  dplyr::filter(padj <= FDR_CUTOFF, abs(shrunk_log2FC) >= max(MRNA_VOLCANO_MIN_ABS_LFC_LABEL, LOG2FC_CUTOFF)) %>%
  dplyr::arrange(padj, gene_key) %>%
  dplyr::slice_head(n = TOP_N_MRNA_VOLCANO_LABELS)

volcano_colors <- c(
  "Not significant" = "grey70"
)
volcano_colors[paste0("Down in ", GROUP_B)] <- "#3C5488"
volcano_colors[paste0("Up in ", GROUP_B)] <- "#E64B35"

p_volcano <- ggplot2::ggplot(
  volcano_df,
  ggplot2::aes(x = shrunk_log2FC, y = neglog10padj_capped)
) +
  ggplot2::geom_point(
    ggplot2::aes(color = significance),
    alpha = 0.70,
    size = 1.0
  ) +
  ggrepel::geom_text_repel(
    data = volcano_label_df,
    ggplot2::aes(label = gene_key),
    size = 3.9,
    max.overlaps = 30,
    box.padding = 0.35,
    min.segment.length = 0,
    seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "mRNA_volcano")
  ) +
  ggplot2::geom_vline(
    xintercept = c(-LOG2FC_CUTOFF, LOG2FC_CUTOFF),
    linetype = "dashed",
    linewidth = 0.35
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(FDR_CUTOFF),
    linetype = "dashed",
    linewidth = 0.35
  ) +
  # The y axis is capped, so every gene past the cap sits on one line and the
  # repelled labels pile into a single band. This reserves blank space above
  # the cap for them to move into.
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.20))) +
  ggplot2::scale_color_manual(values = volcano_colors) +
  pub_theme() +
  ggplot2::theme(legend.position = "right") +
  ggplot2::labs(
    title = paste0("Differential gene expression: ", GROUP_B, " vs ", GROUP_A),
    subtitle = paste0("FDR < ", FDR_CUTOFF, ", |log2FC| >= ", LOG2FC_CUTOFF, "; y-axis capped at 50"),
    x = "Shrunken log2 fold-change",
    y = "-log10 adjusted P-value",
    color = NULL
  )

ggplot2::ggsave(
  figure_path("fig_volcano"),
  p_volcano,
  width = 8.5 * CLI$PLOT_WIDTH_SCALE,
  height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
  dpi = FIG_DPI
)

# ---- Top DEG heatmap, reduced to manuscript-readable size -------------------

top_deg_genes <- deg %>%
  dplyr::filter(padj <= FDR_CUTOFF) %>%
  dplyr::arrange(padj, dplyr::desc(abs(shrunk_log2FC)), gene_key) %>%
  dplyr::slice_head(n = TOP_N_DEG_HEATMAP) %>%
  dplyr::pull(gene_key)

top_deg_genes <- intersect(top_deg_genes, rownames(vst_mat))

if (length(top_deg_genes) >= 2) {

  heat_mat <- vst_mat[top_deg_genes, metadata$sample, drop = FALSE]

  heat_annotation <- metadata %>%
    dplyr::select(sample, group, dplyr::all_of(COVARIATES_CLEAN)) %>%
    tibble::column_to_rownames("sample") %>%
    as.data.frame()

  # Rows are gene symbols, so they are bolded; label sizes and the output
  # resolution come from the run settings via save_pub_heatmap().
  save_pub_heatmap(
    heat_mat,
    key = "fig_deg_heatmap",
    width = 10,
    height = 9,
    bold_rows = TRUE,
    scale = "row",
    annotation_col = heat_annotation,
    labels_col = sample_label_map[colnames(heat_mat)],
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = paste0("Top differentially expressed genes: ", GROUP_B, " vs ", GROUP_A)
  )
}

# ---- Combined cancer-pathway NES dot plot -----------------------------------

fgsea_plot_df <- gsea_df %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::filter(!is.na(padj), !is.na(NES)) %>%
  dplyr::mutate(
    direction_label = dplyr::if_else(NES > 0, paste0("Enriched in ", GROUP_B, " (NES > 0)"),
                                     paste0("Enriched in ", GROUP_A, " (NES < 0)")),
    neglog10_fdr = pmin(-log10(padj + 1e-300), DISPLAY_NEGLOG10_CAP),
    pathway_label = clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")
  ) %>%
  dplyr::group_by(direction_label) %>%
  dplyr::arrange(padj, dplyr::desc(abs(NES)), pathway_name, .by_group = TRUE) %>%
  dplyr::slice_head(n = TOP_N_GSEA_PER_DIRECTION) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(pathway_label = forcats::fct_reorder(pathway_label, NES))

if (nrow(fgsea_plot_df) > 0) {
  pathway_colors <- c()
  pathway_colors[paste0("Enriched in ", GROUP_B, " (NES > 0)")] <- "#E64B35"
  pathway_colors[paste0("Enriched in ", GROUP_A, " (NES < 0)")] <- "#3C5488"

  p_pathway_dot <- ggplot2::ggplot(
    fgsea_plot_df,
    ggplot2::aes(x = NES, y = pathway_label, size = neglog10_fdr, color = direction_label)
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
    ggplot2::geom_point(alpha = 0.90) +
    ggplot2::scale_size_continuous(name = "-log10(FDR)", range = c(2.5, 7)) +
    ggplot2::scale_color_manual(values = pathway_colors) +
    # Explicit legend order (an untitled legend is otherwise ordered by a hash
    # that changes between R sessions).
    ggplot2::guides(size = ggplot2::guide_legend(order = 1),
                    color = ggplot2::guide_legend(order = 2)) +
    pub_theme() +
    # Anchor the title block to the left edge of the whole plot rather than to
    # the panel (ggplot2's default). Pathway names on the y axis are long and
    # their width varies with the gene sets that pass filtering, so a
    # panel-anchored title is pushed right by the labels and can run off the
    # saved canvas. Matches sp_style() in 42_specificity_figures.R.
    ggplot2::theme(legend.position = "right", plot.title.position = "plot") +
    ggplot2::labs(
      title = paste0("Pathway programs altered in ", GROUP_B, " relative to ", GROUP_A),
      subtitle = paste0("fgseaMultilevel using ", gene_set_universe_label(), " gene sets"),
      x = "Normalized enrichment score",
      y = NULL,
      color = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_nes_dotplot"),
    p_pathway_dot,
    width = 9.5 * CLI$PLOT_WIDTH_SCALE,
    height = 7.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

# ---- NES barplots + supplementary pathway-selection score -------------------

# Main manuscript plots use NES directly, which is conventional and interpretable.
# The composite activation_strength_raw is retained only as a supplementary
# pathway-selection score because it is used later to weight miRNA reversal.

activated_plot_df <- activated_pathways %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::arrange(dplyr::desc(NES), pathway_name) %>%
  dplyr::slice_head(n = TOP_N_PATHWAY_BARS) %>%
  dplyr::mutate(
    pathway_label = make.unique(
      clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")
    ),
    pathway_label = factor(pathway_label, levels = rev(pathway_label)),
    neglog10_FDR = pmin(-log10(padj + 1e-300), PATHWAY_STRENGTH_NEGLOG10_CAP)
  )

if (nrow(activated_plot_df) > 0) {
  p_activated <- ggplot2::ggplot(
    activated_plot_df,
    ggplot2::aes(x = NES, y = pathway_label, fill = neglog10_FDR)
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_gradient(low = "#FCAE91", high = "#A50F15", name = "-log10(FDR)") +
    pub_theme() +
    ggplot2::labs(
      title = paste0("Cancer pathways enriched in ", GROUP_B, " (NES > 0)"),
      subtitle = paste0("fgseaMultilevel: ", GROUP_B, " vs ", GROUP_A, " (bar = NES, color = significance)"),
      x = "Normalized enrichment score (NES)",
      y = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_activated_nes"),
    p_activated,
    width = 10 * CLI$PLOT_WIDTH_SCALE,
    height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

suppressed_plot_df <- suppressed_pathways %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::arrange(NES, pathway_name) %>%
  dplyr::slice_head(n = TOP_N_PATHWAY_BARS) %>%
  dplyr::mutate(
    pathway_label = make.unique(
      clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")
    ),
    pathway_label = factor(
      pathway_label,
      levels = rev(pathway_label)
    ),
    neglog10_FDR = pmin(
      -log10(padj + 1e-300),
      PATHWAY_STRENGTH_NEGLOG10_CAP
    )
  )

if (nrow(suppressed_plot_df) > 0) {
  p_suppressed <- ggplot2::ggplot(
    suppressed_plot_df,
    ggplot2::aes(x = NES, y = pathway_label, fill = neglog10_FDR)
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_gradient(low = "#C6DBEF", high = "#08519C", name = "-log10(FDR)") +
    pub_theme() +
    ggplot2::labs(
      title = paste0("Cancer pathways enriched in ", GROUP_A, " (NES < 0)"),
      subtitle = paste0("fgseaMultilevel: ", GROUP_B, " vs ", GROUP_A, " (bar = NES, color = significance)"),
      x = "Normalized enrichment score (NES)",
      y = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_suppressed_nes"),
    p_suppressed,
    width = 10 * CLI$PLOT_WIDTH_SCALE,
    height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

selection_plot_df <- activated_pathways %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::arrange(
    dplyr::desc(activation_strength_raw),
    pathway_name
  ) %>%
  dplyr::slice_head(n = TOP_N_PATHWAY_BARS) %>%
  dplyr::mutate(
    pathway_label = make.unique(
      clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")
    ),
    pathway_label = factor(
      pathway_label,
      levels = rev(pathway_label)
    )
  )

if (nrow(selection_plot_df) > 0) {
  p_selection <- ggplot2::ggplot(
    selection_plot_df,
    ggplot2::aes(x = activation_strength_raw, y = pathway_label)
  ) +
    ggplot2::geom_col(fill = "#E64B35") +
    pub_theme() +
    ggplot2::labs(
      title = paste0("Pathway selection score (", GROUP_B, ")"),
      subtitle = paste0("Composite NES x capped -log10(FDR) used to weight pathways\n",
                        "in miRNA scoring; not an enrichment statistic"),
      x = "Selection score used for pathway weighting",
      y = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_selection_score"),
    p_selection,
    width = 10 * CLI$PLOT_WIDTH_SCALE,
    height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

# ---- Representative nonredundant pathway programs ---------------------------

if (nrow(representative_pathways) > 0) {

  rep_plot_df <- representative_pathways %>%
    filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
    dplyr::mutate(
      signed_strength =
        sign(NES) *
        abs(NES) *
        pmin(
          -log10(padj + 1e-300),
          PATHWAY_STRENGTH_NEGLOG10_CAP
        ),
      pathway_label = make.unique(
        clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")
      )
    ) %>%
    dplyr::arrange(
      dplyr::desc(abs(signed_strength)),
      pathway_name
    ) %>%
    dplyr::slice_head(
      n = TOP_N_REPRESENTATIVE_PATHWAYS
    ) %>%
    dplyr::mutate(
      pathway_label = factor(
        pathway_label,
        levels = rev(pathway_label)
      )
    )

  if (nrow(rep_plot_df) > 0) {
    p_rep <- ggplot2::ggplot(
      rep_plot_df,
      ggplot2::aes(x = signed_strength, y = pathway_label, fill = direction)
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_manual(values = stats::setNames(
        c("#E64B35", "#3C5488"),
        c(nes_direction(1), nes_direction(-1))
      ), na.value = "grey50") +
      pub_theme() +
      ggplot2::labs(
        title = "Representative nonredundant cancer pathway programs",
        subtitle = paste0("Collapsed by leading-edge Jaccard >= ", LEADING_EDGE_JACCARD_CUTOFF),
        x = "Signed pathway strength",
        y = NULL,
        fill = NULL
      )

    ggplot2::ggsave(
      figure_path("fig_representative"),
      p_rep,
      width = 10 * CLI$PLOT_WIDTH_SCALE,
      height = 7 * CLI$PLOT_HEIGHT_SCALE,
      dpi = FIG_DPI
    )
  }
}

# ---- Core leading-edge genes, reduced to top 20 -----------------------------

if (nrow(leading_edge_gene_summary) > 0) {

  le_plot_df <- leading_edge_gene_summary %>%
    dplyr::arrange(dplyr::desc(n_leading_edge_pathways), best_pathway_FDR, gene_key) %>%
    dplyr::slice_head(n = TOP_N_LEADING_EDGE_GENES) %>%
    dplyr::mutate(gene_label = factor(gene_key, levels = rev(gene_key)))

  p_le <- ggplot2::ggplot(le_plot_df, ggplot2::aes(x = n_leading_edge_pathways, y = gene_label)) +
    ggplot2::geom_col(fill = "grey35") +
    pub_theme(label_face = "bold", face_axis = "y") +
    ggplot2::labs(
      title = "Core leading-edge signature genes",
      subtitle = "Genes repeatedly contributing to significant cancer-pathway enrichment",
      x = "Number of significant leading-edge pathways",
      y = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_core_le"),
    p_le,
    width = 8.5 * CLI$PLOT_WIDTH_SCALE,
    height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

# ---- Pathway activity PCA using cancer-filtered pathways --------------------

top_pca_pathways <- pathway_activity_diff %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::arrange(pathway_padj, dplyr::desc(abs(pathway_logFC)), pathway_name) %>%
  dplyr::slice_head(n = min(CLI$TOP_N_PATHWAY_PCA, nrow(.))) %>%
  dplyr::pull(pathway_name)

top_pca_pathways <- intersect(top_pca_pathways, rownames(pathway_activity))

if (length(top_pca_pathways) >= 2) {

  pca_mat <- pathway_activity[top_pca_pathways, metadata$sample, drop = FALSE] %>%
    t() %>%
    scale()

  pca_path <- prcomp(pca_mat, center = TRUE, scale. = FALSE)

  pca_path_df <- as.data.frame(pca_path$x[, 1:2]) %>%
    tibble::rownames_to_column("sample") %>%
    dplyr::left_join(metadata, by = "sample")

  percent_var <- round(100 * summary(pca_path)$importance[2, 1:2], 1)

  p_path_pca <- ggplot2::ggplot(
    pca_path_df,
    ggplot2::aes(x = PC1, y = PC2, color = group, label = sample)
  ) +
    ggplot2::geom_point(size = 3.5) +
    ggrepel::geom_text_repel(size = 3.9, max.overlaps = 50,
                              seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "pathway_activity_PCA")) +
    ggplot2::scale_color_manual(values = get_group_colors(unique(pca_path_df$group))) +
    pub_theme() +
    ggplot2::labs(
      title = paste0("Cancer pathway activity PCA: ", GROUP_B, " vs ", GROUP_A),
      subtitle = paste0("Sample-level pathway scores from ", gene_set_universe_label(), " gene sets"),
      x = paste0("PC1: ", percent_var[1], "%"),
      y = paste0("PC2: ", percent_var[2], "%"),
      color = NULL
    )

  ggplot2::ggsave(
    figure_path("fig_pathway_pca"),
    p_path_pca,
    width = 8.5 * CLI$PLOT_WIDTH_SCALE,
    height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
    dpi = FIG_DPI
  )
}

# ---- Pathway activity heatmap, top 15 activated + top 15 suppressed ---------

heat_activated <- pathway_activity_diff %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::filter(!is.na(pathway_padj), pathway_logFC > 0) %>%
  dplyr::arrange(pathway_padj, dplyr::desc(abs(pathway_logFC)), pathway_name) %>%
  dplyr::slice_head(n = TOP_N_PATHWAY_ACTIVITY_PER_DIRECTION) %>%
  dplyr::pull(pathway_name)

heat_suppressed <- pathway_activity_diff %>%
  filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
  dplyr::filter(!is.na(pathway_padj), pathway_logFC < 0) %>%
  dplyr::arrange(pathway_padj, dplyr::desc(abs(pathway_logFC)), pathway_name) %>%
  dplyr::slice_head(n = TOP_N_PATHWAY_ACTIVITY_PER_DIRECTION) %>%
  dplyr::pull(pathway_name)

top_heat_pathways <- unique(c(heat_activated, heat_suppressed))
top_heat_pathways <- intersect(top_heat_pathways, rownames(pathway_activity))

if (length(top_heat_pathways) >= 2) {

  path_heat_mat <- pathway_activity[top_heat_pathways, metadata$sample, drop = FALSE]
  rownames(path_heat_mat) <- clean_pathway_label(rownames(path_heat_mat), width = FIG_LABEL_WRAP, mode = "truncate")

  path_annotation <- metadata %>%
    dplyr::select(sample, group, dplyr::all_of(COVARIATES_CLEAN)) %>%
    tibble::column_to_rownames("sample") %>%
    as.data.frame()

  # Rows are pathway programs, not gene symbols, so they stay plain: at this
  # size a bold multi-word program name crowds its neighbours.
  save_pub_heatmap(
    path_heat_mat,
    key = "fig_pathway_heatmap",
    width = 11,
    height = 8.5,
    bold_rows = FALSE,
    scale = "row",
    annotation_col = path_annotation,
    labels_col = sample_label_map[colnames(path_heat_mat)],
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = paste0("Cancer pathway activity: ", GROUP_B, " vs ", GROUP_A)
  )
}

# ---- Optional exploratory ML/robustness plots -------------------------------

if (isTRUE(RUN_ML) && ml_results_available && exists("ml_coef_final") && nrow(ml_coef_final) > 0) {

  ml_plot_df <- ml_coef_final %>%
    filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
    dplyr::arrange(dplyr::desc(abs(coefficient)), pathway_name) %>%
    dplyr::slice_head(n = TOP_N_EXPLORATORY_ML_PLOT) %>%
    dplyr::mutate(
      pathway_label = make.unique(clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")),
      pathway_label = factor(pathway_label, levels = rev(pathway_label))
    )

  if (nrow(ml_plot_df) > 0) {
    p_ml_coef <- ggplot2::ggplot(ml_plot_df, ggplot2::aes(x = coefficient, y = pathway_label)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
      ggplot2::geom_col(fill = "grey35") +
      pub_theme() +
      ggplot2::labs(
        title = "Exploratory ML-selected pathway features",
        subtitle = paste0("Positive coefficient pushes toward ", GROUP_B, ";\n",
                          "not a standalone predictive model"),
        x = "Elastic-net logistic regression coefficient",
        y = NULL
      )

    ggplot2::ggsave(
      figure_path("fig_ml_coef"),
      p_ml_coef,
      width = 10 * CLI$PLOT_WIDTH_SCALE,
      height = 7 * CLI$PLOT_HEIGHT_SCALE,
      dpi = FIG_DPI
    )
  }
}

if (isTRUE(RUN_ML) && isTRUE(N_BOOTSTRAP_PATHWAY > 0) && !is.null(bootstrap_stability) && nrow(bootstrap_stability) > 0) {

  stability_plot_df <- bootstrap_stability %>%
    filter_for_manuscript_pathways(pathway_col = "pathway_name") %>%
    dplyr::filter(selection_frequency >= CLI$BOOTSTRAP_SELECTION_DISPLAY_CUTOFF) %>%
    dplyr::arrange(dplyr::desc(selection_frequency), pathway_name) %>%
    dplyr::slice_head(n = TOP_N_EXPLORATORY_ML_PLOT) %>%
    dplyr::mutate(
      pathway_label = make.unique(clean_pathway_label(pathway_name, width = FIG_LABEL_WRAP, mode = "truncate")),
      pathway_label = factor(pathway_label, levels = rev(pathway_label))
    )

  if (nrow(stability_plot_df) > 0) {
    p_stability <- ggplot2::ggplot(stability_plot_df, ggplot2::aes(x = selection_frequency, y = pathway_label)) +
      ggplot2::geom_col(fill = "grey35") +
      ggplot2::coord_cartesian(xlim = c(CLI$BOOTSTRAP_SELECTION_DISPLAY_CUTOFF, 1.00)) +
      pub_theme() +
      ggplot2::labs(
        title = "Exploratory bootstrap pathway-selection stability",
        subtitle = paste0("Pathways selected in >=", scales::percent(CLI$BOOTSTRAP_SELECTION_DISPLAY_CUTOFF),
                          " of bootstraps; ", GROUP_B, " vs ", GROUP_A),
        x = "Selection frequency",
        y = NULL
      )

    ggplot2::ggsave(
      figure_path("fig_bootstrap"),
      p_stability,
      width = 10 * CLI$PLOT_WIDTH_SCALE,
      height = 7 * CLI$PLOT_HEIGHT_SCALE,
      dpi = FIG_DPI
    )
  }
}

if (!is.null(loo_stability_summary) && nrow(loo_stability_summary) > 0) {

  loo_plot_df <- loo_stability_summary %>%
    dplyr::filter(full_direction != "not_significant") %>%
    dplyr::arrange(dplyr::desc(loo_significant_frequency), full_padj, gene_key) %>%
    dplyr::slice_head(n = TOP_N_EXPLORATORY_ML_PLOT) %>%
    dplyr::left_join(
      deg %>% dplyr::select(gene_key, shrunk_log2FC),
      by = "gene_key"
    ) %>%
    dplyr::mutate(
      direction_label = dplyr::case_when(
        shrunk_log2FC > 0 ~ paste0("Up in ", GROUP_B),
        shrunk_log2FC < 0 ~ paste0("Down in ", GROUP_B),
        TRUE ~ "Direction not available"
      ),
      gene_label = factor(gene_key, levels = rev(unique(gene_key)))
    )

  if (nrow(loo_plot_df) > 0) {
    loo_colors <- c(
      setNames("#B2182B", paste0("Up in ", GROUP_B)),
      setNames("#2166AC", paste0("Down in ", GROUP_B)),
      "Direction not available" = "grey60"
    )

    p_loo <- ggplot2::ggplot(
      loo_plot_df,
      ggplot2::aes(x = loo_significant_frequency, y = gene_label, fill = direction_label)
    ) +
      ggplot2::geom_col() +
      ggplot2::geom_vline(xintercept = 0.8, linetype = "dashed", color = "grey35") +
      ggplot2::scale_fill_manual(values = loo_colors) +
      pub_theme(label_face = "bold", face_axis = "y") +
      ggplot2::labs(
        title = "Leave-one-out gene signature stability",
        subtitle = paste0("Color = direction in ", GROUP_B, "; dashed line = 80% LOO stability"),
        x = "LOO significant frequency",
        y = NULL,
        fill = NULL
      )

    ggplot2::ggsave(
      figure_path("fig_loo_genes"),
      p_loo,
      width = 8.5 * CLI$PLOT_WIDTH_SCALE,
      height = 6.5 * CLI$PLOT_HEIGHT_SCALE,
      dpi = FIG_DPI
    )
  }
}

cat("Manuscript-oriented figures created.\n\n")

# ---- saved signature object and analysis notes ----------------------------------

final_signature_summary <- list(
  project = "Generalized context-state signature discovery",
  version = PIPELINE_VERSION,
  comparison = paste0(GROUP_B, "_vs_", GROUP_A),
  project_dir = PROJECT_DIR,
  data_type = DATA_TYPE,
  organism = ORGANISM,
  gene_id_type = GENE_ID_TYPE,
  gene_id_mapping_summary = gene_id_mapping_summary,
  group_A = GROUP_A,
  group_B = GROUP_B,
  covariates = COVARIATES_CLEAN,
  design_formula = design_formula,
  de_method_used = DE_METHOD_USED,
  shrink_method_used = shrink_method_used,
  metadata = metadata,
  qc_pca = pca_qc_df,
  covariate_variance = covariate_variance,
  deg = deg,
  gene_signal = gene_signal,
  gsea_all = gsea_df,
  activated_pathways = activated_pathways,
  suppressed_pathways = suppressed_pathways,
  leading_edge_gene_summary = leading_edge_gene_summary,
  tf_activity_result = if (exists("tf_activity_result")) tf_activity_result else NULL,
  tf_influence = if (exists("tf_influence")) tf_influence else NULL,
  pathway_clusters = pathway_clusters,
  representative_pathways = representative_pathways,
  pathway_direction_summary = pathway_direction_summary,
  key_biology_pathways = key_biology_pathways,
  key_biology_significant = key_biology_significant,
  pathway_activity = pathway_activity,
  pathway_activity_diff = pathway_activity_diff,
  pathway_activity_concordance = if (exists("pathway_activity_concordance")) pathway_activity_concordance else NULL,
  pathway_signature_summary = if (exists("pathway_signature_summary")) pathway_signature_summary else NULL,
  loo_pathway_stability_summary = if (exists("loo_pathway_stability_summary")) loo_pathway_stability_summary else NULL,
  mirna_de = if (exists("mirna_result") && !is.null(mirna_result)) mirna_result$deg else NULL,
  mirna_candidate_context = if (exists("mirna_result") && !is.null(mirna_result)) mirna_result$candidate_context else NULL,
  ml_coefficients = if (exists("ml_coef_final")) ml_coef_final else NULL,
  ml_predictions = if (exists("ml_prediction")) ml_prediction else NULL,
  ml_summary = if (exists("ml_summary")) ml_summary else NULL,
  nested_cv_predictions = if (exists("nested_cv_predictions")) nested_cv_predictions else NULL,
  nested_cv_summary = if (exists("nested_cv_summary")) nested_cv_summary else NULL,
  nested_cv_selected_features = if (exists("nested_cv_selected_features")) nested_cv_selected_features else NULL,
  bootstrap_stability = bootstrap_stability,
  loo_skip_log = loo_skip_log,
  loo_stability_summary = loo_stability_summary
)

save_object(final_signature_summary, "signature_rds")

analysis_notes <- c(
  paste("PART 2 STATE-TRANSITION SIGNATURE PIPELINE", PIPELINE_VERSION),
  paste("Project directory:", PROJECT_DIR),
  paste("Input source: standardized Part 1 files from", DATASET_ID),
  paste("Comparison:", GROUP_B, "vs", GROUP_A),
  paste("Objective:", OBJECTIVE, "- rank miRNA mimics that would repress the programs enriched in", GROUP_B),
  paste("Data type:", DATA_TYPE),
  paste("Organism:", ORGANISM),
  paste("Gene ID type:", GENE_ID_TYPE),
  paste("Covariates:", paste(COVARIATES_CLEAN, collapse = ", ")),
  paste("Differential-expression method:", DE_METHOD_USED),
  paste("Model design:", deparse(design_formula)),
  paste("Shrink method used:", shrink_method_used),
  "",
  "Input preparation:",
  "This is Part 2 of the pipeline. GEO downloading and standardized input-file creation are handled by Part 1.",
  "This script directly reads count_matrix.csv, sample_metadata.csv, and optional matched miRNA files from PROJECT_DIR.",
  "",
  "Main interpretation:",
  paste0("Genes with a positive rank score are higher in ", GROUP_B, " than in ", GROUP_A,
         "; gene sets with positive NES are enriched in ", GROUP_B, " (their genes rank toward ", GROUP_B, ")."),
  paste0("Genes with a negative rank score are lower in ", GROUP_B,
         "; gene sets with negative NES are enriched in ", GROUP_A, "."),
  "Enrichment direction shows where a gene set's genes rank; it does not by itself show that the pathway is more or less active.",
  "In column and object names, 'activated' and 'suppressed' mean NES > 0 and NES < 0 in this sense.",
  "",
  "Ranking metric:",
  paste("Primary GSEA rank metric:", rank_metric_used_primary, "(DESeq2 Wald statistic/limma t-statistic when available)."),
  "The older rank_score = effect-size log2FC x capped -log10(pvalue) is retained as a sensitivity metric and for gene/pathway weighting, but is not the primary GSEA rank.",
  "",
  "GSEA method:",
  "fgseaMultilevel with adaptive multilevel splitting.",
  paste("Pathway FDR cutoff:", GSEA_FDR_CUTOFF),
  paste0("Gene-set universe: every Hallmark and KEGG_LEGACY set",
         if (isTRUE(INCLUDE_REACTOME_COLLECTION)) ", every Reactome set" else "",
         if (isTRUE(INCLUDE_C6_COLLECTION)) " and every C6 oncogenic signature" else "",
         " with ", MIN_GS_SIZE, "-", MAX_GS_SIZE, " measured genes is tested, each collection with its own FDR. ",
         "The cancer-relevance label (curated Hallmark subset, keyword-matched KEGG_LEGACY/Reactome, all C6) is applied after testing ",
         "and decides which significant sets are displayed and passed to miRNA scoring."),
  "",
  "Pathway redundancy:",
  paste("Significant pathways were collapsed separately for each direction (NES > 0, NES < 0) using leading-edge Jaccard cutoff:", LEADING_EDGE_JACCARD_CUTOFF),
  "Representative pathways are selected by collection priority among significant cluster members: Hallmark -> KEGG/C2 -> C6. The statistically strongest member is retained separately.",
  "",
  "ML interpretation:",
  "The primary pathway-level ML model is exploratory and interpretable.",
  "Positive model coefficients indicate pathway activities that push samples toward Group B.",
  "Negative model coefficients indicate pathway activities that push samples toward Group A.",
  "The apparent AUC is not nested because feature selection uses all samples and should not be interpreted as unbiased predictive performance.",
  "If RUN_NESTED_CV_ML is TRUE, nested LOO evaluation repeats feature selection inside each held-out split and is the leakage-controlled performance estimate.",
  "Nested LOO feature selection ranks pathways by adjusted P value, then nominal P value, matching the main pathway-selection logic.",
  "Bootstrap pathway stability recomputes centering and scaling inside each resample to avoid mild global-scaling leakage.",
  paste("Parallelization:", ifelse(USE_PARALLEL, paste0("enabled with ", parallel_status$workers, " workers"), "disabled")),
  "With fewer than 12 samples, apparent and nested AUC values have very high variance and should not be interpreted as reliable predictive-performance estimates.",
  "For small sample sizes, the ML output should be used for pathway prioritization and biological interpretation, not clinical prediction.",
  "",
  "LOO stability interpretation:",
  "LOO iterations with invalid covariate structure or rank-deficient design are logged in the skipped-iterations file.",
  "Pathway-level LOO reruns DE -> ranking -> fgsea after each sample is removed and should be framed as robustness to single-sample removal, not replication.",
  "The LOO fgsea starts from the full-data eligible gene sets, intersects their members with each fold's ranked genes, reapplies the size limits, and adjusts P values within each collection.",
  "",
  "Internal support:",
  "Leading-edge membership, ssGSEA concordance, TF activity and LOO stability are all computed from the same expression data; they show internal consistency, not independent validation.",
  "The ssGSEA concordance compares group means of ssGSEA scores (not covariate-adjusted).",
  "",
  "This part performs the mRNA signature/pathway analysis and optional miRNA differential expression. The target-based miRNA ranking happens in Part 3 below."
)

save_text(analysis_notes, "analysis_notes")

# Optional stronger environment reproducibility for manuscript/code sharing.
# This creates/updates renv.lock in PROJECT_DIR when RUN_RENV_SNAPSHOT is TRUE.
if (isTRUE(RUN_RENV_SNAPSHOT)) {
  if (!requireNamespace("renv", quietly = TRUE)) {
    install.packages("renv")
  }

  renv::init(project = PROJECT_DIR, bare = TRUE, restart = FALSE)
  renv::snapshot(project = PROJECT_DIR, prompt = FALSE)

  cat("renv.lock created/updated in PROJECT_DIR.\n")
}

if (isTRUE(USE_PARALLEL)) {
  future::plan(future::sequential)
  cat("Future parallel backend reset to sequential.\n")
}

cat("\n============================================================\n")
cat("Signature analysis (Part 2) complete: ", GROUP_B, " vs ", GROUP_A, ".\n", sep = "")
cat("Tables: results/2_expression_signature, results/3_pathway_programs,\n")
cat("        results/5_robustness_validation/signature; figures: results/6_figures.\n")
cat("============================================================\n")
