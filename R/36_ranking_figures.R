# =============================================================================
# Part 3 | Candidate detail tables and ranking figures.
# =============================================================================

# ---- detail tables for the top candidates -------------------------------------------

top_mirna_keys <- ranked_miRNAs %>%
  dplyr::slice_head(n = TOP_N_CANDIDATES) %>%
  dplyr::pull(mirna_key)

top_mirna_pathway_targets <- pathway_detail_all %>%
  dplyr::filter(mirna_key %in% top_mirna_keys) %>%
  dplyr::left_join(
    ranked_miRNAs %>% dplyr::select(mirna_key, rank, integrated_priority_score, expression_status),
    by = "mirna_key"
  ) %>%
  dplyr::mutate(pathway_target_score_0_1 = scale01(pathway_target_score_raw)) %>%
  dplyr::arrange(rank, dplyr::desc(pathway_target_score_raw)) %>%
  dplyr::select(
    rank, mirna, mirna_key, expression_status, integrated_priority_score,
    pathway_name, pathway_label, pathway_NES, pathway_FDR,
    pathway_target_score_raw, pathway_target_score_0_1,
    n_hit_genes, n_leading_edge_hit_genes,
    hit_genes, top_gene_contributions
  )

save_table(top_mirna_pathway_targets, "top_pathway_targets")

top_mirna_target_genes <- active_target_hits_all %>%
  dplyr::filter(mirna_key %in% top_mirna_keys) %>%
  dplyr::left_join(
    ranked_miRNAs %>% dplyr::select(mirna_key, rank, integrated_priority_score, expression_status),
    by = "mirna_key"
  ) %>%
  dplyr::group_by(rank, mirna, mirna_key, target) %>%
  dplyr::summarise(
    expression_status = dplyr::first(expression_status),
    integrated_priority_score = dplyr::first(integrated_priority_score),
    gene_log2FC = dplyr::first(log2fc),
    gene_weight_0_1 = max(gene_weight_0_1, na.rm = TRUE),
    total_target_gene_contribution = sum(hit_score, na.rm = TRUE),
    n_pathways_containing_target = dplyr::n_distinct(pathway_name),
    leading_edge_gene = any(leading_edge_hit),
    pathways = collapse_values(pathway_label[order(-hit_score)], n = 10),
    support_type = collapse_values(support_type, n = 5),
    dplyr::across(c(is_site_specific, is_expression_protein_supported,
                    is_reporter_supported, is_binding_supported, is_prediction_supported),
                  any),
    # Every pathway row for this pair comes from the same target record.
    dplyr::across(dplyr::all_of(target_provenance_fields), dplyr::first),
    validated_target = any(is_validated, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(rank, dplyr::desc(total_target_gene_contribution))

save_table(top_mirna_target_genes, "top_target_genes")



# ---- ranking figures ------------------------------------------------------------------

cat("Generating publication-quality figures...\n")

# ---- Figure 1: ranked candidate bar/lollipop ----------------
plot_top <- ranked_miRNAs %>%
  dplyr::slice_head(n = TOP_N_FIGURE) %>%
  dplyr::mutate(
    # An asterisk marks miRNAs that also pass the degree-matched null.
    mirna_label = forcats::fct_reorder(
      paste0(mirna, ifelse(dplyr::coalesce(is_program_specific, FALSE), " *", "")),
      integrated_priority_score),
    expression_group = dplyr::case_when(
      expression_status == paste0("down_in_", GROUP_B) ~ paste("Downregulated in", GROUP_B),
      stringr::str_detect(expression_status, "trend_down") ~ paste("Trend down in", GROUP_B),
      expression_status == paste0("up_in_", GROUP_B) ~ paste("Upregulated in", GROUP_B),
      stringr::str_detect(expression_status, "trend_up") ~ paste("Trend up in", GROUP_B),
      TRUE ~ "Neutral / not measured"
    )
  )

p_rank <- ggplot(plot_top, aes(x = integrated_priority_score, y = mirna_label)) +
  geom_col(aes(fill = expression_group), width = 0.68, alpha = 0.90) +
  geom_point(aes(x = program_opposition_score_0_1), size = 2.2, color = "black") +
  labs(
    title = if (isTRUE(PRIMARY_REQUIRES_NULL_FDR)) {
      "FDR-qualified miRNAs by integrated priority"
    } else {
      "Top miRNAs by integrated priority"
    },
    subtitle = paste0("Bars show integrated priority. Dots show the program-opposition component.\n",
                      "* targets the program more than chance\n",
                      "(targeting-specificity q <= ", PRIMARY_NULL_FDR,
                      ", not the miRNA expression FDR)."),
    x = "Relative score within the candidate set",
    y = NULL,
    fill = "miRNA expression"
  ) +
  scale_x_continuous(limits = c(0, 1.03), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(
    values = stats::setNames(
      c("#0072B2", "#56B4E9", "#D55E00", "#E69F00", "grey70"),
      c(paste("Downregulated in", GROUP_B), paste("Trend down in", GROUP_B),
        paste("Upregulated in", GROUP_B), paste("Trend up in", GROUP_B),
        "Neutral / not measured")
    )
  ) +
  pub_theme() +
  theme(legend.position = "right")

save_pub_plot(p_rank, "fig1", width = 8.5, height = 6.8)

# ---- Figure 2: reversal vs miRNA loss quadrant ---------------
quad_df <- ranked_miRNAs %>%
  dplyr::mutate(
    label_flag = rank <= TOP_N_VOLCANO_HIGHLIGHT |
      (candidate_class == CANDIDATE_CLASS_LABELS[["best"]] & rank <= TOP_N_CANDIDATES),
    plot_class = dplyr::case_when(
      candidate_class == CANDIDATE_CLASS_LABELS[["best"]] ~ "Lost + strong opposition",
      candidate_class == CANDIDATE_CLASS_LABELS[["trend_down"]] ~ "Opposition + down trend",
      candidate_class == CANDIDATE_CLASS_LABELS[["up"]] ~ "Strong opposition but miRNA up",
      candidate_class == CANDIDATE_CLASS_LABELS[["neutral"]] ~ "Strong opposition only",
      TRUE ~ "Other"
    )
  )

p_quad <- ggplot(
  quad_df,
  aes(
    x = program_opposition_score_0_1,
    y = mirna_loss_score_0_1,
    size = pmax(n_cancer_pathways_hit, 1),
    color = plot_class
  )
) +
  geom_vline(xintercept = high_reversal_cut, linetype = "dashed", linewidth = 0.35) +
  geom_hline(yintercept = stats::quantile(quad_df$mirna_loss_score_0_1,
                                     CANDIDATE_HIGH_QUANTILE, na.rm = TRUE), linetype = "dashed", linewidth = 0.35) +
  geom_point(alpha = 0.78) +
  ggrepel::geom_text_repel(
    data = quad_df %>% dplyr::filter(label_flag),
    aes(label = mirna),
    size = 3.9,
    max.overlaps = 50,
    box.padding = 0.35,
    min.segment.length = 0,
    seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "miRNA_reversal_quadrant")
  ) +
  scale_x_continuous(limits = c(0, 1.03)) +
  scale_y_continuous(limits = c(0, 1.03)) +
  scale_size_continuous(name = "Cancer pathways hit", range = c(1.5, 7)) +
  # Explicit legend order (see Fig 6B): keeps the figure identical across runs.
  guides(size = guide_legend(order = 1), color = guide_legend(order = 2)) +
  scale_color_manual(
    values = c(
      "Best: lost + reversal" = "#0072B2",
      "Reversal + down trend" = "#56B4E9",
      "High reversal but upregulated" = "#D55E00",
      "High reversal only" = "#009E73",
      "Other" = "grey65"
    )
  ) +
  labs(
    title = "Predicted program opposition and endogenous miRNA loss",
    subtitle = "Dashed lines show the display thresholds for the two score components",
    x = "Program-opposition score",
    y = paste0("miRNA loss score in ", GROUP_B),
    color = NULL
  ) +
  pub_theme() +
  theme(legend.position = "right")

save_pub_plot(p_quad, "fig2", width = 8.2, height = 6.4)

# ---- Figure 3: miRNA × pathway target heatmap ----------------
heat_mirnas <- ranked_miRNAs %>%
  dplyr::slice_head(n = TOP_N_HEATMAP_MIRNAS) %>%
  dplyr::pull(mirna_key)

heat_pathways <- top_mirna_pathway_targets %>%
  dplyr::filter(mirna_key %in% heat_mirnas) %>%
  dplyr::group_by(pathway_label) %>%
  dplyr::summarise(total_score = sum(pathway_target_score_raw, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(total_score), pathway_label) %>%
  dplyr::slice_head(n = TOP_N_HEATMAP_PATHWAYS) %>%
  dplyr::pull(pathway_label)

heat_df <- top_mirna_pathway_targets %>%
  dplyr::filter(mirna_key %in% heat_mirnas, pathway_label %in% heat_pathways) %>%
  dplyr::mutate(
    mirna = factor(mirna, levels = rev(ranked_miRNAs$mirna[ranked_miRNAs$mirna_key %in% heat_mirnas])),
    pathway_label = factor(pathway_label, levels = heat_pathways),
    pathway_target_score_0_1 = scale01(pathway_target_score_raw)
  )

p_heat <- ggplot(heat_df, aes(x = pathway_label, y = mirna, fill = pathway_target_score_0_1)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(n_hit_genes > 0, n_hit_genes, "")), size = 2.4) +
  scale_fill_gradient(low = "grey95", high = "#0072B2", name = "Targeting\nscore") +
  labs(
    title = "Cancer pathways targeted by top miRNA candidates",
    subtitle = "Numbers indicate targeted genes per miRNA-pathway pair",
    x = NULL,
    y = NULL
  ) +
  # miRNA rows and pathway columns, so no bolding; the angle is kept but the
  # sizes now come from the theme instead of overriding it.
  pub_theme() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "right"
  )

save_pub_plot(p_heat, "fig3", width = 11.5, height = 6.5)

# ---- Figure 4: score-component heatmap ----------------------
component_df <- ranked_miRNAs %>%
  dplyr::slice_head(n = min(CLI$TOP_N_COMPONENT_HEATMAP, nrow(ranked_miRNAs))) %>%
  dplyr::transmute(
    mirna,
    `Program opposition (tiered)`      = program_opposition_0_1,
    `Mechanistic depth (per-pathway)`  = mechanistic_depth_0_1,
    `Mechanistic breadth (n pathways)` = mechanistic_breadth_0_1,
    `miRNA loss in group B`            = mirna_loss_0_1,
    `Functional assay support`         = validated_bonus_0_1,
    `Low protective-pathway targeting` = 1 - dplyr::coalesce(protective_penalty_0_1, 0),
    `Target specificity`               = 1 - dplyr::coalesce(promiscuity_penalty_0_1, 0)
  ) %>%
  tidyr::pivot_longer(-mirna, names_to = "component", values_to = "score") %>%
  dplyr::mutate(
    mirna = factor(mirna, levels = rev(unique(ranked_miRNAs$mirna[seq_len(min(CLI$TOP_N_COMPONENT_HEATMAP, nrow(ranked_miRNAs)))]))),
    # These must match the column names created just above. The old levels
    # still listed the three retired axes, so the MAIN axis ("Program
    # opposition (tiered)") fell outside the levels and was plotted as NA.
    component = factor(component, levels = c(
      "Program opposition (tiered)",
      "Mechanistic depth (per-pathway)", "Mechanistic breadth (n pathways)",
      "miRNA loss in group B", "Functional assay support",
      "Low protective-pathway targeting", "Target specificity"
    ))
  )

p_comp <- ggplot(component_df, aes(x = component, y = mirna, fill = score)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient(low = "grey95", high = "#009E73", name = "Scaled\ncomponent") +
  labs(
    title = "Score component profiles of the top miRNA candidates",
    subtitle = "Colors show normalized components before applying score weights",
    x = NULL,
    y = NULL
  ) +
  pub_theme() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

save_pub_plot(p_comp, "fig4", width = 10.5, height = 5.8)

# ---- Figure 5: miRNA expression volcano ---------------------
volc_df <- mirna_de %>%
  dplyr::mutate(
    neglog10_padj = p3_safe_neglog10(padj_for_score, cap = MIRNA_VOLCANO_NEGLOG10_CAP),
    sig_class = dplyr::case_when(
      padj_for_score <= FDR_CUTOFF & log2FoldChange < 0 ~ paste0("Down in ", GROUP_B),
      padj_for_score <= FDR_CUTOFF & log2FoldChange > 0 ~ paste0("Up in ", GROUP_B),
      TRUE ~ "Not significant"
    ),
    top_ranked = mirna_key %in% ranked_miRNAs$mirna_key[seq_len(min(CLI$TOP_N_VOLCANO_HIGHLIGHT, nrow(ranked_miRNAs)))]
  )

label_volc <- volc_df %>%
  dplyr::filter(top_ranked |
      (padj_for_score <= FDR_CUTOFF & abs(log2FoldChange) >= LOG2FC_CUTOFF)) %>%
  dplyr::arrange(padj_for_score, dplyr::desc(abs(log2FoldChange_used)), mirna_key) %>%
  dplyr::slice_head(n = TOP_N_MIRNA_VOLCANO_LABELS)

expr_volcano_colors <- setNames(
  c("#0072B2", "#D55E00", "grey70"),
  c(paste0("Down in ", GROUP_B), paste0("Up in ", GROUP_B), "Not significant")
)

p_volc <- ggplot(volc_df, aes(x = log2FoldChange, y = neglog10_padj, color = sig_class)) +
  geom_point(alpha = 0.75, size = 1.4) +
  geom_vline(xintercept = 0, linetype = "solid", linewidth = 0.25) +
  geom_hline(yintercept = -log10(FDR_CUTOFF), linetype = "dashed", linewidth = 0.35) +
  ggrepel::geom_text_repel(
    data = label_volc,
    aes(label = mirna),
    size = 3.9,
    max.overlaps = 40,
    box.padding = 0.35,
    min.segment.length = 0,
    seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "miRNA_expression_volcano")
  ) +
  # Same capped-axis pile-up as the mRNA volcano; see 28_signature_figures.R.
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.20))) +
  scale_color_manual(values = expr_volcano_colors) +
  labs(
    title = paste0("Matched miRNA expression in ", GROUP_B, " cells"),
    subtitle = "Labels highlight significant and top-ranked candidates",
    x = paste0("miRNA log2 fold-change: ", GROUP_B, " vs ", GROUP_A),
    y = "-log10 adjusted P-value",
    color = NULL
  ) +
  pub_theme() +
  theme(legend.position = "right")

save_pub_plot(p_volc, "fig5", width = 8, height = 6)


# ---- Figure 6: target-gene reversal heatmap ------------------
# This figure checks the most important biological assumption:
# top miRNAs should target genes that are upregulated in resistant cells.

top_mechanistic_keys <- ranked_miRNAs %>%
  dplyr::filter(
    rank <= TOP_N_MECHANISTIC_MIRNAS |
      candidate_class %in% CANDIDATE_CLASS_LABELS[c("best", "trend_down")]
  ) %>%
  dplyr::slice_head(n = TOP_N_MECHANISTIC_MIRNAS) %>%
  dplyr::pull(mirna_key)

top_target_gene_table <- active_target_hits_all %>%
  dplyr::filter(mirna_key %in% top_mechanistic_keys) %>%
  dplyr::left_join(
    ranked_miRNAs %>%
      dplyr::select(mirna_key, mirna_rank = rank, integrated_priority_score, expression_status),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(
    deg %>% dplyr::select(gene_key, gene_log2FC = log2fc, gene_padj = padj_for_score),
    by = c("target" = "gene_key")
  ) %>%
  dplyr::group_by(target) %>%
  dplyr::summarise(
    top_miRNAs_targeting_gene = collapse_values(mirna[order(mirna_rank)], n = 5),
    n_top_miRNAs_targeting_gene = dplyr::n_distinct(mirna_key),
    total_target_score = sum(hit_score, na.rm = TRUE),
    max_target_score = max(hit_score, na.rm = TRUE),
    leading_edge_gene = any(leading_edge_hit, na.rm = TRUE),
    gene_log2FC = dplyr::first(gene_log2FC),
    gene_padj = dplyr::first(gene_padj),
    top_pathways = collapse_values(pathway_label[order(-hit_score)], n = 5),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(leading_edge_gene), dplyr::desc(total_target_score), target) %>%
  dplyr::slice_head(n = TOP_N_TARGET_GENES)

save_table(top_target_gene_table, "top_target_gene_reversal")

if (exists("vst_mat") && exists("metadata") &&
    length(top_target_gene_table$target) >= CLI$MIN_TARGET_GENES_FOR_HEATMAP) {

  target_heat_genes <- intersect(top_target_gene_table$target, rownames(vst_mat))

  if (length(target_heat_genes) >= CLI$MIN_TARGET_GENES_FOR_HEATMAP) {
    target_heat_mat <- vst_mat[target_heat_genes, metadata$sample, drop = FALSE]

    row_anno <- top_target_gene_table %>%
      dplyr::filter(target %in% target_heat_genes) %>%
      dplyr::select(
        target,
        leading_edge_gene,
        n_top_miRNAs_targeting_gene,
        gene_log2FC
      ) %>%
      dplyr::mutate(
        leading_edge_gene = factor(ifelse(leading_edge_gene, "Leading edge", "Pathway member")),
        gene_log2FC_group = dplyr::case_when(
          gene_log2FC >= LOG2FC_CUTOFF ~ "Strong up",
          gene_log2FC > 0 ~ "Up",
          TRUE ~ "Other"
        )
      ) %>%
      dplyr::select(-gene_log2FC) %>%
      tibble::column_to_rownames("target") %>%
      as.data.frame()

    col_anno <- metadata %>%
      dplyr::select(sample, group) %>%
      tibble::column_to_rownames("sample") %>%
      as.data.frame()

    # Rows are gene symbols, so they are bolded; the miRNA annotation track
    # and every other label follow the run's heatmap typography settings.
    save_pub_heatmap(
      target_heat_mat,
      key = "fig6",
      width = 10,
      height = 9,
      bold_rows = TRUE,
      scale = "row",
      annotation_col = col_anno,
      annotation_row = row_anno,
      labels_col = if (exists("sample_label_map")) sample_label_map[colnames(target_heat_mat)] else colnames(target_heat_mat),
      show_rownames = TRUE,
      show_colnames = TRUE,
      main = paste0("Upregulated ", GROUP_B, "-state genes targeted by top miRNA candidates")
    )
  }
}


# ---- Biological module helpers --------------------------------
assign_resistance_module <- function(pathway_name) {
  x <- toupper(pathway_name)
  dplyr::case_when(
    stringr::str_detect(x, "E2F|CELL_CYCLE|CYCLIN|CDK|G2M|MITOTIC|CDC25|TELOPHASE") ~ "Cell cycle / E2F",
    stringr::str_detect(x, "EGFR|ERBB|RAS|RAF|MEK|ERK|MAPK|KIT|AREG") ~ "EGFR-RAS-MAPK",
    stringr::str_detect(x, "PI3K|AKT|MTOR|PTEN") ~ "PI3K-AKT-mTOR",
    stringr::str_detect(x, "METABOL|OXIDATIVE_PHOSPHORYLATION|OXPHOS|GLYCOLYSIS|FATTY|LIPID|MITOCHON") ~ "Metabolic adaptation",
    stringr::str_detect(x, "DNA_DAMAGE|DNA_REPAIR|DDR|REPLICATION|P53|TP53|CHECKPOINT") ~ "DNA damage / p53",
    stringr::str_detect(x, "APOPTOSIS|ANOIKIS|SURVIVAL|TWEAK|TNF") ~ "Apoptosis / survival",
    stringr::str_detect(x, "NFKB|NF_KB|TNFA|INFLAM|IL6|JAK|STAT|IMMUNE|CYTOKINE") ~ "NF-kB / inflammation",
    stringr::str_detect(x, "EMT|EPITHELIAL_MESENCHYMAL|STEM|PLURIPOTENT|BMI1|MEL18|NOTCH|HEDGEHOG|WNT|TGF") ~ "EMT / stemness",
    stringr::str_detect(x, "ROS|REACTIVE_OXYGEN|UNFOLDED|UPR|PROTEASOME|CHAPERONE|AUTOPHAGY|STRESS") ~ "Stress / UPR / autophagy",
    TRUE ~ "Other cancer program"
  )
}

# ---- Figure 7: miRNA-module coverage dot plot ------------------
module_coverage <- active_target_hits_all %>%
  dplyr::filter(mirna_key %in% top_mirna_keys) %>%
  dplyr::mutate(module = assign_resistance_module(pathway_name)) %>%
  dplyr::group_by(mirna_key, mirna, module) %>%
  dplyr::summarise(
    module_target_score = sum(hit_score, na.rm = TRUE),
    n_target_genes = dplyr::n_distinct(target),
    n_leading_edge_genes = dplyr::n_distinct(target[leading_edge_hit]),
    pathways = collapse_values(clean_pathway_label(pathway_name, width = 35), n = 5),
    target_genes = collapse_values(target[order(-hit_score, target)], n = 20),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    ranked_miRNAs %>% dplyr::select(mirna_key, rank, integrated_priority_score),
    by = "mirna_key"
  ) %>%
  dplyr::mutate(
    module_target_score_0_1 = scale01(module_target_score),
    mirna = factor(mirna, levels = rev(ranked_miRNAs$mirna[ranked_miRNAs$mirna_key %in% top_mirna_keys])),
    module = factor(module, levels = c(
      "Cell cycle / E2F", "EGFR-RAS-MAPK", "PI3K-AKT-mTOR",
      "Metabolic adaptation", "DNA damage / p53", "Apoptosis / survival",
      "NF-kB / inflammation", "EMT / stemness", "Stress / UPR / autophagy",
      "Other cancer program"
    ))
  ) %>%
  dplyr::arrange(rank, module)

save_table(module_coverage, "module_coverage")

if (nrow(module_coverage) > 0) {
  p_module <- ggplot2::ggplot(
    module_coverage,
    ggplot2::aes(x = module, y = mirna, size = n_target_genes, fill = module_target_score_0_1)
  ) +
    ggplot2::geom_point(shape = 21, color = "grey20", alpha = 0.9) +
    ggplot2::scale_fill_gradient(low = "grey95", high = "#0072B2", name = "Module\ntargeting score") +
    ggplot2::scale_size_continuous(name = "Target genes", range = c(1.5, 7)) +
    ggplot2::labs(
      title = paste0("Programs enriched in ", GROUP_B, " targeted by the top miRNA candidates"),
      subtitle = "Dot size shows target-gene coverage. Color shows weighted targeting.",
      x = NULL,
      y = NULL
    ) +
    pub_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "right"
    )

  save_pub_plot(p_module, "fig7_module", width = 11, height = 6.5)
}


# ---- Figure 8: candidate benefit / liability profile ----------
# A diverging profile rather than a near-uniform heatmap.
# Evidence FOR the candidate extends right (teal); therapeutic
# LIABILITIES extend left (red) from a shared centre line. Each
# miRNA becomes a distinct benefit/risk silhouette.
candidate_evidence <- ranked_miRNAs %>%
  dplyr::slice_head(n = min(CLI$TOP_N_EVIDENCE_MATRIX, nrow(ranked_miRNAs))) %>%
  dplyr::transmute(
    rank,
    mirna,
    candidate_class,
    `Endogenous miRNA loss`            = mirna_loss_0_1,
    `Program opposition (tiered)`      = program_opposition_0_1,
    `Driver (leading-edge) targets`    = dplyr::coalesce(driver_target_fraction, 0),
    `Mechanistic depth (per-pathway)`  = mechanistic_depth_0_1,
    `Mechanistic breadth (n pathways)` = mechanistic_breadth_0_1,
    `Target specificity`               = 1 - promiscuity_penalty_0_1,
    `Functional assay support`         = validated_bonus_0_1,
    `Low protective targeting`         = 1 - protective_penalty_0_1,
    `Integrated score`                 = integrated_priority_score
  )

save_table(candidate_evidence, "evidence_matrix")

# Long form split into benefit (positive x) and liability (negative x).
# Benefit layers reward the candidate; liability layers are the raw
# penalties (protective targeting, low specificity) plotted leftward.
benefit_layers <- c(
  "Program opposition"    = "program_opposition_0_1",
  "miRNA loss"            = "mirna_loss_0_1",
  "Functional assay support" = "validated_bonus_0_1"
)
liability_layers <- c(
  "Protective targeting"  = "protective_penalty_0_1",
  "Low specificity"       = "promiscuity_penalty_0_1"
)

evidence_source <- ranked_miRNAs %>%
  dplyr::slice_head(n = min(CLI$TOP_N_BENEFIT_LIABILITY, nrow(ranked_miRNAs)))

diverge_benefit <- evidence_source %>%
  dplyr::select(mirna, dplyr::all_of(unname(benefit_layers))) %>%
  tidyr::pivot_longer(-mirna, names_to = "col", values_to = "value") %>%
  dplyr::mutate(
    layer = names(benefit_layers)[match(col, benefit_layers)],
    signed_value = value,
    side = "Benefit"
  )

diverge_liability <- evidence_source %>%
  dplyr::select(mirna, dplyr::all_of(unname(liability_layers))) %>%
  tidyr::pivot_longer(-mirna, names_to = "col", values_to = "value") %>%
  dplyr::mutate(
    layer = names(liability_layers)[match(col, liability_layers)],
    signed_value = -value,
    side = "Liability"
  )

diverge_long <- dplyr::bind_rows(diverge_benefit, diverge_liability) %>%
  dplyr::mutate(
    mirna = factor(mirna, levels = rev(evidence_source$mirna)),
    layer = factor(layer, levels = c(names(benefit_layers), names(liability_layers)))
  )

p_evidence <- ggplot2::ggplot(
  diverge_long,
  ggplot2::aes(x = signed_value, y = mirna, fill = side)
) +
  ggplot2::geom_col(width = 0.68, position = ggplot2::position_stack(reverse = FALSE)) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.5, color = "grey40") +
  ggplot2::scale_fill_manual(
    values = c("Benefit" = "#1baf7a", "Liability" = "#e34948"),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    labels = function(x) abs(x),
    name = "Sum of normalized components"
  ) +
  ggplot2::labs(
    title = "Targeting evidence and score penalties",
    subtitle = "Unweighted evidence components appear on the right and penalty components on the left",
    y = NULL
  ) +
  pub_theme() +
  ggplot2::theme(legend.position = "top")

save_pub_plot(p_evidence, "fig8", width = 10, height = 6.5)


# ---- Figure 9: candidate profile heatmap + lollipop ------------
# Replaces the radar fingerprints. Same evidence axes as before, minus
# "Integrated priority" (Fig 7 shows it is ~collinear with Pathway
# reversal and adds no information - see Section 12A). Built on the
# seed-family-collapsed table so no two rows can be the same family,
# and labels the evidence tier (A/B/C) from Section 12E when available.
# Deliberate choice: NO figure uses the seed-family-collapsed table.
# Seed-family redundancy is reported separately in Fig 13 instead.
profile_source <- ranked_miRNAs

candidate_cards <- profile_source %>%
  dplyr::slice_head(n = min(CLI$TOP_N_CANDIDATE_PROFILES, nrow(profile_source))) %>%
  dplyr::transmute(
    mirna,
    rank,
    candidate_class,
    evidence_tier = if ("evidence_tier_short" %in% colnames(profile_source)) evidence_tier_short else NA_character_,
    `Pathway reversal`   = program_opposition_score_0_1,
    `miRNA loss`         = mirna_loss_score_0_1,
    `Cancer pathways`    = scale01(n_cancer_pathways_hit),
    `Leading-edge`       = scale01(n_leading_edge_targets),
    `Assay-supported targets` = scale01(n_validated_targets),
    `Dependency targets` = if ("dependency_score_0_1" %in% colnames(profile_source)) {
      dplyr::coalesce(dependency_score_0_1, 0)
    } else NA_real_
  ) %>%
  dplyr::select(
    dplyr::all_of(c("mirna", "rank", "candidate_class", "evidence_tier")),
    dplyr::where(~ !all(is.na(.x)))
  )

save_table(candidate_cards, "summary_cards")

axis_order <- intersect(
  c("Pathway reversal", "Cancer pathways", "Assay-supported targets",
    "Leading-edge", "Dependency targets", "miRNA loss"),
  colnames(candidate_cards)
)

card_long <- candidate_cards %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(axis_order),
    names_to = "axis", values_to = "score"
  ) %>%
  dplyr::mutate(
    axis = factor(axis, levels = axis_order),
    mirna_label_chr = ifelse(
      is.na(evidence_tier),
      paste0(mirna, "  (rank ", rank, ")"),
      paste0(mirna, "  (rank ", rank, ", tier ", evidence_tier, ")")
    ),
    mirna_label = factor(
      mirna_label_chr,
      levels = unique(mirna_label_chr[order(rank)])
    ),
    label_txt = sprintf("%.2f", score)
  )

# ---------------- heatmap version ----------------
card_long_heat <- card_long %>%
  dplyr::mutate(mirna_label = factor(mirna_label, levels = rev(levels(mirna_label))))

p_cards_heatmap <- ggplot2::ggplot(card_long_heat,
    ggplot2::aes(x = axis, y = mirna_label, fill = score)) +
  ggplot2::geom_tile(color = "white", linewidth = 1.1) +
  ggplot2::geom_text(
    ggplot2::aes(label = label_txt, color = score > CLI$PROFILE_HIGH_SCORE_THRESHOLD),
    size = 3, show.legend = FALSE
  ) +
  ggplot2::scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    limits = c(0, 1), name = "Scaled\nscore"
  ) +
  ggplot2::scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::labs(
    title = "Top miRNA candidate profiles",
    subtitle = "Normalized targeting and expression components",
    x = NULL, y = NULL
  ) +
  pub_theme() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 0, face = "bold"),
    axis.text.y = ggplot2::element_text(face = "bold"),
    panel.grid  = ggplot2::element_blank(),
    legend.position = "right"
  )

save_pub_plot(p_cards_heatmap, "fig9_heatmap",
              width = 9.5, height = 5.5)

# ---------------- lollipop version ----------------
p_cards_lollipop <- ggplot2::ggplot(card_long, ggplot2::aes(x = score, y = axis)) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = score, yend = axis),
                        color = "#9EC5E8", linewidth = 1.1) +
  ggplot2::geom_point(color = "#2171B5", size = 2.6) +
  ggplot2::geom_text(ggplot2::aes(label = label_txt),
                     hjust = -0.35, size = 2.7, color = "grey30") +
  ggplot2::facet_wrap(~ mirna_label, ncol = 3) +
  ggplot2::scale_x_continuous(limits = c(0, 1.18), breaks = c(0, 0.5, 1)) +
  ggplot2::labs(
    title = "Top miRNA candidate profiles",
    subtitle = "Dot position shows the normalized value for each component",
    x = "Scaled score", y = NULL
  ) +
  pub_theme() +
  ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

save_pub_plot(p_cards_lollipop, "fig9_lollipop",
              width = 11, height = 6)


# ---- Figure 9B: active-TF targeting of top overall candidates ----
# Publication design:
#   left panel  = miRNA-by-active-TF contribution heatmap
#   right panel = total adjusted regulator score for the same top overall
#                 PROMISE-miR candidates
# The underlying scoring uses target-count-adjusted all-source evidence, while
# color annotation reports the fraction of targeted TFs supported by miRTarBase.
fig9b_required_columns <- c(
  "regulator_targeting_0_1", "regulator_targeting_raw",
  "regulator_targeting_adjusted", "regulator_targeting_mirtarbase_adjusted",
  "n_active_tf_targets", "n_active_tf_targets_mirtarbase",
  "mirtarbase_supported_tf_fraction", "targeted_active_tfs"
)
fig9b_has_columns <- all(fig9b_required_columns %in% colnames(ranked_miRNAs))
fig9b_tf_completed <- exists("tf_influence") && !is.null(tf_influence) && nrow(tf_influence) > 0
fig9b_pairwise_available <- exists("regulator_hit_long") &&
  !is.null(regulator_hit_long) && nrow(regulator_hit_long) > 0

# Fig 9B is DECOUPLED from W_REGULATOR. It is a descriptive annotation
# panel showing which inferred-active TFs the top candidates target, which is
# informative whether or not the regulator AXIS carries weight in the score.
# Coupling it to W_REGULATOR meant that setting that weight to its documented
# default of 0 silently deleted the figure.
if (fig9b_has_columns && fig9b_tf_completed) {

  # Select by the FINAL integrated PROMISE-miR ranking, not by the regulator
  # component itself. The panel therefore explains how much active-TF targeting
  # contributes to the biologically prioritized candidates.
  regulator_fig_df <- ranked_miRNAs %>%
    dplyr::slice_head(n = TOP_N_REGULATOR_MIRNAS) %>%
    dplyr::mutate(
      n_active_tf_targets = tidyr::replace_na(n_active_tf_targets, 0L),
      n_active_tf_targets_mirtarbase = tidyr::replace_na(
        n_active_tf_targets_mirtarbase, 0L
      ),
      regulator_targeting_raw = tidyr::replace_na(regulator_targeting_raw, 0),
      regulator_targeting_adjusted = tidyr::replace_na(
        regulator_targeting_adjusted, 0
      ),
      regulator_targeting_mirtarbase_adjusted = tidyr::replace_na(
        regulator_targeting_mirtarbase_adjusted, 0
      ),
      mirtarbase_supported_tf_fraction = tidyr::replace_na(
        mirtarbase_supported_tf_fraction, 0
      ),
      targeted_active_tfs = dplyr::coalesce(targeted_active_tfs, "None"),
      regulator_plot_score = log1p(regulator_targeting_adjusted),
      mirna_label = paste0(rank, ". ", mirna)
    )

  save_table(
    regulator_fig_df %>%
      dplyr::select(
        rank, mirna, mirna_key, integrated_priority_score,
        regulator_targeting_0_1,
        regulator_targeting_raw,
        regulator_targeting_adjusted,
        regulator_targeting_mirtarbase_adjusted,
        n_active_tf_targets,
        n_active_tf_targets_mirtarbase,
        mirtarbase_supported_tf_fraction,
        targeted_active_tfs
      ),
    "tf_targeting_top"
  )

  has_regulator_signal <- any(
    regulator_fig_df$regulator_targeting_adjusted > 0,
    na.rm = TRUE
  )

  if (has_regulator_signal && fig9b_pairwise_available) {
    fig9_mirna_keys <- regulator_fig_df$mirna_key

    # regulator_hit_long already contains the canonical `mirna` column.
    # Join only rank/label metadata here; joining a second `mirna` column would
    # create mirna.x/mirna.y and later make dplyr::select(mirna) fail.
    pair_plot_df <- regulator_hit_long %>%
      dplyr::filter(mirna_key %in% fig9_mirna_keys) %>%
      dplyr::left_join(
        regulator_fig_df %>%
          dplyr::select(mirna_key, rank, mirna_label),
        by = "mirna_key",
        relationship = "many-to-one"
      ) %>%
      dplyr::mutate(
        mirna = as.character(mirna),
        pair_contribution = regulator_hit_score_adjusted,
        pair_contribution_log1p = log1p(pair_contribution),
        source_class = dplyr::if_else(
          in_mirtarbase,
          "miRTarBase-supported",
          "miRDB-only"
        )
      )

    # Keep the active TFs contributing most strongly across the top overall
    # candidates so the heatmap remains readable.
    fig9_tf_order <- pair_plot_df %>%
      dplyr::group_by(target) %>%
      dplyr::summarise(
        total_pair_contribution = sum(pair_contribution, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::arrange(dplyr::desc(total_pair_contribution), target) %>%
      dplyr::slice_head(n = TOP_N_REGULATOR_TFS) %>%
      dplyr::pull(target)

    heat_df <- pair_plot_df %>%
      dplyr::filter(target %in% fig9_tf_order) %>%
      dplyr::group_by(mirna_key, mirna_label, rank, target) %>%
      dplyr::summarise(
        pair_contribution = sum(pair_contribution, na.rm = TRUE),
        mirtarbase_supported = any(in_mirtarbase),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        pair_contribution_log1p = log1p(pair_contribution)
      ) %>%
      tidyr::complete(
        mirna_label = regulator_fig_df$mirna_label,
        target = fig9_tf_order,
        fill = list(
          pair_contribution = 0,
          pair_contribution_log1p = 0,
          mirtarbase_supported = FALSE
        )
      ) %>%
      dplyr::mutate(
        mirna_label = factor(
          mirna_label,
          levels = rev(regulator_fig_df$mirna_label)
        ),
        target = factor(target, levels = fig9_tf_order)
      )

    required_pair_plot_cols <- c(
      "rank", "mirna", "mirna_key", "target", "pair_contribution",
      "pair_contribution_log1p", "in_mirtarbase", "in_mirdb",
      "support_type", "tf_activity_score", "tf_activity_fdr",
      "n_regulon_up_deg", "regulon_up_fraction"
    )
    missing_pair_plot_cols <- setdiff(required_pair_plot_cols, colnames(pair_plot_df))
    if (length(missing_pair_plot_cols) > 0) {
      stop(
        "Figure 9B pairwise table is missing required columns: ",
        paste(missing_pair_plot_cols, collapse = ", "),
        "\nAvailable columns: ", paste(colnames(pair_plot_df), collapse = ", ")
      )
    }

    save_table(
      pair_plot_df %>%
        dplyr::arrange(rank, dplyr::desc(pair_contribution)) %>%
        dplyr::select(
          rank, mirna, mirna_key, target,
          pair_contribution,
          pair_contribution_log1p,
          in_mirtarbase, in_mirdb, support_type,
          tf_activity_score, tf_activity_fdr,
          n_regulon_up_deg, regulon_up_fraction
        ),
      "tf_targeting_pairs"
    )

    p_regulator_heat <- ggplot2::ggplot(
      heat_df,
      ggplot2::aes(x = target, y = mirna_label, fill = pair_contribution_log1p)
    ) +
      ggplot2::geom_tile(color = "white", linewidth = 0.25) +
      ggplot2::geom_point(
        data = heat_df %>%
          dplyr::filter(mirtarbase_supported, pair_contribution > 0),
        ggplot2::aes(x = target, y = mirna_label),
        inherit.aes = FALSE,
        shape = 21, size = 1.7, stroke = 0.35,
        fill = "white", color = "black"
      ) +
      ggplot2::scale_fill_gradient(
        low = "white", high = "#D85A30",
        name = "Pair contribution\n(log1p adjusted)"
      ) +
      ggplot2::labs(
        x = "Inferred active TF regulator",
        y = NULL,
        subtitle = "White-centered dots mark miRTarBase-supported miRNA-TF interactions"
      ) +
      pub_theme() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        legend.position = "right",
        plot.subtitle = ggplot2::element_text(size = 8.5)
      )

    summary_df <- regulator_fig_df %>%
      dplyr::arrange(rank) %>%
      dplyr::mutate(
        mirna_label = factor(mirna_label, levels = rev(mirna_label))
      )

    p_regulator_summary <- ggplot2::ggplot(
      summary_df,
      ggplot2::aes(
        x = regulator_plot_score,
        y = mirna_label,
        size = pmax(n_active_tf_targets, 1),
        fill = mirtarbase_supported_tf_fraction
      )
    ) +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = 0, xend = regulator_plot_score,
          y = mirna_label, yend = mirna_label
        ),
        color = "grey75", linewidth = 0.4
      ) +
      ggplot2::geom_point(shape = 21, color = "grey25", alpha = 0.95) +
      ggplot2::scale_fill_gradient(
        low = "grey90", high = "#2166AC",
        limits = c(0, 1),
        name = "Fraction of targeted TFs\nwith miRTarBase support"
      ) +
      ggplot2::scale_size_continuous(
        name = "Active TFs targeted",
        range = c(2.5, 8)
      ) +
      ggplot2::labs(
        x = "Total active-TF targeting score\n(log1p, target-count adjusted)",
        y = NULL
      ) +
      pub_theme() +
      ggplot2::theme(
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank(),
        legend.position = "right"
      )

    p_regulator <- p_regulator_heat + p_regulator_summary +
      patchwork::plot_layout(widths = c(1.75, 1)) +
      patchwork::plot_annotation(
        title = "Active transcription-factor targeting by top PROMISE-miR candidates",
        subtitle = paste0(
          if (isTRUE(PROMOTE_ACTIVE_TF_TIER)) {
            paste0("Eligible TFs use the active-TF gene tier (", GENE_TIER_ACTIVE_TF_DRIVER, "). ")
          } else "TF tier promotion is disabled. ",
          "Regulator score weight = ", W_REGULATOR, ". ",
          "Top 15 candidates selected by final integrated rank; TF drivers require VIPER score >= ",
          TF_ACTIVITY_MIN_ABS_SCORE,
          ", >= ", TF_MIN_UP_DEG_OVERLAP,
          " up-DEGs and ",
          if (identical(TF_REGULON_ENRICHMENT_MODE, "fixed_fraction")) {
            paste0(">= ", TF_MIN_UP_REGULON_FRACTION, " ")
          } else {
            paste0("size-matched enrichment FDR <= ", TF_REGULON_ENRICHMENT_FDR, " ")
          },
          " positive-regulon overlap"
        ),
        theme = ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold", size = 13),
          plot.subtitle = ggplot2::element_text(size = 9)
        )
      )

  } else {
    p_regulator <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0, y = 0,
        label = paste0(
          "TF activity completed, but the top 15 integrated candidates had no target overlap\n",
          "with inferred active TF regulators under the current thresholds."
        ),
        size = 4.2, lineheight = 1.2
      ) +
      ggplot2::xlim(-1, 1) +
      ggplot2::ylim(-1, 1) +
      ggplot2::labs(
        title = "Active transcription-factor targeting by top PROMISE-miR candidates",
        subtitle = "Zero-signal diagnostic; no regulator contribution was available for this panel"
      ) +
      ggplot2::theme_void(base_size = 10) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 13),
        plot.subtitle = ggplot2::element_text(size = 10)
      )
  }

  fig9b_file <- save_pub_plot(
    p_regulator,
    "fig9b",
    width = 15,
    height = 8.2
  )
  cat("Figure 9B written to:", fig9b_file, "\n")

} else {
  # Fig 9B is a descriptive annotation panel, and
  # W_REGULATOR = 0 is now the documented default (active-TF evidence is carried
  # by the gene tiers instead), so a hard error here would abort every default
  # run. Skip and log instead.
  missing_reason <- c(
    if (!fig9b_has_columns) "regulator columns missing" else NULL,
    if (!fig9b_tf_completed) "TF activity module did not complete" else NULL
  )
  log_event(paste0("Figure 9B skipped: ", paste(missing_reason, collapse = "; "),
                   ". Active-TF targeting remains available as annotation columns ",
                   "and in the gene tier table."), level = "INFO")
}


# ---- Figure 10: directional reversal Sankey/alluvial ----------
if (!requireNamespace("ggalluvial", quietly = TRUE)) {
  install.packages("ggalluvial")
}

make_reversal_sankey <- function(mir_keys, file_suffix) {
  if (length(mir_keys) == 0) return(invisible(NULL))

  flow_long <- active_target_hits_all %>%
    dplyr::filter(mirna_key %in% mir_keys, leading_edge_hit) %>%
    dplyr::left_join(
      deg %>% dplyr::select(gene_key, gene_log2FC = log2fc),
      by = c("target" = "gene_key")
    ) %>%
    dplyr::mutate(
      miRNA = pretty_mirna(mirna),
      Gene = target,
      Pathway = clean_pathway_label(pathway_name, width = 28)
    ) %>%
    dplyr::filter(!is.na(Pathway), !is.na(Gene))

  if (nrow(flow_long) == 0) return(invisible(NULL))

  top_genes <- flow_long %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(s = sum(hit_score, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(s), Gene) %>%
    dplyr::slice_head(n = CLI$SANKEY_TOP_GENES) %>%
    dplyr::pull(Gene)

  top_pathways <- flow_long %>%
    dplyr::group_by(Pathway) %>%
    dplyr::summarise(s = sum(hit_score, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(s), Pathway) %>%
    dplyr::slice_head(n = CLI$SANKEY_TOP_PATHWAYS) %>%
    dplyr::pull(Pathway)

  flow_long <- flow_long %>%
    dplyr::filter(Gene %in% top_genes, Pathway %in% top_pathways)

  if (nrow(flow_long) == 0) return(invisible(NULL))

  p_sankey <- ggplot2::ggplot(
    flow_long,
    ggplot2::aes(axis1 = miRNA, axis2 = Gene, axis3 = Pathway, y = hit_score)
  ) +
    ggalluvial::geom_alluvium(ggplot2::aes(fill = gene_log2FC), alpha = 0.70) +
    ggalluvial::geom_stratum(width = 0.30, fill = "grey95", color = "grey50") +
    ggalluvial::stat_stratum(
      geom = "text",
      ggplot2::aes(label = ggplot2::after_stat(stratum)),
      size = 2.6
    ) +
    ggplot2::scale_x_discrete(
      limits = c("miRNA", "Target gene", "Resistance pathway"),
      expand = c(0.12, 0.05)
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = paste0("Gene log2FC\n(", GROUP_B, " vs ", GROUP_A, ")")
    ) +
    pub_theme() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(
      title = "Predicted program opposition",
      subtitle = paste0("miRNA -> up-regulated leading-edge targets -> programs enriched in ", GROUP_B),
      x = NULL,
      y = NULL
    )

  save_pub_plot(p_sankey, "fig10_sankey", suffix = file_suffix, width = 11, height = 8)
}

top1_keys <- ranked_miRNAs$mirna_key[seq_len(min(CLI$SANKEY_SINGLE_TOP_N, nrow(ranked_miRNAs)))]
top3_keys <- ranked_miRNAs$mirna_key[seq_len(min(CLI$SANKEY_COMBINED_TOP_N, nrow(ranked_miRNAs)))]
make_reversal_sankey(top1_keys, paste0("top1_", GROUP_B))
make_reversal_sankey(top3_keys, paste0("top3_", GROUP_B))


# ---- Supplementary: miRNA combination module -----------------
build_mirna_combinations <- function(top_n = COMBINATION_TOP_N,
                                     min_independence = COMBINATION_MIN_INDEPENDENCE) {
  cand <- ranked_miRNAs %>%
    dplyr::slice_head(n = min(top_n, nrow(ranked_miRNAs)))

  keys <- cand$mirna_key

  le_sets <- active_target_hits_all %>%
    dplyr::filter(mirna_key %in% keys, leading_edge_hit) %>%
    dplyr::group_by(mirna_key) %>%
    dplyr::summarise(genes = list(unique(target)), .groups = "drop")

  if (nrow(le_sets) < 2) return(invisible(NULL))

  set_map <- stats::setNames(le_sets$genes, le_sets$mirna_key)
  keys <- keys[keys %in% names(set_map)]
  if (length(keys) < 2) return(invisible(NULL))

  score_map <- stats::setNames(cand$program_opposition_score_0_1, cand$mirna_key)
  name_map <- stats::setNames(cand$mirna, cand$mirna_key)
  path_map <- stats::setNames(cand$n_cancer_pathways_hit, cand$mirna_key)

  pairs <- utils::combn(keys, 2, simplify = FALSE)

  # A "cocktail" of two members of the same seed family is not a
  # combination - they act through the same seed and largely the same
  # targets. Drop same-family pairs before scoring combinations.
  if ("family_id" %in% colnames(ranked_miRNAs)) {
    fam_lookup <- stats::setNames(ranked_miRNAs$family_id, ranked_miRNAs$mirna_key)
    pairs <- Filter(function(pr) {
      f1 <- fam_lookup[[pr[1]]]; f2 <- fam_lookup[[pr[2]]]
      is.null(f1) || is.null(f2) || is.na(f1) || is.na(f2) || f1 != f2
    }, pairs)
  }
  if (length(pairs) == 0) {
    message("No miRNA pairs from different seed families among the top candidates; ",
            "combination table skipped.")
    return(invisible(NULL))
  }

  combo <- dplyr::bind_rows(lapply(pairs, function(pr) {
    a <- set_map[[pr[1]]]
    b <- set_map[[pr[2]]]
    if (length(a) == 0 || length(b) == 0) return(NULL)

    j <- length(intersect(a, b)) / length(union(a, b))

    tibble::tibble(
      mirna_1 = name_map[[pr[1]]],
      mirna_2 = name_map[[pr[2]]],
      le_jaccard = j,
      independence = 1 - j,
      union_targets = length(union(a, b)),
      shared_targets = length(intersect(a, b)),
      combined_reversal = score_map[[pr[1]]] + score_map[[pr[2]]],
      combined_pathways = path_map[[pr[1]]] + path_map[[pr[2]]],
      shared_gene_list = collapse_values(intersect(a, b), n = 20)
    )
  })) %>%
    dplyr::filter(independence >= min_independence) %>%
    dplyr::arrange(dplyr::desc(combined_reversal), dplyr::desc(independence), mirna_1, mirna_2)

  if (nrow(combo) == 0) {
    message("No miRNA pairs passed independence >= ", min_independence)
    return(invisible(NULL))
  }

  save_table(combo, "combinations")

  jac_mat <- matrix(0, length(keys), length(keys), dimnames = list(name_map[keys], name_map[keys]))

  for (i in seq_along(keys)) {
    for (j in seq_along(keys)) {
      a <- set_map[[keys[i]]]
      b <- set_map[[keys[j]]]
      if (length(a) > 0 && length(b) > 0) {
        jac_mat[i, j] <- length(intersect(a, b)) / length(union(a, b))
      }
    }
  }

  indep_mat <- 1 - jac_mat
  ord <- stats::hclust(stats::as.dist(jac_mat), method = "complete")$order

  indep_df <- as.data.frame(indep_mat[ord, ord]) %>%
    tibble::rownames_to_column("mir_i") %>%
    tidyr::pivot_longer(-mir_i, names_to = "mir_j", values_to = "independence") %>%
    dplyr::mutate(
      mir_i = factor(mir_i, levels = rownames(indep_mat)[ord]),
      mir_j = factor(mir_j, levels = rownames(indep_mat)[ord])
    )

  p_combo <- ggplot2::ggplot(indep_df, ggplot2::aes(mir_j, mir_i, fill = independence)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25) +
    ggplot2::scale_fill_gradientn(
      colours = c("#08306B", "#2171B5", "#6BAED6", "#F7FBFF"),
      name = "Independence\n(1 - Jaccard\nLE targets)"
    ) +
    pub_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = "Leading-edge target complementarity among miRNA candidates",
      subtitle = "Lighter cells show less overlap among predicted targets",
      x = NULL,
      y = NULL
    )

  save_pub_plot(p_combo, "figs_combination", width = 12, height = 11)

  invisible(combo)
}

mirna_combinations <- build_mirna_combinations(top_n = CLI$COMBINATION_TOP_N, min_independence = CLI$COMBINATION_MIN_INDEPENDENCE)

cat("Figures written to:", file.path(RESULTS_DIR, "6_figures", "4_mirna_ranking"), "\n\n")

