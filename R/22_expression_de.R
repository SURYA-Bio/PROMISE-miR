# =============================================================================
# Part 2 | Inputs, QC and differential expression.
#
# Reads and validates the sample metadata and expression matrix, maps gene
# identifiers, runs sample QC, fits DESeq2 (counts) or limma (normalized data),
# builds the gene signal table and, if requested, the matched miRNA DE.
# =============================================================================

# ---- sample metadata -----------------------------------------------------------
log_event("Reading and validating sample metadata.")

if (!file.exists(COUNT_FILE)) {
  stop("Count/expression file not found:\n", COUNT_FILE)
}

if (!file.exists(METADATA_FILE)) {
  stop("Metadata file not found:\n", METADATA_FILE)
}

metadata <- data.table::fread(METADATA_FILE) %>%
  as.data.frame() %>%
  janitor::clean_names()

SAMPLE_COL_CLEAN <- janitor::make_clean_names(SAMPLE_COL)
GROUP_COL_CLEAN <- janitor::make_clean_names(GROUP_COL)
COVARIATES_CLEAN_REQUESTED <- janitor::make_clean_names(COVARIATES)
BATCH_COL_CLEAN <- janitor::make_clean_names(BATCH_COL)

if (!SAMPLE_COL_CLEAN %in% colnames(metadata)) {
  stop("Metadata must contain sample column: ", SAMPLE_COL)
}

if (!GROUP_COL_CLEAN %in% colnames(metadata)) {
  stop("Metadata must contain group column: ", GROUP_COL)
}

metadata <- metadata %>%
  dplyr::mutate(
    sample_original_metadata_value = as.character(.data[[SAMPLE_COL_CLEAN]]),
    sample = as.character(.data[[SAMPLE_COL_CLEAN]]),
    group = as.character(.data[[GROUP_COL_CLEAN]])
  )

if (
  isTRUE(AUTO_USE_COUNT_MATRIX_COLUMN_NAME) &&
    "count_matrix_column_name" %in% colnames(metadata)
) {
  alt_name_present <- !is.na(metadata$count_matrix_column_name) &
    trimws(as.character(metadata$count_matrix_column_name)) != ""

  metadata$sample[alt_name_present] <- as.character(metadata$count_matrix_column_name[alt_name_present])

  if (any(alt_name_present)) {
    cat("Using count_matrix_column_name for", sum(alt_name_present), "metadata rows.\n")
  }
}

# Samples with include = FALSE/0/no are removed before analysis.
if ("include" %in% colnames(metadata)) {
  metadata <- metadata %>%
    dplyr::filter(
      is.na(include) |
        tolower(as.character(include)) %in% c("true", "t", "1", "yes", "y")
    )
}

if (!all(c(GROUP_A, GROUP_B) %in% metadata$group)) {
  stop(
    "GROUP_A and GROUP_B must both exist in metadata group column.\n",
    "GROUP_A = ", GROUP_A, "\n",
    "GROUP_B = ", GROUP_B, "\n",
    "Available groups: ", paste(unique(metadata$group), collapse = ", ")
  )
}

metadata <- metadata %>%
  dplyr::filter(group %in% c(GROUP_A, GROUP_B)) %>%
  dplyr::mutate(
    group = factor(group, levels = c(GROUP_A, GROUP_B))
  ) %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(.rep_num = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    sample_label = paste0(stringr::str_to_title(as.character(group)), "_Rep", .rep_num)
  ) %>%
  dplyr::select(-.rep_num)

sample_label_map <- stats::setNames(metadata$sample_label, metadata$sample)

candidate_covariates <- COVARIATES_CLEAN_REQUESTED

if (isTRUE(USE_BATCH_IF_AVAILABLE) && BATCH_COL_CLEAN %in% colnames(metadata)) {
  candidate_covariates <- unique(c(candidate_covariates, BATCH_COL_CLEAN))
}

covariate_selection <- select_usable_covariates(
  metadata_df = metadata,
  candidate_covariates = candidate_covariates,
  group_col = "group"
)

COVARIATES_CLEAN <- covariate_selection$usable_covariates

if (nrow(covariate_selection$skipped_covariates) > 0) {
  cat("\nCovariates skipped because they were missing, low-variance, or rank-deficient/confounded:\n")
  print(covariate_selection$skipped_covariates)
  cat("\n")

  save_table(covariate_selection$skipped_covariates, "qc_skipped_covariates")
}

for (cv in COVARIATES_CLEAN) {
  metadata[[cv]] <- factor(metadata[[cv]])
}

save_table(metadata, "metadata_cleaned")

cat("Metadata loaded:\n")
print(metadata)

cat("\nGroup counts:\n")
print(table(metadata$group))

# Key design diagnostic: if cell_line exists, check whether each cell line has
# both GROUP_A and GROUP_B. If not, cell_line may be confounded with group and
# will be skipped by the full-rank design checker above.
if ("cell_line" %in% colnames(metadata)) {
  cat("\ncell_line x group design table:\n")
  cell_line_group_tab <- table(metadata$cell_line, metadata$group)
  print(cell_line_group_tab)
  save_table(as.data.frame.matrix(cell_line_group_tab), "qc_cell_line_design")
}

cat("\n")


# ============================================================
# 6. READ AND CLEAN COUNT MATRIX
log_event("Reading and validating the mRNA expression matrix.")
# ============================================================

expr_raw <- data.table::fread(COUNT_FILE) %>%
  as.data.frame()

if (ncol(expr_raw) < 3) {
  stop("Expression matrix should have one gene column and at least two sample columns.")
}

gene_col <- colnames(expr_raw)[1]

cat("Using gene column:", gene_col, "\n")

sample_names <- metadata$sample

missing_samples <- setdiff(sample_names, colnames(expr_raw))
if (length(missing_samples) > 0) {
  stop(
    "These metadata samples are missing from count_matrix.csv:\n",
    paste(missing_samples, collapse = ", ")
  )
}

gene_id_map <- map_gene_ids_to_symbols(
  gene_ids = expr_raw[[gene_col]],
  gene_id_type = GENE_ID_TYPE,
  organism = ORGANISM,
  map_enabled = MAP_GENE_IDS_TO_SYMBOL,
  drop_unmapped = DROP_UNMAPPED_GENES
)

save_table(gene_id_map, "qc_gene_id_map")

gene_id_mapping_summary <- gene_id_map %>%
  dplyr::count(mapping_status, name = "n_genes") %>%
  dplyr::mutate(fraction = n_genes / sum(n_genes))

save_table(gene_id_mapping_summary, "qc_gene_id_summary")

cat("Gene-ID mapping summary:\n")
print(gene_id_mapping_summary)
cat("\n")

# Map identifiers, check the values and collapse duplicate genes (summed for
# counts, averaged for normalized data); see collapse_expression_matrix().
.n_repeated_ids <- sum(duplicated(as.character(expr_raw[[gene_col]])))
if (.n_repeated_ids > 0) {
  log_event(paste0(.n_repeated_ids, " gene identifier(s) appear more than once in the expression ",
                   "matrix; their rows are ", if (tolower(DATA_TYPE) == "counts") "summed" else "averaged", "."),
            level = "WARNING")
}
expr_collapsed <- collapse_expression_matrix(expr_raw, gene_col, gene_id_map, sample_names, DATA_TYPE)

count_mat <- expr_collapsed %>%
  dplyr::select(gene_key, dplyr::all_of(sample_names)) %>%
  tibble::column_to_rownames("gene_key") %>%
  as.matrix()

count_mat <- count_mat[, metadata$sample, drop = FALSE]

# Remove genes with no usable values after coercion.
count_mat <- count_mat[rowSums(!is.na(count_mat)) >= CLI$MIN_USABLE_SAMPLES_PER_FEATURE, , drop = FALSE]

# For normalized data, replace remaining missing values with row medians so
# limma/PCA/correlation steps can run predictably.
if (tolower(DATA_TYPE) == "normalized" && anyNA(count_mat)) {
  row_medians <- apply(count_mat, 1, median, na.rm = TRUE)
  for (i in seq_len(nrow(count_mat))) {
    miss <- is.na(count_mat[i, ])
    if (any(miss)) count_mat[i, miss] <- row_medians[i]
  }
}

save_table(expr_collapsed, "matrix_cleaned",
           suffix = ifelse(tolower(DATA_TYPE) == "counts",
                           "count_matrix_cleaned_gene_symbol_collapsed.csv",
                           "normalized_expression_matrix_cleaned_gene_symbol_collapsed.csv"))

cat("Cleaned analysis matrix dimensions:\n")
print(dim(count_mat))
cat("Data type:", DATA_TYPE, "\n\n")


# ============================================================
# 7. SAMPLE QC AND DIFFERENTIAL EXPRESSION
log_event("Sample QC and differential-expression analysis started.")
# ============================================================

design_formula <- make_design_formula(COVARIATES_CLEAN, "group")

cat("Design formula:\n")
print(design_formula)
cat("\n")

coldata <- metadata %>%
  dplyr::select(sample, group, dplyr::all_of(COVARIATES_CLEAN)) %>%
  tibble::column_to_rownames("sample") %>%
  as.data.frame()

count_mat <- count_mat[, rownames(coldata), drop = FALSE]

for (cv in COVARIATES_CLEAN) {
  coldata[[cv]] <- droplevels(factor(coldata[[cv]]))
}

coldata$group <- droplevels(factor(coldata$group, levels = c(GROUP_A, GROUP_B)))

DE_METHOD_USED <- NA_character_
shrink_method_used <- NA_character_
dds <- NULL
norm_counts <- NULL

if (tolower(DATA_TYPE) == "counts") {

  DE_METHOD_USED <- "DESeq2"
  shrink_method_used <- "none"

  dds0 <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = coldata,
    design = design_formula
  )

  keep <- rowSums(DESeq2::counts(dds0) >= CLI$MRNA_MIN_COUNT) >= min(table(coldata$group))
  dds0 <- dds0[keep, ]

  cat("Genes kept after low-count filtering:", nrow(dds0), "\n")

  vst_mat_qc <- DESeq2::vst(dds0, blind = TRUE) %>%
    SummarizedExperiment::assay()

  qc_total_signal <- colSums(count_mat[, colnames(count_mat), drop = FALSE], na.rm = TRUE)
  qc_signal_label <- "Total counts"

} else if (tolower(DATA_TYPE) == "normalized") {

  DE_METHOD_USED <- "limma"
  shrink_method_used <- "not_applicable_limma"

  # Remove non-informative genes/probes for normalized-expression analysis.
  keep <- apply(count_mat, 1, function(x) {
    sum(is.finite(x)) >= CLI$MIN_USABLE_SAMPLES_PER_FEATURE && stats::sd(x, na.rm = TRUE) > 0
  })

  count_mat <- count_mat[keep, , drop = FALSE]

  # If the expression values appear to be unlogged intensity values, log2-transform.
  # Typical processed microarray Series Matrix values are already log2-like.
  if (max(count_mat, na.rm = TRUE) > CLI$NORMALIZED_LOG2_TRIGGER) {
    message("DATA_TYPE is normalized but values appear unlogged; applying log2(x + 1).")
    count_mat <- log2(count_mat + 1)
  }

  vst_mat_qc <- count_mat
  qc_total_signal <- colSums(count_mat[, rownames(coldata), drop = FALSE], na.rm = TRUE)
  qc_signal_label <- "Total expression signal"

  cat("Genes/probes kept after normalized-expression filtering:", nrow(count_mat), "\n")

} else {
  stop('DATA_TYPE must be either "counts" or "normalized".')
}

# Library size / expression-signal table
library_size_df <- tibble::tibble(
  sample = colnames(count_mat),
  total_signal = qc_total_signal
) %>%
  dplyr::left_join(metadata, by = "sample")

save_table(library_size_df, "qc_library_sizes")

p_lib <- ggplot2::ggplot(
  library_size_df,
  ggplot2::aes(x = reorder(sample, total_signal), y = total_signal, fill = group)
) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  pub_theme() +
  ggplot2::labs(
    title = ifelse(tolower(DATA_TYPE) == "counts", "Sample library sizes", "Sample total expression signal"),
    x = NULL,
    y = qc_signal_label
  )

ggplot2::ggsave(
  figure_path("fig_qc_library"),
  p_lib,
  width = FIG_WIDTH_WIDE,
  height = FIG_HEIGHT_STANDARD,
  dpi = FIG_DPI
)

# PCA QC
pca_qc <- prcomp(t(vst_mat_qc), center = TRUE, scale. = FALSE)
n_pc <- min(5, ncol(pca_qc$x))
pca_percent <- round(100 * summary(pca_qc)$importance[2, seq_len(n_pc)], 2)

pca_qc_df <- as.data.frame(pca_qc$x[, seq_len(n_pc), drop = FALSE]) %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::left_join(metadata, by = "sample")

centroids <- pca_qc_df %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    centroid_PC1 = mean(PC1, na.rm = TRUE),
    centroid_PC2 = mean(PC2, na.rm = TRUE),
    .groups = "drop"
  )

pca_qc_df <- pca_qc_df %>%
  dplyr::left_join(centroids, by = "group") %>%
  dplyr::mutate(
    distance_to_group_centroid = sqrt((PC1 - centroid_PC1)^2 + (PC2 - centroid_PC2)^2)
  ) %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(
    centroid_distance_z = standardize_centroid_distances(distance_to_group_centroid),
    pca_outlier_flag = abs(centroid_distance_z) > CLI$PCA_OUTLIER_Z
  ) %>%
  dplyr::ungroup()

save_table(pca_qc_df, "qc_pca_scores")

p_pca_qc <- ggplot2::ggplot(
  pca_qc_df,
  ggplot2::aes(x = PC1, y = PC2, color = group, label = sample_label)
) +
  ggplot2::geom_point(size = 3) +
  ggrepel::geom_text_repel(size = 3.9, max.overlaps = 50,
                            seed = stable_seed(CLI$SEED_PLOT_LAYOUT, "QC_PCA")) +
  pub_theme() +
  ggplot2::labs(
    title = paste0("QC PCA on ", ifelse(tolower(DATA_TYPE) == "counts", "VST counts", "normalized expression")),
    subtitle = "Used to detect outlier or mislabeled samples before differential expression",
    x = paste0("PC1: ", pca_percent[1], "%"),
    y = paste0("PC2: ", pca_percent[2], "%")
  )

ggplot2::ggsave(
  figure_path("fig_qc_pca"),
  p_pca_qc,
  width = FIG_WIDTH_WIDE,
  height = FIG_HEIGHT_STANDARD,
  dpi = FIG_DPI
)

# Sample correlation heatmap
sample_cor <- cor(vst_mat_qc, method = "pearson", use = "pairwise.complete.obs")

save_table(sample_cor, "qc_sample_cor")

annotation_col_qc <- metadata %>%
  dplyr::select(sample, group, dplyr::all_of(COVARIATES_CLEAN)) %>%
  tibble::column_to_rownames("sample") %>%
  as.data.frame()

save_pub_heatmap(
  sample_cor,
  key = "fig_qc_cor",
  width = FIG_WIDTH_WIDE,
  height = FIG_WIDTH_WIDE,
  bold_rows = FALSE,
  annotation_col = annotation_col_qc,
  annotation_row = annotation_col_qc,
  labels_col = sample_label_map[colnames(sample_cor)],
  labels_row = sample_label_map[rownames(sample_cor)],
  color = colorRampPalette(c("#4575B4", "#FFFFBF", "#D73027"))(100),
  breaks = seq(CLI$CORRELATION_HEATMAP_MIN, 1.0, length.out = CLI$CORRELATION_HEATMAP_BREAKS),
  main = "Sample-sample correlation heatmap"
)

sample_dist <- dist(t(vst_mat_qc), method = "euclidean")
sample_dist_mat <- as.matrix(sample_dist)

save_table(sample_dist_mat, "qc_sample_dist")

save_pub_heatmap(
  sample_dist_mat,
  key = "fig_qc_dist",
  width = FIG_WIDTH_WIDE,
  height = FIG_WIDTH_WIDE,
  bold_rows = FALSE,
  annotation_col = annotation_col_qc,
  annotation_row = annotation_col_qc,
  labels_col = sample_label_map[colnames(sample_dist_mat)],
  labels_row = sample_label_map[rownames(sample_dist_mat)],
  main = "Sample-sample distance heatmap"
)

# Covariate variance explained on top PCs
covariate_variance_list <- list()
pc_cols <- paste0("PC", seq_len(n_pc))
pc_var <- pca_percent[seq_along(pc_cols)] / 100
covariates_to_test <- c("group", COVARIATES_CLEAN)

for (cv in covariates_to_test) {
  if (!cv %in% colnames(pca_qc_df)) next

  cv_results <- lapply(seq_along(pc_cols), function(i) {
    pc <- pc_cols[i]
    dat <- pca_qc_df %>%
      dplyr::select(dplyr::all_of(c(pc, cv))) %>%
      dplyr::filter(!is.na(.data[[pc]]), !is.na(.data[[cv]]))

    if (length(unique(dat[[cv]])) < 2) {
      r2 <- NA_real_
    } else {
      fit <- lm(as.formula(paste(pc, "~", cv)), data = dat)
      r2 <- summary(fit)$r.squared
    }

    tibble::tibble(
      variable = cv,
      PC = pc,
      PC_variance_fraction = pc_var[i],
      R2_on_PC = r2,
      weighted_R2 = r2 * pc_var[i]
    )
  })

  covariate_variance_list[[cv]] <- dplyr::bind_rows(cv_results)
}

covariate_variance <- dplyr::bind_rows(covariate_variance_list) %>%
  dplyr::group_by(variable) %>%
  dplyr::mutate(
    total_weighted_R2_top_PCs = sum(weighted_R2, na.rm = TRUE),
    low_global_variance_warning = total_weighted_R2_top_PCs < CLI$COVARIATE_LOW_VARIANCE_WARNING
  ) %>%
  dplyr::ungroup()

save_table(covariate_variance, "qc_covariate_variance")

cat("QC completed. Check results/2_expression_signature/qc and results/6_figures/1_qc.\n\n")

# ------------------------------------------------------------
# Differential expression
# ------------------------------------------------------------

if (tolower(DATA_TYPE) == "counts") {

  cat("Running DESeq2...\n")

  dds <- DESeq2::DESeq(dds0)

  png(
    filename = figure_path("fig_qc_dispersion"),
    width = FIG_WIDTH_WIDE,
    height = FIG_HEIGHT_STANDARD,
    units = "in",
    res = FIG_DPI
  )
  # Base graphics, so the ggplot theme does not reach it; par() is the only
  # way to give this panel the same label size and black ink as the rest.
  old_par <- par(no.readonly = TRUE)
  par(cex.axis = 1.25, cex.lab = 1.35, cex.main = 1.35, font.lab = 2,
      col.axis = "black", col.lab = "black", col.main = "black")
  DESeq2::plotDispEsts(dds, main = "DESeq2 dispersion estimates")
  par(old_par)
  dev.off()

  res <- DESeq2::results(
    dds,
    contrast = c("group", GROUP_B, GROUP_A),
    alpha = FDR_CUTOFF,
    cooksCutoff = TRUE
  )

  coef_name <- get_group_coef_name(
    dds = dds,
    group_col = "group",
    group_B = GROUP_B,
    group_A = GROUP_A
  )

  cat("Coefficient selected for shrinkage:\n")
  print(coef_name)

  res_shrunk <- NULL

  if (!is.na(coef_name)) {
    res_shrunk <- tryCatch({
      DESeq2::lfcShrink(
        dds,
        coef = coef_name,
        type = "apeglm"
      )
    }, error = function(e) {
      message("apeglm shrinkage failed. Falling back to unshrunken DESeq2 log2FC.")
      message(e$message)
      NULL
    })
  }

  if (!is.null(res_shrunk)) {
    shrink_method_used <- "apeglm"
    shrunk_lfc_tbl <- as.data.frame(res_shrunk) %>%
      tibble::rownames_to_column("gene_key") %>%
      tibble::as_tibble() %>%
      dplyr::select(gene_key, shrunk_log2FC = log2FoldChange, shrunk_lfcSE = lfcSE)
  } else {
    shrink_method_used <- "none_unshrunken_used"
    shrunk_lfc_tbl <- as.data.frame(res) %>%
      tibble::rownames_to_column("gene_key") %>%
      tibble::as_tibble() %>%
      dplyr::select(gene_key, shrunk_log2FC = log2FoldChange, shrunk_lfcSE = lfcSE)
  }

  norm_counts <- DESeq2::counts(dds, normalized = TRUE)

  deg <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene_key") %>%
    tibble::as_tibble() %>%
    dplyr::rename(
      raw_log2FC = log2FoldChange,
      raw_lfcSE = lfcSE,
      stat_value = stat
    ) %>%
    dplyr::left_join(shrunk_lfc_tbl, by = "gene_key") %>%
    dplyr::mutate(
      gene_symbol = gene_key,
      mean_normalized_count = rowMeans(norm_counts[gene_key, , drop = FALSE], na.rm = TRUE),
      pvalue_for_rank = ifelse(is.na(pvalue), 1, pvalue),
      neglog10p_capped = safe_neglog10(pvalue_for_rank, cap = RANK_SCORE_CAP),
      rank_score_uncapped = shrunk_log2FC * neglog10p_capped,
      rank_score = cap_signed(rank_score_uncapped, cap = RANK_SCORE_CAP),
      direction = dplyr::case_when(
        padj <= FDR_CUTOFF & shrunk_log2FC >= LOG2FC_CUTOFF ~ paste0("up_in_", GROUP_B),
        padj <= FDR_CUTOFF & shrunk_log2FC <= -LOG2FC_CUTOFF ~ paste0("down_in_", GROUP_B),
        TRUE ~ "not_significant"
      ),
      up_in_group_B = direction == paste0("up_in_", GROUP_B),
      down_in_group_B = direction == paste0("down_in_", GROUP_B),
      signal_strength = abs(rank_score),
      shrink_method = shrink_method_used,
      de_method = DE_METHOD_USED
    ) %>%
    dplyr::arrange(padj, gene_key)

  save_object(dds, "dds_rds")

  vst_mat_for_pathway <- DESeq2::vst(dds, blind = FALSE) %>%
    SummarizedExperiment::assay()

} else if (tolower(DATA_TYPE) == "normalized") {

  cat("Running limma on normalized expression...\n")

  design_mat <- model.matrix(design_formula, data = coldata)

  group_coef <- grep(paste0("^group", make.names(GROUP_B), "$|^group", GROUP_B, "$"), colnames(design_mat), value = TRUE)

  if (length(group_coef) == 0) {
    group_coef <- grep("^group", colnames(design_mat), value = TRUE)
  }

  if (length(group_coef) != 1) {
    stop(
      "Could not uniquely identify the group coefficient in limma design. Available coefficients: ",
      paste(colnames(design_mat), collapse = ", ")
    )
  }

  fit <- limma::lmFit(count_mat, design_mat)
  fit <- limma::eBayes(fit)

  limma_tbl <- limma::topTable(
    fit,
    coef = group_coef,
    number = Inf,
    sort.by = "P"
  ) %>%
    tibble::rownames_to_column("gene_key") %>%
    tibble::as_tibble()

  deg <- limma_tbl %>%
    dplyr::transmute(
      gene_key = gene_key,
      gene_symbol = gene_key,
      baseMean = AveExpr,
      raw_log2FC = logFC,
      raw_lfcSE = NA_real_,
      stat_value = t,
      pvalue = P.Value,
      padj = adj.P.Val,
      shrunk_log2FC = logFC,
      shrunk_lfcSE = NA_real_,
      mean_normalized_count = AveExpr,
      pvalue_for_rank = ifelse(is.na(P.Value), 1, P.Value),
      neglog10p_capped = safe_neglog10(pvalue_for_rank, cap = RANK_SCORE_CAP),
      rank_score_uncapped = shrunk_log2FC * neglog10p_capped,
      rank_score = cap_signed(rank_score_uncapped, cap = RANK_SCORE_CAP),
      direction = dplyr::case_when(
        padj <= FDR_CUTOFF & shrunk_log2FC >= LOG2FC_CUTOFF ~ paste0("up_in_", GROUP_B),
        padj <= FDR_CUTOFF & shrunk_log2FC <= -LOG2FC_CUTOFF ~ paste0("down_in_", GROUP_B),
        TRUE ~ "not_significant"
      ),
      up_in_group_B = direction == paste0("up_in_", GROUP_B),
      down_in_group_B = direction == paste0("down_in_", GROUP_B),
      signal_strength = abs(rank_score),
      shrink_method = shrink_method_used,
      de_method = DE_METHOD_USED
    ) %>%
    dplyr::arrange(padj, gene_key)

  norm_counts <- count_mat
  vst_mat_for_pathway <- count_mat

  save_object(fit, "limma_rds")
}

save_table(deg, "deg_table")

lfc_sign_qc <- deg %>%
  dplyr::mutate(
    raw_sign = sign(raw_log2FC),
    shrunk_sign = sign(shrunk_log2FC),
    sign_concordant = raw_sign == shrunk_sign | raw_sign == 0 | shrunk_sign == 0
  )

lfc_sign_summary <- tibble::tibble(
  n_genes = nrow(lfc_sign_qc),
  n_sign_concordant = sum(lfc_sign_qc$sign_concordant, na.rm = TRUE),
  sign_concordance_fraction = mean(lfc_sign_qc$sign_concordant, na.rm = TRUE),
  n_sign_discordant = sum(!lfc_sign_qc$sign_concordant, na.rm = TRUE)
)

save_table(lfc_sign_summary, "qc_lfc_sign_summary")
save_table(lfc_sign_qc %>% dplyr::filter(!sign_concordant), "qc_lfc_sign_discordant")

cat("Differential expression completed using:", DE_METHOD_USED, "\n")
cat("Shrink method used:", shrink_method_used, "\n")
cat("Direction counts:\n")
print(table(deg$direction))
cat("\n")

# ============================================================
# 9. GENE SIGNAL TABLE
# ============================================================

gene_signal <- deg %>%
  dplyr::mutate(
    up_signal_raw = pmax(rank_score, 0),
    down_signal_raw = pmax(-rank_score, 0),
    up_signal_0_1 = scale01(up_signal_raw),
    down_signal_0_1 = scale01(down_signal_raw),
    abs_signal_0_1 = scale01(abs(rank_score))
  )

save_table(gene_signal, "gene_signal")


# ============================================================
# 10. OPTIONAL miRNA DIFFERENTIAL EXPRESSION
# ============================================================

run_mirna_de <- function(
    mirna_count_file,
    mirna_metadata_file,
    group_a = GROUP_A,
    group_b = GROUP_B,
    group_col = GROUP_COL,
    sample_col = SAMPLE_COL,
    data_type = DATA_TYPE,
    covariates_requested = COVARIATES_CLEAN
) {

  if (!isTRUE(RUN_MIRNA_DE)) {
    message("RUN_MIRNA_DE is FALSE. Skipping miRNA differential expression.")
    return(NULL)
  }

  if (!file.exists(mirna_count_file) || !file.exists(mirna_metadata_file)) {
    message(
      "No matched miRNA files found - continuing without the expression axis.\n",
      "Looked for:\n  ", mirna_count_file, "\n  ", mirna_metadata_file, "\n",
      "That is fine: the ranking runs on program opposition alone. If you DO have\n",
      "matched miRNA sequencing, put both files in the project folder and rerun."
    )
    return(NULL)
  }

  cat("\nRunning miRNA differential expression...\n")

  mirna_meta <- data.table::fread(mirna_metadata_file) %>%
    as.data.frame() %>%
    janitor::clean_names()

  sample_col_clean <- janitor::make_clean_names(sample_col)
  group_col_clean <- janitor::make_clean_names(group_col)

  if (!sample_col_clean %in% colnames(mirna_meta)) {
    stop("miRNA metadata must contain sample column: ", sample_col)
  }

  if (!group_col_clean %in% colnames(mirna_meta)) {
    stop("miRNA metadata must contain group column: ", group_col)
  }

  mirna_meta <- mirna_meta %>%
    dplyr::mutate(
      sample = as.character(.data[[sample_col_clean]]),
      group = as.character(.data[[group_col_clean]])
    ) %>%
    dplyr::filter(group %in% c(group_a, group_b)) %>%
    dplyr::mutate(group = factor(group, levels = c(group_a, group_b)))

  if (!all(c(group_a, group_b) %in% mirna_meta$group)) {
    stop(
      "miRNA metadata must contain both groups.\n",
      "Available groups: ", paste(unique(mirna_meta$group), collapse = ", ")
    )
  }

  mirna_covariate_selection <- select_usable_covariates(
    metadata_df = mirna_meta,
    candidate_covariates = covariates_requested,
    group_col = "group"
  )

  mirna_covariates <- mirna_covariate_selection$usable_covariates

  for (cv in mirna_covariates) {
    mirna_meta[[cv]] <- factor(mirna_meta[[cv]])
  }

  mirna_raw <- data.table::fread(mirna_count_file) %>%
    as.data.frame()

  if (ncol(mirna_raw) < 3) {
    stop("miRNA count matrix should have one miRNA column and at least two sample columns.")
  }

  mirna_col <- colnames(mirna_raw)[1]
  mirna_samples <- mirna_meta$sample

  missing_mirna_samples <- setdiff(mirna_samples, colnames(mirna_raw))
  if (length(missing_mirna_samples) > 0) {
    stop(
      "These miRNA metadata samples are missing from mirna_count_matrix.csv:\n",
      paste(missing_mirna_samples, collapse = ", ")
    )
  }

  mirna_clean <- mirna_raw %>%
    dplyr::mutate(mirna = clean_mirna_id(.data[[mirna_col]])) %>%
    dplyr::filter(!is.na(mirna), mirna != "", mirna != "NA") %>%
    dplyr::select(mirna, dplyr::all_of(mirna_samples)) %>%
    check_expression_values(mirna_samples, data_type, label = "miRNA matrix")

  if (tolower(data_type) == "counts") {
    mirna_collapsed <- mirna_clean %>%
      dplyr::group_by(mirna) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(mirna_samples), ~ sum(.x, na.rm = TRUE)),
        .groups = "drop"
      ) %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(mirna_samples), ~ as.integer(round(.x))))
  } else {
    mirna_collapsed <- mirna_clean %>%
      dplyr::group_by(mirna) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(mirna_samples), ~ mean(.x, na.rm = TRUE)),
        .groups = "drop"
      )
  }

  mirna_mat <- mirna_collapsed %>%
    tibble::column_to_rownames("mirna") %>%
    as.matrix()

  mirna_mat <- mirna_mat[, mirna_meta$sample, drop = FALSE]
  mirna_mat <- mirna_mat[rowSums(!is.na(mirna_mat)) >= CLI$MIN_USABLE_SAMPLES_PER_FEATURE, , drop = FALSE]

  mirna_design_formula <- make_design_formula(mirna_covariates, "group")

  if (tolower(data_type) == "counts") {

    mirna_dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = round(mirna_mat),
      colData = mirna_meta %>% tibble::column_to_rownames("sample"),
      design = mirna_design_formula
    )

    # Sparse features are unstable at this sample size. By default a miRNA must
    # reach the configured read threshold in the smaller group-size count of
    # samples; both the read and sample requirements are recorded parameters.
    mirna_min_samples <- if (is.na(MIRNA_MIN_SAMPLES_OVERRIDE)) {
      min(table(mirna_meta$group))
    } else {
      MIRNA_MIN_SAMPLES_OVERRIDE
    }
    mirna_dds <- mirna_dds[
      rowSums(DESeq2::counts(mirna_dds) >= MIRNA_MIN_COUNT) >= mirna_min_samples,
    ]

    if (nrow(mirna_dds) < CLI$MIRNA_MIN_FEATURES_FOR_DE) {
      warning("Too few miRNAs passed filtering. Skipping miRNA DE.")
      return(NULL)
    }

    mirna_dds <- DESeq2::DESeq(mirna_dds)

    mirna_res <- DESeq2::results(
      mirna_dds,
      contrast = c("group", group_b, group_a),
      alpha = FDR_CUTOFF
    )

    mirna_deg <- as.data.frame(mirna_res) %>%
      tibble::rownames_to_column("mirna") %>%
      dplyr::rename(
        log2FC = log2FoldChange,
        pvalue = pvalue,
        padj = padj
      )

    mirna_norm <- DESeq2::counts(mirna_dds, normalized = TRUE)

  } else {

    mirna_design <- stats::model.matrix(mirna_design_formula, data = mirna_meta)
    mirna_fit <- limma::lmFit(mirna_mat, mirna_design)
    mirna_fit <- limma::eBayes(mirna_fit)

    coef_name <- grep(paste0("group", group_b), colnames(mirna_design), value = TRUE)

    if (length(coef_name) != 1) {
      stop("Could not identify miRNA limma coefficient for group comparison.")
    }

    mirna_deg <- limma::topTable(
      mirna_fit,
      coef = coef_name,
      number = Inf,
      sort.by = "P"
    ) %>%
      tibble::rownames_to_column("mirna") %>%
      dplyr::rename(
        log2FC = logFC,
        pvalue = P.Value,
        padj = adj.P.Val
      )

    mirna_norm <- mirna_mat
  }

  mirna_deg <- mirna_deg %>%
    dplyr::mutate(
      pvalue_for_rank = dplyr::if_else(is.na(pvalue) | pvalue <= 0, 1e-300, pvalue),
      rank_score = log2FC * pmin(-log10(pvalue_for_rank), RANK_SCORE_CAP),
      direction = dplyr::case_when(
        padj <= FDR_CUTOFF & log2FC >= LOG2FC_CUTOFF ~ paste0("up_in_", group_b),
        padj <= FDR_CUTOFF & log2FC <= -LOG2FC_CUTOFF ~ paste0("down_in_", group_b),
        TRUE ~ "not_significant"
      )
    ) %>%
    dplyr::arrange(padj, dplyr::desc(abs(log2FC)), mirna)

  save_table(mirna_deg, "mirna_de", A = group_a, B = group_b)

  # Compact biologically useful table: DE miRNA direction plus mean expression by group.
  mirna_norm_df <- as.data.frame(mirna_norm) %>%
    tibble::rownames_to_column("mirna") %>%
    tidyr::pivot_longer(-mirna, names_to = "sample", values_to = "normalized_expression") %>%
    dplyr::left_join(mirna_meta %>% dplyr::select(sample, group), by = "sample") %>%
    dplyr::group_by(mirna, group) %>%
    dplyr::summarise(mean_normalized_expression = mean(normalized_expression, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = group, values_from = mean_normalized_expression, names_prefix = "mean_")

  mirna_candidate_context <- mirna_deg %>%
    dplyr::left_join(mirna_norm_df, by = "mirna") %>%
    dplyr::arrange(padj, dplyr::desc(abs(log2FC)), mirna)

  save_table(mirna_candidate_context, "mirna_context", A = group_a, B = group_b)

  cat("miRNA DE completed.\n")
  cat("miRNAs tested:", nrow(mirna_deg), "\n")
  cat("Significant miRNAs at FDR <=", FDR_CUTOFF, "and |log2FC| >=", LOG2FC_CUTOFF, ": ",
      sum(mirna_deg$direction != "not_significant", na.rm = TRUE), "\n\n", sep = "")

  invisible(list(
    deg = mirna_deg,
    candidate_context = mirna_candidate_context,
    metadata = mirna_meta,
    design_formula = mirna_design_formula
  ))
}

mirna_result <- run_mirna_de(
  mirna_count_file = MIRNA_COUNT_FILE,
  mirna_metadata_file = MIRNA_METADATA_FILE
)

