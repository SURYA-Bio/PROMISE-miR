# =============================================================================
# Part 2 | Gene-set universe, GSEA, redundancy collapse and leading edges.
#
# GSEA runs on the complete H, KEGG_LEGACY, Reactome (optional) and C6
# collections, each separately so FDR is computed within its own collection
# (C6's many correlated signatures would otherwise inflate the null for H and
# KEGG). The cancer-relevance label is applied after the test: it selects what
# is displayed and scored, never what is tested.
# =============================================================================
log_event("Full-universe pathway database construction started.")

cat("Building full-universe pathway database (", gene_set_universe_label(), ")...\n", sep = "")


# ---- full gene-set database (no cancer pre-filter) -----------------------------

msig_raw <- msigdbr::msigdbr(species = ORGANISM)
msigdb_release <- if ("db_version" %in% names(msig_raw)) {
  paste(sort(unique(msig_raw$db_version)), collapse = ", ")
} else {
  "unreported"
}
log_event(paste("MSigDB release:", msigdb_release))

collection_col <- dplyr::case_when(
  "gs_collection" %in% names(msig_raw) ~ "gs_collection",
  "gs_cat"        %in% names(msig_raw) ~ "gs_cat",
  TRUE ~ NA_character_
)
subcollection_col <- dplyr::case_when(
  "gs_subcollection" %in% names(msig_raw) ~ "gs_subcollection",
  "gs_subcat"        %in% names(msig_raw) ~ "gs_subcat",
  TRUE ~ NA_character_
)

if (is.na(collection_col))    stop("Could not find MSigDB collection column in msigdbr output.")
if (is.na(subcollection_col)) { msig_raw$gs_subcollection_tmp <- NA_character_; subcollection_col <- "gs_subcollection_tmp" }

pathway_db_all <- msig_raw %>%
  dplyr::transmute(
    pathway_name   = as.character(gs_name),
    gene_symbol    = as.character(gene_symbol),
    gene_key       = clean_gene_symbol(gene_symbol),
    collection     = as.character(.data[[collection_col]]),
    subcollection  = as.character(.data[[subcollection_col]])
  ) %>%
  dplyr::mutate(
    pathway_name_upper  = toupper(pathway_name),
    subcollection_upper = toupper(dplyr::coalesce(subcollection, ""))
  ) %>%
  dplyr::filter(!is.na(pathway_name), !is.na(gene_key), gene_key != "") %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

# ---- per-collection subsets (each tested separately) ----------------------------

# H: all 50 Hallmark gene sets — no pre-selection.
pathway_db_H <- pathway_db_all %>%
  dplyr::filter(collection == "H")

# KEGG_LEGACY: full canonical set, MEDICUS excluded (overly granular names).
pathway_db_KEGG <- pathway_db_all %>%
  dplyr::filter(
    collection == "C2",
    (
      subcollection_upper %in% c("CP:KEGG_LEGACY", "KEGG_LEGACY") |
        (subcollection_upper %in% c("CP:KEGG", "KEGG") &
           stringr::str_detect(pathway_name_upper, "^KEGG_")) |
        stringr::str_detect(pathway_name_upper, "^KEGG_")
    ),
    !stringr::str_detect(subcollection_upper, "MEDICUS"),
    !stringr::str_detect(pathway_name_upper, "MEDICUS")
  )

# C6: all oncogenic perturbation signatures.
pathway_db_C6 <- pathway_db_all %>%
  dplyr::filter(collection == "C6")

# REACTOME ships with msigdbr, no separate download needed.
pathway_db_REACTOME <- pathway_db_all %>%
  dplyr::filter(
    collection == "C2",
    (
      subcollection_upper %in% c("CP:REACTOME", "REACTOME") |
        stringr::str_detect(pathway_name_upper, "^REACTOME_")
    )
  )


# ---- restrict to measured genes and the size limits ----------------------------

expressed_gene_universe <- gene_signal %>%
  dplyr::filter(!is.na(rank_score)) %>%
  dplyr::pull(gene_key) %>%
  unique()

filter_expressed <- function(db) {
  db %>%
    dplyr::filter(gene_key %in% expressed_gene_universe) %>%
    dplyr::group_by(pathway_name) %>%
    dplyr::filter(
      dplyr::n_distinct(gene_key) >= MIN_GS_SIZE,
      dplyr::n_distinct(gene_key) <= MAX_GS_SIZE
    ) %>%
    dplyr::ungroup()
}

pathway_db_H_expressed        <- filter_expressed(pathway_db_H)
pathway_db_KEGG_expressed     <- filter_expressed(pathway_db_KEGG)
pathway_db_C6_expressed       <- filter_expressed(pathway_db_C6)
pathway_db_REACTOME_expressed <- if (isTRUE(INCLUDE_REACTOME_COLLECTION)) {
  filter_expressed(pathway_db_REACTOME)
} else {
  pathway_db_H_expressed[0, ]
}
if (!isTRUE(INCLUDE_C6_COLLECTION)) {
  pathway_db_C6_expressed <- pathway_db_C6_expressed[0, ]
}

# The ranking (Part 3) rebuilds its membership table from the same msigdbr
# data. Keep only the four columns it reads so it need not call msigdbr again,
# and free the full table (several hundred MB) now.
.msigdb_membership <- msig_raw[, c("gs_name", "gene_symbol", collection_col, subcollection_col)]
rm(msig_raw, pathway_db_all, pathway_db_H, pathway_db_KEGG, pathway_db_C6, pathway_db_REACTOME)
invisible(gc(verbose = FALSE))

# Combined full universe (used for ssGSEA, LOO, and downstream joins).
pathway_db_expressed <- dplyr::bind_rows(
  pathway_db_H_expressed,
  pathway_db_KEGG_expressed,
  pathway_db_REACTOME_expressed,
  pathway_db_C6_expressed
) %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

if (dplyr::n_distinct(pathway_db_expressed$pathway_name) == 0) {
  stop(
    "Full-universe pathway database has 0 usable pathways after expression/size filtering.\n",
    "Try lowering MIN_GS_SIZE or checking that gene symbols match between count matrix and MSigDB."
  )
}

# Catalog of every gene set tested.
universe_catalog <- pathway_db_expressed %>%
  dplyr::group_by(pathway_name, collection, subcollection) %>%
  dplyr::summarise(n_expressed_genes = dplyr::n_distinct(gene_key), .groups = "drop") %>%
  label_cancer_relevance() %>%
  dplyr::arrange(collection, subcollection, pathway_name)

save_table(universe_catalog, "pathway_universe")

cat("Full-universe pathway database summary (all collections, no cancer pre-filter):\n")
print(universe_catalog %>%
        dplyr::count(collection, is_cancer_relevant, name = "n_pathways") %>%
        dplyr::arrange(collection, is_cancer_relevant))
cat("\n")
cat("Total unique gene sets tested:", dplyr::n_distinct(pathway_db_expressed$pathway_name), "\n")
cat("  H (Hallmark):    ", dplyr::n_distinct(pathway_db_H_expressed$pathway_name), "sets\n")
cat("  KEGG_LEGACY:     ", dplyr::n_distinct(pathway_db_KEGG_expressed$pathway_name), "sets\n")
cat("  REACTOME:        ", dplyr::n_distinct(pathway_db_REACTOME_expressed$pathway_name), "sets\n")

# ---- diagnostic: largest cancer-relevant sets that survive MAX_GS_SIZE ----------
# Broad umbrella sets are hit by nearly every miRNA and drive score saturation,
# so the largest survivors are printed for review.
.largest_cancer_sets <- pathway_db_expressed %>%
  dplyr::count(pathway_name, collection, name = "n_expressed_genes") %>%
  label_cancer_relevance() %>%
  dplyr::filter(is_cancer_relevant) %>%
  dplyr::arrange(dplyr::desc(n_expressed_genes), pathway_name, collection) %>%
  dplyr::slice_head(n = TOP_N_LARGEST_GENESETS) %>%
  dplyr::select(pathway_name, collection, n_expressed_genes, cancer_relevance_reason)

cat("\n  Largest cancer-relevant gene sets after size filtering",
    "(MAX_GS_SIZE =", MAX_GS_SIZE, "):\n")
print(as.data.frame(.largest_cancer_sets))
cat("\n")
cat("  C6 oncogenic:    ", dplyr::n_distinct(pathway_db_C6_expressed$pathway_name), "sets\n\n")


# ---- GSEA (fgseaMultilevel), one run per collection ------------------------------
log_event("Collection-specific GSEA started.")

collection_priority <- function(collection) {
  dplyr::case_when(
    as.character(collection) == "H" ~ 1L,
    as.character(collection) == "C2" ~ 2L,
    as.character(collection) == "C6" ~ 3L,
    TRUE ~ 9L
  )
}

build_rank_table_for_gsea <- function(gene_tbl, metric = "wald_stat") {
  if (metric == "wald_stat" && "stat_value" %in% colnames(gene_tbl)) {
    out <- gene_tbl %>%
      dplyr::filter(!is.na(stat_value), !is.na(gene_key), gene_key != "", is.finite(stat_value)) %>%
      dplyr::group_by(gene_key) %>%
      dplyr::summarise(rank_value = mean(stat_value, na.rm = TRUE), .groups = "drop") %>%
      dplyr::mutate(rank_metric = "wald_stat")

    if (nrow(out) >= CLI$GSEA_MIN_RANKED_GENES &&
        length(unique(out$rank_value)) > CLI$GSEA_MIN_UNIQUE_RANK_VALUES) return(out)

    warning("Wald/t statistic rank had too few usable values; falling back to lfc_neglog10p rank_score.")
  }

  gene_tbl %>%
    dplyr::filter(!is.na(rank_score), !is.na(gene_key), gene_key != "", is.finite(rank_score)) %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(rank_value = mean(rank_score, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(rank_metric = "lfc_neglog10p")
}

rank_tbl <- build_rank_table_for_gsea(gene_signal, metric = GSEA_PRIMARY_RANK_METRIC)
rank_metric_used_primary <- unique(rank_tbl$rank_metric)[1]

rank_vector <- rank_tbl$rank_value
names(rank_vector) <- rank_tbl$gene_key
rank_vector <- sort(rank_vector, decreasing = TRUE)
rank_vector <- rank_vector[!duplicated(names(rank_vector))]
rank_vector <- rank_vector[is.finite(rank_vector)]

# Helper: build a named pathway list from a per-collection db subset.
make_pathways_list <- function(db_expressed, rank_vec) {
  db_expressed %>%
    dplyr::filter(gene_key %in% names(rank_vec)) %>%
    dplyr::group_by(pathway_name) %>%
    dplyr::summarise(genes = list(unique(gene_key)), .groups = "drop") %>%
    dplyr::filter(
      lengths(genes) >= MIN_GS_SIZE,
      lengths(genes) <= MAX_GS_SIZE
    ) %>%
    { stats::setNames(.$genes, .$pathway_name) }
}

pathways_list_H        <- make_pathways_list(pathway_db_H_expressed,        rank_vector)
pathways_list_KEGG     <- make_pathways_list(pathway_db_KEGG_expressed,     rank_vector)
pathways_list_C6       <- make_pathways_list(pathway_db_C6_expressed,       rank_vector)
pathways_list_REACTOME <- make_pathways_list(pathway_db_REACTOME_expressed, rank_vector)

# Keep the primary testing families available during sample-removal analyses.
pathways_by_collection <- list(
  H = pathways_list_H, KEGG = pathways_list_KEGG,
  REACTOME = pathways_list_REACTOME, C6 = pathways_list_C6
)

# Combined membership for analyses that do not use collection-specific FDR.
pathways_list <- c(pathways_list_H, pathways_list_KEGG,
                   pathways_list_REACTOME, pathways_list_C6)
pathways_list <- pathways_list[!duplicated(names(pathways_list))]

cat("Running per-collection fgseaMultilevel (primary metric:", rank_metric_used_primary, ")...\n")
cat("  H       :", length(pathways_list_H),        "gene sets\n")
cat("  KEGG    :", length(pathways_list_KEGG),     "gene sets\n")
cat("  REACTOME:", length(pathways_list_REACTOME), "gene sets\n")
cat("  C6      :", length(pathways_list_C6),       "gene sets\n\n")

# Run each collection independently so FDR is per-collection.
run_collection_fgsea <- function(pl, rank_vec, collection_label, rank_label) {
  set.seed(stable_seed(CLI$SEED_GSEA, paste(collection_label, rank_label, sep = "::")))
  if (length(pl) == 0) {
    message("No gene sets passed size filters for collection: ", collection_label)
    return(tibble::tibble())
  }
  res <- tryCatch(
    fgsea::fgseaMultilevel(
      pathways   = pl,
      stats      = rank_vec,
      minSize    = MIN_GS_SIZE,
      maxSize    = MAX_GS_SIZE,
      eps        = 0,
      BPPARAM    = if (isTRUE(CLI$USE_PARALLEL)) NULL else BiocParallel::SerialParam(),
      nPermSimple = N_PERM_SIMPLE
    ),
    error = function(e) {
      message("fgsea failed for collection ", collection_label, ": ", e$message)
      NULL
    }
  )
  if (is.null(res) || nrow(res) == 0) return(tibble::tibble())
  as.data.frame(res) %>%
    tibble::as_tibble() %>%
    dplyr::rename(pathway_name = pathway) %>%
    dplyr::mutate(
      fgsea_collection   = collection_label,
      rank_metric_used   = rank_label
    )
}

gsea_H        <- run_collection_fgsea(pathways_list_H,        rank_vector, "H",        rank_metric_used_primary)
gsea_KEGG     <- run_collection_fgsea(pathways_list_KEGG,     rank_vector, "KEGG",     rank_metric_used_primary)
gsea_C6       <- run_collection_fgsea(pathways_list_C6,       rank_vector, "C6",       rank_metric_used_primary)
gsea_REACTOME <- run_collection_fgsea(pathways_list_REACTOME, rank_vector, "REACTOME", rank_metric_used_primary)

# Merge all collections, join metadata, label cancer relevance.
gsea_df <- dplyr::bind_rows(gsea_H, gsea_KEGG, gsea_REACTOME, gsea_C6) %>%
  dplyr::left_join(
    pathway_db_expressed %>%
      dplyr::distinct(pathway_name, collection, subcollection),
    by = "pathway_name"
  ) %>%
  label_cancer_relevance() %>%
  dplyr::mutate(
    direction = nes_direction(NES, none = "neutral"),
    strict_significant      = padj <= GSEA_STRICT_FDR,
    exploratory_significant = padj <= GSEA_FDR_CUTOFF,
    pathway_strength_raw    = abs(NES) * pmin(-log10(padj + 1e-300), PATHWAY_STRENGTH_NEGLOG10_CAP),
    activation_strength_raw   = ifelse(NES > 0, NES * pmin(-log10(padj + 1e-300), PATHWAY_STRENGTH_NEGLOG10_CAP), 0),
    suppression_strength_raw  = ifelse(NES < 0, abs(NES) * pmin(-log10(padj + 1e-300), PATHWAY_STRENGTH_NEGLOG10_CAP), 0),
    pathway_strength_0_1      = scale01(pathway_strength_raw),
    # ~24 categories in this panel, so one line each: see clean_pathway_label()
    manuscript_pathway_label  = clean_pathway_label(pathway_name, width = 56, mode = "truncate"),
    manuscript_neglog10_FDR   = pmin(-log10(padj + 1e-300), DISPLAY_NEGLOG10_CAP),
    leading_edge_genes        = vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1)),
    n_leading_edge_genes      = lengths(leadingEdge)
  ) %>%
  dplyr::arrange(is_cancer_relevant, padj, dplyr::desc(abs(NES)))

# Save full universe result (all pathways, all collections, cancer and non-cancer).
# This is the supplementary audit table: reviewers can see every pathway tested.
save_table(gsea_df, "gsea_full")

# Cancer-relevant subset for primary figures and tables.
gsea_cancer_df <- gsea_df %>%
  dplyr::filter(is_cancer_relevant)

save_table(gsea_cancer_df, "gsea_cancer")

# activated / suppressed used by downstream modules: cancer-relevant only.
activated_pathways <- gsea_cancer_df %>%
  dplyr::filter(NES > 0, padj <= GSEA_FDR_CUTOFF) %>%
  dplyr::arrange(padj, dplyr::desc(NES), pathway_name)

suppressed_pathways <- gsea_cancer_df %>%
  dplyr::filter(NES < 0, padj <= GSEA_FDR_CUTOFF) %>%
  dplyr::arrange(padj, NES, pathway_name)

save_table(activated_pathways, "gsea_activated")
save_table(suppressed_pathways, "gsea_suppressed")

# Sensitivity run (LFC x -log10p) — same per-collection structure.
gsea_rank_sensitivity_df <- NULL
if (isTRUE(RUN_GSEA_RANK_SENSITIVITY)) {
  sensitivity_rank_tbl <- build_rank_table_for_gsea(gene_signal, metric = GSEA_SENSITIVITY_RANK_METRIC)
  sensitivity_metric_used <- unique(sensitivity_rank_tbl$rank_metric)[1]

  if (!identical(sensitivity_metric_used, rank_metric_used_primary)) {
    cat("Running sensitivity fgseaMultilevel (", sensitivity_metric_used, ")...\n")
    sv <- sensitivity_rank_tbl$rank_value
    names(sv) <- sensitivity_rank_tbl$gene_key
    sv <- sort(sv, decreasing = TRUE)
    sv <- sv[!duplicated(names(sv))]
    sv <- sv[is.finite(sv)]

    s_H    <- run_collection_fgsea(make_pathways_list(pathway_db_H_expressed,    sv), sv, "H",    sensitivity_metric_used)
    s_KEGG <- run_collection_fgsea(make_pathways_list(pathway_db_KEGG_expressed, sv), sv, "KEGG", sensitivity_metric_used)
    s_C6   <- run_collection_fgsea(make_pathways_list(pathway_db_C6_expressed,   sv), sv, "C6",   sensitivity_metric_used)
    # Reactome as in the primary run. Its own seed is set inside, and the random
    # state is restored afterwards so every later module draws the same numbers.
    .rng_state <- get(".Random.seed", envir = globalenv())
    s_REACTOME <- run_collection_fgsea(make_pathways_list(pathway_db_REACTOME_expressed, sv), sv,
                                       "REACTOME", sensitivity_metric_used)
    assign(".Random.seed", .rng_state, envir = globalenv())
    rm(.rng_state)

    gsea_rank_sensitivity_df <- dplyr::bind_rows(s_H, s_KEGG, s_REACTOME, s_C6) %>%
      dplyr::left_join(
        pathway_db_expressed %>% dplyr::distinct(pathway_name, collection, subcollection),
        by = "pathway_name"
      ) %>%
      label_cancer_relevance() %>%
      dplyr::mutate(
        direction = nes_direction(NES, none = "neutral"),
        leading_edge_genes   = vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1)),
        n_leading_edge_genes = lengths(leadingEdge)
      )

    save_table(gsea_rank_sensitivity_df, "gsea_sensitivity", suffix = sensitivity_metric_used)
    cat("Sensitivity GSEA completed.\n\n")
  }
}

gsea_collection_summary <- gsea_df %>%
  dplyr::mutate(
    display_collection = dplyr::case_when(
      collection == "H" ~ "H",
      collection == "C2" ~ "KEGG",
      collection == "C6" ~ "C6",
      TRUE ~ collection
    )
  ) %>%
  dplyr::group_by(display_collection) %>%
  dplyr::summarise(
    n_tested = dplyr::n(),
    n_significant_all = sum(padj <= GSEA_FDR_CUTOFF, na.rm = TRUE),
    n_significant_cancer_relevant = sum(
      padj <= GSEA_FDR_CUTOFF & is_cancer_relevant %in% TRUE,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

.get_gsea_count <- function(collection_name, column_name) {
  hit <- gsea_collection_summary %>%
    dplyr::filter(display_collection == collection_name)
  if (nrow(hit) == 0) return(0L)
  as.integer(hit[[column_name]][1])
}

cat("fgsea per-collection runs completed.\n")
cat("Primary rank metric:", rank_metric_used_primary, "\n")
cat("Full universe — total pathways tested:", nrow(gsea_df), "\n")
cat("  H (Hallmark)  :", .get_gsea_count("H", "n_tested"),
    "| significant cancer-relevant (FDR <=", GSEA_FDR_CUTOFF, "):",
    .get_gsea_count("H", "n_significant_cancer_relevant"), "\n")
cat(if (isTRUE(INCLUDE_REACTOME_COLLECTION)) "  C2 (KEGG_LEGACY + Reactome) :" else "  KEGG_LEGACY   :",
    .get_gsea_count("KEGG", "n_tested"),
    "| significant cancer-relevant (FDR <=", GSEA_FDR_CUTOFF, "):",
    .get_gsea_count("KEGG", "n_significant_cancer_relevant"), "\n")
cat("  C6            :", .get_gsea_count("C6", "n_tested"),
    "| significant (FDR <=", GSEA_FDR_CUTOFF, "):",
    .get_gsea_count("C6", "n_significant_all"), "\n\n")
cat("Cancer-relevant gene sets enriched in", GROUP_B, "(NES > 0) used downstream:", nrow(activated_pathways), "\n")
cat("Cancer-relevant gene sets enriched in", GROUP_A, "(NES < 0) used downstream:", nrow(suppressed_pathways), "\n\n")

# Cancer-relevant significant pathways: the input to redundancy collapse,
# leading-edge analysis, ssGSEA concordance and leave-one-out.
significant_gsea <- gsea_cancer_df %>% dplyr::filter(padj <= GSEA_FDR_CUTOFF, NES != 0)


# ---- leading edges of all significant pathways (used for clustering) -----------
# The final driver summary below is rebuilt from representative nonredundant pathways.
leading_edge_long_all <- significant_gsea %>%
  dplyr::select(pathway_name, collection, subcollection, NES, padj, direction, leadingEdge) %>%
  tidyr::unnest_longer(leadingEdge, values_to = "gene_key") %>%
  dplyr::mutate(gene_key = as.character(gene_key)) %>%
  dplyr::filter(!is.na(gene_key), gene_key != "") %>%
  dplyr::left_join(
    gene_signal %>%
      dplyr::select(
        gene_key,
        gene_symbol,
        shrunk_log2FC,
        pvalue,
        padj_gene = padj,
        rank_score,
        stat_value,
        direction_gene = direction
      ),
    by = "gene_key"
  ) %>%
  dplyr::mutate(
    gene_pathway_sign_concordant = dplyr::case_when(
      NES > 0 & shrunk_log2FC > 0 ~ TRUE,
      NES < 0 & shrunk_log2FC < 0 ~ TRUE,
      is.na(shrunk_log2FC) ~ NA,
      TRUE ~ FALSE
    )
  )

save_table(leading_edge_long_all, "le_long_all")


# ---- redundancy collapse by leading-edge Jaccard overlap -------------------------

cat("Collapsing redundant pathways by leading-edge Jaccard overlap, separately for each direction...\n")

collapse_one_direction <- function(sig_df, direction_label) {
  sig_for_collapse <- sig_df %>%
    dplyr::filter(direction == direction_label, lengths(leadingEdge) > 0) %>%
    dplyr::arrange(padj, dplyr::desc(abs(NES)), pathway_name)

  # An empty direction still returns typed (zero-row) tables, so a run with no
  # significant gene set in either direction completes.
  clusters <- list(tibble::tibble(
    pathway_cluster_id = character(), cluster_direction = character(),
    seed_pathway = character(), representative_pathway = character(),
    statistically_strongest_pathway = character(), pathway_name = character(),
    jaccard_to_seed = numeric(), jaccard_to_representative = numeric()
  ))

  if (nrow(sig_for_collapse) > 0) {
    pathway_names_sig <- sig_for_collapse$pathway_name
    leading_edge_map <- sig_for_collapse$leadingEdge
    names(leading_edge_map) <- pathway_names_sig

    if (isTRUE(USE_FAST_SPARSE_JACCARD)) {
      cat("Computing sparse leading-edge Jaccard matrix for", length(pathway_names_sig), direction_label, "pathways...\n")
      jaccard_matrix <- compute_sparse_jaccard_matrix(leading_edge_map)
    } else {
      jaccard_matrix <- outer(
        seq_along(pathway_names_sig),
        seq_along(pathway_names_sig),
        Vectorize(function(i, j) jaccard(leading_edge_map[[i]], leading_edge_map[[j]]))
      )
      dimnames(jaccard_matrix) <- list(pathway_names_sig, pathway_names_sig)
    }

    save_table(jaccard_matrix, "jaccard_matrix", suffix = direction_label)

    assigned <- rep(FALSE, length(pathway_names_sig))
    clusters <- list()
    cluster_id <- 0

    for (i in seq_along(pathway_names_sig)) {
      if (assigned[i]) next

      cluster_id <- cluster_id + 1
      seed_name <- pathway_names_sig[i]

      cluster_idx <- which(!assigned & jaccard_matrix[i, ] >= LEADING_EDGE_JACCARD_CUTOFF)
      cluster_idx <- sort(unique(c(i, cluster_idx)))
      cluster_members <- pathway_names_sig[cluster_idx]
      assigned[cluster_idx] <- TRUE

      member_info <- sig_for_collapse %>%
        dplyr::filter(pathway_name %in% cluster_members) %>%
        dplyr::mutate(collection_priority = collection_priority(collection)) %>%
        dplyr::arrange(collection_priority, padj, dplyr::desc(abs(NES)))

      representative_name <- member_info$pathway_name[1]

      strongest_info <- sig_for_collapse %>%
        dplyr::filter(pathway_name %in% cluster_members) %>%
        dplyr::arrange(padj, dplyr::desc(abs(NES)), pathway_name)

      strongest_name <- strongest_info$pathway_name[1]

      clusters[[cluster_id]] <- tibble::tibble(
        pathway_cluster_id = paste0(direction_label, "_cluster_", cluster_id),
        cluster_direction = direction_label,
        seed_pathway = seed_name,
        representative_pathway = representative_name,
        statistically_strongest_pathway = strongest_name,
        pathway_name = cluster_members,
        jaccard_to_seed = as.numeric(jaccard_matrix[seed_name, cluster_members]),
        jaccard_to_representative = as.numeric(jaccard_matrix[representative_name, cluster_members])
      )
    }
  }

  pathway_clusters_local <- dplyr::bind_rows(clusters) %>%
    dplyr::left_join(
      sig_for_collapse %>%
        dplyr::select(
          pathway_name,
          collection,
          subcollection,
          NES,
          padj,
          pval,
          direction,
          strict_significant,
          exploratory_significant,
          n_leading_edge_genes,
          leading_edge_genes
        ),
      by = "pathway_name"
    ) %>%
    dplyr::group_by(pathway_cluster_id) %>%
    dplyr::mutate(
      n_cluster_members = dplyr::n(),
      cluster_representative_flag = pathway_name == representative_pathway,
      cluster_statistically_strongest_flag = pathway_name == statistically_strongest_pathway,
      cluster_best_FDR = min(padj, na.rm = TRUE),
      cluster_best_abs_NES = max(abs(NES), na.rm = TRUE)
    ) %>%
    dplyr::ungroup()

  cluster_summary_local <- pathway_clusters_local %>%
    dplyr::group_by(pathway_cluster_id, cluster_direction, representative_pathway, statistically_strongest_pathway) %>%
    dplyr::summarise(
      n_cluster_members = dplyr::n(),
      cluster_best_FDR = min(padj, na.rm = TRUE),
      cluster_best_abs_NES = max(abs(NES), na.rm = TRUE),
      representative_NES = NES[pathway_name == representative_pathway][1],
      representative_FDR = padj[pathway_name == representative_pathway][1],
      representative_collection = collection[pathway_name == representative_pathway][1],
      representative_subcollection = subcollection[pathway_name == representative_pathway][1],
      strongest_NES = NES[pathway_name == statistically_strongest_pathway][1],
      strongest_FDR = padj[pathway_name == statistically_strongest_pathway][1],
      strongest_collection = collection[pathway_name == statistically_strongest_pathway][1],
      member_pathways = collapse_unique(pathway_name[order(padj)], n = 50),
      .groups = "drop"
    ) %>%
    dplyr::arrange(cluster_best_FDR, dplyr::desc(cluster_best_abs_NES))

  representatives_local <- pathway_clusters_local %>%
    dplyr::filter(cluster_representative_flag) %>%
    dplyr::left_join(
      cluster_summary_local %>%
        dplyr::select(
          pathway_cluster_id,
          cluster_direction,
          statistically_strongest_pathway,
          strongest_NES,
          strongest_FDR,
          strongest_collection,
          n_cluster_members,
          cluster_best_FDR,
          cluster_best_abs_NES,
          member_pathways
        ),
      by = c("pathway_cluster_id", "cluster_direction", "statistically_strongest_pathway", "n_cluster_members", "cluster_best_FDR", "cluster_best_abs_NES")
    ) %>%
    dplyr::mutate(
      pathway_name = representative_pathway,
      proxy_selection_rule = "Hallmark -> KEGG/C2 -> C6 priority among significant cluster members; strongest member retained separately"
    ) %>%
    dplyr::arrange(cluster_best_FDR, dplyr::desc(cluster_best_abs_NES))

  list(
    clusters = pathway_clusters_local,
    representatives = representatives_local,
    summary = cluster_summary_local
  )
}

collapse_activated <- collapse_one_direction(significant_gsea, nes_direction(1))
collapse_suppressed <- collapse_one_direction(significant_gsea, nes_direction(-1))

pathway_clusters <- dplyr::bind_rows(collapse_activated$clusters, collapse_suppressed$clusters)
representative_pathways <- dplyr::bind_rows(collapse_activated$representatives, collapse_suppressed$representatives) %>%
  dplyr::arrange(cluster_best_FDR, dplyr::desc(cluster_best_abs_NES))
cluster_summary <- dplyr::bind_rows(collapse_activated$summary, collapse_suppressed$summary) %>%
  dplyr::arrange(cluster_best_FDR, dplyr::desc(cluster_best_abs_NES))

save_table(pathway_clusters, "redundancy_clusters")
save_table(cluster_summary, "redundancy_summary")
save_table(representative_pathways, "representative_pathways")

cat("Pathway collapse completed.\n")
cat("Significant pathways before collapse:", nrow(significant_gsea), "\n")
cat("Representative pathway programs after collapse:", nrow(representative_pathways), "\n\n")


# ---- leading-edge drivers of the representative programs ------------------------

if (isTRUE(USE_REPRESENTATIVE_PATHWAYS_FOR_DRIVER_SUMMARY) && nrow(representative_pathways) > 0) {
  driver_pathway_names <- unique(representative_pathways$pathway_name)
} else {
  driver_pathway_names <- unique(significant_gsea$pathway_name)
}

representative_leading_edge_long <- leading_edge_long_all %>%
  dplyr::filter(pathway_name %in% driver_pathway_names) %>%
  dplyr::left_join(
    representative_pathways %>%
      dplyr::select(
        pathway_name,
        pathway_cluster_id,
        n_cluster_members,
        statistically_strongest_pathway,
        cluster_best_FDR,
        cluster_best_abs_NES
      ) %>%
      dplyr::distinct(pathway_name, .keep_all = TRUE),
    by = "pathway_name"
  )

# Lightweight TF/chromatin-regulator annotation.
# If you have the full Lambert 2018 TF table, place it at:
# databases/regulators/lambert2018_human_tfs.csv with a gene_symbol or gene column.
regulator_file <- file.path(PROJECT_DIR, "databases/regulators/lambert2018_human_tfs.csv")
lambert_tf_genes <- character(0)
if (file.exists(regulator_file)) {
  regulator_raw <- tryCatch({
    read.csv(regulator_file, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
  if (!is.null(regulator_raw)) {
    regulator_raw <- janitor::clean_names(regulator_raw)
    regulator_gene_col <- intersect(c("gene_symbol", "gene", "symbol", "hgnc_symbol"), colnames(regulator_raw))[1]
    if (!is.na(regulator_gene_col)) {
      lambert_tf_genes <- clean_gene_symbol(regulator_raw[[regulator_gene_col]])
    }
  }
}

built_in_tf_genes <- clean_gene_symbol(c(
  "MYC", "MYCN", "E2F1", "E2F2", "E2F3", "E2F4", "E2F5", "FOXM1", "FOXO1", "FOXO3",
  "TP53", "TP63", "TP73", "STAT1", "STAT2", "STAT3", "STAT5A", "STAT5B", "STAT6",
  "RELA", "NFKB1", "NFKB2", "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2",
  "HIF1A", "EPAS1", "SMAD2", "SMAD3", "SMAD4", "SNAI1", "SNAI2", "TWIST1", "TWIST2",
  "ZEB1", "ZEB2", "SOX2", "SOX4", "SOX9", "POU5F1", "NANOG", "KLF4",
  "YAP1", "WWTR1", "TEAD1", "TEAD2", "TEAD3", "TEAD4", "CTNNB1", "TCF7", "TCF7L2",
  "ESR1", "ESR2", "AR", "GATA3", "GATA4", "GATA6", "RUNX1", "RUNX2", "RUNX3",
  "ETS1", "ERG", "ELK1", "ELK3", "ELK4", "SP1", "SP3", "CREB1", "ATF2", "ATF3", "ATF4",
  "CEBPA", "CEBPB", "CEBPD", "HNF1A", "HNF4A", "PPARG", "NR3C1"
))

chromatin_regulators <- clean_gene_symbol(c(
  "EZH2", "EED", "SUZ12", "BMI1", "RING1", "RING1B", "RNF2", "BRD2", "BRD3", "BRD4",
  "CREBBP", "EP300", "HDAC1", "HDAC2", "HDAC3", "HDAC6", "KDM1A", "KDM2A", "KDM2B",
  "KDM4A", "KDM4B", "KDM5A", "KDM5B", "KDM6A", "KDM6B", "DNMT1", "DNMT3A", "DNMT3B",
  "TET1", "TET2", "TET3", "SMARCA4", "SMARCA2", "SMARCB1", "ARID1A", "ARID1B", "CHD4",
  "MTA1", "MTA2", "MBD3", "SETD2", "SETDB1", "NSD1", "WHSC1", "DOT1L"
))

tf_regulator_annotation <- tibble::tibble(
  gene_key = unique(c(lambert_tf_genes, built_in_tf_genes, chromatin_regulators))
) %>%
  dplyr::mutate(
    regulator_class = dplyr::case_when(
      gene_key %in% lambert_tf_genes ~ "Lambert2018_TF",
      gene_key %in% built_in_tf_genes ~ "built_in_cancer_TF",
      gene_key %in% chromatin_regulators ~ "chromatin_regulator",
      TRUE ~ "other_regulator"
    ),
    is_tf_or_regulator = TRUE
  ) %>%
  dplyr::distinct(gene_key, .keep_all = TRUE)

save_table(tf_regulator_annotation, "tf_regulator_annotation")

representative_leading_edge_long <- representative_leading_edge_long %>%
  dplyr::left_join(tf_regulator_annotation, by = "gene_key") %>%
  dplyr::mutate(
    is_tf_or_regulator = dplyr::coalesce(is_tf_or_regulator, FALSE),
    regulator_class = dplyr::coalesce(regulator_class, "not_annotated")
  )

save_table(representative_leading_edge_long, "le_long")

leading_edge_long <- representative_leading_edge_long

leading_edge_gene_summary <- leading_edge_long %>%
  dplyr::group_by(gene_key) %>%
  dplyr::summarise(
    gene_symbol = dplyr::first(gene_symbol),
    n_leading_edge_pathways = dplyr::n_distinct(pathway_name),
    n_activated_leading_edge_pathways = dplyr::n_distinct(pathway_name[NES > 0]),
    n_suppressed_leading_edge_pathways = dplyr::n_distinct(pathway_name[NES < 0]),
    n_sign_concordant_leading_edge_pathways = dplyr::n_distinct(pathway_name[gene_pathway_sign_concordant %in% TRUE]),
    sign_concordance_fraction = mean(gene_pathway_sign_concordant %in% TRUE, na.rm = TRUE),
    mean_abs_NES_pathways = mean(abs(NES), na.rm = TRUE),
    best_pathway_FDR = min(padj, na.rm = TRUE),
    shrunk_log2FC = dplyr::first(shrunk_log2FC),
    stat_value = dplyr::first(stat_value),
    gene_pvalue = dplyr::first(pvalue),
    gene_padj = dplyr::first(padj_gene),
    rank_score = dplyr::first(rank_score),
    direction_gene = dplyr::first(direction_gene),
    is_tf_or_regulator = any(is_tf_or_regulator, na.rm = TRUE),
    regulator_class = collapse_unique(regulator_class[regulator_class != "not_annotated"], n = 10),
    top_pathways = collapse_unique(pathway_name[order(padj)], n = 20),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(n_leading_edge_pathways), best_pathway_FDR)

if (nrow(leading_edge_gene_summary) > 0) {
  freq_cutoff_high <- max(3, quantile(leading_edge_gene_summary$n_leading_edge_pathways, 0.90, na.rm = TRUE))
  freq_cutoff_moderate <- max(2, quantile(leading_edge_gene_summary$n_leading_edge_pathways, 0.75, na.rm = TRUE))

  leading_edge_gene_summary <- leading_edge_gene_summary %>%
    dplyr::mutate(
      moderate_confidence_core_gene = n_leading_edge_pathways >= freq_cutoff_moderate,
      high_confidence_core_gene = n_leading_edge_pathways >= freq_cutoff_high,
      high_confidence_threshold_used = freq_cutoff_high,
      moderate_confidence_threshold_used = freq_cutoff_moderate,
      driver_summary_source = ifelse(
        isTRUE(USE_REPRESENTATIVE_PATHWAYS_FOR_DRIVER_SUMMARY),
        "representative_nonredundant_pathways_only",
        "all_significant_pathways"
      )
    )
}

save_table(leading_edge_gene_summary, "le_gene_summary")

cat("Representative leading-edge driver analysis completed.\n")
cat("Leading-edge genes in representative programs:", nrow(leading_edge_gene_summary), "\n\n")

