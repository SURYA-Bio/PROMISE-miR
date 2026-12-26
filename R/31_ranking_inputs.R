# =============================================================================
# Part 3 | Ranking inputs: Part 2 tables, scored programs, program membership,
# targetable program genes and the matched miRNA expression context.
# =============================================================================

# ---- Part 2 DEG, GSEA and leading-edge tables ----------------------------------------
log_event("Reading Part 2 DEG and GSEA outputs for candidate scoring.")

cat("Reading Part 2 DEG and pathway outputs...\n")

deg_raw <- read_table_any(DEG_FILE) %>% janitor::clean_names()

deg_gene_col <- pick_col(colnames(deg_raw), c("gene_key", "gene", "gene_symbol", "symbol"), label = "DEG gene column")
deg_lfc_col <- pick_col(colnames(deg_raw), c("shrunk_log2fc", "log2_fold_change", "log2foldchange", "log2fc", "lfc"), label = "DEG log2FC column")
deg_padj_col <- pick_col(colnames(deg_raw), c("padj", "adj_p_value", "adj_pvalue", "fdr", "qvalue"), required = FALSE, label = "DEG adjusted P column")
deg_pval_col <- pick_col(colnames(deg_raw), c("pvalue", "p_value", "pval"), required = FALSE, label = "DEG P column")

if (is.na(deg_padj_col) && is.na(deg_pval_col)) {
  stop("DEG file must contain padj/FDR or pvalue column.")
}

deg <- deg_raw %>%
  dplyr::transmute(
    gene_key = p3_clean_gene_symbol(.data[[deg_gene_col]]),
    log2fc = suppressWarnings(as.numeric(.data[[deg_lfc_col]])),
    padj = if (!is.na(deg_padj_col)) suppressWarnings(as.numeric(.data[[deg_padj_col]])) else NA_real_,
    pvalue = if (!is.na(deg_pval_col)) suppressWarnings(as.numeric(.data[[deg_pval_col]])) else NA_real_
  ) %>%
  dplyr::mutate(
    # A file containing only raw p-values has not undergone multiplicity
    # correction, so BH is calculated across the complete imported table.
    # When a padj column is supplied, its NA values may be intentional DESeq2
    # independent-filtering results and are therefore conservatively set to 1.
    padj = if (is.na(deg_padj_col)) stats::p.adjust(pvalue, method = "BH") else padj,
    padj_for_score = dplyr::coalesce(padj, 1),
    padj_for_score = pmax(padj_for_score, 1e-300),
    neglog10_padj = p3_safe_neglog10(padj_for_score, cap = TARGET_GENE_NEGLOG10_CAP),
    gene_weight_raw = abs(log2fc) * neglog10_padj,
    gene_weight_0_1 = scale01(gene_weight_raw),
    direction = dplyr::case_when(
      padj_for_score <= DEG_FDR_FOR_TARGETS & log2fc > 0 ~ paste0("up_in_", GROUP_B),
      padj_for_score <= DEG_FDR_FOR_TARGETS & log2fc < 0 ~ paste0("down_in_", GROUP_B),
      TRUE ~ "not_significant"
    )
  ) %>%
  dplyr::filter(!is.na(gene_key), gene_key != "", !is.na(log2fc)) %>%
  # Duplicate identifiers are resolved by evidence strength rather than file
  # order, making the imported table deterministic across equivalent exports.
  dplyr::arrange(gene_key, padj_for_score, dplyr::desc(abs(log2fc)), pvalue) %>%
  dplyr::distinct(gene_key, .keep_all = TRUE) %>%
  dplyr::arrange(padj_for_score, dplyr::desc(abs(log2fc)), gene_key)

if (nrow(deg) == 0) {
  stop("No usable genes found in DEG file.")
}

gene_universe <- unique(deg$gene_key)
up_genes <- deg %>% dplyr::filter(direction == paste0("up_in_", GROUP_B)) %>% dplyr::pull(gene_key)
down_genes <- deg %>% dplyr::filter(direction == paste0("down_in_", GROUP_B)) %>% dplyr::pull(gene_key)

gene_weight_up <- deg %>%
  dplyr::mutate(gene_key = as.character(gene_key)) %>%
  dplyr::filter(gene_key %in% up_genes) %>%
  dplyr::select(gene_key, log2fc, padj_for_score, gene_weight_raw, gene_weight_0_1)

gene_weight_down <- deg %>%
  dplyr::mutate(gene_key = as.character(gene_key)) %>%
  dplyr::filter(gene_key %in% down_genes) %>%
  dplyr::select(gene_key, log2fc, padj_for_score, gene_weight_raw, gene_weight_0_1)

cat("DEG genes loaded:", nrow(deg), "\n")
cat("Upregulated significant genes used as program targets:", length(up_genes), "\n")
cat("Downregulated significant genes used for protective penalty:", length(down_genes), "\n\n")

# ---- GSEA pathway table -------------------------------------

gsea_raw <- read_table_any(GSEA_FILE) %>% janitor::clean_names()

gsea_path_col <- pick_col(colnames(gsea_raw), c("pathway_name", "pathway", "gs_name", "name"), label = "GSEA pathway column")
gsea_nes_col <- pick_col(colnames(gsea_raw), c("nes", "normalized_enrichment_score"), label = "GSEA NES column")
gsea_padj_col <- pick_col(colnames(gsea_raw), c("padj", "fdr", "qvalue", "q_value"), label = "GSEA adjusted P column")
gsea_pval_col <- pick_col(colnames(gsea_raw), c("pval", "pvalue", "p_value"), required = FALSE, label = "GSEA P column")
gsea_le_col <- pick_col(colnames(gsea_raw), c("leadingedge", "leading_edge", "leading_edge_genes", "leadingedgegenes"), required = FALSE, label = "GSEA leading-edge column")
gsea_collection_col <- pick_col(colnames(gsea_raw), c("collection", "gs_collection", "gs_cat"), required = FALSE, label = "GSEA collection column")
gsea_subcollection_col <- pick_col(colnames(gsea_raw), c("subcollection", "gs_subcollection", "gs_subcat"), required = FALSE, label = "GSEA subcollection column")

gsea <- gsea_raw %>%
  dplyr::transmute(
    pathway_name  = as.character(.data[[gsea_path_col]]),
    collection    = if (!is.na(gsea_collection_col))    as.character(.data[[gsea_collection_col]])    else NA_character_,
    subcollection = if (!is.na(gsea_subcollection_col)) as.character(.data[[gsea_subcollection_col]]) else NA_character_,
    NES           = suppressWarnings(as.numeric(.data[[gsea_nes_col]])),
    padj          = suppressWarnings(as.numeric(.data[[gsea_padj_col]])),
    pvalue        = if (!is.na(gsea_pval_col)) suppressWarnings(as.numeric(.data[[gsea_pval_col]])) else NA_real_,
    leading_edge_raw = if (!is.na(gsea_le_col)) as.character(.data[[gsea_le_col]]) else NA_character_
  ) %>%
  dplyr::mutate(
    padj = pmax(padj, 1e-300),
    direction = nes_direction(NES, none = "neutral"),
    pathway_strength_raw = abs(NES) * pmin(-log10(padj), PATHWAY_STRENGTH_NEGLOG10_CAP),
    pathway_label        = clean_pathway_label(pathway_name)
  ) %>%
  dplyr::filter(!is.na(pathway_name), !is.na(NES), !is.na(padj)) %>%
  # Attach the is_cancer_relevant label (same logic as Part 2 label_cancer_relevance).
  # This column drives the cancer-only scoring filter on gsea_for_scoring below.
  # The full GSEA table written by Part 2 already carries this column in the CSV;
  # we recompute it here so Part 3 works even when run standalone.
  # Call the SAME label_cancer_relevance() used in Part 2 instead of a
  # divergent inline copy. Previously Part 3 applied a shorter prefix list,
  # so a pathway could be "cancer-relevant" in Part 2 and not in Part 3.
  label_cancer_relevance()

if (nrow(gsea) == 0) {
  stop("GSEA file produced 0 rows after parsing. Check GSEA_FILE path and column names.")
}

cat("Part 3 GSEA table loaded:", nrow(gsea), "pathways total\n")
cat("  is_cancer_relevant == TRUE :", sum(gsea$is_cancer_relevant, na.rm = TRUE), "\n")
cat("  is_cancer_relevant == FALSE:", sum(!gsea$is_cancer_relevant, na.rm = TRUE), "\n\n")

# Parse leading edge from GSEA file.
le_from_gsea <- purrr::map_dfr(seq_len(nrow(gsea)), function(i) {
  genes <- parse_gene_list(gsea$leading_edge_raw[i])
  if (length(genes) == 0) {
    return(tibble::tibble(
      pathway_name = character(),
      gene_key = character(),
      leading_edge_source = character()
    ))
  }
  tibble::tibble(
    pathway_name = gsea$pathway_name[i],
    gene_key = genes,
    leading_edge_source = "fgsea_table"
  )
}) %>%
  dplyr::filter(gene_key %in% gene_universe) %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

# If Part 2 saved a long leading-edge table, use it too.
le_from_file <- tibble::tibble(
  pathway_name = character(),
  gene_key = character(),
  leading_edge_source = character()
)
if (file.exists(LEADING_EDGE_FILE)) {
  le_raw <- read_table_any(LEADING_EDGE_FILE) %>% janitor::clean_names()
  le_path_col <- pick_col(colnames(le_raw), c("pathway_name", "pathway", "gs_name"), required = FALSE)
  le_gene_col <- pick_col(colnames(le_raw), c("gene_key", "gene", "gene_symbol", "leading_edge_gene"), required = FALSE)
  if (!is.na(le_path_col) && !is.na(le_gene_col)) {
    le_from_file <- le_raw %>%
      dplyr::transmute(
        pathway_name = as.character(.data[[le_path_col]]),
        gene_key = p3_clean_gene_symbol(.data[[le_gene_col]]),
        leading_edge_source = "part2_long_table"
      ) %>%
      dplyr::filter(
        pathway_name %in% gsea$pathway_name,
        gene_key %in% gene_universe
      ) %>%
      dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)
  }
}

leading_edge_long <- dplyr::bind_rows(le_from_gsea, le_from_file) %>%
  dplyr::mutate(
    pathway_name = as.character(pathway_name),
    gene_key = as.character(gene_key)
  ) %>%
  dplyr::filter(!is.na(gene_key), gene_key != "") %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

cat("GSEA pathways loaded:", nrow(gsea), "\n")
cat("Leading-edge gene-pathway links:", nrow(leading_edge_long), "\n\n")


# ---- activated and suppressed programs used for scoring ------------------------------

# Per-miRNA program engagement + depth.
# A program counts toward breadth only if the miRNA targets at least
# MIN_TARGETS_PER_PROGRAM_HIT of its genes. Targeting 1 gene out of 200 is
# contact, not reversal - and with ~1000 targets per miRNA, contact with
# nearly every program is near-certain. That was the saturation source.
# summarise_program_engagement is defined in 06_scoring_core.R for both primary and sensitivity fits.

# By default, miRNA scoring uses nonredundant representative pathway programs
# from the Part 2 leading-edge Jaccard collapse. If the representative file is
# missing, the script falls back to all filtered significant pathways.
gsea_for_scoring <- gsea

# The representative-pathway table is built in Part 2 from cancer-labelled
# pathways only, so applying it here would re-impose the relevance filter even
# when the user switched that filter off. Skip it in that case.
if (isTRUE(USE_NONREDUNDANT_PATHWAYS_FOR_MIRNA_SCORING) && !isTRUE(SCORING_RELEVANCE_GATE)) {
  message("Relevance filter is off, so the nonredundant representative pathway ",
          "list (built from relevance-filtered pathways in Part 2) is not applied; ",
          "scoring uses all significant pathways.")
}

if (isTRUE(USE_NONREDUNDANT_PATHWAYS_FOR_MIRNA_SCORING) && isTRUE(SCORING_RELEVANCE_GATE)) {
  representative_pathway_file <- output_path("representative_pathways")

  if (file.exists(representative_pathway_file)) {
    rep_raw <- read_table_any(representative_pathway_file) %>% janitor::clean_names()
    rep_col <- pick_col(
      colnames(rep_raw),
      c("pathway_name", "representative_pathway"),
      required = FALSE,
      label = "representative pathway column"
    )

    if (!is.na(rep_col)) {
      representative_names <- unique(as.character(rep_raw[[rep_col]]))
      representative_names <- representative_names[!is.na(representative_names) & representative_names != ""]

      if (length(representative_names) > 0) {
        n_before_redundancy_filter <- nrow(gsea_for_scoring)
        gsea_for_scoring <- gsea_for_scoring %>%
          dplyr::filter(pathway_name %in% representative_names)

        message(
          "Using nonredundant representative pathway programs for miRNA scoring: ",
          nrow(gsea_for_scoring), " of ", n_before_redundancy_filter, " pathways retained."
        )
      }
    }
  } else {
    message("Representative nonredundant pathway file not found; using all filtered GSEA pathways for miRNA scoring.")
  }
}

activated_pathways <- gsea_for_scoring %>%
  dplyr::filter(NES > 0, padj <= GSEA_FDR_FOR_SCORING,
                !SCORING_RELEVANCE_GATE | is_cancer_relevant %in% TRUE) %>%
  dplyr::arrange(padj, dplyr::desc(NES), pathway_name)

suppressed_pathways <- gsea_for_scoring %>%
  dplyr::filter(NES < 0, padj <= GSEA_FDR_FOR_SCORING,
                !SCORING_RELEVANCE_GATE | is_cancer_relevant %in% TRUE) %>%
  dplyr::arrange(padj, NES, pathway_name)

if (nrow(activated_pathways) == 0L) {
  if (isTRUE(ALLOW_EXPLORATORY_PATHWAY_FALLBACK)) {
    activated_pathways <- gsea_for_scoring %>%
      dplyr::filter(NES > 0, padj <= RELAXED_GSEA_FDR_IF_TOO_FEW_PATHWAYS,
                    !SCORING_RELEVANCE_GATE | is_cancer_relevant %in% TRUE) %>%
      dplyr::arrange(padj, dplyr::desc(NES), pathway_name)
    log_event(paste0("EXPLORATORY pathway fallback enabled; FDR for gene sets enriched in ", GROUP_B,
                     " relaxed to ",
                     RELAXED_GSEA_FDR_IF_TOO_FEW_PATHWAYS), level = "WARNING")
  } else {
    log_event(paste0("No eligible gene set enriched in ", GROUP_B, " passed FDR ", GSEA_FDR_FOR_SCORING,
                     "; pathway-derived score components remain zero rather than using non-significant pathways."),
              level = "WARNING")
  }
}

activated_pathways <- activated_pathways %>%
  dplyr::mutate(
    pathway_weight_raw = abs(NES) * pmin(-log10(padj), PATHWAY_STRENGTH_NEGLOG10_CAP),
    pathway_weight_0_1 = scale01(pathway_weight_raw)
  )

suppressed_pathways <- suppressed_pathways %>%
  dplyr::mutate(
    pathway_weight_raw = abs(NES) * pmin(-log10(padj), PATHWAY_STRENGTH_NEGLOG10_CAP),
    pathway_weight_0_1 = scale01(pathway_weight_raw)
  )

save_table(
  activated_pathways %>%
    dplyr::bind_rows(suppressed_pathways) %>%
    dplyr::select(pathway_name, pathway_label, NES, padj, direction, pathway_strength_raw, pathway_weight_0_1),
  "pathways_used_for_scoring"
)

cat("Pathways enriched in", GROUP_B, "(NES > 0) used for scoring:", nrow(activated_pathways), "\n")
cat("Pathways enriched in", GROUP_A, "(NES < 0) used for the protective penalty:", nrow(suppressed_pathways), "\n\n")


# ---- program membership (same MSigDB universe as Part 2) -----------------------------

cat("Loading MSigDB", gene_set_universe_label(), "membership for selected cancer/signature programs...\n")


# Part 2 keeps the msigdbr columns read here, so the (slow, ~740 MB) msigdbr
# call is not repeated; the data are identical.
msig_raw <- if (exists(".msigdb_membership")) .msigdb_membership else msigdbr::msigdbr(species = ORGANISM)

collection_col <- dplyr::case_when(
  "gs_collection" %in% names(msig_raw) ~ "gs_collection",
  "gs_cat" %in% names(msig_raw) ~ "gs_cat",
  TRUE ~ NA_character_
)

subcollection_col <- dplyr::case_when(
  "gs_subcollection" %in% names(msig_raw) ~ "gs_subcollection",
  "gs_subcat" %in% names(msig_raw) ~ "gs_subcat",
  TRUE ~ NA_character_
)

if (is.na(collection_col)) {
  stop("Could not find MSigDB collection column in msigdbr output.")
}
if (is.na(subcollection_col)) {
  msig_raw$gs_subcollection_tmp <- NA_character_
  subcollection_col <- "gs_subcollection_tmp"
}

pathway_db_all <- msig_raw %>%
  dplyr::transmute(
    pathway_name = as.character(gs_name),
    gene_symbol = as.character(gene_symbol),
    gene_key = p3_clean_gene_symbol(gene_symbol),
    collection = as.character(.data[[collection_col]]),
    subcollection = as.character(.data[[subcollection_col]])
  ) %>%
  dplyr::mutate(
    pathway_name_upper = toupper(pathway_name),
    subcollection_upper = toupper(dplyr::coalesce(subcollection, ""))
  ) %>%
  dplyr::filter(
    !is.na(pathway_name),
    !is.na(gene_key),
    gene_key != ""
  ) %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

# Rebuild the membership of the collections tested in Part 2 (H, KEGG_LEGACY,
# Reactome if included, C6), so scoring uses the same gene-set universe.
pathway_db_cancer <- pathway_db_all %>%
  dplyr::mutate(
    keep_hallmark_cancer = collection == "H" & pathway_name %in% CANCER_HALLMARK_KEEP,

    keep_kegg_legacy_cancer = collection == "C2" &
      (
        subcollection_upper %in% c("CP:KEGG_LEGACY", "KEGG_LEGACY") |
          (subcollection_upper %in% c("CP:KEGG", "KEGG") & stringr::str_detect(pathway_name_upper, "^KEGG_")) |
          stringr::str_detect(pathway_name_upper, "^KEGG_")
      ) &
      !stringr::str_detect(subcollection_upper, "MEDICUS") &
      !stringr::str_detect(pathway_name_upper, "MEDICUS") &
      is_manuscript_cancer_pathway_name(pathway_name),

    keep_c6_oncogenic = collection == "C6",

    # Reactome is tested in Part 2, so its members belong here too, filtered
    # by keyword exactly as Part 2's relevance label does (no keyword filter
    # when --reactome-cancer-keyword-filter is false).
    keep_reactome_cancer = isTRUE(INCLUDE_REACTOME_COLLECTION) &
      collection == "C2" &
      (
        subcollection_upper %in% c("CP:REACTOME", "REACTOME") |
          stringr::str_detect(pathway_name_upper, "^REACTOME_")
      ) &
      (!isTRUE(REACTOME_IS_CANCER_KEYWORD_MATCHED) | is_manuscript_cancer_pathway_name(pathway_name)),

    cancer_filter_reason = dplyr::case_when(
      keep_hallmark_cancer ~ "curated_cancer_hallmark_subset",
      keep_kegg_legacy_cancer ~ "selective_KEGG_LEGACY_cancer_resistance_keyword_filtered",
      keep_reactome_cancer ~ "selective_REACTOME_cancer_resistance_keyword_filtered",
      keep_c6_oncogenic ~ "MSigDB_C6_oncogenic_signature",
      TRUE ~ NA_character_
    )
  ) %>%
  # With the relevance filter switched OFF, keep every tested pathway. This
  # table used to be cancer-filtered unconditionally, so turning the filter off
  # did not actually widen the scored universe.
  dplyr::filter(
    !SCORING_RELEVANCE_GATE |
      keep_hallmark_cancer |
      keep_kegg_legacy_cancer |
      keep_reactome_cancer |
      keep_c6_oncogenic
  ) %>%
  dplyr::filter(gene_key %in% gene_universe) %>%
  dplyr::select(pathway_name, gene_key, collection, subcollection, cancer_filter_reason) %>%
  dplyr::distinct(pathway_name, gene_key, .keep_all = TRUE)

rm(msig_raw, pathway_db_all)
if (exists(".msigdb_membership")) rm(.msigdb_membership)
invisible(gc(verbose = FALSE))

selected_pathway_names <- sort(unique(c(activated_pathways$pathway_name, suppressed_pathways$pathway_name)))
pathway_db_selected <- pathway_db_cancer %>%
  dplyr::filter(pathway_name %in% selected_pathway_names) %>%
  dplyr::arrange(pathway_name, gene_key)



cat("Selected MSigDB", gene_set_universe_label(sep = "/"), "pathway/signature-member gene links:", nrow(pathway_db_selected), "\n\n")


# ---- targetable program genes -----------------------------------------------------------

# Helper to build targetable activated pathway-gene links.
# This is intentionally tolerant: H + KEGG_LEGACY + C6 plus nonredundant pathway
# collapse can occasionally leave too few significant upregulated genes after hard
# DEG filtering. The rescue logic below first uses the strict setting, then falls
# back to all positive-log2FC genes and/or all filtered positive-NES programs.
build_active_targetable_links <- function(
  activated_tbl,
  pathway_members_tbl,
  up_gene_vec,
  gene_weight_tbl,
  mode_label = "strict_significant_up_genes"
) {
  activated_tbl <- activated_tbl %>%
    dplyr::mutate(
      pathway_name = as.character(pathway_name),
      pathway_label = as.character(pathway_label),
      pathway_weight_0_1 = as.numeric(pathway_weight_0_1)
    )

  pathway_members_tbl <- pathway_members_tbl %>%
    dplyr::mutate(
      pathway_name = as.character(pathway_name),
      gene_key = as.character(gene_key)
    )

  gene_weight_tbl <- gene_weight_tbl %>%
    dplyr::mutate(gene_key = as.character(gene_key))

  up_gene_vec <- as.character(up_gene_vec)

  le_up_tbl <- leading_edge_long %>%
    dplyr::mutate(
      pathway_name = as.character(pathway_name),
      gene_key = as.character(gene_key)
    ) %>%
    dplyr::filter(
      pathway_name %in% activated_tbl$pathway_name,
      gene_key %in% up_gene_vec
    ) %>%
    dplyr::left_join(gene_weight_tbl, by = "gene_key") %>%
    dplyr::left_join(
      activated_tbl %>%
        dplyr::select(pathway_name, NES, padj, pathway_weight_0_1, pathway_label),
      by = "pathway_name"
    ) %>%
    dplyr::mutate(layer = "leading_edge", layer_weight = GENE_TIER_LEADING_EDGE)

  member_up_tbl <- pathway_members_tbl %>%
    dplyr::filter(
      pathway_name %in% activated_tbl$pathway_name,
      gene_key %in% up_gene_vec
    ) %>%
    dplyr::left_join(gene_weight_tbl, by = "gene_key") %>%
    dplyr::left_join(
      activated_tbl %>%
        dplyr::select(pathway_name, NES, padj, pathway_weight_0_1, pathway_label),
      by = "pathway_name"
    ) %>%
    dplyr::mutate(layer = "upregulated_pathway_member", layer_weight = GENE_TIER_PATHWAY_MEMBER)

  dplyr::bind_rows(member_up_tbl, le_up_tbl) %>%
    dplyr::filter(!is.na(gene_weight_0_1), !is.na(pathway_weight_0_1)) %>%
    dplyr::group_by(pathway_name, pathway_label, gene_key) %>%
    dplyr::summarise(
      NES = dplyr::first(NES),
      padj = dplyr::first(padj),
      pathway_weight_0_1 = dplyr::first(pathway_weight_0_1),
      gene_weight_0_1 = max(gene_weight_0_1, na.rm = TRUE),
      log2fc = dplyr::first(log2fc),
      target_layer = paste(unique(layer), collapse = ";"),
      layer_weight = max(layer_weight, na.rm = TRUE),
      leading_edge_hit_possible = any(layer == "leading_edge"),
      target_selection_mode = mode_label,
      .groups = "drop"
    )
}

# Strict first pass: nonredundant/scoring pathways + significant upregulated genes.
active_targetable_long <- build_active_targetable_links(
  activated_tbl = activated_pathways,
  pathway_members_tbl = pathway_db_selected,
  up_gene_vec = up_genes,
  gene_weight_tbl = gene_weight_up,
  mode_label = "strict_significant_up_genes"
)

# Rescue 1: keep selected pathway programs, but allow all genes with positive log2FC.
# This avoids stopping when DEG FDR is too strict for pathway-level biology.
if (nrow(active_targetable_long) == 0 && isTRUE(ALLOW_EXPLORATORY_PATHWAY_FALLBACK)) {
  log_event("EXPLORATORY target rescue: allowing positive-log2FC genes inside selected pathways.", level = "WARNING")
  relaxed_up_genes <- deg %>%
    dplyr::filter(log2fc > 0) %>%
    dplyr::pull(gene_key)

  gene_weight_up_relaxed <- deg %>%
    dplyr::filter(gene_key %in% relaxed_up_genes) %>%
    dplyr::mutate(
      gene_weight_raw = pmax(log2fc, 0) * pmin(p3_safe_neglog10(padj_for_score, cap = TARGET_GENE_NEGLOG10_CAP), TARGET_GENE_NEGLOG10_CAP),
      gene_weight_0_1 = scale01(gene_weight_raw)
    ) %>%
    dplyr::select(gene_key, log2fc, padj_for_score, gene_weight_raw, gene_weight_0_1)

  active_targetable_long <- build_active_targetable_links(
    activated_tbl = activated_pathways,
    pathway_members_tbl = pathway_db_selected,
    up_gene_vec = relaxed_up_genes,
    gene_weight_tbl = gene_weight_up_relaxed,
    mode_label = "relaxed_positive_log2fc_genes_selected_pathways"
  )

  if (nrow(active_targetable_long) > 0) {
    message(
      "No strict targetable upregulated pathway genes were found. ",
      "Using relaxed positive-log2FC genes within selected pathway programs."
    )
  }
}

# Rescue 2: if nonredundant pathway representatives were too restrictive, use all
# cancer-relevant positive-NES programs from the full GSEA table.
# The relevance gate (when on) applies in the rescue fallback too, so the
# rescue cannot quietly widen the scored universe past the filter.
if (nrow(active_targetable_long) == 0 && isTRUE(ALLOW_EXPLORATORY_PATHWAY_FALLBACK)) {
  log_event("EXPLORATORY target rescue: broadening to all eligible positive-NES pathways.", level = "WARNING")
  activated_pathways_all_rescue <- gsea %>%
    dplyr::filter(NES > 0, padj <= RELAXED_GSEA_FDR_IF_TOO_FEW_PATHWAYS,
                  !SCORING_RELEVANCE_GATE | is_cancer_relevant %in% TRUE) %>%
    dplyr::arrange(padj, dplyr::desc(NES), pathway_name)


  activated_pathways_all_rescue <- activated_pathways_all_rescue %>%
    dplyr::mutate(
      pathway_weight_raw = abs(NES) * pmin(-log10(padj), PATHWAY_STRENGTH_NEGLOG10_CAP),
      pathway_weight_0_1 = scale01(pathway_weight_raw)
    )

  # If all selected rescue pathways have identical weights, give them equal weight
  # instead of leaving every pathway weight as 0.
  if (nrow(activated_pathways_all_rescue) > 0 &&
      all(is.finite(activated_pathways_all_rescue$pathway_weight_0_1)) &&
      max(activated_pathways_all_rescue$pathway_weight_0_1, na.rm = TRUE) == 0) {
    activated_pathways_all_rescue$pathway_weight_0_1 <- 1
  }

  selected_pathway_names_rescue <- unique(c(
    activated_pathways_all_rescue$pathway_name,
    suppressed_pathways$pathway_name
  ))

  pathway_db_selected_rescue <- pathway_db_cancer %>%
    dplyr::filter(pathway_name %in% selected_pathway_names_rescue)

  relaxed_up_genes <- deg %>%
    dplyr::filter(log2fc > 0) %>%
    dplyr::pull(gene_key)

  gene_weight_up_relaxed <- deg %>%
    dplyr::filter(gene_key %in% relaxed_up_genes) %>%
    dplyr::mutate(
      gene_weight_raw = pmax(log2fc, 0) * pmin(p3_safe_neglog10(padj_for_score, cap = TARGET_GENE_NEGLOG10_CAP), TARGET_GENE_NEGLOG10_CAP),
      gene_weight_0_1 = scale01(gene_weight_raw)
    ) %>%
    dplyr::select(gene_key, log2fc, padj_for_score, gene_weight_raw, gene_weight_0_1)

  active_targetable_long <- build_active_targetable_links(
    activated_tbl = activated_pathways_all_rescue,
    pathway_members_tbl = pathway_db_selected_rescue,
    up_gene_vec = relaxed_up_genes,
    gene_weight_tbl = gene_weight_up_relaxed,
    mode_label = "rescue_all_positive_NES_programs_positive_log2fc_genes"
  )

  if (nrow(active_targetable_long) > 0) {
    message(
      "Nonredundant representative pathway programs were too restrictive for miRNA target scoring. ",
      "Using all filtered positive-NES ", gene_set_universe_label(sep = "/"), " cancer programs with positive-log2FC genes."
    )

    activated_pathways <- activated_pathways_all_rescue
    pathway_db_selected <- pathway_db_selected_rescue
  }
}

# A valid dataset may contain direct program genes but no FDR-qualified
# activated pathway program. In that case the pathway components remain zero;
# manufacturing a pathway signal or terminating would bias hypothesis generation.
if (nrow(active_targetable_long) == 0) {
  diagnostic_file <- output_path("diag_no_targetable")
  diagnostic_df <- tibble::tibble(
    diagnostic = c(
      "DEG genes loaded",
      "Strict significant upregulated genes",
      "Positive-log2FC genes",
      "Filtered GSEA cancer programs",
      "Activated pathways selected for scoring",
      "Pathway-member gene links selected"
    ),
    value = c(
      nrow(deg), length(up_genes), sum(deg$log2fc > 0, na.rm = TRUE),
      nrow(gsea), nrow(activated_pathways), nrow(pathway_db_selected)
    )
  )
  save_table(diagnostic_df, "diag_no_targetable")
  log_event(paste0(
    "No targetable genes in gene sets enriched in ", GROUP_B,
    " were available; pathway score axes remain zero. Diagnostic: ",
    diagnostic_file), level = "WARNING")
}

# Program depth must be evaluated against a candidate-independent denominator.
# A selected leading edge is the preferred program definition;
# measured pathway membership is used only when a pathway has no leading edge.
.program_le_sizes <- leading_edge_long %>%
  dplyr::filter(pathway_name %in% activated_pathways$pathway_name) %>%
  dplyr::distinct(pathway_name, gene_key) %>%
  dplyr::count(pathway_name, name = "leading_edge_size")
.program_member_sizes <- pathway_db_selected %>%
  dplyr::filter(pathway_name %in% activated_pathways$pathway_name) %>%
  dplyr::distinct(pathway_name, gene_key) %>%
  dplyr::count(pathway_name, name = "member_size")
program_size_table <- dplyr::full_join(.program_member_sizes, .program_le_sizes,
                                       by = "pathway_name") %>%
  dplyr::mutate(
    program_basis = dplyr::if_else(!is.na(leading_edge_size) & leading_edge_size > 0,
                                   "leading_edge", "measured_pathway_membership"),
    program_size = dplyr::if_else(program_basis == "leading_edge",
                                  leading_edge_size, member_size)
  ) %>%
  dplyr::filter(is.finite(program_size), program_size > 0) %>%
  dplyr::arrange(pathway_name)
rm(.program_le_sizes, .program_member_sizes)

# Suppressed/downregulated pathway genes are penalized because they may represent
# programs already lost in the transition. A therapeutic miRNA should not primarily
# target these protective/suppressed components.
le_down_long <- leading_edge_long %>%
  dplyr::mutate(gene_key = as.character(gene_key)) %>%
  dplyr::filter(
    pathway_name %in% suppressed_pathways$pathway_name,
    gene_key %in% down_genes
  ) %>%
  dplyr::left_join(gene_weight_down, by = "gene_key") %>%
  dplyr::left_join(
    suppressed_pathways %>%
      dplyr::select(pathway_name, NES, padj, pathway_weight_0_1, pathway_label),
    by = "pathway_name"
  ) %>%
  dplyr::mutate(layer = "suppressed_leading_edge", layer_weight = GENE_TIER_LEADING_EDGE)

member_down_long <- pathway_db_selected %>%
  dplyr::filter(
    pathway_name %in% suppressed_pathways$pathway_name,
    gene_key %in% down_genes
  ) %>%
  dplyr::left_join(gene_weight_down, by = "gene_key") %>%
  dplyr::left_join(
    suppressed_pathways %>%
      dplyr::select(pathway_name, NES, padj, pathway_weight_0_1, pathway_label),
    by = "pathway_name"
  ) %>%
  dplyr::mutate(layer = "suppressed_pathway_member", layer_weight = GENE_TIER_PATHWAY_MEMBER)

suppressed_targetable_long <- dplyr::bind_rows(member_down_long, le_down_long) %>%
  dplyr::filter(!is.na(gene_weight_0_1), !is.na(pathway_weight_0_1)) %>%
  dplyr::group_by(pathway_name, pathway_label, gene_key) %>%
  dplyr::summarise(
    NES = dplyr::first(NES),
    padj = dplyr::first(padj),
    pathway_weight_0_1 = dplyr::first(pathway_weight_0_1),
    gene_weight_0_1 = max(gene_weight_0_1, na.rm = TRUE),
    log2fc = dplyr::first(log2fc),
    target_layer = paste(unique(layer), collapse = ";"),
    layer_weight = max(layer_weight, na.rm = TRUE),
    .groups = "drop"
  )

# active_targetable_long has already been checked above after strict/relaxed/rescue attempts.
cat("Targetable gene links in gene sets enriched in", GROUP_B, ":", nrow(active_targetable_long), "\n")
cat("Penalty gene links in gene sets enriched in", GROUP_A, ":", nrow(suppressed_targetable_long), "\n\n")


# ---- matched miRNA expression (optional; mRNA-only datasets also run) -------------------

# Resolve whether matched miRNA expression is available and should be used.
have_mirna_files <- file.exists(MIRNA_COUNT_FILE) && file.exists(MIRNA_METADATA_FILE)
USE_MIRNA_EXPRESSION <- dplyr::case_when(
  MIRNA_EXPRESSION_MODE == "force_off" ~ FALSE,
  MIRNA_EXPRESSION_MODE == "force_on"  ~ TRUE,
  TRUE ~ have_mirna_files
)

if (MIRNA_EXPRESSION_MODE == "force_on" && !have_mirna_files) {
  stop("MIRNA_EXPRESSION_MODE = 'force_on' but miRNA count/metadata files are missing:\n",
       MIRNA_COUNT_FILE, "\n", MIRNA_METADATA_FILE)
}

# Effective expression-loss weight: zeroed when expression is unavailable so
# unmeasured miRNAs are not systematically penalised in the integrated score.
W_EXPRESSION_LOSS_EFFECTIVE <- if (isTRUE(USE_MIRNA_EXPRESSION)) W_EXPRESSION_LOSS else 0.0

if (isTRUE(USE_MIRNA_EXPRESSION)) {

cat("Running matched miRNA differential expression...\n")

if (!file.exists(MIRNA_COUNT_FILE)) stop("miRNA count matrix not found:\n", MIRNA_COUNT_FILE)
if (!file.exists(MIRNA_METADATA_FILE)) stop("miRNA metadata not found:\n", MIRNA_METADATA_FILE)

mirna_counts_raw <- data.table::fread(MIRNA_COUNT_FILE) %>% as.data.frame()

# Reuse Part 2's miRNA metadata and design formula so the miRNA DE that is
# scored is the one reported.
.p3_mirna_from_part2 <- exists("mirna_result") && !is.null(mirna_result) &&
  !is.null(mirna_result$metadata) && nrow(as.data.frame(mirna_result$metadata)) > 0

if (isTRUE(.p3_mirna_from_part2)) {
  mirna_meta <- as.data.frame(mirna_result$metadata)
  .p3_mirna_design <- if (!is.null(mirna_result$design_formula)) {
    stats::as.formula(mirna_result$design_formula)
  } else {
    stats::as.formula("~ group")
  }
  cat("  reusing Part 2 miRNA metadata and design: ",
      paste(deparse(.p3_mirna_design), collapse = " "), "\n", sep = "")
} else {
  mirna_meta <- data.table::fread(MIRNA_METADATA_FILE) %>%
    as.data.frame() %>%
    janitor::clean_names()

  # Accept the configured column names, not just the literal words.
  .p3_sample_col <- pick_col(
    colnames(mirna_meta),
    unique(c(janitor::make_clean_names(SAMPLE_COL), "sample", "sample_id", "samples")),
    label = "miRNA metadata sample column"
  )
  .p3_group_col <- pick_col(
    colnames(mirna_meta),
    unique(c(janitor::make_clean_names(GROUP_COL), "group", "condition", "state")),
    label = "miRNA metadata group column"
  )

  colnames(mirna_meta)[match(.p3_sample_col, colnames(mirna_meta))] <- "sample"
  colnames(mirna_meta)[match(.p3_group_col, colnames(mirna_meta))]  <- "group"

  .p3_mirna_design <- stats::as.formula("~ group")
  log_event(
    paste0("Part 2's miRNA result was unavailable, so Part 3 rebuilt the miRNA ",
           "metadata from file and will fit ~ group without covariates."),
    level = "WARNING"
  )
}

mirna_meta <- mirna_meta %>%
  dplyr::mutate(
    sample = as.character(sample),
    group = factor(as.character(group), levels = c(GROUP_A, GROUP_B))
  ) %>%
  dplyr::filter(!is.na(group))

mirna_feature_col <- colnames(mirna_counts_raw)[1]
missing_mirna_samples <- setdiff(mirna_meta$sample, colnames(mirna_counts_raw))
if (length(missing_mirna_samples) > 0) {
  stop("These miRNA metadata samples are missing in mirna_count_matrix.csv:\n",
       paste(missing_mirna_samples, collapse = ", "))
}

mirna_count_tbl <- mirna_counts_raw %>%
  dplyr::transmute(
    mirna_original = pretty_mirna(.data[[mirna_feature_col]]),
    mirna_key = normalize_mirna_key(.data[[mirna_feature_col]]),
    dplyr::across(dplyr::all_of(mirna_meta$sample))
  ) %>%
  check_expression_values(mirna_meta$sample, DATA_TYPE, label = "miRNA matrix (ranking)") %>%
  dplyr::filter(!is.na(mirna_key), mirna_key != "") %>%
  dplyr::group_by(mirna_key) %>%
  dplyr::summarise(
    mirna = dplyr::first(mirna_original),
    dplyr::across(dplyr::all_of(mirna_meta$sample), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

mirna_mat <- mirna_count_tbl %>%
  dplyr::select(mirna_key, dplyr::all_of(mirna_meta$sample)) %>%
  tibble::column_to_rownames("mirna_key") %>%
  as.matrix()

mirna_mat <- round(mirna_mat)
mode(mirna_mat) <- "integer"
# Part 2 and Part 3 must apply the same configured read and sample thresholds.
# The earlier total-count filter admitted miRNAs observed in only one replicate,
# creating candidates that the matched differential-expression step had rejected.
MIRNA_MIN_SAMPLES <- if (is.na(CLI$MIRNA_MIN_SAMPLES_OVERRIDE)) {
  max(2L, min(table(mirna_meta$group)))
} else {
  CLI$MIRNA_MIN_SAMPLES_OVERRIDE
}

.n_mirna_before <- nrow(mirna_mat)
mirna_mat <- mirna_mat[
  rowSums(mirna_mat >= MIRNA_MIN_COUNT) >= MIRNA_MIN_SAMPLES,
  mirna_meta$sample, drop = FALSE
]
cat("miRNA detection filter: >=", MIRNA_MIN_COUNT, "counts in >=",
    MIRNA_MIN_SAMPLES, "samples\n")
cat("  miRNAs before:", .n_mirna_before, "| after:", nrow(mirna_mat), "\n")

# Carry Part 2's covariates into the design, dropping any that no longer vary
# after filtering (DESeq2 cannot fit a single-level factor).
.p3_design_vars <- setdiff(all.vars(.p3_mirna_design), "group")
.p3_design_vars <- intersect(.p3_design_vars, colnames(mirna_meta))
if (length(.p3_design_vars) > 0) {
  .p3_design_vars <- .p3_design_vars[
    vapply(.p3_design_vars,
           function(v) dplyr::n_distinct(mirna_meta[[v]]) >= 2L,
           logical(1))
  ]
}
.p3_mirna_design <- if (length(.p3_design_vars) > 0) {
  stats::as.formula(paste("~", paste(c(.p3_design_vars, "group"), collapse = " + ")))
} else {
  stats::as.formula("~ group")
}
cat("  miRNA DE design: ", paste(deparse(.p3_mirna_design), collapse = " "), "\n", sep = "")

mirna_meta_for_deseq <- mirna_meta %>%
  dplyr::select(sample, group, dplyr::all_of(.p3_design_vars)) %>%
  tibble::column_to_rownames("sample")

if (!all(colnames(mirna_mat) == rownames(mirna_meta_for_deseq))) {
  stop("miRNA count matrix and metadata are not aligned.")
}

mirna_dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = mirna_mat,
  colData = mirna_meta_for_deseq,
  design = .p3_mirna_design
)

mirna_dds <- DESeq2::DESeq(mirna_dds, quiet = TRUE)
mirna_res <- DESeq2::results(
  mirna_dds,
  contrast = c("group", GROUP_B, GROUP_A),
  alpha = FDR_CUTOFF
)

# Normalised mean expression per group, so tiers can require
# adequate abundance in the PARENTAL (sensitive) cells specifically.
.mirna_norm_counts <- DESeq2::counts(mirna_dds, normalized = TRUE)
.mirna_group_means <- tibble::tibble(
  mirna_key = rownames(.mirna_norm_counts),
  group_a_mean_expr = rowMeans(
    .mirna_norm_counts[, mirna_meta$sample[mirna_meta$group == GROUP_A], drop = FALSE],
    na.rm = TRUE
  ),
  group_b_mean_expr = rowMeans(
    .mirna_norm_counts[, mirna_meta$sample[mirna_meta$group == GROUP_B], drop = FALSE],
    na.rm = TRUE
  )
)

# Shrink the log2 fold changes. Unshrunken LFCs are wildly
# unstable for low-count miRNAs, which is exactly the population that was
# leaking into the ranking. Shrinkage pulls poorly-supported effects toward
# zero without touching the p-values.
mirna_lfc_shrunk <- tryCatch({
  .coef <- paste0("group_", GROUP_B, "_vs_", GROUP_A)
  if (.coef %in% DESeq2::resultsNames(mirna_dds)) {
    if (requireNamespace("apeglm", quietly = TRUE)) {
      DESeq2::lfcShrink(mirna_dds, coef = .coef, type = "apeglm", quiet = TRUE)
    } else if (requireNamespace("ashr", quietly = TRUE)) {
      DESeq2::lfcShrink(mirna_dds, coef = .coef, type = "ashr", quiet = TRUE)
    } else NULL
  } else {
    DESeq2::lfcShrink(mirna_dds, contrast = c("group", GROUP_B, GROUP_A),
                      type = "normal", quiet = TRUE)
  }
}, error = function(e) {
  message("miRNA lfcShrink unavailable (", conditionMessage(e),
          "); using unshrunken log2FoldChange.")
  NULL
})

if (!is.null(mirna_lfc_shrunk)) {
  .shr <- as.data.frame(mirna_lfc_shrunk)["log2FoldChange"]
  names(.shr) <- "log2FoldChange_shrunk"
  .shr$mirna_key <- rownames(mirna_lfc_shrunk)
  cat("  shrunken miRNA log2FC computed for", nrow(.shr), "features\n")
} else {
  .shr <- data.frame(mirna_key = character(), log2FoldChange_shrunk = numeric())
}

mirna_de <- as.data.frame(mirna_res) %>%
  tibble::rownames_to_column("mirna_key") %>%
  dplyr::left_join(
    mirna_count_tbl %>% dplyr::select(mirna_key, mirna),
    by = "mirna_key"
  ) %>%
  dplyr::left_join(.shr, by = "mirna_key") %>%
  dplyr::left_join(.mirna_group_means, by = "mirna_key") %>%
  dplyr::mutate(
    mirna = dplyr::coalesce(mirna, mirna_key),

    # DESeq2 sets padj = NA on purpose - independent
    # filtering judged the feature too low-information to test. Recomputing
    # BH on exactly those rows resurrected them. NA now means "not
    # significant", which is the conservative and correct reading.
    padj_for_score = dplyr::coalesce(padj, 1),
    padj_for_score = pmax(padj_for_score, 1e-300),

    # Prefer the shrunken effect size when available.
    log2FoldChange_used = dplyr::coalesce(log2FoldChange_shrunk, log2FoldChange),

    # Abundance floor. A miRNA with baseMean ~2-5 cannot be
    # meaningfully "restored" and its fold change is not stable. Such
    # features are still reported, but contribute zero loss evidence.
    passes_abundance = !is.na(baseMean) & baseMean >= MIRNA_MIN_BASEMEAN,

    mirna_loss_raw = dplyr::if_else(
      passes_abundance & !is.na(log2FoldChange_used) & log2FoldChange_used < 0,
      abs(log2FoldChange_used) * pmin(-log10(padj_for_score), MIRNA_LOSS_NEGLOG10_CAP),
      0
    ),
    mirna_loss_score_0_1 = scale01(mirna_loss_raw),
    expression_status = dplyr::case_when(
      !passes_abundance ~ "low_abundance_not_scored",
      padj_for_score <= FDR_CUTOFF & log2FoldChange_used < 0 ~ paste0("down_in_", GROUP_B),
      padj_for_score <= FDR_CUTOFF & log2FoldChange_used > 0 ~ paste0("up_in_", GROUP_B),
      !is.na(log2FoldChange_used) & log2FoldChange_used < 0 ~ paste0("trend_down_in_", GROUP_B),
      !is.na(log2FoldChange_used) & log2FoldChange_used > 0 ~ paste0("trend_up_in_", GROUP_B),
      TRUE ~ "not_detected_or_no_change"
    )
  ) %>%
  dplyr::arrange(padj_for_score, dplyr::desc(abs(log2FoldChange_used)), mirna_key)

save_table(mirna_de, "mirna_expression_context")

cat("miRNA features tested:", nrow(mirna_de), "\n")
cat("  passing abundance floor (baseMean >=", MIRNA_MIN_BASEMEAN, "):",
    sum(mirna_de$passes_abundance, na.rm = TRUE), "\n")
cat("miRNAs downregulated in", GROUP_B, "at FDR <=", FDR_CUTOFF, ":",
    sum(mirna_de$expression_status == paste0("down_in_", GROUP_B), na.rm = TRUE), "\n\n")

} else {
  # ---- Expression-neutral mode (no matched miRNA-seq) ----
  # Keep the exact schema used by the matched-miRNA branch so all downstream
  # joins/selects work identically on mRNA-only datasets.
  
  message(
    "No matched miRNA expression used (mode = ",
    MIRNA_EXPRESSION_MODE,
    "). Ranking by target/pathway evidence only; W_EXPRESSION_LOSS set to 0."
  )
  
  mirna_de <- tibble::tibble(
    mirna_key            = character(),
    mirna                = character(),
    baseMean             = numeric(),
    
    group_a_mean_expr   = numeric(),
    group_b_mean_expr  = numeric(),
    passes_abundance     = logical(),
    
    log2FoldChange       = numeric(),
    log2FoldChange_used  = numeric(),
    
    pvalue               = numeric(),
    padj                 = numeric(),
    padj_for_score       = numeric(),
    
    mirna_loss_raw       = numeric(),
    mirna_loss_score_0_1 = numeric(),
    
    expression_status    = character()
  )
  
  cat(
    "miRNA expression integration disabled; proceeding with target/pathway evidence.\n\n"
  )
}
