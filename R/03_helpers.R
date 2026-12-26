# =============================================================================
# Shared helper functions. Definitions only; nothing here runs an analysis.
#
# Two families of helpers deliberately differ in edge cases, and each part of
# the pipeline keeps the one it has always used, because changing either would
# change published numbers:
#   rank01() treats only finite values as rankable; p3_rank01() ranks every
#     non-NA value, including Inf (used by the ranking).
#   safe_neglog10() floors P <= 0 at the smallest non-zero P; p3_safe_neglog10()
#     treats P <= 0 as 1 (used by the ranking).
#   Gene keys use identical literal symbol normalization in all stages.
# =============================================================================

# ---- numbers ------------------------------------------------------------------

scale01 <- function(x) {
  x <- as.numeric(x)
  if (all(is.na(x))) return(rep(0, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2])) return(rep(0, length(x)))
  if (rng[1] == rng[2]) return(rep(0, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

cap_signed <- function(x, cap = 50) {
  sign(x) * pmin(abs(x), cap)
}

safe_neglog10 <- function(p, cap = 50) {
  p <- as.numeric(p)
  p[is.na(p)] <- 1
  if (any(p <= 0, na.rm = TRUE)) {
    min_nonzero <- suppressWarnings(min(p[p > 0], na.rm = TRUE))
    if (!is.finite(min_nonzero)) min_nonzero <- 1e-300
    p[p <= 0] <- min_nonzero
  }
  out <- -log10(p)
  pmin(out, cap)
}

p3_safe_neglog10 <- function(p, cap = 50) {
  p <- suppressWarnings(as.numeric(p))
  p[is.na(p) | p <= 0] <- 1
  pmin(-log10(pmax(p, 1e-300)), cap)
}

rank01 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ok <- is.finite(x)
  out <- rep(0, length(x))
  if (sum(ok) <= 1) return(out)
  r <- rank(x[ok], ties.method = "average")
  out[ok] <- (r - 1) / (sum(ok) - 1)
  out
}

p3_rank01 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ok <- !is.na(x)
  out <- rep(0, length(x))
  if (sum(ok) <= 1) return(out)
  r <- rank(x[ok], ties.method = "average")
  out[ok] <- (r - 1) / (sum(ok) - 1)
  out[is.na(out)] <- 0
  out
}

# Zero means "no evidence" on these axes, so it stays exactly zero instead of
# being ranked together with the positive values.
rank01_positive <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  out <- rep(0, length(x))
  positive <- is.finite(x) & x > 0
  n_positive <- sum(positive)
  if (n_positive == 0L) return(out)
  if (n_positive == 1L) {
    out[positive] <- 1
    return(out)
  }
  out[positive] <- rank(x[positive], ties.method = "average") / n_positive
  out
}

.rank01_positive_check <- rank01_positive(c(0, 0, 1, 2))
if (!identical(.rank01_positive_check[1:2], c(0, 0)) ||
    any(diff(.rank01_positive_check[3:4]) <= 0)) {
  stop("rank01_positive() invariant failed: zeros must remain zero and positive evidence must be ordered.")
}
rm(.rank01_positive_check)

# ---- text and identifiers ----------------------------------------------------

collapse_unique <- function(x, n = Inf) {
  x <- unique(na.omit(x))
  if (length(x) == 0) return(NA_character_)
  paste(head(x, n), collapse = "; ")
}

collapse_values <- function(x, n = 30) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0) return(NA_character_)
  paste(head(x, n), collapse = ";")
}

clean_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- toupper(x)
  x
}

# Retain the Part 3 helper name for callers using the modular implementation.
p3_clean_gene_symbol <- clean_gene_symbol

standardize_centroid_distances <- function(distance) {
  result <- rep(NA_real_, length(distance))
  finite <- is.finite(distance)
  result[finite] <- 0
  if (sum(finite) > 1L) {
    observed <- distance[finite]
    spread <- stats::sd(observed)
    if (is.finite(spread) && spread > 0) {
      result[finite] <- (observed - mean(observed)) / spread
    }
  }
  result
}

clean_mirna_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("\\|.*$", "", x)
  x <- gsub("_", "-", x)
  x
}

normalize_mirna_key <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("_", "-", x)
  x <- gsub("\\s+", "", x)
  x <- tolower(x)
  x <- gsub("^hsa-", "", x)
  x <- gsub("^mmu-", "", x)
  x <- gsub("^rno-", "", x)
  x <- gsub("mirna", "mir", x)
  x <- gsub("micro-rna", "mir", x)
  x
}

# Organism code carried by a miRBase-style name (hsa-miR-1-3p -> "hsa").
# Read from the RAW name, before normalize_mirna_key() strips the prefix:
# a miRTarBase "human" download can carry a few mmu-/rno- records, and once
# the prefix is gone they merge into the human key of the same number.
mirna_species_prefix <- function(x) {
  x <- tolower(trimws(as.character(x)))
  # The lookahead is what keeps a bare "mir-21-5p" or "let-7a-5p" from being
  # read as an organism called "mir" or "let".
  m <- regexpr("^[a-z]{3,5}(?=-(mir|let|micro))", x, perl = TRUE)
  out <- rep(NA_character_, length(x))
  ok <- m > 0
  out[ok] <- regmatches(x, m)
  out
}

pretty_mirna <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("_", "-", x)
  x
}

parse_gene_list <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(character(0))
  x <- paste(as.character(x), collapse = ";")
  if (is.na(x) || trimws(x) == "") return(character(0))
  x <- gsub("c\\(", "", x)
  x <- gsub("[\\[\\]\\(\\)\"']", "", x)
  x <- gsub("\\n", ";", x)
  vals <- unlist(strsplit(x, "[;,|]"))
  vals <- p3_clean_gene_symbol(vals)
  vals[!is.na(vals) & vals != "" & vals != "NA"] %>% unique()
}

# Fuzzy column finder: exact match on lower-cased, underscore-joined names
# first, then substring match.
find_col <- function(cols, candidates) {
  cl <- gsub("[^a-z0-9]+", "_", tolower(cols))
  for (cand in candidates) {
    h <- which(cl == cand);  if (length(h)) return(cols[h[1]])
  }
  for (cand in candidates) {
    h <- grep(cand, cl, fixed = TRUE); if (length(h)) return(cols[h[1]])
  }
  NA_character_
}

# Exact column finder on janitor-cleaned names; stops when a required column is missing.
pick_col <- function(cols, candidates, required = TRUE, label = "column") {
  cols_clean <- janitor::make_clean_names(cols)
  cand_clean <- janitor::make_clean_names(candidates)
  hit <- cols[match(cand_clean, cols_clean, nomatch = 0)]
  hit <- hit[!is.na(hit) & hit != ""]
  if (length(hit) > 0) return(hit[1])
  if (required) {
    stop(
      "Could not find ", label, ". Tried: ",
      paste(candidates, collapse = ", "),
      "\nAvailable columns: ", paste(cols, collapse = ", ")
    )
  }
  NA_character_
}

read_table_any <- function(path) {
  if (!file.exists(path)) {
    stop("File not found:\n", path)
  }
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(readxl::read_excel(path))
  } else {
    as.data.frame(data.table::fread(path))
  }
}

# ---- enrichment direction -------------------------------------------------------

# Direction of a gene-set result. NES > 0: the set's genes rank toward group B;
# NES < 0: toward group A. Called "enriched in", because the direction of an
# enrichment does not by itself show that a pathway is more or less active.
nes_direction <- function(NES, group_a = GROUP_A, group_b = GROUP_B, none = NA_character_) {
  dplyr::case_when(
    NES > 0 ~ paste0("enriched_in_", group_b),
    NES < 0 ~ paste0("enriched_in_", group_a),
    TRUE ~ none
  )
}

# Collections in the tested gene-set universe, for labels and messages.
gene_set_universe_label <- function(sep = " + ") {
  paste(c("Hallmark", "KEGG_LEGACY",
          if (isTRUE(get0("INCLUDE_REACTOME_COLLECTION", ifnotfound = FALSE))) "Reactome",
          if (isTRUE(get0("INCLUDE_C6_COLLECTION", ifnotfound = FALSE))) "C6"),
        collapse = sep)
}

# ---- expression matrix values ---------------------------------------------------

# Convert the sample columns of an expression table to numbers and check them
# before anything is summed. Text that is not a number stops the run (for
# normalized data it is reported and treated as missing, as before). For
# counts, negative or infinite values stop the run, and rows with a missing
# count are dropped with a warning: summing them as zero would invent data.
check_expression_values <- function(df, sample_cols, data_type, label = "expression matrix") {
  is_counts <- identical(tolower(data_type), "counts")
  n_text <- 0L
  text_examples <- character(0)
  for (s in sample_cols) {
    raw <- df[[s]]
    num <- suppressWarnings(as.numeric(raw))
    if (!is.numeric(raw)) {
      raw_chr <- trimws(as.character(raw))
      not_number <- is.na(num) & !is.na(raw_chr) &
        !toupper(raw_chr) %in% c("", "NA", "NAN", "N/A", "NULL")
      if (any(not_number)) {
        n_text <- n_text + sum(not_number)
        text_examples <- c(text_examples, paste0(s, ": '", utils::head(raw_chr[not_number], 2), "'"))
      }
    }
    df[[s]] <- num
  }
  if (n_text > 0) {
    msg <- paste0(label, ": ", n_text, " value(s) are not numbers (e.g. ",
                  paste(utils::head(unique(text_examples), 4), collapse = "; "), ").")
    if (is_counts) stop(msg, " Counts must be numeric.", call. = FALSE)
    warning(msg, " They are treated as missing.", call. = FALSE)
  }
  if (!is_counts) return(df)

  vals <- as.matrix(df[sample_cols])
  if (any(vals < 0, na.rm = TRUE) || any(is.infinite(vals))) {
    stop(label, ": ", sum(vals < 0, na.rm = TRUE), " negative and ", sum(is.infinite(vals)),
         " infinite count(s). Counts must be finite and non-negative; use ",
         "--data-type normalized for processed values.", call. = FALSE)
  }
  row_missing <- rowSums(is.na(vals)) > 0
  if (any(row_missing)) {
    warning(label, ": ", sum(row_missing), " row(s) have a missing count and were dropped ",
            "(missing counts are not treated as zero).", call. = FALSE)
    df <- df[!row_missing, , drop = FALSE]
    vals <- vals[!row_missing, , drop = FALSE]
  }
  n_fraction <- sum(abs(vals - round(vals)) > 1e-8, na.rm = TRUE)
  if (n_fraction > 0) {
    message(label, ": ", n_fraction, " non-integer count(s) (e.g. RSEM/Salmon expected ",
            "counts) are rounded to integers after duplicate features are summed.")
  }
  df
}

# Map gene identifiers to keys, check the values and collapse genes that occur
# more than once: summed for counts (then rounded), averaged for normalized data.
# gene_id_map has one row per input row, so it is reduced to one row per
# identifier before the join; otherwise an identifier listed twice would pair
# each of its rows with both mapping rows and double its counts.
collapse_expression_matrix <- function(expr_raw, gene_col, gene_id_map, sample_names, data_type) {
  gene_id_lookup <- dplyr::distinct(gene_id_map, gene_symbol_original, .keep_all = TRUE)
  expr_clean <- expr_raw %>%
    dplyr::mutate(gene_symbol_original = as.character(.data[[gene_col]])) %>%
    dplyr::left_join(gene_id_lookup, by = "gene_symbol_original")
  stopifnot(nrow(expr_clean) == nrow(expr_raw))   # one mapping per matrix row

  expr_clean <- expr_clean %>%
    dplyr::filter(!is.na(gene_key), gene_key != "") %>%
    dplyr::select(gene_key, gene_symbol_original, mapping_status, dplyr::all_of(sample_names)) %>%
    check_expression_values(sample_names, data_type, label = "Expression matrix")

  if (tolower(data_type) == "counts") {
    expr_clean %>%
      dplyr::group_by(gene_key) %>%
      dplyr::summarise(
        gene_symbol_original = dplyr::first(gene_symbol_original),
        mapping_status = collapse_unique(mapping_status, n = 5),
        dplyr::across(dplyr::all_of(sample_names), ~ sum(.x, na.rm = TRUE)),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(sample_names), ~ as.integer(round(.x)))
      )
  } else if (tolower(data_type) == "normalized") {
    expr_clean %>%
      dplyr::group_by(gene_key) %>%
      dplyr::summarise(
        gene_symbol_original = dplyr::first(gene_symbol_original),
        mapping_status = collapse_unique(mapping_status, n = 5),
        dplyr::across(dplyr::all_of(sample_names), ~ mean(.x, na.rm = TRUE)),
        .groups = "drop"
      )
  } else {
    stop('DATA_TYPE must be either "counts" or "normalized".')
  }
}

# ---- target-resource sensitivity ------------------------------------------------

# Rank of every main candidate in every scored database scenario. A candidate
# missing from a scenario is ranked one below the last miRNA that scenario
# scored (its full size, not just the main candidates). subset_absent marks it,
# so it can never count as top-k.
resource_rank_grid <- function(main_tbl, resource_results) {
  scenario_size <- resource_results %>%
    dplyr::count(resource_subset, name = ".n_scored_in_subset")
  tidyr::crossing(
    mirna_key = main_tbl$mirna_key,
    resource_subset = scenario_size$resource_subset
  ) %>%
    dplyr::left_join(main_tbl %>% dplyr::select(mirna_key, mirna), by = "mirna_key") %>%
    dplyr::left_join(resource_results %>% dplyr::select(-mirna),
                     by = c("mirna_key", "resource_subset")) %>%
    dplyr::left_join(scenario_size, by = "resource_subset") %>%
    dplyr::mutate(
      subset_absent = is.na(subset_rank),
      subset_rank = dplyr::if_else(
        subset_absent,
        as.numeric(.n_scored_in_subset + 1),
        as.numeric(subset_rank)
      )
    ) %>%
    dplyr::select(-.n_scored_in_subset) %>%
    dplyr::arrange(resource_subset, subset_rank, mirna_key)
}

# ---- study design and modelling ----------------------------------------------

make_design_formula <- function(covariates, group_col = "group") {
  terms <- c(covariates, group_col)
  as.formula(paste("~", paste(terms, collapse = " + ")))
}

check_design_validity <- function(metadata_df, covariates, group_col = "group") {

  reasons <- character(0)

  if (!group_col %in% colnames(metadata_df)) {
    reasons <- c(reasons, paste0("missing_group_column_", group_col))
    return(list(valid = FALSE, reasons = reasons, usable_covariates = character(0), formula = NULL))
  }

  group_counts <- table(metadata_df[[group_col]])
  if (length(group_counts) < 2) {
    reasons <- c(reasons, "group_has_less_than_2_levels")
  }

  if (length(group_counts) >= 2 && any(group_counts < 2)) {
    reasons <- c(reasons, "one_group_has_less_than_2_samples")
  }

  usable_covariates <- character(0)

  for (cv in covariates) {
    if (!cv %in% colnames(metadata_df)) {
      reasons <- c(reasons, paste0("missing_covariate_", cv))
      next
    }

    n_levels <- length(unique(na.omit(metadata_df[[cv]])))

    if (n_levels < 2) {
      reasons <- c(reasons, paste0("covariate_has_less_than_2_levels_", cv))
    } else {
      usable_covariates <- c(usable_covariates, cv)
    }
  }

  formula_try <- make_design_formula(usable_covariates, group_col = group_col)

  design_try <- tryCatch({
    model.matrix(formula_try, data = metadata_df)
  }, error = function(e) {
    reasons <<- c(reasons, paste0("design_matrix_error_", e$message))
    NULL
  })

  if (!is.null(design_try)) {
    if (qr(design_try)$rank < ncol(design_try)) {
      reasons <- c(reasons, "design_matrix_not_full_rank")
    }
  }

  list(
    valid = length(reasons) == 0,
    reasons = reasons,
    usable_covariates = usable_covariates,
    formula = formula_try
  )
}

# Covariates are fitted as factors (callers convert them after this check), so
# they are screened as factors too: a numeric column such as age or dose is one
# category per distinct value here, exactly as in the fitted model. A covariate
# is kept only if it has no missing values, at least two levels, a full-rank
# design together with group and the covariates already kept, and leaves at
# least one residual degree of freedom.
select_usable_covariates <- function(metadata_df, candidate_covariates, group_col = "group") {
  candidate_covariates <- unique(candidate_covariates)
  candidate_covariates <- candidate_covariates[!is.na(candidate_covariates) & candidate_covariates != ""]

  usable <- character(0)
  skipped <- tibble::tibble(covariate = character(), reason = character())
  design_df <- as.data.frame(metadata_df)

  for (cv in candidate_covariates) {
    if (!cv %in% colnames(metadata_df)) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = "missing_from_metadata"))
      next
    }

    values <- metadata_df[[cv]]
    if (anyNA(values) || any(trimws(as.character(values)) == "")) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = "missing_values"))
      next
    }

    n_levels <- length(unique(values))

    if (n_levels < 2) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = "fewer_than_two_levels"))
      next
    }

    design_df[[cv]] <- factor(values)
    test_covariates <- c(usable, cv)
    test_formula <- make_design_formula(test_covariates, group_col = group_col)

    design_try <- tryCatch({
      model.matrix(test_formula, data = design_df)
    }, error = function(e) {
      attr(e, "reason") <- e$message
      e
    })

    if (inherits(design_try, "error")) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = paste0("model_matrix_error: ", design_try$message)))
      next
    }

    if (qr(design_try)$rank < ncol(design_try)) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = "rank_deficient_or_confounded_with_group_or_prior_covariates"))
      next
    }

    if (nrow(design_try) - ncol(design_try) < 1) {
      skipped <- dplyr::bind_rows(skipped, tibble::tibble(covariate = cv, reason = "no_residual_degrees_of_freedom"))
      next
    }

    usable <- c(usable, cv)
  }

  list(usable_covariates = usable, skipped_covariates = skipped)
}

get_group_coef_name <- function(dds, group_col = "group", group_B, group_A) {
  rn <- DESeq2::resultsNames(dds)

  expected <- paste0(group_col, "_", group_B, "_vs_", group_A)
  expected_alt <- make.names(expected)

  hits <- rn[rn %in% c(expected, expected_alt)]

  if (length(hits) == 0) {
    hits <- rn[
      stringr::str_detect(rn, paste0("^", group_col, "_")) &
        stringr::str_detect(rn, paste0(group_B, "_vs_", group_A))
    ]
  }

  if (length(hits) == 0) {
    cat("Available DESeq2 result names:\n")
    print(rn)
    return(NA_character_)
  }

  hits[1]
}

get_orgdb_package_name <- function(organism) {
  organism_norm <- tolower(trimws(organism))
  if (organism_norm %in% c("homo sapiens", "human")) return("org.Hs.eg.db")
  if (organism_norm %in% c("mus musculus", "mouse")) return("org.Mm.eg.db")
  NA_character_
}

map_gene_ids_to_symbols <- function(
  gene_ids,
  gene_id_type = "SYMBOL",
  organism = "Homo sapiens",
  map_enabled = TRUE,
  drop_unmapped = TRUE
) {
  gene_id_type <- toupper(trimws(gene_id_type))

  map_tbl <- tibble::tibble(
    gene_symbol_original = as.character(gene_ids),
    gene_id_clean = trimws(as.character(gene_ids))
  ) %>%
    dplyr::mutate(
      gene_id_clean = dplyr::if_else(is.na(gene_id_clean), NA_character_, gene_id_clean)
    )

  if (!isTRUE(map_enabled) || gene_id_type == "SYMBOL") {
    return(
      map_tbl %>%
        dplyr::mutate(
          mapped_symbol = gene_id_clean,
          gene_key = clean_gene_symbol(mapped_symbol),
          mapping_status = "symbol_used_directly"
        )
    )
  }

  if (!gene_id_type %in% c("ENSEMBL", "ENTREZ")) {
    stop("GENE_ID_TYPE must be one of: SYMBOL, ENSEMBL, ENTREZ")
  }

  orgdb_pkg <- get_orgdb_package_name(organism)

  if (is.na(orgdb_pkg) || !requireNamespace(orgdb_pkg, quietly = TRUE)) {
    stop(
      "Gene-ID mapping requires an organism annotation package.\n",
      "Supported built-in organisms are Homo sapiens and Mus musculus.\n",
      "For other organisms, provide gene symbols directly or add a custom mapping table."
    )
  }

  orgdb <- get(orgdb_pkg)

  map_tbl <- map_tbl %>%
    dplyr::mutate(
      mapping_key = gene_id_clean,
      # if/else, not ifelse(). gene_id_type is a single value, so ifelse()
      # returned ONE element and mutate() recycled it down the whole column -
      # every gene ended up with the first gene's identifier.
      mapping_key = if (identical(as.character(gene_id_type), "ENSEMBL")) {
        sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", mapping_key)
      } else {
        mapping_key
      }
    )

  keytype <- ifelse(gene_id_type == "ENSEMBL", "ENSEMBL", "ENTREZID")
  keys_use <- unique(na.omit(map_tbl$mapping_key))

  symbol_map <- AnnotationDbi::mapIds(
    x = orgdb,
    keys = keys_use,
    keytype = keytype,
    column = "SYMBOL",
    multiVals = "first"
  )

  map_tbl <- map_tbl %>%
    dplyr::mutate(
      mapped_symbol = unname(symbol_map[mapping_key]),
      gene_key = clean_gene_symbol(mapped_symbol),
      mapping_status = dplyr::case_when(
        is.na(mapping_key) | mapping_key == "" ~ "empty_input_id",
        is.na(mapped_symbol) | mapped_symbol == "" ~ "unmapped",
        TRUE ~ "mapped_to_symbol"
      )
    )

  if (!isTRUE(drop_unmapped)) {
    map_tbl <- map_tbl %>%
      dplyr::mutate(
        gene_key = dplyr::if_else(
          is.na(gene_key) | gene_key == "",
          clean_gene_symbol(gene_id_clean),
          gene_key
        ),
        mapping_status = dplyr::if_else(
          mapping_status == "unmapped",
          "unmapped_input_id_used_as_key",
          mapping_status
        )
      )
  }

  map_tbl
}

jaccard <- function(a, b) {
  a <- unique(a)
  b <- unique(b)
  if (length(a) == 0 || length(b) == 0) return(0)
  length(intersect(a, b)) / length(union(a, b))
}

compute_sparse_jaccard_matrix <- function(gene_sets) {
  set_names <- names(gene_sets)
  if (is.null(set_names)) set_names <- paste0("set_", seq_along(gene_sets))

  long_tbl <- tibble::tibble(
    set_id = rep(seq_along(gene_sets), lengths(gene_sets)),
    gene = unlist(gene_sets, use.names = FALSE)
  ) %>%
    dplyr::filter(!is.na(gene), gene != "") %>%
    dplyr::distinct(set_id, gene)

  if (nrow(long_tbl) == 0) {
    out <- matrix(0, nrow = length(gene_sets), ncol = length(gene_sets))
    dimnames(out) <- list(set_names, set_names)
    return(out)
  }

  gene_levels <- sort(unique(long_tbl$gene))

  sparse_membership <- Matrix::sparseMatrix(
    i = long_tbl$set_id,
    j = match(long_tbl$gene, gene_levels),
    x = 1,
    dims = c(length(gene_sets), length(gene_levels)),
    dimnames = list(set_names, gene_levels)
  )

  intersection <- as.matrix(Matrix::tcrossprod(sparse_membership))
  set_sizes <- Matrix::rowSums(sparse_membership)
  union <- outer(set_sizes, set_sizes, "+") - intersection

  jac <- intersection / union
  jac[!is.finite(jac)] <- 0
  diag(jac) <- 1
  dimnames(jac) <- list(set_names, set_names)
  jac
}

scale_train_test <- function(x_train, x_test = NULL) {
  # Compute scaling parameters from training/resampled data only.
  # This avoids leakage from held-out samples or non-resampled observations.
  x_train <- as.matrix(x_train)

  train_center <- colMeans(x_train, na.rm = TRUE)
  train_scale <- apply(x_train, 2, sd, na.rm = TRUE)
  train_scale[train_scale == 0 | is.na(train_scale)] <- 1

  x_train_scaled <- sweep(x_train, 2, train_center, "-")
  x_train_scaled <- sweep(x_train_scaled, 2, train_scale, "/")

  if (is.null(x_test)) {
    return(list(
      x_train_scaled = x_train_scaled,
      center = train_center,
      scale = train_scale
    ))
  }

  x_test <- as.matrix(x_test)
  x_test_scaled <- sweep(x_test, 2, train_center, "-")
  x_test_scaled <- sweep(x_test_scaled, 2, train_scale, "/")

  list(
    x_train_scaled = x_train_scaled,
    x_test_scaled = x_test_scaled,
    center = train_center,
    scale = train_scale
  )
}

make_stratified_foldid <- function(y, nfolds = 3) {
  # cv.glmnet does not stratify folds by class by default.
  # With very small datasets such as 3 vs 3 samples, random folds can create
  # one-class training splits and trigger: "one binomial class has 1 or 0 observations".
  y <- as.factor(y)
  class_counts <- table(y)

  if (length(class_counts) < 2 || min(class_counts) < nfolds) {
    return(NULL)
  }

  foldid <- rep(NA_integer_, length(y))
  for (cls in levels(y)) {
    idx <- which(y == cls)
    idx <- sample(idx)
    foldid[idx] <- rep(seq_len(nfolds), length.out = length(idx))
  }

  foldid
}

fit_cv_glmnet_safe <- function(x, y, alpha = 0.5, lambda = NULL,
                               seed = CLI$SEED_ML_CV) {
  # Safe wrapper for small two-class datasets.
  # Requires at least 3 samples per class for internal CV.
  # For 3 vs 3, it uses stratified 3-fold CV: each fold gets 1 sample per class.
  x <- as.matrix(x)
  y <- as.numeric(y)
  class_counts <- table(y)

  if (length(class_counts) < 2) {
    return(list(fit = NULL, reason = "only_one_class_present"))
  }

  if (min(class_counts) < 3) {
    return(list(
      fit = NULL,
      reason = paste0(
        "too_few_samples_per_class_for_cv_min_class_", min(class_counts),
        "_need_at_least_3"
      )
    ))
  }

  nfolds <- min(5, min(class_counts))
  nfolds <- max(3, nfolds)

  set.seed(seed)
  foldid <- make_stratified_foldid(y, nfolds = nfolds)
  if (is.null(foldid)) {
    return(list(fit = NULL, reason = "could_not_make_stratified_folds"))
  }

  type_measure <- ifelse(min(class_counts) >= 3, "auc", "deviance")

  fit <- tryCatch({
    glmnet::cv.glmnet(
      x = x,
      y = y,
      family = "binomial",
      alpha = alpha,
      foldid = foldid,
      type.measure = type_measure,
      lambda = lambda
    )
  }, error = function(e) {
    attr(e, "safe_reason") <- e$message
    NULL
  })

  if (is.null(fit)) {
    return(list(fit = NULL, reason = "cv_glmnet_failed_even_after_stratified_folds"))
  }

  list(
    fit = fit,
    reason = NA_character_,
    nfolds = nfolds,
    type_measure = type_measure,
    foldid = foldid
  )
}

# ---- parallel execution -------------------------------------------------------

configure_parallel_backend <- function(
    use_parallel = USE_PARALLEL,
    n_cores = N_CORES,
    backend = PARALLEL_BACKEND,
    globals_max_size_gb = FUTURE_GLOBALS_MAX_SIZE_GB
) {
  options(future.globals.maxSize = globals_max_size_gb * 1024^3)

  if (!isTRUE(use_parallel)) {
    future::plan(future::sequential)
    cat("Parallelization disabled. Using sequential execution.\n\n")
    return(invisible(list(enabled = FALSE, workers = 1, backend = "sequential")))
  }

  available <- tryCatch({
    parallelly::availableCores()
  }, error = function(e) {
    parallel::detectCores()
  })

  if (!is.finite(available) || available < 1) available <- 1
  workers <- max(1, min(as.integer(n_cores), as.integer(available)))

  backend <- tolower(trimws(backend))

  if (workers <= 1 || backend == "sequential") {
    future::plan(future::sequential)
    cat("Parallelization requested, but using sequential execution because workers <= 1 or backend is sequential.\n\n")
    return(invisible(list(enabled = FALSE, workers = 1, backend = "sequential")))
  }

  if (backend == "multicore" && .Platform$OS.type == "windows") {
    warning("multicore is not supported on Windows. Falling back to multisession.")
    backend <- "multisession"
  }

  if (backend == "multicore") {
    future::plan(future::multicore, workers = workers)
  } else {
    future::plan(future::multisession, workers = workers)
  }

  cat("Parallelization enabled with future.apply.\n")
  cat("Backend:", backend, "\n")
  cat("Workers:", workers, "\n\n")

  invisible(list(enabled = TRUE, workers = workers, backend = backend))
}

parallel_lapply <- function(
    X,
    FUN,
    ...,
    use_parallel = USE_PARALLEL,
    future_seed = TRUE,
    future_packages = NULL,
    future_globals = TRUE
) {
  if (isTRUE(use_parallel)) {
    future.apply::future_lapply(
      X = X,
      FUN = FUN,
      ...,
      future.seed = future_seed,
      future.packages = future_packages,
      future.globals = future_globals
    )
  } else {
    lapply(X, FUN, ...)
  }
}

# ---- benchmark metrics -----------------------------------------------------------
# Tied scores are treated as one block, so the result never depends on row
# order. Without ties both functions compute exactly what the earlier versions
# did (same arithmetic, so the same numbers to the last digit).

# Average precision: the mean, over positives, of the precision at the point
# where that positive is reached. Every member of a tied block is reached at
# the end of the block (the step-wise definition used by scikit-learn).
average_precision_tied <- function(score, is_positive) {
  ok <- !is.na(score)
  score <- score[ok]
  is_positive <- as.logical(is_positive[ok])
  if (sum(is_positive) == 0) return(NA_real_)
  ord <- order(score, decreasing = TRUE)
  s <- score[ord]
  y <- is_positive[ord]
  prec <- cumsum(y) / seq_along(y)
  block <- cumsum(c(TRUE, s[-1] != s[-length(s)]))
  block_end <- !duplicated(block, fromLast = TRUE)
  prec <- prec[block_end][block]
  mean(prec[y])
}

# ---- primary and exploratory rankings ------------------------------------------

qualify_primary_ranking <- function(scored, null_results, cutoff, full_family_test = TRUE,
                                    require_null = FALSE) {
  # The primary ranking is the coverage ranking: every scored miRNA in
  # integrated-score order. The matched-target null is attached as annotation
  # columns (z, P, FDR, pass flag) and does not remove anyone, unless
  # require_null = TRUE, which keeps only miRNAs at or below the FDR cutoff.
  # Preserve the original integrated-score order when assigning primary ranks.
  exploratory <- dplyr::arrange(scored, rank, mirna_key)
  if (is.null(null_results)) {
    null_results <- tibble::tibble(
      mirna_key = character(), null_z = numeric(), empirical_p_right = numeric(),
      empirical_fdr_right = numeric(), null_note = character()
    )
  }
  exploratory <- exploratory %>%
    dplyr::left_join(
      dplyr::select(null_results, mirna_key, specificity_z = null_z,
                    specificity_p = empirical_p_right,
                    specificity_q = empirical_fdr_right,
                    matched_target_null_note = null_note),
      by = "mirna_key", relationship = "one-to-one"
    ) %>%
    dplyr::mutate(
      exploratory_rank = rank,
      is_program_specific = dplyr::if_else(
        is.finite(specificity_q),
        specificity_q <= cutoff, NA
      ),
      in_primary_ranking = if (isTRUE(require_null)) {
        full_family_test & dplyr::coalesce(is_program_specific, FALSE)
      } else {
        TRUE
      }
    )
  primary <- exploratory %>%
    dplyr::filter(in_primary_ranking) %>%
    dplyr::mutate(rank = dplyr::row_number())
  basis <- if (!isTRUE(require_null)) {
    if (nrow(exploratory) == 0L) "no_scored_mirnas" else "coverage_ranking_null_annotated"
  } else if (nrow(primary) > 0L) {
    "null_fdr_qualified"
  } else if (nrow(exploratory) == 0L) {
    "no_scored_mirnas"
  } else if (all(is.na(exploratory$is_program_specific))) {
    "null_fdr_unavailable"
  } else if (!full_family_test) {
    "exploratory_top_n_null"
  } else {
    "no_null_fdr_qualified"
  }
  n_passing <- if (basis == "null_fdr_unavailable") {
    NA_integer_
  } else {
    sum(exploratory$is_program_specific, na.rm = TRUE)
  }
  list(primary = primary, exploratory = exploratory, basis = basis, n_passing = n_passing)
}

primary_quick_review <- function(ranking, top_n) {
  ranking %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::select(
      rank, exploratory_rank, mirna, candidate_class, integrated_priority_score,
      specificity_q, is_program_specific,
      program_opposition_score_0_1, mirna_loss_score_0_1,
      expression_status, mirna_log2FC_group_b_vs_group_a, mirna_padj,
      n_active_pathway_targets, n_leading_edge_targets, n_cancer_pathways_hit,
      top_targeted_pathways,
      dplyr::any_of(c("resource_dependency_flag", "worst_observed_subset_rank",
                      "worst_observed_rank_subsets", "n_subsets_absent", "absent_subsets"))
    )
}

# ---- plotting -----------------------------------------------------------------

# Shared publication theme for every ggplot figure in the pipeline.
#
# theme_bw() draws axis text in grey30 and sizes it at 0.8 x base_size, which
# makes the labels a reader needs (gene, pathway and miRNA names) the smallest
# and faintest element on the panel while the title, which carries no data, is
# the largest. This theme inverts that: labels are set near the axis-title size
# and drawn in FIG_LABEL_COLOUR (black), and ticks and the panel border are
# darkened to match so heavier text does not sit on hairlines.
#
# label_face is "bold" only for axes whose labels are gene symbols - short
# tokens that gain from the extra weight. Pathway, program and miRNA names stay
# plain: at 13 pt a bold multi-word name crowds its neighbours without becoming
# easier to read. face_axis says which axis carries those categories.
pub_theme <- function(base_size  = NULL,
                      label_size = NULL,
                      label_face = c("plain", "bold"),
                      face_axis  = c("y", "x", "both", "none"),
                      title_size = NULL,
                      legend_size = NULL,
                      ink        = NULL) {
  label_face <- match.arg(label_face)
  face_axis  <- match.arg(face_axis)

  # An explicit argument wins; otherwise take the run setting; otherwise the
  # fallback, so the theme still works when a test or a vignette sources the
  # helpers without having run the settings module first. (base R's %||%
  # arrived in 4.4.0 and this has to work on older installs.)
  .fig_opt <- function(value, setting, fallback) {
    if (!is.null(value)) return(value)
    get0(setting, ifnotfound = fallback)
  }
  base_size   <- .fig_opt(base_size,   "FIG_LABEL_SIZE",   13)
  label_size  <- .fig_opt(label_size,  "FIG_LABEL_SIZE",   13)
  title_size  <- .fig_opt(title_size,  "FIG_TITLE_SIZE",   14)
  legend_size <- .fig_opt(legend_size, "FIG_LEGEND_SIZE",  11)
  ink         <- .fig_opt(ink,         "FIG_LABEL_COLOUR", "black")

  face_x <- if (label_face == "bold" && face_axis %in% c("x", "both")) "bold" else "plain"
  face_y <- if (label_face == "bold" && face_axis %in% c("y", "both")) "bold" else "plain"

  theme_bw(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = title_size, colour = ink),
      plot.subtitle    = element_text(size = legend_size, colour = "grey20"),
      plot.caption     = element_text(size = legend_size - 2, colour = "grey20"),
      axis.title       = element_text(face = "bold", size = label_size, colour = ink),
      axis.text        = element_text(size = label_size, colour = ink),
      axis.text.x      = element_text(size = label_size, colour = ink, face = face_x),
      axis.text.y      = element_text(size = label_size, colour = ink, face = face_y),
      axis.ticks       = element_line(colour = ink, linewidth = 0.4),
      panel.border     = element_rect(colour = ink, linewidth = 0.7, fill = NA),
      panel.grid.minor = element_blank(),
      legend.text      = element_text(size = legend_size, colour = ink),
      legend.title     = element_text(face = "bold", size = legend_size + 1, colour = ink),
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      strip.text       = element_text(face = "bold", size = legend_size + 1, colour = ink)
    )
}

# pheatmap has no fontface argument for row labels, so bolding gene symbols
# means handing it plotmath expressions instead of plain strings. bquote()
# substitutes each symbol as a quoted literal, so hyphens and digits inside a
# name are safe. If plotmath rejects anything, the plain character vector is
# returned and the heatmap still renders - a label that is not bold is a far
# better outcome than a run that dies in the figure stage.
bold_heatmap_labels <- function(x) {
  x <- as.character(x)
  out <- tryCatch(
    as.expression(lapply(x, function(lab) bquote(bold(.(lab))))),
    error = function(e) {
      message("   note: could not bold heatmap labels (", conditionMessage(e),
              "); using plain text")
      NULL
    }
  )
  if (is.null(out) || length(out) != length(x)) x else out
}

