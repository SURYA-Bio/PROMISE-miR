# Assay evidence is classified before duplicate records or resources are merged.
TARGET_DB_SCHEMA_VERSION <- "v26_species_filtered"
target_assay_flags <- c("is_site_specific", "is_reporter_supported",
                        "is_expression_protein_supported", "is_binding_supported")
target_provenance_fields <- c("source_support", "source_experiments", "source_references",
                              "site_evidence_reference", "site_evidence_description")

target_column <- function(x, aliases, default = NA_character_) {
  hit <- intersect(aliases, names(x))
  if (length(hit)) return(x[[hit[1L]]])
  rep(default, nrow(x))
}

target_flag <- function(x, name) {
  value <- tolower(trimws(as.character(target_column(x, name))))
  if (any(!is.na(value) & !value %in% c("", "true", "false", "1", "0", "t", "f"))) {
    stop("Invalid logical value in target evidence column ", name, call. = FALSE)
  }
  value %in% c("true", "t", "1")
}

read_target_assays <- function(x, from_mirtarbase = FALSE) {
  support <- as.character(target_column(x, c("support_type", "support_type_for_mti",
                                             "evidence", "evidence_type", "support")))
  experiment <- as.character(target_column(x, c("experiments", "experiment", "experimental_method",
                                                "method", "assay")))
  # Older generated caches collapsed western, reporter and qPCR into the same
  # flag and weight. There is no way to recover their assays from their tiers.
  if (any(c("is_direct_validated", "evidence_tier", "tier") %in% names(x)) &&
      !any(!is.na(experiment) & nzchar(trimws(experiment))) &&
      !"is_site_specific" %in% names(x)) {
    stop("Legacy target database lacks assay-level provenance. Rebuild from the original experiments, or supply an assay-aware custom table.", call. = FALSE)
  }
  site <- target_flag(x, "is_site_specific")
  site_ref <- as.character(target_column(x, "site_evidence_reference"))
  site_desc <- as.character(target_column(x, "site_evidence_description"))
  if (any(site & (is.na(site_ref) | !nzchar(trimws(site_ref)) |
                  is.na(site_desc) | !nzchar(trimws(site_desc))))) {
    stop("Curated is_site_specific=TRUE requires site_evidence_reference and site_evidence_description documenting site-dependent regulation.", call. = FALSE)
  }

  # Classify the unique labels once. The CRC release includes both // within
  # a study label and semicolons across annotations, as well as single slashes.
  method <- ifelse(is.na(experiment) | !nzchar(trimws(experiment)), support, experiment)
  method[is.na(method)] <- ""
  unique_methods <- unique(method)
  tokens <- strsplit(toupper(trimws(unique_methods)), "[;/,]+", perl = TRUE)
  has_method <- function(pattern) {
    yes <- vapply(tokens, function(z) any(grepl(pattern, trimws(z), perl = TRUE)), logical(1))
    yes[match(method, unique_methods)]
  }
  reporter <- has_method(paste0("^(?:(?:WT|MUTANT|WILD.TYPE|SITE.MUTANT)\\s+)*(?:(?:LUCIFERASE|",
                                "GFP|YFP|LACZ|GLUC|GUS|B-GLOBIN)\\s+)?REPORTER(?: ASSAYS?)?$|",
                                "^(?:LUCIFERASE|GLUC|LACZ) ASSAYS?$|^PMIR-REPORT$|^3'LIFE$"))
  expression <- has_method(paste0("^(?:SEMI[- ]?)?(?:QRT|Q|RT)[- _]?PCR$|^REAL[- ]TIME (?:RT[- ]?)?PCR$|",
                                  "^(?:WESTERN(?: BLO(?:T(?:TING)?|G)?)?|(?:WETSERN|WESTREN|WSTERN|WEASTERN) BLOT|",
                                  "IMMUNOBLOT(?:TING)?|ELISA|QRTPCRWESTERN BLOT|NORTHERN BLOT|FLOW CYTOMETRY)$"))
  binding <- has_method(paste0("^(?:(?:PAR|HITS|I|ISO|E|AGO)[- ]?)?CLIP(?:[- ]SEQ)?$|^CLASH$|",
                               "^AGO(?:2)?[- ](?:RIP|IP)(?:[- ]SEQ)?$|^CLEAR[- ]CLIP$|^EMSA$"))
  # A weak/generic label alone does not specify an assay. Named binding methods
  # remain physical evidence even on records also labelled Functional MTI.
  # Targeted expression readouts require functional (or custom unlabeled)
  # support; array-wide abundance and generic immunoprecipitation remain unknown.
  sup <- toupper(trimws(ifelse(is.na(support), "", support)))
  weak <- grepl("(?:^|;)\\s*FUNCTIONAL MTI\\s*\\(WEAK\\)\\s*(?:;|$)", sup, perl = TRUE)
  strong <- grepl("(?:^|;)\\s*FUNCTIONAL MTI\\s*(?:;|$)", sup, perl = TRUE)
  negative <- grepl("(?:^|;)\\s*NON[- ]FUNCTIONAL MTI\\b", sup, perl = TRUE)
  positive_readout <- !negative & (!weak | strong)
  pred <- target_flag(x, "in_mirdb") | grepl("\\bMIRDB\\b", sup)
  tibble::tibble(
    is_site_specific = !negative & site,
    is_reporter_supported = !negative & (reporter | target_flag(x, "is_reporter_supported")),
    is_expression_protein_supported = positive_readout & (expression | target_flag(x, "is_expression_protein_supported")),
    is_binding_supported = !negative & (binding | target_flag(x, "is_binding_supported")),
    is_prediction_supported = pred | target_flag(x, "is_prediction_supported") |
      sup %in% c("PREDICTION", "PREDICTED", "COMPUTATIONAL PREDICTION"),
    in_mirtarbase = from_mirtarbase | target_flag(x, "in_mirtarbase") | grepl("MIRTARBASE", sup),
    in_mirdb = pred, source_support = support, source_experiments = experiment,
    source_references = as.character(target_column(x, c("pmid", "pubmed_id", "references_pmid",
                                                        "reference", "references"))),
    site_evidence_reference = site_ref, site_evidence_description = site_desc,
    exclude_negative = negative & !strong & !weak
  )
}

combine_target_provenance <- function(x) {
  kept <- sort(unique(x[!is.na(x) & nzchar(trimws(x))]))
  if (!length(kept)) return(NA_character_)
  paste(kept, collapse = " | ")
}

# Keep only the organism under study. Rows whose name carries no organism
# prefix are kept: user-supplied target tables are often bare ("miR-21-5p").
drop_offtarget_species <- function(x, mir_col, species = NULL) {
  if (is.null(species)) species <- get0("TARGET_SPECIES", ifnotfound = "hsa")
  if (length(species) != 1 || is.na(species) || !nzchar(species)) return(x)
  pre <- mirna_species_prefix(x[[mir_col]])
  drop <- !is.na(pre) & pre != tolower(species)
  if (any(drop)) {
    tab <- sort(table(pre[drop]), decreasing = TRUE)
    cat("   dropped", sum(drop), "record(s) from other organisms (",
        paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", "), ")\n")
  }
  x[!drop, , drop = FALSE]
}

target_assay_rows <- function(x, from_mirtarbase = FALSE) {
  mir <- find_col(names(x), c("mirna", "mirna_id", "mirna_name", "mature_mirna_id", "mi_rna",
                              "mirbase_id", "mirtarbase_mirna", "mir", "micro_rna", "mature_mirna"))
  gene <- find_col(names(x), c("gene_key", "target", "target_gene", "target_gene_symbol",
                               "gene_symbol", "symbol", "target_symbol", "gene"))
  if (anyNA(c(mir, gene))) stop("The target table requires miRNA and target gene columns.", call. = FALSE)
  x <- drop_offtarget_species(x, mir)
  keys <- tibble::tibble(mirna_key = normalize_mirna_key(x[[mir]]),
                         gene_key = p3_clean_gene_symbol(x[[gene]]), mirna = pretty_mirna(x[[mir]]),
                         source_species = mirna_species_prefix(x[[mir]]))
  raw <- dplyr::bind_cols(keys, read_target_assays(x, from_mirtarbase)) %>%
    dplyr::mutate(
      mirdb_score = suppressWarnings(as.numeric(target_column(x, "mirdb_score"))),
      custom_weight = suppressWarnings(as.numeric(target_column(x, c("target_weight", "weight",
                                      "confidence_weight", "score", "evidence_weight"))))
    ) %>%
    dplyr::filter(!exclude_negative | is_prediction_supported, !is.na(mirna_key), nzchar(mirna_key),
                  !is.na(gene_key), nzchar(gene_key)) %>%
    dplyr::select(-exclude_negative)
  aggregate_assay_records(raw)
}

# Keep the common, already-unique case vectorized for million-row resources.
aggregate_assay_records <- function(rows) {
  dup <- vctrs::vec_duplicate_detect(rows[c("mirna_key", "gene_key")])
  if (!any(dup)) return(rows)
  merged <- rows[dup, ] %>%
    dplyr::group_by(mirna_key, gene_key) %>%
    dplyr::summarise(
      mirna = dplyr::first(mirna),
      source_species = dplyr::first(source_species),
      dplyr::across(dplyr::all_of(c(target_assay_flags, "is_prediction_supported",
                                    "in_mirtarbase", "in_mirdb")), any),
      dplyr::across(dplyr::all_of(target_provenance_fields), combine_target_provenance),
      dplyr::across(dplyr::any_of(c("mirdb_score", "custom_weight")),
                    ~ if (any(is.finite(.x))) max(.x[is.finite(.x)]) else NA_real_),
      .groups = "drop"
    )
  dplyr::bind_rows(rows[!dup, ], merged)
}

weight_target_assays <- function(rows) {
  rows %>%
    dplyr::mutate(
      is_functionally_supported = is_site_specific | is_reporter_supported | is_expression_protein_supported,
      is_direct_validated = is_site_specific,
      has_experimental_assay = is_functionally_supported | is_binding_supported,
      is_unclassified = !has_experimental_assay & !is_prediction_supported,
      evidence_tier = dplyr::case_when(
        is_site_specific ~ 1L, is_reporter_supported ~ 2L, is_expression_protein_supported ~ 3L,
        is_binding_supported ~ 4L, is_prediction_supported & mirdb_score >= S0_MIRDB_HIGH_SCORE ~ 5L,
        is_prediction_supported & mirdb_score >= S0_MIRDB_MED_SCORE ~ 6L,
        is_prediction_supported ~ 7L, TRUE ~ 8L),
      evidence_tier_label = c("curated_site_specific", "reporter_site_unverified", "expression_or_protein",
                              "physical_binding", "prediction_high", "prediction_moderate",
                              "prediction_other", "unclassified")[evidence_tier],
      base_weight = c(S0_WEIGHT_DIRECT, S0_WEIGHT_REPORTER, S0_WEIGHT_FUNCTIONAL, S0_WEIGHT_BINDING,
                      S0_WEIGHT_MIRDB_HIGH, S0_WEIGHT_MIRDB_MODERATE, S0_WEIGHT_MIRDB_MODERATE,
                      S0_WEIGHT_FALLBACK)[evidence_tier],
      score_nudge = dplyr::if_else(!has_experimental_assay & in_mirdb & is.finite(mirdb_score),
                                   (pmax(0, (mirdb_score - 50) / 50) - 0.5) * S0_MIRDB_NUDGE_MULTIPLIER, 0),
      agreement_bonus = dplyr::if_else(has_experimental_assay & in_mirtarbase & in_mirdb, S0_AGREEMENT_BONUS, 0),
      target_weight = round(pmin(S0_MAX_CONF_WEIGHT, pmax(S0_MIN_CONF_WEIGHT,
                                   base_weight + score_nudge + agreement_bonus)), 4),
      support_type = evidence_tier_label,
      n_sources = as.integer(in_mirtarbase) + as.integer(in_mirdb),
      evidence_schema = TARGET_DB_SCHEMA_VERSION
    )
}

read_scoring_target_pairs <- function(x, from_mirtarbase = FALSE) {
  if ("evidence_schema" %in% names(x)) {
    required <- c("mirna", "mirna_key", "gene_key", "mirdb_score", target_assay_flags,
                  "is_prediction_supported", "in_mirdb", "in_mirtarbase", target_provenance_fields)
    if (any(is.na(x$evidence_schema) | x$evidence_schema != TARGET_DB_SCHEMA_VERSION) ||
        !all(required %in% names(x))) {
      stop("Incompatible target evidence schema. Rebuild the target cache from original assay records.", call. = FALSE)
    }
    rows <- x[, required]
    for (flag in c(target_assay_flags, "is_prediction_supported", "in_mirdb", "in_mirtarbase")) {
      rows[[flag]] <- target_flag(rows, flag)
    }
    rows$mirdb_score <- suppressWarnings(as.numeric(rows$mirdb_score))
    if (any(rows$is_site_specific &
            (is.na(rows$site_evidence_reference) | !nzchar(trimws(rows$site_evidence_reference)) |
             is.na(rows$site_evidence_description) | !nzchar(trimws(rows$site_evidence_description))))) {
      stop("Site-specific target evidence requires a reference and a description in the cache.", call. = FALSE)
    }
    rows$mirna_key <- normalize_mirna_key(rows$mirna)
    rows$gene_key <- p3_clean_gene_symbol(rows$gene_key)
    rows <- dplyr::filter(rows, !is.na(mirna_key), nzchar(mirna_key), !is.na(gene_key), nzchar(gene_key))
    rows <- aggregate_assay_records(rows)
  } else {
    rows <- target_assay_rows(x, from_mirtarbase)
  }

  scored <- weight_target_assays(rows)
  # Custom input weights remain a quantitative user choice. A large weight
  # never creates a positive assay flag or qualifies as a site-specific target.
  if (!from_mirtarbase && "custom_weight" %in% names(scored)) {
    scored$weight_origin <- ifelse(is.finite(scored$custom_weight), "custom_input", "assay_model")
    scored$target_weight <- dplyr::coalesce(scored$custom_weight, scored$target_weight)
  } else {
    scored$weight_origin <- "assay_model"
  }
  scored %>%
    dplyr::filter(is.finite(target_weight), target_weight > 0) %>%
    dplyr::mutate(target = gene_key, in_targetscan = FALSE,
                  is_validated = is_functionally_supported, is_strong_validated = is_site_specific,
                  is_weak = !is_validated & (is_binding_supported | target_weight <= CLI$WEAK_TARGET_WEIGHT_CUTOFF),
                  conf_weight = pmin(target_weight, 2)) %>%
    dplyr::select(-dplyr::any_of(c("custom_weight", "gene_key"))) %>%
    dplyr::arrange(mirna_key, target)
}
