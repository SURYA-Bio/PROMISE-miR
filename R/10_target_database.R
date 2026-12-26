# Integrate miRTarBase assay records and miRDB predictions using the shared evidence model.
log_event("Section 1: target-evidence database setup started.")

# The cache is rebuilt when the input files (md5), any S0_* setting, the
# organism filter, or the RefSeq mapping source (org.Hs.eg.db version, or the
# custom map's md5) changes. TARGET_SPECIES belongs here because it decides
# which records enter the merged table: a cache built without it silently
# carries mmu-/rno- records that normalize_mirna_key() merges into human keys.
.s0_file_stamp <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) return("absent")
  unname(tools::md5sum(path))
}

.s0_cache_fingerprint <- paste(
  TARGET_DB_SCHEMA_VERSION,
  paste0("target_species=",
         if (length(TARGET_SPECIES) == 1 && !is.na(TARGET_SPECIES) && nzchar(TARGET_SPECIES))
           tolower(TARGET_SPECIES) else "all"),
  .s0_file_stamp(MIRTARBASE_FILE),
  .s0_file_stamp(MIRDB_FILE),
  paste(
    S0_MIRDB_HIGH_SCORE, S0_MIRDB_MED_SCORE, S0_MIRDB_MIN_SCORE,
    S0_WEIGHT_DIRECT, S0_WEIGHT_REPORTER, S0_WEIGHT_FUNCTIONAL, S0_WEIGHT_BINDING,
    S0_WEIGHT_MIRDB_HIGH, S0_WEIGHT_MIRDB_MODERATE, S0_WEIGHT_FALLBACK,
    S0_MIRDB_NUDGE_MULTIPLIER, S0_AGREEMENT_BONUS,
    S0_MIN_CONF_WEIGHT, S0_MAX_CONF_WEIGHT,
    sep = ","
  ),
  paste0("refseq_mapping=",
         if (requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
             requireNamespace("AnnotationDbi", quietly = TRUE)) {
           paste0("org.Hs.eg.db_", utils::packageVersion("org.Hs.eg.db"))
         } else if (!is.na(REFSEQ_MAP_FILE) && file.exists(REFSEQ_MAP_FILE)) {
           paste0("custom_map_", .s0_file_stamp(REFSEQ_MAP_FILE))
         } else "none"),
  sep = " | "
)

.s0_version_lines <- if (file.exists(MULTISOURCE_VERSION_FILE)) {
  trimws(readLines(MULTISOURCE_VERSION_FILE, warn = FALSE))
} else {
  character(0)
}
.s0_cache_version <- if (length(.s0_version_lines) >= 1L) .s0_version_lines[1] else NA_character_
.s0_cached_fingerprint <- if (length(.s0_version_lines) >= 2L) .s0_version_lines[2] else NA_character_

.s0_cache_is_current <-
  file.exists(MULTISOURCE_TARGET_FILE) &&
  file.exists(MULTISOURCE_AUDIT_FILE) &&
  identical(.s0_cache_version, TARGET_DB_SCHEMA_VERSION) &&
  identical(.s0_cached_fingerprint, .s0_cache_fingerprint)

if (file.exists(MULTISOURCE_TARGET_FILE) &&
    identical(.s0_cache_version, TARGET_DB_SCHEMA_VERSION) &&
    !identical(.s0_cached_fingerprint, .s0_cache_fingerprint)) {
  message(
    "Target-database inputs or settings have changed since the cache was built; ",
    "rebuilding it. (Cache file: ", MULTISOURCE_TARGET_FILE, ")"
  )
}

if (!.custom_target_input && !file.exists(MIRTARBASE_FILE) && !isTRUE(S0_FORCE_REBUILD)) {
  cached_parts <- strsplit(.s0_cached_fingerprint, " | ", fixed = TRUE)[[1]]
  current_parts <- strsplit(.s0_cache_fingerprint, " | ", fixed = TRUE)[[1]]
  .s0_cache_is_current <- identical(.s0_cache_version, TARGET_DB_SCHEMA_VERSION) &&
    file.exists(MULTISOURCE_TARGET_FILE) && file.exists(MULTISOURCE_AUDIT_FILE) &&
    length(cached_parts) == length(current_parts) &&
    identical(cached_parts[2], current_parts[2]) &&   # organism filter
    identical(cached_parts[5], current_parts[5])      # S0_* evidence weights
  if (!.s0_cache_is_current) {
    stop("The prebuilt target cache lacks the current assay schema or uses different evidence weights. Supply the original miRTarBase experiments to rebuild it, or provide an assay-aware --mirna-target-file.", call. = FALSE)
  }
}

if (.custom_target_input) {
  cat("Using custom miRNA target table:", MIRNA_TARGET_FILE, "\n")
} else if (!isTRUE(.s0_cache_is_current) || isTRUE(S0_FORCE_REBUILD)) {

  cat("============================================================\n")
  cat("SECTION 1 — Building multi-source miRNA target database\n")
  cat("============================================================\n\n")

  # This runs before the main package loader, so it installs/loads its own.
  # R.utils lets data.table read the gzipped miRDB file.
  .s0_cran_pkgs <- c("data.table", "dplyr", "stringr", "janitor", "readr", "tibble", "digest",
                     if (grepl("\\.gz$", MIRDB_FILE)) "R.utils")
  .s0_bioc_pkgs <- c("AnnotationDbi", "org.Hs.eg.db")

  .s0_missing_cran <- .s0_cran_pkgs[!vapply(.s0_cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  .s0_missing_bioc <- .s0_bioc_pkgs[!vapply(.s0_bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]

  if (length(c(.s0_missing_cran, .s0_missing_bioc)) > 0 &&
      !isTRUE(CLI$INSTALL_MISSING_PACKAGES)) {
    stop(
      "These packages are needed to build the target database but are not installed:\n  ",
      paste(c(.s0_missing_cran, .s0_missing_bioc), collapse = ", "),
      "\nInstall them yourself, or rerun with --install-missing-packages true."
    )
  }

  for (.pkg in .s0_missing_cran) install.packages(.pkg)

  # org.Hs.eg.db is needed here, to map miRDB's RefSeq IDs to gene symbols.
  if (length(.s0_missing_bioc) > 0) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(.s0_missing_bioc, ask = FALSE, update = FALSE)
  }
  suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(stringr)
    library(tibble)
    library(readr)
    library(janitor)
  })

  have_orgdb <- requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
                requireNamespace("AnnotationDbi", quietly = TRUE)

  .s0_have_mirdb_file <- file.exists(MIRDB_FILE)
  if (!.s0_have_mirdb_file) {
    warning(
      "miRDB file not found; Section 0 will build a miRTarBase-only target table. Expected file: ",
      MIRDB_FILE,
      immediate. = TRUE
    )
  }

  # ------ 0A. miRTarBase ----------------------------------------
  cat("[0A] Reading miRTarBase ...\n")
  if (!file.exists(MIRTARBASE_FILE))
    stop("miRTarBase file not found:\n  ", MIRTARBASE_FILE)

  .mtb_raw <- data.table::fread(MIRTARBASE_FILE) %>% as_tibble()
  colnames(.mtb_raw) <- janitor::make_clean_names(colnames(.mtb_raw))

  .mtb <- target_assay_rows(.mtb_raw, from_mirtarbase = TRUE) %>%
    dplyr::select(-mirdb_score, -custom_weight, -in_mirdb, -is_prediction_supported)
  cat("   miRTarBase pairs:", nrow(.mtb), "| curated site-specific:", sum(.mtb$is_site_specific),
      "| reporter:", sum(.mtb$is_reporter_supported),
      "| expression/protein:", sum(.mtb$is_expression_protein_supported),
      "| physical binding:", sum(.mtb$is_binding_supported), "\n\n")
  # miRDB is read once and used twice: for the RefSeq IDs to map (0B) and
  # for the predictions themselves (0C).
  .mirdb_raw <- if (.s0_have_mirdb_file) {
    data.table::fread(
      MIRDB_FILE, header = FALSE, sep = "\t",
      col.names = c("mirna_name", "refseq", "target_score"),
      colClasses = c("character", "character", "numeric")
    ) %>% as_tibble()
  }

  # ------ 0B. RefSeq -> symbol map for miRDB --------------------
  cat("[0B] Building RefSeq -> gene symbol map ...\n")
  .refseq_map <- NULL

  if (.s0_have_mirdb_file && have_orgdb) {
    cat("   Using org.Hs.eg.db ...\n")
    .mirdb_rs <- .mirdb_raw %>%
      filter(str_starts(tolower(mirna_name), "hsa-")) %>%
      pull(refseq) %>% unique() %>% sub("\\.\\d+$", "", .)

    .mapped <- suppressMessages(tryCatch(
      AnnotationDbi::select(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = .mirdb_rs, keytype = "REFSEQ", columns = "SYMBOL"
      ),
      error = function(e) { message("org.Hs.eg.db error: ", e$message); NULL }
    ))
    if (!is.null(.mapped) && nrow(.mapped) > 0) {
      .refseq_map <- .mapped %>% as_tibble() %>%
        filter(!is.na(SYMBOL)) %>%
        transmute(refseq = sub("\\.\\d+$", "", as.character(REFSEQ)),
                  gene_key = p3_clean_gene_symbol(SYMBOL)) %>%
        distinct(refseq, .keep_all = TRUE)
      cat("   Mapped", nrow(.refseq_map), "RefSeq IDs.\n")
    }

  } else if (.s0_have_mirdb_file && !is.na(REFSEQ_MAP_FILE) && file.exists(REFSEQ_MAP_FILE)) {
    cat("   Using REFSEQ_MAP_FILE ...\n")
    .m  <- readr::read_csv(REFSEQ_MAP_FILE, show_col_types = FALSE)
    .rc <- find_col(colnames(.m), c("refseq","refseq_accession","accession","nm"))
    .gc <- find_col(colnames(.m), c("gene_symbol","symbol","gene_key","gene"))
    if (!is.na(.rc) && !is.na(.gc)) {
      .refseq_map <- .m %>%
        transmute(refseq   = sub("\\.\\d+$", "", as.character(.data[[.rc]])),
                  gene_key = p3_clean_gene_symbol(.data[[.gc]])) %>%
        filter(!is.na(gene_key), gene_key != "") %>%
        distinct(refseq, .keep_all = TRUE)
      cat("   Loaded", nrow(.refseq_map), "mappings.\n")
    }
  }

  if (!.s0_have_mirdb_file) {
    message(
      "\n  WARNING: miRDB input file is absent. Continuing with miRTarBase-only targets.\n",
      "  Add miRDB_v6.0_prediction_result.txt.gz at MIRDB_FILE and rerun with --force-target-rebuild true to include miRDB later.\n"
    )
  } else if (is.null(.refseq_map)) {
    message(
      "\n  WARNING: No RefSeq->symbol map available. miRDB will be SKIPPED.\n",
      "  To include it: BiocManager::install(c('org.Hs.eg.db','AnnotationDbi'))\n",
      "  or set REFSEQ_MAP_FILE to a two-column CSV (refseq, gene_symbol).\n"
    )
  }
  cat("\n")

  # ------ 0C. miRDB --------------------------------------------
  cat("[0C] Reading miRDB v6.0 ...\n")

  if (!.s0_have_mirdb_file) {
    cat("   miRDB file missing — skipping miRDB and using miRTarBase-only target table.\n")
    .mirdb <- tibble::tibble(
      mirna_key   = character(),
      gene_key    = character(),
      mirna       = character(),
      in_mirdb    = logical(),
      mirdb_score = numeric()
    )
  } else {
    .mirdb_hsa <- .mirdb_raw %>%
      filter(str_starts(tolower(mirna_name), "hsa-")) %>%
      mutate(target_score = suppressWarnings(as.numeric(target_score)),
             refseq = sub("\\.\\d+$", "", as.character(refseq))) %>%
      filter(!is.na(target_score), target_score >= S0_MIRDB_MIN_SCORE)

    cat("   Human pairs (score >=", S0_MIRDB_MIN_SCORE, "):", nrow(.mirdb_hsa), "\n")

    if (is.null(.refseq_map)) {
      .mirdb <- tibble::tibble(
        mirna_key   = character(),
        gene_key    = character(),
        mirna       = character(),
        in_mirdb    = logical(),
        mirdb_score = numeric()
      )
      cat("   RefSeq mapping unavailable — miRDB skipped.\n")
    } else {
      .mirdb <- .mirdb_hsa %>%
        inner_join(.refseq_map, by = "refseq") %>%
        filter(!is.na(gene_key), gene_key != "") %>%
        mutate(mirna     = pretty_mirna(mirna_name),
               mirna_key = normalize_mirna_key(mirna_name)) %>%
        group_by(mirna_key, gene_key) %>%
        summarise(mirna = dplyr::first(mirna), in_mirdb = TRUE,
                  mirdb_score = max(target_score, na.rm = TRUE), .groups = "drop")
      cat("   Mapped pairs:", nrow(.mirdb),
          "| unique miRNAs:", n_distinct(.mirdb$mirna_key), "\n")
    }
  }
  cat("\n")

  # ------ 0D. Merge + tier assignment --------------------------
  cat("[0D] Merging sources and assigning evidence tiers ...\n")

  .merged_tiered <- .mtb %>%
    dplyr::full_join(.mirdb, by = c("mirna_key", "gene_key"), relationship = "one-to-one") %>%
    dplyr::mutate(
      mirna = coalesce(mirna.x, mirna.y),
      dplyr::across(dplyr::all_of(c(target_assay_flags, "in_mirtarbase", "in_mirdb")),
                    ~ dplyr::coalesce(.x, FALSE)),
      is_prediction_supported = in_mirdb
    ) %>%
    dplyr::select(-mirna.x, -mirna.y) %>%
    weight_target_assays() %>%
    dplyr::arrange(mirna_key, dplyr::desc(target_weight), gene_key)

  dir.create(dirname(MULTISOURCE_TARGET_FILE), showWarnings = FALSE, recursive = TRUE)
  .main_out <- .merged_tiered %>%
    dplyr::select(mirna, mirna_key, gene_key, target_weight, support_type,
                  evidence_tier, evidence_tier_label, evidence_schema, n_sources,
                  in_mirtarbase, in_mirdb, mirdb_score,
                  dplyr::all_of(target_assay_flags), is_prediction_supported, is_unclassified,
                  is_direct_validated, is_functionally_supported, dplyr::all_of(target_provenance_fields)) %>%
    dplyr::mutate(target = gene_key)
  readr::write_csv(.main_out, MULTISOURCE_TARGET_FILE)
  readr::write_csv(.merged_tiered, MULTISOURCE_AUDIT_FILE)
  # Line 1 = schema, line 2 = input/settings fingerprint (see Section 0 above).
  writeLines(c(TARGET_DB_SCHEMA_VERSION, .s0_cache_fingerprint), MULTISOURCE_VERSION_FILE)

  cat("\n--- Section 0 evidence-tier composition ---\n")
  print(
    .merged_tiered %>%
      dplyr::count(evidence_tier, evidence_tier_label, name = "n_pairs") %>%
      dplyr::arrange(evidence_tier)
  )
  cat("\n  source counts: miRTarBase =", sum(.merged_tiered$in_mirtarbase),
      "| miRDB =", sum(.merged_tiered$in_mirdb), "\n")
  cat("  direct-validated pairs:", sum(.merged_tiered$is_direct_validated), "\n")

  cat("\n--- Section 0 complete ---\n")
  cat("Target DB schema     :", TARGET_DB_SCHEMA_VERSION, "\n")
  cat("Total pairs          :", nrow(.main_out), "\n")
  cat("Unique miRNAs        :", n_distinct(.main_out$mirna_key), "\n")
  cat("Unique target genes  :", n_distinct(.main_out$gene_key),  "\n")
  cat("Tier breakdown:\n")
  print(table(.main_out$evidence_tier))
  cat("Direct validated pairs:", sum(.main_out$is_direct_validated, na.rm = TRUE), "\n")
  cat("Output:", MULTISOURCE_TARGET_FILE, "\n\n")

  # Free the large source tables (all.names = TRUE: their names start with ".").
  rm(list = ls(all.names = TRUE,
               pattern = "^\\.(mtb|mirdb|merged|main_out|audit|refseq|mapped)"))
  gc(verbose = FALSE)

} else {
  cat("Section 0: merged target file already exists — skipping rebuild.\n")
  cat("  (Rerun with --force-target-rebuild true to regenerate)\n")
  cat("  File:", MULTISOURCE_TARGET_FILE, "\n")
  cat("  Schema:", .s0_cache_version, "\n\n")
}
