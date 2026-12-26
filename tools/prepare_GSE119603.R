#!/usr/bin/env Rscript
# Rebuild the two PROMISE-miR input assays from the GSE119603 deposited counts.
# Usage: Rscript tools/prepare_GSE119603.R <raw_directory> <new_data_directory>

read_series_samples <- function(path) {
  input <- gzfile(path, "rt")
  on.exit(close(input))
  lines <- readLines(input)

  read_field_values <- function(record) {
    fields <- strsplit(record, "\t", fixed = TRUE)[[1L]][-1L]
    sub('^"(.*)"$', "\\1", fields)
  }
  series_field <- function(name) {
    records <- lines[startsWith(lines, paste0(name, "\t"))]
    if (length(records) != 1L) stop("Expected one GEO metadata field: ", name)
    read_field_values(records)
  }

  if (!identical(series_field("!Series_geo_accession"), "GSE119603")) {
    stop("Series matrix is not GSE119603.")
  }

  biosample <- c(paste0("HCT116_", 1:3), paste0("HCT116oxR_", 1:3))
  expected <- data.frame(
    count_matrix_source_column = rep(biosample, 2L),
    assay = rep(c("total_RNA", "miRNA"), each = 6L),
    sample = paste0("GSM", 3378720:3378731),
    group = rep(rep(c("parental", "resistant"), each = 3L), 2L),
    biological_sample_id = rep(biosample, 2L),
    biological_replicate = rep(1:3, 4L),
    cell_line = "HCT116",
    cell_subline = rep(rep(c("HCT116", "HCT116oxR"), each = 3L), 2L),
    stringsAsFactors = FALSE
  )
  titles <- paste0(expected$count_matrix_source_column,
                   rep(c("_total RNA", "_miRNA"), each = 6L))
  submitted_ids <- series_field("!Sample_geo_accession")
  submitted_titles <- series_field("!Sample_title")
  indices <- match(expected$sample, submitted_ids)
  if (anyDuplicated(submitted_ids) || anyNA(indices) ||
      length(submitted_ids) != nrow(expected) ||
      length(submitted_titles) != nrow(expected) ||
      !identical(submitted_titles[indices], titles)) {
    stop("The GEO sample IDs and titles disagree with the GSE119603 crosswalk.")
  }
  phenotype_record <- lines[startsWith(lines, '!Sample_characteristics_ch1\t"phenotype: ')]
  expected_phenotypes <- ifelse(expected$group == "parental", "phenotype: parental control",
                                "phenotype: oxaliplatin resistance")
  if (length(phenotype_record) != 1L ||
      !identical(read_field_values(phenotype_record)[indices], expected_phenotypes)) {
    stop("The GEO phenotypes disagree with the GSE119603 crosswalk.")
  }
  expected$geo_title <- submitted_titles[indices]
  expected
}

read_count_assay <- function(path, feature_header, samples) {
  input <- gzfile(path, "rt")
  on.exit(close(input))
  table <- utils::read.delim(input, check.names = FALSE, fill = FALSE,
                            quote = "", comment.char = "", na.strings = NULL,
                            colClasses = c("character", rep("numeric", nrow(samples))))
  headers <- names(table)[-1L]
  if (names(table)[1L] != feature_header || anyDuplicated(names(table)) ||
      !setequal(headers, samples$count_matrix_source_column)) {
    stop("Unexpected feature or sample column names in ", basename(path))
  }
  samples <- samples[match(headers, samples$count_matrix_source_column), , drop = FALSE]
  identifiers <- table[[1L]]
  counts <- as.matrix(table[, headers, drop = FALSE])
  if (anyNA(identifiers) || any(!nzchar(trimws(identifiers))) ||
      any(!is.finite(counts) | counts < 0 | counts != floor(counts))) {
    stop("Missing feature labels or invalid raw counts in ", basename(path))
  }
  colnames(counts) <- samples$sample
  list(ids = identifiers, counts = counts, samples = samples)
}

prepare_count_assay <- function(raw, assay) {
  clean <- trimws(raw$ids)
  if (assay == "total_RNA") clean <- toupper(clean)
  nonzero <- rowSums(raw$counts) > 0
  if (!any(nonzero)) stop("No nonzero-count features in ", assay)
  counts <- rowsum(raw$counts[nonzero, , drop = FALSE], clean[nonzero], reorder = FALSE)
  counts <- counts[order(rownames(counts), method = "radix"), , drop = FALSE]
  stopifnot(identical(unname(colSums(counts)), unname(colSums(raw$counts))))

  audit <- data.frame(
    source_row = seq_along(clean),
    original_identifier = raw$ids,
    analysis_identifier = clean,
    row_total = rowSums(raw$counts),
    inclusion = ifelse(nonzero, "included", "excluded_all_zero"),
    output_row = ifelse(nonzero, match(clean, rownames(counts)), NA_integer_),
    stringsAsFactors = FALSE
  )
  duplicate_sizes <- table(clean[nonzero])
  audit$rows_summed <- ifelse(nonzero, as.integer(duplicate_sizes[clean]), 0L)

  first_header <- if (assay == "total_RNA") "gene" else "mirna"
  prepared <- data.frame(rownames(counts), counts, row.names = NULL, check.names = FALSE)
  names(prepared)[1L] <- first_header
  list(counts = prepared, samples = raw$samples, audit = audit)
}

annotate_gene_identifiers <- function(audit, db) {
  # This snapshot informs review. Unknown aliases and dotted labels stay
  # intact because the original quantification annotation is unavailable.
  symbols <- AnnotationDbi::keys(db, keytype = "SYMBOL")
  inputs <- unique(audit$original_identifier)
  inputs <- trimws(inputs)
  aliases <- intersect(inputs, AnnotationDbi::keys(db, keytype = "ALIAS"))
  if (length(aliases)) {
    pairs <- suppressMessages(AnnotationDbi::select(
      db, keys = aliases, keytype = "ALIAS", columns = "SYMBOL"
    ))
    candidates <- split(pairs$SYMBOL[!is.na(pairs$SYMBOL)],
                        pairs$ALIAS[!is.na(pairs$SYMBOL)])
  } else {
    candidates <- list()
  }
  labels <- trimws(audit$original_identifier)
  known <- labels %in% symbols
  hits <- lapply(candidates, function(values) sort(unique(values), method = "radix"))
  hit_count <- lengths(hits[labels])
  audit$annotation_status <- ifelse(
    known, "exact_symbol",
    ifelse(hit_count == 1L, "exact_alias_unique",
           ifelse(hit_count > 1L, "exact_alias_ambiguous", "unresolved"))
  )
  audit$annotation_candidates <- vapply(
    hits[labels], paste, collapse = ";", FUN.VALUE = character(1L)
  )
  audit$annotation_candidates[known] <- labels[known]
  audit
}

prepare_gse119603 <- function(raw_directory, output_directory) {
  input_names <- c("GSE119603_series_matrix.txt.gz", "GSE119603_all.counts.txt.gz",
                   "GSE119603_All.miRNA.Counts.txt.gz")
  paths <- file.path(raw_directory, input_names)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing original GEO input: ", paste(missing, collapse = ", "))
  if (file.exists(output_directory)) {
    stop("Choose a new data directory. Output already exists: ", output_directory)
  }

  crosswalk <- read_series_samples(paths[1L])
  mrna <- read_count_assay(paths[2L], "GeneID", crosswalk[crosswalk$assay == "total_RNA", ])
  mirna <- read_count_assay(paths[3L], "miRNAName", crosswalk[crosswalk$assay == "miRNA", ])
  mrna <- prepare_count_assay(mrna, "total_RNA")
  mirna <- prepare_count_assay(mirna, "miRNA")
  db <- org.Hs.eg.db::org.Hs.eg.db
  mrna$audit <- annotate_gene_identifiers(mrna$audit, db)
  annotation_version <- unname(getNamespaceVersion("org.Hs.eg.db"))
  if (!identical(annotation_version, "3.20.0")) {
    warning("Gene annotation audit uses org.Hs.eg.db ", annotation_version,
            " rather than the release snapshot 3.20.0.")
  }

  source_manifest <- data.frame(
    file = input_names,
    bytes = file.info(paths)$size,
    sha256 = vapply(paths, function(path) {
      bytes <- readBin(path, "raw", n = file.info(path)$size)
      digest::digest(bytes, algo = "sha256", serialize = FALSE)
    }, character(1L), USE.NAMES = FALSE),
    source_url = c(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119603/matrix/GSE119603_series_matrix.txt.gz",
      paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119603/suppl/", input_names[-1L])
    )
  )
  summary <- data.frame(
    assay = c("total_RNA", "miRNA"),
    source_rows = c(nrow(mrna$audit), nrow(mirna$audit)),
    excluded_all_zero = c(sum(mrna$audit$row_total == 0), sum(mirna$audit$row_total == 0)),
    retained_features = c(nrow(mrna$counts), nrow(mirna$counts)),
    read_count_preserved = TRUE
  )
  summary$rows_collapsed <- summary$source_rows - summary$excluded_all_zero -
    summary$retained_features
  annotation <- rbind(data.frame(name = "org.Hs.eg.db_package_version",
                                 value = annotation_version),
                      AnnotationDbi::metadata(db))

  dir.create(dirname(output_directory), recursive = TRUE, showWarnings = FALSE)
  output_parent <- normalizePath(dirname(output_directory), winslash = "/", mustWork = TRUE)
  staging <- tempfile(".GSE119603-data-", tmpdir = output_parent)
  if (!dir.create(staging)) stop("Cannot create staging directory beside ", output_directory)
  staging <- normalizePath(staging, winslash = "/", mustWork = TRUE)
  stopifnot(identical(dirname(staging), output_parent))
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  outputs <- list(
    "count_matrix.csv" = mrna$counts,
    "sample_metadata.csv" = mrna$samples,
    "mirna_count_matrix.csv" = mirna$counts,
    "mirna_sample_metadata.csv" = mirna$samples,
    "sample_accession_crosswalk.csv" = crosswalk,
    "gene_identifier_audit.csv" = mrna$audit,
    "mirna_identifier_audit.csv" = mirna$audit,
    "input_preparation_summary.csv" = summary,
    "source_manifest.csv" = source_manifest,
    "annotation_snapshot.csv" = annotation
  )
  for (name in names(outputs)) {
    utils::write.csv(outputs[[name]], file.path(staging, name), row.names = FALSE, na = "")
  }
  if (file.exists(output_directory) || !file.rename(staging, output_directory)) {
    stop("Unable to publish prepared data to a new directory: ", output_directory)
  }
  print(summary, row.names = FALSE)
  invisible(summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop("Usage: Rscript tools/prepare_GSE119603.R <raw_directory> <new_data_directory>")
  }
  prepare_gse119603(args[1L], args[2L])
}
