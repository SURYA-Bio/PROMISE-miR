# Validated literature input and shared recovery calculations.

read_benchmark_table <- function(path) {
  extension <- tolower(tools::file_ext(path))
  if (extension %in% c("csv", "tsv", "tab")) {
    delimiter <- if (extension == "csv") "," else "\t"
    parsed <- suppressWarnings(readr::read_delim(
      path, delim = delimiter, col_types = readr::cols(.default = readr::col_character()),
      name_repair = "check_unique", trim_ws = TRUE, progress = FALSE, lazy = FALSE
    ))
    problems <- readr::problems(parsed)
    if (nrow(problems)) {
      first <- problems[1L, ]
      stop("Malformed benchmark file ", path, " at line ", first$row,
           ". Expected ", first$expected, ", found ", first$actual, ".", call. = FALSE)
    }
    return(as.data.frame(parsed))
  }

  # Preserve the workbook and legacy text formats accepted by the general
  # importer, but never allow a parser warning to return a partial catalogue.
  withCallingHandlers(
    read_table_any(path),
    warning = function(w) {
      stop("Could not read complete benchmark file ", path, ": ",
           conditionMessage(w), call. = FALSE)
    }
  )
}

prepare_benchmark_input <- function(path, context_regex, drug_regex) {
  raw <- janitor::clean_names(read_benchmark_table(path))
  name_col <- find_col(names(raw), c("mirna", "mirna_name", "name", "microrna", "mir"))
  if (is.na(name_col)) {
    stop("Could not find a miRNA name column in ", path, ".", call. = FALSE)
  }
  optional_text <- function(aliases) {
    column <- find_col(names(raw), aliases)
    if (is.na(column)) return(rep(NA_character_, nrow(raw)))
    trimws(as.character(raw[[column]]))
  }
  evidence <- data.frame(
    mirna = trimws(as.character(raw[[name_col]])),
    direction = tolower(optional_text("direction")),
    cancer_type = optional_text(c("cancer_type", "cancer", "tumour_type")),
    drug_context = optional_text(c("drug_context", "drug", "treatment")),
    stringsAsFactors = FALSE
  )
  evidence$mirna_key <- normalize_mirna_key(evidence$mirna)
  bad_key <- which(is.na(evidence$mirna_key) | !nzchar(evidence$mirna_key))
  if (length(bad_key)) {
    stop("Missing miRNA identifier at data row ", bad_key[1L], " in ", path, ".", call. = FALSE)
  }
  bad_direction <- which(
    !is.na(evidence$direction) & nzchar(evidence$direction) &
      !evidence$direction %in% c("restore", "inhibit", "context_dependent")
  )
  if (length(bad_direction)) {
    stop("Unknown benchmark direction at data row ", bad_direction[1L], " in ", path,
         ". Use restore, inhibit, context_dependent, or a missing value.", call. = FALSE)
  }

  pattern_match <- function(text, pattern, flag) {
    if (is.na(pattern)) return(rep(FALSE, length(text)))
    regex <- stringr::regex(pattern, ignore_case = TRUE)
    tryCatch({
      stringr::str_detect("", regex)
      !is.na(text) & stringr::str_detect(text, regex)
    }, error = function(e) {
      stop("Invalid --", flag, ": ", conditionMessage(e), call. = FALSE)
    })
  }
  context_match <- pattern_match(evidence$cancer_type, context_regex, "benchmark-context-regex")
  drug_match <- if (is.na(drug_regex)) rep(TRUE, nrow(evidence)) else
    pattern_match(evidence$drug_context, drug_regex, "benchmark-drug-regex")

  # Resolve contradictory perturbation directions separately within each
  # evidence scope. A result in another drug/model cannot veto this scope.
  within_scope <- function(rows) {
    keys <- evidence$mirna_key[rows]
    direction <- evidence$direction[rows]
    restore <- unique(keys[which(direction == "restore")])
    inhibit <- unique(keys[which(direction == "inhibit")])
    ambiguous <- unique(keys[which(direction == "context_dependent")])
    conflicts <- union(intersect(restore, inhibit), ambiguous)
    list(positives = setdiff(restore, conflicts), conflicts = conflicts)
  }
  scoped <- lapply(
    list(restore_context_drug = context_match & drug_match,
         restore_context = context_match,
         restore_any_context = rep(TRUE, nrow(evidence))),
    within_scope
  )
  list(
    evidence = evidence,
    sets = lapply(scoped, `[[`, "positives"),
    conflicts = lapply(scoped, `[[`, "conflicts")
  )
}

# Expected recall with random ordering within a boundary tie. The denominator
# includes all curated positives in the scope, including unscorable names.
benchmark_recall_at_k <- function(score, is_positive, k, n_curated) {
  usable <- is.finite(score) & !is.na(is_positive)
  score <- score[usable]
  is_positive <- is_positive[usable]
  if (n_curated == 0L || !length(score)) return(NA_real_)
  k <- min(k, length(score))
  if (k == 0L) return(0)
  boundary <- sort(score, decreasing = TRUE)[k]
  earlier <- score > boundary
  tied <- score == boundary
  recovered <- sum(is_positive[earlier]) +
    (k - sum(earlier)) * mean(is_positive[tied])
  recovered / n_curated
}

benchmark_stratified_indices <- function(is_positive) {
  positive <- which(is_positive)
  unlabelled <- which(!is_positive)
  draw <- function(rows) rows[sample.int(length(rows), length(rows), replace = TRUE)]
  c(draw(positive), draw(unlabelled))
}

benchmark_metric_available <- function(is_positive, min_total, min_positives) {
  length(is_positive) >= min_total &&
    sum(is_positive) >= min_positives && any(is_positive) && any(!is_positive)
}

benchmark_paired_bootstrap <- function(s1, s2, is_positive, metric, n_boot, ci_level,
                                       min_total, min_positives) {
  usable <- is.finite(s1) & is.finite(s2) & !is.na(is_positive)
  s1 <- s1[usable]
  s2 <- s2[usable]
  label <- is_positive[usable]
  if (!benchmark_metric_available(label, min_total, min_positives)) {
    return(rep(NA_real_, 3L))
  }
  observed <- metric(s1, label) - metric(s2, label)
  bootstrap <- replicate(n_boot, {
    rows <- benchmark_stratified_indices(label)
    metric(s1[rows], label[rows]) - metric(s2[rows], label[rows])
  })
  alpha <- (1 - ci_level) / 2
  c(observed, stats::quantile(bootstrap, c(alpha, 1 - alpha), names = FALSE))
}

benchmark_metric_interval <- function(score, label, metric, n_boot, ci_level) {
  bootstrap <- replicate(n_boot, {
    rows <- benchmark_stratified_indices(label)
    metric(score[rows], label[rows])
  })
  alpha <- (1 - ci_level) / 2
  stats::quantile(bootstrap, c(alpha, 1 - alpha), names = FALSE)
}

benchmark_recovery_summary <- function(score, candidate_key, curated_keys, k_values) {
  label <- candidate_key %in% curated_keys
  usable <- is.finite(score)
  recall <- vapply(k_values, function(k) {
    benchmark_recall_at_k(score, label, k, length(curated_keys))
  }, numeric(1L))
  tibble::tibble(
    n_curated_positives = length(curated_keys),
    n_positives = sum(label & usable),
    n_scored_candidates = sum(usable),
    !!!stats::setNames(as.list(recall), paste0("curated_recall_at_", k_values))
  )
}
