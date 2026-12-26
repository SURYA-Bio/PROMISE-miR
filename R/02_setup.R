# =============================================================================
# Command-line parsing, validation, run logging and the run plan.
# Base R only: nothing here needs a package to be installed.
# =============================================================================

# --args-file <file> is replaced by the options in that file: one option per
# line, blank lines and lines starting with # ignored. Options given on the
# command line after it override the file.
.promise_expand_args_file <- function(args) {
  at <- which(args == "--args-file" | startsWith(args, "--args-file="))
  if (!length(at)) return(args)
  if (length(at) > 1L) stop("--args-file can be given only once.", call. = FALSE)
  file <- if (args[at] == "--args-file") args[at + 1L] else sub("^--args-file=", "", args[at])
  if (is.na(file) || !file.exists(file)) stop("--args-file not found: ", file, call. = FALSE)
  lines <- trimws(readLines(file, warn = FALSE, encoding = "UTF-8"))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  drop <- if (args[at] == "--args-file") c(at, at + 1L) else at
  rest <- args[-drop]
  # Later options win: remove file options that the command line repeats.
  flag_of <- function(x) sub("=.*$", "", x)
  cli_flags <- flag_of(rest[startsWith(rest, "--")])
  lines <- lines[!flag_of(sub("[[:space:]].*$", "", lines)) %in% cli_flags]
  # Accept both "--flag=value" and "--flag value" on a line.
  lines <- unlist(lapply(lines, function(l) {
    if (grepl("^--[^=[:space:]]+[[:space:]]+", l)) {
      c(sub("[[:space:]].*$", "", l), trimws(sub("^--[^[:space:]]+[[:space:]]+", "", l)))
    } else l
  }), use.names = FALSE)
  c(lines, rest)
}

.promise_parse_raw_args <- function(args) {
  args <- .promise_expand_args_file(args)
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    token <- args[[i]]
    if (token %in% c("-h", "--help")) {
      out[["help"]] <- "true"
      i <- i + 1L
      next
    }
    if (!startsWith(token, "--")) {
      stop("Unexpected positional argument: ", token, ". Use --help for valid options.")
    }
    token <- substring(token, 3L)
    if (startsWith(token, "no-")) {
      key <- substring(token, 4L)
      value <- "false"
    } else if (grepl("=", token, fixed = TRUE)) {
      parts <- strsplit(token, "=", fixed = TRUE)[[1L]]
      key <- parts[[1L]]
      value <- paste(parts[-1L], collapse = "=")
    } else {
      key <- token
      if (i < length(args) && !startsWith(args[[i + 1L]], "--")) {
        value <- args[[i + 1L]]
        i <- i + 1L
      } else {
        value <- "true"
      }
    }
    if (nzchar(key) && !is.null(out[[key]])) stop("Argument supplied more than once: --", key)
    out[[key]] <- value
    i <- i + 1L
  }
  out
}

.promise_convert_cli_value <- function(value, type, flag) {
  fail <- function(msg) stop("Invalid value for --", flag, ": ", msg, call. = FALSE)
  if (type == "character") return(as.character(value))
  if (type == "nullable_character") {
    if (is.na(value) || tolower(trimws(value)) %in% c("na", "null", "none", "")) return(NA_character_)
    return(as.character(value))
  }
  if (type == "logical") {
    v <- tolower(trimws(as.character(value)))
    if (v %in% c("true", "t", "1", "yes", "y")) return(TRUE)
    if (v %in% c("false", "f", "0", "no", "n")) return(FALSE)
    fail("expected true/false")
  }
  if (type == "integer") {
    x <- suppressWarnings(as.integer(value)); if (length(x) != 1L || is.na(x)) fail("expected one integer")
    return(x)
  }
  if (type == "nullable_integer") {
    if (is.na(value) || tolower(trimws(value)) %in% c("na", "null", "none", "")) return(NA_integer_)
    x <- suppressWarnings(as.integer(value)); if (length(x) != 1L || is.na(x)) fail("expected one integer or NA")
    return(x)
  }
  if (type == "double") {
    x <- suppressWarnings(as.numeric(value)); if (length(x) != 1L || !is.finite(x)) fail("expected one finite number")
    return(x)
  }
  if (type == "character_csv") {
    x <- trimws(strsplit(as.character(value), ",", fixed = TRUE)[[1L]])
    return(x[nzchar(x)])
  }
  if (type == "integer_csv") {
    raw <- trimws(strsplit(as.character(value), ",", fixed = TRUE)[[1L]])
    x <- suppressWarnings(as.integer(raw)); if (length(x) == 0L || anyNA(x)) fail("expected comma-separated integers")
    return(x)
  }
  fail(paste0("unsupported parser type '", type, "'"))
}

.promise_resolve_cli <- function(spec, raw) {
  values <- list()
  valid_flags <- vapply(spec, `[[`, character(1L), "flag")
  unknown <- setdiff(names(raw), c(valid_flags, "help"))
  if (length(unknown) > 0L) stop("Unknown argument(s): --", paste(unknown, collapse = ", --"), ". Use --help.")
  for (name in names(spec)) {
    item <- spec[[name]]
    default <- if (is.function(item$default)) item$default(values) else item$default
    value <- if (!is.null(raw[[item$flag]])) {
      .promise_convert_cli_value(raw[[item$flag]], item$type, item$flag)
    } else default
    if (!is.null(item$choices) && !all(value %in% item$choices)) {
      stop("Invalid value for --", item$flag, ". Allowed: ", paste(item$choices, collapse = ", "), call. = FALSE)
    }
    values[[name]] <- value
  }
  values
}

.promise_format_default <- function(x) {
  if (length(x) == 0L) return("<empty>")
  if (length(x) > 1L) return(paste(x, collapse = ","))
  if (is.na(x)) return("NA")
  as.character(x)
}

.promise_essential_params <- c(
  "PROJECT_DIR", "DATASET_ID", "GROUP_A", "GROUP_B", "OBJECTIVE", "GROUP_COL", "SAMPLE_COL",
  "USE_MIRNA_DATA", "FDR_CUTOFF", "GSEA_FDR_CUTOFF", "TOP_N_CANDIDATES",
  "PROGRAM_RELEVANCE_FILTER"
)

.promise_print_help <- function(spec) {
  defaults <- .promise_resolve_cli(spec, list())
  print_one <- function(name) {
    item <- spec[[name]]
    cat(sprintf("  --%-38s %-16s default: %s\n      %s\n",
      item$flag, paste0("<", item$type, ">"),
      .promise_format_default(defaults[[name]]), item$help))
  }
  cat("PROMISE-miR command-line options\n\n")
  cat("Most people never need these: edit the START HERE block at the top of the\n")
  cat("script instead. Anything passed here overrides that block.\n\n")
  cat("ESSENTIAL — the settings every user should look at:\n\n")
  for (name in intersect(names(spec), .promise_essential_params)) print_one(name)
  cat("\nADVANCED — settings for scoring, inference and output:\n\n")
  for (name in setdiff(names(spec), .promise_essential_params)) print_one(name)
  cat("\n--args-file <file> reads options from a file, one per line; see config/ for the settings of the published runs.\n")
}

.promise_raw_cli <- .promise_parse_raw_args(commandArgs(trailingOnly = TRUE))
if (!is.null(.promise_raw_cli$help)) {
  .promise_print_help(.promise_cli_spec)
  quit(save = "no", status = 0L)
}
CLI <- .promise_resolve_cli(.promise_cli_spec, .promise_raw_cli)

# Make collation, timestamps, and random-number streams independent of the host.
# Sourcing this in an interactive session (RStudio "Source") changes TZ for the
# whole session, so the previous value is kept here and
# promise_restore_timezone() puts it back.
.PROMISE_ORIGINAL_TZ <- Sys.getenv("TZ", unset = NA_character_)
promise_restore_timezone <- function() {
  if (is.na(.PROMISE_ORIGINAL_TZ)) Sys.unsetenv("TZ") else
    Sys.setenv(TZ = .PROMISE_ORIGINAL_TZ)
  invisible(Sys.getenv("TZ", unset = NA_character_))
}
Sys.setenv(TZ = CLI$LOG_TIMEZONE)
try(Sys.setlocale("LC_COLLATE", "C"), silent = TRUE)
try(Sys.setlocale("LC_NUMERIC", "C"), silent = TRUE)
RNGkind(kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(CLI$GLOBAL_SEED)
options(stringsAsFactors = FALSE, warnPartialMatchDollar = TRUE,
        warnPartialMatchAttr = TRUE, warnPartialMatchArgs = TRUE)

# Absolute project and results folders, so a relative --project-dir works.
if (!is.na(CLI$PROJECT_DIR) && nzchar(CLI$PROJECT_DIR)) {
  CLI$PROJECT_DIR <- normalizePath(CLI$PROJECT_DIR, winslash = "/", mustWork = FALSE)
  CLI$RESULTS_DIR <- normalizePath(CLI$RESULTS_DIR, winslash = "/", mustWork = FALSE)
}

# From here on every setting is also a plain variable: FDR_CUTOFF == CLI$FDR_CUTOFF.
list2env(CLI, envir = globalenv())

# There is no default project folder on purpose - guessing one on someone
# else's machine just creates directories in the wrong place.
.project_dir_untouched <- grepl("YourName|yourname", PROJECT_DIR, fixed = FALSE)
if (length(PROJECT_DIR) != 1L || is.na(PROJECT_DIR) || !nzchar(trimws(PROJECT_DIR)) ||
    isTRUE(.project_dir_untouched)) {
  stop(
    if (isTRUE(.project_dir_untouched))
      "PROJECT_DIR is still the example path from the START HERE block.\n\n"
    else "PROJECT_DIR is not set.\n\n",
    "Point it at the folder holding your count_matrix.csv and sample_metadata.csv:\n",
    "  1. Edit step 1 of the START HERE block at the top of this script:\n",
    "       PROJECT_DIR_USER <- \"/path/to/your/project\"\n",
    "  2. Or pass it on the command line:\n",
    "       Rscript <this_script>.R --project-dir /path/to/your/project\n\n",
    "Results are written under <PROJECT_DIR>/results/.",
    call. = FALSE
  )
}
rm(.project_dir_untouched)

# The miRNA target-evidence layer (miRTarBase, miRDB, mature.fa seed sequences)
# is built from human (hsa) resources. Gene symbols and miRNA names from other
# species would silently match human records after case normalization, so
# non-human input is refused here rather than producing a wrong ranking.
if (!tolower(trimws(CLI$ORGANISM)) %in% c("homo sapiens", "human")) {
  stop(
    "ORGANISM is set to '", CLI$ORGANISM, "', but this pipeline is human-specific:\n",
    "the miRNA target databases (miRTarBase, miRDB) and seed annotation are built\n",
    "from human (hsa) records. Non-human data would be scored against human target\n",
    "evidence and produce misleading results.\n",
    "Set --organism \"Homo sapiens\" and supply human data.",
    call. = FALSE
  )
}

# Create the project skeleton. data/ and databases/ are made empty rather than
# left absent so a first-time user can see where their files are meant to go;
# missing required inputs are reported immediately below with the exact paths.
dir.create(PROJECT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(PROJECT_DIR, "data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(PROJECT_DIR, "databases"), recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(PROJECT_DIR)) {
  stop("PROJECT_DIR could not be created or accessed: ", PROJECT_DIR, call. = FALSE)
}
# Never mix two runs in one results folder (see --existing-results).
if (dir.exists(RESULTS_DIR) &&
    length(list.files(RESULTS_DIR, recursive = TRUE, all.files = TRUE, no.. = TRUE)) > 0L) {
  if (identical(EXISTING_RESULTS, "stop")) {
    stop("The results folder already holds files from an earlier run:\n  ", RESULTS_DIR,
         "\nMove or delete it, choose another --results-dir, or use --existing-results archive.",
         call. = FALSE)
  } else if (identical(EXISTING_RESULTS, "archive")) {
    .archive_dir <- paste0(sub("/+$", "", RESULTS_DIR), "_previous_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (!file.rename(RESULTS_DIR, .archive_dir)) {
      stop("The earlier results folder could not be renamed (is a file in it open, e.g. in Excel?):\n  ",
           RESULTS_DIR, "\nClose it and rerun, or use --existing-results overwrite.", call. = FALSE)
    }
    message("Earlier results moved to: ", .archive_dir)
    rm(.archive_dir)
  }
}
RUN_START_TIME <- Sys.time()
RUN_LOG_FILE <- output_path("run_log")
RUN_PARAMETER_FILE <- output_path("run_parameters")
RUN_PACKAGE_VERSION_FILE <- output_path("package_versions")
dir.create(dirname(RUN_LOG_FILE), recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(dirname(RUN_LOG_FILE))) {
  stop("The results folder could not be created: ", RESULTS_DIR, call. = FALSE)
}

.promise_log_connection <- file(RUN_LOG_FILE, open = "wt", encoding = "UTF-8")
record_output(RUN_LOG_FILE)
sink(.promise_log_connection, split = TRUE)

# Messages, warnings and errors go to the screen AND the log. (sink(type =
# "message") cannot split, hence the handlers. globalCallingHandlers() must be
# called bare: inside tryCatch() it refuses to register.)
globalCallingHandlers(NULL)
globalCallingHandlers(
  message = function(m) {
    writeLines(sub("\n$", "", conditionMessage(m)), .promise_log_connection)
    invokeRestart("muffleMessage")
  },
  warning = function(w) {
    writeLines(paste("Warning:", conditionMessage(w)), .promise_log_connection)
    invokeRestart("muffleWarning")
  }
)
options(warn = 1, error = function() {
  try(sink(), silent = TRUE)
  try({
    writeLines(sub("\n$", "", geterrmessage()), .promise_log_connection)
    flush(.promise_log_connection)
  }, silent = TRUE)
  # Without q(status = 1) Rscript would carry on past stop() and exit 0.
  if (!interactive()) q(save = "no", status = 1)
})

log_event <- function(message, level = "INFO") {
  stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = CLI$LOG_TIMEZONE)
  cat(sprintf("[%s] [%s] %s\n", stamp, level, message))
  invisible(NULL)
}

stable_seed <- function(base_seed, label = "") {
  key_sum <- sum(utf8ToInt(enc2utf8(as.character(label))))
  as.integer((abs(as.double(base_seed)) + key_sum) %% (.Machine$integer.max - 1L) + 1L)
}

.promise_parameter_rows <- do.call(rbind, lapply(names(CLI), function(name) {
  value <- CLI[[name]]
  spec_flag <- .promise_cli_spec[[name]]$flag
  data.frame(parameter = name,
             value = if (length(value) == 0L) "" else paste(value, collapse = ","),
             source = if (!is.null(.promise_raw_cli[[spec_flag]])) "command_line" else "default",
             stringsAsFactors = FALSE)
}))
utils::write.table(.promise_parameter_rows, RUN_PARAMETER_FILE, sep = "\t",
                   row.names = FALSE, quote = TRUE, na = "NA")

log_event(paste0("Run started; pipeline=", CLI$PIPELINE_VERSION,
                 "; dataset=", DATASET_ID, "; contrast=", GROUP_B, " vs ", GROUP_A,
                 "; seed=", CLI$GLOBAL_SEED))
record_output(RUN_PARAMETER_FILE)
log_event(paste0("Parameter log: ", RUN_PARAMETER_FILE))

validate_probability <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || x > 1) {
    stop(name, " must be a finite number between 0 and 1.", call. = FALSE)
  }
}
validate_positive <- function(x, name, allow_zero = FALSE) {
  threshold_bad <- if (allow_zero) x < 0 else x <= 0
  bad <- !is.numeric(x) || length(x) != 1L || !is.finite(x) || threshold_bad
  if (bad) stop(name, if (allow_zero) " must be >= 0." else " must be > 0.", call. = FALSE)
}

# Fail early on incompatible settings before expensive database or package work.
if (!nzchar(GROUP_A) || !nzchar(GROUP_B) || identical(GROUP_A, GROUP_B)) {
  stop("GROUP_A and GROUP_B must be distinct, non-empty metadata labels.", call. = FALSE)
}
if (CLI$S0_MIRDB_MIN_SCORE > CLI$S0_MIRDB_MED_SCORE ||
    CLI$S0_MIRDB_MED_SCORE > CLI$S0_MIRDB_HIGH_SCORE ||
    CLI$S0_MIRDB_MIN_SCORE < 0 || CLI$S0_MIRDB_HIGH_SCORE > 100) {
  stop("miRDB thresholds must satisfy 0 <= minimum/medium <= high <= 100.", call. = FALSE)
}
if (CLI$S0_MIN_CONF_WEIGHT > CLI$S0_MAX_CONF_WEIGHT) {
  stop("S0_MIN_CONF_WEIGHT cannot exceed S0_MAX_CONF_WEIGHT.", call. = FALSE)
}
if (CLI$DEPMAP_MODERATE_BURDEN_CUTOFF > CLI$DEPMAP_HIGH_BURDEN_CUTOFF) {
  stop("DepMap moderate burden cutoff cannot exceed the high burden cutoff.", call. = FALSE)
}
if (CLI$RESOURCE_MODERATE_FREQUENCY_CUTOFF > CLI$RESOURCE_ROBUST_FREQUENCY_CUTOFF) {
  stop("Resource moderate-frequency cutoff cannot exceed the robust-frequency cutoff.", call. = FALSE)
}
if (CLI$BENCHMARK_MIN_POSITIVES > CLI$BENCHMARK_MIN_TOTAL) {
  stop("BENCHMARK_MIN_POSITIVES cannot exceed BENCHMARK_MIN_TOTAL.", call. = FALSE)
}
if (CLI$CORRELATION_HEATMAP_BREAKS < 2L) {
  stop("CORRELATION_HEATMAP_BREAKS must be at least 2.", call. = FALSE)
}
if (CLI$CORRELATION_HEATMAP_MIN >= 1) {
  stop("CORRELATION_HEATMAP_MIN must be less than 1.", call. = FALSE)
}
if (CLI$BENCHMARK_CI_LEVEL <= 0 || CLI$BENCHMARK_CI_LEVEL >= 1) {
  stop("BENCHMARK_CI_LEVEL must be strictly between 0 and 1.", call. = FALSE)
}
if (CLI$GSEA_MIN_UNIQUE_RANK_VALUES > CLI$GSEA_MIN_RANKED_GENES) {
  stop("GSEA_MIN_UNIQUE_RANK_VALUES cannot exceed GSEA_MIN_RANKED_GENES.", call. = FALSE)
}
if (CLI$ML_MIN_TOTAL_SAMPLES < 2L * CLI$ML_MIN_SAMPLES_PER_GROUP) {
  stop("ML_MIN_TOTAL_SAMPLES must accommodate both groups at the configured per-group minimum.", call. = FALSE)
}
for (.p in c(
    "FDR_CUTOFF", "GSEA_STRICT_FDR", "GSEA_FDR_CUTOFF",
    "DEG_FDR_FOR_TARGETS", "GSEA_FDR_FOR_SCORING",
    "RELAXED_GSEA_FDR_IF_TOO_FEW_PATHWAYS",
    "TF_MIN_UP_REGULON_FRACTION", "TF_REGULON_ENRICHMENT_FDR", "TF_ACTIVITY_FDR_CUTOFF",
    "TF_STRICT_FDR_FOR_SENSITIVITY", "TF_EXTREME_ACTIVITY_QUANTILE",
    "LOO_PATHWAY_FDR_CUTOFF", "LOO_DIRECTION_STABLE_CUTOFF",
    "LOO_SIGNIFICANT_STABLE_CUTOFF", "LEADING_EDGE_JACCARD_CUTOFF",
    "ML_ALPHA", "TIER_A_MIRNA_PADJ", "FAMILY_FALLBACK_JACCARD",
    "COMBINATION_MIN_INDEPENDENCE", "CANDIDATE_HIGH_QUANTILE",
    "COVARIATE_LOW_VARIANCE_WARNING", "CORRELATION_HEATMAP_MIN",
    "LOO_GENE_SIGNIFICANT_FREQUENCY_CUTOFF", "LOO_GENE_SIGN_FREQUENCY_CUTOFF",
    "MODERATE_PATHWAY_LOO_DIRECTION_CUTOFF", "BOOTSTRAP_SELECTION_DISPLAY_CUTOFF",
    "TF_ACTIVITY_WEIGHT_FLOOR",
    "REGULATOR_SUBSTANTIAL_SUPPORT_FRACTION", "RESOURCE_ROBUST_FREQUENCY_CUTOFF",
    "RESOURCE_MODERATE_FREQUENCY_CUTOFF", "PROFILE_HIGH_SCORE_THRESHOLD",
    "BENCHMARK_CI_LEVEL", "DEPMAP_MODERATE_BURDEN_CUTOFF", "DEPMAP_HIGH_BURDEN_CUTOFF")) {
  validate_probability(CLI[[.p]], .p)
}
if (CLI$MIN_GS_SIZE > CLI$MAX_GS_SIZE) {
  stop("MIN_GS_SIZE cannot exceed MAX_GS_SIZE.", call. = FALSE)
}
if (CLI$SEED_START < 1L || CLI$SEED_END < CLI$SEED_START) {
  stop("Seed positions must satisfy 1 <= SEED_START <= SEED_END.", call. = FALSE)
}

.zero_allowed_integers <- c(
  "N_BOOTSTRAP_PATHWAY", "N_WEIGHT_SENSITIVITY", "N_TARGET_NULL_PERMUTATIONS"
)
.positive_integer_names <- c(
  "MIN_GS_SIZE", "MAX_GS_SIZE", "N_PERM_SIMPLE",
  "MRNA_MIN_COUNT", "MIN_USABLE_SAMPLES_PER_FEATURE", "CORRELATION_HEATMAP_BREAKS",
  "MIRNA_MIN_FEATURES_FOR_DE", "GSEA_MIN_RANKED_GENES", "GSEA_MIN_UNIQUE_RANK_VALUES",
  "TF_MIN_UP_DEG_OVERLAP", "TF_TIER_MIN_UP_REGULON_GENES",
  "TF_STRICT_REGULON_FOR_SENSITIVITY",
  "TF_ACTIVITY_TOP_N_FIGURE", "TF_MIN_REGULON_SIZE", "TF_MIN_STAT_GENES",
  "TF_SMALL_REGULON_AUDIT_SIZE",
  "MIN_TARGETS_PER_PROGRAM_HIT", "ML_TOP_PATHWAYS", "N_BOOTSTRAP_PATHWAY",
  "ML_MIN_TOTAL_SAMPLES", "ML_MIN_SAMPLES_PER_GROUP", "NESTED_CV_MIN_TOTAL_SAMPLES",
  "NESTED_CV_MIN_VALID_PREDICTIONS", "MAX_LOO_SAMPLES", "N_CORES", "FIG_DPI",
  "MIN_TARGETS_IN_GENE_UNIVERSE", "MIN_TARGET_HITS_TO_SCORE",
  "MIN_ACTIVE_PATHWAYS_FOR_SCORING", "MIRNA_MIN_COUNT",
  "N_WEIGHT_SENSITIVITY", "WEIGHT_SENSITIVITY_TOP_K",
  "WEIGHT_SENSITIVITY_REPORT_TOP_N", "N_TARGET_NULL_PERMUTATIONS",
  "TARGET_NULL_TOP_N_MIRNAS", "TARGET_NULL_DEGREE_BINS", "TARGET_NULL_MIN_BIN_GENES", "NULL_PLOT_TOP_N",
  "TARGET_RESOURCE_TOP_K",
  "FAMILY_FALLBACK_MAX_MIRNAS", "SEED_FIG_TOP_N", "COMBINATION_TOP_N",
  "BASELINE_TOP_K", "BENCHMARK_BOOTSTRAPS", "BENCHMARK_MIN_TOTAL", "BENCHMARK_MIN_POSITIVES",
  "TOP_N_CANDIDATES", "TOP_N_FIGURE", "TOP_N_HEATMAP_MIRNAS",
  "TOP_N_HEATMAP_PATHWAYS", "TOP_N_LARGEST_GENESETS",
  "TOP_N_MRNA_VOLCANO_LABELS", "TOP_N_DEG_HEATMAP",
  "TOP_N_GSEA_PER_DIRECTION", "TOP_N_PATHWAY_BARS",
  "TOP_N_REPRESENTATIVE_PATHWAYS", "TOP_N_LEADING_EDGE_GENES",
  "TOP_N_PATHWAY_ACTIVITY_PER_DIRECTION", "TOP_N_EXPLORATORY_ML_PLOT",
  "TOP_N_CONSOLE", "TOP_N_MIRNA_VOLCANO_LABELS",
  "TOP_N_MECHANISTIC_MIRNAS", "TOP_N_TARGET_GENES", "MIN_TARGET_GENES_FOR_HEATMAP",
  "TOP_N_REGULATOR_MIRNAS", "TOP_N_REGULATOR_TFS",
  "TOP_N_PATHWAY_PCA", "TOP_N_COMPONENT_HEATMAP",
  "TOP_N_VOLCANO_HIGHLIGHT", "TOP_N_EVIDENCE_MATRIX",
  "TOP_N_BENEFIT_LIABILITY", "TOP_N_CANDIDATE_PROFILES",
  "SANKEY_TOP_GENES", "SANKEY_TOP_PATHWAYS",
  "SANKEY_SINGLE_TOP_N", "SANKEY_COMBINED_TOP_N"
)
for (.n in .positive_integer_names) {
  validate_positive(CLI[[.n]], .n, allow_zero = .n %in% .zero_allowed_integers)
}
if (CLI$RUN_MIRNA_MATCHED_TARGET_NULL && CLI$N_TARGET_NULL_PERMUTATIONS < 1L) {
  stop("An enabled matched-target null requires --target-null-permutations >= 1.", call. = FALSE)
}
if (!is.na(CLI$MIRNA_MIN_SAMPLES_OVERRIDE)) {
  validate_positive(CLI$MIRNA_MIN_SAMPLES_OVERRIDE, "MIRNA_MIN_SAMPLES_OVERRIDE")
}
if (any(CLI$BENCHMARK_PRECISION_K <= 0L)) {
  stop("BENCHMARK_PRECISION_K values must all be positive integers.", call. = FALSE)
}

for (.x in c(
    "RANK_SCORE_CAP", "PATHWAY_STRENGTH_NEGLOG10_CAP",
    "DISPLAY_NEGLOG10_CAP", "TARGET_GENE_NEGLOG10_CAP",
    "MIRNA_LOSS_NEGLOG10_CAP", "MIRNA_VOLCANO_NEGLOG10_CAP",
    "NORMALIZED_LOG2_TRIGGER", "PCA_OUTLIER_Z", "WEAK_TARGET_WEIGHT_CUTOFF",
    "FUTURE_GLOBALS_MAX_SIZE_GB",
    "FIG_WIDTH_WIDE", "FIG_WIDTH_XWIDE", "FIG_HEIGHT_STANDARD",
    "FIG_HEIGHT_TALL", "PLOT_WIDTH_SCALE", "PLOT_HEIGHT_SCALE")) {
  validate_positive(CLI[[.x]], .x)
}
for (.x in c(
    "LOG2FC_CUTOFF", "MRNA_VOLCANO_MIN_ABS_LFC_LABEL", "TF_ACTIVITY_MIN_ABS_SCORE", "MIRNA_MIN_BASEMEAN",
    "MIRNA_MIN_GROUP_A_MEAN", "TIER_A_MIN_ABS_LFC",
    "WEIGHT_SENSITIVITY_SDLOG")) {
  validate_positive(CLI[[.x]], .x, allow_zero = TRUE)
}
if (CLI$W_EXPRESSION_LOSS < 0 || CLI$W_EXPRESSION_LOSS > 1) {
  stop("W_EXPRESSION_LOSS must be between 0 and 1.", call. = FALSE)
}
for (.w in c(
    "W_PATHWAY", "W_COHERENCE",
    "W_VALIDATED", "W_PROTECTIVE", "W_REGULATOR", "W_PROMISCUITY",
    "GENE_TIER_LEADING_EDGE", "GENE_TIER_PATHWAY_MEMBER", "GENE_TIER_DEG_ONLY",
    "GENE_TIER_ACTIVE_TF_DRIVER", "GENE_TIER_ACTIVE_TF_ONLY",
    "S0_WEIGHT_DIRECT", "S0_WEIGHT_REPORTER", "S0_WEIGHT_FUNCTIONAL", "S0_WEIGHT_BINDING",
    "S0_WEIGHT_MIRDB_HIGH", "S0_WEIGHT_MIRDB_MODERATE",
    "S0_WEIGHT_FALLBACK", "S0_MIRDB_NUDGE_MULTIPLIER",
    "S0_AGREEMENT_BONUS", "S0_MIN_CONF_WEIGHT", "S0_MAX_CONF_WEIGHT")) {
  validate_positive(CLI[[.w]], .w, allow_zero = TRUE)
}
if (!all(CLI$DOROTHEA_CONFIDENCE_LEVELS %in% LETTERS[1:5])) {
  stop("DOROTHEA_CONFIDENCE_LEVELS must contain only A, B, C, D, or E.", call. = FALSE)
}
.required_path_arguments <- c(
  "PROJECT_DIR", "COUNT_FILE", "METADATA_FILE", "MIRTARBASE_FILE",
  "MULTISOURCE_TARGET_FILE", "MULTISOURCE_AUDIT_FILE",
  "MULTISOURCE_VERSION_FILE", "RESULTS_DIR"
)
for (.path_name in .required_path_arguments) {
  if (!nzchar(trimws(CLI[[.path_name]]))) {
    stop(.path_name, " must be a non-empty path.", call. = FALSE)
  }
}
for (.seed_name in c(
    "GLOBAL_SEED", "SEED_GSEA", "SEED_ML_CV", "SEED_PATHWAY_BOOTSTRAP",
    "MIRNA_STAT_SEED", "SEED_WEIGHT_SENSITIVITY", "SEED_MATCHED_NULL",
    "SEED_BENCHMARK_BOOTSTRAP", "SEED_PLOT_LAYOUT")) {
  validate_positive(CLI[[.seed_name]], .seed_name)
}
rm(.p, .w, .n, .x, .path_name, .seed_name,
   .zero_allowed_integers, .positive_integer_names, .required_path_arguments)

# The two required inputs are checked before any database or package work;
# everything else (miRNA, miRDB, DepMap, benchmark, mature.fa) is optional.
if (!dir.exists(PROJECT_DIR)) {
  stop("PROJECT_DIR does not exist: ", PROJECT_DIR, call. = FALSE)
}
.required_discovery_inputs <- c(CLI$COUNT_FILE, CLI$METADATA_FILE)
.missing_discovery_inputs <- .required_discovery_inputs[!file.exists(.required_discovery_inputs)]
if (length(.missing_discovery_inputs) > 0L) {
  stop(
    "Cannot start - required input file(s) not found:\n  ",
    paste(.missing_discovery_inputs, collapse = "\n  "), "\n\n",
    "PROMISE-miR needs exactly two files to begin:\n",
    "  count_matrix.csv     first column = gene identifier, then one column\n",
    "                       per sample of counts\n",
    "  sample_metadata.csv  columns '", CLI$SAMPLE_COL, "' and '", CLI$GROUP_COL,
    "'; the group column must\n",
    "                       contain the labels '", CLI$GROUP_A, "' and '", CLI$GROUP_B, "'\n\n",
    "Put both in ", file.path(PROJECT_DIR, "data"), "\n",
    "(reference databases go in ", file.path(PROJECT_DIR, "databases"), ").\n\n",
    "If your files are named something else, set COUNT_FILE_USER and\n",
    "METADATA_FILE_USER in step 1b of the START HERE block. If your columns or\n",
    "group labels differ, adjust steps 3 and 4 there too.",
    call. = FALSE
  )
}
# If the user asked for miRNA data explicitly, fail now rather than an hour
# into the run.
if (identical(CLI$USE_MIRNA_DATA, "on") &&
    (!file.exists(CLI$MIRNA_COUNT_FILE) || !file.exists(CLI$MIRNA_METADATA_FILE))) {
  stop(
    "--use-mirna-data is 'on', but the matched miRNA files are missing:\n",
    "  ", CLI$MIRNA_COUNT_FILE, "\n  ", CLI$MIRNA_METADATA_FILE, "\n",
    "Add both files, or use 'auto' to run without the expression axis.",
    call. = FALSE
  )
}
# Resource-path diagnostic. This is deliberately printed before Section 1
# so a copied databases/ tree can be verified immediately.
.resource_paths <- c(
  MIRTARBASE_FILE = CLI$MIRTARBASE_FILE,
  MIRDB_FILE = CLI$MIRDB_FILE,
  MULTISOURCE_TARGET_FILE = CLI$MULTISOURCE_TARGET_FILE,
  MULTISOURCE_AUDIT_FILE = CLI$MULTISOURCE_AUDIT_FILE,
  MULTISOURCE_VERSION_FILE = CLI$MULTISOURCE_VERSION_FILE,
  MIRBASE_MATURE_FA = CLI$MIRBASE_MATURE_FA
)
.resource_exists <- file.exists(.resource_paths)
cat("\nDatabase/resource path check:\n")
print(data.frame(
  resource = names(.resource_paths),
  path = unname(.resource_paths),
  exists = unname(.resource_exists),
  row.names = NULL,
  check.names = FALSE
))
cat("\n")

.target_cache_available <- file.exists(CLI$MULTISOURCE_TARGET_FILE) &&
  file.exists(CLI$MULTISOURCE_AUDIT_FILE) && file.exists(CLI$MULTISOURCE_VERSION_FILE)
.custom_target_input <- !identical(normalizePath(CLI$MIRNA_TARGET_FILE, winslash = "/", mustWork = FALSE),
                                   normalizePath(CLI$MULTISOURCE_TARGET_FILE, winslash = "/", mustWork = FALSE))
if (.custom_target_input && !file.exists(CLI$MIRNA_TARGET_FILE)) {
  stop("Custom --mirna-target-file does not exist: ", CLI$MIRNA_TARGET_FILE, call. = FALSE)
}
if (!.custom_target_input && !.target_cache_available && !file.exists(CLI$MIRTARBASE_FILE)) {
  stop(
    "No usable local miRNA target resource was found.\n",
    "Expected either all three cache files under PROJECT_DIR/databases/mirna/\n",
    "or at minimum this miRTarBase source file:\n  ", CLI$MIRTARBASE_FILE,
    "\n\nPROJECT_DIR = ", PROJECT_DIR,
    "\nRestart R and rerun this script from line 1 after correcting paths.",
    call. = FALSE
  )
}
for (.optional_input in c(CLI$MIRNA_COUNT_FILE, CLI$MIRNA_METADATA_FILE, CLI$MIRDB_FILE,
                            CLI$MIRBASE_MATURE_FA, if (isTRUE(CLI$RUN_GOLD_STANDARD_BENCHMARK)) CLI$GOLD_STANDARD_FILE,
                            CLI$DEPMAP_GENE_EFFECT_FILE, CLI$DEPMAP_MODEL_FILE,
                            CLI$DEPMAP_COMMON_ESSENTIAL_FILE)) {
  log_event(paste0("Optional input ", if (file.exists(.optional_input)) "available: " else "absent: ",
                   .optional_input))
}
rm(.required_discovery_inputs, .missing_discovery_inputs, .target_cache_available, .optional_input)

# A short summary of what this run will actually do. Printed before any heavy
# computation so a first-time user can confirm the setup - and know that a
# long silent stretch later is expected rather than a hang.
.mirna_files_present <- file.exists(CLI$MIRNA_COUNT_FILE) && file.exists(CLI$MIRNA_METADATA_FILE)
.mirna_planned <- switch(CLI$USE_MIRNA_DATA,
                         on = TRUE, off = FALSE, .mirna_files_present)
cat("\n------------------------------------------------------------\n")
cat("RUN PLAN\n")
cat("------------------------------------------------------------\n")
cat("  Comparison        : ", CLI$GROUP_B, " vs ", CLI$GROUP_A,
    "  (positive fold change = higher in ", CLI$GROUP_B, ")\n", sep = "")
cat("  Objective         : ", CLI$OBJECTIVE, " - rank miRNA mimics that would repress the programs\n",
    "                      enriched in ", CLI$GROUP_B, " (moving cells away from ", CLI$GROUP_B, ")\n", sep = "")
cat("  Project folder    : ", PROJECT_DIR, "\n", sep = "")
cat("  miRNA expression  : ",
    if (.mirna_planned) "USED - candidates also scored on miRNA loss"
    else "NOT USED - ranking on program opposition alone", "\n", sep = "")
cat("  Pathway scoring   : ",
    if (identical(CLI$PROGRAM_RELEVANCE_FILTER, "cancer"))
      paste0("cancer-relevant pathways only (default); ",
             length(CLI$CANCER_PATHWAY_KEYWORD_LIST), " include / ",
             length(CLI$EXCLUDE_PATHWAY_KEYWORD_LIST), " exclude keywords")
    else "ALL significant pathways", "\n", sep = "")
cat("  TF activity       : ",
    if (isTRUE(CLI$RUN_DOROTHEA_TF_ACTIVITY))
      paste0("on; inferred active TFs get gene tier ", CLI$GENE_TIER_ACTIVE_TF_DRIVER,
             if (isTRUE(CLI$PROMOTE_ACTIVE_TF_TIER)) "" else " (tier switched OFF)",
             " (skipped automatically if packages are missing)")
    else "off", "\n", sep = "")
cat("  DepMap annotation : ",
    if (isTRUE(CLI$RUN_DEPMAP_ANNOTATION) && file.exists(CLI$DEPMAP_GENE_EFFECT_FILE))
      "on" else "off or files absent - skipped", "\n", sep = "")
cat("  Benchmark         : ",
    if (isTRUE(CLI$RUN_GOLD_STANDARD_BENCHMARK) && file.exists(CLI$GOLD_STANDARD_FILE))
      "on" else "off or curated file absent - skipped", "\n", sep = "")
cat("  Reading data from : ", file.path(PROJECT_DIR, "data"), "\n", sep = "")
cat("  Databases from    : ", file.path(PROJECT_DIR, "databases"), "\n", sep = "")
cat("  Results go to     : ", RESULTS_DIR, "\n", sep = "")
cat("\n  Expect roughly 60-120 minutes on a laptop. The leave-one-out, permutation\n")
cat("  and bootstrap modules are the slow parts and print little while they work;\n")
cat("  progress is also written to ", RUN_LOG_FILE, "\n", sep = "")
cat("------------------------------------------------------------\n\n")
rm(.mirna_files_present, .mirna_planned)
