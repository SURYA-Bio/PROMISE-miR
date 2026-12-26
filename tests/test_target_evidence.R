# Unit tests for the target-evidence classifier and weights (R/05_target_evidence.R),
# plus the --args-file reader and the results-folder guard (R/02_setup.R).
# Run from the release folder:   Rscript tests/test_target_evidence.R
# Needs dplyr, tibble, vctrs and stringr. Takes a few seconds.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
code_dir <- if (length(file_arg)) normalizePath(file.path(dirname(file_arg), "..")) else getwd()
suppressPackageStartupMessages({ library(dplyr); library(tibble) })

n_fail <- 0L
check <- function(ok, label) {
  cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n", sep = "")
  if (!isTRUE(ok)) n_fail <<- n_fail + 1L
}
throws <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); "" }, error = conditionMessage)
  grepl(pattern, msg)
}
load_fun <- function(file, names, env) {
  for (e in parse(file, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% names) eval(e, env)
  }
}

env <- new.env(parent = globalenv())
# Helpers the classifier uses, and the real default weights from 01_settings.R.
invisible(capture.output(sys.source(file.path(code_dir, "R", "03_helpers.R"), envir = env)))
sys.source(file.path(code_dir, "R", "05_target_evidence.R"), envir = env)
spec_env <- new.env()
spec_env$.promise_user_setting <- function(name, default) default
load_fun(file.path(code_dir, "R", "01_settings.R"), ".promise_cli_spec", spec_env)
for (nm in grep("^S0_", names(spec_env$.promise_cli_spec), value = TRUE)) {
  assign(nm, spec_env$.promise_cli_spec[[nm]]$default, envir = env)
}
env$CLI <- list(WEAK_TARGET_WEIGHT_CUTOFF = spec_env$.promise_cli_spec$WEAK_TARGET_WEIGHT_CUTOFF$default)

# miRTarBase-style records with the label spellings found in the real file.
mtb <- tibble::tribble(
  ~mirna,             ~target_gene, ~support_type,                ~experiments,
  "hsa-miR-1-3p",     "G_REP",      "Functional MTI",             "Luciferase reporter assay",
  "hsa-miR-1-3p",     "G_REP_WB",   "Functional MTI",             "Luciferase reporter assay//Western blot//qRT-PCR",
  "hsa-miR-1-3p",     "G_WB",       "Functional MTI",             "Western blot",
  "hsa-miR-1-3p",     "G_WB_SEMI",  "Functional MTI",             "Western blot;Other",
  "hsa-miR-1-3p",     "G_QPCR_WEAK","Functional MTI (Weak)",      "qRT-PCR",
  "hsa-miR-1-3p",     "G_CLIP",     "Functional MTI (Weak)",      "HITS-CLIP",
  "hsa-miR-1-3p",     "G_PARCLIP",  "Functional MTI (Weak)",      "PAR-CLIP",
  "hsa-miR-1-3p",     "G_CLASH",    "Functional MTI (Weak)",      "CLASH",
  "hsa-miR-1-3p",     "G_ARRAY",    "Functional MTI (Weak)",      "Microarray",
  "hsa-miR-1-3p",     "G_SILAC",    "Functional MTI (Weak)",      "pSILAC//Proteomics",
  "hsa-miR-1-3p",     "G_NEG",      "Non-Functional MTI",         "Luciferase reporter assay",
  "hsa-miR-1-3p",     "G_WEAK_TYPO","Functional MTI (WeaK)",      "Western blot"
)
a <- env$read_target_assays(mtb, from_mirtarbase = TRUE)
row <- function(g) a[match(g, mtb$target_gene), ]

check(row("G_REP")$is_reporter_supported && !row("G_REP")$is_expression_protein_supported,
      "luciferase reporter assay -> reporter evidence")
check(row("G_REP_WB")$is_reporter_supported && row("G_REP_WB")$is_expression_protein_supported,
      "'//'-joined reporter, western and qPCR -> reporter and expression evidence")
check(row("G_WB")$is_expression_protein_supported && !row("G_WB")$is_reporter_supported,
      "western blot (Functional MTI) -> expression/protein evidence")
check(row("G_WB_SEMI")$is_expression_protein_supported, "';'-separated labels are split")
check(!row("G_QPCR_WEAK")$is_expression_protein_supported,
      "qRT-PCR on a 'Functional MTI (Weak)' record is not counted as expression evidence")
check(!row("G_WEAK_TYPO")$is_expression_protein_supported,
      "the miRTarBase 'Functional MTI (WeaK)' spelling is treated as weak")
check(all(c(row("G_CLIP")$is_binding_supported, row("G_PARCLIP")$is_binding_supported,
            row("G_CLASH")$is_binding_supported)),
      "HITS-CLIP, PAR-CLIP and CLASH -> physical-binding evidence")
check(!any(unlist(row("G_ARRAY")[env$target_assay_flags])) &&
        !any(unlist(row("G_SILAC")[env$target_assay_flags])),
      "microarray and pSILAC/proteomics records get no assay flag")
check(row("G_NEG")$exclude_negative && !row("G_NEG")$is_reporter_supported,
      "Non-Functional MTI reporter records are excluded")
check(!any(a$is_site_specific), "miRTarBase records never become site-specific without a curated table")

# Tiers and weights with the default settings.
rows <- env$target_assay_rows(mtb, from_mirtarbase = TRUE)
w <- env$weight_target_assays(rows %>% dplyr::mutate(mirdb_score = NA_real_))
tier_of <- function(g) w$evidence_tier_label[w$gene_key == g]
weight_of <- function(g) w$target_weight[w$gene_key == g]
check(!"G_NEG" %in% w$gene_key, "excluded negative record is dropped from the target table")
check(identical(tier_of("G_REP"), "reporter_site_unverified") && weight_of("G_REP") == env$S0_WEIGHT_REPORTER,
      sprintf("reporter tier gets the reporter weight (%.2f)", env$S0_WEIGHT_REPORTER))
check(identical(tier_of("G_WB"), "expression_or_protein") && weight_of("G_WB") == env$S0_WEIGHT_FUNCTIONAL,
      sprintf("expression tier gets the functional weight (%.2f)", env$S0_WEIGHT_FUNCTIONAL))
check(identical(tier_of("G_CLIP"), "physical_binding") && weight_of("G_CLIP") == env$S0_WEIGHT_BINDING,
      sprintf("binding tier gets the binding weight (%.2f)", env$S0_WEIGHT_BINDING))
check(identical(tier_of("G_ARRAY"), "unclassified") && weight_of("G_ARRAY") == env$S0_WEIGHT_FALLBACK,
      sprintf("unclassified records get the fallback weight (%.2f)", env$S0_WEIGHT_FALLBACK))

# Agreement with miRDB adds the bonus to experimental evidence only.
agree <- rows %>% dplyr::filter(gene_key %in% c("G_CLIP", "G_ARRAY")) %>%
  dplyr::mutate(in_mirdb = TRUE, is_prediction_supported = TRUE, mirdb_score = 90)
wa <- env$weight_target_assays(agree)
check(isTRUE(all.equal(wa$target_weight[wa$gene_key == "G_CLIP"], env$S0_WEIGHT_BINDING + env$S0_AGREEMENT_BONUS)),
      "binding + miRDB agreement adds the agreement bonus")
check(identical(wa$evidence_tier_label[wa$gene_key == "G_ARRAY"], "prediction_high"),
      "an unclassified record also predicted by miRDB (score 90) becomes prediction_high")

# Curated site-specific evidence needs documentation; legacy caches are refused.
curated <- tibble::tibble(mirna = "hsa-miR-1-3p", gene_key = "G1", support_type = "custom",
                          experiments = "site mutagenesis", is_site_specific = "TRUE",
                          site_evidence_reference = NA, site_evidence_description = NA)
check(throws(env$read_target_assays(curated), "requires site_evidence_reference"),
      "site-specific flag without reference and description stops")
curated$site_evidence_reference <- "PMID:123"; curated$site_evidence_description <- "3'UTR site mutant abolishes repression"
check(isTRUE(env$read_target_assays(curated)$is_site_specific), "documented site-specific record is accepted")
legacy <- tibble::tibble(mirna = "hsa-miR-1-3p", gene_key = "G1", evidence_tier = 2L)
check(throws(env$read_target_assays(legacy), "Legacy target database"), "legacy tier-only cache is refused")

# ---- --args-file -------------------------------------------------------------------
setup_env <- new.env()
load_fun(file.path(code_dir, "R", "02_setup.R"),
         c(".promise_expand_args_file", ".promise_parse_raw_args"), setup_env)
af <- tempfile(fileext = ".args")
writeLines(c("# comment", "", "--project-dir=/tmp/x", "--group-b resistant", "--dataset-id=from_file"), af)
p <- setup_env$.promise_parse_raw_args(c("--args-file", af, "--dataset-id", "from_cli"))
check(identical(p[["project-dir"]], "/tmp/x") && identical(p[["group-b"]], "resistant") &&
        identical(p[["dataset-id"]], "from_cli"),
      "--args-file reads options; the command line overrides the file")
check(throws(setup_env$.promise_parse_raw_args(c("--args-file", "no_such_file.args")), "not found"),
      "missing --args-file stops with a clear message")

# ---- results-folder guard --------------------------------------------------------------
src <- readLines(file.path(code_dir, "R", "02_setup.R"))
guard <- src[grep("^# Never mix two runs", src):(grep("^RUN_START_TIME <- Sys.time\\(\\)", src) - 1L)]
run_guard <- function(results_dir, mode) {
  g <- new.env(); g$RESULTS_DIR <- results_dir; g$EXISTING_RESULTS <- mode
  suppressMessages(eval(parse(text = guard), envir = g))
}
base <- tempfile("proj"); dir.create(file.path(base, "results"), recursive = TRUE)
writeLines("old", file.path(base, "results", "old.csv"))
run_guard(file.path(base, "results"), "archive")
moved <- list.files(base, pattern = "^results_previous_")
check(!dir.exists(file.path(base, "results")) && length(moved) == 1L &&
        file.exists(file.path(base, moved, "old.csv")),
      "archive: an earlier results folder is renamed, nothing is deleted")
dir.create(file.path(base, "results")); writeLines("old", file.path(base, "results", "old.csv"))
check(throws(run_guard(file.path(base, "results"), "stop"), "already holds files"),
      "stop: a non-empty results folder stops the run")
run_guard(file.path(base, "results"), "overwrite")
check(file.exists(file.path(base, "results", "old.csv")), "overwrite: the old behaviour is kept")
empty <- tempfile("proj2"); dir.create(file.path(empty, "results"), recursive = TRUE)
run_guard(file.path(empty, "results"), "archive")
check(dir.exists(file.path(empty, "results")) && !length(list.files(empty, pattern = "previous")),
      "an empty results folder is used as it is")

# ---- candidate Tier A rule ---------------------------------------------------------------
tier_src <- readLines(file.path(code_dir, "R", "35_annotation_benchmark.R"))
ta <- grep("^if \\(isTRUE\\(RUN_CANDIDATE_EVIDENCE_TIER\\)\\)", tier_src)
tb <- ta + which(tier_src[(ta + 1L):length(tier_src)] == "}")[1]
tier_block <- tier_src[ta:tb]
cand <- tibble::tibble(
  rank = 1:4, mirna = paste0("m", 1:4), mirna_key = paste0("m", 1:4), integrated_priority_score = 4:1,
  expression_status = "down_in_B", mirna_log2FC_group_b_vs_group_a = c(-2, -2, -2, -0.3),
  mirna_padj = c(0.001, 0.001, 0.001, 0.5), group_a_mean_expr = 100, group_b_mean_expr = 20,
  n_site_specific_active_targets = c(1L, 0L, 0L, 0L),
  n_reporter_or_site_active_targets = c(1L, 2L, 0L, 0L))
tier_for <- function(mode) {
  t_env <- new.env(parent = globalenv())
  t_env$ranked_miRNAs <- cand; t_env$TIER_A_TARGET_EVIDENCE <- mode
  t_env$TIER_A_MIRNA_PADJ <- 0.10; t_env$TIER_B_MIRNA_LFC <- -0.20; t_env$TIER_A_MIN_ABS_LFC <- 0.5
  t_env$MIRNA_MIN_GROUP_A_MEAN <- 10; t_env$RUN_CANDIDATE_EVIDENCE_TIER <- TRUE; t_env$TOP_N_CANDIDATES <- 25
  t_env$save_table <- function(...) invisible(NULL)
  invisible(capture.output(eval(parse(text = tier_block), envir = t_env)))
  t_env$ranked_miRNAs$evidence_tier_short
}
check(identical(tier_for("reporter"), c("A", "A", "B", "B")),
      "Tier A (reporter): lost miRNAs with a reporter or site-specific program target are A")
check(identical(tier_for("site_specific"), c("A", "B", "B", "B")),
      "Tier A (site_specific): only the curated site-specific target qualifies")
check(identical(tier_for("none"), c("A", "A", "A", "B")),
      "Tier A (none): significant, strong loss alone")

# ---- organism filtering -----------------------------------------------------
# The "human" miRTarBase download carries a handful of mmu-/rno- records.
# normalize_mirna_key() strips those prefixes, so without a species filter a
# rat record merges into the human key of the same number.
check(identical(env$mirna_species_prefix(c("hsa-miR-1-3p", "rno-miR-1-3p", "mmu-miR-153-3p",
                                           "hcmv-miR-UL112-3p", "gga-miR-489-3p")),
                c("hsa", "rno", "mmu", "hcmv", "gga")),
      "species prefix: organism codes are read from the raw miRNA name")
check(all(is.na(env$mirna_species_prefix(c("mir-21-5p", "let-7a-5p", "miR-424-5p", "MIR-1-3P")))),
      "species prefix: a bare miRNA name has no organism code")
check(identical(env$normalize_mirna_key("rno-miR-1-3p"), env$normalize_mirna_key("hsa-miR-1-3p")),
      "species prefix: rno- and hsa- collapse to the same key once normalized (the reason to filter)")

mixed <- tibble::tibble(
  mirna       = c("hsa-miR-1-3p", "rno-miR-1-3p", "hsa-miR-200c-3p", "rno-miR-200c-3p",
                  "hcmv-miR-UL112-3p", "miR-424-5p"),
  target_gene = c("ASPH", "ASPH", "ZEB1", "FHOD1", "MICB", "CHEK1"),
  support_type = rep("Functional MTI", 6),
  experiments  = rep("Luciferase reporter assay", 6)
)
got <- env$target_assay_rows(mixed, from_mirtarbase = TRUE)
check(nrow(got) == 3L, "species filter: only the hsa and bare-name records survive")
check(!any(got$gene_key == "FHOD1"),
      "species filter: the rat miR-200c-3p/FHOD1 record is dropped")
check(sum(got$gene_key == "ASPH") == 1L,
      "species filter: the rat miR-1-3p/ASPH record no longer duplicates the human one")
check(identical(sort(got$gene_key), c("ASPH", "CHEK1", "ZEB1")),
      "species filter: the bare-name record (no organism code) is kept")
check("source_species" %in% names(got), "species filter: the organism is recorded for the audit")
kept_all <- env$drop_offtarget_species(mixed, "mirna", species = NA_character_)
check(nrow(kept_all) == 6L, "species filter: species = NA keeps every record")

# ---- the cache must not survive the species filter being added ---------------
# A merged target table built before TARGET_SPECIES existed still carries the
# mmu-/rno- records. Both the schema stamp and the fingerprint must reject it.
check(env$TARGET_DB_SCHEMA_VERSION == "v26_species_filtered",
      "cache: schema version bumped for the organism filter")
check(!identical(env$TARGET_DB_SCHEMA_VERSION, "v25_assay_evidence"),
      "cache: a v25 cache header no longer matches the current schema")

old_cache <- tibble::tibble(
  mirna = "hsa-miR-1-3p", mirna_key = "mir-1-3p", gene_key = "ASPH",
  mirdb_score = NA_real_, is_site_specific = FALSE, is_reporter_supported = TRUE,
  is_expression_protein_supported = FALSE, is_binding_supported = FALSE,
  is_prediction_supported = FALSE, in_mirdb = FALSE, in_mirtarbase = TRUE,
  source_support = "Functional MTI", source_experiments = "Luciferase reporter assay",
  source_references = NA_character_, site_evidence_reference = NA_character_,
  site_evidence_description = NA_character_,
  evidence_schema = "v25_assay_evidence"
)
check(inherits(try(env$read_scoring_target_pairs(old_cache), silent = TRUE), "try-error"),
      "cache: a v25-stamped table is refused by read_scoring_target_pairs()")

fingerprint <- function(species) paste(
  env$TARGET_DB_SCHEMA_VERSION,
  paste0("target_species=", if (length(species) == 1 && !is.na(species) && nzchar(species))
    tolower(species) else "all"),
  "mtb_md5", "mirdb_md5", "weights", "refseq", sep = " | ")
check(!identical(fingerprint("hsa"), fingerprint(NA_character_)),
      "cache: the fingerprint changes when the organism filter changes")
check(length(strsplit(fingerprint("hsa"), " | ", fixed = TRUE)[[1]]) == 6L,
      "cache: the fingerprint carries the organism in field 2 and the weights in field 5")

cat("\n", if (n_fail == 0L) "All target-evidence and setup tests passed." else paste(n_fail, "test(s) FAILED."), "\n", sep = "")
quit(status = if (n_fail == 0L) 0L else 1L)
