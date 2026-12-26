# =============================================================================
# Compare the outputs of two PROMISE-miR runs file by file.
#
#   Rscript tools/compare_runs.R <old> <new> [report.csv]
#
# <old> and <new> are either project folders (containing results/) or results
# folders themselves, e.g. a renamed "results_old" and the new "results".
# Files are matched by name, so the old single-script layout (results/gsea,
# results/mirna_program_opposition, data/processed, ...) can be compared with
# the numbered layout; files renamed in v1.1 are matched to their new names.
# For each pair:
#   CSV/TSV/TXT  byte-identical? if not, are the parsed tables equal?
#   PNG          byte-identical? if not, are the decoded pixels identical?
#   PDF          identical after removing the creation/modification dates?
#   RDS          all.equal() after dropping sessionInfo
# Run-record files (log, parameters, manifest, versions, sessionInfo, notes)
# always differ in paths and times and are reported as expected_run_record.
# Exit status: 0 if nothing else differs, 1 otherwise.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript tools/compare_runs.R <old> <new> [report.csv]")
old_dir <- normalizePath(args[1]); new_dir <- normalizePath(args[2])
report_file <- if (length(args) >= 3) args[3] else "comparison_report.csv"

list_outputs <- function(dir) {
  f <- list.files(dir, recursive = TRUE, full.names = TRUE)
  rel <- substring(f, nchar(dir) + 2)
  if (!dir.exists(file.path(dir, "results"))) rel <- file.path("results", rel)  # given a results folder
  # inputs copied into data/ and databases/ are not outputs
  keep <- grepl("^results/", rel) | grepl("^data/(processed|metadata)/", rel) |
    grepl("^databases/(pathways/|multisource_)", rel)
  f[keep & !grepl("(^|/)README_results_guide\\.md$|\\.xlsx$", rel)]
}
old <- list_outputs(old_dir); new <- list_outputs(new_dir)
rel_of <- function(f, dir) substring(f, nchar(dir) + 2)

# Group labels of the new run, used to match renamed files.
params_file <- list.files(new_dir, pattern = "^PROMISE_miR_run_parameters\\.tsv$",
                          recursive = TRUE, full.names = TRUE)
grp <- c(GROUP_A = NA_character_, GROUP_B = NA_character_)
if (length(params_file)) {
  p <- utils::read.delim(params_file[1], stringsAsFactors = FALSE)
  vcol <- intersect(c("value", "resolved_value"), names(p))[1]
  pcol <- intersect(c("parameter", "name"), names(p))[1]
  if (!is.na(vcol) && !is.na(pcol)) {
    for (g in names(grp)) if (g %in% p[[pcol]]) grp[[g]] <- p[[vcol]][p[[pcol]] == g][1]
  }
}

# Old file name -> name in the current layout.
new_name <- function(b) {
  A <- grp[["GROUP_A"]]; B <- grp[["GROUP_B"]]
  if (grepl("_with_shrunk_rank\\.csv$", b)) return(sub("_with_shrunk_rank\\.csv$", "_with_rank.csv", b))
  if (!is.na(A) && !is.na(B)) {
    if (b == paste0("activated_pathways_in_", B, "_fgsea.csv")) return(paste0("pathways_enriched_in_", B, "_fgsea.csv"))
    if (b == paste0("suppressed_pathways_in_", B, "_fgsea.csv")) return(paste0("pathways_enriched_in_", A, "_fgsea.csv"))
    if (b == paste0("fgsea_activated_NES_", B, ".png")) return(paste0("fgsea_enriched_in_", B, "_NES.png"))
    if (b == paste0("fgsea_suppressed_NES_", B, ".png")) return(paste0("fgsea_enriched_in_", A, "_NES.png"))
    if (startsWith(b, "leading_edge_jaccard_matrix_")) {
      b <- sub(paste0("_activated_in_", B, "_"), paste0("_enriched_in_", B, "_"), b, fixed = TRUE)
      b <- sub(paste0("_suppressed_in_", B, "_"), paste0("_enriched_in_", A, "_"), b, fixed = TRUE)
      return(b)
    }
  }
  if (b == "gene_tier_assignment_activated_programs.csv") return("gene_tier_assignment.csv")
  b
}
dropped <- c("^volcano_shrunk_"  = "same volcano as manuscript_volcano_capped_*, smaller size",
             "^top_DEG_heatmap_" = "same heatmap as manuscript_top40_DEG_heatmap_*, smaller size",
             "^sessionInfo_"     = "same information as 7_run_record/run_sessionInfo.txt")
run_record <- "^(PROMISE_miR_run\\.log|PROMISE_miR_run_parameters\\.tsv|PROMISE_miR_package_versions\\.csv|run_manifest\\.csv|run_sessionInfo\\.txt|analysis_notes_.*\\.txt)$"

# Recursively drop sessionInfo; named and unnamed lists are both kept.
strip_rds <- function(x) {
  if (is.list(x) && !is.data.frame(x)) {
    if (!is.null(names(x))) x <- x[names(x) != "session_info"]
    x[] <- lapply(x, strip_rds)
  }
  x
}
read_tbl <- function(f) {
  if (grepl("\\.tsv$", f)) utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  else data.table::fread(f, data.table = FALSE, showProgress = FALSE)
}

compare_pair <- function(a, b) {
  if (unname(tools::md5sum(a)) == unname(tools::md5sum(b))) return(c("identical", "byte-identical"))
  ext <- tolower(tools::file_ext(a))
  if (ext %in% c("csv", "tsv")) {
    eq <- tryCatch(all.equal(read_tbl(a), read_tbl(b), check.attributes = FALSE),
                   error = function(e) conditionMessage(e))
    return(if (isTRUE(eq)) c("equal_values", "same table, formatting differs") else
      c("DIFFERENT", paste(utils::head(eq, 3), collapse = " | ")))
  }
  if (ext == "png" && requireNamespace("png", quietly = TRUE)) {
    pa <- png::readPNG(a); pb <- png::readPNG(b)
    return(if (identical(dim(pa), dim(pb)) && identical(pa, pb))
      c("equal_values", "identical pixels") else c("DIFFERENT", "pixels differ"))
  }
  if (ext == "pdf") {
    clean <- function(f) {
      r <- readBin(f, "raw", file.info(f)$size)
      r <- r[r != as.raw(0)]
      gsub("/(CreationDate|ModDate) *\\([^)]*\\)", "", rawToChar(r), useBytes = TRUE)
    }
    return(if (identical(clean(a), clean(b))) c("equal_values", "identical apart from timestamps") else
      c("DIFFERENT", "PDF content differs"))
  }
  if (ext == "rds") {
    eq <- all.equal(strip_rds(readRDS(a)), strip_rds(readRDS(b)), check.environment = FALSE)
    return(if (isTRUE(eq)) c("equal_values", "equal objects (sessionInfo ignored)") else
      c("DIFFERENT", paste(utils::head(eq, 3), collapse = " | ")))
  }
  c("DIFFERENT", "text differs")
}

# Pick the new file with the same name; if several, the one whose folder path
# shares the most trailing components with the old one.
pick_match <- function(old_rel, candidates_rel) {
  if (length(candidates_rel) <= 1) return(candidates_rel)
  score <- vapply(candidates_rel, function(c) {
    a <- rev(strsplit(dirname(old_rel), "/")[[1]]); b <- rev(strsplit(dirname(c), "/")[[1]])
    n <- min(length(a), length(b)); sum(cumprod(a[seq_len(n)] == b[seq_len(n)]))
  }, numeric(1))
  candidates_rel[which.max(score)]
}

new_rel <- rel_of(new, new_dir)
rows <- lapply(old, function(f) {
  rel_old <- rel_of(f, old_dir)
  b <- new_name(basename(f))
  hit <- new_rel[basename(new_rel) == b]
  if (length(hit) == 0) {           # new run still uses the old name
    b <- basename(f)
    hit <- new_rel[basename(new_rel) == b]
  }
  if (length(hit) == 0) {
    why <- dropped[vapply(names(dropped), grepl, logical(1), x = b)]
    return(data.frame(old_file = rel_old, new_file = NA,
                      status = if (length(why)) "dropped_duplicate" else "MISSING_IN_NEW",
                      detail = if (length(why)) why[[1]] else "", stringsAsFactors = FALSE))
  }
  note <- if (length(hit) > 1) paste0(" (", length(hit), " files share this name; closest folder used)") else ""
  hit <- pick_match(rel_old, hit)
  res <- compare_pair(f, file.path(new_dir, hit))
  if (res[1] == "DIFFERENT" && grepl(run_record, basename(f))) res <- c("expected_run_record", res[2])
  data.frame(old_file = rel_old, new_file = hit, status = res[1], detail = paste0(res[2], note),
             stringsAsFactors = FALSE)
})
rep <- do.call(rbind, rows)
only_new <- setdiff(new_rel, rep$new_file)
if (length(only_new)) rep <- rbind(rep, data.frame(old_file = NA, new_file = only_new,
                                                    status = "NEW_ONLY", detail = "",
                                                    stringsAsFactors = FALSE))
utils::write.csv(rep, report_file, row.names = FALSE)

cat("Compared", sum(!is.na(rep$old_file)), "old outputs with the new run:\n")
print(table(rep$status))
bad <- rep[rep$status %in% c("DIFFERENT", "MISSING_IN_NEW"), ]
if (nrow(bad)) { cat("\nNot identical:\n"); print(bad, row.names = FALSE) }
cat("\nFull report:", normalizePath(report_file), "\n")
if (nrow(bad)) quit(save = "no", status = 1)
