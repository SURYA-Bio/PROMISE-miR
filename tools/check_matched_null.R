# Recompute the matched-target null from a finished run's saved tables,
# without rerunning the pipeline. Useful for comparing degree-binning choices
# and for checking that --target-null-degree-bins 1 reproduces a v1.3 run.
#
#   Rscript tools/check_matched_null.R \
#     --results   /path/to/My_PROMISE_Project/results \
#     --targets   /path/to/My_PROMISE_Project/databases/mirna/multisource_mirna_targets_tiered.csv \
#     --bins 20 [--degree-type count] [--permutations 499999] [--seed 1002] \
#     [--reference-null <a v1.3 miRNA_matched_target_set_null_model.csv>] [--out <file.csv>]
#
# It rebuilds the null's inputs the way the pipeline does with default
# settings: target pairs restricted to genes in the DEG table that also have
# a non-missing rank score (RESTRICT_TARGETS_TO_EXPRESSED = TRUE), target
# database background, minimum 5 targets, W_PATHWAY 0.75, W_COHERENCE 0.20.
# Runs that changed those settings are not reproduced.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(flag, default = NULL) {
  i <- match(paste0("--", flag), args)
  if (is.na(i)) default else args[i + 1L]
}
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
code_dir <- normalizePath(file.path(dirname(file_arg), ".."))
source(file.path(code_dir, "tests", "helpers_null.R"))
suppressPackageStartupMessages(library(data.table))

results <- opt("results"); targets <- opt("targets")
if (is.null(results) || is.null(targets)) stop("--results and --targets are required.", call. = FALSE)
bins <- as.integer(opt("bins", "20")); perms <- as.integer(opt("permutations", "499999"))
seed <- as.integer(opt("seed", "1002")); degree_type <- opt("degree-type", "count")
reference_null <- opt("reference-null"); out <- opt("out")

find_one <- function(dir, pattern) {
  hit <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(hit) != 1L) stop("Expected one file matching ", pattern, " in ", dir, call. = FALSE)
  hit
}
deg <- fread(find_one(file.path(results, "2_expression_signature"), "^DEG_.*_with_rank\\.csv$"))
setnames(deg, tolower(names(deg)))
gene_col <- intersect(c("gene_key", "gene", "gene_symbol", "symbol"), names(deg))[1]
lfc_col <- intersect(c("shrunk_log2fc", "log2foldchange", "log2_fold_change", "log2fc", "lfc"), names(deg))[1]
signal <- fread(find_one(file.path(results, "2_expression_signature"), "^gene_signal_.*\\.csv$"))
gate <- intersect(deg[!is.na(get(lfc_col)), as.character(get(gene_col))],
                  signal[!is.na(rank_score), as.character(gene_key)])

mt <- fread(targets, select = c("mirna", "mirna_key", "gene_key", "target_weight"))
mt <- unique(mt[target_weight > 0 & gene_key %in% gate], by = c("mirna_key", "gene_key"))
mt_universe <- tibble::tibble(mirna_key = mt$mirna_key, mirna = mt$mirna, target = mt$gene_key,
                              conf_weight = pmin(mt$target_weight, 2))
gene_tier_tbl <- tibble::as_tibble(fread(file.path(results, "4_mirna_scoring", "scoring_inputs",
                                                   "gene_tier_assignment.csv")))

env <- null_env(code_dir, mt_universe, gene_tier_tbl, bins = bins, degree_type = degree_type,
                n_perm = perms, seed = seed)
ranking <- list.files(file.path(results, "4_mirna_scoring", "all_miRNAs"),
                      pattern = "^miRNA_ranking_UNFILTERED", full.names = TRUE)
score_tbl <- if (length(ranking) == 1L) {
  tibble::as_tibble(fread(ranking, select = c("mirna_key", "rank")))
} else score_table_for(mt_universe)
res <- with(env, run_matched_target_null(score_tbl))
r <- attr(res, "resolution")
cat(sprintf("%s: %d miRNAs tested, %d background genes, %d degree bin(s) (%s), %d permutations\n",
            results, r$n_tested, r$n_background, r$degree_bins_used, r$degree_type, r$permutations))
cat(sprintf("  median z %.2f (IQR %.2f to %.2f); uniform-null median z %.2f\n",
            r$median_null_z, r$null_z_q25, r$null_z_q75, r$median_null_z_uniform))
cat(sprintf("  passing BH <= %.2f: %d (minimum P %.2g, P floor %.2g)\n",
            r$bh_cutoff, r$n_passing_bh, r$minimum_observed_p, r$min_attainable_p))

if (!is.null(reference_null)) {
  ref <- fread(reference_null)
  both <- merge(as.data.table(res), ref, by = "mirna_key", suffixes = c("", ".ref"))
  cat(sprintf("  vs reference (%d of %d miRNAs matched): exceedances identical %s; P identical %s; FDR identical %s; max |z diff| %.1e\n",
              nrow(both), nrow(ref),
              identical(both$null_exceedances, both$null_exceedances.ref),
              identical(both$empirical_p_right, both$empirical_p_right.ref),
              isTRUE(all.equal(both$empirical_fdr_right, both$empirical_fdr_right.ref, tolerance = 1e-12)),
              max(abs(both$null_z - both$null_z.ref))))
}
if (!is.null(out)) {
  fwrite(res, out)
  cat("  written:", out, "\n")
}
