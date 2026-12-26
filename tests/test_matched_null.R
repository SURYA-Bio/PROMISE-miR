# Unit tests for the degree-matched null (run_matched_target_null, v1.4.0).
# Run from the release folder:   Rscript tests/test_matched_null.R
# Needs dplyr, tibble and Matrix. Takes about a minute.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
code_dir <- if (length(file_arg)) normalizePath(file.path(dirname(file_arg), "..")) else getwd()
source(file.path(code_dir, "tests", "helpers_null.R"))

n_fail <- 0L
check <- function(ok, label) {
  cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n", sep = "")
  if (!isTRUE(ok)) n_fail <<- n_fail + 1L
}
run_null <- function(env) {
  with(env, run_matched_target_null(score_table_for(mt_universe)))
}

sim <- simulate_confounded_network()
reference <- file.path(code_dir, "tests", "reference", "matched_null_v1.3.R")

# 1. One bin reproduces v1.3 exactly: same random draws, same exceedances.
env1 <- null_env(code_dir, sim$mt_universe, sim$gene_tier_tbl, bins = 1L, reference = reference)
new1 <- run_null(env1) %>% dplyr::arrange(mirna_key)
old1 <- with(env1, run_matched_target_null_v13(score_table_for(mt_universe))) %>% dplyr::arrange(mirna_key)
check(identical(new1$null_exceedances, old1$null_exceedances) &&
        identical(new1$prefix_exceedances, old1$prefix_exceedances),
      "bins = 1: exceedance counts identical to v1.3")
check(identical(new1$empirical_p_right, old1$empirical_p_right) &&
        identical(new1$empirical_fdr_right, old1$empirical_fdr_right),
      "bins = 1: empirical P and BH FDR identical to v1.3")
check(isTRUE(all.equal(new1$null_mean, old1$null_mean, tolerance = 1e-10)) &&
        isTRUE(all.equal(new1$null_sd, old1$null_sd, tolerance = 1e-10)) &&
        isTRUE(all.equal(new1$null_z, new1$null_z_uniform, tolerance = 1e-12)),
      "bins = 1: exact moments agree with v1.3 (relative 1e-10); uniform z equals gate z")

# 2. Exact within-bin moments agree with brute-force permutation.
small <- simulate_confounded_network(n_genes = 600L, n_mirnas = 20L, seed = 11L)
env2 <- null_env(code_dir, small$mt_universe, small$gene_tier_tbl, bins = 4L, n_perm = 1L)
res2 <- run_null(env2)
bg <- sort(unique(small$mt_universe$target), method = "radix")
deg <- tabulate(match(small$mt_universe$target, bg), length(bg))
bin <- as.integer(floor((rank(deg, ties.method = "first") - 1) * 4 / length(bg))) + 1L
s <- numeric(length(bg))
ix <- match(small$gene_tier_tbl$gene_key, bg)
s[ix[!is.na(ix)]] <- with(small$gene_tier_tbl[!is.na(ix), ],
                          0.75 * gene_weight_0_1 * tier_weight + 0.1 * log1p(n_activated_programs))
set.seed(99)
mc_ok <- vapply(head(res2$mirna_key, 5), function(k) {
  p <- small$mt_universe[small$mt_universe$mirna_key == k, ]
  w <- numeric(length(bg)); w[match(p$target, bg)] <- p$conf_weight
  draws <- replicate(20000, {
    sp <- s
    for (b in 1:4) { g <- which(bin == b); sp[g] <- s[g][sample.int(length(g))] }
    sum(w * sp)
  })
  r <- res2[res2$mirna_key == k, ]
  abs(mean(draws) - r$null_mean) < 4 * sd(draws) / sqrt(20000) &&
    abs(sd(draws) / r$null_sd - 1) < 0.03
}, logical(1))
check(all(mc_ok), "exact stratified mean and SD match 20,000 brute-force permutations (5 miRNAs)")

# 3. Calibration when program genes are concentrated among highly targeted
#    genes and no miRNA is program-specific.
env3 <- null_env(code_dir, sim$mt_universe, sim$gene_tier_tbl, bins = 20L)
res3 <- run_null(env3)
r3 <- attr(res3, "resolution")
check(r3$median_null_z_uniform > 0.5, sprintf("confounded network: uniform null is biased (median z %.2f > 0.5)",
                                              r3$median_null_z_uniform))
# Degree is a noisy proxy for the simulated targetability, so a small residual
# remains; it must be a small fraction of the uniform bias.
check(abs(r3$median_null_z) < 0.25 && abs(r3$median_null_z) < 0.2 * r3$median_null_z_uniform,
      sprintf("confounded network: degree-matched median z %.2f (< 0.25 and < 20%% of the uniform bias)",
              r3$median_null_z))
frac05 <- mean(res3$empirical_p_right <= 0.05)
check(frac05 > 0.01 && frac05 < 0.10,
      sprintf("confounded network: %.3f of null miRNAs have P <= 0.05 (expected about 0.05)", frac05))
frac05_uniform <- mean(stats::pnorm(res3$null_z_uniform, lower.tail = FALSE) <= 0.05)
check(frac05_uniform > 0.15,
      sprintf("confounded network: uniform null flags %.3f at P <= 0.05 (inflated)", frac05_uniform))

# 4. Power: program-specific miRNAs are still found.
sim4 <- simulate_confounded_network(specific = 5L)
# 9,999 draws: with about 600 tests, BH at 0.10 needs P below 1.7e-4 for rank 1.
env4 <- null_env(code_dir, sim4$mt_universe, sim4$gene_tier_tbl, bins = 20L, n_perm = 9999L)
res4 <- run_null(env4)
spec <- res4[grepl("^spec-", res4$mirna_key), ]
check(all(spec$null_z > 3) && all(spec$empirical_fdr_right <= 0.10),
      sprintf("specific miRNAs detected (min z %.1f, max FDR %.3f)", min(spec$null_z), max(spec$empirical_fdr_right)))
check(sum(res4$empirical_fdr_right <= 0.10 & !grepl("^spec-", res4$mirna_key)) <= 3L,
      "few non-specific miRNAs pass BH <= 0.10")

# 5. Too few genes for the requested bins: bins are reduced, run continues.
tiny <- simulate_confounded_network(n_genes = 250L, n_mirnas = 15L, seed = 3L)
env5 <- null_env(code_dir, tiny$mt_universe, tiny$gene_tier_tbl, bins = 20L, n_perm = 99L)
r5 <- attr(run_null(env5), "resolution")
check(r5$degree_bins_requested == 20L && r5$degree_bins_used == 2L,
      sprintf("small background: %d bins used of 20 requested", r5$degree_bins_used))

# 6. Weighted degree option runs and is recorded.
env6 <- null_env(code_dir, sim$mt_universe, sim$gene_tier_tbl, bins = 10L, degree_type = "weighted", n_perm = 199L)
res6 <- run_null(env6)
check(identical(attr(res6, "resolution")$degree_type, "weighted") &&
        nrow(attr(res6, "degree_bins")) == 10L && all(is.finite(res6$null_z)),
      "weighted degree: 10 bins, finite z")

# 7. Deterministic for a fixed seed.
check(identical(run_null(env6)$null_exceedances, res6$null_exceedances), "same seed gives identical draws")

cat("\n", if (n_fail == 0L) "All matched-null tests passed." else paste(n_fail, "test(s) FAILED."), "\n", sep = "")
quit(status = if (n_fail == 0L) 0L else 1L)
